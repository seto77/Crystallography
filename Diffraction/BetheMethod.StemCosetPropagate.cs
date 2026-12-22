using System;
using System.Buffers;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;
using System.Numerics;
using System.Runtime.Intrinsics;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261219Cl 新規 (codex2 q22 の案 A): 行列共有の方法で、固有分解の代わりに、必要な入射の列だけを Chebyshev 展開で伝播する。
/// <para>ψ(z) = e^{2πi H z} B (H は N × N、B は N × 入射の数)。スペクトルを [c − R, c + R] に入れて H̃ = (H − c)/R とすると、
/// ψ(z₀ + h) = e^{2πi c h} Σ_k (2 − δ_k0) i^k J_k(2πRh) T_k(H̃) ψ(z₀)。H·ψ は行列を作らずに FFT で掛ける (<see cref="StemCosetFft"/>)。</para>
/// <para>TDS の B_ab = ∫₀^t A_a(z)† W(z) A_b(z) dz は、区間ごとの Gauss–Legendre の求積で求める (重みは正なので、W(z) が半正定値なら B も半正定値)。
/// A(z) は出口の横の波数 p の振幅、W(z) = Σ_d W_d e^{2πi d g₃ z}。固有値による解析的な積分と違って、層の周波数 f を打ち切らず、状態も省かない。</para></summary>
public partial class BetheMethod
{
    /// <summary>1 つの行列 (ZOLZ の剰余類) の伝播に要るもの。B は入射の波 (列優先、N × 入射の数)</summary>
    internal sealed record StemCosetPart(StemCosetLines Lines, Complex[] B, int[] Members, int[] Layer, int[] PIndex)
    {
        public int N => Lines.N;
        /// <summary>対角の実部から層の番号の項 −l g₃ を除いたもの (真空での進み方。面内の並び替え Perm の順)</summary>
        public IEnumerable<double> Kinetic(double g3) => Lines.DiagRe.Select((d, i) => d + Layer[Lines.Perm[i]] * g3);
    }

    /// <summary>J_0(x)…J_n(x) (下向きの漸化式)</summary>
    internal static double[] BesselJs(int n, double x)
    {
        var j = new double[n + 1];
        if (x == 0) { j[0] = 1; return j; }
        int start = Math.Max(n, (int)Math.Ceiling(x)) + 20 + (int)(10 * Math.Cbrt(x)); start += start & 1;
        double next = 0, cur = 1e-300, sum = 0;
        for (int k = start; k >= 0; k--)
        {
            if (k <= n) j[k] = cur;
            if ((k & 1) == 0) sum += k == 0 ? cur : 2 * cur;
            double prev = 2 * k / x * cur - next; next = cur; cur = prev;
            if (Math.Abs(cur) > 1e200) { cur *= 1e-200; next *= 1e-200; sum *= 1e-200; for (int i = Math.Max(k, 0); i <= n; i++) j[i] *= 1e-200; }
        }
        for (int i = 0; i <= n; i++) j[i] /= sum;
        return j;
    }

    /// <summary>C = α op(A) B + β C (列優先)</summary>
    private static void StemCosetGemm(NativeWrapper.GemmOperation opA, int m, int n, int k, Complex alpha, ReadOnlySpan<Complex> a, int lda, ReadOnlySpan<Complex> b, int ldb, Complex beta, Span<Complex> c, int ldc)
    {
        if (!NativeWrapper.TryGemm64(opA, NativeWrapper.GemmOperation.Normal, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, out var st)) throw new InvalidOperationException("The native matrix product is not available.");
        if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"GEMM failed ({st}).");
    }

    /// <summary>261219Cl 追加: TDS の検出器の核 W(z) = Σ_d W_d e^{2πi d g₃ z} (出口の p の np × np、エルミート) を、正方の区画 (上三角の側だけ) に分けて持つもの。
    /// 区画は CPU のキャッシュに収まる大きさで、W(z) の組み立てと行列の積を区画の中で済ませる (大きな行列を主記憶から何度も読まない)</summary>
    private sealed class StemCosetKernel(int np, int m, int[] layers) // 261220Cl 変更: 旧 int kinds。layers = 種類ごとの層の差の上限 (m 以下。それを超える W_d の区画は null)
    {
        public const int Size = 96; public readonly int Np = np, M = m, Kinds = layers.Length, Tiles = (np + Size - 1) / Size; public readonly int[] Layers = layers;
        readonly Complex[][] data = new Complex[layers.Length * ((np + Size - 1) / Size) * ((np + Size - 1) / Size) * (2 * m + 1)][];
        public int Length(int tile) => Math.Min(Size, Np - tile * Size);
        /// <summary>W_d の区画 (行 = tile i、列 = tile j、i ≤ j)。列優先</summary>
        public Complex[] this[int kind, int d, int i, int j] { get => data[((kind * (2 * M + 1) + d + M) * Tiles + i) * Tiles + j]; set => data[((kind * (2 * M + 1) + d + M) * Tiles + i) * Tiles + j] = value; }
    }

    /// <summary>1 回の展開で同時に持つ深さ (厚さ・求積点) の数の上限と、TDS で 1 度に扱う求積点の数 (どちらも作業用のメモリを決める)</summary>
    private const int StemCosetMaxOutputs = 48, StemCosetTdsChunk = 4;

    /// <summary>1 回の展開の深さの数。波が大きいときは減らして、出力を 1 組あたり約 2 GB (要素 2²⁷ 個) までにする</summary>
    /// <param name="wave">1 つの深さの波の要素の数 (次元 × 入射の数)</param>
    private static int StemCosetOutputs(double wave, bool tds) => (int)Math.Clamp((1 << 27) / Math.Max(wave, 1), tds ? 12 : 1, StemCosetMaxOutputs);

    /// <summary>TDS の深さの求積 (Gauss–Legendre) の点の数。周波数 f の成分は長さ h の区間で e^{iax} (−1 ≤ x ≤ 1、a = πfh) になり、その Legendre 展開は次数 a を超えると急に 0 になる。
    /// n 点の求積は次数 2n − 1 まで正確なので、a/2 点に余裕を足す (単一の周波数の積分の誤差は、上限の周波数でも区間の長さの 5e-7 以下。試験 DepthQuadrature_IsAccurate)</summary>
    /// <param name="half">a/2 = π/2 × 周波数の上限 × 区間の長さ</param>
    internal static int StemCosetNodeCount(double half) => (int)Math.Ceiling(half + 2 * Math.Cbrt(half) + 5);

    /// <summary>261220Cl 追加 (codex2 a50 ①): 出口の核が持つ層の差 |d| の上限。計画 (メモリの見積もり) と実行で同じ式を使う</summary>
    /// <param name="potentialLayers">層の間の結合の上限 M (製品は波の層 L と同じ)</param><param name="ionLayers">電離の核の層の差の指定 (製品は 0 = 深さ方向に平均した核)</param>
    /// <returns>TDS の核 (層の間の結合と同じ)、電離の核、その大きいほう (熱振動が無ければ TDS の分は要らない)</returns>
    private static (int Couple, int Ion, int Max) StemCosetKernelLayers(int potentialLayers, int holzLayers, bool tds, int ions, int ionLayers)
    {
        int couple = Math.Min(Math.Max(potentialLayers, 0), 2 * holzLayers), ion = ions > 0 ? Math.Min(ionLayers, 2 * holzLayers) : 0;
        return (couple, ion, Math.Max(tds ? couple : 0, ion));
    }

    /// <summary>1 つの組 (同時に計算する単位) が計算中に持つメモリ (バイト) の見積もり。計画 (空きメモリとの照合) と実行 (同時に走らせる組の数) の両方で使う</summary>
    /// <param name="np">出口の p の数</param><param name="labels">1 つの行列の次元</param><param name="r">組の入射方向の数</param><param name="nz">並進の z の成分の種類の数</param>
    /// <param name="kinds">検出器の数</param><param name="species">(原子の種類、熱振動) の種類の数</param><param name="potentialLayers">出口の核が持つ層の差の上限 (<see cref="StemCosetKernelLayers"/> の Max)</param>
    private static double StemCosetGroupBytes(double np, double labels, double r, int nz, int thicknesses, int defocusses, int kinds, int species, int layers, int potentialLayers, bool tds, int ions = 0)
    {
        bool deep = tds || ions > 0; int all = (tds ? kinds : 0) + ions; // 261220Cl 追加: ions = 電離のチャネルの数。all = 出口の核の種類の数
        np += 4 * Math.Sqrt(np) + 4; labels += 4 * Math.Sqrt(labels) + 4; // 261220Cl 追加 (codex2 a46): 円の中の格子点の数は、面積から求めた数より多いことがある (縁の分)
        double outputs = deep ? StemCosetOutputs(labels * r, true) : Math.Min(StemCosetOutputs(labels * r, false), thicknesses), np2 = np * np;
        return 16 * labels * r * (outputs + 3) + 16 * np * r * (nz * (double)thicknesses + 2) // 伝播の波、出口の振幅
            + 16 * r * r * (defocusses + 3 + (double)nz * all * (thicknesses + 1 + StemCosetMaxOutputs / StemCosetTdsChunk)) // レンズの因子、TDS と電離の対の和 (261220Cl 変更: 旧は TDS の kinds だけ)
            + 16.0 * nz * 5 * r * (kinds + all) * thicknesses * defocusses // 像の Fourier 係数 (q の数は入射の約 4 倍)
            // + (tds ? 8 * np2 * (kinds * species * (potentialLayers + 1) + 1 + species) + 8 * 6 * 256 * np : 0) // 運動量を区別した TDS の核: 節点の和の表、その作業場所 // 261220Cl 変更: 検出器の分だけ // 261222Cl 変更前
            + (tds ? 8 * np2 * (1 + Math.Min(species, StemKernelBatch)) + 8 * 6 * 256 * np : 0) // 運動量を区別した TDS の核: 節点の和の表、その作業場所 // 261222Cl 変更: 鍵ごとの行列は小分けの分だけ持ち、作るたびに核へ足す
            + (8 * np2 + 8 * StemCosetKernel.Size * np) * ((tds ? kinds : 0) * (2.0 * potentialLayers + 1) + ions); // 核 (TDS と電離): 区画に分けた W_d (複素数、上三角) // 261220Cl 追加 (codex2 a46): 対角の区画は下三角の分も持つ
    }

    /// <summary>261220Cl 追加: すべての組が共有するメモリと、スレッドごとの作業領域 (バイト) の見積もり。計画と実行の両方で使う</summary>
    /// <param name="images">厚さ × 焦点の数</param><param name="tables">これから作る表 (核の位相・実空間のポテンシャル) の数</param>
    private static double StemCosetSharedBytes(double labels, double members, double exitP, int incident, int images, int pixels, double tables, int thread, bool tds, int ions = 0)
    {
        bool deep = tds || ions > 0; // 261220Cl 追加: ions = 電離のチャネルの数
        int outputs = deep ? StemCosetOutputs(labels * members, true) : Math.Min(StemCosetMaxOutputs, images), lane = 8 * System.Numerics.Vector<double>.Count;
        double perThread = labels * lane * (4 + 2 * outputs + 6) + (deep ? 64 * StemCosetTdsChunk * exitP * members : 0); // 伝播の作業領域 (Vector の幅の列をまとめて、深さの出力の分の和) と TDS の区画の積 (ArrayPool は 2 のべき乗の長さを返すので、最大 2 倍)
        return 16.0 * images * (2 + ions) * 4 * incident + (5 + ions) * 8.0 * images * pixels + thread * perThread + 16 * 6 * labels * tables; // 像の Fourier 係数 (q の数は入射方向の約 4 倍)、像、表 (2 倍の半径の円を囲む長方形 ≈ 円の面積の 16/π 倍)
    }

    /// <summary>dst += c · src</summary>
    private static unsafe void AddScaled(Span<Complex> dst, ReadOnlySpan<Complex> src, Complex c)
    {
        int n = 2 * src.Length, i = 0;
        fixed (Complex* pd = dst, ps = src)
        {
            double* d = (double*)pd, s = (double*)ps; Vector256<double> cr = Vector256.Create(c.Real), ci = Vector256.Create(-c.Imaginary, c.Imaginary, -c.Imaginary, c.Imaginary); var swap = Vector256.Create(1L, 0, 3, 2);
            for (; i <= n - 4; i += 4) { var v = Vector256.Load(s + i); (Vector256.Load(d + i) + v * cr + Vector256.Shuffle(v, swap) * ci).Store(d + i); }
            for (; i < n; i += 2) { double a = s[i], b = s[i + 1]; d[i] += a * c.Real - b * c.Imaginary; d[i + 1] += a * c.Imaginary + b * c.Real; }
        }
    }

    /// <summary>組の中の部分を一緒に伝播し、厚さごとの出口の振幅 (ap[θ][厚さ] = np × r) と、TDS の B (tdsB[種類][θ][厚さ] = r × r) を求める</summary>
    /// <param name="w">TDS の核。null なら TDS なし</param>
    /// <param name="coreLayers">TDS の被積分関数の、層の位相から来る周波数の上限 (2L + M)</param>
    /// <param name="sideLayers">261220Cl 追加: 側波の層の数 (ポテンシャルの層の差 × 2 + 核の層の差)。以前は 3 × w.M (どちらの層の差も同じ)</param>
    /// <param name="nodeScale">TDS の深さの求積の点の数の倍率 (1 = 既定。収束の検査用)</param>
    /// <param name="segment">1 回の展開で進む深さの上限 (nm)</param>
    /// <param name="progress">進んだ深さの割合 (増分)</param>
    private static (double PropSeconds, double TdsSeconds, int Terms, int Nodes, double NormError) StemCosetPropagate(StemCosetPart[] parts, int np, int r, double[] thicknesses, double g3, double[] theta,
        Complex[][][] ap, StemCosetKernel? w, Complex[][][][]? tdsB, int coreLayers, int sideLayers, double nodeScale, double segment, double tol, Func<bool> stop, StemCosetFft fft, ParallelOptions parallel, Action<double> progress)
    {
        const int Chunk = StemCosetTdsChunk; int maxOutputs = StemCosetOutputs(parts.Sum(p => (double)p.N * p.Members.Length), w != null);
        var sw = new Stopwatch(); var swT = new Stopwatch();
        sw.Start(); var props = parts.Select(p => new StemCosetFftPropagator(fft, p, parallel, stop)).ToArray(); sw.Stop();
        segment = Math.Min(segment, props.Min(p => p.MaxStep()));
        // TDS の求積: 被積分関数 A_a* W A_b の周波数の上限 Ω (nm⁻¹)。厳密には「伝播のスペクトルの幅 + 層の位相 (2L + M) g₃」。層 l の対角の −l g₃ と出口の位相 l g₃ は打ち消し合うので、
        // 出口の波の周波数は「運動エネルギーの幅 + 実空間のポテンシャルの幅」に、ポテンシャルの層の成分の側波 (±M g₃、結合が弱いので 1 次まで。A_a*・A_b・W に 1 つずつ) を足したもので足りる。小さいほうを使う (層 0 では同じ)。
        // 1 次までという見積もりは証明ではないので、結合の強い条件 (PbTe・Au、30〜80 kV、層 1〜3) で、厳密な上限・その 1.5 倍を使った値と 1e-10 以下で同じことを確かめた (261219Cl。試験 Propagation_HeavyAtomsAtLowVoltage)
        // double omega = props.Max(p => p.Hi) - props.Min(p => p.Lo) + coreLayers * Math.Abs(g3); // 261219Cl 変更前 (点の数は ⌈Ωh⌉ + 5 で、Ω に近い周波数の成分の積分が正しくなかった。codex2 a25)
        double omega = Math.Min(props.Max(p => p.Hi) - props.Min(p => p.Lo) + coreLayers * Math.Abs(g3),
            parts.Max(p => p.Kinetic(g3).Max()) - parts.Min(p => p.Kinetic(g3).Min()) + fft.ReHi - fft.ReLo + sideLayers * Math.Abs(g3)); // 261220Cl 変更: 旧 3 * (w?.M ?? 0)
        int NodeCount(double h) => (int)Math.Ceiling(StemCosetNodeCount(Math.PI / 2 * omega * h) * nodeScale);
        if (w != null) { double room = Math.Max((maxOutputs - 1) / nodeScale - 5, 0.5); segment = Math.Min(segment, Math.Max(room - 2 * Math.Cbrt(room), 0.3) / (Math.PI / 2 * omega)); } // 点の数が maxOutputs − 1 に収まる長さ
        var order = Enumerable.Range(0, thicknesses.Length).OrderBy(t => thicknesses[t]).ToArray();
        int nodes = 0; double z0 = 0, total = thicknesses.Max(); var outputs = new Complex[props.Length][];
        var sum = w == null ? [] : Enumerable.Range(0, w.Kinds).Select(_ => theta.Select(_ => new Complex[r * r]).ToArray()).ToArray();

        // 出口の p の振幅: 層 l の位相 e^{2πi l (g₃ z + θ)} をつけて、同じ p の層を足す
        void Exit(Complex[][] psi, int slot, double depth, double th, Span<Complex> a)
        {
            a.Clear();
            for (int s = 0; s < parts.Length; s++)
            {
                var p = parts[s]; int n = p.N, off = slot * n * p.Members.Length;
                int lo = p.Layer.Min(); var ph = Enumerable.Range(lo, p.Layer.Max() - lo + 1).Select(l => Complex.Exp(new Complex(0, 2 * Math.PI * l * (g3 * depth + th)))).ToArray();
                for (int u = 0; u < p.Members.Length; u++)
                    for (int g = 0, col = p.Members[u] * np, src = off + u * n; g < n; g++) a[col + p.PIndex[g]] += psi[s][src + g] * ph[p.Layer[g] - lo];
            }
        }

        // 区間ごと: 深さの出力 (厚さ、または求積点と区間の端) をまとめて求める
        int next = 0; while (next < order.Length && thicknesses[order[next]] <= 0) { Store(order[next], [.. props.Select(p => p.Psi)], 0, 0); next++; }
        while (next < order.Length)
        {
            double end = thicknesses[order[next]]; int last = next + 1;
            if (w == null) // 弾性だけ: 区間に入る厚さをまとめて出力する
            {
                if (end - z0 > segment) { int segs = (int)Math.Ceiling((end - z0) / segment - 1e-9); end = z0 + (end - z0) / segs; last = next; }
                else while (last < order.Length && last - next < maxOutputs && thicknesses[order[last]] - z0 <= segment) last++;
                double[] z = last == next ? [end - z0] : [.. Enumerable.Range(next, last - next).Select(i => thicknesses[order[i]] - z0)];
                var psi = Step(z); if (stop()) return default; // 261219Cl 変更 (codex2 a27): 取り消したら、途中までの波を足し込まない
                for (int i = next; i < last; i++) Store(order[i], psi, i - next, thicknesses[order[i]]);
                z0 += z[^1]; next = last; progress(z[^1] / total);
            }
            else
            {
                double span = end - z0, len = span / Math.Max(1, (int)Math.Ceiling(span / segment - 1e-9));
                if (len > 0)
                {
                    var (x, wt) = GaussLegendre01(NodeCount(len)); var psi = Step([.. x.Select(v => v * len), len]); if (stop()) return default;
                    swT.Start(); AddTds(psi, x, wt, len); swT.Stop(); nodes += x.Length; z0 += len; progress(len / total);
                }
                if (len == span) { z0 = end; Store(order[next], [.. props.Select(p => p.Psi)], 0, end); next++; }
            }
        }
        if (stop()) return default;
        double norm = props.Max(p => p.MaxNorm().Max), deviation = props.Max(p => p.MaxNorm().Deviation);
        if (!(norm < 1.01)) throw new NotFiniteNumberException(FormattableString.Invariant($"The propagation is unstable (total intensity {norm:g4} for one incident electron).")); // 丸めの検査: 吸収が無ければ 1、あれば 1 以下
        return (sw.Elapsed.TotalSeconds, swT.Elapsed.TotalSeconds, props.Sum(p => p.Terms), nodes, deviation);

        Complex[][] Step(double[] z) // 出力の置き場所は使い回す (次の Step まで有効)
        {
            sw.Start();
            for (int s = 0; s < props.Length && !stop(); s++) { int need = checked(props[s].Psi.Length * z.Length); if ((outputs[s]?.Length ?? 0) < need) outputs[s] = new Complex[need]; props[s].Advance(z, outputs[s], tol); }
            sw.Stop(); return outputs;
        }
        void Store(int t, Complex[][] psi, int slot, double depth)
        {
            for (int th = 0; th < theta.Length; th++)
            {
                Exit(psi, slot, depth, theta[th], ap[th][t]);
                for (int k = 0; k < sum.Length; k++) Array.Copy(sum[k][th], tdsB![k][th][t], r * r);
            }
        }
        // B += Σ_q w_q A(z_q)† W(z_q) A(z_q)。W はエルミートなので、上三角の区画 (対角の区画は半分) で S = A†(W_上 A) を作り、S + S† とする
        void AddTds(Complex[][] psi, double[] x, double[] wt, double len)
        {
            int chunks = (x.Length + Chunk - 1) / Chunk; var part = new Complex[chunks * theta.Length][][];
            Parallel.For(0, part.Length, parallel, job =>
            {
                if (stop()) return;
                int th = job / chunks, q0 = job % chunks * Chunk, nq = Math.Min(Chunk, x.Length - q0); const int T = StemCosetKernel.Size;
                int size = checked(np * r * nq); Complex[] aBuffer = ArrayPool<Complex>.Shared.Rent(size), waBuffer = ArrayPool<Complex>.Shared.Rent(size); // 261219Cl 変更: 区間ごとに確保し直さない
                try
                {
                Span<Complex> a = aBuffer.AsSpan(0, size), wa = waBuffer.AsSpan(0, size); var tile = new Complex[T * T]; var phase = new Complex[nq * (2 * w!.M + 1)]; part[job] = new Complex[w.Kinds][];
                for (int q = 0; q < nq; q++)
                {
                    double depth = z0 + x[q0 + q] * len; Exit(psi, q0 + q, depth, theta[th], a.Slice(np * r * q, np * r));
                    for (int d = -w.M; d <= w.M; d++) phase[q * (2 * w.M + 1) + d + w.M] = Complex.Exp(new Complex(0, 2 * Math.PI * d * (g3 * depth + theta[th])));
                }
                for (int kind = 0; kind < w.Kinds; kind++)
                {
                    wa.Clear(); var s = part[job][kind] = new Complex[r * r];
                    for (int i = 0; i < w.Tiles; i++)
                    {
                        if (stop()) return; // 261219Cl 追加: 大きな核では 1 つの仕事が長いので、区画の行ごとに取り消しを見る
                        for (int j = i; j < w.Tiles; j++)
                        {
                            int ni = w.Length(i), nj = w.Length(j); Complex half = i == j ? 0.5 : 1;
                            if (w.Layers[kind] == 0) // W が深さに依らない: 求積点をまとめて掛ける // 261220Cl 変更: 旧 w.M == 0
                            {
                                StemCosetGemm(NativeWrapper.GemmOperation.Normal, ni, r * nq, nj, half, w[kind, 0, i, j], ni, a[(j * T)..], np, Complex.One, wa[(i * T)..], np); continue;
                            }
                            for (int q = 0; q < nq; q++)
                            {
                                var t = tile.AsSpan(0, ni * nj); w[kind, 0, i, j].CopyTo(t);
                                for (int d = -w.Layers[kind]; d <= w.Layers[kind]; d++) if (d != 0) AddScaled(t, w[kind, d, i, j], phase[q * (2 * w.M + 1) + d + w.M]);
                                StemCosetGemm(NativeWrapper.GemmOperation.Normal, ni, r, nj, half, t, ni, a.Slice(np * r * q + j * T, np * r - j * T), np, Complex.One, wa.Slice(np * r * q + i * T, np * r - i * T), np);
                            }
                        }
                    }
                    for (int q = 0; q < nq; q++) StemCosetGemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, wt[q0 + q] * len, a.Slice(np * r * q, np * r), np, wa.Slice(np * r * q, np * r), np, Complex.One, s, r);
                }
                }
                finally { ArrayPool<Complex>.Shared.Return(aBuffer); ArrayPool<Complex>.Shared.Return(waBuffer); }
            });
            if (stop()) return;
            for (int job = 0; job < part.Length; job++) // 足す順を決めて、スレッドの数に依らない値にする
                for (int kind = 0; kind < sum.Length; kind++)
                {
                    var s = part[job][kind]; var b = sum[kind][job / chunks];
                    for (int v = 0; v < r; v++) for (int u = 0; u < r; u++) b[v * r + u] += s[v * r + u] + Complex.Conjugate(s[u * r + v]);
                }
        }
    }

    /// <summary>[0, 1] の Gauss–Legendre の節点と重み</summary>
    private static (double[] X, double[] W) GaussLegendre01(int n)
    {
        var rule = new MathNet.Numerics.Integration.GaussLegendreRule(0, 1, n);
        var idx = Enumerable.Range(0, n).OrderBy(i => rule.GetAbscissa(i)).ToArray();
        return ([.. idx.Select(rule.GetAbscissa)], [.. idx.Select(rule.GetWeight)]);
    }
}
