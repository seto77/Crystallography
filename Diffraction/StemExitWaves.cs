using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261223Cl 新規: 層の中の原子が散らした波のうち、最後に検出器へ入るものの割合を、散らす層から出口までの距離ごとに求める。
/// <para>散らされた波は、出口までにさらに熱振動する原子に散らされる。それを、振動する結晶 (凍結フォノン) の中を実際に伝播させて数える。
/// 層ごと・入射の波ごとに前向きに計算すると手間が大きすぎるので、逆に、検出器の側から乱雑な位相の波を 1 枚だけ逆向きに通す。
/// 乱雑な位相の波 y = U†√D χ を通るたびに、その層の原子の位置で読み取れば、⟨|⟨y|δt ψ⟩|²⟩ が、δt ψ の散らした波が検出器に入る強度になる (位相の平均で、異なる出口の波数の間の項が消える)。</para>
/// <para>逆向きの波の複素共役 z = y* は、出口から入口へ向かって、ふつうの (前向きと同じ) マルチスライスで進む (相反性)。</para>
/// <para>結果 W は、入射の波の局所の基底 b_μ で表したエルミート行列。単位の振幅の平面波で張った入射の波 ψ = Σ c_μ b_μ に対して、c†Wc が、その原子が散らして検出器に入る強度 (入射の強度を 1 とする)。</para>
/// <para>原子の並びの乱れは、独立な乱数で何回も通して平均するので、波を通す超格子は小さくてよい (0.5 nm でも 2.4 nm でも、金 30 nm の結果は変わらない)。出口の方向も、超格子の逆格子の点を、回ごとに独立な乱数だけずらして取るので、粗い格子の偏りは残らない。
/// ばらつきは、読み取る原子の数 (超格子の面積 × 厚さ × 回数) の平方根に反比例して減るので、薄い試料ほど回数を増やす (<see cref="RunCount"/>)。</para>
/// <para>いちばん下の層 (出口の表面) が周期の中のどの層かによって W は違うので、その種類ごとに求める (<see cref="Surfaces"/>)。</para>
/// <para>電離 (EDX) の W は、散らされた波が、出口までに通る層の原子を電離する確率 Σ_l ∫⟨w_l⟩|U_l δt ψ|² (w_l は、層 l を通る電子が、通った位置で殻を電離する確率)。
/// 検出器の代わりに、通る層ごとに乱雑な源 √⟨w_l⟩·η を足しながら逆向きに進めた波を読み取ればよい。層 l の原子の変位は、その層に入る波とは独立なので、w_l は熱振動で平均したものを使ってよい。</para></summary>
internal sealed unsafe class StemExitWaves
{
    public readonly StemStack Stack; public readonly StemSiteTable[] Tables; public readonly StemSiteSettings Settings;
    /// <summary>超格子 (A₁ の n₁ 倍・A₂ の n₂ 倍) と、その格子</summary>
    public readonly int Cells1, Cells2, N1, N2; public readonly double SuperArea;
    /// <summary>いちばん下の層が、周期の中のどの層かごとの結果 (要らない層は null)</summary>
    public readonly Surface?[] Surfaces;
    /// <summary>計算の時間 (秒)。透過・伝播・読み取りは、全スレッドの和</summary>
    public readonly double Seconds, TransmissionSeconds, PropagationSeconds, SamplingSeconds;

    /// <summary>いちばん下の層の種類 1 つの結果</summary>
    internal sealed class Surface
    {
        /// <summary>出口の位置 (通り抜けた層の数) と、そこから通した回数</summary>
        public readonly (int Layers, int Runs)[] Exits;
        /// <summary>出口からさかのぼる層の数と、回の数</summary>
        public int Depth => Count.Length; public int Runs => Reach.Length;
        /// <summary>回ごとの、さかのぼる深さ (薄い試料のために足した回は、浅い所だけ)、深さごとの回の数</summary>
        public readonly int[] Reach, Count;
        /// <summary>[信号][深さ s (出口の層が 0)][その層の席]。信号は、検出器の環、その後に電離の殻。m × m のエルミート行列を、[i·m + j] (i ≤ j) に W_ij の実部、[j·m + i] (i &lt; j) に W_ij の虚部として詰めたもの</summary>
        public readonly float[][][][] W;
        /// <summary>目安の入射の波に対する、走査で平均した強度 Σ_s tr(W_s ρ_s) のうち、それぞれの回の分 [信号][出口][回] (全部の回の和が強度)。ばらつきから、結果の誤差を見積もる</summary>
        public readonly double[][][] Trial;
        public Surface((int Layers, int Runs)[] exits, int signals, Func<int, float[][]> empty)
        {
            Exits = exits; Reach = [.. Enumerable.Range(0, exits.Max(e => e.Runs)).Select(r => exits.Where(e => e.Runs > r).Max(e => e.Layers))]; Count = [.. Enumerable.Range(0, Reach.Max()).Select(s => Reach.Count(x => x > s))];
            W = [.. Enumerable.Range(0, signals).Select(_ => Enumerable.Range(0, Depth).Select(empty).ToArray())]; Trial = [.. Enumerable.Range(0, signals).Select(_ => exits.Select(_ => new double[Runs]).ToArray())];
        }
    }

    readonly PlaneFft fft; readonly (double X, double Y) e1, e2; readonly Sampler[] samplers; readonly Batch[][] batches; readonly int copies;

    /// <summary>同じ種類の席の原子 (超格子の中の写し、または同じ層の別の席) を、SIMD の幅の数だけまとめたもの。変位の点は 8 個の原子ごとに選び直す (First。SIMD の幅によらず同じ結果になるように)</summary>
    sealed class Batch(int type, int lanes, bool first) : IDisposable
    {
        public readonly bool First = first;
        public readonly int Type = type, Lanes = lanes; public readonly int[] Site = new int[lanes], Row = new int[lanes], Block = new int[lanes]; public readonly Points[] Points = new Points[lanes];
        /// <summary>節点ごとの、裾の透過 × 隣の原子の平均の透過 [節点][実部 W, 虚部 W]</summary>
        public NativeBuffer<float> Around = null!;
        public void Dispose() => Around.Dispose();
    }
    /// <summary>1 つの席の節点の、格子の上での位置 (超格子の写しは格子の点の整数倍だけずれるので、共通)</summary>
    sealed class Points(int nodes) { public int Row, Block; public readonly int[] At = new int[nodes]; public readonly ushort[] U = new ushort[nodes], V = new ushort[nodes]; public Complex[] Around = []; }

    /// <summary>z を読み取る節点の値を、選んだ変位の点 k × 入射の基底 μ の v_kμ = ∫ z δτ_k b_μ にまとめるためのもの (席の種類ごと)</summary>
    sealed class Sampler
    {
        public readonly StemSiteTable Table; public readonly int Rings, Nodes, K, M; public readonly int[] RingStart, RingSize; public readonly double[] X, Y;
        /// <summary>|m| の同じ基底の組: −m と +m の先頭の番号、動径の関数の数と先頭の番号 (−m と +m で共通)、動径の関数 [関数][環]</summary>
        public readonly (int M, int Minus, int Plus, int Count, int Radial)[] Groups; public readonly float[] Radial;
        /// <summary>角運動量を 2 つずつ (2a と 2a + 1) まとめた組の数、環ごとの向きの表の先頭、表 [組 a][j = 0 … N/4][cos 2aθ, sin 2aθ, cos (2a + 1)θ, sin (2a + 1)θ] / N (両端の j は半分)</summary>
        public readonly int Pairs; public readonly int[] TurnStart; public readonly float[] Turn;
        public Sampler(StemSiteTable t)
        {
            (Table, Rings, Nodes, K, M, RingStart, RingSize, X, Y) = (t, t.R.Length, t.Nodes, t.Draws, t.Waves.Length, t.RingStart, t.RingSize, t.X, t.Y);
            var groups = new List<(int, int, int, int, int)>(); var radial = new List<float>();
            foreach (var g in t.Waves.Select((w, i) => (w, i)).GroupBy(x => Math.Abs(x.w.M)))
            {
                int m = g.Key; var plus = g.Where(x => x.w.M == m).ToArray(); groups.Add((m, g.First(x => x.w.M == -m).i, plus[0].i, plus.Length, radial.Count / Rings)); foreach (var (w, _) in plus) radial.AddRange(w.B.Select(x => (float)x));
            }
            Groups = [.. groups]; Radial = [.. radial]; Pairs = Groups.Select(g => g.M / 2 + 1).DefaultIfEmpty(0).Max(); TurnStart = new int[Rings]; var turn = new List<float>(); var known = new Dictionary<int, int>();
            for (int i = 0; i < Rings; i++)
            {
                int n = RingSize[i]; if (known.TryGetValue(n, out TurnStart[i])) continue;
                known[n] = TurnStart[i] = turn.Count;
                for (int a = 0; a < Pairs; a++) for (int j = 0; j <= n / 4; j++) for (int m = 2 * a; m <= 2 * a + 1; m++) { var (sin, cos) = Math.SinCos(2 * Math.PI * ((long)m * j % n) / n); double f = (j == 0 || j == n / 4 ? 0.5 : 1) / n; turn.Add((float)(f * cos)); turn.Add((float)(f * sin)); }
            }
            Turn = [.. turn];
        }
    }

    /// <param name="detectors">検出器の環 (sin θ / λ、nm⁻¹)</param>
    /// <param name="exits">出口の位置 (通り抜けた層の数) と、それぞれの回数</param>
    /// <param name="symmetry">対称操作 (<see cref="StemStack.Symmetry"/>)。あれば、W を対称操作で平均する (乱数による見かけの非対称を除く)</param>
    /// <param name="channels">電離の殻</param>
    /// <param name="guide">目安の入射の波の密度行列 [入口からの層][席] (<see cref="StemMeanWaves.Run"/>)。あれば <see cref="Surface.Trial"/> を求める</param>
    public StemExitWaves(StemStack stack, StemSiteTable[] tables, StemSiteSettings settings, (double Inner, double Outer)[] detectors, (int Layers, int Runs)[] exits, int seed = 1, int threads = 0, Func<bool>? cancelled = null, StemStack.Operation[]? symmetry = null, Action<double>? report = null,
        IonizationData[]? channels = null, float[][][]? guide = null)
    {
        var clock = Stopwatch.StartNew(); Stack = stack; Tables = tables; Settings = settings; int w = PlaneFft.W, layers = stack.Layers.Length, nd = detectors.Length, nc = channels?.Length ?? 0, ns = nd + nc;
        if (exits.Length == 0 || exits.Any(e => e.Layers < 1 || e.Runs < 1)) throw new ArgumentException("At least one layer and one run are needed.", nameof(exits)); double band = settings.Band, band2 = band * band, cut = settings.Oversampling / 2 * band;
        double l1 = Math.Sqrt(stack.A1.X * stack.A1.X + stack.A1.Y * stack.A1.Y), l2 = Math.Sqrt(stack.A2.X * stack.A2.X + stack.A2.Y * stack.A2.Y); if (tables.Max(t => t.TauRadius) > settings.SuperWidth * Math.Cos(stack.Tilt)) throw new ArgumentException("The supercell is too small for the atoms.", nameof(settings));
        (Cells1, Cells2) = ChooseCells(stack, settings); copies = Cells1 * Cells2; SuperArea = stack.Area * copies;
        // 格子は、波数の範囲が帯域の Oversampling 倍。写しどうしのずれが、第 1 の向きは格子の点の、第 2 の向きは束の整数倍になるようにする。計算機の SIMD の幅によらず同じ格子にする (幅は 8 以下)
        const int lanes = 8; if (lanes % w != 0) throw new PlatformNotSupportedException("The SIMD width is not supported.");
        N1 = LaneFft<float>.GoodSize((int)Math.Ceiling(settings.Oversampling * band * l1 * Cells1), Lcm(2 * lanes, Cells1)); N2 = LaneFft<float>.GoodSize((int)Math.Ceiling(settings.Oversampling * band * l2 * Cells2), lanes * Cells2 * (Cells2 % 2 == 0 ? 1 : 2)); if ((long)N1 * N2 > 1 << 28) throw new InvalidOperationException("The unit cell is too large for this detector.");
        (e1, e2) = ((stack.A1.X * Cells1 / N1, stack.A1.Y * Cells1 / N1), (stack.A2.X * Cells2 / N2, stack.A2.Y * Cells2 / N2)); (double X, double Y) g1 = (stack.B1.X / Cells1, stack.B1.Y / Cells1), g2 = (stack.B2.X / Cells2, stack.B2.Y / Cells2);
        double g2Length2 = g2.X * g2.X + g2.Y * g2.Y, wide = band + (Math.Sqrt(g1.X * g1.X + g1.Y * g1.Y) + Math.Sqrt(g2Length2)) / 2; // 方向をずらす分 (下の offset) だけ、帯域より広い
        bool Keep(int h) { double x = h * g1.X, y = h * g1.Y, t = (x * g2.X + y * g2.Y) / g2Length2; x -= t * g2.X; y -= t * g2.Y; return x * x + y * y <= wide * wide; } // 行 h の、原点にいちばん近い点
        fft = new(N1, N2, Keep); long size = fft.Size; int LayerAt(int last, int s) => (((last - s) % layers) + layers) % layers; int most = stack.Layers.Max(l => l.Sites.Length), sets = nd + Math.Min(nc, 1); double Square(int l) => stack.Layers[l].Sites.Sum(x => (double)tables[x.Type].Waves.Length * tables[x.Type].Waves.Length);
        // 層の間隔が同じなら、伝播の位相も同じ (1 周期の境目では、周期のずれの分が加わる)
        var gaps = new List<(double Gap, bool Cross)>(); int[] stepOf = [.. Enumerable.Range(0, layers).Select(l => { var (gap, cross) = (stack.Gap[(l + layers - 1) % layers], l == 0 && stack.Shift != (0, 0)); int k = gaps.FindIndex(x => x.Cross == cross && Math.Abs(x.Gap - gap) < 1e-12); if (k < 0) { k = gaps.Count; gaps.Add((gap, cross)); } return k; })];
        int p1 = N1 / Cells1, p2 = N2 / Cells2; long unit = 2L * p1 * p2; long At(int i, int j) => ((long)(j / w) * p1 + i) * 2 * w + j % w; // 単位胞 1 つ分の格子の、float の数と並び
        var groups = exits.GroupBy(e => (e.Layers - 1) % layers).Select(g => (Last: g.Key, Exits: g.ToArray())).ToArray(); int nw = nd + 2 * nc;
        threads = StemMultislice.Workers(threads, 4.0 * (layers * unit * (1 + nc) + ns * groups.Sum(g => Enumerable.Range(0, g.Exits.Max(e => e.Layers)).Sum(s => Square(LayerAt(g.Last, s))))) + 8.0 * (nc + 1) * layers * unit, 4.0 * ((2 * nw + 3 + sets * gaps.Count) * size + nw * most * tables.Max(t => Math.Pow(t.Waves.Length, 2)) + sets * tables.Sum(t => 2.0 * t.Nodes)) + 3e7);
        var options = new ParallelOptions { MaxDegreeOfParallelism = threads };

        // 層ごとの、動かない裾の透過関数 e^{iΣ v_far} (単位胞の中だけ)
        using var far = new NativeBuffer<float>(layers * unit);
        Parallel.For(0, layers * p1, options, item =>
        {
            int l = item / p1, i = item % p1; float* f = far.P + l * unit;
            for (int j = 0; j < p2; j++) { double u = (double)i / p1, v = (double)j / p2; var (s, c) = Math.SinCos(stack.FarSum(tables, l, u * stack.A1.X + v * stack.A2.X, u * stack.A1.Y + v * stack.A2.Y)); f[At(i, j)] = (float)c; f[At(i, j) + w] = (float)s; }
        });
        // 逆向きに進める波: 検出器の環ごとに 1 枚と、電離の殻ごとに 1〜2 枚。電離の波では、層ごとに乱雑な源 √(N₁N₂⟨w⟩)·η、η = (±1 ± i)/√2 を足す (こうすると、下の規格化のままで、入射の電子 1 個あたりの電離の数になる)。
        // 平方根を使うので、⟨w⟩ の正の所と負の所を別の波にして、結果を引く。負の所 (振動の小さい原子の尖った分布を、格子で表せる波数だけで表すとできる) がどの層でも正の所の 0.1 % に満たなければ、省いて、和だけを合わせる
        var signal = Enumerable.Range(0, nd).Select(d => (Of: d, Sign: 1, Mark: 0UL)).ToList(); var density = new List<double[]?[]>();
        for (int c = 0; c < nc; c++)
        {
            double[]?[] p = [.. Enumerable.Range(0, layers).Select(l => stack.Ionization(l, channels![c], p1, p2, cut, options, 0.7))]; if (!p.Any(x => x?.Max() > 0)) continue; bool both = p.Any(x => x != null && x.Sum(y => Math.Max(-y, 0)) > 1e-3 * x.Sum(y => Math.Max(y, 0)));
            foreach (int sign in both ? [1, -1] : new[] { 1 })
            {
                signal.Add((nd + c, sign, SplitMix.Hash((ulong)channels![c].Target.Z << 8 | (uint)channels[c].Target.Shell))); // 源の乱数は元素と殻で決める (ほかの殻や検出器を足しても、結果が変わらないように)
                density.Add([.. p.Select(x => { double f = x == null || both ? 1 : x.Sum() / x.Sum(y => Math.Max(y, 0)); return x?.Select(y => f * Math.Max(sign * y, 0)).ToArray(); })]);
            }
        }
        nw = signal.Count; using var noise = new NativeBuffer<float>(density.Count * layers * unit / 2 + 1);
        for (int n = 0; n < density.Count * layers; n++) if (density[n / layers][n % layers] is { } p) { float* f = noise.P + n * unit / 2; for (int i = 0; i < p1; i++) for (int j = 0; j < p2; j++) f[((long)(j / w) * p1 + i) * w + j % w] = (float)Math.Sqrt(N1 / 2.0 * N2 * p[i * p2 + j]); }

        samplers = [.. tables.Select(t => new Sampler(t))]; batches = MakeBatches(options); double scale = 1 / (SuperArea * stack.Area * copies), norm = 1 / ((double)N1 * N2); // 平面波の規格化 (z は超格子、入射の波は単位胞) と、写しについての平均
        Surfaces = new Surface?[layers]; foreach (var (last, list) in groups) Surfaces[last] = new(list, ns, s => [.. stack.Layers[LayerAt(last, s)].Sites.Select(x => new float[tables[x.Type].Waves.Length * tables[x.Type].Waves.Length])]);
        long tTrans = 0, tProp = 0, tSample = 0, done = 0, all = Surfaces.Sum(x => x?.Reach.Sum(y => (long)y) ?? 0);
        try
        {
            // 深い回から 1 つずつ配る (長さの違う少数の仕事なので、まとめて配ると、最後に待つ時間が長くなる)
            var runs = groups.SelectMany(g => Surfaces[g.Last]!.Reach.Select((reach, run) => (g.Last, Run: run, Reach: reach))).OrderByDescending(x => x.Reach);
            Parallel.ForEach(Partitioner.Create(runs, EnumerablePartitionerOptions.NoBuffering), options, () => new Work(this, nw, sets, gaps.Count), (x, _, work) => { Trace(x.Last, x.Run, work); return work; }, work => work.Dispose());
        }
        finally { foreach (var b in batches.SelectMany(b => b)) b.Dispose(); }
        double tick = 1.0 / Stopwatch.Frequency; (TransmissionSeconds, PropagationSeconds, SamplingSeconds) = (tTrans * tick, tProp * tick, tSample * tick);
        if (cancelled?.Invoke() == true) throw new OperationCanceledException(); // 途中の和は使わない
        if (symmetry is { Length: > 1 }) foreach (var (last, _) in groups) { var x = Surfaces[last]!; Parallel.For(0, ns * x.Depth, options, i => { var list = x.W[i / x.Depth]; int s = i % x.Depth; list[s] = Average(stack, tables, symmetry, LayerAt(last, s), list[s]); }); }
        Seconds = clock.Elapsed.TotalSeconds;

        // いちばん下の層が last の試料に、逆向きの波を 1 回通す
        void Trace(int last, int run, Work work)
        {
            if (cancelled?.Invoke() == true) return;
            var x = Surfaces[last]!; float* waves = work.Waves.P, reading = work.Reading.P, step = work.Step.P, trans = work.Transmission.P; // 信号ごとの波 (実空間) と、それを原子の位置で読むための波、伝播の位相、透過関数
            ulong own = (ulong)(uint)(seed + 1000 * last), origin = SplitMix.Hash(own << 32 | (uint)run), phases = SplitMix.Hash(origin + 1), signs = SplitMix.Hash(~origin); var random = new SplitMix(SplitMix.Hash(origin + 2));
            // 出口の方向は、超格子の逆格子の点を offset だけずらしたもの。波は e^{2πi offset·R} × (超格子の周期の揃った部分) で、格子の上で計算するのは後の因子。
            // ずれは、検出器の環ごとに、環の中から一様な乱数で 1 つ選んだ方向を含むように決める (狭い検出器でも、どの回にも方向が入る)。すると、環に n 個の方向が入るずれは n に比例して選ばれやすいので、
            // 1 つの方向に (環の面積) / n の重みを付ければ、平均は環の面積での積分になる。電離の波のずれは、一様な乱数
            work.Step.Clear(); work.Waves.Clear(); work.Reading.Clear(); var place = new SplitMix(SplitMix.Hash(phases + 1)); double* share = stackalloc double[sets]; // 方向 1 つの重み ÷ 超格子の逆格子の点 1 つの面積
            for (int set = 0; set < sets; set++)
            {
                bool Inside(double x, double y) { if (!stack.Propagates(x, y)) return false; var (px, py) = stack.Transverse((x, y)); double p2 = px * px + py * py; return p2 >= detectors[set].Inner * detectors[set].Inner && p2 < detectors[set].Outer * detectors[set].Outer; } // z は逆符号の波数で進むので、下では (−qx, −qy) で調べる
                double u = place.NextDouble(), v = place.NextDouble();
                if (set < nd)
                {
                    double radius = detectors[set].Outer; var c = stack.Center(radius); int left = 10_000_000; double kx, ky; do { (kx, ky) = (c.X + radius * (2 * place.NextDouble() - 1), c.Y + radius * (2 * place.NextDouble() - 1)); if (left-- == 0) throw new InvalidOperationException("The detector is too narrow."); } while (!Inside(kx, ky));
                    (u, v) = (-Cells1 * (kx * stack.A1.X + ky * stack.A1.Y), -Cells2 * (kx * stack.A2.X + ky * stack.A2.Y));
                }
                u -= Math.Round(u); v -= Math.Round(v); (double X, double Y) offset = (u * g1.X + v * g2.X, u * g1.Y + v * g2.Y); int n = 0; float* phase = step + set * gaps.Count * size;
                for (int t = 0; t < samplers.Length; t++) { var s = samplers[t]; var turn = work.Turn[set][t]; for (int k = 0; k < s.Nodes; k++) { var (sin, cos) = Math.SinCos(2 * Math.PI * (offset.X * s.X[k] + offset.Y * s.Y[k])); (turn[2 * k], turn[2 * k + 1]) = ((float)cos, (float)sin); } }
                // 層の間の伝播 (逆向き: 層 l の手前の間隔。1/(N₁N₂) と帯域込み) と、検出器の環の中の、乱雑な位相の波
                for (int i = 0; i < N1; i++)
                {
                    int h = i <= N1 / 2 ? i : i - N1; if (!Keep(h)) continue;
                    for (int kk = 0; kk < N2; kk++)
                    {
                        int k = kk <= N2 / 2 ? kk : kk - N2; double qx = h * g1.X + k * g2.X + offset.X, qy = h * g1.Y + k * g2.Y + offset.Y; if (qx * qx + qy * qy > band2 || !stack.Propagates(-qx, -qy)) continue;
                        long at = fft.ReciprocalIndex(h, k); double rate = stack.Rate(-qx, -qy), cross = qx * stack.Shift.X + qy * stack.Shift.Y;
                        for (int m = 0; m < gaps.Count; m++) { var (s, c) = Math.SinCos(2 * Math.PI * (gaps[m].Gap * rate - (gaps[m].Cross ? cross : 0))); float* f = phase + m * size + at; (f[0], f[w]) = ((float)(norm * c), (float)(norm * s)); }
                        if (set < nd && Inside(-qx, -qy)) { n++; var (s, c) = Math.SinCos(2 * Math.PI * SplitMix.Unit(SplitMix.Hash(phases ^ SplitMix.Hash((ulong)(uint)h << 32 | (uint)k)))); float* f = reading + set * size + at; (f[0], f[w]) = ((float)c, (float)s); }
                    }
                }
                share[set] = set == nd ? 1 : n == 0 ? 0 : Math.PI * (detectors[set].Outer * detectors[set].Outer - detectors[set].Inner * detectors[set].Inner) * SuperArea / n;
            }
            for (int d = 0; d < nd; d++) { float* f = reading + d * size; fft.ToReal(f, waves + d * size, false, work.Spectrum.P, work.Scratch.P); fft.ToReal(f, f, true, work.Spectrum.P, work.Scratch.P); } // 電離の波は 0 から始まる
            for (int s = 0; s < x.Reach[run]; s++)
            {
                if (cancelled?.Invoke() == true) return;
                int l = LayerAt(last, s); var sites = stack.Layers[l].Sites; long t0 = Stopwatch.GetTimestamp();
                if (batches[l].Length > 0)
                {
                    int some = s == 0 ? nd : nw; for (int d = 0; d < some; d++) for (int n = 0; n < sites.Length; n++) Array.Clear(work.Sum[d][n]); // 出口の層で散らされた電子が、その後に電離することは無い
                    var draw = new SplitMix(SplitMix.Hash(origin + 3 + (ulong)s)); foreach (var b in batches[l]) { if (b.First) samplers[b.Type].Table.Pick(draw.NextDouble(), work.Points); for (int d = 0; d < some; d++) { work.Read(b, reading + d * size, work.Turn[Math.Min(d, nd)][b.Type]); work.Add(b, work.Sum[d]); } }
                    for (int d = 0; d < some; d++) for (int n = 0; n < sites.Length; n++)
                        {
                            int c = signal[d].Of, m = tables[sites[n].Type].Waves.Length; var target = x.W[c][s][n]; var sum = work.Sum[d][n]; double f = signal[d].Sign * scale * share[Math.Min(d, nd)] / x.Count[s]; lock (target) for (int i = 0; i < target.Length; i++) target[i] += sum[i] * (float)f;
                            if (guide != null) for (int e = 0; e < x.Exits.Length; e++) if (s < x.Exits[e].Layers) x.Trial[c][e][run] += f * Product(sum.AsSpan(0, m * m), guide[x.Exits[e].Layers - 1 - s][n], m);
                        }
                }
                long t1 = Stopwatch.GetTimestamp(); Interlocked.Add(ref tSample, t1 - t0); if (Interlocked.Increment(ref done) is var n1 && report != null && n1 * 200 / all != (n1 - 1) * 200 / all) report((double)n1 / all);
                if (s + 1 == x.Reach[run]) break;
                float* tile = trans; long column = 2L * p1 * w; for (int jb = 0; jb < N2 / w; jb++) for (int c = 0; c < Cells1; c++, tile += column) Buffer.MemoryCopy(far.P + l * unit + jb % (p2 / w) * column, tile, column * sizeof(float), column * sizeof(float)); // 裾の透過を超格子へ写す
                Vibrate(trans, l, ref random);
                long t2 = Stopwatch.GetTimestamp(); Interlocked.Add(ref tTrans, t2 - t1); bool next = batches[LayerAt(last, s + 1)].Length > 0;
                for (int d = 0; d < nw; d++)
                {
                    var source = d >= nd && density[d - nd][l] != null ? new NoiseSource(noise.P + ((d - nd) * layers + l) * unit / 2, p1, p2 / w, SplitMix.Hash((signs ^ signal[d].Mark) + (uint)s)) : default;
                    fft.Step(waves + d * size, trans, step + (Math.Min(d, nd) * gaps.Count + stepOf[l]) * size, next ? reading + d * size : null, work.Spectrum.P, work.Spectrum2.P, work.Scratch.P, source);
                }
                Interlocked.Add(ref tProp, Stopwatch.GetTimestamp() - t2);
            }
        }
    }

    /// <summary>261225Cl 追加: 値の入っていない表 W だけを用意する (<see cref="StemLadder"/> が、乱数を使わずに埋める)</summary>
    /// <param name="signals">検出器の環と電離の殻の数</param>
    /// <param name="exits">出口の位置と、その試料の入口の層 (261226Cl 入口を追加。表の深さは、出口から入口まで)</param>
    public StemExitWaves(StemStack stack, StemSiteTable[] tables, StemSiteSettings settings, int signals, (int Layers, int Entry)[] exits)
    {
        (Stack, Tables, Settings, samplers, batches, fft) = (stack, tables, settings, [.. tables.Select(t => new Sampler(t))], [], null!); int layers = stack.Layers.Length; Surfaces = new Surface?[layers];
        foreach (var g in exits.GroupBy(x => (x.Layers - 1) % layers)) Surfaces[g.Key] = new([.. g.Select(x => (x.Layers - x.Entry, 1)).Distinct()], signals, s => [.. stack.Layers[(((g.Key - s) % layers) + layers) % layers].Sites.Select(x => new float[tables[x.Type].Waves.Length * tables[x.Type].Waves.Length])]);
    }

    /// <summary>層 layer の席ごとの、詰めたエルミート行列 (W か、入射の波の密度行列) を、対称操作で平均する。
    /// 操作 g (向き θ を回転なら θ + φ、鏡映なら φ − θ へ移す) で席 j が j′ へ移るとき、M_j[μν] = e^{i(m′_μ − m′_ν)φ} M_j′[μ′ν′] (m′ は、回転なら m、鏡映なら −m。μ′ は動径の関数が同じで角運動量が m′ の基底)</summary>
    public static float[][] Average(StemStack stack, StemSiteTable[] tables, StemStack.Operation[] operations, int layer, float[][] matrices) => [.. stack.Layers[layer].Sites.Select((site, j) =>
    {
        var table = tables[site.Type]; int m = table.Waves.Length; int[] mirrored = table.Mirrored(); var sum = new double[m * m];
        foreach (var g in operations)
        {
            var f = matrices[g.Map[layer][j]]; int[] to = g.Mirror ? mirrored : [.. Enumerable.Range(0, m)]; Complex[] turn = [.. to.Select(x => Complex.FromPolarCoordinates(1, table.Waves[x].M * g.Angle))];
            for (int mu = 0; mu < m; mu++) for (int nu = mu; nu < m; nu++)
                {
                    int a = to[mu], b = to[nu]; var v = (a <= b ? new Complex(f[a * m + b], a < b ? f[b * m + a] : 0) : new Complex(f[b * m + a], -f[a * m + b])) * turn[mu] * Complex.Conjugate(turn[nu]); sum[mu * m + nu] += v.Real; if (nu > mu) sum[nu * m + mu] += v.Imaginary;
                }
        }
        return sum.Select(x => (float)(x / operations.Length)).ToArray();
    })];

    static int Lcm(int a, int b) => a / (int)IntegerLattice.ExtGcd(a, b).Gcd * b;

    /// <summary>超格子の大きさ: 幅が <see cref="StemSiteSettings.SuperWidth"/> 以上で、同じ種類の原子の数が 8 (まとめて読む数) の倍数に近く、なるべく小さいもの。
    /// 射影しない長さで決めるので、傾きを変えても (同じ面を使う間は) 変わらない</summary>
    static (int, int) ChooseCells(StemStack stack, StemSiteSettings settings)
    {
        int[] candidates = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 15, 16, 20, 24, 30, 32]; double best = double.PositiveInfinity, min = settings.SuperWidth * (1 - 1e-6); var pick = (32, 32); const int lanes = 8; double unit = stack.Area / Math.Cos(stack.Tilt);
        foreach (int c1 in candidates) foreach (int c2 in candidates)
            {
                if (c1 * stack.Width.Across1 < min || c2 * stack.Width.Across2 < min) continue;
                double atoms = 0, slots = 0; foreach (var layer in stack.Layers) foreach (var g in layer.Sites.GroupBy(s => s.Type)) { int n = g.Count() * c1 * c2; atoms += n; slots += (n + lanes - 1) / lanes * lanes; }
                double area = c1 * c2 * unit, cost = (1 + slots / atoms) * (1 + 0.15 * area); // 伝播と読み取りの手間 (面積あたり) を同じくらいとみなし、大きな超格子はキャッシュからあふれる分だけ不利とする
                if (cost < best - 1e-9) (best, pick) = (cost, (c1, c2));
            }
        return pick;
    }

    /// <summary>ビームに沿った厚さ (nm) の試料に要る回数: 読み取る面積が <see cref="StemSiteSettings.SampleArea"/>、体積が <see cref="StemSiteSettings.SampleVolume"/> 以上になるように決める (8 の倍数)</summary>
    public static int RunCount(StemStack stack, StemSiteSettings settings, double thickness)
    {
        var (c1, c2) = ChooseCells(stack, settings); return Math.Clamp((int)Math.Ceiling(Math.Max(settings.SampleArea, settings.SampleVolume / Math.Max(thickness, 1e-3)) / (stack.Area * c1 * c2) / 8) * 8, 8, 512);
    }

    /// <summary>層ごとに、同じ種類の席の原子を SIMD の幅ずつまとめ、節点の位置とまわりの透過の表を作る</summary>
    Batch[][] MakeBatches(ParallelOptions options)
    {
        int w = PlaneFft.W, nb = N2 / w; double det = e1.X * e2.Y - e1.Y * e2.X; var result = new Batch[Stack.Layers.Length][];
        for (int l = 0; l < result.Length; l++)
        {
            var sites = Stack.Layers[l].Sites; var points = new Points[sites.Length]; int layer = l;
            Parallel.For(0, sites.Length, options, n =>
            {
                var site = sites[n]; var s = samplers[site.Type]; var p = points[n] = new(s.Nodes); var row = new int[s.Nodes]; var column = new int[s.Nodes]; int rLo = int.MaxValue, cLo = int.MaxValue;
                for (int k = 0; k < s.Nodes; k++)
                {
                    double x = site.X + s.X[k], y = site.Y + s.Y[k], u = (x * e2.Y - y * e2.X) / det, v = (e1.X * y - e1.Y * x) / det, fu = Math.Floor(u), fv = Math.Floor(v);
                    row[k] = (int)fu - (GridReader.Points / 2 - 1); column[k] = (int)fv - (GridReader.Points / 2 - 1); p.U[k] = (ushort)Math.Round((u - fu) * GridReader.Steps); p.V[k] = (ushort)Math.Round((v - fv) * GridReader.Steps); rLo = Math.Min(rLo, row[k]); cLo = Math.Min(cLo, column[k]);
                }
                p.Row = rLo; p.Block = (int)Math.Floor((double)cLo / w); int stride = Columns(s); for (int k = 0; k < s.Nodes; k++) p.At[k] = (row[k] - rLo) * stride + column[k] - p.Block * w;
                p.Around = Around(layer, n);
            });
            var list = new List<Batch>(); int p1 = N1 / Cells1, b2 = nb / Cells2;
            foreach (var g in sites.Select((s, n) => (s.Type, n)).Where(x => samplers[x.Type].K > 0).GroupBy(x => x.Type)) // 振動も無秩序も無い席は散らさない
                foreach (var (part, first) in g.SelectMany(x => Enumerable.Range(0, copies).Select(c => (x.n, c))).Chunk(8).SelectMany(x => x.Chunk(w).Select((y, i) => (y, i == 0))))
                {
                    var b = new Batch(g.Key, part.Length, first); int nodes = samplers[g.Key].Nodes; b.Around = new(2L * nodes * w);
                    for (int lane = 0; lane < part.Length; lane++)
                    {
                        var (n, c) = part[lane]; var p = points[n]; b.Site[lane] = n; b.Points[lane] = p; b.Row[lane] = (((p.Row + c / Cells2 * p1) % N1) + N1) % N1; b.Block[lane] = (((p.Block + c % Cells2 * b2) % nb) + nb) % nb;
                        for (int k = 0; k < nodes; k++) { b.Around.P[2L * k * w + lane] = (float)p.Around[k].Real; b.Around.P[(2L * k + 1) * w + lane] = (float)p.Around[k].Imaginary; }
                    }
                    list.Add(b);
                }
            result[l] = [.. list];
        }
        return result;
    }
    /// <summary>原子のまわりを写す小さな配列の、行の数と 1 行の長さ</summary>
    int Rows(Sampler s) => (int)Math.Ceiling(2 * s.Table.Radius * Math.Sqrt(e2.X * e2.X + e2.Y * e2.Y) / Math.Abs(e1.X * e2.Y - e1.Y * e2.X)) + GridReader.Points + 1;
    int Columns(Sampler s) { int w = PlaneFft.W; return ((int)Math.Ceiling(2 * s.Table.Radius * Math.Sqrt(e1.X * e1.X + e1.Y * e1.Y) / Math.Abs(e1.X * e2.Y - e1.Y * e2.X)) + 2 + 8 + w - 1 + w - 1) / w * w; }

    /// <summary>席 n の節点での、裾の透過 × 隣の原子の芯の平均の透過</summary>
    /// <param name="joined">層をまとめた積み重ね (<see cref="StemStack.Merge"/>)。l と n は、その中の番号</param>
    internal Complex[] Around(int l, int n, StemStack? joined = null)
    {
        var Stack = joined ?? this.Stack;
        var site = Stack.Layers[l].Sites[n]; var sampler = samplers[site.Type]; var result = new Complex[sampler.Nodes];
        // 隣の芯の平均の透過 1 + ⟨τ⟩(r) (異方性の隣は、向きの平均で代用する。芯の重なりは小さい)
        var near = new List<(double X, double Y, Complex[] Mean)>(); double l1 = Math.Sqrt(Stack.A1.X * Stack.A1.X + Stack.A1.Y * Stack.A1.Y), l2 = Math.Sqrt(Stack.A2.X * Stack.A2.X + Stack.A2.Y * Stack.A2.Y);
        foreach (var (other, index) in Stack.Layers[l].Sites.Select((s, i) => (s, i)))
        {
            if (other.Parent >= 0) continue; var mean = Tables[other.Type].MeanCore; double reach = sampler.Table.Radius + (mean.Length - 1) * StemSiteTable.MeanStep, bx = other.X - site.X, by = other.Y - site.Y; int m1 = (int)Math.Ceiling(reach * l2 / Stack.Area) + 1, m2 = (int)Math.Ceiling(reach * l1 / Stack.Area) + 1;
            int o1 = -(int)Math.Round((bx * Stack.A2.Y - by * Stack.A2.X) / Stack.Area), o2 = -(int)Math.Round((Stack.A1.X * by - Stack.A1.Y * bx) / Stack.Area);
            for (int i = o1 - m1; i <= o1 + m1; i++) for (int j = o2 - m2; j <= o2 + m2; j++)
                {
                    if ((index == n || index == site.Parent) && i == 0 && j == 0) continue;
                    double x = bx + i * Stack.A1.X + j * Stack.A2.X, y = by + i * Stack.A1.Y + j * Stack.A2.Y; if (x * x + y * y < reach * reach) near.Add((x, y, mean));
                }
        }
        for (int k = 0; k < result.Length; k++)
        {
            double x = sampler.X[k], y = sampler.Y[k]; var t = Complex.Exp(Complex.ImaginaryOne * Stack.FarSum(Tables, l, site.X + x, site.Y + y));
            foreach (var (nx, ny, mean) in near) { double r = Math.Sqrt((x - nx) * (x - nx) + (y - ny) * (y - ny)) / StemSiteTable.MeanStep; int i = (int)r; if (i + 1 < mean.Length) t *= 1 + mean[i] + (r - i) * (mean[i + 1] - mean[i]); }
            result[k] = t;
        }
        return result;
    }

    /// <summary>tr(Wρ) (どちらも、詰めたエルミート行列)</summary>
    static double Product(ReadOnlySpan<float> a, ReadOnlySpan<float> b, int m)
    {
        double diagonal = 0; for (int i = 0; i < m; i++) diagonal += (double)a[i * m + i] * b[i * m + i];
        var x = MemoryMarshal.Cast<float, Vector<float>>(a); var y = MemoryMarshal.Cast<float, Vector<float>>(b[..a.Length]); Vector<float> sum = default; for (int i = 0; i < x.Length; i++) sum = Vector.FusedMultiplyAdd(x[i], y[i], sum);
        double dot = Vector.Sum(sum); for (int i = x.Length * Vector<float>.Count; i < a.Length; i++) dot += (double)a[i] * b[i];
        return 2 * dot - diagonal;
    }

    /// <summary>層 l の原子を 1 つずつ熱振動でずらして (混じった席は占める原子を選んで)、芯の透過 1 + τ を掛ける</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    void Vibrate(float* t, int l, ref SplitMix random)
    {
        int w = PlaneFft.W, nb = N2 / w; double det = e1.X * e2.Y - e1.Y * e2.X; float* lane = stackalloc float[2 * w]; for (int n = 0; n < w; n++) { lane[n] = (float)(n * e2.X); lane[w + n] = (float)(n * e2.Y); }
        foreach (var site in Stack.Layers[l].Sites)
        {
            var table = Tables[site.Type]; double radius = table.TauRadius, r1 = radius * Math.Sqrt(e2.X * e2.X + e2.Y * e2.Y) / Math.Abs(det), r2 = radius * Math.Sqrt(e1.X * e1.X + e1.Y * e1.Y) / Math.Abs(det); // 半径 radius の円の、格子の座標での半幅
            for (int c1 = 0; c1 < Cells1; c1++) for (int c2 = 0; c2 < Cells2; c2++)
                {
                    double pick = random.NextDouble(); int a = 0; while (a < table.Occupants.Length && (pick -= table.Occupants[a].Fraction) >= 0) a++;
                    var (n1, n2) = random.NextGaussians(); if (a == table.Occupants.Length) if (table.Vacancy > 0) continue; else a--; // 空席 (無いはずなのにここへ来るのは丸めのせいなので、最後の原子)
                    var o = table.Occupants[a]; var (xx, yx, yy) = o.Amplitude;
                    double x = site.X + o.X + c1 * Stack.A1.X + c2 * Stack.A2.X + xx * n1, y = site.Y + o.Y + c1 * Stack.A1.Y + c2 * Stack.A2.Y + yx * n1 + yy * n2, u = (x * e2.Y - y * e2.X) / det, v = (e1.X * y - e1.Y * x) / det; u -= N1 * Math.Floor(u / N1); v -= N2 * Math.Floor(v / N2); // 超格子の中へ (大きく傾いた長い周期の結晶では、層のずれが超格子の幅を何倍も超える)
                    int iLo = (int)Math.Ceiling(u - r1), iHi = (int)Math.Floor(u + r1), bLo = (int)Math.Floor(Math.Ceiling(v - r2) / w), bHi = (int)Math.Floor(Math.Floor(v + r2) / w);
                    fixed (float* tau = table.TauSingle[a])
                        for (int b = bLo; b <= bHi; b++) Patch(t + 2L * (((b % nb) + nb) % nb) * N1 * w, iLo, iHi, (iLo - u) * e1.X + (b * w - v) * e2.X, (iLo - u) * e1.Y + (b * w - v) * e2.Y, lane, (float)radius, tau, table.TauSingle[a].Length / 2);
                }
        }
    }

    /// <summary>束の iLo〜iHi 行に 1 + τ(r) を掛ける。(px, py) = 最初の行・束の先頭の列の、原子からの位置</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    void Patch(float* block, int iLo, int iHi, double px, double py, float* lane, float radius, float* tau, int length)
    {
        int w = PlaneFft.W; float inverse = (float)(1 / StemSiteTable.TauStep), limit = radius * radius; int last = length - 2;
        if (w == 8 && Avx2.IsSupported && Fma.IsSupported)
        {
            var lx = Vector256.Load(lane); var ly = Vector256.Load(lane + 8); var one = Vector256.Create(1f); var inv = Vector256.Create(inverse); var top = Vector256.Create(last); var r2Max = Vector256.Create(limit);
            for (int i = iLo; i <= iHi; i++)
            {
                double d = i - iLo; var x = lx + Vector256.Create((float)(px + d * e1.X)); var y = ly + Vector256.Create((float)(py + d * e1.Y)); var r2 = Fma.MultiplyAdd(x, x, y * y); if (!Vector256.LessThanAny(r2, r2Max)) continue;
                var r = Avx.Sqrt(r2) * inv; var n = Avx2.Min(Avx.ConvertToVector256Int32WithTruncation(r), top); r = Vector256.Min(r - Avx.ConvertToVector256Single(n), one); n = Avx2.ShiftLeftLogical(n, 1); // 表の終わりは 0 なので、円の外は 1 を掛けることになる
                Vector256<float> a0 = Avx2.GatherVector256(tau, n, 4), b0 = Avx2.GatherVector256(tau + 1, n, 4), a1 = Avx2.GatherVector256(tau + 2, n, 4), b1 = Avx2.GatherVector256(tau + 3, n, 4), re = one + Fma.MultiplyAdd(r, a1 - a0, a0), im = Fma.MultiplyAdd(r, b1 - b0, b0);
                float* at = block + 16L * (i < 0 ? i + N1 : i >= N1 ? i - N1 : i); var p = Vector256.Load(at); var q = Vector256.Load(at + 8); Vector256.Store(Fma.MultiplySubtract(p, re, q * im), at); Vector256.Store(Fma.MultiplyAdd(p, im, q * re), at + 8);
            }
            return;
        }
        for (int i = iLo; i <= iHi; i++)
        {
            float x0 = (float)(px + (i - iLo) * e1.X), y0 = (float)(py + (i - iLo) * e1.Y); float* at = block + 2L * w * (i < 0 ? i + N1 : i >= N1 ? i - N1 : i);
            for (int n = 0; n < w; n++)
            {
                float x = x0 + lane[n], y = y0 + lane[w + n], r2 = x * x + y * y; if (r2 >= limit) continue;
                float r = MathF.Sqrt(r2) * inverse; int k = (int)r; if (k > last) continue; r -= k;
                float re = 1 + tau[2 * k] + r * (tau[2 * k + 2] - tau[2 * k]), im = tau[2 * k + 1] + r * (tau[2 * k + 3] - tau[2 * k + 1]), p = at[n], q = at[n + w]; at[n] = p * re - q * im; at[n + w] = p * im + q * re;
            }
        }
    }

    /// <summary>1 つの計算の列が使う作業場所</summary>
    sealed class Work : IDisposable
    {
        readonly StemExitWaves o; readonly NativeBuffer<float> patch, nodes, folded, coefficient, harmonic, pair;
        /// <summary>透過関数、FFT 用の 3 つ、方向の組ごと・間隔ごとの伝播の位相、逆向きの波、それを読むための波</summary>
        public readonly NativeBuffer<float> Transmission, Spectrum, Spectrum2, Scratch, Step, Waves, Reading;
        /// <summary>波ごと・席ごとの和 (<see cref="Add"/>)、方向の組ごと・席の種類ごとの、節点での e^{2πi offset·r} [節点][実部, 虚部]</summary>
        public readonly float[][][] Sum, Turn;
        /// <summary>次の読み取りで使う変位の点の番号</summary>
        public readonly int[] Points;
        public Work(StemExitWaves owner, int waves, int sets, int gaps)
        {
            o = owner; int w = PlaneFft.W; var s = o.samplers; long size = o.fft.Size; (Transmission, Spectrum, Spectrum2, Scratch, Step, Waves, Reading) = (new(size), new(size), new(size), new(2L * Math.Max(o.N1, o.N2) * w), new(sets * gaps * size), new(waves * size), new(waves * size));
            Sum = [.. Enumerable.Range(0, waves).Select(_ => Enumerable.Range(0, o.Stack.Layers.Max(l => l.Sites.Length)).Select(_ => new float[s.Max(x => x.M * x.M)]).ToArray())]; Turn = [.. Enumerable.Range(0, sets).Select(_ => s.Select(x => new float[2 * x.Nodes]).ToArray())]; Points = new int[s.Max(x => x.K)]; patch = new(2L * s.Max(o.Rows) * s.Max(o.Columns)); nodes = new(2L * w * s.Max(x => x.Nodes)); folded = new(8L * w * s.Max(x => x.RingSize.Max() / 4 + 1));
            coefficient = new(2L * w * s.Max(x => (long)x.K * (x.M + 1))); harmonic = new(4L * w * s.Max(x => (long)x.Rings * 2 * x.Pairs)); pair = new(2L * w * s.Max(x => (long)(x.M + 1) * (x.M + 1)));
        }
        public void Dispose() { foreach (var x in new[] { Transmission, Spectrum, Spectrum2, Scratch, Step, Waves, Reading }) x.Dispose(); patch.Dispose(); nodes.Dispose(); folded.Dispose(); coefficient.Dispose(); harmonic.Dispose(); pair.Dispose(); }

        /// <summary>束の原子のまわりの z を読み取り、P_μν = Σ_k v*_{kμ} v_{kν} (μ ≤ ν、原子ごと。k は <see cref="Points"/>) を pair に作る。v_{kμ} = ∫ z·(まわりの透過)·φ_k·b_μ。z は、turns (<see cref="Turn"/>) を掛けて完全な波にする (原子の位置での位相は、どの v にも共通なので要らない)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public void Read(Batch b, float* z, float[] turns)
        {
            var s = o.samplers[b.Type]; int w = PlaneFft.W; var node = (Vector<float>*)nodes.P;
            int rows = o.Rows(s), columns = o.Columns(s), blocks = columns / w, nb = o.N2 / w; long imaginary = (long)rows * columns; if (b.Lanes < w) nodes.Clear();
            for (int lane = 0; lane < b.Lanes; lane++)
            {
                for (int c = 0; c < blocks; c++) // 原子のまわりを、行の並びの小さな配列へ写す
                {
                    float* source = z + 2L * ((b.Block[lane] + c) % nb) * o.N1 * w, target = patch.P + c * w; int i = b.Row[lane];
                    for (int r = 0; r < rows; r++) { var a = (Vector<float>*)(source + 2L * i * w); *(Vector<float>*)target = a[0]; *(Vector<float>*)(target + imaginary) = a[1]; target += columns; if (++i == o.N1) i = 0; }
                }
                Interpolate(b.Points[lane], s.Nodes, columns, imaginary, nodes.P + lane);
            }
            fixed (float* turn = turns)
            {
                var around = (Vector<float>*)b.Around.P;
                for (int k = 0; k < s.Nodes; k++) { Vector<float> re = node[2 * k], im = node[2 * k + 1], c = new(turn[2 * k]), d = new(turn[2 * k + 1]), ar = around[2 * k], ai = around[2 * k + 1], br = Vector.FusedMultiplyAdd(ar, c, -(ai * d)), bi = Vector.FusedMultiplyAdd(ar, d, ai * c); node[2 * k] = Vector.FusedMultiplyAdd(re, br, -(im * bi)); node[2 * k + 1] = Vector.FusedMultiplyAdd(re, bi, im * br); }
            }
            Collect(s);
        }

        /// <summary>節点の値 z から、P_μν = Σ_k v*_{kμ} v_{kν} (μ ≤ ν)、v_{kμ} = ∫ z δτ_k b_μ を作る。
        /// 環ごとに Σ_j z_j δτ_kj e^{imθ_j} = C_m + iS_m を求め (向きを θ・π − θ・π + θ・−θ の 4 点ずつ折りたたみ、±m を一緒に扱う)、動径の関数を掛けて足す</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        void Collect(Sampler s)
        {
            int rings = s.Rings, K = s.K, pairs = s.Pairs; var node = (Vector<float>*)nodes.P; var v = (Vector<float>*)coefficient.P; var h = (Vector<float>*)harmonic.P; var y = (Vector<float>*)folded.P;
            fixed (float* field = s.Table.Field, radial = s.Radial, turn = s.Turn)
                for (int k = 0; k < K; k++)
                {
                    float* p = field + 2L * Points[k] * s.Nodes;
                    for (int i = 0; i < rings; i++)
                    {
                        int first = s.RingStart[i], quarter = s.RingSize[i] / 4; Fold(node + 2 * first, p + 2 * first, quarter, y);
                        for (int a = 0; a < pairs; a++) Harmonics(y, turn + s.TurnStart[i] + 4 * a * (quarter + 1), quarter, h + 4 * (2 * a * rings + i), h + 4 * ((2 * a + 1) * rings + i));
                    }
                    foreach (var (m, minus, plus, count, r) in s.Groups) Project(h + 4 * m * rings, radial + r * rings, rings, count, v + 2 * (minus * K + k), v + 2 * (plus * K + k), K);
                }
            Product(v, K, s.M, (Vector<float>*)pair.P);
        }

        /// <summary>環の値 y_j = z_j c_j を 4 点ずつ折りたたむ: P = y(θ) + y(−θ)、Q = y(π − θ) + y(π + θ)、U = y(θ) − y(−θ)、V = y(π + θ) − y(π − θ) から、[P + Q, U + V, P − Q, U − V] (それぞれ実部と虚部)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static void Fold(Vector<float>* z, float* c, int quarter, Vector<float>* y)
        {
            int half = 2 * quarter;
            for (int j = 0; j <= quarter; j++, y += 8)
            {
                int j1 = half - j, j2 = half + j, j3 = j == 0 ? 0 : 2 * half - j;
                Vector<float> re = z[2 * j], im = z[2 * j + 1], pr = new(c[2 * j]), pi = new(c[2 * j + 1]), ar = Vector.FusedMultiplyAdd(re, pr, -(im * pi)), ai = Vector.FusedMultiplyAdd(re, pi, im * pr);
                re = z[2 * j3]; im = z[2 * j3 + 1]; pr = new(c[2 * j3]); pi = new(c[2 * j3 + 1]); Vector<float> dr = Vector.FusedMultiplyAdd(re, pr, -(im * pi)), di = Vector.FusedMultiplyAdd(re, pi, im * pr);
                re = z[2 * j1]; im = z[2 * j1 + 1]; pr = new(c[2 * j1]); pi = new(c[2 * j1 + 1]); Vector<float> br = Vector.FusedMultiplyAdd(re, pr, -(im * pi)), bi = Vector.FusedMultiplyAdd(re, pi, im * pr);
                re = z[2 * j2]; im = z[2 * j2 + 1]; pr = new(c[2 * j2]); pi = new(c[2 * j2 + 1]); Vector<float> cr = Vector.FusedMultiplyAdd(re, pr, -(im * pi)), ci = Vector.FusedMultiplyAdd(re, pi, im * pr);
                Vector<float> p = ar + dr, u = ar - dr, q = br + cr, v = cr - br; y[0] = p + q; y[2] = u + v; y[4] = p - q; y[6] = u - v;
                p = ai + di; u = ai - di; q = bi + ci; v = ci - bi; y[1] = p + q; y[3] = u + v; y[5] = p - q; y[7] = u - v;
            }
        }
        /// <summary>折りたたんだ値から、偶数の角運動量と奇数の角運動量の C = Σ y cos mθ と S = Σ y sin mθ (それぞれ実部と虚部)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static void Harmonics(Vector<float>* y, float* t, int quarter, Vector<float>* even, Vector<float>* odd)
        {
            Vector<float> a = default, b = default, c = default, d = default, e = default, f = default, g = default, h = default;
            for (int j = 0; j <= quarter; j++, y += 8, t += 4)
            {
                Vector<float> x = new(t[0]); a = Vector.FusedMultiplyAdd(x, y[0], a); b = Vector.FusedMultiplyAdd(x, y[1], b); x = new(t[1]); c = Vector.FusedMultiplyAdd(x, y[2], c); d = Vector.FusedMultiplyAdd(x, y[3], d);
                x = new(t[2]); e = Vector.FusedMultiplyAdd(x, y[4], e); f = Vector.FusedMultiplyAdd(x, y[5], f); x = new(t[3]); g = Vector.FusedMultiplyAdd(x, y[6], g); h = Vector.FusedMultiplyAdd(x, y[7], h);
            }
            even[0] = a; even[1] = b; even[2] = c; even[3] = d; odd[0] = e; odd[1] = f; odd[2] = g; odd[3] = h;
        }

        /// <summary>v±[n·K] = Σ_i b_n(r_i) (C_i ± iS_i) (n = 0 … count − 1、b は実数)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static void Project(Vector<float>* A, float* b, int rings, int count, Vector<float>* minus, Vector<float>* plus, int K)
        {
            for (int n = 0; n < count; n += 2)
            {
                float* p = b + n * rings, q = n + 1 < count ? p + rings : p; Vector<float> a0 = default, a1 = default, a2 = default, a3 = default, b0 = default, b1 = default, b2 = default, b3 = default;
                for (int i = 0; i < rings; i++)
                {
                    var x = A + 4 * i; Vector<float> f = new(p[i]), g = new(q[i]); a0 = Vector.FusedMultiplyAdd(f, x[0], a0); a1 = Vector.FusedMultiplyAdd(f, x[1], a1); a2 = Vector.FusedMultiplyAdd(f, x[2], a2); a3 = Vector.FusedMultiplyAdd(f, x[3], a3);
                    b0 = Vector.FusedMultiplyAdd(g, x[0], b0); b1 = Vector.FusedMultiplyAdd(g, x[1], b1); b2 = Vector.FusedMultiplyAdd(g, x[2], b2); b3 = Vector.FusedMultiplyAdd(g, x[3], b3);
                }
                long at = 2L * n * K; minus[at] = a0 + a3; minus[at + 1] = a1 - a2; plus[at] = a0 - a3; plus[at + 1] = a1 + a2; if (n + 1 == count) return; // m = 0 では S = 0 で、−m と +m は同じもの
                at += 2L * K; minus[at] = b0 + b3; minus[at + 1] = b1 - b2; plus[at] = b0 - b3; plus[at + 1] = b1 + b2;
            }
        }

        /// <summary>P_ab = Σ_k v*_{ka} v_{kb} (a ≤ b)。2 × 2 ずつまとめて求める</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static void Product(Vector<float>* v, int K, int m, Vector<float>* pair)
        {
            if (m % 2 == 1) new Span<Vector<float>>(v + 2 * m * K, 2 * K).Clear(); int stride = m + 1;
            for (int a = 0; a < m; a += 2) for (int b = a; b < m; b += 2)
                {
                    Vector<float>* p = v + 2 * a * K, p2 = p + 2 * K, q = v + 2 * b * K, q2 = q + 2 * K; Vector<float> r11 = default, i11 = default, r12 = default, i12 = default, r21 = default, i21 = default, r22 = default, i22 = default;
                    for (int k = 0; k < 2 * K; k += 2)
                    {
                        Vector<float> ar = p[k], ai = p[k + 1], br = q[k], bi = q[k + 1], cr = q2[k], ci = q2[k + 1];
                        r11 = Vector.FusedMultiplyAdd(ar, br, r11); i11 = Vector.FusedMultiplyAdd(ar, bi, i11); r12 = Vector.FusedMultiplyAdd(ar, cr, r12); i12 = Vector.FusedMultiplyAdd(ar, ci, i12);
                        r11 = Vector.FusedMultiplyAdd(ai, bi, r11); i11 = Fnma(ai, br, i11); r12 = Vector.FusedMultiplyAdd(ai, ci, r12); i12 = Fnma(ai, cr, i12);
                        ar = p2[k]; ai = p2[k + 1];
                        r21 = Vector.FusedMultiplyAdd(ar, br, r21); i21 = Vector.FusedMultiplyAdd(ar, bi, i21); r22 = Vector.FusedMultiplyAdd(ar, cr, r22); i22 = Vector.FusedMultiplyAdd(ar, ci, i22);
                        r21 = Vector.FusedMultiplyAdd(ai, bi, r21); i21 = Fnma(ai, br, i21); r22 = Vector.FusedMultiplyAdd(ai, ci, r22); i22 = Fnma(ai, cr, i22);
                    }
                    var t = pair + 2 * (a * stride + b); t[0] = r11; t[1] = i11; t[2] = r12; t[3] = i12; t += 2 * stride; t[0] = r21; t[1] = i21; t[2] = r22; t[3] = i22; // a = b の (2, 1) は使わない
                }
        }
        [MethodImpl(MethodImplOptions.AggressiveInlining)] static Vector<float> Fnma(Vector<float> a, Vector<float> b, Vector<float> c) => Vector.FusedMultiplyAdd(-a, b, c);

        /// <summary>sum[席] += P (詰めたエルミート行列)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public void Add(Batch b, float[][] sum)
        {
            int m = o.samplers[b.Type].M, stride = m + 1, w = PlaneFft.W; var p = (Vector<float>*)pair.P; bool same = b.Site.AsSpan().IndexOfAnyExcept(b.Site[0]) < 0;
            if (same)
            {
                var s = sum[b.Site[0]]; for (int i = 0; i < m; i++) for (int j = i; j < m; j++) { var t = p + 2 * (i * stride + j); s[i * m + j] += Vector.Sum(t[0]); if (j > i) s[j * m + i] += Vector.Sum(t[1]); }
                return;
            }
            for (int lane = 0; lane < b.Lanes; lane++) { var s = sum[b.Site[lane]]; for (int i = 0; i < m; i++) for (int j = i; j < m; j++) { float* t = (float*)(p + 2 * (i * stride + j)) + lane; s[i * m + j] += t[0]; if (j > i) s[j * m + i] += t[w]; } }
        }

        /// <summary>写した小さな配列から、極座標の節点の値を補間で読む (<see cref="GridReader"/>)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        void Interpolate(Points p, int count, int stride, long imaginary, float* target)
        {
            int w = PlaneFft.W; const int n = GridReader.Points;
            fixed (float* weight = GridReader.Weight) fixed (int* at = p.At) fixed (ushort* u = p.U, v = p.V)
                if (Vector256.IsHardwareAccelerated)
                    for (int k = 0; k < count; k++)
                    {
                        float* wu = weight + 8 * u[k], re = patch.P + at[k], im = re + imaginary; var f = Vector256.Create(wu[0]); Vector256<float> a = f * Vector256.Load(re), b = f * Vector256.Load(im);
                        for (int i = 1; i < n; i++) { f = Vector256.Create(wu[i]); a = Vector256.FusedMultiplyAdd(f, Vector256.Load(re + i * stride), a); b = Vector256.FusedMultiplyAdd(f, Vector256.Load(im + i * stride), b); }
                        var wv = Vector256.Load(weight + 8 * v[k]); target[2L * k * w] = Vector256.Sum(a * wv); target[(2L * k + 1) * w] = Vector256.Sum(b * wv);
                    }
                else
                    for (int k = 0; k < count; k++)
                    {
                        float* wu = weight + 8 * u[k], wv = weight + 8 * v[k], re = patch.P + at[k], im = re + imaginary; Vector128<float> a0 = default, a1 = default, b0 = default, b1 = default;
                        for (int i = 0; i < n; i++) { var f = Vector128.Create(wu[i]); a0 = Vector128.FusedMultiplyAdd(f, Vector128.Load(re + i * stride), a0); a1 = Vector128.FusedMultiplyAdd(f, Vector128.Load(re + i * stride + 4), a1); b0 = Vector128.FusedMultiplyAdd(f, Vector128.Load(im + i * stride), b0); b1 = Vector128.FusedMultiplyAdd(f, Vector128.Load(im + i * stride + 4), b1); }
                        var v0 = Vector128.Load(wv); var v1 = Vector128.Load(wv + 4); target[2L * k * w] = Vector128.Sum(Vector128.FusedMultiplyAdd(a0, v0, a1 * v1)); target[(2L * k + 1) * w] = Vector128.Sum(Vector128.FusedMultiplyAdd(b0, v0, b1 * v1));
                    }
        }
    }
}

/// <summary>261223Cl 新規: 種を決めると同じ列になる乱数 (SplitMix64)</summary>
internal struct SplitMix(ulong seed)
{
    ulong state = seed;
    public ulong Next() => Hash(state += 0x9E3779B97F4A7C15UL);
    /// <summary>64 ビットの数を、よく混ざった別の数に写す</summary>
    public static ulong Hash(ulong z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL; return z ^ (z >> 31); }
    /// <summary>0 以上 1 未満</summary>
    public static double Unit(ulong z) => (z >> 11) * (1.0 / (1UL << 53));
    public double NextDouble() => Unit(Next());
    /// <summary>標準正規分布の 2 つの数 (Box–Muller)</summary>
    public (double A, double B) NextGaussians() { double r = Math.Sqrt(-2 * Math.Log(1 - NextDouble())), t = 2 * Math.PI * NextDouble(); var (s, c) = Math.SinCos(t); return (r * c, r * s); }
}
