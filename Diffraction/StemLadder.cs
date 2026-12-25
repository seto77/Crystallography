using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading;
using System.Threading.Tasks;
using MathNet.Numerics.Integration;
using MathNet.Numerics.LinearAlgebra;
using VD = System.Numerics.Vector<double>;

namespace Crystallography;

/// <summary>261225Cl 新規: 出口側の表 W (<see cref="StemExitWaves.Surface.W"/>) の計算の細かさ。既定値 (0 = 条件から決める) が製品の設定で、試験で細かい設定と比べるときだけ変える</summary>
internal sealed record StemLadderOptions
{
    /// <summary>源の関数で表さずに、まっすぐ飛ぶとみなす散漫散乱の割合 (結晶全体)</summary>
    public double Drop { get; init; }
    /// <summary>散らされた波を読み取る基底の許容 (いちばん強い席の、特異値の比)</summary>
    public double Reading { get; init; }
    /// <summary>散らされた波の面内の波数の格子が分ける幅 (nm)</summary>
    public double Width { get; init; }
    /// <summary>深さの節の間隔の上限 (nm) と、その間隔が深さの 1/Growth より広くならないようにする係数</summary>
    public double Gap { get; init; }
    public double Growth { get; init; }
    /// <summary>散らされた波の帯域 (nm⁻¹)</summary>
    public double Band { get; init; }
    /// <summary>高さの差がこれ以下の層を 1 つにまとめる (nm)。負なら条件から決める</summary>
    public double Merge { get; init; } = -1;
    /// <summary>対称操作で移り合う席と波数を、1 つだけ解くか</summary>
    public bool Symmetric { get; init; } = true;
}

/// <summary>261225Cl 新規: 熱散漫散乱を受けた電子が検出器に入る割合 (内殻を電離する回数) の表 W を、乱数を使わずに求める。
/// <para>1. 原子 1 つの散漫散乱で出る波を、少数の関数 g_a(r)e^{iMθ} (源の関数) で表す。</para>
/// <para>2. それぞれの関数を、熱振動を平均した結晶の中を出口まで運び (周期の揃った平面波の組 κ + G)、検出器の中での重なり A_ab を取る。これが、その後に散漫散乱を受けない分になる。</para>
/// <para>3. 途中で通る原子ごとに波の成分 C を読み、そこで次の散漫散乱を受ける分を A_ab += Σ C_a† W(残りの厚さ) C_b で足す。W は残りの厚さの短い方から順に決まるので、何回の散漫散乱でも入る。</para>
/// <para>熱振動を原子ごとに独立とする模型 (Einstein) の中では、展開の打ち切り・κ の格子と深さの節の細かさのほかに近似は無い。
/// 源の関数や波の帯域で表せない電子は、平面波として飛び、散漫散乱で角度が変わるとみなして、角度の殻ごとに数える (<see cref="Drift"/>)。</para></summary>
internal static unsafe partial class StemLadder
{
    /// <summary>席の種類ごとの、源の関数 g_a(r)e^{iMθ} (∫|g|² d²r = 1) と、W の読み取りの係数</summary>
    sealed class Species
    {
        /// <summary>源の関数の数、角運動量、符号を変えた相手、動径の関数 [関数][動径]、よく出る強さ</summary>
        public int Count; public int[] M = [], Partner = []; public Complex[][] G = []; public double[] Weight = [];
        /// <summary>入射の波の基底 (Narrow) と、散らされた波の基底 (Wide) での読み取り。Rows は 4 の倍数に詰めた行の数</summary>
        public IReader Narrow = null!, Wide = null!; public int NarrowSize, WideSize, WideRows; public int[] NarrowPartner = [], WidePartner = []; public StemSiteTable.Basis[] NarrowWaves = [], WideWaves = [];
        /// <summary>源の関数で表せない散漫散乱が、それぞれの殻へ入る量の行列 [殻][行列]</summary>
        public float[][] NarrowRest = [], WideRest = [];
        /// <summary>波数 (1 nm⁻¹ おき) の平面波が受ける散漫散乱のうち、読み取りの基底で表せる分の、殻ごとの断面積 [殻][波数] と、表せない分の合計 (nm²)</summary>
        public double[][] Seen = []; public double[] Lost = [];
        /// <summary>読み取りの基底での、散漫散乱の断面積の行列</summary>
        public float[] Total = [];
    }

    #region 源の関数と、読み取りの係数
    /// <summary>源の関数を選び、W の読み取りの係数を作る。源の関数は、全体の角運動量 M ごとの主成分。落とす散漫散乱の合計が、結晶全体の drop 倍になるように、すべての種類に共通の下限で切る</summary>
    /// <param name="target">電離だけのためにも読み取る種類か</param>
    static Species[] Build(StemStack stack, StemSiteTable[] narrow, StemSiteTable[] wide, Emitter?[] emitters, StemSiteSettings set, StemSiteSettings wideSet, (double Inner, double Outer)[] shells, BesselTable bessel, ParallelOptions options, double drop, bool[] target)
    {
        int nt = narrow.Length; var found = new (double[] Value, Matrix<Complex> Vector)[nt][]; // [種類][M]
        for (int t = 0; t < nt; t++)
        {
            if (emitters[t] is not { } e) { found[t] = []; continue; }
            var (nw, ww) = (narrow[t], wide[t]); int nr = nw.R.Length; if (ww.R.Length != nr) throw new InvalidOperationException("The two tables of a site have different radial points.");
            // 入射の波の密度 Σ_μ σ² B_μ(i) B_μ(j) / (Size Size)
            double[] sw = Strength(ww, wideSet, bessel), sn = Strength(nw, set, bessel); double unit = sw.Max() / sn.Max(); int most = ww.Waves.Concat(nw.Waves).Max(x => x.M); var Q = Enumerable.Range(0, most + 1).Select(_ => new double[nr, nr]).ToArray();
            foreach (var (table, strength, scale) in new[] { (ww, sw, 1.0), (nw, sn, unit) }) for (int mu = 0; mu < strength.Length; mu++)
                {
                    var (m, b) = table.Waves[mu]; if (m < 0) continue; double v = Math.Pow(strength[mu] * scale, 2);
                    for (int i = 0; i < nr; i++) for (int j = 0; j < nr; j++) Q[m][i, j] += v * b[i] * b[j] / (table.Size[i] * table.Size[j]);
                }
            var here = found[t] = new (double[], Matrix<Complex>)[e.Top + most + 1];
            Parallel.For(0, here.Length, options, M =>
            {
                var g = Matrix<Complex>.Build.Dense(nr, nr);
                for (int m = -most; m <= most; m++) { int l = Math.Abs(M - m); if (l > e.Top) continue; var (x, y) = (e.E[l], Q[Math.Abs(m)]); for (int i = 0; i < nr; i++) for (int j = 0; j < nr; j++) g[i, j] += x[i, j] * y[i, j]; }
                var evd = g.Evd(Symmetricity.Hermitian); here[M] = ([.. evd.EigenValues.Select(x => x.Real)], evd.EigenVectors);
            });
        }
        int[] sites = [.. Enumerable.Range(0, nt).Select(t => stack.Layers.Sum(l => l.Sites.Count(s => s.Type == t)))];
        var values = found.SelectMany((f, t) => f.SelectMany((x, M) => x.Value.Where(v => v > 0).Select(v => (Value: v, Sum: v * sites[t] * (M == 0 ? 1 : 2))))).OrderBy(x => x.Value).ToArray();
        double rest = drop * values.Sum(x => x.Sum), limit = 0; foreach (var (value, sum) in values) { if ((rest -= sum) < 0) break; limit = value; }
        var result = new Species[nt]; Parallel.For(0, nt, options, t =>
        {
            var x = result[t] = emitters[t] is { } e ? Make(narrow[t], wide[t], e, found[t], limit, set, wideSet, shells, bessel, options) : new();
            if (x.Count == 0 && target[t]) (x.WideSize, x.WideRows, x.WidePartner, x.WideWaves) = (wide[t].Waves.Length, (wide[t].Waves.Length + 3) / 4 * 4, wide[t].Mirrored(), wide[t].Waves);
        });
        return result;
    }

    /// <summary>席の種類 1 つの、源の関数と読み取りの係数</summary>
    static Species Make(StemSiteTable narrow, StemSiteTable wide, Emitter e, (double[] Value, Matrix<Complex> Vector)[] found, double limit, StemSiteSettings set, StemSiteSettings wideSet, (double Inner, double Outer)[] shells, BesselTable bessel, ParallelOptions options)
    {
        double[] r = narrow.R, wr = narrow.WR; int nr = r.Length, high = Enumerable.Range(0, found.Length).LastOrDefault(M => found[M].Value.Any(v => v > limit), -1);
        var species = high < 0 ? new Species { NarrowSize = narrow.Waves.Length } : new Species { NarrowSize = narrow.Waves.Length, WideSize = wide.Waves.Length, WideRows = (wide.Waves.Length + 3) / 4 * 4, NarrowPartner = narrow.Mirrored(), WidePartner = wide.Mirrored(), NarrowWaves = narrow.Waves, WideWaves = wide.Waves };
        // 源の関数 × √(節点の重み) [|M|][番号][動径]、強い順。M = −high 〜 high の順に番号を付ける
        var shape = new Complex[high + 1][][]; for (int M = 0; M <= high; M++) { var (value, vector) = found[M]; shape[M] = [.. Enumerable.Range(0, nr).Where(k => value[k] > limit).OrderByDescending(k => value[k]).Select(k => vector.Column(k).ToArray())]; }
        int Number(int M) => Math.Abs(M) > high ? 0 : shape[Math.Abs(M)].Length;
        var first = new Dictionary<int, int>(); var angular = new List<int>(); var functions = new List<Complex[]>();
        for (int M = -high; M <= high; M++) { first[M] = angular.Count; foreach (var v in shape[Math.Abs(M)]) { angular.Add(M); functions.Add([.. v.Select((x, i) => x / Math.Sqrt(wr[i]))]); } }
        Complex[] Shape(int a) => shape[Math.Abs(angular[a])][a - first[angular[a]]];
        species.Weight = [.. Enumerable.Range(-high, Math.Max(2 * high + 1, 0)).SelectMany(M => found[Math.Abs(M)].Value.Where(v => v > limit).OrderByDescending(v => v))];
        (species.Count, species.M, species.G) = (angular.Count, [.. angular], [.. functions]); species.Partner = [.. angular.Select((M, a) => first[-M] + a - first[M])]; int n = species.Count;

        IReader Reading(StemSiteTable t)
        {
            int size = t.Waves.Length;
            if (!e.Round)
            {
                int rows = (n + 3) / 4 * 4, batches = (size + w - 1) / w; var R = new NativeBuffer<float>[e.Main];
                Parallel.For(0, R.Length, options, v =>
                {
                    var x = R[v] = new NativeBuffer<float>(2L * batches * w * rows);
                    for (int mu = 0; mu < size; mu++) for (int a = 0; a < n; a++)
                        {
                            int l = angular[a] - t.Waves[mu].M; if (Math.Abs(l) > e.Top) continue; Complex s = 0; Complex[] f = e.General[v][l + e.Top], g = Shape(a); double[] b = t.Waves[mu].B; for (int i = 0; i < nr; i++) s += Complex.Conjugate(g[i]) * f[i] * (b[i] / t.Size[i]);
                            float* to = x.P + 2L * w * (mu / w * (long)rows + a) + mu % w; to[0] = (float)s.Real; to[w] = (float)s.Imaginary;
                        }
                });
                return new GeneralReader(size, n, R);
            }
            // 弱いモード (合わせて散漫散乱の ModeTolerance 倍まで) は読まず、自由に飛ぶ分 (Rest) だけに入れる
            static double Power(Complex[] f) => f.Sum(v => v.Real * v.Real + v.Imaginary * v.Imaginary);
            int[] used = [.. e.Radial.Select(x => x.Length)]; double left = ModeTolerance * e.Cross, strongest = e.Radial.SelectMany(x => x).Max(Power); foreach (var (v, l) in e.Radial.SelectMany((x, l) => x.Select(f => (v: Power(f), l))).OrderBy(x => x.v)) { if ((left -= (l == 0 ? 1 : 2) * v) < 0) break; used[l]--; }
            var cache = new Dictionary<(int, int, double[]), Complex[]>(); // (M, l, 動径の関数) → [a · モードの数 + モード]
            Complex[] Factor(int M, int l, double[] b)
            {
                M = Math.Abs(M); l = Math.Abs(l); if (cache.TryGetValue((M, l, b), out var x)) return x; var list = e.Radial[l].AsSpan(0, used[l]); x = new Complex[shape[M].Length * list.Length];
                for (int a = 0; a < shape[M].Length; a++) for (int k = 0; k < list.Length; k++) { Complex s = 0; for (int i = 0; i < nr; i++) s += Complex.Conjugate(shape[M][a][i]) * list[k][i] * (b[i] / t.Size[i]); x[k * shape[M].Length + a] = s; }
                return cache[(M, l, b)] = x;
            }
            var single = new Dictionary<Complex[], (float[] Re, float[] Im)>(ReferenceEqualityComparer.Instance);
            return new RoundReader(size, [.. Enumerable.Range(-e.Top, 2 * e.Top + 1).Select(l => t.Waves.Select(b =>
            {
                int modes = used[Math.Abs(l)], M = l + b.M, many = Number(M); if (modes == 0 || many == 0) return null; var x = Factor(M, l, b.B); if (x.Max(v => v.Magnitude) is var big && big * big < 1e-12 * strongest) return null;
                if (!single.TryGetValue(x, out var y)) single[x] = y = ([.. x.Select(v => (float)v.Real)], [.. x.Select(v => (float)v.Imaginary)]); return new RoundReader.Factor(first[M], many, modes, y.Re, y.Im);
            }).ToArray())]);
        }
        if (n > 0) (species.Narrow, species.Wide) = (Reading(narrow), Reading(wide));

        // 源の関数で表せない分: 自由に飛ぶときに各々の殻に入る量の、すべてのモードでの値と、源の関数での値の差
        int nw = species.WideSize, pad = (n + w - 1) / w * w, orders = Math.Max(high, e.Top + narrow.Waves.Concat(wide.Waves).Max(x => x.M)); var K = new Matrix<double>[shells.Length][]; // [殻][M]
        for (int d = 0; d < shells.Length; d++)
        {
            int panels = Math.Max(1, (int)Math.Ceiling((shells[d].Outer - shells[d].Inner) / 3)); double width = (shells[d].Outer - shells[d].Inner) / panels, from = shells[d].Inner; var kernel = K[d] = new Matrix<double>[orders + 1];
            var points = Enumerable.Range(0, panels).SelectMany(x => { var rule = new GaussLegendreRule(from + x * width, from + (x + 1) * width, 8); return rule.Abscissas.Zip(rule.Weights); }).ToArray();
            Parallel.For(0, orders + 1, options, M => { var h = Matrix<double>.Build.Dense(nr, points.Length, (i, k) => bessel[M, TwoPi * points[k].First * r[i]] * Math.Sqrt(wr[i] * TwoPi * points[k].First * points[k].Second)); kernel[M] = h.TransposeAndMultiply(h); });
        }
        static float[][] Outside(float[][] x) { foreach (var y in x[..^1]) for (int i = 0; i < y.Length; i++) x[^1][i] -= y[i]; return x; } // 最後は、殻の外 (帯域より高い角) へ散らされた分
        if (n == 0) { species.NarrowRest = Outside(Free([narrow], e, [.. K, null], options)[0]); return species; }
        var all = Free([narrow, wide], e, [.. K, null], options); species.Total = all[1][^1];

        // 波数 q の平面波が受ける散漫散乱のうち、読み取りの基底で表せる分: 出た波がすべて数えられるときの W で測る
        double[] Seen(float[] W)
        {
            var got = new double[(int)set.Band + 3];
            Parallel.For(0, got.Length, options, k =>
            {
                var c = new double[nw]; for (int mu = 0; mu < nw; mu++) { var (m, b) = wide.Waves[mu]; for (int i = 0; i < nr; i++) c[mu] += bessel[Math.Abs(m), TwoPi * k * r[i]] * wide.Size[i] * wr[i] * b[i]; }
                double sum = 0; for (int i = 0; i < nw; i++) for (int j = 0; j < nw; j++) if (wide.Waves[i].M == wide.Waves[j].M) sum += c[i] * c[j] * Get(W, nw, i, j).Re; got[k] = sum;
            });
            return got;
        }
        species.Seen = [.. all[1][..^1].Select(Seen)]; species.Lost = [.. Seen(species.Total).Select(x => e.Cross + e.Beyond - x)];

        // 源の関数どうしの、殻ごとの重なり
        NativeBuffer<float> Gram(Matrix<double>[] kernel)
        {
            var to = new NativeBuffer<float>(2L * pad * pad); var side = new Complex[n][];
            Parallel.For(0, n, options, b => { var x = side[b] = new Complex[nr]; var (v, k) = (Shape(b), kernel[Math.Abs(angular[b])]); for (int i = 0; i < nr; i++) { Complex s = 0; for (int j = 0; j < nr; j++) s += k[i, j] * v[j]; x[i] = s; } });
            for (int b = 0; b < n; b++) for (int a = b / w * w; a < n; a++) if (angular[a] == angular[b]) { Complex s = 0; var v = Shape(a); for (int i = 0; i < nr; i++) s += Complex.Conjugate(v[i]) * side[b][i]; to.P[(long)b * pad + a] = (float)s.Real; to.P[(long)pad * pad + (long)b * pad + a] = (float)s.Imaginary; }
            return to;
        }
        bool[] inside = [.. shells.Select(x => x.Outer <= wideSet.WaveBand + 1e-6)]; // 運ぶ波の帯域の中の殻
        NativeBuffer<float>[] grams = [.. K.Select((k, d) => inside[d] ? Gram(k) : new NativeBuffer<float>(2L * pad * pad)), Gram([.. Enumerable.Range(0, orders + 1).Select(M => K.Where((_, d) => inside[d]).Select(k => k[M]).Aggregate((a, b) => a + b))])]; // 最後は、帯域の中の合計
        try
        {
            (nint, nint)[] list = [.. grams.Select(x => ((nint)x.P, (nint)(x.P + (long)pad * pad)))];
            float[][] Rest(StemSiteTable t, float[][] every, IReader reader)
            {
                var got = reader.Read(list, n, options.MaxDegreeOfParallelism); int size = t.Waves.Length; if (e.Round) foreach (var x in got) for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++) if (t.Waves[mu].M != t.Waves[nu].M) Put(x, size, mu, nu, 0, 0);
                return Outside([.. every.Select((x, d) => x.Zip(got[d], (a, b) => a - b).ToArray())]);
            }
            species.NarrowRest = Rest(narrow, all[0], species.Narrow); species.WideRest = Rest(wide, all[1], species.Wide);
        }
        finally { foreach (var x in grams) x.Dispose(); }
        return species;
    }

    /// <summary>すべてのモードが自由に飛ぶときの W [表][核] (席のまわりの平均)。kernels は殻ごと・M ごとの核 (null なら、すべての角)。原子の側の量は表によらないので、まとめて 1 回だけ計算する</summary>
    static float[][][] Free(StemSiteTable[] ts, Emitter e, Matrix<double>[]?[] kernels, ParallelOptions options)
    {
        int nr = ts[0].R.Length, top = e.Top; var result = ts.Select(t => kernels.Select(_ => new float[2 * ((t.Waves.Length + 3) / 4 * 4) * t.Waves.Length]).ToArray()).ToArray();
        double[][][] b = [.. ts.Select(t => t.Waves.Select(x => x.B.Select((v, i) => v / t.Size[i]).ToArray()).ToArray())], flat = [.. kernels.Select(k => k?.Select(x => x.AsColumnMajorArray()).ToArray() ?? [])]; // 空の flat は、すべての角
        static void Weigh(double[] k, double[] xr, double[] xi, double[] yr, double[] yi)
        {
            int n = VD.Count, i = 0; for (; i + n <= k.Length; i += n) { VD v = new(k, i); Vector.FusedMultiplyAdd(v, new(xr, i), new(yr, i)).CopyTo(yr, i); Vector.FusedMultiplyAdd(v, new(xi, i), new(yi, i)).CopyTo(yi, i); }
            for (; i < k.Length; i++) { yr[i] += k[i] * xr[i]; yi[i] += k[i] * xi[i]; }
        }
        Complex[] Side(double[] gr, double[] gi, double[] b) { var side = new Complex[nr]; for (int j = 0; j < nr; j++) { double v = b[j]; for (int i = 0; i < nr; i++) side[i] += new Complex(gr[j * nr + i] * v, gi[j * nr + i] * v); } return side; }

        if (!e.Round) // 等方でない席: 角の成分 l と l' = l − δ の相関 C_l(i, j) = Σ_モード f_l(i)* f_l'(j) から、M' − M = δ の組もすべて作る
        {
            int count = 2 * top + 1, modes = e.General.Length; double[][][] re = new double[count][][], im = new double[count][][]; var peak = new double[count];
            Parallel.For(0, count, options, l =>
            {
                re[l] = [.. Enumerable.Range(0, nr).Select(i => { var v = new double[modes]; for (int k = 0; k < modes; k++) v[k] = e.General[k][l][i].Real; return v; })];
                im[l] = [.. Enumerable.Range(0, nr).Select(i => { var v = new double[modes]; for (int k = 0; k < modes; k++) v[k] = e.General[k][l][i].Imaginary; return v; })];
                for (int i = 0; i < nr; i++) peak[l] = Math.Max(peak[l], Emitter.Inner(re[l][i], im[l][i], re[l][i], im[l][i], 0, modes).Real);
            });
            int[] ms = [.. ts.SelectMany(t => t.Waves.Select(x => x.M)).Distinct().Order()]; double zero = peak.Max();
            Parallel.ForEach(Partitioner.Create(Enumerable.Range(0, ms[^1] - ms[0] + 1).ToArray(), EnumerablePartitionerOptions.NoBuffering), options, delta =>
            {
                int[] starts = [.. ms.Where(m => ts.Any(t => t.Waves.Any(x => x.M == m) && t.Waves.Any(x => x.M == m + delta)))]; if (starts.Length == 0) return; int first = Math.Max(0, delta), many = Math.Max(count - delta, 0); if (many == 0) return;
                Complex C(int k, int i, int j) => Emitter.Inner(re[k + first - delta][j], im[k + first - delta][j], re[k + first][i], im[k + first][i], 0, modes);
                if (delta > 0) { double some = 0; for (int k = 0; k < many; k++) for (int i = 0; i < nr; i += 5) for (int j = 0; j < nr; j += 5) some = Math.Max(some, C(k, i, j).Magnitude); if (some < 1e-6 * zero) return; } // 対称性で 0 になる組と、ごく弱い組
                double[][] cr = new double[many][], ci = new double[many][];
                for (int k = 0; k < many; k++) { var (x, y) = (cr[k] = new double[nr * nr], ci[k] = new double[nr * nr]); for (int i = 0; i < nr; i++) for (int j = delta == 0 ? i : 0; j < nr; j++) { Complex z = C(k, i, j); x[j * nr + i] = z.Real; y[j * nr + i] = z.Imaginary; if (delta == 0) { x[i * nr + j] = z.Real; y[i * nr + j] = -z.Imaginary; } } }
                double[] gr = new double[nr * nr], gi = new double[nr * nr];
                for (int d = 0; d < kernels.Length; d++) foreach (int m in starts)
                    {
                        Array.Clear(gr); Array.Clear(gi);
                        if (kernels[d] != null) for (int k = 0; k < many; k++) Weigh(flat[d][Math.Abs(k + first - top + m)], cr[k], ci[k], gr, gi);
                        else for (int i = 0; i < nr; i++) { for (int k = 0; k < many; k++) { gr[i * nr + i] += cr[k][i * nr + i]; gi[i * nr + i] += ci[k][i * nr + i]; } if (delta == 0) gr[i * nr + i] += e.Gone[i]; }
                        for (int s = 0; s < ts.Length; s++)
                        {
                            var waves = ts[s].Waves; int size = waves.Length;
                            for (int nu = 0; nu < size; nu++) if (waves[nu].M == m + delta)
                                {
                                    var side = Side(gr, gi, b[s][nu]); for (int mu = 0; mu < size; mu++) if (waves[mu].M == m && (delta > 0 || mu <= nu)) { Complex v = 0; for (int i = 0; i < nr; i++) v += b[s][mu][i] * side[i]; Put(result[s][d], size, mu, nu, (float)v.Real, mu == nu ? 0 : (float)v.Imaginary); }
                                }
                        }
                    }
            });
            return result;
        }
        // 等方の席: M の等しい組だけ
        double[][] er = [.. e.E.Take(top + 1).Select(x => { var y = new double[nr * nr]; for (int j = 0; j < nr; j++) for (int i = 0; i < nr; i++) y[j * nr + i] = x[i, j].Real; return y; })], ei = [.. e.E.Take(top + 1).Select(x => { var y = new double[nr * nr]; for (int j = 0; j < nr; j++) for (int i = 0; i < nr; i++) y[j * nr + i] = -x[i, j].Imaginary; return y; })];
        Parallel.ForEach((from d in Enumerable.Range(0, kernels.Length) from m in ts.SelectMany(t => t.Waves.Select(x => Math.Abs(x.M))).Distinct() select (D: d, M: m)).ToArray(), options, job =>
        {
            double[] gr = new double[nr * nr], gi = new double[nr * nr];
            for (int l = -top; l <= top; l++)
            {
                double[] x = er[Math.Abs(l)], y = ei[Math.Abs(l)]; if (kernels[job.D] != null) Weigh(flat[job.D][Math.Abs(l + job.M)], x, y, gr, gi);
                else for (int i = 0; i < nr; i++) { gr[i * nr + i] += x[i * nr + i]; if (l == 0) gr[i * nr + i] += e.Gone[i]; }
            }
            for (int s = 0; s < ts.Length; s++)
            {
                var waves = ts[s].Waves; int size = waves.Length; int[] list = [.. Enumerable.Range(0, size).Where(mu => Math.Abs(waves[mu].M) == job.M)];
                foreach (int nu in list)
                {
                    var side = Side(gr, gi, b[s][nu]);
                    foreach (int mu in list) if (mu <= nu && waves[mu].M == waves[nu].M) { Complex sum = 0; for (int i = 0; i < nr; i++) sum += b[s][mu][i] * side[i]; lock (result[s][job.D]) Put(result[s][job.D], size, mu, nu, (float)sum.Real, mu == nu ? 0 : (float)sum.Imaginary); }
                }
            }
        });
        return result;
    }
    #endregion

    /// <summary>exit の表 W をすべて埋める。戻り値は、計算の条件を表す文 (英語)</summary>
    /// <param name="voltage">加速電圧 (kV)</param>
    /// <param name="rings">検出器の環 (nm⁻¹)、channels = 電離の殻。exit を作ったときと同じもの</param>
    /// <param name="report">進み具合 (0〜1)</param>
    internal static string Fill(StemExitWaves exit, double voltage, (double Inner, double Outer)[] rings, IonizationData[] channels, StemMultisliceOptions run, ParallelOptions options, Action<double>? report = null)
    {
        var how = run.Ladder;
        var set = exit.Settings; var fine = exit.Stack; int Lf = fine.Layers.Length, nd = rings.Length, nc = channels.Length, signals = nd + nc; var stop = options.CancellationToken;
        Emitter?[] emitters = [.. exit.Tables.Select(t => { stop.ThrowIfCancellationRequested(); return t.Count == 0 ? null : new Emitter(t, set, options); })];

        #region 計算の細かさ
        // 弾性散乱の平均自由行程 (nm) が短いほど、まっすぐ飛ぶとみなす割合 (drop) を小さくし、厚さがその何倍もあるほど、読み取りの基底 (reading) を細かくする
        const double Common = 80;
        // 席の種類ごとの、弾性散乱の断面積 (全体と、波数の移りが 80 nm⁻¹ を超える分。席のまわりの平均) と、散漫散乱のうち「どの原子がいるか」の乱れの分
        var bend = exit.Tables.Select(t =>
        {
            double sum = 0, far = 0, random = 0;
            for (int k = 0; k < 2 * (int)set.Band; k++)
            {
                double q = (k + 0.5) * 0.5, part = 0;
                for (int i = 0; i < 16; i++)
                {
                    var (sin, cos) = Math.SinCos(i * Math.PI / 16); var z = t.MeanTau(q * cos, q * sin); part += (z.Real * z.Real + z.Imaginary * z.Imaginary) / 16; if (t.Occupants.Length <= 1 && !(t.Vacancy > 0)) continue;
                    for (int a = 0; a < t.Occupants.Length; a++) { var y = t.MeanTau(q * cos, q * sin, a); random += (y.Real * y.Real + y.Imaginary * y.Imaginary) / t.Occupants[a].Fraction / 16 * TwoPi * q * 0.5; }
                    random -= (z.Real * z.Real + z.Imaginary * z.Imaginary) / 16 * TwoPi * q * 0.5;
                }
                part *= TwoPi * q * 0.5; sum += part; if (q > Common) far += part;
            }
            return (All: sum, Far: far, Random: random);
        }).ToArray();
        double Every(Func<int, double> x) => fine.Layers.Sum(l => l.Sites.Sum(s => x(s.Type)));
        double scattered = Math.Max(Every(t => emitters[t]?.Cross ?? 0), 1e-12), sharp = Every(t => bend[t].Far) / scattered, disorder = Every(t => bend[t].Random) / scattered;
        double free = 1 / Every(t => bend[t].All) * fine.Area * fine.Thickness(Lf), thickest = fine.Thickness(exit.Surfaces.Max(x => x?.Exits.Max(e => e.Layers) ?? 0)), paths = thickest / free; // paths = 厚さ ÷ 弾性散乱の平均自由行程
        // 熱振動がほとんど無い原子 (⟨u²⟩ < 2e-5 nm²、B ≈ 0.16 Å²) が主役の結晶では、平均のポテンシャルが高い波数まで減らないので、帯域を切らない。
        // 帯域の外への弾性散乱が効くのは、散らされた後にもう一度弾性散乱されるときなので、薄いか散乱の弱い結晶では境目を上げる
        bool still = sharp > Math.Min(1e-3 * Math.Max(1, Math.Pow(0.5 / paths, 2)), 1e-2);
        // 0.01 nm より離れた分かれた席: 帯域の外へ直接出る分は、席のまわりの平均でしか数えないので、帯域を切らない
        bool split = fine.Types.Any(t => t.Any(o => o.Part == StemStack.Part.Whole && o.X * o.X + o.Y * o.Y > 1e-4));

        // 運ぶ波の帯域: 環に入る電子 (およそ 1/q² で減る) の 9 割以上が入るように、環に合わせて広げる。帯域より外の電子は、殻ごとの輸送だけで数えるので、環がすべて帯域の外にあると、厚い試料で数 % 多くなる (W・Pt 60 nm の 200–250 mrad で 5 %、1000 kV の 80–150 mrad で 12 %)。
        // 薄いか散乱の弱い結晶では、帯域の外の弾性散乱を殻ごとに数えても差が小さいので、下限を下げ、帯域の外に置いてよい割合を増やす。
        // 環の外縁が帯域の端の近くにあるときは、外縁の 1.1 倍まで広げる。端の近くの弾性散乱は、平面波の見積もりでは合わず、その誤差がそのまま環の出入りになる (Pt 300 kV 60 nm の 80–160 mrad で、80 nm⁻¹ で切ると −1.6 %、90 で −0.3 %)。幅の狭い環は、外縁の 1.3 倍まで (StemSiteSettings.For の余白の規則と同じ理由)。
        // 厚いほど、帯域の外との出入りが積もるので、paths が 1 から 2 になる間に、帯域を全部使うところまで広げる (W 200 kV 60 nm の 200–250 mrad で −2.8 → −1.7 %。帯域を 1.6 倍にした値との比)
        double lowest = 60 + 20 * Math.Clamp((paths - 0.4) / 0.3, 0, 1), outside = 0.1 * Math.Clamp(0.5 / paths, 1, 2);
        double reach = rings.Where(r => r.Inner > 0).Select(r =>
        {
            double cut = Math.Max(lowest, 1 / Math.Sqrt(1 / (r.Outer * r.Outer) + outside * (1 / (r.Inner * r.Inner) - 1 / (r.Outer * r.Outer)))); if (r.Outer < 1.2 * cut) cut = Math.Max(cut, 1.1 * r.Outer);
            return cut + StemSiteSettings.Narrow(r.Inner, r.Outer, 3, 2.5) * Math.Max(0, 1.3 * r.Outer - cut);
        }).DefaultIfEmpty(0).Max();
        double band = Math.Min(how.Band > 0 ? how.Band : still || split ? set.Band : Math.Max(lowest, reach), set.Band); if (!(how.Band > 0)) band += (set.Band - band) * Math.Clamp(paths - 1, 0, 1);

        // 近い原子面は 1 枚にまとめる。まとめた面の中では、波の伝播と 2 回目の散乱を無視するので、原子が強く散乱するほど、まとめる距離を短くする (HgTe [111] は面の間が 0.093 nm で、まとめると 20–60 mrad が 1.2 % 多くなる)。
        // 0.25 nm まで広げると、K・Cl の面が重なる Sylvite [111] で −0.7 %、大きな単位胞で画素 2 %
        var (stack, joined) = fine.Merge(how.Merge >= 0 ? how.Merge : 0.15 * Math.Min(1, free / 150)); int L = stack.Layers.Length;

        double rough = 1 - 0.4 * Math.Min(disorder / 0.1, 1); // 「どの原子がいるか」の乱れ (混晶・空席) による散漫散乱は、熱散漫散乱より低い角まで広がるので、乱れの割合が大きいほど基底を細かくする
        // 細い環 (外縁 < 内縁の 1.5 倍) は、広い環の中では打ち消し合う、環の縁をまたぐ出入りがそのまま残るので、源の関数と読み取りの基底を細かくする (W 200 kV 20 nm の 70–80 mrad で −1.0 → −0.2 %、MoS2 80 kV 40 nm の 60–70 mrad で +1.9 → +0.2 %。環 1 つだけの計算なら、手間は 1.2〜2 倍)
        double slim = rings.Max(r => StemSiteSettings.Narrow(r.Inner, r.Outer, 3, 2.5)), thin = rings.Max(r => StemSiteSettings.Narrow(r.Inner, r.Outer, 2, 1.5)); // 外縁/内縁が 2.5・1.5 以下で 1、3・2 以上で 0
        // 環の内縁の波数が大きいほど、源のうち環へ届く割合 (およそ 1/q²) は小さいので、切り捨ててよい割合も同じだけ小さくする (加速電圧の高い、散乱の弱い結晶で効く。1000 kV 20 nm の 80–250 mrad で、MgO +1.7・LiF +1.3・Al +1.0 % 多く出ていた。200・300 kV の 80–250 mrad では変わらない)
        const double least = 0.04; double highest = Math.Max(least, 0.2 * Math.Min(1, Math.Pow(45 / rings.Max(r => r.Inner), 2)));
        // 切り捨てた分も、環へは自由に飛ぶ分として数えるので、誤差は (切り捨てる割合) × (厚さ ÷ 平均自由行程) に比例する。薄い試料と、散乱のごく弱い結晶では、割合を増やす (3 倍では GaAs [110]・5 nm の SrTiO3 で画素 0.5〜0.75 %)。低角の環と細い環では変えない
        bool low = rings.Any(r => r.Inner < 27); double more = low ? 0 : 1 - slim, thinner = 1 + more * (Math.Clamp(40 / thickest, 1, 2) - 1), weaker = 1 + more * (Math.Clamp(0.1 / paths, 1, 2.5) - 1);
        double drop = how.Drop > 0 ? how.Drop : Math.Max(Math.Min(6e-4 * free * thinner, still ? 3.3e-3 : low ? least : Math.Min(0.2 * Math.Pow(least / 0.2, slim), highest) * weaker) * rough, still ? 2e-3 : 5e-3) / (still ? 1 : Math.Pow(3, thin));
        // 環の外縁が遠い (1000 kV など) ほど、原子の近くの細かい波で読み取る (Au 1000 kV の 80–250 mrad で、5 nm の差が +1.8 → +0.9 %)
        double reading = how.Reading > 0 ? how.Reading : (still ? 1 : Math.Pow(0.75, thin)) * Math.Max(Math.Min(0.025 + 0.045 / paths, still ? 0.08 : 0.1) * rough * Math.Min(1, 130 / rings.Max(r => r.Outer)), 0.035);
        // κ の格子の幅: 散らされた波の横の広がり √(λt) が大きいほど、点を増やす。原子が強く散乱するか、振動が小さいと、散らされた波の弾性散乱 (菊池線) で W が κ とともに細かく変わるので、厚さ ÷ 平均自由行程にも合わせる (WC 40 nm の 50–80 mrad で、0.78 nm では 1.6 %、0.94 nm では 0.8 % の差)
        double width = how.Width > 0 ? how.Width : still ? 1.4 : 0.47 * Math.Clamp(Math.Max(Math.Sqrt(thickest / stack.K / 0.1), 2 * thickest / free), 1, 3);
        // 深さの節の間隔: 細い環の信号は、強く散乱する原子の柱に沿った波のうなりで深さとともに速く変わるので、弾性散乱の平均自由行程が短いほど細かくする (間隔 2 → 1 nm で、W・Au の 60–70・100–110 mrad の差が 0.5 → 0.1〜0.2 %)。広い環では 0.1 % 以内なので粗いまま
        double gap = how.Gap > 0 ? how.Gap : 2 + thin * (Math.Clamp(free / 15, 1, 2) - 2), growth = how.Growth > 0 ? how.Growth : 8 / gap;
        #endregion

        // 角度の殻: 検出器の環の縁と、運ぶ波の帯域の端で区切った、幅 12 nm⁻¹ 以下の、重ならない環
        double[] edges = [.. rings.SelectMany(d => new[] { d.Inner, d.Outer }).Concat([0, set.Band, band]).Where(x => x <= set.Band).Distinct().Order()]; edges = [0, .. edges.Zip(edges.Skip(1)).SelectMany(x => { int cut = (int)Math.Ceiling((x.Second - x.First) / 12); return Enumerable.Range(1, cut).Select(i => i == cut ? x.Second : x.First + (x.Second - x.First) * i / cut); })];
        var pieces = edges.Zip(edges.Skip(1), (a, b) => (Inner: a, Outer: b)).ToArray(); int ne = pieces.Length, nx = ne + 1; // 殻の最後 (ne) は、帯域より高い角
        int[][] within = [.. rings.Select(d => Enumerable.Range(0, ne).Where(e => d.Inner <= pieces[e].Inner && pieces[e].Outer <= d.Outer).ToArray())]; // 環ごとの、その中の殻
        var wideSet = set with { WaveBand = band, WaveSpread = 25, BasisTolerance = reading, Balanced = false }; var bessel = StemSiteTable.Bessel(wideSet, stack.Types, options); var ops = how.Symmetric ? stack.Symmetry() : stack.Symmetry()[..1];

        #region 電離の確率
        // 内殻ごとの、電離の確率の分布の Fourier 変換 × 積分の重み (nm²)
        const int panels = 48; double cut0 = set.Oversampling / 2 * set.Band; var unit = new GaussLegendreRule(0, 1, 8); double[] uq = [.. Enumerable.Range(0, panels).SelectMany(i => unit.Abscissas.Select(u => (i + u) / panels * cut0))];
        double[][] shapes = [.. channels.Select(data =>
        {
            var shape = new double[uq.Length]; data.Shape.Evaluate([.. uq.Select(u => u / 2)], shape);
            for (int k = 0; k < uq.Length; k++) shape[k] *= data.TotalCrossSectionNm2 * TwoPi * uq[k] * unit.Weights[k % 8] / panels * cut0 * (uq[k] > 0.7 * cut0 ? Math.Pow(Math.Cos(Math.PI / 2 * (uq[k] / cut0 - 0.7) / 0.3), 2) : 1); return shape;
        })];
        StemStack.Occupant[] Ionized(int t, IonizationData data) => [.. stack.Types[t].Where(o => o.Z == data.Target.Z && (o.Part != StemStack.Part.Static || !(o.Variance.Max > 0)))]; // 分けた席では、原子の自分の位置を中心とする席で数える
        // 電離の確率の分布の、角の成分 e^{ikφ} (k ≥ 0) [k][動径]: 熱振動の楕円の向きとつぶれ具合 (偶数の k だけ)、振動の無い分かれた席では、原子のずれの向きで決まる
        Complex[][] Density(int t, int c, double[] r, int orders)
        {
            var p = Enumerable.Range(0, orders).Select(_ => new Complex[r.Length]).ToArray();
            foreach (var o in Ionized(t, channels[c]))
            {
                double middle = (o.Uxx + o.Uyy) / 2, d = Math.Sqrt((o.Uxx - o.Uyy) * (o.Uxx - o.Uyy) / 4 + o.Uxy * o.Uxy), turn = Math.Atan2(o.Uxy, (o.Uxx - o.Uyy) / 2), off = Math.Sqrt(o.X * o.X + o.Y * o.Y), toward = Math.Atan2(o.Y, o.X); bool aside = off > 1e-4; if (aside || d < 1e-9) d = 0;
                double[][] scaled = d > 0 ? [.. uq.Select(q => ScaledBesselI(2 * Math.PI * Math.PI * q * q * d, (orders - 1) / 2))] : []; // e^{−2π²q²·middle} I_n(z) = e^{−2π²q²(middle − d)} · e^{−z}I_n(z)、z = 2π²q²d (つぶれた楕円では I_n(z) があふれるので、e^{−z} を掛けた値で扱う)
                for (int m = 0; m < orders; m++)
                {
                    if (m > 0 && !aside && (d == 0 || (m & 1) != 0)) continue; Complex e = Complex.FromPolarCoordinates(1, aside ? -m * toward : -m / 2 * turn);
                    double[] g = [.. uq.Select((q, k) => shapes[c][k] * o.Fraction * Math.Exp(-2 * Math.PI * Math.PI * (middle - d) * q * q) * (aside ? bessel[m, TwoPi * q * off] : d > 0 ? scaled[k][m / 2] : 1))];
                    for (int i = 0; i < r.Length; i++) { double sum = 0; for (int k = 0; k < g.Length; k++) sum += g[k] * bessel[m, TwoPi * uq[k] * r[i]]; p[m][i] += e * sum; }
                }
            }
            return p;
        }
        // 電離を読み取る席の、確率の分布 (読み取りの基底を選ぶのに使う)
        var aim = stack.Types.Select((_, t) =>
        {
            int[] use = [.. Enumerable.Range(0, nc).Where(c => Ionized(t, channels[c]).Length > 0)]; if (use.Length == 0) return null;
            const double step = 1e-3; double[] r = [.. Enumerable.Range(0, (int)Math.Min(400, (bessel.Max - 1) / (TwoPi * cut0) / step)).Select(i => i * step)], sum = new double[r.Length];
            foreach (int c in use) { var p = Density(t, c, r, 1)[0]; double all = p.Select((x, i) => Math.Max(x.Real, 0) * r[i]).Sum(); for (int i = 0; i < r.Length; i++) sum[i] += p[i].Real / all; }
            return (Func<double, double>)(x => { double u = x / step; int i = Math.Min((int)u, r.Length - 2); return sum[i] + (u - i) * (sum[i + 1] - sum[i]); });
        }).ToArray();
        #endregion

        // 読み取りの基底: いちばん強い席を先に作り、ほかの席は、同じ大きさの下限で切る。対称操作で移り合う種類は、同じ基底にする
        var wide = new StemSiteTable[stack.Types.Length]; double floor = 0;
        foreach (int t in Enumerable.Range(0, wide.Length).OrderByDescending(t => emitters[t]?.Cross ?? 0))
        {
            stop.ThrowIfCancellationRequested(); int same = ops.Select(g => Array.IndexOf(g.Types, t)).FirstOrDefault(x => x >= 0 && x != t && wide[x] != null, -1);
            wide[t] = new(stack.Types[t], voltage, wideSet with { BasisFloor = aim[t] != null ? 0 : floor, BasisTolerance = aim[t] != null ? Math.Min(reading, 0.08) : reading }, bessel, options, same >= 0 ? wide[same] : null, aim[t]); if (floor == 0) floor = wide[t].Strongest * reading * reading;
        }
        var mean = new StemMeanWaves(stack, wide, wideSet, options); var species = Build(stack, exit.Tables, wide, emitters, set, wideSet, pieces, bessel, options, drop, [.. aim.Select(x => x != null)]);
        int[] count = [.. Enumerable.Range(0, species.Length).Select(t => stack.Layers.Sum(l => l.Sites.Count(x => x.Type == t)))]; double perLayer = 1 / (stack.Area * L);

        #region 源の関数や帯域で表せない電子の動き (角度の殻ごと)
        int nk = (int)(Math.Min(bessel.Max / (TwoPi * exit.Tables.Max(t => t.R[^1])) - 0.1, 2 * set.Band) / Emitter.Dk);
        double[][] elastic = [.. exit.Tables.Select(t => Enumerable.Range(0, nk).Select(k => { double q = (k + 0.5) * Emitter.Dk, sum = 0; for (int i = 0; i < 4; i++) { var z = t.MeanTau(q * Math.Cos(i * Math.PI / 4), q * Math.Sin(i * Math.PI / 4)); sum += 0.25 * (z.Real * z.Real + z.Imaginary * z.Imaginary); } return sum * TwoPi * q * Emitter.Dk; }).ToArray())];
        double Mean(double[] table, int e) { double v = 0, all = 0; for (int k = 0; k < 16; k++) { double q = pieces[e].Inner + (k + 0.5) / 16 * (pieces[e].Outer - pieces[e].Inner); int i = (int)q; v += q * (table[i] + (q - i) * (table[i + 1] - table[i])); all += q; } return v / all; } // 殻 e の中の平均
        var drift = new Drift(nx, count.Select((x, t) => x * ((emitters[t]?.Cross ?? 0) + (emitters[t]?.Beyond ?? 0) + elastic[t].Sum())).Sum() * perLayer);
        for (int t = 0; t < species.Length; t++)
        {
            double v = count[t] * perLayer, all = (emitters[t]?.Cross ?? 0) + (emitters[t]?.Beyond ?? 0), sum = elastic[t].Sum(); bool seen = species[t].Count > 0;
            double[][] into = emitters[t] is { } emitter ? Emitter.Into(emitter.Strength(nk, exit.Tables[t].R, exit.Tables[t].WR, bessel, options), pieces, set.Band, options) : [], bent = Emitter.Into(elastic[t], pieces, set.Band, options);
            for (int e = 0; e < ne; e++)
            {
                double a = 0, b = 0, c = 0; for (int to = 0; to < ne; to++) { double x = into.Length > 0 ? Mean(into[to], e) : 0, y = Mean(bent[to], e), z = seen ? x - Mean(species[t].Seen[to], e) : x; drift.Turn[to, e] += v * (x + y); drift.Lost[to, e] += v * z; drift.Again[to, e] += v * x; a += x; b += y; c += z; }
                drift.Turn[ne, e] += v * (all - a + sum - b); drift.Again[ne, e] += v * (all - a); drift.Lost[ne, e] += v * ((seen ? Mean(species[t].Lost, e) : all) - c); if (pieces[e].Outer > band + 1e-6) continue;
                for (int to = 0; to < ne; to++) if (pieces[to].Inner >= band - 1e-6) { double y = v * Mean(bent[to], e); drift.Lost[to, e] += y; drift.Out[to, e] += y; } // 弾性散乱で、運ぶ波の帯域の外へ出る分
                drift.Lost[ne, e] += v * (sum - b); drift.Out[ne, e] += v * (sum - b);
            }
            drift.Turn[ne, ne] += v * (all + sum);
        }
        #endregion

        // 電離: 席のまわりの確率の分布を、読み取りの基底の行列にしたもの [種類][殻] と、1 層あたりの確率 (全体と、殻 e の平面波について基底で表せない分)
        double[] ionized = new double[nc]; double[][] missed = [.. channels.Select(_ => new double[nx])];
        float[]?[][] P = [.. species.Select((x, t) => channels.Select((data, c) =>
        {
            var table = wide[t]; int nr = table.R.Length, size = table.Waves.Length; var here = Ionized(t, data); double all = here.Sum(o => o.Fraction) * data.TotalCrossSectionNm2;
            ionized[c] += count[t] * all * perLayer; for (int e = 0; e < nx; e++) missed[c][e] += count[t] * all * perLayer; if (all == 0 || x.WideRows == 0) return null;
            int orders = here.Any(o => o.X * o.X + o.Y * o.Y > 1e-8) ? Math.Min(2 * table.Waves.Max(x => Math.Abs(x.M)), 60) + 1 : 9; var p = Density(t, c, table.R, orders); bool[] some = [.. p.Select(x => x.Any(v => v != 0))]; var to = new float[2 * ((size + 3) / 4 * 4) * size];
            for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++)
                {
                    int k = table.Waves[mu].M - table.Waves[nu].M; if (Math.Abs(k) >= p.Length || !some[Math.Abs(k)]) continue; var density = p[Math.Abs(k)]; Complex sum = 0;
                    for (int i = 0; i < nr; i++) sum += density[i] * (table.WR[i] * table.Waves[mu].B[i] * table.Waves[nu].B[i] / (table.Size[i] * table.Size[i])); if (k < 0) sum = Complex.Conjugate(sum);
                    Put(to, size, mu, nu, (float)(sum.Real / stack.Area), mu == nu ? 0 : (float)(sum.Imaginary / stack.Area));
                }
            for (int e = 0; e < ne; e++)
            {
                double sum = 0; for (int k = 0; k < 4; k++)
                {
                    double u = pieces[e].Inner + (k + 0.5) / 4 * (pieces[e].Outer - pieces[e].Inner); double[] w1 = [.. table.Waves.Select(b => { double v = 0; for (int i = 0; i < nr; i++) v += bessel[Math.Abs(b.M), TwoPi * u * table.R[i]] * table.Size[i] * table.WR[i] * b.B[i]; return v; })];
                    for (int mu = 0; mu < size; mu++) for (int nu = 0; nu < size; nu++) if (table.Waves[mu].M == table.Waves[nu].M) sum += 0.25 * w1[mu] * w1[nu] * Get(to, size, mu, nu).Re * stack.Area;
                }
                missed[c][e] -= count[t] * sum * perLayer;
            }
            return to;
        }).ToArray())];

        #region 深さの節と、面内の波数の格子
        // 出口の層までの深さ (層の数) の節。同じ出口の層に対する深さは L おき
        int Joined(int n) => n / Lf * L + joined[n % Lf].Layer; // もとの層の通し番号 → まとめた層の通し番号
        int[] deep = new int[L]; for (int last = 0; last < Lf; last++) if (exit.Surfaces[last] is { } x) { int far = (x.Depth / Lf + 1) * Lf, l = joined[last].Layer; deep[l] = Math.Max(deep[l], Joined(last + far) - Joined(last + far - (x.Depth - 1)) + 1); } // [最後の層] 出口からさかのぼる層の数
        int S = deep.Max(); double thick = stack.Gap.Average();
        int[][][] node = [.. Enumerable.Range(0, L).Select(l => Enumerable.Range(0, L).Select(c => // [層][深さ mod L]
        {
            var all = Enumerable.Range(0, S).Where(s => s % L == c && s < deep[(l + s) % L]).ToArray(); if (all.Length == 0) return all; var list = new List<int> { all[0] };
            foreach (int s in all.Skip(1)) if (s == all[^1] || (s + L - list[^1]) * thick > Math.Min(list[^1] * thick / growth, gap)) list.Add(s); return list.ToArray();
        }).ToArray())];
        // 深さ s の W を、同じ出口の層に対する節から直線で補間する (まだ決まっていない節にかかるときは、決まった 2 つの節から延ばす)
        ((int S, float V) First, (int S, float V) Second) Between(int l, int s, int known)
        {
            int[] x = node[l][s % L]; int i = Array.BinarySearch(x, s); if (i >= 0 && x[i] < known) return ((s, 1), (s, 0));
            int up = i >= 0 ? i : ~i; if (up >= x.Length || x[up] >= known) { up--; while (up > 0 && x[up] >= known) up--; if (up == 0) return ((x[0], 1), (x[0], 0)); }
            float v = (float)(s - x[up - 1]) / (x[up] - x[up - 1]); return ((x[up - 1], 1 - v), (x[up], v));
        }
        HashSet<int>[] levels = [.. node.Select(x => x.SelectMany(y => y).ToHashSet())]; int[] deepest = [.. levels.Select(x => x.DefaultIfEmpty(0).Max())]; // [層] 節の深さと、波を運ぶ深さ
        (int L, int J)[] sites = [.. from l in Enumerable.Range(0, L) from j in Enumerable.Range(0, stack.Layers[l].Sites.Length) where species[stack.Layers[l].Sites[j].Type].Count > 0 && levels[l].Count > 0 select (l, j)];

        // κ の格子 (点は、2 n1 × 2 n2 に分けた格子の上の整数で持つ)。対称操作で移り合う席は 1 つだけ解き、席を動かさない操作で移り合う κ はまとめる。原点の取り方は、手間のいちばん少ないもの
        int n1 = Math.Max(1, (int)Math.Ceiling(width / stack.Width.Across1 - 1e-6)), n2 = Math.Max(1, (int)Math.Ceiling(width / stack.Width.Across2 - 1e-6)); if (!ops.All(g => g.Fits(n1, n2))) n1 = n2 = Math.Max(n1, n2);
        (int, int) Key(int h, int k) => (((h % (2 * n1)) + 2 * n1) % (2 * n1), ((k % (2 * n2)) + 2 * n2) % (2 * n2));
        var plan = new[] { (1, 1), (0, 0), (1, 0), (0, 1) }.Select(o =>
        {
            (int H, int K)[] mesh = [.. from i in Enumerable.Range(0, n1) from j in Enumerable.Range(0, n2) select (2 * i + o.Item1, 2 * j + o.Item2)]; var place = mesh.Select((p, i) => (p, i)).ToDictionary(x => Key(x.p.H, x.p.K), x => x.i);
            var use = ops.Where(g => g.Fits(2 * n1, 2 * n2) && mesh.All(p => { var q = g.Wave(p.H, p.K, 2 * n1, 2 * n2); return place.ContainsKey(Key(q.H, q.K)); })).ToArray();
            var solve = sites.Where(x => use.All(g => g.Map[x.L][x.J] >= x.J)).Select(x => (x.L, x.J, Fixed: use.Where(g => g.Map[x.L][x.J] == x.J).ToArray())).Select(x => (x.L, x.J, x.Fixed,
                Points: mesh.Select((p, i) => (I: i, Orbit: x.Fixed.Select(g => g.Wave(p.H, p.K, 2 * n1, 2 * n2)).Select(q => place[Key(q.H, q.K)]).Distinct().ToArray())).Where(y => y.Orbit.Min() == y.I).Select(y => (y.I, Weight: y.Orbit.Length)).ToArray())).ToArray();
            return (Mesh: mesh, Use: use, Solve: solve, Cost: solve.Sum(x => (double)x.Points.Length));
        }).MinBy(x => x.Cost);
        var cell = new DirectionCell((stack.B1.X / n1, stack.B1.Y / n1), (stack.B2.X / n2, stack.B2.Y / n2)); double f = 1.0 / (n1 * n2 * stack.Area * stack.Area); var needed = plan.Solve.SelectMany(x => x.Points.Select(y => y.I)).ToHashSet();
        StemMeanWaves.Coset?[] cosets = [.. plan.Mesh.Select((p, i) => { if (!needed.Contains(i)) return null; double u = 0.5 * p.H / n1, v = 0.5 * p.K / n2; u -= Math.Round(u); v -= Math.Round(v); return mean.MakeCoset((u * stack.B1.X + v * stack.B2.X, u * stack.B1.Y + v * stack.B2.Y)); })];
        (int P, float Root)[][][] inside = [.. cosets.Select(c => c == null ? [] : pieces.Select(d => Enumerable.Range(0, c.Count).Select(p => (P: p, Root: (float)Math.Sqrt(f * stack.Share(cell, c.Qx[p], c.Qy[p], d.Inner, d.Outer)))).Where(x => x.Root > 0).ToArray()).ToArray())]; // [κ][殻] 殻に入る平面波
        var sources = plan.Solve; int ns = sources.Length; Species Of(int i) => species[stack.Layers[sources[i].L].Sites[sources[i].J].Type]; int Pad(int i) => (Of(i).Count + w - 1) / w * w; long Square(int i) => (long)Pad(i) * Pad(i);
        var origin = sites.ToDictionary(x => x, x => sources.Select((y, i) => (I: i, G: y.L == x.L ? plan.Use.FirstOrDefault(g => g.Map[y.L][y.J] == x.J) : null)).First(y => y.G != null)); // 席 → 解いた席と、そこから移す操作
        int[][] offset = [.. stack.Layers.Select(l => { var o = new int[l.Sites.Length + 1]; for (int j = 0; j < l.Sites.Length; j++) o[j + 1] = o[j] + species[l.Sites[j].Type].WideRows; return o; })]; // 電離だけを読む席も含む
        #endregion

        // メモリが足りなければ、ここで断る: 殻ごとの重なり A、途中の原子のまわりの成分 C、表 W
        double Table(int l, int s) => !(species[stack.Layers[l].Sites[s].Type] is { Count: > 0 } x) ? 0 : 8.0 * signals * levels[l].Count * ((double)x.WideRows * x.WideSize + (x.NarrowSize + 3.0) * x.NarrowSize);
        StemMultislice.Workers(1, 0, Enumerable.Range(0, ns).Sum(i => 8.0 * ne * Square(i) * levels[sources[i].L].Count + 8.0 * Pad(i) * sources[i].Points.Length * Enumerable.Range(1, deepest[sources[i].L]).Sum(s => (double)offset[(sources[i].L + s) % L][^1])) + sites.Sum(x => Table(x.L, x.J)), run.FreeMemory);

        NativeBuffer<float>?[][] C = [.. sources.Select(_ => Array.Empty<NativeBuffer<float>?>())]; var A = new Dictionary<int, NativeBuffer<float>>[ns]; var sums = new Dictionary<int, NativeBuffer<float>[]>();
        try
        {
            #region 1. 源の波を出口まで運ぶ
            // 深さの節ごとの重なり A[席][深さ] = [殻][実部, 虚部][b · 詰めた n + a] と、途中の原子のまわりの成分 C[席][層の数] = [束][κ][席][基底][実部 w, 虚部 w]、はじめに運ぶ電子の数の行列 begin[席]
            var start = sources.Select((x, i) => { stop.ThrowIfCancellationRequested(); return new Source(exit, stack, Of(i), x.L, x.J, band, bessel, options); }).ToArray(); float[][] begin = [.. Enumerable.Range(0, ns).Select(i => new float[2 * Square(i)])];
            for (int i = 0; i < ns; i++) { int l0 = sources[i].L; A[i] = levels[l0].ToDictionary(s => s, _ => new NativeBuffer<float>(2 * ne * Square(i))); C[i] = [.. Enumerable.Range(0, deepest[l0] + 1).Select(s => s == 0 ? null : new NativeBuffer<float>(2L * Pad(i) * sources[i].Points.Length * offset[(l0 + s) % L][^1] + 1))]; }
            var items = (from i in Enumerable.Range(0, ns) from k in Enumerable.Range(0, sources[i].Points.Length) select (I: i, K: k)).ToArray(); int done = 0; const double share = 0.6; // 進み具合のうち、この段の分 (おおよその目安)
            Parallel.ForEach(Partitioner.Create(items, EnumerablePartitionerOptions.NoBuffering), options, item =>
            {
                var (i, k) = item; var (at, weight) = sources[i].Points[k]; int n = Of(i).Count, pad = Pad(i), l0 = sources[i].L, points = sources[i].Points.Length; var c = cosets[at]!; int np = c.Count; float root = (float)Math.Sqrt(weight);
                using var psi = new NativeBuffer<float>(2L * np * pad); using var packed = new NativeBuffer<float>(2L * inside[at].Max(x => x.Length) * pad + 1); using var own = new NativeBuffer<float>(2 * Square(i)); start[i].Waves(c, psi.P);
                void Overlap(int e) { var list = inside[at][e]; own.Clear(); Pack(psi.P, np, pad / w, list, root, packed.P); Rank(packed.P, packed.P, list.Length, n, own.P, own.P + Square(i)); }
                void Level(int s) { var to = A[i][s]; for (int e = 0; e < ne; e++) if (inside[at][e].Length > 0) { Overlap(e); float* sum = to.P + 2 * e * Square(i); lock (to) for (long x = 0; x < 2 * Square(i); x++) sum[x] += own.P[x]; } }
                var first = A[i].GetValueOrDefault(0); for (int e = 0; e < ne; e++) if (inside[at][e].Length > 0) { Overlap(e); lock (begin[i]) { for (int x = 0; x < begin[i].Length; x++) begin[i][x] += own.P[x]; if (first != null) { float* sum = first.P + 2 * e * Square(i); for (long x = 0; x < 2 * Square(i); x++) sum[x] += own.P[x]; } } }
                mean.Carry(c, l0, deepest[l0], n, psi.P, levels[l0].Contains, (s, l, parts) =>
                {
                    stop.ThrowIfCancellationRequested(); int rows = offset[l][^1]; float* to = C[i][s]!.P;
                    for (int j = 0; j < parts.Length; j++)
                    {
                        int m = offset[l][j + 1] - offset[l][j], size = m == 0 ? 0 : species[stack.Layers[l].Sites[j].Type].WideSize; if (m == 0) continue; var from = parts[j];
                        for (int a = 0; a < pad; a++) { float* x = to + 2L * w * (a / w * (long)points * rows + (long)k * rows + offset[l][j]) + a % w; for (int mu = 0; mu < m; mu++, x += 2 * w) { Complex v = a < n && mu < size ? from[(long)a * size + mu] : 0; x[0] = root * (float)v.Real; x[w] = root * (float)v.Imaginary; } }
                    }
                }, Level);
                report?.Invoke(share * Interlocked.Increment(ref done) / items.Length);
            });
            #endregion

            // 電子の数の保存: 運ぶ波から散漫散乱で抜けて、読み取りの基底で数えられた分 [席][節] (前の節からの合計)。
            // 帯域や基底で表せずに抜けた分は、平面波の見積もり (Drift.Lost) だけでは、原子の近くに集まった電子の分が足りない。はじめの数との差を、節ごとに Drift の電子へ戻す
            var spent = Enumerable.Range(0, ns).Select(_ => new ConcurrentDictionary<int, float[]>()).ToArray();
            Parallel.ForEach(Partitioner.Create((from i in Enumerable.Range(0, ns) let l0 = sources[i].L from g in Enumerable.Range(1, deepest[l0]).GroupBy(d => levels[l0].Where(s => s >= d).Min()) select (I: i, At: g.Key, Layers: g.ToArray())).ToArray(), EnumerablePartitionerOptions.NoBuffering), options, job =>
            {
                int i = job.I, l0 = sources[i].L, n = Of(i).Count, pad = Pad(i), points = sources[i].Points.Length; using var own = new NativeBuffer<float>(2 * Square(i));
                foreach (int d in job.Layers)
                {
                    int l = (l0 + d) % L, rows = offset[l][^1]; if (rows == 0) continue; float* c = C[i][d]!.P; long stride = 2L * w * points * rows; using var y = new NativeBuffer<float>(stride * pad / w);
                    for (int j = 0; j < stack.Layers[l].Sites.Length; j++)
                    {
                        int m = offset[l][j + 1] - offset[l][j]; if (m == 0) continue; var x = species[stack.Layers[l].Sites[j].Type]; if (x.Total.Length == 0) continue;
                        fixed (float* pt = x.Total) for (int k = 0; k < points; k++) { long shift = 2L * w * ((long)k * rows + offset[l][j]); Apply(pt, m, x.WideSize, c + shift, y.P + shift, stride, pad / w); }
                    }
                    Rank(c, y.P, points * rows, n, own.P, own.P + Square(i));
                }
                float g = (float)(f / stack.Area); var to = new float[2 * Square(i)]; for (int x = 0; x < to.Length; x++) to[x] = g * own.P[x]; spent[i][job.At] = to;
            });

            #region 2. 出口に近い方から、次の散漫散乱の分を足して W を決める
            // 殻 e へ自由に飛び出した電子が、出口で信号 d に数えられる割合 (電離では、期待される回数)
            double Share(int d, int e, int depth, Matrix<double> after) { if (d >= nd) return ionized[d - nd] * depth; double v = 0; foreach (int k in within[d]) v += after[k, e]; return v; }
            var W = sites.ToDictionary(x => x, _ => new Dictionary<int, float[][]>()); var narrow = sites.ToDictionary(x => x, _ => new Dictionary<int, float[][]>()); // [席][深さ][信号]
            var loose = new (int S, float[][] Now, float[][] Rate, float[][] Ion, float[][] IonRate)[ns]; float[][] counted = [.. begin.Select(x => new float[x.Length])]; // 基底で表せない電子の、殻ごとの行列と、1 層で新しく加わる分。数えられた分の、深さ 0 からの合計
            for (int s = 0; s < S; s++)
            {
                int depth = s; int[] here = [.. Enumerable.Range(0, ns).Where(i => levels[sources[i].L].Contains(depth))]; if (here.Length == 0) continue; stop.ThrowIfCancellationRequested();
                foreach (int i in here) sums[i] = [.. Enumerable.Range(0, signals).Select(_ => new NativeBuffer<float>(2 * Square(i)))];
                Parallel.ForEach(here, options, i =>
                {
                    int size = checked((int)(2 * Square(i))), pad = Pad(i); var sum = sums[i]; float[][] piece = [.. Enumerable.Range(0, ne).Select(e => new Span<float>(A[i][depth].P + (long)e * size, size).ToArray())]; var strong = Of(i).Weight;
                    float[] Blend(Func<int, double> weight, float[][] x) { var y = new float[size]; for (int e = 0; e < x.Length; e++) { float v = (float)weight(e); if (v == 0) continue; var z = x[e]; for (int k = 0; k < y.Length; k++) y[k] += v * z[k]; } return y; }
                    // 前の節からの間に、基底で表せない電子が動いた分と、新しく加わった分
                    float[][] rate = [.. Enumerable.Range(0, nx).Select(to => Blend(e => drift.Lost[to, e], piece))]; var last = loose[i].Now == null ? (S: 0, Now: [.. rate.Select(_ => new float[size])], Rate: rate, Ion: [.. channels.Select(_ => new float[size])], IonRate: []) : loose[i]; int h = depth - last.S; var now = last.Now;
                    if (h > 0)
                    {
                        var after = drift.After(h); float[][] before = [.. last.Now.Select((x, e) => x.Zip(last.Rate[e], (a, b) => a + 0.5f * h * b).ToArray())];
                        now = [.. Enumerable.Range(0, nx).Select(to => Blend(e => after[to, e], before))]; for (int e = 0; e < nx; e++) for (int k = 0; k < size; k++) now[e][k] += 0.5f * h * rate[e][k];
                    }
                    // はじめの数との差: 帯域の外へ出た分は外の角へ、基底で表せない分は、散漫散乱を受けた電子の角の分布で配る
                    if (spent[i].TryGetValue(depth, out var gone)) for (int k = 0; k < size; k++) counted[i][k] += gone[k];
                    var less = (float[])begin[i].Clone(); foreach (var x in piece.Concat(now).Append(counted[i])) for (int k = 0; k < size; k++) less[k] -= x[k];
                    double[] part = [.. piece.Select(x => { double t = 0; for (int a = 0; a < strong.Length; a++) t += strong[a] * x[(long)a * pad + a]; return t; })]; double[] From(Matrix<double> x) => [.. Enumerable.Range(0, nx).Select(to => Math.Max(0, Enumerable.Range(0, ne).Sum(e => x[to, e] * part[e])))];
                    double[] escaped = From(drift.Out), again = From(drift.Again); double unseen = Math.Max(0, From(drift.Lost).Sum() - escaped.Sum()), events = Math.Max(again.Sum(), 1e-300); double[] portion = [.. escaped.Select((x, to) => x + unseen * again[to] / events)]; double all = portion.Sum();
                    if (all > 0) now = [.. now.Select((x, e) => { float g = (float)(portion[e] / all); var y = (float[])x.Clone(); for (int k = 0; k < size; k++) y[k] += g * less[k]; return y; })];
                    // 電離
                    float[][] ionRate = [.. Enumerable.Range(0, nc).Select(c => { var x = Blend(e => missed[c][e], piece); var y = Blend(_ => ionized[c], now); for (int k = 0; k < x.Length; k++) x[k] += y[k]; return x; })];
                    if (h > 0) for (int c = 0; c < nc; c++) { var (x, y) = (last.IonRate.Length > 0 ? last.IonRate[c] : ionRate[c], ionRate[c]); for (int k = 0; k < size; k++) last.Ion[c][k] += 0.5f * h * (x[k] + y[k]); }
                    loose[i] = (depth, now, rate, last.Ion, ionRate);
                    for (int d = 0; d < nd; d++) foreach (int e in within[d]) { float* to = sum[d].P; for (int k = 0; k < size; k++) to[k] += piece[e][k]; }
                    for (int d = 0; d < nd; d++) foreach (int e in within[d]) { float* to = sum[d].P; for (int k = 0; k < size; k++) to[k] += now[e][k]; }
                    for (int c = 0; c < nc; c++) { float* to = sum[nd + c].P; for (int k = 0; k < size; k++) to[k] += last.Ion[c][k]; }
                });
                // 途中の層 e で次の散漫散乱を受ける分
                const int chunk = 4; var jobs = (from i in here from d in Enumerable.Range(0, signals) from e in Enumerable.Range(0, (depth + chunk - 1) / chunk) select (I: i, D: d, From: 1 + e * chunk)).ToArray();
                Parallel.ForEach(Partitioner.Create(jobs, EnumerablePartitionerOptions.NoBuffering), options, job =>
                {
                    var (i, d, from) = job; int n = Of(i).Count, batches = Pad(i) / w, l0 = sources[i].L, points = sources[i].Points.Length; using var own = new NativeBuffer<float>(2 * Square(i));
                    for (int e = from; e < from + chunk && e <= depth; e++)
                    {
                        int l = (l0 + e) % L, rows = offset[l][^1]; if (rows == 0) continue; float* c = C[i][e]!.P; long stride = 2L * w * points * rows; using var y = new NativeBuffer<float>(stride * batches); var (one, two) = Between(l, depth - e, depth);
                        for (int j = 0; j < stack.Layers[l].Sites.Length; j++)
                        {
                            int m = offset[l][j + 1] - offset[l][j]; if (m == 0) continue; int type = stack.Layers[l].Sites[j].Type; var p = d < nd ? null : P[type][d - nd]; float[] v;
                            if (!W.TryGetValue((l, j), out var table)) { if (p == null) continue; v = p; } // 電離だけを読む席
                            else
                            {
                                v = table[one.S][d]; if (one.V != 1 || two.V != 0) { var (a, b) = (v, table[two.S][d]); v = new float[a.Length]; for (int x = 0; x < v.Length; x++) v[x] = one.V * a[x] + two.V * b[x]; }
                                if (p != null) v = [.. v.Zip(p, (a, b) => a + b)];
                            }
                            fixed (float* pv = v) for (int k = 0; k < points; k++) { long shift = 2L * w * ((long)k * rows + offset[l][j]); Apply(pv, m, species[type].WideSize, c + shift, y.P + shift, stride, batches); }
                        }
                        Rank(c, y.P, points * rows, n, own.P, own.P + Square(i));
                    }
                    var to = sums[i][d]; float g = (float)f; lock (to) for (long x = 0; x < 2 * Square(i); x++) to.P[x] += g * own.P[x];
                });
                // 読み取り: 手間の大きい席は、1 つずつ全部のスレッドで
                var got = new ConcurrentDictionary<int, (float[][] Wide, float[][] Narrow)>(); double Work(int i) => (double)Of(i).Count * (Of(i).Wide.Entries + Of(i).Narrow.Entries); double fair = here.Sum(Work) / options.MaxDegreeOfParallelism; int[] large = [.. here.Where(i => Work(i) > fair)];
                foreach (int i in large) Read(i, options.MaxDegreeOfParallelism); Parallel.ForEach(here.Except(large), options, i => Read(i, 1));
                void Read(int i, int threads)
                {
                    var x = Of(i); int n = x.Count; if (sources[i].Fixed.Length > 1) foreach (var b in sums[i]) Average(b.P, n, x.M, x.Partner, sources[i].Fixed);
                    var list = sums[i].Select(b => ((nint)b.P, (nint)(b.P + Square(i)))).ToArray(); var (read1, read2) = got[i] = (x.Wide.Read(list, n, threads), x.Narrow.Read(list, n, threads)); foreach (var b in sums[i]) b.Dispose(); A[i][depth].Dispose(); var after = drift.After(depth);
                    foreach (var (to, rest) in new[] { (read2, x.NarrowRest), (read1, x.WideRest) }) for (int d = 0; d < signals; d++) for (int e = 0; e < nx; e++) { float g = (float)(Share(d, e, depth, after) / stack.Area); float[] y = to[d], z = rest[e]; for (int k = 0; k < y.Length; k++) y[k] += g * z[k]; }
                }
                foreach (var x in sites) if (levels[x.L].Contains(depth)) { var (i, g) = origin[x]; var y = Of(i); W[x][depth] = [.. got[i].Wide.Select(v => Move(v, y.WideWaves, y.WidePartner, g!))]; narrow[x][depth] = [.. got[i].Narrow.Select(v => Move(v, y.NarrowWaves, y.NarrowPartner, g!))]; }
                report?.Invoke(share + (1 - share) * (depth + 1.0) * (depth + 1.0) / S / S);
            }
            #endregion

            #region 3. もとの層・席ごとの表へ移す
            var tail = Tail(exit, emitters, rings, bessel, options);
            for (int last = 0; last < Lf; last++) if (exit.Surfaces[last] is { } surface) for (int s = 0; s < surface.Depth; s++)
                    {
                        int whole = (surface.Depth / Lf + 1) * Lf + last, own = (whole - s) % Lf, l = joined[own].Layer, depth = Joined(whole) - Joined(whole - s); var (one, two) = Between(l, depth, int.MaxValue);
                        for (int n = 0; n < fine.Layers[own].Sites.Length; n++)
                        {
                            int j = joined[own].First + n, type = stack.Layers[l].Sites[j].Type; var x = species[type]; int size = x.NarrowSize;
                            for (int d = 0; d < signals; d++)
                            {
                                var to = surface.W[d][s][n]; void Write(Func<int, int, (float Re, float Im)> value) { for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++) { var (re, im) = value(mu, nu); to[mu * size + nu] = re; if (nu > mu) to[nu * size + mu] = im; } }
                                if (x.Count > 0) { float[] a = narrow[(l, j)][one.S][d], b = narrow[(l, j)][two.S][d]; Write((mu, nu) => { var (r1, i1) = Get(a, size, mu, nu); var (r2, i2) = Get(b, size, mu, nu); return (one.V * r1 + two.V * r2, one.V * i1 + two.V * i2); }); }
                                else if (x.NarrowRest.Length > 0) // 源の関数が 1 つも残らない弱い種類: 自由に飛ぶとして数える
                                {
                                    var after = drift.After(depth); var all = new float[x.NarrowRest[0].Length]; for (int e = 0; e < nx; e++) { float g = (float)(Share(d, e, depth, after) / stack.Area); var y = x.NarrowRest[e]; for (int k = 0; k < all.Length; k++) all[k] += g * y[k]; }
                                    Write((mu, nu) => Get(all, size, mu, nu));
                                }
                                if (d < nd && tail[fine.Layers[own].Sites[n].Type] is { } add) for (int k = 0; k < to.Length; k++) to[k] += add[d][k];
                            }
                        }
                    }
            #endregion
        }
        finally { foreach (var x in C) foreach (var y in x) y?.Dispose(); foreach (var x in A) if (x != null) foreach (var y in x.Values) y.Dispose(); foreach (var x in sums.Values) foreach (var y in x) y.Dispose(); }
        return FormattableString.Invariant($"scattered electrons: {L} layers per period, {ns} of {sites.Length} sites solved with up to {species.Max(x => x.Count)} functions, {sources.Average(x => x.Points.Length):f1} of {n1} x {n2} sets of {cosets.First(c => c != null)!.Count} plane waves up to {band:f0} nm-1, {levels.Average(x => x.Count):f0} depths");
    }

    /// <summary>入射側の波の帯域 (WaveBand) の外で環に入る弾性散乱 [種類][環]: 原子どうしの干渉を無視して、席ごとに数える。W_μν = ∫_{環のうち q > WaveBand} a_μ* a_ν d²q / 面積、a_μ(q) = ⟨τ⟩ × 基底 μ の Hankel 変換 (その後の散乱は無視)</summary>
    static float[][]?[] Tail(StemExitWaves exit, Emitter?[] emitters, (double Inner, double Outer)[] rings, BesselTable bessel, ParallelOptions options)
    {
        double band = exit.Settings.WaveBand; var tail = new float[exit.Tables.Length][][]; if (!rings.Any(r => r.Outer > band + 1e-6)) return tail;
        Parallel.For(0, tail.Length, options, type =>
        {
            var t = exit.Tables[type]; if (t.Count == 0 || t.Part == StemStack.Part.Thermal || emitters[type] is not { } e) return; int size = t.Waves.Length, nr = t.R.Length;
            tail[type] = [.. rings.Select(ring =>
            {
                var sum = new float[size * size]; double from = Math.Max(ring.Inner, band), width = ring.Outer - from; if (width < 1e-6) return sum; int panels = Math.Max(1, (int)Math.Ceiling(width / 3)); var a = new Complex[size]; var total = new Complex[size * size];
                for (int panel = 0; panel < panels; panel++)
                {
                    var rule = new GaussLegendreRule(from + panel * width / panels, from + (panel + 1) * width / panels, 6);
                    for (int k = 0; k < 6; k++)
                    {
                        double q = rule.Abscissas[k], v = rule.Weights[k] * TwoPi * q / exit.Stack.Area; var j = new Dictionary<int, double[]>(); // |m| ごとの Bessel 関数 × 重み
                        for (int mu = 0; mu < size; mu++) { var (m, b) = t.Waves[mu]; m = Math.Abs(m); if (!j.TryGetValue(m, out var y)) j[m] = y = [.. Enumerable.Range(0, nr).Select(i => bessel[m, TwoPi * q * t.R[i]] * t.WR[i] / t.Size[i])]; Complex s = 0; for (int i = 0; i < nr; i++) s += y[i] * b[i] * e.Average[i]; a[mu] = s; }
                        for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++) if (t.Waves[mu].M == t.Waves[nu].M) total[mu * size + nu] += v * Complex.Conjugate(a[mu]) * a[nu];
                    }
                }
                for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++) { var z = total[mu * size + nu]; sum[mu * size + nu] = (float)z.Real; if (nu > mu) sum[nu * size + mu] = (float)z.Imaginary; }
                return sum;
            })];
        });
        return tail;
    }
}
