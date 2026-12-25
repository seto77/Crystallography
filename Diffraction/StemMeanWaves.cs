using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261223Cl 新規: 収束した入射の波を、面の上の波数 q の格子点の平面波の集まりで表す。格子は、面内の逆格子 B₁・B₂ を M₁ × M₂ に細かく分けたもの。
/// <para>点は「その点がいちばん近い領域」(セル) を代表し、セルのうち収束の円に入る面積の割合を重みにする (縁の凹凸による誤差を残さない)。
/// ビームから角 α の円錐は、傾いた面の上でも同じ半径の円になり、中心だけがずれる (<see cref="StemStack.Center"/>)。</para>
/// <para>差が B₁・B₂ の整数の和になる点 (同じ組) だけが、同じ出口の波へ散らばって干渉する。</para></summary>
internal sealed class StemIncidentGrid
{
    public readonly StemStack Stack; public readonly int M1, M2; public readonly DirectionCell Cell;
    /// <summary>格子点の整数の座標、波数 (nm⁻¹)、重み (和が 1)</summary>
    public readonly (int I, int J)[] Points; public readonly (double X, double Y)[] Q; public readonly double[] Weight;
    /// <summary>組ごとの、点の番号</summary>
    public readonly int[][] Groups;
    /// <summary>収束の円の半径 (nm⁻¹) と、セルが円に入る面積の割合の和</summary>
    public readonly double Aperture; readonly double sum; readonly (double X, double Y) center;
    /// <summary>参照計算 (超格子の上の 1 つのプローブ) との比較用: 点ごとの振幅を √重み とする</summary>
    public bool AmplitudeWeights { get; init; }
    /// <summary>261224Cl 追加: 節点 (<see cref="StemLensNodes"/>) の格子。収束の円より少し外までの点を、重みを掛けずに使う</summary>
    public readonly bool Nodes;

    /// <param name="aperture">収束の円の半径 (sin α / λ、nm⁻¹)</param>
    public StemIncidentGrid(StemStack stack, double aperture, int m1, int m2, double margin = double.NaN)
    {
        (Stack, M1, M2, Aperture) = (stack, m1, m2, aperture); (double X, double Y) e1 = (stack.B1.X / m1, stack.B1.Y / m1), e2 = (stack.B2.X / m2, stack.B2.Y / m2); Cell = new(e1, e2); center = stack.Center(aperture);
        Nodes = !double.IsNaN(margin); double reach = aperture + (Nodes ? margin : Cell.Radius), c1 = m1 * (center.X * stack.A1.X + center.Y * stack.A1.Y), c2 = m2 * (center.X * stack.A2.X + center.Y * stack.A2.Y), r1 = m1 * reach * Math.Sqrt(stack.A1.X * stack.A1.X + stack.A1.Y * stack.A1.Y), r2 = m2 * reach * Math.Sqrt(stack.A2.X * stack.A2.X + stack.A2.Y * stack.A2.Y);
        if (4 * r1 * r2 > 6e6) throw new InvalidOperationException("The angular resolution is too fine for this convergence angle. Use a coarser angular resolution.");
        var points = new List<(int, int)>(); var q = new List<(double, double)>(); var weight = new List<double>();
        for (int j = (int)Math.Floor(c2 - r2); j <= c2 + r2 + 1; j++) for (int i = (int)Math.Floor(c1 - r1); i <= c1 + r1 + 1; i++)
            {
                double x = i * e1.X + j * e2.X, y = i * e1.Y + j * e2.Y, share = Nodes ? (x - center.X) * (x - center.X) + (y - center.Y) * (y - center.Y) <= reach * reach ? 1 : 0 : Cell.Overlap([(x - center.X, y - center.Y, aperture)]);
                if (share > 1e-9) { points.Add((i, j)); q.Add((x, y)); weight.Add(share); }
            }
        sum = Nodes ? 1 : weight.Sum(); Points = [.. points]; Q = [.. q]; Weight = [.. weight.Select(x => x / sum)];
        Groups = [.. Points.Select((p, n) => (Key: (((p.I % m1) + m1) % m1, ((p.J % m2) + m2) % m2), n)).GroupBy(x => x.Key).Select(g => g.Select(x => x.n).ToArray())];
    }
    (double X, double Y, double R) Disc(int n) => (Q[n].X - center.X, Q[n].Y - center.Y, Aperture);
    /// <summary>方向の刻みが step (rad) 以下になる格子。分割の数は、射影しない周期の長さで決める (小さな傾きで変わらないように)。面内の操作で A₁ と A₂ が混ざる結晶では、両方を同じ数にする (格子が対称になる)</summary>
    public static StemIncidentGrid ForStep(StemStack stack, double aperture, double step, StemStack.Operation[] symmetry)
    {
        double h = stack.K * Math.Sin(step); int m1 = Math.Max(1, (int)Math.Ceiling(1 / (stack.Width.Across1 * h) - 1e-9)), m2 = Math.Max(1, (int)Math.Ceiling(1 / (stack.Width.Across2 * h) - 1e-9));
        return symmetry.All(g => g.Fits(m1, m2)) ? new(stack, aperture, m1, m2) : new(stack, aperture, Math.Max(m1, m2), Math.Max(m1, m2));
    }
    /// <summary>対称操作で移り合う組の代表と、移り合う組の数。操作は、方向の格子をそれ自身に重ねるもの (<see cref="StemStack.Operation.Fits"/>) だけであること</summary>
    public (int Group, int Count)[] Representatives(StemStack.Operation[] symmetry)
    {
        var index = new Dictionary<(int, int), int>(); (int, int) Key(int i, int j) => (((i % M1) + M1) % M1, ((j % M2) + M2) % M2); for (int g = 0; g < Groups.Length; g++) index[Key(Points[Groups[g][0]].I, Points[Groups[g][0]].J)] = g;
        return [.. Groups.Select((members, g) => { int[] orbit = [.. symmetry.Select(o => o.Wave(Points[members[0]].I, Points[members[0]].J, M1, M2)).Select(p => index[Key(p.H, p.K)]).Distinct()]; return (Group: g, orbit.Length, First: orbit.Min()); }).Where(x => x.First == x.Group).Select(x => (x.Group, x.Length))];
    }
    /// <summary>方向の刻み (rad)。2 つの向きのうち、粗いほう (傾いた面では、傾きの分だけ指定より粗くなることがある)</summary>
    public double Step => Math.Asin(Math.Min(1, Math.Max(Math.Sqrt(Stack.B1.X * Stack.B1.X + Stack.B1.Y * Stack.B1.Y) / M1, Math.Sqrt(Stack.B2.X * Stack.B2.X + Stack.B2.Y * Stack.B2.Y) / M2) / Stack.K));
    /// <summary>セルがすべて収束の円に入る点の重み</summary>
    public double Full => 1 / sum;
    /// <summary>入射の 2 つの点の組の重み (セルのうち、両方が収束の円に入る面積の割合)。a = b なら <see cref="Weight"/></summary>
    public double PairWeight(int a, int b) => Nodes ? 1 : a == b ? Weight[a] : AmplitudeWeights ? Math.Sqrt(Weight[a] * Weight[b]) : Cell.Overlap([Disc(a), Disc(b)]) / sum;
    /// <summary>入射の組 (a, b) が、どちらも q に出て干渉するときの重み (収束の円と検出器の環の、共通部分の面積の割合)。縁にかからなければ、組の重み × 検出器の割合と同じ</summary>
    public double DetectorWeight(int a, int b, (double X, double Y) q, double inner, double outer)
    {
        if (AmplitudeWeights) return PairWeight(a, b) * Stack.Share(Cell, q.X, q.Y, inner, outer);
        double Inside(double r) { if (!(r > 0)) return 0; var c = Stack.Center(r); return Cell.Overlap([Disc(a), Disc(b), (q.X - c.X, q.Y - c.Y, r)]); }
        return Math.Max(Inside(outer) - Inside(inner), 0) / sum;
    }
}

/// <summary>261223Cl 新規: 入射側の波。熱振動を平均した透過関数の中を、入射の平面波ごとに進める (単位胞の周期の中のマルチスライス)。
/// <para>入射の組ごとに、対 (a, b) の B_ab を求める。平均の波のまま検出器に入る分は B_ab = Σ_p D(p) A*_pa A_pb、
/// 散らされてから入る分 (熱散漫散乱) は B_ab = Σ_層 Σ_席 c_a† W c_b (c は層に入る波の局所の基底の成分、W は <see cref="StemExitWaves"/>)。入射の波の強度を 1 とする。
/// 電離 (EDX) も同じ形で、平均の波による分は B_ab = Σ_層 ∫⟨w_l⟩ψ_a* ψ_b (w_l は、層 l を通る電子が、通った位置で殻を電離する確率)。</para>
/// <para>波は単精度で進める (丸めは 1 層あたり 1e-7 ほどで、数百層でも強度の 1e-5 以下)。和は倍精度で取る。</para></summary>
internal sealed unsafe partial class StemMeanWaves
{
    public readonly StemStack Stack; public readonly StemSiteTable[] Tables; public readonly StemSiteSettings Settings; public readonly int N1, N2;
    readonly float[][] tRe, tIm; readonly LaneFft<float> f1, f2; readonly Radial[][] radials; readonly (int Cos, int Sin)[][] functions; readonly Patch[] patches; readonly Emitter?[][] emitters; // [層][格子の点 (列、行)]、[席の種類]、[席の種類][基底]、[層]、[電離の殻][層]
    readonly int[] cells = new int[2], ranges = new int[2]; // 席のまわりの格子の点の、行と列の番号のずらし (単位胞の数) と、番号の範囲
    /// <summary>局所の基底のうち、動径の関数が同じ ±m の組 (m ≥ 0) と、cos mθ・sin mθ を掛けた係数の番号 (m = 0 では Sin = −1)、動径の関数 (<see cref="StemSiteTable.Local"/>)</summary>
    readonly record struct Radial(int M, int Cos, int Sin, double[] Table);
    /// <summary>席 Site のまわりの格子の点のうちの、1 列。行 Row から Count 点。行と列の番号は、負にならないように単位胞の数の分だけずらしてあり、格子の大きさで割った余りが、格子の中の番号になる。At は係数の始まり</summary>
    readonly record struct Strip(int Site, int Row, int Column, int Count, long At);
    /// <summary>1 つの層の、席のまわりの格子の点 (列の順) と、その係数 [列][関数 4 つの組][点][関数]。First は、格子の列ごとの始まりの番号。Offset は、席ごとの組の始まりの番号 (最後は組の総数)</summary>
    sealed record Patch(Strip[] Strips, int[] First, float[] Table, int[] Offset);
    /// <summary>層の格子の点のうち、電離の確率の効くものの行 (確率が正の点が先で Positive 個、その後に負の点。それぞれ列の順) と、√(|確率| / 格子の点の数)、正・負のそれぞれの、格子の列ごとの始まりの番号。
    /// 確率の大きさの和の 1e-5 にしかならない、遠くの小さい所は省く</summary>
    sealed record Emitter(int[] Row, double[] Root, int Positive, int[][] First);
    const int SiteBatch = 8; // W を混ぜた行列を、一度に何席分作るか
    const int Together = 4; // 同時に進める入射の方向の束の数の上限。席のまわりの係数の表 (1 席あたり 0.5 MB ほど) を読む回数を減らす
    int Pitch => N2 | 1; // 面内の格子の波の、行の間隔。奇数にして、1 つの列の値がキャッシュの同じ所に集まらないようにする
    /// <summary>続けて進める層の数。同じ束の波を何層か続けて進めれば、波がキャッシュに残る。その間の成分などを溜めておくので、溜める量 (each = 1 層の分、byte) を 64 MB ほどまでにする</summary>
    static int Chunk(double each) => (int)Math.Clamp(6.4e7 / each, 1, 16);

    public StemMeanWaves(StemStack stack, StemSiteTable[] tables, StemSiteSettings settings, ParallelOptions options, IonizationData[]? channels = null)
    {
        Stack = stack; Tables = tables; Settings = settings; double band = settings.WaveBand;
        N1 = LaneFft<float>.GoodSize((int)Math.Ceiling(settings.Oversampling * band * Math.Sqrt(stack.A1.X * stack.A1.X + stack.A1.Y * stack.A1.Y)) + 2); N2 = LaneFft<float>.GoodSize((int)Math.Ceiling(settings.Oversampling * band * Math.Sqrt(stack.A2.X * stack.A2.X + stack.A2.Y * stack.A2.Y)) + 2);
        f1 = new(N1); f2 = new(N2);
        double Points(int t) => Math.PI * tables[t].LocalRadius * tables[t].LocalRadius * N1 * N2 / stack.Area; StemMultislice.Workers(1, 0, 24.0 * N1 * N2 * stack.Layers.Length + 4 * stack.Layers.Sum(l => l.Sites.Sum(x => Points(x.Type) * (tables[x.Type].Waves.Length + 3)))); // メモリが足りなければ、ここで断る
        var mean = Enumerable.Range(0, stack.Layers.Length).Select(l => stack.MeanTransmission(tables, l, N1, N2, band, options)).ToArray(); double f = 1.0 / N1 / N2;
        tRe = [.. mean.Select(t => Enumerable.Range(0, t.Length).Select(i => (float)(t[i % N1 * N2 + i / N1].Real * f)).ToArray())]; tIm = [.. mean.Select(t => Enumerable.Range(0, t.Length).Select(i => (float)(t[i % N1 * N2 + i / N1].Imaginary * f)).ToArray())];
        radials = [.. tables.Select(t => { int count = 0; return t.Waves.Select((x, mu) => (x.M, Mu: mu)).Where(x => x.M >= 0).Select(x => { var f = new Radial(x.M, count, x.M == 0 ? -1 : count + 1, t.Local[x.Mu]); count += x.M == 0 ? 1 : 2; return f; }).ToArray(); })];
        functions = [.. tables.Select((t, i) => { int[] mirrored = t.Mirrored(); var x = new (int, int)[t.Waves.Length]; int n = 0; for (int mu = 0; mu < x.Length; mu++) if (t.Waves[mu].M >= 0) { var f = radials[i][n++]; x[mu] = x[mirrored[mu]] = (f.Cos, f.Sin); } return x; })];
        foreach (var (a, b, n) in new[] { (0, stack.B1, N1), (1, stack.B2, N2) })
        {
            var reach = stack.Layers.SelectMany(l => l.Sites).Select(x => (At: x.X * b.X + x.Y * b.Y, Width: tables[x.Type].LocalRadius * Math.Sqrt(b.X * b.X + b.Y * b.Y))).ToArray();
            cells[a] = Math.Max((int)Math.Ceiling(reach.Max(x => x.Width - x.At)), 0); ranges[a] = (int)((cells[a] + reach.Max(x => x.Width + x.At)) * n) + 2;
        }
        patches = new Patch[stack.Layers.Length]; Parallel.For(0, patches.Length, options, l => patches[l] = Around(stack.Layers[l].Sites));
        emitters = [.. (channels ?? []).Select(data => Enumerable.Range(0, stack.Layers.Length).Select(l =>
        {
            if (stack.Ionization(l, data, N1, N2, settings.Oversampling / 2 * band, options) is not { } p) return null;
            double[] sorted = [.. p.Select(Math.Abs).OrderDescending()]; double rest = 1e-5 * sorted.Sum(); int keep = sorted.Length; while (keep > 1 && (rest -= sorted[keep - 1]) > 0) keep--; double least = Math.Max(sorted[keep - 1], double.Epsilon);
            int[] at = [.. Enumerable.Range(0, p.Length).Where(i => Math.Abs(p[i]) >= least).OrderBy(i => p[i] < 0).ThenBy(i => i % N2).ThenBy(i => i)]; int positive = at.Count(i => p[i] > 0);
            int[] First(int from, int to) { var first = new int[N2 + 1]; for (int k = from; k < to; k++) first[at[k] % N2 + 1]++; first[0] = from; for (int c = 0; c < N2; c++) first[c + 1] += first[c]; return first; }
            return new Emitter([.. at.Select(i => i / N2)], [.. at.Select(i => Math.Sqrt(Math.Abs(p[i]) / N1 / N2))], positive, [First(0, positive), First(positive, at.Length)]);
        }).ToArray())];
    }
    /// <summary>席のまわり (<see cref="StemSiteTable.LocalRadius"/> の中) の格子の点と、そこでの基底の値 F(r) cos mθ・F(r) sin mθ (× 格子の点 1 つの面積)</summary>
    Patch Around(StemStack.Site[] sites)
    {
        var (a1, a2, b1, b2) = (Stack.A1, Stack.A2, Stack.B1, Stack.B2); int s1 = cells[0] * N1, s2 = cells[1] * N2; var found = new List<(int Site, int Row, int Column, int Count)>(); (double X, double Y) From(StemStack.Site s, int row, int column) { double u = (double)(row - s1) / N1, v = (double)(column - s2) / N2; return (u * a1.X + v * a2.X - s.X, u * a1.Y + v * a2.Y - s.Y); }
        for (int j = 0; j < sites.Length; j++)
        {
            double reach = Tables[sites[j].Type].LocalRadius, u = (sites[j].X * b1.X + sites[j].Y * b1.Y + cells[0]) * N1, v = (sites[j].X * b2.X + sites[j].Y * b2.Y + cells[1]) * N2, du = reach * Math.Sqrt(b1.X * b1.X + b1.Y * b1.Y) * N1, dv = reach * Math.Sqrt(b2.X * b2.X + b2.Y * b2.Y) * N2;
            for (int column = (int)Math.Ceiling(v - dv); column <= v + dv; column++)
            {
                int start = 0, count = 0; for (int row = (int)Math.Ceiling(u - du); row <= u + du; row++) { var (x, y) = From(sites[j], row, column); if (x * x + y * y < reach * reach && count++ == 0) start = row; }
                if (count > 0) found.Add((j, start, column, count));
            }
        }
        int[] offset = new int[sites.Length + 1]; for (int j = 0; j < sites.Length; j++) offset[j + 1] = offset[j] + (Tables[sites[j].Type].Waves.Length + 3) / 4; int Sets(int j) => offset[j + 1] - offset[j];
        var strips = new List<Strip>(); long at = 0; foreach (var (site, row, column, count) in found.OrderBy(x => x.Column % N2).ThenBy(x => x.Site)) { strips.Add(new(site, row, column, count, at)); at += 4L * Sets(site) * count; }
        var first = new int[N2 + 1]; foreach (var s in strips) first[s.Column % N2 + 1]++; for (int c = 0; c < N2; c++) first[c + 1] += first[c]; var table = new float[at]; double area = Stack.Area / N1 / N2;
        foreach (var s in strips) for (int k = 0; k < s.Count; k++)
            {
                var (x, y) = From(sites[s.Site], s.Row + k, s.Column); double r = Math.Sqrt(x * x + y * y), u = r / StemSiteTable.LocalStep; int i = (int)u, order = 0; u -= i; var turn = r > 0 ? new Complex(x / r, y / r) : Complex.One; var angular = new Complex(area, 0);
                foreach (var (m, cos, sin, f) in radials[sites[s.Site].Type]) // m の小さい順
                {
                    while (order < m) { angular *= turn; order++; } double value = f[i] + u * (f[i + 1] - f[i]);
                    table[s.At + (cos / 4 * s.Count + k) * 4 + cos % 4] = (float)(value * angular.Real); if (sin >= 0) table[s.At + (sin / 4 * s.Count + k) * 4 + sin % 4] = (float)(value * angular.Imaginary);
                }
            }
        return new([.. strips], first, table, offset);
    }

    /// <summary>r 個の方向の組を 1 つ解くのに要るメモリの見積もり (byte): 組ごとに要る分と、その中で並べて動く計算の列 1 本ごとに要る分。行列の積 (native) が扱える大きさ (2³⁰ 要素) を超えるときは例外</summary>
    public (double Group, double Thread) Bytes(int r, int thicknesses, int detectors, int defocuses)
    {
        double np = Math.PI * Settings.WaveBand * Settings.WaveBand * Stack.Area, most = Tables.Max(t => t.Waves.Length), sites = Stack.Layers.Max(l => l.Sites.Length); int nc = emitters.Length, ns = detectors + nc;
        if (r * Math.Max(1.05 * np, emitters.Select(e => e.Max(x => x?.Row.Length ?? 0)).DefaultIfEmpty(0).Max()) > 1 << 30) throw new InvalidOperationException("The unit cell is too large for this convergence angle.");
        double kept = 16.0 * r * (most * sites + emitters.Sum(e => e.Max(x => x?.Row.Length ?? 0))); int w = Vector<float>.Count, batches = (r + w - 1) / w;
        return (np * 8.0 * Stack.Layers.Length + 24.0 * r * np + 8.0 * batches * w * N1 * Pitch + kept * Chunk(kept) + 16.0 * r * r * ((2 * ns + detectors) * thicknesses + nc + defocuses + 3) + 16 * most * most * Math.Min(sites, SiteBatch) * thicknesses * ns + 1e6,
            8.0 * Math.Min(Together, batches) * (2 * Math.Max(N1, N2) + patches.Max(p => p.Offset[^1]) * 4 + 100) * w + 1e5);
    }

    /// <summary>1 つの組の結果。[信号][厚さ][b·r + a] (信号は、検出器の環、その後に電離の殻) に、組の重みを掛けた B_ab (r = 組の点の数)。
    /// 照射位置 x の強度は Σ_ab B_ab e^{2πi (q_a − q_b)·x}。Transmitted は、出口での弾性の波の強度 (重みつきの和)</summary>
    internal sealed record Group(int[] Members, Complex[][][] Elastic, Complex[][][] Diffuse, double[] Transmitted);

    /// <summary>1 本の計算の列が使う作業場所 (同時に進める入射の方向の束の分): 席の 1 列の点の波、席ごとの基底の成分 [束][関数 4 つの組][関数][実部, 虚部]、FFT 用 2 つ</summary>
    sealed class Work(int together, int n, int sets, int longest) : IDisposable
    {
        static readonly int w = Vector<float>.Count; public readonly NativeBuffer<float> Moved = new(2L * together * longest * w + 1), Coefficient = new(8L * together * sets * w + 1), U1 = new(2L * together * n * w), U2 = new(2L * together * n * w);
        public void Dispose() { Moved.Dispose(); Coefficient.Dispose(); U1.Dispose(); U2.Dispose(); }
    }

    /// <param name="members">入射の組 (<see cref="StemIncidentGrid.Groups"/> の 1 つか、その一部)</param>
    /// <param name="exits">求める厚さごとの、出口の位置 (通り抜けた層の数) と混ぜる重み (<see cref="StemStack.Exits"/>)</param>
    /// <param name="detectors">検出器の環 (sin θ / λ)。null なら density だけを求める</param>
    /// <param name="waves">出口側の波。null なら、散らされた電子の分は求めない</param>
    /// <param name="density">[入口からの層][席]: 走査で平均した入射の波の密度行列 Σ_a w_a c_a c_a† を足し込む (<see cref="StemExitWaves.Surface.W"/> と同じ詰め方。null なら要らない)</param>
    /// <param name="count">この組が代表する組の数 (<see cref="StemIncidentGrid.Representatives"/>)。結果はどれも、この数を掛けたもの</param>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public Group Run(StemIncidentGrid grid, int[] members, (int Layers, double Weight)[][] exits, (double Inner, double Outer)[]? detectors, StemExitWaves? waves, float[][][]? density = null, int count = 1, int threads = 1, Func<bool>? cancelled = null, StemLowWaves? low = null, StemLowWaves? keep = null) // 261224Cl low = 出口の波を、解く代わりに補間で作る (弾性の、角の小さい分だけ)、keep = 出口の波を控え、角の小さい分を除いて足す
    {
        int r = members.Length, layers = Stack.Layers.Length, nd = detectors?.Length ?? 0, nc = detectors == null || low != null ? 0 : emitters.Length, ns = nd + nc, nt = exits.Length, top = exits.Max(e => e.Max(x => x.Layers)), w = Vector<float>.Count, batches = (r + w - 1) / w, together = Math.Clamp((batches + threads - 1) / Math.Max(threads, 1), 1, Together); double band = low?.Band ?? Settings.WaveBand; var (b1, b2) = (Stack.B1, Stack.B2);
        var options = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(threads, 1) }; void Each(int count, Action<int> body) { if (threads <= 1 || count == 1) for (int i = 0; i < count; i++) body(i); else Parallel.For(0, count, options, body); }
        // 出口の波数 q = origin + h b₁ + k b₂ (|q| ≤ band)。h ごとに、k は切れ目なく並ぶ
        int first = members.MinBy(n => grid.Q[n].X * grid.Q[n].X + grid.Q[n].Y * grid.Q[n].Y); var origin = grid.Q[first]; var lines = new List<(int H, int K, int P, int Count)>(); var qx = new List<double>(); var qy = new List<double>();
        int m1 = (int)(band * Math.Sqrt(Stack.A1.X * Stack.A1.X + Stack.A1.Y * Stack.A1.Y) + Math.Abs(origin.X * Stack.A1.X + origin.Y * Stack.A1.Y)) + 1, m2 = (int)(band * Math.Sqrt(Stack.A2.X * Stack.A2.X + Stack.A2.Y * Stack.A2.Y) + Math.Abs(origin.X * Stack.A2.X + origin.Y * Stack.A2.Y)) + 1;
        for (int h = -m1; h <= m1; h++)
        {
            int start = 0, length = 0;
            for (int k = -m2; k <= m2; k++) { double x = origin.X + h * b1.X + k * b2.X, y = origin.Y + h * b1.Y + k * b2.Y; if (x * x + y * y > band * band || !Stack.Propagates(x, y)) continue; if (length++ == 0) start = k; qx.Add(x); qy.Add(y); }
            if (length > 0) lines.Add((h, start, qx.Count - length, length));
        }
        int np = qx.Count; var line = lines.ToArray(); int At(int h, int k) { int i = Array.FindIndex(line, l => l.H == h && k >= l.K && k < l.K + l.Count); return i < 0 ? throw new InvalidOperationException("An incident direction lies outside the band of the mean waves.") : line[i].P + k - line[i].K; }
        // 波 [束][p][実部 w, 虚部 w] (束 = 入射の方向 w 本) は、出口の位置でだけ作る。層から層へは、第 1 の向きは波数・第 2 の向きは位置の、面内の格子の波 [束][行][列][虚部 w, 実部 w] (e^{2πi origin·r} を除いた、周期の揃った部分) で受け渡す
        using var wave = new NativeBuffer<float>(2L * np * w * batches); float* psi = wave.P; long size = 2L * np * w; int pitch = Pitch; using var mixedWave = new NativeBuffer<float>(2L * N1 * pitch * w * batches); var offset = new (int H, int K)[r]; int[] lineRow = [.. line.Select(l => ((l.H % N1) + N1) % N1)];
        for (int a = 0; a < r; a++)
        {
            int h = (grid.Points[members[a]].I - grid.Points[first].I) / grid.M1, k = (grid.Points[members[a]].J - grid.Points[first].J) / grid.M2; offset[a] = (h, k); psi[a / w * size + 2L * At(h, k) * w + a % w] = 1;
            float* to = mixedWave.P + 2L * (a / w * (long)N1 + ((h % N1) + N1) % N1) * pitch * w + a % w; for (int c = 0; c < N2; c++) { var (sin, cos) = Math.SinCos(2 * Math.PI * ((long)k * c % N2) / N2); (to[2L * c * w], to[(2L * c + 1) * w]) = ((float)sin, (float)cos); }
        }
        // 層の間の伝播の位相 [実部 np, 虚部 np]
        float[][] step = [.. Enumerable.Range(0, layers).Select(l => { var f = new float[2 * np]; for (int p = 0; p < np; p++) { var (sin, cos) = Math.SinCos(2 * Math.PI * (Stack.Gap[l] * Stack.Rate(qx[p], qy[p]) + (l == layers - 1 ? qx[p] * Stack.Shift.X + qy[p] * Stack.Shift.Y : 0))); (f[p], f[np + p]) = ((float)cos, (float)sin); } return f; })];
        bool local = waves != null || density != null; int most = Tables.Max(t => t.Waves.Length), widest = patches.Max(p => p.Offset[^1]), longest = patches.Max(p => p.Strips.Select(s => s.Count).DefaultIfEmpty(0).Max()); var pool = new ConcurrentBag<Work>(); void WithWork(Action<Work> body) { if (!pool.TryTake(out var x)) x = new(together, Math.Max(N1, N2), widest, longest); try { body(x); } finally { pool.Add(x); } }
        // 格子の点での e^{2πi origin·r} = (行の値) × (列の値)。面内の格子の波は、これを除いた、周期の揃った部分だけを持つ
        (float Re, float Im)[] Turn(double each, int from, int count) => [.. Enumerable.Range(-from, count).Select(i => { var (sin, cos) = Math.SinCos(2 * Math.PI * i * each); return ((float)cos, (float)sin); })];
        var row = Turn((origin.X * Stack.A1.X + origin.Y * Stack.A1.Y) / N1, cells[0] * N1, ranges[0]); var column = Turn((origin.X * Stack.A2.X + origin.Y * Stack.A2.Y) / N2, cells[1] * N2, ranges[1]);
        int sites = Stack.Layers.Max(l => l.Sites.Length), chunk = Math.Min(Chunk(16.0 * r * (most * sites + (nc > 0 ? emitters.Sum(e => e.Max(x => x?.Row.Length ?? 0)) : 0))), Math.Max(top, 1)); var captured = new NativeBuffer<double>[chunk][]; // 続けて進める層ごと、電離の殻ごとの、√(確率) を掛けた波 [方向][格子の点]
        try
        {
            for (int m = 0; m < chunk; m++) { captured[m] = new NativeBuffer<double>[nc]; for (int c = 0; c < nc; c++) captured[m][c] = new(2L * r * emitters[c].Max(e => e?.Row.Length ?? 0) + 1); } var running = Enumerable.Range(0, nc).Select(_ => new Complex[r * r]).ToArray(); // 通り抜けた層までの電離の和
            var elastic = Enumerable.Range(0, ns).Select(_ => Enumerable.Range(0, nt).Select(_ => new Complex[r * r]).ToArray()).ToArray(); var diffuse = Enumerable.Range(0, ns).Select(_ => Enumerable.Range(0, nt).Select(_ => new Complex[r * r]).ToArray()).ToArray(); var transmitted = new double[nt]; var rimSum = new Complex[nd * nt][];
            // 検出器に入る出口の波と、割合の平方根
            double[] weight = new double[r * r]; for (int b = 0; b < r; b++) for (int a = 0; a <= b; a++) weight[b * r + a] = grid.PairWeight(members[a], members[b]);
            var inside = (detectors ?? []).Select(d => Enumerable.Range(0, np).Select(p => (P: p, Share: Stack.Share(grid.Cell, qx[p], qy[p], d.Inner, d.Outer), Part: low?.Part(qx[p], qy[p]) ?? 1 - (keep?.Part(qx[p], qy[p]) ?? 0))).Where(x => x.Share * x.Part > 0).ToArray()).ToArray(); double[][] root = [.. inside.Select(x => x.Select(y => Math.Sqrt(y.Share * y.Part)).ToArray())];
            // 縁の補正: 入射の組が収束の円の縁に、出口の波が検出器の縁にかかる項は、割合の積ではなく、共通部分の面積で数える (明視野 0〜α のように 2 つの縁が重なる検出器で大事)。
            // 差 [縁の方向の組 e(e + 1)/2 + f (f ≤ e)][出口の波]。縁にかからない方向との組の差は、縁の方向だけで決まる (e = f の値)
            int[] edge = [.. Enumerable.Range(0, r).Where(a => !grid.AmplitudeWeights && !grid.Nodes && grid.Weight[members[a]] < grid.Full * (1 - 1e-9))]; var rim = new (int[] P, double[][] Excess)[nd];
            for (int d = 0; d < nd; d++)
            {
                var (inner, outer) = detectors![d]; var cut = inside[d].Where(x => edge.Length > 0 && x.Share < 1).ToArray();
                var excess = new double[cut.Length > 0 ? edge.Length * (edge.Length + 1) / 2 : 0][]; rim[d] = ([.. cut.Select(x => x.P)], excess);
                if (cut.Length > 0) Each(edge.Length, e => { for (int f = 0; f <= e; f++) excess[e * (e + 1) / 2 + f] = [.. cut.Select(x => x.Part * (grid.DetectorWeight(members[edge[f]], members[edge[e]], (qx[x.P], qy[x.P]), inner, outer) - weight[edge[e] * r + edge[f]] * x.Share))]; });
            }
            const int block = 16; int blocks = (r + block - 1) / block; var levels = exits.SelectMany(e => e.Select(x => x.Layers)).ToHashSet(); Complex[][][] parts = local ? [.. Enumerable.Range(0, chunk).Select(_ => Enumerable.Range(0, sites).Select(_ => new Complex[(long)most * r]).ToArray())] : []; // 席のまわりの成分 [続けて進める層][席]
            Complex[][] mixed = waves != null ? [.. Enumerable.Range(0, Math.Min(sites, SiteBatch) * nt * ns).Select(_ => new Complex[most * most])] : []; var used = new bool[mixed.Length];
            for (int n = 0, end; ; n = end)
            {
                if (levels.Contains(n)) { if (low != null && n > 0) Each(batches, b => low.Fill(n, grid, members[(b * w)..Math.Min(r, (b + 1) * w)], offset[(b * w)..Math.Min(r, (b + 1) * w)], line, psi + b * size, size, w)); keep?.Keep(n, members, offset, line, psi, size, w); Exit(n); } if (n == top) break; if (low != null) { end = n + 1; while (!levels.Contains(end)) end++; continue; }
                if (cancelled?.Invoke() == true) throw new OperationCanceledException();
                end = n + 1; while (end - n < chunk && !levels.Contains(end)) end++; int begin = n, stop = end; // 出口の位置では、すべての方向の波が要る
                Each((batches + together - 1) / together, part => WithWork(x =>
                {
                    int from = part * together, some = Math.Min(together, batches - from);
                    for (int m = begin; m < stop; m++)
                    {
                        int l = m % layers; var here = Stack.Layers[l].Sites; Step((Vector<float>*)mixedWave.P + 2L * from * N1 * pitch, m + 1 == stop && levels.Contains(stop) ? (Vector<float>*)(psi + from * size) : null, some, l, step[l], np, line, lineRow, local ? patches[l] : null, row, column, captured[m - begin], from * w, r, x);
                        if (local) for (int j = 0; j < here.Length; j++) if (Tables[here[j].Type].Waves is { Length: > 0 } list) Collect((Vector<float>*)x.Coefficient.P, patches[l].Offset[j], patches[l].Offset[^1], list, functions[here[j].Type], parts[m - begin][j].AsSpan(from * w * list.Length, Math.Min(some * w, r - from * w) * list.Length));
                    }
                }));
                for (int m = begin; m < stop; m++)
                {
                    int l = m % layers; var here = Stack.Layers[l].Sites;
                    for (int c = 0; c < nc; c++) if (emitters[c][l] is { } emitter) // 電離の和 Σ_点 ψ_a* ψ_b × 確率 (負の点は引く)
                        {
                            int points = emitter.Row.Length, plus = emitter.Positive; var (to, values) = (running[c], captured[m - begin][c]);
                            Each(blocks, k => { int b0 = k * block, b1 = Math.Min(r, b0 + block); var A = new ReadOnlySpan<Complex>(values.P, points * r); foreach (var (from, some, sign) in new[] { (0, plus, 1.0), (plus, points - plus, -1.0) }) if (some > 0) Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, b1, b1 - b0, some, A[from..], points, A[(b0 * points + from)..], points, 1, to.AsSpan(b0 * r), r, sign); });
                        }
                    if (waves != null) Scatter(m, l, here, parts[m - begin]);
                    if (density != null) Each(here.Length, j => AddDensity(density[m][j], parts[m - begin][j], Tables[here[j].Type].Waves.Length));
                }
            }
            for (int d = 0; d < ns; d++) for (int t = 0; t < nt; t++) // 組の重みを掛け、下の三角を埋める
                    foreach (var (b, add) in new[] { (elastic[d][t], d < nd ? rimSum[d * nt + t] : null), (diffuse[d][t], null) })
                    {
                        for (int j = 0; j < r; j++) for (int i = 0; i <= j; i++) b[j * r + i] = count * (b[j * r + i] * weight[j * r + i] + (add?[j * r + i] ?? 0));
                        for (int j = 0; j < r; j++) for (int i = 0; i < j; i++) b[i * r + j] = Complex.Conjugate(b[j * r + i]);
                    }
            return new(members, elastic, diffuse, transmitted);

            // n 層を通り抜けた所を出口とする、平均の波による分
            void Exit(int n)
            {
                for (int c = 0; c < nc; c++) for (int t = 0; t < nt; t++) foreach (var (m, v) in exits[t]) if (m == n) { var (from, target) = (running[c], elastic[nd + c][t]); for (int j = 0; j < r; j++) for (int i = 0; i <= j; i++) target[j * r + i] += v * from[j * r + i]; }
                double through = 0; for (int a = 0; a < r; a++) { double s = 0; float* x = psi + a / w * size + a % w; for (int p = 0; p < np; p++) { double re = x[2L * p * w], im = x[(2L * p + 1) * w]; s += re * re + im * im; } through += count * grid.Weight[members[a]] * s; }
                for (int t = 0; t < nt; t++) foreach (var (m, v) in exits[t]) if (m == n) transmitted[t] += v * through;
                for (int d = 0; d < nd; d++)
                {
                    var list = inside[d]; int exiting = list.Length; if (exiting == 0) continue; var f = root[d]; var A = new Complex[(long)exiting * r]; var part = new Complex[r * r];
                    Each(r, a => { float* x = psi + a / w * size + a % w; for (int i = 0; i < exiting; i++) { long at = 2L * list[i].P * w; A[(long)a * exiting + i] = new(f[i] * x[at], f[i] * x[at + w]); } });
                    Each(blocks, k => { int b0 = k * block, b1 = Math.Min(r, b0 + block); Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, b1, b1 - b0, exiting, A, exiting, A.AsSpan(b0 * exiting), exiting, 0, part.AsSpan(b0 * r), r); });
                    void Add(Complex[] from, Func<int, Complex[]> to) { for (int t = 0; t < nt; t++) foreach (var (m, v) in exits[t]) if (m == n) { var target = to(t); for (int j = 0; j < r; j++) for (int i = 0; i <= j; i++) target[j * r + i] += v * from[j * r + i]; } }
                    Add(part, t => elastic[d][t]); var (cut, excess) = rim[d]; if (cut.Length == 0) continue;
                    Array.Clear(part); int place(int a) => Array.IndexOf(edge, a); Complex Psi(int a, int i) { float* x = psi + a / w * size + a % w + 2L * cut[i] * w; return new(x[0], x[w]); }
                    Each(edge.Length, e =>
                    {
                        int b = edge[e];
                        for (int a = 0; a < r; a++)
                        {
                            int f = place(a); if (f > e) continue; var by = excess[e * (e + 1) / 2 + (f < 0 ? e : f)]; Complex sum = 0; for (int i = 0; i < cut.Length; i++) sum += by[i] * Complex.Conjugate(Psi(a, i)) * Psi(b, i);
                            if (a <= b) part[b * r + a] = sum; else part[a * r + b] = Complex.Conjugate(sum);
                        }
                    });
                    Add(part, t => rimSum[d * nt + t] ??= new Complex[r * r]);
                }
            }
            // 層 n で散らされる分。W は、求める厚さごとに、出口の 2 つの位置の W を混ぜたもの
            void Scatter(int n, int l, StemStack.Site[] here, Complex[][] c0)
            {
                for (int start = 0; start < here.Length; start += SiteBatch)
                {
                    int first = start, some = Math.Min(here.Length - first, SiteBatch);
                    Each(some * nt * ns, at =>
                    {
                        int j = first + at / (nt * ns), t = at / ns % nt, d = at % ns, m = Tables[here[j].Type].Waves.Length; var f = mixed[at]; used[at] = false; if (m == 0) return;
                        foreach (var (exit, v) in exits[t])
                        {
                            if (exit <= n + (d < nd ? 0 : 1)) continue; if (!used[at]) Array.Clear(f, 0, m * m); used[at] = true; var packed = waves!.Surfaces[(exit - 1) % layers]!.W[d][exit - 1 - n][j]; // 出口の層で散らされた電子は、もう電離しない
                            for (int mu = 0; mu < m; mu++) for (int nu = mu; nu < m; nu++) { double re = v * packed[mu * m + nu], im = nu > mu ? v * packed[nu * m + mu] : 0; f[nu * m + mu] += new Complex(re, im); if (nu > mu) f[mu * m + nu] += new Complex(re, -im); }
                        }
                    });
                    Each(blocks, k =>
                    {
                        int b0 = k * block, b1 = Math.Min(r, b0 + block); var wc = new Complex[most * block];
                        for (int at = 0; at < some * nt * ns; at++)
                        {
                            if (!used[at]) continue; int j = first + at / (nt * ns), m = Tables[here[j].Type].Waves.Length;
                            Gemm(NativeWrapper.GemmOperation.Normal, m, b1 - b0, m, mixed[at], m, c0[j].AsSpan(b0 * m), m, 0, wc, m); Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, b1, b1 - b0, m, c0[j], m, wc, m, 1, diffuse[at % ns][at / ns % nt].AsSpan(b0 * r), r);
                        }
                    });
                }
            }
            void AddDensity(float[] rho, Complex[] c, int m)
            {
                var part = new float[m * m];
                for (int mu = 0; mu < m; mu++) for (int nu = mu; nu < m; nu++) { double re = 0, im = 0; for (int a = 0; a < r; a++) { Complex x = c[a * m + mu], y = c[a * m + nu]; double v = count * grid.Weight[members[a]]; re += v * (x.Real * y.Real + x.Imaginary * y.Imaginary); im += v * (x.Imaginary * y.Real - x.Real * y.Imaginary); } part[mu * m + nu] = (float)re; if (nu > mu) part[nu * m + mu] = (float)im; }
                lock (rho) for (int i = 0; i < part.Length; i++) rho[i] += part[i];
            }
        }
        finally { foreach (var list in captured) if (list != null) foreach (var b in list) b?.Dispose(); foreach (var x in pool) x.Dispose(); }
    }

    /// <summary>席のまわりの波の、局所の基底の成分 c_{±m} = Σ_点 F(r) (cos mθ ∓ i sin mθ) ψ [方向][基底] を、和 g [束][関数 4 つの組 (層の席すべて。この席は offset から)][関数][実部, 虚部] から作る</summary>
    static void Collect(Vector<float>* g, int offset, int sets, StemSiteTable.Basis[] list, (int Cos, int Sin)[] functions, Span<Complex> c)
    {
        int m = list.Length, w = Vector<float>.Count;
        for (int e = 0; e * m < c.Length; e++)
        {
            float* at = (float*)(g + 8L * (e / w * sets + offset)) + e % w;
            for (int mu = 0; mu < m; mu++) { var (cos, sin) = functions[mu]; float* pc = at + 2 * cos * w, ps = at + 2 * sin * w; double re = pc[0], im = pc[w], sign = list[mu].M > 0 ? 1 : -1; c[e * m + mu] = sin < 0 ? new(re, im) : new(re + sign * ps[w], im - sign * ps[0]); }
        }
    }

    /// <summary>g[k] += Σ_p b[p][k] · x[p] (k = 0〜3。b は実数)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Project(Vector<float>* x, float* b, int count, Vector<float>* g)
    {
        Vector<float> r0 = g[0], i0 = g[1], r1 = g[2], i1 = g[3], r2 = g[4], i2 = g[5], r3 = g[6], i3 = g[7];
        for (int p = 0; p < count; p++, x += 2, b += 4)
        {
            Vector<float> re = x[0], im = x[1], f = new(b[0]); r0 = Vector.FusedMultiplyAdd(f, re, r0); i0 = Vector.FusedMultiplyAdd(f, im, i0); f = new(b[1]); r1 = Vector.FusedMultiplyAdd(f, re, r1); i1 = Vector.FusedMultiplyAdd(f, im, i1);
            f = new(b[2]); r2 = Vector.FusedMultiplyAdd(f, re, r2); i2 = Vector.FusedMultiplyAdd(f, im, i2); f = new(b[3]); r3 = Vector.FusedMultiplyAdd(f, re, r3); i3 = Vector.FusedMultiplyAdd(f, im, i3);
        }
        g[0] = r0; g[1] = i0; g[2] = r1; g[3] = i1; g[4] = r2; g[5] = i2; g[6] = r3; g[7] = i3;
    }

    /// <summary>入射の方向の束 (some 個) を、層 l から次の層へ進める: ψ ← F⁻¹[(次の層までの伝播) · F[⟨T⟩ · ψ]]。grid は面内の格子の波 (第 1 の向きは波数、第 2 の向きは位置。実部と虚部は入れ替わっていて、順変換が逆変換になる)。psi があれば、伝播の後の波数の成分も残す。
    /// <para>途中の、層に入る波の実空間の値から、席のまわりの成分の和 (work.Coefficient、patch があるとき) と、電離の起こる点での値 (captured) を取る。
    /// 第 1 の向きの 1 列ずつ、すべての束をまとめて扱う (席のまわりの係数の表を読むのが 1 回で済む)</para></summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    void Step(Vector<float>* grid, Vector<float>* psi, int some, int l, float[] step, int np, (int H, int K, int P, int Count)[] lines, int[] lineRow, Patch? patch, (float Re, float Im)[] rowTurn, (float Re, float Im)[] columnTurn, NativeBuffer<double>[] captured, int start, int r, Work work)
    {
        int n1 = N1, n2 = N2, w = Vector<float>.Count, sets = patch?.Offset[^1] ?? 0; long size = 2L * np, pitch = 2L * Pitch, plane = pitch * n1;
        var x = (Vector<float>*)work.U1.P; var y = (Vector<float>*)work.U2.P; var moved = (Vector<float>*)work.Moved.P; var sum = (Vector<float>*)work.Coefficient.P; new Span<Vector<float>>(sum, 8 * sets * some).Clear(); var q = stackalloc Vector<float>*[some];
        fixed (float* tr = tRe[l], ti = tIm[l], phase = step, table = patch?.Table)
        {
            for (int column = 0; column < n2; column++) // 第 1 の向き: 逆変換 → (値を取る) → 掛ける → 順変換
            {
                for (int b = 0; b < some; b++)
                {
                    var a = x + 2L * b * n1; var from = grid + b * plane + 2 * column; new Span<Vector<float>>(a, 2 * n1).Clear();
                    foreach (int row in lineRow) { var f = from + row * pitch; a[2 * row] = f[0]; a[2 * row + 1] = f[1]; }
                    q[b] = f1.Forward(a, y + 2L * b * n1);
                }
                if (patch != null) for (int s = patch.First[column]; s < patch.First[column + 1]; s++)
                    {
                        var (site, row, unwrapped, count, at) = patch.Strips[s]; var (cr, ci) = columnTurn[unwrapped]; int own = patch.Offset[site + 1] - patch.Offset[site];
                        for (int k = 0, i = row % n1; k < count; k++)
                        {
                            var (pr, pi) = rowTurn[row + k]; Vector<float> c = new(pr * cr - pi * ci), d = new(pr * ci + pi * cr); var to = moved + 2 * k;
                            for (int b = 0; b < some; b++, to += 2 * count) { Vector<float> im = q[b][2 * i], re = q[b][2 * i + 1]; to[0] = Vector.FusedMultiplyAdd(re, c, -(im * d)); to[1] = Vector.FusedMultiplyAdd(re, d, im * c); }
                            if (++i == n1) i = 0;
                        }
                        for (int e = 0; e < own; e++) for (int b = 0; b < some; b++) Project(moved + 2 * b * count, table + at + 4L * e * count, count, sum + 8L * (b * sets + patch.Offset[site] + e));
                    }
                for (int c = 0; c < captured.Length; c++)
                {
                    if (emitters[c][l] is not { } e) continue; int points = e.Row.Length;
                    foreach (var first in e.First) for (int b = 0; b < some; b++)
                        {
                            int lanes = Math.Min(w, r - start - b * w); double* to = captured[c].P + 2L * (start + b * w) * points;
                            for (int k = first[column]; k < first[column + 1]; k++) { double f = e.Root[k]; float* im = (float*)(q[b] + 2 * e.Row[k]); double* target = to + 2L * k; for (int lane = 0; lane < lanes; lane++, target += 2L * points) { target[0] = f * im[w + lane]; target[1] = f * im[lane]; } }
                        }
                }
                float* cos = tr + (long)column * n1, sin = ti + (long)column * n1;
                for (int b = 0; b < some; b++)
                {
                    var a = q[b]; for (int i = 0; i < n1; i++) { Vector<float> im = a[2 * i], re = a[2 * i + 1], c = new(cos[i]), d = new(sin[i]); a[2 * i] = Vector.FusedMultiplyAdd(re, c, -(im * d)); a[2 * i + 1] = Vector.FusedMultiplyAdd(re, d, im * c); }
                    var own = x + 2L * b * n1; a = f1.Forward(a, a == own ? y + 2L * b * n1 : own); var to = grid + b * plane + 2 * column; foreach (int row in lineRow) { var f = to + row * pitch; f[0] = a[2 * row]; f[1] = a[2 * row + 1]; }
                }
            }
            for (int b = 0; b < some; b++) for (int j = 0; j < lines.Length; j++) // 第 2 の向き: 順変換 → 次の層までの伝播の位相 (帯域の外は 0) → 逆変換
                {
                    var (_, k0, p0, count) = lines[j]; var line = grid + b * plane + lineRow[j] * pitch; var f = f2.Forward(line, y); int from = ((k0 % n2) + n2) % n2, to = from + count;
                    for (int i = 0, k = from; i < count; i++)
                    {
                        int p = p0 + i; Vector<float> re = f[2 * k], im = f[2 * k + 1], c = new(phase[p]), d = new(phase[np + p]); var u = Vector.FusedMultiplyAdd(re, c, -(im * d)); var v = Vector.FusedMultiplyAdd(re, d, im * c);
                        f[2 * k] = v; f[2 * k + 1] = u; if (psi != null) { psi[b * size + 2 * p] = u; psi[b * size + 2 * p + 1] = v; } if (++k == n2) k = 0;
                    }
                    if (to <= n2) { new Span<Vector<float>>(f, 2 * from).Clear(); new Span<Vector<float>>(f + 2 * to, 2 * (n2 - to)).Clear(); } else new Span<Vector<float>>(f + 2 * (to - n2), 2 * (n2 - count)).Clear();
                    f2.Forward(f, f == line ? y : line); // 2 回の変換で必ず line に戻る
                }
        }
    }

    /// <summary>C (m × n) = alpha · op(A) (m × k) · B (k × n) + beta C (列優先)。native の積が無ければ素直な 3 重の和</summary>
    internal static void Gemm(NativeWrapper.GemmOperation op, int m, int n, int k, ReadOnlySpan<Complex> a, int lda, ReadOnlySpan<Complex> b, int ldb, double beta, Span<Complex> c, int ldc, double alpha = 1)
    {
        if (NativeWrapper.TryGemm64(op, NativeWrapper.GemmOperation.Normal, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, out var st)) { if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"The matrix product failed ({st})."); return; }
        bool normal = op == NativeWrapper.GemmOperation.Normal;
        for (int j = 0; j < n; j++) for (int i = 0; i < m; i++)
            {
                double re = 0, im = 0; for (int l = 0; l < k; l++) { Complex x = normal ? a[l * lda + i] : a[i * lda + l], y = b[j * ldb + l]; double xi = normal ? x.Imaginary : -x.Imaginary; re += x.Real * y.Real - xi * y.Imaginary; im += x.Real * y.Imaginary + xi * y.Real; }
                c[j * ldc + i] = alpha * new Complex(re, im) + (beta == 0 ? Complex.Zero : beta * c[j * ldc + i]);
            }
    }
}
