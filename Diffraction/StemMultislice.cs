using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261225Cl 追加: <see cref="StemMultislice"/> の計算の進め方。既定値が製品の設定で、試験で別の解き方や細かい設定と比べるときだけ変える</summary>
internal sealed record StemMultisliceOptions
{
    /// <summary>答え合わせ用の凍結フォノン: 散らされた電子を、原子の位置を乱数で選んだ結晶に何回も通して数える。入射の方向は、補間せずに全部解く (<see cref="FineStep"/> は真のままなので、刻みは指定より細かくなることがある) (261230Cl 訂正)</summary>
    public static readonly StemMultisliceOptions Reference = new() { FrozenPhonons = true, NodeSpacing = 0 };
    /// <summary>散らされた電子を、乱数で (<see cref="StemExitWaves"/>) 数えるか。偽なら、乱数を使わない <see cref="StemLadder"/></summary>
    public bool FrozenPhonons { get; init; }
    /// <summary>入射側の層をまとめる距離 (nm)</summary>
    public double MergeSpan { get; init; } = 0.03;
    /// <summary>261225Cl 追加 (作者の決定 12-25: 表面はビームに垂直とみなし、表面が切れる高さは平均する): 並進で重なる原子の列を平均した像にするか。
    /// 層に平行な格子面はビームに垂直とは限らないので、そのままでは、並進で重なる列どうしで、表面から最初の原子までの深さが変わり、明るさも変わる (エジリン輝石 [011]、5 nm の HAADF で、平均の 83〜107 %)。どの列が明るいかは、選んだ面によって入れ替わる。
    /// 平均した像は面によらない (傾き 3〜14° の 3 つの面で、最大の明るさの 0.8 % 以内)。261226Cl: 1 周期の中の、表面の高さの平均は <see cref="EntrySpacing"/></summary>
    public bool AverageColumns { get; init; } = true;
    /// <summary>261226Cl 追加: 表面の高さを平均するときの、入口の間隔 (ビームに沿って、nm。<see cref="StemStack.Entries"/>)。0 なら、入口はいちばん広いすき間の下の層だけ。乱数を使うときと、<see cref="AverageColumns"/> が偽のときは使わない。
    /// 層ごとに全部の入口を解いた像との、画素の差は、0.25 nm でおよそ 1 % 以内 (0.35 nm では 2 %、ときに 4 %。入口が 1 つだけでは、3〜10 nm の試料で 1〜12 %)</summary>
    public double EntrySpacing { get; init; } = 0.25;
    /// <summary>261226Cl 追加: らせん・映進で移り合う入口の分を、解かずに、像を写して求めるか (<see cref="StemStack.Turns"/>)。偽は答え合わせ用</summary>
    public bool CopyEntries { get; init; } = true;
    /// <summary>入射の方向を飛び飛びに解いて補間するときの間隔 (<see cref="StemLensNodes"/>、nm⁻¹)。0 なら補間しない。負なら条件から決める</summary>
    public double NodeSpacing { get; init; } = -1;
    /// <summary>方向の刻みを、プローブの広がりに合わせて、指定より細かくするか</summary>
    public bool FineStep { get; init; } = true;
    public StemLadderOptions Ladder { get; init; } = new();
    /// <summary>使ってよい空きメモリ (byte)。0 なら、今の空きを調べる</summary>
    public double FreeMemory { get; init; }

    /// <summary>この進め方に合わせた、結晶の層の積み重ね。乱数を使わないときは、1 つの席の中の離れた原子を別の席に分ける</summary>
    public StemStack Stack(Crystal crystal, Matrix3D rotation, double voltage, ElasticIonModel ions = ElasticIonModel.Neutral) { var stack = StemStack.Create(crystal, rotation, voltage, MergeSpan, ions: ions, average: AverageColumns); return FrozenPhonons ? stack : stack.Separate(); }
}

/// <summary>261223Cl 新規: 実空間 (層ごとの FFT) で結晶の中の波を解く STEM の像。
/// <para>結晶を層に分け (<see cref="StemStack"/>)、熱振動を平均した結晶の中の入射の波 (<see cref="StemMeanWaves"/>) と、散らされた電子が結晶を通って検出器に届く割合 (<see cref="StemExitWaves"/>。乱数を使わないときは <see cref="StemLadder"/>) から、
/// 像を Fourier 係数の形で求める。照射位置 x の強度は Re Σ_Q F(Q) e^{2πi Q·x}、Q = h B₁ + k B₂ (面内の逆格子)。入射の強度を 1 とする。</para></summary>
internal sealed class StemMultislice
{
    /// <summary>入射の方向を補間する (<see cref="StemLensNodes"/>) ときの係数。Share = 補間の核の半径 (<see cref="StemLensNodes.Reach"/>) の、節点の間隔 h で決まる上限 1/(2h) に対する割合、Margin = 収束の円の外まで節点を置く余白 (h の倍数) (261230Cl 訂正)。Slope = 弾性の波を、振幅の補間から強度の補間へ移す幅 (nm⁻¹)。Middle = 位相の基準にする面の深さ ÷ 厚さ。
    /// 間隔の規則: Wave = 原子の列に沿って進む波の広がり、Cone = 収束した波の広がり、Lines・Beam = 高次ラウエ帯の線の、環の強度とビームの強度への影響の許容 (<see cref="Lines"/>)</summary>
    const double NodeShare = 0.75, NodeMargin = 1.5, NodeSlope = 4, NodeMiddle = 0.5, NodeWave = 0.2, NodeCone = 0.5, NodeLow = 0.7, NodeLines = 1.5e-3, NodeBeam = 3e-4;
    public readonly StemStack Stack; public readonly StemSiteTable[] Tables; public readonly StemIncidentGrid Grid; // Grid = レンズの位相を積分する方向の格子 (自動では、プローブの広がりに合わせて、渡されたものより細かい)
    public readonly StemStack.Operation[] Symmetry;
    /// <summary>像の Fourier 成分 (h, k) と波数 (nm⁻¹)</summary>
    public readonly (int H, int K)[] Index; public readonly (double X, double Y)[] Q;
    /// <summary>弾性散乱だけの電子による分と、熱散漫散乱を受けた電子による分の Fourier 係数 [信号][厚さ][焦点][成分]。信号は、検出器の環、その後に電離 (EDX) の殻 (入射の電子 1 個あたりの電離の数)</summary>
    public readonly Complex[][][][] Elastic, Diffuse;
    /// <summary>走査で平均した強度の、乱数による標準誤差の目安 [信号][厚さ]。見積もれないときは NaN、乱数を使わないときは 0</summary>
    public readonly double[][] Error;
    /// <summary>出口での弾性の波の強度 [厚さ]</summary>
    public readonly double[] Transmitted;
    /// <summary>散漫散乱を起こすもの (熱振動、混じった席、空席) があるか</summary>
    public readonly bool Scatters;
    /// <summary>出口側の表 (要らなければ null)、その計算の条件を表す文 (英語。凍結フォノンでは空)、解いた入射の方向の数 (対称で移り合うものも含む) と、その組の数、かかった時間 (秒)</summary>
    public readonly StemExitWaves? Exit; public readonly string ExitDetail = ""; public readonly int Directions, Solved; public readonly double ExitSeconds, MeanSeconds; readonly int zero; // Index の中の (0, 0) の番号
    /// <summary>261225Cl 追加: 解いた方向の間を補間したかと、解いた方向の間隔 (rad)</summary>
    public readonly bool Interpolated; public readonly double SolvedStep;
    /// <summary>261226Cl 追加: 表面の高さを平均するために解いた入口の数と、そのそれぞれから、らせん・映進の対称で写した入口の数</summary>
    public readonly (int Solved, int Turns) Entries;

    /// <param name="rings">検出器の環 (sin θ / λ、nm⁻¹)</param>
    /// <param name="exits">厚さごとの、出口の位置と混ぜる重み (<see cref="StemStack.Exits"/>)</param>
    /// <param name="defocuses">焦点の値 (nm)</param>
    /// <param name="lens">横の波数 k・k′ (nm⁻¹) の波の、レンズの位相の差の因子 L(k) L*(k′) (焦点の値ごと)。null なら 1</param>
    /// <param name="runs">出口側の波の回数。0 なら厚さから決める (<see cref="StemExitWaves.RunCount"/>)</param>
    /// <param name="channels">電離の殻</param>
    public StemMultislice(StemStack stack, double voltage, StemSiteSettings settings, StemIncidentGrid grid, StemStack.Operation[] symmetry, (double Inner, double Outer)[] rings, (int Layers, double Weight)[][] exits, double[] defocuses,
        Func<(double X, double Y), (double X, double Y), double, Complex>? lens = null, int runs = 0, int seed = 1, int threads = 0, Func<bool>? cancelled = null, Action<double>? report = null, IonizationData[]? channels = null, StemMultisliceOptions? how = null) // 261225Cl how を追加
    {
        how ??= new(); bool random = how.FrozenPhonons; settings = settings with { Sampled = random };
        if (rings.Any(r => stack.Tilt + Math.Asin(Math.Min(r.Outer / stack.K, 1)) > Math.PI / 2 - 0.05)) throw new InvalidOperationException("The detector reaches directions almost parallel to the layers of atoms. Use a smaller outer angle.");
        if (threads <= 0) threads = Environment.ProcessorCount; int nd = rings.Length, ns = nd + (channels?.Length ?? 0), nt = exits.Length, nf = defocuses.Length, layers = stack.Layers.Length, done = 0;
        // 261226Cl 追加: 表面の高さの平均。入口の層ごとに、入射側の波を解いて足す (散らされた電子が出口へ届く割合の表は、どの入口でも同じものを使う)
        bool spread = !random && how.AverageColumns && how.EntrySpacing > 0; var entries = spread ? stack.Entries(how.EntrySpacing, how.CopyEntries) : [(Layer: 0, Weight: 1.0)]; bool copied = spread && how.CopyEntries; double[] deep = [.. exits.Select(e => e.Sum(x => x.Weight * stack.Thickness(x.Layers)))];
        (int Layers, double Weight)[][][] ways = entries.Length == 1 ? [exits] : [.. entries.Select(s => deep.Select(t => stack.Exits(t, s.Layer).Select(x => (x.Layers, x.Weight * s.Weight)).ToArray()).ToArray())]; // [入口][厚さ]
        int top = ways.Zip(entries, (e, s) => e.Max(x => x.Max(y => y.Layers)) - s.Layer).Max(); var ends = ways.SelectMany((e, i) => e.SelectMany(x => x.Select(y => (y.Layers, Entry: entries[i].Layer)))).Where(x => x.Layers > x.Entry).Distinct().ToArray(); Entries = (entries.Length, copied ? stack.Turns.Length : 1);
        Stack = stack; Grid = grid; Symmetry = symmetry = [.. symmetry.Where(g => g.Fits(grid.M1, grid.M2))]; var clock = System.Diagnostics.Stopwatch.StartNew();
        if (rings.Any(r => r.Outer > 0.7 * settings.Band && r.Inner > 0.5 * r.Outer)) settings = settings with { RadialDensity = 2.7 };
        var stop = new CancellationTokenSource(); using var watch = cancelled == null ? null : new System.Threading.Timer(_ => { if (cancelled()) stop.Cancel(); }, null, 50, 50); // 並列の計算の途中でも止まるようにする
        var options = new ParallelOptions { MaxDegreeOfParallelism = threads, CancellationToken = stop.Token }; var bessel = StemSiteTable.Bessel(settings, stack.Types, options); Tables = new StemSiteTable[stack.Types.Length];
        for (int t = 0; t < Tables.Length; t++) { Stop(); Tables[t] = new(stack.Types[t], voltage, settings, bessel, options, symmetry.Min(g => g.Types[t]) is var n && n < t ? Tables[n] : null); } // 対称操作で移り合う種類は、同じ基底を使う
        var mean = new StemMeanWaves(stack, Tables, settings, options, channels, bessel); Scatters = Tables.Any(t => t.Count > 0); void Stop() { if (cancelled?.Invoke() == true) throw new OperationCanceledException(); }
        // メモリが足りなければ、ここで断る (3. の入射側の波の分。出口側の波の分は、その計算の始めで調べる)
        int h1 = (int)(2 * (grid.Aperture + grid.Cell.Radius) * Math.Sqrt(stack.A1.X * stack.A1.X + stack.A1.Y * stack.A1.Y)) + 1, k1 = (int)(2 * (grid.Aperture + grid.Cell.Radius) * Math.Sqrt(stack.A2.X * stack.A2.X + stack.A2.Y * stack.A2.Y)) + 1, wide = 2 * k1 + 1, all = checked((2 * h1 + 1) * wide);
        int largest = grid.Groups.Max(g => g.Length); var (group, thread) = mean.Bytes(largest, nt, nd, nf); double sums = 32.0 * ns * nt * nf * all;
        { double edges = grid.Groups.Max(g => (double)g.Count(n => grid.Weight[n] < grid.Full * (1 - 1e-9))); group += 4 * edges * (edges + 1) * rings.Sum(r => 4 * Math.PI * grid.Cell.Radius * stack.Area * (r.Inner + r.Outer)); } // 縁の補正の表 (縁の方向の組 × 検出器の縁にかかる波)
        double Rows(int n) => Enumerable.Range(0, n).Sum(l => stack.Layers[l % layers].Sites.Sum(s => 4.0 * Tables[s.Type].Waves.Length * Tables[s.Type].Waves.Length)); double stay = !Scatters ? 0 : (random ? Rows(top) : 0) + ns * ends.GroupBy(e => (e.Layers - 1) % layers).Sum(g => Rows(g.Max(e => e.Layers - e.Entry))); // 目安の密度行列と、出口側の表 W
        Workers(1, sums + group + stay, thread, how.FreeMemory);

        // 1. 誤差の見積もりのための、目安の入射の波 (ビームに近い方向を含む組から、収束の円の中心から縁までに散らばった、多くても 8 方向) の密度行列
        double Length2(int n) => grid.Q[n].X * grid.Q[n].X + grid.Q[n].Y * grid.Q[n].Y; int[] near = [.. grid.Groups.MinBy(g => g.Min(Length2))!.OrderBy(Length2)]; if (near.Length > 8) near = [.. Enumerable.Range(0, 8).Select(i => near[i * (near.Length - 1) / 7])];
        float[][][]? guide = null;
        if (Scatters && top > 0 && random)
        {
            guide = [.. Enumerable.Range(0, top).Select(n => stack.Layers[n % layers].Sites.Select(s => new float[Tables[s.Type].Waves.Length * Tables[s.Type].Waves.Length]).ToArray())];
            mean.Run(grid, near, exits, null, null, guide, 1, threads, cancelled); if (symmetry.Length > 1) Parallel.For(0, top, options, n => guide[n] = StemExitWaves.Average(stack, Tables, symmetry, n % layers, guide[n]));
        }
        double first = clock.Elapsed.TotalSeconds; clock.Restart();

        // 2. 出口側の波。2 つの出口を混ぜる厚さでは、回数を重みに比例して分ける (ばらつきも手間も、1 つの出口のときと同じになる)。いちばん下の層の種類が同じ 2 つの出口は同じ回を共有するので、浅いほうの回数には、深いほうの重みも足す
        const double share = 0.7; // 進み具合のうち、出口側の分 (おおよその目安)
        if (guide != null)
        {
            int Runs((int Layers, double Weight)[] e, int n) => runs is > 0 and < 4 ? runs : (int)Math.Ceiling((runs > 0 ? runs : StemExitWaves.RunCount(stack, settings, e.Sum(x => x.Weight * stack.Thickness(x.Layers)))) * e.Where(x => x.Layers >= n && (x.Layers - n) % layers == 0).Sum(x => x.Weight) / 4 - 1e-9) * 4;
            var need = exits.SelectMany(e => e.Where(x => x.Layers > 0).Select(x => (x.Layers, Runs: Runs(e, x.Layers)))).GroupBy(x => x.Layers).Select(g => (g.Key, g.Max(x => x.Runs))).ToArray();
            Exit = new(stack, Tables, settings, rings, need, seed, threads, cancelled, symmetry, x => report?.Invoke(share * x), channels, guide);
        }
        else if (Scatters && top > 0) { Exit = new(stack, Tables, settings, ns, ends); ExitDetail = StemLadder.Fill(Exit, voltage, rings, channels ?? [], how, options, x => report?.Invoke(share * x)); } // 261225Cl 追加
        ExitSeconds = clock.Elapsed.TotalSeconds; clock.Restart();

        // 3. 入射側の波。対称操作で移り合う入射の方向の組は、代表だけを解く。大きい組から 1 つずつ配る
        double depth = Math.Max(stack.Thickness(top), 1), spacing = how.NodeSpacing >= 0 ? how.NodeSpacing : NodeRule(stack, grid.Aperture, rings, depth);
        double lines = Lines(stack, Tables, grid.Aperture, rings, depth, spacing > 0 ? spacing : 0.5, symmetry.Length, settings.WaveBand, NodeLines, NodeBeam), sharp = lines > 0 ? stack.K / (lines * depth) : double.PositiveInfinity; if (how.NodeSpacing < 0) spacing = Math.Min(spacing, sharp);
        // 細かい格子の刻み: 方向を飛び飛びに取ることは、プローブを 1/刻み (nm) の間隔で繰り返し置くことと同じなので、隣のプローブと重ならないようにする。プローブの広がりは、レンズの位相の傾きと、厚さの分の伝播で決まる
        double blur = 0; var middle = stack.Center(grid.Aperture); for (int i = 1; i <= 16; i++) for (int j = 0; j < 8; j++) foreach (double defocus in defocuses)
                {
                    const double d = 1e-4; var (sin, cos) = Math.SinCos(Math.PI / 4 * j); double r = grid.Aperture * i / 16, x = middle.X + r * cos, y = middle.Y + r * sin; double Slope(double dx, double dy) => lens == null ? 0 : lens(stack.Transverse((x + dx, y + dy)), stack.Transverse((x - dx, y - dy)), defocus).Phase / (4 * Math.PI * d);
                    double lx = Slope(d, 0), ly = Slope(0, d), tx = (stack.Rate(x + d, y) - stack.Rate(x - d, y)) / (2 * d) * depth, ty = (stack.Rate(x, y + d) - stack.Rate(x, y - d)) / (2 * d) * depth; blur = Math.Max(blur, Math.Max(Math.Sqrt(lx * lx + ly * ly), Math.Sqrt((lx + tx) * (lx + tx) + (ly + ty) * (ly + ty))));
                }
        double finest = how.FineStep ? Math.Max(Math.Min(1 / (2 * blur + 12 / grid.Aperture), Math.Min(sharp, spacing > 0 ? spacing : double.PositiveInfinity)), Math.Sqrt(Math.PI / 3e5) * grid.Aperture) : double.PositiveInfinity; // 方向の数は 30 万まで
        if (finest < stack.K * Math.Sin(grid.Step) * (1 - 1e-6)) grid = StemIncidentGrid.ForStep(stack, grid.Aperture, Math.Asin(finest / stack.K), symmetry); Grid = grid;
        var nodes = spacing > 0 ? new StemLensNodes(stack, grid.Aperture, spacing, symmetry, defocuses, lens, NodeShare, NodeMargin, middle: NodeMiddle * depth) : null;
        // 重みを作る手間が、減る波の計算の手間を超えるなら、細かい格子のまま解く (行列の計算は、波の計算の 2 倍ほど速い)
        double split = nodes == null ? 0 : Math.Min(0.8 * stack.K / (nodes.Spacing * Math.Max(stack.Thickness(top), 1e-3)), 25); bool lows = split > 0 && rings.Any(r => r.Inner < split + NodeSlope / 2); // 弾性の波のうち、振幅を補間する範囲 (nm⁻¹): 出口の波の広がり (2 つの向きの波のずれ λ·G·t の半分) が、補間の核に収まる範囲
        // 261225Cl 変更: 低角の波の振幅を補間する手間 (方向の数の 3 乗の分解と、波ごとの重ね合わせ) も数える
        if (nodes != null) { double each = 60.0 * top * mean.N1 * mean.N2 / symmetry.Length * entries.Length, n = nodes.Grid.Points.Length, reach = split + NodeSlope / 2 + 2 * grid.Aperture, low1 = lows ? n * n * n / 3 + 2 * Math.PI * reach * reach * stack.Area * ways.Sum(e => e.Sum(x => x.Length)) * n * (n + grid.Points.Length / symmetry.Length) : 0; if (how.NodeSpacing < 0 && (0.5 * (nodes.Work + low1) + each * nodes.Grid.Points.Length > each * grid.Points.Length || nodes.Bytes > 0.5 * Free(how.FreeMemory))) nodes = null; else nodes.Solve(options); }
        var points = nodes?.Grid ?? grid; Directions = points.Points.Length; Interpolated = nodes != null; SolvedStep = points.Step;
        StemLowWaves[]? low = nodes != null && lows ? [.. entries.Select((s, i) => new StemLowWaves(stack, points, nodes!.Reach, split, NodeSlope, [.. ways[i].SelectMany(e => e.Select(x => x.Layers))], options, grid.Aperture + grid.Cell.Radius, s.Layer, entries.Length))] : null;
        Complex[][][][] Empty() => [.. Enumerable.Range(0, ns).Select(_ => Enumerable.Range(0, nt).Select(_ => Enumerable.Range(0, nf).Select(_ => new Complex[all]).ToArray()).ToArray())]; var (elastic, diffuse) = (Empty(), Empty()); Transmitted = new double[nt];
        int solvedGroups = 0; Sum(points, nodes, false); Solved = solvedGroups; if (low != null) { foreach (var x in low) x.Complete(symmetry, options); Sum(grid, null, true); }
        void Sum(StemIncidentGrid points, StemLensNodes? nodes, bool filled) { var solve = points.Representatives(symmetry).SelectMany(x => entries.Select((_, i) => (x.Group, x.Count, Entry: i))).OrderByDescending(x => points.Groups[x.Group].Length).ToArray(); if (!filled) solvedGroups = solve.Length / entries.Length; var (outer, inner) = Workers(threads, solve.Length, sums, group, thread, how.FreeMemory);
        Parallel.ForEach(Partitioner.Create(solve, EnumerablePartitionerOptions.NoBuffering), new ParallelOptions { MaxDegreeOfParallelism = outer }, x =>
        {
            if (cancelled?.Invoke() == true) return;
            var g = mean.Run(points, points.Groups[x.Group], ways[x.Entry], rings, filled ? null : Exit, null, x.Count, inner, cancelled, filled ? low![x.Entry] : null, filled ? null : low?[x.Entry], entries[x.Entry].Layer); int r = g.Members.Length;
            var at = new int[r * r]; var factor = new Complex[nf][]; (double X, double Y)[] k = [.. g.Members.Select(n => stack.Transverse(points.Q[n]))];
            for (int b = 0; b < r; b++) for (int a = 0; a < r; a++) { var (pa, pb) = (points.Points[g.Members[a]], points.Points[g.Members[b]]); int dh = (pa.I - pb.I) / points.M1, dk = (pa.J - pb.J) / points.M2; at[b * r + a] = Math.Abs(dh) > h1 || Math.Abs(dk) > k1 || !stack.Common(dh, dk) /* 261225Cl 追加 */ ? -1 : (dh + h1) * wide + dk + k1; }
            for (int f = 0; f < nf; f++) { factor[f] = new Complex[r * r]; for (int b = 0; b < r; b++) for (int a = 0; a < r; a++) if (at[b * r + a] >= 0) factor[f][b * r + a] = nodes != null ? nodes[f, g.Members[a], g.Members[b]] : lens?.Invoke(k[b], k[a], defocuses[f]) ?? 1; }
            for (int d = 0; d < g.Elastic.Length; d++) for (int t = 0; t < nt; t++) for (int f = 0; f < nf; f++) foreach (var (from, to) in new[] { (g.Elastic[d][t], elastic[d][t][f]), (g.Diffuse[d][t], diffuse[d][t][f]) }) lock (to) for (int p = 0; p < from.Length; p++) if (at[p] >= 0) to[at[p]] += from[p] * factor[f][p];
            if (filled) return; lock (Transmitted) for (int t = 0; t < nt; t++) Transmitted[t] += g.Transmitted[t];
            report?.Invoke(share + (1 - share) * Interlocked.Increment(ref done) / solve.Length);
        }); }
        Stop();

        // 4. 代表の組の分を対称操作で写して平均する: F(SQ) = Σ_操作 F(Q) e^{−2πi SQ·t} / (操作の数)。261226Cl 変更: その後に、らせん・映進で移り合う入口の分も、同じように写して平均する
        int origin = h1 * wide + k1; int[] used = [.. Enumerable.Range(0, all).Where(p => p == origin || elastic.Concat(diffuse).Any(x => x.Any(y => y.Any(z => z[p] != Complex.Zero))))]; (int H, int K) At(int p) => (p / wide - h1, p % wide - k1);
        (int[] Kept, Func<Complex[], Complex[]> Move) Moved(StemStack.Operation[] operations, int[] from)
        {
            var moved = operations.Select(g => from.Select(p => { var (h, k) = At(p); var (hh, kk) = g.Wave(h, k); double x = hh * stack.B1.X + kk * stack.B2.X, y = hh * stack.B1.Y + kk * stack.B2.Y; return (To: (hh + h1) * wide + kk + k1, Phase: Complex.FromPolarCoordinates(1.0 / operations.Length, -2 * Math.PI * (x * g.X + y * g.Y))); }).ToArray()).ToArray();
            int[] kept = [.. moved.SelectMany(m => m.Select(x => x.To)).Distinct().Order()]; var place = new int[all]; for (int i = 0; i < kept.Length; i++) place[kept[i]] = i;
            return (kept, f => { var s = new Complex[kept.Length]; foreach (var m in moved) for (int i = 0; i < from.Length; i++) s[place[m[i].To]] += f[i] * m[i].Phase; return s; });
        }
        var own = Moved(symmetry, used); var turned = Moved(copied ? stack.Turns : symmetry[..1], own.Kept); int[] kept = turned.Kept; Complex[] Spread(Complex[] f) => turned.Move(own.Move([.. used.Select(p => f[p])]));
        Index = [.. kept.Select(At)]; zero = Array.IndexOf(kept, origin); Q = [.. Index.Select(x => (x.H * stack.B1.X + x.K * stack.B2.X, x.H * stack.B1.Y + x.K * stack.B2.Y))];
        Elastic = [.. elastic.Select(x => x.Select(y => y.Select(Spread).ToArray()).ToArray())]; Diffuse = [.. diffuse.Select(x => x.Select(y => y.Select(Spread).ToArray()).ToArray())];

        // 5. 乱数による誤差: 目安の入射の波に対する強度 Σ_回 z の、回ごとの z のばらつきから、相対的な誤差を求める。z は回どうしで独立で、さかのぼる深さの同じ回は同じ分布に従うので、分散 = Σ_深さ (回数 × z の分散)
        Error = [.. Enumerable.Range(0, ns).Select(d => exits.Select((exit, t) =>
        {
            if (!random) return 0; double sum = 0, variance = 0;
            foreach (var g in exit.Where(e => Exit != null && e.Layers > 0).GroupBy(e => (e.Layers - 1) % layers))
            {
                var x = Exit!.Surfaces[g.Key]!; var v = g.Select(e => (e.Weight, Trial: x.Trial[d][Array.FindIndex(x.Exits, y => y.Layers == e.Layers)])).ToArray();
                foreach (var same in Enumerable.Range(0, x.Runs).GroupBy(run => x.Reach[run]))
                {
                    double[] z = [.. same.Select(run => v.Sum(e => e.Weight * e.Trial[run]))]; double m = z.Average(); sum += m * z.Length; variance += z.Sum(y => (y - m) * (y - m)) * z.Length / (z.Length - 1.0); // 1 回だけの組があれば 0/0 = NaN (見積もれない)
                }
            }
            double value = Math.Abs(Mean(Diffuse[d][t][0])); return value == 0 ? 0 : sum != 0 ? Math.Sqrt(variance) / Math.Abs(sum) * value : double.NaN;
        }).ToArray())];
        MeanSeconds = first + clock.Elapsed.TotalSeconds; foreach (var x in Exit?.Surfaces ?? []) if (x != null) Array.Clear(x.W); // 大きいので、使い終わったら放す
    }

    /// <summary>自動の節点の間隔 (nm⁻¹)。261225Cl 追加 (コンストラクターから切り出した)</summary>
    internal static double NodeRule(StemStack stack, double aperture, (double Inner, double Outer)[] rings, double depth)
    {
        // 節点の間隔: 散らされた電子の分は、原子の列に沿って進む波の広がり (√(λ·厚さ)) と、列の間を進む収束した波が厚さの半分で広がる半径 (α·厚さ/2) で、弾性の波が検出器の縁を横切る分は、出口の波の横のずれ (λ·G·厚さ) で決まる
        // (低角の環では、縁がかかる弾性の波を、出口の波の振幅の補間で作る。その範囲は、環の外の縁の少し先まで。約 25 nm⁻¹ より上では、縁にかかる弾性の波は弱い)
        // 261225Cl 追加: 低角の強い回折波の円を検出器の縁が横切るとき (縁が 15 nm⁻¹ = 200 kV で約 38 mrad まで) は、円の縁の方向の波 (収束角) と検出器の縁の波の、両方の横のずれを補間の核に収める
        // (SrTiO3 の 0–10 mrad の 100・200 nm、12–25 mrad の 60 nm で、間隔 × 厚さ × (収束角 + 縁) / K が 0.65–0.75 以下なら画素の差 0.1 %、1 で 0.3–1.3 %)
        // 入射方向の周期が長い結晶では、高次ラウエ帯のリング (半径 √(2K/周期)、収束角の分だけ広がる) が低角に来て、15 nm⁻¹ より外でも弾性の波が強い。リングより外の縁も、振幅を補間する範囲 (27 nm⁻¹ まで) では同じ規則にする
        // (SrTiO3 [137] 30 nm の 22–60 mrad で、画素の差が 2.4 → 0.1 %)
        double off = stack.K * Math.Sin(stack.Axis.Angle), holz = stack.Axis.Length > 0 ? Math.Sqrt(2 * stack.K / stack.Axis.Length + off * off) - off - aperture : 0, reach = 25 + NodeSlope / 2;
        double low = rings.SelectMany(r => new[] { r.Inner, r.Outer }).Where(x => x > 0 && (x <= 15 || x <= reach && x >= holz)).DefaultIfEmpty(0).Max(), edge = rings.Where(r => r.Inner < reach).Select(r => Math.Min(r.Outer + NodeSlope / 2, 25)).DefaultIfEmpty(0).Max();
        return Math.Min(Math.Min(0.9, aperture / 3), Math.Min(NodeWave * Math.Sqrt(stack.K / depth), stack.K / depth * Math.Min(Math.Min(NodeCone / aperture, low > 0 ? NodeLow / (aperture + low) : 1e9), edge > 0 ? 0.8 / edge : 1e9)));
    }

    /// <summary>高次ラウエ帯の反射は、入射の方向について幅 K/(G·厚さ) の細い線になる (G = 反射の波数)。間隔 spacing の節点で線を足したときの、検出器の環の強度の誤差 (標準偏差) を運動学で見積もり、
    /// 誤差が tolerance を超えないためにきちんと分解する必要がある線のうち、いちばん大きい G (nm⁻¹) を返す。無ければ 0。
    /// 重い原子の線は、ビームの強度を奪って、結晶の中の波そのものを変える (どの信号にも効く。原子の列に沿って進む波では、運動学の 10 倍ほど強く効く)。その分の許容は beam (入射の強度に対する割合)</summary>
    internal static double Lines(StemStack stack, StemSiteTable[] tables, double aperture, (double Inner, double Outer)[] rings, double depth, double spacing, int symmetry, double band, double tolerance, double beam)
    {
        double Length((double X, double Y) b) => Math.Sqrt(b.X * b.X + b.Y * b.Y); double K = stack.K, period = stack.Period, area = stack.Area, outer = Math.Max(rings.Max(r => r.Outer), band), least = K / (depth * spacing); if (!(outer > least)) return 0; // 幅が節点の間隔より広い線 (G < least) は、もともと分解できる
        var center = stack.Center(aperture); var found = new ConcurrentBag<(double G, double Q, double P, double V)>(); int m1 = (int)((outer + aperture) * Length(stack.A1)) + 1, m2 = (int)((outer + aperture) * Length(stack.A2)) + 1;
        Parallel.For(-m1, m1 + 1, h =>
        {
            for (int k = -m2; k <= m2; k++)
            {
                double gx = h * stack.B1.X + k * stack.B2.X, gy = h * stack.B1.Y + k * stack.B2.Y, g = Length((gx, gy)), q = Length(stack.Transverse((center.X + gx, center.Y + gy))); if (g < least || q > outer) continue;
                double s0 = stack.Rate(center.X, center.Y) - stack.Rate(center.X + gx, center.Y + gy), side = gx * stack.Shift.X + gy * stack.Shift.Y; Complex[]? wave = null; // s = 層から層への位相の進み (nm⁻¹)。1 周期の位相 s·Period − G·Shift が整数の所で線になる
                for (int n = (int)Math.Ceiling((s0 - aperture * g / K) * period - side); n <= (s0 + aperture * g / K) * period - side; n++)
                {
                    double s = (n + side) / period, d = (s - s0) * K / g, chord = 2 * Math.Sqrt(Math.Max(aperture * aperture - d * d, 0)); if (chord < 1e-3 * aperture) continue; Complex sum = 0;
                    wave ??= [.. stack.Layers.Select(l => l.Sites.Where(x => x.Parent < 0).Aggregate(Complex.Zero, (a, x) => a + tables[x.Type].MeanTau(gx, gy) * Complex.FromPolarCoordinates(1 / area, -2 * Math.PI * (gx * x.X + gy * x.Y))))];
                    for (int l = 0; l < wave.Length; l++) sum += wave[l] * Complex.FromPolarCoordinates(1 / period, 2 * Math.PI * s * (stack.Layers[l].Height - stack.Layers[0].Height));
                    double p = sum.Real * sum.Real + sum.Imaginary * sum.Imaginary; found.Add((g, q, p * depth * chord * K / g / (Math.PI * aperture * aperture), spacing * spacing * g * depth / (1.5 * K * chord))); // 収束の円で平均した強度と、節点で足したときの相対的な分散 (線の上に来る節点の数の逆数)
                }
            }
        });
        double worst = 0; var lines = found.OrderByDescending(x => x.G).ToArray();
        foreach (var (inner, wide) in rings.Append((0, outer)))
        {
            const int steps = 400; double dq = (Math.Min(wide, K) - inner) / steps, diffuse = Enumerable.Range(0, steps).Sum(i => { double q = inner + (i + 0.5) * dq; return 2 * Math.PI * q * dq * stack.Layers.Sum(l => l.Sites.Where(x => x.Parent < 0).Sum(x => tables[x.Type].Diffuse(q))); }) / area * depth / period, all = 0, error = 0, need = 0; bool whole = inner == 0 && wide == outer;
            foreach (var x in lines) if (x.Q >= inner && x.Q <= wide) all += x.P; double total = whole ? 1 : all + diffuse;
            foreach (var x in lines) if (x.Q >= inner && x.Q <= wide) { error += symmetry * x.P * x.P * x.V; if (need == 0 && Math.Sqrt(error) > (whole ? beam : tolerance) * total) need = x.G; }
            worst = Math.Max(worst, need);
        }
        return worst;
    }

    /// <summary>同時に走らせる計算の数を、空いているメモリ (その 9 割) に収まるように減らす。1 つも入らなければ例外。shared = 全体で 1 つだけ要る分、each = 計算 1 つごとに要る分 (byte)</summary>
    internal static int Workers(int threads, double shared, double each, double free = 0) // 261225Cl free を追加 (0 なら、今の空きを調べる)
    {
        double room = 0.9 * Free(free) - shared; if (each > room) throw new InsufficientMemoryException(FormattableString.Invariant($"Not enough memory for this STEM calculation ({(shared + each) / 1e9:f1} GB needed, {(room + shared) / 1e9:f1} GB available). Close other programs, or use a smaller detector angle, a smaller thickness, or fewer thickness values."));
        return (int)Math.Clamp(room / each, 1, Math.Max(threads > 0 ? threads : Environment.ProcessorCount, 1));
    }
    /// <summary>並べて解く組の数と、1 つの組を解くスレッドの数を、空いているメモリに収まるように決める。group = 組 1 つごとに要る分、thread = そのスレッド 1 本ごとに要る分 (byte)</summary>
    static (int Outer, int Inner) Workers(int threads, int groups, double shared, double group, double thread, double free)
    {
        double room = 0.9 * Free(free) - shared; for (int outer = Math.Min(threads, groups); outer > 1; outer--) if (outer * (group + threads / outer * thread) <= room) return (outer, threads / outer);
        return (1, Workers(threads, shared + group, thread, free));
    }
    static double Free(double given) => given > 0 ? given : BetheMethod.PhysicalMemory().free;

    /// <summary>位置 (nm) ごとの強度</summary>
    public double[] Values(Complex[] coefficients, (double X, double Y)[] positions) => [.. positions.Select(p => { double s = 0; for (int i = 0; i < Q.Length; i++) { var (sin, cos) = Math.SinCos(2 * Math.PI * (Q[i].X * p.X + Q[i].Y * p.Y)); s += coefficients[i].Real * cos - coefficients[i].Imaginary * sin; } return s; })];
    /// <summary>走査で平均した強度 (Q = 0 の係数)</summary>
    public double Mean(Complex[] coefficients) => coefficients[zero].Real;
}
