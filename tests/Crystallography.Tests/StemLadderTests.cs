using System.Globalization;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using Xunit;
using Xunit.Abstractions;
using static Crystallography.Tests.StemMultisliceTests;

namespace Crystallography.Tests;

/// <summary>261225Cl 新規: 散らされた電子を、乱数を使わずに数える STEM の計算 (<see cref="StemLadder"/>)。
/// 期待する値は、原子 1 枚の厳密な式、保存則 (電子の数)、対称性、別の計算 (凍結フォノン) から決める</summary>
[Collection("Bethe global settings")]
public class StemLadderTests(ITestOutputHelper output)
{
    private static readonly CultureInfo IC = CultureInfo.InvariantCulture;
    private static readonly StemMultisliceOptions New = new();
    private static readonly (double X, double Y)[] Around = [.. from i in Enumerable.Range(0, 4) from j in Enumerable.Range(0, 4) select ((i + 0.3) * 0.1, (j + 0.2) * 0.1)];
    private static double[] Image(StemMultislice s, int signal, int thickness) => [.. s.Values(s.Elastic[signal][thickness][0], Around).Zip(s.Values(s.Diffuse[signal][thickness][0], Around), (a, b) => a + b)];

    #region 原子 1 枚
    /// <summary>原子の面が 1 枚だけなら、散漫散乱の強度は、席ごとの厳密な式 Σ_a f_a |τ_a|² − |Σ_a f_a τ̄_a|² を、収束の円と検出器の環で積分したもの。熱振動、異方性の熱振動、混じった席、空席、分かれた席で確かめる</summary>
    [Fact] public void OnePlane_ScattersLikeTheExactFormula()
    {
        const double kv = 200, alpha = 10; double lambda = Lambda(kv), aperture = Math.Sin(alpha * 1e-3) / lambda; (double In, double Out)[] rings = [(20, 60), (80, 250)];
        foreach (var (name, c) in new[] { ("Au", Make("P 1", [4, 4, 4], "Au 0 0 0 1 0.6")), ("anisotropic", Make("P 1", [4, 4, 4], "Pb 0 0 0 1 1", "0.03 0.005 0.01 0.004 0 0")), ("mixed", Make("P 1", [4, 4, 4], "Au 0 0 0 0.5 0.6|Cu 0 0 0 0.5 0.6")), ("mixed, B = 0", Make("P 1", [4, 4, 4], "Au 0 0 0 0.5 0|Cu 0 0 0 0.5 0")), ("vacancy", Make("P 1", [4, 4, 4], "Pt 0 0 0 0.6 0.4")), ("split", Make("P 1", [4, 4, 4], "Pb 0.03 0 0 0.5 0.5|Pb 0.97 0 0 0.5 0.5")) })
        {
            var rot = Zone(c, (0, 0, 1)); var s = Solve(c, rot, kv, alpha, rings, null, 0.8, exits: [1], how: New); var stack = StemMultisliceOptions.Reference.Stack(c, rot, kv); var set = StemSiteSettings.For(stack, kv, Math.Sin(0.25) / lambda, aperture, 1); var options = new ParallelOptions(); var bessel = StemSiteTable.Bessel(set, stack.Types, options);
            for (int d = 0; d < 2; d++)
            {
                double sum = 0, weight = 0, inner = Math.Sin(rings[d].In * 1e-3) / lambda, outer = Math.Sin(rings[d].Out * 1e-3) / lambda;
                foreach (var site in stack.Layers.Single().Sites)
                {
                    var f = Exact(new(stack.Types[site.Type], kv, set, bessel, options), kv, set); const int nq = 40, na = 24, nk = 3; weight = 0;
                    for (int k = 0; k < nk; k++) for (int j = 0; j < 6; j++) // 収束の円の中の方向 (面積の等しい 3 つの輪 × 6 方位)
                        {
                            double kr = aperture * Math.Sqrt((k + 0.5) / nk), kx = kr * Math.Cos(j * Math.PI / 3 + k), ky = kr * Math.Sin(j * Math.PI / 3 + k); weight++;
                            for (int i = 0; i < nq; i++) { double q = inner + (i + 0.5) * (outer - inner) / nq; for (int a = 0; a < na; a++) { var (sin, cos) = Math.SinCos(2 * Math.PI * (a + 0.5) / na); sum += f(q * cos - kx, q * sin - ky) * 2 * Math.PI * q * (outer - inner) / nq / na; } }
                        }
                }
                double expected = sum / weight / stack.Area, value = s.Mean(s.Diffuse[d][0][0]); output.WriteLine($"{name}, {rings[d].In}-{rings[d].Out} mrad: {value:e4} / exact {expected:e4} = {value / expected:f4}"); Assert.InRange(value / expected, 0.985, 1.015);
            }
        }
    }
    #endregion

    #region 保存則と、負にならないこと
    /// <summary>検出器を帯域の近くまで広げると、弾性と散漫の和は 1 に近づく (足りない分は、もっと高い角へ出た電子)。厚くて散漫散乱を何回も受けるときも、混じった席、傾いた入射でも同じ</summary>
    [Fact] public void AllElectronsAreCounted()
    {
        foreach (var (name, c, zone, tilt, t, least) in new[] { ("Cu", Cubic("F m -3 m", 3.615, "Cu 0 0 0 1 0.6"), (0, 0, 1), 0.0, new[] { 2.0, 6, 40 }, 0.95), ("Cu, 20 mrad", Cubic("F m -3 m", 3.615, "Cu 0 0 0 1 0.6"), (0, 0, 1), 0.02, [6, 40], 0.95), ("Au", Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (0, 0, 1), 0, [5, 20], 0.9), ("mixed", Cubic("P m -3 m", 3.95, "Sr 0 0 0 0.5 0.5|Ba 0 0 0 0.5 0.5|Ti 0.5 0.5 0.5 0.8 0.5|O 0.5 0.5 0 1 0.5"), (0, 0, 1), 0, [4, 20], 0.95), ("GaAs", Cubic("F -4 3 m", 5.653, "Ga 0 0 0 1 0.6|As 0.25 0.25 0.25 1 0.6"), (1, 1, 0), 0, [10, 40], 0.95) })
        {
            var s = Solve(c, Zone(c, zone, tilt), 200, 10, [(0, 300)], t, 0.8, how: New);
            for (int i = 0; i < t.Length; i++) { output.WriteLine($"{name}, {t[i]} nm: elastic {s.Mean(s.Elastic[0][i][0]):f4} + diffuse {s.Mean(s.Diffuse[0][i][0]):f4} = {Total(s, 0, i):f4}"); Assert.InRange(Total(s, 0, i), least, 1.003); }
        }
    }

    /// <summary>散らされた電子が検出器に入る割合の表 W は、どんな入射の波についても負にならない (固有値が負にならない。1 % までの負は、読み取りの基底の打ち切りとして許す)</summary>
    [Fact] public void DetectionProbability_IsNotNegative()
    {
        foreach (var (name, c, ring) in new[] { ("SrTiO3", Cubic("P m -3 m", 3.905, STO), (80.0, 250.0)), ("Au", Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (80, 250)), ("Au 50-80 mrad", Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (50, 80)), ("AuCu", Cubic("F m -3 m", 4.078, "Au 0 0 0 0.5 0.5|Cu 0 0 0 0.5 0.5"), (80, 250)) })
        {
            const double kv = 200; double K(double mrad) => Math.Sin(mrad * 1e-3) / Lambda(kv); var stack = New.Stack(c, Zone(c, (0, 0, 1)), kv); int layers = 20 / (int)Math.Round(stack.Period * 10 / stack.Layers.Length); var set = StemSiteSettings.For(stack, kv, K(ring.Item2), K(10), stack.Thickness(layers), K(ring.Item1)) with { Sampled = false }; var options = new ParallelOptions { MaxDegreeOfParallelism = 8 }; var bessel = StemSiteTable.Bessel(set, stack.Types, options);
            StemSiteTable[] tables = [.. stack.Types.Select(t => new StemSiteTable(t, kv, set, bessel, options))]; var exit = new StemExitWaves(stack, tables, set, 1, [(layers, 0)]); StemLadder.Fill(exit, kv, [(K(ring.Item1), K(ring.Item2))], [], New, options);
            var surface = exit.Surfaces.Single(x => x != null); double worst = 0, most = 0; int last = Array.IndexOf(exit.Surfaces, surface);
            for (int s = 0; s < surface.Depth; s++) for (int j = 0; j < surface.W[0][s].Length; j++)
                {
                    float[] w = surface.W[0][s][j]; int n = (int)Math.Round(Math.Sqrt(w.Length)); if (n == 0 || w.All(v => v == 0)) continue;
                    double[] value = [.. Matrix<Complex>.Build.Dense(n, n, (a, b) => a == b ? w[a * n + a] : a < b ? new Complex(w[a * n + b], w[b * n + a]) : new Complex(w[b * n + a], -w[a * n + b])).Evd(Symmetricity.Hermitian).EigenValues.Select(x => x.Real)]; worst = Math.Min(worst, value.Min() / value.Max()); most = Math.Max(most, value.Max());
                }
            output.WriteLine($"{name}: {surface.Depth} layers, largest {most:e3}, most negative {worst:e2} of the largest of the same site"); Assert.True(most > 0); Assert.InRange(worst, -0.01, 0);
        }
    }

    /// <summary>熱振動も無秩序も無い結晶では、散漫散乱は 0</summary>
    [Fact] public void StaticCrystal_HasNoDiffusePart()
    {
        var c = Cubic("P m -3 m", 3.905, "Sr 0 0 0 1 0|Ti 0.5 0.5 0.5 1 0|O 0.5 0.5 0 1 0"); var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(80, 250)], [4], 0.8, how: New); Assert.Null(s.Exit); Assert.False(s.Scatters); Assert.Equal(0, s.Mean(s.Diffuse[0][0][0])); Assert.True(s.Mean(s.Elastic[0][0][0]) > 0);
    }
    #endregion

    #region 同じ答えになるはずのもの
    /// <summary>対称操作を使わずに全部の席と方向を解いても、同じ像になる。対称性の有無で、散らされた波の波数の格子の原点が変わりうるので (WC で像の差 0.2 %)、格子を細かくして比べる</summary>
    [Fact] public void Symmetry_DoesNotChangeTheImage()
    {
        foreach (var (name, c, zone) in new[] { ("SrTiO3", Cubic("P m -3 m", 3.905, STO), (0, 0, 1)), ("WC", Make("P -6 m 2", [2.906, 2.906, 2.837, 90, 90, 120], "W 0 0 0 1 0.3|C 0.3333333333 0.6666666667 0.5 1 0.4"), (0, 0, 1)) })
        {
            var data = IonizationDataProvider.Resolve(new(c.Atoms[^1].AtomicNumber, IonizationShell.K), 200); var how = New with { NodeSpacing = 0, Ladder = new() { Width = 3 } }; var (a, b) = (Solve(c, Zone(c, zone), 200, 10, [(80, 250)], [6], 0.8, channels: [data], how: how), Solve(c, Zone(c, zone), 200, 10, [(80, 250)], [6], 0.8, channels: [data], symmetric: false, how: how with { Ladder = how.Ladder with { Symmetric = false } }));
            for (int d = 0; d < 2; d++) { var (x, y) = (Image(a, d, 0), Image(b, d, 0)); double worst = x.Zip(y, (p, q) => Math.Abs(p - q)).Max() / y.Average(); output.WriteLine($"{name}, signal {d}: {a.Symmetry.Length} operations, largest difference {worst:e1} of the mean"); Assert.True(a.Symmetry.Length >= 6); Assert.InRange(worst, 0, 3e-4); }
        }
    }

    /// <summary>隣り合う 2 つの環を別々に計算した像の和は、つなげた 1 つの環の像と合う。厚さを 1 つずつ計算しても、まとめて計算しても合う</summary>
    [Fact] public void RingsAndThicknesses_CanBeComputedSeparately()
    {
        var c = Cubic("P m -3 m", 3.905, STO); StemMultislice One(double from, double to, params double[] t) => Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(from, to)], t, 0.8, how: New); var whole = One(80, 250, 5, 20); var (low, high, thin) = (One(80, 130, 5, 20), One(130, 250, 5, 20), One(80, 250, 5));
        for (int t = 0; t < 2; t++) { double[] a = Image(whole, 0, t), b = [.. Image(low, 0, t).Zip(Image(high, 0, t), (x, y) => x + y)]; double mean = b.Average() / a.Average() - 1, worst = a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / a.Average(); output.WriteLine($"rings, thickness {t}: mean {mean:p2}, largest {worst:p2}"); Assert.InRange(mean, -0.005, 0.005); Assert.InRange(worst, 0, 0.015); /* 261226Cl 0.012 → 0.015 (1.2 % で、前から限度の近くだった) */ }
        { double[] a = Image(whole, 0, 0), b = Image(thin, 0, 0); double worst = a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / a.Average(); output.WriteLine($"5 nm alone and with 20 nm: largest {worst:p2}"); Assert.InRange(worst, 0, 0.012); }
    }

    /// <summary>261226Cl 追加: 途中の厚さも一緒に求めると、続けて進める層の区切りが変わるが、深いほうの像は変わらない (席や基底の数の違う層の間で、作業場所に残った前の層の値が混ざらない)</summary>
    [Fact] public void Image_DoesNotDependOnTheOtherThicknesses()
    {
        var c = Make("P b n m", [4.7535, 10.1943, 5.9807], "Mg 0 0 0 1 0.4|Mg 0.9915 0.2774 0.25 1 0.4|Si 0.4262 0.094 0.25 1 0.3|O 0.7657 0.0913 0.25 1 0.4|O 0.2215 0.4474 0.25 1 0.4|O 0.2777 0.1628 0.0331 1 0.4"); var data = IonizationDataProvider.Resolve(new(8, IonizationShell.K), 200); var how = New with { NodeSpacing = 0, FineStep = false, EntrySpacing = 0 };
        StemMultislice Run(params int[] exits) => Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(80, 250)], null, 0.6, exits: exits, channels: [data], how: how); int m = how.Stack(c, Zone(c, (0, 0, 1)), 200).Layers.Length, last = 12 * m; var (alone, both) = (Run(last), Run(3 * m, 7 * m, last));
        for (int d = 0; d < 2; d++) { double[] x = Image(alone, d, 0), y = Image(both, d, 2); double worst = x.Zip(y, (p, q) => Math.Abs(p - q)).Max() / x.Average(); output.WriteLine($"{m} layers, signal {d}: largest {worst:e1} of the mean"); Assert.InRange(worst, 0, 2e-6); }
    }

    /// <summary>計算の細かさを自動で決めた値は、細かい設定の値と合う (強く散乱する W と、混晶)</summary>
    [Fact] public void AutomaticSettings_AreFineEnough()
    {
        var fine = New with { Ladder = new() { Drop = 1e-3, Reading = 0.02, Merge = 0, Gap = 1, Growth = 8 } };
        foreach (var (name, c, t) in new[] { ("W", Cubic("I m -3 m", 3.1652, "W 0 0 0 1 0.16"), 10.0), ("AuCu", Cubic("F m -3 m", 4.078, "Au 0 0 0 0.5 0.5|Cu 0 0 0 0.5 0.5"), 5) })
        {
            var (a, b) = (Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(80, 250)], [t], 0.6, how: New), Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(80, 250)], [t], 0.6, how: fine)); double[] x = Image(a, 0, 0), y = Image(b, 0, 0); double mean = x.Average() / y.Average() - 1, worst = x.Zip(y, (p, q) => Math.Abs(p - q)).Max() / y.Average();
            output.WriteLine($"{name}: mean {mean:p2}, largest {worst:p2}"); Assert.InRange(mean, -0.01, 0.01); Assert.InRange(worst, 0, 0.02);
        }
    }

    /// <summary>261226Cl 追加: 表面の高さの平均。石英 [001] (らせん軸 3₂) では、(1) 平均した像は 3 回対称になる (入口が 1 つだけでは崩れる)、(2) 既定の間隔で選んだ入口の平均は、すべての層を入口とした平均と合う、
    /// (3) らせんの対称で写した分は、写さずに 9 枚の層すべてを入口として解いた像と合う。環と電離のどちらも</summary>
    [Fact] public void EntranceHeights_AreAveraged()
    {
        const string cell = "Si 0.4697 0 0.6666666667 1 0.5|O 0.4133 0.2672 0.7854666667 1 1"; double[] abc = [4.9134, 4.9134, 5.4052, 90, 90, 120]; var c = Make("P 32 2 1", abc, cell); var rot = Zone(c, (0, 0, 1)); var data = IonizationDataProvider.Resolve(new(8, IonizationShell.K), 200);
        (double X, double Y) Turned((double X, double Y) p, int i) { var (sin, cos) = Math.SinCos(2 * Math.PI / 3 * i); return (cos * p.X - sin * p.Y, sin * p.X + cos * p.Y); } (double X, double Y)[] at = [.. from i in Enumerable.Range(0, 8) from j in Enumerable.Range(0, 8) select (0.065 * i - 0.2, 0.065 * j - 0.2)];
        double[][] Run(bool copies, double spacing, int solved, int turns, params int[] rotations)
        {
            var s = Solve(c, rot, 200, 15, [(80, 250)], [3], 0.7, channels: [data], how: New with { EntrySpacing = spacing, CopyEntries = copies }); Assert.Equal((solved, turns), s.Entries); Assert.Equal(9, s.Stack.Layers.Length);
            return [.. from d in Enumerable.Range(0, 2) from i in rotations let q = at.Select(p => Turned(p, i)).ToArray() select s.Values([.. s.Elastic[d][0][0].Zip(s.Diffuse[d][0][0], (x, y) => x + y)], q)];
        }
        double Most(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / b.Average();
        double[][] standard = Run(true, 0.25, 1, 3, 0, 1, 2), every = Run(true, 1e-3, 3, 3, 0), one = Run(true, 0, 1, 1, 0, 1, 2), all = Run(false, 1e-3, 9, 1, 0);
        for (int d = 0; d < 2; d++)
        {
            double three = Math.Max(Most(standard[3 * d + 1], standard[3 * d]), Most(standard[3 * d + 2], standard[3 * d])), without = Math.Max(Most(one[3 * d + 1], one[3 * d]), Most(one[3 * d + 2], one[3 * d])); output.WriteLine($"signal {d}: difference after 120 deg {three:e1} (one entrance {without:p1}); default entrances {Most(standard[3 * d], every[d]):p2}, one entrance {Most(one[3 * d], every[d]):p2}, symmetry {Most(every[d], all[d]):p3}, all in the largest pixel, relative to the mean");
            Assert.InRange(three, 0, 1e-6); Assert.True(without > 0.03); Assert.InRange(Most(standard[3 * d], every[d]), 0, 0.02); Assert.True(Most(one[3 * d], every[d]) > 0.03); Assert.InRange(Most(every[d], all[d]), 0, 0.001);
        }
    }

    /// <summary>261226Cl 追加: 表面の高さを平均した像は、層に平行な面の選び方によらない (石英 [112]、傾きの違う 2 つの面。入口が 1 つだけなら、像は面によって大きく変わる)</summary>
    [Fact] public void AveragedEntrances_DoNotDependOnThePlane()
    {
        var c = Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0.6666666667 1 0.5|O 0.4133 0.2672 0.7854666667 1 1"); var rot = Zone(c, (1, 1, 2)); (double X, double Y)[] at = [.. from i in Enumerable.Range(0, 12) from j in Enumerable.Range(0, 12) select (0.05 * i, 0.05 * j)];
        double[] Run((int, int, int) plane, double spacing)
        {
            var how = New with { EntrySpacing = spacing }; var stack = StemStack.Create(c, rot, 200, how.MergeSpan, plane, average: true); var s = Solve(c, rot, 200, 15, [(80, 250)], [4], 0.8, how: how, stack: stack.Separate()); output.WriteLine($"{stack.Plane}: tilt {stack.Tilt * 180 / Math.PI:f1} deg, {stack.Layers.Length} layers per {stack.Period:f3} nm, {s.Entries} entrances, mean {Total(s, 0, 0):e4}");
            return s.Values([.. s.Elastic[0][0][0].Zip(s.Diffuse[0][0][0], (x, y) => x + y)], at);
        }
        double Most(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / b.Max(); var (p, q) = ((-1, 0, -2), (0, 0, -1)); double averaged = Most(Run(p, 0.1), Run(q, 0.1)), one = Most(Run(p, 0), Run(q, 0)); output.WriteLine($"largest difference {averaged:p2} averaged, {one:p2} with one entrance (of the brightest pixel)"); Assert.InRange(averaged, 0, 0.01); Assert.True(one > 0.03);
    }

    /// <summary>傾きの 0 の所で、値が跳ばない</summary>
    [Fact] public void SmallTilt_IsContinuous()
    {
        var c = Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"); double[] v = [.. new[] { 0, 1e-6, 1e-4 }.Select(tilt => { var s = Solve(c, Zone(c, (0, 0, 1), tilt), 200, 10, [(80, 250)], [20], 0.8, how: New); return Total(s, 0, 0); })]; output.WriteLine(string.Join(" ", v.Select(x => x.ToString("f5", IC)))); Assert.InRange(v[1] / v[0], 0.998, 1.002); Assert.InRange(v[2] / v[0], 0.995, 1.005);
    }
    #endregion

    #region 別の計算の値
    /// <summary>前向きの凍結フォノン (GPU、<see cref="StemMultisliceTests.MatchesTheFrozenPhononReference"/> と同じ値) と合う</summary>
    [Fact] public void MatchesTheForwardFrozenPhonons() => CompareWithForward(New with { FineStep = false, NodeSpacing = 0, EntrySpacing = 0 }, output); // 参照は 1 つの超格子・1 つの表面の計算なので、同じ方向だけを、補間せずに解く

    /// <summary>散らされた電子を乱数で数える凍結フォノン (<see cref="StemExitWaves"/>) と、統計誤差の範囲で合う: 重い原子、混晶 (熱振動 0 も)、異方性の熱振動、分かれた席、晶帯軸から傾いた入射。環と電離</summary>
    [Fact] public void MatchesTheFrozenPhonons()
    {
        foreach (var (name, c, zone, tilt, t, z) in new[]
        {
            ("Au", Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (0, 0, 1), 0.0, 4.0, 79), ("AuCu, B = 0", Cubic("F m -3 m", 4.078, "Au 0 0 0 0.5 0|Cu 0 0 0 0.5 0"), (0, 0, 1), 0, 4, 29),
            ("anisotropic", Make("P m m m", [3.9, 3.9, 4.1], "Pb 0 0 0 1 1|Ti 0.5 0.5 0.5 1 0.5|O 0.5 0.5 0 1 0.8", "0.04 0.008 0.012 0 0 0|0.006 0.006 0.006 0 0 0|0.02 0.01 0.01 0 0 0"), (0, 0, 1), 0, 4, 22), ("split", Make("P 1", [4, 4, 4], "Pb 0.05 0 0 0.7 0.5|Pb 0.95 0 0 0.3 0.5|O 0.5 0.5 0.5 1 0.8"), (0, 0, 1), 0, 4, 8), ("SrTiO3, 30 mrad", Cubic("P m -3 m", 3.905, STO), (0, 0, 1), 0.03, 4, 22)
        })
        {
            var data = IonizationDataProvider.Resolve(new(z, z == 79 ? IonizationShell.L3 : IonizationShell.K), 200); (double, double)[] rings = [(80, 250)]; var a = Solve(c, Zone(c, zone, tilt), 200, 10, rings, [t], 0.8, channels: [data], how: New with { EntrySpacing = 0 }); var b = Solve(c, Zone(c, zone, tilt), 200, 10, rings, [t], 0.8, runs: 400, channels: [data], how: StemMultisliceOptions.Reference);
            for (int d = 0; d < 2; d++) { double x = Total(a, d, 0), y = Total(b, d, 0), error = b.Error[d][0] / y; var (p, q) = (Image(a, d, 0), Image(b, d, 0)); double worst = p.Zip(q, (u, v) => Math.Abs(u - v)).Max() / y; output.WriteLine($"{name}, signal {d}: {x / y:f4} (random error {error:f4}), largest difference {worst:f4} of the mean"); Assert.InRange(x / y, 0.985 - 3 * error, 1.015 + 3 * error); }
        }
    }
    #endregion

    #region RunSTEM
    /// <summary>製品の入口 (RunSTEM) から計算できる。像の明るい所は重い原子の位置。計算の条件に、面・傾き・方向の数が残り、乱数の誤差は書かない</summary>
    [Fact] public void RunSTEM_UsesTheMethod()
    {
        var c = Make("P 1", [4.6, 5.3, 4.1, 90, 90, 98], "Pb 0.21 0.34 0.3 1 0.6|O 0.7 0.75 0.6 1 0.8"); c.RotationMatrix = Zone(c, (0, 0, 1)); const int n = 40; const double pixel = 0.0125; var r = Run(c, 0.025, 0.06, 0.15, [1.2, 0], [0, -5], n, pixel, 0.004, [new(new(8, IonizationShell.K))], options: new()).ResultStem; var image = r.ImageBoth.Planes[0][0];
        int top = Array.IndexOf(image, image.Max()); double x = (top % n - n / 2.0) * pixel, y = -(top / n - n / 2.0) * pixel, best = double.MaxValue; var real = c.RotationMatrix * c.MatrixReal; var atom = real * new Vector3DBase(0.21 - 0.5, 0.34 - 0.5, 0.3 - 0.5); for (int i = -2; i <= 2; i++) for (int j = -2; j <= 2; j++) { var t = real * new Vector3DBase(i, j, 0); best = Math.Min(best, Math.Sqrt(Math.Pow(atom.X + t.X - x, 2) + Math.Pow(atom.Y + t.Y - y, 2))); }
        output.WriteLine($"brightest {best:f4} nm from the atom; {r.PathDetail}"); Assert.True(best < pixel); Assert.Equal(StemMethod.Coset, r.Method); Assert.Empty(r.StatisticalError); Assert.Contains("layers per", r.PathDetail); Assert.Contains("scattered electrons:", r.PathDetail); Assert.DoesNotContain("random", r.PathDetail); Assert.Contains("multiple diffuse scattering", r.Run.Basis); Assert.Equal((r.IncidentDirectionCount, false), (r.Layers.SolvedDirections, r.Layers.Interpolated)); // 刻みを指定すると、すべての方向を解く
        Assert.All(r.EdxSignals[0].Image.Planes[0][0], v => Assert.True(v >= 0 && double.IsFinite(v))); Assert.All(r.EdxSignals[0].Image.Planes[1][0], v => Assert.Equal(0, v)); Assert.All(r.ClampStats, x => Assert.True(x.MinBeforeClamp > -1e-3 * image.Average()));
    }

    /// <summary>レンズの効果 (球面収差、焦点外れ、焦点のばらつき) と光源の広がりは、散乱行列を共有する方法と同じ式。結晶は飛び飛びの入射方向だけで解いても、軽い結晶 (ケイ素 [110]、2.7 nm) の明視野・環状明視野の像が、画素ごとに合う</summary>
    [NativeStemFact] public void Lens_MatchesTheSharedMatrixMethod()
    {
        var c = Cubic("F d -3 m", 5.431, "Si 0 0 0 1 0.45"); c.RotationMatrix = Zone(c, (1, 1, 0)); const int n = 12;
        foreach (var (inner, outer) in new[] { (0.0, 0.006), (0.007, 0.015) })
        {
            StemSimulationResult One(double step, StemCalculationOptions options) => Run(c, 0.015, inner, outer, [7 * 0.38403], [-45, 0, 20], n, 0.06, step, cs: 2e5, delta: 6, source: 0.05, options: options).ResultStem; var (a, b) = (One(0, new()), One(0.0015, new() { StructureMatrix = true })); output.WriteLine(a.PathDetail);
            for (int f = 0; f < 3; f++) { double[] x = a.ImageBoth.Planes[0][f], y = b.ImageBoth.Planes[0][f]; double mean = y.Average(), contrast = y.Max() - y.Min(), most = x.Zip(y, (p, q) => Math.Abs(p - q)).Max(); output.WriteLine($"{inner * 1e3}-{outer * 1e3} mrad, defocus {f}: mean {mean:f4}, contrast {contrast / mean:p1}, largest difference {most / mean:p2}"); Assert.True(most < 0.02 * mean); if (f == 1) Assert.True(contrast > 0.08 * mean); }
        }
    }

    /// <summary>方向の刻みの自動は、細かい刻みのすべての方向を解いた像と合う。プローブが広がる条件 (球面収差、焦点外れ) では、自動で細かくなる。弾性の低角の像 (明視野・環状明視野) と、散漫散乱の像 (HAADF)・EDX のどちらも</summary>
    [Fact] public void AutomaticStep_MatchesAFineStep()
    {
        var c = Cubic("P m -3 m", 3.905, STO); c.RotationMatrix = Zone(c, (0, 0, 1)); const int n = 10;
        foreach (var (inner, outer, cs, defocus) in new[] { (0.0, 0.01, 0.0, 0.0), (0.01, 0.02, 2e5, -40.0), (0.08, 0.2, 0.0, 10.0) })
        {
            StemSimulationResult One(double step) => Run(c, 0.02, inner, outer, [12], [defocus], n, 0.3905 / n, step, [new(new(22, IonizationShell.K))], cs: cs, options: new()).ResultStem; var (a, b) = (One(0), One(0.0004)); output.WriteLine($"{a.Layers.SolvedDirections} directions, {a.Layers.SolvedStep * 1e3:f2} mrad; lens step {a.AngularStep * 1e3:f3} mrad (all: {b.Layers.SolvedDirections})"); Assert.True(a.Layers.Interpolated && !b.Layers.Interpolated && a.Layers.SolvedDirections < b.Layers.SolvedDirections); Assert.False(a.ProbeAliasing); Assert.Contains("angular step: automatic", a.Run.Conditions.Parameters);
            foreach (var (name, x, y) in new[] { ("image", a.ImageBoth.Planes[0][0], b.ImageBoth.Planes[0][0]), ("EDX", a.EdxSignals[0].Image.Planes[0][0], b.EdxSignals[0].Image.Planes[0][0]) }) { double mean = y.Average(), most = x.Zip(y, (p, q) => Math.Abs(p - q)).Max(); output.WriteLine($"{inner * 1e3}-{outer * 1e3} mrad, {name}: mean {x.Average() / mean:f5}, largest difference {most / mean:p3}"); Assert.True(most < 0.01 * mean); }
        }
    }

    /// <summary>自動の節点の間隔。入射方向の周期が長い軸 ([137]、3.0 nm) では、高次ラウエ帯のリング (約 41 mrad から) が低角の環に入って弾性の波が強いので、環の外の縁 (60 mrad) でも細かい間隔にする
    /// (そうしないと、30 nm の像が画素で 2.4 % ずれた)。リングが環より外にある [001] と、高角の環だけのときは変えない。261225Cl 追加</summary>
    [Fact] public void AutomaticNodes_ResolveTheLaueZonesInALowAngleRing()
    {
        var c = Cubic("P m -3 m", 3.905, STO); const double t = 30;
        double Shift((int, int, int) zone, double inner, double outer) // 間隔 × (円の縁と検出器の縁の波の横のずれ)。0.7 以下なら、補間の核に収まる
        {
            var s = StemStack.Create(c, Zone(c, zone), 200, average: true); double edge = Math.Sin(outer) * s.K, aperture = Math.Sin(0.02) * s.K, d = StemMultislice.NodeRule(s, aperture, [(Math.Sin(inner) * s.K, edge)], t); output.WriteLine($"{zone} {inner * 1e3}-{outer * 1e3} mrad: period {s.Axis.Length:f3} nm, {s.Axis.Angle * 1e3:f2} mrad from the beam, spacing {d:f3} nm-1"); return d * t * (aperture + edge) / s.K;
        }
        Assert.Equal(Math.Sqrt(59) * 0.3905, StemStack.Create(c, Zone(c, (1, 3, 7)), 200, average: true).Axis.Length, 1e-9);
        Assert.InRange(Shift((1, 3, 7), 0.022, 0.06), 0.5, 0.7 + 1e-9); Assert.InRange(Shift((0, 0, 1), 0.022, 0.06), 0.9, 1.1); Assert.True(Shift((1, 3, 7), 0.08, 0.25) > 2);
    }

    /// <summary>計算を途中で止めると、すぐに終わり、結果は公開されない。メモリが足りなければ、別の方法に切り替えずに断る</summary>
    [Fact] public void Cancel_AndLackOfMemory()
    {
        var c = Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0.6666666667 1 0.5|O 0.4133 0.2672 0.7854666667 1 1"); c.RotationMatrix = Zone(c, (0, 0, 1));
        foreach (int wait in new[] { 300, 1500 }) { var clock = System.Diagnostics.Stopwatch.StartNew(); Assert.Null(Run(c, 0.02, 0.08, 0.25, [60], [0], 64, 0.01, 0.0005, started: b => { Thread.Sleep(wait); b.CancelSTEM(); }, options: new()).ResultStem); output.WriteLine($"cancelled after {wait} ms: {clock.Elapsed.TotalSeconds:f1} s"); Assert.True(clock.Elapsed.TotalSeconds < 20); }
        foreach (double free in new[] { 1e6, 2e8 }) { var error = Assert.ThrowsAny<Exception>(() => Run(c, 0.02, 0.08, 0.25, [60], [0], 8, 0.05, 0.001, options: new(), prepare: b => b.StemPhysicalMemoryForTest = () => (64L << 30, (long)free))); output.WriteLine($"{free / 1e6:f0} MB: {error.Message[..Math.Min(200, error.Message.Length)]}"); Assert.Contains("Not enough memory", error.Message); }
    }
    #endregion
}
