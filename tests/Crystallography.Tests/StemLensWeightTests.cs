using System;
using System.Linq;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規: 逆格子にそろえた STEM の入射方向の格子の、レンズの重み (<see cref="StemDirectionGrid.LensWeights"/>)。
/// 組 (K, K+q) の重み = K に最も近い領域 (ウィグナー・ザイツセル) のうち、両方が収束の円の中に入る面積の割合。定義どおりの値か、足すと 2 つの円の重なりになるか、
/// 格子の対称で変わらないか (代表だけを解いて写す前提) を、像を計算せずに確かめる。像での確認は <see cref="StemCosetEdxTests"/>・<see cref="StemCosetTests"/></summary>
public class StemLensWeightTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.015;

    /// <summary>面内の格子の形が違う 5 つの向き (正方・六方・心のある長方・長方・斜交) と、そのセルの角の数・格子を保つ回転と鏡映の数 (恒等を含む)</summary>
    private static (string Name, StemDirectionGrid Grid, int Corners, int Operations)[] Grids(double step)
    {
        static StemDirectionGrid Make(string cif, (int U, int V, int W) zone, double turn, double step)
        {
            var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
            var rotation = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(c, zone.U, zone.V, zone.W);
            return StemDirectionGrid.Create(c, rotation, KV, Conv, step, maxGrowth: 4, lensWeights: true)!;
        }
        string oblique = StemDirectionGridTests.OrthoCifText.Replace("_cell_angle_gamma 90", "_cell_angle_gamma 103").Replace("P m m m", "P 1").Replace("number 47", "number 1");
        return
        [
            ("Si [001]", Make(StemDepthPhaseTests.SiCifText, (0, 0, 1), 11, step), 4, 8),
            ("wurtzite [001]", Make(StemBasisTests.SiC4HCifText, (0, 0, 1), 0, step), 6, 12),
            ("Si [110]", Make(StemDepthPhaseTests.SiCifText, (1, 1, 0), 17, step), 6, 4),
            ("orthorhombic [001]", Make(StemDirectionGridTests.OrthoCifText, (0, 0, 1), 0, step), 4, 4),
            ("oblique [001]", Make(oblique, (0, 0, 1), 0, step), 6, 2),
        ];
    }

    private static DirectionCell Cell(StemDirectionGrid g) => new(g.E1, g.E2);

    /// <summary>すべての方向で足すと、重みは 2 つの円の重なり (レンズ形) の面積になる (q = 0 なら円の面積)。刻みに依らず丸めの範囲で成り立つ</summary>
    [Fact]
    public void Weights_SumToTheOverlapOfTheTwoDiscs()
    {
        foreach (double step in new[] { 0.0011, 0.004 })
            foreach (var (name, g, corners, _) in Grids(step))
            {
                var cell = Cell(g); var (e1, e2) = (g.E1, g.E2); double r = Math.Sin(Conv) / g.Wavelength, worst = 0;
                Assert.Equal(corners, cell.CornerCount);
                Assert.Equal(1, cell.Area / Math.Abs(e1.X * e2.Y - e1.Y * e2.X), 1e-12);
                Assert.Equal(1, g.IncidentWeight * cell.Area / (Math.PI * r * r), 1e-12);
                int half = (int)(Math.Sin(Conv) / g.EffectiveStep);
                foreach (var (u, v) in new[] { (1, 0), (0, 1), (1, 1), (1, -1), (half, 0), (0, half), (half, half / 2), (-half, half), (2 * half - 1, 0) })
                {
                    double sum = 0, x = u * e1.X + v * e2.X, y = u * e1.Y + v * e2.Y, d = Math.Sqrt(x * x + y * y);
                    for (int n = 0; n < g.Points.Length; n++)
                        if (g.IndexOf(g.Points[n].I + u, g.Points[n].J + v) is var m && m >= 0)
                        {
                            double w = g.PairWeight(n, m); sum += w;
                            Assert.Equal(w, g.PairWeight(m, n)); // ±q の組はちょうど同じ値 (I(−q) = I(q)* を崩さない)
                            Assert.InRange(w, 0, Math.Min(g.Weight[n], g.Weight[m]) + 1e-12);
                        }
                    double lens = d >= 2 * r ? 0 : 2 * r * r * Math.Acos(d / (2 * r)) - d / 2 * Math.Sqrt(4 * r * r - d * d);
                    worst = Math.Max(worst, Math.Abs(sum * cell.Area - lens) / (Math.PI * r * r));
                }
                output.WriteLine($"{name}, {g.IncidentCount} directions (weight {g.IncidentWeight:f2}), {cell.CornerCount} corners: largest error of the overlap area {worst:e1} of the disc");
                Assert.True(worst < 1e-8, $"{name}: {worst:e2}"); // 1e-9 以下の重みを 0 とみなす分まで
            }
    }

    /// <summary>収束の円の縁がセルの辺にちょうど接するときも、重みの和は 2 つの円の重なりの面積になる。格子の半径が e₁ の長さの半整数倍のときに起きる (収束の円の端が逆格子の中点に来て、b₁ を奇数に分けたとき)。
    /// 円弧がセルの中にあるかを弧の 1 点だけで決めると、その点が接点に当たり、丸めしだいで和が 1〜14 % ずれた</summary>
    [Fact]
    public void Weights_AreExactWhenTheApertureTouchesACellEdge()
    {
        double worst = 0; int tangent = 0;
        foreach (var (name, x2, y2) in new[] { ("square", 0.0, 1.0), ("rectangle", 0.0, 1.37), ("hexagonal", 0.5, Math.Sqrt(3) / 2), ("centred", 0.5, 0.71), ("oblique", 0.31, 1.13) })
            foreach (double turn in new[] { 0, 11, 17, 30, 45, 61.3 })
                foreach (double size in new[] { 1, 0.2328, 1 / 3.0 })
                {
                    double c = Math.Cos(turn * Math.PI / 180) * size, s = Math.Sin(turn * Math.PI / 180) * size;
                    (double X, double Y) e1 = (c, s), e2 = (x2 * c - y2 * s, x2 * s + y2 * c);
                    var cell = new DirectionCell(e1, e2);
                    foreach (double half in new[] { 1.5, 2.5, 3.5, 5.5, 6.5, 10.5 })
                        foreach (var (u, v) in new[] { (0, 0), (1, 0), (2, 1) })
                        {
                            double r = half * size, sum = 0, qx = u * e1.X + v * e2.X, qy = u * e1.Y + v * e2.Y, d = Math.Sqrt(qx * qx + qy * qy); int n = (int)(3 * half) + 6;
                            for (int i = -n; i <= n; i++)
                                for (int j = -n; j <= n; j++)
                                {
                                    double x = i * e1.X + j * e2.X, y = i * e1.Y + j * e2.Y;
                                    sum += cell.Overlap([(x, y, r), (x + qx, y + qy, r)]);
                                }
                            double lens = d >= 2 * r ? 0 : 2 * r * r * Math.Acos(d / (2 * r)) - d / 2 * Math.Sqrt(4 * r * r - d * d), error = Math.Abs(sum * cell.Area - lens) / (Math.PI * r * r);
                            worst = Math.Max(worst, error); tangent++;
                            Assert.True(error < 1e-9, $"{name} turned by {turn}, size {size:g4}, radius {half} |e1|, shift ({u}, {v}): {error:e2}");
                        }
                }
        output.WriteLine($"{tangent} cases, largest error of the overlap area {worst:e1} of the disc");

        // 実際の格子で (立方晶 0.3905 nm・200 kV、収束の円の端が b₁ の中点): 直す前は b₁ を 11 に分けると和が 1.05 %、3 では 14 % 大きかった
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDirectionGridTests.OrthoCifText.Replace("a 4.0", "a 3.905").Replace("b 5.1234567", "b 3.905").Replace("c 3.3", "c 3.905")).ToCrystal();
        double conv = Math.Asin(UniversalConstants.Convert.EnergyToElectronWaveLength(KV) / 0.3905 / 2);
        for (int m = 3; m <= 41; m += 2)
        {
            var g = StemDirectionGrid.Create(crystal, new Matrix3D(), KV, conv, 2 * conv / m * 1.0001, lensWeights: true)!;
            Assert.Equal((m, m), (g.M1, g.M2));
            double r = Math.Sin(conv) / g.Wavelength;
            Assert.Equal(1, g.IncidentWeight * Cell(g).Area / (Math.PI * r * r), 1e-8);
        }
    }

    /// <summary>重みが定義どおり: 平面を細かく区切った点のうち、その方向が最も近い格子点になるものを数え、両方の円の中にある割合と比べる (セルの形も面積の式も使わない)</summary>
    [Fact]
    public void Weights_MatchCountingTheNearestPoints()
    {
        foreach (var (name, g, _, _) in Grids(0.004))
        {
            var (e1, e2) = (g.E1, g.E2); double r = Math.Sin(Conv) / g.Wavelength, reach = Cell(g).Radius * 1.001, worst = 0; int tested = 0;
            for (int n = 0; n < g.Points.Length; n++)
                foreach (var (u, v) in new[] { (0, 0), (1, 0), (2, -1), (-3, 2) })
                {
                    int m = g.IndexOf(g.Points[n].I + u, g.Points[n].J + v);
                    if (m < 0 || g.PairWeight(n, m) is 0 or 1 || (n * 7 + u) % 3 != 0) continue; // 縁の組を間引いて調べる
                    double kx = g.Points[n].I * e1.X + g.Points[n].J * e2.X, ky = g.Points[n].I * e1.Y + g.Points[n].J * e2.Y, qx = u * e1.X + v * e2.X, qy = u * e1.Y + v * e2.Y;
                    int inCell = 0, inBoth = 0; const int N = 300;
                    for (int a = 0; a < N; a++)
                        for (int b = 0; b < N; b++)
                        {
                            double x = reach * (2 * (a + 0.5) / N - 1), y = reach * (2 * (b + 0.5) / N - 1), own = x * x + y * y; bool nearest = true;
                            for (int i = -2; i <= 2 && nearest; i++)
                                for (int j = -2; j <= 2 && nearest; j++)
                                {
                                    double dx = x - i * e1.X - j * e2.X, dy = y - i * e1.Y - j * e2.Y; nearest = (i, j) == (0, 0) || own <= dx * dx + dy * dy;
                                }
                            if (!nearest) continue;
                            inCell++;
                            if ((kx + x) * (kx + x) + (ky + y) * (ky + y) <= r * r && (kx + qx + x) * (kx + qx + x) + (ky + qy + y) * (ky + qy + y) <= r * r) inBoth++;
                        }
                    worst = Math.Max(worst, Math.Abs((double)inBoth / inCell - g.PairWeight(n, m))); tested++;
                }
            output.WriteLine($"{name}: {tested} pairs, largest difference {worst:e1}");
            Assert.True(tested >= 10 && worst < 0.01, $"{name}: {tested}, {worst:e2}"); // 数える点の粗さ (1 つのセルにおよそ 5 万点) の分
        }
    }

    /// <summary>検出器の縁も面積で数える: 組 (a, b) が出口の波 p で干渉するときの重みが、定義どおり (最も近い点を数えた割合) で、環を分けて足すと元の組の重みに戻る。
    /// 縁が収束の円に重なる検出器 (0〜α、α/2〜α)、少しだけずれた検出器、セルより小さい検出器を含む</summary>
    [Fact]
    public void DetectorWeights_MatchCountingAndAddUp()
    {
        foreach (var (name, g, _, _) in Grids(0.004))
        {
            double alpha = Math.Sin(Conv) / g.Wavelength, reach = Cell(g).Radius * 1.001, worst = 0; int tested = 0;
            // 真空で検出器に入る割合は、2 つの同心円の面積の比そのもの
            foreach (var (inner, outer) in new[] { (0, 1.0), (0.5, 1.0), (0, 0.33), (0.2, 0.7), (0.9, 1.4), (0, 5), (0, 0.05) })
                {
                var (share, count) = g.Vacuum(inner * alpha, outer * alpha);
                Assert.Equal(Math.Min(outer, 1) * Math.Min(outer, 1) - inner * inner, share, 1e-8);
                Assert.InRange(count, 1, g.IncidentCount);
            }
            Assert.Equal((0, 0), g.Vacuum(1.01 * alpha, 5 * alpha)); // 収束の円の外の環には、割合も数も 0
            for (int n = 0; n < g.Points.Length; n++)
                foreach (var (u, v, i, j) in new[] { (0, 0, 0, 0), (1, 0, 0, 0), (2, -1, 2, -1), (-3, 2, 1, 1) }) // b = a + (u, v)、p = a + (i, j)
                {
                    int m = g.IndexOf(g.Points[n].I + u, g.Points[n].J + v); if (m < 0) continue;
                    var (a, b, p) = (g.PointAt(g.Points[n].I, g.Points[n].J), g.PointAt(g.Points[m].I, g.Points[m].J), g.PointAt(g.Points[n].I + i, g.Points[n].J + j));
                    double pair = g.PairWeight(n, m), sum = 0; double[] radii = [0, 0.04, 0.5, 0.98, 1, 1.07, 9];
                    for (int k = 1; k < radii.Length; k++)
                    {
                        double w = g.DetectorWeight(n, m, p, radii[k - 1] * alpha, radii[k] * alpha); sum += w;
                        Assert.Equal(w, g.DetectorWeight(m, n, p, radii[k - 1] * alpha, radii[k] * alpha));
                        double share = g.DetectorShare(p, radii[k - 1] * alpha, radii[k] * alpha);
                        if (pair == 1) Assert.Equal(share, w, 1e-12); else if (share == 1) Assert.Equal(pair, w, 1e-12);
                        if (w is 0 || Math.Abs(w - pair) < 1e-12 || (n * 7 + u + k) % 5 != 0) continue;
                        int inCell = 0, inAll = 0; const int N = 300; double r0 = radii[k - 1] * alpha, r1 = radii[k] * alpha; var (e1, e2) = (g.E1, g.E2);
                        for (int s = 0; s < N; s++)
                            for (int t = 0; t < N; t++)
                            {
                                double x = reach * (2 * (s + 0.5) / N - 1), y = reach * (2 * (t + 0.5) / N - 1), own = x * x + y * y; bool nearest = true;
                                for (int c = -2; c <= 2 && nearest; c++)
                                    for (int d = -2; d <= 2 && nearest; d++) { double dx = x - c * e1.X - d * e2.X, dy = y - c * e1.Y - d * e2.Y; nearest = (c, d) == (0, 0) || own <= dx * dx + dy * dy; }
                                if (!nearest) continue;
                                inCell++;
                                double R(( double X, double Y) z) => Math.Sqrt((z.X + x) * (z.X + x) + (z.Y + y) * (z.Y + y));
                                if (R(a) <= alpha && R(b) <= alpha && R(p) >= r0 && R(p) < r1) inAll++;
                            }
                        worst = Math.Max(worst, Math.Abs((double)inAll / inCell - w)); tested++;
                    }
                    Assert.Equal(pair, sum, 1e-11);
                }
            output.WriteLine($"{name}: {tested} pairs on a detector edge, largest difference {worst:e1}");
            Assert.True(tested >= 10 && worst < 0.01, $"{name}: {tested}, {worst:e2}");
        }
    }

    /// <summary>格子を保つ回転・鏡映で移した組は同じ重み。行列共有の方法は、対称で移り合う組の代表だけを解いて写すので、これが崩れると像が変わる
    /// (基底 e₁・e₂ の平行四辺形のセルでは、六方の格子の 3 回・6 回の回転で崩れる)</summary>
    [Fact]
    public void Weights_AreInvariantUnderTheSymmetryOfTheLattice()
    {
        foreach (var (name, g, _, operations) in Grids(0.0025))
        {
            var (e1, e2) = (g.E1, g.E2); double g11 = e1.X * e1.X + e1.Y * e1.Y, g22 = e2.X * e2.X + e2.Y * e2.Y, g12 = e1.X * e2.X + e1.Y * e2.Y, tol = 1e-9 * (g11 + g22), worst = 0; int found = 0, edge = 0;
            for (int code = 0; code < 81; code++)
            {
                int a = code % 3 - 1, b = code / 3 % 3 - 1, c = code / 9 % 3 - 1, d = code / 27 - 1;
                if (a * d - b * c is not (1 or -1) || Math.Abs(a * a * g11 + 2 * a * c * g12 + c * c * g22 - g11) > tol || Math.Abs(b * b * g11 + 2 * b * d * g12 + d * d * g22 - g22) > tol
                    || Math.Abs(a * b * g11 + (a * d + b * c) * g12 + c * d * g22 - g12) > tol) continue;
                found++;
                int Image(int n) => g.IndexOf(a * g.Points[n].I + b * g.Points[n].J, c * g.Points[n].I + d * g.Points[n].J);
                for (int n = 0; n < g.Points.Length; n++)
                {
                    Assert.True(Image(n) >= 0, $"{name}: 入射の方向の集まりが対称で移らない");
                    foreach (var (u, v) in new[] { (0, 0), (1, 0), (2, 3), (-4, 1) })
                        if (g.IndexOf(g.Points[n].I + u, g.Points[n].J + v) is var m && m >= 0)
                        {
                            double w = g.PairWeight(n, m); if (w is > 0 and < 1) edge++;
                            worst = Math.Max(worst, Math.Abs(w - g.PairWeight(Image(n), Image(m))));
                            double r = Math.Sin(Conv) / g.Wavelength; // 検出器の縁が収束の円に重なるときも
                            (double X, double Y) At(int x) => g.PointAt(g.Points[x].I, g.Points[x].J);
                            worst = Math.Max(worst, Math.Abs(g.DetectorWeight(n, m, At(n), r / 2, r) - g.DetectorWeight(Image(n), Image(m), At(Image(n)), r / 2, r)));
                        }
                }
            }
            output.WriteLine($"{name}: {found} operations, {edge} pairs at the edge, largest difference {worst:e1}");
            Assert.True(found >= operations && edge > 50, $"{name}: {found} operations, {edge}"); // 細分の数が 2 つの向きで違うと、格子の形は結晶より対称が低いことがある
            Assert.True(worst < 1e-9, $"{name}: {worst:e2}");
        }
    }

    /// <summary>重みを使わない格子 (既定) は、円の中の点の重みが 1、組の重みも 1</summary>
    [Fact]
    public void WithoutWeights_EveryIncidentDirectionCountsOnce()
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var g = StemDirectionGrid.Create(c, StemDirectionGridTests.ZoneRotation(c, 0, 0, 1), KV, Conv, 0.002, extraRadius: 1)!;
        Assert.False(g.LensWeights);
        Assert.Equal(g.IncidentCount, g.IncidentWeight);
        Assert.Contains(false, g.Incident);
        for (int n = 0; n < g.Points.Length; n++) { Assert.Equal(g.Incident[n] ? 1 : 0, g.Weight[n]); Assert.Equal(g.Incident[n] && g.Incident[0] ? 1 : 0, g.PairWeight(n, 0)); }
        Assert.True(g.IncidentRadius <= Math.Sin(Conv) / g.Wavelength * (1 + 1e-12));
    }
}

/// <summary>261222Cl 新規: レンズの重みと面積で数えた検出器の縁を、実際の像の計算 (RunSTEM と行列共有の入口) で確かめる</summary>
[Collection("Bethe global settings")]
public class StemLensWeightRunTests(ITestOutputHelper output)
{
    private const double KV = 200;

    private static Crystal Si()
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], c.CellValue);
        c.RotationMatrix = new Matrix3D();
        return c;
    }

    private static StemSimulationResult Run(StemMethod method, bool lens, double conv, (double Inner, double Outer) detector, double thickness, int beams = 40, int div = 24,
        StemCalculationOptions options = null, bool? lattice = null, double tilt = 0)
    {
        var c = Si();
        if (tilt != 0) c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), tilt);
        var bethe = new BetheMethod(c) { StemLensWeightsForTest = lens, StemLatticeGridForTest = lattice };
        using var done = new System.Threading.ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (_, e) => { error = e.Error; done.Set(); };
        var context = System.Threading.SynchronizationContext.Current;
        System.Threading.SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(beams, KV, 0, 0, 1, new System.Drawing.Size(8, 8), 0.05, 0, c.RotationMatrix, [thickness], [0.0], DynamicalRuns.Grid(div, Math.Sin(conv * 1.05)), conv, detector.Inner, detector.Outer,
                thread: 4, options: (options ?? new StemCalculationOptions { StructureMatrix = true, HolzLayers = 0 }) with { Method = method });
        }
        finally { System.Threading.SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM did not finish in 5 minutes");
        Assert.True(error is null, error?.ToString());
        return bethe.ResultStem;
    }

    /// <summary>入射電子 1 個あたりにする数は重みの和で、真空で検出器に入る割合は円の面積の比そのもの (検出器の縁が収束の円の縁に重なっても 1)。
    /// 重みを使わない指定では、従来どおり方向の数とその比</summary>
    [NativeStemFact]
    public void Normalization_UsesTheWeightsAndTheAreaOfTheDetector()
    {
        const double conv = 0.010;
        double half = Math.Pow(Math.Sin(conv / 2) / Math.Sin(conv), 2);
        foreach (var method in new[] { StemMethod.Conventional, StemMethod.Coset })
            foreach (var (inner, outer, fraction) in new[] { (0.0, conv, 1.0), (0.0, conv / 2, half), (conv / 2, conv, 1 - half), (0.080, 0.250, 0.0) })
            {
                var on = Run(method, true, conv, (inner, outer), 1); var off = Run(method, false, conv, (inner, outer), 1);
                output.WriteLine($"{method} {inner * 1e3:g3}-{outer * 1e3:g3} mrad: weighted {on.VacuumFraction:f12} (N {on.IncidentDirectionCount}, weight {on.IncidentWeight:f3}); hard {off.VacuumFraction:f6} (N {off.IncidentDirectionCount})");
                Assert.Equal(method, on.Method);
                Assert.StartsWith($"{on.IncidentDirectionCount} directions on the projected reciprocal lattice", on.DirectionGrid);
                Assert.Contains("aperture overlap weighted", on.DirectionGrid); Assert.DoesNotContain("weighted", off.DirectionGrid);
                Assert.InRange(on.VacuumFraction, fraction - 1e-12, fraction + 1e-12);
                Assert.InRange(on.IncidentWeight, 0.8 * on.IncidentDirectionCount, on.IncidentDirectionCount - 1.0);
                Assert.Equal(off.IncidentDirectionCount, off.IncidentWeight);
                Assert.Equal((double)off.VacuumDirectionCount / off.IncidentDirectionCount, off.VacuumFraction, 15);
            }
    }

    /// <summary>検出器にかかる入射方向の数が 0 になるのは、真空で検出器に入る割合が 0 のときだけ (MCP の「検出器の環に方向が無い」という注意は、この数で出す)。
    /// 方向の間隔より細い環では、環の中にある方向が 1 つもなくても、そのセルが環にかかるので、割合も数も 0 にならない。正方の格子では、記録の文の方向の数が結果の数と同じ</summary>
    [NativeStemFact]
    public void VacuumCount_IsZeroOnlyWhenTheShareIsZero()
    {
        const double conv = 0.010;
        foreach (var method in new[] { StemMethod.Conventional, StemMethod.Coset })
            foreach (var (inner, outer) in new[] { (0.0003, 0.0005), (0.0, 0.0002), (conv, 0.030), (0.080, 0.250) })
            {
                var r = Run(method, true, conv, (inner, outer), 1, beams: 20, div: 12);
                double share = (Math.Pow(Math.Min(Math.Sin(outer), Math.Sin(conv)), 2) - Math.Pow(Math.Min(Math.Sin(inner), Math.Sin(conv)), 2)) / Math.Pow(Math.Sin(conv), 2);
                output.WriteLine($"{method} {inner * 1e3:g3}-{outer * 1e3:g3} mrad: share {r.VacuumFraction:g6}, {r.VacuumDirectionCount} of {r.IncidentDirectionCount} directions");
                Assert.Equal(share, r.VacuumFraction, 1e-10);
                Assert.Equal(share > 0, r.VacuumDirectionCount > 0);
                Assert.True(r.LatticeAligned);
            }
        var square = Run(StemMethod.Conventional, true, conv, (0, conv), 1, beams: 20, div: 12, lattice: false);
        output.WriteLine(square.DirectionGrid);
        Assert.False(square.LatticeAligned);
        Assert.StartsWith($"{square.IncidentDirectionCount} directions on a square grid", square.DirectionGrid);
    }

    /// <summary>弾性散乱角の上限を収束半角ちょうどにしても計算できる (画面・マクロ・MCP が許す下限)。レンズの重みでは収束の円の少し外の方向も入射に入るので、基底はその方向まで広げ、使った値を結果に残す</summary>
    [NativeStemFact]
    public void ElasticLimitAtTheConvergenceAngle_ReachesTheOutermostDirection()
    {
        const double conv = 0.010; double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(KV), radius = Math.Sin(conv) / lambda;
        var c = Si();
        double outermost = StemDirectionGrid.Create(c, c.RotationMatrix, KV, conv, 0.0021, maxGrowth: 1, lensWeights: true)!.IncidentRadius;
        Assert.True(outermost > radius * 1.01); // 円の外の方向がある刻み
        foreach (var method in new[] { StemMethod.Auto, StemMethod.Coset })
        {
            var options = new StemCalculationOptions { StructureMatrix = true, Method = method, HolzLayers = 0, PMax = radius, AngularStep = 0.0021 };
            var forecast = new BetheMethod(c).ForecastStemMethod(options, KV, c.RotationMatrix, conv, 1, 64);
            Assert.Equal(StemMethod.Coset, forecast.Method);
            var r = Run(method, true, conv, (0, conv), 1, options: options);
            output.WriteLine($"{method}: requested {radius:g6} nm^-1, used {r.Coset!.PMax:g6} nm^-1");
            Assert.Equal(outermost, r.Coset!.PMax, 1e-12);
            Assert.Equal(forecast.ElasticMaxAngle, r.Coset.ElasticMaxAngle, 1e-12);
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => new BetheMethod(c).ForecastStemMethod(new() { StructureMatrix = true, HolzLayers = 0, PMax = radius * 0.99, AngularStep = 0.0021 }, KV, c.RotationMatrix, conv, 1, 64));
    }

    /// <summary>計算の前の予測が、入射方向別の方法でも、使う格子の種類・方向の数・刻みを計算と同じに答える (画面の表示と、EDX の分割数の警告を出すかに使う)</summary>
    [NativeStemFact]
    public void Forecast_TellsTheGridOfThePerDirectionMethod()
    {
        const double conv = 0.010;
        foreach (var step in new[] { 0.0021, 0.0009 })
        {
            var options = new StemCalculationOptions { StructureMatrix = true, HolzLayers = 0, AngularStep = step };
            int div = (int)Math.Ceiling(2 * 1.05 * conv / step); // 画面と同じ
            foreach (var method in new[] { StemMethod.Conventional, StemMethod.Coset })
            {
                var c = Si();
                var f = new BetheMethod(c).ForecastStemMethod(options with { Method = method }, KV, c.RotationMatrix, conv, 1, 64);
                var r = Run(method, true, conv, (0, conv), 1, beams: 20, div: div, options: options);
                output.WriteLine($"{method}, {step * 1e3} mrad: forecast {f.IncidentCount} directions, {f.AngularStep * 1e3:g6} mrad; {r.DirectionGrid}");
                Assert.Equal((method, true, r.IncidentDirectionCount), (f.Method, f.LatticeAligned, f.IncidentCount));
                Assert.Equal(r.AngularStep, f.AngularStep, 1e-15);
                Assert.True(r.LatticeAligned && r.AngularStep <= step);
            }
        }
        var tilted = Si(); tilted.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.01);
        var forecast = new BetheMethod(tilted).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.0021 }, KV, tilted.RotationMatrix, conv, 1, 64);
        Assert.Equal((StemMethod.Conventional, StemCosetObstacle.NotZoneAxis, false, 0), (forecast.Method, forecast.Obstacle, forecast.LatticeAligned, forecast.IncidentCount));
        Assert.False(Run(StemMethod.Conventional, true, conv, (0, conv), 1, beams: 20, div: 12, options: new() { StructureMatrix = true, AngularStep = 0.0021 }, tilt: 0.01).LatticeAligned);
    }

    /// <summary>薄い結晶では、2 つの方法の明視野・環状明視野の弾性の像が合う。3 つの縁 (入射の 2 つの円と検出器) を扱うところは方法ごとに別の書き方なので、互いの確認になる</summary>
    [NativeStemFact]
    public void BothMethods_GiveTheSameBrightField()
    {
        const double conv = 0.010;
        foreach (var detector in new[] { (0.0, conv), (0.0, conv / 2), (conv / 2, conv) })
        {
            var (a, b) = (Run(StemMethod.Conventional, true, conv, detector, 2, beams: 300), Run(StemMethod.Coset, true, conv, detector, 2));
            var (x, y) = (a.ImageEla.Planes[0][0], b.ImageEla.Planes[0][0]);
            double worst = x.Zip(y, (u, v) => Math.Abs(u - v)).Max() / y.Average(), contrast = (y.Max() - y.Min()) / y.Average();
            output.WriteLine($"{detector.Item1 * 1e3:g3}-{detector.Item2 * 1e3:g3} mrad: mean {x.Average():f6} / {y.Average():f6}, max difference {worst:e2} of the mean, contrast {contrast:e2}");
            Assert.True(contrast > 1e-3, "no contrast");
            Assert.True(worst < 0.02 * contrast, $"{worst:e2} vs contrast {contrast:e2}");
        }
    }

    /// <summary>行列共有の方法で、角度の刻みへの収束。重みを使うと、粗い刻みの明視野・環状明視野の平均と HAADF・EDX のコントラストが、縁を方向の数で数えるより参照 (刻み α/45) に近い</summary>
    [NativeStemFact]
    public void Coset_ConvergesInTheAngularStep()
    {
        string[] names = ["BF 0-a/2", "BF 0-a", "ABF a/2-a", "HAADF", "EDX"];
        IonizationData[] ions = [IonizationDataProvider.Resolve(new(14, IonizationShell.K), KV)];
        foreach (var (conv, divisions) in new[] { (0.010, 11.0), (0.020, 8.0) })
        {
            (double, double)[] detectors = [(0, conv / 2), (0, conv), (conv / 2, conv), (0.080, 0.250)];
            double[][] Images(double step, bool lens)
            {
                var c = Si();
                var g = StemDirectionGrid.Create(c, c.RotationMatrix, KV, conv, step, maxGrowth: 1, lensWeights: lens)!;
                var r = new BetheMethod(c).StemCosetElasticResearch(g, 30, KV, 0, 0, new System.Drawing.Size(8, 8), 0.05, 0, c.RotationMatrix, [10.0], [0.0], conv, 0, 0, thread: 4, holzLayers: 0,
                    detectors: detectors, potentialLayers: 0, tds: true, ions: ions);
                return [r.ImageElaByDetector[0][0][0], r.ImageElaByDetector[1][0][0], r.ImageElaByDetector[2][0][0], r.ImageTdsByDetector![3][0][0], r.ImageIonByChannel![0][0][0]];
            }
            var reference = Images(conv / 45, true);
            (double Mean, double Contrast)[] Errors(double[][] images) => [.. images.Zip(reference, (x, y) =>
            {
                double m = x.Average(), m0 = y.Average();
                return (Math.Abs(m / m0 - 1), Math.Sqrt(x.Zip(y, (u, v) => (u - m - v + m0) * (u - m - v + m0)).Average() / y.Average(v => (v - m0) * (v - m0))));
            })];
            var (weighted, hard) = (Errors(Images(conv / divisions, true)), Errors(Images(conv / divisions, false)));
            for (int i = 0; i < names.Length; i++)
            {
                output.WriteLine($"alpha {conv * 1e3} mrad, step {conv / divisions * 1e3:g3} mrad, {names[i],-9}: mean error weighted {weighted[i].Mean:e1} / hard {hard[i].Mean:e1}, contrast error weighted {weighted[i].Contrast:e1} / hard {hard[i].Contrast:e1}");
                Assert.True(weighted[i].Mean < 1e-3, $"{names[i]}: mean {weighted[i].Mean:e2}");
                if (i >= 3) Assert.True(weighted[i].Contrast < 0.2 * hard[i].Contrast, $"{names[i]}: contrast {weighted[i].Contrast:e2} vs {hard[i].Contrast:e2}");
            }
            Assert.True(hard[2].Mean > 3e-3 && weighted[2].Mean < 0.2 * hard[2].Mean, $"ABF mean: weighted {weighted[2].Mean:e2}, hard {hard[2].Mean:e2}");
        }
    }
}
