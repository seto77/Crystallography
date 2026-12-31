using System.Drawing;
using System.IO;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261220Cl 新規: 画面を使わない EBSD の計算 (EbsdSimulation)。方位と検出器の向きの約束は、コードの式を使い回さず、
/// 試験の側で書き下した幾何 (試料の傾斜 Rx(s)、検出器の点 P = C + m·u·ex + v·ey、参照する方向 −P) と突き合わせる</summary>
[Collection("Bethe global settings")]
public class EbsdSimulationTests(ITestOutputHelper output) : IDisposable
{
    readonly string dir = Directory.CreateTempSubdirectory("ebsdsim").FullName;
    public void Dispose() => Directory.Delete(dir, true);

    static Crystal Cell(double a, double b, double c, double al, double be, double ga, int spaceGroup) =>
        new((a, b, c, al * Math.PI / 180, be * Math.PI / 180, ga * Math.PI / 180), null,
            Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == spaceGroup), "cell", Color.Gray);
    static Crystal[] Cells => [Cell(0.4, 0.4, 0.4, 90, 90, 90, 221), Cell(0.49, 0.49, 0.54, 90, 90, 120, 154), Cell(0.97, 0.89, 0.52, 90, 106, 90, 15), Cell(0.81, 1.29, 0.72, 94, 116, 88, 2)];

    static double[] Apply(Matrix3D r, double x, double y, double z) =>
        [r.E11 * x + r.E12 * y + r.E13 * z, r.E21 * x + r.E22 * y + r.E23 * z, r.E31 * x + r.E32 * y + r.E33 * z];
    static double[] Unit(double[] v) { var n = Math.Sqrt(v.Sum(x => x * x)); return [.. v.Select(x => x / n)]; }

    [Fact]
    public void FromSurface_PutsTheNormalOnZAndTheDirectionOnY()
    {
        ((int, int, int) Hkl, (int, int, int) Uvw)[] cases = [((0, 0, 1), (1, 0, 0)), ((1, 1, 0), (0, 0, 1)), ((1, 1, 0), (1, -1, 0)), ((1, -2, 3), (3, 0, -1)), ((-1, 0, 2), (2, 1, 1))];
        foreach (var c in Cells)
            foreach (var (hkl, uvw) in cases)
            {
                var r = CrystalOrientation.FromSurface(c, hkl, uvw);
                // 面の法線は、面の中の 2 つの格子の方向の外積から (逆格子を使わない)。(hkl) の切片 a/h, b/k, c/l の向き
                var (h, k, l) = hkl;
                double[] V(double u, double v, double w) => [.. new[] { 0, 1, 2 }.Select(i => u * At(c.A_Axis, i) + v * At(c.B_Axis, i) + w * At(c.C_Axis, i))];
                static double At(Vector3DBase v, int i) => i == 0 ? v.X : i == 1 ? v.Y : v.Z;
                double[] p = k != 0 || h != 0 ? V(k, -h, 0) : V(1, 0, 0), q = l != 0 ? (h != 0 ? V(l, 0, -h) : k != 0 ? V(0, l, -k) : V(0, 1, 0)) : V(0, 0, 1);
                double[] n = [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]];
                // 向き: 原点から面 (hkl) の切片の側 (h·u + k·v + l·w > 0 の格子点) へ向かう方
                var o = V(h, k, l);
                if (n.Zip(o, (x, y) => x * y).Sum() < 0) n = [.. n.Select(x => -x)];
                var z = Unit(Apply(r, n[0], n[1], n[2]));
                Assert.True(Math.Abs(z[0]) < 1e-12 && Math.Abs(z[1]) < 1e-12 && Math.Abs(z[2] - 1) < 1e-12, $"{hkl}: {string.Join(", ", z)}");
                var d = V(uvw.Item1, uvw.Item2, uvw.Item3);
                var y = Unit(Apply(r, d[0], d[1], d[2]));
                Assert.True(Math.Abs(y[0]) < 1e-12 && Math.Abs(y[1] - 1) < 1e-12 && Math.Abs(y[2]) < 1e-12, $"{uvw}: {string.Join(", ", y)}");
                Assert.Equal(1, r.E11 * (r.E22 * r.E33 - r.E23 * r.E32) - r.E12 * (r.E21 * r.E33 - r.E23 * r.E31) + r.E13 * (r.E21 * r.E32 - r.E22 * r.E31), 12);
                // 符号: 面を裏返すと結晶も裏返る (Y は同じ、X・Z が反対)
                var f = CrystalOrientation.FromSurface(c, (-h, -k, -l), uvw);
                Assert.True(Math.Abs(f.E11 + r.E11) + Math.Abs(f.E12 + r.E12) + Math.Abs(f.E21 - r.E21) + Math.Abs(f.E22 - r.E22) + Math.Abs(f.E33 + r.E33) < 1e-12);
            }
        Assert.Throws<ArgumentException>(() => CrystalOrientation.FromSurface(Cells[0], (0, 0, 1), (1, 0, 1)));
        Assert.Throws<ArgumentException>(() => CrystalOrientation.FromSurface(Cells[0], (0, 0, 0), (1, 0, 0)));
        Assert.Throws<ArgumentException>(() => CrystalOrientation.FromSurface(Cells[0], (0, 0, 1), (0, 0, 0)));
    }

    // 面の中の最も短い方向: 指数を総当たりした答えと同じ (長さが同じときの選び方も)
    [Fact]
    public void ShortestInPlane_AgreesWithExhaustiveSearch()
    {
        (int H, int K, int L)[] planes = [(0, 0, 1), (0, 0, -2), (1, 0, 0), (0, 1, 0), (1, 1, 0), (1, -1, 0), (1, 1, 1), (1, -2, 3), (-1, 0, 2), (0, 3, 5), (2, 4, 6), (7, 9, 37), (-9, 6, 4), (5, 0, -7)];
        foreach (var c in Cells)
            foreach (var p in planes)
            {
                double length((int U, int V, int W) d) => (d.U * c.A_Axis + d.V * c.B_Axis + d.W * c.C_Axis).Length;
                var range = Enumerable.Range(-12, 25);
                var want = (from u in range from v in range from w in range where p.H * u + p.K * v + p.L * w == 0 && (u, v, w) != (0, 0, 0) select (U: u, V: v, W: w))
                    .ToList();
                var shortest = want.Min(length);
                Assert.Equal(want.Where(d => length(d) < shortest + 1E-9).OrderBy(d => Math.Abs(d.U) + Math.Abs(d.V) + Math.Abs(d.W)).ThenByDescending(d => d).First(), CrystalOrientation.ShortestInPlane(c, p));
            }
        Assert.Equal((4, 1, -1), CrystalOrientation.ShortestInPlane(Cells[0], (7, 9, 37)));
        Assert.Equal((1, 0, 0), CrystalOrientation.ShortestInPlane(Cells[0], (0, 0, 1)));
        Assert.Throws<ArgumentException>(() => CrystalOrientation.ShortestInPlane(Cells[0], (0, 0, 0)));
        // 面の符号を逆にしても同じ方向。わずかに違う軸の長さを取り違えない
        foreach (var c in Cells)
            foreach (var (h, k, l) in planes)
                Assert.Equal(CrystalOrientation.ShortestInPlane(c, (h, k, l)), CrystalOrientation.ShortestInPlane(c, (-h, -k, -l)));
        Assert.Equal((0, 1, 0), CrystalOrientation.ShortestInPlane(Cell(0.400000004, 0.4, 0.5, 90, 90, 90, 47), (0, 0, 1)));
    }

    /// <summary>画素 (col, row) が参照するはずの、結晶の座標での方向 (単位ベクトル)。検出器の面の点から書き下したもの</summary>
    static double[] Expected(Matrix3D r, double col, double row, double tiltDet, double x, double y, double z, double pixel, int w, int h, double mirror, double s)
    {
        double u = (col + 0.5 - w / 2.0) * pixel * mirror, v = (row + 0.5 - h / 2.0) * pixel;
        double[] view = [-(x + u), y + v * Math.Cos(tiltDet), z + v * Math.Sin(tiltDet)]; // −P。P = (X, −Y, −Z) + u (1, 0, 0) + v (0, −cos δ, −sin δ)
        double[] sample = [view[0], Math.Cos(s) * view[1] + Math.Sin(s) * view[2], -Math.Sin(s) * view[1] + Math.Cos(s) * view[2]]; // 実験室 → 試料 = Rx(−s)
        return Unit([r.E11 * sample[0] + r.E21 * sample[1] + r.E31 * sample[2], r.E12 * sample[0] + r.E22 * sample[1] + r.E32 * sample[2], r.E13 * sample[0] + r.E23 * sample[1] + r.E33 * sample[2]]);
    }

    static double F(double x, double y, double z) => 1 + 0.35 * x + 0.2 * y - 0.15 * z + 0.25 * x * y - 0.2 * y * z + 0.1 * z * z * z;

    static EbsdSimulationConditions Small(double mirror = -1, double sampleTiltDeg = -70) => new()
    {
        Detector = new EbsdDetectorGeometry(80 * Math.PI / 180, 4, -35, 22, 1, 44, 36, mirror, sampleTiltDeg * Math.PI / 180),
        Beams = 8, GridSize = 24, IncidentElectrons = 60000
    };

    [Fact]
    public void Pattern_ReadsTheMasterPatternInTheExpectedDirection()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        // 値が方向だけの滑らかな関数 (どの対称も持たない) のマスターパターンに差し替え、値が一定のものとの比を見る (重みは割り切れる)
        EbsdSimulation Artificial(EbsdSimulation s, Func<double, double, double, double> f)
        {
            const int gs = 96;
            float[][] planes(MasterPattern.Hemisphere hemi)
            {
                var v = MasterPattern.CreateDirectionsSquare(gs, hemi).Select(q => { var n = q.Length; return f(q.X / n, q.Y / n, q.Z / n); }).ToArray();
                return [.. from e in s.MasterPattern.Energies from d in s.MasterPattern.Depths select Array.ConvertAll(v, x => (float)(x * d))];
            }
            var path = Path.Combine(dir, Guid.NewGuid() + ".rpmp");
            MasterPatternFile.Save(new MasterPattern(gs, s.MasterPattern.Energies, s.MasterPattern.Depths, planes(MasterPattern.Hemisphere.PositiveZ), planes(MasterPattern.Hemisphere.NegativeZ)), path, s.Info.Clone(), s.Electrons);
            return EbsdSimulation.Load(path, s.Conditions with { CoherenceLossDecayKeV = double.NaN });
        }
        foreach (var mirror in new[] { -1.0, 1.0 })
        {
            var sim = EbsdSimulation.Run(c, Small(mirror));
            EbsdSimulation one = Artificial(sim, (_, _, _) => 1), f = Artificial(sim, F);
            foreach (var cell in Cells)
            {
                var r = CrystalOrientation.FromSurface(cell, (1, -2, 3), (3, 0, -1));
                double[] a = f.Pattern(r), b = one.Pattern(r);
                var ratio = new double[a.Length]; var want = new double[a.Length];
                for (int i = 0; i < a.Length; i++)
                {
                    ratio[i] = a[i] / b[i];
                    var q = Expected(r, i % 44, i / 44, 80 * Math.PI / 180, 4, -35, 22, 1, 44, 36, mirror, -70 * Math.PI / 180);
                    want[i] = F(q[0], q[1], q[2]);
                }
                double k = ratio.Average() / want.Average(), worst = ratio.Zip(want, (x, y) => Math.Abs(x / k / y - 1)).Max(), median = ratio.Zip(want, (x, y) => Math.Abs(x / k / y - 1)).Order().ElementAt(ratio.Length / 2);
                output.WriteLine($"mirror {mirror}: k = {k:g6}, worst {worst:e2}, median {median:e2}, range {want.Min():g4}-{want.Max():g4}");
                // 双一次補間の誤差: 正方の写像は対角線で折れるので、そこの画素だけは格子の刻みに比例する (48 → 384 で 8e-3 → 8e-4)。ほかは刻みの 2 乗
                Assert.True(worst < 6e-3 && median < 3e-4, $"worst {worst:g3}, median {median:g3}");
                Assert.Equal(1, k, 2);
                Assert.True(want.Max() - want.Min() > 0.2); // 対照: 向きを取り違えれば大きくずれるだけの変化がある
            }

            // 背景の平坦化: 変調の無いパターンでは 0 (縁も)。変調のあるパターンでは (P − B) − ぼかし(P − B)。B は変調の無いパターンの定数倍なので、その定数 1 つを合わせて全画素を比べる。
            // 外側まで広げた検出器 (画素の位置は同じ) の値を使って書き下す
            {
                const double fwhm = 10; const int pad = 15; // ぼかしの届く範囲 = 3 × 半値半幅
                var r = CrystalOrientation.FromSurface(Cells[^1], (1, -2, 3), (3, 0, -1));
                double[] zero = one.Pattern(r, fwhm), flat = f.Pattern(r, fwhm), b = one.Pattern(r);
                Assert.Equal(44 * 36, flat.Length);
                Assert.True(zero.Max(Math.Abs) < 1e-5 * b.Max(), $"{zero.Max(Math.Abs):g3} / {b.Max():g3}");
                int bw = 44 + 2 * pad, bh = 36 + 2 * pad;
                var big = new EbsdDetectorGeometry(80 * Math.PI / 180, 4, -35, 22, 1, bw, bh, mirror, -70 * Math.PI / 180);
                double[] wide(EbsdSimulation s)
                {
                    var path = Path.Combine(dir, Guid.NewGuid() + ".rpmp");
                    s.Save(path);
                    var v = EbsdSimulation.Load(path, s.Conditions with { Detector = big }).Pattern(r);
                    var blurred = ImageProcess.SubtractGaussianBackground(v, bw, fwhm);
                    return [.. from row in Enumerable.Range(pad, 36) from col in Enumerable.Range(pad, 44) select blurred[row * bw + col]];
                }
                double[] wp = wide(f), wb = wide(one);
                var c0 = wp.Zip(flat, (x, y) => x - y).Zip(wb, (d, y) => d * y).Sum() / wb.Sum(y => y * y);
                var left = wp.Zip(wb, (x, y) => x - c0 * y).Zip(flat, (x, y) => Math.Abs(x - y)).Max();
                output.WriteLine($"flatten: background factor {c0:g5}, residual {left / flat.Max(Math.Abs):e2}");
                Assert.True(left < 1e-4 * flat.Max(Math.Abs));
                Assert.InRange(c0, 0.8, 1.2); // F の平均は 1 のあたり
            }
        }
    }

    [Fact]
    public void ZoneAxes_AreWhereTheOutgoingDirectionHitsTheDetector()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        foreach (var mirror in new[] { -1.0, 1.0 })
        {
            var det = new EbsdDetectorGeometry(Math.PI / 2, 2, -35, 30, 0.1, 400, 300, mirror, -70 * Math.PI / 180);
            var r = CrystalOrientation.FromSurface(c, (0, 0, 1), (1, 1, 0));
            var axes = EbsdSimulation.ZoneAxes(c, r, det);
            Assert.InRange(axes.Count, 3, 12);
            foreach (var ((u, v, w), col, row) in axes)
            {
                Assert.InRange(col, -0.5, 399.5); Assert.InRange(row, -0.5, 299.5);
                // その画素の参照の方向 (−P) と反対が [uvw]
                var q = Expected(r, col, row, Math.PI / 2, 2, -35, 30, 0.1, 400, 300, mirror, -70 * Math.PI / 180);
                var n = Math.Sqrt(u * u + v * v + w * w); // 立方晶なので [uvw] の向きはそのまま直交座標
                Assert.True(Math.Abs(q[0] + u / n) + Math.Abs(q[1] + v / n) + Math.Abs(q[2] + w / n) < 1e-9, $"[{u} {v} {w}]");
            }
        }
    }

    // 試料を傾けず、検出器を表面の高さに置くと、下の半分には電子が届かない。そこの晶帯軸は返さない
    [Fact]
    public void ZoneAxes_AreNotInTheShadowOfTheSpecimen()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        foreach (var mirror in new[] { -1.0, 1.0 })
        {
            var det = new EbsdDetectorGeometry(Math.PI / 2, 2, -35, 0, 0.2, 400, 300, mirror, 0);
            var axes = EbsdSimulation.ZoneAxes(c, CrystalOrientation.FromSurface(c, (1, -2, 3), (3, 0, -1)), det, maxCount: 100);
            Assert.True(axes.Count >= 3);
            Assert.All(axes, a => Assert.True(a.Row < 149.5, $"{a.Index} at row {a.Row}")); // ビームの点の高さは画面の中央 (行 149.5)。行は下へ数え、表面の上の側が上半分
        }
    }

    [Fact]
    public void Run_SavesAndLoadsTheSamePattern()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        c.Atoms[1].Dsf = new DiffuseScatteringFactor(); // B の無い席: 計算の写しでだけ補う
        var before = MasterPatternFile.CrystalFingerprint(c);
        var stages = new List<string>();
        var sim = EbsdSimulation.Run(c, Small(), threads: 4, progress: (s, p) => { lock (stages) stages.Add($"{s} {p}"); });
        Assert.Equal(before, MasterPatternFile.CrystalFingerprint(c));
        Assert.NotEqual("", sim.MasterPattern.AssumedB);
        Assert.Contains(stages, s => s.StartsWith("Monte Carlo")); Assert.Contains(stages, s => s.StartsWith("master pattern"));
        Assert.InRange(sim.Electrons.Length, 5000, 40000);
        Assert.Equal(20, sim.MasterPattern.Energies[0]);
        var r = CrystalOrientation.FromSurface(c, (0, 0, 1), (1, 1, 0));
        var a = sim.Pattern(r);
        Assert.All(a, x => Assert.True(double.IsFinite(x) && x > 0));
        var path = Path.Combine(dir, "a.rpmp");
        sim.Save(path);
        var back = EbsdSimulation.Load(path, Small());
        Assert.Equal(sim.Electrons.Length, back.Electrons.Length);
        Assert.Equal(sim.Conditions with { Detector = null }, back.Conditions with { Detector = null });
        double[] difference = [.. a.Zip(back.Pattern(r), (x, y) => Math.Abs(x - y) / a.Max()).Order()];
        var worst = difference[^1];
        output.WriteLine($"読み直しとの差 {worst:e2} ({sim.Electrons.Length} 本)"); // 電子は単精度で保存される
        //Assert.True(worst < 1e-4, $"{worst:g3}"); // 261231Cl 変更前
        // 261231Cl 変更: 丸めで方向の区切りの境目をまたぐ電子がまれにあり、1 本で最大 8e-4 ほど変わる。その近くの画素だけなので、中央値は丸めの範囲のまま
        Assert.True(worst < 3e-3 && difference[difference.Length / 2] < 1e-6, $"{worst:g3}, median {difference[difference.Length / 2]:g3}");
        Assert.Equal(a, sim.Pattern(r)); // 同じ計算からは何度描いても同じ
        Assert.Throws<ArgumentException>(() => EbsdSimulation.Load(path, Small(sampleTiltDeg: -60))); // 電子は傾斜ごと
    }

    [Fact]
    public void Run_CanBeCancelledInBothStages()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        foreach (var stage in new[] { "Monte Carlo", "master pattern" })
        {
            using var cts = new CancellationTokenSource();
            Assert.ThrowsAny<OperationCanceledException>(() => EbsdSimulation.Run(c, Small() with { GridSize = 64, IncidentElectrons = 300000 }, 4,
                (s, p) => { if (s == stage && p > 0) cts.Cancel(); }, cancellationToken: cts.Token));
        }
    }
}
