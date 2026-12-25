using System.ComponentModel;
using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261220Cl 新規 (codex2 a31 §6): STEM の入力の検査・厚さの系列の順・光源の大きさ・くり返しの単位胞・負の値の知らせ。入射方向別と行列共有の 2 つの方法に共通の約束を見る</summary>
[Collection("Bethe global settings")]
public class StemSeriesTests(ITestOutputHelper output)
{
    private const double KV = 200;

    private static Crystal FromCif(string cif, double biso)
    {
        var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, biso / 100, 0, new double[6], new double[6], c.CellValue);
        c.RotationMatrix = new Matrix3D();
        return c;
    }

    private static Crystal Si(double biso) => FromCif(StemDepthPhaseTests.SiCifText, biso);

    private static StemSimulationResult Run(Crystal crystal, StemCalculationOptions options, double conv, double inner, double outer, double[] thicknesses, double[] defocuses = null, double sourceSize = 0,
        int size = 4, double pixel = 0.07, int div = 9, int beams = 40, StemIonizationRequest[] edx = null, double step = double.NaN)
    {
        var bethe = new BetheMethod(crystal);
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (s, e) => { error = e.Error; done.Set(); };
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(beams, KV, 0, 3, 2.0, new System.Drawing.Size(size, size), pixel, sourceSize, crystal.RotationMatrix, thicknesses, defocuses ?? [0.0], DynamicalRuns.Grid(div, Math.Sin(conv * 1.05)), conv, inner, outer,
                thread: 8, ionizations: edx, options: options);
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM が終わらない");
        Assert.True(error is null, error?.ToString());
        return bethe.ResultStem;
    }

    private static double MaxDiff(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max();

    /// <summary>角度などの誤りは、入射方向の配列を作る前に、分かる文で断る</summary>
    [Fact]
    public void Inputs_AreRejectedWithAClearMessage()
    {
        foreach (var (conv, inner, outer, step, word) in new[]
        {
            (0.025, 0.0, 0.1, 0.000001, "coarser"), (0.0001, 0, 0.1, 0.0004, "smaller than the convergence angle"), (0.025, 0.08, 0.06, double.NaN, "inner angle"), (0.025, 0.02, 0.02, double.NaN, "inner angle"),
            (0.025, double.NaN, 0.06, double.NaN, "inner angle"), (0.0, 0, 0.06, double.NaN, "convergence angle"), (2.0, 0, 0.06, double.NaN, "convergence angle"),
        })
            Assert.Contains(word, Assert.Throws<ArgumentException>(() => BetheMethod.CheckStemInput(conv, inner, outer, step)).Message);
        BetheMethod.CheckStemInput(0.025, 0, 0.1, 0.0004);
        var si = Si(0.5);
        Assert.Throws<ArgumentException>(() => Run(si, null, 0.01, 0.08, 0.06, [10]));
        Assert.Throws<ArgumentException>(() => Run(si, null, 0.01, 0.02, 0.06, [10], pixel: double.NaN));
        Assert.Throws<ArgumentException>(() => Run(si, null, 0.01, 0.02, 0.06, [10], sourceSize: -1));
    }

    /// <summary>収束角が小さく、収束の円の中に組の一部しか現れないときも、出口の波の数を実際の数で見積もる (以前は約 13 倍の過大な見積もりで、自動が第 1 ラウエ帯を外した)</summary>
    [NativeStemFact]
    public void Forecast_CountsTheResiduesThatAreReached()
    {
        var crystal = Si(0.1); var rotation = new Matrix3D();
        var grid = StemDirectionGrid.Create(crystal, rotation, KV, 0.001, 0.0004, maxGrowth: 4);
        Assert.Equal((24, 24, true, 21), (grid.M1, grid.M2, grid.HolzAligned, grid.CosetCount));
        Assert.Equal((1, 2), (grid.ExitResidues([0], 0), grid.ExitResidues([0], 1)));
        var f = new BetheMethod(crystal).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.0004 }, KV, rotation, 0.001, 1, 16);
        output.WriteLine($"{f.Method}, HOLZ layers {f.HolzLayers}, {f.Matrices} matrices, dimension {f.Dimension}, obstacle {f.HolzObstacle} {f.Reason}");
        Assert.Equal((StemMethod.Coset, 1, StemCosetObstacle.None), (f.Method, f.HolzLayers, f.HolzObstacle));
    }

    private static string RepeatedCell(int n, double occupancy = 1) =>
        $"data_x\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c {5 * n}\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\n" +
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n" +
        string.Concat(Enumerable.Range(0, n).Select(i => FormattableString.Invariant($"A{i} Si 0 0 {(double)i / n:r} {(i == 0 ? occupancy : 1)}\nB{i} Si 0.5 0.5 {(i + 0.5) / n:r} 1\n")));

    /// <summary>同じ結晶を、ビームの方向に 2 倍・3 倍した単位胞で書いても、自動は必要なラウエ帯 (2 番目・3 番目) まで入れ、像は同じ (以前は最初の帯だけを見て、散乱を丸ごと落とした)。
    /// 検出器は帯の環 (100 mrad) を含む。1 つの席の占有率を少し変えて、くり返しが厳密でなくなっても、弱い帯は飛ばす</summary>
    [NativeStemFact]
    public void RepeatedCellAlongTheBeam_GivesTheSameImage()
    {
        var auto = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.0004 };
        foreach (var (biso, n) in new[] { (0, 2), (0.1, 3) })
        {
            StemSimulationResult Image(string cif) => Run(FromCif(cif, biso), auto, 0.001, 0.09, 0.11, [5.0, 20.0]);
            var one = Image(RepeatedCell(1));
            Assert.Equal((1, 1), (one.Coset.FirstLaueZone, one.Coset.HolzLayers));
            var r = Image(RepeatedCell(n)); var weak = Image(RepeatedCell(n, 0.98));
            output.WriteLine($"B {biso}, x{n}: {r.Coset.DetailText}");
            Assert.Equal((n, n), (r.Coset.FirstLaueZone, r.Coset.HolzLayers)); Assert.Equal((n, n), (weak.Coset.FirstLaueZone, weak.Coset.HolzLayers));
            for (int t = 0; t < 2; t++)
            {
                double[] a = one.ImageEla.Planes[t][0], b = r.ImageEla.Planes[t][0], c = one.ImageTDS.Planes[t][0], d = r.ImageTDS.Planes[t][0], e = weak.ImageEla.Planes[t][0];
                output.WriteLine($"  t {one.Thicknesses[t]}: elastic {a.Average():e4} / {b.Average():e4} (max difference {MaxDiff(a, b):e1}), TDS {c.Average():e4} / {d.Average():e4} ({MaxDiff(c, d):e1}); 2 % vacancies {e.Average():e4}");
                Assert.True(a.Average() > 1e-4);
                Assert.True(MaxDiff(a, b) < 1e-9 * a.Max() + 1e-14 && MaxDiff(c, d) < 1e-6 * Math.Max(c.Max(), 1e-12));
                Assert.InRange(e.Average() / a.Average(), 0.9, 1.1);
            }
        }
    }

    /// <summary>散乱のある最初の帯が 2 番目のとき、1 層だけの指定では輪は全く入らない (以前は「一部は入っている」と知らせた)。4 回くり返した単位胞の自動は 4 層</summary>
    [NativeStemFact]
    public void RepeatedCell_MissingRingIsNotReportedAsPartlyIncluded()
    {
        var two = FromCif(RepeatedCell(2), 0);
        var r = Run(two, new() { StructureMatrix = true, Method = StemMethod.Coset, AngularStep = 0.0004, HolzLayers = 1, PMax = 45 }, 0.001, 0, 0.005, [5.0]).Coset;
        Assert.Equal((1, 2), (r.HolzLayers, r.FirstLaueZone));
        Assert.True(r.FolzAngle < r.ElasticMaxAngle && !double.IsNaN(r.MissingFolzAngle));
        Assert.False(r.FolzPartlyIncluded); Assert.Contains(r.Notes, n => n.Contains("is not included"));
        var four = new BetheMethod(FromCif(RepeatedCell(4), 0)).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.0004 }, KV, new Matrix3D(), 0.001, 1, 16);
        Assert.Equal((StemMethod.Coset, 4), (four.Method, four.HolzLayers));
    }

    /// <summary>半周期の層が少しだけ横にずれた構造: 1 番目の帯は弱く、2 番目の帯は強い。2 番目の輪が見えるときは 2 層、熱振動で見えないときは、弱い 1 番目の帯が見えるかで決める (以前は 1 番目を調べ直さず、投影ポテンシャルにした)</summary>
    [NativeStemFact]
    public void WeakLowerZone_IsUsedWhenTheStrongRingIsDamped()
    {
        static string Cif(double shift) => "data_x\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 10\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\n" +
            "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nA Si 0 0 0\n" + FormattableString.Invariant($"B Si {shift:r} 0 0.5\n");
        int Layers(double shift, double biso) => new BetheMethod(FromCif(Cif(shift), biso)).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.0004 }, KV, new Matrix3D(), 0.001, 1, 16).HolzLayers;
        foreach (var shift in new[] { 0, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.05 }) output.WriteLine($"shift {shift}: B 0.1 {Layers(shift, 0.1)} layers, B 0.25 {Layers(shift, 0.25)} layers");
        Assert.Equal((2, 0), (Layers(0, 0.1), Layers(0, 0.25)));
        Assert.Equal((2, 1), (Layers(0.03, 0.1), Layers(0.03, 0.25)));
        Assert.Equal((2, 1), (Layers(0.05, 0.1), Layers(0.05, 0.25))); // 1 番目の帯だけでも 1/25 を超えるが、2 番目のほうがずっと強い
    }

    /// <summary>検出器の縁が入射方向の格子点にちょうど乗るときも、厚さ 0 の弾性は真空の割合に等しい</summary>
    [NativeStemFact]
    public void DetectorEdgeOnAGridPoint_MatchesTheVacuum()
    {
        var si = Si(0); double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(KV);
        var options = new StemCalculationOptions { StructureMatrix = true, Method = StemMethod.Coset, AngularStep = 0.002, HolzLayers = 0 };
        var grid = StemDirectionGrid.Create(si, new Matrix3D(), KV, 0.01, 0.002, maxGrowth: 1);
        double e1x = grid.B1.X / grid.M1, e1y = grid.B1.Y / grid.M1, e2x = grid.B2.X / grid.M2, e2y = grid.B2.Y / grid.M2;
        var radii = grid.Points.Select(p => new PointD(p.I * e1x + p.J * e2x, p.I * e1y + p.J * e2y).Length).Where(x => x > 0).Select(x => Math.Round(x, 9)).Distinct().Order().Take(6).ToArray();
        foreach (var edge in radii.Select(x => Math.Asin(x * lambda)))
            foreach (var (inner, outer) in new[] { (0.0, edge), (edge, 0.03) })
            {
                var r = Run(si, options, 0.01, inner, outer, [0.0]);
                Assert.True(MaxDiff(r.ImageEla.Planes[0][0], [.. Enumerable.Repeat(r.VacuumFraction, 16)]) < 1e-9, $"{inner:g6}-{outer:g6}: {r.ImageEla.Planes[0][0][0]:g10} / {r.VacuumFraction:g10}");
            }
    }

    /// <summary>入射方向の配列と深さの刻みの誤りは、計算を始める前に断る</summary>
    [Fact]
    public void DirectionArrayAndSlice_AreChecked()
    {
        var bethe = new BetheMethod(Si(0.5));
        void Start(Vector3DBase[] directions, double slice = 2) => bethe.RunSTEM(20, KV, 0, 0, slice, new System.Drawing.Size(2, 2), 0.1, 0, new Matrix3D(), [5.0], [0.0], directions, 0.01, 0.02, 0.06, thread: 1);
        var good = DynamicalRuns.Grid(9, Math.Sin(0.0105));
        Assert.Throws<ArgumentNullException>(() => Start(null));
        Assert.Throws<ArgumentException>(() => Start([])); Assert.Throws<ArgumentException>(() => Start(good[..80]));
        var broken = good.ToArray(); broken[40] = new Vector3DBase(double.NaN, 0, -1);
        Assert.Throws<ArgumentException>(() => Start(broken));
        foreach (var slice in new[] { 0, -1, double.NaN, double.PositiveInfinity }) Assert.Throws<ArgumentException>(() => Start(good, slice));
    }

    /// <summary>厚さの指定の順・重複は、どの厚さの像も変えない。厚さ 0 の弾性は真空の割合、TDS と EDX は 0 (以前は、入射方向別の方法で薄くなる順に指定すると TDS と EDX が誤っていた)</summary>
    [NativeStemFact]
    public void ThicknessSeries_DoesNotDependOnTheOrder()
    {
        double[] sorted = [0, 10, 20], mixed = [20, 0, 10, 20];
        foreach (var options in new StemCalculationOptions[] { null, new() { StructureMatrix = true, Method = StemMethod.Coset, AngularStep = 0.003 } })
        {
            StemIonizationRequest[] edx = options == null ? [new(new IonizationChannelSpec(14, IonizationShell.K))] : null;
            var crystal = Si(0.5);
            StemSimulationResult a = Run(crystal, options, 0.018, 0.004, 0.06, sorted, [0.0, -20.0], div: 21, beams: 20, edx: edx), b = Run(crystal, options, 0.018, 0.004, 0.06, mixed, [0.0, -20.0], div: 21, beams: 20, edx: edx);
            Assert.Equal(options == null ? StemMethod.Conventional : StemMethod.Coset, b.Method);
            Assert.Equal(mixed, b.Thicknesses);
            for (int t = 0; t < mixed.Length; t++)
                for (int d = 0; d < 2; d++)
                    foreach (var (x, y, name) in new[] { (a.ImageEla, b.ImageEla, "elastic"), (a.ImageTDS, b.ImageTDS, "TDS"), (a.ImageBoth, b.ImageBoth, "sum") }.Concat(edx == null ? [] : [(a.EdxSignals[0].Image, b.EdxSignals[0].Image, "EDX")]))
                    {
                        double[] p = x.Planes[Array.IndexOf(sorted, mixed[t])][d], q = y.Planes[t][d];
                        Assert.True(MaxDiff(p, q) <= 1e-7 * p.Max() + 1e-15, $"{b.Method} {name}, t {mixed[t]}: {MaxDiff(p, q):e2} of {p.Max():e2}");
                        if (mixed[t] == 0) Assert.All(q, v => Assert.Equal(name is "elastic" or "sum" ? b.VacuumFraction : 0, v, 12));
                        else Assert.True(q.Average() > 0);
                    }
            Assert.All(b.ClampStats, c => Assert.Equal((c.Tds ? b.ImageTDS : b.ImageEla).Planes[c.ThicknessIndex][c.DefocusIndex].Average(), c.Mean, 12));
        }
    }

    /// <summary>光源の大きさは、像の Fourier 成分に exp(−2π²σ²q²) を掛ける (画素より小さい光源でも、視野の端でも)。1 周期を 27 × 27 画素に分けた像を離散 Fourier 変換して比べる</summary>
    [NativeStemFact]
    public void SourceSize_MultipliesTheFourierComponents()
    {
        const int n = 27; double a = Si(0.5).A, pixel = a / n;
        foreach (var options in new StemCalculationOptions[] { null, new() { StructureMatrix = true, Method = StemMethod.Coset, AngularStep = 0.003, HolzLayers = 0 } })
            foreach (var fwhm in new[] { 0.5 * pixel, 0.06 })
            {
                double[] Image(double source) => Run(Si(0.5), options, 0.012, 0, 0.006, [10.0], sourceSize: source, size: n, pixel: pixel).ImageEla.Planes[0][0];
                double[] sharp = Image(0), blurred = Image(fwhm);
                Complex Dft(double[] image, int h, int k) { Complex sum = 0; for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) sum += image[y * n + x] * Complex.Exp(-2 * Math.PI * Complex.ImaginaryOne * (h * x + k * y) / n); return sum / (n * n); }
                var zero = Dft(sharp, 0, 0); int compared = 0; double weakest = 1;
                for (int h = -8; h <= 8; h++)
                    for (int k = -8; k <= 8; k++)
                    {
                        var f = Dft(sharp, h, k); double expected = BetheMethod.SourceSizeEnvelope(fwhm, (h * h + k * k) / (a * a));
                        if (f.Magnitude > 1e-4 * zero.Magnitude) { compared++; weakest = Math.Min(weakest, expected); }
                        Assert.True((Dft(blurred, h, k) - f * expected).Magnitude < 1e-9 * zero.Magnitude, $"({h}, {k})");
                    }
                output.WriteLine($"{(options == null ? "per direction" : "shared matrix")}, FWHM {fwhm * 1000:f1} pm (pixel {pixel * 1000:f1} pm): {compared} components, weakest factor {weakest:f3}");
                Assert.True(compared >= 9 && weakest < 0.99);
            }
        Assert.Equal(0.867, BetheMethod.SourceSizeEnvelope(0.01, 400), 3); // σ = 4.25 pm、q = 20 nm⁻¹
    }

    /// <summary>HOLZ の層が 1 つだけのとき、重い静止格子 (Au) では弾性波の全体の強度が入射から目立ってずれ、そのことを知らせる。Si では小さいので知らせない。投影ポテンシャル (0 層) ではずれない</summary>
    [NativeStemFact]
    public void FewHolzLayers_AreReportedForHeavyStaticLattices()
    {
        StemCosetSummary Summary(string cif, int layers) => Run(FromCif(cif, 0), new() { StructureMatrix = true, Method = StemMethod.Coset, AngularStep = 0.003, HolzLayers = layers }, 0.01, 0, 0.005, [10.0, 30.0, 100.0]).Coset;
        StemCosetSummary au = Summary(Au, 1), flat = Summary(Au, 0), si = Summary(StemDepthPhaseTests.SiCifText, 1);
        output.WriteLine($"Au 1 layer {au.FluxError:e2}, Au 0 layers {flat.FluxError:e2}, Si 1 layer {si.FluxError:e2}");
        Assert.True(au.FluxNotable && au.FluxError < 0.05); Assert.Contains(au.Notes, n => n.Contains("Compare with more HOLZ layers"));
        Assert.True(flat.FluxError < 1e-6); Assert.False(si.FluxNotable);
    }
    private const string Au = "data_Au\n_cell_length_a 4.078\n_cell_length_b 4.078\n_cell_length_c 4.078\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'F m -3 m'\n" +
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nAu1 Au 0 0 0\n";

    /// <summary>知らせる大きさの負の値の条件: 最大の画素の 5 % より深いか、0 にしたことで平均が 1 % より増えたもの。丸めの桁の負の値は知らせない</summary>
    [Fact]
    public void NegativeValues_AreReportedWhenTheyMatter()
    {
        static StemClampStats S(double min, double max, double increment, double mean, bool tds = true) => new(0, 0, tds, min, max, 0.1, increment, mean);
        Assert.False(S(-1e-10, 1e-11, 1e-11, 1e-11).Significant);
        Assert.False(S(-1e-5, 1e-3, 1e-7, 5e-4).Significant);
        Assert.True(S(-1e-4, 1e-3, 1e-7, 5e-4).Significant);
        Assert.True(S(-1e-5, 1e-3, 1e-5, 5e-4).Significant);
        var r = new StemSimulationResult { Thicknesses = [10], Defocusses = [-5], ClampStats = [S(-1e-5, 1e-3, 1e-7, 5e-4, false), S(-1e-4, 1e-3, 1e-7, 5e-4), S(-5e-4, 1e-3, 1e-5, 5e-4)] };
        Assert.Null(r.WorstNegative(false));
        Assert.Equal(-5e-4, r.WorstNegative(true).MinBeforeClamp);
        Assert.Contains("Negative TDS intensities", Assert.Single(r.NegativeNotes));
    }

    // 261221Ch 追加: 入力の指定と実際に解いた近似、格子、核、出力軸が同じ計算の記録であること。
    [NativeStemFact]
    public void RunRecord_UsesTheAcceptedMethodAndOriginalSeriesOrder()
    {
        foreach (var method in new[] { StemMethod.Conventional, StemMethod.Auto })
        {
            var options = new StemCalculationOptions { StructureMatrix = true, Method = method, AngularStep = 0.002, HolzLayers = 0 };
            double[] thickness = [12, 6], focus = [0, 5];
            var r = Run(Si(0.5), options, 0.01, 0, 0.02, thickness, focus, div: 13);
            thickness[0] = focus[0] = 99;
            Assert.Equal(new double[] { 12, 6 }, r.Thicknesses);
            Assert.Equal(new double[] { 0, 5 }, r.Defocusses);
            Assert.Equal(method, r.MethodRequested);
            bool shared = method == StemMethod.Auto;
            Assert.Equal(shared ? StemMethod.Coset : StemMethod.Conventional, r.Method);
            Assert.Equal(shared ? "square-root diagonal, common 2k" : "P row scaling", r.Approximation);
            Assert.Contains(r.Approximation, r.Run.DetailText);
            Assert.Contains($"method requested {method}, used {r.Method}", r.Run.DetailText);
            Assert.Equal(shared ? r.Coset.ShortText : r.Basis.ShortText, r.BasisText);
            Assert.Equal(shared ? r.Coset.TdsKernel : r.Basis.TdsKernel, r.TdsKernel);
            // Assert.Equal(shared ? r.Coset.AngularStep : 2 * Math.Sin(0.0105) / 12, r.AngularStep, 12); // 261222Cl 変更前
            // 261222Cl 変更 (段階 3 の ③): 入射方向別も晶帯軸では逆格子にそろえた格子で解くので、刻みはその格子の実際の刻み (要求 = 正方の格子の刻み)
            Assert.Equal(shared ? r.Coset.AngularStep : StemDirectionGrid.Create(Si(0.5), Si(0.5).RotationMatrix, KV, 0.01, Math.Asin(2 * Math.Sin(0.0105) / 12))!.EffectiveStep, r.AngularStep, 12);
        }
    }

    // 261221Ch 追加: 殻を入れ替えても殻ごとの像・規格化は同じ。2 番目が失敗したら前回の成功を置き換えない。
    [NativeStemFact]
    public void EdxShellOrder_AndFailureAfterFirstShell()
    {
        var l = new StemIonizationRequest(new(79, IonizationShell.LTotal));
        var m = new StemIonizationRequest(new(79, IonizationShell.MTotal));
        foreach (var method in new[] { StemMethod.Coset, StemMethod.Conventional })
        {
            var crystal = FromCif(Au, 0);
            var bethe = new BetheMethod(crystal);
            var options = new StemCalculationOptions { StructureMatrix = true, Method = method, AngularStep = 0.00175, HolzLayers = 0 };
            using var done = new ManualResetEventSlim();
            Exception error = null;
            bethe.StemCompleted += (_, e) => { error = e.Error; done.Set(); };
            // 261221Ch 追加
            void Calculate(StemIonizationRequest first, StemIonizationRequest second)
            {
                done.Reset();
                var context = SynchronizationContext.Current;
                SynchronizationContext.SetSynchronizationContext(null);
                try
                {
                    bethe.RunSTEM(32, KV, 0, 0, 2, new System.Drawing.Size(4, 4), 0.02, 0.02, crystal.RotationMatrix,
                        [12, 6], [0, 5], DynamicalRuns.Grid(48, Math.Sin(0.0105)), 0.01, 0, 0.02,
                        thread: 8, ionizations: [first, second], options: options);
                }
                finally { SynchronizationContext.SetSynchronizationContext(context); }
                Assert.True(done.Wait(TimeSpan.FromMinutes(2)));
            }
            Calculate(l, m);
            Assert.Null(error);
            var first = bethe.ResultStem;
            Calculate(m, l);
            Assert.Null(error);
            var last = bethe.ResultStem;
            Assert.NotSame(first, last);
            Assert.Equal(m.Channel, last.EdxSignals[0].Channel);
            Assert.Equal(l.Channel, last.EdxSignals[1].Channel);
            foreach (var (a, b) in first.EdxSignals.Zip(last.EdxSignals.Reverse()))
            {
                Assert.Equal(a.Channel, b.Channel);
                Assert.Equal(a.Normalization, b.Normalization);
                Assert.Equal(a.HermitianResidualMax, b.HermitianResidualMax, 12);
                foreach (var (x, y) in a.Image.Planes.SelectMany(t => t).Zip(b.Image.Planes.SelectMany(t => t)))
                    Assert.True(MaxDiff(x, y) <= 1e-12 * x.Max());
            }
            if (method == StemMethod.Conventional)
            {
                Assert.True(last.EdxSignals[0].HermitianResidualMax > 0);
                Calculate(l, m with { HermitianTolerance = 0 });
                Assert.Contains("Au-M", Assert.IsType<StemEdxResidualException>(error).Summary);
                Assert.Same(last, bethe.ResultStem);
            }
        }
    }
}
