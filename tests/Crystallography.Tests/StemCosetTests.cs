using System.ComponentModel;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261219Cl 新規: STEM の剰余類の方法 (BetheMethod.StemCoset.cs・StemCosetRun.cs) を RunSTEM から使う経路。方法の選び方、強度の収支、研究の入口との一致、取り消し</summary>
[Collection("Bethe global settings")]
public class StemCosetTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.015;

    private static Crystal Si(double biso)
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, biso / 100, 0, new double[6], new double[6], c.CellValue);
        c.RotationMatrix = new Matrix3D();
        return c;
    }

    /// <summary>Si、4×4 画素の STEM。完了の引数と結果を返す</summary>
    private static (StemSimulationResult Result, RunWorkerCompletedEventArgs Done) Run(Crystal crystal, StemCalculationOptions options, double inner, double outer, double[] thicknesses,
        StemTdsKernel? kernel = null, int div = 9, bool cancel = false, double defocus = -5, double kv = KV, Func<(long, long)> memory = null)
    {
        var bethe = new BetheMethod(crystal) { StemPhysicalMemoryForTest = memory };
        using var done = new ManualResetEventSlim();
        RunWorkerCompletedEventArgs args = null;
        bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(40, kv, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.07, 0, crystal.RotationMatrix, thicknesses, [defocus], DynamicalRuns.Grid(div, Math.Sin(Conv * 1.05)), Conv, inner, outer,
                thread: 4, tdsKernel: kernel, options: options);
            if (cancel) bethe.CancelSTEM();
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM が終わらない");
        if (!cancel && args.Error is InsufficientMemoryException error) throw error; // 261220Cl 追加
        if (!cancel) Assert.True(args.Error is null, args.Error?.ToString());
        return (bethe.ResultStem, args);
    }

    private static readonly StemCalculationOptions Coset = new() { StructureMatrix = true, Method = StemMethod.Coset, HolzLayers = 1 };

    /// <summary>静止格子・投影ポテンシャルでは散乱行列がユニタリなので、全角度の検出器の像はどの画素でも 1 (従来の方法は基底の打ち切りの食い違いでずれる)</summary>
    [NativeStemFact]
    public void StaticLattice_FullDetector_IsOneEverywhere()
    {
        var (r, _) = Run(Si(0), Coset with { HolzLayers = 0 }, 0, 1.5, [10.0, 60.0]);
        Assert.Equal(StemMethod.Coset, r.Method);
        Assert.False(r.Coset.HasTds);
        Assert.True(r.Coset.UnitarityError < 1e-9, $"{r.Coset.UnitarityError:e2}");
        foreach (var v in r.ImageBoth.Planes.SelectMany(t => t[0])) Assert.InRange(v, 1 - 1e-9, 1 + 1e-9);
        Assert.All(r.ImageTDS.Planes.SelectMany(t => t[0]), v => Assert.Equal(0, v));
        Assert.Equal(1, r.VacuumFraction);
    }

    /// <summary>熱振動があるとき、弾性 + TDS の和は全角度の検出器でほぼ 1 (検出器の外 = 後方へ散った分と、層の打ち切りの分だけ足りない)。核は 2 種類とも</summary>
    [NativeStemFact]
    public void ThermalLattice_FullDetector_BalancesElasticAndTds()
    {
        foreach (var kernel in new StemTdsKernel?[] { null, StemTdsKernel.Local })
        {
            var (r, _) = Run(Si(0.5), Coset, 0, 1.5, [20.0], kernel);
            Assert.Equal(kernel ?? StemTdsKernel.Momentum, r.Coset.TdsKernel);
            Assert.True(double.IsNaN(r.Coset.UnitarityError));
            double ela = r.ImageEla.Planes[0][0].Average(), tds = r.ImageTDS.Planes[0][0].Average();
            output.WriteLine($"{r.Coset.TdsKernel}: elastic {ela:f6} TDS {tds:f6} sum {ela + tds:f6}; {r.Coset.DetailText}");
            Assert.True(tds > 0.02);
            foreach (var v in r.ImageBoth.Planes[0][0]) Assert.InRange(v, 0.998, 1.001);
        }
    }

    /// <summary>運動量に依る核では、BF の TDS が負にならない (局所の核では、条件によって負になる)</summary>
    [NativeStemFact]
    public void MomentumKernel_BrightFieldTds_IsPositive()
    {
        var (r, _) = Run(Si(0.5), Coset, 0, 0.005, [5.0, 40.0]);
        Assert.All(r.ClampStats.Where(c => c.Tds), c => Assert.True(c.MinBeforeClamp > 0, $"{c.MinBeforeClamp:e2}"));
    }

    /// <summary>方法の選び方: Auto は晶帯軸の上なら剰余類、傾けると従来 (理由つき)。options なしは従来。Coset の指定で使えなければ受け付けで断る</summary>
    [NativeStemFact]
    public void Auto_ChoosesTheMethodAndRecordsTheReason()
    {
        var auto = new StemCalculationOptions { StructureMatrix = true };
        var (on, _) = Run(Si(0.5), auto, 0.04, 0.1, [5.0]);
        Assert.Equal((StemMethod.Coset, ""), (on.Method, on.MethodReason));
        Assert.Null(on.Basis);
        Assert.Contains("shared-matrix method", on.Run.DetailText);
        Assert.DoesNotContain("requested TDS slice", on.Run.DetailText);

        var tilted = Si(0.5);
        tilted.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.002);
        var (off, _) = Run(tilted, auto, 0.04, 0.1, [5.0]);
        Assert.Equal(StemMethod.Conventional, off.Method);
        Assert.Contains("zone axis", off.MethodReason);
        Assert.Contains(off.MethodReason, off.Run.DetailText);
        Assert.NotNull(off.Basis);
        Assert.Null(off.Coset);
        Assert.Contains("zone axis", Assert.Throws<InvalidOperationException>(() => Run(tilted, Coset, 0.04, 0.1, [5.0])).Message);

        var (old, _) = Run(Si(0.5), null, 0.04, 0.1, [5.0]);
        Assert.Equal((StemMethod.Conventional, ""), (old.Method, old.MethodReason));
        Assert.Throws<InvalidOperationException>(() => Run(Si(0.5), null, 0.04, 0.1, [5.0], StemTdsKernel.Momentum));
        var (mid, _) = Run(Si(0.5), auto, 0.04, 0.1, [5.0], StemTdsKernel.Midpoint);
        Assert.Equal(StemMethod.Conventional, mid.Method);
    }

    /// <summary>取り消すと結果を公開しない</summary>
    [NativeStemFact]
    public void Cancel_PublishesNothing()
    {
        var (r, done) = Run(Si(0.5), Coset with { AngularStep = 0.0005 }, 0.04, 0.1, [5.0], cancel: true);
        Assert.Null(done.Error);
        Assert.True(done.Cancelled);
        Assert.Null(r);
    }

    /// <summary>進みの通知は 0 から 1 まで減らずに進み、段は剰余類の 1 つだけ</summary>
    [NativeStemFact]
    public void Progress_IsMonotonicAndComplete()
    {
        var crystal = Si(0.5);
        var bethe = new BetheMethod(crystal);
        var seen = new List<StemProgressInfo>();
        using var done = new ManualResetEventSlim();
        bethe.StemProgressChanged += (s, e) => { lock (seen) seen.Add((StemProgressInfo)e.UserState); };
        bethe.StemCompleted += (s, e) => done.Set();
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null);
        try { bethe.RunSTEM(40, KV, 0, 0, 2, new System.Drawing.Size(2, 2), 0.1, 0, crystal.RotationMatrix, [5.0], [0.0], DynamicalRuns.Grid(9, Math.Sin(Conv * 1.05)), Conv, 0.04, 0.1, thread: 1, options: Coset); }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        Thread.Sleep(200); // 通知はスレッドプールで届くので、最後の分を待つ
        lock (seen)
        {
            Assert.All(seen, p => Assert.Equal(StemStage.CosetMatrix, p.Stage));
            Assert.Equal(0, seen.Min(p => p.Fraction));
            Assert.InRange(seen.Max(p => p.Fraction), 1 - 1e-9, 1);
        }
    }

    /// <summary>晶帯軸の対称で剰余類を減らしても像は同じ。らせん・映進 (並進の z の成分) と、面内で回した向きを含む。落とす状態は、縮退した固有ベクトルの選び方で変わるので 0 にして比べる</summary>
    [NativeStemFact]
    public void Symmetry_GivesTheSameImages()
    {
        static Crystal Load(string cif)
        {
            var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
            foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], c.CellValue);
            return c;
        }
        using var env = new EnvironmentScope(("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_TDSKERNEL", "exact"), ("RECIPRO_STEM_COSET_NTHETA", "12"), ("RECIPRO_STEM_COSET_NPHI", "-36"), ("RECIPRO_STEM_COSET_SYMMETRY", null));
        foreach (var (name, cif, zone, turn, order) in new[]
        {
            ("Si [001]", StemDepthPhaseTests.SiCifText, (0, 0, 1), 0.0, 8),
            ("Si [110], turned by 17 deg", StemDepthPhaseTests.SiCifText, (1, 1, 0), 17.0, 4),
            ("rutile [001]", StemDirectionGridTests.RutileCifText, (0, 0, 1), 0.0, 8),
            ("wurtzite [001]", StemBasisTests.SiC4HCifText, (0, 0, 1), 0.0, 12),
        })
        foreach (bool lens in new[] { false, true }) // 261222Cl 追加: レンズの重み (組の重みが対称で変わらないこと。基底の平行四辺形のセルで作ると、六方の格子で崩れる)
        {
            var crystal = Load(cif);
            var rotation = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(crystal, zone.Item1, zone.Item2, zone.Item3);
            crystal.RotationMatrix = rotation;
            var grid = StemDirectionGrid.Create(crystal, rotation, KV, Conv, 0.003, maxGrowth: 4, lensWeights: lens);
            BetheMethod.StemCosetResult Solve() => new BetheMethod(crystal).StemCosetElasticResearch(grid, 13, KV, 5e5, 3, new System.Drawing.Size(5, 4), 0.07, 0, rotation, [3.7, 21.3], [-5.0, 12.0], Conv, 0, 0,
                thread: 8, holzLayers: 1, detectors: [(0, 0.005), (0.01, 0.03)], potentialLayers: 1, tds: true, tdsMaxFrequency: 3); // 261219Cl 変更: 1 → 3 (FFT の伝播は深さの周波数を打ち切らない)
            var mapped = Solve();
            Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_SYMMETRY", "0");
            var full = Solve();
            Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_SYMMETRY", null);
            static double MaxDiff(double[][][][] a, double[][][][] b)
            {
                double diff = 0;
                for (int k = 0; k < a.Length; k++) for (int t = 0; t < a[k].Length; t++) for (int d = 0; d < a[k][t].Length; d++)
                        diff = Math.Max(diff, a[k][t][d].Zip(b[k][t][d], (x, y) => Math.Abs(x - y)).Max() / b[k][t][d].Max());
                return diff;
            }
            double ela = MaxDiff(mapped.ImageElaByDetector, full.ImageElaByDetector), tds = MaxDiff(mapped.ImageTdsByDetector, full.ImageTdsByDetector);
            output.WriteLine($"{name}{(lens ? ", overlap weights" : "")}: {mapped.SolvedCosets} of {mapped.CosetCount} matrices, order {mapped.SymmetryOrder}, labels {mapped.BlockMax}, elastic {ela:e1}, TDS {tds:e1}, {mapped.TotalSeconds:f1} / {full.TotalSeconds:f1} s");
            Assert.Equal(order, mapped.SymmetryOrder);
            Assert.Equal(1, full.SymmetryOrder);
            Assert.True(mapped.SolvedCosets < full.SolvedCosets, name);
            Assert.True(ela < 1e-9, $"{name}: {ela:e2}");
            Assert.True(Math.Abs(mapped.MaxFluxDiagonal - full.MaxFluxDiagonal) < 1e-9 && Math.Abs(mapped.MaxFluxExcess - full.MaxFluxExcess) < 1e-9, $"{name}: {mapped.MaxFluxDiagonal:e6} / {full.MaxFluxDiagonal:e6}"); // 261220Cl 追加 (codex2 a34 A-1): 全体の強度の点検も、対称で省いた入射方向を含む
            Assert.True(tds < 1e-5, $"{name}: {tds:e2}"); // φ の 36 点の周期則が鏡映に合わない向きでは、求積の誤差だけ残る
        }
    }

    /// <summary>2 つの解き方 (FFT の伝播 = 製品、行列の固有分解と解析的な深さの積分 = 検証用) が同じ像を与える。層 0・1 と、斜交の面内の格子、厚さの系列と 1 つずつ、並列の本数 (261219Cl 追加)</summary>
    [NativeStemFact]
    public void Propagation_MatchesTheEigenDecomposition()
    {
        using var env = new EnvironmentScope(("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_TDSKERNEL", "exact"), ("RECIPRO_STEM_COSET_NTHETA", "12"), ("RECIPRO_STEM_COSET_NPHI", "-36"), ("RECIPRO_STEM_COSET_SYMMETRY", null), ("RECIPRO_STEM_COSET_PROP", null));
        foreach (var (name, cif, zone, layers) in new[]
        {
            ("Si [001], projected", StemDepthPhaseTests.SiCifText, (0, 0, 1), 0),
            ("Si [001]", StemDepthPhaseTests.SiCifText, (0, 0, 1), 1),
            ("Si [110]", StemDepthPhaseTests.SiCifText, (1, 1, 0), 1),
            ("wurtzite [001]", StemBasisTests.SiC4HCifText, (0, 0, 1), 1),
            ("Si [001], wide probe", StemDepthPhaseTests.SiCifText, (0, 0, 1), 0), // 収束角 60 mrad・基底はほぼ収束の円だけ: 入射どうしの周波数の差が上限に近い (深さの求積の点数。以前の規則では TDS の誤差 1e-5)
            ("Si [001], two Laue zones", StemDepthPhaseTests.SiCifText, (0, 0, 1), 2), // 261219Cl 追加 (codex2 a25)
            ("Si [001], thick", StemDepthPhaseTests.SiCifText, (0, 0, 1), 1), // 261219Cl 追加 (codex2 a25): 厚い試料 (Chebyshev 展開の区間と深さの求積の区間が多い)
        })
        {
            bool wide = name.EndsWith("wide probe"); double conv = wide ? 0.06 : Conv, pMax = wide ? 24 : 13;
            var crystal = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
            foreach (var a in crystal.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], crystal.CellValue);
            var rotation = StemDirectionGridTests.ZoneRotation(crystal, zone.Item1, zone.Item2, zone.Item3);
            crystal.RotationMatrix = rotation;
            var grid = StemDirectionGrid.Create(crystal, rotation, KV, conv, wide ? 0.004 : 0.003, maxGrowth: 4);
            BetheMethod.StemCosetResult Solve(double[] thicknesses, int thread = 8) => new BetheMethod(crystal).StemCosetElasticResearch(grid, pMax, KV, 5e5, 3, new System.Drawing.Size(5, 4), 0.07, 0, rotation, thicknesses, [-5.0, 12.0], conv, 0, 0,
                thread: thread, holzLayers: layers, detectors: [(0, 0.005), (0.01, 0.03), (0, 1.5)], potentialLayers: layers, tds: true, tdsMaxFrequency: 3 * layers);
            double[] t = name.EndsWith("thick") ? [100.0, 300.0, 500.0] : [3.7, 21.3, 80.0];
            var fft = Solve(t);
            Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_PROP", "evd");
            var evd = Solve(t);
            Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_PROP", null);
            // 検出器・厚さ・焦点ごとの最大の画素に対する差
            static double Diff(double[][][][] a, double[][][][] b, int offset = 0)
                => (from k in Enumerable.Range(0, a.Length) from i in Enumerable.Range(0, a[k].Length) from d in Enumerable.Range(0, a[k][i].Length)
                    select a[k][i][d].Zip(b[k][i + offset][d], (x, y) => Math.Abs(x - y)).Max() / b[k][i + offset][d].Max()).Max();
            double ela = Diff(fft.ImageElaByDetector, evd.ImageElaByDetector), tds = Diff(fft.ImageTdsByDetector, evd.ImageTdsByDetector);
            var single = Solve([t[1]], 1); // 厚さ 1 つ・1 本で計算しても、系列の中の同じ厚さと同じ
            double ela1 = Diff(single.ImageElaByDetector, fft.ImageElaByDetector, 1), tds1 = Diff(single.ImageTdsByDetector, fft.ImageTdsByDetector, 1);
            output.WriteLine($"{name}: dimension {fft.BlockMax}, elastic {ela:e1}, TDS {tds:e1}; single thickness {ela1:e1}, {tds1:e1}; {fft.TotalSeconds:f1} / {evd.TotalSeconds:f1} s");
            Assert.Equal((evd.SolvedCosets, evd.BlockMax), (fft.SolvedCosets, fft.BlockMax));
            Assert.True(ela < 1e-8, $"{name}: {ela:e2}");
            Assert.True(tds < 1e-7, $"{name}: {tds:e2}"); // 深さの求積 (厚さの区間ごとの Gauss-Legendre) の誤差
            Assert.True(ela1 < 1e-9, $"{name}: {ela1:e2}");
            Assert.True(tds1 < 1e-7, $"{name}: {tds1:e2}");
        }
    }

    /// <summary>261219Cl 追加 (codex2 a27): 結合の強い重元素 (PbTe と同じ型・元素) の低い加速電圧でも、2 つの解き方が同じ像を与える (深さの求積の点の数は、層の側波を 1 次までと見積もった周波数の上限で決めている)</summary>
    [NativeStemFact]
    public void Propagation_HeavyAtomsAtLowVoltage()
    {
        using var env = new EnvironmentScope(("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_TDSKERNEL", "exact"), ("RECIPRO_STEM_COSET_NTHETA", "12"), ("RECIPRO_STEM_COSET_NPHI", "-36"), ("RECIPRO_STEM_COSET_PROP", null));
        foreach (var (a, kv, layers, pMax) in new[] { (0.646, 30.0, 1, 8.0), (1.3, 80.0, 3, 5.0) })
        {
            var crystal = EbsdMemoOrderTests.RockSalt("PbTe type", a, 82, 52, 0.001, 0.001); var rotation = StemDirectionGridTests.ZoneRotation(crystal, 0, 0, 1); crystal.RotationMatrix = rotation;
            var grid = StemDirectionGrid.Create(crystal, rotation, kv, 0.012, 0.004, maxGrowth: 4);
            BetheMethod.StemCosetResult Solve() => new BetheMethod(crystal).StemCosetElasticResearch(grid, pMax, kv, 5e5, 3, new System.Drawing.Size(5, 4), 0.07, 0, rotation, [3.7, 21.3, 80.0], [-5.0], 0.012, 0, 0,
                thread: 8, holzLayers: layers, detectors: [(0, 0.005), (0.02, 0.08), (0, 1.5)], potentialLayers: layers, tds: true, tdsMaxFrequency: 3 * layers);
            var fft = Solve(); Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_PROP", "evd"); var evd = Solve(); Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_PROP", null);
            static double Diff(double[][][][] x, double[][][][] y) => (from k in Enumerable.Range(0, x.Length) from t in Enumerable.Range(0, x[k].Length) from d in Enumerable.Range(0, x[k][t].Length)
                                                                      select x[k][t][d].Zip(y[k][t][d], (p, q) => Math.Abs(p - q)).Max() / y[k][t][d].Max()).Max();
            double ela = Diff(fft.ImageElaByDetector, evd.ImageElaByDetector), tds = Diff(fft.ImageTdsByDetector, evd.ImageTdsByDetector);
            output.WriteLine($"a {a} nm, {kv} kV, L {layers}: dimension {fft.BlockMax}, elastic {ela:e1}, TDS {tds:e1}; {fft.TotalSeconds:f1} / {evd.TotalSeconds:f1} s");
            Assert.True(ela < 1e-7 && tds < 1e-7, $"{ela:e2}, {tds:e2}");
        }
    }

    /// <summary>261219Cl 追加 (codex2 a27): メモリの見積もりに使う出口の横の波数の数が、実際の数と合う。[111] は層ごとに ZOLZ の格子の 1/3 ずつずれるので、入射が 1 つだけの組でも、HOLZ を入れると出口の剰余類が 3 つになる</summary>
    [NativeStemFact]
    public void ExitEstimate_CountsTheLayersShift()
    {
        var crystal = Si(0.5); var rotation = StemDirectionGridTests.ZoneRotation(crystal, 1, 1, 1); crystal.RotationMatrix = rotation;
        foreach (var layers in new[] { 0, 1, 2 })
            foreach (var conv in new[] { 0.002, 0.012 })
            {
                var grid = StemDirectionGrid.Create(crystal, rotation, KV, conv, conv / 4, maxGrowth: 4);
                var r = new BetheMethod(crystal).StemCosetElasticResearch(grid, 20, KV, 5e5, 3, new System.Drawing.Size(2, 2), 0.07, 0, rotation, [1.0], [-5.0], conv, 0, 0,
                    thread: 8, holzLayers: layers, detectors: [(0, 0.005)], potentialLayers: layers, tds: false);
                output.WriteLine($"L {layers}, {conv * 1000} mrad: members {r.MembersMin}-{r.MembersMax}, dimension {r.BlockMax}, actual / estimated number of exit wavevectors {r.ExitRatio:f3}");
                Assert.InRange(r.ExitRatio, 0.9, 1.1);
            }
    }

    /// <summary>基底の半径: 室温の結晶では 30 nm⁻¹、熱振動が無く第 1 ラウエ帯の輪が外にあるときは輪の 1.25 倍。半径を指定して輪が外に残れば、結果の注意に書く</summary>
    [NativeStemFact]
    public void StaticLattice_BasisReachesTheFirstLaueZoneRing()
    {
        const double kv = 100; // 輪の半径が小さく (約 32 nm⁻¹)、行列が小さくて済む
        var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.006 };
        var (cold, _) = Run(Si(0), options, 0, 0.1, [20.0], kv: kv);
        var (warm, _) = Run(Si(0.5), options, 0, 0.1, [20.0], kv: kv);
        var (small, _) = Run(Si(0), options with { PMax = 25 }, 0, 0.1, [20.0], kv: kv);
        output.WriteLine($"{cold.Coset.DetailText}\n{warm.Coset.DetailText}\n{small.Coset.DetailText}");
        Assert.InRange(cold.Coset.PMax, 38, 42);
        Assert.Equal(30, warm.Coset.PMax);
        Assert.Equal((1, 0, 1), (cold.Coset.HolzLayers, warm.Coset.HolzLayers, small.Coset.HolzLayers)); // 層の数の自動: 輪が見えるときだけ 1
        var (flat, _) = Run(Si(0), options with { HolzLayers = 0 }, 0, 0.1, [20.0], kv: kv); // 0 層を指定すれば輪は入らず、注意に書く
        Assert.Equal((30.0, 0), (flat.Coset.PMax, flat.Coset.HolzLayers));
        Assert.InRange(flat.Coset.MissingFolzAngle, 0.11, 0.13);
        Assert.Equal(25, small.Coset.PMax);
        Assert.True(double.IsNaN(cold.Coset.MissingFolzAngle) && double.IsNaN(warm.Coset.MissingFolzAngle));
        Assert.InRange(small.Coset.MissingFolzAngle, 0.11, 0.13);
        Assert.Equal((0, 1, 2), (cold.Coset.Notes.Length, warm.Coset.Notes.Length - (warm.Coset.ElasticTruncated ? 0 : -1), small.Coset.Notes.Length));
    }

    /// <summary>使えない条件の扱い: HOLZ が方向の格子に乗らない向きは、層を入れた Coset の指定も断る (0 層なら計算できる)。指定の値の誤りは Auto でも例外。占有率 0 の異方性の原子は妨げない</summary>
    [NativeStemFact]
    public void UnusableConditions_AreReported()
    {
        var ortho = ConvertCrystalData.ConvertFromCifText(StemDirectionGridTests.OrthoCifText).ToCrystal();
        foreach (var a in ortho.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], ortho.CellValue);
        ortho.RotationMatrix = StemDirectionGridTests.ZoneRotation(ortho, 1, 1, 0);
        var (auto, _) = Run(ortho, new() { StructureMatrix = true, HolzLayers = 1 }, 0, 0.02, [5.0]);
        Assert.Equal(StemMethod.Conventional, auto.Method);
        Assert.Contains("common direction grid", auto.MethodReason);
        Assert.Contains("0 HOLZ layers", Assert.Throws<InvalidOperationException>(() => Run(ortho, Coset, 0, 0.02, [5.0])).Message);
        var (flat, _) = Run(ortho, Coset with { HolzLayers = 0, AngularStep = 0.005 }, 0, 0.02, [5.0]);
        Assert.Equal(StemMethod.Coset, flat.Method);
        // 層の数の自動では、HOLZ が乗らない向きも投影ポテンシャルで計算する
        var f = new BetheMethod(ortho).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.005 }, KV, ortho.RotationMatrix, Conv, 1, 16);
        Assert.Equal((StemMethod.Coset, 0, StemCosetObstacle.None), (f.Method, f.HolzLayers, f.HolzObstacle)); // 熱振動で輪が弱いので、もともと要らない
        // 熱振動が無く輪が効くのに入れられないときは、投影ポテンシャルで計算し、理由を残す
        foreach (var a in ortho.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0, 0, new double[6], new double[6], ortho.CellValue);
        var (still, _) = Run(ortho, new() { StructureMatrix = true, AngularStep = 0.005 }, 0, 0.02, [5.0]);
        var sf = new BetheMethod(ortho).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.005 }, KV, ortho.RotationMatrix, Conv, 1, 16);
        output.WriteLine(still.Coset.DetailText);
        Assert.Equal((0, StemCosetObstacle.HolzOffGrid, true), (still.Coset.HolzLayers, still.Coset.HolzObstacle, still.Coset.AutoHolzLayers));
        Assert.Equal((0, StemCosetObstacle.HolzOffGrid), (sf.HolzLayers, sf.HolzObstacle));
        Assert.Contains("common direction grid", still.Coset.HolzReason);
        Assert.Contains(still.Coset.Notes, n => n.Contains("could not be included"));

        foreach (var bad in new StemCalculationOptions[] { new() { StructureMatrix = true, HolzLayers = -1 }, new() { StructureMatrix = true, HolzLayers = 9 }, new() { StructureMatrix = true, PMax = 1 }, new() { StructureMatrix = true, PMax = double.PositiveInfinity }, new() { StructureMatrix = true, AngularStep = 0 }, new() { StructureMatrix = true, AngularStep = double.PositiveInfinity }, new() { StructureMatrix = true, Method = (StemMethod)9 } })
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(Si(0.5), bad, 0, 0.02, [5.0]));

        var si = Si(0.5);
        var ghost = (Atoms)si.Atoms[0].Clone(); ghost.Occ = 0;
        ghost.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1e-4, 1e-4, 2e-4, 0, 0, 0], new double[6], si.CellValue);
        si.Atoms = [.. si.Atoms, ghost];
        var (r, _) = Run(si, new() { StructureMatrix = true, AngularStep = 0.005 }, 0, 0.02, [5.0]);
        Assert.Equal((StemMethod.Coset, StemTdsKernel.Momentum), (r.Method, r.Coset.TdsKernel));
    }

    /// <summary>261220Cl 追加: 空きメモリの規則。大きいメモリの機械で空きが予備 (15 %) を切っても使え、計画を通る最小の空きでも実際の計算が止まらない
    /// (以前は TDS の核の層の差を計画だけ少なく数えていて、空きが少ないと計画を通ったあとで失敗した)</summary>
    [NativeStemFact]
    public void Memory_PlanThatPassesAlsoRuns()
    {
        var ortho = ConvertCrystalData.ConvertFromCifText(StemDirectionGridTests.OrthoCifText).ToCrystal(); // 原子が 2 種類以上
        foreach (var a in ortho.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], ortho.CellValue);
        ortho.RotationMatrix = new Matrix3D();
        const long total = 68L << 30;
        foreach (var (crystal, layers) in new[] { (Si(0.5), 0), (Si(0.5), 1), (ortho, 1) })
        {
            var options = new StemCalculationOptions { StructureMatrix = true, Method = StemMethod.Auto, HolzLayers = layers, AngularStep = 0.005 };
            StemMethodForecast forecast(long free) => new BetheMethod(crystal) { StemPhysicalMemoryForTest = () => (total, free) }.ForecastStemMethod(options, KV, crystal.RotationMatrix, Conv, 1, 16, thread: 4);
            Assert.Equal(StemMethod.Coset, forecast(6L << 30).Method); // 予備は 10 GiB
            long low = 1 << 20, high = 6L << 30;
            Assert.Equal((StemMethod.Conventional, StemCosetObstacle.Memory), (forecast(low).Method, forecast(low).Obstacle));
            while (high - low > 1 << 18) { long mid = (low + high) / 2; if (forecast(mid).Method == StemMethod.Coset) high = mid; else low = mid; }
            output.WriteLine($"{crystal.Name} {layers}: {high / 1e6:f1} MB");
            var (r, _) = Run(crystal, options with { Method = StemMethod.Coset }, 0, 0.02, [5.0], memory: () => (total, high));
            Assert.Equal((StemMethod.Coset, layers), (r.Method, r.Coset.HolzLayers));
            Assert.Throws<InsufficientMemoryException>(() => Run(crystal, options with { Method = StemMethod.Coset }, 0, 0.02, [5.0], memory: () => (total, low)));
        }
    }

    /// <summary>261220Cl 追加 (codex2 a46 #10): 計画のあとで空きが減ったとき。同時に計算する組の数を今の空きで減らし、1 組も入らなければ断る (以前は計画のときの予算のまま走った)</summary>
    [NativeStemFact]
    public void Memory_ShrinksWhenFreeMemoryDropsAfterThePlan()
    {
        const long total = 68L << 30;
        StemSimulationResult run(long later)
        {
            int call = 0;
            return Run(Si(0.5), new() { StructureMatrix = true, Method = StemMethod.Coset, HolzLayers = 1, AngularStep = 0.005 }, 0, 0.02, [5.0], memory: () => (total, call++ == 0 ? 40L << 30 : later)).Result;
        }
        var (plenty, tight) = (run(40L << 30), run(90L << 20));
        output.WriteLine($"{plenty.Coset.GroupsAtOnce} {tight.Coset.GroupsAtOnce}");
        Assert.InRange(tight.Coset.GroupsAtOnce, 1, plenty.Coset.GroupsAtOnce - 1);
        foreach (var (a, b) in plenty.ImageBoth.Planes[0][0].Zip(tight.ImageBoth.Planes[0][0])) Assert.Equal(a, b, 1e-12);
        Assert.Throws<InsufficientMemoryException>(() => run(10L << 20));
    }

    /// <summary>261220Cl 追加 (codex2 a43 #3): 入射方向別の計算は、実際に選んだ経路の見積もりで断る。薄い試料では全スライスの経路が小さく、固有ベクトルを全部持つ経路が大きい</summary>
    [NativeStemFact]
    public void Memory_PerDirectionChecksTheChosenPath()
    {
        static RunWorkerCompletedEventArgs run(bool? allSlice)
        {
            var si = Si(0.5);
            var bethe = new BetheMethod(si) { StemPhysicalMemoryForTest = () => (1L << 36, allSlice == false ? 600_000 : 1L << 34), StemAllSliceForTest = allSlice };
            using var done = new ManualResetEventSlim();
            RunWorkerCompletedEventArgs args = null;
            bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
            var context = SynchronizationContext.Current;
            SynchronizationContext.SetSynchronizationContext(null);
            try { bethe.RunSTEM(40, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.07, 0, si.RotationMatrix, [2.0], [-5], DynamicalRuns.Grid(9, Math.Sin(Conv * 1.05)), Conv, 0, 0.02, thread: 4, options: new() { StructureMatrix = true, Method = StemMethod.Conventional }); }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
            return args;
        }
        Assert.Null(run(null).Error);
        Assert.IsType<InsufficientMemoryException>(run(false).Error);
    }

    /// <summary>層の数の自動の境目 (261219Cl 追加): 晶帯軸に沿う入射の第 1 ラウエ帯の輪での減衰 0.2 の両側、熱振動の無い原子が混ざる結晶、行列が大きくて輪まで広げられない・第 1 ラウエ帯を入れられない場合</summary>
    [NativeStemFact]
    public void AutomaticLayers_ChooseByTheRing()
    {
        static StemMethodForecast Forecast(Crystal c, StemCalculationOptions options, double kv = KV, double conv = Conv, StemTdsKernel? kernel = null, bool basis = false)
            => new BetheMethod(c).ForecastStemMethod(options, kv, c.RotationMatrix, conv, 1, 16, thread: 4, tdsKernel: kernel, conventionalBasis: basis);
        var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.005 };
        double k = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV), nu = 1 / Si(0.5).C, ring2 = 2 * k * nu - nu * nu, edge = -2 * Math.Log(0.2) / ring2 * 100; // 減衰が 0.2 になる B (Å²)
        Assert.Equal((1, 0), (Forecast(Si(edge * 0.98), options).HolzLayers, Forecast(Si(edge * 1.02), options).HolzLayers));
        var wide = Forecast(Si(edge * 0.98), options);
        double z = Math.Sqrt(k * k - Math.Pow(Math.Sin(Conv) * k, 2)) - nu, far = Math.Sqrt(k * k - z * z); // 収束の円の端の入射の輪
        Assert.Equal(1.25 * far / k, Math.Sin(wide.ElasticMaxAngle), 9);
        Assert.Equal(30 / k, Math.Sin(Forecast(Si(edge * 1.02), options).ElasticMaxAngle), 9);
        // 輪が既定の半径のすぐ内側に来ても、余裕 1.25 倍をとる (60 kV で約 28 nm⁻¹)
        double k60 = UniversalConstants.Convert.EnergyToElectronWaveNumber(60), z60 = Math.Sqrt(k60 * k60 - Math.Pow(Math.Sin(Conv) * k60, 2)) - nu, far60 = Math.Sqrt(k60 * k60 - z60 * z60);
        output.WriteLine($"B at the limit {edge:f3} A^2; ring at the edge {far:f2} nm^-1 (200 kV), {far60:f2} nm^-1 (60 kV)");
        Assert.InRange(far60, 24.1, 29.9);
        Assert.Equal(1.25 * far60 / k60, Math.Sin(Forecast(Si(0), options, 60).ElasticMaxAngle), 9);
        // 熱振動の値が無い原子が 1 つでもあれば、輪は減衰しないとみなす
        var mixed = Si(1.5);
        var bare = (Atoms)mixed.Atoms[0].Clone(); bare.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0, 0, new double[6], new double[6], mixed.CellValue);
        mixed.Atoms = [.. mixed.Atoms, bare];
        Assert.Equal(1, Forecast(mixed, options).HolzLayers);
        // 指定した半径は自動では変えない
        Assert.Equal(25 / k, Math.Sin(Forecast(Si(0), options with { PMax = 25 }).ElasticMaxAngle), 9);
        // 大きな胞: 輪まで広げた行列は大きすぎるので既定の半径で第 1 ラウエ帯まで入れ、それも大きすぎれば投影ポテンシャル (理由つき)
        static Crystal Big(double scale)
        {
            var c = Si(0); (c.A, c.B, c.C) = (c.A * scale, c.B * scale, c.C); c.SetAxis();
            c.RotationMatrix = StemDirectionGridTests.ZoneRotation(c, 0, 0, 1);
            return c;
        }
        var (middle, large) = (Forecast(Big(5), options), Forecast(Big(6.5), options)); // 261219Cl 変更: 次元の上限 2500 → 20000 (以前は 1.6 倍と 2.2 倍)
        output.WriteLine($"a x 5: L = {middle.HolzLayers}, dimension {middle.Dimension}, {middle.ElasticMaxAngle * 1e3:f0} mrad, {middle.HolzObstacle}; a x 6.5: L = {large.HolzLayers}, dimension {large.Dimension}, {large.HolzObstacle}");
        Assert.Equal((1, StemCosetObstacle.None), (middle.HolzLayers, middle.HolzObstacle));
        Assert.Equal(30 / k, Math.Sin(middle.ElasticMaxAngle), 9);
        Assert.Equal((0, StemCosetObstacle.TooManyBeams), (large.HolzLayers, large.HolzObstacle));
        // 従来の方法だけの基底の指定は、予測でも実際の計算と同じく剰余類の方法を断る
        Assert.Equal((StemMethod.Conventional, StemCosetObstacle.ConventionalSettings), (Forecast(Si(0.5), options, basis: true).Method, Forecast(Si(0.5), options, basis: true).Obstacle));
    }

    /// <summary>計算せずに方法を調べる予測は、実際の計算が選ぶ方法・理由・基底の大きさと同じ (261219Cl 追加)</summary>
    [NativeStemFact]
    public void Forecast_MatchesTheRun()
    {
        static StemMethodForecast Forecast(Crystal c, StemCalculationOptions options, double kv = KV, int edx = 0, BetheMethod.Solver solver = BetheMethod.Solver.Auto, StemTdsKernel? kernel = null)
            => new BetheMethod(c).ForecastStemMethod(options, kv, c.RotationMatrix, Conv, 1, 16, solver, 4, edx, kernel);
        var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.005 };
        var si = Si(0.5);
        var f = Forecast(si, options);
        var (r, _) = Run(si, options, 0.04, 0.1, [5.0]);
        Assert.Equal((r.Method, r.MethodObstacle, r.MethodReason), (f.Method, f.Obstacle, f.Reason));
        Assert.Equal((StemMethod.Coset, StemCosetObstacle.None), (f.Method, f.Obstacle));
        foreach (var layers in new[] { 0, 1 }) // 行列の個数は対称で省く前なので上限、次元は面積からの見積もり
        {
            var (x, _) = layers == 0 ? (r, null) : Run(si, options with { HolzLayers = layers }, 0.04, 0.1, [5.0]);
            var g = Forecast(si, options with { HolzLayers = layers });
            output.WriteLine($"L = {layers}: {g.Matrices} matrices, dimension {g.Dimension}; {x.Coset.ShortText}, {x.Coset.SymmetryOrder} operations");
            Assert.Equal(layers, x.Coset.HolzLayers);
            Assert.InRange(x.Coset.EigenCount, g.Matrices / x.Coset.SymmetryOrder, g.Matrices);
            Assert.InRange(g.Dimension, x.Coset.MatrixMax * 0.9, x.Coset.MatrixMax * 1.1);
        }
        Assert.Equal(r.Coset.PMax * UniversalConstants.Convert.EnergyToElectronWaveLength(KV), Math.Sin(f.ElasticMaxAngle), 12);

        var tilted = Si(0.5);
        tilted.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.002);
        var (off, _) = Run(tilted, options, 0.04, 0.1, [5.0]);
        Assert.Equal((StemMethod.Conventional, StemCosetObstacle.NotZoneAxis), (off.Method, off.MethodObstacle));
        var aniso = Si(0.5);
        foreach (var a in aniso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1e-4, 1e-4, 2e-4, 0, 0, 0], new double[6], aniso.CellValue);
        Assert.Equal((StemMethod.Coset, StemCosetObstacle.None), (Forecast(aniso, options).Method, Forecast(aniso, options).Obstacle)); // 261222Cl 追加: 異方性の原子変位も自動で行列共有
        foreach (var a in aniso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1e-4, -1e-4, 2e-4, 0, 0, 0], new double[6], aniso.CellValue); // 主値が負のテンソルは入射方向別
        foreach (var (g, obstacle) in new[]
        {
            (Forecast(tilted, options), StemCosetObstacle.NotZoneAxis),
            (Forecast(si, options, solver: BetheMethod.Solver.Eigen_Eigen), StemCosetObstacle.ConventionalSettings),
            (Forecast(si, options, kernel: StemTdsKernel.Midpoint), StemCosetObstacle.ConventionalSettings),
            (Forecast(aniso, options), StemCosetObstacle.AnisotropicDisplacement),
            (Forecast(si, options, kv: 2), StemCosetObstacle.LowVoltage),
            (Forecast(si, options with { Method = StemMethod.Conventional }), StemCosetObstacle.None),
        })
        {
            Assert.Equal((StemMethod.Conventional, obstacle), (g.Method, g.Obstacle));
            Assert.Equal(obstacle == StemCosetObstacle.None, g.Reason == "");
        }
        Assert.Equal(StemMethod.Coset, Forecast(si, options, edx: 2).Method); // 261220Cl 追加: EDX を指定しても行列共有の方法
        Assert.Throws<ArgumentException>(() => Forecast(si, new())); // 角度の刻みが要る
    }

    /// <summary>試験の間だけ環境変数を変える</summary>
    internal sealed class EnvironmentScope : IDisposable
    {
        private readonly (string Name, string Old)[] saved;
        public EnvironmentScope(params (string Name, string Value)[] values)
        {
            saved = [.. values.Select(v => (v.Name, Environment.GetEnvironmentVariable(v.Name)))];
            foreach (var (n, v) in values) Environment.SetEnvironmentVariable(n, v);
        }
        public void Dispose() { foreach (var (n, v) in saved) Environment.SetEnvironmentVariable(n, v); }
    }

    /// <summary>261231Cl 追加: 像の原点は、結晶の今の向きではなく、引数の方位で決まる (どの方法でも)。違うと、像が単位胞の中心のずれの分だけ動いた</summary>
    [NativeStemFact] public void ImageOrigin_FollowsTheGivenOrientation()
    {
        double[] Solve(bool rotateCrystal, StemCalculationOptions options)
        {
            var c = StemMultisliceTests.Make("P 1", [4.6, 5.3, 4.1, 90, 90, 98], "Pb 0.21 0.34 0.3 1 0.6|O 0.7 0.75 0.6 1 0.8");
            var rot = new Matrix3D(Matrix3D.RotZ(0.6) * StemMultisliceTests.Zone(c, (0, 0, 1)));
            c.RotationMatrix = rotateCrystal ? rot : new Matrix3D();
            return DynamicalRuns.Stem(new BetheMethod(c), rot, directions: options.Method == StemMethod.Coset ? DynamicalRuns.Grid(9, 0.0105) : null, options: options);
        }
        foreach (var options in new StemCalculationOptions[] { new() { Method = StemMethod.Conventional }, new() { Method = StemMethod.Coset }, new() { Method = StemMethod.Coset, StructureMatrix = true } })
        {
            double[] a = Solve(true, options), b = Solve(false, options);
            double peak = a.Max(), most = a.Zip(b, (x, y) => Math.Abs(x - y)).Max();
            output.WriteLine($"{options.Method}{(options.StructureMatrix ? " (structure matrix)" : "")}: contrast {(a.Take(16).Max() - a.Take(16).Min()) / peak:e2}, difference {most / peak:e2}");
            Assert.True(a.Take(16).Max() - a.Take(16).Min() > 1e-3 * peak); // 像に模様があること (一様なら原点のずれが見えない)
            Assert.True(most < 1e-6 * peak); // 行列共有は単精度なので、丸めの差が残る
        }
    }
}
