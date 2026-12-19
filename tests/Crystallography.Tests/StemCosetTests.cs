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
        StemTdsKernel? kernel = null, int div = 9, bool cancel = false, double defocus = -5, double kv = KV)
    {
        var bethe = new BetheMethod(crystal);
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
        if (!cancel) Assert.True(args.Error is null, args.Error?.ToString());
        return (bethe.ResultStem, args);
    }

    private static readonly StemCalculationOptions Coset = new() { Method = StemMethod.Coset };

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
        var auto = new StemCalculationOptions();
        var (on, _) = Run(Si(0.5), auto, 0.04, 0.1, [5.0]);
        Assert.Equal((StemMethod.Coset, ""), (on.Method, on.MethodReason));
        Assert.Null(on.Basis);
        Assert.Contains("coset method", on.Run.DetailText);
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
        {
            var crystal = Load(cif);
            var rotation = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(crystal, zone.Item1, zone.Item2, zone.Item3);
            crystal.RotationMatrix = rotation;
            var grid = StemDirectionGrid.Create(crystal, rotation, KV, Conv, 0.003, maxGrowth: 4);
            BetheMethod.StemCosetResult Solve() => new BetheMethod(crystal).StemCosetElasticResearch(grid, 13, KV, 5e5, 3, new System.Drawing.Size(5, 4), 0.07, 0, rotation, [3.7, 21.3], [-5.0, 12.0], Conv, 0, 0,
                thread: 8, holzLayers: 1, detectors: [(0, 0.005), (0.01, 0.03)], potentialLayers: 1, tds: true, tdsMaxFrequency: 1);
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
            output.WriteLine($"{name}: {mapped.SolvedCosets} of {mapped.CosetCount} cosets, order {mapped.SymmetryOrder}, labels {mapped.BlockMax}, elastic {ela:e1}, TDS {tds:e1}, {mapped.TotalSeconds:f1} / {full.TotalSeconds:f1} s");
            Assert.Equal(order, mapped.SymmetryOrder);
            Assert.Equal(1, full.SymmetryOrder);
            Assert.True(mapped.SolvedCosets < full.SolvedCosets, name);
            Assert.True(ela < 1e-9, $"{name}: {ela:e2}");
            Assert.True(tds < 1e-5, $"{name}: {tds:e2}"); // φ の 36 点の周期則が鏡映に合わない向きでは、求積の誤差だけ残る
        }
    }

    /// <summary>基底の半径: 室温の結晶では 30 nm⁻¹、熱振動が無く第 1 ラウエ帯の輪が外にあるときは輪の 1.25 倍。半径を指定して輪が外に残れば、結果の注意に書く</summary>
    [NativeStemFact]
    public void StaticLattice_BasisReachesTheFirstLaueZoneRing()
    {
        const double kv = 100; // 輪の半径が小さく (約 32 nm⁻¹)、行列が小さくて済む
        var options = new StemCalculationOptions { AngularStep = 0.006 };
        var (cold, _) = Run(Si(0), options, 0, 0.1, [20.0], kv: kv);
        var (warm, _) = Run(Si(0.5), options, 0, 0.1, [20.0], kv: kv);
        var (small, _) = Run(Si(0), options with { PMax = 25 }, 0, 0.1, [20.0], kv: kv);
        output.WriteLine($"{cold.Coset.DetailText}\n{warm.Coset.DetailText}\n{small.Coset.DetailText}");
        Assert.InRange(cold.Coset.PMax, 38, 42);
        Assert.Equal(30, warm.Coset.PMax);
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
        var (auto, _) = Run(ortho, new(), 0, 0.02, [5.0]);
        Assert.Equal(StemMethod.Conventional, auto.Method);
        Assert.Contains("common direction grid", auto.MethodReason);
        Assert.Contains("HOLZ layers to 0", Assert.Throws<InvalidOperationException>(() => Run(ortho, Coset, 0, 0.02, [5.0])).Message);
        var (flat, _) = Run(ortho, Coset with { HolzLayers = 0, AngularStep = 0.005 }, 0, 0.02, [5.0]);
        Assert.Equal(StemMethod.Coset, flat.Method);

        foreach (var bad in new StemCalculationOptions[] { new() { HolzLayers = -1 }, new() { HolzLayers = 9 }, new() { PMax = 1 }, new() { PMax = double.PositiveInfinity }, new() { AngularStep = 0 }, new() { AngularStep = double.PositiveInfinity }, new() { Method = (StemMethod)9 } })
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(Si(0.5), bad, 0, 0.02, [5.0]));

        var si = Si(0.5);
        var ghost = (Atoms)si.Atoms[0].Clone(); ghost.Occ = 0;
        ghost.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1e-4, 1e-4, 2e-4, 0, 0, 0], new double[6], si.CellValue);
        si.Atoms = [.. si.Atoms, ghost];
        var (r, _) = Run(si, new() { AngularStep = 0.005 }, 0, 0.02, [5.0]);
        Assert.Equal((StemMethod.Coset, StemTdsKernel.Momentum), (r.Method, r.Coset.TdsKernel));
    }

    /// <summary>計算せずに方法を調べる予測は、実際の計算が選ぶ方法・理由・基底の大きさと同じ (261219Cl 追加)</summary>
    [NativeStemFact]
    public void Forecast_MatchesTheRun()
    {
        static StemMethodForecast Forecast(Crystal c, StemCalculationOptions options, double kv = KV, bool edx = false, BetheMethod.Solver solver = BetheMethod.Solver.Auto, StemTdsKernel? kernel = null)
            => new BetheMethod(c).ForecastStemMethod(options, kv, c.RotationMatrix, Conv, 1, 16, solver, 4, edx, kernel);
        var options = new StemCalculationOptions { AngularStep = 0.005 };
        var si = Si(0.5);
        var f = Forecast(si, options);
        var (r, _) = Run(si, options, 0.04, 0.1, [5.0]);
        Assert.Equal((r.Method, r.MethodObstacle, r.MethodReason), (f.Method, f.Obstacle, f.Reason));
        Assert.Equal((StemMethod.Coset, StemCosetObstacle.None), (f.Method, f.Obstacle));
        Assert.Equal(r.Coset.CosetCount, f.Cosets);
        Assert.InRange(f.Beams, r.Coset.MatrixMax * 0.9, r.Coset.MatrixMax * 1.1); // 予測の本数は面積からの見積もり
        Assert.Equal(r.Coset.PMax * UniversalConstants.Convert.EnergyToElectronWaveLength(KV), Math.Sin(f.ElasticMaxAngle), 12);

        var tilted = Si(0.5);
        tilted.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.002);
        var (off, _) = Run(tilted, options, 0.04, 0.1, [5.0]);
        Assert.Equal((StemMethod.Conventional, StemCosetObstacle.NotZoneAxis), (off.Method, off.MethodObstacle));
        var aniso = Si(0.5);
        foreach (var a in aniso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1e-4, 1e-4, 2e-4, 0, 0, 0], new double[6], aniso.CellValue);
        foreach (var (g, obstacle) in new[]
        {
            (Forecast(tilted, options), StemCosetObstacle.NotZoneAxis),
            (Forecast(si, options, edx: true), StemCosetObstacle.Edx),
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
        Assert.Throws<ArgumentException>(() => Forecast(si, new())); // 角度の刻みが要る
    }

    /// <summary>試験の間だけ環境変数を変える</summary>
    private sealed class EnvironmentScope : IDisposable
    {
        private readonly (string Name, string Old)[] saved;
        public EnvironmentScope(params (string Name, string Value)[] values)
        {
            saved = [.. values.Select(v => (v.Name, Environment.GetEnvironmentVariable(v.Name)))];
            foreach (var (n, v) in values) Environment.SetEnvironmentVariable(n, v);
        }
        public void Dispose() { foreach (var (n, v) in saved) Environment.SetEnvironmentVariable(n, v); }
    }
}
