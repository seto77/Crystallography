using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261212Cl 新規 (作者の決定 12-09 Q3): B が未設定の席は、菊池と EBSD の計算用の写しの中だけ 0.5 Å² にする。
/// 源と伝播の両方が同じ B を使い、元の結晶は変わらず、補った席が結果に残ること</summary>
[Collection("Bethe global settings")]
public class MissingDisplacementTests(ITestOutputHelper output)
{
    private const DiffuseScatteringFactor.Type B = DiffuseScatteringFactor.Type.B, U = DiffuseScatteringFactor.Type.U;

    private static DiffuseScatteringFactor Dsf(Crystal c, double iso, DiffuseScatteringFactor.Type type = B, bool useIso = true, double[] aniso = null)
        => new(type, useIso, iso, 0, aniso ?? new double[6], new double[6], c.CellValue);

    /// <summary>GaAs (2 つの席の B を別々に決める)</summary>
    private static Crystal GaAs(double first, double second)
    {
        var c = ConvertCrystalData.ConvertFromCifText(CbedSymmetryTests.GaAsCif).ToCrystal();
        Assert.Equal(2, c.Atoms.Length);
        c.Atoms[0].Dsf = Dsf(c, first);
        c.Atoms[1].Dsf = Dsf(c, second);
        c.NotifyStructureChanged();
        return c;
    }

    private static double Worst(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / a.Max(Math.Abs);

    [Fact]
    public void IsMissing_SeparatesUnsetSitesFromAnisotropicInput()
    {
        var c = GaAs(0, 0);
        Assert.True(DiffuseScatteringFactor.IsMissing(null));
        foreach (var b in new[] { 0, -0.01, double.NaN, 5e-7 }) Assert.True(DiffuseScatteringFactor.IsMissing(Dsf(c, b)), $"B = {b}");
        Assert.False(DiffuseScatteringFactor.IsMissing(Dsf(c, 5.1e-7)));
        Assert.True(DiffuseScatteringFactor.IsMissing(Dsf(c, 0, U)));
        Assert.False(DiffuseScatteringFactor.IsMissing(Dsf(c, 6e-5, U)));
        // 異方性: 成分が全部 0 なら (隠れた Iso があっても) 未設定。成分があれば、等価な B が負でも未設定ではない
        Assert.True(DiffuseScatteringFactor.IsMissing(Dsf(c, 0.005, B, false)));
        Assert.True(DiffuseScatteringFactor.IsMissing(Dsf(c, 0, B, false, [0, 0, 0, double.NaN, double.NaN, double.NaN]))); // CIF の "0 0 0 ? ? ?"
        Assert.False(DiffuseScatteringFactor.IsMissing(Dsf(c, 0, B, false, [0.004, 0.004, 0.004, double.NaN, 0, 0])));
        Assert.False(DiffuseScatteringFactor.IsMissing(Dsf(c, 0, B, false, [0.004, 0.004, 0.004, 0, 0, 0])));
        Assert.False(DiffuseScatteringFactor.IsMissing(Dsf(c, 0, B, false, [-0.004, -0.004, -0.004, 0, 0, 0])));
    }

    /// <summary>261220Cl 追加: 熱振動のない静止格子の判定 (STEM の画面の案内・MCP の注記・計算条件の記録で共通)。占有率 0 の席の B は数えない</summary>
    [Fact]
    public void StaticLattice_NeedsOneOccupiedSiteWithADisplacement()
    {
        Assert.True(GaAs(0, 0).IsStaticLattice);
        Assert.True(GaAs(-0.01, double.NaN).IsStaticLattice);
        Assert.False(GaAs(0.005, 0).IsStaticLattice);
        var c = GaAs(0.005, 0);
        c.Atoms[0].Occ = 0;
        c.NotifyStructureChanged();
        Assert.True(c.IsStaticLattice);
        c.Atoms[1].Dsf = Dsf(c, 0, B, false, [0.004, 0.004, 0.004, 0, 0, 0]); // 異方性
        c.NotifyStructureChanged();
        Assert.False(c.IsStaticLattice);
        // 計算条件の記録 (状態の欄のツールチップ・マクロ・TIFF) に 1 行残る
        string Info(Crystal x) { var r = new BetheMethod(x); r.GetHRTEMImage(20, 200, new Matrix3D(), (0.02, 0, 0), new System.Drawing.Size(4, 4), 0.05, 1e6, 0.0001, 3, [5.0], [-40.0]); return r.HrtemRunInfo!.DetailText; }
        Assert.Contains("static lattice", Info(GaAs(0, 0)));
        Assert.DoesNotContain("static lattice", Info(GaAs(0.005, 0)));
    }

    /// <summary>未設定の席とそうでない席は、マスターパターンの指紋 (小数 6 桁) でも区別できる</summary>
    [Fact]
    public void IsMissing_AgreesWithTheFingerprint()
    {
        var unset = MasterPatternFile.CrystalFingerprint(GaAs(0, 0.005));
        foreach (var b in new[] { 4.9e-7, Math.BitDecrement(5e-7), 5e-7, Math.BitIncrement(5e-7), 5.1e-7 })
        {
            var c = GaAs(b, 0.005);
            Assert.Equal(DiffuseScatteringFactor.IsMissing(c.Atoms[0].Dsf), unset == MasterPatternFile.CrystalFingerprint(c));
        }
    }

    [Fact]
    public void FillMissingB_FillsOnlyUnsetSites()
    {
        var c = GaAs(0.008, 0);
        c.Atoms[0].Label = "Ga1"; c.Atoms[1].Label = "As1";
        Assert.Equal("B = 0.5 Å² assumed at 1 of 2 atom sites: As1", c.FillMissingB());
        Assert.Equal(0.008, c.Atoms[0].Dsf.BisoEffective);
        Assert.Equal(0.005, c.Atoms[1].Dsf.BisoEffective);
        Assert.Equal("", c.FillMissingB()); // 2 回目は何もしない

        foreach (var dsf in new[] { null, Dsf(c, 0, U), Dsf(c, double.NaN), Dsf(c, 0.02, B, false), Dsf(c, 0.02, U, false) })
        {
            c.Atoms[0].Dsf = dsf;
            Assert.NotEqual("", c.FillMissingB());
            Assert.True(c.Atoms[0].Dsf.UseIso);
            Assert.Equal(0.005, c.Atoms[0].Dsf.BisoEffective, 1e-12);
        }
        var aniso = Dsf(c, 0, B, false, [0.004, 0.004, 0.004, 0, 0, 0]);
        c.Atoms[0].Dsf = aniso;
        Assert.Equal("", c.FillMissingB());
        Assert.Same(aniso, c.Atoms[0].Dsf);
    }

    /// <summary>菊池: 未設定の席のある結晶 = その席に 0.5 Å² を入れた結晶 (2 ビーム・系統列)。元の結晶は変わらない</summary>
    [Theory]
    [InlineData(0)]
    [InlineData(2)]
    public void Kikuchi_UsesTheSameBInSourceAndPropagation(int rowOrder)
    {
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.35) * Matrix3D.Rot(new Vector3DBase(0, 1, 0), 0.22);
        (double[] C, string Assumed) Profile(double first, double second)
        {
            var c = GaAs(first, second);
            var hash = KikuchiPotentialSnapshot.ComputeCrystalHash(c);
            var snap = new KikuchiPotentialSnapshot(c, 20);
            var p = KikuchiProfileCalculator.ComputeProfile(snap, KikuchiRawStatsTests.Family(c, 2, 2, 0), rot, 100, new KikuchiProfileCalculator.Options { RowOrder = rowOrder });
            Assert.True(p.Valid);
            Assert.Equal(hash, KikuchiPotentialSnapshot.ComputeCrystalHash(c));
            Assert.Equal([first, second], c.Atoms.Select(a => a.Dsf.Iso));
            Assert.True(snap.Matches(c, 20));
            return (p.C, snap.AssumedB);
        }
        foreach (var (a, b) in new[] { (0.0, 0.0), (0.008, 0.0) })
        {
            var (actual, assumed) = Profile(a, b);
            var (expected, none) = Profile(a == 0 ? 0.005 : a, 0.005);
            Assert.StartsWith($"B = 0.5 Å² assumed at {(a == 0 ? 2 : 1)} of 2 atom sites: ", assumed);
            Assert.Equal("", none);
            var worst = Worst(expected, actual);
            output.WriteLine($"({a}, {b}) 最大の相対差 {worst:e2}");
            Assert.True(worst < 1e-10);
        }
    }

    /// <summary>EBSD のマスター: 未設定の席のある結晶 = その席に 0.5 Å² を入れた結晶。元の結晶と指紋は未設定のまま、補った席はファイルに残る</summary>
    [Fact]
    public void Ebsd_Legacy() => CheckEbsd(false);

    [DressedTailTheory]
    [InlineData(true)]
    public void Ebsd_DressedTail(bool dressedTail) => CheckEbsd(dressedTail);

    private void CheckEbsd(bool dressedTail)
    {
        (MasterPattern MP, MasterPatternFileInfo Info, Crystal C) Build(double first, double second)
        {
            var c = GaAs(first, second);
            // var ebsd = new EBSD();
            // 261220Ch: 空きの変動で従来の方式に切り替わらないよう、物理メモリの入力だけを固定する。
            var ebsd = new EBSD { DressedTailMemoryForTest = (64L << 30, 32L << 30) };
            using var done = new ManualResetEventSlim(); EBSD.MasterPatternCompletedEventArgs result = null;
            ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
            var request = new EBSD.MasterPatternBuildRequest(c, 24, [5.0], [10.0, 20.0], 16, BetheMethod.Solver.Auto, 1, includeTDSBackground: true,
                beamSelection: dressedTail ? BetheMethod.EbsdBeamSelectionMethod.DressedTail : BetheMethod.EbsdBeamSelectionMethod.Legacy);
            var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
            try { Assert.True(ebsd.RunMasterPatternBuild(request)); Assert.True(done.Wait(TimeSpan.FromMinutes(5))); }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.Null(result.Error);
            Assert.Empty(result.MasterPattern.BeamSelectionFallbackReason); // 261220Ch
            Assert.Equal(dressedTail ? "DressedTail" : "Legacy", result.MasterPattern.BeamSelectionUsed);
            Assert.Equal([first, second], c.Atoms.Select(a => a.Dsf.Iso));
            return (result.MasterPattern, MasterPatternFileInfo.FromBuildRequest(request, 20, "", result.MasterPattern), c);
        }
        static double[] Flat(MasterPattern m) => [.. m.PositivePlanes.Concat(m.NegativePlanes).SelectMany(p => p).Select(x => (double)x)];

        var actual = Build(0.008, 0);
        var expected = Build(0.008, 0.005);
        var worst = Worst(Flat(expected.MP), Flat(actual.MP));
        output.WriteLine($"最大の相対差 {worst:e2}");
        Assert.True(worst < 1e-6); // 値は float
        Assert.Equal("", expected.MP.AssumedB);
        Assert.StartsWith("B = 0.5 Å² assumed at 1 of 2 atom sites: ", actual.MP.AssumedB);

        var path = Path.Combine(Path.GetTempPath(), $"q3_{Guid.NewGuid():N}.rpmp");
        try
        {
            MasterPatternFile.Save(actual.MP, path, actual.Info);
            var loaded = MasterPatternFile.Load(path);
            Assert.Equal(actual.MP.AssumedB, loaded.MasterPattern.AssumedB);
            Assert.Equal(actual.MP.AssumedB, loaded.Info.AssumedB);
            Assert.Equal(0, loaded.Info.GetCrystal().Atoms[1].Dsf.BisoEffective); // 同梱は元の結晶
            Assert.Null(MasterPatternFile.CheckCompatibility(loaded.Info, actual.C, 20));
            Assert.NotNull(MasterPatternFile.CheckCompatibility(loaded.Info, expected.C, 20)); // 補った値を書き込んだ結晶とは別物として扱う
        }
        finally { File.Delete(path); }
    }
}
