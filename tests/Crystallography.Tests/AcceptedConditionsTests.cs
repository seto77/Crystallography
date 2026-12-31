using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261212Cl 追加: 新方式 (着衣の裾) の native の関数が使えるときだけ走らせる (使えなければ製品は従来の方式に戻る)</summary>
public sealed class DressedTailTheoryAttribute : TheoryAttribute
{
    public DressedTailTheoryAttribute()
    {
        if (!NativeWrapper.DressedTailAvailable)
            Skip = "The native dressed-tail functions are required: " + NativeWrapper.DressedTailUnavailableReason;
    }
}

/// <summary>270101Cl 追加: 上の Fact 版</summary>
public sealed class DressedTailFactAttribute : FactAttribute
{
    public DressedTailFactAttribute()
    {
        if (!NativeWrapper.DressedTailAvailable)
            Skip = "The native dressed-tail functions are required: " + NativeWrapper.DressedTailUnavailableReason;
    }
}

/// <summary>261212Cl 新規 (束 S1.4): 菊池のプロファイルと EBSD のマスターは、受理した時点の結晶と模型で計算し、
/// 計算中の編集・模型の切り替えは、完了までに元へ戻しても (A→B→A) 混ざらないこと</summary>
[Collection("Bethe global settings")]
public class AcceptedConditionsTests(ITestOutputHelper output)
{
    /// <summary>Si⁴⁺ を割り当てた Si (イオンの因子の模型が効く)</summary>
    private static Crystal SiIon()
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        foreach (var a in c.Atoms) a.SubNumberElectron = 1;
        EditB(c, 0.005); // B を持たせる (TDS の源が効く)
        return c;
    }

    private static void EditB(Crystal c, double b = 0.03)
    {
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], c.CellValue);
        c.NotifyStructureChanged();
    }

    // 261225Cl 変更: 吸収はイオンの模型に依らなくなった (いつも中性原子の因子) ので、固定の確かめは吸収の模型の切り替えで行い、イオンの模型では値が変わらないことを見る
    [Fact] // 261220Ch 追加: MC の深さ分布を作る間に模型を切り替えても、吸収長は受理時の模型を使う
    public void MonteCarloAbsorptionKeepsTheAcceptedIonModel()
    {
        var old = BetheMethod.ElasticIonModel; var oldAbsorption = BetheMethod.AbsorptionElasticModel;
        try
        {
            var crystal = SiIon();
            double[] energies = [15, 20];
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var expected = new BetheMethod(new Crystal(crystal)).MeanAbsorptionLengthNm(energies);
            var accepted = BetheMethod.ForMonteCarloAbsorption(crystal);
            BetheMethod.ElasticIonModel = ElasticIonModel.IonFull;
            Assert.Equal(expected, new BetheMethod(new Crystal(crystal)).MeanAbsorptionLengthNm(energies)); // 261225Cl 追加
            BetheMethod.AbsorptionElasticModel = AbsorptionElasticModel.PengTail; // 261225Cl 追加
            var changed = new BetheMethod(new Crystal(crystal)).MeanAbsorptionLengthNm(energies);
            Assert.True(Worst(expected, changed) > 1e-8);
            Assert.Equal(expected, accepted.MeanAbsorptionLengthNm(energies));
        }
        finally { BetheMethod.ElasticIonModel = old; BetheMethod.AbsorptionElasticModel = oldAbsorption; }
    }

    private static double Worst(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / a.Max(Math.Abs);

    /// <summary>菊池: スナップショットを作った後に B・イオンの模型が変わっても、プロファイルは作った時点のもの (2 ビーム・系統列)</summary>
    [Theory]
    [InlineData(0, false)]
    [InlineData(2, false)]
    [InlineData(0, true)]
    [InlineData(2, true)]
    public void Kikuchi_SnapshotIsNotAffectedByLaterChanges(int rowOrder, bool changeModel)
    {
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.35) * Matrix3D.Rot(new Vector3DBase(0, 1, 0), 0.22);
        var opt = new KikuchiProfileCalculator.Options { RowOrder = rowOrder };
        double[] Profile(Action<Crystal> change)
        {
            var c = SiIon();
            var snap = new KikuchiPotentialSnapshot(c, 200);
            var families = new[] { KikuchiRawStatsTests.Family(c, 2, 2, 0), KikuchiRawStatsTests.Family(c, 1, 1, 1) };
            change?.Invoke(c);
            return [.. families.SelectMany(f => KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 50, opt).C)];
        }
        var old = BetheMethod.ElasticIonModel;
        try
        {
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var expected = Profile(null);
            var actual = Profile(changeModel ? _ => BetheMethod.ElasticIonModel = ElasticIonModel.IonFull : c => EditB(c));
            var worst = Worst(expected, actual);
            output.WriteLine($"最大の相対差 {worst:e2}");
            Assert.True(worst < 1e-10, $"後の変更が混ざった ({worst:e2})");
        }
        finally { BetheMethod.ElasticIonModel = old; }
    }

    /// <summary>菊池: スナップショットは元の結晶への編集で失効し、元へ戻せば再び有効になる (中は写しでも、照合は元の結晶で行う)</summary>
    [Fact]
    public void Kikuchi_MatchesStillComparesWithTheOriginalCrystal()
    {
        var c = SiIon();
        var snap = new KikuchiPotentialSnapshot(c, 200);
        Assert.True(snap.Matches(c, 200));
        Assert.False(snap.Matches(new Crystal(c), 200)); // 別の結晶
        var before = c.Atoms.Select(a => a.Dsf).ToArray();
        EditB(c);
        Assert.False(snap.Matches(c, 200));
        for (int i = 0; i < before.Length; i++) c.Atoms[i].Dsf = before[i];
        Assert.True(snap.Matches(c, 200));
    }

    /// <summary>菊池の系統列: native を使うかは Bethe の実効の設定 (<see cref="BetheMethod.EigenEnabled"/>) に従い、スナップショットの生成のときに決まる</summary>
    [Fact]
    public void Kikuchi_RowPath_FollowsTheEffectiveNativeSetting()
    {
        var c = SiIon();
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.35) * Matrix3D.Rot(new Vector3DBase(0, 1, 0), 0.22);
        var opt = new KikuchiProfileCalculator.Options { RowOrder = 2 };
        var family = KikuchiRawStatsTests.Family(c, 2, 2, 0);
        var old = BetheMethod.EigenEnabled;
        try
        {
            BetheMethod.EigenEnabled = false;
            var snap = new KikuchiPotentialSnapshot(c, 200);
            BetheMethod.EigenEnabled = old;
            var managed = KikuchiProfileCalculator.ComputeProfile(snap, family, rot, 50, opt);
            Assert.Equal("managed-MathNet", managed.NumericStats.EvdBackend);
            var normal = KikuchiProfileCalculator.ComputeProfile(new KikuchiPotentialSnapshot(c, 200), family, rot, 50, opt);
            Assert.Equal(NativeWrapper.Enabled && old ? "native-legacy-unchecked" : "managed-MathNet", normal.NumericStats.EvdBackend);
            Assert.True(Worst(normal.C, managed.C) < 1e-8);
        }
        finally { BetheMethod.EigenEnabled = old; }
    }

    /// <summary>EBSD のマスター: 開始の直後に B またはイオンの模型を変えても、受理した時点の条件のマスターになる</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void Ebsd_MasterIsNotAffectedByChangesWhileBuilding(bool changeModel) => CheckEbsd(changeModel, false);

    /// <summary>同じ検査を新方式 (着衣の裾) で。native の DLL に新方式の関数が無い環境では従来の方式に戻るので、あるときだけ走らせる</summary>
    [DressedTailTheory]
    [InlineData(false)]
    [InlineData(true)]
    public void Ebsd_DressedTailMasterIsNotAffectedByChangesWhileBuilding(bool changeModel) => CheckEbsd(changeModel, true);

    // 261220Ch 追加: 予約分 (総量の 15 % と 2 GiB の大きい方) を残すと Si の 1 作業分に足りない。
    [DressedTailTheory]
    [InlineData(64, 10240)]
    [InlineData(8, 2304)]
    public void Ebsd_ReportsMemoryFallbackBeforeBuilding(int totalGiB, int freeMiB)
    {
        var ebsd = new EBSD { DressedTailMemoryForTest = ((long)totalGiB << 30, (long)freeMiB << 20) };
        using var done = new ManualResetEventSlim();
        EBSD.MasterPatternCompletedEventArgs result = null;
        ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
        var request = new EBSD.MasterPatternBuildRequest(SiIon(), 24, [5.0], [10.0, 20.0], 16, includeTDSBackground: true,
            beamSelection: BetheMethod.EbsdBeamSelectionMethod.DressedTail, legacyMaxNumOfBloch: 8); // 261231Cl legacyMaxNumOfBloch 追加
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            Assert.True(ebsd.RunMasterPatternBuild(request));
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Null(result.Error);
        var pattern = result.MasterPattern;
        Assert.Equal("DressedTail", pattern.BeamSelectionRequested);
        Assert.Equal("Legacy", pattern.BeamSelectionUsed);
        Assert.Contains("exceeds the budget", pattern.BeamSelectionFallbackReason);
        output.WriteLine(pattern.BeamSelectionFallbackReason);

        // 261231Cl 追加: 戻ったときは新方式の本数 (24) でなく、従来の本数 (8) で解き、記録もそうする
        Assert.Equal(8, MasterPatternFileInfo.FromBuildRequest(result.Request, 5.0, "", pattern).MaxNumOfBloch);
        using var done2 = new ManualResetEventSlim();
        EBSD.MasterPatternCompletedEventArgs legacy = null;
        var ebsd2 = new EBSD();
        ebsd2.MasterPatternCompleted += (_, e) => { legacy = e; done2.Set(); };
        SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            Assert.True(ebsd2.RunMasterPatternBuild(new EBSD.MasterPatternBuildRequest(SiIon(), 8, [5.0], [10.0, 20.0], 16, includeTDSBackground: true)));
            Assert.True(done2.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Null(legacy.Error);
        for (int e = 0; e < 1; e++)
            for (int d = 0; d < 2; d++)
                Assert.Equal(legacy.MasterPattern.GetPlane(MasterPattern.Hemisphere.PositiveZ, e, d), pattern.GetPlane(MasterPattern.Hemisphere.PositiveZ, e, d));
    }

    [Fact] // 261220Ch 追加: MC 待ちの間のモデル変更も、先に受け付けた要求へ混ぜない
    public void Ebsd_ChangesBetweenRequestAndBetheBuild() => CheckEbsd(true, false, true);

    // private void CheckEbsd(bool changeModel, bool dressedTail)
    private void CheckEbsd(bool changeModel, bool dressedTail, bool beforeBuild = false) // 261220Ch
    {
        var old = BetheMethod.ElasticIonModel;
        double[] Build(Action<Crystal> change)
        {
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var c = SiIon();
            // var ebsd = new EBSD();
            // 261220Ch: 空きの変動で従来の方式に切り替わらないよう、物理メモリの入力だけを固定する。
            var ebsd = new EBSD { DressedTailMemoryForTest = (64L << 30, 32L << 30) };
            using var done = new ManualResetEventSlim(); EBSD.MasterPatternCompletedEventArgs result = null;
            ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
            var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
            try
            {
                // 261220Ch: 要求を作ってから実行するまでにも、MC 前処理が入る。
                var request = new EBSD.MasterPatternBuildRequest(c, 24, [5.0], [10.0, 20.0], 16, BetheMethod.Solver.Auto, 1, includeTDSBackground: true,
                    beamSelection: dressedTail ? BetheMethod.EbsdBeamSelectionMethod.DressedTail : BetheMethod.EbsdBeamSelectionMethod.Legacy);
                if (beforeBuild) change?.Invoke(c);
                Assert.True(ebsd.RunMasterPatternBuild(request));
                if (!beforeBuild) change?.Invoke(c);
                Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
            }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.Null(result.Error);
            Assert.Empty(result.MasterPattern.BeamSelectionFallbackReason); // 261220Ch
            Assert.Equal(dressedTail ? "DressedTail" : "Legacy", result.MasterPattern.BeamSelectionUsed);
            return [.. result.MasterPattern.PositivePlanes.Concat(result.MasterPattern.NegativePlanes).SelectMany(p => p).Select(x => (double)x)];
        }
        try
        {
            var expected = Build(null);
            var actual = Build(changeModel ? _ => BetheMethod.ElasticIonModel = ElasticIonModel.IonFull : c => EditB(c));
            var worst = Worst(expected, actual);
            output.WriteLine($"最大の相対差 {worst:e2}");
            Assert.True(worst < 1e-6, $"計算中の変更がマスターに混ざった ({worst:e2})"); // 値は float
        }
        finally { BetheMethod.ElasticIonModel = old; }
    }
}
