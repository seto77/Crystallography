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

    private void CheckEbsd(bool changeModel, bool dressedTail)
    {
        var old = BetheMethod.ElasticIonModel;
        double[] Build(Action<Crystal> change)
        {
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var c = SiIon();
            var ebsd = new EBSD();
            using var done = new ManualResetEventSlim(); EBSD.MasterPatternCompletedEventArgs result = null;
            ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
            var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
            try
            {
                Assert.True(ebsd.RunMasterPatternBuild(new EBSD.MasterPatternBuildRequest(c, 24, [5.0], [10.0, 20.0], 16, BetheMethod.Solver.Auto, 1, includeTDSBackground: true,
                    beamSelection: dressedTail ? BetheMethod.EbsdBeamSelectionMethod.DressedTail : BetheMethod.EbsdBeamSelectionMethod.Legacy)));
                change?.Invoke(c);
                Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
            }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.Null(result.Error);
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
