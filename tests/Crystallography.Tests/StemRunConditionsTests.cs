using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261212Cl 新規 (束 S1.4): STEM の実行条件を受理のときに固定し、結果に記録すること</summary>
[Collection("Bethe global settings")]
public class StemRunConditionsTests(ITestOutputHelper output)
{
    /// <summary>計算中に同じ結晶の B をその場で書き換えても (主画面の B のリセットと同じ書き方)、像は受理したときの結晶のもの</summary>
    [Fact]
    public void EditingTheCrystalWhileRunning_DoesNotChangeTheImage()
    {
        // 261230Cl 変更前
        //static (Crystal C, BetheMethod B) Make()
        //{
        //    var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        //    return (c, new BetheMethod(c));
        //}
        var rot = new Matrix3D();
        //var expected = DynamicalRuns.Stem(Make().B, rot); // 261230Cl 変更前
        var expected = DynamicalRuns.Stem(Si(), rot); // 261230Cl 変更

        //var (crystal, bethe) = Make(); // 261230Cl 変更前
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal(); var bethe = new BetheMethod(crystal); // 261230Cl 変更
        bool edited = false;
        var actual = DynamicalRuns.Stem(bethe, rot, afterStart: () =>
        {
            foreach (var a in crystal.Atoms)
                a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.03, 0, new double[6], new double[6], crystal.CellValue);
            crystal.NotifyStructureChanged();
            edited = true;
        });
        Assert.True(edited);
        double scale = expected.Max(Math.Abs), worst = expected.Zip(actual, (x, y) => Math.Abs(x - y)).Max() / scale;
        output.WriteLine($"最大の相対差 {worst:e2}");
        Assert.True(worst < 1e-10, $"計算中の編集が像に混ざった ({worst:e2})");
    }

    private static BetheMethod Si() => new(ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal());

    private static double WorstRelative(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max() / a.Max(Math.Abs);

    /// <summary>研究用の環境変数は受理のときに 1 度だけ読む: 開始の後に変えても像は変わらず、開始の前に変えた値は像にも記録にも入る</summary>
    [Fact]
    public void ResearchEnvironment_IsReadOnceAtStart_AndRecorded()
    {
        const string name = "RECIPRO_STEM_TDS_ZPHASE";
        var old = Environment.GetEnvironmentVariable(name);
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.005); // 傾けると深さの位相が効く
        try
        {
            Environment.SetEnvironmentVariable(name, null);
            var b = Si(); var expected = DynamicalRuns.Stem(b, rot);
            Assert.Empty(b.ResultStem.Run.Conditions.NotDefault);
            Assert.DoesNotContain(b.ResultStem.Run.Conditions.Environment, e => e.StartsWith(name));
            Assert.Equal("", b.ResultStem.Run.ShortText);

            b = Si(); var changedAfter = DynamicalRuns.Stem(b, rot, afterStart: () => Environment.SetEnvironmentVariable(name, "0"));
            Assert.True(WorstRelative(expected, changedAfter) < 1e-10, "開始の後に変えた環境変数が効いた");
            Assert.Empty(b.ResultStem.Run.Conditions.NotDefault);

            b = Si(); var changedBefore = DynamicalRuns.Stem(b, rot); // 今は "0"
            output.WriteLine($"旧式との差 {WorstRelative(expected, changedBefore):e2}");
            Assert.True(WorstRelative(expected, changedBefore) > 1e-4, "開始の前に変えた環境変数が効いていない");
            Assert.Equal([$"{name}=0"], b.ResultStem.Run.Conditions.NotDefault);
            Assert.Contains($"{name}=0", b.ResultStem.Run.Conditions.Environment);
            Assert.Equal($"Not default: {name}=0", b.ResultStem.Run.ShortText);
        }
        finally { Environment.SetEnvironmentVariable(name, old); }
    }

    /// <summary>記録は受理した時点の模型 (計算中にイオン模型を切り替えても変わらない) と、実際に使ったビームを持つ</summary>
    [Fact]
    public void Run_RecordsTheAcceptedModelsAndTheActualBeams()
    {
        var old = BetheMethod.ElasticIonModel;
        try
        {
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal(); var b = new BetheMethod(c);
            DynamicalRuns.Stem(b, new Matrix3D(), afterStart: () => BetheMethod.ElasticIonModel = ElasticIonModel.IonFull);
            var run = b.ResultStem.Run;
            output.WriteLine(run.DetailText); output.WriteLine(run.AsciiText);
            Assert.Empty(run.Conditions.NotDefault);
            Assert.Equal((200.0, 50, "STEM"), (run.Conditions.VoltageKv, run.Conditions.RequestedBeams, run.Conditions.Method));
            Assert.Equal(b.StemBeams.Length, run.BeamCount);
            Assert.Equal(b.ResultStem.Basis.BeamCount, run.BeamCount);
            Assert.DoesNotContain('\n', run.AsciiText);
            Assert.All(run.AsciiText, c => Assert.InRange(c, ' ', '~'));
            Assert.Equal(@"SiO2 \u77f3\u82f1; 200 kV", RunConditions.ToAscii(["SiO2 石英", "200 kV"])); // 270102Cl 追加: ASCII でない文字も読み戻せる

            DynamicalRuns.Stem(b, new Matrix3D()); // 今は IonFull だが、イオンの因子を割り当てた原子が無いので値は既定と同じ
            Assert.Empty(b.ResultStem.Run.Conditions.NotDefault);
            Assert.Contains("elastic ion model IonFull", b.ResultStem.Run.Conditions.Models);
            c.Atoms[0].SubNumberElectron = 1; c.NotifyStructureChanged();
            DynamicalRuns.Stem(b, new Matrix3D());
            Assert.Equal(["ionic scattering factors (without the monopole term: the cell is not neutral)"], b.ResultStem.Run.Conditions.NotDefault);
            Assert.Equal(run.BeamListId, b.ResultStem.Run.BeamListId);
            Assert.NotEqual(run.Conditions.StructureId, b.ResultStem.Run.Conditions.StructureId); // イオンの割り当てが効くときは識別値にも入る
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            DynamicalRuns.Stem(b, new Matrix3D());
            Assert.Equal(run.Conditions.StructureId, b.ResultStem.Run.Conditions.StructureId);
        }
        finally { BetheMethod.ElasticIonModel = old; }
    }

    /// <summary>引数で指定した基底の選びと TDS の核も、TIFF・マクロに出す全文に入る (環境変数が逆の値でも、実際に使った値を書く)。状態の欄の句は StemBasisSummary が出すので重ねない</summary>
    [Fact]
    public void BasisAndKernelArguments_AreRecordedAsUsed()
    {
        const string name = "RECIPRO_STEM_TDS_NONLOCAL";
        var old = Environment.GetEnvironmentVariable(name);
        try
        {
            Environment.SetEnvironmentVariable(name, null);
            var b = Si(); DynamicalRuns.Stem(b, new Matrix3D());
            Assert.Contains("beam selection by importance, TDS kernel local", b.ResultStem.Run.AsciiText);
            Assert.Contains("not default: none", b.ResultStem.Run.AsciiText);
            Assert.Contains("calculated thicknesses 30 nm", b.ResultStem.Run.AsciiText);
            DynamicalRuns.Stem(b, new Matrix3D(), holzBothSides: false, tdsKernel: StemTdsKernel.Midpoint);
            var run = b.ResultStem.Run; output.WriteLine(run.DetailText);
            Assert.Contains("beam selection HOLZ one side, TDS kernel midpoint", run.AsciiText);
            Assert.Contains("not default: HOLZ one side, TDS kernel: midpoint", run.AsciiText);
            Assert.Equal("", run.ShortText);
            Assert.Contains(", HOLZ one side", b.ResultStem.Basis.ShortText);
            Environment.SetEnvironmentVariable(name, "1");
            DynamicalRuns.Stem(b, new Matrix3D(), tdsKernel: StemTdsKernel.Local);
            Assert.Contains("TDS kernel local", b.ResultStem.Run.AsciiText);
            Assert.Contains("not default: none", b.ResultStem.Run.AsciiText);
        }
        finally { Environment.SetEnvironmentVariable(name, old); }
    }

    /// <summary>入射の方向も受理のときに写す (呼び出し側が方向の成分を書き換えても像は変わらない)</summary>
    [Fact]
    public void EditingTheDirectionsWhileRunning_DoesNotChangeTheImage()
    {
        var expected = DynamicalRuns.Stem(Si(), new Matrix3D());
        var dirs = DynamicalRuns.Grid(3, 0.010);
        var actual = DynamicalRuns.Stem(Si(), new Matrix3D(), directions: dirs, afterStart: () => { foreach (var d in dirs) d.X += 0.003; });
        Assert.True(WorstRelative(expected, actual) < 1e-10);
    }

    /// <summary>取り消した計算は、前の結果も前の記録も替えない (前の像に新しい条件が付かない)</summary>
    [Fact]
    public void CancelledRun_KeepsThePreviousResultAndRecord()
    {
        var b = Si(); DynamicalRuns.Stem(b, new Matrix3D());
        var before = b.ResultStem;
        bool cancelled = false;
        b.StemCompleted += (_, e) => cancelled = e.Cancelled;
        DynamicalRuns.Stem(b, new Matrix3D(), kV: 300, n: 80, afterStart: b.CancelSTEM);
        Assert.True(cancelled, "取消が間に合わなかった");
        Assert.Same(before, b.ResultStem);
        Assert.Equal(200.0, b.ResultStem.Run.Conditions.VoltageKv);
    }

    /// <summary>構造の識別値: 同じ構造で同じ、B を変えると変わる。HRTEM も像と一緒に記録を公開する</summary>
    [Fact]
    public void Hrtem_RecordsConditions_AndTheStructureIdFollowsTheStructure()
    {
        static RunInfo Run(BetheMethod b) { b.GetHRTEMImage(50, 200, new Matrix3D(), (0.02, 0, 0), new System.Drawing.Size(4, 4), 0.05, 1e6, 0.0001, 3, [10.0], [-40.0]); return b.HrtemRunInfo; }
        Assert.Null(Si().HrtemRunInfo);
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal(); var b = new BetheMethod(c);
        var first = Run(b); output.WriteLine(first.DetailText);
        Assert.Equal(b.Beams.Length, first.BeamCount);
        Assert.Contains("objective aperture 20 mrad, shift 0, 0 mrad", first.Conditions.Parameters);
        Assert.Equal(first.Conditions.StructureId, Run(Si()).Conditions.StructureId);
        c.Atoms[0].Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.03, 0, new double[6], new double[6], c.CellValue);
        c.NotifyStructureChanged();
        Assert.NotEqual(first.Conditions.StructureId, Run(b).Conditions.StructureId);
    }
}
