using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>270101Cl 新規: 弱い回折波の補正 (着衣の裾) を画面に出すための回帰の試験。本番の設定のまま、小さな Si の計算で、
/// 凍結した値から動いていないことと、軽量・詳細の順に正しくなることを確かめる。
/// 許す差 2e-3 (最大値との比) は、CPU の版の差 (AVX2・AVX-512・bf16。最大 6.7e-4) の 3 倍</summary>
[Collection("Bethe global settings")]
public class WeakBeamCorrectionTests(ITestOutputHelper output)
{
    const double Tolerance = 2e-3;
    static readonly (long, long) Memory = (64L << 30, 32L << 30); // 空きメモリの変動で従来の方式へ戻らないようにする

    static Crystal Si()
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], c.CellValue);
        return c;
    }

    void CheckFrozen(string name, double[] expected, double[] actual)
    {
        output.WriteLine($"{name}: [{string.Join(", ", actual.Select(v => v.ToString("g6", System.Globalization.CultureInfo.InvariantCulture)))}]");
        Assert.Equal(expected.Length, actual.Length);
        double max = expected.Max(Math.Abs), worst = expected.Zip(actual, (a, b) => Math.Abs(a - b)).Max() / max;
        Assert.True(worst <= Tolerance, $"{name}: {worst:g3}");
    }

    /// <summary>1 枚の格子の対角の画素の強度 (深さ 10・50 nm)。詳細と軽量は凍結値、従来は順序の確かめだけ</summary>
    [DressedTailFact]
    public void Ebsd_KeepsFrozenValuesAndImprovesInOrder()
    {
        double[] Run(int n, BetheMethod.EbsdBeamSelectionMethod method, BetheMethod.DressedTailProductionSettings settings = null)
        {
            var ebsd = new EBSD { DressedTailMemoryForTest = Memory };
            using var done = new ManualResetEventSlim();
            EBSD.MasterPatternCompletedEventArgs result = null;
            ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
            var context = SynchronizationContext.Current;
            SynchronizationContext.SetSynchronizationContext(null);
            try
            {
                Assert.True(ebsd.RunMasterPatternBuild(new EBSD.MasterPatternBuildRequest(Si(), n, [20.0], [10.0, 50.0], 8, includeTDSBackground: true, beamSelection: method, dressedTailSettings: settings)));
                Assert.True(done.Wait(TimeSpan.FromMinutes(10)));
            }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.Null(result.Error);
            var m = result.MasterPattern;
            Assert.Equal(method.ToString(), m.BeamSelectionUsed);
            return [.. Enumerable.Range(0, 2).SelectMany(d => { var p = m.GetPlane(MasterPattern.Hemisphere.PositiveZ, 0, d); return Enumerable.Range(0, 4).Select(i => (double)p[i * 8 + i]).Concat([p[3 * 8 + 1], p[2 * 8 + 1]]); })];
        }
        var sw = System.Diagnostics.Stopwatch.StartNew();
        var detailed = Run(300, BetheMethod.EbsdBeamSelectionMethod.DressedTail); output.WriteLine($"{sw.Elapsed.TotalSeconds:f1} s"); sw.Restart();
        var light = Run(32, BetheMethod.EbsdBeamSelectionMethod.DressedTail, BetheMethod.DressedTailLight); output.WriteLine($"{sw.Elapsed.TotalSeconds:f1} s"); sw.Restart();
        var legacy = Run(32, BetheMethod.EbsdBeamSelectionMethod.Legacy); output.WriteLine($"{sw.Elapsed.TotalSeconds:f1} s");
        double Diff(double[] a) => a.Zip(detailed, (x, y) => Math.Abs(x / y - 1)).Max();
        output.WriteLine($"light {Diff(light):p2}, legacy {Diff(legacy):p2}; legacy: {string.Join(", ", legacy.Select(v => v.ToString("g6")))}");
        CheckFrozen("detailed", EbsdDetailed, detailed);
        CheckFrozen("light", EbsdLight, light);
        Assert.True(Diff(light) < 0.05 && Diff(light) < Diff(legacy) / 2);
    }
    static readonly double[] EbsdDetailed = [0.000468937, 0.000449622, 0.000504713, 0.0004611, 0.000319816, 0.00032821, 0.00225476, 0.00163346, 0.00232666, 0.00219268, 0.00108279, 0.00141162];
    static readonly double[] EbsdLight = [0.000465848, 0.000433463, 0.000499543, 0.000457731, 0.000317208, 0.000324658, 0.00222976, 0.00161104, 0.00232109, 0.00215004, 0.00107683, 0.00139808];

    /// <summary>Si [001]・200 kV の CBED (5×5 方向、厚さ 20・60 nm)。透過と強い 4 つの円盤の、中心と斜め内側の画素の強度</summary>
    [DressedTailFact]
    public void Cbed_KeepsFrozenValues()
    {
        var b = new BetheMethod(Si()) { CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail, DressedTailMemoryForTest = Memory };
        var sw = System.Diagnostics.Stopwatch.StartNew();
        var (hkl, psi) = DynamicalRuns.CbedAt(b, Matrix3D.IdentityMatrix, 200, 300, 5, 0.004);
        output.WriteLine($"{sw.Elapsed.TotalSeconds:f1} s, {b.CbedBeamSelectionDetail}");
        Assert.Equal(BetheMethod.CbedBeamSelectionMethod.DressedTail, b.CbedBeamSelectionUsed);
        double I(int t, (int, int, int) g, int px) { var a = psi[(t * hkl.Length + Array.IndexOf(hkl, g)) * 25 + px]; return a.Real * a.Real + a.Imaginary * a.Imaginary; }
        (int, int, int)[] gs = [(0, 0, 0), (2, 2, 0), (-2, 2, 0), (4, 0, 0), (4, 4, 0)];
        CheckFrozen("cbed", Cbed200, [.. from t in new[] { 0, 1 } from g in gs from px in new[] { 12, 6 } select I(t, g, px)]);
    }
    static readonly double[] Cbed200 = [0.420273, 0.313459, 0.0929423, 0.0656627, 0.0929423, 0.00605189, 0.0173356, 0.0207364, 0.00186965, 0.00123489,
        0.635562, 0.225747, 0.0134049, 0.0623007, 0.0134049, 0.0325506, 0.0018493, 0.0238733, 0.000170947, 0.00208369];
}
