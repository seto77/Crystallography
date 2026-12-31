using Xunit;

namespace Crystallography.Tests;

/// <summary>261231Cl 追加: 歳差 (電子) の方位の数の目安と、方位の数による強度の比較。</summary>
[Collection("Bethe global settings")]
public class PrecessionStepTests
{
    [Theory]
    [InlineData(0.05, 50, 432)] // 画面の既定: 400 → 36 の倍数に切り上げ
    [InlineData(0.0175, 20, 72)]
    [InlineData(0.01, 10, 36)]
    [InlineData(0, 0, 36)]
    [InlineData(0.05, 135, 1080)]
    [InlineData(0.5, 10000, 1080)]
    [InlineData(0.0175, 90, 252)] // ちょうど 36 の倍数。丸めで 1 段多くならない
    [InlineData(0.035, 90, 504)]
    [InlineData(0.0175, 90.1, 288)]
    public void RecommendedNumberIsAMultipleOf36(double semiangle, double thickness, int expected)
        => Assert.Equal(expected, BetheMethod.RecommendedPrecessionSteps(semiangle, thickness));

    /// <summary>1 回の計算から間引いた強度は、その方位の数で別に計算した強度と同じ。写しで計算するので、元の BetheMethod の結果は変わらない。</summary>
    [Fact]
    public void ThinnedDirectionsEqualSeparateCalculations()
    {
        var (si, rot) = BetheEigenReuseTests.TiltedSi();
        var shown = si.Bethe.GetPrecessionElectronDiffraction(40, 200, rot, 30, 0.03, 36);
        var rows = si.Bethe.CreateDetached().ComparePrecessionSteps(40, 200, rot, 30, 0.03, 48);
        Assert.Same(shown, si.Bethe.Beams);
        Assert.Equal(36, si.Bethe.BeamsPED.Length);

        Assert.DoesNotContain(rows, r => r.Index == (0, 0, 0));
        Assert.True(rows.Zip(rows.Skip(1)).All(p => p.First.Full >= p.Second.Full));
        foreach (var (steps, value) in new (int, Func<((int, int, int) Index, double Quarter, double Half, double Full), double>)[] { (12, r => r.Quarter), (24, r => r.Half), (48, r => r.Full) })
        {
            var separate = new BetheMethod(new Crystal(si)).GetPrecessionElectronDiffraction(40, 200, rot, 30, 0.03, steps).ToDictionary(b => b.Index, b => b.Psi.Magnitude * b.Psi.Magnitude);
            Assert.True(separate.Count - 1 <= rows.Length);
            foreach (var r in rows) // 間引いた方位に一度も現れない反射は 0
                Assert.Equal(separate.GetValueOrDefault(r.Index), value(r), 1e-13);
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => si.Bethe.CreateDetached().ComparePrecessionSteps(40, 200, rot, 30, 0.03, 50));
    }

    /// <summary>270101Cl 追加: 固有解を残さない計算 (大きいとき・比較の画面) も、残す計算と同じ強度。手放した後の計算も同じ</summary>
    [Fact]
    public void ResultDoesNotDependOnKeepingEigenvectors()
    {
        var (si, rot) = BetheEigenReuseTests.TiltedSi();
        double[] Run(BetheMethod b, double thickness) => [.. b.GetPrecessionElectronDiffraction(40, 200, rot, thickness, 0.03, 36).OrderBy(x => x.Index).Select(x => x.Psi.Magnitude * x.Psi.Magnitude)];
        void Same(double[] a, double[] b) { Assert.Equal(a.Length, b.Length); foreach (var (x, y) in a.Zip(b)) Assert.Equal(x, y, 1e-13); }
        var kept = new BetheMethod(new Crystal(si));
        var light = new BetheMethod(new Crystal(si)) { PedEigenMemoryShare = 0 };
        foreach (var thickness in new[] { 30.0, 55.0 }) // 2 つ目の厚さは、残していれば固有解の使い回し
            Same(Run(kept, thickness), Run(light, thickness));
        Assert.All(kept.EigenVectorsPED, Assert.NotNull);
        Assert.All(light.EigenVectorsPED, Assert.Null);
        var before = Run(kept, 55);
        kept.ReleasePrecessionEigen();
        Assert.Null(kept.EigenVectorsPED);
        Same(before, Run(kept, 55));
    }

    /// <summary>270101Cl 追加: 写しを作った後に全体の設定 (異方性の原子の吸収の形) を変えても、写しは作ったときの設定で計算する</summary>
    [Fact]
    public void DetachedCopyKeepsTheAnisotropicAbsorption()
    {
        var saved = BetheMethod.AnisotropicAbsorption;
        try
        {
            var crystal = TensorAbsorptionTests.MakeAniso();
            double[] Run(BetheMethod b) => [.. b.ComparePrecessionSteps(24, 20, Matrix3D.IdentityMatrix, 30, 0.04, 8).OrderBy(r => r.Index).Select(r => r.Full)];
            BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.Tensor;
            var expected = Run(crystal.Bethe.CreateDetached());
            var detached = crystal.Bethe.CreateDetached();
            BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB;
            var other = Run(crystal.Bethe.CreateDetached());
            Assert.True(expected.Zip(other, (a, b) => Math.Abs(a - b)).Max() > 1e-5); // 設定で値が変わる条件
            foreach (var (a, b) in expected.Zip(Run(detached))) Assert.Equal(a, b, 1e-12);
        }
        finally { BetheMethod.AnisotropicAbsorption = saved; }
    }

    /// <summary>目安の数 (25 mrad・50 nm で 216) は、4 倍の 864 方位と 0.5 % 以内。36 方位では 5 % を超えて違う。</summary>
    [Fact]
    public void RecommendedNumberConverges()
    {
        var (si, rot) = BetheEigenReuseTests.TiltedSi();
        double Difference(int steps)
        {
            var rows = si.Bethe.CreateDetached().ComparePrecessionSteps(60, 200, rot, 50, 0.025, 4 * steps);
            return rows.Sum(r => Math.Abs(r.Quarter - r.Full)) / rows.Sum(r => r.Full);
        }
        Assert.Equal(216, BetheMethod.RecommendedPrecessionSteps(0.025, 50));
        Assert.True(Difference(216) < 0.005);
        Assert.True(Difference(36) > 0.05);
    }
}
