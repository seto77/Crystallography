using System.ComponentModel;
using System.Drawing;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: null 許容の作業で見つけた不具合の疑いのうち、優先度 低の直しを確かめる
/// (.project-guidance/reports/nullable_261217/bug_suspects.md)。N2-18/48・N2-28・N2-29・N2-33・N2-47、N1-25・N1-26・N1-27・N1-44・N1-45。
/// BetheMethod の計算を含むので、全体の設定を触る試験と同じ Collection で並列に走らせない</summary>
[Collection("Bethe global settings")]
public class NullSuspectFixLowTests
{
    private static Crystal GaAs() => ConvertCrystalData.ConvertFromCifText(CbedSymmetryTests.GaAsCif).ToCrystal();

    #region 小さな型
    /// <summary>N2-28: CompareTo(null) は 1 (null より大きい、IComparable の約束)。以前は NRE</summary>
    [Fact]
    public void CompareToNull_IsGreater()
    {
        Assert.Equal(1, new Vector3D(1, 2, 3).CompareTo(null));
        Assert.Equal(1, new PeakFunction().CompareTo(null));
        Assert.Equal(1, new PointD(1, 2).CompareTo((object)null));
        Assert.True(new PointD(1, 2).CompareTo((object)new PointD(1, 3)) < 0); // 対照: 値どうしは今までどおり
    }

    /// <summary>N2-29: 組み合わせの列挙は null の要素を含んでもよい (以前は NRE)</summary>
    [Fact]
    public void Combination_WithNullElement_IsEnumerated()
    {
        var pairs = Statistics.Combination.GetElements(new string[] { "a", null, "b" }, 2).ToList();
        Assert.Equal(3, pairs.Count);
        Assert.Contains(pairs, p => p[0] == null && p[1] == "b");
    }

    /// <summary>N2-33: 節点の無い Spline の値は 0 (係数の無いときと同じ。以前は NRE)</summary>
    [Fact]
    public void SplineWithoutKnots_IsZero() => Assert.Equal(0, new Spline(null, new double[8]).GetValue(1));

    /// <summary>N2-18・N2-48: 剛性の配列の無い結晶の剛性の行列は 0 (既定の値と同じ。以前は NRE)</summary>
    [Fact]
    public void ElasticStiffness_WithoutArray_IsZero()
    {
        var c = GaAs();
        c.ElasticStiffnessArray = null;
        Assert.All(c.ElasticStiffness.Cast<double>(), v => Assert.Equal(0, v));
    }

    /// <summary>N2-47・N2-109: 原子番号 0 の分子 (組成式なし) に後から価数を入れたものとは組み合わせない (空文字列)。以前は ArgumentNullException。
    /// 空として続けると相手の係数が残りの元素に付く ("Mg2") ので、陽イオン・陰イオンのどちらが欠けても空</summary>
    [Fact]
    public void CombineWithMoleculeWithoutFormula_IsEmpty()
    {
        var anion = new Molecule(0) { Valence = -1 };
        var cation = new Molecule(0) { Valence = 2 };
        Assert.Null(anion.Formula);
        Assert.Equal("", Molecule.CombineCationAndAnion(new Molecule(12, 2), anion));
        Assert.Equal("", Molecule.CombineCationAndAnion(cation, new Molecule(17, -1)));
        Assert.Equal("MgCl2", Molecule.CombineCationAndAnion(new Molecule(12, 2), new Molecule(17, -1))); // 対照
    }

    /// <summary>N1-27: 出所が片方だけの照会結果も説明を作れる (以前は形の出所だけがあると NRE)</summary>
    [Fact]
    public void IonizationInfo_WithOnlyShapeSource_IsDescribed()
    {
        var info = new IonizationChannelInfo
        {
            Channel = new IonizationChannelSpec(22, IonizationShell.K),
            Status = IonizationAvailability.Available,
            ShapeSource = new IonizationDataProvenance("shape-model", "v1", ""),
        };
        var text = info.ToDescription();
        Assert.Contains("F(s): shape-model v1", text);
        Assert.DoesNotContain("σ:", text);
    }
    #endregion

    #region BetheMethod
    /// <summary>N1-25: Q・P だけで作った Beam も表示でき (デバッガ)、逆格子ベクトルを使う計算は InvalidOperationException (以前は NRE)</summary>
    [Fact]
    public void BeamWithoutVector_IsShownAndRefused()
    {
        var b = new BetheMethod.Beam(1.5, 2.5);
        Assert.Contains($"Q={b.Q}", b.ToString()); // 表示と同じ書式 (小数点の記号は地域の設定に従う)
        Assert.Throws<InvalidOperationException>(() => b.Rating);
        Assert.Throws<InvalidOperationException>(() => b.ConvertToVector3D());
        Assert.Throws<InvalidOperationException>(() => -b);
    }

    /// <summary>N1-26: HRTEM の厚さが空なら ArgumentException (以前は Beams の無いまま記録を作り NRE)</summary>
    [Fact]
    public void Hrtem_WithoutThickness_Throws()
    {
        var bethe = new BetheMethod(GaAs());
        Assert.Throws<ArgumentException>(() => bethe.GetHRTEMImage(16, 200, new Matrix3D(), (double.PositiveInfinity, 0, 0), new Size(2, 2), 0.01, 0, 0, 0, [], [0.0]));
    }

    /// <summary>N1-44: STEM の計算する方向 (円の中) の null は、受理のときに ArgumentException (以前は背景の計算の中で NRE)</summary>
    [Fact]
    public void Stem_WithNullDirectionInsideTheDisk_Throws()
    {
        var bethe = new BetheMethod(GaAs());
        var dirs = new Vector3DBase[9]; // 3 × 3 の格子の全部が null (四隅も円の中)
        Assert.Throws<ArgumentException>(() => bethe.RunSTEM(16, 200, 0, 0, 1, new Size(2, 2), 0.01, 0, new Matrix3D(), [1.0], [0.0], dirs, 0.01, 0.05, 0.1));
    }

    /// <summary>N1-44: 円の外の方向は計算しないので null でよい (5 × 5 の四隅だけ null の格子は受け付けて計算する)</summary>
    [Fact]
    public void Stem_WithNullDirectionOutsideTheDisk_Runs()
    {
        var bethe = new BetheMethod(GaAs());
        const int div = 5;
        double sin = Math.Sin(0.01), radius = div / 2.0;
        var dirs = new Vector3DBase[div * div];
        for (int h = 0; h < div; h++)
            for (int w = 0; w < div; w++)
            {
                double x = w - radius + 0.5, y = h - radius + 0.5;
                if (x * x + y * y > radius * radius) continue; // 円の外は null のまま
                double sx = x / (radius - 0.5) * sin, sy = -y / (radius - 0.5) * sin;
                dirs[h * div + w] = new Vector3DBase(sx, sy, -Math.Sqrt(1 - sx * sx - sy * sy));
            }
        Assert.Contains(null, dirs);
        // N2-115: 完了の通知は同期コンテキストを外して受け (DynamicalRuns.Wait と同じ)、待ちが切れたら計算を止める
        using var done = new ManualResetEventSlim();
        Exception error = null;
        void Completed(object s, RunWorkerCompletedEventArgs e) { error = e.Error; done.Set(); }
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        bethe.StemCompleted += Completed;
        try
        {
            bethe.RunSTEM(8, 200, 0, 0, 1, new Size(2, 2), 0.05, 0, new Matrix3D(), [1.0], [0.0], dirs, 0.01, 0.03, 0.06, thread: 2);
            if (!done.Wait(TimeSpan.FromMinutes(5))) { bethe.CancelSTEM(); Assert.Fail("STEM did not finish"); }
        }
        finally { bethe.StemCompleted -= Completed; SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Null(error);
        Assert.NotNull(bethe.ResultStem);
    }

    /// <summary>N1-45: 公開の PED の固有ベクトルの要素を外から消しても、次の計算は作り直して新しいインスタンスと同じ結果 (以前は NRE)</summary>
    [Fact]
    public void Ped_AfterEigenVectorRemovedOutside_MatchesFreshInstance()
    {
        var (crystal, rotation) = BetheEigenReuseTests.TiltedSi();
        var bethe = new BetheMethod(crystal);
        bethe.GetPrecessionElectronDiffraction(32, 200, rotation, 35, 0.015, 4);
        var k = Array.FindIndex(bethe.EigenVectorsPED, v => v != null);
        Assert.True(k >= 0);
        bethe.EigenVectorsPED[k] = null;
        var actual = BetheEigenReuseTests.Amplitudes(bethe.GetPrecessionElectronDiffraction(32, 200, rotation, 35, 0.015, 4));
        var expected = BetheEigenReuseTests.Amplitudes(new BetheMethod(crystal).GetPrecessionElectronDiffraction(32, 200, rotation, 35, 0.015, 4));
        BetheEigenReuseTests.AssertSameAmplitudes(expected, actual, "PED after an eigenvector was removed");

        // N2-110: 固有値と固有ベクトルを両方消したとき (反射の無い方位と同じ形になる) も作り直す (以前は振幅が欠けて NumericFailureException)
        bethe.EigenValuesPED[k] = null; bethe.EigenVectorsPED[k] = null;
        actual = BetheEigenReuseTests.Amplitudes(bethe.GetPrecessionElectronDiffraction(32, 200, rotation, 35, 0.015, 4));
        BetheEigenReuseTests.AssertSameAmplitudes(expected, actual, "PED after both eigen arrays were removed");

        // N2-116: 方位の反射の列 (公開の BeamsPED[k]) を消したときも作り直す (以前は NRE)
        bethe.BeamsPED[k] = null;
        actual = BetheEigenReuseTests.Amplitudes(bethe.GetPrecessionElectronDiffraction(32, 200, rotation, 35, 0.015, 4));
        BetheEigenReuseTests.AssertSameAmplitudes(expected, actual, "PED after the beams of a direction were removed");
    }
    #endregion
}
