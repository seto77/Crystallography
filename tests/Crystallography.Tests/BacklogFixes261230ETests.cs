using System.Drawing;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using Xunit;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix;

namespace Crystallography.Tests;

/// <summary>261230Cl 追加: 積み残しの小さな修正 (共有ライブラリ) の試験。三斜晶の格子の精密化 (I95・I504)、像の原点 (I88)、言語名の照合 (I44)、寸法の検査 (I77・I81)</summary>
public class BacklogFixes261230ETests
{
    #region 三斜晶の格子の精密化
    /// <summary>変更前の式 (重みを点数 × 点数の対角行列にする) による格子定数・体積と誤差。値の比較の相手。誤差の伝播の式は製品と同じ</summary>
    private static (double[] C, MathNet.Numerics.LinearAlgebra.Matrix<double> Covariance) OldNormalEquation(Plane[] plane)
    {
        var mQ = new DenseMatrix(plane.Length, 6); var mA = new DenseMatrix(plane.Length, 1); var mW = new DenseMatrix(plane.Length, plane.Length);
        for (int i = 0; i < plane.Length; i++)
        {
            double h = plane[i].h, k = plane[i].k, l = plane[i].l;
            mQ[i, 0] = h * h; mQ[i, 1] = k * k; mQ[i, 2] = l * l; mQ[i, 3] = k * l; mQ[i, 4] = l * h; mQ[i, 5] = h * k;
            mA[i, 0] = 1 / plane[i].dObs / plane[i].dObs;
            mW[i, i] = plane[i].Weight;
        }
        var mC = (mQ.Transpose() * mW * mQ).Inverse() * mQ.Transpose() * mW * mA;
        var dev = mA - mQ * mC;
        double sum = 0;
        for (int i = 0; i < plane.Length; i++) sum += dev[i, 0] * dev[i, 0] * plane[i].Weight;
        for (int i = 0; i < plane.Length; i++) mW[i, i] = plane[i].Weight * (plane.Length - 6) / sum;
        return (mC.Column(0).ToArray(), (mQ.Transpose() * mW * mQ).Inverse());
    }

    /// <summary>逆格子の計量 (1/d² = A h² + B k² + C l² + U kl + V lh + W hk の係数) から a・b・c・α・β・γ・V を求める</summary>
    private static double[] Cell(double[] c)
    {
        double A = c[0], B = c[1], C = c[2], U = c[3], V = c[4], W = c[5];
        double v = Math.Sqrt(4 * A * B * C - A * U * U - B * V * V - C * W * W + U * V * W) / 2;
        double h = 4 * B * C - U * U, k = 4 * C * A - V * V, l = 4 * A * B - W * W;
        return [Math.Sqrt(h) / v / 2, Math.Sqrt(k) / v / 2, Math.Sqrt(l) / v / 2,
            Math.Acos((V * W - 2 * A * U) / Math.Sqrt(k * l)), Math.Acos((W * U - 2 * B * V) / Math.Sqrt(l * h)), Math.Acos((U * V - 2 * C * W) / Math.Sqrt(h * k)), 1 / v];
    }

    /// <summary>I95・I504: N×N の重みの行列をやめても、格子定数と誤差は変更前の式と丸めの範囲で同じ</summary>
    [Fact]
    public void Triclinic_MatchesTheOldNormalEquation()
    {
        double[] metric = [3.1, 2.3, 1.7, 0.31, -0.42, 0.55];
        var random = new Random(261230);
        var planes = new List<Plane>();
        for (int h = -2; h <= 2; h++)
            for (int k = -2; k <= 2; k++)
                for (int l = 1; l <= 2; l++)
                {
                    double q = metric[0] * h * h + metric[1] * k * k + metric[2] * l * l + metric[3] * k * l + metric[4] * l * h + metric[5] * h * k;
                    planes.Add(new Plane { h = h, k = k, l = l, dObs = (1 + 2e-4 * (random.NextDouble() - 0.5)) / Math.Sqrt(q), Weight = 0.5 + 4 * random.NextDouble() });
                }
        var actual = CrystalGeometry.GetErrorTriclinic([.. planes]);
        var (c, cov) = OldNormalEquation([.. planes]);
        var cell = Cell(c);
        for (int i = 0; i < 7; i++)
        {
            Assert.InRange(actual[i] / cell[i], 1 - 1e-11, 1 + 1e-11);
            // 誤差 σ = √(gᵀ·cov·g)。勾配 g は数値微分 (中央差分) で求め、製品の解析的な式とは独立に確かめる
            var g = new DenseVector(6);
            for (int j = 0; j < 6; j++)
            {
                const double step = 1e-5;
                double[] plus = [.. c], minus = [.. c]; plus[j] += step; minus[j] -= step;
                g[j] = (Cell(plus)[i] - Cell(minus)[i]) / (2 * step);
            }
            var sigma = Math.Sqrt(g.DotProduct(cov * g));
            Assert.True(sigma > 0);
            Assert.InRange(actual[i + 7] / sigma, 1 - 1e-6, 1 + 1e-6);
        }
    }

    /// <summary>I95・I504: 残差の和が 0 (すべての面間隔が格子とちょうど合う) のとき、誤差は 0 (以前は 0 で割って NaN)。
    /// 1/d² が整数 (25・36・64) で、正規方程式の LU 分解に丸めが入らない重みを選んである</summary>
    [Fact]
    public void Triclinic_ExactFitGivesZeroErrors()
    {
        (int H, int K, int L, double InverseD, double Weight)[] list = [(1, 0, 0, 5, 8), (0, 1, 0, 5, 12), (0, 0, 1, 5, 12), (0, 1, 1, 8, 0.5), (0, 1, -1, 6, 0.5), (1, 0, 1, 8, 2), (1, 0, -1, 6, 2), (1, 1, 0, 8, 2), (1, -1, 0, 6, 2)];
        Plane[] planes = [.. list.Select(e => new Plane { h = e.H, k = e.K, l = e.L, dObs = 1 / e.InverseD, Weight = e.Weight })];
        var (c, cov) = OldNormalEquation(planes);
        Assert.Equal(new double[] { 25, 25, 25, 14, 14, 14 }, c);
        Assert.True(double.IsNaN(cov[0, 0]), "変更前の式では NaN になる条件で確かめる");

        var actual = CrystalGeometry.GetErrorTriclinic(planes);
        Assert.All(actual[..7], x => Assert.True(double.IsFinite(x) && x > 0));
        Assert.All(actual[7..], x => Assert.Equal(0.0, x));
    }
    #endregion

    #region 像の原点
    /// <summary>I88: HRTEM の像は引数の方位だけで決まる (結晶の今の方位が違っても同じ像)</summary>
    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void Hrtem_OriginFollowsTheRotationArgument(bool quasi)
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        double[] image()
        {
            var bethe = new BetheMethod(crystal);
            bethe.GetHRTEMImage(50, 200, rot, (double.PositiveInfinity, 0, 0), new Size(9, 7), 0.027, 0.6e6, 0.0001, 3, [20], [-30], quasi, native: false);
            return bethe.ResultHRTEM.Image[0][0];
        }
        var expected = image(); // 結晶の方位 = 引数の方位 (製品の呼び出し方)
        Assert.True(expected.Max() - expected.Min() > 1e-3 * expected.Max(), "原点がずれれば値が変わる像で確かめる");
        crystal.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), 0.3) * rot;
        AssertSame(expected, image());
    }

    /// <summary>I88: ポテンシャル像も、方位を渡せばその方位で原点が決まる。省略すると従来どおり結晶の今の方位</summary>
    [Fact]
    public void PotentialImage_OriginFollowsTheRotationArgument()
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var bethe = new BetheMethod(crystal);
        var beams = bethe.GetDifractedBeamAmpriltudes(50, 200, rot, 20);
        double[] image(Matrix3D rotation) => bethe.GetPotentialImage(beams, new Size(9, 7), 0.027, phase: false, rot: rotation)[0];
        var expected = image(null);
        AssertSame(expected, image(rot));
        crystal.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), 0.3) * rot;
        AssertSame(expected, image(rot));
        Assert.True(expected.Zip(image(null), (a, b) => Math.Abs(a - b)).Max() > 1e-3 * expected.Max(Math.Abs), "省略すると結晶の今の方位");
    }

    private static void AssertSame(double[] expected, double[] actual)
    {
        Assert.Equal(expected.Length, actual.Length);
        double tolerance = 1e-10 * expected.Max(Math.Abs);
        for (int i = 0; i < expected.Length; i++)
            Assert.True(Math.Abs(expected[i] - actual[i]) <= tolerance, $"画素 {i}: {expected[i]:r} {actual[i]:r}");
    }
    #endregion

    #region 言語名の照合
    /// <summary>I44: 正しい言語名の判定は前と同じ</summary>
    [Theory]
    [InlineData("en", "en")]
    [InlineData("en-US", "en")]
    [InlineData("ja", "ja")]
    [InlineData("ja-JP", "ja")]
    [InlineData("JA-jp", "ja")]
    [InlineData("de-AT", "de")]
    [InlineData("fr-CA", "fr")]
    [InlineData("es-MX", "es")]
    [InlineData("pt-BR", "pt")]
    [InlineData("it-CH", "it")]
    [InlineData("ru-RU", "ru")]
    [InlineData("ko-KR", "ko")]
    [InlineData("zh-Hans", "zh-Hans")]
    [InlineData("zh-Hans-CN", "zh-Hans")]
    [InlineData("zh-Hant", "zh-Hant")]
    [InlineData("zh-Hant-TW", "zh-Hant")]
    [InlineData("", "en")]
    [InlineData("sv-SE", "en")]
    public void SupportedCultures_KeepsProperNames(string name, string expected) => Assert.Equal(expected, SupportedCultures.Resolve(name).Name);

    /// <summary>I44: 言語名の途中までの一致は採らない (以前は "jafoo" が日本語、コンカニ語 "kok-IN" が韓国語になった)</summary>
    [Theory]
    [InlineData("jafoo")]
    [InlineData("kok-IN")]
    [InlineData("zh-Hansx")]
    public void SupportedCultures_RejectsPartialNames(string name) => Assert.Equal("en", SupportedCultures.Resolve(name).Name);
    #endregion

    #region 寸法の検査 (native を呼ぶ前に断るので、native の DLL が無くても確かめられる)
    /// <summary>I81: 行列指数関数は、正方でない行列と短い配列を断る</summary>
    [Fact]
    public void MatrixExponential_RejectsWrongDimensions()
    {
        Assert.Throws<ArgumentException>(() => NativeWrapper.MatrixExponential(new ComplexMatrix(2, 3)));
        Assert.Throws<ArgumentException>(() => NativeWrapper.MatrixExponential(2, new Complex[3]));
        var shortResult = new Complex[3];
        Assert.Throws<ArgumentException>(() => NativeWrapper.MatrixExponential(2, new Complex[4], ref shortResult));
    }

    /// <summary>I81: HRTEM の像の計算は、反射の数と合わない配列を断る</summary>
    [Fact]
    public void HrtemSolverGrid_RejectsWrongDimensions()
    {
        Assert.Throws<ArgumentException>(() => NativeWrapper.HRTEM_SolverGrid(new double[4], new double[3], new double[8], 2, 2, 0, 0, 1, 1, true));
        Assert.Throws<ArgumentException>(() => NativeWrapper.HRTEM_SolverGrid(new double[4], new double[4], new double[6], 2, 2, 0, 0, 1, 1, true));
        Assert.Throws<ArgumentException>(() => NativeWrapper.HRTEM_Solver(new double[4], new double[3], new double[8], new double[8], true)); // 261231Cl 追加
        Assert.Throws<ArgumentException>(() => NativeWrapper.HRTEM_Solver(new double[4], new double[4], new double[6], new double[8], true));
    }

    /// <summary>I77: EBSD の単一スライスの合成は、出力の配列や参照テーブルが画素の数より短ければ断る</summary>
    [Fact]
    public void EbsdComposer_RejectsShortRaster()
    {
        var composer = new EbsdPatternComposer();
        Assert.Throws<ArgumentException>(() => composer.ApplySingleSliceModel1(new double[3], 4, new float[4], new float[4]));
        Assert.Throws<ArgumentException>(() => composer.ApplySingleSliceModel2(new double[3], 4, new float[4], new float[4]));
        Assert.Throws<InvalidOperationException>(() => composer.ApplySingleSliceModel0(new double[4], 4, new float[4], new float[4])); // BuildLookupTable の前
    }
    #endregion
}
