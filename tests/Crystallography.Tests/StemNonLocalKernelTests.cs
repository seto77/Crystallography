using System.Drawing;
using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261210Cl 新規 (作者の指示 12-10「速度があまりに遅くなるのは困る」、codex2 第 11 回 §1・§4): STEM の TDS の中点 (非局所) の核を、
/// 検出器の節点についての実数の行列積で作る経路 (<see cref="BetheMethod.FillStemNonLocalUq"/>) が、従来の要素ごとの積分
/// (getU(…, cache: false) の 2 ベクトル版) と丸めの差で一致すること。判定の線は codex2 第 11 回の提案 (核の要素 10⁻¹⁰·|U′₀₀|、像の相対 10⁻⁷ より厳しく)</summary>
[Collection("Bethe global settings")]
public class StemNonLocalKernelTests(ITestOutputHelper output)
{
    private const double KV = 200;

    private static Crystal Si() => ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();

    private static BetheMethod.Beam MakeBeam(Crystal c, (int H, int K, int L) idx) => new(idx, c.MatrixInverseTransposed * idx);

    /// <summary>ZOLZ・FOLZ (±l)・面内の遠いビームを混ぜた基底と、q = 0・ZOLZ・l ≠ 0 の q で、全要素を従来の積分と比べる (2 つの検出器: 85–120 mrad と、
    /// 折れ目 (テールの継ぎ目) で θ が区切られる 20–200 mrad)</summary>
    [Theory]
    [InlineData(0.085, 0.120)]
    [InlineData(0.020, 0.200)]
    public void GemmKernel_MatchesDirectIntegral(double inner, double outer)
    {
        var c = Si();
        var b = new BetheMethod(c);
        (int, int, int)[] idx = [(0, 0, 0), (2, 2, 0), (-2, 2, 0), (4, 0, 0), (1, 1, 1), (-1, 1, -1), (3, 1, 1), (-3, -1, -1), (6, 2, 0), (5, 3, 1), (-5, -3, -1), (8, 0, 0), (4, 4, 0)];
        var beams = idx.Select(x => MakeBeam(c, x)).ToArray();
        var plan = b.CreateStemNonLocalKernelPlan(KV, inner, outer);
        Assert.NotNull(plan);
        int n = beams.Length;
        double scale = b.getU(KV, MakeBeam(c, (0, 0, 0)), MakeBeam(c, (0, 0, 0)), inner, outer, cache: false).Imag.Magnitude; // |U′₀₀|
        Assert.True(scale > 0);
        foreach (var q in new (int, int, int)[] { (0, 0, 0), (2, 2, 0), (-4, 0, 0), (1, 1, 1), (3, -1, 1), (0, 0, 2) })
        {
            var vq = c.MatrixInverseTransposed * q;
            var dest = new Complex[n * n + 3];
            b.FillStemNonLocalUq(plan, beams, q, vq, dest, 3);
            double maxErr = 0, maxVal = 0;
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++)
                {
                    var (ih, ik, il) = beams[i].Index;
                    var bi = new BetheMethod.Beam((q.Item1 + ih, q.Item2 + ik, q.Item3 + il), vq / 2 + beams[i].Vec);
                    var bj = new BetheMethod.Beam(beams[j].Index, beams[j].Vec - vq / 2);
                    var direct = Complex.Conjugate(b.getU(KV, bi, bj, inner, outer, cache: false).Imag); // fillUq の従来の式 (.Imag.Conjugate())
                    maxErr = Math.Max(maxErr, (dest[3 + j * n + i] - direct).Magnitude);
                    maxVal = Math.Max(maxVal, direct.Magnitude);
                }
            output.WriteLine($"{inner * 1e3:f0}–{outer * 1e3:f0} mrad, q {q}: max|行列積 − 積分| = {maxErr / scale:e2}·|U′₀₀| (最大の要素 {maxVal / scale:f4}·|U′₀₀|)");
            Assert.True(maxVal > 1e-3 * scale, "比べる要素が小さすぎる (試験が自明)");
            Assert.True(maxErr <= 1e-12 * scale, $"q {q}: 行列積と従来の積分の差 {maxErr / scale:e2}·|U′₀₀|");
            Assert.True(dest[0] == Complex.Zero && dest[1] == Complex.Zero && dest[2] == Complex.Zero, "書き出しの位置 (destOffset) より前を書き換えた");
        }
    }

    /// <summary>STEM の像 (Si [001]・N50・厚さ 10 nm・40–150 mrad): 中点の核を行列積で作っても、従来の要素ごとの式と TDS の像が丸めの差で同じ</summary>
    [Fact]
    public void StemImage_GemmKernel_MatchesDirectKernel()
    {
        double[] Run(bool direct)
        {
            bool saved = BetheMethod.StemNonLocalKernelDirectForTest;
            try
            {
                BetheMethod.StemNonLocalKernelDirectForTest = direct;
                var crystal = Si();
                var rot = new Matrix3D();
                crystal.RotationMatrix = rot;
                var bethe = new BetheMethod(crystal);
                using var done = new ManualResetEventSlim();
                Exception error = null;
                bethe.StemCompleted += (s, e) => { error = e.Error; done.Set(); };
                var context = SynchronizationContext.Current;
                SynchronizationContext.SetSynchronizationContext(null);
                try
                {
                    // 261230Cl 変更前 (DynamicalRuns.Grid の div = 3 と同じ値)
                    //var sin = Math.Sin(0.010 * 1.05);
                    //var dirs = new Vector3DBase[9];
                    //for (int h = 0; h < 3; h++)
                    //    for (int w = 0; w < 3; w++)
                    //    {
                    //        double x = (w - 1.0) / 1.0 * sin, y = -(h - 1.0) / 1.0 * sin;
                    //        dirs[h * 3 + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
                    //    }
                    var dirs = DynamicalRuns.Grid(3, Math.Sin(0.010 * 1.05)); // 261230Cl 変更
                    bethe.RunSTEM(50, KV, 5e5, 3, 2.0, new Size(2, 2), 0.1, 0, rot, [10.0], [0.0], dirs, 0.010, 0.040, 0.150,
                        holzBothSides: false, tdsKernel: StemTdsKernel.Midpoint);
                }
                finally { SynchronizationContext.SetSynchronizationContext(context); }
                Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "STEM が終わらない");
                Assert.True(error is null, error?.ToString());
                return bethe.ResultStem.ImageTDS.Planes[0][0];
            }
            finally { BetheMethod.StemNonLocalKernelDirectForTest = saved; }
        }
        var direct = Run(true);
        var gemm = Run(false);
        double diff = 0, scale = 0;
        for (int i = 0; i < direct.Length; i++)
        {
            diff = Math.Max(diff, Math.Abs(direct[i] - gemm[i]));
            scale = Math.Max(scale, Math.Abs(direct[i]));
        }
        output.WriteLine($"TDS: 従来の式 平均 {direct.Average():e6}、行列積 平均 {gemm.Average():e6}、最大の相対差 {diff / scale:e2}");
        Assert.True(scale > 0);
        Assert.True(diff <= 1e-10 * scale, $"行列積の核と従来の核で TDS の像が違う (相対 {diff / scale:e2})");
    }

    /// <summary>異方性の原子変位を持つ原子があれば、行列積の準備は作らない (null = 従来の要素ごとの式へ戻る)</summary>
    [Fact]
    public void AnisotropicAtoms_FallBackToTheDirectKernel()
    {
        const double a = 0.54309;
        var cell = (a, a, a, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupHMStr == "Fd-3m(1)");
        var dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0.005, 0, [0.005, 0.005, 0.005, 0, 0, 0], new double[6], cell);
        var atoms = new[] { new Atoms("Si1", 14, 0, 0, null, sym, new Vector3DBase(0, 0, 0), new Vector3DBase(0, 0, 0), 1.0, 0, dsf) };
        var c = new Crystal(cell, null, sym, "Si", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
        Assert.Null(new BetheMethod(c).CreateStemNonLocalKernelPlan(KV, 0.040, 0.150));
        Assert.NotNull(new BetheMethod(Si()).CreateStemNonLocalKernelPlan(KV, 0.040, 0.150));
    }
}
