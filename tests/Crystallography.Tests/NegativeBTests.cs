using System.Drawing;
using System.Numerics;
using System.Reflection;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 新規 (作者の決定 2026-12-01): 負の B (CIF の負の U_iso、正定値でない ADP) の原子は、動力学計算で B = 0 とみなす。
/// 旧は exp(+…) で U′ が非有限になり、N &lt; 400 は数値の失敗、N ≥ 400 は MathNet の固有値分解が戻らなかった (石英の O を U_iso = −0.005 Å²、200 keV で再現)。
/// 非有限の行列は、どの経路でも固有値分解の前に失敗にする</summary>
[Collection("Bethe global settings")]
public class NegativeBTests
{
    private static readonly (double, double, double, double, double, double) Cell = (0.48, 0.55, 0.63, 83 * Math.PI / 180, 96 * Math.PI / 180, 107 * Math.PI / 180);
    private static int P1 => Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1);
    private static DiffuseScatteringFactor Iso(double bNm2) => new(DiffuseScatteringFactor.Type.B, true, bNm2, 0, new double[6], new double[6], Cell);
    private static DiffuseScatteringFactor Aniso(params double[] beta) => new(DiffuseScatteringFactor.Type.B, false, 0, 0, beta, new double[6], Cell);
    private static Atoms At(string n, int z, double x, double y, double w, DiffuseScatteringFactor d) => new(n, z, 0, 0, null, P1, new Vector3DBase(x, y, w), new Vector3DBase(0, 0, 0), 1, 0, d);
    private static Crystal Make(DiffuseScatteringFactor oxygen) => new(Cell, null, P1, "P1 (NegativeBTests)", Color.Gray, new Matrix3D(),
        [At("Si1", 14, 0.12, 0.21, 0.33, Iso(0.006)), At("O1", 8, 0.61, 0.07, 0.45, oxygen)], ("", "", "", ""), []);
    private static Matrix3D Rot => Matrix3D.Rot(new Vector3DBase(1, 0.3, 0.1), 0.1);
    private static Complex[] Saed(Crystal c, double kV, int n) => [.. new BetheMethod(c).GetDifractedBeamAmpriltudes(n, kV, Rot, 20).Select(b => b.Psi)];
    private static Complex[] Ped(Crystal c, double kV, int n) => [.. new BetheMethod(c).GetPrecessionElectronDiffraction(n, kV, Rot, 20, 0.02, 4).OrderBy(b => b.Index).Select(b => b.Psi)];

    /// <summary>負の等方 B = B が 0 の結晶 (SAED。値もビット単位)。わずかな負 (旧は振幅が非有限)・大きな負 (旧は U′ が非有限) の両方で</summary>
    [Theory]
    [InlineData(-0.0008, 200)]
    [InlineData(-0.004, 200)]
    [InlineData(-0.0157, 200)]
    [InlineData(-0.0157, 20)]
    [InlineData(double.NaN, 200)] // 欠測 (CIF の ?) は従来どおり 0
    public void NegativeIsotropicB_IsTreatedAsZero(double bNm2, double kV)
    {
        var neg = Saed(Make(Iso(bNm2)), kV, 40); var zero = Saed(Make(Iso(0)), kV, 40);
        Assert.All(neg, z => Assert.True(double.IsFinite(z.Real) && double.IsFinite(z.Imaginary)));
        Assert.Equal(zero, neg);
        Assert.True(Saed(Make(Iso(0.008)), kV, 40).Zip(zero).Max(p => (p.First - p.Second).Magnitude) > 1e-3); // B の値が効く条件 (試験が鈍くない)
    }

    /// <summary>PED でも同じ (並列の足し算の順の揺れ 1e-13)</summary>
    [Fact]
    public void NegativeIsotropicB_Ped()
    {
        var neg = Ped(Make(Iso(-0.008)), 200, 30); var zero = Ped(Make(Iso(0)), 200, 30);
        Assert.True(neg.Zip(zero).Max(p => (p.First - p.Second).Magnitude) <= 1e-13);
    }

    /// <summary>正定値でない異方性 ADP: g の方向の B が負の反射は B = 0、正の反射は変わらない</summary>
    [Fact]
    public void NegativeDirectionalB_IsTreatedAsZeroForThatReflection()
    {
        var c = Make(Aniso(-0.004, 0.006, 0.005, 0, 0, 0)); var z = Make(Iso(0)); var b = new BetheMethod(c); var bz = new BetheMethod(z);
        (Complex Real, Complex Imag) U(BetheMethod m, Crystal cr, (int, int, int) i) => m.getU(200, new BetheMethod.Beam(i, cr.MatrixInverseTransposed * i));
        Assert.Equal(U(bz, z, (3, 0, 0)), U(b, c, (3, 0, 0))); // a* の方向: β11 < 0
        Assert.NotEqual(U(bz, z, (0, 3, 0)), U(b, c, (0, 3, 0))); // b* の方向: β22 > 0
        var direct = U(b, c, (0, 3, 0)); Assert.True(double.IsFinite(direct.Imag.Real) && direct.Imag.Magnitude > 0);
    }

    private sealed class Flat : INormalizedIonizationShape { public void Evaluate(ReadOnlySpan<double> s, Span<double> v) => v.Fill(1); }
    private static readonly IonizationData Oxygen = new(new IonizationChannelSpec(8, IonizationShell.K), 0.53, 1e-6, new Flat(), null, null);

    /// <summary>STEM-EDX の U_ion と ALCHEMI の μ も同じ規則 (m の算出を別に持つ): 負の B = B が 0 の結晶。正定値でない ADP の g = 0 (等価な等方 B が負) も</summary>
    [Fact]
    public void NegativeB_InIonizationUAndAlchemi()
    {
        var z = Make(Iso(0)); (int H, int K, int L)[] g = [(0, 0, 0), (3, 0, 0), (-2, 1, 1)];
        Complex U(Crystal c, (int, int, int) i) => new BetheMethod(c).ComputeIonizationU(i, c.MatrixInverseTransposed, Oxygen, 400);
        Complex[] Mu(Crystal c) => new AlchemiMuBuilder(c, g).Build(Oxygen, new AlchemiSiteBasis("O", [1]));
        foreach (var c in new[] { Make(Iso(-0.008)), Make(Aniso(-0.004, -0.006, -0.005, 0, 0, 0)) })
        {
            foreach (var i in g) Assert.Equal(U(z, i), U(c, i));
            Assert.Equal(Mu(z), Mu(c));
        }
        Assert.NotEqual(U(z, g[1]), U(Make(Iso(0.008)), g[1])); Assert.NotEqual(Mu(z), Mu(Make(Iso(0.008)))); // B が効く条件 (試験が鈍くない)
    }

    /// <summary>CBED・STEM・EBSD でも、負の等方 B の結晶は B = 0 の結晶と同じ値 (旧はどれも非有限か失敗)。B が効く条件であることも</summary>
    [Fact]
    public void NegativeIsotropicB_CbedStemEbsd()
    {
        Crystal neg = Make(Iso(-0.008)), zero = Make(Iso(0)), pos = Make(Iso(0.008));
        var (h1, c1) = DynamicalRuns.Cbed(new BetheMethod(neg), Rot); var (h0, c0) = DynamicalRuns.Cbed(new BetheMethod(zero), Rot); var (_, cp) = DynamicalRuns.Cbed(new BetheMethod(pos), Rot);
        Assert.Equal(h0, h1); Assert.True(c0.Zip(c1).Max(p => (p.First - p.Second).Magnitude) <= 1e-12, "CBED"); Assert.True(c0.Zip(cp).Max(p => (p.First - p.Second).Magnitude) > 1e-3);
        void Same(Func<Crystal, double[]> run, string what)
        {
            var a = run(zero); var b = run(neg); var p = run(pos); double scale = a.Max(Math.Abs); Assert.True(scale > 0 && a.All(double.IsFinite), what);
            Assert.True(a.Zip(b).Max(x => Math.Abs(x.First - x.Second)) <= 1e-9 * scale, what); Assert.True(a.Zip(p).Max(x => Math.Abs(x.First - x.Second)) > 1e-3 * scale, what + ": B が効いていない");
        }
        Same(c => DynamicalRuns.Stem(new BetheMethod(c), Rot), "STEM"); Same(c => DynamicalRuns.Ebsd(new BetheMethod(c)), "EBSD");
    }

    /// <summary>非有限の行列は、261203Cl: 検査 ABI が使えない場合も含め、managed 経路で、固有値分解の前に Input / NonFiniteInput の失敗になる (旧の managed は戻らなかった)。次の正常な計算は通る</summary>
    [Theory]
    [InlineData("managed", double.NaN)]
    [InlineData("managed", double.PositiveInfinity)]
    // [InlineData("native-legacy", double.NaN)] // 261203Cl 変更前: 検査 ABI のない親も managed へ
    public void NonFiniteMatrix_FailsBeforeTheEigenSolver(string path, double bad)
    {
        var m = typeof(BetheMethod).GetMethod("DiffractionEigen", BindingFlags.Instance | BindingFlags.NonPublic); var b = new BetheMethod(Make(Iso(0.008)));
        var a = new Complex[] { 1, 0, 0, 2 }; a[2] = new Complex(0, bad);
        var task = Task.Run(() => Record.Exception(() => m.Invoke(b, [path, 2, a, "SAED", 200.0, 10.0, -1])));
        Assert.True(task.Wait(20000), "20 秒で戻らない");
        var ex = Assert.IsType<NumericFailureException>(Assert.IsType<TargetInvocationException>(task.Result).InnerException);
        Assert.Equal(NumericStage.Input, ex.Failure.Stage); Assert.Equal(NativeWrapper.NativeSolveStatus.NonFiniteInput, ex.Failure.Status);
        var ok = ((Complex[], Complex[], Complex[]))m.Invoke(b, ["managed", 2, new Complex[] { 1, 0, 0, 2 }, "SAED", 200.0, 10.0, -1]);
        Assert.Equal(2, ok.Item1.Length);
    }
}
