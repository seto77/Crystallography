using System.Drawing;
using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261202Cl 新規 (作者の決定 2026-12-02): 運動学の構造因子 (Crystal.GetStructureFactor) でも、負の B (負の U_iso、正定値でない ADP の g の方向) を 0 とみなす (温度因子は 1 以下)。動力学の 261201 と同じ規則。
/// 旧は exp(+…) で高角の強度が膨らみ、粉末線では非有限になった (AMCSD の Garnet 0001021、Legrandite 0020671)</summary>
public class NegativeBStructureFactorTests
{
    private static readonly (double, double, double, double, double, double) Cell = (0.48, 0.55, 0.63, 83 * Math.PI / 180, 96 * Math.PI / 180, 107 * Math.PI / 180), Hex = (0.5, 0.5, 0.71, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3), Cubic = (0.5, 0.5, 0.5, Math.PI / 2, Math.PI / 2, Math.PI / 2);
    private static int Sg(int number) => Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number);
    private static DiffuseScatteringFactor Iso(double bNm2) => new(DiffuseScatteringFactor.Type.B, true, bNm2, 0, new double[6], new double[6], Cell);
    private static Atoms At(string n, int z, int sg, double x, double y, double w, DiffuseScatteringFactor d, double occ = 1) => new(n, z, 0, 0, null, sg, new Vector3DBase(x, y, w), new Vector3DBase(0, 0, 0), occ, 0, d);
    private static Crystal Make((double, double, double, double, double, double) cell, int sg, params Atoms[] atoms) => new(cell, null, sg, "NegativeBStructureFactorTests", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    private static Crystal Two(DiffuseScatteringFactor oxygen) => Make(Cell, Sg(1), At("Si1", 14, Sg(1), 0.12, 0.21, 0.33, Iso(0.006)), At("O1", 8, Sg(1), 0.61, 0.07, 0.45, oxygen, 0.8));

    /// <summary>公開の 2 つの入口 (整数の指数・実数の指数) と 4 つの波 (電子・X 線・異常分散つきの X 線・中性子) の値</summary>
    private static IEnumerable<Complex> All(Crystal c, (int H, int K, int L) i)
    {
        double s2 = (i.H * c.A_Star + i.K * c.B_Star + i.L * c.C_Star).Length2 / 4;
        foreach (var (w, e) in new[] { (WaveSource.Electron, double.NaN), (WaveSource.Xray, double.NaN), (WaveSource.Xray, 8.05), (WaveSource.Neutron, double.NaN) })
        {
            yield return c.GetStructureFactor(w, i, e); yield return Crystal.GetStructureFactor(w, c.Atoms, ((double)i.H, (double)i.K, (double)i.L), s2, e);
        }
    }
    private static readonly (int, int, int)[] Index = [(0, 0, 0), (1, 0, 0), (0, 0, 2), (3, -1, 2), (-4, 5, 1), (9, 7, -8)];

    /// <summary>等方: 負の B (わずか・大きい・exp があふれる)・欠測 (NaN) の結晶は、B = 0 の結晶とビット単位で同じ。正の B では違う (試験が鈍くない)</summary>
    [Theory, InlineData(-0.0008), InlineData(-0.0157), InlineData(-50.0), InlineData(double.NegativeInfinity), InlineData(double.NaN)]
    public void Isotropic(double b)
    {
        var zero = Two(Iso(0)); var c = Two(Iso(b));
        foreach (var i in Index) { Assert.Equal(All(zero, i), All(c, i)); Assert.All(All(c, i), f => Assert.True(Complex.IsFinite(f))); }
        Assert.All(All(Two(Iso(0.008)), (3, -1, 2)).Zip(All(zero, (3, -1, 2))), p => Assert.True((p.First - p.Second).Magnitude > 0.01 * p.Second.Magnitude));
    }

    /// <summary>異方性の欠測 (NaN の成分) は従来どおり温度因子 1 (B = 0 の結晶とビット単位で同じ)。指数があふれる負の ADP も同じ</summary>
    [Theory, InlineData(double.NaN), InlineData(-900.0), InlineData(double.NegativeInfinity)]
    public void AnisotropicMissingOrOverflow(double beta)
    {
        var zero = Two(Iso(0)); var c = Two(new(DiffuseScatteringFactor.Type.B, false, 0, 0, [beta, beta, beta, 0, 0, 0], new double[6], Cell));
        foreach (var i in Index.Where(i => i.Item1 != 0 && i.Item2 != 0 && i.Item3 != 0)) Assert.Equal(All(zero, i), All(c, i));
    }

    /// <summary>参照: 等価な原子ごとの直接の和。q = hᵀ(R β Rᵀ)h (R = 位置の対称操作の行列。ConvertPlaneIndex を使わない)、温度因子 = exp(−max(0, q))。負の q と正の q の数も返す</summary>
    private static (Complex F, int Neg, int Pos) Direct(Crystal c, WaveSource w, (double H, double K, double L) i)
    {
        double s2 = (i.H * c.A_Star + i.K * c.B_Star + i.L * c.C_Star).Length2 / 4; Complex sum = 0; int neg = 0, pos = 0; double[] h = [i.H, i.K, i.L];
        foreach (var at in c.Atoms) foreach (var e in at.Atom)
        {
            var (rx, ry, rz) = (e.Operation.ApplyMatrix(1, 0, 0), e.Operation.ApplyMatrix(0, 1, 0), e.Operation.ApplyMatrix(0, 0, 1)); double[][] col = [[rx.X, rx.Y, rx.Z], [ry.X, ry.Y, ry.Z], [rz.X, rz.Y, rz.Z]];
            var d = at.Dsf; double[,] beta = { { d.B11, d.B12, d.B31 }, { d.B12, d.B22, d.B23 }, { d.B31, d.B23, d.B33 } }; double q = 0;
            if (d.UseIso) q = d.Biso * s2;
            else for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) q += beta[a, b] * col[a].Zip(h).Sum(p => p.First * p.Second) * col[b].Zip(h).Sum(p => p.First * p.Second);
            if (double.IsNaN(q)) q = 0;
            if (q < -1e-3) neg++; else if (q > 1e-3) pos++;
            Complex f = w switch { WaveSource.Electron => at.GetAtomicScatteringFactorForElectron(s2), WaveSource.Xray => at.GetAtomicScatteringFactorForXray(s2), _ => at.GetAtomicScatteringFactorForNeutron() };
            sum += f * Math.Exp(-Math.Max(0, q)) * Complex.Exp(-2 * Math.PI * Complex.ImaginaryOne * (i.H * e.X + i.K * e.Y + i.L * e.Z));
        }
        return (sum, neg, pos);
    }

    /// <summary>異方性 (正定値でない・負定値・正定値): 等価な原子ごとに、g の方向の B が負なら温度因子 1、正ならそのまま。3 回・4 回の回転で、同じ反射の中に負と正の原子が混ざる</summary>
    [Theory, InlineData("P1"), InlineData("P3"), InlineData("P23"), InlineData("P4"), InlineData("P1-definite"), InlineData("P23-positive")]
    public void Anisotropic(string which)
    {
        var (cell, sg) = which[..2] switch { "P3" => (Hex, 143), "P4" => (Cubic, 75), _ => which.StartsWith("P23") ? (Cubic, 195) : (Cell, 1) };
        double[] beta = which switch { "P1-definite" => [-0.004, -0.006, -0.005, 0, 0, 0], "P23-positive" => [0.004, 0.009, 0.006, 0.001, 0, -0.001], _ => [-0.012, 0.02, 0.008, 0.004, -0.003, 0.002] };
        var c = Make(cell, Sg(sg), At("Si1", 14, Sg(sg), 0.12, 0.21, 0.33, Iso(0.006)), At("O1", 8, Sg(sg), 0.61, 0.07, 0.45, new(DiffuseScatteringFactor.Type.B, false, 0, 0, beta, new double[6], cell), 0.8));
        int neg = 0, pos = 0, mixed = 0;
        for (int h = -6; h <= 6; h++) for (int k = -6; k <= 6; k++) for (int l = -6; l <= 6; l++)
            foreach (var w in new[] { WaveSource.Electron, WaveSource.Xray, WaveSource.Neutron })
            {
                var (f, n, p) = Direct(c, w, (h, k, l)); neg += n; pos += p; if (n > 0 && p > c.Atoms[0].Atom.Length) mixed++; double scale = Direct(c, w, (0, 0, 0)).F.Magnitude;
                var s2 = (h * c.A_Star + k * c.B_Star + l * c.C_Star).Length2 / 4;
                Assert.True((c.GetStructureFactor(w, (h, k, l)) - f).Magnitude <= 1e-12 * scale, $"{which} {w} {h} {k} {l} (整数の入口)");
                Assert.True((Crystal.GetStructureFactor(w, c.Atoms, ((double)h, (double)k, (double)l), s2) - f).Magnitude <= 1e-12 * scale, $"{which} {w} {h} {k} {l} (実数の入口)");
            }
        foreach (var (h, k, l) in new[] { (2.37, -1.21, 0.5), (-0.4, 3.6, 2.2), (5.5, 4.5, -3.5), (0.3, 0.2, 0.1) }) // 分数の指数 (実数の入口だけ)
            foreach (var w in new[] { WaveSource.Electron, WaveSource.Xray, WaveSource.Neutron })
                Assert.True((Crystal.GetStructureFactor(w, c.Atoms, (h, k, l), (h * c.A_Star + k * c.B_Star + l * c.C_Star).Length2 / 4) - Direct(c, w, (h, k, l)).F).Magnitude <= 1e-12 * Direct(c, w, (0, 0, 0)).F.Magnitude, $"{which} {w} {h} {k} {l} (分数)");
        Assert.Equal(which != "P23-positive", neg > 0); Assert.True(pos > 0); Assert.Equal(which is "P3" or "P23" or "P4", mixed > 0); // 負の方向・混ざった反射を実際に通る
    }

    /// <summary>異方性の 1 成分だけが欠測 (β₁₂ = NaN): その席の温度因子は 1、ほかの席は変わらない。欠測の席と値のある席が混ざっても</summary>
    [Fact]
    public void AnisotropicPartlyMissing()
    {
        var c = Make(Hex, Sg(143), At("Si1", 14, Sg(143), 0.12, 0.21, 0.33, new(DiffuseScatteringFactor.Type.B, false, 0, 0, [0.02, 0.02, 0.01, double.NaN, 0, 0], new double[6], Hex)),
            At("O1", 8, Sg(143), 0.61, 0.07, 0.45, new(DiffuseScatteringFactor.Type.B, false, 0, 0, [-0.012, 0.02, 0.008, 0.004, -0.003, 0.002], new double[6], Hex), 0.8));
        foreach (var w in new[] { WaveSource.Electron, WaveSource.Xray, WaveSource.Neutron }) foreach (var (h, k, l) in Index)
        {
            var f = Direct(c, w, (h, k, l)).F; double scale = Direct(c, w, (0, 0, 0)).F.Magnitude, s2 = (h * c.A_Star + k * c.B_Star + l * c.C_Star).Length2 / 4;
            Assert.True((c.GetStructureFactor(w, (h, k, l)) - f).Magnitude <= 1e-12 * scale && (Crystal.GetStructureFactor(w, c.Atoms, ((double)h, (double)k, (double)l), s2) - f).Magnitude <= 1e-12 * scale, $"{w} {h} {k} {l}");
        }
    }

    /// <summary>製品の使い方: 粉末線・粉末の強度・回折のベクトルが、B = 0 の結晶と同じ (旧は非有限、または高角が最強になった)</summary>
    [Fact]
    public void PowderLinesAndDiffraction()
    {
        static Crystal Simple(double b) => Make(Cubic, Sg(221), At("Fe", 26, Sg(221), 0, 0, 0, Iso(b)), At("O", 8, Sg(221), 0.5, 0.5, 0, Iso(0.004)));
        var zero = Simple(0).GetPowderLines();
        foreach (var b in new[] { -0.01, -0.05, -30.0 }) { var got = Simple(b).GetPowderLines(); Assert.Equal(zero.D, got.D); Assert.Equal(zero.I, got.I); }
        Assert.NotEqual(zero.I, Simple(0.02).GetPowderLines().I);
        double[] Intensity(double b, WaveSource w, double e) { var c = Simple(b); c.SetPlanes(100, 0.08, true, true, false, false, HorizontalAxis.d, 1e-9, 0.1); c.SetPeakIntensity(w, WaveColor.Monochrome, 0.1, null, e); return [.. c.Plane.Select(p => p.Intensity)]; }
        foreach (var (w, e) in new[] { (WaveSource.Xray, double.NaN), (WaveSource.Xray, 8.05), (WaveSource.Electron, double.NaN), (WaveSource.Neutron, double.NaN) })
        {
            var a = Intensity(0, w, e); Assert.True(a.Length > 10 && a.All(double.IsFinite)); Assert.Equal(a, Intensity(-30, w, e));
        }
        double[] Vector(double b, WaveSource w) { var c = Simple(b); c.SetVectorOfG(0.08, w, xrayEnergyKeV: 8.05); return [.. c.VectorOfG.Select(g => g.RelativeIntensity)]; }
        foreach (var w in new[] { WaveSource.Xray, WaveSource.Electron, WaveSource.Neutron })
        {
            var a = Vector(0, w); Assert.True(a.Length > 100 && a.All(double.IsFinite)); Assert.Equal(a, Vector(-30, w));
        }
    }
}
