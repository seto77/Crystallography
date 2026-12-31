using System.Drawing;
using System.Numerics;
using System.Reflection;
using MathNet.Numerics.Integration;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 新規 (B1 段 2・3、設計 = .project-guidance の B1 の設計書 §7): 異方性の原子の TDS 吸収をテンソルのまま使う SAED (<see cref="BetheMethod.AnisotropicAbsorption"/> = Tensor)。
/// 判定: 独立の参照 (この試験の中の、実 G の球面の二重積分) と、任意の Δ で ≤ 1e-4 U′₀ (G ∥ n・大きな縦の成分も含む)。
/// 等方・旧式の SAED と、公開の getU・平均吸収長はビット一致、ほかの経路は同じ設定の 2 回の揺れの範囲で一致。計算の順 (向き・厚さ・設定・構造の編集) に依らず、新規の個体と一致 (≤ 1e-12) (261230Cl 訂正)。
/// 同じ個体の呼び出しは直列が前提 (BetheMethod の Beams・固有解は共有。並列の計算は別の個体で行う)</summary>
[Collection("Bethe global settings")]
public class TensorAbsorptionTests
{
    private const double KV = 20;

    // ---- 結晶 ----
    private static readonly (double, double, double, double, double, double) Cell = (0.48, 0.55, 0.63, 83 * Math.PI / 180, 96 * Math.PI / 180, 107 * Math.PI / 180);
    private static int P1 => Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1);

    private static Crystal Build(params Atoms[] atoms) => new(Cell, null, P1, "P1 (TensorAbsorptionTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    private static DiffuseScatteringFactor Iso(double bNm2) => new(DiffuseScatteringFactor.Type.B, true, bNm2, 0, new double[6], new double[6], Cell);

    /// <summary>デカルトの変位テンソル [nm²] を、結晶の無次元の β_ij (B 型) に直す: β = 2π² A⁻¹ U A⁻ᵀ</summary>
    private static DiffuseScatteringFactor Aniso(double[,] u) => AnisoBeta(BetaOf(u));
    private static DiffuseScatteringFactor AnisoBeta(double[] beta) => new(DiffuseScatteringFactor.Type.B, false, 0, 0, beta, new double[6], Cell);
    private static double[] BetaOf(double[,] u)
    {
        var c = Build(new Atoms("X", 14, 0, 0, null, P1, new Vector3DBase(0, 0, 0), new Vector3DBase(0, 0, 0), 1, 0, Iso(0.005)));
        // A⁻¹ の行 = 逆格子の基本ベクトル (a*, b*, c*)
        double[][] inv = [[c.A_Star.X, c.A_Star.Y, c.A_Star.Z], [c.B_Star.X, c.B_Star.Y, c.B_Star.Z], [c.C_Star.X, c.C_Star.Y, c.C_Star.Z]];
        double Beta(int i, int j) { double s = 0; for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) s += inv[i][a] * u[a, b] * inv[j][b]; return 2 * Math.PI * Math.PI * s; }
        return [Beta(0, 0), Beta(1, 1), Beta(2, 2), Beta(0, 1), Beta(1, 2), Beta(2, 0)];
    }
    private static double[,] Rotated(double u1, double u2, double u3, int seed)
    {
        var rnd = new Random(seed); double[] A() { var v = new double[] { rnd.NextDouble() - 0.5, rnd.NextDouble() - 0.5, rnd.NextDouble() - 0.5 }; double l = Math.Sqrt(v.Sum(x => x * x)); return [.. v.Select(x => x / l)]; }
        var a = A(); var t = A(); double d = a.Zip(t, (x, y) => x * y).Sum(); var b = t.Zip(a, (x, y) => x - d * y).ToArray(); double bl = Math.Sqrt(b.Sum(x => x * x)); b = [.. b.Select(x => x / bl)];
        double[] c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        var u = new double[3, 3]; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) u[i, j] = u1 * a[i] * a[j] + u2 * b[i] * b[j] + u3 * c[i] * c[j];
        return u;
    }
    private static Atoms At(string n, int z, double x, double y, double w, double occ, DiffuseScatteringFactor d) => new(n, z, 0, 0, null, P1, new Vector3DBase(x, y, w), new Vector3DBase(0, 0, 0), occ, 0, d);

    /// <summary>非中心対称・2 元素・部分占有・異方性 2 サイト + 等方 1 サイト</summary>
    internal static Crystal MakeAniso() => Build( // 270101Cl private → internal (PrecessionStepTests)
        At("Si1", 14, 0.12, 0.21, 0.33, 1.0, Aniso(Rotated(4e-5, 9e-5, 2.2e-4, 1))),
        At("O1", 8, 0.61, 0.07, 0.45, 0.8, Aniso(Rotated(8e-5, 8e-5, 3e-4, 2))),
        At("O2", 8, 0.33, 0.72, 0.81, 1.0, Iso(0.009)));
    private static Crystal MakeIso() => Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Iso(0.006)), At("O1", 8, 0.61, 0.07, 0.45, 0.8, Iso(0.009)));

    private static Matrix3D RotA => Matrix3D.Rot(new Vector3DBase(1, 0.3, 0.1), 0.4) * Matrix3D.Rot(new Vector3DBase(0, 0.2, 1), 1.1);
    private static Matrix3D RotB => Matrix3D.Rot(new Vector3DBase(0.2, 1, 0.5), 1.3);

    // ---- 設定の切り替え ----
    private static T With<T>(AnisotropicAbsorptionModel m, Func<T> f)
    {
        var saved = BetheMethod.AnisotropicAbsorption;
        BetheMethod.AnisotropicAbsorption = m;
        try { return f(); } finally { BetheMethod.AnisotropicAbsorption = saved; }
    }
    private record struct Out((int, int, int)[] Hkl, Complex[] Psi, Complex[] Uimag);
    private static Out Saed(BetheMethod b, Matrix3D rot, double t = 30, int n = 40, double kv = KV) { var x = b.GetDifractedBeamAmpriltudes(n, kv, rot, t); return new([.. x.Select(q => q.Index)], [.. x.Select(q => q.Psi)], [.. x.Select(q => q.Uimag)]); }
    private static Out Tensor(BetheMethod b, Matrix3D rot, double t = 30, int n = 40, double kv = KV) => With(AnisotropicAbsorptionModel.Tensor, () => Saed(b, rot, t, n, kv));
    private static Out Legacy(BetheMethod b, Matrix3D rot, double t = 30, int n = 40, double kv = KV) => With(AnisotropicAbsorptionModel.DirectionalB, () => Saed(b, rot, t, n, kv));
    private static void AssertSame(Out e, Out a, double tol, string where)
    {
        Assert.Equal(e.Hkl, a.Hkl);
        Assert.True(e.Psi.Zip(a.Psi).Max(p => (p.First - p.Second).Magnitude) <= tol, $"{where}: ψ");
        Assert.True(e.Uimag.Zip(a.Uimag).Max(p => (p.First - p.Second).Magnitude) <= tol * e.Uimag.Max(x => x.Magnitude), $"{where}: U′");
    }
    private static double MaxDiff(Out a, Out b) => a.Psi.Zip(b.Psi).Max(p => (p.First - p.Second).Magnitude);

    // ---- 独立の参照 (実 G の球面の二重積分。恒等式も展開も使わない) ----
    // private static readonly Func<AtomStatic.ES, double, bool, AbsorptionElasticModel?, double> Fe = (Func<AtomStatic.ES, double, bool, AbsorptionElasticModel?, double>)typeof(AtomStatic.ES) // 261230Cl 変更前 (2 行。internal なので直に呼ぶ)
    //     .GetMethod("ElasticFactorWithTail", BindingFlags.Instance | BindingFlags.NonPublic).CreateDelegate(typeof(Func<AtomStatic.ES, double, bool, AbsorptionElasticModel?, double>));

    private static Complex Reference(Crystal c, double kV, Vector3DBase n, (int H, int K, int L) d)
    {
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV), gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
        double nl = n.Length; double[] w = [n.X / nl, n.Y / nl, n.Z / nl], t = Math.Abs(w[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]; double td = t[0] * w[0] + t[1] * w[1] + t[2] * w[2];
        double[] e1 = [t[0] - td * w[0], t[1] - td * w[1], t[2] - td * w[2]]; double el = Math.Sqrt(e1.Sum(x => x * x)); e1 = [.. e1.Select(x => x / el)]; double[] e2 = [w[1] * e1[2] - w[2] * e1[1], w[2] * e1[0] - w[0] * e1[2], w[0] * e1[1] - w[1] * e1[0]];
        var g = d.H * c.A_Star + d.K * c.B_Star + d.L * c.C_Star; Complex sum = 0;
        foreach (var at in c.Atoms) foreach (var e in at.Atom)
        {
            // M(q) = 2π² qᵀUq。U は β から (結晶のデカルト): U_ab = Σ β_ij A_ai A_bj / 2π²
            var u = new double[3, 3];
            if (at.Dsf.UseIso) for (int i = 0; i < 3; i++) u[i, i] = at.Dsf.Biso / (8 * Math.PI * Math.PI);
            else
            {
                double[,] be = { { at.Dsf.B11, at.Dsf.B12, at.Dsf.B31 }, { at.Dsf.B12, at.Dsf.B22, at.Dsf.B23 }, { at.Dsf.B31, at.Dsf.B23, at.Dsf.B33 } };
                double[,] A = { { c.A_Axis.X, c.B_Axis.X, c.C_Axis.X }, { c.A_Axis.Y, c.B_Axis.Y, c.C_Axis.Y }, { c.A_Axis.Z, c.B_Axis.Z, c.C_Axis.Z } };
                for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int p = 0; p < 3; p++) for (int q = 0; q < 3; q++) u[i, j] += A[i, p] * be[p, q] * A[j, q] / (2 * Math.PI * Math.PI);
            }
            double M(double x, double y, double z) => 2 * Math.PI * Math.PI * (u[0, 0] * x * x + u[1, 1] * y * y + u[2, 2] * z * z + 2 * (u[0, 1] * x * y + u[0, 2] * x * z + u[1, 2] * y * z));
            var es = AtomStatic.ElectronScatteringPeng[at.AtomicNumber][0]; double mg = M(g.X, g.Y, g.Z), total = 0; double[] edges = [0, 0.3, 1, 3, 9, 27, 81, 243, 729, double.PositiveInfinity];
            for (int s = 0; s + 1 < edges.Length && edges[s] < k0; s++)
            {
                double ta = 2 * Math.Asin(edges[s] / k0), tb = edges[s + 1] >= k0 ? Math.PI : 2 * Math.Asin(edges[s + 1] / k0);
                total += GaussLegendreRule.Integrate(th =>
                {
                    var (st, ct) = Math.SinCos(th); double acc = 0; const int np = 64;
                    for (int j = 0; j < np; j++)
                    {
                        var (sp, cp) = Math.SinCos(2 * Math.PI * (j + 0.5) / np); double a = k0 * st * cp, b = k0 * st * sp, cz = k0 * (ct - 1);
                        double X = a * e1[0] + b * e2[0] + cz * w[0], Y = a * e1[1] + b * e2[1] + cz * w[1], Z = a * e1[2] + b * e2[2] + cz * w[2];
                        double x1 = X - g.X / 2, y1 = Y - g.Y / 2, z1 = Z - g.Z / 2, x2 = X + g.X / 2, y2 = Y + g.Y / 2, z2 = Z + g.Z / 2;
                        double thermal = Math.Exp(-M(x1, y1, z1) - M(x2, y2, z2));
                        // acc += Fe(es, (x1 * x1 + y1 * y1 + z1 * z1) / 400, true, AbsorptionElasticModel.TemariHybrid) * Fe(es, (x2 * x2 + y2 * y2 + z2 * z2) / 400, true, AbsorptionElasticModel.TemariHybrid) * (Math.Exp(-mg) - thermal); // 261230Cl 変更前
                        acc += es.ElasticFactorWithTail((x1 * x1 + y1 * y1 + z1 * z1) / 400, true, AbsorptionElasticModel.TemariHybrid) * es.ElasticFactorWithTail((x2 * x2 + y2 * y2 + z2 * z2) / 400, true, AbsorptionElasticModel.TemariHybrid) * (Math.Exp(-mg) - thermal); // 261230Cl 変更
                    }
                    return acc * 2 * Math.PI / np * st;
                }, ta, tb, 16);
            }
            sum += gamma * k0 / 2 * total * 0.01 * at.Occ * Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * (e * d));
        }
        return sum * gamma / Math.PI / c.Volume;
    }

    private static Dictionary<(int, int, int), Complex> Table(Crystal c, Vector3DBase n, params (int H, int K, int L)[] d) => Table(ElasticIonModel.Neutral, c, n, d);
    private static Dictionary<(int, int, int), Complex> Table(ElasticIonModel ion, Crystal c, Vector3DBase n, (int H, int K, int L)[] d)
    {
        // var t = typeof(BetheMethod).GetNestedType("TensorAbsorption", BindingFlags.NonPublic); // 261230Cl 変更前 (4 行)
        // var f = Activator.CreateInstance(typeof(BetheMethod).GetNestedType("AngularFactors", BindingFlags.NonPublic), [KV, AbsorptionElasticModel.TemariHybrid]);
        // var o = Activator.CreateInstance(t, [c, ion, f]);
        // return ((Dictionary<(int H, int K, int L), Complex>)t.GetMethod("UPrime").Invoke(o, [n, d, -1, null])).ToDictionary(p => (p.Key.H, p.Key.K, p.Key.L), p => p.Value);
        return new BetheMethod.TensorAbsorption(c, ion, new(KV, AbsorptionElasticModel.TemariHybrid)).UPrime(n, d); // 261230Cl 変更
    }

    /// <summary>独立の参照 (実 G) と、面内の G・一般の G (縦の成分が大きい (3, 4, 1) を含む)・G ∥ n・000・± の両符号で合う。複素共役の組 (非中心対称で虚部がある) も</summary>
    [Fact]
    public void UPrime_MatchesTheIndependentRealGReference()
    {
        var c = MakeAniso();
        // n = a 軸 (b*・c* は面内: h = 0 の Δ は n に垂直 = 面内の G)
        var n = new Vector3DBase(c.A_Axis.X, c.A_Axis.Y, c.A_Axis.Z);
        (int H, int K, int L)[] inPlane = [(0, 0, 0), (0, 1, 0), (0, -1, 0), (0, 2, -1), (0, -3, 4), (0, 6, 5)], general = [(1, 0, 0), (-1, 0, 0), (1, -2, 1), (-1, 2, -1), (2, 1, -3), (3, 4, 1)];
        var tab = Table(c, n, [.. inPlane, .. general]); double u0 = Reference(c, KV, n, (0, 0, 0)).Magnitude;
        foreach (var d in inPlane.Concat(general)) Assert.True((tab[d] - Reference(c, KV, n, d)).Magnitude <= 1e-4 * u0, $"{d}: {(tab[d] - Reference(c, KV, n, d)).Magnitude / u0:e2}");
        // G ∥ n: 面内の射影が 0 の向きと、90° 離れた 2 方向から近づいた向き。値がつながる (面内近似では、近づく方位で 1e-3 U′₀ 違った)
        // var gPar = c.MatrixInverseTransposed * (0, 0, 3); Vector3DBase Cross(Vector3DBase p, Vector3DBase q) => new(p.Y * q.Z - p.Z * q.Y, p.Z * q.X - p.X * q.Z, p.X * q.Y - p.Y * q.X); var p1 = Cross(gPar, new Vector3DBase(1, 0, 0)); var p2 = Cross(gPar, p1); // 261230Cl 変更前
        var gPar = c.MatrixInverseTransposed * (0, 0, 3); var p1 = gPar.Cross(new Vector3DBase(1, 0, 0)); var p2 = gPar.Cross(p1); // 261230Cl 変更
        var exact = Table(c, gPar, (0, 0, 0), (0, 0, 3)); Assert.True((exact[(0, 0, 3)] - Reference(c, KV, gPar, (0, 0, 3))).Magnitude <= 1e-4 * exact[(0, 0, 0)].Magnitude, "G ∥ n");
        foreach (var p in new[] { p1, p2 })
        {
            double w = 1e-6 * gPar.Length / p.Length; var near = Table(c, new Vector3DBase(gPar.X + w * p.X, gPar.Y + w * p.Y, gPar.Z + w * p.Z), (0, 0, 0), (0, 0, 3));
            Assert.True((near[(0, 0, 3)] - exact[(0, 0, 3)]).Magnitude <= 1e-5 * exact[(0, 0, 0)].Magnitude, "G ∥ n への近づき方");
        }
        foreach (var d in new[] { (1, 0, 0), (1, -2, 1), (0, 1, 0) }) Assert.True((tab[(-d.Item1, -d.Item2, -d.Item3)] - Complex.Conjugate(tab[d])).Magnitude <= 1e-14 * u0);
        Assert.Contains(general, d => Math.Abs(tab[d].Imaginary) > 1e-3 * u0); // 非中心対称: 虚部のある反射がある (試験が鈍くない)
    }

    /// <summary>実際の SAED のビームの間の Δ で、独立の参照 (実 G) との差が 1e-4 U′₀ 以下 (面内近似の版の線は 5e-3、実測の最悪 7.6e-4 だった)</summary>
    [Fact]
    public void RealSaedDeltas_MatchTheIndependentRealGReference()
    {
        var c = MakeAniso();
        foreach (var rot in new[] { RotA, RotB })
        {
            var b = new BetheMethod(c); var bm = With(AnisotropicAbsorptionModel.Tensor, () => b.GetDifractedBeamAmpriltudes(40, KV, rot, 30));
            var n = rot.Inverse() * new Vector3DBase(0, 0, -1);
            (int H, int K, int L)[] ds = [.. bm.SelectMany(x => bm, (x, y) => (x.H - y.H, x.K - y.K, x.L - y.L)).Distinct().Where((_, i) => i % 16 == 0)];
            var tab = Table(c, n, ds); double u0 = Reference(c, KV, n, (0, 0, 0)).Magnitude;
            foreach (var d in ds) Assert.True((tab[d] - Reference(c, KV, n, d)).Magnitude <= 1e-4 * u0, $"{d}: {(tab[d] - Reference(c, KV, n, d)).Magnitude / u0:e2}");
        }
    }

    // ---- 別の格子の結晶 (対称操作・席のまとめ方の試験) ----
    private static Crystal BuildIn((double, double, double, double, double, double) cell, int sym, params (int Z, double X, double Y, double W, double Occ, double[] Beta)[] atoms)
        => new(cell, null, sym, "TensorAbsorptionTests", Color.Gray, new Matrix3D(), [.. atoms.Select((a, i) => new Atoms($"X{i}", a.Z, 0, 0, null, sym, new Vector3DBase(a.X, a.Y, a.W), new Vector3DBase(0, 0, 0), a.Occ, 0,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0, a.Beta, new double[6], cell)))], ("", "", "", ""), []);

    /// <summary>等価位置の変位テンソルは対称操作で回る: P3₁21 の一般位置 (6 席) の結晶と、席を 1 つずつ P1 の独立な原子として書いた結晶が一致。
    /// P1 の側の β は、hkl の側の変換 (ConvertPlaneIndex) の 2 次形式から作る (製品は位置の側の ApplyMatrix から作るので、独立)</summary>
    [Fact]
    public void SymmetryEquivalentSites_MatchTheExpandedP1Crystal()
    {
        (double, double, double, double, double, double) cell = (0.49, 0.49, 0.54, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3);
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 152);
        double[] beta = [0.011, 0.023, 0.007, 0.004, -0.0032, 0.0051];
        var c = BuildIn(cell, sym, (8, 0.41, 0.27, 0.12, 0.9, beta));
        Assert.Equal(6, c.Atoms[0].Atom.Length);
        var sites = c.Atoms[0].Atom.Select(e =>
        {
            double Q(int h, int k, int l) { var (a, b, d) = e.Operation.ConvertPlaneIndex((h, k, l)); return beta[0] * a * a + beta[1] * b * b + beta[2] * d * d + 2 * beta[3] * a * b + 2 * beta[4] * b * d + 2 * beta[5] * d * a; }
            double q1 = Q(1, 0, 0), q2 = Q(0, 1, 0), q3 = Q(0, 0, 1);
            return (8, e.X, e.Y, e.Z, 0.9, new[] { q1, q2, q3, (Q(1, 1, 0) - q1 - q2) / 2, (Q(0, 1, 1) - q2 - q3) / 2, (Q(1, 0, 1) - q1 - q3) / 2 });
        }).ToArray();
        Assert.True(sites.Max(x => x.Item6[0]) - sites.Min(x => x.Item6[0]) > 0.005); // 席ごとにテンソルが違う (試験が鈍くない)
        var p1 = BuildIn(cell, P1, sites);
        (int, int, int)[] ds = [(0, 0, 0), (1, 0, 0), (0, 1, 1), (-1, 2, 1), (2, 1, -3), (0, 0, 3), (3, -1, 2)];
        foreach (var n in new[] { new Vector3DBase(0.2, 0.3, 1), new Vector3DBase(1, -0.4, 0.1) })
        {
            var a = Table(c, n, ds); var b = Table(p1, n, ds);
            foreach (var d in ds) Assert.True((a[d] - b[d]).Magnitude <= 1e-12 * a[(0, 0, 0)].Magnitude, $"{d}: {(a[d] - b[d]).Magnitude / a[(0, 0, 0)].Magnitude:e2}");
        }
    }

    /// <summary>同じ元素の 2 席で、テンソルの成分が 1 つだけ違う組は、別々に計算した和になる (同じテンソルとしてまとめない)。6 成分のそれぞれで。同じテンソルの組は、まとめても和</summary>
    [Fact]
    public void SitesWithDifferentTensors_AreNotMerged()
    {
        (double, double, double, double, double, double) cell = (0.5, 0.6, 0.7, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        double[] beta = [0.011, 0.013, 0.009, 0.002, 0.0015, 0.001]; var n = new Vector3DBase(0.2, 0.3, 1); (int, int, int)[] ds = [(0, 0, 0), (1, 0, 0), (0, 2, 1), (-1, 1, 2)];
        // まとめる条件そのもの (直交の格子でも軸の 1e-17 の成分で値の等号は崩れるので、どの成分も見ることは関数を直に確かめる)
        // var same = typeof(BetheMethod).GetNestedType("TensorAbsorption", BindingFlags.NonPublic).GetMethod("Same", BindingFlags.Static | BindingFlags.NonPublic); // 261230Cl 変更前
        var same = typeof(BetheMethod.TensorAbsorption).GetMethod("Same", BindingFlags.Static | BindingFlags.NonPublic); // 261230Cl 変更
        double[,] T(params double[] v) => new double[,] { { v[0], v[3], v[4] }, { v[3], v[1], v[5] }, { v[4], v[5], v[2] } };
        double[] baseU = [1, 2, 3, 0.1, 0.2, 0.3];
        Assert.True((bool)same.Invoke(null, [T(baseU), T(baseU)]));
        for (int i = 0; i < 6; i++) { double[] v = [.. baseU]; v[i] = Math.BitIncrement(v[i]); Assert.False((bool)same.Invoke(null, [T(baseU), T(v)]), $"成分 {i}"); }
        // 元素は同じでもイオンのエントリが違えば、まとめない (中性の O と O²⁻、イオンの因子を使う模型)
        // 261225Cl 変更: 吸収はいつも中性原子の因子なので、中性の O と O²⁻ は同じ値になり、まとめても和 (下の和の検査はそのまま)
        {
            int sub = Enumerable.Range(0, AtomStatic.ElectronScatteringPeng[8].Length).First(i => AtomStatic.ElectronScatteringPeng[8][i].Valence != 0);
            Atoms O(string name, int s, double x, double y, double z) => new(name, 8, 0, s, null, P1, new Vector3DBase(x, y, z), new Vector3DBase(0, 0, 0), 1, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0, beta, new double[6], cell));
            Crystal Of(params Atoms[] a) => new(cell, null, P1, "TensorAbsorptionTests", Color.Gray, new Matrix3D(), a, ("", "", "", ""), []);
            var (o1, o2) = (O("O1", 0, 0.1, 0.2, 0.3), O("O2", sub, 0.45, 0.7, 0.85));
            var both = Table(ElasticIonModel.IonScreened, Of(o1, o2), n, ds); var a = Table(ElasticIonModel.IonScreened, Of(o1), n, ds); var b = Table(ElasticIonModel.IonScreened, Of(o2), n, ds);
            foreach (var d in ds) Assert.True((both[d] - a[d] - b[d]).Magnitude <= 1e-12 * both[(0, 0, 0)].Magnitude, $"イオン、{d}");
            // Assert.True(Math.Abs(a[(0, 0, 0)].Real - b[(0, 0, 0)].Real) > 1e-3 * a[(0, 0, 0)].Real); // 中性とイオンで値が違う (試験が鈍くない) // 261225Cl 変更前
            Assert.True(a[(0, 0, 0)].Real > 0 && Math.Abs(a[(0, 0, 0)].Real - b[(0, 0, 0)].Real) <= 1e-12 * a[(0, 0, 0)].Real); // 261225Cl 変更: 中性とイオンで同じ値
        }
        // 元素が違えば、テンソルが同じでもまとめない
        {
            (int, double, double, double, double, double[]) s1 = (14, 0.1, 0.2, 0.3, 1.0, beta), s2 = (8, 0.45, 0.7, 0.85, 0.7, beta);
            var both = Table(BuildIn(cell, P1, s1, s2), n, ds); var a = Table(BuildIn(cell, P1, s1), n, ds); var b = Table(BuildIn(cell, P1, s2), n, ds);
            foreach (var d in ds) Assert.True((both[d] - a[d] - b[d]).Magnitude <= 1e-12 * both[(0, 0, 0)].Magnitude, $"元素、{d}");
        }
        for (int i = -1; i < 6; i++)
        {
            double[] other = [.. beta]; if (i >= 0) other[i] += i < 3 ? 0.02 : 0.005;
            (int, double, double, double, double, double[]) s1 = (14, 0.1, 0.2, 0.3, 1.0, beta), s2 = (14, 0.45, 0.7, 0.85, 0.7, other);
            var both = Table(BuildIn(cell, P1, s1, s2), n, ds); var a = Table(BuildIn(cell, P1, s1), n, ds); var b = Table(BuildIn(cell, P1, s2), n, ds);
            foreach (var d in ds) Assert.True((both[d] - a[d] - b[d]).Magnitude <= 1e-12 * both[(0, 0, 0)].Magnitude, $"成分 {i}、{d}");
            if (i >= 0) Assert.True(ds.Max(d => (both[d] - a[d] * (1 + 0.7 * Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * (0.35 * d.Item1 + 0.5 * d.Item2 + 0.55 * d.Item3)))).Magnitude) > 1e-3 * both[(0, 0, 0)].Magnitude, $"成分 {i}: 同じテンソルとみなしても値が変わらない (試験が鈍い)");
        }
    }

    /// <summary>吸収は入射の向きで値が変わる (設定が効いている)。向きの符号には依らない</summary>
    [Fact]
    public void UPrime_DependsOnTheDirection_NotOnItsSign()
    {
        var c = MakeAniso(); (int, int, int)[] d = [(0, 0, 0), (1, 1, 0), (0, 1, 2)];
        var n1 = new Vector3DBase(0.2, 0.3, 1); var n2 = new Vector3DBase(1, -0.2, 0.1);
        var a = Table(c, n1, d); var b = Table(c, n2, d); var m = Table(c, new Vector3DBase(-n1.X, -n1.Y, -n1.Z), d);
        Assert.True(d.Max(x => (a[x] - b[x]).Magnitude) > 0.02 * a[(0, 0, 0)].Magnitude);
        Assert.True(d.Max(x => (a[x] - m[x]).Magnitude) <= 1e-12 * a[(0, 0, 0)].Magnitude);
    }

    /// <summary>SAED の行列に入る値: 000 だけの波は I₀(t) = exp(−4π U′₀ t / P₀) で減衰する (符号・対角・係数 2)</summary>
    [Fact]
    public void SingleBeam_DecaysByTheMeanAbsorption()
    {
        var c = MakeAniso(); var b = new BetheMethod(c); Tensor(b, RotA);
        var zero = b.Beams[0]; Assert.Equal((0, 0, 0), zero.Index);
        object Call(string name, params object[] a) { var m = typeof(BetheMethod).GetMethods(BindingFlags.Instance | BindingFlags.Static | BindingFlags.NonPublic).Single(x => x.Name == name && x.GetParameters().Length == a.Length && x.GetParameters().Zip(a).All(p => p.First.ParameterType.IsInstanceOfType(p.Second))); return m.Invoke(m.IsStatic ? null : b, a); }
        var n = RotA.Inverse() * new Vector3DBase(0, 0, -1); var tensor = Call("GetTensorAbsorption", KV, ElasticIonModel.Neutral, AbsorptionElasticModel.TemariHybrid);
        var v = (Complex[])Call("GetTensorPotentialMatrix", new[] { zero }, tensor, n); Assert.Single(v); // 製品が対角に入れる値 (試験の中で作らない)
        var eig = (Complex[])Call("getEigenMatrix", new[] { zero }, v);
        double p0 = zero.P, u0 = Reference(c, KV, n, (0, 0, 0)).Real; // 独立の参照
        foreach (double t in new[] { 5.0, 20, 60 })
        {
            double intensity = Math.Pow(Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * eig[0] * t).Magnitude, 2), expect = Math.Exp(-4 * Math.PI * u0 * t / p0);
            Assert.True(Math.Abs(intensity / expect - 1) <= 4 * Math.PI * 1e-4 * u0 * t / p0 + 1e-12, $"t = {t}: {intensity:r} / {expect:r}"); // U′₀ の許容 1e-4 を指数に移した線
        }
        Assert.True(zero.Uimag.Real > 0 && Math.Abs(zero.Uimag.Imaginary) <= 1e-12 * zero.Uimag.Real);
    }

    /// <summary>公開したビームの Uimag (Spot 詳細・マクロの CSV・吸収ポテンシャル像が読む) は、計算に使った U′(+g)。旧式の値とは違う</summary>
    [Fact]
    public void BeamUimag_IsTheUsedValue()
    {
        var c = MakeAniso(); var b = new BetheMethod(c); var o = Tensor(b, RotA); var old = Legacy(new BetheMethod(c), RotA);
        var n = RotA.Inverse() * new Vector3DBase(0, 0, -1); // 通常の表面では内部の入射も表面の法線の向き
        // var t = Table(c, n, [.. o.Hkl.Select(x => (x.Item1, x.Item2, x.Item3))]); // 261230Cl 変更前
        var t = Table(c, n, o.Hkl); // 261230Cl 変更
        for (int i = 0; i < o.Hkl.Length; i++) Assert.True((o.Uimag[i] - t[o.Hkl[i]]).Magnitude <= 1e-12 * t[(0, 0, 0)].Magnitude, $"{o.Hkl[i]}");
        Assert.True(o.Uimag.Zip(old.Uimag).Max(p => (p.First - p.Second).Magnitude) > 0.02 * old.Uimag[0].Magnitude, "旧式と区別できない (試験が鈍い)");
        Assert.True(MaxDiff(o, old) > 1e-3, "強度が変わらない (試験が鈍い)");
    }

    /// <summary>等方の結晶では、設定によらずビット単位で同じ (旧の経路をそのまま使う)</summary>
    [Fact]
    public void IsotropicCrystal_IsBitIdentical()
    {
        var a = Legacy(new BetheMethod(MakeIso()), RotA); var b = Tensor(new BetheMethod(MakeIso()), RotA);
        Assert.Equal(a.Hkl, b.Hkl); Assert.Equal(a.Psi, b.Psi); Assert.Equal(a.Uimag, b.Uimag);
    }

    /// <summary>異方性のサイトと混在する等方のサイトは、同じ等方のテンソルを異方性の表記で書いたサイトと同じ値。面内の G (n に垂直) では従来の等方の式とも一致 (従来の式は G を面内に置く近似)</summary>
    [Fact]
    public void IsotropicSites_AreTheSameTensorFormula()
    {
        double u = 0.006 / (8 * Math.PI * Math.PI); var o = At("O1", 8, 0.61, 0.07, 0.45, 0.8, Aniso(Rotated(8e-5, 8e-5, 3e-4, 2)));
        var asIso = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Iso(0.006)), o); var asAniso = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(new double[,] { { u, 0, 0 }, { 0, u, 0 }, { 0, 0, u } })), o);
        (int, int, int)[] ds = [(0, 0, 0), (1, 0, 0), (2, 1, -3), (-1, 4, 2)]; var n = new Vector3DBase(0.2, 0.3, 1);
        var a = Table(asIso, n, ds); var b = Table(asAniso, n, ds);
        foreach (var d in ds) Assert.True((a[d] - b[d]).Magnitude <= 1e-10 * a[(0, 0, 0)].Magnitude, $"{d}");
        AssertSame(Tensor(new BetheMethod(asAniso), RotA), Tensor(new BetheMethod(asIso), RotA), 1e-9, "SAED");
        // 等方のサイトだけの寄与 (全体 − 異方性のサイトだけ) = 従来の等方の式 (面内の G)
        var only = Build(o); var axis = new Vector3DBase(asIso.A_Axis.X, asIso.A_Axis.Y, asIso.A_Axis.Z); (int, int, int)[] plane = [(0, 0, 0), (0, 1, 0), (0, 2, -1), (0, -3, 4)]; var t = Table(asIso, axis, plane); var to = Table(only, axis, plane); var iso = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Iso(0.006))); var g = new BetheMethod(iso);
        foreach (var d in plane) Assert.True((t[d] - to[d] - g.getU(KV, new BetheMethod.Beam(d, iso.MatrixInverseTransposed * d)).Imag).Magnitude <= 2e-4 * t[(0, 0, 0)].Magnitude, $"従来の等方 {d}");
    }

    /// <summary>旧式の設定では、以前の SAED と同じ (Tensor の設定で計算した後に戻しても、新しい個体でも)</summary>
    [Fact]
    public void DirectionalB_IsUnchangedByTheTensorRun()
    {
        var c = MakeAniso(); var b = new BetheMethod(c);
        var first = Legacy(b, RotA); Tensor(b, RotA); var again = Legacy(b, RotA); var fresh = Legacy(new BetheMethod(c), RotA);
        AssertSame(first, again, 0, "旧 → Tensor → 旧"); AssertSame(fresh, again, 0, "新しい個体");
    }

    /// <summary>261201Cl 追加: 既定は Tensor (作者の決定)。何も設定しない SAED・HRTEM・PED が Tensor の値で、従来の値ではない</summary>
    [Fact]
    public void Default_IsTensor()
    {
        Assert.Equal(AnisotropicAbsorptionModel.Tensor, BetheMethod.AnisotropicAbsorption);
        // var c = MakeAniso(); double Max(Out a, Out b) => a.Psi.Zip(b.Psi).Max(x => (x.First - x.Second).Magnitude); // 261230Cl 変更前 (Max は MaxDiff と同じ計算)
        var c = MakeAniso(); // 261230Cl 変更
        var plain = Saed(new BetheMethod(c), RotA); var tensor = Tensor(new BetheMethod(c), RotA); var legacy = Legacy(new BetheMethod(c), RotA);
        // AssertSame(tensor, plain, 0, "SAED の既定"); Assert.True(Max(plain, legacy) > 1e-4, "従来と違う"); // 261230Cl 変更前
        AssertSame(tensor, plain, 0, "SAED の既定"); Assert.True(MaxDiff(plain, legacy) > 1e-4, "従来と違う"); // 261230Cl 変更
        Assert.Equal(With(AnisotropicAbsorptionModel.Tensor, () => Hrtem(new BetheMethod(c), true)), Hrtem(new BetheMethod(c), true));
        var ped = new BetheMethod(c).GetPrecessionElectronDiffraction(40, KV, RotA, 30, 0.04, 4); var pedT = With(AnisotropicAbsorptionModel.Tensor, () => new BetheMethod(c).GetPrecessionElectronDiffraction(40, KV, RotA, 30, 0.04, 4));
        Assert.Equal(pedT.Select(x => (x.H, x.K, x.L)), ped.Select(x => (x.H, x.K, x.L))); Assert.True(pedT.Zip(ped).Max(x => (x.First.Psi - x.Second.Psi).Magnitude + (x.First.Uimag - x.Second.Uimag).Magnitude) <= 1e-12, "PED の既定"); // 固有値分解の丸めは実行ごとに違う
        var pedL = With(AnisotropicAbsorptionModel.DirectionalB, () => new BetheMethod(c).GetPrecessionElectronDiffraction(40, KV, RotA, 30, 0.04, 4)).ToDictionary(x => x.Index, x => x.Psi); Assert.True(ped.Max(x => (x.Psi - pedL[x.Index]).Magnitude) > 1e-4, "PED: 従来と違う");
    }

    // /// <summary>Tensor に設定しても (同じ個体で Tensor の SAED を計算した後も)、平行ビームと PED の外の経路は変わらない: CBED・STEM・EBSD・公開の getU・平均吸収長。 // 261207Cl 変更前
    /// <summary>Tensor に設定しても (同じ個体で Tensor の SAED を計算した後も)、Tensor を使わない経路は変わらない: EBSD・公開の getU・平均吸収長 (261207Cl: CBED と STEM は Tensor を使うので外した。Cbed_UsesTensor・Stem_UsesTensor)。
    /// 比べる線は、同じ設定の 2 回の間の揺れの線 (CBED 1e-12、STEM 1e-9、EBSD 1e-10 × 最大)。物理の 1 % の線は、意図しない変更を見逃すので使わない</summary>
    [Fact]
    public void OtherPaths_AreUnchanged()
    {
        var c = MakeAniso(); var rot = RotA;
        T Run<T>(AnisotropicAbsorptionModel m, Func<BetheMethod, T> f) => With(m, () => { var b = new BetheMethod(c); if (m == AnisotropicAbsorptionModel.Tensor) Saed(b, rot); return f(b); });
        void Same(Func<BetheMethod, double[]> f, double tol, string what)
        {
            var a = Run(AnisotropicAbsorptionModel.DirectionalB, f); var t = Run(AnisotropicAbsorptionModel.Tensor, f); double scale = a.Max(Math.Abs);
            Assert.True(scale > 0 && a.All(double.IsFinite) && a.Length == t.Length, what); Assert.True(a.Zip(t).Max(x => Math.Abs(x.First - x.Second)) <= tol * scale, what);
        }
        // var (h0, d0) = Run(AnisotropicAbsorptionModel.DirectionalB, b => DynamicalRuns.Cbed(b, rot, KV)); var (h1, d1) = Run(AnisotropicAbsorptionModel.Tensor, b => DynamicalRuns.Cbed(b, rot, KV)); // 261202Cl 変更前 (2 行): CBED も Tensor を使うようになった (Cbed_UsesTensor)
        // Assert.Equal(h0, h1); Assert.True(d0.Any(x => x.Magnitude > 0.1) && d0.Zip(d1).Max(q => (q.First - q.Second).Magnitude) <= 1e-12, "CBED");
        // Same(b => DynamicalRuns.Stem(b, rot, KV), 1e-9, "STEM"); Same(b => DynamicalRuns.Ebsd(b, KV), 1e-10, "EBSD"); // 261207Cl 変更前: STEM も Tensor を使うようになった (Stem_UsesTensor)
        Same(b => DynamicalRuns.Ebsd(b, KV), 1e-10, "EBSD"); // 261207Cl 変更
        (Complex, Complex)[] U(AnisotropicAbsorptionModel m) => With(m, () => { var b = new BetheMethod(c); return new[] { (1, 0, 0), (0, 1, 1), (2, -1, 1) }.Select(i => { var r = b.getU(200, new BetheMethod.Beam(i, c.MatrixInverseTransposed * i)); return (r.Real, r.Imag); }).ToArray(); });
        Assert.Equal(U(AnisotropicAbsorptionModel.DirectionalB), U(AnisotropicAbsorptionModel.Tensor));
        // 同じ個体で SAED(Tensor) の後に公開の getU を呼んでも、新しい個体の値と同じ (記憶に混ざらない)
        var shared = new BetheMethod(c); Tensor(shared, rot);
        var u1 = shared.getU(KV, new BetheMethod.Beam((1, 0, 0), c.MatrixInverseTransposed * (1, 0, 0))); var u2 = new BetheMethod(c).getU(KV, new BetheMethod.Beam((1, 0, 0), c.MatrixInverseTransposed * (1, 0, 0)));
        Assert.Equal(u2, u1);
        Assert.Equal(new BetheMethod(c).MeanAbsorptionLengthNm([20, 200]), With(AnisotropicAbsorptionModel.Tensor, () => shared.MeanAbsorptionLengthNm([20, 200])));
    }

    /// <summary>261202Cl 追加 (B1 の続き、設計書 §8): CBED も Tensor を使う。既定 (何も設定しない) は Tensor で、従来 (DirectionalB) と違い、結果に使った形が残る。
    /// 円盤の中心の画素 (9×9 の中心 = 晶帯軸の向き) は節点 (0, 0) にちょうど乗るので、同じ向き・本数・厚さの SAED の Tensor と強度が一致する
    /// (ビーム選択・U′ の向き・弾性の部分・補間の重みの取り違えを捕まえる。伝播の解き方が違うので線は 1e-9)。DirectionalB に戻すと、新しい個体の従来の値と 1e-12 以内で同じ (261230Cl 訂正)</summary>
    [Fact]
    public void Cbed_UsesTensor()
    {
        var c = MakeAniso(); var rot = RotA;
        var bT = new BetheMethod(c); var (hT, dT) = DynamicalRuns.Cbed(bT, rot, KV); var detailT = bT.ResultCbed.AbsorptionDetail;
        var bL = new BetheMethod(c); var (hL, dL) = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Cbed(bL, rot, KV));
        Assert.Equal(hL, hT); Assert.StartsWith("tensor absorption", detailT); Assert.Equal("", bL.ResultCbed.AbsorptionDetail);
        Assert.True(dT.Zip(dL).Max(q => (q.First - q.Second).Magnitude) > 1e-4, "CBED: 従来と違う");
        // 同じ個体で Tensor の後に DirectionalB = 新しい個体の DirectionalB (1e-12 以内) (261230Cl 訂正)
        var (hL2, dL2) = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Cbed(bT, rot, KV));
        Assert.Equal(hL, hL2); Assert.True(dL.Zip(dL2).Max(q => (q.First - q.Second).Magnitude) <= 1e-12, "Tensor の後の DirectionalB"); // 同じ設定の 2 回の揺れの線 (OtherPaths と同じ)
        // 中心の画素 (81 画素の 40 番、厚さの先頭 20 nm) の強度 = SAED の Tensor (同じ 40 本・20 nm)。並びは [厚さ][反射][画素]
        var saed = Tensor(new BetheMethod(c), rot, 20, 40);
        Assert.Equal(saed.Hkl.OrderBy(x => x), hT.OrderBy(x => x));
        var cbedI = hT.Select((h, g) => (h, I: Sq(dT[g * 81 + 40]))).ToDictionary(x => x.h, x => x.I);
        double worst = saed.Hkl.Select((h, i) => Math.Abs(Sq(saed.Psi[i]) - cbedI[h])).Max();
        Assert.True(saed.Psi.Max(Sq) > 0.1 && worst <= 1e-9, $"中心の画素と SAED の Tensor の差 {worst:e2}");
        static double Sq(Complex z) => z.Real * z.Real + z.Imaginary * z.Imaginary;
    }

    /// <summary>261202Cl 追加 (B1 の続き): 等方の結晶の CBED は Tensor でも従来と同じ (節点の表を作らない。線は同じ設定の 2 回の揺れ 1e-12)・結果の形は ""。
    /// 晶帯軸の対称で代表だけを解く設定 (CbedLegacyUseSymmetry) を入れても、異方性の Tensor の経路で解く (対称の省略の判定そのものは、対称の無いこの P1 の結晶では試せない)</summary>
    [Fact]
    public void Cbed_IsotropicUnchanged()
    {
        var c = MakeIso(); var rot = RotA;
        var bT = new BetheMethod(c); var (hT, dT) = DynamicalRuns.Cbed(bT, rot, KV);
        var bL = new BetheMethod(c); var (hL, dL) = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Cbed(bL, rot, KV));
        Assert.Equal(hL, hT); Assert.True(dL.Any(x => x.Magnitude > 0.1) && dL.Zip(dT).Max(q => (q.First - q.Second).Magnitude) <= 1e-12, "等方"); Assert.Equal("", bT.ResultCbed.AbsorptionDetail);
        var bs = new BetheMethod(MakeAniso()) { CbedLegacyUseSymmetry = true }; DynamicalRuns.Cbed(bs, rot, KV);
        Assert.StartsWith("tensor absorption", bs.ResultCbed.AbsorptionDetail);
    }

    /// <summary>261202Cl 追加 (codex2 第 44 回の指摘): 局所法線・中心から 60° を超える広角・節点の表の予算を超えたとき (全方向で直接) でも Tensor で解ける。
    /// 結果のビームの Uimag は円盤の中心の U′(+g) (= 同じ向き・同じ本数の SAED の Tensor の Uimag)。直接の経路は節点の補間と、補間の誤差の範囲で一致する (同じ式)</summary>
    [Fact]
    public void Cbed_Tensor_LocalNormal_WideAngle_Direct_AndCenterUimag()
    {
        var c = MakeAniso(); var rot = RotA;
        // static bool Finite(Complex[] d) => d.All(z => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary)); // 261230Cl 変更前
        static bool Finite(Complex[] d) => d.All(Complex.IsFinite); // 261230Cl 変更
        // 中心の U′
        var b0 = new BetheMethod(c); var (h0, d0) = DynamicalRuns.Cbed(b0, rot, KV);
        var saed = Tensor(new BetheMethod(c), rot, 20, 40);
        var cu = b0.ResultCbed.Beams.ToDictionary(x => ((int, int, int))x.Index, x => x.Uimag);
        double u0 = saed.Uimag.Max(x => x.Magnitude);
        Assert.True(u0 > 0 && saed.Hkl.Select((h, i) => (saed.Uimag[i] - cu[h]).Magnitude).Max() <= 1e-12 * u0, "中心の U′");
        // 局所法線: 例外なく Tensor の経路
        var bl = new BetheMethod(c) { UseLocalSurfacePerBeamDirection = true }; var (_, dl) = DynamicalRuns.Cbed(bl, rot, KV);
        Assert.StartsWith("tensor absorption", bl.ResultCbed.AbsorptionDetail); Assert.True(Finite(dl), "局所法線");
        // 偶数の分割 (中心の画素が無い。節点の中心は公称の入射 (0, 0, −1) から作る)
        var be = new BetheMethod(c); var (_, de) = DynamicalRuns.CbedAt(be, rot, KV, 40, 8, 0.008);
        Assert.StartsWith("tensor absorption", be.ResultCbed.AbsorptionDetail); Assert.True(Finite(de), "偶数の分割");
        // 広角 (縁の画素の中心で sin 0.88 ≈ 62°、円の中の斜めの画素は最大 sin 0.99。中心から 60° を超える方向がある): 例外なく解け、その方向は直接求める
        var bw = new BetheMethod(c); var (_, dw) = DynamicalRuns.CbedAt(bw, rot, KV, 40, 9, 0.88);
        Assert.Contains("computed directly", bw.ResultCbed.AbsorptionDetail); Assert.True(Finite(dw), "広角");
        // 表の予算を超えたとき: 全方向で直接
        var saved = BetheMethod.CbedAbsorptionNodes.NodeByteLimit;
        try
        {
            BetheMethod.CbedAbsorptionNodes.NodeByteLimit = 1;
            var bd = new BetheMethod(c); var (hd, dd) = DynamicalRuns.Cbed(bd, rot, KV);
            Assert.Contains("every direction is computed directly", bd.ResultCbed.AbsorptionDetail);
            Assert.Equal(h0, hd);
            double scale = d0.Max(z => z.Magnitude);
            Assert.True(d0.Zip(dd).Max(q => (q.First - q.Second).Magnitude) <= 1e-4 * scale, "直接 = 補間 (補間の誤差の範囲)");
        }
        finally { BetheMethod.CbedAbsorptionNodes.NodeByteLimit = saved; }
    }

    /// <summary>261207Cl 追加 (B1 の STEM、設計書 §9): STEM のプローブの伝播も Tensor を使う。既定 (何も設定しない) は Tensor で、従来 (DirectionalB) と違い、結果に使った形が残る。
    /// 同じ個体で Tensor の後に DirectionalB に戻すと、新しい個体の従来の値と同じ (線は同じ設定の 2 回の揺れ 1e-9 × 最大、OtherPaths と同じ)。
    /// 節点の表の予算を超えたとき (全方向で直接) は補間と、補間の誤差の範囲で一致する (同じ式、補間の重み・向きの取り違えを捕まえる)</summary>
    [Fact]
    public void Stem_UsesTensor()
    {
        var c = MakeAniso(); var rot = RotA;
        static double MaxAbsDiff(double[] a, double[] b) => a.Zip(b).Max(x => Math.Abs(x.First - x.Second));
        var bT = new BetheMethod(c); var iT = DynamicalRuns.Stem(bT, rot, KV); var detailT = bT.ResultStem.AbsorptionDetail;
        var bL = new BetheMethod(c); var iL = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Stem(bL, rot, KV));
        double scale = iL.Max(Math.Abs);
        Assert.True(scale > 0 && iT.All(double.IsFinite) && iT.Length == iL.Length, "STEM の像");
        Assert.StartsWith("tensor absorption", detailT); Assert.Equal("", bL.ResultStem.AbsorptionDetail);
        Assert.True(MaxAbsDiff(iT, iL) > 1e-4 * scale, $"STEM: 従来と違う ({MaxAbsDiff(iT, iL) / scale:e2})");
        var iL2 = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Stem(bT, rot, KV));
        Assert.True(MaxAbsDiff(iL, iL2) <= 1e-9 * scale, "Tensor の後の DirectionalB"); Assert.Equal("", bT.ResultStem.AbsorptionDetail);
        var saved = BetheMethod.CbedAbsorptionNodes.NodeByteLimit;
        try
        {
            BetheMethod.CbedAbsorptionNodes.NodeByteLimit = 1;
            var bd = new BetheMethod(c); var id = DynamicalRuns.Stem(bd, rot, KV);
            Assert.Contains("every direction is computed directly", bd.ResultStem.AbsorptionDetail);
            Assert.True(MaxAbsDiff(iT, id) <= 1e-4 * scale, $"直接 = 補間 ({MaxAbsDiff(iT, id) / scale:e2})");
            Assert.True(MaxAbsDiff(iT, id) < 0.1 * MaxAbsDiff(iT, iL), "補間の誤差は Tensor と従来の差より十分小さい");
        }
        finally { BetheMethod.CbedAbsorptionNodes.NodeByteLimit = saved; }
    }

    /// <summary>261207Cl 追加 (B1 の STEM): 等方の結晶の STEM は Tensor でも従来と同じ (節点の表を作らない。線は同じ設定の 2 回の揺れ 1e-9 × 最大)・結果の形は ""</summary>
    [Fact]
    public void Stem_IsotropicUnchanged()
    {
        var c = MakeIso(); var rot = RotA;
        var bT = new BetheMethod(c); var iT = DynamicalRuns.Stem(bT, rot, KV);
        var bL = new BetheMethod(c); var iL = With(AnisotropicAbsorptionModel.DirectionalB, () => DynamicalRuns.Stem(bL, rot, KV));
        double scale = iL.Max(Math.Abs);
        Assert.True(scale > 0 && iT.Length == iL.Length && iT.Zip(iL).Max(x => Math.Abs(x.First - x.Second)) <= 1e-9 * scale, "等方");
        Assert.Equal("", bT.ResultStem.AbsorptionDetail);
    }

    /// <summary>回転 A → B → A・厚さだけ・電圧・本数・設定の切り替え: 使い回した個体と新しい個体が一致 (向きや設定の値が混ざらない)</summary>
    [Fact]
    public void Sequence_MatchesAFreshInstance()
    {
        var c = MakeAniso(); var b = new BetheMethod(c);
        var fresh = new Func<Matrix3D, double, int, double, Out>((r, t, n, kv) => Tensor(new BetheMethod(c), r, t, n, kv));
        foreach (var (r, t, n, kv) in new[] { (RotA, 30.0, 40, 20.0), (RotB, 30, 40, 20), (RotA, 30, 40, 20), (RotA, 55, 40, 20), (RotA, 55, 25, 20), (RotA, 55, 25, 200), (RotB, 30, 25, 200), (RotA, 30, 40, 20) })
            AssertSame(fresh(r, t, n, kv), Tensor(b, r, t, n, kv), 1e-12, $"t {t} n {n} kV {kv}");
        // 設定の切り替えの間
        Legacy(b, RotA); AssertSame(fresh(RotA, 30, 40, 20), Tensor(b, RotA), 1e-12, "旧 → Tensor");
        Assert.True(MaxDiff(fresh(RotA, 30, 40, 20), fresh(RotB, 30, 40, 20)) > 1e-2); // 向きで違う (試験が鈍くない)
    }

    /// <summary>吸収の模型・イオンの模型を替えると、使い回した個体も新しい個体の値になる (前の模型の表を使わない)。模型で値が違うことも</summary>
    [Fact]
    public void ModelSwitch_MatchesAFreshInstance()
    {
        // 酸素を 2- のイオンのエントリ (SubNumberElectron) で持つ結晶
        int sub = Enumerable.Range(0, AtomStatic.ElectronScatteringPeng[8].Length).First(i => AtomStatic.ElectronScatteringPeng[8][i].Valence != 0);
        var c = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(Rotated(4e-5, 9e-5, 2.2e-4, 1))), new Atoms("O1", 8, 0, sub, null, P1, new Vector3DBase(0.61, 0.07, 0.45), new Vector3DBase(0, 0, 0), 0.8, 0, Aniso(Rotated(8e-5, 8e-5, 3e-4, 2))));
        var b = new BetheMethod(c); var (ion, abs) = (BetheMethod.ElasticIonModel, BetheMethod.AbsorptionElasticModel);
        try
        {
            Out? prev = null; AbsorptionElasticModel prevA = default;
            foreach (var (i, a) in new[] { (ElasticIonModel.Neutral, AbsorptionElasticModel.TemariHybrid), (ElasticIonModel.Neutral, AbsorptionElasticModel.PengTail), (ElasticIonModel.IonScreened, AbsorptionElasticModel.PengTail), (ElasticIonModel.IonScreened, AbsorptionElasticModel.TemariHybrid), (ElasticIonModel.Neutral, AbsorptionElasticModel.TemariHybrid) })
            {
                (BetheMethod.ElasticIonModel, BetheMethod.AbsorptionElasticModel) = (i, a);
                var got = Tensor(b, RotA); AssertSame(Tensor(new BetheMethod(c), RotA), got, 1e-12, $"{i} {a}");
                // if (prev is { } p) Assert.True(Math.Abs(p.Uimag[0].Real - got.Uimag[0].Real) > 1e-5 * got.Uimag[0].Real, $"{i} {a}: 000 の U′ が前の模型と同じ (試験が鈍い)"); // 261225Cl 変更前
                // 261225Cl 変更: U′ を変えるのは吸収の模型だけ (イオンの模型は、いつも中性原子の因子を使う吸収を変えない)
                if (prev is { } p) Assert.True(a == prevA ? MaxDiff(p, got) > 1e-5 && Math.Abs(p.Uimag[0].Real - got.Uimag[0].Real) <= 1e-12 * got.Uimag[0].Real
                    : Math.Abs(p.Uimag[0].Real - got.Uimag[0].Real) > 1e-5 * got.Uimag[0].Real, $"{i} {a}: 前の模型との違いが想定と違う");
                (prev, prevA) = (got, a);
            }
        }
        finally { (BetheMethod.ElasticIonModel, BetheMethod.AbsorptionElasticModel) = (ion, abs); }
    }

    /// <summary>厚さだけの変更は、固有解を作り直さない (同じ Beams 配列を返す)。向き・設定が変われば作り直す</summary>
    [Fact]
    public void ThicknessOnly_ReusesTheEigenSolution()
    {
        var c = MakeAniso(); var b = new BetheMethod(c);
        BetheMethod.Beam[] First() => With(AnisotropicAbsorptionModel.Tensor, () => b.GetDifractedBeamAmpriltudes(40, KV, RotA, 30));
        var b1 = First(); var b2 = With(AnisotropicAbsorptionModel.Tensor, () => b.GetDifractedBeamAmpriltudes(40, KV, RotA, 60));
        Assert.Same(b1, b2);
        var b3 = With(AnisotropicAbsorptionModel.DirectionalB, () => b.GetDifractedBeamAmpriltudes(40, KV, RotA, 60));
        Assert.NotSame(b1, b3);
        var b4 = With(AnisotropicAbsorptionModel.Tensor, () => b.GetDifractedBeamAmpriltudes(40, KV, RotB, 60));
        Assert.NotSame(b3, b4);
    }

    /// <summary>異方性の B を編集して通知した後は、使い回した個体も編集後の結晶の新しい個体と一致 (⑧ B の構造の版)。編集前の計算とは違う</summary>
    [Fact]
    public void StructureEdit_IsSeenByTheNextRun()
    {
        var c = MakeAniso(); var b = new BetheMethod(c); var before = Tensor(b, RotA);
        c.Atoms[1].Dsf = Aniso(Rotated(2e-4, 6e-5, 6e-5, 9)); c.NotifyStructureChanged();
        var after = Tensor(b, RotA); var fresh = Tensor(new BetheMethod(c), RotA);
        AssertSame(fresh, after, 1e-12, "編集の後");
        Assert.True(MaxDiff(before, after) > 1e-3);
        c.Atoms[0].Occ = 0.6; c.NotifyStructureChanged();
        AssertSame(Tensor(new BetheMethod(c), RotA), Tensor(b, RotA), 1e-12, "占有率の編集の後");
    }

    /// <summary>有意に負の主値 (非物理な ADP) のサイトは従来の式のまま。B = 0 のサイトは吸収 0。有限で、例外にならない</summary>
    [Fact]
    public void UnphysicalAndZeroSites_AreHandled()
    {
        var bad = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(Rotated(-5e-5, 1e-4, 1e-4, 5))), At("O1", 8, 0.61, 0.07, 0.45, 1, Aniso(Rotated(0, 0, 0, 6))), At("O2", 8, 0.33, 0.72, 0.81, 1, Iso(0)));
        var t = Tensor(new BetheMethod(bad), RotA); var l = Legacy(new BetheMethod(bad), RotA);
        // Assert.All(t.Psi, z => Assert.True(double.IsFinite(z.Real) && double.IsFinite(z.Imaginary))); // 261230Cl 変更前
        Assert.All(t.Psi, z => Assert.True(Complex.IsFinite(z))); // 261230Cl 変更
        AssertSame(l, t, 0, "負の主値だけの結晶では旧の経路と同じ"); // 異方性として扱えるサイトが無い
        // 主値が負の異方性のサイトと、正常な等方のサイトだけの結晶: テンソルを使うサイトが無いので、従来の経路とビット一致 (等方のサイトの式も変えない)
        var badIso = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(Rotated(-5e-5, 1e-4, 1e-4, 5))), At("O1", 8, 0.61, 0.07, 0.45, 1, Iso(0.007)));
        AssertSame(Legacy(new BetheMethod(badIso), RotA), Tensor(new BetheMethod(badIso), RotA), 0, "負の主値 + 等方");
        // 階数 1 (1 方向だけの変位) は受け付ける
        var rank1 = Build(At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(Rotated(0, 0, 2e-4, 7))), At("O1", 8, 0.61, 0.07, 0.45, 1, Iso(0.007)));
        var r = Tensor(new BetheMethod(rank1), RotA);
        // Assert.All(r.Psi, z => Assert.True(double.IsFinite(z.Real) && double.IsFinite(z.Imaginary))); // 261230Cl 変更前
        Assert.All(r.Psi, z => Assert.True(Complex.IsFinite(z))); // 261230Cl 変更
        Assert.True(MaxDiff(r, Legacy(new BetheMethod(rank1), RotA)) > 1e-4);
    }

    /// <summary>原子を直接編集して ClearUCache だけを呼んだ後 (NotifyStructureChanged なし。公開の契約) も、新しい個体と一致。ADP と占有率で</summary>
    [Fact]
    public void DirectEditThenClearUCache_MatchesAFreshInstance()
    {
        foreach (var edit in new Action<Crystal>[] { c => c.Atoms[1].Dsf = Aniso(Rotated(2e-4, 6e-5, 6e-5, 9)), c => c.Atoms[0].Occ = 0.6 })
        {
            var c = MakeAniso(); var b = new BetheMethod(c); var before = Tensor(b, RotA); var version = c.StructureVersion;
            edit(c); b.ClearUCache(); Assert.Equal(version, c.StructureVersion); // 通知を通らない編集
            var after = Tensor(b, RotA); AssertSame(Tensor(new BetheMethod(c), RotA), after, 1e-12, "直接の編集 + ClearUCache");
            Assert.True(MaxDiff(before, after) > 1e-3, "編集で強度が変わらない (試験が鈍い)");
        }
    }

    /// <summary>異方性の成分の一部が欠測 (CIF の ?、NaN) のサイトと、Biso が NaN の等方のサイトは従来の扱い。残りの異方性のサイトはテンソルのまま、全体は有限</summary>
    [Fact]
    public void MissingTensorComponents_FallBackAndStayFinite()
    {
        var good = At("Si1", 14, 0.12, 0.21, 0.33, 1, Aniso(Rotated(4e-5, 9e-5, 2.2e-4, 1)));
        for (int k = 0; k < 7; k++)
        {
            var beta = BetaOf(Rotated(8e-5, 8e-5, 3e-4, 2)); if (k < 6) beta[k] = double.NaN;
            var d = k == 6 ? Iso(double.NaN) : AnisoBeta(beta);
            var c = Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, d));
            var t = Tensor(new BetheMethod(c), RotA); var l = Legacy(new BetheMethod(c), RotA);
            // Assert.All(t.Psi, z => Assert.True(double.IsFinite(z.Real) && double.IsFinite(z.Imaginary), $"{k}")); // 261230Cl 変更前 (2 行)
            // Assert.All(t.Uimag, z => Assert.True(double.IsFinite(z.Real) && double.IsFinite(z.Imaginary), $"{k}"));
            Assert.All(t.Psi, z => Assert.True(Complex.IsFinite(z), $"{k}")); // 261230Cl 変更
            Assert.All(t.Uimag, z => Assert.True(Complex.IsFinite(z), $"{k}")); // 261230Cl 変更
            // 欠測のサイトの寄与は従来の値: 全体の U′ − 正常なサイトだけの U′ = 従来の式の (全体 − 正常なサイトだけ)
            var only = Build(good); var n = new Vector3DBase(0.2, 0.3, 1); (int, int, int)[] ds = [(0, 0, 0), (1, 0, 0), (0, 1, 1)];
            var tAll = Table(c, n, ds); var tOnly = Table(only, n, ds); var (bAll, bOnly) = (new BetheMethod(c), new BetheMethod(only));
            foreach (var x in ds)
            {
                Complex U(BetheMethod b, Crystal cr) => b.getU(KV, new BetheMethod.Beam(x, cr.MatrixInverseTransposed * x)).Imag;
                Assert.True((tAll[x] - tOnly[x] - (U(bAll, c) - U(bOnly, only))).Magnitude <= 1e-12 * tOnly[(0, 0, 0)].Magnitude, $"{k} {x}");
            }
            Assert.True(MaxDiff(t, l) > 1e-4, $"{k}: 正常なサイトのテンソルが効いていない");
        }
        // 主値が負のサイト (従来の式) で、g の方向の B が負の反射: その寄与は B = 0 と同じ (getU と同じ規則)。従来の getU とも一致
        {
            var badBeta = new double[] { -0.004, 0.006, 0.005, 0, 0, 0 }; var bad = Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, AnisoBeta(badBeta))); var only2 = Build(good); var n = new Vector3DBase(0.2, 0.3, 1); (int, int, int)[] ds = [(0, 0, 0), (3, 0, 0), (0, 3, 0)];
            var tBad = Table(bad, n, ds); var tGood = Table(only2, n, ds); Complex U(Crystal cr, (int, int, int) x) => new BetheMethod(cr).getU(KV, new BetheMethod.Beam(x, cr.MatrixInverseTransposed * x)).Imag;
            foreach (var x in ds) Assert.True((tBad[x] - tGood[x] - (U(bad, x) - U(only2, x))).Magnitude <= 1e-12 * tGood[(0, 0, 0)].Magnitude, $"負の主値 {x}");
            Assert.True((tBad[(3, 0, 0)] - tGood[(3, 0, 0)]).Magnitude <= 1e-12 * tGood[(0, 0, 0)].Magnitude, "a* の方向は B < 0 なので寄与 0"); Assert.True((tBad[(0, 3, 0)] - tGood[(0, 3, 0)]).Magnitude > 1e-3 * tGood[(0, 0, 0)].Magnitude);
        }
        // 正常な異方性のサイトと混在する、負の等方 B のサイト: B が 0 のサイトと同じ (getU と同じ規則)
        // (負の等方 B の原子に、使わない異方性の値が残っていても = CIF に U_iso と U_ij の両方がある)
        var left = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, -0.008, 0, BetaOf(Rotated(8e-5, 8e-5, 3e-4, 2)), new double[6], Cell); Assert.NotEqual(0, left.B11);
        AssertSame(Tensor(new BetheMethod(Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, Iso(0)))), RotA), Tensor(new BetheMethod(Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, left))), RotA), 0, "負の等方 B (異方性の値が残る)");
        var neg = Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, Iso(-0.008))); var zero = Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, Iso(0)));
        AssertSame(Tensor(new BetheMethod(zero), RotA), Tensor(new BetheMethod(neg), RotA), 0, "負の等方 B");
        Assert.True(MaxDiff(Tensor(new BetheMethod(zero), RotA), Tensor(new BetheMethod(Build(good, At("O1", 8, 0.61, 0.07, 0.45, 0.8, Iso(0.008)))), RotA)) > 1e-3);
    }

    /// <summary>弾性だけの口 (Tensor の行列が使う) は、公開の getU の実部とビット一致・虚部 0。記憶は別で、弾性だけを先に求めても、公開の getU は吸収を含む値を返す (逆順も)</summary>
    [Fact]
    public void ElasticOnly_MatchesGetU_AndIsCachedSeparately()
    {
        var c = MakeAniso(); var core = typeof(BetheMethod).GetMethod("GetUCore", BindingFlags.Instance | BindingFlags.NonPublic);
        foreach (bool elasticFirst in new[] { true, false })
        {
            var b = new BetheMethod(c);
            foreach (var i in new[] { (0, 0, 0), (1, 0, 0), (-2, 1, 3) })
            {
                BetheMethod.Beam G() => new(i, c.MatrixInverseTransposed * i);
                (Complex Real, Complex Imag) E() => ((Complex, Complex))core.Invoke(b, [KV, G(), null, double.NaN, double.NaN, 60, 20, true, false, true]);
                var fresh = new BetheMethod(c).getU(KV, G()); (Complex Real, Complex Imag) e = default, u = default;
                for (int k = 0; k < 2; k++) { if (elasticFirst == (k == 0)) e = E(); else u = b.getU(KV, G()); }
                Assert.Equal(fresh, u); Assert.Equal(fresh.Real, e.Real); Assert.Equal(Complex.Zero, e.Imag); Assert.NotEqual(Complex.Zero, u.Imag);
                Assert.Equal(u, b.getU(KV, G())); Assert.Equal(e, E()); // 2 度目 (記憶から)
            }
        }
    }

    /// <summary>|G| が同じで、入射との角や外側の DW が違う反射を 1 度に求めても、それぞれが自分の向き・自分の M(G) の値 (動径の積和は |G| で共有する)。求める順に依らない</summary>
    [Fact]
    public void ReflectionsOfTheSameLength_KeepTheirOwnDirections()
    {
        (double, double, double, double, double, double) cell = (0.5, 0.5, 0.5, Math.PI / 2, Math.PI / 2, Math.PI / 2); double b1 = 2 * Math.PI * Math.PI * 6e-5 / 0.25, b3 = 2 * Math.PI * Math.PI * 3.5e-4 / 0.25; // U = diag(u, u, v)
        var c = BuildIn(cell, P1, (14, 0, 0, 0, 1.0, [b1, b1, b3, 0, 0, 0])); var n = new Vector3DBase(c.A_Axis.X, c.A_Axis.Y, c.A_Axis.Z);
        foreach (int h in new[] { 2, 6 })
        {
            (int, int, int)[] ds = [(0, 0, 0), (h, 0, 0), (0, h, 0), (0, 0, h), (0, -h, 0), (0, 0, -h)]; double u0 = Reference(c, KV, n, (0, 0, 0)).Magnitude;
            foreach (var order in new[] { ds, [.. ds.Reverse()] })
            {
                var t = Table(c, n, order);
                foreach (var d in ds) Assert.True((t[d] - Reference(c, KV, n, d)).Magnitude <= 1e-4 * u0, $"{d}: {(t[d] - Reference(c, KV, n, d)).Magnitude / u0:e2}");
                Assert.True((t[(0, h, 0)] - t[(0, 0, h)]).Magnitude > 1e-3 * u0 && (t[(h, 0, 0)] - t[(0, h, 0)]).Magnitude > 2e-4 * u0, $"{h}: 組の中の値が違わない (試験が鈍い): {(t[(0, h, 0)] - t[(0, 0, h)]).Magnitude / u0:e2} {(t[(h, 0, 0)] - t[(0, h, 0)]).Magnitude / u0:e2}");
            }
        }
    }

    /// <summary>寄与のない異方性の席 (占有率 0) や、原子の並び順で、結晶の方式が替わらない。占有率 0 の異方性の席だけなら従来の経路とビット一致</summary>
    [Fact]
    public void ZeroOccupancyAndAtomOrder_DoNotChangeTheMethod()
    {
        Atoms Si() => At("Si1", 14, 0.12, 0.21, 0.33, 1, Iso(0.006)); var empty = At("O9", 8, 0.61, 0.07, 0.45, 0, Aniso(Rotated(4e-5, 9e-5, 2.2e-4, 1)));
        var l = Legacy(new BetheMethod(Build(Si(), empty)), RotA); var t = Tensor(new BetheMethod(Build(Si(), empty)), RotA); Assert.Equal(l.Hkl, t.Hkl); Assert.Equal(l.Psi, t.Psi); Assert.Equal(l.Uimag, t.Uimag);
        // 占有率 0 の有効な異方性の席 + 主値が負の席 + 等方の席: テンソルを使う席が無いので従来の経路とビット一致
        var npd = Build(Si(), empty, At("O8", 8, 0.33, 0.72, 0.81, 1, Aniso(Rotated(-5e-5, 1e-4, 1e-4, 5)))); AssertSame(Legacy(new BetheMethod(npd), RotA), Tensor(new BetheMethod(npd), RotA), 0, "占有率 0 + 負の主値");
        // 同じ元素・同じ U (球対称) の 2 席を、等方の表記と異方性の表記で。異方性の表記の席があれば、並び順に依らず Tensor の式
        (double, double, double, double, double, double) cell = (0.5, 0.5, 0.5, Math.PI / 2, Math.PI / 2, Math.PI / 2); double b = 0.008, beta = b / 4 / 0.25; // 立方の計量: β = B / (4a²)
        Atoms I(double x) => new("A", 14, 0, 0, null, P1, new Vector3DBase(x, 0.1, 0.2), new Vector3DBase(0, 0, 0), 1, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], cell));
        Atoms A(double x) => new("B", 14, 0, 0, null, P1, new Vector3DBase(x, 0.1, 0.2), new Vector3DBase(0, 0, 0), 1, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0, [beta, beta, beta, 0, 0, 0], new double[6], cell));
        Crystal Of(params Atoms[] a) => new(cell, null, P1, "TensorAbsorptionTests", Color.Gray, new Matrix3D(), a, ("", "", "", ""), []);
        var x1 = Tensor(new BetheMethod(Of(I(0), A(0.5))), RotA, kv: 5); var x2 = Tensor(new BetheMethod(Of(A(0.5), I(0))), RotA, kv: 5); AssertSame(x1, x2, 1e-10, "並び順");
        Assert.True(x1.Uimag.Zip(Legacy(new BetheMethod(Of(I(0), A(0.5))), RotA, kv: 5).Uimag).Max(p => (p.First - p.Second).Magnitude) > 1e-9, "従来の経路のまま (試験が鈍い)");
    }

    /// <summary>斜めの固定の表面 (屈折で内部の入射が真空の −z と違う) では、内部の入射ベクトルを結晶へ戻した向きの U′ を使う</summary>
    [Fact]
    public void TiltedSurface_UsesTheInternalIncidentDirection()
    {
        var c = MakeAniso(); double th = 75 * Math.PI / 180;
        var b = new BetheMethod(c) { Surface = new Vector3D(Math.Sin(th), 0, -Math.Cos(th)) }; var o = Tensor(b, RotA);
        var f = new BetheMethod(c) { Surface = b.Surface };
        var k0 = f.getVecK0(UniversalConstants.Convert.EnergyToElectronWaveNumber(KV), f.getU(KV).Real.Real);
        // var t = Table(c, RotA.Inverse() * k0, [.. o.Hkl.Select(x => (x.Item1, x.Item2, x.Item3))]); var vac = Table(c, RotA.Inverse() * new Vector3DBase(0, 0, -1), [.. o.Hkl.Select(x => (x.Item1, x.Item2, x.Item3))]); // 261230Cl 変更前
        var t = Table(c, RotA.Inverse() * k0, o.Hkl); var vac = Table(c, RotA.Inverse() * new Vector3DBase(0, 0, -1), o.Hkl); // 261230Cl 変更
        for (int i = 0; i < o.Hkl.Length; i++) Assert.True((o.Uimag[i] - t[o.Hkl[i]]).Magnitude <= 1e-12 * t[(0, 0, 0)].Magnitude, $"{o.Hkl[i]}");
        Assert.True(o.Hkl.Max(h => (t[h] - vac[h]).Magnitude) > 1e-6 * t[(0, 0, 0)].Magnitude, "真空の向きと区別できない (試験が鈍い)");
    }

    /// <summary>行列を作った後に構造を編集して通知した (通知の前に始めた計算が通知の後に完了する) ときも、次の計算は編集後の新しい個体と一致</summary>
    [Fact]
    public void EditDuringTheRun_IsNotReusedByTheNextRun()
    {
        // var c = MakeAniso(); var b = new BetheMethod(c); var p = typeof(BetheMethod).GetProperty("AfterPotentialMatrixHookForTest", BindingFlags.Instance | BindingFlags.NonPublic); int calls = 0; // 261230Cl 変更前
        var c = MakeAniso(); var b = new BetheMethod(c); int calls = 0; // 261230Cl 変更
        var before = Tensor(new BetheMethod(c), RotA);
        // p.SetValue(b, (Action<string>)(_ => { if (calls++ > 0) return; c.Atoms[1].Dsf = Aniso(Rotated(2e-4, 6e-5, 6e-5, 9)); c.NotifyStructureChanged(); })); // 261230Cl 変更前
        b.AfterPotentialMatrixHookForTest = _ => { if (calls++ > 0) return; c.Atoms[1].Dsf = Aniso(Rotated(2e-4, 6e-5, 6e-5, 9)); c.NotifyStructureChanged(); }; // 261230Cl 変更
        AssertSame(before, Tensor(b, RotA), 1e-12, "編集の前に作った行列の結果"); Assert.Equal(1, calls);
        var after = Tensor(b, RotA); AssertSame(Tensor(new BetheMethod(c), RotA), after, 1e-12, "編集の後"); Assert.True(MaxDiff(before, after) > 1e-3);
    }

    /// <summary>共用の振幅の積 ψ = V diag(exp(2πiγt)) V⁻¹e₀ が、複素・非対称の 2×2 の手式と一致 (列優先の並び・転置・共役・位相の取り違えを見る)</summary>
    [Fact]
    public void BlochAmplitudes_MatchTheHandFormula()
    {
        var m = typeof(BetheMethod).GetMethod("BlochAmplitudes", BindingFlags.Static | BindingFlags.NonPublic);
        Complex a = new(1, 0.2), b = new(0.3, -0.5), c = new(-0.4, 0.7), d = new(0.9, 0.1), det = a * d - b * c, g0 = new(0.013, 0.002), g1 = new(-0.021, 0.0035); const double t = 17.3; // V = [[a, b], [c, d]] (行, 列)
        Complex e0 = Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * g0 * t), e1 = Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * g1 * t);
        var psi = (Complex[])m.Invoke(null, [2, new[] { g0, g1 }, new[] { a, c, b, d }, new[] { d / det, -c / det, -b / det, a / det }, t]); // 列優先
        Assert.True((psi[0] - (a * e0 * d - b * e1 * c) / det).Magnitude <= 1e-14); Assert.True((psi[1] - (c * e0 * d - d * e1 * c) / det).Magnitude <= 1e-14);
        Assert.True(((Complex[])m.Invoke(null, [2, new[] { g0, g1 }, new[] { a, c, b, d }, new[] { d / det, -c / det, -b / det, a / det }, 0.0]))[0].Magnitude is > 1 - 1e-12 and < 1 + 1e-12);
    }

    // ---- PED ----
    private record struct PedOut(BetheMethod.Beam[] Beams, BetheMethod.Beam[][] Each);
    private static PedOut Ped(BetheMethod b, AnisotropicAbsorptionModel m, Matrix3D rot, double semi, double t = 30, int n = 40, int step = 4) => With(m, () => new PedOut(b.GetPrecessionElectronDiffraction(n, KV, rot, t, semi, step), b.BeamsPED));
    private static Vector3DBase PedDirection(BetheMethod b, Crystal c, Matrix3D rot, double semi, int k, int step)
    {
        double ph = 2 * Math.PI * k / step; var r = Matrix3D.Rot(new Vector3DBase(Math.Cos(ph), Math.Sin(ph), 0), semi);
        return rot.Inverse() * b.getVecK0(UniversalConstants.Convert.EnergyToElectronWaveNumber(KV), new BetheMethod(c).getU(KV).Real.Real, r * new Vector3D(0, 0, -1));
    }

    /// <summary>半角 0 の PED は SAED に戻る (HKL の集合・強度 1e-10・表示の U′ 1e-12)。返す Psi は実数で非負、方位ごとの組は step 個。斜めの固定の表面でも</summary>
    [Fact]
    public void Ped_ZeroSemiangle_MatchesSaed()
    {
        var c = MakeAniso();
        foreach (var surface in new[] { new Vector3D(0, 0, -1), new Vector3D(Math.Sin(0.6), 0, -Math.Cos(0.6)) })
        {
            BetheMethod New() => new(c) { Surface = surface };
            var saed = Tensor(New(), RotA); var b = New(); var ped = Ped(b, AnisotropicAbsorptionModel.Tensor, RotA, 0);
            Assert.Equal(4, ped.Each.Length); Assert.All(ped.Beams, x => Assert.True(x.Psi.Imaginary == 0 && x.Psi.Real >= 0));
            var s = saed.Hkl.Select((h, i) => (h, i)).ToDictionary(x => x.h, x => x.i); double u0 = saed.Uimag[0].Magnitude;
            Assert.Equal(saed.Hkl.Length, ped.Beams.Length);
            foreach (var x in ped.Beams) { int i = s[x.Index]; Assert.True(Math.Abs(x.Psi.Magnitude * x.Psi.Magnitude - saed.Psi[i].Magnitude * saed.Psi[i].Magnitude) < 1e-10, $"{x.Index}"); Assert.True((x.Uimag - saed.Uimag[i]).Magnitude <= 1e-12 * u0, $"U′ {x.Index}"); }
        }
    }

    /// <summary>正の半角: 各方位の U′ はその方位の内部の入射の向きの値 (1e-12)、返すビームの U′ は歳差の軸の値、強度は各方位の平均。軸の値で全方位を代用した版・旧式とは違う</summary>
    [Fact]
    public void Ped_UsesEachDirection()
    {
        var c = MakeAniso(); const double semi = 0.04; const int step = 6; var b = new BetheMethod(c); var ped = Ped(b, AnisotropicAbsorptionModel.Tensor, RotA, semi, step: step); double worstAxis = 0, u0 = 0;
        var axis = RotA.Inverse() * new Vector3DBase(0, 0, -1);
        for (int k = 0; k < step; k++)
        {
            (int, int, int)[] hkl = [.. ped.Each[k].Select(x => ((int, int, int))x.Index)];
            var t = Table(c, PedDirection(b, c, RotA, semi, k, step), hkl); var a = Table(c, axis, hkl); u0 = t[(0, 0, 0)].Magnitude;
            foreach (var x in ped.Each[k]) { Assert.True((x.Uimag - t[x.Index]).Magnitude <= 1e-12 * u0, $"方位 {k} {x.Index}"); worstAxis = Math.Max(worstAxis, (t[x.Index] - a[x.Index]).Magnitude / u0); }
        }
        Assert.True(worstAxis > 1e-3, $"軸の値で代用しても区別できない (試験が鈍い): {worstAxis:e2}");
        var ax = Table(c, axis, [.. ped.Beams.Select(x => ((int, int, int))x.Index)]);
        foreach (var x in ped.Beams)
        {
            Assert.True((x.Uimag - ax[x.Index]).Magnitude <= 1e-12 * u0, $"軸の U′ {x.Index}");
            double sum = ped.Each.SelectMany(e => e).Where(e => e.Index == x.Index).Sum(e => e.Psi.Magnitude * e.Psi.Magnitude) / step;
            Assert.True(Math.Abs(x.Psi.Magnitude * x.Psi.Magnitude - sum) <= 1e-12, $"強度 {x.Index}");
        }
        var old = Ped(new BetheMethod(c), AnisotropicAbsorptionModel.DirectionalB, RotA, semi, step: step).Beams.ToDictionary(x => (x.H, x.K, x.L), x => x.Psi.Magnitude);
        Assert.True(ped.Beams.Max(x => Math.Abs(x.Psi.Magnitude - old[(x.H, x.K, x.L)])) > 1e-3);
    }

    /// <summary>半角 0 → 正 → 0、設定の切り替え、厚さだけ、構造の編集: 使い回した個体と新しい個体が一致。厚さだけなら固有解を使い回す</summary>
    [Fact]
    public void Ped_Sequence_MatchesAFreshInstance()
    {
        var c = MakeAniso(); var b = new BetheMethod(c);
        void Check(AnisotropicAbsorptionModel m, double semi, double t, string what)
        {
            var got = Ped(b, m, RotA, semi, t).Beams.ToDictionary(x => (x.H, x.K, x.L)); var fresh = Ped(new BetheMethod(c), m, RotA, semi, t).Beams;
            Assert.Equal(fresh.Length, got.Count);
            foreach (var x in fresh) Assert.True((got[(x.H, x.K, x.L)].Psi - x.Psi).Magnitude <= 1e-12 && (got[(x.H, x.K, x.L)].Uimag - x.Uimag).Magnitude <= 1e-12 * fresh.Max(y => y.Uimag.Magnitude), $"{what} {x.Index}");
        }
        var (T, D) = (AnisotropicAbsorptionModel.Tensor, AnisotropicAbsorptionModel.DirectionalB);
        Check(T, 0, 30, "0"); Check(T, 0.04, 30, "正"); Check(T, 0, 30, "0 に戻す"); Check(T, 0.04, 30, "正 (2)"); var values = b.EigenValuesPED;
        Check(T, 0.04, 55, "厚さだけ"); Assert.Same(values, b.EigenValuesPED);
        Check(D, 0.04, 55, "旧式へ"); Check(T, 0.04, 55, "Tensor へ"); Check(D, 0, 30, "旧式の 0");
        Tensor(b, RotB); Check(T, 0.04, 55, "SAED の後"); Ped(b, T, RotA, 0.04); Check(T, 0, 55, "PED の後");
        AssertSame(Tensor(new BetheMethod(c), RotA), Tensor(b, RotA), 1e-12, "PED の後の SAED");
        c.Atoms[1].Dsf = Aniso(Rotated(2e-4, 6e-5, 6e-5, 9)); c.NotifyStructureChanged(); Check(T, 0.04, 55, "編集の後");
        c.Atoms[0].Occ = 0.6; b.ClearUCache(); Check(T, 0.04, 55, "直接の編集 + ClearUCache");
        // 等方の結晶では設定によらず同じ。並列の方位のどれが先に getU を記憶させるかで U′ の最後の桁が変わる (従来の経路の揺れ。実測 U′ 8e-17、ψ 4e-13) ので、ビット一致でなく丸めの範囲で
        var iso = MakeIso(); var i1 = Ped(new BetheMethod(iso), T, RotA, 0.04).Beams; var i0 = Ped(new BetheMethod(iso), D, RotA, 0.04).Beams.ToDictionary(x => (x.H, x.K, x.L));
        foreach (var x in i1) { var y = i0[(x.H, x.K, x.L)]; Assert.True((x.Psi - y.Psi).Magnitude <= 1e-11 && (x.Uimag - y.Uimag).Magnitude <= 1e-13 * Math.Max(1e-3, y.Uimag.Magnitude), $"{x.Index}: ψ {x.Psi.Real:r} {y.Psi.Real:r} U′ {x.Uimag} {y.Uimag}"); }
    }

    // ---- HRTEM ----
    private static double[][][] Hrtem(BetheMethod b, bool quasi) { b.GetHRTEMImage(40, KV, RotA, (double.PositiveInfinity, 0, 0), new Size(8, 6), 0.03, 0.5e6, 0.0002, 3, [10.0, 30.0], [-40.0, 0.0], quasi); return b.ResultHRTEM.Image; }
    private static double MaxImageDiff(double[][][] a, double[][][] b) => a.SelectMany(x => x).SelectMany(x => x).Zip(b.SelectMany(x => x).SelectMany(x => x)).Max(p => Math.Abs(p.First - p.Second)) / a.SelectMany(x => x).SelectMany(x => x).Max();

    /// <summary>HRTEM: 設定が効く (Tensor と旧式で像が違う)。厚さの列の途中で設定が変わっても、列の全部が始めの設定、次の列は変わった後の設定 (準干渉・TCC)</summary>
    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void Hrtem_KeepsTheSettingOfTheSeries(bool quasi)
    {
        var c = MakeAniso(); c.RotationMatrix = RotA;
        var tensor = With(AnisotropicAbsorptionModel.Tensor, () => Hrtem(new BetheMethod(c), quasi)); var legacy = With(AnisotropicAbsorptionModel.DirectionalB, () => Hrtem(new BetheMethod(c), quasi));
        Assert.True(MaxImageDiff(tensor, legacy) > 1e-3); for (int t = 0; t < 2; t++) Assert.True(MaxImageDiff([tensor[t]], [legacy[t]]) > 1e-3, $"厚さ {t}");
        // var b = new BetheMethod(c); var p = typeof(BetheMethod).GetProperty("AfterPotentialMatrixHookForTest", BindingFlags.Instance | BindingFlags.NonPublic); int calls = 0; // 261230Cl 変更前
        var b = new BetheMethod(c); int calls = 0; // 261230Cl 変更
        With(AnisotropicAbsorptionModel.Tensor, () =>
        {
            // p.SetValue(b, (Action<string>)(_ => { if (calls++ == 0) BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB; })); // 261230Cl 変更前
            b.AfterPotentialMatrixHookForTest = _ => { if (calls++ == 0) BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB; }; // 261230Cl 変更
            Assert.True(MaxImageDiff(tensor, Hrtem(b, quasi)) <= 1e-12, "列の途中で設定が変わった"); Assert.Equal(1, calls);
            Assert.True(MaxImageDiff(legacy, Hrtem(b, quasi)) <= 1e-12, "次の列"); return 0;
        });
    }

    /// <summary>並列に (同じ個体ではなく、同じ結晶を共有する複数の個体で) 計算しても、逐次の値と一致</summary>
    [Fact]
    public void ParallelInstances_Agree()
    {
        var c = MakeAniso(); var expect = Enumerable.Range(0, 6).Select(i => Tensor(new BetheMethod(c), Matrix3D.Rot(new Vector3DBase(0, 1, 0.2), 0.2 * i))).ToArray();
        var got = With(AnisotropicAbsorptionModel.Tensor, () => Enumerable.Range(0, 6).AsParallel().AsOrdered().WithDegreeOfParallelism(6).Select(i => Saed(new BetheMethod(c), Matrix3D.Rot(new Vector3DBase(0, 1, 0.2), 0.2 * i))).ToArray());
        for (int i = 0; i < 6; i++) AssertSame(expect[i], got[i], 1e-12, $"{i}");
    }
}
