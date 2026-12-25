using System.ComponentModel;
using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規: STEM の行列共有の方法で、異方性の原子変位を席ごとの変位テンソルで扱う経路 (改修計画の段階 3 ④)。
/// 核の定義との一致、等方のテンソルが等方の経路に戻ること、対称、2 つの解き方の一致、強度の収支、方法の選び方</summary>
[Collection("Bethe global settings")]
public class StemCosetAnisotropicTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.015;

    private static string Cif(string cell, string group, string atoms, string aniso)
    {
        var v = cell.Split(' ');
        return $"""
            data_t
            _cell_length_a {v[0]}
            _cell_length_b {v[1]}
            _cell_length_c {v[2]}
            _cell_angle_alpha {v[3]}
            _cell_angle_beta {v[4]}
            _cell_angle_gamma {v[5]}
            _symmetry_space_group_name_H-M '{group}'
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            _atom_site_occupancy
            {atoms.Replace("; ", "\n")}
            loop_
            _atom_site_aniso_label
            _atom_site_aniso_U_11
            _atom_site_aniso_U_22
            _atom_site_aniso_U_33
            _atom_site_aniso_U_12
            _atom_site_aniso_U_13
            _atom_site_aniso_U_23
            {aniso.Replace("; ", "\n")}
            """;
    }

    /// <summary>単斜 P 2₁、b が唯一の軸。どちらの席も一般の位置で、U は 6 成分とも 0 でない</summary>
    private static readonly string Monoclinic = Cif("5.1 6.2 7.4 90 103 90", "P 1 21 1", "Zn1 Zn 0.13 0.21 0.32 1; O1 O 0.37 0.08 0.61 1",
        "Zn1 0.012 0.007 0.019 0.003 0.002 -0.001; O1 0.009 0.016 0.008 -0.002 0.001 0.003");
    /// <summary>三斜 P -1 (軸の角は 90°)。投影すると 2 回の対称があるが、変位テンソルの進む向きの成分 (U13・U23) はその対称で移らない</summary>
    private static readonly string Centric = Cif("4.1 5.2 4.6 90 90 90", "P -1", "Zn1 Zn 0.13 0.21 0.32 1; O1 O 0.37 0.08 0.61 1",
        "Zn1 0.012 0.007 0.019 0.003 0.006 -0.004; O1 0.009 0.016 0.008 -0.002 0.003 0.005");
    /// <summary>石英 (P 32 2 1)。Si は 2 回軸の上で U12 = U22/2・U23 = 2 U13</summary>
    private static readonly string Quartz = Cif("4.9137 4.9137 5.4047 90 90 120", "P 32 2 1", "Si1 Si 0.4697 0 0.6666667 1; O1 O 0.4135 0.2669 0.7858 1",
        "Si1 0.0066 0.0051 0.0060 0.00255 -0.00015 -0.0003; O1 0.0156 0.0115 0.0119 0.0092 -0.0029 -0.0046");
    private static readonly string Rutile = Cif("4.594 4.594 2.959 90 90 90", "P 42/m n m", "Ti1 Ti 0 0 0 1; O1 O 0.305 0.305 0 1",
        "Ti1 0.0068 0.0068 0.0046 -0.0002 0 0; O1 0.0055 0.0055 0.0042 -0.0018 0 0");

    private static Crystal Load(string cif, (int U, int V, int W) zone, double turn = 0, bool mixed = false)
    {
        var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
        if (!mixed) Assert.All(c.Atoms, a => Assert.False(a.Dsf.UseIso));
        c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(c, zone.U, zone.V, zone.W);
        return c;
    }

    private static BetheMethod.StemCosetResult Solve(Crystal crystal, int layers, double[] thicknesses, double pMax = 13, (double, double)[] detectors = null, double step = 0.003, double kv = KV)
    {
        var grid = StemDirectionGrid.Create(crystal, crystal.RotationMatrix, kv, Conv, step, maxGrowth: 4);
        Assert.NotNull(grid);
        return new BetheMethod(crystal).StemCosetElasticResearch(grid, pMax, kv, 5e5, 3, new System.Drawing.Size(5, 4), 0.07, 0, crystal.RotationMatrix, thicknesses, [-5.0, 12.0], Conv, 0, 0,
            thread: 8, holzLayers: layers, detectors: detectors ?? [(0, 0.005), (0.01, 0.03), (0.04, 0.1)], potentialLayers: layers, tds: true, tdsMaxFrequency: 3 * layers);
    }

    /// <summary>検出器・厚さ・焦点ごとの最大の画素に対する、最大の差</summary>
    private static double Diff(double[][][][] a, double[][][][] b)
        => (from k in Enumerable.Range(0, a.Length) from i in Enumerable.Range(0, a[k].Length) from d in Enumerable.Range(0, a[k][i].Length)
            select a[k][i][d].Zip(b[k][i][d], (x, y) => Math.Abs(x - y)).Max() / b[k][i][d].Max()).Max();

    private static StemCosetTests.EnvironmentScope Exact(string theta = "12", string phi = "-36", string aniso = null) => new(("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_TDSKERNEL", "exact"),
        ("RECIPRO_STEM_COSET_NTHETA", theta), ("RECIPRO_STEM_COSET_NPHI", phi), ("RECIPRO_STEM_COSET_SYMMETRY", null), ("RECIPRO_STEM_COSET_PROP", null), ("RECIPRO_STEM_COSET_ANISO", aniso));

    /// <summary>核の値を、定義 Σ_κ W f(q)f(q′)[χ(q − q′) − χ(q)χ(q′)]、χ(q) = exp(−2π² Σ U_ij (a*_i h_i)(a*_j h_j)) と比べる。q は実験室の波数 (電子は −z へ進む) の差を結晶の座標へ戻して指数 h にしたもので、
    /// U は CIF の定義のまま使う (実装のデカルトのテンソルも、進む向きの符号の約束も使わない)。2 つ目の席 (−x, y + 1/2, −z) は U12・U23 の符号が変わる</summary>
    [Fact]
    public void Kernel_MatchesTheDefinition()
    {
        double[] zn = [0.012, 0.007, 0.019, 0.003, 0.002, -0.001], o = [0.009, 0.016, 0.008, -0.002, 0.001, 0.003]; // 11 22 33 12 13 23 (Å²)
        (int Z, double X, double Y, double Zc, double[] U)[] sites = [(30, 0.13, 0.21, 0.32, zn), (30, 0.87, 0.71, 0.68, [zn[0], zn[1], zn[2], -zn[3], zn[4], -zn[5]]),
            (8, 0.37, 0.08, 0.61, o), (8, 0.63, 0.58, 0.39, [o[0], o[1], o[2], -o[3], o[4], -o[5]])];
        var c = Load(Monoclinic, (1, -2, 2), 17); var rot = c.RotationMatrix; var back = rot.Inverse(); var bethe = new BetheMethod(c);
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV);
        var plan = bethe.CreateStemNonLocalKernelPlan(KV, 0.03, 0.12, 10, -18, rot);
        var keys = plan.Groups.Select(g => (g.Species, g.MIndex)).Distinct().ToArray();
        Assert.Equal(4, keys.Length); // 2 種類の原子 × 2 つの向き
        // 格子の長さと逆格子の長さ (Å)
        Vector3DBase[] axes = [c.A_Axis, c.B_Axis, c.C_Axis]; var star = new[] { (1, 0, 0), (0, 1, 0), (0, 0, 1) }.Select(h => (c.MatrixInverseTransposed * h).Length / 10).ToArray();
        double Chi(Vector3DBase qLab, double[] u)
        {
            var q = back * qLab; var h = axes.Select((a, i) => (a.X * q.X + a.Y * q.Y + a.Z * q.Z) * star[i]).ToArray(); // a*_i h_i (Å⁻¹)
            return Math.Exp(-2 * Math.PI * Math.PI * (u[0] * h[0] * h[0] + u[1] * h[1] * h[1] + u[2] * h[2] * h[2] + 2 * (u[3] * h[0] * h[1] + u[4] * h[0] * h[2] + u[5] * h[1] * h[2])));
        }
        List<PointD> p = [new(0, 0), new(3, 1), new(-7, 4), new(12, -16), new(-1, -25), new(22, 9), new(-18, -18)];
        var pb = p.Select(x => Math.Sqrt(k0 * k0 - x.Length2) - k0).ToArray(); int n = p.Count;
        foreach (double layer in new[] { 0, 2.3 })
        {
            int seen = 0;
            BetheMethod.StemExactKernel(plan, keys, p, pb, layer, () => false, (key, values, stride) =>
            {
                seen++;
                var grp = plan.Groups.Single(g => (g.Species, g.MIndex) == keys[key]); var sp = plan.SpeciesList[grp.Species]; Assert.Single(grp.X);
                static double Off(double a, double b) { double d = a - b; return Math.Abs(d - Math.Round(d)); }
                var site = sites.Single(s => Off(s.X, grp.X[0]) + Off(s.Y, grp.Y[0]) + Off(s.Zc, grp.Z[0]) < 1e-6);
                double worst = 0, peak = 0, wrong = 0;
                for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
                    {
                        // 実験室の波数 (入射の (0, 0, −k₀) との差)。進む向きは −z なので、進む向きの成分 pb ± layer/2 は z では負になる
                        Vector3DBase a = new(p[i].X, p[i].Y, -(pb[i] + layer / 2)), b = new(p[j].X, p[j].Y, -(pb[j] - layer / 2)); double sum = 0, flipped = 0;
                        double cross = Chi(a - b, site.U);
                        for (int q = 0; q < sp.NodeCount; q++)
                        {
                            Vector3DBase kappa = new(sp.Kx[q], sp.Ky[q], k0 - Math.Sqrt(k0 * k0 - sp.Kx[q] * sp.Kx[q] - sp.Ky[q] * sp.Ky[q])), qa = kappa - a, qb = kappa - b;
                            double ff = sp.W[q] * sp.Es.ElasticFactorWithTail(qa.Length2 / 400, true, plan.Model) * sp.Es.ElasticFactorWithTail(qb.Length2 / 400, true, plan.Model);
                            sum += ff * (cross - Chi(qa, site.U) * Chi(qb, site.U));
                            flipped += ff * (Chi(new(a.X - b.X, a.Y - b.Y, b.Z - a.Z), site.U) - Chi(new(qa.X, qa.Y, -qa.Z), site.U) * Chi(new(qb.X, qb.Y, -qb.Z), site.U));
                        }
                        worst = Math.Max(worst, Math.Abs(values[i * stride + j] - sum)); peak = Math.Max(peak, Math.Abs(sum)); wrong = Math.Max(wrong, Math.Abs(flipped - sum));
                    }
                output.WriteLine($"layer {layer}, Z = {site.Z}, y = {grp.Y[0]:f2}: {worst / peak:e1} (z を逆にしたテンソルなら {wrong / peak:e1})");
                Assert.True(worst < 1e-10 * peak, $"{worst / peak:e2}");
                Assert.True(wrong > 1e-3 * peak); // 進む向きの符号を取り違えたら見つかる条件であること
            });
            Assert.Equal(4, seen);
        }
    }

    /// <summary>等方の変位を異方性の書き方で与えると、等方の経路と同じ像になる (六方の格子なので、U12 = U11/2 の計量も効く)。
    /// 伝播の吸収は、反射の方向の B を使えば等方の式と同じ、テンソルの角度の展開を使えば小さな数値の誤差の範囲</summary>
    [NativeStemFact]
    public void IsotropicTensor_GivesTheIsotropicImages()
    {
        const double u = 0.0063; var c = Load(Cif("4.9137 4.9137 5.4047 90 90 120", "P 32 2 1", "Si1 Si 0.4697 0 0.6666667 1; O1 O 0.4135 0.2669 0.7858 1", $"Si1 {u} {u} {u} {u / 2} 0 0; O1 {u} {u} {u} {u / 2} 0 0"), (0, 0, 1));
        var iso = new Crystal(c); foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 8 * Math.PI * Math.PI * u / 100, 0, new double[6], new double[6], iso.CellValue);
        foreach (int layers in new[] { 0, 1 })
        {
            BetheMethod.StemCosetResult reference, directional, tensor;
            using (Exact()) { reference = Solve(iso, layers, [3.7, 21.3]); tensor = Solve(c, layers, [3.7, 21.3]); }
            using (Exact(aniso: "directional")) directional = Solve(c, layers, [3.7, 21.3]);
            double e1 = Diff(directional.ImageElaByDetector, reference.ImageElaByDetector), t1 = Diff(directional.ImageTdsByDetector, reference.ImageTdsByDetector),
                e2 = Diff(tensor.ImageElaByDetector, reference.ImageElaByDetector), t2 = Diff(tensor.ImageTdsByDetector, reference.ImageTdsByDetector);
            output.WriteLine($"L = {layers}: directional absorption {e1:e1} / {t1:e1}, tensor absorption {e2:e1} / {t2:e1}, operations {reference.SymmetryOrder} / {tensor.SymmetryOrder}");
            Assert.True(e1 < 1e-8 && t1 < 1e-8, $"{e1:e2} {t1:e2}");
            Assert.True(e2 < 1e-3 && t2 < 1e-3, $"{e2:e2} {t2:e2}");
            Assert.Equal(reference.SymmetryOrder, tensor.SymmetryOrder);
        }
    }

    /// <summary>対称で行列を減らしても像は同じ。投影だけの対称は、変位テンソルが移らなければ使わない (P -1 の 0 層。等方なら 2 回の対称が使える)</summary>
    [NativeStemFact]
    public void Symmetry_GivesTheSameImages()
    {
        foreach (var (name, cif, zone, turn, layers, order) in new[]
        {
            ("rutile [001]", Rutile, (0, 0, 1), 0.0, 1, 8),
            ("rutile [110], turned by 17 deg", Rutile, (1, 1, 0), 17.0, 1, 4),
            ("quartz [001]", Quartz, (0, 0, 1), 0.0, 1, 3),
            ("quartz [001], projected", Quartz, (0, 0, 1), 0.0, 0, 3),
            ("P 21 [010]", Monoclinic, (0, 1, 0), 0.0, 1, 2),
            ("P -1 [001], projected", Centric, (0, 0, 1), 0.0, 0, 1),
        })
        {
            var crystal = Load(cif, zone, turn); BetheMethod.StemCosetResult mapped, full;
            using (Exact()) { mapped = Solve(crystal, layers, [3.7, 21.3]); Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_SYMMETRY", "0"); full = Solve(crystal, layers, [3.7, 21.3]); }
            double ela = Diff(mapped.ImageElaByDetector, full.ImageElaByDetector), tds = Diff(mapped.ImageTdsByDetector, full.ImageTdsByDetector);
            output.WriteLine($"{name}: {mapped.SolvedCosets} of {mapped.CosetCount} matrices, order {mapped.SymmetryOrder}, elastic {ela:e1}, TDS {tds:e1}, {mapped.TotalSeconds:f1} / {full.TotalSeconds:f1} s");
            Assert.Equal((order, 1), (mapped.SymmetryOrder, full.SymmetryOrder));
            Assert.True(ela < 1e-9, $"{name}: {ela:e2}");
            Assert.True(tds < 1e-5, $"{name}: {tds:e2}"); // φ の 36 点の周期則が鏡映に合わない向きでは、求積の誤差だけ残る
        }
        var iso = Load(Centric, (0, 0, 1)); foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], iso.CellValue);
        using (Exact()) Assert.Equal(2, Solve(iso, 0, [3.7]).SymmetryOrder);
    }

    /// <summary>FFT の伝播 (製品) と行列の固有分解 (検証用) が同じ像を与える (異方性の吸収と、鍵ごとに足し込む核)。検出器の角の求積も収束している</summary>
    [NativeStemFact]
    public void Propagation_MatchesTheEigenDecomposition()
    {
        foreach (var (name, cif, zone, layers) in new[] { ("quartz [001]", Quartz, (0, 0, 1), 1), ("P 21 [010]", Monoclinic, (0, 1, 0), 1), ("P -1 [001]", Centric, (0, 0, 1), 0) })
        {
            var crystal = Load(cif, zone); BetheMethod.StemCosetResult fft, evd, fine;
            using (Exact()) { fft = Solve(crystal, layers, [3.7, 21.3, 60]); Environment.SetEnvironmentVariable("RECIPRO_STEM_COSET_PROP", "evd"); evd = Solve(crystal, layers, [3.7, 21.3, 60]); }
            double ela = Diff(fft.ImageElaByDetector, evd.ImageElaByDetector), tds = Diff(fft.ImageTdsByDetector, evd.ImageTdsByDetector);
            BetheMethod.StemCosetResult coarse; using (Exact("20")) coarse = Solve(crystal, layers, [21.3]); using (Exact("40", "-72")) fine = Solve(crystal, layers, [21.3]);
            double nodes = Diff(coarse.ImageTdsByDetector, fine.ImageTdsByDetector);
            output.WriteLine($"{name}: dimension {fft.BlockMax}, elastic {ela:e1}, TDS {tds:e1}; 20 x 36 / 40 x 72 nodes {nodes:e1}");
            Assert.True(ela < 1e-8, $"{name}: {ela:e2}");
            Assert.True(tds < 1e-7, $"{name}: {tds:e2}");
            Assert.True(nodes < 1e-4, $"{name}: {nodes:e2}");
        }
    }

    /// <summary>全部の角度 (1.5 rad まで) を集めると、弾性 + TDS は入射の強度にほぼ等しい。伝播で失う分 (局所の吸収) と検出器の核 (運動量を区別) の差だけ残り、その大きさは等方の結晶と同じ (1e-4 以下)。
    /// 伝播の吸収は、テンソルのほうが反射の方向の B より収支が合う</summary>
    [NativeStemFact]
    public void FullDetector_BalancesElasticAndTds()
    {
        foreach (var (name, cif, zone) in new[] { ("quartz [001]", Quartz, (0, 0, 1)), ("P 21 [010]", Monoclinic, (0, 1, 0)), ("rutile [001]", Rutile, (0, 0, 1)) })
        {
            var crystal = Load(cif, zone); var iso = new Crystal(crystal);
            foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, a.Dsf.BisoEffective, 0, new double[6], new double[6], iso.CellValue);
            double Residual(Crystal c, string aniso) // 画素の平均の 1 からのずれ
            {
                using var env = Exact("30", "-36", aniso); var r = Solve(c, 0, [40.0], 20, [(0, 1.5)]);
                return r.ImageElaByDetector[0][0][0].Average() + r.ImageTdsByDetector[0][0][0].Average() - 1;
            }
            double tensor = Residual(crystal, null), directional = Residual(crystal, "directional"), isotropic = Residual(iso, null);
            output.WriteLine($"{name}: elastic + TDS − 1 = {tensor:e2} (tensor absorption), {directional:e2} (directional B), {isotropic:e2} (isotropic crystal)");
            Assert.True(Math.Abs(tensor) < 3e-4 && Math.Abs(tensor) < 0.1 * Math.Abs(directional), $"{name}: {tensor:e2} {directional:e2}");
        }
    }

    /// <summary>HOLZ の層をまたぐ核の、進む向きの成分の符号。全部の角度を集めたときの収支 (弾性 + TDS − 1) が、層を入れても 0 層だけのときと変わらず、どちらも 0 に近いこと。
    /// 基底の半径 (14 nm⁻¹) は第 1 ラウエ帯の輪 (27.0 nm⁻¹) より内側なので、輪への強い散乱は入っていない。見ているのは、層の間の結合と、それを通る TDS の収支だけ (核の要素の符号は Kernel_BetweenLayers_UsesTheReciprocalLatticeVector)。
    /// U13・U23 の大きい重い原子で、層の差の符号を逆にすると、ずれは 1.2e-4 から 1.5e-3 に増える (2026-12-22 に実測)</summary>
    [NativeStemFact]
    public void HolzLayers_KeepTheBalance()
    {
        const string u = "0.004 0.004 0.040 0 0.009 0.005"; var c = Load(Cif("4.1 5.2 7.4 90 90 90", "P 1", "Au1 Au 0.13 0.21 0.32 1; O1 O 0.37 0.08 0.61 1", $"Au1 {u}; O1 {u}"), (0, 0, 1));
        using var env = Exact("24"); BetheMethod.StemCosetResult[] r = [.. new[] { 0, 1 }.Select(layers => Solve(c, layers, [40.0], 14, [(0, 1.5)], kv: 100))];
        double[][] sum = [.. r.Select(x => x.ImageElaByDetector[0][0][0].Zip(x.ImageTdsByDetector[0][0][0], (e, t) => e + t - 1).ToArray())];
        double change = sum[0].Zip(sum[1], (x, y) => Math.Abs(x - y)).Max(); output.WriteLine($"dimension {r[0].BlockMax} / {r[1].BlockMax}, elastic + TDS − 1: change by the HOLZ layers {change:e2}, TDS {r[1].ImageTdsByDetector[0][0][0].Average():f3}");
        Assert.True(r[1].BlockMax > r[0].BlockMax); Assert.True(change < 4e-4, $"{change:e2}");
        double[] residual = [.. sum.Select(s => s.Max(Math.Abs))]; output.WriteLine($"largest |elastic + TDS − 1|: {residual[0]:e2} (0 layers), {residual[1]:e2} (1 layer)"); Assert.All(residual, x => Assert.True(x < 2.5e-3, $"{x:e2}")); // 実測 1.7e-3 (TDS 0.126 の 1.4 %)。核の求積の点を 2 倍にしても変わらない。伝播の吸収が局所の形であることと、90° を超える散乱が検出器に入らないことによる分
    }

    /// <summary>層をまたぐ核 (d = ±1) の進む向きの成分の符号と、d &lt; 0 を行と列の入れ替えで作ることを、結晶の本当の逆格子ベクトルで確かめる。p_i − p_j = G の面内の成分、|p_i| = |p_j| の対では、
    /// 2 つの波数ベクトルの差がちょうど G = d·h₃ + … になるので、核の定義の χ(G) に指数 h k l をそのまま使える。符号を逆にすると U13・U23 の項で値が変わる</summary>
    [Fact]
    public void Kernel_BetweenLayers_UsesTheReciprocalLatticeVector()
    {
        const double u11 = 0.004, u22 = 0.005, u33 = 0.030, u12 = 0.001, u13 = 0.008, u23 = 0.005; const double kv = 100;
        var c = Load(Cif("4.1 5.2 7.4 90 90 90", "P 1", "Au1 Au 0.13 0.21 0.32 1", $"Au1 {u11} {u22} {u33} {u12} {u13} {u23}"), (0, 0, 1), 23); var rot = c.RotationMatrix; var mat = rot * c.MatrixInverseTransposed; var back = rot.Inverse();
        var grid = StemDirectionGrid.Create(c, rot, kv, Conv, 0.003, maxGrowth: 4); double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kv);
        var plan = new BetheMethod(c).CreateStemNonLocalKernelPlan(kv, 0.03, 0.12, 10, -18, rot); var sp = plan.SpeciesList.Single(); double step = BetheMethod.StemLayerStep(mat, grid.H3);
        double[] star = [1 / 4.1, 1 / 5.2, 1 / 7.4], u = [u11, u22, u33, u12, u13, u23]; // Å
        double Chi(double h, double k, double l) { double x = h * star[0], y = k * star[1], z = l * star[2]; return Math.Exp(-2 * Math.PI * Math.PI * (u[0] * x * x + u[1] * y * y + u[2] * z * z + 2 * (u[3] * x * y + u[4] * x * z + u[5] * y * z))); }
        double ChiLab(Vector3DBase q) { var v = back * q; return Chi(v.X * 0.41, v.Y * 0.52, v.Z * 0.74); } // 直交の軸なので、指数 = q·a (nm)
        double worst = 0, wrong = 1;
        foreach (int d in new[] { 1, -1 })
            foreach (var (h, k) in new[] { (2, 0), (0, 3), (3, -2), (-4, 1) })
            {
                var hkl = (h * grid.H1.H + k * grid.H2.H + d * grid.H3.H, h * grid.H1.K + k * grid.H2.K + d * grid.H3.K, h * grid.H1.L + k * grid.H2.L + d * grid.H3.L); var g = mat * hkl;
                // 面内の G の垂直二等分線の上の、|p| の等しい 2 点
                double len = Math.Sqrt(g.X * g.X + g.Y * g.Y), side = 5; PointD pi = new(g.X / 2 - side * g.Y / len, g.Y / 2 + side * g.X / len), pj = new(pi.X - g.X, pi.Y - g.Y);
                double pz = Math.Sqrt(k0 * k0 - pi.Length2) - k0; Assert.Equal(pi.Length2, pj.Length2, 1e-9 * pi.Length2);
                double value = double.NaN; // 製品と同じ: 層の差 |d| で作り、d < 0 は行と列を入れ替える
                BetheMethod.StemExactKernel(plan, [(0, 0)], [pi, pj], [pz, pz], Math.Abs(d) * step, () => false, (_, v, stride) => value = d >= 0 ? v[1] : v[stride]);
                double Direct(double gz) // 実験室の座標での直接の和。2 つの波数の差は (G の面内の成分, gz)
                {
                    Vector3DBase a = new(pi.X, pi.Y, -pz + gz / 2), b = new(pj.X, pj.Y, -pz - gz / 2); double sum = 0;
                    for (int q = 0; q < sp.NodeCount; q++)
                    {
                        Vector3DBase kappa = new(sp.Kx[q], sp.Ky[q], k0 - Math.Sqrt(k0 * k0 - sp.Kx[q] * sp.Kx[q] - sp.Ky[q] * sp.Ky[q])), qa = kappa - a, qb = kappa - b;
                        sum += sp.W[q] * sp.Es.ElasticFactorWithTail(qa.Length2 / 400, true, plan.Model) * sp.Es.ElasticFactorWithTail(qb.Length2 / 400, true, plan.Model) * ((gz == g.Z ? Chi(hkl.Item1, hkl.Item2, hkl.Item3) : ChiLab(a - b)) - ChiLab(qa) * ChiLab(qb));
                    }
                    return sum;
                }
                double right = Direct(g.Z), flipped = Direct(-g.Z);
                worst = Math.Max(worst, Math.Abs(value / right - 1)); wrong = Math.Min(wrong, Math.Abs(flipped / right - 1));
                output.WriteLine($"d = {d}, hkl = {hkl}: {value / right - 1:e1} (符号を逆にすると {flipped / right - 1:e1})");
            }
        Assert.True(worst < 1e-9, $"{worst:e2}"); Assert.True(wrong > 0.01, $"{wrong:e2}");
    }

    /// <summary>1 つの元素の変位テンソルが小分け (8 個) を超える結晶 (P m -3 の一般の位置、12 通り) と等方の原子の混ざった核は、鍵を 1 つずつ計算した核と同じ</summary>
    [Fact]
    public void Kernel_DoesNotDependOnTheBatches()
    {
        var c = Load(Cif("7.1 7.1 7.1 90 90 90", "P m -3", "O1 O 0.11 0.19 0.31 1; O2 O 0.5 0.5 0.5 1", "O1 0.012 0.007 0.019 0.003 0.002 -0.001"), (0, 0, 1), 11, mixed: true);
        foreach (var a in c.Atoms.Where(a => a.Label == "O2")) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.006, 0, new double[6], new double[6], c.CellValue);
        var plan = new BetheMethod(c).CreateStemNonLocalKernelPlan(KV, 0.03, 0.12, 6, -12, c.RotationMatrix);
        var keys = plan.Groups.Select(g => (g.Species, g.MIndex)).Distinct().ToArray(); Assert.Equal(13, keys.Length);
        List<PointD> p = [new(0, 0), new(3, 1), new(-7, 4), new(12, -16), new(-1, -25)]; double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV);
        var pb = p.Select(x => Math.Sqrt(k0 * k0 - x.Length2) - k0).ToArray(); var all = new double[keys.Length][];
        BetheMethod.StemExactKernel(plan, keys, p, pb, 1.4, () => false, (key, v, _) => { Assert.Null(all[key]); all[key] = [.. v]; });
        var sp = plan.SpeciesList.Single();
        for (int k = 0; k < keys.Length; k++)
        {
            var one = new BetheMethod.StemNonLocalKernelPlan { Prefactor = plan.Prefactor, Model = plan.Model, Groups = plan.Groups, SpeciesList = [new() { Es = sp.Es, NodeCount = sp.NodeCount, Kx = sp.Kx, Ky = sp.Ky, Kz = sp.Kz, W = sp.W, M = [sp.M[keys[k].MIndex]], Tensor = [sp.Tensor[keys[k].MIndex]] }] };
            BetheMethod.StemExactKernel(one, [(0, 0)], p, pb, 1.4, () => false, (_, v, _) => Assert.True(v.Zip(all[k], (x, y) => Math.Abs(x - y)).Max() <= 1e-13 * v.Max(Math.Abs), $"key {k}"));
        }
    }

    private static StemSimulationResult RunProduct(Crystal crystal, StemMethod method = StemMethod.Coset, StemTdsKernel? kernel = null, int? layers = null, StemIonizationRequest[] ions = null)
    {
        var bethe = new BetheMethod(crystal); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(40, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.07, 0, crystal.RotationMatrix, [10.0], [-5.0], DynamicalRuns.Grid(9, Math.Sin(Conv * 1.05)), Conv, 0.04, 0.1, thread: 8, tdsKernel: kernel,
                options: new() { StructureMatrix = true, Method = method, AngularStep = 0.003, HolzLayers = layers }, ionizations: ions);
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(args.Error is null, args.Error?.ToString()); return bethe.ResultStem;
    }

    /// <summary>製品の入口 (RunSTEM)。等方の変位を異方性の書き方で与えると、層の数・基底・像とも等方の経路と同じになる (TDS の有無・HOLZ の判定・吸収の設定の受け渡しを守る)。異方性と等方の原子が混ざっていてもよい</summary>
    [NativeStemFact]
    public void Product_IsotropicTensor_GivesTheSameRun()
    {
        const double u = 0.0063;
        foreach (string aniso in new[] { $"Si1 {u} {u} {u} {u / 2} 0 0; O1 {u} {u} {u} {u / 2} 0 0", $"O1 {u} {u} {u} {u / 2} 0 0" })
        {
            var c = Load(Cif("4.9137 4.9137 5.4047 90 90 120", "P 32 2 1", "Si1 Si 0.4697 0 0.6666667 1; O1 O 0.4135 0.2669 0.7858 1", aniso), (0, 0, 1), mixed: true); var iso = new Crystal(c) { RotationMatrix = c.RotationMatrix };
            DiffuseScatteringFactor B(Crystal x) => new(DiffuseScatteringFactor.Type.B, true, 8 * Math.PI * Math.PI * u / 100, 0, new double[6], new double[6], x.CellValue);
            foreach (var a in iso.Atoms) a.Dsf = B(iso); foreach (var a in c.Atoms.Where(a => a.Label == "Si1" && !aniso.Contains("Si1"))) a.Dsf = B(c);
            var (x, y) = (RunProduct(c), RunProduct(iso)); output.WriteLine($"{x.Coset.ShortText}; {x.AbsorptionDetail}; damping {x.Coset.FolzDamping:e3} / {y.Coset.FolzDamping:e3}");
            Assert.Equal((StemMethod.Coset, y.Coset.HolzLayers, y.Coset.MatrixMax, y.Coset.SymmetryOrder), (x.Method, x.Coset.HolzLayers, x.Coset.MatrixMax, x.Coset.SymmetryOrder));
            Assert.Equal(y.Coset.FolzDamping, x.Coset.FolzDamping, 1e-9 * y.Coset.FolzDamping);
            foreach (var (p, q) in new[] { (x.ImageEla, y.ImageEla), (x.ImageTDS, y.ImageTDS) })
                Assert.True(p.Planes[0][0].Zip(q.Planes[0][0], (s, t) => Math.Abs(s - t)).Max() < 1e-5 * q.Planes[0][0].Max());
            Assert.True(x.ImageTDS.Planes[0][0].Min() > 0); Assert.False(x.Coset.StaticAtoms || x.Coset.RigidInPlane);
            Assert.Contains("tensor absorption", x.AbsorptionDetail); Assert.Contains("displacement tensor of each site", x.AbsorptionDetail); Assert.Equal(x.AbsorptionDetail, x.Run.Absorption); Assert.Equal("", y.AbsorptionDetail);
        }
    }

    /// <summary>第 1 ラウエ帯が見えるかは、異方性の席では輪の方位で平均した減衰で決める。1 つの方向だけ揺れの小さい席を、どの方向にも揺れの小さい席とみなすと、要らない HOLZ の層が入って行列が 10 倍になる</summary>
    [NativeStemFact]
    public void HolzLayers_FollowTheRingAverage()
    {
        // 面内の主値 0.0010 と 0.0230 Å²
        var c = Load(Cif("4.1 5.2 4.6 90 90 90", "P -1", "Zn1 Zn 0.13 0.21 0.32 1", "Zn1 0.020 0.004 0.010 0.0075 0 0"), (0, 0, 1)); var iso = new Crystal(c) { RotationMatrix = c.RotationMatrix };
        foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 8 * Math.PI * Math.PI * 0.00103 / 100, 0, new double[6], new double[6], iso.CellValue);
        static StemMethodForecast F(Crystal c) => new BetheMethod(c).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.003, Method = StemMethod.Coset }, KV, c.RotationMatrix, Conv, 1, 16, BetheMethod.Solver.Auto, 4, 0, null);
        var (x, y) = (F(c), F(iso)); output.WriteLine($"tensor: {x.HolzLayers} layers, dimension {x.Dimension}; isotropic with the smallest principal value: {y.HolzLayers} layers, dimension {y.Dimension}");
        Assert.Equal((0, 1), (x.HolzLayers, y.HolzLayers));
        // 減衰が 0.1 と 0.2 の間の輪は入れないが、輪を含む検出器なら知らせる。文の中の角度を指定すると、輪が入る
        foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.0022, 0, new double[6], new double[6], iso.CellValue);
        var faint = RunProduct(iso).Coset; output.WriteLine($"damping {faint.FolzDamping:f3}, ring {faint.FolzAngle * 1e3:f1} mrad, limit {faint.FaintFolzLimit * 1e3:f1} mrad: {string.Join(" ", faint.Notes)}");
        Assert.Equal(0, faint.HolzLayers); Assert.InRange(faint.FolzDamping, 0.1, 0.2); Assert.False(faint.FaintFolzNotable); // 検出器 40–100 mrad、輪は 104 mrad
        Assert.True((faint with { DetectorOuter = 0.12 }).FaintFolzNotable); Assert.Contains((faint with { DetectorOuter = 0.12 }).Notes, s => s.Contains("treated as weak"));
        Assert.True(double.IsNaN(faint.MissingFolzAngle)); Assert.True(faint.FaintFolzLimit > faint.FolzAngle + Conv);
    }

    /// <summary>CIF の OH の席は、ラベル・座標・占有率の同じ O と H の 2 つの異方性の原子になる (Atoms の等値では区別できない)。行列共有を指定したら計算できる</summary>
    [NativeStemFact]
    public void HydroxylSite_CanBeCalculated()
    {
        var c = Load(Cif("4.2 4.2 5.3 90 90 90", "P 4", "Mg1 Mg 0 0 0 1; Oh1 OH 0.3 0.3 0.22 1", "Mg1 0.008 0.008 0.010 0 0 0; Oh1 0.010 0.012 0.014 0.002 0.001 -0.001"), (0, 0, 1));
        Assert.Equal(3, c.Atoms.Length); Assert.Equal(c.Atoms[1], c.Atoms[2]); Assert.NotEqual(c.Atoms[1].AtomicNumber, c.Atoms[2].AtomicNumber);
        var r = RunProduct(c); Assert.Equal(StemMethod.Coset, r.Method); Assert.True(r.ImageTDS.Planes[0][0].Min() > 0); output.WriteLine($"{r.Coset.ShortText}; {r.AbsorptionDetail}");
        // 局所の核も席ごとの変位テンソルを使う。吸収を反射の方向の B にしたときは、核もそうして、記録に書く
        var local = RunProduct(c, kernel: StemTdsKernel.Local); Assert.Contains("detector TDS with the displacement tensor of each site", local.AbsorptionDetail);
        var saved = BetheMethod.AnisotropicAbsorption; BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB;
        // 状態の欄の短い句「displacement tensor」は、伝播の吸収にテンソルを使ったときだけ出す
        Assert.Contains("Absorption: displacement tensor", r.Run.ShortText); Assert.Contains("Absorption: displacement tensor", local.Run.ShortText);
        try
        {
            var (momentumB, localB) = (RunProduct(c), RunProduct(c, kernel: StemTdsKernel.Local)); Assert.StartsWith("detector TDS with the displacement tensor of each site", momentumB.AbsorptionDetail);
            Assert.Equal("the local detector TDS kernel uses the B along each reflection, not the displacement tensor", localB.AbsorptionDetail);
            foreach (var x in new[] { momentumB, localB }) { Assert.DoesNotContain("displacement tensor", x.Run.ShortText); Assert.Contains("DirectionalB", x.Run.ShortText); }
        }
        finally { BetheMethod.AnisotropicAbsorption = saved; }
    }

    /// <summary>方法の選び方: 自動でも行列共有 (12-22 の決定)。予測と実際の計算が一致する。主値が負のテンソルは、自動なら理由つきで入射方向別、行列共有の指定なら断る。
    /// EDX の基底の半径は面内の最小の主値で決め、面内に揺れない向きのある席は静止した原子と同じに扱う</summary>
    [NativeStemFact]
    public void Auto_UsesTheSharedMatrix()
    {
        static StemMethodForecast Forecast(Crystal c, StemMethod method) => new BetheMethod(c).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.004, Method = method }, KV, c.RotationMatrix, Conv, 1, 16, BetheMethod.Solver.Auto, 4, 0, null);
        var quartz = Load(Quartz, (0, 0, 1)); var run = RunProduct(quartz, StemMethod.Auto); Assert.Equal((StemMethod.Coset, StemCosetObstacle.None), (run.Method, run.MethodObstacle));
        foreach (var method in new[] { StemMethod.Auto, StemMethod.Coset }) { var g = Forecast(quartz, method); Assert.Equal((StemMethod.Coset, StemCosetObstacle.None), (g.Method, g.Obstacle)); }
        var bad = Load(Quartz.Replace("O1 0.0156", "O1 -0.0156"), (0, 0, 1)); Assert.NotEqual(Quartz, Quartz.Replace("O1 0.0156", "O1 -0.0156"));
        foreach (var method in new[] { StemMethod.Auto, StemMethod.Coset }) { var g = Forecast(bad, method); output.WriteLine(g.Reason); Assert.Equal((StemMethod.Conventional, StemCosetObstacle.AnisotropicDisplacement), (g.Method, g.Obstacle)); }
        var other = RunProduct(bad, StemMethod.Auto); Assert.Equal((StemMethod.Conventional, StemCosetObstacle.AnisotropicDisplacement, Forecast(bad, StemMethod.Auto).Reason), (other.Method, other.MethodObstacle, other.MethodReason));

        // EDX の基底の半径 (nm⁻¹) = 像だけのときの 30 に、最小の B (Å²) が 0.3 以上なら 10、それより小さければ 20、0 なら 30 を足す。U = 0.01 Å² は B = 0.79 Å²、0.002 Å² は 0.16 Å²
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(KV);
        foreach (var (u, radius) in new[] { ("0.01 0.01 0.01", 40), ("0.01 0.01 0.002", 40), ("0.01 0.002 0.01", 50), ("0.01 0 0.01", 60) }) // 11 22 33。c 軸入射なので 33 は効かない
        {
            var zn = Load(Cif("4.1 4.1 4.1 90 90 90", "P 1", "Zn1 Zn 0 0 0 1", $"Zn1 {u} 0 0 0"), (0, 0, 1));
            var g = new BetheMethod(zn).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.004, HolzLayers = 0 }, KV, zn.RotationMatrix, Conv, 1, 16, BetheMethod.Solver.Auto, 4, 1, null);
            Assert.Equal(StemMethod.Coset, g.Method); Assert.Equal(radius, Math.Sin(g.ElasticMaxAngle) / lambda, 6);
        }
        // EDX の像の Fourier 係数を残す計算は入射方向別になる。予測も同じ答え
        var raw = new BetheMethod(quartz).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.004, Method = StemMethod.Auto }, KV, quartz.RotationMatrix, Conv, 1, 16, BetheMethod.Solver.Auto, 4, 1, null, rawIq: true);
        Assert.Equal((StemMethod.Conventional, StemCosetObstacle.ConventionalSettings), (raw.Method, raw.Obstacle));
    }

    /// <summary>面内の 1 つの方向に揺れない席は、EDX の基底では静止した原子と同じに扱うが、注意の文では「熱振動の無い原子」とは言わない</summary>
    [NativeStemFact]
    public void RigidDirection_IsNotCalledAStaticAtom()
    {
        StemIonizationRequest[] ions = [new(new IonizationChannelSpec(30, IonizationShell.K))];
        StemCosetSummary Summary(string aniso, bool isotropicZero = false)
        {
            var c = Load(Cif("4.1 4.1 4.1 90 90 90", "P 1", "Zn1 Zn 0 0 0 1", aniso), (0, 0, 1));
            if (isotropicZero) foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0, 0, new double[6], new double[6], c.CellValue);
            return RunProduct(c, layers: 0, ions: ions).Coset;
        }
        var rigid = Summary("Zn1 0.01 0 0.01 0 0 0"); var fixedAtom = Summary("Zn1 0.01 0 0.01 0 0 0", true); var usual = Summary("Zn1 0.01 0.01 0.01 0 0 0");
        Assert.Equal((false, true), (rigid.StaticAtoms, rigid.RigidInPlane)); Assert.Equal((true, false), (fixedAtom.StaticAtoms, fixedAtom.RigidInPlane)); Assert.Equal((false, false), (usual.StaticAtoms, usual.RigidInPlane));
        Assert.Contains(rigid.Notes, x => x.Contains("do not vibrate along one direction")); Assert.DoesNotContain(rigid.Notes, x => x.Contains("B = 0"));
        Assert.Contains(fixedAtom.Notes, x => x.Contains("B = 0")); Assert.DoesNotContain(usual.Notes, x => x.Contains("vibrat"));
    }
}
