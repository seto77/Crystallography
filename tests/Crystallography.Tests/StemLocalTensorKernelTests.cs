using System.ComponentModel;
using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規: STEM の環状検出器の TDS の局所の核を、席ごとの変位テンソルで作る計算器 (BetheMethod.StemLocalTensorKernel)。
/// 定義との一致、等方のテンソルが従来の値に戻ること、全立体角の和が吸収に等しいこと、進む向きに揺れない席、向きの回転、使えないテンソル、製品の入口</summary>
[Collection("Bethe global settings")]
public class StemLocalTensorKernelTests(ITestOutputHelper output)
{
    private const double KV = 200;
    private const int Phi = -48;

    private static string Cif(string cell, string group, string atoms, string aniso) => (string)typeof(StemCosetAnisotropicTests).GetMethod("Cif", System.Reflection.BindingFlags.NonPublic | System.Reflection.BindingFlags.Static).Invoke(null, [cell, group, atoms, aniso]);
    /// <summary>単斜 P 2₁。どちらの席も一般の位置で、U は 6 成分とも 0 でない (等価な 2 つの位置で U12・U23 の符号が違う)</summary>
    private static readonly string Monoclinic = Cif("5.1 6.2 7.4 90 103 90", "P 1 21 1", "Zn1 Zn 0.13 0.21 0.32 1; O1 O 0.37 0.08 0.61 1", "Zn1 0.012 0.007 0.019 0.003 0.002 -0.001; O1 0.009 0.016 0.008 -0.002 0.001 0.003");
    private static Crystal Load(string cif, (int U, int V, int W) zone, double turn = 0)
    {
        var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
        c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(c, zone.U, zone.V, zone.W);
        return c;
    }
    private static Crystal Isotropic(Crystal c, double b)
    {
        var iso = new Crystal(c) { RotationMatrix = c.RotationMatrix };
        foreach (var a in iso.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], iso.CellValue);
        return iso;
    }
    private static Complex Kernel(BetheMethod.StemLocalTensorKernel k, Crystal c, (int H, int K, int L) h) => k.Imag(h, c.RotationMatrix * c.MatrixInverseTransposed * h);
    private static BetheMethod.StemLocalTensorKernel Create(Crystal c, double inner, double outer, int phi = Phi) => new BetheMethod(c).CreateStemLocalTensorKernel(KV, inner, outer, c.RotationMatrix, phi);
    private static readonly (int H, int K, int L)[] Reflections = [(0, 0, 0), (1, 0, 0), (0, 2, 1), (-2, 1, 3), (4, -5, 2), (3, 6, -7), (-9, 2, 4)];

    /// <summary>定義 Σ_席 occ e^{2πi G·r} ∫dΩ f(q)f(q′)[χ(G) − χ(q)χ(q′)]、q = κ − G/2、q′ = κ + G/2 と比べる。χ は CIF の U の定義のまま (デカルトのテンソルも、進む向きの符号の約束も使わない)。
    /// 低い指数の向きでない結晶なので、どの反射も進む向きの成分を持つ</summary>
    [Fact]
    public void Kernel_MatchesTheDefinition()
    {
        double[] zn = [0.012, 0.007, 0.019, 0.003, 0.002, -0.001], o = [0.009, 0.016, 0.008, -0.002, 0.001, 0.003]; // 11 22 33 12 13 23 (Å²)
        (int Z, double X, double Y, double Zc, double[] U)[] sites = [(30, 0.13, 0.21, 0.32, zn), (30, 0.87, 0.71, 0.68, [zn[0], zn[1], zn[2], -zn[3], zn[4], -zn[5]]),
            (8, 0.37, 0.08, 0.61, o), (8, 0.63, 0.58, 0.39, [o[0], o[1], o[2], -o[3], o[4], -o[5]])];
        var c = Load(Monoclinic, (1, -2, 2), 17); c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0.4, 0), 0.31) * c.RotationMatrix; var back = c.RotationMatrix.Inverse();
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV), gamma = 1 + UniversalConstants.e0 * KV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
        var kernel = Create(c, 0.03, 0.12); Assert.Equal(0, kernel.ScalarAtoms); Assert.Equal(4, kernel.Plan.Groups.Length);
        Vector3DBase[] axes = [c.A_Axis, c.B_Axis, c.C_Axis]; var star = new[] { (1, 0, 0), (0, 1, 0), (0, 0, 1) }.Select(h => (c.MatrixInverseTransposed * h).Length / 10).ToArray();
        double Chi(Vector3DBase qLab, double[] u)
        {
            var q = back * qLab; var h = axes.Select((a, i) => (a.X * q.X + a.Y * q.Y + a.Z * q.Z) * star[i]).ToArray(); // a*_i h_i (Å⁻¹)
            return Math.Exp(-2 * Math.PI * Math.PI * (u[0] * h[0] * h[0] + u[1] * h[1] * h[1] + u[2] * h[2] * h[2] + 2 * (u[3] * h[0] * h[1] + u[4] * h[0] * h[2] + u[5] * h[1] * h[2])));
        }
        double worst = 0, wrong = 0, along = 0, peak = Kernel(kernel, c, (0, 0, 0)).Magnitude;
        foreach (var h in Reflections)
        {
            var g = c.RotationMatrix * c.MatrixInverseTransposed * h; Complex sum = 0, flipped = 0; along = Math.Max(along, Math.Abs(g.Z));
            foreach (var s in sites)
            {
                var sp = kernel.Plan.SpeciesList.Single(x => ReferenceEquals(x.Es, AtomStatic.ElectronScatteringPeng[s.Z][0])); double a = 0, b = 0;
                for (int k = 0; k < sp.NodeCount; k++)
                {
                    // 実験室の波数の変化: 電子は −z へ進むので、散乱で z の成分は増える
                    Vector3DBase kappa = new(sp.Kx[k], sp.Ky[k], k0 - Math.Sqrt(k0 * k0 - sp.Kx[k] * sp.Kx[k] - sp.Ky[k] * sp.Ky[k])), q1 = kappa - g / 2, q2 = kappa + g / 2;
                    double ff = sp.W[k] * sp.Es.ElasticFactorWithTail(q1.Length2 / 400, true, kernel.Plan.Model) * sp.Es.ElasticFactorWithTail(q2.Length2 / 400, true, kernel.Plan.Model);
                    a += ff * (Chi(g, s.U) - Chi(q1, s.U) * Chi(q2, s.U));
                    b += ff * (Chi(g, s.U) - Chi(new(q1.X, q1.Y, -q1.Z), s.U) * Chi(new(q2.X, q2.Y, -q2.Z), s.U));
                }
                var phase = Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * (h.H * s.X + h.K * s.Y + h.L * s.Zc)); sum += a * phase; flipped += b * phase;
            }
            double scale = gamma / Math.PI / c.Volume * gamma * k0 / 2 * 0.01;
            worst = Math.Max(worst, (Kernel(kernel, c, h) - scale * sum).Magnitude); wrong = Math.Max(wrong, (scale * (flipped - sum)).Magnitude);
        }
        output.WriteLine($"difference {worst / peak:e1}, tensor with the wrong sign of z {wrong / peak:e1}, largest component of G along the beam {along:f1} nm^-1");
        Assert.True(worst < 1e-10 * peak, $"{worst / peak:e2}"); Assert.True(wrong > 1e-4 * peak && along > 1);
    }

    /// <summary>等方の変位を異方性の書き方で与えると、従来の核 (getU) に丸めの範囲で一致する。等方の結晶では計算器を作らない (従来の経路のまま)</summary>
    [Fact]
    public void IsotropicTensor_EqualsThePreviousKernel()
    {
        const double u = 0.0063; double b = 8 * Math.PI * Math.PI * u / 100;
        var c = Load(Cif("4.9137 4.9137 5.4047 90 90 120", "P 32 2 1", "Si1 Si 0.4697 0 0.6666667 1; O1 O 0.4135 0.2669 0.7858 0.7", $"Si1 {u} {u} {u} {u / 2} 0 0; O1 {u} {u} {u} {u / 2} 0 0"), (1, 1, 2), 11);
        var iso = Isotropic(c, b); var old = new BetheMethod(iso); Assert.Null(Create(iso, 0.03, 0.12));
        foreach (var (inner, outer) in new[] { (0, 0.005), (0.02, 0.05), (0.08, 0.25) })
        {
            var kernel = Create(c, inner, outer); double peak = Kernel(kernel, c, (0, 0, 0)).Magnitude;
            foreach (var h in Reflections)
                Assert.True((Kernel(kernel, c, h) - old.getU(KV, new BetheMethod.Beam(h, c.RotationMatrix * c.MatrixInverseTransposed * h), null, inner, outer, nPhi: Phi, cache: false).Imag).Magnitude < 1e-10 * peak, $"{inner}-{outer} {h}");
        }
    }

    /// <summary>検出器を全立体角に広げた和は、同じ変位テンソルの吸収 U′ (別の求積: 角度の展開) に等しい = 検出器に入らない電子も含めた TDS の全体が、弾性の波から失われる分とつりあう</summary>
    [Fact]
    public void FullSolidAngle_EqualsTheAbsorption()
    {
        var c = Load(Monoclinic, (1, -2, 2), 17); double[] edges = [0, 0.004, 0.015, 0.05, 0.15, 0.5, 1.2, Math.PI];
        var rings = edges.Zip(edges.Skip(1)).Select(x => Create(c, x.First, x.Second)).ToArray();
        var factors = Activator.CreateInstance(typeof(BetheMethod).GetNestedType("AngularFactors", System.Reflection.BindingFlags.NonPublic), [KV, BetheMethod.AbsorptionElasticModel]);
        var type = typeof(BetheMethod).GetNestedType("TensorAbsorption", System.Reflection.BindingFlags.NonPublic); var tensor = Activator.CreateInstance(type, [c, ElasticIonModel.Neutral, factors]);
        var full = (Dictionary<(int H, int K, int L), Complex>)type.GetMethod("UPrime").Invoke(tensor, [c.RotationMatrix.Inverse() * new Vector3DBase(0, 0, -1), Reflections, -1, null]);
        double u0 = full[(0, 0, 0)].Magnitude, worst = Reflections.Max(h => (rings.Aggregate(Complex.Zero, (s, r) => s + Kernel(r, c, h)) - full[h]).Magnitude) / u0;
        output.WriteLine($"largest difference {worst:e1} of U'(0)"); Assert.True(worst < 1e-4, $"{worst:e2}");
    }

    /// <summary>1 つの方向だけに揺れる席 (主値の 2 つが 0)。揺れに垂直な反射では GᵀBG = 0 だが、検出器へ散乱される波数は揺れの向きの成分を持つので、TDS は 0 でない (従来の式は 0 とした)。000 の値は等価な等方の B と違う</summary>
    [Fact]
    public void OneDirectionalDisplacement_StillScatters()
    {
        var c = Load(Cif("4 5 6 90 90 90", "P 1", "Zn1 Zn 0 0 0 1", "Zn1 0.02 0 0 0 0 0"), (0, 0, 1)); var kernel = Create(c, 0.03, 0.12); var old = new BetheMethod(c); Assert.Equal(0, kernel.ScalarAtoms);
        double Old((int, int, int) h) => old.getU(KV, new BetheMethod.Beam(h, c.RotationMatrix * c.MatrixInverseTransposed * h), null, 0.03, 0.12, nPhi: Phi, cache: false).Imag.Real;
        double k0 = Kernel(kernel, c, (0, 0, 0)).Real, across = Kernel(kernel, c, (0, 1, 0)).Real, along = Kernel(kernel, c, (1, 0, 0)).Real;
        output.WriteLine($"000: {k0:e3} (previous {Old((0, 0, 0)):e3}), 010: {across:e3} ({Old((0, 1, 0)):e3}), 100: {along:e3} ({Old((1, 0, 0)):e3})");
        Assert.True(k0 > 0 && across > 0.5 * k0 && across < k0); Assert.Equal(0, Old((0, 1, 0)));
        // 試料をビームのまわりに回しても、反射ごとの値は変わらない (検出器は円環)
        var turned = Load(Cif("4 5 6 90 90 90", "P 1", "Zn1 Zn 0 0 0 1", "Zn1 0.02 0 0 0 0 0"), (0, 0, 1), 37); var other = Create(turned, 0.03, 0.12);
        foreach (var h in Reflections) Assert.True((Kernel(kernel, c, h) - Kernel(other, turned, h)).Magnitude < 1e-7 * k0, $"{h}: {(Kernel(kernel, c, h) - Kernel(other, turned, h)).Magnitude / k0:e2}");
    }

    /// <summary>主値が負のテンソルの原子だけ従来の式に戻し、ほかの原子は変位テンソルで計算する。使えるテンソルが 1 つも無ければ計算器を作らない</summary>
    [Fact]
    public void UnusableTensors_KeepThePreviousKernel()
    {
        const string good = "Zn1 0.012 0.007 0.019 0.003 0.002 -0.001", bad = "O1 0.009 -0.016 0.008 -0.002 0.001 0.003";
        static string Model(string atoms, string aniso) => Cif("5.1 6.2 7.4 90 103 90", "P 1 21 1", atoms, aniso);
        const string zn = "Zn1 Zn 0.13 0.21 0.32 1", o = "O1 O 0.37 0.08 0.61 1";
        Crystal both = Load(Model(zn + "; " + o, good + "; " + bad), (1, -2, 2)), first = Load(Model(zn, good), (1, -2, 2)), second = Load(Model(o, bad), (1, -2, 2));
        Assert.Null(Create(second, 0.03, 0.12)); Assert.Equal(0, Create(first, 0.03, 0.12).ScalarAtoms); var kernel = Create(both, 0.03, 0.12); Assert.Equal(1, kernel.ScalarAtoms);
        var alone = Create(first, 0.03, 0.12); var old = new BetheMethod(second); double peak = Kernel(kernel, both, (0, 0, 0)).Magnitude;
        foreach (var h in Reflections)
        {
            var expected = Kernel(alone, first, h) + old.getU(KV, new BetheMethod.Beam(h, both.RotationMatrix * both.MatrixInverseTransposed * h), null, 0.03, 0.12, nPhi: Phi, cache: false).Imag;
            Assert.True((Kernel(kernel, both, h) - expected).Magnitude < 1e-12 * peak, $"{h}");
        }
    }

    /// <summary>成分の欠けた (CIF の「?」) テンソルの席は、熱振動が無いものとして扱われ、TDS に寄与しない。ほかの原子は変位テンソルのまま</summary>
    [Fact]
    public void MissingComponents_GiveNoDiffuseScattering()
    {
        const string zn = "Zn1 Zn 0.13 0.21 0.32 1", o = "O1 O 0.37 0.08 0.61 1", good = "Zn1 0.012 0.007 0.019 0.003 0.002 -0.001"; const string cell = "5.1 6.2 7.4 90 103 90", group = "P 1 21 1";
        Crystal both = Load(Cif(cell, group, zn + "; " + o, good + "; O1 0.009 ? 0.008 -0.002 0.001 0.003"), (1, -2, 2)), first = Load(Cif(cell, group, zn, good), (1, -2, 2));
        Assert.True(double.IsNaN(both.Atoms.Single(a => a.AtomicNumber == 8).Dsf.B22));
        Crystal alone = Load(Cif(cell, group, o, "O1 0.009 ? 0.008 -0.002 0.001 0.003"), (1, -2, 2)); Assert.Null(Create(alone, 0.03, 0.12));
        var kernel = Create(both, 0.03, 0.12); Assert.Equal(1, kernel.ScalarAtoms); var expected = Create(first, 0.03, 0.12); double peak = Kernel(expected, first, (0, 0, 0)).Magnitude;
        foreach (var h in Reflections) Assert.True((Kernel(kernel, both, h) - Kernel(expected, first, h)).Magnitude < 1e-12 * peak, $"{h}");
    }

    private static StemSimulationResult Run(Crystal crystal, double inner = 0.04, double outer = 0.1, StemTdsKernel? kernel = null, int waves = 60)
    {
        var bethe = new BetheMethod(crystal); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(waves, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.07, 0, crystal.RotationMatrix, [10.0], [-5.0], DynamicalRuns.Grid(11, Math.Sin(0.015 * 1.05)), 0.015, inner, outer, thread: 8, tdsKernel: kernel, options: new() { Method = StemMethod.Conventional });
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(args.Error is null, args.Error?.ToString()); return bethe.ResultStem;
    }
    private static double Difference(StemSimulationResult a, StemSimulationResult b) => a.ImageTDS.Planes[0][0].Zip(b.ImageTDS.Planes[0][0], (x, y) => Math.Abs(x - y)).Max() / b.ImageTDS.Planes[0][0].Max();

    /// <summary>製品の入口 (入射方向別)。等方の変位を異方性の書き方で与えると、等方の結晶と同じ像になる。変位が異方性なら、従来の核 (吸収を DirectionalB にすると使う) と違う像になり、どの核かが結果に残る</summary>
    [NativeStemFact]
    public void PerDirectionRun_UsesTheTensorKernel()
    {
        const double u = 0.0063; var c = Load(Cif("4.9137 4.9137 5.4047 90 90 120", "P 32 2 1", "Si1 Si 0.4697 0 0.6666667 1; O1 O 0.4135 0.2669 0.7858 1", $"Si1 {u} {u} {u} {u / 2} 0 0; O1 {u} {u} {u} {u / 2} 0 0"), (0, 0, 1));
        var (x, y) = (Run(c), Run(Isotropic(c, 8 * Math.PI * Math.PI * u / 100))); output.WriteLine($"isotropic tensor: {Difference(x, y):e1}; {x.AbsorptionDetail}");
        Assert.True(Difference(x, y) < 1e-4, $"{Difference(x, y):e2}"); Assert.Contains("the detector TDS kernel uses the displacement tensor of each site", x.AbsorptionDetail); Assert.Equal(x.AbsorptionDetail, x.Run.Absorption); Assert.Equal("", y.AbsorptionDetail);

        var aniso = Load(Cif("4.1 5.2 4.6 90 90 90", "P -1", "Zn1 Zn 0.13 0.21 0.32 1; O1 O 0.37 0.08 0.61 1", "Zn1 0.020 0.005 0.010 0.006 0.003 -0.002; O1 0.008 0.025 0.012 -0.008 0.002 0.004"), (0, 0, 1));
        var tensor = Run(aniso); StemSimulationResult directional; var saved = BetheMethod.AnisotropicAbsorption;
        BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB; try { directional = Run(aniso); } finally { BetheMethod.AnisotropicAbsorption = saved; }
        output.WriteLine($"anisotropic: {Difference(tensor, directional):e1} from the previous kernel; {directional.AbsorptionDetail}"); Assert.True(Difference(tensor, directional) > 0.02); Assert.Equal("", directional.AbsorptionDetail);
        Assert.Contains("scalar B along each reflection", Run(aniso, kernel: StemTdsKernel.Midpoint, waves: 8).AbsorptionDetail);
    }
}
