using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261225Cl 新規: 「イオン散乱因子を使用」(<see cref="ElasticIonModel"/>) が変えるのは弾性散乱の実部だけで、吸収・熱散漫散乱・後方散乱の源は、
/// 中性原子の計算と同じ値になること。直す前は、イオンの因子の「有限の部分」だけから吸収を求めていて、下の SrTiO₃ の U′₀ への寄与が、Ti⁴⁺ で中性原子の 0.58 倍、O²⁻ で 1.82 倍だった</summary>
[Collection("Bethe global settings")]
public class IonAbsorptionTests(ITestOutputHelper output)
{
    private const double KV = 200;

    /// <summary>SrTiO₃ (Sr²⁺・Ti⁴⁺・O²⁻、電荷は中性)。aniso: 酸素だけ異方性の変位 (β の主軸の比 3)</summary>
    private static Crystal SrTiO3(bool aniso = false)
    {
        var c = ConvertCrystalData.ConvertFromCifText("data_STO\n_cell_length_a 3.905\n_cell_length_b 3.905\n_cell_length_c 3.905\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + "_symmetry_space_group_name_H-M 'P m -3 m'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n"
            + "Sr1 Sr 0 0 0 1\nTi1 Ti 0.5 0.5 0.5 1\nO1 O 0.5 0.5 0 1\n").ToCrystal();
        foreach (var a in c.Atoms)
        {
            var (valence, b) = a.AtomicNumber switch { 38 => (2, 0.0062), 22 => (4, 0.0044), _ => (-2, 0.0073) }; // B [nm²]
            a.SubNumberElectron = Array.FindIndex(AtomStatic.ElectronScatteringPeng[a.AtomicNumber], e => e.Valence == valence);
            Assert.True(a.SubNumberElectron > 0);
            double beta = b / (4 * c.A * c.A); // β = B/(4a²) (立方晶)
            a.Dsf = aniso && a.AtomicNumber == 8 ? new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0, [beta, beta, beta * 3, 0, 0, 0], new double[6], c.CellValue)
                : new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], c.CellValue);
        }
        c.NotifyStructureChanged();
        Assert.True(Math.Abs(new BetheMethod(c).NetCellCharge()) < 1e-9);
        return c;
    }

    private static T With<T>(ElasticIonModel m, Func<T> f)
    {
        var old = BetheMethod.ElasticIonModel;
        try { BetheMethod.ElasticIonModel = m; return f(); }
        finally { BetheMethod.ElasticIonModel = old; }
    }

    private static readonly (int H, int K, int L)[] Indices = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 0, 0), (0, 0, 2), (2, 1, 1), (3, 0, 1), (4, 2, 0)];

    /// <summary>getU: 全立体角・環状 (1 ベクトル・2 ベクトル) の吸収は中性原子と同じ。弾性の実部はイオンの因子で変わる (g = 0 でも)</summary>
    [Theory]
    [InlineData(ElasticIonModel.IonScreened)]
    [InlineData(ElasticIonModel.IonFull)]
    public void Absorption_IsThatOfNeutralAtoms_ElasticPartIsNot(ElasticIonModel model)
    {
        var c = SrTiO3();
        BetheMethod.Beam Beam((int, int, int) i) => new(i, c.MatrixInverseTransposed * i);
        (Complex Real, Complex Imag)[] All(double inner, double outer, bool two) => [.. Indices.Select(i => two
            ? new BetheMethod(c).getU(KV, Beam(i), Beam((1, 1, 1)), inner, outer, cache: false) : new BetheMethod(c).getU(KV, Beam(i), null, inner, outer, cache: false))];
        foreach (var (inner, outer, two) in new[] { (double.NaN, double.NaN, false), (0.08, 0.25, false), (0.08, 0.25, true), (Math.PI / 2, Math.PI, false) })
        {
            var neutral = With(ElasticIonModel.Neutral, () => All(inner, outer, two)); var ion = With(model, () => All(inner, outer, two));
            Assert.True(neutral[0].Imag.Magnitude > 0);
            Assert.Equal(neutral.Select(u => u.Imag), ion.Select(u => u.Imag));
            Assert.Contains(neutral.Zip(ion), p => (p.First.Real - p.Second.Real).Magnitude > 1e-2 * p.First.Real.Magnitude);
        }
        // 直す前の値の大きさ (イオンの有限の部分だけから求めた吸収 ÷ 中性原子)。上の比較が鈍くないことの確かめも兼ねる
        foreach (var a in c.Atoms)
        {
            double F(int sub) => AtomStatic.ElectronScatteringPeng[a.AtomicNumber][sub].FactorImaginary(KV, 0, a.Dsf.Biso);
            output.WriteLine($"{AtomStatic.AtomicName(a.AtomicNumber)} {AtomStatic.ElectronScatteringPeng[a.AtomicNumber][a.SubNumberElectron].Valence:+0;-0}: {F(a.SubNumberElectron) / F(0):f3}");
            Assert.True(Math.Abs(F(a.SubNumberElectron) / F(0) - 1) > 0.1);
        }
    }

    /// <summary>異方性の変位テンソルの吸収 (SAED の U′) も中性原子と同じ</summary>
    [Fact]
    public void TensorAbsorption_IsThatOfNeutralAtoms()
    {
        var c = SrTiO3(aniso: true);
        double[] Run() => [.. new BetheMethod(c).GetDifractedBeamAmpriltudes(60, KV, new Matrix3D(), 20).OrderBy(b => b.H).ThenBy(b => b.K).ThenBy(b => b.L).SelectMany(b => new[] { b.Uimag.Real, b.Uimag.Imaginary })];
        var saved = BetheMethod.AnisotropicAbsorption;
        try
        {
            BetheMethod.AnisotropicAbsorption = AnisotropicAbsorptionModel.Tensor;
            var (neutral, ion) = (With(ElasticIonModel.Neutral, Run), With(ElasticIonModel.IonFull, Run));
            Assert.Equal(neutral.Length, ion.Length); double scale = neutral.Max(Math.Abs);
            Assert.True(scale > 0); Assert.All(neutral.Zip(ion), p => Assert.True(Math.Abs(p.First - p.Second) <= 1e-12 * scale));
            // 270102Cl 追加: ポテンシャルの像も同じ反射 (U′ を含む) から作るので、記録の吸収の欄も回折の計算と同じ
            var b = new BetheMethod(c); var beams = b.GetDifractedBeamAmpriltudes(60, KV, new Matrix3D(), 20);
            Assert.Equal(("tensor absorption", "Fourier synthesis"), (b.DescribeRun("", beams, KV, new Matrix3D(), 60, [], potentialImage: true).Absorption, b.DescribeRun("", beams, KV, new Matrix3D(), 60, [], potentialImage: true).Solver));
        }
        finally { BetheMethod.AnisotropicAbsorption = saved; }
    }

    /// <summary>STEM の検出器の核 (中点の核・異方性の局所の核の両方の表) と、菊池線の散乱源も中性原子と同じ</summary>
    [Fact]
    public void StemKernelAndKikuchiSource_AreThoseOfNeutralAtoms()
    {
        var c = SrTiO3(); BetheMethod.Beam[] beams = [.. Indices.Select(i => new BetheMethod.Beam(i, c.MatrixInverseTransposed * i))]; int n = beams.Length;
        Complex[] Stem() { var b = new BetheMethod(c); var d = new Complex[n * n]; b.FillStemNonLocalUq(b.CreateStemNonLocalKernelPlan(KV, 0.08, 0.25), beams, (1, 1, 0), c.MatrixInverseTransposed * (1, 1, 0), d, 0); return d; }
        var s0 = With(ElasticIonModel.Neutral, Stem); Assert.Contains(s0, x => x != Complex.Zero); Assert.Equal(s0, With(ElasticIonModel.IonFull, Stem));
        double[] Source() { var k = new KikuchiTdsEinsteinKernel(c); return [.. Enumerable.Range(0, c.Atoms.Length).SelectMany(a => new[] { 0.5, 5, 40 }.Select(s2 => k.SourceAmplitude(a, s2)))]; }
        var k0 = With(ElasticIonModel.Neutral, Source); Assert.All(k0, x => Assert.True(x > 0)); Assert.Equal(k0, With(ElasticIonModel.IonFull, Source));
    }
}
