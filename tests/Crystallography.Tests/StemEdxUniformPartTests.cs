using System.ComponentModel;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規 (試作): STEM-EDX の、熱散漫散乱を受けた電子による一様な寄与 μ₀₀·[t − ∫₀ᵗ C(R, z) dz]。行列共有と入射方向別の両方</summary>
[Collection("Bethe global settings")]
public class StemEdxUniformPartTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.015, A = 0.3905;

    /// <param name="b">Sr・Ti・O の B (Å²)</param>
    private static Crystal SrTiO3(double[] b, double turn = 0)
    {
        string F(double v) => v.ToString("r", System.Globalization.CultureInfo.InvariantCulture);
        var c = ConvertCrystalData.ConvertFromCifText($"""
            data_STO
            _cell_length_a 3.905
            _cell_length_b 3.905
            _cell_length_c 3.905
            _cell_angle_alpha 90
            _cell_angle_beta 90
            _cell_angle_gamma 90
            _symmetry_space_group_name_H-M 'P m -3 m'
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            _atom_site_occupancy
            _atom_site_B_iso_or_equiv
            Sr1 Sr 0 0 0 1 {F(b[0])}
            Ti1 Ti 0.5 0.5 0.5 1 {F(b[1])}
            O1 O 0.5 0.5 0 1 {F(b[2])}
            """).ToCrystal();
        c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn * Math.PI / 180) * StemDirectionGridTests.ZoneRotation(c, 0, 0, 1); return c;
    }

    internal static StemSimulationResult Run(Crystal c, StemMethod method, double[] thicknesses, double[] defocus, double inner = 0, double outer = 1.4, int waves = 60, double step = 0.003, bool uniform = true, double pMax = double.NaN, double slice = 0.5)
    {
        var bethe = new BetheMethod(c); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null); BetheMethod.StemEdxUniformForTest = uniform;
        try
        {
            bethe.RunSTEM(waves, KV, 5e5, 3, slice, new System.Drawing.Size(6, 6), A / 6, 0, c.RotationMatrix, thicknesses, defocus, DynamicalRuns.Grid(2 * (int)Math.Ceiling(Conv * 1.05 / step), Math.Sin(Conv * 1.05)), Conv, inner, outer, thread: 8,
                ionizations: [new(new(8, IonizationShell.K)), new(new(22, IonizationShell.K)), new(new(38, IonizationShell.LTotal))], options: new() { Method = method, AngularStep = step, HolzLayers = method == StemMethod.Coset ? 0 : null, PMax = method == StemMethod.Coset ? pMax : double.NaN });
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); BetheMethod.StemEdxUniformForTest = false; }
        Assert.True(args.Error is null, args.Error?.ToString()); Assert.Equal(method, bethe.ResultStem.Method); return bethe.ResultStem;
    }

    /// <summary>熱振動が無ければ、電子は 1 つも失われないので、どの画素・焦点・厚さでも一様な寄与は 0。厚さの順が逆でも、重なっていても、0 でもよい。
    /// 入射方向別は、重なり合う 2 つの円盤の片方にしか無い波 (基底の縁) の分だけ画素ごとに残る。画素の平均は、高次ラウエ帯の波が無ければ丸め誤差の範囲で 0、あれば 2e-5 ほど (弾性の像の平均にも同じ大きさのずれがある)。画素ごとの残りは波を増やすと減る</summary>
    [NativeStemFact] public void StaticLattice_HasNoUniformPart_SharedMatrix() => StaticLattice_HasNoUniformPart(StemMethod.Coset);
    [NativeStemFact] public void StaticLattice_HasNoUniformPart_PerDirection() => StaticLattice_HasNoUniformPart(StemMethod.Conventional);
    private void StaticLattice_HasNoUniformPart(StemMethod method)
    {
        double[] t = [20, 5, 0, 20, 12]; bool shared = method == StemMethod.Coset; double previous = double.PositiveInfinity;
        foreach (int waves in shared ? new[] { 60 } : [60, 250])
        {
            var r = Run(SrTiO3([0, 0, 0]), method, t, [-30.0, 0, 25], waves: waves); Assert.Equal(3, r.EdxSignals.Length); double worst = 0, mean = 0;
            foreach (var s in r.EdxSignals) for (int i = 0; i < t.Length; i++) foreach (var plane in s.UniformPart.Planes[i]) { worst = Math.Max(worst, plane.Max(Math.Abs) / (s.UniformRate * 20)); mean = Math.Max(mean, Math.Abs(plane.Average()) / (s.UniformRate * 20)); }
            output.WriteLine($"{method}, {waves} waves: largest |t − L| / t = {worst:e2}, of the mean over the pixels {mean:e2}");
            Assert.True(mean < (waves == 60 ? 1e-9 : 1e-4), $"{mean:e2}"); Assert.True(shared ? worst < 1e-9 : worst < previous / 2, $"{waves} {worst:e2} {previous:e2}"); previous = worst;
        }
    }

    /// <summary>熱振動があるとき、L(R, t) = ∫C dz を、検出器を全部の角度に広げた弾性の像 C(R, z) (別の経路の計算) の Gauss–Legendre の求積と比べる。どのチャネルでも (一様な寄与) / μ₀₀ は同じで、厚さとともに増え、
    /// EDX の像そのものは、項を求めないときと変わらない</summary>
    [NativeStemFact] public void UniformPart_IsTheIntegralOfTheLostElectrons_SharedMatrix() => UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod.Coset);
    [NativeStemFact] public void UniformPart_IsTheIntegralOfTheLostElectrons_PerDirection() => UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod.Conventional);
    private void UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod method)
    {
        const double T = 15; double[] defocus = [-20.0, 10]; var rule = new MathNet.Numerics.Integration.GaussLegendreRule(0, T, 12); double[] z = [.. Enumerable.Range(0, 12).Select(rule.GetAbscissa)];
        var c = SrTiO3([0.62, 0.44, 0.73]); var r = Run(c, method, [T, T / 2, .. z], defocus, slice: 0.25); var plain = Run(c, method, [T, T / 2, .. z], defocus, uniform: false, slice: 0.25);
        double worst = 0, spread = 0, size = 0;
        for (int d = 0; d < 2; d++) for (int p = 0; p < 36; p++)
            {
                double lost = Enumerable.Range(0, 12).Sum(i => rule.GetWeight(i) * (1 - r.ImageEla.Planes[i + 2][d][p])); double[] term = [.. r.EdxSignals.Select(s => s.UniformPart.Planes[0][d][p] / s.UniformRate)];
                worst = Math.Max(worst, Math.Abs(term[0] - lost)); spread = Math.Max(spread, term.Max() - term.Min()); size = Math.Max(size, lost); Assert.True(r.EdxSignals[0].UniformPart.Planes[1][d][p] < r.EdxSignals[0].UniformPart.Planes[0][d][p]);
            }
        output.WriteLine($"{method}: t − L up to {size:f3} of {T} nm; largest difference from the integral of the elastic image {worst / T:e2} t; between the channels {spread / T:e1} t");
        Assert.True(size > 0.05 * T); Assert.True(worst < (method == StemMethod.Coset ? 1e-5 : 3e-3) * T, $"{worst / T:e2}"); Assert.True(spread < 1e-12 * T);
        for (int e = 0; e < 3; e++)
        {
            Assert.Null(plain.EdxSignals[e].UniformPart); Assert.Equal(plain.EdxSignals[e].Channel, r.EdxSignals[e].Channel);
            for (int i = 0; i < 2; i++) for (int d = 0; d < 2; d++) Assert.True(plain.EdxSignals[e].Image.Planes[i][d].Zip(r.EdxSignals[e].Image.Planes[i][d], (x, y) => Math.Abs(x - y)).Max() < 1e-12 * plain.EdxSignals[e].Image.Planes[i][d].Max());
        }
    }
}
