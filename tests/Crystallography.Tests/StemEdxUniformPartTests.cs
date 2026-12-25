using System.ComponentModel;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規: STEM-EDX の像に足す、熱散漫散乱を受けた電子による一様な寄与 μ₀₀·[t − ∫₀ᵗ C(R, z) dz]。行列共有と入射方向別の両方</summary>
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

    internal static StemSimulationResult Run(Crystal c, StemMethod method, double[] thicknesses, double[] defocus, double inner = 0, double outer = 1.4, int waves = 60, double step = 0.003, bool rawIq = false, double pMax = double.NaN, double slice = 0.5, List<StemProgressInfo> progress = null)
    {
        var bethe = new BetheMethod(c); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        if (progress != null) bethe.StemProgressChanged += (s, e) => { lock (progress) progress.Add((StemProgressInfo)e.UserState); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(waves, KV, 5e5, 3, slice, new System.Drawing.Size(6, 6), A / 6, 0, c.RotationMatrix, thicknesses, defocus, DynamicalRuns.Grid(2 * (int)Math.Ceiling(Conv * 1.05 / step), Math.Sin(Conv * 1.05)), Conv, inner, outer, thread: 8,
                ionizations: [new(new(8, IonizationShell.K), CaptureRawIq: rawIq), new(new(22, IonizationShell.K)), new(new(38, IonizationShell.LTotal))], options: new() { StructureMatrix = true, Method = method, AngularStep = step, HolzLayers = method == StemMethod.Coset ? 0 : null, PMax = method == StemMethod.Coset ? pMax : double.NaN });
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(args.Error is null, args.Error?.ToString()); Assert.Equal(method, bethe.ResultStem.Method); return bethe.ResultStem;
    }

    /// <summary>熱振動が無ければ電子は失われないので、一様な寄与は求めず、像にも足さない (要求したチャネルだけが返る)</summary>
    [NativeStemFact] public void StaticLattice_HasNoUniformPart()
    {
        foreach (var method in new[] { StemMethod.Coset, StemMethod.Conventional })
        {
            var r = Run(SrTiO3([0, 0, 0]), method, [5], [0.0]); Assert.Equal(3, r.EdxSignals.Length);
            Assert.All(r.EdxSignals, s => { Assert.Null(s.DiffusePart); Assert.Equal(0, s.UniformRate); Assert.IsNotType<CoherentPathShape>(s.Data.Shape); });
        }
    }

    /// <summary>暗視野の強度の注意 (結果の要約) は、熱振動があるときだけ付く。進捗の仮のチャネルは名前を持たず、要求したチャネルの後に 1 つだけ来る</summary>
    [NativeStemFact] public void DarkFieldNoteAndProgress_FollowTheThermalVibration()
    {
        foreach (bool thermal in new[] { true, false })
        {
            var progress = new List<StemProgressInfo>(); var r = Run(SrTiO3(thermal ? [0.62, 0.44, 0.73] : [0, 0, 0]), StemMethod.Conventional, [5], [0.0], inner: 0.03, outer: 0.1, progress: progress);
            Assert.Equal(thermal, r.Basis.DetailText.Contains("dark-field intensities")); StemProgressInfo[] seen; lock (progress) seen = [.. progress];
            Assert.NotEmpty(seen); Assert.All(seen, p => { Assert.Equal((thermal, thermal ? 4 : 3), (p.UniformPart, p.ChannelCount)); if (p.Stage == StemStage.IonizationQ) Assert.Equal(p.ChannelIndex < 3, p.Channel is not null); });
        }
    }

    /// <summary>像の平均 = 弾性散乱の波による分 (生の I(q = 0) を入射の重みの和で割った値) + 一様な寄与の平均。厚さの順が逆でも、重なっていても、0 でもよい。厚さ 0 では両方とも 0</summary>
    [NativeStemFact] public void Image_IsTheSumOfBothParts()
    {
        double[] t = [20, 5, 0, 20]; var r = Run(SrTiO3([0.62, 0.44, 0.73]), StemMethod.Conventional, t, [-30.0, 25], rawIq: true); var s = r.EdxSignals[0]; int q0 = Array.IndexOf(r.QIndices, (0, 0, 0));
        for (int i = 0; i < t.Length; i++) for (int d = 0; d < 2; d++)
            {
                double image = s.Image.Planes[i][d].Average(), uniform = s.DiffusePart.Planes[i][d].Average(), elastic = s.Iq[q0, i, d].Real / r.IncidentWeight;
                output.WriteLine($"{t[i]} nm: image {image:e6}, elastic {elastic:e6}, uniform {uniform:e6}"); Assert.Equal(elastic + uniform, image, 1e-12 * s.UniformRate * 20); Assert.True(t[i] == 0 ? Math.Abs(image) < 1e-12 * s.UniformRate : uniform > 0);
            }
        for (int d = 0; d < 2; d++) for (int p = 0; p < 36; p++) Assert.Equal(s.Image.Planes[0][d][p], s.Image.Planes[3][d][p], 1e-12 * s.UniformRate * 20);
    }

    /// <summary>熱振動があるとき、L(R, t) = ∫C dz を、検出器を全部の角度に広げた弾性の像 C(R, z) (別の経路の計算) の Gauss–Legendre の求積と比べる。どのチャネルでも (一様な寄与) / μ₀₀ は同じで、厚さとともに増える</summary>
    [NativeStemFact] public void UniformPart_IsTheIntegralOfTheLostElectrons_SharedMatrix() => UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod.Coset);
    [NativeStemFact] public void UniformPart_IsTheIntegralOfTheLostElectrons_PerDirection() => UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod.Conventional);
    private void UniformPart_IsTheIntegralOfTheLostElectrons(StemMethod method)
    {
        const double T = 15; double[] defocus = [-20.0, 10]; var rule = new MathNet.Numerics.Integration.GaussLegendreRule(0, T, 12); double[] z = [.. Enumerable.Range(0, 12).Select(rule.GetAbscissa)];
        var c = SrTiO3([0.62, 0.44, 0.73]); var r = Run(c, method, [T, T / 2, .. z], defocus, slice: 0.25);
        double worst = 0, spread = 0, size = 0;
        for (int d = 0; d < 2; d++) for (int p = 0; p < 36; p++)
            {
                double lost = Enumerable.Range(0, 12).Sum(i => rule.GetWeight(i) * (1 - r.ImageEla.Planes[i + 2][d][p])); double[] term = [.. r.EdxSignals.Select(s => s.DiffusePart.Planes[0][d][p] / s.UniformRate)];
                worst = Math.Max(worst, Math.Abs(term[0] - lost)); spread = Math.Max(spread, term.Max() - term.Min()); size = Math.Max(size, lost); Assert.True(r.EdxSignals[0].DiffusePart.Planes[1][d][p] < r.EdxSignals[0].DiffusePart.Planes[0][d][p]);
            }
        output.WriteLine($"{method}: t − L up to {size:f3} of {T} nm; largest difference from the integral of the elastic image {worst / T:e2} t; between the channels {spread / T:e1} t");
        Assert.True(size > 0.05 * T); Assert.True(worst < (method == StemMethod.Coset ? 1e-5 : 3e-3) * T, $"{worst / T:e2}"); Assert.True(spread < 1e-12 * T);
    }
}
