using System.ComponentModel;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規: STEM のデフォーカスの向き。レンズの位相 exp(−iπλ f k²) は、結晶の中の伝播 exp(−iπλ z k²) と同じ向きに効くので、不足焦点 f &lt; 0 のプローブは深さ z = −f で最も細くなる。
/// 厚さ 0 の像はレンズの位相を複素共役にしても変わらないので、厚さの中の深さで調べないと、符号の誤りは見えない</summary>
[Collection("Bethe global settings")]
public class StemDefocusDepthTests(ITestOutputHelper output)
{
    /// <summary>散乱がほとんど無い ZnS (占有率 0.01) では、プローブは真空と同じに進む。40–80 mrad の像の、厚さ z − 0.5 と z + 0.5 nm の差 = 深さ z の層の寄与。その像の (標準偏差 / 平均) が鋭さ。
    /// f = −10 nm では z = 10 nm の層が最も鋭く、前後 4 nm で同じだけぼける。f = +10 nm では結晶の中に絞り込みの位置が無い</summary>
    [NativeStemFact] public void SharedMatrix_UnderfocusIsInsideTheCrystal() => UnderfocusIsInsideTheCrystal(StemMethod.Coset);
    [NativeStemFact] public void PerDirection_UnderfocusIsInsideTheCrystal() => UnderfocusIsInsideTheCrystal(StemMethod.Conventional);
    private void UnderfocusIsInsideTheCrystal(StemMethod method)
    {
        const double a = 0.5409, conv = 0.0226; double[] depths = [1, 6, 10, 14], edges = [.. depths.SelectMany(z => new[] { z - 0.5, z + 0.5 })];
        var c = ConvertCrystalData.ConvertFromCifText("""
            data_ZnS
            _cell_length_a 5.409
            _cell_length_b 5.409
            _cell_length_c 5.409
            _cell_angle_alpha 90
            _cell_angle_beta 90
            _cell_angle_gamma 90
            _symmetry_space_group_name_H-M 'F -4 3 m'
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            _atom_site_occupancy
            _atom_site_B_iso_or_equiv
            Zn1 Zn 0 0 0 0.01 0.6
            S1 S 0.25 0.25 0.25 0.01 0.6

            """.Replace("            ", "")).ToCrystal();
        c.RotationMatrix = StemDirectionGridTests.ZoneRotation(c, 1, 1, 0);

        double[] Sharpness(double defocus)
        {
            var bethe = new BetheMethod(c); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
            var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
            try
            {
                bethe.RunSTEM(40, 200, 0, 0, 0.5, new System.Drawing.Size(16, 16), a / 16, 0, c.RotationMatrix, edges, [defocus], DynamicalRuns.Grid(26, Math.Sin(conv * 1.05)), conv, 0.04, 0.08, thread: 8, options: new() { StructureMatrix = true, Method = method, AngularStep = 0.0018 });
                Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
            }
            finally { SynchronizationContext.SetSynchronizationContext(context); }
            Assert.True(args.Error is null, args.Error?.ToString()); Assert.Equal(method, bethe.ResultStem.Method);
            var planes = bethe.ResultStem.ImageTDS.Planes;
            return [.. depths.Select((_, i) => { var d = planes[2 * i + 1][0].Zip(planes[2 * i][0], (x, y) => x - y).ToArray(); double m = d.Average(); return Math.Sqrt(d.Average(v => (v - m) * (v - m))) / m; })];
        }

        double[] under = Sharpness(-10), over = Sharpness(10);
        output.WriteLine($"{method}, depth {string.Join(", ", depths)} nm: underfocus 10 nm {string.Join(", ", under.Select(v => v.ToString("f3")))}; overfocus 10 nm {string.Join(", ", over.Select(v => v.ToString("f3")))}");
        Assert.True(under[2] > 1.15 * under[1] && under[2] > 1.15 * under[3] && under[2] > 3 * under[0], "the crossover is not at the depth of the underfocus");
        Assert.True(Math.Abs(under[1] / under[3] - 1) < 0.05, "the sharpness is not symmetric about the crossover");
        Assert.True(over.Max() < 0.3 * under[2], "an overfocused probe has a crossover inside the crystal");
    }
}
