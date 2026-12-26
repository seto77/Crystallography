using System.Globalization;
using Xunit;
using static Crystallography.Tests.SymmetryReference;

namespace Crystallography.Tests;

/// <summary>261226Cl 新規: CIF の対称操作の列と、空間群の表の照合。原点がずれた CIF は同じ結晶として読み、表に無い操作がある CIF は読まない</summary>
public class CifOriginShiftTests
{
    private static readonly double[] General = [0.137, 0.271, 0.419];

    /// <summary>設定に合う格子 (Å、°)</summary>
    private static double[] Cell(int series)
    {
        var sym = SymmetryStatic.Symmetries[series];
        return sym.CrystalSystemNumber switch
        {
            1 => [5, 6, 7, 80, 95, 100],
            2 => sym.MainAxis switch { "a" => [5, 6, 7, 100, 90, 90], "b" => [5, 6, 7, 90, 100, 90], _ => [5, 6, 7, 90, 90, 100] },
            3 => [5, 6, 7, 90, 90, 90],
            4 => [5, 5, 7, 90, 90, 90],
            5 or 6 => Groups[series].Choice == "R" ? [5, 5, 5, 70, 70, 70] : [5, 5, 7, 90, 90, 120],
            _ => [5, 5, 5, 90, 90, 90],
        };
    }

    private static double[] Apply(double[] op, double[] x) => [.. Enumerable.Range(0, 3).Select(i => op[3 * i] * x[0] + op[3 * i + 1] * x[1] + op[3 * i + 2] * x[2] + op[9 + i])];

    private static (int, int, int) Place(double[] x) // 0.001 の升目。下の試験の座標は、升目の境から 0.0001 より離れている
    {
        static int Wrap(double v) => ((int)Math.Round(1000 * v) % 1000 + 1000) % 1000;
        return (Wrap(x[0]), Wrap(x[1]), Wrap(x[2]));
    }

    /// <summary>基準データの操作を、原点を s (1/24 単位) だけずらした座標系の式にする。並進は t + R s − s</summary>
    private static string[] Operations(Group group, int[] s) => [.. group.Ops.Select(o => string.Join(",", Enumerable.Range(0, 3).Select(i =>
        string.Concat(Enumerable.Range(0, 3).Select(j => o[3 * i + j] switch { 0 => "", 1 => "+" + "xyz"[j], _ => "-" + "xyz"[j] }))
        + $"+{((o[9 + i] + o[3 * i] * s[0] + o[3 * i + 1] * s[1] + o[3 * i + 2] * s[2] - s[i]) % Den + Den) % Den}/{Den}")))];

    private static string Cif(int series, IEnumerable<string> operations, double[][] sites)
    {
        var group = Groups[series];
        string Text(double v) => v.ToString("F10", CultureInfo.InvariantCulture);
        return $"data_test\n_symmetry_space_group_name_H-M '{group.HmFull.Replace("_", "")}'\n_symmetry_space_group_name_Hall '{group.HallSymbol}'\n_symmetry_Int_Tables_number {group.Number}\n"
            + string.Concat(new[] { "length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma" }.Zip(Cell(series), (name, v) => $"_cell_{name} {v}\n"))
            + "loop_\n_symmetry_equiv_pos_as_xyz\n" + string.Concat(operations.Select(o => $"'{o}'\n"))
            + "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
            + string.Concat(sites.Select((x, i) => $"{(i == 0 ? "O1 O" : "Si1 Si")} {Text(x[0])} {Text(x[1])} {Text(x[2])}\n"));
    }

    /// <summary>原点を s だけずらした CIF (座標は x − s) を読んだ結晶の等価位置が、並進を除いて元と同じ集まりになること</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void AShiftedOriginGivesTheSameStructure(int series)
    {
        var group = Groups[series];
        double[][] ops = [.. group.Ops.Select(o => o.Select((v, i) => i < 9 ? v : v / (double)Den).ToArray())];
        // 一般位置と、最も対称の高い席 (原子の数が合うかを見る)
        double[][] sites = [General, Apply(group.Wyckoff.MinBy(w => w.Multiplicity).Special, General)];
        int[][] shifts = SymmetryStatic.Symmetries[series].CrystalSystemNumber is 5 or 6 ? [[0, 0, 0], [0, 0, 8], [0, 0, -8], [-8, 8, 0], [0, 0, 6], [0, 0, 3]] : [[0, 0, 0], [3, 3, 3], [6, 0, 3], [-3, 6, 0]];
        foreach (var s in shifts)
        {
            var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cif(series, Operations(group, s), [.. sites.Select(x => x.Select((v, i) => v - s[i] / (double)Den).ToArray())]));
            var input = $"{series} ({group.HmFull} {group.Choice}), s = ({string.Join(", ", s)})/24";
            Assert.True(crystal is { Atoms.Length: 2 }, input);
            var expected = sites.Select(x => ops.Select(o => Apply(o, x)).DistinctBy(Place).ToArray()).ToArray();
            var read = crystal.Atoms.Select(a => a.Atom.Select(p => new[] { p.X, p.Y, p.Z }).ToArray()).ToArray();
            Assert.True(expected.Zip(read).All(e => e.First.Length == e.Second.Length), $"{input}: 等価位置の数 {string.Join(", ", read.Select(r => r.Length))}、正しくは {string.Join(", ", expected.Select(r => r.Length))}");
            var places = expected.Select(e => e.Select(Place).ToHashSet()).ToArray();
            Assert.True(expected[0].Any(e =>
            {
                double[] d = [.. Enumerable.Range(0, 3).Select(i => e[i] - read[0][0][i])];
                return places.Zip(read).All(p => p.Second.All(x => p.First.Contains(Place([x[0] + d[0], x[1] + d[1], x[2] + d[2]]))));
            }), $"{input}: 並進では重ならない");
        }
    }

    /// <summary>表に無い操作が 1 つでもあれば読まない。列が足りないときは、読んで Note に書く。列が二重でも、後ろに別の表や別の結晶の操作があっても、並進が小数 3 桁でも、普通に読む</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void AListThatContradictsTheGroupIsNotRead(int series)
    {
        var ops = Operations(Groups[series], [0, 0, 0]);
        Crystal Read(IEnumerable<string> list, string after = "") => ConvertCrystalData.ConvertToCrystalFromCifText(Cif(series, list, [General]) + after);

        Assert.Null(Read([.. ops, "x+1/5,y,z"]));
        Assert.Null(Read([.. ops[..^1], "x+1/5,y,z"])); // 数は合っている
        Assert.Null(Read([.. ops[..^1], "2*x,y,z", "x+1/5,y,z"])); // 読めない操作があっても、読めた操作は確かめる
        foreach (var crystal in new[] { Read([.. ops, .. ops]), Read(ops, "_exptl_crystal_density_diffrn 2.6\ndata_other\nloop_\n_symmetry_equiv_pos_as_xyz\n'x+1/5,y,z'\n") })
            Assert.Equal((ops.Length, ""), (crystal.Atoms[0].Atom.Length, crystal.Note ?? ""));
        // 261226Cl 追加: 先の表に値が無く、別の名前の表にある。別の名前の表が続き、そちらにだけ誤りがある (COD 2010088)。並進を小数 3 桁に丸めた・切り捨てた (R 格子では 3 成分ともずれる)
        string[] Decimals(Func<double, double> round) => [.. ops.Select(o => System.Text.RegularExpressions.Regex.Replace(o, @"(\d+)/24", m => round(int.Parse(m.Groups[1].Value) / 24.0).ToString("F3", CultureInfo.InvariantCulture)))];
        foreach (var crystal in new[] { Read(["?"], "loop_\n_space_group_symop_operation_xyz\n" + string.Join("\n", ops) + "\n"), Read(ops, "loop_\n_space_group_symop_operation_xyz\nx,y,z\nx+1/5,y,z\n"), Read(Decimals(v => Math.Round(v, 3))), Read(Decimals(v => Math.Floor(v * 1000) / 1000)) })
            Assert.Equal((ops.Length, ""), (crystal?.Atoms[0].Atom.Length ?? -1, crystal?.Note ?? ""));
        if (ops.Length > 1)
            foreach (var list in new[] { ops[..^1], [.. ops[..^1], "2*x,y,z"], [] }) // 1 つ足りない、1 つ読めない、列が無い
                Assert.Equal((ops.Length, true), (Read(list) is { } c ? c.Atoms[0].Atom.Length : -1, Read(list)?.Note?.Contains("symmetry operations") == true));
    }

    /// <summary>実物の例: 原点が c 軸の方向に 1/3 ずれた P 3_2 2 1 (COD 9005017 石英、9006404 ベルリナイト)。以前は石英の Si が 3 個でなく 6 個になった。
    /// 特殊位置の 0.33333・0.83333 は、ずらした後も特殊位置のまま。1/3 を 0.333 と書いた操作も合う。桁の少ない座標 (4 行目) も、1/3 をずらすときに丸めない</summary>
    [Theory]
    [InlineData("x,y,z y,x,2/3-z -y,x-y,2/3+z -x,-x+y,1/3-z -x+y,-x,1/3+z x-y,-y,-z", "Si 0.46970 0.00000 0.00000\nO 0.41330 0.26720 0.11880", new[] { 3, 6 })]
    [InlineData("x,y,z y,x,.667-z -y,x-y,.667+z -x,-x+y,.333-z -x+y,-x,.333+z x-y,-y,-z", "Si 0.46970 0.00000 0.00000\nO 0.41330 0.26720 0.11880", new[] { 3, 6 })]
    [InlineData("x,y,z y,x,1/3-z -y,x-y,2/3+z -x,-x+y,-z -x+y,-x,1/3+z x-y,-y,2/3-z", "Al 0.46646 0.00000 0.33333\nP 0.46690 0.00000 0.83333\nO1 0.41637 0.29187 0.26921\nO2 0.41549 0.25741 0.78285", new[] { 3, 3, 6, 6 })]
    [InlineData("x,y,z y,x,2/3-z -y,x-y,2/3+z -x,-x+y,1/3-z -x+y,-x,1/3+z x-y,-y,-z", "Si 0.47 0 0\nO 0.41 0.27 0.12", new[] { 3, 6 })]
    public void QuartzAndBerliniteOfCodKeepTheirNumberOfAtoms(string operations, string sites, int[] numbers)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 32 2 1'\n_cell_length_a 4.9137\n_cell_length_b 4.9137\n_cell_length_c 5.4047\n"
            + "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\nloop_\n_space_group_symop_operation_xyz\n" + operations.Replace(' ', '\n')
            + "\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n" + sites + "\n");
        Assert.Equal(numbers, crystal.Atoms.Select(a => a.Atom.Length));
        var z = sites.Split('\n').Select(s => double.Parse(s.Split(' ')[3], CultureInfo.InvariantCulture)).ToArray();
        for (int i = 1; i < z.Length; i++) // 席の間の z の差は、CIF のまま
            Assert.Equal(0, Math.IEEERemainder(crystal.Atoms[i].Atom[0].Z - crystal.Atoms[0].Atom[0].Z - (z[i] - z[0]), 1), 1e-5);
        Assert.True(string.IsNullOrEmpty(crystal.Note));
    }
}
