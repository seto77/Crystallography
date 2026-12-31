using Xunit;

namespace Crystallography.Tests;

/// <summary>261227Cl 新規: CIF の測定温度を Note に書く。格子の欄を使い、無ければ回折の欄。1 K を超えて違えば両方。数でないものは書かない</summary>
public class CifTemperatureNoteTests
{
    [Theory]
    [InlineData("100(2)", "100(2)", "Cell measured at 100(2) K.")]
    [InlineData("293", "293.15", "Cell measured at 293 K.")]
    [InlineData("100(2)", null, "Cell measured at 100(2) K.")]
    [InlineData("?", "'120.0(1)'", "Diffraction data measured at 120.0(1) K.")]
    [InlineData("293(2)", "100(2)", "Cell measured at 293(2) K.\r\nDiffraction data measured at 100(2) K.")]
    [InlineData("?", ".", null)]
    [InlineData("'room temperature'", "0", null)]
    [InlineData("-173", "'20 C'", null)]
    public void TheTemperatureIsWrittenInTheNote(string cell, string ambient, string expected)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 1'\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + $"_cell_measurement_temperature {cell}\n" + (ambient == null ? "" : $"_diffrn_ambient_temperature {ambient}\n") // 値の無いタグは CIF では許されないので、行ごと省く
            + "loop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nSi 0.1 0.2 0.3\n");
        Assert.Equal(expected ?? "", crystal.Note ?? "");
    }

    /// <summary>261231Cl 追加: 占有率が「不明」(?) の席は 1 として読み、そのことを Note に書く。「.」と省略は規約どおりの 1 なので書かない</summary>
    [Theory]
    [InlineData("?", "0.5", "ReciPro: the occupancy of 1 of the 2 atom sites is unknown ('?') in this CIF file; 1 was used.")]
    [InlineData("?", "?", "ReciPro: the occupancy of 2 of the 2 atom sites is unknown ('?') in this CIF file; 1 was used.")]
    [InlineData(".", "0.5", "")]
    public void AnUnknownOccupancyIsWrittenInTheNote(string first, string second, string expected)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 1'\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + "loop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n"
            + $"Si1 0.1 0.2 0.3 {first}\nSi2 0.6 0.7 0.8 {second}\n");
        Assert.Equal(expected, crystal.Note ?? "");
        Assert.Equal(1, crystal.Atoms[0].Occ);
    }

    /// <summary>261231Cl 追加: 結果に関わる注意は CifReadReport にも入る (画面のメッセージと AI の注記が使う)</summary>
    [Theory]
    [InlineData("P -1", "x,y,z\n-x,-y,-z", "Si1 0.1 0.2 0.3 0.5", false, 0, 0, false, 0, 0)] // 知らせることは無い
    [InlineData("P -1", "x,y,z", "Si1 0.1 0.2 0.3 0.5", false, 1, 2, false, 0, 0)]
    [InlineData("P -1", "x,y,z\n-x,-y,-z", "Si1 0.1 0.2 0.3 ?\nSi2 0.6 0.7 0.8 .", false, 0, 0, false, 1, 2)]
    [InlineData("P -1", "x,y,z\n-x,-y,-z", "Si1 0.1 0.2 0.3", false, 0, 0, true, 0, 0)] // 値の数が列の数と合わない
    [InlineData(null, null, "Si1 0.1 0.2 0.3 ?", true, 0, 0, false, 1, 1)]
    public void ProblemsThatAffectTheResultAreReported(string spaceGroup, string operations, string atoms, bool symmetryMissing, int found, int total, bool unreadable, int unknown, int sites)
    {
        var report = new CifReadReport();
        var crystal = ConvertCrystalData.ConvertFromCifText($"data_test\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 80\n_cell_angle_beta 85\n_cell_angle_gamma 95\n"
            + (spaceGroup == null ? "" : $"_symmetry_space_group_name_H-M '{spaceGroup}'\nloop_\n_symmetry_equiv_pos_as_xyz\n{operations}\n") + $"loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n{atoms}\n", report: report);
        Assert.NotNull(crystal);
        Assert.Equal((symmetryMissing, (found, total), unreadable, (unknown, sites)),
            (report.SymmetryMissing, report.PartlyConfirmedSymmetry, report.AtomTableUnreadable, report.UnknownOccupancy));
    }

    /// <summary>261231Cl 追加 (codex2): 項目名・loop_・data_ の大文字と小文字は区別しない。値 (ラベル・題名) の字は変えない</summary>
    [Fact]
    public void TagsAreReadInAnyCase()
    {
        const string cif = "data_Test\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 80\n_cell_angle_beta 85\n_cell_angle_gamma 95\n_journal_coden_ASTM ABCDEF\n_publ_section_title\n;\n_Not_A_Tag LOOP_\n;\n"
            + "_symmetry_space_group_name_H-M 'P -1'\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\n-x,-y,-z\n"
            + "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\nSiA Si 0.1 0.2 0.3 0.5 0.01\nOb O 0.4 0.5 0.6 ? 0.02\n"
            + "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_12\n_atom_site_aniso_U_13\n_atom_site_aniso_U_23\nSiA 0.011 0.012 0.013 0.001 0.002 0.003\n";
        static string[] Read(string text)
        {
            var report = new CifReadReport();
            var c = ConvertCrystalData.ConvertFromCifText(text, report: report)!.ToCrystal();
            return [c.Name, c.PublSectionTitle, c.Journal, $"{c.A} {c.B} {c.C} {c.Alpha} {c.Beta} {c.Gamma} {c.SymmetrySeriesNumber} {report.UnknownOccupancy} {report.PartlyConfirmedSymmetry}",
                .. c.Atoms.Select(a => $"{a.Label} {a.AtomicNumber} {a.X} {a.Y} {a.Z} {a.Occ} {a.Dsf.UseIso} {a.Dsf.Uiso} {a.Dsf.U11} {a.Dsf.U22} {a.Dsf.U33} {a.Dsf.U12} {a.Dsf.U23} {a.Dsf.U31}")];
        }
        var expected = Read(cif);
        Assert.Contains(" 0.5 False ", expected[4]); // 占有率 0.5、異方性
        Assert.Contains("(1, 2)", expected[3]);

        string Change(Func<string, string> f) => string.Join('\n', cif.Split('\n').Select(s => s.StartsWith("_Not") || !(s.StartsWith('_') || s.StartsWith("loop_") || s.StartsWith("data_")) ? s
            : s.StartsWith("data_") ? f("data_") + s[5..] : f(s.Split(' ')[0]) + s[s.Split(' ')[0].Length..]));
        Assert.Equal(expected, Read(Change(s => s.ToUpperInvariant())));
        Assert.Equal(expected, Read(Change(s => s.ToLowerInvariant())));
        Assert.Equal(expected, Read(cif.Replace("_atom_site_occupancy", "_atom_site_Occupancy").Replace("_atom_site_label", "_Atom_site_label")));
    }

    /// <summary>261231Cl 追加 (codex2): 元素を決められずに落とした席は、占有率が不明の席の数に入れない</summary>
    [Fact]
    public void SkippedSitesAreNotCountedAsUnknownOccupancy()
    {
        var report = new CifReadReport();
        var crystal = ConvertCrystalData.ConvertFromCifText("data_test\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 80\n_cell_angle_beta 85\n_cell_angle_gamma 95\n_symmetry_space_group_name_H-M 'P 1'\n"
            + "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nSi1 0.1 0.2 0.3 0.5\nQq1 0.4 0.5 0.6 ?\nSi2 0.6 0.7 0.8 ?\n", report: report);
        Assert.NotNull(crystal);
        Assert.Equal(["Qq1"], report.SkippedSites);
        Assert.Equal((1, 2), report.UnknownOccupancy);
    }
}
