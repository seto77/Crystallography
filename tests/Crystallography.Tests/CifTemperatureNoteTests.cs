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
}
