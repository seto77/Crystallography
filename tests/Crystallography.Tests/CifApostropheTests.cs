using Xunit;

namespace Crystallography.Tests;

/// <summary>261226Cl 新規: ' の付いたラベル (C18'・H18'a) を、引用の始まりと取り違えないこと</summary>
public class CifApostropheTests
{
    [Fact]
    public void PrimesInAtomLabelsDoNotJoinColumns()
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 41'\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_calc_attached_atom\n_atom_site_calc_flag\nC18' 0.1 0.2 0.3 ? 'a b'\nH18'a 0.2 0.3 0.4 C18' 'c d'\n");
        Assert.Equal(["C18'", "H18'a"], crystal.Atoms.Select(a => a.Label));
    }
}
