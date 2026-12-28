using Xunit;

namespace Crystallography.Tests;

/// <summary>261228Cl 新規: CIF の種類の欄の Bk・Cf を、B・C と読まない。ラベルだけのときは、炭素の番号のことがあるので、前と同じ</summary>
public class CifHeavyElementTests
{
    [Theory]
    [InlineData("Cf1 Cf", 98)]
    [InlineData("Cf1 Cf3+", 98)]
    [InlineData("Bk1 Bk", 97)]
    [InlineData("Cm1 Cm", 96)]
    [InlineData("C1 C", 6)]
    [InlineData("B1 B", 5)]
    [InlineData("Cf1 C", 6)]
    [InlineData("Cf1 CF", 6)]
    public void TheElementIsReadFromTheTypeSymbol(string atom, int expected)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 1'\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + $"loop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n{atom} 0.1 0.2 0.3\n");
        Assert.Equal(expected, Assert.Single(crystal.Atoms).AtomicNumber);
        Assert.True(crystal.Density > 0);
        Assert.NotNull(crystal.GetPowderLines().D);
    }
}
