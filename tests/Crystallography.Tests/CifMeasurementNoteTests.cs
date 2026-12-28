using Xunit;

namespace Crystallography.Tests;

/// <summary>261228Cl 新規: CIF の測定した圧力・線源と波長・理論計算・粉末・R 因子を Note に書く。読み方の分からない値は書かない</summary>
public class CifMeasurementNoteTests
{
    static string Note(string items) => ConvertCrystalData.ConvertToCrystalFromCifText("data_test\n_symmetry_space_group_name_H-M 'P 1'\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
        + items + "\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nSi 0.1 0.2 0.3\n").Note ?? "";

    /// <summary>欄の単位は kPa。0.01 GPa 以上だけを GPa で書く。1 % を超えて違えば両方</summary>
    [Theory]
    [InlineData("1160000", null, "Cell measured at 1.16 GPa.")]
    [InlineData("?", "2.6e+05(5)", "Diffraction data measured at 0.26 GPa.")]
    [InlineData("1.192e7(5)", "1.192e7(5)", "Cell measured at 11.92 GPa.")]
    [InlineData("1970000(30000)", "1980000", "Cell measured at 1.97 GPa.")]
    [InlineData("1970000", "3000000", "Cell measured at 1.97 GPa.\r\nDiffraction data measured at 3 GPa.")]
    [InlineData("101.325", "100", "")] // 常圧
    [InlineData("2.98125", ".", "")] // GPa のつもりで書いたもの。常圧の数 Pa かもしれないので、書かない
    [InlineData("'3.70(5) GPa'", "amb", "Cell measured at 3.7 GPa.")] // 単位まで書いたもの
    [InlineData("1.33(5)E6", "'1 330 000'", "Cell measured at 1.33 GPa.")]
    [InlineData("0.98GPa", "980000", "Cell measured at 0.98 GPa.")]
    [InlineData("'8.5 kbar'", "'1 Atm'", "")]
    [InlineData("4300000000", "", "")] // Pa で書いたもの
    [InlineData("0", "-5000000", "")]
    public void ThePressureIsWrittenInGPa(string cell, string ambient, string expected)
        => Assert.Equal(expected, Note($"_cell_measurement_pressure {cell}" + (ambient is null ? "" : $"\n_diffrn_ambient_pressure {ambient}")));

    [Theory]
    [InlineData(@"_diffrn_radiation_type MoK\a", "0.71073", "Radiation: Mo Kα, 0.71073 Å.")]
    [InlineData(@"_diffrn_radiation_type 'MO K\a'", "0.71073", "Radiation: Mo Kα, 0.71073 Å.")]
    [InlineData(@"_diffrn_radiation_type 'Cu K\a~1~'", "1.54056", "Radiation: Cu Kα1, 1.54056 Å.")]
    [InlineData("_diffrn_radiation_type MoKalpha", "?", "Radiation: Mo Kα.")]
    [InlineData(@"_diffrn_radiation_type Mo_K\a", "1.5GPa", "Radiation: Mo Kα.")]
    [InlineData(@"_diffrn_radiation_type MoK\=\a", "?", "Radiation: Mo Kα.")]
    [InlineData("_diffrn_radiation_type 'Cu K-alpha'", "?", "Radiation: Cu Kα.")]
    [InlineData(@"_diffrn_radiation_type 'Cu K\b'", "1.3922", "Radiation: Cu Kβ, 1.3922 Å.")]
    [InlineData(@"_diffrn_radiation_type 'Cu K\a~1,2~ radiation.'", "?", "Radiation: Cu Kα1,2 radiation.")]
    [InlineData("_diffrn_radiation_type Synchrotron", "0.6525(1)", "Radiation: synchrotron, 0.6525(1) Å.")]
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type Neutron", "1.594", "Radiation: neutron, 1.594 Å.")]
    [InlineData("_diffrn_radiation_probe neutron", "0.5-5.0", "Radiation: neutron.")]
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type 'constant wavelength'", "1.8", "Radiation: neutron (constant wavelength), 1.8 Å.")]
    [InlineData("_diffrn_radiation_probe x-ray\n_diffrn_radiation_type ?", "-1", "Radiation: X-ray.")]
    [InlineData(@"_diffrn_radiation_probe x-ray\n_diffrn_radiation_type 'Molybdenum K\a'", "0.71073", @"Radiation: Molybdenum Kα, 0.71073 Å.")]
    [InlineData("", "0.71073", "Radiation: 0.71073 Å.")]
    public void TheRadiationIsWritten(string items, string wavelength, string expected) => Assert.Equal(expected, Note($"{items.Replace(@"\n", "\n")}\n_diffrn_radiation_wavelength {wavelength}"));

    /// <summary>波長の表があるときは、初めのもの</summary>
    [Fact]
    public void TheFirstOfSeveralWavelengthsIsUsed()
        => Assert.Equal("Radiation: Cu Kα, 1.540598 Å.", Note("_diffrn_radiation_type CuK\\a\nloop_\n_diffrn_radiation_wavelength_id\n_diffrn_radiation_wavelength\n_diffrn_radiation_wavelength_wt\n1 1.540598 1.0\n2 1.544426 0.5"));

    [Theory]
    [InlineData("_refine_ls_R_factor_gt 0.0452\n_refine_ls_R_factor_all 0.061", "R = 0.0452.")]
    [InlineData("_refine_ls_R_factor_obs .039\n_refine_ls_R_factor_all 0.061", "R = 0.039.")]
    [InlineData("_refine_ls_R_factor_gt ?\n_refine_ls_R_factor_all 0.061", "R (all reflections) = 0.061.")]
    [InlineData("_refine_ls_R_factor_gt 6.44", "")] // % か別の量かが分からない
    [InlineData("_refine_ls_R_factor_gt 0.0000", "")]
    [InlineData("_refine_ls_R_factor_gt '0.048(>2.0sigma(I))'", "")]
    [InlineData("_pd_block_id a|b\n_pd_phase_name MgO\n_refine_ls_R_factor_gt 0.03", "R = 0.03.")] // 単結晶
    [InlineData("_pd_meas_2theta_range_min 5\n_pd_proc_ls_prof_wR_factor 0.0407\n_refine_ls_R_factor_gt 0.0210", "Powder diffraction. Rwp = 0.0407.")]
    [InlineData("_pd_proc_ls_prof_wR_factor 5.468", "Powder diffraction.")]
    [InlineData("_pd_meas_2theta_range_min ?\n_pd_calc_method .", "")]
    [InlineData("_cod_struct_determination_method theoretical\n_diffrn_radiation_type MoK\\a\n_refine_ls_R_factor_gt 0.03", "Theoretical structure (not measured).")]
    [InlineData("_cod_struct_determination_method 'powder diffraction'\n_refine_ls_R_factor_gt 0.03", "Powder diffraction.")]
    [InlineData("_cod_struct_determination_method 'single crystal'", "")]
    public void TheMethodAndTheRFactorAreWritten(string items, string expected) => Assert.Equal(expected, Note(items));

    /// <summary>ほかの注記との並び。温度・圧力は 1 行ずつ、線源などは最後の 1 行</summary>
    [Fact]
    public void TheLinesAreInOrder() => Assert.Equal("Cell measured at 293(2) K.\r\nCell measured at 0.75 GPa.\r\nPowder diffraction. Radiation: Cu Kα, 1.5406 Å. Rwp = 0.05.",
        Note("_pd_proc_ls_prof_wR_factor 0.05\n_diffrn_radiation_wavelength 1.5406\n_diffrn_radiation_type CuK\\a\n_cell_measurement_pressure 750000\n_cell_measurement_temperature 293(2)"));
}
