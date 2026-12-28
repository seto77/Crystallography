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
    [InlineData("101325", "100000", "")] // 常圧を Pa で書いたものかもしれない (COD 4003861・1573899)
    [InlineData("1.00e5(5)", "101300", "")]
    [InlineData("'0.10 GPa'", "110000", "Cell measured at 0.1 GPa.\r\nDiffraction data measured at 0.11 GPa.")]
    [InlineData("0", "-5000000", "")]
    public void ThePressureIsWrittenInGPa(string cell, string ambient, string expected)
        => Assert.Equal(expected, Note($"_cell_measurement_pressure {cell}" + (ambient is null ? "" : $"\n_diffrn_ambient_pressure {ambient}")));

    /// <summary>元のブロック名に書いてある圧力と桁の違うものは、欄の間違い</summary>
    [Theory]
    [InlineData("1.18GPa", "11800000", "")] // 2021878
    [InlineData("14.4GPa", "14400", "")] // 1520201
    [InlineData("acpa_2.10GPa", "2100000", "Cell measured at 2.1 GPa.")]
    [InlineData("glu4_1.36_GPa", "1400000", "Cell measured at 1.4 GPa.")]
    [InlineData("CuI_11_125GPa", "1250000", "Cell measured at 1.25 GPa.")] // 小数点の無いものは、読み方が決まらないので比べない
    public void APressureThatDisagreesWithTheNameOfTheDataBlockIsLeftOut(string block, string cell, string expected)
        => Assert.Equal(expected, Note($"_cod_data_source_block {block}\n_cell_measurement_pressure {cell}"));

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
    [InlineData(@"_diffrn_radiation_type 'Cu K\a~1~~2~'", "1.5418", "Radiation: Cu Kα1,2, 1.5418 Å.")]
    [InlineData("_diffrn_radiation_type 'Cu K/a~1~'", "1.5406", "Radiation: Cu Kα1, 1.5406 Å.")]
    [InlineData(@"_diffrn_radiation_type 'CuK\a1 1.54056 CuK\a2 1.54439'", "1.54056", "Radiation: CuKα1 1.54056 CuKα2 1.54439, 1.54056 Å.")]
    [InlineData("_diffrn_radiation_type 4", "0.71073", "Radiation: 0.71073 Å.")]
    [InlineData("_diffrn_radiation_type Synchrotron", "0.6525(1)", "Radiation: synchrotron, 0.6525(1) Å.")]
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type Neutron", "1.594", "Radiation: neutron, 1.594 Å.")]
    [InlineData("_diffrn_radiation_probe neutron", "0.5-5.0", "Radiation: neutron.")]
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type 'constant wavelength'", "1.8", "Radiation: neutron (constant wavelength), 1.8 Å.")]
    [InlineData("_diffrn_radiation_probe x-ray\n_diffrn_radiation_type ?", "-1", "Radiation: X-ray.")]
    [InlineData(@"_diffrn_radiation_probe x-ray\n_diffrn_radiation_type 'Molybdenum K\a'", "0.71073", @"Radiation: Molybdenum Kα, 0.71073 Å.")]
    [InlineData("", "0.71073", "Radiation: 0.71073 Å.")]
    public void TheRadiationIsWritten(string items, string wavelength, string expected) => Assert.Equal(expected, Note($"{items.Replace(@"\n", "\n")}\n_diffrn_radiation_wavelength {wavelength}"));

    /// <summary>食い違うものは、線源も波長も書かない (codex2 の 27 回目。番号は COD の実例)</summary>
    [Theory]
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type MoK\\a", "0.71073")] // 4335680
    [InlineData("_diffrn_radiation_probe neutron\n_diffrn_radiation_type X-ray", "1.0408")] // 2310786
    [InlineData("_diffrn_radiation_probe x-ray\n_diffrn_radiation_type neutrons", "0.42")] // 4510053
    [InlineData("_diffrn_radiation_probe x-rays-and-neutrons\n_diffrn_radiation_type 'Mo K\\a'", "0.71073")] // 4088548
    [InlineData("_diffrn_radiation_probe neutron", "0.71073")]
    [InlineData("_diffrn_radiation_type MoK\\a", "1.54178")] // 1505399
    [InlineData("_diffrn_radiation_type CuK\\a", "0.71073")] // 1507745
    [InlineData("_diffrn_radiation_type Mo", "1.5418")]
    [InlineData("_diffrn_radiation_type 'Molybdenum K\\a'", "1.5418")]
    [InlineData("_diffrn_radiation_type 'X-ray Cu K\\a mean'", "0.7107")]
    [InlineData("_diffrn_radiation_type MoK\\a", "0.071073")] // 2000409
    [InlineData("_diffrn_radiation_type MoK\\a", "0.68890")] // 4001710
    [InlineData("_diffrn_radiation_type 'Electron 200kV'", "0.0197")] // 1517963
    [InlineData("_diffrn_radiation_type electron", "0.69910(10)")] // 2101053
    [InlineData("_diffrn_radiation_type 'Cu K/a~1~'", "1.5046")] // 7223912
    [InlineData("_diffrn_radiation_type '16,039 eV'", "0.75100")] // 4304338
    [InlineData("_diffrn_radiation_type 'MoK\\a (CCD), CuK\\a (Pbar)'", "0.71073")] // 2103255
    public void ARadiationThatContradictsItselfIsNotWritten(string items, string wavelength)
        => Assert.Equal("R = 0.03.", Note($"{items}\n_diffrn_radiation_wavelength {wavelength}\n_refine_ls_R_factor_gt 0.03"));

    /// <summary>食い違わないもの</summary>
    [Theory]
    [InlineData("Mo", "0.7107", "Radiation: Mo, 0.7107 Å.")]
    [InlineData("'Cu K\\a~1~'", "1.5406", "Radiation: Cu Kα1, 1.5406 Å.")]
    [InlineData("'Mo K\\a'", "0.71", "Radiation: Mo Kα, 0.71 Å.")]
    [InlineData("'W K\\a'", "0.2106", "Radiation: W Kα, 0.2106 Å.")]
    [InlineData("'electrons 200 keV'", "0.0251", "Radiation: electrons 200 keV, 0.0251 Å.")]
    [InlineData("'300 KeV electrons'", "0.01969", "Radiation: 300 KeV electrons, 0.01969 Å.")]
    [InlineData("'neutron, in Karlsruhe'", "1.5403", "Radiation: neutron, in Karlsruhe, 1.5403 Å.")]
    [InlineData("synchrotron", "0.71073", "Radiation: synchrotron, 0.71073 Å.")]
    public void ARadiationThatFitsItsWavelengthIsWritten(string type, string wavelength, string expected) => Assert.Equal(expected, Note($"_diffrn_radiation_type {type}\n_diffrn_radiation_wavelength {wavelength}"));

    /// <summary>粉末と単結晶の 2 つの測定を並べた CIF (COD 2001701) は、どちらの線源でこの構造を決めたかが分からない。離れた波長が並ぶときは、波長だけを書かない</summary>
    [Fact]
    public void SeveralMeasurementsAreNotMixed()
    {
        const string Loop = "loop_\n_diffrn_radiation_type\n_diffrn_radiation_wavelength\n";
        Assert.Equal("R = 0.0282.", Note(Loop + "'Cu K\\a radiation for powder diffraction' 1.54056\n'Mo K\\a radiation for single crystal' 0.71073\n_refine_ls_R_factor_obs 0.0282"));
        Assert.Equal("Radiation: Cu Kα, 1.54056 Å.", Note(Loop + "CuK\\a 1.54056\nCuK\\a 1.54439"));
        Assert.Equal("Radiation: Cu Kα1, 1.54056 Å.", Note(Loop + "CuK\\a~1~ 1.54056\nCuK\\a~2~ 1.54439")); // 粉末の CIF に多い書き方
        Assert.Equal("Radiation: Cu Kα, 1.541837 Å.", Note(Loop + "CuK\\a 1.541837\nCuK\\a1 1.540598\nCuK\\a2 1.544426"));
        Assert.Equal("Radiation: 1.5405 Å.", Note(Loop + "K\\a~1~ 1.5405\nK\\a~2~ 1.5443")); // 元素の無い Kα は、名前として採らない
        Assert.Equal("Radiation: 0.826486 Å.", Note(Loop + "K\\a~1~ 0.826486\nK\\a~2~ 0.826486")); // 4304889
        Assert.Equal("", Note(Loop + "K=071 1.540629\nK=072 1.544451")); // 2103337 (壊れた名前)
        Assert.Equal("Radiation: synchrotron.", Note(Loop + "synchrotron 0.95\nsynchrotron 1.2\n"));
    }

    /// <summary>理論計算の構造では、格子の欄に温度や圧力があっても、測定したとは書かない (COD 9002822)</summary>
    [Fact]
    public void ACalculatedStructureIsNotMeasured() => Assert.Equal("Theoretical structure (not measured).",
        Note("_cell_measurement_temperature 0\n_diffrn_ambient_temperature 293\n_diffrn_ambient_pressure 5.7e+06\n_cod_struct_determination_method theoretical"));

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
