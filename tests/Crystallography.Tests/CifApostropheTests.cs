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
    private const string Cell = "data_test\n_symmetry_space_group_name_H-M 'P 41'\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n";
    private const string Atoms = "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nC1 0.1 0.2 0.3\n";

    /// <summary>261227Cl 追加: " の付いたラベル (C1") も引用ではない。1 行に 2 つあっても列をまとめない (COD 2005522 は原子の表が全部捨てられた)</summary>
    [Fact]
    public void DoublePrimesInAtomLabelsDoNotJoinColumns()
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cell + "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_calc_attached_atom\n_atom_site_calc_flag\n"
            + "C1\" 0.1 0.2 0.3 ? \"a b\"\nH1\" 0.2 0.3 0.4 C1\" c\nH1' 0.3 0.4 0.5 C1' c\n");
        Assert.Equal(["C1\"", "H1\"", "H1'"], crystal.Atoms.Select(a => a.Label));
    }

    /// <summary>261227Cl 追加: 引用は、後ろに空白か行末が来る記号で終わる (COD 1100134・1502257 の著者)</summary>
    [Fact]
    public void AuthorsWithAccentsStayInOnePiece()
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cell + "loop_\n_publ_author_name\n'V\\'azquez-L\\'opez, Ezequiel M.'\n'Dom\\'inguez, Ignacio Peri\\~n\\'an'\n\"O'Keeffe, M.\"\n'Kociok-K\\\"ohn, Gabriele'\n" + Atoms);
        Assert.Equal(["V\\'azquez-L\\'opez Ezequiel M", "Dom\\'inguez Ignacio Peri\\~n\\'an", "O'Keeffe M", "Kociok-K\\\"ohn Gabriele"], crystal.PublAuthorName.Split(',').Select(s => s.Trim()));
    }

    /// <summary>261227Cl 追加: 複数行の値の中の ' と " は、そのまま残る。末尾に余分な ' を付けない (COD 1501902・2005522)</summary>
    [Theory]
    [InlineData(";\n5,5'-Dioctyl-[3,3']bi[thieno] 4',6'-tetraone\n;", "5,5'-Dioctyl-[3,3']bi[thieno] 4',6'-tetraone")]
    [InlineData(";\n 11,12,4''-Tri-O-methyl\n \"A\" and 2' ring\n;", "11,12,4''-Tri-O-methyl")]
    [InlineData(";\n'Quoted title'\n;", "Quoted title")]
    [InlineData("'N,N'-dioxide of A'", "N,N'-dioxide of A")]
    [InlineData("\"d'un oxyde\"", "d'un oxyde")]
    public void PrimesInTextStay(string value, string expected)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cell + "_publ_section_title\n" + value + "\n_chemical_formula_sum 'C'\n" + Atoms);
        Assert.StartsWith(expected, crystal.PublSectionTitle.Trim()); if (!value.Contains("11,12")) Assert.Equal(expected, crystal.PublSectionTitle.Trim());
        else Assert.EndsWith("\"A\" and 2' ring", crystal.PublSectionTitle.Trim());
        Assert.Single(crystal.Atoms);
    }

    /// <summary>261227Cl 追加: 空の値 ('' と "") は、次の行を値にしない</summary>
    [Theory]
    [InlineData("''")]
    [InlineData("\"\"")]
    [InlineData(";\n;")]
    public void EmptyValuesKeepTheirPlace(string value)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cell + "_publ_section_title " + (value[0] == ';' ? "\n" : "") + value + "\n_chemical_name_mineral Quartz\n" + Atoms);
        Assert.Equal("", crystal.PublSectionTitle.Trim()); Assert.Contains("Quartz", crystal.Name); Assert.Single(crystal.Atoms);
    }
}
