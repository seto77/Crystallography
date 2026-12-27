using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261227Cl 追加: CIF の値の囲み (; と ;、' '、" ")・注釈・値の無い欄の読み方 (ConvertCrystalData.JoinValues)</summary>
public class CifValueTests
{
    private const string Cell = "data_test\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n";
    private const string Group = "_symmetry_space_group_name_H-M 'P 41'\n";
    private const string Header = "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";
    private const string Atoms = Header + "C1 0.1 0.2 0.3\nO1 0.3 0.4 0.5\n";

    private static Crystal Read(string text)
    {
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(text);
        Assert.NotNull(crystal);
        return crystal;
    }

    private static void AssertStructure(Crystal crystal)
    {
        Assert.Equal((76, 0.5, 0.5, 0.7), (crystal.Symmetry.SpaceGroupNumber, crystal.A, crystal.B, crystal.C));
        Assert.Equal(["C1", "O1"], crystal.Atoms.Select(a => a.Label));
        Assert.Equal([0.1, 0.3], crystal.Atoms.Select(a => a.X));
    }

    /// <summary>複数行の値は ; のすぐ後ろから始まる (COD 9013510 は題名が空、9004317 は 1 行目が欠けていた)</summary>
    [Theory]
    [InlineData(";Lattice thermal expansion\n;", "Lattice thermal expansion")]
    [InlineData(";Effects of temperature\n on periclase\n;", "Effects of temperature  on periclase")]
    [InlineData(";\n Effects of temperature\n;", "Effects of temperature")]
    [InlineData(";\\\nEffects of temperature\n;", "Effects of temperature")]
    [InlineData(";\n#5 of a series\n;", "#5 of a series")]
    [InlineData(";\\\nbis(2-meth\\\nyl)silane\n;", "bis(2-methyl)silane")] // 行末の \ は、次の行へ空白なしで続く印 (COD 2008967)
    [InlineData(";Ethyl\n5-methyl-6-oxo-\\\n1-propyl\n;", "Ethyl 5-methyl-6-oxo-1-propyl")] // 1 行目が ;\ でなくても同じ (COD 2222553)
    public void TextStartsRightAfterTheSemicolon(string value, string expected)
    {
        var crystal = Read(Cell + Group + "_publ_section_title\n" + value + "\n" + Atoms);
        Assert.Equal(expected, crystal.PublSectionTitle.Trim());
        AssertStructure(crystal);
    }

    /// <summary>名前の欄の ? と . は名前ではない。値のある欄が無ければ化学式を名前にする (COD 7033278 など約 2 割)</summary>
    [Theory]
    [InlineData("_chemical_name_systematic\n;\n ?\n;\n", "C O2")]
    [InlineData("_chemical_name_systematic ?\n_chemical_name_common ?\n_chemical_name_mineral .\n", "C O2")]
    [InlineData("_chemical_name_systematic ?\n_chemical_name_mineral 'Quartz low'\n_chemical_name_common ?\n", "Quartz low")]
    public void QuestionMarksAreNotNames(string names, string expected)
        => Assert.Equal(expected, Read(Cell + Group + names + "_chemical_formula_sum 'C O2'\n" + Atoms).Name.Trim());

    /// <summary>語の頭の # から後ろは注釈。囲みの中と語の途中の # は値の一部</summary>
    [Fact]
    public void CommentsAfterValuesAreDropped()
    {
        var crystal = Read("# head\ndata_test\n_cell_length_a 5 # Angstrom\n_cell_length_b 5\t# 'b\n_cell_length_c 7\n  # indented\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
            + "_symmetry_space_group_name_H-M 'P 41' # No. 76\n_publ_section_title 'Phase #2 and # 3'\n_journal_name_full J#1\n"
            + "loop_ # atoms\n_atom_site_label # label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nC1 0.1 0.2 0.3 # 4a\n # between\nO1 0.3 0.4 0.5\n# end\n");
        AssertStructure(crystal);
        Assert.Equal("Phase #2 and # 3", crystal.PublSectionTitle.Trim()); Assert.StartsWith("J#1", crystal.Journal);
    }

    /// <summary>囲みの中の囲み。空間群・格子・操作は外側も内側も外す。CIF 2.0 の三重の引用符も同じ</summary>
    [Theory]
    [InlineData("'\"P 41\"'")]
    [InlineData("\"'P 41'\"")]
    [InlineData("''P 41''")]
    [InlineData("\"\"\"P 41\"\"\"")]
    [InlineData("\n;\n'P 41'\n;")]
    [InlineData("\n;P 41\n;")]
    public void QuotesInsideQuotes(string symbol)
    {
        AssertStructure(Read(Cell.Replace("_a 5", "_a '\"5\"'") + "_symmetry_space_group_name_H-M " + symbol + "\n" + Atoms));
        AssertStructure(Read(Cell + Group + "loop_\n_symmetry_equiv_pos_as_xyz\n'\"x, y, z\"'\n\"\"\"-x, -y, z+1/2\"\"\"\n'-y, x, z+1/4'\n'y, -x, z+3/4'\n" + Atoms));
    }

    /// <summary>末尾の " は Hall 記号の一部 (P 31 2")。二重に囲まれていても残す</summary>
    [Theory]
    [InlineData("'P 31 2\"'")]
    [InlineData("\"P 31 2\"\"")]
    [InlineData("'\"P 31 2\"\"'")]
    public void HallSymbolsKeepTheirQuote(string symbol)
        => Assert.Equal(152, Read(Cell.Replace("gamma 90", "gamma 120") + "_symmetry_space_group_name_Hall " + symbol + "\n" + Atoms).Symmetry.SpaceGroupNumber);

    /// <summary>引用が 2 つ並ぶ文は、囲まれた 1 つの値ではない</summary>
    [Fact]
    public void TwoQuotedWordsAreNotOneQuotedValue()
    {
        Assert.Equal("'A' and 'B'", Read(Cell + Group + "_publ_section_title\n;\n'A' and 'B'\n;\n" + Atoms).PublSectionTitle.Trim());
        Assert.Equal("\"A\", \"B\"", Read(Cell + Group + "_publ_section_title '\"A\", \"B\"'\n" + Atoms).PublSectionTitle.Trim());
        Assert.Equal("A and B", Read(Cell + Group + "_publ_section_title \"'A and B '\"\n" + Atoms).PublSectionTitle.Trim());
    }

    /// <summary>複数行の値や囲まれた値の中の、項目の形をした文字は、項目ではない (COD 7037876 は原子が全部、2022046 は格子が別の値になっていた)</summary>
    [Theory]
    [InlineData("_exptl_absorpt_special_details\n;\n SQUEEZE\nloop_\n_platon_squeeze_void_nr\n 1\n_platon_squeeze_details\n;\n")]
    [InlineData("_exptl_absorpt_special_details\n;\nloop_\n_refln_index_h\n_cell_length_a 9\n 1\n;\n")]
    [InlineData("_refine_special_details\n;\n text\n_cell_length_a 9\n_refln_index_h 1\n_symmetry_space_group_name_H-M 'P 1'\n;\n")]
    [InlineData("loop_\n_publ_manuscript_incl_extra_item\n_publ_manuscript_incl_extra_info\n'_geom_extra' 'loop_ a'\n'_atom_site_label' '#'\n")]
    [InlineData("_geom_special_details\n;\n_geom_bond text\n more\n;\n")]
    public void TagsInsideValuesAreText(string item)
    {
        AssertStructure(Read(item.Insert(0, "data_test\n") + Cell[10..] + Group + Atoms));
        AssertStructure(Read(Cell + item + Group + Atoms));
        AssertStructure(Read(Cell + Group + Atoms + item));
    }

    /// <summary>表の中の ; の値。中身が項目の形でも、後ろに表の値が続いても、値として読む</summary>
    [Theory]
    [InlineData("'a'\n;\n_cell_length_a was refined\n;\n'b'\n;\n_cell_length_b\n;\n")]
    [InlineData("'a'\n;\n text\n_cell_length_a 9\n;\n;\n;\n;\\\nloop_\n;\n")]
    [InlineData("'a'\n;\n text\n; # comment\n # comment\n'b'\n; \n _atom_site_label\nx\n;\n")]
    public void TextsInTables(string rows)
        => AssertStructure(Read(Cell + "loop_\n_publ_manuscript_incl_extra_item\n_publ_manuscript_incl_extra_info\n" + rows + Group + Atoms));

    /// <summary>; の書き損じ (余分な ;、閉じ忘れ、「;題名;」、途中で切れたファイル) があっても、格子や原子の表を文章に含めない</summary>
    [Fact]
    public void BrokenSemicolonsDoNotSwallowItems()
    {
        const string text = "_geom_special_details\n;\n All esds are estimated.\n;\n";
        AssertStructure(Read("data_test\n;\n" + Cell[10..] + Group + Atoms + "_refine_special_details\n;\n text\n;\n"));
        AssertStructure(Read(Cell + Group + Atoms + "_refine_special_details\n;\n"));
        AssertStructure(Read(Cell + Group + "_refine_special_details\n;\n text\n;\n;\n" + Atoms + text));
        AssertStructure(Read("data_test\n;\n" + Cell[10..] + Group + Atoms + ";\n"));
        foreach (var unclosed in new[] { "_refine_special_details\n;\n text\n", "_refine_special_details\n;\n text\n ;\n", "_refine_special_details\n;SADABS\n", "_refine_special_details\n;SADABS;\n", "_refine_special_details\n;\n" })
        {
            AssertStructure(Read(Cell + Group + unclosed + Atoms + text)); // 後ろの文の始まりの ; を、閉じの ; と取り違えない
            AssertStructure(Read(Cell + Group + unclosed + Atoms));
            AssertStructure(Read(Cell + Group + Atoms + unclosed));
        }
        Assert.Equal("Structure of quartz", Read(Cell + Group + "_publ_section_title\n;Structure of quartz\n" + Atoms + text).PublSectionTitle.Trim());
    }

    /// <summary>値の無い項目 (空欄・注釈だけ) は、次の項目や表を値にしない</summary>
    [Theory]
    [InlineData("_exptl_crystal_colour\n")]
    [InlineData("_exptl_crystal_colour # not recorded\n")]
    [InlineData("_chemical_name_common #12-B\n")]
    [InlineData("_symmetry_space_group_name_Hall ? \n_symmetry_cell_setting\n")]
    public void ItemsWithoutValueDoNotTakeTheNextLine(string item)
    {
        AssertStructure(Read("data_test\n" + item + Cell[10..] + Group + Atoms));
        AssertStructure(Read(Cell + Group + item + Atoms));
        Assert.Equal("Quartz", Read(Cell + Group + item + "_chemical_name_mineral Quartz\n" + Atoms).Name.Trim());
    }

    /// <summary>値の無い表 (後ろが注釈かファイルの終わり) と、中身が空の ; の値</summary>
    [Fact]
    public void EmptyTablesAndTexts()
    {
        AssertStructure(Read(Cell + Group + Atoms + "loop_\n_geom_bond_atom_site_label_1\n_geom_bond_distance\n#END\n"));
        AssertStructure(Read(Cell + Group + Atoms + "loop_\n_geom_bond_atom_site_label_1\n_geom_bond_distance"));
        AssertStructure(Read(Cell + "_shelx_hkl_file\n;\n;\n" + Group + Atoms + "_refine_special_details\n;\n text\n;\n"));
    }

    /// <summary>読めるものが無い文字列は null (例外にしない)</summary>
    [Theory]
    [InlineData("")]
    [InlineData("  \n \n")]
    [InlineData("# comment\n  # comment\n")]
    [InlineData(";\n")]
    public void NothingToRead(string text) => Assert.Null(ConvertCrystalData.ConvertFromCifText(text));

    /// <summary>&amp;quot; と &amp;#39; は、語に分けた後で戻す</summary>
    [Fact]
    public void HtmlQuotesDoNotEndTheValue()
    {
        var crystal = Read(Cell + Group + "_publ_section_title \"The &quot;A&quot; phase &amp; B\"\n_journal_name_full 'Author&#39;s &lt;J&gt;'\n" + Atoms);
        Assert.Equal("The \"A\" phase & B", crystal.PublSectionTitle.Trim()); Assert.StartsWith("Author's <J>", crystal.Journal);
        AssertStructure(crystal);
    }

    /// <summary>番号の文字参照 (COD の題名・著者の約 5 %)。0x80〜0x9F は Windows-1252 の字</summary>
    [Theory]
    [InlineData("Hydrides&#x2020; of Mg&#x2212;Cu", "Hydrides† of Mg−Cu")]
    [InlineData("&#x201C;A&#8221;&#x000D;", "“A”")]
    [InlineData("5&#x0092;-phenyl&#x00A0;(Rafa&#x142;)", "5’-phenyl (Rafał)")]
    [InlineData("R &amp D; A&B", "R &amp D; A&B")]
    public void NumericCharacterReferences(string title, string expected)
        => Assert.Equal(expected, Read(Cell + Group + "_publ_section_title '" + title + "'\n" + Atoms).PublSectionTitle.Trim());

    /// <summary>決まりに合わない書き方でも、題名は捨てない。空間群は、記号の字だけの語ならつなぐ</summary>
    [Fact]
    public void TitlesWithoutProperQuotesAreKept()
    {
        Assert.Equal("Crystal structure of quartz", Read(Cell + Group + "_publ_section_title Crystal structure of quartz\n" + Atoms).PublSectionTitle.Trim());
        Assert.EndsWith("phase of HgI2\"", Read(Cell + Group + "_publ_section_title \"The \"red\" phase of HgI2\"\n" + Atoms).PublSectionTitle.Trim());
        Assert.Equal(76, Read(Cell + "_symmetry_space_group_name_H-M P 41\nloop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n'-x, -y, z+1/2'\n'-y, x, z+1/4'\n'y, -x, z+3/4'\n" + Atoms).Symmetry.SpaceGroupNumber);
    }

    /// <summary>囲みの無い空間群の記号。以前は捨てて、番号の最初の設定 (P 21/n なら P 21/c) で黙って読んだ。注記つきのものは、従来どおり対称操作か番号で決める</summary>
    [Theory]
    [InlineData("_symmetry_space_group_name_H-M P 21/n\n_symmetry_Int_Tables_number 14\n", 82)] // P 1 21/n 1
    [InlineData("_symmetry_space_group_name_H-M P b n m\n_symmetry_Int_Tables_number 62\n", 294)]
    [InlineData("_symmetry_space_group_name_Hall -P 2yn\n_symmetry_Int_Tables_number 14\n", 82)] // P 1 21/n 1
    [InlineData("_symmetry_space_group_name_H-M P n m a (62)\n_symmetry_Int_Tables_number 62\n", 292)]
    public void UnquotedSpaceGroupSymbols(string group, int series)
        => Assert.Equal(series, Read(Cell + group + Atoms).SymmetrySeriesNumber);

    /// <summary>引用符が片方だけの記号 + 対称操作。語をつなぐと知らない記号になって読めなくなるので、捨てて対称操作で決める (P 21/n の操作)</summary>
    [Theory]
    [InlineData("'P 21/n\"")]
    [InlineData("'P 21/n")]
    [InlineData("P 21/n'")]
    [InlineData("\"P 21/n'")]
    public void HalfQuotedSpaceGroupSymbols(string symbol)
        => Assert.Equal(82, Read(Cell + "_symmetry_space_group_name_H-M " + symbol + "\nloop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n'-x, -y, -z'\n'-x+1/2, y+1/2, -z+1/2'\n'x+1/2, -y+1/2, z+1/2'\n" + Atoms).SymmetrySeriesNumber);

    /// <summary>書き出した CIF を読み直すと、# や _ で始まる名前、空白や引用符を含む名前の原子も戻る</summary>
    [Fact]
    public void LabelsSurviveARoundTrip()
    {
        var crystal = Read(Cell + Group + Atoms + "Si1 0.1 0.1 0.1\n");
        string[] labels = ["#1", "_x 1", "O1'"];
        for (int i = 0; i < 3; i++) crystal.Atoms[i].Label = labels[i];
        Assert.Equal(labels, Read(ConvertCrystalData.ConvertToCIF(crystal)).Atoms.Select(a => a.Label));
        crystal.Atoms[0].Label = "C1\""; crystal.Atoms[1].Label = "";
        Assert.Equal(3, Read(ConvertCrystalData.ConvertToCIF(crystal)).Atoms.Length);
    }

    /// <summary>原子の表が読めなかったら Note に書く (以前は、原子の無い結晶を黙って作った)。表が無いだけのとき、読めたときは書かない</summary>
    [Fact]
    public void UnreadAtomTableIsReported()
    {
        const string message = "no atoms were read";
        var crystal = Read(Cell + Group + Header + "C1 0.1 0.2 0.3 x\nO1 0.3 0.4 0.5\n");
        Assert.Empty(crystal.Atoms); Assert.Contains(message, crystal.Note);
        Assert.DoesNotContain(message, Read(Cell + Group).Note ?? ""); Assert.DoesNotContain(message, Read(Cell + Group + Atoms).Note ?? "");
    }

    /// <summary>最後の行が値の無い項目でも開ける</summary>
    [Fact]
    public void LastItemWithoutValue() => AssertStructure(Read(Cell + Group + Atoms + "_refine_special_details"));
}
