using System.Reflection;
using Xunit;
using static Crystallography.Tests.SymmetryReference;

namespace Crystallography.Tests;

/// <summary>261105Cl 新規: CIF 読み込みで空間群の設定を決める ConvertCrystalData.SearchSGseriesNumberForCIF (private) を、
/// 530 設定それぞれの「よくある CIF の書き方」で呼び、正しい設定 (対称操作が一致する通し番号) が返るかを確かめる。
/// 呼び出し時の引数 (セルの形の判定) は ConvertFromCIF と同じ規則で作る。</summary>
public class CifSpaceGroupSearchTests
{
    private static readonly MethodInfo Search = typeof(ConvertCrystalData).GetMethod("SearchSGseriesNumberForCIF", BindingFlags.NonPublic | BindingFlags.Static)
        ?? throw new MissingMethodException(nameof(ConvertCrystalData), "SearchSGseriesNumberForCIF");

    /// <summary>CIF の H-M 記号 (例 'P 1 21/n 1', 'F 41/d -3 2/m :2', 'R -3 2/m :H')。spglib の完全記号から '_' を除き、
    /// 原点選択 (1/2, 軸の取り方が違う '2ba-c' などを含む) と六方晶軸/菱面体軸の接尾辞を付ける。</summary>
    private static string CifHm(Group r)
        => r.HmFull.Replace("_", "") + r.Choice switch
        {
            "H" => " :H",
            "R" => " :R",
            var c when c.StartsWith('1') => " :1",
            var c when c.StartsWith('2') => " :2",
            _ => "",
        };

    /// <summary>同じ CIF H-M 記号になる設定 (自分を含む)。例: Cmme (abc) と Cmme (ba-c) は完全記号が同じで、H-M 記号だけでは区別できない</summary>
    private static int[] SameHmSettings(int series)
        => [.. Enumerable.Range(1, 530).Where(i => CifHm(Groups[i]) == CifHm(Groups[series]))];

    /// <summary>ConvertFromCIF が渡すセルの形の判定 (a=b=c かつ α=β=γ, α=90°, β=90°, γ=90°) を設定から作る</summary>
    private static (bool rho, bool a90, bool b90, bool g90) CellFlags(int series)
    {
        var sym = SymmetryStatic.Symmetries[series];
        var choice = Groups[series].Choice;
        return sym.CrystalSystemNumber switch
        {
            1 => (false, false, false, false),
            2 => (false, sym.MainAxis != "a", sym.MainAxis != "b", sym.MainAxis != "c"),
            5 or 6 when choice == "R" => (true, false, false, false),
            5 or 6 => (false, true, true, false),
            7 => (true, true, true, true),
            _ => (false, true, true, true),
        };
    }

    //private static int Invoke(string hm, string hall, int number, int series) // 261105Cl 変更前
    private static int Invoke(string hm, string hall, int number, int series, string[] ops = null) // 261105Cl ops (CIF の対称操作) を追加
    {
        var (rho, a90, b90, g90) = CellFlags(series);
        //return (int)Search.Invoke(null, [hm, hall, number, rho, a90, b90, g90]); // 261105Cl 変更前
        return (int)Search.Invoke(null, [hm, hall, number, rho, a90, b90, g90, ops]); // 261105Cl: 引数 operations (既定値 null) もリフレクションでは明示する
    }

    private static void AssertSameGroup(int expected, int got, string input)
    {
        Assert.True(got > 0, $"{input} → {got} (見つからない)");
        Assert.True(Groups[expected].OpKeys.SetEquals(GeneralPositionKeys(got)),
            $"{input} → {got} ({SymmetryStatic.Symmetries[got].SpaceGroupHMStr}), 正しくは {expected} ({SymmetryStatic.Symmetries[expected].SpaceGroupHMStr})");
    }

    /// <summary>標準の Hall 記号 (spglib / ITA の表記, 空白あり) と H-M 記号・番号を持つ CIF</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void StandardHallSymbol_IsAssignedToCorrectSetting(int series)
    {
        var r = Groups[series];
        AssertSameGroup(series, Invoke(CifHm(r), r.HallSymbol, r.Number, series), $"Hall '{r.HallSymbol}', H-M '{CifHm(r)}'");
    }

    /// <summary>旧版の ReciPro が書き出した CIF (Hall 記号が空白なしの従来表記 SpaceGroupHallStr) も正しい設定に戻る。
    /// 'P32' (P3_2 と P312) や 'P62' (P6_2 と P622) のように 1 つに決まらないものは H-M 記号で決まる。</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void LegacyReciProHallSymbol_IsAssignedToCorrectSetting(int series)
    {
        var r = Groups[series];
        var legacy = SymmetryStatic.Symmetries[series].SpaceGroupHallStr;
        AssertSameGroup(series, Invoke(CifHm(r), legacy, r.Number, series), $"旧 Hall '{legacy}', H-M '{CifHm(r)}'");
    }

    /// <summary>Hall 記号が無く、H-M 記号 (完全記号) と番号だけを持つ CIF。
    /// H-M 記号だけでは区別できない設定の組 (SameHmSettings が複数の群を含む) では、その組のどれかに割り当てられれば良しとする。</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void HermannMauguinOnly_IsAssignedToCorrectSetting(int series)
    {
        var r = Groups[series];
        var got = Invoke(CifHm(r), "", r.Number, series);
        var input = $"H-M '{CifHm(r)}', No. {r.Number}";
        var candidates = SameHmSettings(series);
        if (candidates.Select(i => string.Join("|", Groups[i].OpKeys.Order())).Distinct().Count() == 1)
            AssertSameGroup(series, got, input);
        else
            Assert.True(got > 0 && candidates.Any(i => Groups[i].OpKeys.SetEquals(GeneralPositionKeys(got))),
                $"{input} → {got}, 候補 {string.Join(",", candidates)} のどれでもない");
    }

    #region 261105Cl 追加: H-M 記号が無く、空白なしの Hall 記号が複数の設定に当たる CIF
    // 'P32' (P3_2 と P312)、'P62' (P6_2 と P622)、'C22-1bc' (Ccce(1) の abc と ba-c) など、標準表記・従来表記で計 10 通り。
    // 以前は H-M 記号の経路に空文字列のまま進み、SgNameHM[0] で IndexOutOfRangeException になって CIF が開けなかった。

    /// <summary>261105Cl 追加: 空白を除くと複数の設定に当たる Hall 記号と、その設定 (標準表記・従来表記の両方。'P32' と 'P62' は両方で同じ文字列なので 1 回だけ)。
    /// 8 通りの記号 × 2 設定 = 16 組</summary>
    public static IEnumerable<object[]> AmbiguousSpacelessHall()
        => (from standard in new[] { true, false }
            from g in Enumerable.Range(1, 530).GroupBy(i => (standard ? SymmetryStatic.Symmetries[i].SpaceGroupHallStandardStr : SymmetryStatic.Symmetries[i].SpaceGroupHallStr).Replace(" ", ""))
            where g.Count() > 1
            from series in g
            select (g.Key, series)).Distinct().Select(t => new object[] { t.Key, t.series });

    /// <summary>261105Cl 追加: 同じ空白なし Hall 記号になる設定がすべて同じ群か</summary>
    private static bool CandidatesAreSameGroup(string hall)
        => AmbiguousSpacelessHall().Where(o => (string)o[0] == hall).Select(o => string.Join("|", Groups[(int)o[1]].OpKeys.Order())).Distinct().Count() == 1;

    /// <summary>261105Cl 追加: 基準の対称操作 [r11..r33, t1..t3 (1/24 単位)] を CIF の書き方 ('-x+y, -x, z+2/3') にする</summary>
    private static string Xyz(int[] op)
    {
        static int gcd(int a, int b) => b == 0 ? a : gcd(b, a % b);
        string row(int k)
        {
            var s = "";
            for (int j = 0; j < 3; j++)
                if (op[3 * k + j] != 0)
                    s += (op[3 * k + j] switch { 1 => "+", -1 => "-", var c => c > 0 ? $"+{c}" : $"{c}" }) + "xyz"[j];
            var t = ((op[9 + k] % Den) + Den) % Den;
            if (t != 0)
                s += $"+{t / gcd(t, Den)}/{Den / gcd(t, Den)}";
            return s.TrimStart('+');
        }
        return $"{row(0)}, {row(1)}, {row(2)}";
    }

    private static string[] CifOps(int series) => [.. Groups[series].Ops.Select(Xyz)];

    /// <summary>261105Cl 追加: Hall 記号だけ (H-M 記号・番号・対称操作なし)。候補が同じ群なら採り、違う群なら決まらない (-1) と返す。例外にならない</summary>
    [Theory, MemberData(nameof(AmbiguousSpacelessHall))]
    public void AmbiguousSpacelessHallOnly_DoesNotThrow(string hall, int series)
    {
        var got = Invoke("", hall, -1, series);
        if (CandidatesAreSameGroup(hall))
            AssertSameGroup(series, got, $"Hall '{hall}' のみ");
        else
            Assert.Equal(-1, got);
    }

    /// <summary>261105Cl 追加: Hall 記号と CIF の対称操作だけ (H-M 記号・番号なし)。対称操作の一致する設定が選ばれる</summary>
    [Theory, MemberData(nameof(AmbiguousSpacelessHall))]
    public void AmbiguousSpacelessHall_WithOperations_IsAssignedToCorrectSetting(string hall, int series)
        => AssertSameGroup(series, Invoke("", hall, -1, series, CifOps(series)), $"Hall '{hall}' + 対称操作 ({Groups[series].HmShort})");

    /// <summary>261105Cl 追加: Hall 記号と番号だけ (H-M 記号・対称操作なし)。番号で決まる</summary>
    [Theory, MemberData(nameof(AmbiguousSpacelessHall))]
    public void AmbiguousSpacelessHall_WithNumber_IsAssignedToCorrectSetting(string hall, int series)
        => AssertSameGroup(series, Invoke("", hall, Groups[series].Number, series), $"Hall '{hall}' + No. {Groups[series].Number}");

    /// <summary>261105Cl 追加: 対称操作が読めない書き方 (小数) なら使わず、番号で決まる (読めない式で止まったり例外になったりしない)</summary>
    [Fact]
    public void AmbiguousSpacelessHall_UnreadableOperations_FallBackToNumber()
    {
        string[] ops = ["x,y,z", "-y,x-y,z+0.6666667", "-x+y,-x,z+0.3333333"];
        AssertSameGroup(432, Invoke("", "P32", 145, 432, ops), "Hall 'P32' + 小数の対称操作 + No. 145");
        Assert.Equal(-1, Invoke("", "P32", -1, 432, ops));
        Assert.Equal(-1, Invoke("", "P32", -1, 432, ["X,Y,Z", "foo", "x,y"]));
    }

    /// <summary>261105Cl 追加: CIF 全体 (ConvertFromCifText) を読む。以前は例外を内部で捕まえて null (開けない) になっていた</summary>
    [Theory]
    [InlineData("P32", 438, true, -1)]   // P312 の対称操作 → P312
    [InlineData("P32", 432, true, -1)]   // P3_2 の対称操作 → P3_2
    [InlineData("P32", 432, false, 145)] // 番号 145 → P3_2
    [InlineData("P62", 471, true, -1)]   // P622 の対称操作 → P622
    [InlineData("C22-1bc", 322, false, -1)] // Ccce(1): abc と ba-c は同じ群
    [InlineData("A22-1ac", 326, false, -1)]
    [InlineData("B22-1bc", 330, false, -1)]
    public void ConvertFromCifText_AmbiguousSpacelessHallWithoutHm_Opens(string hall, int series, bool withOps, int number)
    {
        var hex = SymmetryStatic.Symmetries[series].CrystalSystemNumber is 5 or 6;
        var cif = new System.Text.StringBuilder();
        cif.Append("data_test\n_chemical_name_common test\n");
        cif.Append($"_cell_length_a 5.0\n_cell_length_b {(hex ? "5.0" : "6.0")}\n_cell_length_c 7.0\n");
        cif.Append($"_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma {(hex ? "120" : "90")}\n");
        cif.Append($"_symmetry_space_group_name_Hall '{hall}'\n");
        if (number > 0)
            cif.Append($"_symmetry_Int_Tables_number {number}\n");
        if (withOps)
        {
            cif.Append("loop_\n_symmetry_equiv_pos_as_xyz\n");
            foreach (var op in CifOps(series))
                cif.Append($"'{op}'\n");
        }
        cif.Append("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nSi1 Si 0.1 0.2 0.3\n");

        var c2 = ConvertCrystalData.ConvertFromCifText(cif.ToString());
        Assert.NotNull(c2);
        AssertSameGroup(series, c2.sym, $"CIF (Hall '{hall}', 対称操作 {withOps}, No. {number})");
    }
    #endregion

    #region 261219Cl 追加: 空間群の名前が無い CIF (対称操作だけ) と、データブロックが複数の CIF

    /// <summary>格子・空間群の行 (そのまま入れる。空なら書かない)・対称操作・原子の表から CIF を作る</summary>
    private static string CifWith(string spaceGroupLines, IEnumerable<string> ops, bool hex = false, string data = "data_test")
    {
        var cif = new System.Text.StringBuilder();
        cif.Append($"{data}\n_chemical_name_common test\n");
        cif.Append($"_cell_length_a 5.0\n_cell_length_b {(hex ? "5.0" : "6.0")}\n_cell_length_c 7.0\n");
        cif.Append($"_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma {(hex ? "120" : "90")}\n");
        cif.Append(spaceGroupLines);
        if (ops != null)
        {
            cif.Append("loop_\n_symmetry_equiv_pos_as_xyz\n");
            foreach (var op in ops)
                cif.Append($"'{op}'\n");
        }
        cif.Append("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nFe1 Fe 0.1234 0.2345 0.3456\n");
        return cif.ToString();
    }

    /// <summary>空間群の名前 (H-M・Hall) も番号も無く、対称操作 (参照の表から作った完全な集合) だけの CIF が、530 の設定すべてで正しい設定になる。
    /// 以前は series 0 (Unknown、恒等操作だけ) のまま非対称単位の原子だけを置いていた</summary>
    [Theory, MemberData(nameof(ItaSeries), MemberType = typeof(SymmetryReference))]
    public void OperationsOnly_IsAssignedToCorrectSetting(int series)
    {
        var c2 = ConvertCrystalData.ConvertFromCifText(CifWith("", CifOps(series), SymmetryStatic.Symmetries[series].CrystalSystemNumber is 5 or 6));
        Assert.NotNull(c2);
        AssertSameGroup(series, c2.sym, $"対称操作だけ ({Groups[series].HmShort})");
    }

    /// <summary>名前が ? や . (SHELXL-97 などの書き方) でも対称操作で決まる。番号 (旧タグ・新タグ) があれば一致を確かめる。
    /// Fd-3m 原点 2 (526) は、以前は名前が ? だと開けず、番号があると番号の最初の設定 (原点 1、525) になっていた</summary>
    [Theory]
    [InlineData(526, "_symmetry_space_group_name_H-M ?\n")]
    [InlineData(526, "_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n")]
    [InlineData(526, "_symmetry_space_group_name_H-M .\n_space_group_IT_number 227\n")]
    [InlineData(525, "_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n")]
    [InlineData(81, "_symmetry_space_group_name_H-M ?\n_symmetry_space_group_name_Hall ?\n_symmetry_Int_Tables_number 14\n")]
    public void UnnamedSpaceGroup_WithOperations_IsAssignedToCorrectSetting(int series, string lines)
    {
        var report = new CifReadReport();
        var c2 = ConvertCrystalData.ConvertFromCifText(CifWith(lines, CifOps(series)), report: report);
        Assert.NotNull(c2);
        AssertSameGroup(series, c2.sym, $"名前なし + 対称操作 ({Groups[series].HmShort})");
        Assert.False(report.SpaceGroupNotFound);
        Assert.Equal(0, report.StructureBlocks); // データブロックが 1 つなら数えない
    }

    /// <summary>名前が ? で対称操作だけの Fd-3m 原点 2 は、名前のある CIF と同じ結晶 (一般位置の 1 席 → 192 原子) になる</summary>
    [Fact]
    public void UnnamedFd3mOrigin2_ExpandsLikeNamed()
    {
        var named = ConvertCrystalData.ConvertFromCifText(CifWith("_symmetry_space_group_name_H-M 'F d -3 m :2'\n", null)).ToCrystal();
        var unnamed = ConvertCrystalData.ConvertFromCifText(CifWith("_symmetry_space_group_name_H-M ?\n", CifOps(526))).ToCrystal();
        Assert.Equal(526, named.SymmetrySeriesNumber);
        Assert.Equal(named.SymmetrySeriesNumber, unnamed.SymmetrySeriesNumber);
        Assert.Equal(192, unnamed.Atoms.Sum(a => a.Atom.Length));
    }

    /// <summary>名前のタグが無く、手で書いた P-1 と P 1 21/c 1 の対称操作 (小数の併進を含む)。原子が展開される</summary>
    [Fact]
    public void NoNameTags_HandWrittenOperations()
    {
        var pm1 = ConvertCrystalData.ConvertFromCifText(CifWith("", ["x,y,z", "-x,-y,-z"])).ToCrystal();
        Assert.Equal(2, pm1.SymmetrySeriesNumber);
        Assert.Equal(2, pm1.Atoms.Sum(a => a.Atom.Length)); // 以前は Unknown のまま 1 原子

        var frac = ConvertCrystalData.ConvertFromCifText(CifWith("", ["x, y, z", "-x, y+1/2, -z+1/2", "-x, -y, -z", "x, -y+1/2, z+1/2"]));
        var dec = ConvertCrystalData.ConvertFromCifText(CifWith("", ["x,y,z", "-x,y+0.5,-z+0.5", "-x,-y,-z", "x,-y+.5,z+0.5"]));
        Assert.Equal("P 1 21/c 1", Groups[frac.sym].HmFull.Replace("_", ""));
        Assert.Equal(frac.sym, dec.sym);
    }

    /// <summary>対称操作で決められないときは読まない (誤った結晶を返さない): 番号と食い違う・同じ操作が重なる・群にならない並び・読めない操作</summary>
    [Theory]
    [InlineData("_symmetry_Int_Tables_number 14\n", "x,y,z|-x,-y,-z")]
    [InlineData("", "x,y,z|x,y,z|-x,-y,-z")]
    [InlineData("", "x,y,z|-x,y,-z|-x,-y,-z")]
    [InlineData("", "x,y,z|foo")]
    [InlineData("_symmetry_space_group_name_H-M ?\n", "x,y,z|-x+0.3,-y,-z")]
    public void UnnamedSpaceGroup_UnmatchedOperations_IsNotRead(string lines, string ops)
    {
        var report = new CifReadReport();
        Assert.Null(ConvertCrystalData.ConvertFromCifText(CifWith(lines, ops.Split('|')), report: report));
        Assert.True(report.SpaceGroupNotFound);
    }

    /// <summary>名前も対称操作も無く番号だけの CIF は従来どおり series 0 (Unknown)。MCP の import_input はこれを CIF_UNKNOWN_SPACE_GROUP として拒む</summary>
    [Fact]
    public void NumberOnly_StaysUnknown()
        => Assert.Equal(0, ConvertCrystalData.ConvertFromCifText(CifWith("_symmetry_Int_Tables_number 225\n", null)).sym);

    /// <summary>データブロックが複数 (論文の補足資料の温度の系列など): 最初の構造のブロックだけを読み、後ろのブロックの空間群・異方性の温度因子が混ざらない。
    /// 書誌だけのブロック (data_global) も読まない (codex2 a3 §2)。';' で囲まれた文字列の中の data_ はブロックの区切りにしない</summary>
    [Fact]
    public void MultipleDataBlocks_FirstStructureOnly()
    {
        var global = "data_global\n_journal_name_full 'Test Journal'\n_publ_section_title\n;\ndata_fake (inside a text field)\n;\nloop_\n_publ_author_name\n'Doe, J.'\n'Roe, R.'\n";
        var first = CifWith("_symmetry_space_group_name_H-M 'P -1'\n", null, data: "data_293K");
        var second = CifWith("_symmetry_space_group_name_H-M 'P 1'\n", null, data: "data_100K")
            + "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_12\n_atom_site_aniso_U_13\n_atom_site_aniso_U_23\nFe1 0.02 0.02 0.02 0 0 0\n";
        var report = new CifReadReport();
        var c2 = ConvertCrystalData.ConvertFromCifText(global + first + second, report: report);
        Assert.NotNull(c2);
        Assert.Equal(2, c2.sym);         // P -1 (後ろのブロックの P 1 ではない)
        Assert.Single(c2.atoms);
        Assert.True(c2.atoms[0].IsIso);  // 以前は後ろのブロックの U11 = 0.02 が同じラベルの Fe1 に入っていた
        Assert.Equal(2, report.StructureBlocks);
        Assert.Equal("293K", report.BlockName);
        // Assert.Contains("Test Journal", c2.jour); // 261219Cl 変更前 (2 行): 書誌だけのブロックを前に足していた
        // Assert.Contains("Doe", c2.auth);
        Assert.DoesNotContain("Doe", c2.auth ?? ""); // 261219Cl 変更: 別のブロックは書誌も読まない
    }

    /// <summary>全ての行の前後に空白がある CIF (SHELXL-97 の出力など) で、読み飛ばす _geom のループの後ろの異方性の温度因子まで読める。
    /// 以前は "loop_ " を loop_ の行と見分けられず、ラベルの無い loop_ が残って 0 で割り、ファイル全体が開けなかった</summary>
    [Fact]
    public void IndentedLines_WithGeomLoop_AreRead()
    {
        var text = CifWith("_symmetry_space_group_name_H-M 'P -1'\n", null)
            + "loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\nFe1 Fe1 2.5(1)\nFe1 Fe1 2.6(1)\n"
            + "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_12\n_atom_site_aniso_U_13\n_atom_site_aniso_U_23\nFe1 0.01 0.01 0.01 0 0 0\n";
        var indented = string.Join("\n", text.Split('\n').Select(l => $" {l} "));
        var c2 = ConvertCrystalData.ConvertFromCifText(indented);
        Assert.NotNull(c2);
        Assert.Equal(2, c2.sym);
        Assert.False(c2.atoms[0].IsIso);
    }

    // 以下 261219Cl 追加 (codex2 261219 a3 の査読で見つかった誤読の防ぎ)

    /// <summary>名前が ? で、対称操作の表 (番号と xyz の 2 列) を読めなかったときは、番号の最初の設定 (Fd-3m 原点 1) に救済しない。
    /// 以前は行末の注釈 1 つで表ごと捨て、227 の最初の設定 525 になった (一般位置の席は同じ数でも原点が違う)。
    /// 大文字のタグは読む (以前は読まずに同じく 525)。名前のタグが無いときも series 0 (非対称単位だけ) にしない</summary>
    [Theory]
    [InlineData("_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n", "_space_group_symop_operation_xyz", "", 526)]
    // [InlineData("_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n", "_space_group_symop_operation_xyz", " #end", -1)] // 261227Cl 変更前: 行末の注釈を読み飛ばすようになり、表を読めるようになった
    [InlineData("_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n", "_space_group_symop_operation_xyz", " #end", 526)]
    [InlineData("_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n", "_space_group_symop_operation_xyz", " x", -1)] // 261227Cl 追加: 値が余って表を読めない
    [InlineData("_symmetry_space_group_name_H-M ?\n_symmetry_Int_Tables_number 227\n", "_SPACE_GROUP_SYMOP_OPERATION_XYZ", "", 526)]
    // [InlineData("", "_space_group_symop_operation_xyz", " #end", -1)] // 261227Cl 変更前: 行末の注釈を読み飛ばすようになり、表を読めるようになった
    [InlineData("", "_space_group_symop_operation_xyz", " #end", 526)]
    [InlineData("", "_space_group_symop_operation_xyz", " x", -1)] // 261227Cl 追加: 値が余って表を読めない
    public void OperationTableNotRead_IsNotRescuedByNumber(string lines, string tag, string tail, int expected)
    {
        var ops = CifOps(526);
        var table = new System.Text.StringBuilder($"loop_\n_space_group_symop_id\n{tag}\n");
        for (int i = 0; i < ops.Length; i++)
            table.Append($"{i + 1} '{ops[i]}'{(i == ops.Length - 1 ? tail : "")}\n");
        var report = new CifReadReport();
        var c2 = ConvertCrystalData.ConvertFromCifText(CifWith(lines + table, null), report: report);
        if (expected < 0)
        {
            Assert.Null(c2);
            Assert.True(report.SpaceGroupNotFound);
        }
        else
        {
            Assert.NotNull(c2);
            AssertSameGroup(expected, c2.sym, $"操作の表 ({tag}{tail})");
        }
    }

    /// <summary>新旧の番号 (_symmetry_Int_Tables_number・_space_group_IT_number) が食い違えば読まない (以前は旧の番号だけを照合した)。
    /// 新の番号のタグが小文字でも照合する</summary>
    [Theory]
    [InlineData("_symmetry_Int_Tables_number 227\n_space_group_IT_number 225\n")]
    [InlineData("_space_group_it_number 225\n")]
    public void ConflictingNumbers_AreNotRead(string numberLines)
    {
        var report = new CifReadReport();
        Assert.Null(ConvertCrystalData.ConvertFromCifText(CifWith("_symmetry_space_group_name_H-M ?\n" + numberLines, CifOps(526)), report: report));
        Assert.True(report.SpaceGroupNotFound);
    }

    /// <summary>空の名前は書き方 ('' と "" と ' ' と ? と .) によらず「名前なし」として、対称操作で決まる (以前は "" だと値が消え、次の loop_ を名前として読んで開けなかった)</summary>
    [Theory]
    [InlineData("''")]
    [InlineData("\"\"")]
    [InlineData("' '")]
    [InlineData("?")]
    [InlineData(".")]
    public void EmptyName_IsUnnamed(string value)
    {
        var c2 = ConvertCrystalData.ConvertFromCifText(CifWith($"_symmetry_space_group_name_H-M {value}\n", ["x,y,z", "-x,-y,-z"]));
        Assert.NotNull(c2);
        Assert.Equal(2, c2.sym);
    }

    /// <summary>並進の誤差は ±1e-3 まで、0 と 1 の両側で同じに受け入れる (以前は -0.001 と 0.999 を拒んでいた)</summary>
    [Theory]
    [InlineData("-x+0.001,-y,-z")]
    [InlineData("-x-0.001,-y,-z")]
    [InlineData("-x+0.999,-y,-z")]
    [InlineData("-x+1.001,-y,-z")]
    public void TranslationTolerance_IsSymmetric(string inversion)
    {
        var c2 = ConvertCrystalData.ConvertFromCifText(CifWith("", ["x,y,z", inversion]));
        Assert.NotNull(c2);
        Assert.Equal(2, c2.sym);
    }

    /// <summary>データブロックが複数で、格子だけのブロックと原子だけのブロックしか無いときは、合わせて 1 つの結晶にしない</summary>
    [Fact]
    public void CellOnlyAndAtomsOnlyBlocks_AreNotCombined()
    {
        var text = "data_a\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n_symmetry_space_group_name_H-M 'P 1'\n"
            + "data_b\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nFe1 0.1 0.2 0.3\n";
        Assert.Null(ConvertCrystalData.ConvertFromCifText(text));
    }

    /// <summary>後ろの書誌だけのブロックの複数行の文字列の中に空間群のタグの文字があっても、選んだ構造の空間群は変わらない (以前は P -1 が P 1 になった)</summary>
    [Fact]
    public void MetadataBlockTextField_DoesNotChangeSpaceGroup()
    {
        var text = CifWith("_symmetry_space_group_name_H-M 'P -1'\n", null)
            + "data_notes\n_publ_section_title\n;\n_chemical_formula_sum Fe\n_symmetry_space_group_name_H-M 'P 1'\n;\n_journal_year 2010\n";
        var c2 = ConvertCrystalData.ConvertFromCifText(text);
        Assert.NotNull(c2);
        Assert.Equal(2, c2.sym);
        Assert.Equal(2, c2.ToCrystal().Atoms.Sum(a => a.Atom.Length));
    }
    #endregion
}
