// 261218Cl 移動: ReciPro/Calculations/CrystalSearch.cs から、検索の条件と判定 (元素の集合・格子定数・d 値・晶系) を核へ。本文は不変 (public にし、null 許容の注釈を付けた)。基の判定は CrystalGroupSearch.cs
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Crystallography;

/// <summary>261217Cl 追加: 結晶の検索の条件と判定 (元素の集合・格子定数・d 値・晶系)。ReciPro の MCP の道具 search_crystals とマクロが使う。
/// 元素の集合は原子番号のビット (1〜118) の UInt128。基 (CO₃ など) の幾何の判定は <see cref="CrystalGroupSearch"/></summary>
public static class CrystalSearch
{
    #region 元素の集合
    public static UInt128 Bit(int z) => z is >= 1 and <= 127 ? UInt128.One << z : UInt128.Zero;

    /// <summary>元素記号 (大文字小文字を問わない。D は H) → 原子番号 (1〜103。核の表の範囲)。知らない記号は 0</summary>
    // public static int ElementNumber(string symbol) // 261218Cl 変更前
    public static int ElementNumber(string? symbol) // 261218Cl 変更 (codex2 a4 §1.2): null を受ける (中身はもともと null を扱っていた)
    {
        var s = symbol?.Trim() ?? "";
        if (s.Equals("D", StringComparison.OrdinalIgnoreCase)) return 1;
        return s.Length is >= 1 and <= 3 ? AtomStatic.AtomicNumber(s, caseSensitive: false) : 0;
    }

    static readonly Regex rxFormulaToken = new(@"([A-Z][a-z]?)(\d*\.?\d*)", RegexOptions.Compiled);
    static readonly Regex rxFormulaSuffix = new(@"\*[\d/.]+$", RegexOptions.Compiled);

    /// <summary>化学式 ("Ca Mg C2 O6"、"Mg7.2 Fe0.8 Si4 O16") の元素の集合。係数 0 の元素 ("Si0") は含めない。末尾の "*9/3" (AMCSD の一部の記録) は無視する。
    /// 化学式として読めないか、知らない元素記号があれば null (空集合とは区別する)</summary>
    // public static UInt128? FormulaElements(string formula) // 261218Cl 変更前
    public static UInt128? FormulaElements(string? formula) // 261218Cl 変更 (codex2 a4 §1.2): null を受ける (Crystal2.formula は string?)
    {
        if (string.IsNullOrWhiteSpace(formula)) return null;
        var s = rxFormulaSuffix.Replace(formula.Normalize(NormalizationForm.FormKC).Replace(" ", ""), "");
        var m = rxFormulaToken.Matches(s);
        if (m.Count == 0 || m.Sum(x => x.Length) != s.Length) return null;
        var set = UInt128.Zero;
        foreach (Match x in m)
        {
            var n = 1.0;
            if (x.Groups[2].Value.Length > 0 && !double.TryParse(x.Groups[2].Value, NumberStyles.Float, CultureInfo.InvariantCulture, out n)) return null;
            var z = ElementNumber(x.Groups[1].Value);
            if (z == 0) return null;
            if (n > 0) set |= Bit(z);
        }
        return set;
    }

    /// <summary>原子の一覧の元素の集合 (AtomNo 255 = D は H)</summary>
    public static UInt128 AtomElements(Crystal2 c)
    {
        var set = UInt128.Zero;
        foreach (var a in c.atoms ?? [])
            set |= Bit(a.AtomNo == 255 ? 1 : a.AtomNo);
        return set;
    }
    #endregion

    #region 格子定数と d 値 (261217Cl 追加)
    /// <summary>格子定数の条件。null の項目は問わない。長さ Å・角度 度・体積 Å³。LengthTolerance は比 (0.01 = 1 %、体積はその 3 倍の比)、AngleTolerance は度。
    /// AnyOrder = true なら、軸の順 (a・b・c とその対角) の入れ替えと、軸の向きの反転も許す (同じ格子の別の設定)。
    /// 261218Cl 変更 (codex2 の指摘): 軸を 1 本反転すると、その軸を挟む 2 つの角が一緒に 180° − θ になる。許す補角の組は「なし・(β,γ)・(α,γ)・(α,β)」の 4 通りだけ
    /// (以前は 3 つの角それぞれに独立に補角を許していて、体積の違う別の格子 (例: α だけ補角) も当てていた)</summary>
    public sealed record CellQuery(double? A, double? B, double? C, double? Alpha, double? Beta, double? Gamma, double? Volume,
        double LengthTolerance, double AngleTolerance, bool AnyOrder);

    /// <summary>格子の体積 (Å³)</summary>
    public static double Volume((double A, double B, double C, double Alpha, double Beta, double Gamma) c)
    {
        double ca = Math.Cos(c.Alpha * Math.PI / 180), cb = Math.Cos(c.Beta * Math.PI / 180), cg = Math.Cos(c.Gamma * Math.PI / 180);
        return c.A * c.B * c.C * Math.Sqrt(Math.Max(0, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg));
    }

    static readonly int[][] AxisOrders = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];

    /// <summary>261218Cl 追加: 軸の反転で補角になる角 (α・β・γ の順)。反転なし、a・b・c のどれか 1 本 (2 本・3 本の反転はこのどれかと同じ)</summary>
    static readonly bool[][] AngleFlips = [[false, false, false], [false, true, true], [true, false, true], [true, true, false]];

    /// <summary>登録の格子定数 cell (Å・度) が条件 q に合うか (境界は相対 1e-9 の余裕で含む)</summary>
    public static bool CellMatches(CellQuery q, (double A, double B, double C, double Alpha, double Beta, double Gamma) cell)
    {
        if (q.Volume is { } v && Math.Abs(Volume(cell) - v) > (3 * q.LengthTolerance + 1e-9) * v) return false;
        double[] l = [cell.A, cell.B, cell.C], g = [cell.Alpha, cell.Beta, cell.Gamma];
        double?[] ql = [q.A, q.B, q.C], qg = [q.Alpha, q.Beta, q.Gamma];
        // foreach (var o in q.AnyOrder ? AxisOrders : AxisOrders[..1]) // 261218Cl 変更前 (角ごとに独立に補角を許していた)
        // {
        //     var ok = true;
        //     for (int i = 0; i < 3 && ok; i++)
        //     {
        //         if (ql[i] is { } x && Math.Abs(l[o[i]] - x) > (q.LengthTolerance + 1e-9) * x) ok = false;
        //         if (qg[i] is { } y && Math.Abs(g[o[i]] - y) > q.AngleTolerance + 1e-9 && !(q.AnyOrder && Math.Abs(180 - g[o[i]] - y) <= q.AngleTolerance + 1e-9)) ok = false;
        //     }
        //     if (ok) return true;
        // }
        // return false;
        // 261218Cl 変更: 軸の並べ替え (6 通り) と、許される補角の組 (4 通り) の組み合わせ。並べ替えた後の角 i は、元の軸 o[i] に向かい合う角
        foreach (var o in q.AnyOrder ? AxisOrders : AxisOrders[..1])
            foreach (var f in q.AnyOrder ? AngleFlips : AngleFlips[..1])
            {
                var ok = true;
                for (int i = 0; i < 3 && ok; i++)
                {
                    if (ql[i] is { } x && Math.Abs(l[o[i]] - x) > (q.LengthTolerance + 1e-9) * x) ok = false;
                    if (qg[i] is { } y && Math.Abs((f[i] ? 180 - g[o[i]] : g[o[i]]) - y) > q.AngleTolerance + 1e-9) ok = false;
                }
                if (ok) return true;
            }
        return false;
    }

    /// <summary>各 d (Å) に、相対 tolerance 以内の線 (Å) があるか。すべてにあれば、各 d に最も近い線と、相対のずれの絶対値の平均を返す。1 つでも無ければ null。
    /// 261218Cl 追記: query は 1 つ以上の正の有限の値 (そうでなければ ArgumentException)。lines が null か空なら null</summary>
    // public static (double[] Lines, double MeanDeviation)? MatchLines(double[] query, IReadOnlyList<double> lines, double tolerance) // 261218Cl 変更前
    public static (double[] Lines, double MeanDeviation)? MatchLines(double[] query, IReadOnlyList<double>? lines, double tolerance) // 261218Cl 変更: lines の null を注釈に
    {
        // 261218Cl 追加 (codex2 a4 §1.3): 核の公開の関数として入口を検査する (空の query は平均が NaN の「一致」になっていた。MCP の側では前から拒んでいる)
        if (query is not { Length: > 0 } || query.Any(d => !(d > 0) || !double.IsFinite(d)))
            throw new ArgumentException("The d-spacings must be one or more positive finite numbers.", nameof(query));
        if (lines == null || lines.Count == 0) return null;
        var best = new double[query.Length];
        var sum = 0.0;
        for (int i = 0; i < query.Length; i++)
        {
            double d = query[i], dev = double.PositiveInfinity;
            foreach (var x in lines)
                if (Math.Abs(x - d) / d is var r && r < dev) { dev = r; best[i] = x; }
            if (dev > tolerance + 1e-9) return null;
            sum += dev;
        }
        return (best, sum / query.Length);
    }
    #endregion

    /// <summary>空間群の番号から晶系 (英語の小文字)</summary>
    public static string CrystalSystem(int spaceGroup) => spaceGroup switch
    {
        <= 0 => "unknown",
        <= 2 => "triclinic",
        <= 15 => "monoclinic",
        <= 74 => "orthorhombic",
        <= 142 => "tetragonal",
        <= 167 => "trigonal",
        <= 194 => "hexagonal",
        <= 230 => "cubic",
        _ => "unknown",
    };
}
