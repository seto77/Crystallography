// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

namespace Crystallography;

/// <summary>261212Cl 追加 (束 S1.4): 動力学の計算を受理した時点の条件の記録 (不変)。計算そのものが読む設定は <see cref="BetheMethod"/> の中で固定し、
/// この型は「何をどの条件で計算したか」を結果に付けて、状態の欄・マクロ・保存のファイルに出すためのもの。文は英語で、数は地域の設定に依らない書式</summary>
public sealed record RunConditions
{
    /// <summary>計算の種類 ("STEM"・"HRTEM"・"EBSD" など)</summary>
    public string Method { get; private init; } = "";
    /// <summary>結晶の名前・組成・空間群・格子 (読むため)</summary>
    public string Crystal { get; private init; } = "";
    /// <summary>格子・空間群・原子 (座標・占有率・温度因子) の識別値。同じ値なら同じ構造 (<see cref="MasterPatternFile.CrystalFingerprint"/> の丸めの範囲で)。
    /// イオンの散乱因子を使い、イオンを割り当てた原子があるときは、その割り当ても入る</summary>
    public string StructureId { get; private init; } = "";
    /// <summary>261220Cl 追加: 有効な原子変位パラメータを持つ席が無い (静止格子。TDS は 0)</summary>
    public bool StaticLattice { get; private init; }
    /// <summary>261225Cl 追加: 原子が重なって占有率の和が 1 を超える席 (<see cref="Crystal.GetOverfilledSites"/>)。無ければ空</summary>
    public IReadOnlyList<string> OverfilledSites { get; private init; } = [];
    public double VoltageKv { get; private init; }
    /// <summary>要求したビームの数 (実際の数は <see cref="RunInfo.BeamCount"/>)</summary>
    public int RequestedBeams { get; private init; }
    /// <summary>結晶の向き (行の順の 9 成分)</summary>
    public IReadOnlyList<double> Rotation { get; private init; } = [];
    /// <summary>計算の種類ごとの条件 (収束角・検出器・収差など。"名前 値 単位" の形)</summary>
    public IReadOnlyList<string> Parameters { get; private init; } = [];
    /// <summary>散乱因子・吸収・ビームの列挙の模型</summary>
    public IReadOnlyList<string> Models { get; private init; } = [];
    /// <summary>既定と違う設定のうち、計算の値を変えるもの (既定だけなら空)</summary>
    public IReadOnlyList<string> NotDefault { get; private init; } = [];
    /// <summary>受理した時点で設定されていた研究用の環境変数 ("名前=値"。値を変えないものも含む)</summary>
    public IReadOnlyList<string> Environment { get; private init; } = [];

    /// <summary>今の条件を記録する。<paramref name="settings"/> は計算が使う設定 (受理のときに固定したもの)、
    /// <paramref name="netCharge"/> は単位胞の正味の電荷 (<see cref="BetheMethod.NetCellCharge"/>)、<paramref name="environment"/> は読み取り済みの研究用の環境変数、<paramref name="notDefault"/> は計算の種類ごとの「既定と違う設定」</summary>
    internal static RunConditions Create(string method, Crystal crystal, double voltageKv, int requestedBeams, Matrix3D rotation, BetheMethod.RunSettings settings,
        double netCharge, AnisotropicAbsorptionModel anisotropicAbsorption, IEnumerable<string> parameters, IReadOnlyDictionary<string, string>? environment = null, IEnumerable<string>? notDefault = null, bool multislice = false) // 261223Cl 追加: multislice = 実空間の方法 (吸収の模型・ビームの選び方・散乱因子の表の選択を使わない)
    {
        // var (s, r) = (settings, rotation.Tuple); // 270102Cl 変更前
        var s = settings;
        var differ = new List<string>();
        // イオンの因子・異方性の吸収の形は、それが効く原子がある結晶だけ (無ければ値は既定と同じ)。正味の電荷が 0 でない結晶では IonFull でも単極子を加えない (getU と同じ規則)
        bool ionic = s.Ion != ElasticIonModel.Neutral && crystal.Atoms.Any(a => a.SubNumberElectron != 0), quadratic = BetheMethod.QuadraticBeamEnumeration && s.CandidateMultiplier == 0;
        if (ionic) differ.Add("ionic scattering factors" + (s.Ion == ElasticIonModel.IonFull && Math.Abs(netCharge) > 1e-6 ? " (without the monopole term: the cell is not neutral)" : ""));
        if (!multislice) // 261223Cl 追加
        {
        if (anisotropicAbsorption != AnisotropicAbsorptionModel.Tensor && crystal.Atoms.Any(a => a.Occ != 0 && a.Dsf is { UseIso: false, IsZero: false })) differ.Add($"anisotropic absorption {anisotropicAbsorption}");
        if (s.FactorTable != ElasticFactorTable.Kirkland) differ.Add($"elastic factor table {s.FactorTable}");
        if (s.Absorption != AbsorptionElasticModel.TemariHybrid) differ.Add($"absorption model {s.Absorption}");
        if (s.TieMode != BeamBoundaryTieMode.IncludeGroup) differ.Add($"beam boundary ties {s.TieMode}");
        if (s.CandidateCut != BeamCandidateCutMode.Legacy && s.CandidateMultiplier == 0) differ.Add($"beam candidate cut {s.CandidateCut}");
        if (s.CandidateMultiplier != 0) differ.Add($"beam candidates x{s.CandidateMultiplier}");
        if (!BetheMethod.QuadraticBeamEnumeration) differ.Add("RECIPRO_BEAM_ENUMERATION=B");
        }
        return new RunConditions
        {
            Method = method,
            Crystal = CrystalText(crystal), // 270102Cl 変更: 式は CrystalText へ
            StructureId = Id(MasterPatternFile.CrystalFingerprint(crystal, false) + (ionic ? string.Join(",", crystal.Atoms.Select(a => a.SubNumberElectron)) : "")),
            StaticLattice = crystal.IsStaticLattice, // 261220Cl 追加
            OverfilledSites = crystal.GetOverfilledSites(), // 261225Cl 追加
            VoltageKv = voltageKv,
            RequestedBeams = requestedBeams,
            // Rotation = [r.E11 + 0.0, … r.E33 + 0.0], // 270102Cl 変更前
            Rotation = RowMajor(rotation),
            Parameters = [.. parameters],
            Models = multislice ? [$"elastic ion model {s.Ion}", $"elastic factor table {ElasticFactorTable.Kirkland}"] : [$"elastic ion model {s.Ion}", $"elastic factor table {s.FactorTable}", $"absorption model {s.Absorption}", $"anisotropic absorption {anisotropicAbsorption}",
                $"beam boundary ties {s.TieMode}", $"beam candidate cut {(s.CandidateMultiplier == 0 ? s.CandidateCut : "not applied")}", $"beam enumeration {(quadratic ? "quadratic" : "BFS")}"],
            NotDefault = [.. differ, .. notDefault ?? []],
            Environment = environment == null ? [] : [.. environment.OrderBy(e => e.Key, StringComparer.Ordinal).Select(e => $"{e.Key}={e.Value}")],
        };
    }

    /// <summary>270102Cl 追加 (Create から切り出し): 結晶の名前・組成・空間群・格子の 1 行</summary>
    public static string CrystalText(Crystal crystal) =>
        FormattableString.Invariant($"{crystal.Name?.Trim()} ({crystal.ChemicalFormulaSum}), {crystal.Symmetry.SpaceGroupHMStr}, a {crystal.A:g6} b {crystal.B:g6} c {crystal.C:g6} nm, ")
        + FormattableString.Invariant($"alpha {crystal.Alpha * 180 / Math.PI:g6} beta {crystal.Beta * 180 / Math.PI:g6} gamma {crystal.Gamma * 180 / Math.PI:g6} deg");

    /// <summary>270102Cl 追加 (Create から切り出し): 回転行列の行の順の 9 成分。+ 0.0 は負のゼロを 0 に直す (文に "-0" と出さない)</summary>
    public static double[] RowMajor(Matrix3D rotation)
    {
        var r = rotation.Tuple;
        return [r.E11 + 0.0, r.E12 + 0.0, r.E13 + 0.0, r.E21 + 0.0, r.E22 + 0.0, r.E23 + 0.0, r.E31 + 0.0, r.E32 + 0.0, r.E33 + 0.0];
    }

    /// <summary>270102Cl 追加: 結晶の向きの 1 行</summary>
    public static string RotationText(Matrix3D rotation) => RotationText(RowMajor(rotation));
    internal static string RotationText(IEnumerable<double> rowMajor) => "crystal rotation (row-major) " + string.Join(" ", rowMajor.Select(x => x.ToString("g9", CultureInfo.InvariantCulture)));

    /// <summary>270102Cl 追加 (RunInfo.AsciiText から切り出し): 画像のファイルに書く文 (1 行、ASCII だけ。ASCII でない文字は \uXXXX の形)</summary>
    public static string ToAscii(IEnumerable<string> lines) => string.Concat(string.Join("; ", lines).Select(c => c is >= ' ' and <= '~' ? c.ToString() : $"\\u{(int)c:x4}"));

    /// <summary>像の厚さ・デフォーカス・大きさの項目 (STEM と HRTEM で共通)</summary>
    internal static IEnumerable<string> ImageParameters(double[] thicknesses, double[] defocusses, System.Drawing.Size size, double resolution)
    {
        // static string list(double[] v) => string.Join(" ", v.Select(x => x.ToString("g6", CultureInfo.InvariantCulture))); // 270102Cl 変更前 (CBED でも使うので下の List へ)
        return [$"calculated thicknesses {List(thicknesses)} nm", $"calculated defocus values {List(defocusses)} nm", FormattableString.Invariant($"image {size.Width} x {size.Height} pixels of {resolution:g6} nm")];
    }
    internal static string List(double[] v) => string.Join(" ", v.Select(x => (x + 0.0).ToString("g6", CultureInfo.InvariantCulture))); // + 0.0 は負のゼロを 0 に直す

    /// <summary>文字列の短い識別値 (FNV-1a 64 bit、16 進 16 桁)。記録の照合用で、計算の同一性の判定には使わない</summary>
    internal static string Id(string text)
    {
        ulong h = 14695981039346656037;
        foreach (var c in text) h = (h ^ c) * 1099511628211;
        return h.ToString("x16", CultureInfo.InvariantCulture);
    }
}

/// <summary>261212Cl 追加 (束 S1.4): 完了した計算の記録 = 受理した条件 + 実際に使ったもの。結果と一緒に公開する (取消・失敗した計算は結果も記録も公開しない)</summary>
/// <param name="Conditions">受理した時点の条件</param>
/// <param name="BeamCount">実際に使ったビームの数</param>
/// <param name="BeamListId">使ったビームの指数の並び (順序つき) の識別値</param>
/// <param name="Solver">実際に使った解法</param>
/// <param name="Absorption">異方性の原子の扱いの説明。伝播に変位テンソルの吸収を使ったときは "tensor absorption" で始まる。STEM では、検出器の核の説明だけのこともある (どちらも無ければ "")</param>
/// <param name="Basis">実際に使った基底の選びと TDS の核 (STEM。ほかは "")</param>
/// <param name="BasisNotDefault">そのうち既定と違うもの。状態の欄では <see cref="StemBasisSummary.ShortText"/> が示すので、<see cref="ShortText"/> には入れない</param>
public sealed record RunInfo(RunConditions Conditions, int BeamCount, string BeamListId, string Solver, string Absorption = "", string Basis = "", IReadOnlyList<string>? BasisNotDefault = null)
{
    internal static RunInfo Create(RunConditions conditions, BetheMethod.Beam[] beams, string solver, string absorption = "", string basis = "", string[]? basisNotDefault = null) =>
        new(conditions, beams.Length, RunConditions.Id(string.Join(";", beams.Select(b => FormattableString.Invariant($"{b.H},{b.K},{b.L}")))), solver, absorption, basis, Array.AsReadOnly([.. basisNotDefault ?? []]));

    /// <summary>状態の欄の短い句 (既定だけなら "")。例: "Absorption: displacement tensor  Not default: ionic scattering factors"</summary>
    public string ShortText => string.Join("  ", new[]
    {
        // Absorption == "" ? "" : "Absorption: displacement tensor", // 261222Cl 変更前
        Absorption.StartsWith("tensor absorption", StringComparison.Ordinal) ? "Absorption: displacement tensor" : "", // 261222Cl 変更: 検出器の核の説明だけのとき (伝播の吸収は反射の方向の B) は出さない
        Conditions.NotDefault.Count == 0 ? "" : "Not default: " + string.Join(", ", Conditions.NotDefault),
    }.Where(x => x != ""));

    /// <summary>条件の全文 (項目ごと)</summary>
    // private IEnumerable<string> Lines // 270102Cl 変更前
    public IEnumerable<string> Lines // 270102Cl 変更: 回折の図の文に組み込む
    {
        get
        {
            var c = Conditions;
            yield return $"{c.Method} of {c.Crystal}; structure id {c.StructureId}";
            // yield return FormattableString.Invariant($"{c.VoltageKv:g6} kV; {BeamCount} beams in the calculation ({c.RequestedBeams} requested), beam list id {BeamListId}"); // 261219Cl 変更前
            if (BeamCount == 0) yield return FormattableString.Invariant($"{c.VoltageKv:g6} kV"); // 261224Cl 追加: 実空間の方法 (凍結フォノン・マルチスライス) はビームを選ばない
            else yield return BeamListId == "" // 261219Cl 変更: STEM の剰余類の方法は、剰余類ごとに基底が違い、要求の本数を使わない
                ? FormattableString.Invariant($"{c.VoltageKv:g6} kV; up to {BeamCount} beams per matrix")
                : FormattableString.Invariant($"{c.VoltageKv:g6} kV; {BeamCount} beams in the calculation ({c.RequestedBeams} requested), beam list id {BeamListId}");
            if (c.StaticLattice) yield return "static lattice: no effective atomic displacement parameters, so no thermal diffuse scattering" + (BeamCount == 0 ? "" : " (TDS = 0)"); // 261220Cl 追加 // 261224Cl 変更: 凍結フォノン・マルチスライスでは、混じった席・空席による散漫散乱が残りうる
            if (c.OverfilledSites.Count > 0) yield return "WARNING: atoms within 0.05 nm of each other have occupancies that add up to more than 1: " + string.Join("; ", c.OverfilledSites).Replace('×', 'x'); // 261225Cl 追加 (AsciiText にもそのまま出るように ASCII で)
            if (c.Parameters.Count > 0) yield return string.Join("; ", c.Parameters);
            if (Basis != "") yield return Basis;
            yield return RunConditions.RotationText(c.Rotation); // 270102Cl 変更: 式は RotationText へ
            yield return "models: " + string.Join(", ", c.Models);
            if (Absorption != "") yield return "absorption: " + Absorption;
            yield return "solver: " + Solver;
            string[] notDefault = [.. c.NotDefault, .. BasisNotDefault ?? []];
            yield return "not default: " + (notDefault.Length == 0 ? "none" : string.Join(", ", notDefault));
            if (c.Environment.Count > 0) yield return "environment: " + string.Join(", ", c.Environment);
        }
    }

    /// <summary>条件の全文 (複数行。ツールチップとマクロ)</summary>
    public string DetailText => string.Join("\r\n", Lines);

    /// <summary>条件の全文 (1 行、ASCII だけ。ASCII でない文字は \uXXXX の形。TIFF の ImageDescription)</summary>
    public string AsciiText => RunConditions.ToAscii(Lines); // 270102Cl 変更: 式は ToAscii へ
}
