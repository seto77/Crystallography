// 261217Cl 変更: null 許容の注釈
#region using
using System;
using System.Collections.Generic;
using System.Globalization; // 261210Cl 追加 (StemBasisSummary の層の数を利用者の言語に依らない書式で)
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Numerics;
using System.Reflection;
using System.Security.Cryptography;
using System.Text;
#endregion

namespace Crystallography;

//260801Cl 追加: STEM-EDX (内殻イオン化) チャネルの型群・F(s,E0) テーブル・補間器。
//設計正本 = .project-guidance/ReciPro/ReciPro_STEM-EDX設計.md §5.1、データ契約 = tools/IonizationGen/prod/MANIFEST.md (codex 15-16巡)。
//テーブルは完全自前計算 (DHFS-KS23-semi-rel-fullrange-sym-v1)。OA2000/µSTEM のデータは一切含まれない。

#region 公開 enum / record (設計書 §5.1)

/// <summary>260801Cl 追加: イオン化殻。v1 のプロバイダが返すのは K / LTotal のみ (L1/L2/L3 は v2 で分離)。
/// 260802Cl 変更: **値を明示** (旧: 暗黙の 0,1,2,3,4)。ReciPro のプリセットが (Z, Shell) の組を
/// この基底値のまま永続化する (ImageSimulatorSetting.EdxChannels、設計書 §5.9.1-6) ので、
/// 既存の値は変更・並べ替え禁止。新しい殻は末尾に追加すること。
/// 260809Cl 追加: **M 殻 (dataset v4.0.0)**。契約どおり**末尾に追加**しており既存値は不変。
/// MTotal が EDS の見る M 線 (Mα/Mβ) に対応する合成チャネルで、M1–M5 は副殻単独。
/// ⚠ **Z = 30–32 (Zn/Ga/Ge) には M4/M5 が無い** (M1–M3 が 57 本、M4/M5 が 54 本)。
/// Bote–Salvat の係数表が Z ≤ 32 では 7 副殻 (K, L1–L3, M1–M3) までしか持たないためで、
/// F テーブルの生成側も同じ条件で弾いている。σ が無い以上そもそも重みを作れないので、
/// MTotal は「表にある副殻だけ」を合算する契約 (LTotal のように全副殻を要求しない)。
/// 260925Cl 追加: **X 線の線の系列 (Kα・Kβ・Lα・Lβ・Mα)** を末尾に追加 (既存値は不変)。殻の空孔ではなく、その系列の線の光子を数えるチャネル。
/// 係数は <see cref="XrayLineSeries"/> (xraylib の Coster–Kronig + 放射の連鎖。Auger の連鎖は含まない)。</summary>
//public enum IonizationShell { K = 0, LTotal = 1, L1 = 2, L2 = 3, L3 = 4, MTotal = 5, M1 = 6, M2 = 7, M3 = 8, M4 = 9, M5 = 10 }//260925Cl 変更前
public enum IonizationShell { K = 0, LTotal = 1, L1 = 2, L2 = 3, L3 = 4, MTotal = 5, M1 = 6, M2 = 7, M3 = 8, M4 = 9, M5 = 10,
    KAlpha = 11, KBeta = 12, LAlpha = 13, LBeta = 14, MAlpha = 15 }//260925Cl 追加: 線の系列

/// <summary>260801Cl 追加: 元素×殻のチャネル指定。</summary>
public record IonizationChannelSpec(int Z, IonizationShell Shell)
{
    //260809Cl 変更: LTotal だけを特別扱いする三項演算子を、合成殻 (LTotal/MTotal) の表に置き換えた。
    //M 殻が入って「合成殻が 2 つある」状態になったので、殻が増えるたびに 2 か所の三項演算子を
    //直す形は保たない。単独副殻は enum 名そのまま (K / L1 / M5 …)。
    private string ShellShort => Shell switch
    {
        IonizationShell.LTotal => "L",
        IonizationShell.MTotal => "M",
        IonizationShell.KAlpha => "Kα",//260925Cl 追加: 線の系列
        IonizationShell.KBeta => "Kβ",
        IonizationShell.LAlpha => "Lα",
        IonizationShell.LBeta => "Lβ",
        IonizationShell.MAlpha => "Mα",
        _ => Shell.ToString(),
    };

    private string ShellLong => Shell switch
    {
        IonizationShell.LTotal => "L (total)",
        IonizationShell.MTotal => "M (total)",
        IonizationShell.KAlpha => "Kα line",//260925Cl 追加: 線の系列
        IonizationShell.KBeta => "Kβ line",
        IonizationShell.LAlpha => "Lα line",
        IonizationShell.LBeta => "Lβ line",
        IonizationShell.MAlpha => "Mα line",
        _ => Shell.ToString(),
    };

    /// <summary>260801Cl 追加: 短い表示名 (例 "Fe-K" / "Sr-L")。要約・凡例・チャネル選択 UI で共通に使う
    /// (呼び出し側で殻の三項演算子を書き散らさない)。</summary>
    public string ShortLabel => $"{AtomStatic.AtomicName(Z)}-{ShellShort}";

    /// <summary>260801Cl 追加: 原子番号と殻を明示した表示名 (例 "Fe (26) K" / "Sr (38) L (total)")。</summary>
    public string Label => $"{AtomStatic.AtomicName(Z)} ({Z}) {ShellLong}";
}

/// <summary>260801Cl 追加: データ出所 (σ と形状で分離して保持する)。</summary>
public sealed record IonizationDataProvenance(string ModelId, string DatasetVersion, string Detail);

/// <summary>260801Cl 追加: 正規化イオン化形状 F(s)。F(0)=1。s の単位は nm⁻¹ (s=|G|/2)。batch 評価 (N² 内の virtual call 回避)。</summary>
public interface INormalizedIonizationShape
{
    void Evaluate(ReadOnlySpan<double> sPerNm, Span<double> values);
}

/// <summary>260801Cl 追加: run 開始時に immutable へ解決されたチャネルデータ (プロバイダ選択と範囲判定を実行中に持ち込まない)。</summary>
public sealed record IonizationData(
    IonizationChannelSpec Target,
    double EdgeEnergyKeV,                 // Bote/xion edge (LTotal は最小 subshell edge)
    double TotalCrossSectionNm2,          // Bote–Salvat (LTotal は開いている subshell の合算)
    INormalizedIonizationShape Shape,     // F(0)=1
    IonizationDataProvenance CrossSectionSource,
    IonizationDataProvenance ShapeSource);

/// <summary>261222Cl 追加: STEM-EDX の一様な寄与を求めるための仮のチャネル。どこでも同じ確率 (深さ 1 nm あたり 1) で電離するので、像は L(R, t) = ∫₀ᵗ C(R, z) dz (nm)。C は、熱散漫散乱を受けずに残った電子の割合。
/// 実際のチャネルと同じ波・同じ深さの求積・同じレンズの因子で計算する</summary>
internal sealed class CoherentPathShape : INormalizedIonizationShape
{
    public void Evaluate(ReadOnlySpan<double> sPerNm, Span<double> values) { for (int i = 0; i < sPerNm.Length; i++) values[i] = sPerNm[i] == 0 ? 1 : 0; }
    public static readonly IonizationData Data = new(new IonizationChannelSpec(1, IonizationShell.K), 0, 1, new CoherentPathShape(), new("coherent path", "", ""), new("coherent path", "", ""));
}

/// <summary>260801Cl 追加: 物理シグナル量。深さ分解自己吸収 (v3) の伏線として v1 から区別する (設計書 §5.5)。</summary>
public enum SignalQuantity { IonizationVacanciesGenerated, XrayPhotonsGenerated, XrayPhotonsSelfAbsorbed, XrayPhotonsDetected }

/// <summary>260801Cl 追加: モデル上の規格化状態 (表示正規化と混同しない)。</summary>
public enum SignalNormalization { ModelAbsoluteNotAudited, PerIncidentElectron }

/// <summary>260801Cl 追加: 表示正規化 (GUI 専用)。</summary>
public enum DisplayNormalization { PerMaximum, Absolute }

/// <summary>261221Ch 追加: STEM-EDX の ±q または原点の検査で停止。画面とマクロの両方に、失敗した計算の条件を伝える。</summary>
public sealed class StemEdxResidualException : InvalidOperationException
{
    // 261221Ch 追加: 短い表示にも像が更新されなかったことを残す。
    public string Summary { get; }

    // 261221Ch 追加
    private StemEdxResidualException(string summary, string details) : base(summary + "\r\n" + details) => Summary = summary;

    // 261221Ch 変更前
    // 261221Ch 追加: 両方式とも許容値と等しければ通す。step は実際の格子の刻み (rad)。
    // internal static void Check(IonizationChannelSpec channel, double residual, double q0Imag, double tolerance,
        // double step, StemMethod method, bool suggestAuto = false)
    // {
        // if (residual <= tolerance && q0Imag <= tolerance) return;

    // 261221Ch 追加: 殻ごとに止める検査の見出しを統一する。
    internal static StemEdxResidualException Failure(IonizationChannelSpec channel, string details)
    {
        var summary = string.Format(CultureInfo.InvariantCulture, Localization.Loc(
            en: "STEM-EDX {0} stopped. The image was not updated.",
            ja: "STEM-EDX {0} の計算を停止しました。像は更新していません。",
            de: "STEM-EDX {0} wurde angehalten. Das Bild wurde nicht aktualisiert.",
            fr: "Calcul STEM-EDX {0} arrêté. L’image n’a pas été mise à jour.",
            es: "Se detuvo el cálculo STEM-EDX {0}. La imagen no se actualizó.",
            pt: "O cálculo STEM-EDX {0} foi interrompido. A imagem não foi atualizada.",
            it: "Calcolo STEM-EDX {0} interrotto. L’immagine non è stata aggiornata.",
            ru: "Расчёт STEM-EDX {0} остановлен. Изображение не обновлено.",
            zhHans: "STEM-EDX {0} 计算已停止。图像未更新。",
            zhHant: "STEM-EDX {0} 計算已停止。影像未更新。",
            ko: "STEM-EDX {0} 계산이 중단되었습니다. 영상은 갱신되지 않았습니다."), channel.ShortLabel);
        return new StemEdxResidualException(summary, details);
    }

    // 261221Ch 追加: 両方式とも許容値と等しければ通す。step は実際の格子の刻み (rad)。
    internal static void Check(IonizationChannelSpec channel, double residual, double q0Imag, double tolerance,
        double step, StemMethod method, bool suggestAuto = false)
    {
        if (residual <= tolerance && q0Imag <= tolerance) return;
        var label = method == StemMethod.Coset
            ? Localization.Loc(en: "Shared matrix", ja: "行列共有", de: "Gemeinsame Matrix", fr: "Matrice commune", es: "Matriz común", pt: "Matriz comum", it: "Matrice comune", ru: "Общая матрица", zhHans: "共享矩阵", zhHant: "共用矩陣", ko: "행렬 공유")
            : Localization.Loc(en: "Per direction", ja: "入射方向別", de: "Je Richtung", fr: "Par direction", es: "Por dirección", pt: "Por direção", it: "Per direzione", ru: "По направлениям", zhHans: "逐入射方向", zhHant: "逐入射方向", ko: "입사 방향별");
        var details = string.Format(CultureInfo.InvariantCulture, Localization.Loc(
            en: "{0} · Actual angular step {1:G6} mrad\r\nHermitian residual {2:G6}  /  imaginary part at q = 0 {3:G6}  /  tolerance {4:G6}\r\nDecrease “Angular resolution” and run again.",
            ja: "{0} · 実際の角度の刻み {1:G6} mrad\r\nエルミート対称性の残差 {2:G6}  /  q = 0 の虚部 {3:G6}  /  許容値 {4:G6}\r\n「角度分解能」の値を小さくして、もう一度計算してください。",
            de: "{0} · Tatsächliche Winkelschrittweite {1:G6} mrad\r\nAbweichung von der hermiteschen Symmetrie {2:G6}  /  Imaginärteil bei q = 0 {3:G6}  /  Toleranz {4:G6}\r\nVerringern Sie den Wert für „Winkelauflösung“ und starten Sie die Berechnung erneut.",
            fr: "{0} · Pas angulaire réel {1:G6} mrad\r\nÉcart à la symétrie hermitienne {2:G6}  /  partie imaginaire en q = 0 {3:G6}  /  tolérance {4:G6}\r\nDiminuez la valeur de « Résolution angulaire » et relancez le calcul.",
            es: "{0} · Paso angular real {1:G6} mrad\r\nDesviación de la simetría hermítica {2:G6}  /  parte imaginaria en q = 0 {3:G6}  /  tolerancia {4:G6}\r\nReduzca el valor de «Resolución angular» y repita el cálculo.",
            pt: "{0} · Passo angular real {1:G6} mrad\r\nDesvio da simetria hermitiana {2:G6}  /  parte imaginária em q = 0 {3:G6}  /  tolerância {4:G6}\r\nReduza o valor de «Resolução angular» e repita o cálculo.",
            it: "{0} · Passo angolare effettivo {1:G6} mrad\r\nScarto dalla simmetria hermitiana {2:G6}  /  parte immaginaria per q = 0 {3:G6}  /  tolleranza {4:G6}\r\nRidurre il valore di «Risoluzione angolare» e ripetere il calcolo.",
            ru: "{0} · Фактический угловой шаг {1:G6} mrad\r\nОтклонение от эрмитовой симметрии {2:G6}  /  мнимая часть при q = 0 {3:G6}  /  допуск {4:G6}\r\nУменьшите значение «Угловое разрешение» и повторите расчёт.",
            zhHans: "{0} · 实际角度步长 {1:G6} mrad\r\n厄米对称性残差 {2:G6}  /  q = 0 处的虚部 {3:G6}  /  容差 {4:G6}\r\n请减小“角分辨率”的值并重新计算。",
            zhHant: "{0} · 實際角度步長 {1:G6} mrad\r\n厄米對稱性殘差 {2:G6}  /  q = 0 處的虛部 {3:G6}  /  容許值 {4:G6}\r\n請調小「角解析度」的值並重新計算。",
            ko: "{0} · 실제 각도 간격 {1:G6} mrad\r\n에르미트 대칭 잔차 {2:G6}  /  q = 0에서의 허수부 {3:G6}  /  허용값 {4:G6}\r\n‘각분해능’ 값을 줄이고 다시 계산하세요."),
            label, step * 1000, residual, q0Imag, tolerance);
        // すでに自動で入射方向別になった場合と行列共有での停止には、自動への変更を勧めない。
        if (suggestAuto)
            details += "\r\n" + Localization.Loc(
                en: "Setting “Method” to “Auto” may allow ReciPro to use “Shared matrix”.",
                ja: "「計算方法」を「自動」にすると、「行列共有」で計算できる場合があります。",
                de: "Mit „Auto“ unter „Methode“ kann ReciPro gegebenenfalls „Gemeinsame Matrix“ verwenden.",
                fr: "Choisir « Auto » pour « Méthode » peut permettre d’utiliser « Matrice commune ».",
                es: "Al elegir «Auto» en «Método», es posible que se pueda usar «Matriz común».",
                pt: "Selecionar «Auto» em «Método» pode permitir o uso de «Matriz comum».",
                it: "Selezionando «Auto» in «Metodo» potrebbe essere possibile usare «Matrice comune».",
                ru: "Если в поле «Метод» выбрать «Авто», может оказаться доступен вариант «Общая матрица».",
                zhHans: "将“计算方法”设为“自动”后，有时可使用“共享矩阵”进行计算。",
                zhHant: "將「計算方法」設為「自動」後，有時可使用「共用矩陣」進行計算。",
                ko: "‘계산 방법’을 ‘자동’으로 설정하면 ‘행렬 공유’로 계산할 수 있는 경우가 있습니다.");
        // 261221Ch 変更前
        // throw new StemEdxResidualException(summary, details);
        throw Failure(channel, details);
    }
}

/// <summary>260801Cl 追加: RunSTEM への EDX 要求 (多チャネルは配列で渡す。同一 (Z,Shell) の重複は hard error、codex 20巡)。
/// HermitianTolerance は ±q 非 Hermitian 残差 (相対) の許容値。超過時は対称化せず hard fail (設計書 §3.4)。
/// 0.01 を上限として「厳しくする方向のみ」有効 (それ以上は 0.01 に clamp、codex 17巡)。非有限・負値は run 前に hard error。
/// 残差は方向グリッド div に対しほぼ O(h²) (bilinear 補間誤差由来): div=10 で ~0.11 / 32 で ~0.009 / 48 で ~0.0017 実測。
/// CaptureRawIq=true で ±q 対称化前の I(q,t,d) を StemSignalMap.IqBeforeSymmetrization に保持 (fixture 凍結用、設計書 §6.3。通常 run は false)。</summary>
public sealed record StemIonizationRequest(IonizationChannelSpec Channel, double HermitianTolerance = 0.01, bool CaptureRawIq = false)//260801Cl CaptureRawIq 追加 (旧: (Channel, HermitianTolerance) の 2 引数)
{
    /// <summary>260801Cl 追加: ±q Hermitian 残差が許容 0.01 に十分収まる方向グリッド分割数の推奨下限。
    /// 残差は div に対しほぼ O(h²) で、実測 div=32 → 0.0093 (許容ぎりぎり) / 48 → 0.0017。
    /// GUI の事前警告もこの値を参照する (数値の根拠がドメイン側にあるため、しきい値も UI に置かない)。</summary>
    public const int RecommendedProbeDivision = 48;
}

//260801Cl 削除: StemEdxResult (v0a の 1 チャネル内部形) は StemSimulationResult/StemSignalMap (§5.5、codex 20巡) に置換。旧定義は git 履歴 (Crystallography 4e0f39e) 参照。

/// <summary>260801Cl 追加: STEM 画像スタック (storage-neutral な公開型、codex 20巡)。
/// v0b の backing は既存 jagged [t][d][pix] (byte-exact 接続コスト優先)。将来連続 double[] へ変えても公開 API は不変。</summary>
public sealed class StemImageStack
{
    private readonly double[][][] _planes; // [thickness][defocus][pixel]
    public System.Drawing.Size Size { get; }
    public int ThicknessCount => _planes.Length;
    public int DefocusCount => _planes.Length > 0 ? _planes[0].Length : 0;

    internal StemImageStack(System.Drawing.Size size, double[][][] planes) { Size = size; _planes = planes; }

    public ReadOnlyMemory<double> GetPlane(int thicknessIndex, int defocusIndex) => _planes[thicknessIndex][defocusIndex];

    /// <summary>260801Cl 変更: 内部 backing を公開 (旧: internal Backing)。legacy ResultSTEM タプルが同じ配列を
    /// 既に GUI へ渡しているので新たな露出は無く、これが internal だと消費側が全員 GetPlane→ToArray の
    /// 全画素コピーを書く羽目になっていた (GUI は再描画ごと)。**公開後は変更禁止**の契約は ResultSTEM と同じ。</summary>
    public double[][][] Planes => _planes;
}

/// <summary>260801Cl 追加: 1 チャネル分の STEM-EDX 信号マップ (設計書 §5.5)。公開後は不変。</summary>
public sealed class StemSignalMap
{
    public IonizationData Data { get; init; } = null!;
    /// <summary>チャネル指定 (Data.Target から導出、二重保存を避ける)</summary>
    public IonizationChannelSpec Channel => Data.Target;
    public SignalQuantity Quantity { get; init; }
    public SignalNormalization Normalization { get; init; }
    /// <summary>実空間マップ (±q 対称化・実部合成・負値 clamp 済み)。261222Cl 変更: 熱散漫散乱を受けた電子による分 (<see cref="DiffusePart"/>) を含む。
    /// <see cref="Iq"/> と、行列共有・入射方向別の <see cref="ClampStats"/>・<see cref="MinPixelBeforeClamp"/> は、これを足す前の、弾性散乱の波による分</summary>
    public StemImageStack Image { get; init; } = null!;
    /// <summary>261222Cl 追加: <see cref="Image"/> のうち、熱散漫散乱を受けた電子による分。散漫に散らすもの (熱振動。凍結フォノン・マルチスライス法では、混じった席と空席も) が無いときは null。
    /// 凍結フォノン・マルチスライス法では、散乱された電子が結晶の中を進みながら電離する数を求める。
    /// 行列共有・入射方向別では、散乱された電子が単位胞の中に一様に広がるとみなした μ₀₀·[t − ∫₀ᵗ C(R, z) dz] (Allen ほか 2003 の式 12・20。C は、熱散漫散乱を受けずに残った電子の割合。
    /// 実際は原子の列の近くに残りやすく、重い元素ではこれより多く電離する)。261223Cl 変更: 旧名 UniformPart</summary>
    public StemImageStack? DiffusePart { get; init; }
    /// <summary>261223Cl 追加: 走査で平均した強度 (<see cref="Image"/>) に対する、乱数による標準誤差の目安の割合 (厚さごと)。乱数を使わない方法では空</summary>
    public double[] StatisticalError { get; init; } = [];
    /// <summary>261222Cl 追加: 深さ 1 nm あたりの、単位胞で平均した電離の数 (線の系列は光子の数) μ₀₀ (nm⁻¹)。一様に広がるとみなす方法だけで、ほかは 0</summary>
    public double UniformRate { get; init; }
    /// <summary>±q 対称化前の非 Hermitian 残差最大値 (相対)</summary>
    public double HermitianResidualMax { get; init; }
    /// <summary>この run に適用された許容値 (clamp 後)</summary>
    public double HermitianToleranceApplied { get; init; }
    /// <summary>q=0 の虚部残差最大値 (相対)</summary>
    public double QZeroImagMax { get; init; }
    /// <summary>clamp 前の最小画素値 (負値診断)</summary>
    public double MinPixelBeforeClamp { get; init; }
    /// <summary>261220Cl 追加 (codex2 a50 ④): 負の画素を 0 にする直前の、像ごと (厚さ × 焦点) の診断</summary>
    public StemClampStats[] ClampStats { get; init; } = [];
    /// <summary>261220Cl 追加: 知らせる大きさの負の値 (最大の画素の 5 % より深いか、0 にしたことで平均が 1 % より増えた) のうち、最も深いもの。無ければ null。
    /// 電離の数は弾性・TDS の割合よりずっと小さいので、<see cref="StemClampStats.Significant"/> の絶対値の条件は使わない</summary>
    public StemClampStats? WorstNegative => ClampStats.Where(c => c.MinBeforeClamp < -0.05 * c.MaxBeforeClamp || c.MeanIncrement > 0.01 * c.Mean).MaxBy(c => c.RelativeDepth);
    /// <summary>形状評価が s>s_max の tail 外挿を使ったか (旧形式 (formatVersion 3 以前) の表だけで使う。261230Cl 訂正) (診断フラグ、silent extrapolation 禁止の契約)。
    /// ⚠ dataset v5 (formatVersion 4) 以降は外挿しないので常に false。
    /// 代わりに <see cref="TruncatedBeyondSMax"/> を見ること</summary>
    public bool UsedTailExtrapolation { get; init; }
    /// <summary>260810Cl 追加: 形状評価が s>s_cert を 0 で打ち切ったか (dataset v5 以降)。
    /// s_cert は行ごとの運動学的保証上限で、低い E0 では 16 Å⁻¹ より小さい</summary>
    public bool TruncatedBeyondSMax { get; init; }
    /// <summary>260810Cl 追加: 打ち切った領域で保証する |F| の上界 ε (合成殻は Σ wᵢ·εᵢ)。
    /// 打ち切っていなければ 0。**外挿と違って誤差の大きさが宣言される**</summary>
    public double TruncationBound { get; init; }
    /// <summary>対称化後の I(q,t,d) (検証・回帰用の生値。設計書 §6.2「保存対象は最終画像だけでなく」)。行列共有の方法では残さない (q の長さ 0 の配列。261220Cl)</summary>
    public Complex[,,] Iq { get; init; } = null!;
    /// <summary>±q 対称化前の I(q,t,d) (CaptureRawIq=true の run のみ、通常 run は null。fixture 用 §6.3 — 対称化後だけでは位相符号・共役ミスが隠れるため)</summary>
    public Complex[,,]? IqBeforeSymmetrization { get; init; }

    /// <summary>261222Cl 追加: 熱散漫散乱を受けた電子による一様な寄与を像へ足した写し (和が負になる画素は 0)</summary>
    internal StemSignalMap WithDiffusePart(double[][][] diffuse, double uniformRate) => new() // 261223Cl 変更: 旧名 WithUniformPart
    {
        Image = new StemImageStack(Image.Size, [.. Image.Planes.Select((x, t) => x.Select((plane, d) => plane.Zip(diffuse[t][d], (a, b) => Math.Max(0, a + b)).ToArray()).ToArray())]), DiffusePart = new StemImageStack(Image.Size, diffuse), UniformRate = uniformRate,
        Data = Data, Quantity = Quantity, Normalization = Normalization, HermitianResidualMax = HermitianResidualMax, HermitianToleranceApplied = HermitianToleranceApplied,
        QZeroImagMax = QZeroImagMax, MinPixelBeforeClamp = MinPixelBeforeClamp, ClampStats = ClampStats, UsedTailExtrapolation = UsedTailExtrapolation, TruncatedBeyondSMax = TruncatedBeyondSMax, TruncationBound = TruncationBound,
        Iq = Iq, IqBeforeSymmetrization = IqBeforeSymmetrization,
    };
}

/// <summary>260801Cl 追加: STEM run の primary 結果 (設計書 §5.5、codex 20巡)。worker 終端で一度だけ Volatile.Write で公開され、以後不変。
/// 失敗・cancel した run は公開されない (以前の成功結果が残る)。legacy ResultSTEM タプルはこの型からの互換 view。</summary>
public sealed class StemSimulationResult
{
    // 261221Ch 追加: 既存の引数なしの生成は試験や外部の呼び出し用に残す。
    public StemSimulationResult() { }

    // 261221Ch 追加: 受理した値と実際に使った格子を一度だけ記録。負値の処理後の像を足す。
    // internal StemSimulationResult(BetheMethod.StemInput input, double[][][] ela, double[][][] tds, StemSignalMap[] edx, int incident, int vacuum, double step) // 261222Cl 変更前
    // internal StemSimulationResult(BetheMethod.StemInput input, double[][][] ela, double[][][] tds, StemSignalMap[] edx, int incident, int vacuum, double step, double? vacuumFraction = null) // 261222Cl 変更: 重みつきの真空の割合 (そろえた格子のレンズの重み) // 261222Cl 変更前
    internal StemSimulationResult(BetheMethod.StemInput input, double[][][] ela, double[][][] tds, StemSignalMap[] edx, int incident, int vacuum, double step, double? vacuumFraction = null,
        double? incidentWeight = null) // 261222Cl 変更: 重みつきの真空の割合と、像を割った重みの和 (そろえた格子のレンズの重み)
    {
        (RunId, Size, Resolution, Thicknesses, Defocusses) = (input.RunId, input.Size, input.Resolution, input.Thicknesses, input.Defocusses);
        Rotation = input.Rotation;
        (Method, Approximation) = input.Model;
        (MethodRequested, MethodReason, MethodObstacle, AngularStep) = (input.Requested, input.Reason, input.Obstacle, step);
        // (IncidentDirectionCount, VacuumDirectionCount, VacuumFraction) = (incident, vacuum, (double)vacuum / incident); // 261222Cl 変更前
        (IncidentDirectionCount, VacuumDirectionCount, VacuumFraction) = (incident, vacuum, vacuumFraction ?? (double)vacuum / incident); // 261222Cl 変更
        IncidentWeight = incidentWeight ?? incident; // 261222Cl 追加
        (ImageEla, ImageTDS, EdxSignals) = (new StemImageStack(Size, ela), new StemImageStack(Size, tds), input.Worker.AddUniformPart(input, edx)); // 261222Cl 変更: 旧 edx
        // 261222Cl 追加 (作者の判断 12-22「警告を出す」): プローブの広がりと、方向の刻みが作るプローブの繰り返しの周期を、両方の方法で同じ式で記録する
        (probeCs, probeConvergence, WaveLength) = (input.Cs, input.Convergence, input.WaveLength);
        ProbeRadius = EstimateProbeRadius(input.Cs, input.Convergence, input.Defocusses, input.Thicknesses.DefaultIfEmpty(0).Max());
        var both = ela.Select((x, t) => x.Select((plane, d) =>
        {
            var sum = new double[plane.Length];
            for (int i = 0; i < sum.Length; i++) sum[i] = plane[i] + tds[t][d][i];
            return sum;
        }).ToArray()).ToArray();
        ImageBoth = new(Size, both);
    }

    /// <summary>261223Cl 追加: 走査で平均した強度 (<see cref="ImageBoth"/>) に対する、乱数による標準誤差の目安の割合 (厚さごと)。乱数を使わない方法では空</summary>
    public double[] StatisticalError { get; init; } = [];
    /// <summary>261225Cl 追加: 行列共有で計算したときの、原子の層の取り方と、解いた入射の方向。入射方向別 (と、以前の行列共有) では null</summary>
    public StemLayerSummary? Layers { get; init; }
    public StemMethod MethodRequested { get; init; } // 261221Ch 追加
    public string Approximation { get; init; } = ""; // 261221Ch 追加
    public double AngularStep { get; init; } // 261221Ch 追加: 実際の方向刻み (rad)

    #region 261222Cl 追加 (作者の判断 12-22「警告を出す」): 方向の刻みによるプローブの折り返し
    // 入射方向を刻み Δθ で分けると、計算上のプローブは周期 P = λ/Δθ で繰り返す。収差と厚さで広がったプローブの半径 R が P/2 を超えると、
    //  隣のプローブが重なって干渉し、像が狂う (Cs 1 mm・Scherzer・25 mrad・刻み 0.4 mrad で R ≈ 14 nm・P ≈ 6 nm、コントラストが数十 % ずれた。
    //  逆格子にそろえた格子では写しが等価な原子の列に重なるので誤差が積み上がる。.project-guidance/reports/codex2_261221_speedup_methods/stage3_261222/段階3_③の検証_261222.md)。
    //  像の計算は変えず、知らせるだけ
    private readonly double probeCs, probeConvergence;

    /// <summary>261222Cl 追加: 電子の波長 (nm)。引数なしで作った結果では 0</summary>
    public double WaveLength { get; init; }

    /// <summary>261222Cl 追加: 球面収差・デフォーカス・試料の厚さで広がったプローブの半径の見積もり R (nm)。<see cref="EstimateProbeRadius"/></summary>
    public double ProbeRadius { get; init; }

    /// <summary>261222Cl 追加: 入射方向を刻み <see cref="AngularStep"/> で分けたために、計算上のプローブが繰り返す周期 P = λ/Δθ (nm)。刻みが分からなければ 0</summary>
    public double ProbePeriod => AngularStep > 0 && WaveLength > 0 ? WaveLength / AngularStep : 0;

    /// <summary>261222Cl 追加: 繰り返したプローブどうしが重なる (P &lt; 2R) か。true なら像のコントラストが最大で数十 % 狂いうる</summary>
    public bool ProbeAliasing => ProbePeriod > 0 && ProbePeriod < 2 * ProbeRadius;

    /// <summary>261222Cl 追加: プローブが重ならない最も粗い刻み λ/(2R) (rad)</summary>
    public double AliasFreeStep => ProbeRadius > 0 ? WaveLength / (2 * ProbeRadius) : double.PositiveInfinity;

    // 261222Cl 変更 (作者の指摘 12-22「実験者が変えられる部分とそうでない部分を切り分ける」): 今の刻みのまま重ならない収束半角 (二分法、AliasFreeConvergence と
    //  EstimateAliasFreeConvergence) をやめ、この Cs で実験のプローブが最も細くなる収束半角を示す。注意で勧める直し方は、計算の設定 (角度分解能) と、
    //  実験で変えられる収束半角に分ける (Cs は装置で決まるので勧めない)

    /// <summary>261222Cl 追加: この Cs と加速電圧で、プローブが最も細くなる収束半角 (rad)。<see cref="OptimumProbeConvergence"/>。Cs = 0 なら +∞</summary>
    public double OptimumConvergence => OptimumProbeConvergence(probeCs, WaveLength);

    /// <summary>261222Cl 追加: 球面収差 Cs (nm) と波長 λ (nm) で、STEM のプローブが最も細くなる収束半角 α = (4λ/|Cs|)^(1/4) (rad、Kirkland の STEM の Scherzer 条件)。
    /// 組になるデフォーカスは <see cref="OptimumProbeDefocus"/>。収差補正機 (Cs が数 µm 以下) では、ここに入れていない高次の収差 (C5 など) が上限を決める。Cs = 0 なら +∞</summary>
    public static double OptimumProbeConvergence(double cs, double waveLength) => cs != 0 ? Math.Pow(4 * waveLength / Math.Abs(cs), 0.25) : double.PositiveInfinity;

    /// <summary>261222Cl 追加: <see cref="OptimumProbeConvergence"/> と組になるデフォーカス Δf = −sign(Cs) √(1.5 |Cs| λ) (nm、負が不足焦点)。
    /// TEM の Scherzer デフォーカス −√(4/3 Cs λ) に近い</summary>
    public static double OptimumProbeDefocus(double cs, double waveLength) => -Math.Sign(cs) * Math.Sqrt(1.5 * Math.Abs(cs) * waveLength);

    /// <summary>261222Cl 追加: 収差・焦点のずれ・厚さで広がったプローブの半径 R (nm) の、幾何光学の見積もり。
    /// 入射角 θ の部分波は、深さ z で中心から Cs θ³ + (f + z) θ だけずれる (レンズの位相 χ = πλ f k² + (π/2) Cs λ³ k⁴ の勾配 / 2π。
    /// f &lt; 0 が不足焦点で、深さ z では f + z。Lenz と同じ向き)。R = max_{0 ≤ θ ≤ α, 0 ≤ z ≤ t} |Cs θ³ + (f + z) θ|。
    /// |…| は f + z について凸なので z は 0 と t だけ見ればよく、θ は α と極値 θ* = √(−(f+z)/(3Cs)) を見る。デフォーカスが複数なら最大。焦点ぶれは入れない</summary>
    /// <param name="cs">球面収差係数 (nm)</param>
    /// <param name="convergence">収束半角 (rad)</param>
    /// <param name="defocusses">デフォーカス (nm)</param>
    /// <param name="maxThickness">最も厚い試料の厚さ (nm)</param>
    public static double EstimateProbeRadius(double cs, double convergence, IEnumerable<double> defocusses, double maxThickness)
    {
        double radius = 0;
        foreach (var f in defocusses)
            foreach (var g in (double[])[f, f + maxThickness])
            {
                double Shift(double theta) => Math.Abs((cs * theta * theta + g) * theta);
                radius = Math.Max(radius, Shift(convergence));
                if (cs != 0 && -g / (3 * cs) is var t2 && t2 > 0 && Math.Sqrt(t2) < convergence) radius = Math.Max(radius, Shift(Math.Sqrt(t2)));
            }
        return radius;
    }

    /// <summary>261222Cl 追加: プローブが重なるときの注意。localized = true で画面の言語 (11 言語)、false で英語 (マクロの BasisSummary)。重ならなければ空</summary>
    public string ProbeAliasingNote(bool localized = false)
    {
        if (!ProbeAliasing) return "";
        var inv = CultureInfo.InvariantCulture;
        // 261222Cl 変更 (作者の指摘 12-22): 直し方を「計算の設定 (角度分解能。条件を変えずに直る)」と「実験で変えられる収束半角」に分けた。Cs を下げる案は外した
        //  (Cs は装置で決まり、実験者は変えられない)。収束半角の文は、今の α がこの Cs で最も細いプローブの α より大きいときだけ (実験でもプローブが広がっている)
        string s = (AngularStep * 1e3).ToString("0.###", inv), p = ProbePeriod.ToString("0.#", inv), r = ProbeRadius.ToString("0.#", inv),
            n = Math.Max(Math.Floor(AliasFreeStep * 1e6) / 1e3, 0.001).ToString("0.###", inv);
        double opt = OptimumConvergence;
        bool wide = probeConvergence > 1.05 * opt;
        string c = (probeCs / 1e6).ToString("0.###", inv), o = (opt * 1e3).ToString("0.#", inv), f = OptimumProbeDefocus(probeCs, WaveLength).ToString("0", inv),
            al = (probeConvergence * 1e3).ToString("0.#", inv);
        var en = $"The incident directions are {s} mrad apart, which is too coarse for this probe. Because of this step, the calculated probe repeats every {p} nm, " +
            $"but spherical aberration, defocus and the specimen thickness spread the probe to a radius of about {r} nm. The repeated probes overlap and interfere, so the image contrast can be wrong by up to tens of percent. " +
            $"The angular resolution is only a calculation setting: {n} mrad or finer removes the overlap without changing the conditions." +
            (wide ? $" The convergence semi-angle can be changed in the experiment: with Cs = {c} mm at this voltage the probe is finest at about {o} mrad (defocus about {f} nm), and at {al} mrad it is spread in the experiment as well. Check that the convergence semi-angle matches the experiment." : "");
        return !localized ? en : Localization.Loc(en: en,
            ja: $"入射方向の間隔 ({s} mrad) が、このプローブには粗すぎます。この間隔のため、プローブは計算上 {p} nm ごとに繰り返されます。" +
                $"一方、球面収差・デフォーカス・試料の厚さにより、プローブは半径約 {r} nm まで広がっています。繰り返されたプローブどうしが重なって干渉するため、像のコントラストが最大で数十 % 狂うことがあります。" +
                $"角度分解能は計算だけの設定なので、{n} mrad 以下にすれば条件を変えずに重なりを解消できます。" +
                (wide ? $"収束半角は実験で変えられます。この加速電圧で Cs = {c} mm なら、プローブが最も細くなるのは約 {o} mrad (デフォーカス約 {f} nm) で、{al} mrad では実験でもプローブが広がります。収束半角が実験と合っているか確かめてください。" : ""),
            de: $"Die Einfallsrichtungen liegen {s} mrad auseinander; das ist für diese Sonde zu grob. Durch diesen Abstand wiederholt sich die berechnete Sonde alle {p} nm, " +
                $"während sphärische Aberration, Defokus und Probendicke die Sonde auf einen Radius von etwa {r} nm aufweiten. Die wiederholten Sonden überlappen und interferieren, sodass der Bildkontrast um bis zu einige zehn Prozent falsch sein kann. " +
                $"Die Winkelauflösung ist nur eine Rechengröße: Mit {n} mrad oder feiner verschwindet die Überlappung, ohne die Bedingungen zu ändern." +
                (wide ? $" Der Konvergenzhalbwinkel lässt sich im Experiment ändern: Bei Cs = {c} mm und dieser Spannung ist die Sonde bei etwa {o} mrad am feinsten (Defokus etwa {f} nm); bei {al} mrad ist sie auch im Experiment aufgeweitet. Prüfen Sie, ob der Konvergenzhalbwinkel dem Experiment entspricht." : ""),
            fr: $"Les directions incidentes sont espacées de {s} mrad, ce qui est trop grossier pour cette sonde. À cause de ce pas, la sonde calculée se répète tous les {p} nm, " +
                $"alors que l’aberration sphérique, la défocalisation et l’épaisseur de l’échantillon l’élargissent jusqu’à un rayon d’environ {r} nm. Les sondes répétées se chevauchent et interfèrent : le contraste de l’image peut être faux de plusieurs dizaines de pour cent. " +
                $"La résolution angulaire n’est qu’un réglage de calcul : à {n} mrad ou moins, le chevauchement disparaît sans changer les conditions." +
                (wide ? $" Le demi-angle de convergence peut être modifié dans l’expérience : avec Cs = {c} mm à cette tension, la sonde est la plus fine vers {o} mrad (défocalisation d’environ {f} nm), et à {al} mrad elle est élargie dans l’expérience aussi. Vérifiez que le demi-angle de convergence correspond à l’expérience." : ""),
            es: $"Las direcciones incidentes están separadas {s} mrad, un paso demasiado grueso para esta sonda. Por este paso, la sonda calculada se repite cada {p} nm, " +
                $"pero la aberración esférica, el desenfoque y el espesor de la muestra la ensanchan hasta un radio de unos {r} nm. Las sondas repetidas se solapan e interfieren, y el contraste de la imagen puede errar hasta en decenas de por ciento. " +
                $"La resolución angular es solo un ajuste del cálculo: con {n} mrad o menos desaparece el solapamiento sin cambiar las condiciones." +
                (wide ? $" El semiángulo de convergencia se puede cambiar en el experimento: con Cs = {c} mm a este voltaje, la sonda es más fina hacia {o} mrad (desenfoque de unos {f} nm), y a {al} mrad también se ensancha en el experimento. Compruebe que el semiángulo de convergencia coincide con el del experimento." : ""),
            pt: $"As direções incidentes estão separadas por {s} mrad, um passo grosseiro demais para esta sonda. Por causa desse passo, a sonda calculada se repete a cada {p} nm, " +
                $"mas a aberração esférica, a desfocagem e a espessura da amostra a alargam até um raio de cerca de {r} nm. As sondas repetidas se sobrepõem e interferem, e o contraste da imagem pode errar em até dezenas de por cento. " +
                $"A resolução angular é apenas um ajuste do cálculo: com {n} mrad ou menos, a sobreposição desaparece sem mudar as condições." +
                (wide ? $" O semiângulo de convergência pode ser alterado no experimento: com Cs = {c} mm nesta tensão, a sonda é mais fina perto de {o} mrad (desfocagem de cerca de {f} nm), e a {al} mrad ela também se alarga no experimento. Verifique se o semiângulo de convergência corresponde ao do experimento." : ""),
            it: $"Le direzioni incidenti distano {s} mrad, un passo troppo grossolano per questa sonda. A causa di questo passo, la sonda calcolata si ripete ogni {p} nm, " +
                $"mentre l’aberrazione sferica, la defocalizzazione e lo spessore del campione la allargano fino a un raggio di circa {r} nm. Le sonde ripetute si sovrappongono e interferiscono, e il contrasto dell’immagine può essere errato fino a decine di punti percentuali. " +
                $"La risoluzione angolare è solo un’impostazione di calcolo: con {n} mrad o meno la sovrapposizione scompare senza cambiare le condizioni." +
                (wide ? $" Il semiangolo di convergenza si può cambiare nell’esperimento: con Cs = {c} mm a questa tensione la sonda è più fine intorno a {o} mrad (defocalizzazione di circa {f} nm), e a {al} mrad si allarga anche nell’esperimento. Verificare che il semiangolo di convergenza corrisponda all’esperimento." : ""),
            ru: $"Направления падения отстоят друг от друга на {s} мрад — это слишком грубо для этого зонда. Из-за этого шага расчётный зонд повторяется каждые {p} нм, " +
                $"тогда как сферическая аберрация, дефокусировка и толщина образца расширяют зонд до радиуса около {r} нм. Повторённые зонды перекрываются и интерферируют, и контраст изображения может искажаться на десятки процентов. " +
                $"Угловое разрешение — лишь параметр расчёта: при {n} мрад или мельче перекрытие исчезает без изменения условий." +
                (wide ? $" Полуугол сходимости можно изменить в эксперименте: при Cs = {c} мм и этом напряжении зонд самый тонкий около {o} мрад (дефокусировка около {f} нм), а при {al} мрад он уширен и в эксперименте. Проверьте, что полуугол сходимости соответствует эксперименту." : ""),
            zhHans: $"入射方向的间隔 ({s} mrad) 对此探针过粗。由于这一间隔，计算中的探针每隔 {p} nm 重复一次，" +
                $"而球差、离焦和样品厚度使探针扩展到半径约 {r} nm。重复的探针相互重叠并干涉，图像衬度最多可能偏差数十个百分点。" +
                $"角分辨率只是计算设置：设为 {n} mrad 或更细，即可在不改变条件的情况下消除重叠。" +
                (wide ? $"会聚半角可以在实验中改变：在此电压下 Cs = {c} mm 时，探针在约 {o} mrad（离焦约 {f} nm）时最细，而在 {al} mrad 时实验中的探针同样会展宽。请确认会聚半角与实验一致。" : ""),
            zhHant: $"入射方向的間隔 ({s} mrad) 對此探針過粗。由於這一間隔，計算中的探針每隔 {p} nm 重複一次，" +
                $"而球面像差、離焦與樣品厚度使探針擴展到半徑約 {r} nm。重複的探針互相重疊並干涉，影像對比最多可能偏差數十個百分點。" +
                $"角解析度只是計算設定：設為 {n} mrad 或更細，即可在不改變條件的情況下消除重疊。" +
                (wide ? $"會聚半角可以在實驗中改變：在此電壓下 Cs = {c} mm 時，探針在約 {o} mrad（離焦約 {f} nm）時最細，而在 {al} mrad 時實驗中的探針同樣會展寬。請確認會聚半角與實驗一致。" : ""),
            ko: $"입사 방향의 간격({s} mrad)이 이 프로브에 비해 너무 거칩니다. 이 간격 때문에 계산상의 프로브가 {p} nm마다 반복되지만, " +
                $"구면수차·디포커스·시료 두께 때문에 프로브는 반지름 약 {r} nm까지 퍼집니다. 반복된 프로브가 서로 겹쳐 간섭하므로 상의 콘트라스트가 최대 수십 % 틀릴 수 있습니다. " +
                $"각분해능은 계산 설정일 뿐이므로 {n} mrad 이하로 하면 조건을 바꾸지 않고 겹침을 없앨 수 있습니다." +
                (wide ? $" 수렴 반각은 실험에서 바꿀 수 있습니다. 이 가속 전압에서 Cs = {c} mm이면 프로브는 약 {o} mrad(디포커스 약 {f} nm)에서 가장 가늘고, {al} mrad에서는 실험에서도 프로브가 넓어집니다. 수렴 반각이 실험과 맞는지 확인하세요." : ""));
    }
    #endregion
    public string BasisText => Layers?.ShortText ?? Coset?.ShortText ?? Basis?.ShortText ?? ""; // 261221Ch 追加 // 261225Cl 変更: Layers を追加
    public string BasisDetail => Layers?.DetailText ?? Coset?.DetailText ?? Basis?.DetailText ?? ""; // 261221Ch 追加 // 261225Cl 変更: Layers を追加
    public StemTdsKernel? TdsKernel => Coset is { HasTds: true } shared ? shared.TdsKernel : Basis?.TdsKernel; // 261221Ch 追加

    public long RunId { get; init; }
    public System.Drawing.Size Size { get; init; }
    public double Resolution { get; init; }
    public double[] Thicknesses { get; init; } = null!;
    public double[] Defocusses { get; init; } = null!;
    public Matrix3D Rotation { get; init; } = null!;
    public StemImageStack ImageEla { get; init; } = null!;
    public StemImageStack ImageTDS { get; init; } = null!;
    public StemImageStack ImageBoth { get; init; } = null!;
    /// <summary>EDX 信号 (要求順を保持。EDX off の run では空配列、null にはならない)</summary>
    public StemSignalMap[] EdxSignals { get; init; } = null!;
    /// <summary>EDX の q 次元に対応する combined hkl (全チャネル共通。EDX off と、行列共有の方法 (261220Cl) では空配列)</summary>
    public (int H, int K, int L)[] QIndices { get; init; } = null!;
    /// <summary>各 q のエントリ数 (aperture 重なりで有効だった方向数。0 = 未計算。EDX off と、行列共有の方法 (261220Cl) では空配列)</summary>
    public int[] QEntryCounts { get; init; } = null!;

    /// <summary>260802Cl 追加: 参照像 (弾性・TDS) の数値品質。設計書 §3.4 の規律を EDX 以外にも広げた際の実測値。
    /// 像 I(r) は実数なので I(−q)=I(q)* が厳密に成り立つべきで、破れは方向グリッド上の bilinear 補間による
    /// O(h²) の数値誤差にすぎない。**大きいほど角度分解能 (probe division) が粗い**ことを意味する。
    /// EDX と違い run は止めない (欠陥ではなくユーザーの設定なので、報告して判断に委ねる)。</summary>
    public StemReferenceQuality ReferenceQuality { get; init; } = null!;

    /// <summary>261207Cl 追加 (B1 の STEM): プローブの伝播に使った吸収の形の説明。空 = 従来の吸収 (異方性の原子が無いか、Tensor を選んでいない)</summary>
    public string AbsorptionDetail { get; init; } = "";

    /// <summary>261209Cl 追加 (Q2): 像の規格化に使った N₀ = q=(0,0,0) の有効なエントリの数 (絞りの中で、4 近傍の補間がそろう入射方向の数)。
    /// ImageEla・ImageTDS・ImageBoth は Σ / N₀ = 入射電子 1 個あたりの検出確率 (全面の検出器・厚さ 0 で 1)。
    /// 261209 より前の版は N₀ でなく (div/2)² (&lt; N₀) で割っていたので、同じビームが検出器に入るなら旧版の値は新しい値の N₀/(div/2)² 倍
    /// (div32: 688/256 ≈ 2.69、div48: 1568/576 ≈ 2.72) だけ大きい。
    /// 261222Cl 追記: 入射方向別でも、晶帯軸の入射で逆格子にそろえた格子を使ったとき (段階 3 の ③) は、重みが 0 でない方向 (レンズの重みでは円の縁をまたぐセルも含む) の数。
    /// 像はこの数ではなく、q=0 の組の重み (セルのうち円の中の面積の割合) の和で割る</summary>
    public int IncidentDirectionCount { get; init; }

    /// <summary>261222Cl 追加: 使った入射方向の格子 (数と、逆格子にそろえた格子か正方格子か) の 1 行</summary>
    public string DirectionGrid { get; init; } = "";

    /// <summary>261222Cl 追加: 逆格子にそろえた入射方向の格子を使ったか (行列共有の方法では常に true)。true なら、入射方向の間の補間は無い。false = 正方の格子 (K+q の振幅を補間する)</summary>
    public bool LatticeAligned { get; init; }

    /// <summary>261222Cl 追加: 像を割った数 (入射電子 1 個あたりにする規格化)。正方格子では <see cref="IncidentDirectionCount"/> と同じ。
    /// 晶帯軸で逆格子にそろえた格子では q=0 の組のレンズの重み (セルのうち収束の円の中の面積の割合) の和で、方向の数より小さい。
    /// EDX の生の <see cref="StemSignalMap.Iq"/> の q=0 をこれで割ると、入射電子 1 個あたりの電離の確率になる</summary>
    public double IncidentWeight { get; init; }

    /// <summary>261218Cl 追加: 真空 (厚さ 0) で検出器に入る入射電子の割合。像と同じ離散化 (N₀ 個の入射方向のうち、方向そのものが検出器 [inner, outer) に入る数 / N₀)。
    /// 261222Cl 追記: 逆格子にそろえた格子 (2 つの方法とも) では、検出器の縁も面積で数えるので、方向の数の比ではなく、収束の円のうち検出器に入る面積の割合になる。
    /// BF・ABF の像を真空の基準で割るのに使う。環状の検出器が収束の円盤の外なら 0。</summary>
    public double VacuumFraction { get; init; }

    /// <summary>261218Cl 追加: VacuumFraction の分子 (N₀ 個の入射方向のうち、方向そのものが検出器に入る数)。0 なら真空で検出器に入る直進波が格子に無い
    /// 261222Cl 追記: 逆格子にそろえた格子では、代表する範囲 (セル) が検出器にかかる方向の数で、VacuumFraction の分子ではない。どの格子でも、0 になるのは VacuumFraction が 0 のときだけ</summary>
    public int VacuumDirectionCount { get; init; }

    /// <summary>261218Cl 追加: 負の画素を 0 にする直前 (光源のぼかしの後) の像ごとの診断 (厚さ × 焦点 × 弾性・TDS)</summary>
    public StemClampStats[] ClampStats { get; init; } = [];
    /// <summary>261220Cl 追加 (codex2 a31 §1-1): 成分 (弾性か TDS) の、知らせる大きさの負の値のうち最も深いもの。無ければ null</summary>
    public StemClampStats? WorstNegative(bool tds) => ClampStats.Where(c => c.Tds == tds && c.Significant).MaxBy(c => c.RelativeDepth);
    /// <summary>261220Cl 追加: 物理的にありえない値についての注意 (英語の文)。画面の状態の欄のツールチップとマクロの BasisSummary に出す。無ければ空</summary>
    // public string[] NegativeNotes => [.. new[] { false, true }.Select(WorstNegative).OfType<StemClampStats>().Select(c => …)]; // 261220Cl 変更前
    public string[] NegativeNotes => [.. (((string Part, StemClampStats? Stats)[])[("elastic", WorstNegative(false)), ("TDS", WorstNegative(true)), .. (EdxSignals ?? []).Select(s => ($"{s.Channel.ShortLabel} EDX", s.WorstNegative))])
        .Where(x => x.Stats != null).Select(x => (x.Part, c: x.Stats!)).Select(x => FormattableString.Invariant(
        $"Negative {x.Part} intensities, which are physically impossible, were set to 0. The largest negative value relative to the peak (thickness {Thicknesses[x.c.ThicknessIndex]:g6} nm, defocus {Defocusses[x.c.DefocusIndex] + 0.0:g6} nm): down to {x.c.MinBeforeClamp:g3} against a largest pixel of {x.c.MaxBeforeClamp:g3}, {x.c.NegativeFraction * 100:0.#} % of the pixels; setting them to 0 raised the mean from {x.c.Mean - x.c.MeanIncrement:g3} to {x.c.Mean:g3}. Treat the {x.Part} part with caution."))];

    /// <summary>261210Cl 追加 (作者の判断 (1)、12-10): この run で使ったビームの基底の要約 (本数・HOLZ の層ごとの内訳・検出の環へ届く弾性のビーム・選び方・TDS の核)
    /// 261219Cl 変更: 行列共有の方法では null (<see cref="Coset"/> を見る)</summary>
    // public StemBasisSummary Basis { get; init; } = null!; // 261219Cl 変更前
    public StemBasisSummary? Basis { get; init; }

    /// <summary>261219Cl 追加: 実際に使った方法 (Coset か Conventional)</summary>
    public StemMethod Method { get; init; } = StemMethod.Conventional;

    /// <summary>261219Cl 追加: Auto が入射方向別の方法を選んだ理由 (英語)。Auto でないか、行列共有の方法で計算したときは空</summary>
    public string MethodReason { get; init; } = "";

    /// <summary>261219Cl 追加: <see cref="MethodReason"/> の符号 (画面と MCP が自分の言葉で言うため)</summary>
    public StemCosetObstacle MethodObstacle { get; init; }

    /// <summary>261219Cl 追加: 行列共有の方法の条件と診断 (入射方向別の方法では null)</summary>
    public StemCosetSummary? Coset { get; init; }

    /// <summary>261210Cl 追加 (codex2 第 11 回 §2): プローブの伝播で使った晶帯軸の対称と、固有値の問題を解いた代表の方向の数
    /// (例 "symmetry 2 4 4^3 m(x) m(y) m(x=y) m(x=-y): 60 of 448 directions solved")。使わなければ空</summary>
    public string SymmetryDetail { get; init; } = "";

    /// <summary>261210Cl 追加 (試験と診断用): TDS のエントリのある q の数、面内の成分が同じ q (HOLZ の層だけが違う q) をまとめた後の行列積の単位の数
    /// (まとめなければ同じ値)、そのうち晶帯軸の対称で写さずに実際に計算した単位の数 (写さなければ GroupCount と同じ)</summary>
    internal (int QCount, int GroupCount, int SolvedCount) TdsLayerGroups { get; init; }

    /// <summary>261210Cl 追加 (試験と診断用): TDS の単位を写すのに使った晶帯軸の対称の操作 (選別に通ったもの) と、たどった辺のうち U の照合に落ちて直接計算に戻した数</summary>
    internal string TdsOrbitDetail { get; init; } = "";

    /// <summary>261210Cl 追加 (試験と診断用): TDS の単位の中のエントリを、単位を自分自身へ写す対称の操作で軌道に畳んだ単位の数と、
    /// 計算した単位の行列積の列 (エントリ) の数の和の前後 (畳まなければ Units = 0・Before = After = 0)</summary>
    internal (int Units, long Before, long After) TdsFold { get; init; }

    /// <summary>261210Cl 追加 (試験と診断用): 像に使わないので固有値の問題を解かなかった方向の数 (対称を使うときは代表の数。省かなければ 0)</summary>
    internal int SkippedDirections { get; init; }

    /// <summary>261210Cl 追加 (試験と診断用): TDS の単位の和から対称消滅で外した層の数と、全員が消えて計算しなかった単位の数 (外さなければ (0, 0))</summary>
    internal (int Layers, int Units) TdsExtinct { get; init; }

    /// <summary>261210Cl 追加 (作者の判断 12-10「予算内なら速い方」): TDS の経路 (全スライスの透過係数を持つ q-major か、スライスごとに作り直す slice-major か) と選んだ理由
    /// (例 "all-slice (q-major): estimate 1806 MB all-slice, 352 MB slice-major; budget 17.1 GB (total 68.4, free 36.2, reserve 10.3)")。像は経路によらず丸めの範囲で同じ</summary>
    public string PathDetail { get; init; } = "";

    /// <summary>261212Cl 追加 (束 S1.4): この像を計算した条件 (受理した時点) と、実際に使ったもの。TIFF の説明・状態の欄・マクロ RunInfo() に出す</summary>
    public RunInfo Run { get; init; } = null!;
}

/// <summary>261210Cl 追加 (作者の判断 (3)、12-10): STEM の TDS の検出器の核。
/// <para>Local = 局所の形 (既定)。U'(q + g_i − g_j) を合成の指数で引く。261222Cl 追記: 異方性の原子変位を持つ結晶では、席ごとの変位テンソルで作る (BetheMethod.StemLocalTensorKernel.cs)。
/// Midpoint は、異方性の結晶でも反射の方向の B のまま</para>
/// <para>Midpoint = 非局所の形 F(g_i + q/2, g_j − q/2) (実験的)。入射の方向を重なりの平均 (K ≈ −q/2) とみなし、ビーム対の平均の運動量 (g_i + g_j)/2 の分だけ
/// 検出器の環をずらして積分する。深い層の高角の TDS の生成は物理に近づくが、ReciPro には生成の後の再分配が無いので、40–85 mrad 付近の出口の像は
/// かえって離れることがある。核は検出器の節点の行列積でまとめて作るので、時間は局所とほぼ同じ (Si [001]・N600・div 24・8 スレッドの全体で +3 %。
/// 要素ごとに積分した最初の版は局所の 5.4 倍だった)。研究の写しでの名前は環境変数 RECIPRO_STEM_TDS_NONLOCAL=1</para>
/// <para>Momentum (261219Cl 追加) = 出口の横の波数 p と p′ の両方に依る、近似なしの形 (Einstein 模型の 1 回の熱散漫散乱)。行列共有の方法 (<see cref="StemMethod.Coset"/>) だけで使え、その既定。
/// 局所の形では負になる BF の TDS が正になり、凍結フォノンとの像の形の差も 3〜4 % から 2〜2.5 % に減る (Si [001]・200 kV・40 nm・26–170 mrad)</para></summary>
// public enum StemTdsKernel { Local, Midpoint } // 261219Cl 変更前
public enum StemTdsKernel { Local, Midpoint, Momentum }

/// <summary>261219Cl 追加: STEM の弾性と TDS の計算の方法。
/// <para>Conventional = 入射の方向ごとに固有値の問題を解き、K+q の振幅を正方の格子から補間する、261219 より前からの方法。どの向きの結晶でも使える。
/// 方向ごとに基底の打ち切りが違うことと補間のために、厚い試料や低角の検出器で強度が数 % 以上ずれることがある。
/// 261222Cl 追記 (段階 3 の ③): 試料表面に垂直な晶帯軸の入射で、どのビームの投影も逆格子にそろえた方向の格子 (<see cref="StemDirectionGrid"/>) に乗るときは、
/// その格子で解き、K+q を補間せずに格子点から読む (I(−q) = I(q)* が丸めの範囲で成り立つ)。組 (K, K+q) には、K のセルのうち両方が収束の円に入る面積の割合を重みに掛ける (レンズの重み)。</para>
/// <para>Coset = 逆格子にそろえた入射方向の格子を使い、逆格子でつながる方向の組 (剰余類) ごとに 1 つの散乱行列を解く方法。方向の間の補間が無い。0 次のラウエ帯だけなら弾性の強度の収支は丸めの範囲で合い、HOLZ の層を入れると打ち切りによる残差 (Si [001] で 0.2 % 程度) が残る。
/// 入射が晶帯軸に平行なときだけ使える (<see cref="BetheMethod"/> の BetheMethod.StemCoset.cs の冒頭)。EDX はどちらの方法でも計算できる (261220Cl)。</para>
/// <para>画面・マクロ・MCP での名前 (作者の判断 12-19): Coset = 行列共有 / Shared matrix ('shared_matrix')、Conventional = 入射方向別 / Per direction ('per_direction')。</para>
/// <para>Auto = Coset が使える条件なら Coset、そうでなければ Conventional (理由を <see cref="StemSimulationResult.MethodReason"/> に残す)</para>
/// <para>261225Cl 変更 (作者の決定 12-25): Coset の中身を、結晶を原子の層の積み重ねとして解く計算 (<see cref="StemMultislice"/>・<see cref="StemLadder"/>) に入れ替えた。入射の方向を選ばず、Auto が Conventional になるのは、
/// その方法だけの設定 (解法・HOLZ の基底・TDS の核・EDX の Fourier 係数) か、試料の表面の向きが指定されたときだけ。上の説明 (構造行列) は、試験の比較用に残した <see cref="StemCalculationOptions.StructureMatrix"/> のもの</para></summary>
public enum StemMethod { Auto, Coset, Conventional }

/// <summary>261219Cl 追加: 行列共有の方法が使えない理由。NotZoneAxis = 入射が (指数の低い) 晶帯軸に平行でない、HolzOffGrid = HOLZ の投影を入射方向の格子に乗せられない、
/// ConventionalSettings = 入射方向別の方法だけの設定 (解法・HOLZ の基底・中点の核) が指定された、TooManyBeams = 行列が大きすぎる (Auto のときだけ)</summary>
public enum StemCosetObstacle { None, NoNativeLibrary, ConventionalSettings, NonLocalAbsorption, TiltedSurface, AnisotropicDisplacement, UnknownAngularStep, NotZoneAxis, HolzOffGrid, LowVoltage, TooManyBeams, Memory }

/// <summary>261219Cl 追加: <see cref="BetheMethod.ForecastStemMethod"/> の答え。Matrices (解く行列の個数。対称で省く前なので上限)・Dimension (1 つの行列の次元 = ビームの数の見積もり)・ElasticMaxAngle (弾性の像に入る散乱角の上限、rad) は行列共有の方法のときだけ</summary>
public sealed record StemMethodForecast(StemMethod Method, StemCosetObstacle Obstacle, string Reason, int Matrices, int Dimension, double ElasticMaxAngle)
{
    /// <summary>入れる HOLZ の層の数 (自動なら、選んだ数)</summary>
    public int HolzLayers { get; init; }
    /// <summary>自動で、第 1 ラウエ帯が像に効きうるのに入れられない理由 (無ければ None)</summary>
    public StemCosetObstacle HolzObstacle { get; init; }
    /// <summary>261222Cl 追加: 逆格子にそろえた入射方向の格子を使うか (行列共有の方法では常に true)。入射方向別の方法では、HOLZ も格子に乗って必ず使えるときだけ true</summary>
    public bool LatticeAligned { get; init; }
    /// <summary>収束の円に入る入射方向の数と、その刻み (rad)。261222Cl 追記: LatticeAligned のときだけ</summary>
    public int IncidentCount { get; init; }
    /// <summary>261225Cl 追加: 行列共有で計算するときの、原子の層の取り方。入射方向別では null</summary>
    public StemLayerSummary? Layers { get; init; }
    public double AngularStep { get; init; }
}

/// <summary>261219Cl 追加: <see cref="BetheMethod.RunSTEM"/> の計算の方法の指定。既定は Auto (RunSTEM に何も渡さない null は Conventional)。
/// 下の PMax・HolzLayers は行列共有の方法だけのもので、Auto が Conventional を選んだときは使わない (261222Cl 変更: AngularStep は入射方向別の方法でも使う)</summary>
public sealed record StemCalculationOptions
{
    /// <summary>261220Cl 追加: <see cref="HolzLayers"/> に指定できる上限。自動もこれを超えない</summary>
    internal const int MaxHolzLayers = 8; // 261225Cl 変更: 旧 public (以前の行列共有だけ)

    public StemMethod Method { get; init; } = StemMethod.Auto;
    /// <summary>261225Cl 追加: 行列共有を、構造行列を使う以前の計算で行うか (試験の比較用。<see cref="PMax"/> と <see cref="HolzLayers"/> は、このときだけ使う)</summary>
    internal bool StructureMatrix { get; init; }
    /// <summary>261225Cl 追加: 層ごとの計算の進め方 (試験用)。null なら製品の設定 (<see cref="AngularStep"/> が 0 なら粗い方向で解いて補間し、正の値なら、その刻みのすべての方向を解く)</summary>
    internal StemMultisliceOptions? How { get; init; }
    /// <summary>逆格子にそろえた格子の、入射方向の刻みの上限 (rad)。0 なら自動 (261225Cl 追加。行列共有だけ: レンズの積分の刻みをプローブの広がりから決め、結晶は粗い方向だけで解いて補間する。入射方向別では NaN と同じ)。NaN なら RunSTEM に渡した方向の格子の刻み。261222Cl 変更: 入射方向別の方法でも、そろえた格子を使うときはこの値 (HOLZ を格子に乗せる細分の繰り上げは 2 つの方法で違うので、実際の刻みは同じとは限らない)</summary>
    public double AngularStep { get; init; } = double.NaN;
    /// <summary>行列共有の方法の基底の半径 (出口の横の波数 p、nm⁻¹)。NaN なら max(30, sin α / λ + 20)、STEM-EDX も求めるときは、B の最小が 0.3 Å² 以上なら 10、それより小さければ 20、熱振動の無い原子があれば 30 広い (メモリや大きさの都合で狭めることがある)。熱振動が弱く第 1 ラウエ帯の輪が効くときは輪の 1.25 倍まで自動で広げる</summary>
    internal double PMax { get; init; } = double.NaN; // 261225Cl 変更: 旧 public (以前の行列共有だけ)
    /// <summary>行列共有の方法で入れる HOLZ の層 (|l| ≤ HolzLayers)。0 = 投影ポテンシャル、1 = 第 1 ラウエ帯まで。
    /// null (既定) = 自動: 熱振動が弱く第 1 ラウエ帯の輪が像に効くときだけ 1、ほかは 0 (室温の結晶の多くは 0 で、BF〜LAADF の差は 1 % 以内、80–250 mrad は 0〜5 % 高い)。
    /// 層を 3〜4 まで増やした像との差は、c = 1.3 nm のコランダムと 1.4 nm の赤鉄鉱の [001] でも、平均 0.5 % 以下 (80–250 mrad は 1.3 % 以下)・画素 1 % 以下</summary>
    internal int? HolzLayers { get; init; } // 261225Cl 変更: 旧 public (以前の行列共有だけ)
}

/// <summary>261225Cl 追加: 行列共有の計算での、原子の層の取り方と、解いた入射の方向 (<see cref="StemMethodForecast.Layers"/>・<see cref="StemSimulationResult.Layers"/>)。
/// 結晶を格子面 <paramref name="Plane"/> に平行な原子の層に分ける。並進で重なる原子の列は平均するので (<see cref="StemMultisliceOptions.AverageColumns"/>)、像は面の選び方によらない。試料の 2 つの表面はビームに垂直とみなし、デフォーカスは、ビームの入る側の表面から測る。面は、画面・マクロ・MCP には出さない (作者の決定 12-25)</summary>
/// <param name="Plane">層に平行な格子面 (hkl)。ビームの来る側 (入射側の表面の外) を向く、公約数の無い指数</param>
/// <param name="Tilt">面の法線とビームの角 (rad)</param>
/// <param name="Period">層の並びの周期 (nm)</param>
/// <param name="Count">1 周期の中の層の数</param>
/// <param name="Limited">熱振動を上限 (B = 20 Å²) に抑えて計算する原子の名前ともとの B (英語の一覧)。無ければ空</param>
public sealed record StemLayerSummary((int H, int K, int L) Plane, double Tilt, double Period, int Count, string Limited)
{
    /// <summary>結晶の中の波を解いた入射の方向の数 (対称で移り合うものも含む) と、その間隔 (rad)。計算の前は 0 と NaN</summary>
    public int SolvedDirections { get; init; }
    public double SolvedStep { get; init; } = double.NaN;
    /// <summary>解いた方向の間を補間し、レンズの位相を細かい刻みで積分したか。false なら、方向の格子の点をすべて解いた</summary>
    public bool Interpolated { get; init; }

    /// <summary>短い説明と詳しい説明 (英語。状態の欄・マクロ・MCP で共通)</summary>
    public string ShortText => FormattableString.Invariant($"Shared matrix") + (SolvedDirections > 0 ? FormattableString.Invariant($": {SolvedDirections} incident directions solved") : "");
    public string DetailText => FormattableString.Invariant($"Shared-matrix method. The crystal is a stack of layers of atoms, {Count} layers in each {Period:0.####} nm. The defocus is measured from the entrance surface.")
        + (SolvedDirections > 0 ? FormattableString.Invariant($" The waves in the crystal were calculated for {SolvedDirections} incident directions ({SolvedStep * 1e3:0.###} mrad apart)") + (Interpolated ? ", and interpolated between them." : ".") : "")
        + (Limited == "" ? "" : $" Thermal vibration was limited to B = 20 A2 for: {Limited}.");
}

/// <summary>261219Cl 追加: 行列共有の方法で計算した STEM の条件と診断 (<see cref="StemSimulationResult.Coset"/>)</summary>
/// <param name="TdsKernel">TDS の検出器の核 (Momentum か Local)</param>
/// <param name="HasTds">TDS を計算したか (熱振動のある原子が無ければ false)</param>
/// <param name="HolzLayers">波の HOLZ の層の上限 L。層の間の結合も |Δl| ≤ L</param>
/// <param name="TdsMaxFrequency">TDS の深さの周波数 f (層の差 + 核の層) の上限</param>
/// <param name="PMax">基底の半径 (nm⁻¹)</param>
/// <param name="ElasticMaxAngle">弾性の像に入る散乱角の上限 (rad) = asin(PMax λ)</param>
/// <param name="SolvedCosets">計算した剰余類の数 (残りは晶帯軸の対称で写した)</param>
/// <param name="SymmetryOrder">使った対称の操作の数 (恒等を含む)</param>
/// <param name="EigenCount">波を伝播した行列の数 (261219Cl: 行列は作らず、固有分解もしない。名前は以前のまま)</param>
/// <param name="MatrixMin">行列の次元の最小</param>
/// <param name="StatesKept">TDS の和に入れた固有状態の割合 (261219Cl: 固有状態に分けないので常に 1)</param>
/// <param name="AngularStep">入射方向の刻み (rad)</param>
/// <param name="RequestedStep">指定した刻みの上限 (rad)</param>
/// <param name="MissingFolzAngle">像に効くのに基底に入っていない第 1 ラウエ帯の輪の角 (rad)。無ければ NaN</param>
/// <param name="UnitarityError">吸収の無いときの max |A†A − I| (吸収があれば NaN)</param>
/// <param name="Workers">並列の本数</param>
/// <param name="EigenSeconds">波の伝播の時間 (剰余類の合計)</param>
/// <param name="Detail">研究用の詳しい 1 行</param>
public sealed record StemCosetSummary(StemTdsKernel TdsKernel, bool HasTds, int HolzLayers, int TdsMaxFrequency, double PMax, double ElasticMaxAngle, double DetectorInner, double DetectorOuter,
    int IncidentCount, int CosetCount, int SolvedCosets, int SymmetryOrder, int EigenCount, int MatrixMin, int MatrixMax, double StatesKept, double AngularStep, double RequestedStep, (int U, int V, int W) Zone, double MissingFolzAngle,
    double UnitarityError, int Workers, double EigenSeconds, double TdsSeconds, double TotalSeconds, string Detail)
{
    /// <summary>HOLZ の層の数を自動で決めたか</summary>
    public bool AutoHolzLayers { get; init; }
    /// <summary>自動で、第 1 ラウエ帯が像に効きうるのに入れられなかった理由 (無ければ None・空)</summary>
    public StemCosetObstacle HolzObstacle { get; init; }
    public string HolzReason { get; init; } = "";
    /// <summary>晶帯軸に沿う入射の、第 1 ラウエ帯の輪の角 (rad)</summary>
    public double FolzAngle { get; init; } = double.NaN;
    // /// <summary>その輪での熱振動の減衰 exp(−B p²/2) の見積もり (B は原子の中の最小)。自動はこれが 0.2 以上のとき第 1 ラウエ帯まで入れる</summary> // 261220Cl 変更前
    /// <summary>その輪への散乱の熱振動の減衰 exp(−B|G|²/2) の見積もり (B は原子の中の最小。異方性の席は変位テンソルで exp(−GᵀBG/2)。輪の方位で平均し、晶帯軸に沿う入射と収束の円の端の入射の大きいほう)。自動は、これに帯の散乱の強さによる重み (1 以下) を掛けた値が 0.2 以上のとき、その帯まで入れる (BetheMethod.FirstLaueZone)</summary>
    public double FolzDamping { get; init; } = double.NaN;
    /// <summary>261220Cl 追加: 同時に計算した組 (1 つの行列を共有する入射方向のまとまり) の数の上限。空きメモリで決まる</summary>
    public int GroupsAtOnce { get; init; } = 1;
    /// <summary>261220Cl 追加 (codex2 a31 §1-2): 像に効く最初のラウエ帯の番号 (<see cref="FolzAngle"/>・<see cref="MissingFolzAngle"/> はこの帯の輪)。ふつうは 1。
    /// ビームの方向に同じ構造を n 回くり返した単位胞 (スーパーセル) では多くの場合 n (経験的な目安で決める)</summary>
    public int FirstLaueZone { get; init; } = 1;
    /// <summary>261220Cl 追加 (codex2 a31 §1-1): HOLZ の層の数が有限のために、弾性の波の全体の強度が入射の強度からずれた割合の最大 (計算したすべての入射方向と厚さ)。異常を見つける目印で、像の精度の見積もりではない。熱振動があるとき (吸収で減る) は、入射を超えた分だけ</summary>
    public double FluxError { get; init; }

    /// <summary>検出器が、弾性の像に入る角の外まで広がっているか (外側の弾性は像に入っていない)</summary>
    public bool ElasticTruncated => DetectorOuter > ElasticMaxAngle * (1 + 1e-9);

    /// <summary>第 1 ラウエ帯の環の一部が基底に入っているか (出口の波数は環の半径以上なので、晶帯軸に沿う入射の環の角が上限より外なら、環は全く入らない)</summary>
    // public bool FolzPartlyIncluded => HolzLayers > 0 && FolzAngle <= ElasticMaxAngle; // 261220Cl 変更前
    public bool FolzPartlyIncluded => HolzLayers >= FirstLaueZone && FolzAngle <= ElasticMaxAngle; // 261220Cl 変更 (codex2 a34 A-4): 輪の帯の手前の層までしか入れていなければ、輪は全く入らない

    /// <summary>261220Cl 追加: <see cref="FluxError"/> が知らせる大きさ (0.5 % より大きい) か。静止格子の [001]・200 kV・α 10 mrad・0〜5 mrad・10〜100 nm の実測で、1 層の全強度のずれと、3 層にしたときの像の平均の変化は、
    /// Si 0.01 % と 0.3 %、GaAs 0.1 % と 1 %、SrTiO₃ 0.5 % と 4 %、Au 0.9 % と 7 %。熱振動があるときの FluxError は入射を超えた分だけなので、小さくても層が足りるとは限らない</summary>
    public bool FluxNotable => FluxError > 0.005;
    private string RingName => FirstLaueZone == 1 ? "The first-order Laue zone ring" : FormattableString.Invariant($"The ring of Laue zone {FirstLaueZone} (the lower ones are nearly absent)"); // 261220Cl 追加

    private string LayerText => HolzLayers == 0 ? "zero-order Laue zone only" : HolzLayers == 1 ? "Laue zones up to the first" : $"Laue zones up to order {HolzLayers.ToString(CultureInfo.InvariantCulture)}";

    /// <summary>状態の欄の短い句 (英語)。例: "Shared matrix: 85 matrices, dimension up to 314" (次元 = 1 つの行列に入るビームの数)</summary>
    public string ShortText => FormattableString.Invariant($"Shared matrix: {EigenCount} matrices, dimension up to {MatrixMax}") + (TdsKernelNotDefault == "" ? "" : ", " + TdsKernelNotDefault);

    /// <summary>弾性の像に入っていない散乱の注意 (英語の文)。無ければ空</summary>
    public string[] Notes => [.. new[]
    {
        ElasticTruncated ? FormattableString.Invariant($"Elastic scattering is included up to {ElasticMaxAngle * 1e3:f0} mrad; the detector reaches {DetectorOuter * 1e3:f0} mrad{(HasTds ? " (thermal diffuse scattering is included over the whole detector)" : "")}.") : "",
        double.IsNaN(MissingFolzAngle) ? "" : FormattableString.Invariant($"{RingName} {(FolzPartlyIncluded ? "extends to" : "at")} {MissingFolzAngle * 1e3:f0} mrad {(FolzPartlyIncluded ? "and is only partly" : "is not")} included although its estimated thermal damping is weak; low-angle intensities of thick specimens may be several percent too high{(DetectorInner < MissingFolzAngle && MissingFolzAngle < DetectorOuter ? ", and the intensity of this detector, which contains the ring, may be too low" : "")}.") // 261222Cl 変更: 輪を含む検出器
            + (HolzReason == "" ? "" : $" It could not be included: {HolzReason}.")
            // 261220Cl 追加 (codex2 a51 E-1): SrTiO₃ [001]・200 kV・25 mrad・B = 0・20 nm・60 nm⁻¹ で、0 層の Sr-K は 1 層より約 35 % 高い
            + (EdxChannels > 0 ? " EDX intensities can change more when HOLZ reflections are omitted; check the convergence with both the HOLZ layers and the elastic scattering limit." : ""),
        // 261222Cl 追加: 輪が弱いとみなして入れなかったが、輪を含む検出器では無視できないとき (数値は BetheMethod.StemCosetFaintFolz の説明の測定)
        FaintFolzNotable ? FormattableString.Invariant($"{RingName} ({FolzAngle * 1e3:f0} mrad, estimated thermal damping {FolzDamping:g2}) lies within the detector but was treated as weak and is not included. In a test at 200 kV (30 nm), the mean intensity of such a detector was 4 % too low at a damping of 0.1 and 10 % too low at 0.19. To include the ring, set the number of HOLZ layers to {FirstLaueZone} and the elastic scattering limit to {FaintFolzLimit * 1e3:f0} mrad.") : "",
        FluxNotable ? FormattableString.Invariant($"With {HolzLayers} HOLZ layer(s), the total elastic intensity {(HasTds ? "exceeds" : "differs from")} the incident intensity by up to {FluxError * 100:0.0} %, which shows a limitation of the finite HOLZ basis. Compare with more HOLZ layers before using the intensities quantitatively.") : "", // 261220Cl 追加
        // 261220Cl 追加 (codex2 a50): EDX の基底が既定より狭いとき (自動で狭めたときは理由も)・熱振動の無い原子があるとき・入射の方向の周期が長いとき
        !EdxBasisNarrow ? "" : (!RadiusGiven ? FormattableString.Invariant($"For EDX, the basis radius was reduced from {EdxRadius:g4} to {PMax:g4} nm^-1: {EdxReason}.") : FormattableString.Invariant($"The specified basis radius ({PMax:g4} nm^-1) is smaller than the default for EDX ({EdxRadius:g4} nm^-1)."))
            + " The EDX intensities of the inner shells of heavy atoms may be off, in some crystals by more than 10 %.",
        // EdxChannels > 0 && StaticAtoms ? "Some atoms have no thermal vibration (B = 0). The EDX intensities then converge slowly with the basis radius, and those of the inner shells of heavy atoms may be off by several percent. Set the displacement parameters (B) of the atoms for quantitative EDX." : "", // 261220Ch 変更前
        EdxChannels > 0 && StaticAtoms ? "Some atoms have no thermal vibration (B = 0). EDX intensities then converge slowly. In a test on Au [001] (20 nm), the mean Au-L intensity on Auto was 24.5 % higher than with more HOLZ layers and a higher elastic scattering limit. Set the displacement parameters (B) of the atoms for quantitative EDX." : "", // 261220Ch
        EdxChannels > 0 && RigidInPlane ? "Some atoms do not vibrate along one direction perpendicular to the beam (a principal value of the displacement tensor is 0). EDX intensities then converge slowly with the elastic scattering limit and the HOLZ layers. Check the displacement parameters of the atoms for quantitative EDX." : "", // 261222Cl 追加
        EdxChannels > 0 && Period > 1 ? FormattableString.Invariant($"The unit cell repeats every {Period:g3} nm along the beam, and the ionization probability is averaged over this period. The EDX intensity of an element located at only a few heights in the period may differ by about 10 %.") : "",
    }.Where(x => x != "")];

    internal string TdsKernelNotDefault => HasTds && TdsKernel == StemTdsKernel.Local ? "TDS kernel: local" : "";

    /// <summary>計算の条件の記録に書く 1 行</summary>
    internal string SettingsText => FormattableString.Invariant($"shared-matrix method, {LayerText}, basis radius {PMax:g6} nm^-1 (elastic scattering up to {ElasticMaxAngle * 1e3:f0} mrad), angular step {AngularStep * 1e3:g4} mrad, ")
        + (HasTds ? $"TDS kernel {(TdsKernel == StemTdsKernel.Local ? "local" : "momentum-resolved")}" : "no TDS (static lattice)")
        + (EdxChannels == 0 ? "" : FormattableString.Invariant($", EDX: {EdxChannels} channel(s), {EdxKernelText}")); // 261220Cl 追加

    /// <summary>261220Cl 追加: 一緒に計算した STEM-EDX のチャネルの数</summary>
    public int EdxChannels { get; init; }
    /// <summary>261220Cl 追加: STEM-EDX を求めるときの基底の半径の既定 (nm⁻¹。熱振動が弱いほど広い)。メモリの不足や弾性散乱角の上限の指定でこれより狭いとき、<see cref="Notes"/> に注意を出す</summary>
    public double EdxRadius { get; init; }
    /// <summary>261220Cl 追加 (codex2 a50 ②): 自動で、基底の半径を <see cref="EdxRadius"/> より狭めた理由 (狭めていないか、弾性散乱角の上限の指定で狭いときは None・空)</summary>
    public StemCosetObstacle EdxObstacle { get; init; }
    public string EdxReason { get; init; } = "";
    /// <summary>261220Cl 追加 (codex2 a51 A-1): 基底の半径 (弾性散乱角の上限) を指定したか</summary>
    public bool RadiusGiven { get; init; }
    /// <summary>261220Cl 追加 (codex2 a51 A-1): 自動で、EDX の基底を既定より狭めたか</summary>
    public bool EdxBasisReduced => EdxBasisNarrow && !RadiusGiven;
    /// <summary>261220Cl 追加: 熱振動の無い (B = 0 の) 原子があるか</summary>
    public bool StaticAtoms { get; init; }
    /// <summary>261222Cl 追加: 熱振動の無い原子は無いが、面内 (ビームに垂直な面) のどれかの向きに揺れない異方性の席があるか (EDX の収束は、静止した原子と同じように遅い)</summary>
    public bool RigidInPlane { get; init; }
    /// <summary>261220Cl 追加: 入射の方向の、結晶の周期 (nm)。電離の核はこの周期で平均する</summary>
    public double Period { get; init; }
    private bool EdxBasisNarrow => EdxChannels > 0 && PMax < EdxRadius * (1 - 1e-9);
    /// <summary>261220Cl 追加: EDX の基底を既定より狭めた (指定した) ことの短い句。計算の条件の記録 (RunInfo、TIFF) に残す。既定どおりなら空</summary>
    public string EdxBasisNotDefault => !EdxBasisNarrow ? "" : RadiusGiven ? FormattableString.Invariant($"basis radius below the default for EDX ({EdxRadius:g4} nm^-1)")
        : FormattableString.Invariant($"basis radius for EDX reduced from {EdxRadius:g4} to {PMax:g4} nm^-1 ({EdxObstacle switch { StemCosetObstacle.Memory => "memory", StemCosetObstacle.TooManyBeams => "matrix size", StemCosetObstacle.LowVoltage => "low voltage", _ => "HOLZ ring" }})");
    private const string EdxKernelText = "local ionization kernel averaged over one period along the beam";

    /// <summary>261222Cl 追加: 輪が弱いとみなして入れなかったが減衰が 0.1 以上あるときの、輪を入れるのに要る弾性散乱角の上限 (rad)。それ以外は NaN</summary>
    public double FaintFolzLimit { get; init; } = double.NaN;
    /// <summary>261222Cl 追加: 入れなかった弱い輪が検出器の中にあり、その強度が数 % 以上低くなりうるか</summary>
    public bool FaintFolzNotable => !double.IsNaN(FaintFolzLimit) && DetectorInner < FolzAngle && FolzAngle < DetectorOuter;

    /// <summary>ツールチップとマクロの詳しい文 (英語、複数行)</summary>
    public string DetailText => string.Join("\r\n", (string[])
    [
        FormattableString.Invariant($"Shared-matrix method along [{Zone.U} {Zone.V} {Zone.W}]: {IncidentCount} incident directions, angular step {AngularStep * 1e3:g4} mrad"),
        FormattableString.Invariant($"Matrices: {EigenCount}{(SymmetryOrder > 1 ? $" (reduced by {SymmetryOrder.ToString(CultureInfo.InvariantCulture)} symmetry operations)" : "")}, dimension (beams in one matrix) {MatrixMin}-{MatrixMax} (basis radius {PMax:g6} nm^-1 = {ElasticMaxAngle * 1e3:f0} mrad, {LayerText}{(AutoHolzLayers ? ", chosen automatically" : "")})"),
        "Solver: wave propagation with fast Fourier transforms (the matrices are not stored or diagonalized)", // 261219Cl 追加
        // FormattableString.Invariant($"First-order Laue zone ring: {FolzAngle * 1e3:f0} mrad, estimated thermal damping {FolzDamping:g2}"), // 261220Cl 変更前
        FormattableString.Invariant($"{RingName}: {FolzAngle * 1e3:f0} mrad, estimated thermal damping {FolzDamping:g2}"), // 261220Cl 変更
        !HasTds ? "No TDS (static lattice)" : "TDS kernel: " + (TdsKernel == StemTdsKernel.Local ? "local" : "momentum-resolved"),
        .. EdxChannels == 0 ? Array.Empty<string>() : [FormattableString.Invariant($"EDX: {EdxChannels} channel(s), {EdxKernelText}")], // 261220Cl 追加
        .. Notes,
        FormattableString.Invariant($"Time: {TotalSeconds:f1} s ({Workers} threads)"),
    ]);
}

/// <summary>261210Cl 追加: <see cref="StemBasisSummary"/> の 1 つの層。L = 晶帯軸 [uvw] に対する hu + kv + lw (エワルド球の側が正)、
/// MinInPlane・MaxInPlane = 入射に垂直な成分 |g_xy| の範囲 (nm⁻¹)</summary>
public sealed record StemBasisLayer(int L, int Count, double MinInPlane, double MaxInPlane);

/// <summary>261211Cl 追加 (作者の判断 12-11「開示を先に、規則は研究」、decision_holz_ring_261211.md): 検出器の環 [inner, outer) にビームが届きうる最も低い HOLZ の環 (エワルド球の側)。
/// <para>L = 層の番号 (<see cref="StemBasisLayer.L"/> と同じ)。Angle〜AngleMax = 共鳴したビームの出口の角の範囲 (rad、晶帯軸に厳密に沿うとして求める):
/// 傾き K (|K| ≤ k sin α) の入射で共鳴したビームの出口の面内の運動量は √(r² + K²) (r = √(2kH − H²)、H = L/|t|) なので、円錐の中心の r から端の √(r² + (k sin α)²) まで
/// (Si [001]・200 kV・25 mrad で 96〜99 mrad)。この範囲が検出器と重なる最も低い層を出す (公称の角 r が検出器の内角の外でも、端が入れば出す。codex2 の査読 12-11 の 2)。</para>
/// <para>BandBeams = 環の帯のビームの数 = 層 L の格子点のうち、収束角の中のどこかの入射で厳密に励起されるもの (|Q| ≤ 2|g_xy|·k·sin α、近軸の見積もり) で、
/// 弾性の |U| が 0 でないもの。反射の構造因子がすべて 0 の層 (面心の [110] の奇数の層、ダイヤモンド構造の [111] の l=2 など) は飛ばして次の層を見る
/// (運動学的に禁制の反射も多重散乱で強度を持ちうるので、飛ばした層の環が全く出ないとは限らない)。InBasis = そのうち基底に入っている数 (常に正確)。
/// Estimated = 帯の基底の外の格子点が多く (<c>HolzRingUCheckLimit</c> 超)、U を抜き取りで調べて BandBeams を見積もった (表示に「~」)。</para>
/// <para>帯が基底に入っていないと、検出器に入る環の弾性 (と環へ移る分の吸収) を欠く。研究 (results_261209.md (aq)(ar)) で、Si [001]・200 kV・25 mrad・80–200 mrad の規則つき両側は
/// N300〜600 (帯の 0〜7 %) で全体が 3.7〜4.7 % 低く、Au [001] N300 (0 %) は TDS が 2.6〜3.2 % 高かった。帯を基底に入れると 2〜3 倍小さくなる (同じ時間で比べて)</para></summary>
public sealed record StemHolzRing(int L, double Angle, double AngleMax, int BandBeams, int InBasis, bool Estimated);

/// <summary>261210Cl 追加 (作者の判断 (1)、12-10): STEM の計算で使ったビームの基底の要約。
/// <para>層の番号 l は、入射に最も近い指数の小さい晶帯軸 [uvw] (指数 5 以下) に対する hu + kv + lw で、エワルド球の側 (FOLZ の環が出る側) を正にとる。
/// 晶帯軸と認める入射とのずれの角は、軸の周期 |t| と基底の面内の最大 |g_xy| から決める: ずれ × |g_xy|max &lt; 1/(2|t|) (= 基底の端でも層の高さのずれが
/// 層の間隔の半分に満たない)。上限は 1°。指数の高い軸ほど層の間隔が狭いので許容も狭い。指数の上限 5 と合わせて、軸から外した向きを高指数の軸と取り違えない
/// (旧: 指数 12 まで一律 1° で、[001] から 5° 傾けた向きを [0 1 10] とし、l = −7〜8 の層を並べた。許容を狭めるだけでは [0 1 11] (0.19°) が残る。査読 12-10)。
/// 晶帯軸が見つからないとき <see cref="ZoneAxis"/> は null で、<see cref="Layers"/> は空、<see cref="RingHolzBeams"/> は −1。</para>
/// <para>RingBeams = 中心が検出の環 [inner, outer) に入る弾性のビーム (|g_xy| λ を sin の角に読む)。製品の既定の選び (エワルドの殻の窓と |g| の順) は
/// HOLZ を主にエワルド球の側に入れる (層の間隔が窓より狭い晶帯軸では反対の側も入る)。研究 (12-10) で、片側の基底は深い層の高角の TDS の生成を約 2〜3 % 下げると分かった</para>
/// <para>ZoneAxisDeviation = 入射と晶帯軸のずれの角 (rad、軸が無ければ NaN)</para></summary>
// 261210Cl 旧シグネチャ: StemBasisSummary(..., bool HolzBothSides, StemTdsKernel TdsKernel, double WaveLength, double ZoneAxisDeviation = double.NaN)
//  261210Cl 追加: HolzTotalRule = 両側の本数の規則 (閉じた後の総数を N+1 本に、研究 RECIPRO_STEM_HOLZ_TOTAL=1) で選んだか。false の両側は公称の N 本の選びを閉じたもの
// 261211Cl 追加: Convergence = 収束の半角 (rad、NaN なら HOLZ の環を調べていない)、HolzRing = 検出器の中の最も低い HOLZ の環 (無ければ null。<see cref="StemHolzRing"/>)
// 261211Cl 追加 (作者の判断 12-11、decision_holz_ring_261211.md §7): ImportanceRule = 規則つき両側の N+1 本を「同じ物差し」(収束の円で平均した一次の振幅の大きい順、g と −g の組) で選んだか
//  (false の規則つき両側は |g| の小さい順 = 旧の既定)
public sealed record StemBasisSummary(int RequestedBeams, int BeamCount, (int U, int V, int W)? ZoneAxis, StemBasisLayer[] Layers,
    double DetectorInner, double DetectorOuter, int RingBeams, int RingHolzBeams, bool HolzBothSides, StemTdsKernel TdsKernel, double WaveLength,
    double ZoneAxisDeviation = double.NaN, bool HolzTotalRule = false, double Convergence = double.NaN, StemHolzRing? HolzRing = null, bool ImportanceRule = false)
{
    /// <summary>261222Cl 追加: 熱振動のない静止格子か (<see cref="Crystal.IsStaticLattice"/>)。TDS が 0 なので、TDS の核の近似についての注意は出さない</summary>
    public bool StaticLattice { get; init; }

    /// <summary>261211Cl 追加: 帯の大半が基底に入っていないか (帯のビームのうち基底に入る割合が <see cref="HolzRingCoveredFraction"/> 未満)。状態の欄と画面の句はこのときだけ出す</summary>
    public bool HolzRingUndercovered => HolzRing is { } h && h.InBasis < HolzRingCoveredFraction * h.BandBeams;

    /// <summary>261211Cl 追加: 帯が「入っている」とみなす割合 (<see cref="HolzRingUndercovered"/>)。既定の基底 (規則つき両側、|g| の順) は帯を内側 (|g_xy| の小さい側) から採るので、
    /// 割合は N とともに単調に増える。200 kV・25 mrad・80–200 mrad・厚さ 20–80 nm の較正 (results_261209.md (ar)、物差しは旧の両側 N1000): Si [001] (帯 352 本) は帯の 0〜7 % (N300〜600) で
    /// 全体が 3.7〜4.7 % 低く、26 % (N800) で 1.9 %、52 % (N976) で 0.3〜0.5 %。Au [001] (帯 228 本) は 0 % (N300) で TDS が 2.6〜3.2 % 高く、30 % (N600) で 0.7〜0.9 %。
    /// 割合は本数の目安で、全体の誤差の指標ではない (弱い環は帯が 0 % でも外れが小さい: Si [111] の l=3 は N300 で 0.7 %)</summary>
    public const double HolzRingCoveredFraction = 0.5;

    /// <summary>261211Cl 追加: HOLZ の環の短い句 (英語)。例: "HOLZ ring 96-99 mrad: 24/352 band beams" (見積もりは "~352")。環が無ければ ""</summary>
    public string HolzRingText => HolzRing is { } h
        ? FormattableString.Invariant($"HOLZ ring {HolzRingAngleText}: {h.InBasis}/{(h.Estimated ? "~" : "")}{h.BandBeams} band beams") : "";

    /// <summary>261211Cl 追加: 環の出口の角の範囲 (英語の書式)。例: "96-99 mrad"</summary>
    public string HolzRingAngleText => HolzRing is { } h ? FormattableString.Invariant($"{h.Angle * 1e3:f0}-{h.AngleMax * 1e3:f0} mrad") : "";

    /// <summary>層の内訳の短い形。例: "l=0/1/2: 293/516/192"。晶帯軸が無ければ "off zone axis"。
    /// 数は利用者の言語に依らない書式 (地域の設定によっては負号が U+2212 になるため。査読 12-10)</summary>
    public string LayerText => ZoneAxis is null || Layers.Length == 0 ? "off zone axis"
        : $"l={string.Join("/", Layers.Select(x => x.L.ToString(CultureInfo.InvariantCulture)))}: {string.Join("/", Layers.Select(x => x.Count.ToString(CultureInfo.InvariantCulture)))}";

    /// <summary>状態の欄の短い句 (英語)。例: "Beams: 1001 (l=0/1/2: 293/516/192)"
    /// 261211Cl 変更 (作者の判断 12-11): 既定が規則つき両側になったので、既定と違う基底 (片側・旧の両側) のときだけ句を足す</summary>
    // public string ShortText => $"Beams: {BeamCount} ({LayerText})" + (HolzBothSides ? ", HOLZ both sides" : "") + (TdsKernel == StemTdsKernel.Midpoint ? ", TDS kernel: midpoint" : ""); // 261211Cl 変更前
    // 261211Cl 変更: 検出器の中の HOLZ の環の帯の大半が基底に入っていないときは、その句も足す (作者の判断 12-11「開示を先に」)
    // public string ShortText => $"Beams: {BeamCount} ({LayerText})" + (!HolzBothSides ? ", HOLZ one side" : !HolzTotalRule ? ", HOLZ both sides (all N closed)" : "") // 261211Cl 変更前
    // 261211Cl 変更 (作者の判断 12-11): 既定が同じ物差しの基底になったので、旧の |g| の順のときに句を足す
    //public string ShortText => $"Beams: {BeamCount} ({LayerText})" + (!HolzBothSides ? ", HOLZ one side" : !HolzTotalRule ? ", HOLZ both sides (all N closed)" : !ImportanceRule ? ", |g| order" : "") // 261212Cl 変更前 (3 行)
    //    + (HolzRingUndercovered ? ", " + HolzRingText : "")
    //    + (TdsKernel == StemTdsKernel.Midpoint ? ", TDS kernel: midpoint" : "");
    // 261212Cl 変更 (束 S1.4): 既定と違う選び・核の句を、計算の条件の記録 (RunInfo) と共有する (文は同じ)
    public string ShortText => $"Beams: {BeamCount} ({LayerText})" + (SelectionNotDefault == "" ? "" : ", " + SelectionNotDefault)
        + (HolzRingUndercovered ? ", " + HolzRingText : "")
        + (TdsKernelNotDefault == "" ? "" : ", " + TdsKernelNotDefault);

    /// <summary>261212Cl 追加: 基底の選びが既定 (重要度の順) と違うときの句 (既定なら "")</summary>
    internal string SelectionNotDefault => !HolzBothSides ? "HOLZ one side" : !HolzTotalRule ? "HOLZ both sides (all N closed)" : !ImportanceRule ? "|g| order" : "";
    /// <summary>261212Cl 追加: TDS の核が既定 (Local) と違うときの句 (既定なら "")</summary>
    internal string TdsKernelNotDefault => TdsKernel == StemTdsKernel.Midpoint ? "TDS kernel: midpoint" : "";
    /// <summary>261212Cl 追加: 実際に使った基底の選びと TDS の核 (計算の条件の記録に書く 1 行)</summary>
    internal string SettingsText => $"beam selection {(SelectionNotDefault == "" ? "by importance" : SelectionNotDefault)}, TDS kernel {(TdsKernel == StemTdsKernel.Midpoint ? "midpoint" : "local")}";

    /// <summary>ツールチップとマクロ (STEM.BasisSummary) の詳しい文 (英語、複数行)</summary>
    public string DetailText
    {
        get
        {
            string mrad(double g) => FormattableString.Invariant($"{Math.Asin(Math.Min(1, g * WaveLength)) * 1e3:f0}"); // 数は利用者の言語に依らない書式 (マクロで読む)
            var sb = new StringBuilder();
            sb.Append(FormattableString.Invariant($"Basis: {BeamCount} beams (requested {RequestedBeams})"));
            sb.AppendLine(ZoneAxis is { } z ? FormattableString.Invariant($", zone axis [{z.U} {z.V} {z.W}] ({ZoneAxisDeviation * 180 / Math.PI:f2} deg off)") : ", off zone axis (no layer breakdown)");
            foreach (var x in Layers)
                sb.AppendLine(FormattableString.Invariant($"  l={x.L}: {x.Count} beams, |g_xy| {x.MinInPlane:f1}-{x.MaxInPlane:f1} nm-1 ({mrad(x.MinInPlane)}-{mrad(x.MaxInPlane)} mrad)"));
            sb.Append(FormattableString.Invariant($"Elastic beams centered in the detector ring ({DetectorInner * 1e3:f0}-{DetectorOuter * 1e3:f0} mrad): {RingBeams}"));
            sb.AppendLine(RingHolzBeams >= 0 ? FormattableString.Invariant($" (HOLZ {RingHolzBeams})") : "");
            // 261211Cl 追加 (作者の判断 12-11「開示を先に」): 検出器の中の最も低い HOLZ の環と、その帯が基底に入っている数
            if (ZoneAxis is not null && !double.IsNaN(Convergence))
                sb.AppendLine(HolzRing is { } h
                    ? FormattableString.Invariant($"HOLZ ring reaching the detector: l={h.L} at {HolzRingAngleText} (on the zone axis, center to edge of the probe cone), {h.InBasis} of its {(h.Estimated ? "about " : "")}{h.BandBeams} band beams (|Q| <= 2|g_xy| k sin(alpha)) in the basis")
                        + (HolzRingUndercovered ? " (less than half: few beams of this ring are in the basis; check the result by raising the number of beams)" : "")
                    : "HOLZ ring reaching the detector: none");
            // sb.AppendLine(HolzBothSides // 261210Cl 変更前 (3 行)
            //     ? "Selection: HOLZ both sides (experimental) = the default selection closed under g -> -g"
            //     : "Selection: |g| order in the Ewald-shell window (HOLZ mainly on the Ewald-sphere side)");
            // sb.AppendLine(!HolzBothSides ? "Selection: |g| order in the Ewald-shell window (HOLZ mainly on the Ewald-sphere side)" // 261210Cl 変更: 両側の本数の規則を区別する // 261211Cl 変更前 (3 行)
            //     : HolzTotalRule ? "Selection: HOLZ both sides (experimental) = the candidates closed under g -> -g, smallest |g| shells up to the requested count"
            //     : "Selection: HOLZ both sides (experimental) = the default selection closed under g -> -g");
            // sb.AppendLine(!HolzBothSides ? "Selection: HOLZ one side = |g| order in the Ewald-shell window (HOLZ mainly on the Ewald-sphere side)" // 261211Cl 変更: 既定が規則つき両側に // 261211Cl 変更前 (3 行)
            //     : HolzTotalRule ? "Selection: HOLZ both sides = the candidates closed under g -> -g, smallest |g| shells up to the requested count"
            //     : "Selection: HOLZ both sides (research) = the default selection of N beams closed under g -> -g");
            sb.AppendLine(!HolzBothSides ? "Selection: HOLZ one side = |g| order in the Ewald-shell window (HOLZ mainly on the Ewald-sphere side)" // 261211Cl 変更 (作者の判断 12-11): 同じ物差しの基底を区別する
                : !HolzTotalRule ? "Selection: HOLZ both sides (research) = the default selection of N beams closed under g -> -g"
                : ImportanceRule ? "Selection: importance = g and -g pairs in order of the first-order amplitude <min(1, |U_g|/|Q_g - 2 k sin(alpha) cos(theta) |g_xy||)> averaged over the probe cone, up to the requested count (resonant HOLZ ring and ZOLZ ranked together); the ZOLZ count so chosen is then filled in |g| order (beams with U = 0 skipped)"
                : "Selection: HOLZ both sides, |g| order = the candidates closed under g -> -g, smallest |g| shells up to the requested count");
            sb.Append(TdsKernel == StemTdsKernel.Midpoint ? "TDS kernel: midpoint, non-local (experimental)" : "TDS kernel: local");
            // 261222Cl 追加: 行列共有との差 (10 mrad、10〜40 nm、80〜400 波) は、HAADF 80–250 で Si −3〜−5 %・SrTiO3 −15〜−32 %・ルチル −11〜−32 %・Au −22〜−28 %、LAADF 26–60 で −29〜+40 %
            if (TdsKernel == StemTdsKernel.Local && DetectorInner >= Convergence && !StaticLattice)
                sb.Append(" (dark-field intensities of this method can be off by tens of percent, HAADF usually too low; more beams reduce only part of the error for HAADF, and can even increase it for LAADF. Use the shared-matrix method for absolute intensities if it is available)");
            return sb.ToString();
        }
    }

    /// <summary>ビームの一覧から要約を作る。matB = BaseRotation × Crystal.MatrixInverseTransposed (hkl → 回した直交座標の g)、vecK0 = 入射の波数ベクトル (結晶の中)</summary>
    // 261210Cl 旧シグネチャ: Create(BetheMethod.Beam[] beams, Matrix3D matB, Vector3DBase vecK0, double waveLength, double inner, double outer, int requested, bool holzBothSides, StemTdsKernel kernel)
    // 261211Cl 旧シグネチャ: Create(..., int requested, bool holzBothSides, StemTdsKernel kernel, bool holzTotalRule = false)
    // 261211Cl 旧シグネチャ2: Create(..., bool holzTotalRule = false, double convergence = double.NaN, Func<(int H, int K, int L), Vector3DBase, double> elasticU = null)
    /// <param name="convergence">261211Cl 追加: 収束の半角 (rad)。NaN なら HOLZ の環を調べない</param>
    /// <param name="elasticU">261211Cl 追加: 指数と g のベクトルから弾性の |U_g| を返す (環の層が消えているかを見る。null なら環を調べない)</param>
    internal static StemBasisSummary Create(BetheMethod.Beam[] beams, Matrix3D matB, Vector3DBase vecK0, double waveLength, double inner, double outer,
        int requested, bool holzBothSides, StemTdsKernel kernel, bool holzTotalRule = false,
        double convergence = double.NaN, Func<(int H, int K, int L), Vector3DBase, double>? elasticU = null,
        bool importanceRule = false) // 261211Cl 追加 (作者の判断 12-11): 同じ物差しの基底で選んだか
    {
        var (b11, b12, b13, b21, b22, b23, b31, b32, b33) = matB.Tuple;
        double kLen = vecK0.Length, nX = vecK0.X / kLen, nY = vecK0.Y / kLen, nZ = vecK0.Z / kLen;
        // 晶帯軸: −k̂0 (エワルド球の側) に平行な実格子の方向 t = (matB⁻ᵀ)·[uvw]。[uvw] ∝ matBᵀ·(−k̂0) を小さい整数で近似する
        double dX = -nX, dY = -nY, dZ = -nZ;
        double u = b11 * dX + b21 * dY + b31 * dZ, v = b12 * dX + b22 * dY + b32 * dZ, w = b13 * dX + b23 * dY + b33 * dZ;
        double umax = Math.Max(Math.Abs(u), Math.Max(Math.Abs(v), Math.Abs(w)));
        var (i11, i12, i13, i21, i22, i23, i31, i32, i33) = matB.Inverse().Tuple;
        double gxyMax = 0; // 基底の面内の最大 |g_xy| (晶帯軸の許容の角に使う)
        foreach (var b in beams)
        {
            double gX = b.Vec!.X, gY = b.Vec.Y, gZ = b.Vec.Z, gn = gX * nX + gY * nY + gZ * nZ;
            gxyMax = Math.Max(gxyMax, Math.Sqrt(Math.Max(0, gX * gX + gY * gY + gZ * gZ - gn * gn)));
        }
        (int U, int V, int W)? zone = null;
        double zoneDev = double.NaN, zonePeriod = double.NaN; // 261211Cl 追加: zonePeriod = 軸の周期 |t| (HOLZ の環の層の高さ L/|t|)
        for (int m = 1; m <= 5 && zone is null && umax > 0; m++) // 指数 5 まで (型の説明を参照)
        {
            int cu = (int)Math.Round(m * u / umax), cv = (int)Math.Round(m * v / umax), cw = (int)Math.Round(m * w / umax);
            if (cu == 0 && cv == 0 && cw == 0) continue;
            double tX = i11 * cu + i21 * cv + i31 * cw, tY = i12 * cu + i22 * cv + i32 * cw, tZ = i13 * cu + i23 * cv + i33 * cw;
            int gcd = (int)System.Numerics.BigInteger.GreatestCommonDivisor(System.Numerics.BigInteger.GreatestCommonDivisor(Math.Abs(cu), Math.Abs(cv)), Math.Abs(cw));
            double tLen = Math.Sqrt(tX * tX + tY * tY + tZ * tZ), period = tLen / gcd; // 軸の周期 |t| (共通の約数で割った [uvw] の長さ)
            double dev = Math.Acos(Math.Clamp((tX * dX + tY * dY + tZ * dZ) / tLen, -1, 1));
            if (!(dev < (gxyMax > 0 ? Math.Min(Math.PI / 180, 1 / (2 * period * gxyMax)) : Math.PI / 180))) continue; // 許容 = min(1°, 1/(2|t|·|g_xy|max)) (型の説明を参照)
            zone = (cu / gcd, cv / gcd, cw / gcd);
            zoneDev = dev;
            zonePeriod = period; // 261211Cl 追加
        }
        double gIn = Math.Sin(inner) / waveLength, gOut = Math.Sin(outer) / waveLength;
        var layers = new SortedDictionary<int, (int Count, double Min, double Max)>();
        int ring = 0, ringHolz = 0;
        foreach (var b in beams)
        {
            double gX = b.Vec!.X, gY = b.Vec.Y, gZ = b.Vec.Z, gn = gX * nX + gY * nY + gZ * nZ;
            double gxy = Math.Sqrt(Math.Max(0, gX * gX + gY * gY + gZ * gZ - gn * gn));
            int l = zone is { } za ? b.Index.H * za.U + b.Index.K * za.V + b.Index.L * za.W : 0;
            if (zone is not null)
                layers[l] = layers.TryGetValue(l, out var c) ? (c.Count + 1, Math.Min(c.Min, gxy), Math.Max(c.Max, gxy)) : (1, gxy, gxy);
            if (gxy >= gIn && gxy < gOut)
            {
                ring++;
                if (l != 0) ringHolz++;
            }
        }
        // 261211Cl 追加 (作者の判断 12-11「開示を先に」): 検出器の中の最も低い HOLZ の環と、その帯が基底に入っている数
        bool checkRing = zone is not null && convergence > 0 && elasticU != null;
        var holzRing = checkRing ? FindHolzRing(beams, matB, vecK0, zone!.Value, zonePeriod, zoneDev, gIn, gOut, waveLength, convergence, elasticU!) : null;
        // return new StemBasisSummary(requested, beams.Length, zone, [.. layers.Select(x => new StemBasisLayer(x.Key, x.Value.Count, x.Value.Min, x.Value.Max))], // 261211Cl 変更前 (2 行)
        //     inner, outer, ring, zone is null ? -1 : ringHolz, holzBothSides, kernel, waveLength, zoneDev, holzTotalRule); // 261210Cl 変更: holzTotalRule を足した
        return new StemBasisSummary(requested, beams.Length, zone, [.. layers.Select(x => new StemBasisLayer(x.Key, x.Value.Count, x.Value.Min, x.Value.Max))],
            inner, outer, ring, zone is null ? -1 : ringHolz, holzBothSides, kernel, waveLength, zoneDev, holzTotalRule, checkRing ? convergence : double.NaN, holzRing,
            importanceRule); // 261211Cl 追加
    }

    /// <summary>261211Cl 追加: 1 つの層で、帯の格子点のうち基底の外のものの U を調べる数の上限 (超える大きな単位胞では、指数の決まった撹拌で抜き取って 0 でない割合から数を見積もる)</summary>
    const int HolzRingUCheckLimit = 4000;

    /// <summary>261211Cl 追加 (作者の判断 12-11「開示を先に」): 共鳴したビームの出口の角の範囲 (<see cref="StemHolzRing"/>) が検出器の環 [gIn, gOut) (面内の |g_xy|、nm⁻¹) と重なる
    /// 最も低い HOLZ の環 (エワルド球の側、層 L ≥ 1) を探し、その帯 (|Q| ≤ 2|g_xy|·k·sin α、弾性の U が 0 でない格子点) の数と、基底に入っている数を返す。
    /// 層の格子点は、晶帯軸の成分の絶対値が最大の指数を層の式 hu + kv + lw = L から解いて、残りの 2 つの指数を回して並べる (大きな単位胞でも 2 重の回しで済む)。
    /// 帯の格子点は貯めない: 1 回目の走査で数え、2 回目で U を調べる (基底に入る点はすべて、基底の外は上限までの抜き取り)。codex2 の査読 12-11 の 1・3・4</summary>
    static StemHolzRing? FindHolzRing(BetheMethod.Beam[] beams, Matrix3D matB, Vector3DBase vecK0, (int U, int V, int W) zone, double period, double zoneDev,
        double gIn, double gOut, double waveLength, double convergence, Func<(int H, int K, int L), Vector3DBase, double> elasticU)
    {
        var (b11, b12, b13, b21, b22, b23, b31, b32, b33) = matB.Tuple;
        var (i11, i12, i13, i21, i22, i23, i31, i32, i33) = matB.Inverse().Tuple;
        double kX = vecK0.X, kY = vecK0.Y, kZ = vecK0.Z, k2 = kX * kX + kY * kY + kZ * kZ, kLen = Math.Sqrt(k2), nX = kX / kLen, nY = kY / kLen, nZ = kZ / kLen;
        double convR = kLen * Math.Sin(convergence); // 入射の傾きの面内の最大 k sin α (nm⁻¹)
        // 帯の格子点の |g| の上界: |Q| ≤ 2|g_xy| k sin α ≤ 2|g| k sin α と、入射の逆向きへの成分 ≤ H + |g| sin δ (δ = 晶帯軸のずれ) から |g|² ≤ 2kH + 2|g|·C、C = k(sin α + sin δ)
        double cBound = kLen * (Math.Sin(convergence) + Math.Sin(double.IsNaN(zoneDev) ? 0 : zoneDev));
        double thr = 1e-8 * Math.Abs(elasticU((0, 0, 0), new Vector3DBase(0, 0, 0))); // U が 0 とみなす閾 (U0 に対して。消滅則の打ち消しは丸めの桁)
        int[] z = [zone.U, zone.V, zone.W];
        int s = Math.Abs(z[0]) >= Math.Abs(z[1]) && Math.Abs(z[0]) >= Math.Abs(z[2]) ? 0 : Math.Abs(z[1]) >= Math.Abs(z[2]) ? 1 : 2, a = (s + 1) % 3, c = (s + 2) % 3;
        double[] rowNorm = [Math.Sqrt(i11 * i11 + i12 * i12 + i13 * i13), Math.Sqrt(i21 * i21 + i22 * i22 + i23 * i23), Math.Sqrt(i31 * i31 + i32 * i32 + i33 * i33)];
        var basisSet = new HashSet<(int H, int K, int L)>(beams.Select(b => b.Index));
        // 最初に見る層: 出口の角の上端 √(r² + (k sin α)²) が gIn に届く層 (r² = 2kH − H² ≥ gIn² − (k sin α)²)
        double r2Min = gIn * gIn - convR * convR;
        int lStart = r2Min <= 0 ? 1 : Math.Max(1, (int)Math.Floor((kLen - Math.Sqrt(Math.Max(0, k2 - r2Min))) * period));
        for (int l = lStart; ; l++)
        {
            double hgt = l / period; // 層の高さ (nm⁻¹)
            if (hgt >= kLen) break;
            double r = Math.Sqrt(hgt * (2 * kLen - hgt)), rMax = Math.Sqrt(r * r + convR * convR); // 出口の面内の運動量: 円錐の中心 r 〜 端 rMax
            if (r >= gOut) break;
            if (rMax < gIn) continue;
            double gMax = cBound + Math.Sqrt(cBound * cBound + 2 * kLen * hgt) + 1; // 上の上界 (+1 nm⁻¹ の余裕)
            int ma = (int)Math.Ceiling(gMax * rowNorm[a]), mc = (int)Math.Ceiling(gMax * rowNorm[c]);
            var idx = new int[3];
            // 層 l の帯の格子点を順に渡す (貯めない)
            void Scan(Action<(int H, int K, int L), Vector3DBase> onBand)
            {
                for (int ia = -ma; ia <= ma; ia++)
                    for (int ic = -mc; ic <= mc; ic++)
                    {
                        int num = l - ia * z[a] - ic * z[c];
                        if (num % z[s] != 0) continue;
                        idx[a] = ia; idx[c] = ic; idx[s] = num / z[s];
                        double gX = b11 * idx[0] + b12 * idx[1] + b13 * idx[2], gY = b21 * idx[0] + b22 * idx[1] + b23 * idx[2], gZ = b31 * idx[0] + b32 * idx[1] + b33 * idx[2];
                        double gn = gX * nX + gY * nY + gZ * nZ, gxy = Math.Sqrt(Math.Max(0, gX * gX + gY * gY + gZ * gZ - gn * gn));
                        double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ, q = k2 - (vX * vX + vY * vY + vZ * vZ); // Find_gVectors と同じ Q
                        if (Math.Abs(q) <= 2 * gxy * convR)
                            onBand((idx[0], idx[1], idx[2]), new Vector3DBase(gX, gY, gZ));
                    }
            }
            int outside = 0; // 帯のうち基底の外の格子点の数
            Scan((i, g) => { if (!basisSet.Contains(i)) outside++; });
            // 基底の外を抜き取る間隔 (指数の撹拌の剰余で選ぶ。列挙の順の規則性 (面心の偶奇など) と揃わないように)
            int every = Math.Max(1, (outside + HolzRingUCheckLimit - 1) / HolzRingUCheckLimit);
            int inBasis = 0, sampled = 0, sampledNonzero = 0;
            Scan((i, g) =>
            {
                if (basisSet.Contains(i))
                {
                    if (elasticU(i, g) > thr) inBasis++;
                }
                else if (every == 1 || (uint)(i.H * 73856093 ^ i.K * 19349663 ^ i.L * 83492791) % (uint)every == 0)
                {
                    sampled++;
                    if (elasticU(i, g) > thr) sampledNonzero++;
                }
            });
            bool estimated = every > 1 && sampled < outside;
            int bandBeams = inBasis + (estimated ? (sampled > 0 ? (int)Math.Round((double)outside * sampledNonzero / sampled) : 0) : sampledNonzero);
            if (bandBeams == 0) continue; // 構造因子がすべて 0 の層 (見積もりなら抜き取りに 0 でない点が無かった)。次の層を見る
            return new StemHolzRing(l, Math.Asin(Math.Min(1, r * waveLength)), Math.Asin(Math.Min(1, rMax * waveLength)), bandBeams, inBasis, estimated);
        }
        return null;
    }
}

/// <summary>260802Cl 追加: 参照像の数値品質診断 (値そのものには影響しない観測量)。</summary>
/// <param name="ElasticHermitianMax">弾性 I(q) の非 Hermitian 残差 (相対)</param>
/// <param name="ElasticQZeroImagMax">弾性 q=0 の虚部残差 (相対)</param>
// /// <param name="TdsHermitianMax">TDS I(q) の非 Hermitian 残差 (相対)</param> //261210Cl 変更前
// /// <param name="TdsQZeroImagMax">TDS q=0 の虚部残差 (相対)</param> //261210Cl 変更前
/// <param name="TdsHermitianMax">TDS の非 Hermitian 残差 (相対)。261210Cl 変更: 像が見る面内の成分 F(q_xy) = Σ_{q_xy が同じ q} I(q) の |F(q_xy) − F(−q_xy)*| / max|F|
/// (HOLZ の層をまとめる計算と q の軌道の写しに依らない。以前は 3 次元の q ごとの I(q) で測っていた)</param>
/// <param name="TdsQZeroImagMax">TDS の q_xy = 0 の虚部残差 (相対)。261210Cl 変更: |Im F(0)| / max|F| (以前は q = (0,0,0) の I(q) だけ)</param>
/// <param name="ElasticMinPixelBeforeClamp">弾性像の clamp 前最小画素 (負なら打切り誤差の目安)</param>
/// <param name="TdsMinPixelBeforeClamp">TDS 像の clamp 前最小画素</param>
public sealed record StemReferenceQuality(
    double ElasticHermitianMax, double ElasticQZeroImagMax,
    double TdsHermitianMax, double TdsQZeroImagMax,
    double ElasticMinPixelBeforeClamp, double TdsMinPixelBeforeClamp,
    double ElasticImagOverRealMax, double TdsImagOverRealMax);

/// <summary>261218Cl 追加: 負の画素を 0 にする直前 (光源のぼかしの後) の 1 枚の像の診断。弾性・TDS は非負の量なので、負の画素は近似か打ち切りの印</summary>
/// <param name="MinBeforeClamp">最小の画素</param>
/// <param name="MaxBeforeClamp">最大の画素</param>
/// <param name="NegativeFraction">負の画素の割合</param>
/// <param name="MeanIncrement">負を 0 にしたことで像の平均が増えた量 = Σ max(−I, 0) / 画素数</param>
// public sealed record StemClampStats(int ThicknessIndex, int DefocusIndex, bool Tds, double MinBeforeClamp, double MaxBeforeClamp, double NegativeFraction, double MeanIncrement); // 261220Cl 変更前
/// <param name="Mean">負を 0 にした後の像の平均 (261220Cl 追加)。0 にする前の平均は Mean − MeanIncrement</param>
public sealed record StemClampStats(int ThicknessIndex, int DefocusIndex, bool Tds, double MinBeforeClamp, double MaxBeforeClamp, double NegativeFraction, double MeanIncrement, double Mean)
{
    /// <summary>261220Cl 追加 (MCP の注記の条件をここへ移し、画面・マクロと共通にした。codex2 a31 §1-1): 利用者に知らせる大きさの負の値か。
    /// 最小が −1e-8 より深く、かつ、最大の画素の 5 % より深いか、0 にしたことによる平均の増分が、0 にした後の平均の 1 % を超えるもの</summary>
    public bool Significant => MinBeforeClamp < -1e-8 && (MinBeforeClamp < -0.05 * MaxBeforeClamp || MeanIncrement > 0.01 * Mean);
    /// <summary>261220Cl 追加: 最大の画素に対する負の深さ</summary>
    public double RelativeDepth => -MinBeforeClamp / Math.Max(MaxBeforeClamp, 1e-300);
}

/// <summary>260802Cl 追加: STEM run の進捗ステージ (設計書 §5.9-8)。値は GUI の "Stage n" 表示と一致させてある。</summary>
// public enum StemStage { EigenSolve = 1, ElasticQ = 2, PotentialMatrix = 3, InelasticQ = 4, IonizationQ = 5 } // 261219Cl 変更前
public enum StemStage { EigenSolve = 1, ElasticQ = 2, PotentialMatrix = 3, InelasticQ = 4, IonizationQ = 5, CosetMatrix = 6, Multislice = 7 } // 261219Cl 追加: CosetMatrix = 行列共有の方法 (弾性と TDS を剰余類ごとに一度に求めるので、段はこれ 1 つ)

/// <summary>260802Cl 追加: STEM の進捗通知 (<see cref="System.ComponentModel.ProgressChangedEventArgs.UserState"/> に載せる。設計書 §5.9-8)。
/// v0b までは "Calculating I_EDX(Q) (ch 2/3)" のような文字列前方一致プロトコルだったが、ステージが増えるたびに
/// 前方一致の分岐が増え、チャネル番号を文字列からパースする必要もあった (負長 Substring でクラッシュし得た) ので型に置き換えた。
/// 表示文言は GUI 側で組む — backend は表示都合の文字列を持たない。</summary>
/// <param name="Fraction">当該ステージ内の進捗 0–1。<c>ProgressPercentage</c> は同じ値の 1E6 倍なので両者は必ず一致する</param>
/// <param name="SolverLabel">Stage1・CosetMatrix・Multislice のみ: 実際に使った solver とスレッド数 (例 "Eigen8"。Multislice はスレッド数だけ)。それ以外は null (261230Cl 訂正)</param>
/// <param name="ChannelIndex">Stage5 のみ: 計算中の EDX チャネル (0 始まり)。それ以外は -1</param>
/// <param name="ChannelCount">この run が計算する EDX チャネル数 (EDX なしは 0。<paramref name="UniformPart"/> が true なら、一様な寄与を求める仮のチャネルを含む)。**Stage1〜5 のどれでも有効** (CosetMatrix・Multislice では渡さないので 0) = GUI は Stage4 の
/// 進捗配分を Stage5 に入る前から決められる (旧実装が GUI 側のチェック状態を見に行かずに済む) (261230Cl 訂正)</param>
/// <param name="Channel">Stage5 のみ: 計算中のチャネル指定。それ以外と、仮のチャネルのときは null</param>
/// <param name="UniformPart">261222Cl 追加: 最後のチャネルが、一様な寄与を求める仮のチャネル (要求されていないので、名前と番号を表示しない) か</param>
public sealed record StemProgressInfo(StemStage Stage, double Fraction, string? SolverLabel = null,
    int ChannelIndex = -1, int ChannelCount = 0, IonizationChannelSpec? Channel = null, bool UniformPart = false);

/// <summary>260801Cl 追加: チャネル利用可否 (GUI は本 enum を 11 言語の表示文へ変換する。例外文字列を UI に直接出さない。設計書 §5.9-3)</summary>
public enum IonizationAvailability { Available, BelowEdge, UnsupportedShell, UnsupportedElement, E0OutOfRange }

/// <summary>260801Cl 追加: GUI 向けチャネル照会結果 (設計書 §5.9-3。GUI 側に Z 範囲をハードコードしない)。
/// Status==Available は「同じ引数で Resolve が成功する」と同値 (codex 20巡の契約)。未定義値は NaN。</summary>
public sealed record IonizationChannelInfo
{
    /// <summary>260801Cl 追加: 照会したチャネル (呼び出し側が spec と info を対で持ち回らなくて済む)</summary>
    public IonizationChannelSpec Channel { get; init; } = null!;
    public IonizationAvailability Status { get; init; }
    /// <summary>吸収端 [keV] (テーブル収録があれば E0 範囲外でも返す。UnsupportedElement/UnsupportedShell では NaN)</summary>
    public double EdgeEnergyKeV { get; init; } = double.NaN;
    /// <summary>過電圧 U = E0/E_edge (edge が取れれば返す)</summary>
    public double Overvoltage { get; init; } = double.NaN;
    /// <summary>総イオン化断面積 [nm²] (Available のみ。それ以外は NaN)</summary>
    public double SigmaNm2 { get; init; } = double.NaN;
    /// <summary>σ の出所 (provider 品質タグ、§5.6)</summary>
    public IonizationDataProvenance? CrossSectionSource { get; init; }
    /// <summary>形状の出所 (provider 品質タグ、§5.6)</summary>
    public IonizationDataProvenance? ShapeSource { get; init; }

    /// <summary>260801Cl 追加: 過電圧 U がこの値を下回ると断面積の信頼度が落ちる (選択は可能だが警告する)。</summary>
    public const double LowOvervoltage = 1.2;

    /// <summary>選択に注意が要るか (Available だが U が低い、または選択不可)。</summary>
    public bool HasCaution => Status != IonizationAvailability.Available || Overvoltage < LowOvervoltage;

    //260801Cl 追加 (作者指示 2026-08-01: GUI 側に置いていた 11 言語の状態文を、状態 enum と同じ場所へ移す)。
    //§5.6 の「変換が物理的に許されるかの判定・provenance・単位は Crystallography.dll が持つ」に沿う。
    //短文 (一覧の末尾に括弧書き) と長文 (ToolTip) を 1 つの switch で対にし、しきい値も 1 か所しか書かない。
    private (string Short, string Long) StatusText() => Status switch
    {
        IonizationAvailability.Available when Overvoltage < LowOvervoltage => (
            Localization.Loc(en: "low U", ja: "U 小", de: "U klein", fr: "U faible", es: "U baja", pt: "U baixa",
                it: "U bassa", ru: "малое U", zhHans: "U 偏低", zhHant: "U 偏低", ko: "U 낮음"),
            Localization.Loc(
                en: "Available, but the overvoltage U = E0/E_edge is below 1.2 — the cross section is less reliable there.",
                ja: "利用可能ですが過電圧 U = E0/E_edge が 1.2 未満です。この領域は断面積の信頼度が下がります。",
                de: "Verfügbar, aber die Überspannung U = E0/E_Kante liegt unter 1,2 — der Wirkungsquerschnitt ist dort weniger zuverlässig.",
                fr: "Disponible, mais le survoltage U = E0/E_seuil est inférieur à 1,2 : la section efficace y est moins fiable.",
                es: "Disponible, pero la sobretensión U = E0/E_borde es menor que 1,2: la sección eficaz es menos fiable ahí.",
                pt: "Disponível, mas a sobretensão U = E0/E_borda é inferior a 1,2: a secção eficaz é menos fiável aí.",
                it: "Disponibile, ma la sovratensione U = E0/E_soglia è inferiore a 1,2: la sezione d'urto è meno affidabile.",
                ru: "Доступно, но перенапряжение U = E0/E_края меньше 1,2 — сечение там менее надёжно.",
                zhHans: "可用，但过电压 U = E0/E_边 低于 1.2，该区域的截面可靠性较低。",
                zhHant: "可用，但過電壓 U = E0/E_邊 低於 1.2，該區域的截面可靠性較低。",
                ko: "사용 가능하지만 과전압 U = E0/E_단 이 1.2 미만입니다. 이 영역은 단면적 신뢰도가 낮습니다.")),
        IonizationAvailability.Available => ("",
            Localization.Loc(en: "Available.", ja: "利用可能です。", de: "Verfügbar.", fr: "Disponible.", es: "Disponible.",
                pt: "Disponível.", it: "Disponibile.", ru: "Доступно.", zhHans: "可用。", zhHant: "可用。", ko: "사용 가능합니다.")),
        IonizationAvailability.BelowEdge => (
            Localization.Loc(en: "below edge", ja: "端以下", de: "unter Kante", fr: "sous seuil", es: "bajo borde",
                pt: "sob borda", it: "sotto soglia", ru: "ниже края", zhHans: "低于边", zhHant: "低於邊", ko: "단 이하"),
            Localization.Loc(
                en: "The incident energy is below the absorption edge, so this shell cannot be ionized.",
                ja: "入射エネルギーが吸収端より低いため、この殻はイオン化されません。",
                de: "Die Primärenergie liegt unter der Absorptionskante, diese Schale kann nicht ionisiert werden.",
                fr: "L'énergie incidente est inférieure au seuil d'absorption : cette couche ne peut pas être ionisée.",
                es: "La energía incidente está por debajo del borde de absorción: esta capa no puede ionizarse.",
                pt: "A energia incidente está abaixo da borda de absorção: esta camada não pode ser ionizada.",
                it: "L'energia incidente è sotto la soglia di assorbimento: questo guscio non può essere ionizzato.",
                ru: "Энергия пучка ниже края поглощения, поэтому эта оболочка не ионизируется.",
                zhHans: "入射能量低于吸收边，该壳层无法被电离。",
                zhHant: "入射能量低於吸收邊，該殼層無法被游離。",
                ko: "입사 에너지가 흡수단보다 낮아 이 껍질은 이온화되지 않습니다.")),
        IonizationAvailability.E0OutOfRange => (
            Localization.Loc(en: "E0 range", ja: "E0 範囲外", de: "E0-Bereich", fr: "plage E0", es: "rango E0", pt: "faixa E0",
                it: "intervallo E0", ru: "диапазон E0", zhHans: "E0 范围", zhHant: "E0 範圍", ko: "E0 범위"),
            Localization.Loc(
                en: "STEM-EDX supports 30-400 kV only (the ionization form-factor table is not extrapolated).",
                ja: "STEM-EDX は 30-400 kV のみ対応です (イオン化形状因子テーブルを外挿しないため)。",
                de: "STEM-EDX unterstützt nur 30-400 kV (die Tabelle der Ionisationsformfaktoren wird nicht extrapoliert).",
                fr: "STEM-EDX ne prend en charge que 30-400 kV (la table des facteurs de forme d'ionisation n'est pas extrapolée).",
                es: "STEM-EDX solo admite 30-400 kV (la tabla de factores de forma de ionización no se extrapola).",
                pt: "O STEM-EDX suporta apenas 30-400 kV (a tabela de fatores de forma de ionização não é extrapolada).",
                it: "STEM-EDX supporta solo 30-400 kV (la tabella dei fattori di forma di ionizzazione non viene estrapolata).",
                ru: "STEM-EDX поддерживает только 30-400 кВ (таблица форм-факторов ионизации не экстраполируется).",
                zhHans: "STEM-EDX 仅支持 30-400 kV（电离形状因子表不做外推）。",
                zhHant: "STEM-EDX 僅支援 30-400 kV（游離形狀因子表不做外推）。",
                ko: "STEM-EDX 는 30-400 kV 만 지원합니다 (이온화 형상 인자 표를 외삽하지 않음).")),
        _ => ("", "")
    };

    /// <summary>一覧の 1 行分の表示文 (例 <c>O (8) K   0.537 keV   U = 372</c>)。注意が要る状態は末尾に括弧書き。</summary>
    public string ToListItemText()
    {
        var text = Channel.Label;
        if (!double.IsNaN(EdgeEnergyKeV)) text += $"   {EdgeEnergyKeV:f3} keV";
        if (!double.IsNaN(Overvoltage)) text += $"   U = {Overvoltage.ToString(Overvoltage < 100 ? "f2" : "f0")}";
        var status = StatusText().Short;
        return status.Length == 0 ? text : $"{text}   ({status})";
    }

    /// <summary>状態の完全な説明 + provider 品質タグ (ToolTip 用)。</summary>
    public string ToDescription()
    {
        var head = StatusText().Long;
        //return ShapeSource is null ? head : $"{head}\r\nσ: {CrossSectionSource!.ModelId} / F(s): {ShapeSource.ModelId} {ShapeSource.DatasetVersion}"; // 261217Cl 変更前
        // 261217Cl 変更 (N1-27): 出所は持っているものだけを書く (以前は形の出所だけがあると NRE。with で作った record で起こりうる)
        var sources = new List<string>();
        if (CrossSectionSource is not null) sources.Add($"σ: {CrossSectionSource.ModelId}");
        if (ShapeSource is not null) sources.Add($"F(s): {ShapeSource.ModelId} {ShapeSource.DatasetVersion}");
        return sources.Count == 0 ? head : $"{head}\r\n{string.Join(" / ", sources)}";
    }
}

#endregion

#region scipy 互換 PCHIP (260801Cl 追加)

/// <summary>260801Cl 追加: scipy.interpolate.PchipInterpolator 互換の単調 3 次 Hermite 補間。
/// 導関数は Fritsch–Carlson 加重調和平均 + scipy 流エッジ処理 (_edge_case)。評価は PPoly と同じ
/// 局所 power 基底 Horner。Python golden vector (tools/IonizationGen/build/golden_v1.json) とロックする。</summary>
public static class Pchip
{
    /// <summary>ノード導関数 (scipy _find_derivatives 互換)。x は狭義単調増加、n≥2。</summary>
    public static double[] Derivatives(double[] x, double[] y)
    {
        int n = x.Length;
        var d = new double[n];
        if (n == 2)
        {
            d[0] = d[1] = (y[1] - y[0]) / (x[1] - x[0]);
            return d;
        }
        var h = new double[n - 1];
        var m = new double[n - 1];
        for (int k = 0; k < n - 1; k++)
        {
            h[k] = x[k + 1] - x[k];
            m[k] = (y[k + 1] - y[k]) / h[k];
        }
        for (int k = 1; k < n - 1; k++)
        {
            if (Math.Sign(m[k]) != Math.Sign(m[k - 1]) || m[k] == 0 || m[k - 1] == 0)
                d[k] = 0;
            else
            {
                double w1 = 2 * h[k] + h[k - 1], w2 = h[k] + 2 * h[k - 1];
                var whmean = (w1 / (w1 + w2)) / m[k - 1] + (w2 / (w1 + w2)) / m[k];
                d[k] = 1.0 / whmean;
            }
        }
        d[0] = EdgeCase(h[0], h[1], m[0], m[1]);
        d[n - 1] = EdgeCase(h[n - 2], h[n - 3], m[n - 2], m[n - 3]);
        return d;
    }

    private static double EdgeCase(double h0, double h1, double m0, double m1)
    {
        var d = ((2 * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
        if (Math.Sign(d) != Math.Sign(m0)) return 0.0;
        if (Math.Sign(m0) != Math.Sign(m1) && Math.Abs(d) > 3.0 * Math.Abs(m0)) return 3.0 * m0;
        return d;
    }

    /// <summary>1 点評価。範囲外は端区間の 3 次式で外挿 (scipy extrapolate=True 相当)。</summary>
    public static double Evaluate(double[] x, double[] y, double[] d, double xq)
    {
        int n = x.Length;
        int i = Array.BinarySearch(x, xq);
        if (i < 0) i = ~i - 1;
        i = Math.Clamp(i, 0, n - 2);
        double hh = x[i + 1] - x[i], slope = (y[i + 1] - y[i]) / hh;
        double c0 = (d[i] + d[i + 1] - 2 * slope) / (hh * hh);
        double c1 = (3 * slope - 2 * d[i] - d[i + 1]) / hh;
        double s = xq - x[i];
        return ((c0 * s + c1) * s + d[i]) * s + y[i];
    }
}

#endregion

#region Bote–Salvat 断面積 (260801Cl 追加)

/// <summary>260801Cl 追加: Bote–Salvat 2008 電子衝撃イオン化総断面積 (K/L/M subshell, Z=1–99)。
/// 移植元 = usnistgov/BoteSalvatICX.jl (Unlicense) / xion.f (Bote, Salvat, Jablonski, Powell, ADNDT 95 (2009) 871)。
/// 係数は埋め込みリソース Crystallography.BoteSalvat.bin (tools/IonizationGen/pack_resource.py が bote_full.json から生成)。
/// Python 参照実装 = tools/IonizationGen/botesalvat.py (golden vector で照合)。</summary>
public static class BoteSalvat
{
    private const string ResourceName = "Crystallography.BoteSalvat.bin"; // csproj の LogicalName と一致させること
    private const int Magic = 0x45544F42; // "BOTE"
    private const double Rev = 5.10998918e5;   // 電子静止エネルギー [eV] (xion.f と同値)
    private const double A0Cm = 5.291772108e-9; // Bohr 半径 [cm]

    private sealed class Element
    {
        public double[] Be = null!, Anlj = null!, G = null!, EdgeEv = null!, A = null!; // G は [nss*4]、A は [nss*5] row-major
    }

    private static volatile Element?[]? _elements; // [z]、非 null になった時点で全構築済み (NistElastic と同じ volatile+lock 公開) (261230Cl 訂正)
    //private static readonly object _sync = new(); //261111Cl 変更前
    private static readonly System.Threading.Lock _sync = new(); //261111Cl: 専用のロック型 (lock 文の意味は同じ)

    private static Element?[] Load()
    {
        var el = _elements;
        if (el is not null) return el;
        lock (_sync)
        {
            if (_elements is not null) return _elements;
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(ResourceName)
                ?? throw new InvalidOperationException($"Embedded resource not found: {ResourceName}");
            using var reader = new BinaryReader(stream);
            if (reader.ReadInt32() != Magic) throw new InvalidDataException("BoteSalvat.bin: bad magic");
            reader.ReadInt32(); // formatVersion
            var codec = reader.ReadInt32();
            if (codec != 1) throw new InvalidDataException($"BoteSalvat.bin: unknown codec {codec}");
            ReadString(reader); // source_ref
            ReadString(reader); // packer
            var sha = reader.ReadBytes(32);
            var compLen = reader.ReadInt32();
            var comp = reader.ReadBytes(compLen);
            using var ms = new MemoryStream(comp, writable: false);
            using var br = new BrotliStream(ms, CompressionMode.Decompress);
            using var payload = new MemoryStream();
            br.CopyTo(payload);
            var raw = payload.ToArray();
            if (!SHA256.HashData(raw).AsSpan().SequenceEqual(sha))
                throw new InvalidDataException("BoteSalvat.bin: payload SHA-256 mismatch");
            using var pr = new BinaryReader(new MemoryStream(raw, writable: false));
            var zCount = pr.ReadInt32();
            var arr = new Element?[100];
            for (int i = 0; i < zCount; i++)
            {
                int z = pr.ReadInt32(), nss = pr.ReadInt32();
                var e = new Element
                {
                    Be = ReadDoubles(pr, nss),
                    Anlj = ReadDoubles(pr, nss),
                    G = ReadDoubles(pr, nss * 4),
                    EdgeEv = ReadDoubles(pr, nss),
                    A = ReadDoubles(pr, nss * 5),
                };
                arr[z] = e;
            }
            _elements = arr;
            return arr;
        }
    }

    internal static string ReadString(BinaryReader r)
    {
        var len = r.ReadInt32();
        return Encoding.UTF8.GetString(r.ReadBytes(len));
    }

    //private static double[] ReadDoubles(BinaryReader r, int count) // 261230Cl 変更前
    internal static double[] ReadDoubles(BinaryReader r, int count) // 261230Cl 変更: IonizationFsTable.Decode でも使う
    {
        var a = new double[count];
        //for (int i = 0; i < count; i++) a[i] = r.ReadDouble(); //261111Cl 変更前
        //261111Cl 変更: 一括で読む。BinaryReader.ReadDouble はリトルエンディアン固定なので、同じエンディアンの機械ではバイト列をそのまま double[] に詰めれば同じ値
        //  (BinaryReader は基底ストリームを先読みしないので、基底ストリームから直接読んでも以後の ReadInt32 等の位置はずれない)
        if (BitConverter.IsLittleEndian)
            r.BaseStream.ReadExactly(System.Runtime.InteropServices.MemoryMarshal.AsBytes(a.AsSpan()));
        else
            for (int i = 0; i < count; i++) a[i] = r.ReadDouble();
        return a;
    }

    private static Element Get(int z)
        => (uint)z <= 99 && Load()[z] is Element e ? e
           : throw new ArgumentOutOfRangeException(nameof(z), z, "Bote–Salvat coefficients cover Z=1–99");

    /// <summary>Z の収録サブシェル数 (1〜9)。index 順 = K, L1, L2, L3, M1..M5。</summary>
    public static int SubshellCount(int z) => Get(z).EdgeEv.Length;

    /// <summary>吸収端エネルギー [eV]。subshell は 1 始まり (1=K, 2=L1, 3=L2, 4=L3, 5..9=M1..M5)。</summary>
    public static double EdgeEv(int z, int subshell) => Get(z).EdgeEv[CheckSubshell(z, subshell)];

    private static int CheckSubshell(int z, int subshell)
        => subshell >= 1 && subshell <= SubshellCount(z) ? subshell - 1
           : throw new ArgumentOutOfRangeException(nameof(subshell), subshell, $"Z={z} has {SubshellCount(z)} subshells");

    /// <summary>イオン化断面積 [cm²]。演算順は botesalvat.py sigma_cm2 と厳密一致 (golden vector 照合)。</summary>
    public static double SigmaCm2(int z, int subshell, double energyEv, double edgeEvOverride = double.NaN)
    {
        var el = Get(z);
        int ss = CheckSubshell(z, subshell);
        var edge = double.IsNaN(edgeEvOverride) ? el.EdgeEv[ss] : edgeEvOverride;
        var overv = energyEv / edge;
        if (overv <= 1.0) return 0.0;
        double xione;
        if (overv <= 16.0)
        {
            double a1 = el.A[ss * 5], a2 = el.A[ss * 5 + 1], a3 = el.A[ss * 5 + 2], a4 = el.A[ss * 5 + 3], a5 = el.A[ss * 5 + 4];
            var opu = 1.0 / (1.0 + overv);
            var ffitlo = a1 + a2 * overv + opu * (a3 + opu * opu * (a4 + opu * opu * a5));
            var r = ffitlo / overv;
            xione = (overv - 1.0) * (r * r);
        }
        else
        {
            var beta2 = (energyEv * (energyEv + 2.0 * Rev)) / ((energyEv + Rev) * (energyEv + Rev));
            var x = Math.Sqrt(energyEv * (energyEv + 2.0 * Rev)) / Rev;
            double g1 = el.G[ss * 4], g2 = el.G[ss * 4 + 1], g3 = el.G[ss * 4 + 2], g4 = el.G[ss * 4 + 3];
            var ffitup = (2.0 * Math.Log(x) - beta2) * (1.0 + g1 / x) + g2
                + g3 * Math.Sqrt(Rev / (energyEv + Rev)) + g4 / x;
            var factr = el.Anlj[ss] / beta2;
            xione = ((factr * overv) / (overv + el.Be[ss])) * ffitup;
        }
        return 4.0 * Math.PI * (A0Cm * A0Cm) * xione;
    }

    /// <summary>イオン化断面積 [nm²]。</summary>
    public static double SigmaNm2(int z, int subshell, double energyEv, double edgeEvOverride = double.NaN)
        => SigmaCm2(z, subshell, energyEv, edgeEvOverride) * 1e14;
}

#endregion

#region F(s,E0) テーブル (260801Cl 追加)

/// <summary>260801Cl 追加: 本番 F(s,E0) テーブルのリーダー。
/// フォーマット・契約 = tools/IonizationGen/pack_resource.py ヘッダコメント + prod/MANIFEST.md。
/// NistElasticPchipResource と同じ「blob 常駐 + チャネル単位 lazy Brotli decode + volatile 公開」。
/// 260802Cl: formatVersion 2 (dataset 2.0.0) で 2p が j 分離され L2/L3 の shellCode が増えた。
/// v1 (formatVersion 1, L23 1 本) の .bin も読める — 生成側の A/B 比較に使うため。
/// 260809Cl: formatVersion 3 (dataset 4.0.0) で **M 殻 (M1–M5) が入り 246 → 525 チャネル**。
/// 連続状態も κ 分解 Dirac に変わっているが、それは model_id が語る話で読み方は変わらない
/// (s グリッド・E0 ノード規則・blob 構造はすべて v3 と同一)。1/2/3 のいずれも読める。
/// 260810Cl: formatVersion 4 (dataset 5.0.0) で **s グリッドが 161 → 321 点 (s ≤ 16 Å⁻¹)**、
/// かつ **tail の意味論が変わった**。
/// ⚠⚠ 旧 formatVersion の指数 tail `a·exp(−b·s)` は**撤回された** — 上界でも近似でもなく、
/// 43 % の行で hard fail し、残りのうち高 l では**符号の逆の値を返していた**
/// (Au L3 @300 kV, s=12 で +4.15e-5 vs 真値 −1.62e-3)。v4 では代わりに
/// 行ごとに **s_cert (運動学的保証上限)** と **ε (s>s_cert の実測上界)** を持つ。
/// ⚠ **1/2/3 の .bin はこのリーダーでは読めない** (s グリッド検査で拒否)。
/// `.bin` と `Crystallography.dll` は必ず同時に差し替えること。</summary>
public sealed class IonizationFsTable
{
    private const string ResourceName = "Crystallography.IonizationFsE0.bin"; // csproj の LogicalName と一致させること
    private const int Magic = 0x31534649; // "IFS1"
    //260802Cl: L2=3 / L3=4 を追加。**L23=2 は欠番として予約**し番号を再利用しない
    //(v1 の .bin を読んだときに意味が入れ替わらないようにするため)。
    //260809Cl: M1..M5 = 5..9 を末尾に追加 (同じ規律。2 は欠番のまま)。
    //5..9 は Bote の副殻番号 5..9 (M1..M5) と 1 対 1 なので、SigmaOf は素直な並びで書ける。
    public const int ShellCodeK = 0, ShellCodeL1 = 1, ShellCodeL23 = 2, ShellCodeL2 = 3, ShellCodeL3 = 4;
    public const int ShellCodeM1 = 5, ShellCodeM2 = 6, ShellCodeM3 = 7, ShellCodeM4 = 8, ShellCodeM5 = 9;
    //260805Cl 変更: 4.0 → 8.0 (dataset v3.0.0 で s グリッドを 81 → 161 点へ延長)。
    //正典の SrTiO₃ 条件 (a=0.3905nm, 125 beams, 200kV) が実際に要求する s は
    //max|q+g_i−g_j|/2 = 5.56 Å⁻¹ で、s≤4 では全行列要素の 5.5 % が tail 外挿頼みだった。
    //v1/v2 の .bin (SCount=81) はこのリーダーでは読めない (下の s グリッド検査で拒否)。
    //260810Cl 変更: 8.0 → 16.0 (dataset v5.0.0 で s グリッドを 161 → 321 点へ延長)。
    //ALCHEMI が要求する s = max|g| は 1600 Bloch で 10.54 Å⁻¹ に達する (β-AlCo a=2.861 Å、
    //AlchemiCheck basis の実測。**E0 にはほぼ依存しない**)。ReciPro 側は Bloch を
    //1600 で打ち切ったので、この 16 Å⁻¹ は基底からは使い切れない (余裕 1.52×)。
    public const double SMaxAngstromInv = 16.0;
    //public const double SMaxAngstromInv = 8.0;   //260809Cl まで (dataset v3/v4)
    //public const double SMaxAngstromInv = 4.0;   //260804Cl まで (dataset v1/v2)

    /// <summary>260810Cl 追加: tail の意味論 (formatVersion 4 / JSON schema 2)。
    /// ⚠ 1 は旧「指数 tail 有効」の値なので**再利用しない**。</summary>
    public const int TailKindNone = 0, TailKindBound = 2;

    /// <summary>260810Cl 追加: tail が「実測上界 ε + s_cert」形式か (formatVersion ≥ 4)。
    /// false なら旧 dataset の指数 tail。**版差の分岐はここ 1 か所に集める。**</summary>
    public bool IsBoundedTail => _formatVersion >= 4;

    /// <summary>260802Cl 追加: 2p が j 分離された dataset か (L2/L3 が索引にある = v2)。
    /// LTotal の合成を「L1+L2+L3」にするか「L1+L23」にするかの分岐に使う。</summary>
    public bool HasJResolvedL { get; }

    /// <summary>260809Cl 追加: M 殻を収録した dataset か (M1 が索引にある = v4 以降)。
    /// 版差の判定は formatVersion ではなく**索引の実体**で行う (HasJResolvedL と同じ規律) —
    /// formatVersion は「読める形式か」しか語らないため。</summary>
    public bool HasMShell { get; }

    public int Method { get; }             // 1=float32 / 2=1e-6 量子化+delta+shuffle
    public int SCount { get; }             // 321 (261230Cl 訂正)
    public double SStep { get; }           // 0.05 Å⁻¹
    public string DatasetVersion { get; }
    public string ModelId { get; }
    public string BoteRef { get; }
    public string Packer { get; }
    public byte[] PayloadSha256 { get; }

    private readonly byte[] _blob;
    private readonly int _payloadStart;
    //260810Cl 追加: tail の読み方が版で変わったので、ローカルではなくインスタンスに持つ
    private readonly int _formatVersion;
    private readonly Dictionary<(int ShellCode, int Z), (int Offset, int Length)> _index = [];
    private readonly Dictionary<(int ShellCode, int Z), IonizationChannelTable> _cache = [];
    //private readonly object _sync = new(); //261111Cl 変更前
    private readonly System.Threading.Lock _sync = new(); //261111Cl: 専用のロック型 (lock 文の意味は同じ)
    internal readonly double[] SGrid;

    private static volatile IonizationFsTable? _default;
    //private static readonly object _defaultSync = new(); //261111Cl 変更前
    private static readonly System.Threading.Lock _defaultSync = new(); //261111Cl

    /// <summary>埋め込みリソースから構築される既定インスタンス。</summary>
    public static IonizationFsTable Default
    {
        get
        {
            var t = _default;
            if (t is not null) return t;
            lock (_defaultSync)
            {
                if (_default is null)
                {
                    using var s = Assembly.GetExecutingAssembly().GetManifestResourceStream(ResourceName)
                        ?? throw new InvalidOperationException($"Embedded resource not found: {ResourceName}");
                    _default = new IonizationFsTable(s);
                }
                return _default;
            }
        }
    }

    /// <summary>任意ストリームから構築 (方式比較・破損テスト用)。ヘッダは厳格検査し、unknown codec/method は拒否する。</summary>
    public IonizationFsTable(Stream stream)
    {
        var blob = new byte[stream.Length];
        stream.ReadExactly(blob);
        _blob = blob;
        using var reader = new BinaryReader(new MemoryStream(blob, writable: false));
        if (reader.ReadInt32() != Magic) throw new InvalidDataException("IonizationFsE0.bin: bad magic");
        var formatVersion = reader.ReadInt32();
        //260802Cl: 1 (v1.0.0, L23 1 本) と 2 (v2.0.0, L2/L3 j 分離) を受け入れる。旧: != 1 で拒否
        //260809Cl: 3 (v4.0.0, M1–M5 追加) を追加
        //260810Cl: 4 (v5.0.0, s≤16 + tail 意味論) を追加。1/2/3 は s グリッド検査で落ちる
        if (formatVersion is not (1 or 2 or 3 or 4)) throw new InvalidDataException($"IonizationFsE0.bin: unknown format version {formatVersion}");
        _formatVersion = formatVersion;
        var codec = reader.ReadInt32();
        if (codec != 1) throw new InvalidDataException($"IonizationFsE0.bin: unknown codec {codec}");
        Method = reader.ReadInt32();
        if (Method is not (1 or 2)) throw new InvalidDataException($"IonizationFsE0.bin: unknown method {Method}");
        SCount = reader.ReadInt32();
        SStep = reader.ReadDouble();
        //260810Cl 変更: 161 → 321 (s≤8 → s≤16)。SMaxAngstromInv と整合を取る
        if (SCount != 321 || SStep != 0.05) throw new InvalidDataException("IonizationFsE0.bin: unexpected s grid");
        //if (SCount != 161 || SStep != 0.05) throw ... //260809Cl まで (dataset v3/v4)
        //if (SCount != 81 || SStep != 0.05) throw ... //260804Cl まで (dataset v1/v2)
        reader.ReadInt32(); // schemaVersion
        DatasetVersion = BoteSalvat.ReadString(reader);
        ModelId = BoteSalvat.ReadString(reader);
        BoteRef = BoteSalvat.ReadString(reader);
        Packer = BoteSalvat.ReadString(reader);
        PayloadSha256 = reader.ReadBytes(32);
        reader.ReadBytes(32); // sourceSha256 (記録用)
        var channelCount = reader.ReadInt32();
        if (channelCount is <= 0 or > 10000) throw new InvalidDataException("IonizationFsE0.bin: bad channel count");
        long payloadLen = 0;
        for (int i = 0; i < channelCount; i++)
        {
            int shellCode = reader.ReadInt32(), z = reader.ReadInt32(), offset = reader.ReadInt32(), length = reader.ReadInt32();
            //260802Cl: 上限を L23(2) → L3(4) へ。260809Cl: → M5(9) へ。
            //旧: shellCode is < ShellCodeK or > ShellCodeL23 / > ShellCodeL3
            if (shellCode is < ShellCodeK or > ShellCodeM5 || length <= 0 || offset != payloadLen)
                throw new InvalidDataException("IonizationFsE0.bin: bad index entry"); // offset 連続 = 重複/オーバーラップ拒否
            if (!_index.TryAdd((shellCode, z), (offset, length)))
                throw new InvalidDataException($"IonizationFsE0.bin: duplicate channel ({shellCode},{z})");
            payloadLen += length;
        }
        //j 分離・M 殻の有無は索引の実体で判定する (formatVersion は「読める形式か」だけを表す)
        HasJResolvedL = _index.Keys.Any(k => k.ShellCode == ShellCodeL2);
        HasMShell = _index.Keys.Any(k => k.ShellCode == ShellCodeM1);
        _payloadStart = (int)reader.BaseStream.Position;
        if (_payloadStart + payloadLen != blob.Length) throw new InvalidDataException("IonizationFsE0.bin: payload length mismatch");
        SGrid = new double[SCount];
        for (int i = 0; i < SCount; i++) SGrid[i] = i * SStep;
    }

    public bool Contains(int shellCode, int z) => _index.ContainsKey((shellCode, z));

    public IonizationChannelTable GetChannel(int shellCode, int z)
    {
        lock (_sync)
        {
            if (_cache.TryGetValue((shellCode, z), out var hit)) return hit;
            if (!_index.TryGetValue((shellCode, z), out var entry))
                //260809Cl: 収録範囲を dataset v4.0.0 のものへ (旧: "K: Z=6–50, L1/L23: Z=20–60")
                throw new NotSupportedException($"Ionization table has no channel shellCode={shellCode}, Z={z} (K: Z=6–50, L: Z=20–86, M: Z=30–86 with M4/M5 only where 3d is occupied)");
            var table = Decode(entry, shellCode, z);
            _cache.Add((shellCode, z), table); // lock 内構築 = ExecutionAndPublication (半初期化を見せない)
            return table;
        }
    }

    /// <summary>全チャネルを展開して canonical payload の SHA-256 を検証 (ハーネス用。runtime 起動時には呼ばない)。</summary>
    public bool VerifyPayloadHash()
    {
        using var sha = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        foreach (var kv in _index.OrderBy(e => e.Value.Offset))
            sha.AppendData(DecompressBlob(kv.Value));
        return sha.GetHashAndReset().AsSpan().SequenceEqual(PayloadSha256);
    }

    private byte[] DecompressBlob((int Offset, int Length) entry)
    {
        using var ms = new MemoryStream(_blob, _payloadStart + entry.Offset, entry.Length, writable: false);
        using var br = new BrotliStream(ms, CompressionMode.Decompress);
        using var outMs = new MemoryStream();
        br.CopyTo(outMs);
        return outMs.ToArray();
    }

    private IonizationChannelTable Decode((int Offset, int Length) entry, int expectShell, int expectZ)
    {
        var raw = DecompressBlob(entry);
        using var r = new BinaryReader(new MemoryStream(raw, writable: false));
        int z = r.ReadInt32(), shellCode = r.ReadInt32();
        if (z != expectZ || shellCode != expectShell) throw new InvalidDataException("IonizationFsE0.bin: channel blob/index mismatch");
        var eth = r.ReadDouble();
        var rowCount = r.ReadInt32();
        if (rowCount is < 2 or > 1000) throw new InvalidDataException("IonizationFsE0.bin: bad row count");
        // 261230Cl 変更前
        //var e0 = new double[rowCount];
        //for (int i = 0; i < rowCount; i++) e0[i] = r.ReadDouble();
        //var u = new double[rowCount];
        //for (int i = 0; i < rowCount; i++) u[i] = r.ReadDouble();
        //var tailFlag = r.ReadBytes(rowCount);
        //var tailA = new double[rowCount];
        //for (int i = 0; i < rowCount; i++) tailA[i] = r.ReadDouble();
        //var tailB = new double[rowCount];
        //for (int i = 0; i < rowCount; i++) tailB[i] = r.ReadDouble();
        var e0 = BoteSalvat.ReadDoubles(r, rowCount); // 261230Cl 変更 (ここから 5 行)
        var u = BoteSalvat.ReadDoubles(r, rowCount);
        var tailFlag = r.ReadBytes(rowCount);
        var tailA = BoteSalvat.ReadDoubles(r, rowCount);
        var tailB = BoteSalvat.ReadDoubles(r, rowCount);
        var f = new double[rowCount][];
        if (Method == 1)
        {
            for (int i = 0; i < rowCount; i++)
            {
                var row = new double[SCount];
                for (int j = 0; j < SCount; j++) row[j] = r.ReadSingle();
                f[i] = row;
            }
        }
        else // method 2: int32 量子化 + 行内 s 方向 delta + byte-plane shuffle (out[p*n+i] = raw[i*4+p])
        {
            int n = rowCount * SCount;
            var shuffled = r.ReadBytes(n * 4);
            if (shuffled.Length != n * 4) throw new InvalidDataException("IonizationFsE0.bin: truncated F block");
            var q = new int[n];
            for (int i = 0; i < n; i++)
                q[i] = shuffled[i] | (shuffled[n + i] << 8) | (shuffled[2 * n + i] << 16) | (shuffled[3 * n + i] << 24);
            for (int i = 0; i < rowCount; i++)
            {
                var row = new double[SCount];
                long acc = 0;
                for (int j = 0; j < SCount; j++)
                {
                    acc += q[i * SCount + j];
                    row[j] = acc * 1e-6;
                }
                f[i] = row;
            }
        }
        if (r.BaseStream.Position != raw.Length) throw new InvalidDataException("IonizationFsE0.bin: blob length mismatch");
        // 構造検証: F(0)=1 (method2 は量子化後も 1e6*1e-6)、および tail の版別整合。
        var aTol = Method == 2 ? 1.1e-6 : 6e-8;
        for (int i = 0; i < rowCount; i++)
        {
            if (Math.Abs(f[i][0] - 1.0) > 1e-12) throw new InvalidDataException($"IonizationFsE0.bin: F(0)≠1 (Z={z}, row {i})");
            if (_formatVersion >= 4)
            {
                //260810Cl: kind 2 = 実測上界。ε ≥ 0 で有限、s_cert はグリッド点で表の内側。
                //⚠ s_cert < SMax は**正常** — E0 が低い行は運動学的に 16 Å⁻¹ へ届かない
                //(K < 2k_i より s_kin = 1/λ。30 kV では 14.33 Å⁻¹ しかない)
                if (tailFlag[i] != TailKindBound)
                    throw new InvalidDataException($"IonizationFsE0.bin: unknown tail kind {tailFlag[i]} (Z={z}, row {i})");
                //if (!(tailA[i] >= 0.0) || double.IsNaN(tailA[i]) || double.IsInfinity(tailA[i])) // 261230Cl 変更前
                if (!double.IsFinite(tailA[i]) || tailA[i] < 0.0) // 261230Cl 変更
                    throw new InvalidDataException($"IonizationFsE0.bin: bad tail bound eps={tailA[i]} (Z={z}, row {i})");
                var cert = tailB[i];
                var node = (int)Math.Round(cert / SStep);
                if (node < 1 || node > SCount - 1 || Math.Abs(node * SStep - cert) > 1e-9)
                    throw new InvalidDataException($"IonizationFsE0.bin: s_cert={cert} is not an s node (Z={z}, row {i})");
                //保証域の外は厳密に 0 の埋め草 (生成側 C14 と同じ契約)
                for (int j = node + 1; j < SCount; j++)
                    if (f[i][j] != 0.0)
                        throw new InvalidDataException($"IonizationFsE0.bin: non-zero padding beyond s_cert (Z={z}, row {i})");
            }
            //260805Cl 変更: 4.0 決め打ち → SMaxAngstromInv (s グリッド上限の延長に追随)
            else if (tailFlag[i] != 0 && Math.Abs(tailA[i] * Math.Exp(-SMaxAngstromInv * tailB[i]) - f[i][SCount - 1]) > aTol)
                throw new InvalidDataException($"IonizationFsE0.bin: tail/F(s_max) inconsistent (Z={z}, row {i})");
        }
        return new IonizationChannelTable(this, z, shellCode, eth, e0, u, tailFlag, tailA, tailB, f);
    }
}

/// <summary>260801Cl 追加: 1 チャネル分の展開済みテーブルと E0 補間 (契約 = prod/MANIFEST.md)。</summary>
public sealed class IonizationChannelTable
{
    private readonly IonizationFsTable _owner;
    public readonly int Z;
    public readonly int ShellCode;
    public readonly double EthKeV;
    public readonly double[] E0KeV;   // 厳密昇順
    public readonly double[] U;       // serialized row.u (4桁丸め) = 補間ノット契約値
    private readonly double[] _x;     // ln(u-1)
    private readonly byte[] _tailFlag;
    private readonly double[] _tailA, _tailB;
    private readonly double[][] _f;   // [row][SCount]
    private readonly List<(int Lo, int Hi)> _tailRuns = [];
    //260810Cl: formatVersion 4 の s_cert (= _tailB)。旧版は s グリッド上限で埋める
    //ことで「全行が全ノードで有効」= 従来と同じ基底になる
    private readonly double[] _sCert;

    internal IonizationChannelTable(IonizationFsTable owner, int z, int shellCode, double eth,
        double[] e0, double[] u, byte[] tailFlag, double[] tailA, double[] tailB, double[][] f)
    {
        _owner = owner; Z = z; ShellCode = shellCode; EthKeV = eth;
        E0KeV = e0; U = u; _tailFlag = tailFlag; _tailA = tailA; _tailB = tailB; _f = f;
        _x = new double[u.Length];
        for (int i = 0; i < u.Length; i++) _x[i] = Math.Log(u[i] - 1.0);
        //260810Cl: v4 は tailB が s_cert。旧版は s_cert の概念が無いので上限で埋め、
        //基底 subsetting が恒真になる = 従来とまったく同じ補間になるようにする
        _sCert = new double[u.Length];
        for (int i = 0; i < u.Length; i++)
            _sCert[i] = owner.IsBoundedTail ? tailB[i] : owner.SStep * (owner.SCount - 1);
        for (int i = 0; i < tailFlag.Length;)
        {
            if (tailFlag[i] != 0)
            {
                int k = i;
                while (k + 1 < tailFlag.Length && tailFlag[k + 1] != 0) k++;
                _tailRuns.Add((i, k));
                i = k + 1;
            }
            else i++;
        }
    }

    public int RowCount => E0KeV.Length;

    /// <summary>全 (row, s節点) の F 総和 (golden との構造照合用の診断値)。</summary>
    public double SumF()
    {
        var sum = 0.0;
        foreach (var row in _f)
            foreach (var v in row) sum += v;
        return sum;
    }

    /// <summary>E0 [keV] における 321 節点グリッドを契約どおり補間 (各 s 節点で x=ln(u−1) PCHIP、
    /// 全行正なら lnF・非正含みは符号付き F 直接)。E0 は 30–400 keV 限定 (外挿・clamp 禁止)。(261230Cl 訂正)</summary>
    public double[] GridAt(double e0KeV)
    {
        if (!(e0KeV >= 30.0 && e0KeV <= 400.0))
            throw new ArgumentOutOfRangeException(nameof(e0KeV), e0KeV, "F(s,E0) table covers E0 = 30–400 keV only (no extrapolation)");
        var xq = Math.Log(e0KeV / EthKeV - 1.0);
        int rows = RowCount, sCount = _owner.SCount;
        var grid = new double[sCount];
        var col = new double[rows];
        var xs = new double[rows];
        for (int j = 0; j < sCount; j++)
        {
            //260810Cl: **s ノード j で s_cert ≥ s_j の行だけを補間基底に使う。**
            //E0 が低い行は運動学的に s_j へ届かず F が 0 の埋め草なので、素朴に混ぜると
            //200 kV の問い合わせが 30 kV 行の埋め草に引きずられる。
            //⚠ 除外が起きるのは 321 ノード中の上端だけ (s > 14.33)。通常の像 (s ≤ 5.6) と
            //  ALCHEMI (E0 ≥ 80 kV) では全行が基底に入るので、挙動は従来と同一。
            var sj = j * _owner.SStep;
            int n = 0;
            var allPositive = true;
            for (int i = 0; i < rows; i++)
            {
                if (_sCert[i] < sj - 1e-9) continue;
                xs[n] = _x[i];
                col[n] = _f[i][j];
                if (col[n] <= 0) allPositive = false;
                n++;
            }
            //⚠ 本数だけでなく **問い合わせ E0 を挟んでいるか**を見る。挟んでいないなら
            //  それは外挿であり、しかも「この E0 では s_j が運動学的に不可能」を意味する
            //  (残った行はすべて問い合わせより高い E0)。
            //  ⚠ **ここで throw してはいけない。**GridAt は全 321 ノードを一度に組むので、
            //  投げると「30 kV では s=0.5 の評価すらできない」ことになってしまう。
            //  届かないノードは 0 (行の埋め草と同じ) にしておき、**s 方向の補間器を
            //  s_cert までで打ち切る**ことで触れないようにする (BuildShape 参照)。
            //  ⚠ 判定は**行を実際に落としたノードだけ**に適用する (n == rows なら
            //  基底は従来と同一なので、低 s の挙動を 1 ビットも変えない)
            if (n < 2 || (n < rows && (xq < xs[0] - 1e-12 || xq > xs[n - 1] + 1e-12)))
            {
                grid[j] = 0.0;
                continue;
            }
            //var xv = xs.AsSpan(0, n).ToArray(); // 261230Cl 変更前
            //var yv = col.AsSpan(0, n).ToArray(); // 261230Cl 変更前
            double[] xv = xs[..n], yv = col[..n]; // 261230Cl 変更
            if (allPositive)
            {
                for (int i = 0; i < n; i++) yv[i] = Math.Log(yv[i]);
                grid[j] = Math.Exp(Pchip.Evaluate(xv, yv, Pchip.Derivatives(xv, yv), xq));
            }
            else
                grid[j] = Pchip.Evaluate(xv, yv, Pchip.Derivatives(xv, yv), xq);
        }
        grid[0] = 1.0; // s=0 は厳密 1 (契約)
        return grid;
    }

    /// <summary>260810Cl 追加: formatVersion ≥ 4 の tail モデル (s_cert と上界 ε)。
    ///
    /// ⚠⚠ **ε は絶対に PCHIP しない。**内挿した上界は上界ではない —
    /// 出荷格子上の代理量で leave-one-out すると 13,746 行中 665 行 (4.8 %) で破れ、
    /// 最悪 1.55 倍だった。**問い合わせ E0 を挟む 2 行の max** を取る。
    /// s_cert も同じ理由で**小さい方**(= 保証できる範囲の狭い方)を取る。</summary>
    public bool TryGetTailModel(double e0KeV, out double eps, out double sCert)
    {
        eps = double.NaN; sCert = double.NaN;
        if (!_owner.IsBoundedTail) return false;
        var hit = Array.BinarySearch(E0KeV, e0KeV);
        if (hit >= 0) { eps = _tailA[hit]; sCert = _sCert[hit]; return true; }
        int i = Math.Clamp(~hit - 1, 0, RowCount - 2);
        eps = Math.Max(_tailA[i], _tailA[i + 1]);      // 上界は max。内挿しない
        sCert = Math.Min(_sCert[i], _sCert[i + 1]);    // 保証域は狭い方
        return true;
    }

    /// <summary>s>s_max の tail の減衰係数 b̂(E0) (旧形式 (formatVersion 3 以前) の表だけで使う。261230Cl 訂正) (連続性アンカー方式、codex 16巡)。取得不能なら false。
    /// tail≠null の連続 E0 区間内のみで PCHIP。E0 を挟む行に null が絡む場合は不可。exact node はその行の b。
    /// ⚠ **formatVersion ≥ 4 では常に false** — 指数 tail は撤回された
    /// (上界でも近似でもなく、高 l で符号を外していた)。<see cref="TryGetTailModel"/> を使う。</summary>
    public bool TryGetTailB(double e0KeV, out double bHat)
    {
        if (_owner.IsBoundedTail) { bHat = double.NaN; return false; }
        var hit = Array.BinarySearch(E0KeV, e0KeV);
        if (hit >= 0 && _tailFlag[hit] != 0) { bHat = _tailB[hit]; return true; }
        int i = hit >= 0 ? hit : ~hit - 1;
        i = Math.Clamp(i, 0, RowCount - 2);
        foreach (var (lo, hi) in _tailRuns)
            if (lo <= i && i + 1 <= hi && hi > lo)
            {
                var xs = _x[lo..(hi + 1)];
                var bs = _tailB[lo..(hi + 1)];
                bHat = Pchip.Evaluate(xs, bs, Pchip.Derivatives(xs, bs), Math.Log(e0KeV / EthKeV - 1.0));
                return true;
            }
        bHat = double.NaN;
        return false;
    }

    /// <summary>E0 を固定して解決した形状 (run-scoped)。</summary>
    public IonizationTableShape BuildShape(double e0KeV) => new(this, _owner.SGrid, GridAt(e0KeV), e0KeV);
}

/// <summary>260801Cl 追加: E0 解決済みの単一殻形状。s 方向は符号付き F 直接 PCHIP、
/// s>s_cert (行ごとの保証上限。最大は s_max = 16 Å⁻¹) は、dataset v5 以後 (formatVersion ≥ 4) では外挿せず 0 とし、打ち切りの上界 ε を示す (261230Cl 訂正)。
/// 旧形式 (formatVersion 3 以前) だけは、s>s_max を連続性アンカー tail F(s_max)e^{−b̂(s−s_max)} で外挿する (b̂ 不能なら hard fail)。入力 s の単位は nm⁻¹。</summary>
public sealed class IonizationTableShape : INormalizedIonizationShape
{
    private readonly double[] _sGrid, _grid, _deriv;
    private readonly double _f4, _bHat;   //_f4 = F(s_max)。名前は s_max=4 時代の名残
    private readonly bool _tailAvailable;
    private readonly int _z, _shellCode;
    private bool _usedTail;
    //260810Cl: formatVersion ≥ 4 の契約
    private readonly bool _bounded;
    private readonly double _eps, _sCert;
    private bool _truncated;

    internal IonizationTableShape(IonizationChannelTable table, double[] sGrid, double[] grid, double e0KeV)
    {
        _bounded = table.TryGetTailModel(e0KeV, out _eps, out _sCert);
        //260810Cl: **s 方向の補間器を s_cert までで打ち切る。**s_cert より上のノードは
        //運動学的に届かず GridAt が 0 を置いているので、そこを PCHIP の台に含めると
        //s_cert 直下の区間まで埋め草に汚染される。台から外せば汚染は起こらない
        //(最終ノードの微分は片側推定になるが、そこから先にデータは存在しない)。
        if (_bounded && _sCert < sGrid[^1] - 1e-9)
        {
            int nCert = (int)Math.Round(_sCert / (sGrid[1] - sGrid[0]));
            nCert = Math.Clamp(nCert, 1, sGrid.Length - 1);
            _sGrid = sGrid[..(nCert + 1)];
            _grid = grid[..(nCert + 1)];
        }
        else { _sGrid = sGrid; _grid = grid; }
        _deriv = Pchip.Derivatives(_sGrid, _grid);
        _f4 = _grid[^1];
        _tailAvailable = !_bounded && table.TryGetTailB(e0KeV, out _bHat);
        _z = table.Z; _shellCode = table.ShellCode;
    }

    /// <summary>s>s_max の tail 外挿を使ったか (旧形式 (formatVersion 3 以前) の表だけで使う。261230Cl 訂正) (診断)。
    /// ⚠ formatVersion ≥ 4 では外挿しないので常に false。代わりに
    /// <see cref="TruncatedBeyondSMax"/> を見る。</summary>
    public bool UsedTailExtrapolation => _usedTail;

    /// <summary>260810Cl 追加: s > s_cert を 0 で打ち切ったか (formatVersion ≥ 4)。</summary>
    public bool TruncatedBeyondSMax => _truncated;

    /// <summary>260810Cl 追加: 打ち切った領域で保証する上界 ε。打ち切っていなければ 0。</summary>
    public double TruncationBound => _truncated ? _eps : 0.0;

    public void Evaluate(ReadOnlySpan<double> sPerNm, Span<double> values)
    {
        for (int k = 0; k < sPerNm.Length; k++)
        {
            var sA = sPerNm[k] * 0.1; // nm⁻¹ → Å⁻¹
            if (sA == 0.0)
                values[k] = 1.0;
            else if (_bounded)
            {
                //260810Cl: formatVersion ≥ 4。表の内側は表の値、外側は **0 ± ε**。
                //⚠ 外挿はしない — 旧 tail は上界でも近似でもなく、高 l では符号を外していた。
                //  s_cert は行 (= この E0) の運動学的保証上限で、16 Å⁻¹ とは限らない
                //261227Cl: 上限ちょうどの s は、nm⁻¹ から直すときの丸めで上限をわずかに超えることがある (143.5 × 0.1 = 14.350000000000001 > 14.35)。
                //  GridAt と同じ 1e-9 の幅を許し、補間の位置は表の端で止める (Temari r15 の指摘。40 keV 未満の 765 行で 0 を返していた)
                //if (sA <= _sCert) //261227Cl 変更前
                //    values[k] = Pchip.Evaluate(_sGrid, _grid, _deriv, sA); //261227Cl 変更前
                if (sA <= _sCert + 1e-9)
                    values[k] = Pchip.Evaluate(_sGrid, _grid, _deriv, Math.Min(sA, _sGrid[^1]));
                else
                {
                    values[k] = 0.0;
                    _truncated = true;
                }
            }
            else if (sA <= IonizationFsTable.SMaxAngstromInv)
                values[k] = Pchip.Evaluate(_sGrid, _grid, _deriv, sA);
            else if (_tailAvailable)
            {
                //260805Cl 変更: 4.0 決め打ち → SMaxAngstromInv (s グリッド上限の延長に追随)
                values[k] = _f4 * Math.Exp(-_bHat * (sA - IonizationFsTable.SMaxAngstromInv));
                _usedTail = true;
            }
            else
                throw new InvalidOperationException(
                    $"F(s) tail unavailable for s={sA:f3} Å⁻¹ > 4 (Z={_z}, shellCode={_shellCode}: null-tail rows bracket this E0). Reduce gMax or refuse the channel.");
        }
    }
}

/// <summary>260801Cl 追加: LTotal 合成形状 F_L = Σσᵢ·Fᵢ/Σσᵢ (i = L1・L2・L3。2p が j 分離されていない v1 dataset では L1 と L23。実行時 Bote 重み、MANIFEST 契約)。(261230Cl 訂正)
/// 260809Cl: **MTotal もこの型で組む** — 合成規則 (実行時 Bote σ 重みの加重平均) が L と同一で、
/// 実装は副殻の本数に依存しないため。⚠ **型名は LTotal のままだが L 専用ではない**
/// (公開型なので改名しない。<see cref="BetheMethod"/> の UsedTailExtrapolation の型分岐が
/// この名前で書かれており、M でもそのまま当たる)。</summary>
public sealed class IonizationLTotalShape : INormalizedIonizationShape
{
    //260802Cl 変更: 副殻 2 本 (L1 + L23) 固定だったのを可変本数へ。v2 dataset では
    //L1 + L2 + L3 の 3 本になる。σ=0 の副殻は shape=null + 重み 0 で渡ってくる契約。
    //旧: private readonly IonizationTableShape _l1, _l23;  private readonly double _w1, _w23;
    private readonly IonizationTableShape?[] _shapes;
    private readonly double[] _weights;   // σ 重み (総和 1 に正規化済み)

    internal IonizationLTotalShape(IonizationTableShape?[] shapes, double[] sigmas)
    {
        var total = sigmas.Sum();
        _shapes = shapes;
        _weights = [.. sigmas.Select(s => s / total)];
    }

    public bool UsedTailExtrapolation => _shapes.Any(s => s?.UsedTailExtrapolation ?? false);

    /// <summary>260810Cl 追加: 副殻のどれかが打ち切られたか。</summary>
    public bool TruncatedBeyondSMax => _shapes.Any(s => s?.TruncatedBeyondSMax ?? false);

    /// <summary>260810Cl 追加: 合成殻の上界 = Σ wᵢ·εᵢ (既存の σ 重み)。
    /// F_total = Σ wᵢ·Fᵢ で各 |Fᵢ| ≤ εᵢ なので、三角不等式でこれが上界になる。</summary>
    public double TruncationBound
    {
        get
        {
            var b = 0.0;
            for (int i = 0; i < _shapes.Length; i++)
                if (_weights[i] > 0 && _shapes[i] is not null)
                    b += _weights[i] * _shapes[i]!.TruncationBound;
            return b;
        }
    }

    public void Evaluate(ReadOnlySpan<double> sPerNm, Span<double> values)
    {
        Span<double> tmp = sPerNm.Length <= 256 ? stackalloc double[sPerNm.Length] : new double[sPerNm.Length];
        values.Clear();
        for (int i = 0; i < _shapes.Length; i++)
        {
            if (!(_weights[i] > 0)) continue;
            _shapes[i]!.Evaluate(sPerNm, tmp);
            for (int k = 0; k < values.Length; k++) values[k] += _weights[i] * tmp[k];
        }
    }
}

#endregion

#region プロバイダ (260801Cl 追加)

/// <summary>260801Cl 追加: チャネル指定 → 解決済み IonizationData。run 開始時に 1 回だけ呼び、実行中は immutable を使う (設計書 §5.1)。</summary>
public static class IonizationDataProvider
{
    /// <summary>サポート対象の E0 範囲 [keV] (F テーブルの収録域。外挿・clamp はしない)。</summary>
    public const double MinE0KeV = 30.0, MaxE0KeV = 400.0;

    //260801Cl 変更 (codex 21巡): Resolve と Inspect が E0 範囲・対応殻・edge 規則・σ 規則・provenance を
    //それぞれ独立に書いていた (同値性はハーネスのテストだけが担保。tools はリモート無しのローカルリポで CI にも乗らない)。
    //判定を Describe() 1 か所へ集約し、Resolve = Describe + 例外化 + shape 構築、Inspect = Describe そのもの、とする。
    //これで「Available ⇔ Resolve 成功」がテストではなく構造で保証される。
    //260802Cl 追加: 殻 → その殻を構成するテーブル shellCode 列。空 = その dataset では扱えない殻。
    //LTotal だけが複数本になり、v2 (j 分離) では L1+L2+L3、v1 では L1+L23 を束ねる。
    //ここが「dataset の版差を吸収する唯一の場所」で、Describe / Resolve の分岐はこの 1 本に集約する。
    //260809Cl 追加: MTotal は M1..M5 のうち **表にある副殻だけ**を束ねる (下の CodesFor)。
    private static readonly int[] MShellCodes =
    [
        IonizationFsTable.ShellCodeM1, IonizationFsTable.ShellCodeM2, IonizationFsTable.ShellCodeM3,
        IonizationFsTable.ShellCodeM4, IonizationFsTable.ShellCodeM5,
    ];

    private static int[] ShellCodesOf(IonizationShell shell, IonizationFsTable table) => shell switch
    {
        IonizationShell.K => [IonizationFsTable.ShellCodeK],
        IonizationShell.L1 => [IonizationFsTable.ShellCodeL1],
        IonizationShell.L2 when table.HasJResolvedL => [IonizationFsTable.ShellCodeL2],
        IonizationShell.L3 when table.HasJResolvedL => [IonizationFsTable.ShellCodeL3],
        IonizationShell.LTotal when table.HasJResolvedL =>
            [IonizationFsTable.ShellCodeL1, IonizationFsTable.ShellCodeL2, IonizationFsTable.ShellCodeL3],
        IonizationShell.LTotal => [IonizationFsTable.ShellCodeL1, IonizationFsTable.ShellCodeL23],
        //260809Cl 追加: M 殻 (dataset v4.0.0 以降)。M 殻を持たない .bin では空 = UnsupportedShell
        IonizationShell.M1 when table.HasMShell => [IonizationFsTable.ShellCodeM1],
        IonizationShell.M2 when table.HasMShell => [IonizationFsTable.ShellCodeM2],
        IonizationShell.M3 when table.HasMShell => [IonizationFsTable.ShellCodeM3],
        IonizationShell.M4 when table.HasMShell => [IonizationFsTable.ShellCodeM4],
        IonizationShell.M5 when table.HasMShell => [IonizationFsTable.ShellCodeM5],
        IonizationShell.MTotal when table.HasMShell => MShellCodes,
        _ => [],
    };

    // 261230Cl 変更前 (CodesFor に展開)
    // /// <summary>260809Cl 追加: 合成殻か (副殻を σ 重みで束ねる殻)。</summary>
    //private static bool IsComposite(IonizationShell shell)
    //    => shell is IonizationShell.LTotal or IonizationShell.MTotal;

    /// <summary>260809Cl 追加: この (殻, Z) を実際に構成する shellCode 列。空 = その Z では作れない。
    ///
    /// **合成殻だけは「表にある副殻」で絞る。**Z = 30–32 (Zn/Ga/Ge) には M4/M5 の収録が無い
    /// (M1–M3 が 57 本、M4/M5 が 54 本)。Bote–Salvat の係数表が Z ≤ 32 で 7 副殻までしか
    /// 持たないためで、σ が無い = 重みが作れない以上、M1–M3 だけを足すのが唯一可能で
    /// 正しい合成になる。全副殻が揃っていることを要求すると、これらの元素の M 線が
    /// まるごと UnsupportedElement で落ちてしまう。
    /// 単独副殻は従来どおり「無ければ無い」— 絞ると存在しない殻を黙って空で返してしまう。</summary>
    private static int[] CodesFor(IonizationChannelSpec spec, IonizationFsTable table)
    {
        var codes = ShellCodesOf(spec.Shell, table);
        //return IsComposite(spec.Shell) ? [.. codes.Where(c => table.Contains(c, spec.Z))] : codes; // 261230Cl 変更前
        return (spec.Shell is IonizationShell.LTotal or IonizationShell.MTotal) ? [.. codes.Where(c => table.Contains(c, spec.Z))] : codes; // 261230Cl 変更: 合成殻 (副殻を σ 重みで束ねる殻) だけ絞る
    }

    //260802Cl 追加: shellCode → Bote の副殻番号 (1=K, 2=L1, 3=L2, 4=L3)。
    //L23 (v1 の 2p 平均) だけは L2+L3 の合算なので σ を 2 本足す必要があり、ここでは扱えない。
    //260809Cl: M1..M5 (shellCode 5..9) → Bote 副殻 5..9。shellCode を Bote の副殻順に
    //合わせて採番してあるので +1 で足りるが、L23 の欠番があるので switch のまま明示する。
    //⚠ Bote の副殻数が足りない元素には F テーブル側にもチャネルが無い (生成時に
    //  available_channels が同じ条件で弾いている) ので、ここで範囲外が来ることはない。
    private static double SigmaOf(int shellCode, int z, double eV) => shellCode switch
    {
        IonizationFsTable.ShellCodeK => BoteSalvat.SigmaNm2(z, 1, eV),
        IonizationFsTable.ShellCodeL1 => BoteSalvat.SigmaNm2(z, 2, eV),
        IonizationFsTable.ShellCodeL2 => BoteSalvat.SigmaNm2(z, 3, eV),
        IonizationFsTable.ShellCodeL3 => BoteSalvat.SigmaNm2(z, 4, eV),
        IonizationFsTable.ShellCodeM1 => BoteSalvat.SigmaNm2(z, 5, eV),
        IonizationFsTable.ShellCodeM2 => BoteSalvat.SigmaNm2(z, 6, eV),
        IonizationFsTable.ShellCodeM3 => BoteSalvat.SigmaNm2(z, 7, eV),
        IonizationFsTable.ShellCodeM4 => BoteSalvat.SigmaNm2(z, 8, eV),
        IonizationFsTable.ShellCodeM5 => BoteSalvat.SigmaNm2(z, 9, eV),
        _ => BoteSalvat.SigmaNm2(z, 3, eV) + BoteSalvat.SigmaNm2(z, 4, eV),   // ShellCodeL23
    };

    /// <summary>チャネルの状態・edge・過電圧・σ・provenance を算出する共通コア (shape は作らない = Inspect が安く済む)。</summary>
    private static IonizationChannelInfo Describe(IonizationChannelSpec spec, double e0KeV, IonizationFsTable table)
    {
        //対応殻・収録有無の判定は provenance を作る前に済ませる (早期 return パスで捨てる record を作らない)
        //260802Cl: v2 dataset では L1/L2/L3 も単独で解決できる (旧: K と LTotal だけ)。
        //260809Cl: v4 dataset では M1–M5 / MTotal も解決できる。
        //「この dataset にその殻があるか」(UnsupportedShell) と「この Z に収録があるか」
        //(UnsupportedElement) を分けるため、殻の有無は絞る前の ShellCodesOf で見る。
        if (ShellCodesOf(spec.Shell, table).Length == 0)
            return new IonizationChannelInfo { Channel = spec, Status = IonizationAvailability.UnsupportedShell };
        var codes = CodesFor(spec, table);
        if (codes.Length == 0 || codes.Any(c => !table.Contains(c, spec.Z)))
            return new IonizationChannelInfo { Channel = spec, Status = IonizationAvailability.UnsupportedElement };
        //LTotal は開いている副殻のうち最小の端 (どれか 1 本でも励起できれば信号は出る)
        var edge = codes.Min(c => table.GetChannel(c, spec.Z).EthKeV);
        var partial = new IonizationChannelInfo
        {
            Channel = spec,
            EdgeEnergyKeV = edge,
            Overvoltage = e0KeV / edge,
            CrossSectionSource = new IonizationDataProvenance("Bote-Salvat-2008", "xion.f/ADNDT95", table.BoteRef),
            //260809Cl 変更: 生成器の正本が Temari (github.com/seto77/Temari) に移ったので出所をそう名乗る
            //(旧: "self-generated DHFS tables (tools/IonizationGen prod)")。ReciPro はテーブルの消費者で、
            //処方と精度を語る正本は Temari 側にある — 二か所で説明すると必ずずれるため (作者判断 2026-08-09)。
            ShapeSource = new IonizationDataProvenance(table.ModelId, table.DatasetVersion,
                "generated by Temari (github.com/seto77/Temari) — first-principles isolated-atom DHFS/Dirac tables")
        };
        if (!(e0KeV >= MinE0KeV && e0KeV <= MaxE0KeV))
            return partial with { Status = IonizationAvailability.E0OutOfRange };

        // σ は各サブシェル自身の edge で計算 (MANIFEST 契約)。閉じている subshell は 0 で自然に落ちる
        //260802Cl: 殻ごとの場合分けをやめ、構成 shellCode の σ を足す形に統一した
        //(旧: K なら subshell 1、それ以外は 2+3+4 決め打ち)。
        var eV = e0KeV * 1e3;
        var sigma = codes.Sum(c => SigmaOf(c, spec.Z, eV));
        //現行 dataset (K: Z=6-50 / L: Z=20-86 / M: Z=30-86、E0≥30 keV) では全収録チャネルが励起可能なため
        //BelowEdge は実データでは到達しない (全収録 edge < 30 keV)。synthetic table でのみテスト可能 (codex 20巡)
        return sigma <= 0
            ? partial with { Status = IonizationAvailability.BelowEdge }
            : partial with { Status = IonizationAvailability.Available, SigmaNm2 = sigma };
    }

    /// <summary>260925Cl 追加: 殻のチャネルと線の系列の振り分け (Resolve / Inspect の入口を 1 か所に)。</summary>
    private static IonizationChannelInfo DescribeAny(IonizationChannelSpec spec, double e0KeV, IonizationFsTable table)
        => XrayLineSeries.IsLineSeries(spec.Shell) ? DescribeLineSeries(spec, e0KeV, table) : Describe(spec, e0KeV, table);

    /// <summary>260925Cl 追加: 線の系列の寄与する一次の殻 (<see cref="XrayLineSeries"/> の殻の添字) と重み w_i = B_i·σ_i [nm²]。
    /// 寄与する殻 = B_i &gt; 0 で F テーブルにある殻。表に無い供給元 (Z &gt; 50 の K など) は省く
    /// (Temari の temari_engine.xray_lines の既定と同じ。Au の Lα で約 1 %)。<see cref="DescribeLineSeries"/> が Available と言った後にだけ呼ぶ。</summary>
    private static (int[] Shells, double[] Weights) LineSeriesTerms(IonizationChannelSpec spec, double e0KeV, IonizationFsTable table)
    {
        var b = XrayLineSeries.Yields(spec.Z, spec.Shell, out var reason) ?? throw new NotSupportedException(reason);
        var shells = Enumerable.Range(0, b.Length).Where(i => b[i] > 0 && table.Contains(XrayLineSeries.ShellCodeOf[i], spec.Z)).ToArray();
        var eV = e0KeV * 1e3;
        return (shells, [.. shells.Select(i => b[i] * SigmaOf(XrayLineSeries.ShellCodeOf[i], spec.Z, eV))]);
    }

    /// <summary>260925Cl 追加: 線の系列 (Kα・Kβ・Lα・Lβ・Mα) の照会。σ = Σ_i B_i σ_i (その系列の線の光子の生成断面積、全方位)。
    /// 判定順は <see cref="Describe"/> と同じ: UnsupportedShell (dataset に j 分解の L・M 殻が無い / xraylib が使えない) →
    /// UnsupportedElement (系列の始状態の殻が表に無い / xraylib に線か蛍光収率が無い) → E0OutOfRange → BelowEdge → Available。</summary>
    private static IonizationChannelInfo DescribeLineSeries(IonizationChannelSpec spec, double e0KeV, IonizationFsTable table)
    {
        var init = XrayLineSeries.InitialShellsOf(spec.Shell);
        bool needL = init.Any(i => i >= 1), needM = init.Any(i => i >= 4);   // 殻の添字: K=0, L1..L3=1..3, M1..M5=4..8
        if ((needL && !table.HasJResolvedL) || (needM && !table.HasMShell) || !Xraylib.Enabled || !Xraylib.CosterKronigEnabled)
            return new IonizationChannelInfo { Channel = spec, Status = IonizationAvailability.UnsupportedShell };
        if (init.Any(i => !table.Contains(XrayLineSeries.ShellCodeOf[i], spec.Z)))
            return new IonizationChannelInfo { Channel = spec, Status = IonizationAvailability.UnsupportedElement };
        var b = XrayLineSeries.Yields(spec.Z, spec.Shell, out _);
        if (b is null)
            return new IonizationChannelInfo { Channel = spec, Status = IonizationAvailability.UnsupportedElement };
        var inTable = Enumerable.Range(0, b.Length).Where(i => b[i] > 0 && table.Contains(XrayLineSeries.ShellCodeOf[i], spec.Z)).ToArray();
        var omitted = Enumerable.Range(0, b.Length).Where(i => b[i] > 0 && !table.Contains(XrayLineSeries.ShellCodeOf[i], spec.Z)).ToArray();
        var edge = inTable.Min(i => table.GetChannel(XrayLineSeries.ShellCodeOf[i], spec.Z).EthKeV);
        var partial = new IonizationChannelInfo
        {
            Channel = spec,
            EdgeEnergyKeV = edge,
            Overvoltage = e0KeV / edge,
            CrossSectionSource = new IonizationDataProvenance("Bote-Salvat-2008 x xraylib-4.2.1 (Coster-Kronig + radiative cascade)",
                "xion.f/ADNDT95; xraylib 4.2.1 FluorYield, RadRate, CosKronTransProb",
                $"X-ray photons of the {spec.Shell} series per incident electron and atom: sum_i B_i sigma_i; no Auger cascade"
                + (omitted.Length > 0 ? $"; supply from {string.Join(",", omitted.Select(i => (Xraylib.XrlShell)i))} omitted (not in the F table)" : "")
                + $"; {table.BoteRef}"),
            ShapeSource = new IonizationDataProvenance(table.ModelId, table.DatasetVersion,
                "generated by Temari (github.com/seto77/Temari) — first-principles isolated-atom DHFS/Dirac tables; series shape = B_i sigma_i weighted mean of the shells"),
        };
        if (!(e0KeV >= MinE0KeV && e0KeV <= MaxE0KeV))
            return partial with { Status = IonizationAvailability.E0OutOfRange };
        var sigma = LineSeriesTerms(spec, e0KeV, table).Weights.Sum();
        return sigma <= 0
            ? partial with { Status = IonizationAvailability.BelowEdge }
            : partial with { Status = IonizationAvailability.Available, SigmaNm2 = sigma };
    }

    /// <summary>解決。E0 範囲外 (30–400 keV 以外) は ArgumentOutOfRangeException、
    /// 未収録 Z/殻・below-edge は NotSupportedException。
    /// 260802Cl: v2 dataset では K / LTotal に加えて L1 / L2 / L3 も単独で解決できる
    /// (v1 dataset を読んでいるときは L2 / L3 が UnsupportedShell になる)。</summary>
    public static IonizationData Resolve(IonizationChannelSpec spec, double e0KeV, IonizationFsTable? table = null)
    {
        ArgumentNullException.ThrowIfNull(spec);
        table ??= IonizationFsTable.Default;
        //var info = Describe(spec, e0KeV, table);//260925Cl 変更前
        var info = DescribeAny(spec, e0KeV, table);//260925Cl 変更: 線の系列は DescribeLineSeries へ振り分ける
        switch (info.Status)
        {
            case IonizationAvailability.E0OutOfRange:
                throw new ArgumentOutOfRangeException(nameof(e0KeV), e0KeV, $"STEM-EDX supports E0 = {MinE0KeV}–{MaxE0KeV} keV only (F table range, no extrapolation)");
            case IonizationAvailability.UnsupportedShell:
                throw new NotSupportedException($"IonizationShell.{spec.Shell} is not available in this dataset (j-resolved L: {table.HasJResolvedL}, M shell: {table.HasMShell})");
            case IonizationAvailability.UnsupportedElement:
                throw new NotSupportedException($"Ionization table has no channel for Z={spec.Z} {spec.Shell} (K: Z=6–50, L: Z=20–86, M: Z=30–86)");
            case IonizationAvailability.BelowEdge:
                throw new NotSupportedException($"Z={spec.Z} {spec.Shell}: below edge at E0={e0KeV} keV (σ=0)");
        }
        //260925Cl 追加: 線の系列は σ_i·B_i の重みで束ねる (殻のチャネルの経路は下のまま = 既存の値は不変)
        if (XrayLineSeries.IsLineSeries(spec.Shell))
        {
            var (series, w) = LineSeriesTerms(spec, e0KeV, table);
            var seriesShapes = series.Select((i, n) => w[n] > 0 ? table.GetChannel(XrayLineSeries.ShellCodeOf[i], spec.Z).BuildShape(e0KeV) : null).ToArray();
            return new IonizationData(spec, info.EdgeEnergyKeV, info.SigmaNm2,
                new IonizationLTotalShape(seriesShapes, w), info.CrossSectionSource!, info.ShapeSource!);
        }
        //ここから先は Available 確定。shape は σ>0 の成分だけ構築する (σ=0 成分は null + 重み 0 で合成。Evaluate は w>0 の成分しか触らない契約)
        //260802Cl: 単一副殻も複数副殻も同じ経路で組む (旧: K を特別扱いし、L は L1+L23 決め打ち)。
        //260809Cl: Describe と**同じ** CodesFor を使う (MTotal は表にある副殻だけ)。
        //ここで ShellCodesOf を直接呼ぶと、M4/M5 が無い元素で Describe が Available と言った
        //直後に GetChannel が落ちる — 「Available ⇔ Resolve 成功」の契約が壊れる。
        var codes = CodesFor(spec, table);
        var eV = e0KeV * 1e3;
        var sigmas = codes.Select(c => SigmaOf(c, spec.Z, eV)).ToArray();
        if (codes.Length == 1)
        {
            var ch = table.GetChannel(codes[0], spec.Z);
            return new IonizationData(spec, info.EdgeEnergyKeV, info.SigmaNm2, ch.BuildShape(e0KeV), info.CrossSectionSource!, info.ShapeSource!);
        }
        var shapes = codes.Select((c, i) => sigmas[i] > 0 ? table.GetChannel(c, spec.Z).BuildShape(e0KeV) : null).ToArray();
        return new IonizationData(spec, info.EdgeEnergyKeV, info.SigmaNm2,
            new IonizationLTotalShape(shapes, sigmas), info.CrossSectionSource!, info.ShapeSource!);
    }

    /// <summary>260801Cl 追加: GUI 向け照会 (設計書 §5.9-3)。throw せず状態 enum を返す。
    /// Resolve と同じ <see cref="DescribeAny"/> を使うので <c>Status==Available ⇔ 同じ引数で Resolve が成功する</c> は構造的に保証される。(261230Cl 訂正)
    /// 判定順: UnsupportedShell → UnsupportedElement → E0OutOfRange (edge/U は返す) → BelowEdge (edge/U は返す) → Available。</summary>
    public static IonizationChannelInfo Inspect(IonizationChannelSpec spec, double e0KeV, IonizationFsTable? table = null)
    {
        ArgumentNullException.ThrowIfNull(spec);
        //return Describe(spec, e0KeV, table ?? IonizationFsTable.Default);//260925Cl 変更前
        return DescribeAny(spec, e0KeV, table ?? IonizationFsTable.Default);//260925Cl 変更: 線の系列も照会できる
    }

    /// <summary>260801Cl 追加: 結晶の構成元素から STEM-EDX 候補チャネルを列挙する (設計書 §5.9-3)。
    /// 収録外の元素・殻は返さない。below-edge / E0 範囲外は「理由付きで選べない候補」として返す
    /// (GUI 側にデータ収録範囲 (K: Z=6–50 等) をハードコードさせないための入口)。</summary>
    //public static IonizationChannelInfo[] EnumerateChannels(Crystal crystal, double e0KeV, IonizationFsTable table = null)//260925Cl 変更前
    /// 260925Cl 追加: <paramref name="includeLineSeries"/> = true なら殻の後に線の系列 (Kα・Kβ・Lα・Lβ・Mα) も列挙する (既定 false = 従来どおり)。
    public static IonizationChannelInfo[] EnumerateChannels(Crystal? crystal, double e0KeV, IonizationFsTable? table = null, bool includeLineSeries = false)
    {
        if (crystal?.Atoms is null || crystal.Atoms.Length == 0) return [];
        table ??= IonizationFsTable.Default;
        var list = new List<IonizationChannelInfo>();
        foreach (var z in crystal.Atoms.Select(a => a.AtomicNumber).Distinct().OrderBy(z => z))
            //260802Cl: 列挙は K と LTotal のまま据え置く。v2 で L1/L2/L3 も解決可能になったが、
            //EDX は「列挙された全チャネルを計算する」仕様 (9daab2f4) なので、ここに副殻を足すと
            //L 元素の計算量が 3 倍になるうえ、EDS 検出器が見るのは Lα/Lβ という線であって
            //副殻ごとの空孔マップではない。副殻を分けて使うのは蛍光収率・線分岐を入れる発光層の仕事。
            //260809Cl: **MTotal を追加**。理由は LTotal と同じ (EDS が見るのは Mα/Mβ という線)。
            //M1–M5 を個別に列挙しないのも同じ理由。M 殻を持たない .bin では UnsupportedShell に
            //なって下の filter で落ちるので、旧 dataset を読んでいるときは何も増えない。
            foreach (var shell in new[] { IonizationShell.K, IonizationShell.LTotal, IonizationShell.MTotal })
            {
                var info = Describe(new IonizationChannelSpec(z, shell), e0KeV, table);
                if (info.Status is not (IonizationAvailability.UnsupportedElement or IonizationAvailability.UnsupportedShell))
                    list.Add(info);
            }
        //260925Cl 追加: 線の系列 (選んだときだけ)。殻のチャネルの後に、元素ごとに並べる
        if (includeLineSeries)
            foreach (var z in crystal.Atoms.Select(a => a.AtomicNumber).Distinct().OrderBy(z => z))
                foreach (var series in new[] { IonizationShell.KAlpha, IonizationShell.KBeta, IonizationShell.LAlpha, IonizationShell.LBeta, IonizationShell.MAlpha })
                {
                    var info = DescribeLineSeries(new IonizationChannelSpec(z, series), e0KeV, table);
                    if (info.Status is not (IonizationAvailability.UnsupportedElement or IonizationAvailability.UnsupportedShell))
                        list.Add(info);
                }
        return [.. list];
    }
}

#endregion
