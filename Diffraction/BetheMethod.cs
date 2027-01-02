// 261217Cl 変更: null 許容の注釈
#region using
using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Complex;
using System;
using System.Buffers;
using System.Collections.Concurrent;
using System.Collections.Frozen;
using System.Collections.Generic;
using System.ComponentModel;
using System.Drawing;
using System.Linq;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Threading;
using System.Threading.Tasks;
using System.Xml.Serialization;
// using ZLinq; // 261111Cl 削除: ZLinq を外したため
using static System.Buffers.ArrayPool<System.Numerics.Complex>;
using static System.Numerics.Complex;
using DMat = MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix;
using DVec = MathNet.Numerics.LinearAlgebra.Complex.DenseVector;
#endregion

namespace Crystallography;

/// <summary>
/// 弾性電子散乱因子におけるイオンの扱い (260613Cl 追加)。
/// 物理・文献的根拠は .project-guidance/ReciPro/ReciPro_イオン電子散乱因子.md を参照。
/// <para>261225Cl 追記: 効くのは弾性散乱の実部 (U_g) だけ。吸収・熱散漫散乱・後方散乱の源は、どのモデルでも中性原子の因子を使う。
/// イオンの Peng の因子は「有限の部分 + 電荷の単極子」に分かれていて、有限の部分だけでは吸収の強さが大きく違ってしまう (200 kV の U′₀ が、SrTiO₃ の Ti⁴⁺ で中性原子の 0.58 倍、O²⁻ で 1.82 倍)。
/// 単極子を足すと、独立な熱振動の近似では小さい s の積分が発散する。イオンの電荷が変えるのは小さい s だけなので、吸収には中性原子の因子を使う (Peng 1998 と同じ扱い)</para>
/// </summary>
public enum ElasticIonModel
{
    // /// <summary>中性原子 IAM (既定)。割当イオンでも中性原子の Peng 因子を使う (sub→0)。abTEM/Kirkland のデファクト標準で最も堅牢。</summary> // 261129Cl 変更前
    /// <summary>中性原子 IAM (既定)。割当イオンでも中性原子の因子を使う (sub→0。表は <see cref="BetheMethod.ElasticFactorTable"/>、既定 Kirkland)。abTEM/Kirkland のデファクト標準で最も堅牢。261129Cl 変更 (Kirkland の既定化に合わせた)</summary>
    Neutral,
    /// <summary>割当イオンの Peng 有限部分のみ (旧既定挙動)。イオンの電子密度収縮形は持つが裸単極子テールを欠く中間近似。
    /// UI には出さないが (FormMain は Neutral/IonFull の 2 状態トグル)、IonFull で単位胞が非中性 (Σq≠0) のときの自動フォールバック先がこの挙動。macro からは明示選択可。</summary>
    IonScreened,
    /// <summary>割当イオンの有限部分 + g≠0 の Mott-Bethe 単極子 0.2393366·ΔZ/s² [nm]。g=0(平均内部ポテンシャル)は別管理、単位胞電荷中性 Σq=0 を要求。
    /// Σq≠0 の結晶では単極子が ill-defined になるため getU が自動的に単極子を落とし <see cref="IonScreened"/> 相当へフォールバックする。</summary>
    IonFull,
}

/// <summary>
/// 261128Cl 追加: 弾性散乱の実部 (U_g の弾性の成分) に使う中性原子の電子散乱因子の表。
/// 作者の決定 (2026-11-28、AskUserQuestion「既定を Kirkland に」)。根拠 = .project-guidance/ReciPro/ReciPro_py3DED外部比較_検討_261128.md §14.4:
/// 相対論 Dirac–Hartree–Fock の孤立原子 (OFFV1) に対し、Peng 1996 (s ≤ 2 Å⁻¹ 用の当てはめ) は範囲内で 2〜4 %、s &gt; 2.5 Å⁻¹ で大きく過小
/// (s = 3 で約半分)。Kirkland は s ≤ 6 Å⁻¹ で 0.1 % 以内。EBSD (20 keV) の結合は s &gt; 2 にも多く、MnAl の収量が 0.3〜0.4 % 動く。
/// イオン (割当イオン、<see cref="ElasticIonModel"/> が Neutral 以外で SubNumberElectron ≠ 0) は Kirkland に表が無いので Peng のまま。
/// 吸収 (TDS) の f″ (<see cref="AbsorptionElasticModel"/>) には影響しない。
/// </summary>
public enum ElasticFactorTable
{
    /// <summary>Peng 1996 の 5 ガウス (s ≤ 2 Å⁻¹ 用、ITC Vol. C Table 4.3.2.2)。261128Cl より前の既定</summary>
    Peng,
    /// <summary>Kirkland (2010) Appendix C の 3 ローレンツ + 3 ガウス (相対論 Hartree–Fock への当てはめ)。中性原子だけ。261128Cl 以降の既定</summary>
    Kirkland,
}

/// <summary>
// /// 吸収 (TDS) の f″ の被積分関数に入る弾性散乱因子の模型 (260922Cl 追加)。弾性散乱の実部 (es.Factor = Peng) には影響しない。 // 261129Cl 変更前
/// 吸収 (TDS) の f″ の被積分関数に入る弾性散乱因子の模型 (260922Cl 追加)。弾性散乱の実部 (<see cref="ElasticFactorTable"/>、既定 Kirkland。イオンは Peng) には影響しない。261129Cl 変更
/// 根拠 = Temari の TDS 監査 (分岐 2)。手順と検証の記録は .project-guidance/ReciPro/ReciPro_TDS吸収hybrid改修.md。
/// </summary>
public enum AbsorptionElasticModel
{
    /// <summary>従来 (260811Cl〜): s ≤ 1.5 Å⁻¹ は Peng、2.5 以上は Mott–Bethe (WK の f_x を [0, Z] へ clamp)、その間は smoothstep。</summary>
    PengTail,
    /// <summary>中性原子 (Valence = 0、Z = 1–86) について 0 ≤ s ≤ 6 Å⁻¹ を Temari dataset-factors v2.0.0 の f_e に替え、
    /// s > 6 は従来の Mott–Bethe tail のまま (接続は s = 6 で値を合わせない。跳び ≤ 0.041 %)。
    /// イオンのエントリと Z = 87–98 は <see cref="PengTail"/> と同じ。</summary>
    TemariHybrid,
}

/// <summary>261118Cl 追加 (codex2 第 7・8 回、N64 の非対称の直し): Find_gVectors の候補 (エワルドと前方の条件を通った点) の打ち切り方</summary>
public enum BeamCandidateCutMode
{
    /// <summary>従来 (既定): BFS の発見の順に並んだキャッシュを走査し、通過した候補を 8N 本で打ち切る。
    /// 発見の順は対称の操作で写らないので、対称で等価な方向どうしで境の殻の一部だけが入れ替わる (20 kV・N64 の Si で 48 像中 12 像)
    /// <para>261127Cl 追記 (codex2 の査読 e6): 上は列挙 B (RECIPRO_BEAM_ENUMERATION=B) のとき。既定の列挙 C (<see cref="BetheMethod.QuadraticBeamEnumeration"/>) では
    /// キャッシュが (|g|, h, k, l) の順なので、同じ 8N 本の打ち切りでも |g| の順に走査し、Si の 48 像は丸め誤差まで一致した</para></summary>
    Legacy,
    /// <summary>|g| の順の索引で走査し、通過した 8N 本目の |g| の殻 (相対 1e-9) を丸ごと採る (対称で等価な方向で同じ候補の集合になる)。
    /// 殻の外端までキャッシュが覆い切っていなければキャッシュを広げる</summary>
    Shell,
}

/// <summary>
/// 261028Cl 追加: <see cref="BetheMethod.Find_gVectors(Matrix3D, Vector3DBase, Vector3DBase, int)"/> が Rating (= |g|·Q²) の小さい順に選んだ
/// maxNumOfBloch + 1 本の、末尾の同点の組 (Rating の隣どうしの差が 1e-6 以下でつながる組 = ふつうは対称で等価なビーム) の扱い。
/// グローバル設定 <see cref="BetheMethod.BeamBoundaryTieMode"/> で選ぶ (M1 の N の診断用)。 (261230Cl 訂正)
/// </summary>
public enum BeamBoundaryTieMode
{
    // /// <summary>従来 (既定): 末尾の組を丸ごと落とす。N+1 本目は境を見るための番兵で、N 本目と同点ならその組ごと外れる (結果は N 本以下)。</summary> // 261112Cl 変更前
    /// <summary>261112Cl まで既定: 末尾の組を丸ごと落とす。N+1 本目は境を見るための番兵で、N 本目と同点ならその組ごと外れる (結果は N 本以下)。</summary>
    DropGroup,
    // /// <summary>診断用: 末尾の組が N 本目以前とつながる (境をまたぐ) とき、組を丸ごと入れる。N+1 本に入らなかった残りの候補のうち // 261112Cl 変更前
    // /// 同じ組につながるものも足す (N を少し越えてよい)。組が N+1 本目だけなら従来と同じ (番兵だけを落として N 本)。</summary>
    /// <summary>261112Cl から既定 (作者の判断): 末尾の組が N 本目以前とつながる (境をまたぐ) とき、組を丸ごと入れる。N+1 本に入らなかった残りの候補のうち
    /// 同じ組につながるものも足す (N を少し越えてよい)。組が N+1 本目だけなら DropGroup と同じ (番兵だけを落として N 本)。</summary>
    IncludeGroup,
}

/// <summary>Bethe法による動力学計算を提供するクラス。すべて、単位はnm</summary>
//260807Cl 変更: class → partial class (旧: public class BetheMethod)。
//ALCHEMI の方位ループは AccVoltage / Crystal / BaseRotation / getEigenMatrix (いずれも private) を
//必要とするため BetheMethod の内側にしか置けないが、実体は Diffraction/Alchemi/BetheMethod.Alchemi.cs
//へ完全に分離してある。本ファイルへの変更はこの 1 語だけ (既存 worker の数値には一切触れない)。
[Serializable]
public partial class BetheMethod
{
    #region static readonly field
    private static readonly Complex One = Complex.One;
    private const double TwoPi = Constants.Pi2;
    private static readonly Complex TwoPiI = TwoPi * ImaginaryOne;
    private static readonly Complex PiI = Math.PI * ImaginaryOne;
    private const double PiSq = Math.PI * Math.PI;
    // a1 * b1 + a2 * b2 + a3 * b3
    //private static double Dot3(double a1, double b1, double a2, double b2, double a3, double b3) // 261126Cl 変更前
    internal static double Dot3(double a1, double b1, double a2, double b2, double a3, double b3) // 261126Cl 変更: Crystal.EnumerateReciprocalPoints (段 C) からも同じ丸めで使う
        => Math.FusedMultiplyAdd(a1, b1, Math.FusedMultiplyAdd(a2, b2, a3 * b3));
    //public static bool EigenEnabled, MklEnabled, BlasEnabled, CudaEnabled;//260711Cl 変更前
    public static bool EigenEnabled, BlasEnabled, CudaEnabled;//260711Cl 変更: Blas/Cuda は probe 廃止に伴い常に false (BetheBench header 互換のため残置)
    /// <summary>260711Cl 変更: 現在の MathNet LinearAlgebra provider が MKL native かどうか (MathNetProviderManager が一元管理)。
    /// 旧 field は static ctor の無条件 probe で設定され、GUI のメニュー状態と食い違い得た</summary>
    public static bool MklEnabled => MathNetProviderManager.MklActive;

    // 261203Cl 変更前 (MKL の provider の廃止。STEM の Auto は Crystallography 876af6a から親 DLL が実効の次元で実装を選ぶので、この閾値も環境変数 RECIPRO_STEM_MKL_BLEN も効かなくなっていた):
    // /// <summary>260711Cl 追加: STEM の Auto solver が MKL EVD へ切り替わる bLen 閾値。環境変数 RECIPRO_STEM_MKL_BLEN で上書き可。
    // /// 較正ベンチ (9950X/32T アイドル時, Si×3回+Au×2回, full STEM wall, native+全slice物化 vs MKL(外32×内1)+旧経路):
    // /// bLen 377=0.88x / 441-445=1.28-1.33x / 509=1.78x / 553=2.07-2.14x (MKL 側 peakWS は約3倍 = 作者了承済)。
    // /// 境界帯 (441-445, ~1.3x) は低メモリの native に残し、決定的に勝つ 509 以上を確実に拾う 500 を既定とする</summary>
    // public static readonly int MklStemBlenThreshold =
    //     int.TryParse(Environment.GetEnvironmentVariable("RECIPRO_STEM_MKL_BLEN"), out var mklTh) ? mklTh : 500;
    // 261203Cl 変更前 (旧 STEM の閾値を撤去):
    // /// <summary>261203Cl 変更: どの計算も読まない定数 (上の MklEnabled と同じく、ローカルの研究用の道具が来歴の記録に書くので残す)</summary>
    // public static readonly int MklStemBlenThreshold = 500;

    public static readonly int ProcessorCount = Environment.ProcessorCount;

    //260611Cl 追加: ステータスバー報告用のソルバー表示名。MKL 系 solver でも MKL ネイティブが無い場合は
    //MathNet が managed 実装で動くため "Eigen_Managed"/"MtxExp_Managed" と表示する (x64 の MKL 未導入時・arm64 は常時)
    //private static string SolverLabel(Solver solver) => MklEnabled
    //    ? solver.ToString()
    //    : solver switch { Solver.Eigen_MKL => "Eigen_Managed", Solver.MtxExp_MKL => "MtxExp_Managed", _ => solver.ToString() }; // 261203Cl 変更前
    private static string SolverLabel(Solver solver) => solver switch { Solver.Eigen_MKL => "Eigen_Managed", Solver.MtxExp_MKL => "MtxExp_Managed", _ => solver.ToString() }; // 261203Cl 変更: MKL の provider の廃止で MathNet は常に managed

    // 260610Cl 追加: 行方向の位相回転再帰でこの画素数ごとに Exp で再アンカー (位相ドリフト ~256·eps 抑制)
    private const int PhaseReanchor = 256;
    #endregion

    #region フィールド、プロパティ

    /// <summary>加速電圧 単位はkV</summary>
    private double AccVoltage { get; set; }
    // private Crystal Crystal { get; } // 261212Cl 変更前
    private Crystal Crystal { get; set; } // 261212Cl 変更 (束 S1.4): RunSTEM が作る実行専用の複製だけが、受理した時点の結晶の写しに替える (ほかは書き換えない)
    /// <summary>結晶の方位</summary>
    private Matrix3D? BaseRotation { get; set; }
    public double AlphaMax { get; set; }
    public double Cs { get; set; }
    public double Defocus { get; set; }
    public Vector3DBase?[]? BeamDirections { get; set; }
    public int RotationArrayValidLength { get; set; } = 0;

    /// <summary>サンプル表面(から内部への)の法線単位ベクトル. ReciProの座標系は、画面右が+X、上が+Y,手前が+Zなので、初期値は(0,0,-1)</summary>
    public Vector3D Surface { get; set; } = new Vector3D(0, 0, -1);
    public int MaxNumOfBloch { get; set; }
    public double Thickness { get; set; }
    public double[]? Thicknesses { get; set; }

    // 260318Cl 追加: BFS 探索結果のキャッシュ (baseRotation が同じなら再利用)
    // private (int key, double gX, double gY, double gZ, double gLen)[] gCache; // 261004Cl 旧: matCache と別々に更新していたため並列呼び出しで競合した
    // private (double, double, double, double, double, double, double, double, double) matCache; // 261004Cl 旧

    // 261004Cl 追加: 方位 (Mat) と候補配列 (Items) を 1 つの不変スナップショットにまとめ、参照の差し替えを 1 回の代入にする。
    // 旧実装は Build_gCache の冒頭で matCache を更新し、BFS の後で gCache を差し替えていた。その間に PED の並列ループ
    // (GetPrecessionElectronDiffraction の stepP.ForAll) が Find_gVectors を呼ぶと、「matCache は新方位・gCache は旧方位」を見て
    // 再構築せずに旧方位の g を使うことがあった (結晶を回した直後の PED で発生)。構築はロックで 1 本にまとめる。
    // private sealed record GCacheSnapshot((double, double, double, double, double, double, double, double, double) Mat,
    //     (int key, double gX, double gY, double gZ, double gLen)[] Items); // 261028Cl 変更前
    // 261028Cl 変更 (M1a2 の査読 M1): 作り方の記録を足す。Diagnostic = 診断の呼び出し (BeamCandidateMultiplier ≠ 0) が作った
    // (hkl の鍵の範囲を検査済み。従来の呼び出しとは共有しない)。CoverRadius = これより |g| の小さい格子点はすべて Items にある半径 (nm⁻¹)。
    // private sealed record GCacheSnapshot((double, double, double, double, double, double, double, double, double) Mat,
    //     (int key, double gX, double gY, double gZ, double gLen)[] Items, bool Diagnostic, double CoverRadius); // 261118Cl 変更前
    // 261118Cl 変更 (codex2 第 9 回): Checkpoints = BFS の外側の一巡ごとの (それまでの点の数, その時点で覆い切った半径)。
    //   要求の大きさ (cacheLimit) で新しく作ったときと同じ範囲・半径を、大きく作ったキャッシュからも取り出せる (キャッシュの履歴に依らない)
    // 261118Cl 変更 (codex2 第 10 回): Directions = BFS の近傍の列 (GetDirection() の静的な配列。格子型ごとに 1 つ)。同じ行列で格子型だけが替わったら作り直す
    private sealed record GCacheSnapshot((double, double, double, double, double, double, double, double, double) Mat,
        //(int key, double gX, double gY, double gZ, double gLen)[] Items, bool Diagnostic, double CoverRadius, (int Count, double Cover)[] Checkpoints = null, // 261126Cl 変更前
        (long key, double gX, double gY, double gZ, double gLen)[] Items, bool Diagnostic, double CoverRadius, (int Count, double Cover)[]? Checkpoints = null, // 261126Cl
        (int h, int k, int l)[]? Directions = null)
    {
        //private readonly Lazy<int[]> byLength = new(() => BuildByLength(Items), LazyThreadSafetyMode.ExecutionAndPublication); // 261126Cl 変更前
        private readonly Lazy<int[]> byLength = new(() => QuadraticBeamEnumeration && !Diagnostic
            ? Enumerable.Range(0, Items.Length).ToArray() : BuildByLength(Items), LazyThreadSafetyMode.ExecutionAndPublication); // 261126Cl 変更: 段 C の Items は既に (|g|, h, k, l) の順
        /// <summary>261118Cl 追加 (<see cref="BeamCandidateCutMode.Shell"/>): Items の番号を (|g|, 鍵) の昇順に並べた索引。初めて使うときに 1 度だけ作る</summary>
        public int[] ByLength => byLength.Value;
        //private static int[] BuildByLength((int key, double gX, double gY, double gZ, double gLen)[] items) // 261126Cl 変更前
        private static int[] BuildByLength((long key, double gX, double gY, double gZ, double gLen)[] items) // 261126Cl
        {
            var order = new int[items.Length];
            for (int i = 0; i < order.Length; i++) order[i] = i;
            Array.Sort(order, (a, b) => items[a].gLen != items[b].gLen ? items[a].gLen.CompareTo(items[b].gLen) : items[a].key.CompareTo(items[b].key));
            return order;
        }

        /// <summary>261118Cl 追加 (codex2 第 9 回): cacheLimit で新しく作ったときの点の数と覆い切った半径 (BFS は決まった順なので、大きいキャッシュの先頭はその小さい版と同じ)</summary>
        public (int Count, double Cover) EffectiveFor(int cacheLimit)
        {
            if (Checkpoints == null || Checkpoints.Length == 0) return (Items.Length, CoverRadius);
            if (QuadraticBeamEnumeration && !Diagnostic) // 261126Cl 追加 (段 C): 殻ごとに 1 件で多いので二分探索
            {
                int lo = 0, hi = Checkpoints.Length - 1;
                while (lo < hi)
                {
                    int mid = lo + (hi - lo) / 2;
                    if (Checkpoints[mid].Count < cacheLimit) lo = mid + 1;
                    else hi = mid;
                }
                return Checkpoints[lo];
            }
            foreach (var c in Checkpoints)
                if (c.Count >= cacheLimit) return c;
            return (Items.Length, CoverRadius);
        }
    }
    private volatile GCacheSnapshot? gCacheSnapshot;
    private readonly object gCacheLock = new();

    // 260316Cl 追加
    /// <summary>
    /// EBSD計算で非局所形式の吸収ポテンシャルを使用するかどうか。
    /// true の場合、U'(g, g') が g と g' の両方に依存する非局所形式で、入射方向ごとに計算される。
    /// false の場合、U'(g-g') のみに依存する従来の局所形式で計算される。
    /// 全立体角の積分なので、2 つの形式の差は励起誤差の分だけ (<see cref="AddNonLocalAbsorption"/>)。計算時間は大幅に増える。(261231Cl 訂正)
    /// </summary>
    public bool UseNonLocalAbsorption { get; set; }

    // 260316Cl 追加
    //     /// <summary>
    //     /// EBSD計算で TDS バックグラウンドを含めるかどうか。
    //     /// true の場合、Bloch波から TDS により失われた電子がインコヒーレントに
    //     /// 後方脱出する効果を滑らかなバックグラウンドとして加算する。
    //     /// 重い元素ではバックグラウンドが相対的に大きく、菊池バンドのコントラストが低下する。
    //     /// </summary> // 260919Cl 変更前の summary (加算モデル)
    /// <summary>260919Cl 変更: true のとき、局所後方散乱源 Σσ_n|ψ(r_n)|² を後方半球で積分した非局所吸収ポテンシャル U'_back による源 (2π/k)ψ†U'_backψ で置き換える (加算ではない。同じ物理断面積の非局所版)。</summary>
    public bool IncludeTDSBackground { get; set; }
    /// <summary>260919Cl 追加 (試行): 局所後方散乱源 Σσ_n|ψ(r_n)|² を実空間で幅 σ [nm] の等方 Gaussian にぼかす
    /// (源行列 U_gh = Σσ_n e^{2πi(h−g)·r_n} に exp(−2π²σ²|g−h|²) を掛け、TDS 行列経路 (2π/k)ψ†Uψ で評価)。
    /// NaN = 従来 (点源、S = B†diag(σ)B 経路)。0 = 行列経路で点源 (同値性の確認用)。
    /// 260922Cl 訂正: 点源の S は Bᵀdiag(σ)conj(B) (B†diag(σ)B はその複素共役で、ネイティブがこの誤った式で実装されていた)。
    /// 仮説: 表面近くの最後のイベントの多くは運動量移行 s の小さい小角散乱で、源は ~1/(2πs) に広がり 1s 状態 (0.2 Å) を分解できない。
    /// σ ≈ 0.5〜1 Å で晶帯軸だけが選択的に暗くなり、バンド変調が残るなら仮説を支持する。</summary>
    public static double SourceSmearingSigmaNm { get; set; } = double.NaN;
    /// <summary>260919Cl 追加: 吸収 (熱散漫散乱) で干渉性チャネルから失われたフラックスを、菊池変調を持たない拡散背景として再注入する (フラックス保存)。
    /// Bloch 波の計算では吸収された電子は消えるが、実際には検出器に届く。再注入量は方向 k に属する (相反定理) ので、晶帯軸の相対輝度への効果は小さく結晶依存
    /// (Si では不変、Fe3O4 では僅かに明るくなる)。「晶帯軸を抑える」効果は無い。</summary>
    public bool IncludeAbsorbedFluxBackground { get; set; }

    //260613Cl 追加
    private static ElasticIonModel _elasticIonModel = ElasticIonModel.Neutral;
    /// <summary>
    /// 弾性散乱因子のイオンの扱い (260613Cl 追加, グローバル設定・既定 = Neutral)。FormMain のオプションメニューで切替。
    /// Neutral = 中性原子 IAM / IonScreened = 割当イオンの有限部分 (旧挙動) / IonFull = 有限 + g≠0 の Mott-Bethe 単極子。
    /// プロセス全体で共有 (全結晶の getU が参照)。動力学計算は開始時に uDictionary を Clear するので切替後も整合する。
    /// 計算せず表示だけ更新する経路 (SpotInfo 等) 向けには切替側で <see cref="ClearUCache"/> を呼ぶ。意味は <see cref="ElasticIonModel"/> enum 参照。
    /// </summary>
    public static ElasticIonModel ElasticIonModel { get => _elasticIonModel; set => _elasticIonModel = value; }

    /// <summary>261128Cl 追加: 弾性散乱の実部に使う中性原子の電子散乱因子の表 (グローバル設定・既定 = Kirkland、作者の決定 2026-11-28)。
    /// 意味は <see cref="Crystallography.ElasticFactorTable"/> enum 参照。<see cref="ElasticIonModel"/> と同じく static で全結晶共有。
    /// U のキャッシュの鍵 (<see cref="UContext"/>)・固有解の条件・run の固定 (<see cref="RunSettings"/>) に入る。旧挙動は Peng で再現できる</summary>
    public static ElasticFactorTable ElasticFactorTable { get; set; } = ElasticFactorTable.Kirkland;

    /// <summary>
    /// 吸収 (TDS) の f″ の被積分関数に入る弾性散乱因子の模型 (260922Cl 追加, グローバル設定)。意味は <see cref="Crystallography.AbsorptionElasticModel"/> enum 参照。
    /// 実体は <see cref="AtomStatic.ES"/> の ElasticFactorWithTail が読む。<see cref="ElasticIonModel"/> と同じく static で全結晶共有。
    /// 動力学計算は開始時に uDictionary を Clear するので切替後も整合する。計算せず表示だけ更新する経路では切替側で <see cref="ClearUCache"/> を呼ぶこと。
    /// 菊池のスナップショット (KikuchiProfileCalculator.ComputeCrystalHash) はこの値を内容ハッシュに含む。
    /// 既定 = TemariHybrid (作者決定 2026-09-22。Temari の TDS 監査 分岐 2 で採用可と判定、手順書 §3 の検証済み)。旧挙動は PengTail で再現できる。
    /// </summary>
    public static AbsorptionElasticModel AbsorptionElasticModel { get; set; } = AbsorptionElasticModel.TemariHybrid;

    //     /// <summary>
    //     /// 261028Cl 追加 (診断用のグローバル設定。既定 8 = 従来とビット単位で同じ): <see cref="Find_gVectors(Matrix3D, Vector3DBase, Vector3DBase, int)"/> の候補探索の倍率。
    //     /// エワルド球の条件を満たす候補を BFS キャッシュの先頭 (おおよそ |g| の小さい順) から maxNumOfBloch × この倍率 個まで集め、
    //     /// その中から Rating (= |g|·Q²) の小さい maxNumOfBloch + 1 個を選ぶ。BFS キャッシュの大きさもこれに比例させる
    //     /// (max(8N, 6,250) × 倍率。倍率 8 で従来の max(64N, 50,000))。
    //     /// 解に使うビームの数 N と候補の範囲を別々に変えて、方向ごとの選び直しの影響を診断するために使う (従来は N を上げると候補の範囲 8N も広がった)。
    //     /// プロセス全体で共有 (static)。Find_gVectors は呼び出しの冒頭で 1 回だけ読むので、並列の呼び出しが読むだけなら安全。
    //     /// ⚠ 計算の走行中には変えないこと (方向ごとに違う設定で選んだビームが混ざる)。大きい倍率で作った BFS キャッシュは同じインスタンスで
    //     /// 使い回される (Items.Length ≥ cacheLimit なら作り直さない) ので、倍率を戻して既定と比べるときは BetheMethod を作り直すのが確実
    //     /// (既定のキャッシュで候補が上限に届かずに尽きる条件では、大きいキャッシュを使い回すと候補が増えて結果が変わりうる)。
    //     /// </summary> // 261028Cl 変更前の summary (m1a2 impl の版。倍率 8 を既定とし、キャッシュを倍率に比例させていた)
    /// <summary>
    /// 261028Cl 追加・変更 (診断用のグローバル設定。既定 0 = 従来とビット単位で同じ): <see cref="Find_gVectors(Matrix3D, Vector3DBase, Vector3DBase, int)"/> の候補探索の倍率。
    /// 261127Cl 追記 (codex2 の査読 e6): 「従来とビット単位で同じ」は列挙 B のとき。11-27 からの既定の列挙 C では 0 は C の選び方になり、0 以外の診断は常に B の BFS キャッシュを使う
    /// Find_gVectors は、エワルド球の条件を満たす候補を BFS キャッシュの先頭 (おおよそ |g| の小さい順) から上限の個数まで集め、
    /// その中から Rating (= |g|·Q²) の小さい maxNumOfBloch + 1 個を選ぶ。
    /// <para>0 (既定 = 従来): 上限 8N、キャッシュ max(64N, 50,000) 点。⚠ エワルドの殻に入る候補はキャッシュの点の数の 2/3 乗にしか増えないので、
    /// N ≳ 250 では候補が上限に届かないうちにキャッシュの端で尽き、候補の範囲は 8N ではなくキャッシュの半径 (MnAl で |g| ≈ 80 nm⁻¹) で決まる
    /// (MnAl P1・7〜20 keV で、集まる候補は上限の 0.95 (N 256)・0.76 (N 320)・0.47 (N 512))。</para>
    /// <para>2〜64 (診断): 候補をちょうど N × 倍率 個 (BFS の順で最初のもの) 集める。キャッシュは従来と同じ max(64N, 50,000) 点から始め、
    /// 上限に届かないうちに端まで来たら、足りない分を 2/3 乗の関係から見積もって (少なくとも 2 倍に) 作り直して探し直す。キャッシュがエワルドの殻
    /// (|g| &lt; 2k0 + shift) を覆い切るか、<see cref="MaxDiagnosticCacheLength"/> 点に達したら止める (このときだけ上限に届かないことがある。
    /// 殻を覆い切って届かないのは、殻の候補の全部が N × 倍率 より少ない (低いエネルギーで起きやすい) ためで、このときは呼び出しごとにキャッシュの全体を探すので遅くなる)。
    /// 集める候補がキャッシュの大きさに依らないので、結果は呼び出しの順やキャッシュの使い回しに依らない。解に使うビームの数 N と候補の範囲 (N × 倍率) を
    /// 別々に変えて、方向ごとの選び直しの影響を診断するために使う (従来は N を上げると候補の範囲 8N も広がった)。
    /// 倍率 8 は、従来のキャッシュで候補が尽きない N では従来とビット単位で同じ。1 は番兵 (N+1 本目) が無くなるので不可。
    /// 大きい単位胞で hkl が BFS キャッシュの鍵の範囲 (各成分 −2²⁰〜2²⁰−1) を越えたら例外を投げる (従来も同じ)。(261230Cl 訂正)</para>
    /// <para>尽きたかどうかは <see cref="LastBeamCandidateScan"/>・<see cref="BeamCandidateExhaustedCount"/> で見る。従来と診断は BFS キャッシュを共有しない。
    /// プロセス全体で共有 (static)。Find_gVectors は呼び出しの冒頭で 1 回だけ読むので、並列の呼び出しが読むだけなら安全。
    /// ⚠ 計算の走行中には変えないこと (方向ごとに違う設定で選んだビームが混ざる)。
    /// 261030Cl: I 格子 (体心) で、方向の集合 (12 要素の FrozenSet) の列挙の順がプロセスごとに変わり、従来も診断も結果がプロセスの間で
    /// 一致しなかった不具合は、方向の集合を配列にして直した (旧注: 「既存の性質。この設定とは無関係で、直していない」)。</para>
    /// </summary>
    public static int BeamCandidateMultiplier
    {
        get => _beamCandidateMultiplier;
        // set => _beamCandidateMultiplier = value >= 1 ? value : throw new ArgumentOutOfRangeException(nameof(value), value, "BeamCandidateMultiplier must be 1 or more."); // 261028Cl 変更前
        // 261028Cl 変更 (査読 m1・m2): 0 (従来) か 2〜64。1 は番兵が無くなる。64 を越える倍率は診断に要らず、キャッシュと hkl の鍵の範囲の負担だけが増える
        set => _beamCandidateMultiplier = value == 0 || value is >= 2 and <= 64 ? value
            : throw new ArgumentOutOfRangeException(nameof(value), value, "BeamCandidateMultiplier must be 0 (legacy) or 2 to 64.");
    }
    // private static int _beamCandidateMultiplier = 8; // 261028Cl 追加 (変更前)
    private static int _beamCandidateMultiplier = 0; // 261028Cl 変更: 既定 0 = 従来 (明示の 8 は診断の「ちょうど 8N 個」)

    /// <summary>261028Cl 追加 (査読 M1): 診断 (<see cref="BeamCandidateMultiplier"/> ≠ 0) の BFS キャッシュの上限 (点。最後の一巡の分だけ少し越える)。
    /// 作るときの一時的な確保は 0.5 GB 程度 (検査のプロセスの峰は 1.1〜1.6 GiB を実測)</summary>
    public const int MaxDiagnosticCacheLength = 4_000_000;

    /// <summary>
    /// 261028Cl 追加 (診断用・査読 M1): このスレッドで最後に呼んだ <see cref="Find_gVectors(Matrix3D, Vector3DBase, Vector3DBase, int)"/> の候補探索の記録 (記録だけで結果は変えない)。
    /// Collected = エワルド球の条件を通って集めた候補の数、Limit = 上限 (従来 8N、診断 N × 倍率)、CacheLength = 探した BFS キャッシュの点の数、
    /// ShellCovered = キャッシュがエワルドの殻 (|g| &lt; 2k0 + shift) を覆い切っていた。Collected &lt; Limit で ShellCovered が false なら、
    /// 候補の範囲は上限ではなくキャッシュの大きさで決まった。[ThreadStatic] なので、Find_gVectors を呼んだのと同じスレッドで読むこと。
    /// </summary>
    public static (int Collected, int Limit, int CacheLength, bool ShellCovered) LastBeamCandidateScan => lastBeamCandidateScan;
    [ThreadStatic] private static (int Collected, int Limit, int CacheLength, bool ShellCovered) lastBeamCandidateScan; // 261028Cl 追加

    /// <summary>
    /// 261028Cl 追加 (診断用・査読 M1): 候補探索が上限に届かないうちに BFS キャッシュの端で尽きた (殻を覆い切っていない) Find_gVectors の呼び出しの累計。
    /// プロセス全体・全インスタンス・全スレッドで数える (RunEBSDNew の並列の中の呼び出しも)。数えるだけで結果は変えない。0 を代入して数え直せる (走行中には代入しないこと)。
    /// </summary>
    public static long BeamCandidateExhaustedCount
    {
        get => Interlocked.Read(ref beamCandidateExhaustedCount);
        set => Interlocked.Exchange(ref beamCandidateExhaustedCount, value);
    }
    private static long beamCandidateExhaustedCount; // 261028Cl 追加

    /// <summary>261118Cl 追加 (診断用、codex2 第 11 回 §2): 番兵 (N+1 本目) を含む候補の中で、接平面の重複除去が本数を減らした Find_gVectors の呼び出しの累計
    /// (番兵の判定は重複除去の前なので、このとき本物の反射が番兵として落ちうる)。数えるだけで結果は変えない。0 を代入して数え直せる</summary>
    public static long SentinelDuplicateCount
    {
        get => Interlocked.Read(ref sentinelDuplicateCount);
        set => Interlocked.Exchange(ref sentinelDuplicateCount, value);
    }
    private static long sentinelDuplicateCount; // 261118Cl 追加

    /// <summary>
    /// 261028Cl 追加 (グローバル設定。261112Cl 既定を IncludeGroup に変更、作者の判断。それまでは DropGroup): Find_gVectors で選んだ maxNumOfBloch + 1 本の末尾の同点の組の扱い。
    /// 意味は <see cref="Crystallography.BeamBoundaryTieMode"/> enum 参照。<see cref="BeamCandidateMultiplier"/> と同じく static で、
    /// 呼び出しの冒頭で 1 回だけ読む (並列の呼び出しが読むだけなら安全)。⚠ 計算の走行中には変えないこと。STEM の |g| の順 (StemDoWork) の境もこれに従う。
    /// </summary>
    // public static BeamBoundaryTieMode BeamBoundaryTieMode { get; set; } = BeamBoundaryTieMode.DropGroup; // 261112Cl 変更前
    public static BeamBoundaryTieMode BeamBoundaryTieMode { get; set; } = BeamBoundaryTieMode.IncludeGroup; // 261112Cl 変更 (作者の判断: 境の同値の組は全部採る)

    /// <summary>261118Cl 追加 (codex2 第 7・8 回、N64 の非対称の直しの試作。既定 Legacy = 従来): Find_gVectors の候補の打ち切り方 (<see cref="Crystallography.BeamCandidateCutMode"/>)。
    /// 診断 (<see cref="BeamCandidateMultiplier"/> ≠ 0) では読まない (候補をちょうど N × 倍率 個集める従来の診断のまま)。⚠ 計算の走行中には変えないこと (run の開始時に固定する経路もある)</summary>
    public static BeamCandidateCutMode BeamCandidateCut { get; set; } = BeamCandidateCutMode.Legacy;

    /// <summary>261126Cl 追加 (作者の決定 11-25「±255 キーは列挙の作り替えまで」の段 C・比較版): 候補の列挙を、幅優先の探索 (B、既定) から
    /// 「K = max(64N, 50,000) 番目の許容格子点を含む殻の終わりまでを二次式で範囲を解いて全部列挙」(C) に替える。プロセスの開始時に環境変数
    /// RECIPRO_BEAM_ENUMERATION=B|C で 1 度だけ決める (同じプロセスで B と C を混ぜない)。倍率を指定した診断は常に B
    /// <para>261127Cl 変更 (作者の決定 11-27「両方 C に」): 既定を C にした (Legacy・Shell とも)。B は旧い結果を再現するために RECIPRO_BEAM_ENUMERATION=B で残す。
    /// 決める前の測定 (正しい Si の SAED・PED・EBSD・HAADF・冷間) = .project-guidance/reports/codex2_261127_cmeasure/README.md の v2 の節</para></summary>
    public static bool QuadraticBeamEnumeration { get; } =
        Environment.GetEnvironmentVariable("RECIPRO_BEAM_ENUMERATION") switch
        {
            //null or "" or "B" => false, // 261127Cl 変更前 (2 行): 既定は B だった
            //"C" => true,
            "B" => false,
            null or "" or "C" => true, // 261127Cl 変更: 既定は C
            _ => throw new ArgumentException("RECIPRO_BEAM_ENUMERATION must be B or C."),
        };

    /// <summary>261107Cl 追加 (研究用の口、既定 null = 何もしない): 後方散乱の源に元素ごとの倍率 κ(Z, E[keV]) を掛ける。
    /// 掛ける所は EBSD のマスターの局所源 σ_n と、annular (inner/outer を指定した) 吸収因子の原子ごとの寄与 (= 後方 TDS 行列 CreateMasterPatternMuBack)。
    /// 動力学の吸収 (全立体角の FactorImaginary) には掛けない (源の相対強度だけの感度模型。前方 + 後方の収支は保たれない)。
    /// 用途 = EBSD 見直し G5: 第一 Born の源 (σ_back,Born) を Mott (NIST) の後方断面積に合わせた κ = σ_back,Mott/σ_back,Born の席占有率 q への効きを測る。
    /// ⚠ uDictionary の鍵には入らないので、設定を変えたら ClearUCache すること (マスターの経路は muBack の前後で空にする)。⚠ 製品の経路では設定しない</summary>
    public static Func<int, double, double>? BackscatterSourceScaleForResearch { get; set; }

    /// <summary>261118Cl 追加 (codex2 第 3・4 回の単位 4): 1 回の計算 (run) の開始時に取り込んだ全体の設定 (弾性のイオンの模型・吸収の模型・
    /// ビーム選択の候補の倍率・境の同値の組の扱い)。全体の設定は static で GUI からも書き換わるので、run の途中で変わると、同じ行列の中で U ごとに
    /// 模型が違いうる。専用の <see cref="BetheMethod"/> (ALCHEMI の <see cref="PrepareAlchemi"/> が作る) だけがこれを持ち、getU と Find_gVectors は
    /// これがあれば全体の設定の代わりに読む。null (通常の BetheMethod) なら従来どおり全体の設定を読む</summary>
    // internal sealed record RunSettings(ElasticIonModel Ion, AbsorptionElasticModel Absorption, int CandidateMultiplier, BeamBoundaryTieMode TieMode) // 261118Cl 変更前
    internal sealed record RunSettings(ElasticIonModel Ion, AbsorptionElasticModel Absorption, int CandidateMultiplier, BeamBoundaryTieMode TieMode,
        BeamCandidateCutMode CandidateCut = BeamCandidateCutMode.Legacy, // 261118Cl 変更: 候補の打ち切り方も固定する
        ElasticFactorTable FactorTable = ElasticFactorTable.Kirkland) // 261128Cl 追加: 弾性の散乱因子の表も固定する
    {
        /// <summary>今の全体の設定を取り込む</summary>
        // public static RunSettings Capture() => new(_elasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode); // 261118Cl 変更前
        // public static RunSettings Capture() => new(_elasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode, BeamCandidateCut); // 261128Cl 変更前
        public static RunSettings Capture() => new(_elasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode, BeamCandidateCut, ElasticFactorTable);
    }
    /// <summary>261118Cl 追加: この BetheMethod が run の開始時に固定した設定 (<see cref="RunSettings"/>)。null = 全体の設定を読む</summary>
    // private RunSettings pinnedRunSettings; // 261212Cl 変更前
    internal RunSettings? pinnedRunSettings; // 261212Cl 変更 (束 S1.4): 菊池のスナップショットと EBSD のマスターも、専用の BetheMethod を作るときに固定する
    /// <summary>270101Cl 追加: 平行ビーム・PED の計算で使う異方性の吸収の形を固定する (<see cref="CreateDetached"/>)。null = 全体の設定を読む</summary>
    private AnisotropicAbsorptionModel? pinnedAnisotropicAbsorption;

    /// <summary>U のキャッシュ (uDictionary) を破棄する。260613Cl 追加: ElasticIonModel 切替後に再計算なしで表示を更新する経路向け。
    /// 261106Ch: U に依存する平行回折・PED の固有解も無効化する。公開 API で原子や ADP を変更した後にも呼ぶ。</summary>
    // public void ClearUCache() => uDictionary.Clear(); // 261106Ch 変更前
    public void ClearUCache()
    {
        uDictionary.Clear();
        // 261106Ch: U に依存する固有解も無効化する。公開 API で原子・ADP を変更した後の明示的な破棄にも使える。
        eigenSettings = null;
        pedEigenSettings = null;
    }

    /// <summary>単位胞の正味電荷 Σ(Multiplicity·Occ·Valence) を返す。260613Cl 追加: IonFull の電荷中性 (Σq=0) チェック用。</summary>
    public double NetCellCharge()
    {
        double q = 0;
        var peng = AtomStatic.ElectronScatteringPeng;
        foreach (var a in Crystal.Atoms)
        {
            int z = a.AtomicNumber, sub = a.SubNumberElectron;
            if (z >= 1 && z < peng.Length && peng[z] != null && sub >= 0 && sub < peng[z].Length)
                q += a.Multiplicity * a.Occ * peng[z][sub].Valence;
        }
        return q;
    }

    /// <summary>
    /// EBSD 計算で、近傍方向ごとに Find_gVectors の事前計算結果を共有するブロックサイズ。
    /// 通常の detector pattern では 3 程度が高速だが、MasterPattern のように球面対称性を
    /// 直接見る用途では 1 にして近似を切るほうが安全。
    /// </summary>
    public int EbsdRepresentativeDirectionBlockSize { get; set; } = 3; // (260321Ch)

    /// <summary>261107Cl 追加: MasterPattern 経路 (RunEBSDNew) で、前計算 (ビーム・ポテンシャル行列・位相・後方 TDS 行列) を同時に持つ代表方向の数。
    /// 0 (既定) なら <see cref="EbsdRepresentativeChunkBudgetBytes"/> に収まるよう自動で決める。値 (強度) は塊の大きさに依らない。</summary>
    public int EbsdRepresentativeChunkSize { get; set; } = 0;

    /// <summary>261107Cl 追加: MasterPattern 経路 (RunEBSDNew) で、結晶の対称で方向を畳む (既定 true)。false なら全方向を独立に解く
    /// (任意方向の直接計算で、渡す方向の並びが MasterPattern の格子でないとき。真の結晶のまま使える)。</summary>
    public bool EbsdUseMasterPatternSymmetry { get; set; } = true;

    /// <summary>261107Cl 追加 (研究用の口。既定 null = 従来どおり native の Eigen): EBSD の MasterPattern 経路 (RunEBSDNew の native 側) の
    /// 一般複素行列の固有値分解だけを差し替える。引数 = (次元 n、行列 (列優先、先頭 n² 個が有効。読むだけで書き換えない)、
    /// 固有値の出力 (先頭 n 個)、固有ベクトルの出力 (列優先、先頭 n² 個))。複数のスレッドから同時に呼ばれる。
    /// 固有ベクトルの規格化・位相・並びは Eigen と違ってよい (強度は α = V⁻¹ψ₀ を通して組むので変わらない)。
    /// プロセス全体に効く静的な値なので、研究用の道具 (例: EbsdProfileFit の --evd-research) だけが設定する。本体の GUI は使わない。</summary>
    public static Action<int, Complex[], Complex[], Complex[]>? EbsdEigenSolverResearchHook { get; set; } = null;

    /// <summary>261107Cl 追加 (codex2 第 11 回、診断だけ): 単純格子 (P) として与えた結晶の原子の並びが、centering の並進
    /// (A (0,½,½)・B (½,0,½)・C (½,½,0)・I (½,½,½)) で自分自身に重なるかを調べ、重なる並進の名前を返す (無ければ空)。
    /// 重なる場合、その並進で消える逆格子点は 000 を含む組から切り離されているのに Find_gVectors の候補に入り、ビーム数 N の枠を取る
    /// (例: Si ダイヤモンドを P1 の 8 原子で置くと A・B・C の 3 つが重なり、候補の約 3/4 が無駄)。空間群は置き換えない。
    /// 原子が重なるとみなすのは、元素・占有率・電荷 (SubNumberElectron)・等方の B が同じで、位置が単位胞を法として tol 以内のとき (異方の ADP は比べない)。</summary>
    public static string[] FindHiddenCenteringTranslations(Crystal crystal, double tol = 1e-6)
    {
        if (crystal?.Symmetry == null || crystal.Symmetry.LatticeTypeStr != "P" || crystal.Atoms == null) return [];
        var sites = new List<(int Z, double occ, int sub, double b, double x, double y, double z)>();
        foreach (var atoms in crystal.Atoms)
            foreach (var atom in atoms.Atom)
                sites.Add((atoms.AtomicNumber, atoms.Occ, atoms.SubNumberElectron, atoms.Dsf?.BisoEffective ?? 0, atom.X, atom.Y, atom.Z));
        if (sites.Count == 0) return [];
        static double Wrap(double v) { v -= Math.Floor(v); return v > 1 - 1e-9 ? 0 : v; }
        static double Diff(double a, double b) { var d = Math.Abs(a - b) % 1; return Math.Min(d, 1 - d); }
        var found = new List<string>();
        foreach (var (name, t) in new (string, (double x, double y, double z))[] { ("A", (0, 0.5, 0.5)), ("B", (0.5, 0, 0.5)), ("C", (0.5, 0.5, 0)), ("I", (0.5, 0.5, 0.5)) })
        {
            bool all = sites.All(s => sites.Any(u => u.Z == s.Z && Math.Abs(u.occ - s.occ) < tol && u.sub == s.sub && Math.Abs(u.b - s.b) < Math.Max(tol, 1e-9 * Math.Abs(s.b))
                && Diff(u.x, Wrap(s.x + t.x)) < tol && Diff(u.y, Wrap(s.y + t.y)) < tol && Diff(u.z, Wrap(s.z + t.z)) < tol));
            if (all) found.Add(name);
        }
        return [.. found];
    }

    /// <summary>261223Cl 追加: マスターパターンの構築 (<see cref="EBSD"/>) が渡す、強度の平面の書き先 ([エネルギー × 深さの数 + 深さ]。方向の前半が +Z、後半が −Z の半球)。
    /// 渡されたら Disks を作らず、強度を float で直接書く。以前は強度の平方根を Complex (1 点 16 バイト) で全エネルギー分ため、後で 2 乗して float へ写していた
    /// (分割数 384・16 エネルギー・40 深さで 2.8 GiB。直接なら結果の 0.7 GiB だけ)。null なら従来どおり Disks に入れる</summary>
    internal (float[]?[] Positive, float[]?[] Negative)? EbsdPlaneOutput { get; set; }

    /// <summary>261223Cl 追加: <see cref="EbsdPlaneOutput"/> を渡したときの進捗の目盛り (全部終わると この値)。渡さないときは従来どおり、終えた方向の数を知らせる</summary>
    internal const int EbsdPlaneProgressScale = 1_000_000;

    /// <summary>261107Cl 追加: 自動の塊の大きさの目安にする、前計算の峰の上限 [byte] (既定 2 GiB。
    /// 261223Cl: メモリが 16 GB より少ない PC では、使えるメモリの 1/8。強度は塊の大きさに依らない)。</summary>
    // public long EbsdRepresentativeChunkBudgetBytes { get; set; } = 2L << 30; // 261223Cl 変更前
    public long EbsdRepresentativeChunkBudgetBytes { get; set; } = Math.Min(2L << 30, GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8); // 261223Cl 変更

    /// <summary>方向あたりの前計算の量 [byte]。「ポテンシャル行列 N² (+ 後方 TDS 行列 N²) + 位相 N·原子数 の Complex と、
    /// ビームの配列」の見積もりに、実測 (EbsdOccupancy split の N128・非局所源で 1.69 MiB/方向 ≈ 見積もりの約 3 倍) に合わせた係数 3 を掛けたもの。
    /// 261223Cl: 構築のメモリの見積もり (<see cref="EBSD.EstimateBuildMemory"/>) と共用するため、下のメソッドから分けた</summary>
    private static long EbsdPreparationBytesPerDirection(int beams, int nAtoms, bool includeTDSBackground)
    {
        long n = Math.Max(1, beams);
        return 3 * (n * n * 16 * (includeTDSBackground ? 2 : 1) + n * nAtoms * 16 + n * 512);
    }

    /// <summary>261223Cl 追加: マスターパターンの前計算の塊が占める量の見積もり [byte] (塊の大きさは自動、方向ごとに解く = 分割数 512 以下のとき)</summary>
    internal long EstimateEbsdPreparationBytes(int beams, int gridSize, bool includeTDSBackground)
    {
        int cells = checked(gridSize * gridSize);
        var mapping = CreateMasterPatternSymmetryRepresentativeDirectionMapping(checked(2 * cells), cells, gridSize);
        long perDirection = EbsdPreparationBytesPerDirection(beams, Crystal.Atoms.Sum(a => a.Atom.Count()), includeTDSBackground);
        return perDirection * Math.Min(mapping.Where((r, i) => r == i).LongCount(), Math.Max(1, EbsdRepresentativeChunkBudgetBytes / perDirection));
    }

    /// <summary>261107Cl 追加: 塊の大きさを決める。</summary>
    private int ResolveEbsdRepresentativeChunkSize(int representativeCount, int nAtoms)
    {
        if (EbsdRepresentativeChunkSize > 0) return Math.Min(EbsdRepresentativeChunkSize, Math.Max(1, representativeCount));
        // long n = Math.Max(1, MaxNumOfBloch); // 261223Cl 変更前 (2 行)
        // long bytesPerDirection = 3 * (n * n * 16 * (IncludeTDSBackground ? 2 : 1) + n * nAtoms * 16 + n * 512);
        long bytesPerDirection = EbsdPreparationBytesPerDirection(MaxNumOfBloch, nAtoms, IncludeTDSBackground); // 261223Cl 変更
        // long size = Math.Max(256, EbsdRepresentativeChunkBudgetBytes / bytesPerDirection); // 261107Cl 変更前 (codex2 第 11 回: 下限 256 は N512・非局所で予算を破る)
        long size = Math.Max(1, EbsdRepresentativeChunkBudgetBytes / bytesPerDirection); // 1 方向分も予算に入らないときは 1 方向ずつ
        return (int)Math.Min(size, Math.Max(1, representativeCount));
    }

    /// <summary>
    /// true のとき、EBSD 計算の各方向について局所的な表面法線をその方向から決める。
    /// 固定された平面表面に対する EBSD では false のまま使い、
    /// 結晶固定の MasterPattern では true にして「方向ごとに接球面を持つ」近似へ切り替える。
    /// </summary>
    public bool UseLocalSurfacePerBeamDirection { get; set; } = false; // (260321Ch)
    public enum Solver { Eigen_MKL, Eigen_Eigen, MtxExp_MKL, MtxExp_Eigen, Auto }
    public Complex[]? EigenValues { get; set; }
    public Complex[]? EigenVectors { get; set; }
    // public Complex[] EigenVectorsInverse { get; set; } // 261203Cl 変更前
    // 261210Cl 削除 (作者の回答 12-03「旧名を 1 版残す」の約束どおり、v.4.956 で 1 版残したので消す。4 アプリ・tools に使用なし)。V⁻¹ が要るときは EigenVectors から作る
    ///// <summary>261203Cl 追加 (作者の回答 12-03 23:4x「旧名を 1 版残す」): 旧い公開名の互換。計算はもう V⁻¹ 全体を作らず、境界解 α = V⁻¹e₀ だけを LU で解く。
    ///// そこで読んだときにだけ <see cref="EigenVectors"/> から V⁻¹ (column-major、N² 個) を MathNet で作って返す (読むたびに作り直す。N が大きいと時間がかかる)。
    ///// 固有解が無いときは null、反射の無い結果では空。代入は計算に効かないので set は無い。次の版で消す</summary>
    //[System.Diagnostics.DebuggerBrowsable(System.Diagnostics.DebuggerBrowsableState.Never)] // 261204Cl 追加 (査読 wf_1ce256a1): 値の窓が読むと N² の逆行列を毎回作る
    //[Obsolete("The calculation no longer forms the inverse of EigenVectors. This getter builds it from EigenVectors on each read and will be removed in the next version.")]
    //public Complex[] EigenVectorsInverse => EigenValues == null || EigenVectors == null ? null
    //    : EigenValues.Length == 0 ? [] : ((DMat)new DMat(EigenValues.Length, EigenValues.Length, EigenVectors).Inverse()).Values;
    /// <summary>261203Cl 追加: SAED・HRTEM の境界解 Vα=e₀。固有対と同じ方位・ビーム順で再利用する。</summary>
    [NonSerialized] private Complex[]? saedBoundaryAlpha;
    /// <summary>261105Cl 追加: <see cref="EigenValues"/>/<see cref="EigenVectors"/>/<see cref="saedBoundaryAlpha"/> を求めたときの <see cref="Beams"/> 配列 (参照で比べる)。
    /// STEM・PED・CBED や外部のコードが Beams を別の配列 (同じ反射を別の順に並べたものなど) に置き換えたあとは、固有解を使い回さない。</summary>
    private Beam[]? eigenBeams;

    /// <summary>261106Ch 追加: 固有解を実際に作った条件。共有の AccVoltage/BaseRotation は別の計算でも更新されるため、
    /// 再利用の根拠にできない。方位・表面は参照でなく値を保存し、Surface のその場の書換えも検出する。</summary>
    [Serializable]
    // private sealed record DiffractionEigenSettings(int MaxNumOfBloch, double Voltage,
    //     (double, double, double, double, double, double, double, double, double) Rotation,
    //     (double, double, double) Surface, ElasticIonModel IonModel, AbsorptionElasticModel AbsorptionModel,
    //     int CandidateMultiplier, BeamBoundaryTieMode BoundaryTieMode); // 261118Cl 変更前
    // 261118Cl 変更 (殻の打ち切りの採否の測定で発見): 候補の打ち切り方もビームの組を決めるので、固有解を使い回す条件に入れる (入れないと方式を替えても前の組の解を使う)
    private sealed record DiffractionEigenSettings(int MaxNumOfBloch, double Voltage,
        (double, double, double, double, double, double, double, double, double) Rotation,
        (double, double, double) Surface, ElasticIonModel IonModel, AbsorptionElasticModel AbsorptionModel,
        int CandidateMultiplier, BeamBoundaryTieMode BoundaryTieMode, BeamCandidateCutMode CandidateCut = BeamCandidateCutMode.Legacy,
        string EigenPath = "", // 261118Cl 追加 (codex2 第 9 回): 固有解の出所 (261203Cl: native-checked / managed)。検査していない解を検査つきの成功として使い回さない
        ElasticFactorTable FactorTable = ElasticFactorTable.Kirkland, // 261128Cl 追加: 弾性の散乱因子の表も固有解の条件に入れる
        long StructureVersion = 0, // 261130Cl 追加 (コード 8、codex2 第 15 回): 計算の入口で控えた結晶の構造の版。通知の前に始めた計算が通知の後に完了して条件を書き戻しても、次の計算はその解を再利用しない
        AnisotropicAbsorptionModel AnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB); // 261201Cl 追加 (B1): 異方性の原子の吸収の形も固有解の条件 (SAED・PED・HRTEM が Tensor を使う)

    /// <summary>261201Cl 追加 (B1): 平行ビーム (SAED・HRTEM)・PED の計算の条件を、入口で 1 度だけ読む。HRTEM の厚さの列は、列の始めに読んだ異方性の吸収の形を全部の厚さで使う (結晶の構造は写さず、弾性の模型は getU が自分の入口で読むので、列の途中の構造・模型の変更から守るものではない)</summary>
    private DiffractionEigenSettings CaptureDiffractionSettings(int maxNumOfBloch, double voltage, Matrix3D rotation) =>
        new(maxNumOfBloch, voltage, rotation.Tuple, Surface.Tuple,
            ElasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode, pinnedRunSettings?.CandidateCut ?? BeamCandidateCut, DiffractionEigenPath(), // 261203Cl 変更
            pinnedRunSettings?.FactorTable ?? ElasticFactorTable, // 261118Cl 変更: 打ち切り方・固有解の経路も。261128Cl 追加: 弾性の散乱因子の表も
            Crystal?.StructureVersion ?? 0, // 261130Cl 追加 (コード 8、codex2 第 15 回): 構造の版も
            pinnedAnisotropicAbsorption ?? AnisotropicAbsorption); // 261201Cl 追加 (B1): 異方性の原子の吸収の形 // 270101Cl 変更: 固定した形があればそれを

    /// <summary>261203Cl 変更: 実効次元による Eigen / ZGEEV の選択は選択済みの native 親で行う。</summary>
    // private static string DiffractionEigenPath(int maxNumOfBloch) => // 261203Cl 変更前
    //     EigenEnabled && (maxNumOfBloch < 400 || !MathNetProviderManager.MklActive) ? (NativeWrapper.NumericChecksAvailable ? "native-checked" : "native-legacy") : "managed";
    private static string DiffractionEigenPath() =>
        // EigenEnabled ? (NativeWrapper.NumericChecksAvailable ? "native-checked" : "native-legacy") : "managed"; // 261203Cl 変更前
        EigenEnabled && NativeWrapper.NumericChecksAvailable ? "native-checked" : "managed"; // 261203Cl: 旧 DLL では未検査の固有解を使わない

    /// <summary>261118Cl 追加 (codex2 第 9 回): 平行ビーム・PED の数値の失敗 (結晶・手法・電圧・厚さ・方位の番号・段・状態を文に入れる)</summary>
    private NumericFailureException DiffractionFailed(string method, double voltage, double thickness, NumericFailure f, string what = "") =>
        new(f, $"{method} numeric failure ({Crystal?.Name?.Trim()}) at {voltage:g6} kV, thickness {thickness:g6} nm" + (f.Direction >= 0 ? $", direction #{f.Direction}" : "") + $": {what}{f}");

    // 261203Cl 変更前: native の EVD と逆行列。下の DiffractionEigen と SolveDiffractionBoundary に分ける。
    // /// <summary>261118Cl 追加 (codex2 第 9 回): 検査つきの EVD と逆行列 (V⁻¹、α = V⁻¹e₀ の第一列)。失敗は NumericFailureException</summary>
    // private (Complex[] Values, Complex[] Vectors, Complex[] Inverse) CheckedEigenWithInverse(int dim, Complex[] potentialMatrix, string method, double voltage, double thickness, int direction)
    // {
    //     var values = new Complex[dim]; var vectors = new Complex[dim * dim]; var inverse = new Complex[dim * dim];
    //     var st = NativeWrapper.EigenSolverChecked(dim, potentialMatrix, values, vectors, DiffractionCheckFlagsForTest?.Invoke(direction) ?? NativeWrapper.NumericCheckFlags.None);
    //     if (st != NativeWrapper.NativeSolveStatus.Ok)
    //         throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, st is NativeWrapper.NativeSolveStatus.NonFiniteInput or NativeWrapper.NativeSolveStatus.Args ? NumericStage.Input : NumericStage.Evd, st));
    //     st = NativeWrapper.InverseChecked(dim, vectors, inverse);
    //     if (st != NativeWrapper.NativeSolveStatus.Ok)
    //         throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, st));
    //     return (values, vectors, inverse);
    // }

    /// <summary>261118Cl 追加 (codex2 第 9 回): 固有解・境界解と振幅・強度の有限性 (261203Cl: 検査 ABI のない親も managed で解く)。
    /// 261118Cl (codex2 第 10 回): 段を引数に (Evd → NonFiniteEigen、Boundary → NonFiniteSolve、ほか → NonFiniteOutput)。既定は従来の ValueCheck</summary>
    // private void RequireFiniteDiffraction(ReadOnlySpan<Complex> a, string method, double voltage, double thickness, int direction, string what) // 261118Cl 変更前
    // private void RequireFiniteDiffraction(ReadOnlySpan<Complex> a, string method, double voltage, double thickness, int direction, string what, NumericStage stage = NumericStage.ValueCheck) // 261118Cl 変更前 (第 11 回)
    /// <param name="checkIntensity">261118Cl 追加 (codex2 第 11 回): 振幅なら |ψ|² (強度) の有限性も (有限な振幅でも 2 乗があふれうる)</param>
    private void RequireFiniteDiffraction(ReadOnlySpan<Complex> a, string method, double voltage, double thickness, int direction, string what, NumericStage stage = NumericStage.ValueCheck, bool checkIntensity = false)
    {
        // var status = stage switch { NumericStage.Evd => …NonFiniteEigen, NumericStage.Boundary => …NonFiniteSolve, _ => …NonFiniteOutput }; // 261201Cl 変更前
        var status = stage switch { NumericStage.Input => NativeWrapper.NativeSolveStatus.NonFiniteInput, NumericStage.Evd => NativeWrapper.NativeSolveStatus.NonFiniteEigen, NumericStage.Boundary => NativeWrapper.NativeSolveStatus.NonFiniteSolve, _ => NativeWrapper.NativeSolveStatus.NonFiniteOutput };
        for (int i = 0; i < a.Length; i++)
        {
            if (!double.IsFinite(a[i].Real) || !double.IsFinite(a[i].Imaginary))
                // throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput), $"non-finite {what} #{i}; "); // 261118Cl 変更前
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, stage, status), $"non-finite {what} #{i}; ");
            if (checkIntensity && !double.IsFinite(a[i].MagnitudeSquared())) // 261118Cl 追加 (codex2 第 11 回)
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, stage, status), $"non-finite intensity |{what}|² #{i}; ");
        }
    }

    /// <summary>261203Cl 変更: 入口で決めた経路で固有対と、入射波 e₀ に対応する境界解だけを求める。</summary>
    // private (Complex[] Values, Complex[] Vectors, Complex[] Inverse) DiffractionEigen(string eigenPath, int dim, Complex[] potentialMatrix, string method, double voltage, double thickness, int direction) // 261203Cl 変更前
    private (Complex[] Values, Complex[] Vectors, Complex[] Alpha) DiffractionEigen(string eigenPath, int dim, Complex[] potentialMatrix, string method, double voltage, double thickness, int direction)
    {
        bool useNative = eigenPath == "native-checked";
        Complex[] values, vectors;
        if (useNative)
        {
            values = new Complex[dim]; vectors = new Complex[dim * dim];
            var status = NativeWrapper.EigenSolverChecked(dim, potentialMatrix, values, vectors, DiffractionCheckFlagsForTest?.Invoke(direction) ?? NativeWrapper.NumericCheckFlags.None);
            if (status != NativeWrapper.NativeSolveStatus.Ok)
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, status is NativeWrapper.NativeSolveStatus.NonFiniteInput or NativeWrapper.NativeSolveStatus.Args ? NumericStage.Input : NumericStage.Evd, status));
        }
        // 261203Cl 変更前: 検査 ABI がない DLL の EVD と逆行列。
        // if (eigenPath == "native-legacy")
        // {
        //     (values, vectors) = NativeWrapper.EigenSolver(dim, potentialMatrix);
        //     RequireFiniteDiffraction(values.AsSpan(0, dim), method, voltage, thickness, direction, "eigenvalue", NumericStage.Evd);
        //     RequireFiniteDiffraction(vectors.AsSpan(0, dim * dim), method, voltage, thickness, direction, "eigenvector element", NumericStage.Evd);
        //     inverse = NativeWrapper.Inverse(dim, vectors);
        // }
        else
        {
            RequireFiniteDiffraction(potentialMatrix.AsSpan(0, dim * dim), method, voltage, thickness, direction, "structure matrix element", NumericStage.Input);
            try
            {
                var evd = new DMat(dim, dim, potentialMatrix).Evd(Symmetricity.Asymmetric);
                values = ((DVec)evd.EigenValues).Values;
                vectors = ((DMat)evd.EigenVectors).Values;
            }
            catch (MathNet.Numerics.NonConvergenceException ex)
            {
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Evd, NativeWrapper.NativeSolveStatus.EvdNoConvergence), $"{ex.GetType().Name}: {ex.Message}; ");
            }
            RequireFiniteDiffraction(values.AsSpan(0, dim), method, voltage, thickness, direction, "eigenvalue", NumericStage.Evd);
            RequireFiniteDiffraction(vectors.AsSpan(0, dim * dim), method, voltage, thickness, direction, "eigenvector element", NumericStage.Evd);
        }
        return (values, vectors, SolveDiffractionBoundary(useNative, dim, vectors, method, voltage, thickness, direction));
    }

    /// <summary>261203Cl 追加: V を保存して Vα=e₀ を部分ピボット LU で解く。失敗には厚さと方位を付ける。</summary>
    internal Complex[] SolveDiffractionBoundary(bool useNative, int dim, Complex[] vectors, string method, double voltage, double thickness, int direction)
    {
        var alpha = new Complex[dim];
        double pivotRatio;
        if (useNative)
        {
            var incident = new Complex[dim]; incident[0] = Complex.One;
            var diag = new double[NativeWrapper.NumericDiagLength];
            var status = NativeWrapper.PartialPivLuSolveChecked(dim, vectors, incident, alpha, diag: diag);
            if (status != NativeWrapper.NativeSolveStatus.Ok)
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, status));
            pivotRatio = diag[0];
        }
        else
        {
            // try { inverse = ((DMat)vectorMatrix.Inverse()).Values; } // 261203Cl 変更前
            try
            {
                var lu = (Complex[])vectors.Clone(); // provider の LUFactor は入力を上書きする。伝播用の V は保存する
                var pivots = new int[dim];
                var provider = MathNet.Numerics.Providers.LinearAlgebra.LinearAlgebraControl.Provider;
                provider.LUFactor(lu, dim, pivots);
                double smallest = double.PositiveInfinity, largest = 0;
                for (int i = 0; i < dim; i++)
                {
                    double pivot = lu[i * dim + i].Magnitude;
                    if (pivot == 0 || !double.IsFinite(pivot))
                        throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, NativeWrapper.NativeSolveStatus.Singular));
                    smallest = Math.Min(smallest, pivot); largest = Math.Max(largest, pivot);
                }
                pivotRatio = smallest / largest;
                alpha[0] = Complex.One;
                provider.LUSolveFactored(1, lu, dim, pivots, alpha);
            }
            // catch (MathNet.Numerics.NativeInterfaceException ex) // 特異 (SingularUMatrixException) など // 261118Cl 変更前 (codex2 第 11 回: 全部を Singular と呼ぶのは広すぎる)
            catch (MathNet.Numerics.SingularUMatrixException ex) // 261118Cl 変更: 特異と分かる例外だけ Singular
            {
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, NativeWrapper.NativeSolveStatus.Singular), $"{ex.GetType().Name}: {ex.Message}; ");
            }
            catch (MathNet.Numerics.NativeInterfaceException ex) // 261118Cl 追加: ほかの数値の例外は原因 (型と文) を保って Unknown
            {
                throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, NativeWrapper.NativeSolveStatus.Unknown), $"{ex.GetType().Name}: {ex.Message}; ");
            }
            RequireFiniteDiffraction(alpha, method, voltage, thickness, direction, "boundary coefficient", NumericStage.Boundary);
        }
        // e₀ が極小ピボットの成分を励起しなくても、正規化した固有基底のピボット比の逆数が表せない場合は境界の失敗。
        // 精度に基づく新たな打切り値は設けず、表現可能な小さいピボットは従来どおり使う。
        if (!double.IsFinite(1.0 / pivotRatio))
            throw DiffractionFailed(method, voltage, thickness, new NumericFailure(0, direction, NumericStage.Boundary, NativeWrapper.NativeSolveStatus.NonFiniteSolve));
        return alpha;
    }
    private DiffractionEigenSettings? eigenSettings, pedEigenSettings; // 261106Ch 追加

    public DVec?[]? EigenValuesPED { get; set; }
    public DMat?[]? EigenVectorsPED { get; set; }
    // public DMat[] EigenVectorsInversePED { get; set; } // 261203Cl 変更前
    // 261210Cl 削除 (EigenVectorsInverse と同じく、約束どおり 1 版残したので消す)
    ///// <summary>261203Cl 追加 (作者の回答 12-03 23:4x「旧名を 1 版残す」): 旧い公開名の互換。読んだときにだけ <see cref="EigenVectorsPED"/> の各方位の逆行列を MathNet で作って返す
    ///// (読むたびに作り直す。反射の無い方位は null)。代入は計算に効かないので set は無い。次の版で消す</summary>
    //[System.Diagnostics.DebuggerBrowsable(System.Diagnostics.DebuggerBrowsableState.Never)] // 261204Cl 追加 (査読 wf_1ce256a1): 値の窓が読むと N² の逆行列を毎回作る
    //[Obsolete("The calculation no longer forms the inverses of EigenVectorsPED. This getter builds them on each read and will be removed in the next version.")]
    //public DMat[] EigenVectorsInversePED => EigenVectorsPED?.Select(v => v == null ? null : (DMat)v.Inverse()).ToArray();
    /// <summary>261203Cl 追加: PED の方位ごとの境界解 Vα=e₀。反射のない方位には解がない。</summary>
    [NonSerialized] private Complex[]?[]? pedBoundaryAlpha;

    [NonSerialized]
    public Beam[][]? BeamsPED;
    public double SemianglePED { get; set; }

    // public bool IsCBED_Busy => bwCBED is null || bwCBED.IsBusy; // 261118Cl 変更前
    public bool IsCBED_Busy => bwCBED is null || Volatile.Read(ref cbedActive) != 0 || bwCBED.IsBusy; // 261118Cl 変更 (単位 5): 受理から完了の通知の直前まで true
    public bool IsSTEM_Busy => bwSTEM is null || bwSTEM.IsBusy;
    public bool IsEBSDNew_Busy => bwEBSDNew is null || bwEBSDNew.IsBusy; // (260327Ch) 以後はこちらを EBSD の本命 worker の稼働状態として使う

    /// <summary>CBEDのディスク情報 Disks[Z(thickness)_index][G_index], EBSDのときは [Voltage][Z(thickness)_index]</summary>
    [XmlIgnore]
    public CBED_Disk?[]?[]? Disks { get; set; }

    [NonSerialized]
    public Beam[]? Beams;

    [NonSerialized]
    // public readonly BackgroundWorker bwCBED = new(); // 261111Cl 変更前
    public readonly BackgroundWorker bwCBED; // 261111Cl 変更: コンストラクタで作る (初期化子と二重に作っていた。BackgroundWorker はファイナライザ付きの Component)
    public event ProgressChangedEventHandler? CBED_ProgressChanged;
    public event RunWorkerCompletedEventHandler? CBED_Completed;

    [NonSerialized]
    // public readonly BackgroundWorker bwEBSDNew = new(); // (260327Ch) 旧 bwEBSD の後継としてこちらを EBSD の本命 worker にする // 261111Cl 変更前
    public readonly BackgroundWorker bwEBSDNew; // (260327Ch) 旧 bwEBSD の後継としてこちらを EBSD の本命 worker にする // 261111Cl 変更: コンストラクタで作る (二重に作っていた)
    public event ProgressChangedEventHandler? EBSD_ProgressChanged;
    public event RunWorkerCompletedEventHandler? EBSD_Completed;

    [NonSerialized]
    // public readonly BackgroundWorker bwSTEM = new(); // 261111Cl 変更前
    public readonly BackgroundWorker bwSTEM; // 261111Cl 変更: コンストラクタで作る (二重に作っていた)
    public event ProgressChangedEventHandler? StemProgressChanged;
    public event RunWorkerCompletedEventHandler? StemCompleted;

    //260801Cl 変更前: public (...) ResultSTEM; (public field) + public StemEdxResult ResultEDX + public long StemLastRunId (v0a の隣接 3 代入は CLR 的に原子的でなかった)
    //260801Cl 変更 (codex 20巡、設計書 §5.5): primary は StemSimulationResult の単一参照を Volatile.Write で一度だけ公開。
    //失敗・cancel した run は公開されない (以前の成功結果が残る)。StemEdxResult/ResultEDX/StemLastRunId は廃止 (EdxSignals/RunId へ)。
    private StemSimulationResult? _resultStem;

    /// <summary>260801Cl 追加: STEM run の primary 結果 (設計書 §5.5)。worker 終端で一度だけ公開。EDX off の run では EdxSignals が空配列</summary>
    public StemSimulationResult? ResultStem => Volatile.Read(ref _resultStem);

    /// <summary>legacy 互換 view (Result_STEM_Ela[thickness][defocus])。ResultStem から導出 (未実行時は default = ImageBoth null)</summary>
    public (Size Size, double Resolution, double[]? Thicknesses, double[]? Defocusses, Matrix3D? rot, double[][][]? ImageBoth, double[][][]? ImageEla, double[][][]? ImageTDS) ResultSTEM
    {
        get
        {
            var r = Volatile.Read(ref _resultStem);
            return r is null ? default : (r.Size, r.Resolution, r.Thicknesses, r.Defocusses, r.Rotation, r.ImageBoth.Planes, r.ImageEla.Planes, r.ImageTDS.Planes);
        }
    }
    private long _stemRunCounter;

    /// <summary>HRTEM の像。Image[thickness][defocus][pixel] (261230Cl 訂正)</summary>
    public (Size Size, double Resolution, double[]? Thicknesses, double[]? Defocusses, Matrix3D? rot, double[][][]? Image) ResultHRTEM;

    public (int Width, int Height, double Resolution, double[][][]? Image) Result_Potential;

    #endregion

    #region コンストラクタ

    static BetheMethod()
    {
        EigenEnabled = NativeWrapper.Enabled;
        //260711Cl 廃止: provider 初期化は MathNetProviderManager.Initialize へ一元化 (エントリポイントから明示呼び出し)。
        //無条件 probe は (1) GUI のメニュー状態と実 provider の食い違い、(2) MKL が既定 MaxDoP (=論理コア数) を
        //内部スレッド数として固定しロードされるオーバーサブスクリプション、の2つの問題があった (codex 調査)
        //BlasEnabled = MathNet.Numerics.Control.TryUseNativeOpenBLAS();
        //MklEnabled = MathNet.Numerics.Control.TryUseNativeMKL();
        //CudaEnabled = MathNet.Numerics.Control.TryUseNativeCUDA();
    }
    public BetheMethod(Crystal crystal)
    {
        Crystal = crystal;
        crystal?.RegisterSolver(this); // 261129Cl 追加 (コード 8): 構造の編集の完了 (Crystal.NotifyStructureChanged) で U と固有解の再利用の条件を捨てるため

        bwCBED = new BackgroundWorker
        {
            WorkerSupportsCancellation = true,
            WorkerReportsProgress = true
        };
        bwCBED.RunWorkerCompleted += Cbed_RunWorkerCompleted;
        bwCBED.ProgressChanged += Cbed_ProgressChanged;
        bwCBED.DoWork += cbed_DoWork;

        bwEBSDNew = new BackgroundWorker
        {
            WorkerSupportsCancellation = true,
            WorkerReportsProgress = true
        };
        bwEBSDNew.RunWorkerCompleted += Ebsd_RunWorkerCompleted;
        bwEBSDNew.ProgressChanged += Ebsd_ProgressChanged;
        bwEBSDNew.DoWork += ebsdNew_DoWork; // (260327Ch) ebsdNew_DoWork を EBSD の本命 worker として配線する

        bwSTEM = new BackgroundWorker
        {
            WorkerSupportsCancellation = true,
            WorkerReportsProgress = true,
        };
        bwSTEM.RunWorkerCompleted += Stem_RunWorkerCompleted;
        bwSTEM.ProgressChanged += Stem_ProgressChanged;
        bwSTEM.DoWork += StemDoWork;
    }
    #endregion

    #region CBED
    private void Cbed_ProgressChanged(object? sender, ProgressChangedEventArgs e) => CBED_ProgressChanged?.Invoke(sender, e);

    // private void Cbed_RunWorkerCompleted(object sender, RunWorkerCompletedEventArgs e) => CBED_Completed?.Invoke(sender, e); // 261118Cl 変更前
    /// <summary>261118Cl 変更 (codex2 第 3・4 回の単位 5): 成功した run の結果 (<see cref="CbedSimulationResult"/>、e.Result) を公開してから門を開け、通知する。
    /// 互換のため、所有元の <see cref="Disks"/> と CBED の結果のプロパティ (Cbed*) にも写す (取消・失敗では前回の値のまま)。
    /// 公開の段で例外が出ても、門は必ず開けて通知する (その例外を Error に持つ引数で)</summary>
    private void Cbed_RunWorkerCompleted(object? sender, RunWorkerCompletedEventArgs e)
    {
        var args = e;
        try
        {
            if (e.Error is null && !e.Cancelled && e.Result is CbedSimulationResult r)
            {
                // Disks = r.Disks; // 261118Cl 変更前
                if (bwEBSDNew is null || !bwEBSDNew.IsBusy) Disks = r.Disks; // 261118Cl 変更 (codex2 第 6 回): 同じ所有元で EBSD が走っている間は、その Disks を置き換えない (CBED の結果は ResultCbed にある)
                CbedBeamSelectionUsed = r.Used;
                CbedBeamSelectionFallbackReason = r.FallbackReason;
                CbedBeamSelectionDetail = r.Detail;
                CbedSymmetryDetail = r.SymmetryDetail;
                Array.Copy(r.StageSeconds, CbedDressedTailStageSeconds, Math.Min(r.StageSeconds.Length, CbedDressedTailStageSeconds.Length));
                Volatile.Write(ref resultCbed, r); // 正本は最後に書く (これが新しければ、上の写しも新しい)
            }
        }
        catch (Exception ex) { args = new RunWorkerCompletedEventArgs(null, ex, false); }
        finally
        {
            Volatile.Write(ref cbedActive, 0); // 通知の前に門を開ける (完了で次の run を始める使い方を保つ。結果は公開済み)
            CBED_Completed?.Invoke(sender, args);
        }
    }

    /// <summary>261118Cl 追加 (単位 5): <see cref="RunCBED"/> が受理した run の情報。ValidDirectionCount は円の中の方向の数 (進捗の分母)</summary>
    public sealed record CbedRunInfo(long RunId, int DirectionCount, int ValidDirectionCount);

    // 261221Ch 追加: SymmetryDetail は対称を使ったときだけ埋める (MCP の既存の記録を保つ)。
    public enum CbedSymmetrySkipReason { None, Disabled, NonLocalAbsorption, TensorAbsorption, NoVerifiedMapping }

    /// <summary>261118Cl 追加 (単位 5): 成功した CBED の run の結果 (完了の通知の e.Result、<see cref="ResultCbed"/>)。
    /// Beams は CBED の出射のビーム (SAED の <see cref="Beams"/> とは別)。BeamDirections・Thicknesses は受理の時点の写し。
    /// AccVoltage・BaseRotation は計算した条件 (研究用の道具が着衣の部品を同じ条件で呼ぶため)。Detail は着衣で解いたときだけ (それ以外は "")</summary>
    public sealed record CbedSimulationResult(long RunId, CBED_Disk[][] Disks, Beam[] Beams, Vector3DBase[] BeamDirections, double[] Thicknesses,
        int ValidDirectionCount, bool LACBED, CbedBeamSelectionMethod Requested, CbedBeamSelectionMethod Used, string? FallbackReason, string Detail,
        string SymmetryDetail, double[] StageSeconds, string Solver, double AccVoltage, Matrix3D BaseRotation)
    {
        /// <summary>261118Cl 追加 (codex2 第 7・8 回の順の 4): この run の数値の状態の集計 (検査つきの伝播の段ごとの数・最終の振幅の有限性)</summary>
        public NumericRunStats NumericStats { get; init; } = null!;
        /// <summary>261202Cl 追加 (B1 の続き): 異方性の原子の吸収に実際に使った形。"" = 異方性の原子が無い、または従来 (DirectionalB)。
        /// Tensor で解いたときは節点の数と刻み、着衣の裾の新方式で解いたときは従来のまま解いた旨</summary>
        public string AbsorptionDetail { get; init; } = "";
        public CbedSymmetrySkipReason SymmetrySkipReason { get; init; } // 261221Ch 追加
        /// <summary>270102Cl 追加: この run の計算の記録 (保存する図・表に付ける)</summary>
        public RunInfo Run { get; init; } = null!;
    }
    /// <summary>261202Cl 追加 (B1 の続き): CBED の異方性の吸収の形 (受理のときに全体の設定 <see cref="AnisotropicAbsorption"/> を写す。専用の BetheMethod だけが使う)</summary>
    private AnisotropicAbsorptionModel cbedAnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB;
    /// <summary>261202Cl 追加 (B1 の続き): この run の <see cref="CbedSimulationResult.AbsorptionDetail"/></summary>
    private string cbedAbsorptionDetail = "";
    /// <summary>261118Cl 追加 (試験専用): CBED の検査つきの伝播に渡す旗 (<see cref="NativeWrapper.NumericCheckFlags.TestForceNoConvergence"/> で未収束を起こす)。専用の BetheMethod へ写す</summary>
    internal NativeWrapper.NumericCheckFlags CbedCheckFlagsForTest { get; set; }
    /// <summary>261118Cl 追加 (試験専用、codex2 第 10 回): CBED の円盤を組んだ直後 (公開の前の有限性の検査の前) に呼ぶ。異常値を注入して場所つきの失敗を確かめる。専用の BetheMethod へ写す</summary>
    internal Action<CBED_Disk[][]>? CbedCompiledDisksHookForTest { get; set; }
    /// <summary>261118Cl 追加 (試験専用): STEM の検査つきの伝播に渡す旗。STEM の専用の BetheMethod へ写す</summary>
    internal NativeWrapper.NumericCheckFlags StemCheckFlagsForTest { get; set; }
    /// <summary>261118Cl 追加 (試験専用、codex2 第 10 回): STEM の旧経路 (全スライスを物化しない) でスライスの透過係数を作り直した直後に呼ぶ (tc_k, 厚さの番号, スライスの番号)。
    /// 非弾性の計算に渡す前の検査に異常値を注入する</summary>
    internal Action<System.Numerics.Complex[], int, int>? StemRegeneratedSliceHookForTest { get; set; }
    /// <summary>261118Cl 追加 (試験専用、codex2 第 9 回): 平行ビーム・PED の検査つきの EVD に渡す旗 (方位の番号 → 旗。平行ビームは −1)</summary>
    internal Func<int, NativeWrapper.NumericCheckFlags>? DiffractionCheckFlagsForTest { get; set; }
    /// <summary>261130Cl 追加 (試験専用、コード 8・codex2 第 15 回): SAED・PED でポテンシャル行列を作った直後に呼ぶ (引数は "SAED" / "PED")。
    /// 計算の途中で構造を編集・通知したときに、その計算の完了が次の計算に古い解を残さないことを試す</summary>
    internal Action<string>? AfterPotentialMatrixHookForTest { get; set; }
    /// <summary>261201Cl 追加 (試験専用): getU がキャッシュに外れて評価を始めるときに呼ぶ。評価の回数と、評価の途中の Clear (世代の差し替え) を試す</summary>
    internal Action? EvaluateUHookForTest { get; set; }

    /// <summary>261118Cl 追加 (単位 5): 最後に成功した CBED の結果 (取消・失敗では前回のまま)。<see cref="RunCBED"/> の releasePreviousResult で手放せる</summary>
    public CbedSimulationResult? ResultCbed => Volatile.Read(ref resultCbed);
    [NonSerialized] private CbedSimulationResult? resultCbed;
    /// <summary>261118Cl 追加 (単位 5): 受理の門 (0 = 空き、1 = 受理から完了の通知まで)。最初の書き込みの前に CompareExchange で取る</summary>
    private int cbedActive;
    private long cbedRunCounter;
    /// <summary>261118Cl 追加 (codex2 第 6 回): 受理から起動までの間に来た取消の印</summary>
    private int cbedCancelPending;

    /// <summary>261118Cl 追加 (単位 5): 方向の正方格子の i 番目が円の中か (RunCBED の数え上げと cbed_DoWork で同じ判定を使い、受理のときの数と worker が選ぶ方向を食い違わせない)</summary>
    private static bool CbedInside(int i, int width)
    {
        double radius = width / 2.0;
        return (i % width - radius + 0.5) * (i % width - radius + 0.5) + (i / width - radius + 0.5) * (i / width - radius + 0.5) <= radius * radius;
    }

    public void CancelCBED()
    {
        // if (bwCBED.IsBusy) // 261118Cl 変更前 (2 行)
        //     bwCBED.CancelAsync();
        // 261118Cl 変更 (codex2 第 6 回): 受理 (門) から RunWorkerAsync までの間の取消も失わない (印を残し、起動の直後に当てる)
        if (bwCBED.IsBusy) bwCBED.CancelAsync();
        else if (Volatile.Read(ref cbedActive) != 0) Volatile.Write(ref cbedCancelPending, 1);
    }

    /// <param name="voltage">加速電圧(kV)</param>
    /// <param name="rotation">基準となる方位</param>
    /// <param name="thickness">厚みの配列</param>
    /// <param name="beamDirections">入射ビームの方向の配列 (正方格子の並び) (261230Cl 訂正)</param>
    /// <param name="beamSelection">261118Cl 追加: ビーム選択の方式 (null なら所有元の <see cref="CbedBeamSelection"/>)</param>
    /// <param name="dressedTail">261118Cl 追加: 着衣の設定 (null なら所有元の <see cref="CbedDressedTail"/>)</param>
    /// <param name="releasePreviousResult">261118Cl 追加: true なら受理の時点で前回の結果 (<see cref="ResultCbed"/>・<see cref="Disks"/>) を手放す
    /// (結果を完了の処理で使い切る Spot ID が、次の run の間に前回の大きな配列を持ち続けないように)</param>
    /// <param name="spots">261221Ch 追加: Spot ID v2 の規格化した観測。指定時は全方向を直接採点し、完了通知に CbedSpotFit を返す。</param>
    /// <returns>261118Cl 追加: 受理した run の情報 (進捗の分母 = ValidDirectionCount)</returns>
    // 261118Cl 旧シグネチャ: public void RunCBED(int maxNumOfBloch, double voltage, Matrix3D rotation, double[] thickness, Vector3DBase[] beamDirections, bool LACBED, Solver solver = Solver.Auto, int thread = 1)
    // 261118Cl 変更 (codex2 第 3・4 回の単位 5): 以前は受理の前に所有元の MaxNumOfBloch・AccVoltage・BaseRotation・BeamDirections・Thicknesses を書き、
    //   方向と厚さは呼び出し側の配列をそのまま持っていた (二重起動の判定も無く、走っている worker が途中で新しい値を読みえた。SAED・EBSD の入力も上書きした)。
    //   今は引数を検査し、門 (cbedActive) を取ってから、結晶と入力と設定の写しを持つ専用の BetheMethod を作って、その上で計算する (ALCHEMI の PrepareAlchemi と同じ形)。
    //   進捗・取消・完了の通知は所有元の bwCBED が担う (cbed_DoWork が専用の BetheMethod へ転送する)。所有元に書くのは進捗の分母 RotationArrayValidLength だけ
    // 261221Ch 変更前
    // public CbedRunInfo RunCBED(int maxNumOfBloch, double voltage, Matrix3D rotation,
        // double[] thickness, Vector3DBase[] beamDirections, bool LACBED, Solver solver = Solver.Auto, int thread = 1,
        // CbedBeamSelectionMethod? beamSelection = null, CbedDressedTailSettings? dressedTail = null, bool releasePreviousResult = false)
    public CbedRunInfo RunCBED(int maxNumOfBloch, double voltage, Matrix3D rotation,
        double[] thickness, Vector3DBase[] beamDirections, bool LACBED, Solver solver = Solver.Auto, int thread = 1,
        CbedBeamSelectionMethod? beamSelection = null, CbedDressedTailSettings? dressedTail = null, bool releasePreviousResult = false,
        (int H, int K, int L, double Intensity)[]? spots = null) // 261221Ch 追加
    {
        // MaxNumOfBloch = maxNumOfBloch; // 261118Cl 変更前 (5 行)
        // AccVoltage = voltage;
        // BaseRotation = new Matrix3D(rotation);
        // BeamDirections = beamDirections;
        // Thicknesses = thickness;
        // bwCBED.RunWorkerAsync((LACBED, solver, thread));

        // (a) 引数の検査 (ここでは何も書かない)。261118Cl (codex2 第 6 回): 先に写し、写した値を検査する (検査と写しの間の呼び出し側の編集がすり抜けない)
        ArgumentNullException.ThrowIfNull(rotation); ArgumentNullException.ThrowIfNull(thickness); ArgumentNullException.ThrowIfNull(beamDirections);
        // 261221Ch 追加: 直接採点は Spot ID v2 の従来の基底・方向格子に限る。
        if (spots != null && (LACBED || (beamSelection ?? CbedBeamSelection) != CbedBeamSelectionMethod.Legacy))
            throw new ArgumentException("Spot refinement requires the conventional CBED beam selection.", nameof(spots));
        if (!(voltage > 0) || !double.IsFinite(voltage)) throw new ArgumentOutOfRangeException(nameof(voltage), voltage, "voltage must be positive and finite");
        var dirsCopy = beamDirections.Select(d => d is null ? null : new Vector3DBase(d.X, d.Y, d.Z)).ToArray();
        double[] thickCopy = [.. thickness];
        var rotCopy = new Matrix3D(rotation);
        if (thickCopy.Length == 0 || thickCopy.Any(t => !double.IsFinite(t))) throw new ArgumentException("thickness must have at least one finite value", nameof(thickness));
        int n = dirsCopy.Length, width = (int)Math.Round(Math.Sqrt(n));
        if (n == 0 || width * width != n) throw new ArgumentException($"the number of beam directions ({n}) must be a positive square number", nameof(beamDirections));
        // 261118Cl 変更 (レビュー wf_f13be5ce-81b): 有限で 0 でないことを求めるのは円の中 (計算する) の方向だけ。円の外の方向は計算しないので、
        //   収束半角が大きく四隅が NaN になる格子 (以前は計算できた) も受け付ける。null はどこでも拒む (位置の計算で読む)
        for (int i = 0; i < n; i++)
        {
            var d = dirsCopy[i];
            if (d is null) throw new ArgumentException("beam directions must not contain null", nameof(beamDirections));
            if (CbedInside(i, width) && (!double.IsFinite(d.X) || !double.IsFinite(d.Y) || !double.IsFinite(d.Z) || d.Length2 == 0))
                throw new ArgumentException("each beam direction inside the disk must be a finite non-zero vector", nameof(beamDirections));
        }
        if (new[] { rotCopy.E11, rotCopy.E12, rotCopy.E13, rotCopy.E21, rotCopy.E22, rotCopy.E23, rotCopy.E31, rotCopy.E32, rotCopy.E33 }.Any(x => !double.IsFinite(x)))
            throw new ArgumentException("rotation must be finite", nameof(rotation));

        // (b) 二重起動の判定 (最初の書き込みの前)
        if (bwCBED is null) throw new InvalidOperationException("the CBED worker is not available (deserialized instance)");
        if (Interlocked.CompareExchange(ref cbedActive, 1, 0) != 0) throw new InvalidOperationException("a CBED calculation is already running on this crystal");
        Volatile.Write(ref cbedCancelPending, 0); // 261118Cl 追加 (codex2 第 6 回)
        try
        {
            var dirs = dirsCopy; // 261118Cl 変更 (codex2 第 6 回): 検査した写し
            int valid = 0; for (int i = 0; i < n; i++) if (CbedInside(i, width)) valid++;
            var worker = new BetheMethod(new Crystal(Crystal))
            {
                pinnedRunSettings = RunSettings.Capture(),
                MaxNumOfBloch = maxNumOfBloch, AccVoltage = voltage, BaseRotation = rotCopy, BeamDirections = dirs, Thicknesses = thickCopy, // 261118Cl 変更: 検査した写し
                Surface = new Vector3D(Surface.X, Surface.Y, Surface.Z), UseLocalSurfacePerBeamDirection = UseLocalSurfacePerBeamDirection,
                // 261221Ch 変更前
                // UseNonLocalAbsorption = UseNonLocalAbsorption, CbedLegacyUseSymmetry = CbedLegacyUseSymmetry,
                UseNonLocalAbsorption = UseNonLocalAbsorption, CbedLegacyUseSymmetry = spots == null && CbedLegacyUseSymmetry,
                cbedSpots = spots == null ? null : [.. spots], CbedSpotScoreHookForTest = CbedSpotScoreHookForTest, // 261221Ch 追加
                CbedBeamSelection = beamSelection ?? CbedBeamSelection, CbedDressedTail = dressedTail ?? CbedDressedTail ?? CbedDressedTailDefaults,
                CbedMemoryBudgetOverride = CbedMemoryBudgetOverride,
                DressedTailMemoryForTest = DressedTailMemoryForTest, // 261220Ch: 試験で固定した物理メモリを CBED の作業用の写しにも渡す。
                CbedCheckFlagsForTest = CbedCheckFlagsForTest, // 261118Cl 追加 (試験専用)
                cbedAnisotropicAbsorption = AnisotropicAbsorption, // 261202Cl 追加 (B1 の続き): 異方性の吸収の形を受理のときに固定する
                CbedCompiledDisksHookForTest = CbedCompiledDisksHookForTest, // 261118Cl 追加 (試験専用、codex2 第 10 回)
            };
            long runId = Interlocked.Increment(ref cbedRunCounter);
            RotationArrayValidLength = valid; // 進捗の分母 (最初の進捗より前に決まる)
            // if (releasePreviousResult) { Volatile.Write(ref resultCbed, null); Disks = null; } // 261118Cl 変更前 (起動の前に手放し、所有元の Disks が EBSD のものでも消していた)
            bwCBED.RunWorkerAsync((LACBED, solver, thread, worker, runId));
            // 261118Cl 変更 (codex2 第 6 回): 起動できた後に手放す。所有元の Disks は前回の CBED の配列と同じときだけ消す (同じ所有元の EBSD の Disks は残す)
            if (releasePreviousResult)
            {
                var prev = Volatile.Read(ref resultCbed);
                Volatile.Write(ref resultCbed, null);
                if (prev != null && ReferenceEquals(Disks, prev.Disks)) Disks = null;
            }
            if (Interlocked.Exchange(ref cbedCancelPending, 0) != 0) bwCBED.CancelAsync(); // 受理から起動までの間に来た取消
            return new CbedRunInfo(runId, n, valid);
        }
        catch
        {
            Volatile.Write(ref cbedActive, 0);
            throw;
        }
    }

    // 261221Ch 追加: 通常・着衣とも 000 は先頭。全反射が必要なのは伝播とその検査まで。
    private static Complex[] CbedDirectBeam(Complex[] wave, int beams, int thicknesses)
    {
        var direct = new Complex[thicknesses];
        for (int t = 0; t < thicknesses; t++) direct[t] = wave[t * beams];
        return direct;
    }

    private unsafe void cbed_DoWork(object? sender, DoWorkEventArgs e)
    {
        // var (LACBED, solver, thread) = ((bool, Solver, int))e.Argument; // 261118Cl 変更前
        // 261118Cl 変更 (単位 5): 所有元の bwCBED の DoWork から、専用の BetheMethod へ転送する (STEM の StemDoWork と同じ形)。
        //   下の bwCBED は sender (所有元の worker) を指す局所の変数で、フィールドを隠す (進捗と取消を所有元の worker で通す)
        var (LACBED, solver, thread, worker, runId) = ((bool, Solver, int, BetheMethod, long))e.Argument!;
        if (!ReferenceEquals(worker, this)) { worker.cbed_DoWork(sender, e); return; }
        var bwCBED = (BackgroundWorker)sender!;
        // 261118Cl 追加 (codex2 第 7・8 回の順の 4): native の使用と検査つきの入口は開始時に 1 度だけ読む。Eigen_Eigen は検査つきの伝播 (EVD・α・出力の状態)、
        //   どの経路でも最終の振幅の有限性を確かめ、失敗はその方向で NumericFailureException で止める (完了の Error。画面は文を状態の欄に出す)
        bool eigenEnabled = EigenEnabled;
        bool cbedChecked = eigenEnabled && NativeWrapper.NumericChecksAvailable;
        var cbedCheckFlags = CbedCheckFlagsForTest;
        var numeric = new NumericRunStatsCollector("CBED") { RawCapable = false };
        var threadLocalNumeric = new ThreadLocal<NumericStatsAccumulator>(() => new NumericStatsAccumulator(), true);

        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
        uDictionary.Clear(); // 261014Cl 追加: getU は電圧に依らない鍵で貯めるので、U0 を読む前に空にする (前の電圧・MeanAbsorptionLengthNm の最後のエネルギーの値を使わない)
        var u0 = getU(AccVoltage).Real.Real;
        var vecK0 = getVecK0(kvac, u0);
        // 261110Cl 移動 (codex2 第 37 回): 従来の準備 (Find_gVectors・ポテンシャル行列・進捗の刻み) は、新方式を試した後、従来で解くときだけ行う (下の「従来の準備」)

        //有効なRotationだけを選択
        int width = (int)Math.Sqrt(BeamDirections!.Length);
        // double radius = width / 2.0; // 261118Cl 変更前 (2 行)
        // bool inside(int i) => (i % width - radius + 0.5) * (i % width - radius + 0.5) + (i / width - radius + 0.5) * (i / width - radius + 0.5) <= radius * radius;
        bool inside(int i) => CbedInside(i, width); // 261118Cl 変更 (単位 5): RunCBED の数え上げと同じ判定
        var beamDirectionsValid = BeamDirections.Where((rot, i) => inside(i)).ToList();

        RotationArrayValidLength = beamDirectionsValid.Count;

        //進捗状況報告用の各種定数を初期化
        int count = 0;

        #region solver, thread の設定
        // if (solver == Solver.Auto || (!EigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更前
        if (solver == Solver.Auto || (!eigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更: 入口で読んだ値
        {
            // if (EigenEnabled) // 261118Cl 変更前
            if (eigenEnabled) // 261118Cl 変更
                (solver, thread) = (Solver.MtxExp_Eigen, ProcessorCount);
            else
                //(solver, thread) = (Solver.Eigen_MKL, MklEnabled ? Math.Max(1, ProcessorCount / 4) : ProcessorCount);//260712Cl 注: PC/4 は MKL 内側無制限時代の名残だが、CBED は大 N があり得るため EVD scratch のメモリ増を考慮し、代表的な大 N でのベンチ後に PC 化を判断 (codex 助言)。EBSD/STEM fallback は PC 化済み // 261203Cl 変更前
                (solver, thread) = (Solver.Eigen_MKL, ProcessorCount); // 261203Cl 変更: MKL の provider の廃止 (MklEnabled は常に false)。ここへ来るのは native の無い環境だけで、MathNet の managed で解く
        }
        //260711Cl 追加: MtxExp 経路は等間隔厚み前提 (native は tStart+tStep しか受けず、ゼロ間隔は第1列以降が書かれない)。
        //不等間隔・ゼロ間隔の厚み列は厳密な EVD 系 solver へ振り替える (NativeWrapper.CBEDSolver 側にも防御ガードあり)。
        //ここで振り替えることで reportString (進捗表示) も実際に使う solver と一致する
        if ((solver == Solver.MtxExp_Eigen || solver == Solver.MtxExp_MKL) && !NativeWrapper.IsUniformThickness(Thicknesses!))
            // solver = EigenEnabled ? Solver.Eigen_Eigen : Solver.Eigen_MKL; // 261118Cl 変更前
            solver = eigenEnabled ? Solver.Eigen_Eigen : Solver.Eigen_MKL; // 261118Cl 変更: 入口で読んだ値
        var reportString = $"{SolverLabel(solver)}{thread}"; //260611Cl 旧: $"{solver}{thread}" (MKL 不在時の managed 実行を可視化)
        // 261118Cl 追加: 経路の記録
        numeric.IntegratorBackend = solver == Solver.Eigen_Eigen && eigenEnabled ? (cbedChecked ? "native-checked" : "native-legacy")
            : solver == Solver.MtxExp_Eigen && eigenEnabled ? "native-matexp" : solver == Solver.Eigen_MKL ? "managed-MathNet-evd" : "managed-MathNet-matexp";
        // numeric.EvdBackend = numeric.IntegratorBackend; // 261118Cl (1 時間より前の版)
        numeric.EvdBackend = solver is Solver.MtxExp_Eigen or Solver.MtxExp_MKL ? "none (matrix exponential, output checked)" : numeric.IntegratorBackend; // 261118Cl 変更 (codex2 第 9 回): 行列指数は EVD を使わない
        #endregion

        // 261110Cl 追加: ビーム選択の新方式 (着衣つきの裾、区画で着衣を使い回す)。要求され、使える条件なら Beams と方向ごとの振幅を差し替える (使えなければ従来へ戻して理由を残す)
        CbedBeamSelectionUsed = CbedBeamSelectionMethod.Legacy;
        Complex[]?[]? dressedAmplitudes = null;
        if (CbedBeamSelection == CbedBeamSelectionMethod.DressedTail)
        {
            var (dBeams, dAmp) = SolveCbedDressedTail(kvac, u0, beamDirectionsValid!, Thicknesses!, thread, solver, () => bwCBED.CancellationPending,
                // 261221Ch 変更前
                // c => { if (c % 50 == 0) bwCBED.ReportProgress(c, "Dressed tail "); });
                c => { if (c % 50 == 0) bwCBED.ReportProgress(c, "Dressed tail "); }, directOnly: LACBED); // 261221Ch
            if (bwCBED.CancellationPending) { e.Cancel = true; return; } // 261110Cl (codex2 第 37 回): 取り消されたらディスクを組み立てない
            if (dBeams != null) { Beams = dBeams; dressedAmplitudes = dAmp; CbedBeamSelectionUsed = CbedBeamSelectionMethod.DressedTail; numeric.IntegratorBackend = numeric.EvdBackend = "dressed-tail (not checked)"; } // 261118Cl: 新方式は検査の経路を通らない
        }
        else CbedBeamSelectionFallbackReason = null;

        // 従来の準備 (261110Cl: 新方式で解いたときは行わない)
        DVec? psi0 = null; Complex[]? potentialMatrix = null; int progressStep = 5;
        CbedAbsorptionNodes? absorptionNodes = null; // 261202Cl 追加 (B1 の続き): Tensor の吸収の節点の表 (null = 従来の V を全方向で使う)
        cbedAbsorptionDetail = "";
        if (dressedAmplitudes == null)
        {
            //計算対象のg-Vectorsを決める。indexが小さく、かつsg(励起誤差)の小さいg-vectorを抽出する
            Beams = Find_gVectors(BaseRotation!, vecK0);

            //入射面での波動関数を定義
            // psi0 = new DVec([.. ValueEnumerable.Range(0, Beams.Length).Select(g => g == 0 ? One : 0)]); // 261111Cl 変更前
            psi0 = new DVec([.. Enumerable.Range(0, Beams.Length).Select(g => g == 0 ? One : 0)]); // 261111Cl 変更: ZLinq を外したので標準 LINQ
            //ポテンシャルマトリックスを初期化
            uDictionary.Clear();
            // potentialMatrix = getPotentialMatrix(Beams); // 261202Cl 変更前: Tensor のときも従来の V を作っていた (使わない)
            // 261202Cl 追加 (B1 の続き、設計書 §8): Tensor のとき、異方性の原子があれば、吸収を内部入射方向の節点の表から方向ごとに補間する (弾性の部分は従来と同じ)。
            //  中心は公称の入射 (0, 0, −1) を明示して画素と同じ関数で内部入射方向へ写す (局所法線のとき、方向を省いた getVecK0 は別の法線を使う。codex2 第 44 回)。
            //  結果の各ビームの Uimag は円盤の公称の中心の向きの U′(+g) にする (スポットの詳細情報・CSV)
            if (cbedAnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor
                && GetTensorAbsorption(AccVoltage, pinnedRunSettings?.Ion ?? _elasticIonModel, pinnedRunSettings?.Absorption ?? AbsorptionElasticModel) is { } tensor)
            {
                bwCBED.ReportProgress(0, "Absorption nodes");
                var toCrystal = BaseRotation!.Inverse();
                absorptionNodes = new CbedAbsorptionNodes(this, Beams, tensor, toCrystal * getVecK0(kvac, u0, new Vector3DBase(0, 0, -1)), [.. beamDirectionsValid.Select(d => toCrystal * getVecK0(kvac, u0, d))], () => bwCBED.CancellationPending);
                if (bwCBED.CancellationPending) { e.Cancel = true; return; } // 未完成の表は使わない
                absorptionNodes.SetCenterUimag(Beams);
                cbedAbsorptionDetail = $"tensor absorption: {absorptionNodes.NodeCount} nodes ({CbedAbsorptionNodes.Step * 1e3:g3} mrad)"
                    + (absorptionNodes.Direct ? $"; the node table exceeds {CbedAbsorptionNodes.NodeByteLimit >> 20} MiB, so every direction is computed directly"
                    : absorptionNodes.DirectDirections > 0 ? $"; {absorptionNodes.DirectDirections} directions more than 60 degrees from the disk center are computed directly" : "")
                    + "; U'g in the spot table is the value at the disk center";
            }
            else
                potentialMatrix = getPotentialMatrix(Beams); // 261202Cl 変更: 従来の V は従来の吸収のときだけ作る
            progressStep = Beams.Length switch
            {
                < 100 => 400,
                < 200 => 200,
                < 300 => 50,
                _ => 5
            };
        }
        // 261202Cl 追加 (B1 の続き): 着衣の裾の新方式は別の固有問題を作るので、吸収は従来の形のまま (Tensor を選んでいて異方性の原子があれば、その旨を結果に残す)
        else if (cbedAnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor
            && GetTensorAbsorption(AccVoltage, pinnedRunSettings?.Ion ?? _elasticIonModel, pinnedRunSettings?.Absorption ?? AbsorptionElasticModel) != null)
            cbedAbsorptionDetail = "directional B (the dressed-tail beam selection keeps the previous absorption)";

        int bLen = Beams!.Length, tLen = Thicknesses!.Length;
        var directionPotential = absorptionNodes == null ? null : new ThreadLocal<Complex[]>(() => new Complex[bLen * bLen]); // 261202Cl 追加 (B1 の続き): 方向ごとの V (長さちょうど N²。getEigenMatrix は長さが違うと従来の V を作り直す)
        var toCrystalDir = BaseRotation!.Inverse(); // 261202Cl 追加: 内部入射方向を結晶のデカルトへ戻す
        // 261221Ch 変更: 通常の CBED は既定で検査。着衣の裾は専用の差の表を検査して展開済み。
        // 従来法へ戻った場合も、実際に使う基底・吸収で改めて判定する。
        var symmetrySkip = dressedAmplitudes != null
            ? (CbedDressedTail.UseSymmetry ? CbedSymmetrySkipReason.None : CbedSymmetrySkipReason.Disabled)
            : !CbedLegacyUseSymmetry ? CbedSymmetrySkipReason.Disabled
            : UseNonLocalAbsorption ? CbedSymmetrySkipReason.NonLocalAbsorption
            : absorptionNodes != null ? CbedSymmetrySkipReason.TensorAbsorption
            : CbedSymmetrySkipReason.None;
        if (dressedAmplitudes == null) CbedSymmetryDetail = ""; // 新方式で解いたときは SolveCbedDressedTail が入れた値のまま
        (string Name, int[] DirMap, int[] BeamMap, (double, double, double) W, int[] K)[] legOps = [];
        int[]? legRep = null; (int rep, int op)[]? legMap = null;
        // if (dressedAmplitudes == null && CbedLegacyUseSymmetry) // 261111Cl 変更前
        // if (dressedAmplitudes == null && CbedLegacyUseSymmetry && !UseNonLocalAbsorption) // 261111Cl 変更: 非局所の吸収 (U' が g と h の組に依る) では判定が単独の g の U しか照合しないので使わない // 261202Cl 変更前
        // 261221Ch 変更前
        // if (dressedAmplitudes == null && CbedLegacyUseSymmetry && !UseNonLocalAbsorption && absorptionNodes == null) // 261202Cl 変更 (B1 の続き): Tensor の吸収は方向ごとに V が変わり、判定が照合する 1 枚の V と違うので使わない
        if (dressedAmplitudes == null && symmetrySkip == CbedSymmetrySkipReason.None) // 261221Ch 変更
        {
            var bIdx = new Dictionary<(int, int, int), int>(bLen); for (int b = 0; b < bLen; b++) bIdx[Beams[b].Index] = b;
            // 261111Cl 追加 (codex2 第 39 回): 実際に解くポテンシャル行列の全要素で V_{Tg,Th} = exp(2πi(h_{Tg} − h_{Th})·w) V_{g,h} を照合する (w の候補の選び分けの中で)
            double vMax = 0; foreach (var z in potentialMatrix!) vMax = Math.Max(vMax, z.Magnitude);
            bool MatrixOk(int[] _, int[] bm, (double, double, double) w)
            {
                var ph = Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * w.Item1 + k * w.Item2 + l * w.Item3))); }).ToArray();
                for (int col = 0; col < bLen; col++)
                    for (int row = 0; row < bLen; row++)
                    {
                        int tr = bm[row], tc = bm[col];
                        if ((potentialMatrix[tr + tc * bLen] - potentialMatrix[row + col * bLen] * ph[tr] * Complex.Conjugate(ph[tc])).Magnitude > 1e-9 * vMax) return false;
                    }
                return true;
            }
            legOps = CbedSymmetryOps(Beams.Select(b => b.Index).ToArray(), Beams.Select(b => b.Vec!.X).ToArray(), Beams.Select(b => b.Vec!.Y).ToArray(), Beams.Select(b => b.Vec!.Z).ToArray(),
                h => bIdx.TryGetValue(h, out var j) ? j : -1, (BaseRotation * Crystal.MatrixInverseTransposed).Tuple, 25, beamDirectionsValid!, Vector3DBase.Normarize(Surface), MatrixOk);
            // // 261111Cl 追加 (codex2 第 38 回): 実際に解くポテンシャル行列の全要素で V_{Tg,Th} = exp(2πi(h_{Tg} − h_{Th})·w) V_{g,h} を照合する。外れたら対称を使わない
            // foreach (var op in legOps)
            // {
            // var ph = Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * op.W.Item1 + k * op.W.Item2 + l * op.W.Item3))); }).ToArray();
            // double vMax = 0; foreach (var z in potentialMatrix) vMax = Math.Max(vMax, z.Magnitude);
            // bool okV = true;
            // for (int col = 0; col < bLen && okV; col++)
            // for (int row = 0; row < bLen; row++)
            // {
            // int tr = op.BeamMap[row], tc = op.BeamMap[col];
            // if ((potentialMatrix[tr + tc * bLen] - potentialMatrix[row + col * bLen] * ph[tr] * Complex.Conjugate(ph[tc])).Magnitude > 1e-9 * vMax) { okV = false; break; }
            // }
            // if (!okV) { legOps = []; break; }
            // } // 261111Cl 変更前 (判定の後の照合。codex2 第 39 回で w の選び分けの中の照合 MatrixOk へ)
            if (legOps.Length > 0)
            {
                int nV = beamDirectionsValid.Count;
                var repPos = new int[nV]; Array.Fill(repPos, -1);
                var reps = new List<int>();
                for (int i = 0; i < nV; i++) if (legOps.All(op => op.DirMap[i] >= i)) { repPos[i] = reps.Count; reps.Add(i); }
                legRep = [.. reps];
                legMap = new (int, int)[nV]; Array.Fill(legMap, (-1, -1));
                for (int r = 0; r < legRep.Length; r++)
                    for (int k = 0; k < legOps.Length; k++) { int i = legOps[k].DirMap[legRep[r]]; if (repPos[i] < 0 && legMap[i].Item1 < 0) legMap[i] = (r, k); }
                if (Enumerable.Range(0, nV).Any(i => repPos[i] < 0 && legMap[i].Item1 < 0)) { legOps = []; legRep = null; legMap = null; } // 届かない方向があれば使わない (起きない筈)
                else CbedSymmetryDetail = $"symmetry {string.Join(" ", legOps.Select(o => o.Name))}: {legRep.Length} of {nV} directions solved";
            }
        }
        if (symmetrySkip == CbedSymmetrySkipReason.None && CbedSymmetryDetail.Length == 0)
            symmetrySkip = CbedSymmetrySkipReason.NoVerifiedMapping; // 261221Ch 追加: 全方向を解いた理由を結果に添える。
        var validToFull = Enumerable.Range(0, BeamDirections.Length).Where(inside).ToArray(); // 261118Cl 追加: 円の中の方向の番号 → 元の画素の番号
        // var beamDirectionsP = beamDirectionsValid.AsParallel().WithDegreeOfParallelism(thread); // 261111Cl 変更前
        var beamDirectionsP = (legRep == null ? beamDirectionsValid : legRep.Select(i => beamDirectionsValid[i]).ToList()).AsParallel().WithDegreeOfParallelism(thread); // 261111Cl 変更: 対称を使うときは代表だけ

        //ここからdiskValid[t*tLen +g]を計算.
        // var diskAmplitudeValid = beamDirectionsP.Select(beamDirection => // 261110Cl 変更前
        // var diskAmplitudeValid = dressedAmplitudes ?? beamDirectionsP.Select(beamDirection => // 261110Cl 変更: 新方式なら計算済みの振幅 // 261118Cl 変更前
        // 261221Ch 追加: 方向ごとに書く場所を分ける。並列計算が終わるまで所有元に結果を渡さない。
        var matches = cbedSpots == null ? null : MatchCbedSpots(Beams.Select(b => b.Index).ToArray(), cbedSpots);
        var scores = matches == null ? null : new (int Thickness, double Scale, double Residual)[BeamDirections.Length];
        Complex[]?[] diskAmplitudeValid; // 261118Cl 変更: 数値の失敗を Parallel の包みから外すために try で囲む (下の catch)
        try { // 261118Cl 追加 (字下げは変えない)
        diskAmplitudeValid = dressedAmplitudes ?? beamDirectionsP.Select((beamDirection, solvedIndex) => // 261118Cl 変更: 失敗の場所に解いた順の番号を使う
        {
            if (bwCBED.CancellationPending) return null;
            var acc = threadLocalNumeric.Value!; // 261118Cl 追加
            int pixel = validToFull[legRep == null ? solvedIndex : legRep[solvedIndex]]; // 261118Cl 追加 (codex2 第 9 回): 元の円盤の画素の番号
            // 260829Cl 削除: var coeff = Math.Abs(1.0 / beamDirection.Z); // = 1/cosTau
            //   宣言のみで一度も使われていない死変数 (obliquity 補正を意図した痕跡)。厚さ t と伝播座標は
            //   表面法線方向で定義済みなので、ここで 1/cosτ を別途掛けると二重補正になる。適用せず削除。

            var vecK0 = getVecK0(kvac, u0, beamDirection);

            var eigenMatrix = Shared.Rent(bLen * bLen);
            var beams = ArrayPool<Beam>.Shared.Rent(bLen);
            try
            {
                reset_gVectors(bLen, Beams, BaseRotation, vecK0, ref beams);//BeamsのPやQをリセット
                // getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix);//ポテンシャル行列をセット //コスト高い // 261202Cl 変更前
                if (absorptionNodes == null)
                    getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix);//ポテンシャル行列をセット //コスト高い
                else
                {   // 261202Cl 追加 (B1 の続き): この方向の内部入射方向で、節点の表から吸収を補間した V
                    var v = directionPotential!.Value!;
                    absorptionNodes.Fill(toCrystalDir * vecK0, v);
                    getEigenMatrix(bLen, beams, ref eigenMatrix, v);
                }
                Complex[] result;

                //ポテンシャル行列の固有値、固有ベクトルを取得し、resultに格納
                //Eigen＿Eigenの場合
                // if (solver == Solver.Eigen_Eigen && EigenEnabled) // 261118Cl 変更前
                //     result = NativeWrapper.CBEDSolver_Eigen(eigenMatrix, psi0.Values, Thicknesses);
                // 261118Cl 追加 (codex2 第 9 回): 入口で、解く行列 (論理次元 bLen² の分) の有限性を確かめる (状態を返さない行列指数・managed の経路も同じ)
                for (int r = 0; r < bLen * bLen; r++)
                    if (!double.IsFinite(eigenMatrix[r].Real) || !double.IsFinite(eigenMatrix[r].Imaginary))
                    {
                        var f = new NumericFailure(0, pixel, NumericStage.Input, NativeWrapper.NativeSolveStatus.NonFiniteInput);
                        acc.RecordFailure(f);
                        throw new NumericFailureException(f, $"CBED numeric failure at {AccVoltage:g6} kV, pixel #{pixel} (solved #{solvedIndex}) ({beamDirection!.X:f5}, {beamDirection.Y:f5}, {beamDirection.Z:f5}): non-finite structure matrix element #{r}; {f}");
                    }
                if (solver == Solver.Eigen_Eigen && eigenEnabled && cbedChecked) // 261118Cl 変更 (codex2 第 7・8 回): 検査つき (未収束・特異・非有限を状態で返す)
                {
                    result = new Complex[bLen * tLen];
                    var status = NativeWrapper.CBEDSolver_EigenChecked(bLen, eigenMatrix, psi0!.Values, Thicknesses, result, cbedCheckFlags);
                    // 261118Cl 変更 (codex2 第 9 回): 状態から失敗した段を決め、native の順序から成功が確定する前の段だけを Ok と数える (入口・不明の失敗では数えない)。
                    //   失敗の場所は元の円盤の画素の番号 (対称で代表だけを解くときの解いた順の番号ではない)
                    if (status == NativeWrapper.NativeSolveStatus.Ok)
                        foreach (var stage in new[] { NumericStage.Evd, NumericStage.Boundary, NumericStage.Integrator }) acc.Status(stage, NativeWrapper.NativeSolveStatus.Ok, 0, pixel);
                    else
                    {
                        var (failedStage, before) = NumericStages.OfCheckedPropagation(status);
                        foreach (var stage in before) acc.Status(stage, NativeWrapper.NativeSolveStatus.Ok, 0, pixel);
                        var f = acc.Status(failedStage, status, 0, pixel)!.Value;
                        throw new NumericFailureException(f, $"CBED numeric failure at {AccVoltage:g6} kV, pixel #{pixel} (solved #{solvedIndex}) ({beamDirection!.X:f5}, {beamDirection.Y:f5}, {beamDirection.Z:f5}): {f}");
                    }
                }
                else if (solver == Solver.Eigen_Eigen && eigenEnabled) // 261118Cl: 旧い DLL は従来の入口のまま
                    result = NativeWrapper.CBEDSolver_Eigen(eigenMatrix, psi0!.Values, Thicknesses);
                //Eigen_MKL あるいは Eigen_Managedの場合    
                else if (solver == Solver.Eigen_MKL)
                {
                    var evd = new DMat(bLen, bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray()).Evd(Symmetricity.Asymmetric);
                    var alpha = evd.EigenVectors.LU().Solve(psi0);

                    var resultMat = new DMat(bLen, tLen);
                    // 260420Cl 変更: Vector indexer 呼び出しと t 非依存の TwoPiI*γ を t ループ外に追い出して内側アロケーション/乗算を削減
                    var twoPiIEigVals = new Complex[bLen];
                    var alphaVals = new Complex[bLen];
                    for (int i = 0; i < bLen; i++)
                    {
                        twoPiIEigVals[i] = TwoPiI * evd.EigenValues[i];
                        alphaVals[i] = alpha[i];
                    }
                    for (int t = 0; t < tLen; t++)
                    {
                        //ガンマの対称行列×アルファを作成
                        var gammmaValues = new Complex[bLen];
                        var thicknessT = Thicknesses[t];
                        for (int i = 0; i < bLen; i++)
                            gammmaValues[i] = Exp(twoPiIEigVals[i] * thicknessT) * alphaVals[i];
                        var gammmaAlpha = new DVec(gammmaValues);
                        // var gammmaAlpha = new DVec([.. evd.EigenValues.Select((ev, i) => Exp(TwoPiI * ev * Thicknesses[t]) * alpha[i])]); // 260420Cl 旧実装
                        //深さtにおけるψを求める
                        resultMat.SetColumn(t, evd.EigenVectors.Multiply(gammmaAlpha));
                    }
                    result = resultMat.Values;
                }
                //MtxExp_Eigenの場合
                // else if (solver == Solver.MtxExp_Eigen && EigenEnabled) // 261118Cl 変更前
                else if (solver == Solver.MtxExp_Eigen && eigenEnabled) // 261118Cl 変更: 入口で読んだ値
                    result = NativeWrapper.CBEDSolver_MatExp(eigenMatrix, psi0!.Values, Thicknesses);
                //MtxExp_MKLの場合
                else
                {
                    var resultMat = new DMat(bLen, tLen);
                    var matA = new DMat(bLen, bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray());//260711Cl 追加: A の具体化を1回に集約
                    var matExp = (DMat)(TwoPiI * Thicknesses[0] * matA).Exponential();
                    var vec = matExp.Multiply(psi0);
                    resultMat.SetColumn(0, vec);

                    if (tLen > 1)
                    {
                        //260711Cl 変更前 (下記2行): 「間隔 == 先頭厚み」のときだけ exp を作り直す条件になっており (このとき再構築は同じ行列を作るだけで無意味)、
                        //開始値≠間隔の等間隔列や不等間隔列では exp(2πi·T[0]·A) のまま進めて誤った厚みを計算していた (codex レビューで確認)
                        //if (Thicknesses[1] - Thicknesses[0] == Thicknesses[0])
                        //    matExp = (DMat)(TwoPiI * (Thicknesses[1] - Thicknesses[0]) * new DMat(bLen, bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray())).Exponential();
                        //260711Cl 変更: 区間幅が直前と変わったときに exp(2πi·Δt·A) を作り直す (等間隔列なら高々1回、不等間隔列でも厳密)
                        var cachedDt = Thicknesses[0];
                        for (int t = 1; t < tLen; t++)
                        {
                            var dt = Thicknesses[t] - Thicknesses[t - 1];
                            if (dt != cachedDt)
                            {
                                matExp = (DMat)(TwoPiI * dt * matA).Exponential();
                                cachedDt = dt;
                            }
                            vec = (DVec)matExp.Multiply(vec);
                            resultMat.SetColumn(t, vec);
                        }
                    }
                    result = resultMat.Values;
                }
                //出射面での境界条件を考慮した位相にするため、以下のように変更 (20220803)
                for (int t = 0; t < tLen; t++)
                    for (int b = 0; b < bLen; b++)
                        result[t * bLen + b] *= Exp(PiI * (beams[b].P - 2 * kvac * Surface.Z) * Thicknesses[t]);
                // 261118Cl 追加 (codex2 第 8 回、第 9 回で出射面の位相の後へ移した): どの経路でも、公開する直前の振幅の有限性を確かめる (行列指数 (Auto の既定) と managed は状態を返さない)
                for (int r = 0; r < bLen * tLen; r++)
                    // 261221Ch 変更前
                    // if (!double.IsFinite(result[r].Real) || !double.IsFinite(result[r].Imaginary))
                    if (!double.IsFinite(result[r].Real) || !double.IsFinite(result[r].Imaginary)
                        || (matches != null && !double.IsFinite(result[r].MagnitudeSquared()))) // 261221Ch: ディスク化後の強度検査も省かない
                    {
                        var f = new NumericFailure(0, pixel, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput, null, r / bLen);
                        acc.RecordFailure(f);
                        throw new NumericFailureException(f, $"CBED numeric failure at {AccVoltage:g6} kV, pixel #{pixel} (solved #{solvedIndex}) ({beamDirection!.X:f5}, {beamDirection.Y:f5}, {beamDirection.Z:f5}): non-finite amplitude of beam #{r % bLen} at thickness #{r / bLen}");
                    }
                acc.Directions++;

                if (Interlocked.Increment(ref count) % progressStep == 0)
                    // bwCBED.ReportProgress(count, reportString);//進捗状況を報告 // 261111Cl 変更前
                    bwCBED.ReportProgress(legRep == null ? count : (int)((long)count * beamDirectionsValid.Count / legRep.Length), reportString);//進捗状況を報告 (261111Cl 変更: 対称で代表だけを解くときは全方向に換算)

                if (matches != null) // 261221Ch 追加: 重なりを加える前の振幅で採点して解を手放す。
                {
                    scores![pixel] = ScoreCbedDirection(result, bLen, pixel, matches);
                    return null;
                }
                // 261221Ch 変更前
                // return result;
                return LACBED ? CbedDirectBeam(result, bLen, tLen) : result; // 261221Ch
            }
            finally { Shared.Return(eigenMatrix); ArrayPool<Beam>.Shared.Return(beams); }
        }).ToArray();
        }
        catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException))
        {
            // 261118Cl 追加: 数値の失敗は包みを外して渡す (複数の方向が同時に失敗したら順序の最初)
            var first = ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a);
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(first);
            throw;
        }
        finally
        {
            foreach (var a in threadLocalNumeric.Values) numeric.Merge(a); // 261118Cl 追加
            threadLocalNumeric.Dispose();
            directionPotential?.Dispose(); // 261202Cl 追加
        }
        if (scores != null) // 261221Ch 追加: 同点なら厚さの添字、次に元の画素番号の小さい方 (完了順によらない)。
        {
            if (bwCBED.CancellationPending) { e.Cancel = true; return; }
            int t = -1, pixel = -1;
            double scale = 0, residual = double.PositiveInfinity;
            foreach (int i in validToFull)
            {
                var candidate = scores[i];
                if (candidate.Residual < residual || (candidate.Residual == residual && candidate.Thickness < t))
                    (t, pixel, scale, residual) = (candidate.Thickness, i, candidate.Scale, candidate.Residual);
            }
            if (bwCBED.CancellationPending) e.Cancel = true;
            else e.Result = new CbedSpotFit(runId, new Matrix3D(BaseRotation), t, pixel,
                t < 0 ? 0 : Thicknesses[t], pixel < 0 ? new Vector3DBase() : BeamDirections[pixel]!, scale, residual);
            return;
        }

        // 261111Cl 追加: 対称で残りの方向へ写す。ψ_{Tg}(Td) = ψ_g(d) exp(+2πi h_{Tg}·w) (新方式と同じ規約。出射面の位相は T で変わらない) (261230Cl 訂正)
        if (legRep != null) // 取り消しで代表の解が null なら写した先も null
        {
            // 261221Ch 変更前
            // var oPh = legOps.Select(op => Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * op.W.Item1 + k * op.W.Item2 + l * op.W.Item3))); }).ToArray()).ToArray();
            var oPh = LACBED ? null : legOps.Select(op => Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * op.W.Item1 + k * op.W.Item2 + l * op.W.Item3))); }).ToArray()).ToArray(); // 261221Ch
            var full = new Complex[]?[beamDirectionsValid.Count];
            for (int r = 0; r < legRep.Length; r++) full[legRep[r]] = diskAmplitudeValid[r];
            for (int i = 0; i < full.Length; i++)
            {
                var (r, k) = legMap![i];
                if (r < 0 || diskAmplitudeValid[r] == null) continue;
                // 261221Ch 変更前
                // var src = diskAmplitudeValid[r]!; var dst = new Complex[src.Length]; var bm = legOps[k].BeamMap; var ph = oPh[k];
                // 261221Ch 変更: 000 はどの操作でも 000 に写り、並進の位相は 1。転置まで読み出すだけ。
                if (LACBED) { full[i] = diskAmplitudeValid[r]; continue; }
                var src = diskAmplitudeValid[r]!; var dst = new Complex[src.Length]; var bm = legOps[k].BeamMap; var ph = oPh![k];
                for (int t = 0; t < tLen; t++) for (int b = 0; b < bLen; b++) dst[t * bLen + bm[b]] = src[t * bLen + b] * ph[bm[b]];
                full[i] = dst;
            }
            diskAmplitudeValid = full;
        }

        //無効なRotationも再び組み込んでdisk[RotationIndex][Z_index][G_index]を構築
        var diskAmplitude = new Complex[]?[BeamDirections.Length];
        for (int i = 0, j = 0; i < BeamDirections.Length; i++)
            diskAmplitude[i] = inside(i) ? diskAmplitudeValid[j++] : null;//有効(円内)のピクセルを追加し、無効なものにはnull

        if (bwCBED.CancellationPending) { e.Cancel = true; return; } // 261118Cl 追加 (単位 5): 取消では何も公開しないので、円盤の組み立てを飛ばす
        count = 0;
        bwCBED.ReportProgress(0, "Compiling disks");


        // 261218Cl 追加: 円盤の組み立ての並列も、解く部分と同じ本数の上限 (thread) に抑える (旧: 既定のスケジューラーで全 CPU を使い、MCP の RECIPRO_MCP_THREADS が効かなかった)
        var diskOptions = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, thread) };
        Disks = new CBED_Disk[Thicknesses.Length][];

        if (LACBED)//LACBEDモードの時は000を作成しておしまい。
        {
            // Parallel.For(0, Thicknesses.Length, t => // 261218Cl 変更前
            Parallel.For(0, Thicknesses.Length, diskOptions, t => // 261218Cl 変更: 並列の本数の上限を守る
            {
                Disks[t] = new CBED_Disk[1];
                var amplitudes = new Complex[BeamDirections.Length];
                for (int r = 0; r < BeamDirections.Length; r++)
                    if (diskAmplitude[r] is not null)
                        // 261221Ch 変更前
                        // amplitudes[r] = diskAmplitude[r]![t * bLen];
                        amplitudes[r] = diskAmplitude[r]![t]; // 261221Ch

                Disks[t]![0] = new CBED_Disk([Beams[0].H, Beams[0].K, Beams[0].L], Beams[0].Vec!, Thicknesses[t], amplitudes) { Amplitudes = amplitudes };
            });

        }
        else//通常のCBEDの場合はdiskをコンパイルする
        {
            // Parallel.For(0, Thicknesses.Length, t => // 261218Cl 変更前
            Parallel.For(0, Thicknesses.Length, diskOptions, t => // 261218Cl 変更: 並列の本数の上限を守る
            {
                Disks[t] = new CBED_Disk[Beams.Length];
                // 260420Cl 変更: 内側 r ループと g ループの順序を入れ替え、各 r について
                // diskAmplitude[r] == null の判定を 1 回で済ませる (cache 局所性も改善)
                var bdLen = BeamDirections.Length;
                var amplitudesAll = new Complex[Beams.Length][];
                for (int g = 0; g < Beams.Length; g++)
                    amplitudesAll[g] = new Complex[bdLen];
                for (int r = 0; r < bdLen; r++)
                {
                    var da = diskAmplitude[r];
                    if (da is null) continue;
                    var baseIdx = t * bLen;
                    for (int g = 0; g < Beams.Length; g++)
                        amplitudesAll[g][r] = da[baseIdx + g];
                }
                for (int g = 0; g < Beams.Length; g++)
                    Disks[t]![g] = new CBED_Disk([Beams[g].H, Beams[g].K, Beams[g].L], Beams[g].Vec!, Thicknesses[t], amplitudesAll[g]);
            });

            //ここから、diskの重なり合いを計算
            //まず、各ディスクを構成するピクセルの座標を計算
            var diskTemp = new (RectangleD Rect, PointD[] Pos)[Beams.Length];
            // Parallel.For(0, Beams.Length, g => // 261218Cl 変更前
            Parallel.For(0, Beams.Length, diskOptions, g => // 261218Cl 変更: 並列の本数の上限を守る
            {
                if (!bwCBED.CancellationPending)
                {
                    var pos = new PointD[BeamDirections.Length];
                    for (int r = 0; r < pos.Length; r++)
                    {
                        //Ewald球中心(試料)から見た、逆格子ベクトルの方向
                        var vec = kvac * BeamDirections[r]! + Disks[0]![g]!.G;
                        pos[r] = new PointD(vec.X / vec.Z, vec.Y / vec.Z); //カメラ長 1 を想定した検出器上のピクセルの座標値を格納
                    }
                    //diskTemp[g] = (new RectangleD(new PointD(pos.Min(p => p.X), pos.Min(p => p.Y)), new PointD(pos.Max(p => p.X), pos.Max(p => p.Y))), pos); // 261231Cl 変更前
                    // 261231Cl 変更: 円の外の方向 (NaN) を除いて矩形を求める (NaN が混じると Min・Max が NaN になり、重なりの判定が働かない)
                    var valid = pos.Where(p => double.IsFinite(p.X) && double.IsFinite(p.Y)).DefaultIfEmpty(new PointD(double.NaN, double.NaN)).ToArray();
                    diskTemp[g] = (new RectangleD(new PointD(valid.Min(p => p.X), valid.Min(p => p.Y)), new PointD(valid.Max(p => p.X), valid.Max(p => p.Y))), pos);
                }
            });

            // 260610Cl 追加: Rect 同士の交差グラフを事前計算 (O(G²) 1回)。pos は必ず自ディスクの Rect 内にあるので、
            //   Rect が交差しない g2 に対して IsInside(pos) が真になることはなく、隣接のみの走査は厳密に等価。
            var neighbors = new int[Beams.Length][];
            // Parallel.For(0, Beams.Length, g1 => // 261218Cl 変更前
            Parallel.For(0, Beams.Length, diskOptions, g1 => // 261218Cl 変更: 並列の本数の上限を守る
            {
                if (!bwCBED.CancellationPending)
                {
                    var rect1 = diskTemp[g1].Rect;
                    var lst = new List<int>();
                    for (int g2 = 0; g2 < Beams.Length; g2++)
                        if (g2 != g1 && diskTemp[g2].Pos is not null &&
                            rect1.X <= diskTemp[g2].Rect.UpperX && diskTemp[g2].Rect.X <= rect1.UpperX &&
                            rect1.Y <= diskTemp[g2].Rect.UpperY && diskTemp[g2].Rect.Y <= rect1.UpperY)
                            lst.Add(g2);
                    neighbors[g1] = [.. lst];
                }
            });

            //g1のディスク中のピクセル(r1)に対して、他のディスク(g2)の重なるピクセル(r2)を足し合わせていく。
            // Parallel.For(0, Beams.Length, g1 =>  //for(int g1=0; g1<Beams.Length;g1++) // 261218Cl 変更前
            Parallel.For(0, Beams.Length, diskOptions, g1 =>  //for(int g1=0; g1<Beams.Length;g1++) // 261218Cl 変更: 並列の本数の上限を守る
            {
                if (!bwCBED.CancellationPending)
                {
                    // 260420Cl 変更: LINQ Select(...).ToArray() 相当を for ループに置換してホットパスのアロケーションとデリゲート呼び出しを除去
                    var intensities = new double[Thicknesses.Length][];
                    for (int t = 0; t < Thicknesses.Length; t++)
                    {
                        var raw = Disks[t]![g1]!.RawAmplitudes;
                        var arr = new double[raw.Length];
                        for (int r = 0; r < raw.Length; r++)
                            arr[r] = raw[r].MagnitudeSquared();
                        intensities[t] = arr;
                    }
                    // intensities[t] = [.. Disks[t][g1].RawAmplitudes.Select(a => a.MagnitudeSquared())]; // 260420Cl 旧実装

                    for (int r1 = 0; r1 < BeamDirections.Length; r1++)
                    {
                        // if (Disks[0]![g1]!.RawAmplitudes[r1] != 0) // 261221Ch 変更前
                        // 261221Ch 変更: 円内の振幅 0 も計算済み。取消による未計算は組立て前に戻り、非有限値は別に検査する。
                        if (inside(r1))
                        {
                            var pos = diskTemp[g1].Pos[r1];
                            // for (int g2 = 0; g2 < Beams.Length; g2++) // 260610Cl 変更前: 全 g2 を走査 (O(G²·R) の IsInside 判定)
                            //     if (g2 != g1 && diskTemp[g2].Rect.IsInside(pos))
                            foreach (var g2 in neighbors[g1] ?? []) // 260610Cl 変更: Rect 交差グラフの隣接のみ走査 (null はキャンセル時のみ)
                                if (diskTemp[g2].Rect.IsInside(pos))
                                {
                                    var r2 = getIndex(pos.X,pos.Y, diskTemp[g2].Pos, width);
                                    // if (r2 >= 0 && Disks[0]![g2]!.RawAmplitudes[r2] != 0) // 261221Ch 変更前
                                    if (r2 >= 0 && inside(r2)) // 261221Ch 変更: 相手も厚さに依らず判定。最外周の除外は getIndex のまま
                                        for (int t = 0; t < Thicknesses.Length; t++)
                                            intensities[t][r1] += Disks[t]![g2]!.RawAmplitudes[r2].MagnitudeSquared();
                                }
                        }
                    }

                    // 260420Cl 変更: LINQ Select(...).ToArray() 相当を for ループ化して一時デリゲートと配列列挙を除去
                    for (int t = 0; t < Thicknesses.Length; t++)
                    {
                        var src = intensities[t];
                        var amps = new Complex[src.Length];
                        for (int r = 0; r < src.Length; r++)
                            amps[r] = new Complex(Math.Sqrt(src[r]), 0);
                        Disks[t]![g1]!.Amplitudes = amps;
                    }
                    // Disks[t][g1].Amplitudes = [.. intensities[t].Select(intensity => new Complex(Math.Sqrt(intensity), 0))]; // 260420Cl 旧実装
                }
                bwCBED.ReportProgress(Interlocked.Increment(ref count) * 1000 / Beams.Length, "Compiling disks");
            });
        }

        // 261118Cl 追加 (codex2 第 10 回): 公開する円盤の有限性。対称の写し (位相を掛ける) と重なり (二乗和の平方根) は解いた振幅の検査の後に作る値なので、
        //   ここで確かめる (場所 = 元の円盤の画素の番号・厚さの番号・ビーム)
        if (!bwCBED.CancellationPending) CbedCompiledDisksHookForTest?.Invoke(Disks!);
        if (!bwCBED.CancellationPending)
            for (int t = 0; t < Disks.Length; t++)
                for (int g = 0; g < Disks[t]!.Length; g++)
                    foreach (var (amps, what) in new[] { (Disks[t]![g]!.RawAmplitudes, "amplitude"), (Disks[t]![g]!.Amplitudes, "disk amplitude after the overlap") })
                        for (int r = 0; r < (amps?.Length ?? 0); r++)
                            // if (!double.IsFinite(amps[r].Real) || !double.IsFinite(amps[r].Imaginary)) // 261118Cl 変更前 (codex2 第 12 回)
                            if (!double.IsFinite(amps![r].Real) || !double.IsFinite(amps[r].Imaginary) || !double.IsFinite(amps[r].MagnitudeSquared())) // 261118Cl 変更: 画面が取る |ψ|² の有限性も
                            {
                                var f = new NumericFailure(0, r, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput, null, t);
                                numeric.RecordFailure(f);
                                throw new NumericFailureException(f, $"CBED numeric failure at {AccVoltage:g6} kV, pixel #{r}: non-finite {what} of beam #{g} ({Disks[t]![g]!.H} {Disks[t]![g]!.K} {Disks[t]![g]!.L}) at thickness #{t}");
                            }

        if (bwCBED.CancellationPending)
            e.Cancel = true;
        // 261118Cl 追加 (単位 5): 成功の結果 (専用の BetheMethod のフィールド。run の後は誰も書かない)。公開は所有元の完了の処理が行う
        else
        {
            // 270102Cl 追加: 計算の記録。収束半角は方向の格子の端の画素の中心 (±sin α) から
            var conditions = RunConditions.Create(LACBED ? "LACBED" : "CBED", Crystal, AccVoltage, MaxNumOfBloch, BaseRotation!, pinnedRunSettings ?? RunSettings.Capture(), NetCellCharge(), cbedAnisotropicAbsorption,
                [FormattableString.Invariant($"convergence semi-angle {Math.Asin(beamDirectionsValid.Max(d => Math.Abs(d!.X) / d.Length)) * 1E3:g6} mrad"),
                 $"{width} x {width} beam directions across the disk", $"calculated thicknesses {RunConditions.List(Thicknesses)} nm",
                 "weak-beam correction " + (CbedBeamSelectionUsed == CbedBeamSelectionMethod.DressedTail ? $"on ({CbedDressedTailSettings.Version})"
                    : CbedBeamSelection == CbedBeamSelectionMethod.DressedTail ? $"not used ({CbedBeamSelectionFallbackReason})" : "off")],
                notDefault: UseNonLocalAbsorption ? ["non-local absorption"] : null);
            e.Result = new CbedSimulationResult(runId, Disks!, Beams, BeamDirections!, Thicknesses, RotationArrayValidLength, LACBED, CbedBeamSelection,
                CbedBeamSelectionUsed, CbedBeamSelectionFallbackReason, CbedBeamSelectionUsed == CbedBeamSelectionMethod.DressedTail ? CbedBeamSelectionDetail : "",
                CbedSymmetryDetail, [.. CbedDressedTailStageSeconds], reportString, AccVoltage, new Matrix3D(BaseRotation))
            // { NumericStats = numeric.Build(NumericRunState.Completed) }; // 261118Cl 追加 // 261202Cl 変更前
            // 261221Ch 変更前
            // { NumericStats = numeric.Build(NumericRunState.Completed), AbsorptionDetail = cbedAbsorptionDetail }; // 261202Cl 変更 (B1 の続き): 実際に使った吸収の形
            // { NumericStats = numeric.Build(NumericRunState.Completed), AbsorptionDetail = cbedAbsorptionDetail, SymmetrySkipReason = symmetrySkip }; // 261221Ch // 270102Cl 変更前
            {
                NumericStats = numeric.Build(NumericRunState.Completed), AbsorptionDetail = cbedAbsorptionDetail, SymmetrySkipReason = symmetrySkip,
                Run = RunInfo.Create(conditions, Beams, $"{numeric.IntegratorBackend}; {reportString}", cbedAbsorptionDetail), // 270102Cl 追加
            };
        }
    }

    private static readonly int[] pow = [4, 1]; 
    //与えられた(x, y)に最も近いインデックスを返す。最外周なら-1 (261230Cl 訂正)
    static int getIndex(in double x, double y, in PointD[] pts, int w)
    {
        var w2 = (uint)(w * w);
        int i = (int)w2 / 2, m;
        double min = (x - pts[i].X) * (x - pts[i].X) + (y - pts[i].Y) * (y - pts[i].Y), temp;

        bool flag;
        //中心から、縦横に検索
        foreach (var n in pow)
            do
            {
                flag = false;

                if (((uint)(m = i + n * w) < w2 && (temp = (x - pts[m].X) * (x - pts[m].X) + (y - pts[m].Y) * (y - pts[m].Y)) < min) ||
                   ((uint)(m = i - n * w) < w2 && (temp = (x - pts[m].X) * (x - pts[m].X) + (y - pts[m].Y) * (y - pts[m].Y)) < min))
                {
                    i = m; min = temp; flag = true;
                }

                if (((uint)(m = i + n) < w2 && (temp = (x - pts[m].X) * (x - pts[m].X) + (y - pts[m].Y) * (y - pts[m].Y)) < min) ||
                    ((uint)(m = i - n) < w2 && (temp = (x - pts[m].X) * (x - pts[m].X) + (y - pts[m].Y) * (y - pts[m].Y)) < min))
                {
                    i = m; min = temp; flag = true;
                }

            } while (flag);

        return i / w == 0 || i / w == w - 1 || i % w == 0 || i % w == w - 1 ? -1 : i;
    }
    #endregion

    #region EBSD
    private void Ebsd_ProgressChanged(object? sender, ProgressChangedEventArgs e) => EBSD_ProgressChanged?.Invoke(sender, e);

    private void Ebsd_RunWorkerCompleted(object? sender, RunWorkerCompletedEventArgs e) => EBSD_Completed?.Invoke(sender, e);

    /// <summary>
    /// crystal-fixed master 向けの EBSD 計算を開始する。
    /// ebsdNew が本命になったので、以後はこちらを使う。
    /// </summary>
    // public void RunEBSDNew(int maxNumOfBloch, double[] voltages, Matrix3D rotation, double[] thickness, Vector3DBase[] beamDirections, Solver solver = Solver.Auto, int thread = 1, bool useNonLocalAbsorption = false, bool includeTDSBackground = false) // 260919Cl 変更前
    public void RunEBSDNew(int maxNumOfBloch, double[] voltages, Matrix3D rotation, double[] thickness, Vector3DBase?[] beamDirections, Solver solver = Solver.Auto, int thread = 0, bool useNonLocalAbsorption = false, bool includeTDSBackground = false, bool includeAbsorbedFluxBackground = false) // 260919Cl includeAbsorbedFluxBackground 追加 // 261231Cl 変更: thread の既定を 1 → 0。STEM と同じく、並列の本数の上限 (0 以下は全 CPU) で、Auto でも指定を守る
    {
        MaxNumOfBloch = maxNumOfBloch;
        UseNonLocalAbsorption = useNonLocalAbsorption;
        // IncludeTDSBackground = includeTDSBackground; // 260919Cl 変更前
        IncludeTDSBackground = includeTDSBackground || double.IsFinite(SourceSmearingSigmaNm); // 260919Cl 変更 (試行): 源ぼかしは TDS 行列経路で評価するので同経路を有効化
        IncludeAbsorbedFluxBackground = includeAbsorbedFluxBackground; // 260919Cl 追加

        BaseRotation = new Matrix3D(rotation);
        BeamDirections = beamDirections;
        Thicknesses = thickness;

        bwEBSDNew.RunWorkerAsync((solver, thread, voltages)); // (260321Ch) 新アルゴリズムは専用 worker で動かす
    }

    /// <summary>
    /// 現在の EBSD 計算で使う表面法線を返す。
    /// 通常の EBSD では固定 Surface を返し、MasterPattern 用の局所表面モードでは
    /// 各方向に対して接球面の内向き法線 -beamDirection を返す。
    /// </summary>
    private Vector3DBase GetEbsdSurfaceNormal(Vector3DBase? beamDirection)
    {
        if (!UseLocalSurfacePerBeamDirection || beamDirection == null)
            return Surface;

        // return Surface; // (260321Ch) 旧案: すべての方向で同じ平面表面法線を使っていた
        return Vector3DBase.Normarize(-beamDirection); // (260321Ch) 結晶固定 master では各方向の局所法線を使う
    }

    /// <summary>
    /// crystal-fixed master pattern の 1 方向を、既存の固定表面 EBSD で解ける
    /// 等価な beam / surface 条件へ変換する。
    /// 結晶側を回す代わりに、逆回転を beam / surface 側へ押し戻すことで
    /// BaseRotation を固定し、Find_gVectors の gCache を再利用できるようにする。
    /// </summary>
    private static (Vector3DBase BeamDirection, Vector3DBase Surface) GetCrystalFixedMasterEquivalentBeamAndSurface(
        Vector3DBase? beamDirection, Vector3DBase referenceSurface, Vector3DBase referenceBeamDirection, Vector3DBase referenceAxisU, Vector3DBase referenceAxisV)
    {
        var localSurface = beamDirection == null ? Vector3DBase.Normarize(referenceSurface) : Vector3DBase.Normarize(-beamDirection); // (260321Ch) exit direction に対する内向き法線
        var (localAxisU, localAxisV) = GetSurfaceTangentialAxes(localSurface);
        var crystalToReference = Geometry.GetRotation(localAxisU, localAxisV, referenceAxisU, referenceAxisV); // (260321Ch) 旧 GetCrystalFixedMasterRotation をここへ畳み込む
        var referenceToCrystal = crystalToReference.Transpose(); // (260321Ch) 回転行列なので転置を使って軽く戻す
        var equivalentSurface = Vector3DBase.Normarize(referenceToCrystal * referenceSurface);
        var equivalentBeamDirection = Vector3DBase.Normarize(referenceToCrystal * referenceBeamDirection);
        return (equivalentBeamDirection, equivalentSurface);
    }

    /// <summary>原子位置とビーム集合から、EBSD solver に渡す位相因子行列を column-major で作る。</summary>
    // private Complex[] CreatePhaseFactors((double x, double y, double z, double sigma)[] atomArray, int nAtoms, Beam[] beams) // 260919Cl 変更前 (sigma は未使用)
    private Complex[] CreatePhaseFactors((double x, double y, double z)[] atomArray, int nAtoms, Beam[] beams) // 260919Cl sigma を除去
    {
        var beamCount = beams?.Length ?? 0;
        var phaseNG = Shared.Rent(nAtoms * beamCount); // (260321Ch) MasterPattern の代表方向前計算では ArrayPool を使って GC 負荷を下げる
        for (int n = 0; n < nAtoms; n++)
        {
            // var (xn, yn, zn, _) = atomArray[n]; // 260919Cl 変更前 (sigma 付き 4 要素)
            var (xn, yn, zn) = atomArray[n]; // 260919Cl sigma を除去
            for (int g = 0; g < beamCount; g++)
            {
                var (h, k, l) = beams![g].Index;
                var (sin, cos) = Math.SinCos(TwoPi * (h * xn + k * yn + l * zn)); // 260321Cl: 中間 Complex 不要・Math.SinCos 直接呼び出し
                phaseNG[g * nAtoms + n] = new Complex(cos, sin);
            }
        }
        return phaseNG; // (260321Ch)
    }

    /// <summary>261118Cl 追加 (codex2 第 4 回・ワークフロー wf_axis_261118): マスターの後方 TDS 源 (<see cref="CreateMasterPatternMuBack"/>) の
    /// 環状の積分の軸を、方向ごとの入射の向きに合わせる (false = 従来の結晶の z 軸。261118Cl 既定を false から true へ、下の注)。
    /// 環状の積分 (<see cref="AtomStatic.ES.FactorImaginaryAnnular(double, Vector3DBase, double, double, double, int, int, bool, AbsorptionElasticModel?)"/>) は
    /// 入射を +z と決め打ちしている。マスターは結晶の座標系を固定して方向ごとに入射を変えるので、従来は結晶固定の G = g − h をそのまま渡し、
    /// 軸が結晶の z に固定されていた (正しいのは d = ±ẑ の方向だけ)。原子の因子で、軸と G の角 α を 0→90° と変えると 10 kV・|G| 30 nm⁻¹ で −2.4 %、
    /// 20 kV・|G| 15 で −0.3 % 変わる。局所の後方源は G → −G で不変なので、軸の正負は効かない。
    /// true のとき、hkl ごとに α = 0°・45°・90° の 3 点を一度だけ (電圧ごとに) 評価し、方向ごとに c² = cos²α の 2 次式で組む
    /// (方向ごとに直接評価すると 1 方向 0.1〜0.5 秒かかるため)。
    /// 261118Cl 訂正 (後方源の検証 wf_26a4f176-803): 精度は範囲つき。|Δg| ≤ 約 70 nm⁻¹・Z ≤ 33・10〜30 kV では方向ごとの細かい直接求積 (120,48) を |V(0)| の ≤3.4e-6
    /// (強い成分の相対 ≤2.2e-5) で再現 (従来の軸の誤差 2〜8e-3 の 1/2300 以下)。|Δg| 60〜94 nm⁻¹ や 5 kV では強い成分の相対で 1e-4〜9e-3 に落ちる
    /// (W 5 kV で 8.7e-3) が、従来の振れの 97 % 以上は消える (旧の記述「相対 ≤1e-5」は |G| ≲ 50 nm⁻¹ でだけ成り立つ)。
    /// ⚠ 着衣の裾の表 (diffF、方向に依らない 1 枚の表) と非局所吸収のポテンシャル行列 (getPotentialMatrix(…, 0, π)) の軸は結晶の z のまま
    /// 261118Cl 既定を true に (作者の決定 11-18 15:5x「条件つきで既定 on」の条件を満たした): Si004 (20 kV・格子 512・N64・TDS on) の新旧で
    /// 全画像の α (ZNCC) の変化 −0.00001 (MC の標本 4 つ・解析の窓 5 通りで同じ。α は MC に依らず、同条件の繰り返しではビット一致)、
    /// 共通反射の中央値の E_c の変化 −0.0029〜−0.0035 keV (同条件の MC の標本の揺れ sd 0.0133 keV の約 1/4)。
    /// 製品の条件の CPU 時間は Si ×1.15 (格子 256)・×0.96 (512)、opx ×1.11・×0.79、albite ×0.66 (格子 256)。記録 = .project-guidance/reports/codex2_261118/wf_bsdefault_si004_261118/</summary>
    // public static bool MasterBackSourceAxisCorrection { get; set; } = false; // 261118Cl 既定を true へ (上の注)
    public static bool MasterBackSourceAxisCorrection { get; set; } = true;
    /// <summary>261118Cl 追加 (codex2 の単位 6・7 の第 1 段): 直前の EBSD の構築の数値の状態と生値の集計 (構築の開始で null、終わりに作る。取消・失敗でも作る)。
    /// 正常な値は変えない (生値には旧い意味の丸めを当てて使う)。261118Cl (第 7 回): 検査つきの段の非成功・観測した値の NaN・±∞ は
    /// その方向で止めて <see cref="NumericFailureException"/> で構築を失敗させる (完了の通知の Error)</summary>
    public NumericRunStats? EbsdNumericStats { get; private set; }
    /// <summary>261118Cl 追加 (試験専用、codex2 第 7 回): EBSD の検査つきの EVD に渡す旗 (<see cref="NativeWrapper.NumericCheckFlags.TestForceNoConvergence"/> で未収束を起こす)。構築の開始時に読む</summary>
    internal NativeWrapper.NumericCheckFlags EbsdEvdCheckFlagsForTest { get; set; }
    /// <summary>261118Cl 追加 (codex2 第 8 回・実験 (b) の第 2 回): 再注入の生値の有意な負の許容 (尺度 Σσ·t に対する比)。
    /// 真値 0 (B = 0) の 245 + 10 の run で最悪 7.7e-15 (native・managed、N16〜N128、10〜30 kV、深さ 0.2〜40 nm) だったので、約 130 倍の余裕の暫定の運用値。
    /// これより大きい負は失敗、これ以下の負は数えて表示上 0。局所・TDS の源は校正の例がまだ無いので判定しない (診断だけ)</summary>
    public const double EbsdReinjectionNegativeTolerance = 1e-12;
    /// <summary>261118Cl 追加 (試験専用、codex2 第 7 回): EBSD の段の状態を差し替える (段・方向の番号・実際の状態 → 使う状態)。構築の開始時に読む</summary>
    internal Func<NumericStage, int, NativeWrapper.NativeSolveStatus, NativeWrapper.NativeSolveStatus>? EbsdNumericStatusForTest { get; set; }

    /// <summary>261118Cl 追加: 直前の EBSD の構築で後方 TDS 源に使った軸の方式 (<see cref="BackSourceAxisIncident"/> か <see cref="BackSourceAxisCrystalZ"/>。後方源を使わなければ "")</summary>
    public string EbsdBackSourceAxisUsed { get; private set; } = "";
    /// <summary>261118Cl 追加 (殻 v2 の決定的な測定の後): 直前の EBSD の構築で従来のビーム選択 (Find_gVectors) が使った候補の打ち切り方
    /// (<see cref="BeamCandidateCutMode"/> の名前。列挙 C (<see cref="QuadraticBeamEnumeration"/>) なら前に "Quadratic/" が付く)。着衣の裾 (Find_gVectors を通らない) なら ""。261118Cl 追加 (codex2 第 15 回): 研究用の口
    /// (<see cref="EbsdBeamSelectionResearchHook"/>) で選んだら <see cref="BeamCandidateCutResearchHook"/>、診断の倍率 (BeamCandidateMultiplier ≠ 0、
    /// 殻の分岐を通らない) なら "Diagnostic xM"。実際に通った分岐を書く (261230Cl 訂正)</summary>
    public string EbsdBeamCandidateCutUsed { get; private set; } = "";
    /// <summary>261118Cl 追加 (codex2 第 15 回): <see cref="EbsdBeamCandidateCutUsed"/> の値 = 研究用の口で選んだ</summary>
    public const string BeamCandidateCutResearchHook = "ResearchHook";
    /// <summary>261118Cl 追加: 後方源の軸 = 方向ごとの入射 (3 点の cos²α の 2 次式)</summary>
    public const string BackSourceAxisIncident = "incident (3-node cos2)";
    /// <summary>261118Cl 追加: 後方源の軸 = 結晶の z (従来)</summary>
    public const string BackSourceAxisCrystalZ = "crystal z (legacy)";

    /// <summary>1 つのビーム集合に対する後方散乱 TDS 行列を作る。</summary>
    /// <param name="incidentAxis">261118Cl 追加: 方向の入射の向き (結晶固定系。正負は問わない)。null なら従来 (軸 = 結晶の z)</param>
    /// <param name="nodeCache">261118Cl 追加: hkl ごとの 3 点 (α = 0°・45°・90°) の値の入れ物 (呼び出し側が区画ごとに作る。incidentAxis と一緒に渡す)</param>
    // 261118Cl 変更 (codex2 第 5 回): 軸を合わせる形は CreateMasterPatternMuBackNodes (Δhkl ごとの 3 点の表 + 画素ごとに組む) へ移した。
    //   大きい格子のブロック共有 (1/3/5) では、代表の方向の行列を近傍の画素が写すので、代表の軸で組んだ値を写すと画素の軸がずれる。下の incidentAxis の形は使っていない
    // private Complex[] CreateMasterPatternMuBack(double voltage, Beam[] beams) // 261118Cl 旧シグネチャ
    private Complex[] CreateMasterPatternMuBack(double voltage, Beam[] beams, Vector3DBase? incidentAxis = null,
        //ConcurrentDictionary<int, (Complex V0, Complex V45, Complex V90)> nodeCache = null) // 261126Cl 変更前
        ConcurrentDictionary<long, (Complex V0, Complex V45, Complex V90)>? nodeCache = null) // 261126Cl
    {
        var beamCount = beams?.Length ?? 0;
        // var muBack = new Complex[beamCount * beamCount]; // (260321Ch) 旧実装: 代表方向ごとに新規確保していた
        var muBack = Shared.Rent(beamCount * beamCount); // (260321Ch) TDS 行列も pooled buffer に載せる
        //var localCache = new Dictionary<int, Complex>(); // 261126Cl 変更前
        var localCache = new Dictionary<long, Complex>(); // 261126Cl
        var axis = incidentAxis != null && nodeCache != null ? Vector3DBase.Normarize(incidentAxis) : null; // 261118Cl 追加
        for (int col = 0; col < beamCount; col++)
            for (int row = 0; row < beamCount; row++)
            {
                var key = compose(beams![row].H - beams[col].H, beams[row].K - beams[col].K, beams[row].L - beams[col].L);
                if (!localCache.TryGetValue(key, out var val))
                {
                    if (axis == null)
                        // val = getU(voltage, beams[row] - beams[col], null, Math.PI / 2, Math.PI, 30, 12).Imag.Conjugate(); // 261201Cl 変更前
                        val = GetUCore(voltage, beams[row] - beams[col], null, Math.PI / 2, Math.PI, 30, 12, cache: true, fixedOrientation: true).Imag.Conjugate(); // 261201Cl 変更 (⑧ A): 従来の軸は結晶固定で走行内の向きが変わらないので、HKL の鍵で引く
                    else
                    {
                        // 261118Cl 追加: 軸を合わせた値 = 3 点の cos²α の 2 次式 (V(c²) = V90 + b c² + d c⁴、c² = 1・0.5・0 が V0・V45・V90)
                        var diff = beams[row] - beams[col];
                        double g2 = diff.Vec!.Length2;
                        var (v0, v45, v90) = nodeCache!.GetOrAdd(key, _ => BackSourceAxisNodes(voltage, diff.Index, Math.Sqrt(g2)));
                        double cg = g2 > 0 ? diff.Vec * axis : 0;
                        val = CombineBackSourceAxisNodes((v0, v45, v90), g2 > 0 ? cg * cg / g2 : 0);
                    }
                    localCache[key] = val;
                }
                muBack[col * beamCount + row] = val;
            }
        return muBack; // (260321Ch)
    }

    /// <summary>261118Cl 追加 (codex2 第 5 回): 後方源の 1 つの Δhkl の 3 点の値 (入射の軸と G の角 α = 0°・45°・90°) と、G の単位ベクトル (結晶固定系)。
    /// 方向 (画素) ごとに c² = (Ĝ·K̂₀)² で <see cref="CombineBackSourceAxisNodes"/> を当てて値にする。G = 0 は軸に依らない (Ux = Uy = Uz = 0 で c² = 0)</summary>
    internal sealed class BackSourceNode((Complex V0, Complex V45, Complex V90) nodes, double ux, double uy, double uz)
    {
        public readonly (Complex V0, Complex V45, Complex V90) Nodes = nodes;
        public readonly double Ux = ux, Uy = uy, Uz = uz;
        /// <summary>単位ベクトルの軸 (正負は問わない) での値</summary>
        public Complex At(double ax, double ay, double az) { double c = Ux * ax + Uy * ay + Uz * az; return CombineBackSourceAxisNodes(Nodes, c * c); }
    }

    /// <summary>261118Cl 追加 (codex2 第 5 回): 1 つのビーム集合の後方 TDS 源を、要素 (列優先 [col * N + row]、<see cref="CreateMasterPatternMuBack"/> と同じ並び) ごとの
    /// <see cref="BackSourceNode"/> の参照の表にする。Δhkl ごとの 3 点は cache (区画ごと、方向に依らない) で 1 度だけ評価する。値は画素ごとの入射の軸で組む</summary>
    // private BackSourceNode[] CreateMasterPatternMuBackNodes(double voltage, Beam[] beams, ConcurrentDictionary<int, BackSourceNode> cache) // 261118Cl 変更前
    // 261118Cl 変更 (後方源の残りの検証の批判の段): 入れ物の値を Lazy にして、同じ Δhkl を複数のスレッドが同時に評価する重複を防ぐ
    //   (GetOrAdd の作り方の関数は同時に何度も呼ばれうる。3 点の評価は環状の積分 3 回で重い。値は同じ)
    //private BackSourceNode[] CreateMasterPatternMuBackNodes(double voltage, Beam[] beams, ConcurrentDictionary<int, Lazy<BackSourceNode>> cache) // 261126Cl 変更前
    private BackSourceNode[] CreateMasterPatternMuBackNodes(double voltage, Beam[] beams, ConcurrentDictionary<long, Lazy<BackSourceNode>> cache) // 261126Cl
    {
        var beamCount = beams?.Length ?? 0;
        var table = new BackSourceNode[beamCount * beamCount];
        for (int col = 0; col < beamCount; col++)
            for (int row = 0; row < beamCount; row++)
            {
                var key = compose(beams![row].H - beams[col].H, beams[row].K - beams[col].K, beams[row].L - beams[col].L);
                // 作り方の関数は、この呼び出しが .Value を返すまで row・col を進めないので、それらを取り込んでよい (別のスレッドが先に評価しても同じ値)
                table[col * beamCount + row] = cache.GetOrAdd(key, _ => new Lazy<BackSourceNode>(() =>
                {
                    var diff = beams[row] - beams[col];
                    double len = diff.Vec!.Length;
                    var nodes = BackSourceAxisNodes(voltage, diff.Index, len);
                    return len > 0 ? new BackSourceNode(nodes, diff.Vec.X / len, diff.Vec.Y / len, diff.Vec.Z / len) : new BackSourceNode(nodes, 0, 0, 0);
                }, LazyThreadSafetyMode.ExecutionAndPublication)).Value;
            }
        return table;
    }

    /// <summary>261118Cl 追加: 3 点の値から c² = cos²α の値を組む (V(c²) = V90 + b c² + d c⁴、c² = 1・0.5・0 が V0・V45・V90)。テストから直接検査する</summary>
    internal static Complex CombineBackSourceAxisNodes((Complex V0, Complex V45, Complex V90) n, double c2)
    {
        var d = 2 * (n.V0 - 2 * n.V45 + n.V90);
        return n.V90 + (n.V0 - n.V90 - d) * c2 + d * (c2 * c2);
    }

    /// <summary>261118Cl 追加: 後方 TDS 源の 1 つの hkl の、入射の軸と G の角 α = 0°・45°・90° の値 (getU の annular、cache:false。位相と温度因子は hkl から)</summary>
    internal (Complex V0, Complex V45, Complex V90) BackSourceAxisNodes(double voltage, (int H, int K, int L) index, double length)
    {
        length = Math.Round(length, 11); // 261219Cl 追加: 対称で等しい長さの丸めの差 (1e-14 級) をそろえ、積分の記憶 (FactorImaginaryAnnularMemo) を共有させる
        Complex At(double alpha) => getU(voltage, new Beam(index, new Vector3DBase(length * Math.Sin(alpha), 0, length * Math.Cos(alpha))), null, Math.PI / 2, Math.PI, 30, 12, cache: false).Imag.Conjugate();
        return (At(0), At(Math.PI / 4), At(Math.PI / 2));
    }

    /// <summary>260919Cl 追加 (試行): 局所源を幅 sigmaNm の Gaussian でぼかした源行列 U_gh = (1/tdsCoeff)·Σ_n σ_n e^{2πi(h−g)·r_n}·exp(−2π²σ²|g−h|²)。
    /// TDS 行列経路 tdsCoeff·ψ†Uψ に渡すと、σ=0 で局所源 S = B†diag(σ)B と同値 (U_gh の並びは CreateMasterPatternMuBack と同じ column-major、row=g, col=h)。
    /// 260922Cl 訂正: 局所源の S は Bᵀdiag(σ)conj(B)。旧来この同値性が成り立って見えたのは、ネイティブの局所源と TDS 行列経路が同じ形 (転置) で誤っていたため。
    /// |g−h| は ReciPro の逆格子 (1/d、2π 無し) [1/nm] なので Gaussian の Fourier 変換は exp(−2π²σ²q²) (DW 因子 exp(−B s²), s=q/2, B=8π²⟨u²⟩ と同形)。</summary>
    private Complex[] CreateSmearedLocalSourceMatrix(Beam[] beams, (double x, double y, double z)[] atomArray, double[] sigmaArray, double tdsCoeff, double sigmaNm)
    {
        var beamCount = beams?.Length ?? 0;
        var m = Shared.Rent(beamCount * beamCount);
        //var localCache = new Dictionary<int, Complex>(); // 261126Cl 変更前
        var localCache = new Dictionary<long, Complex>(); // 261126Cl
        double gauss = -2 * Math.PI * Math.PI * sigmaNm * sigmaNm, invCoeff = tdsCoeff > 0 ? 1 / tdsCoeff : 0;
        for (int col = 0; col < beamCount; col++)
            for (int row = 0; row < beamCount; row++)
            {
                int dh = beams![row].H - beams[col].H, dk = beams[row].K - beams[col].K, dl = beams[row].L - beams[col].L;
                var key = compose(dh, dk, dl);
                if (!localCache.TryGetValue(key, out var val))
                {
                    var d = beams[row].Vec! - beams[col].Vec!; // g − h [1/nm]
                    double w = Math.Exp(gauss * (d.X * d.X + d.Y * d.Y + d.Z * d.Z)) * invCoeff;
                    double re = 0, im = 0;
                    for (int n = 0; n < atomArray.Length; n++)
                    {   // e^{2πi(h−g)·r_n} = e^{−2πi(dh x + dk y + dl z)}
                        var (sin, cos) = Math.SinCos(-TwoPi * (dh * atomArray[n].x + dk * atomArray[n].y + dl * atomArray[n].z));
                        re += sigmaArray[n] * cos; im += sigmaArray[n] * sin;
                    }
                    val = new Complex(w * re, w * im);
                    localCache[key] = val;
                }
                m[col * beamCount + row] = val;
            }
        return m;
    }

    /// <summary>MasterPattern 用のポテンシャル行列を ArrayPool から確保して構築する。</summary>
    // private Complex[] RentMasterPatternPotentialMatrix(Beam[] beams) // 261219Cl 旧シグネチャ
    /// <param name="cache">261219Cl 追加: 局所形式の U を反射の指数の差で引く表 (電圧ごとに 1 つ、方向をまたいで使う)。
    /// getU を対ごとに呼ぶと、値が記憶済みでも差の Beam の確保と条件の照合が要り、既定の 32 波では固有分解よりはるかに長くかかっていた</param>
    // private Complex[] RentMasterPatternPotentialMatrix(Beam[] beams, ConcurrentDictionary<long, Complex>? cache = null) // 261231Cl 旧シグネチャ
    /// <param name="vecK0">261231Cl 追加: この方向の入射の波数ベクトル (結晶の座標)。非局所の吸収のときだけ使う</param>
    /// <param name="nonLocalPlan">261231Cl 追加: 非局所の吸収を行列積で作る準備 (電圧ごとに 1 つ)。異方性の原子があるときは null で、対ごとに積分する</param>
    private Complex[] RentMasterPatternPotentialMatrix(Beam[] beams, ConcurrentDictionary<long, Complex>? cache = null, Vector3DBase? vecK0 = null, StemNonLocalKernelPlan? nonLocalPlan = null)
    {
        var beamCount = beams?.Length ?? 0;
        var potentialMatrix = Shared.Rent(beamCount * beamCount); // (260321Ch)
        // if (UseNonLocalAbsorption) // 261231Cl 変更前 (2 行)。結晶の座標の g・h をそのまま渡し、HKL の対の鍵で全方向に使い回していたので、入射の向きが合わず、吸収が前方の値の数十 % もずれていた
        //     getPotentialMatrix(beamCount, beams!, ref potentialMatrix, 0, Math.PI); // (260321Ch)
        // else if (cache != null) // 261219Cl 追加 (値は下の getPotentialMatrix と同じ)
        if (UseNonLocalAbsorption) cache ??= new(); // 261231Cl 追加
        if (cache != null) // 261231Cl 変更: 非局所の吸収でも、弾性の部分はここで入れる
            for (int col = 0; col < beamCount; col++)
            {
                var (h, k, l) = beams![col].Index;
                for (int row = 0; row < beamCount; row++)
                {
                    var b = beams[row];
                    var key = compose(h - b.H, k - b.K, l - b.L);
                    if (!cache.TryGetValue(key, out var u))
                    {
                        // var (real, imag) = getU(beams[col] - b); // 261231Cl 変更前
                        var (real, imag) = GetUCore(AccVoltage, beams[col] - b, null, double.NaN, double.NaN, 60, 20, cache: true, fixedOrientation: false, elasticOnly: UseNonLocalAbsorption); // 261231Cl 変更: 非局所の吸収では弾性だけ
                        cache.TryAdd(key, u = row == col ? ImaginaryOne * imag : real + ImaginaryOne * imag);
                    }
                    potentialMatrix[row + col * beamCount] = u;
                }
            }
        else
            getPotentialMatrix(beamCount, beams!, ref potentialMatrix); // (260321Ch)
        if (UseNonLocalAbsorption && beamCount > 0) AddNonLocalAbsorption(beams!, vecK0!, nonLocalPlan, potentialMatrix); // 261231Cl 追加
        return potentialMatrix;
    }

    /// <summary>261231Cl 追加: 非局所の吸収 (全立体角の熱散漫散乱) i·U′(g, h) を、1 つの入射方向について足す。積分は電子が実験室の −z へ進む座標で書かれているので、入射を −z へ送る回転を g に掛けてから渡す。
    /// 殻の上のビームどうしでは局所の式と同じ値になり、差は励起誤差の分だけ (20 kV で前方の値の 0.4 % 以下)。φ は周期則の 64 点 (従来の 20 点の Gauss–Legendre では、20 kV の MgO で前方の値の 12 % ずれた)</summary>
    internal void AddNonLocalAbsorption(Beam[] beams, Vector3DBase vecK0, StemNonLocalKernelPlan? plan, Complex[] potentialMatrix)
    {
        int n = beams.Length;
        var e3 = -Vector3DBase.Normarize(vecK0);
        var (e1, e2) = GetSurfaceTangentialAxes(e3);
        double handed = Vector3DBase.VectorProduct(e1, e2) * e3; // 右手系にそろえる
        Beam[] rotated = [.. beams.Select(b => new Beam(b.Index, new Vector3DBase(e1 * b.Vec!, handed * (e2 * b.Vec!), e3 * b.Vec!)))];
        if (plan != null)
        {
            var absorption = Shared.Rent(n * n);
            FillStemNonLocalUq(plan, rotated, (0, 0, 0), new Vector3DBase(0, 0, 0), absorption, 0); // [col·n + row] = conj U′(g_row, g_col) = U′(g_col, g_row)
            for (int i = 0; i < n * n; i++) potentialMatrix[i] += ImaginaryOne * absorption[i];
            Shared.Return(absorption);
        }
        else // 異方性の原子がある結晶: 減衰が g − h の向きに依るので、対ごとに積分する
            for (int col = 0; col < n; col++)
                for (int row = 0; row <= col; row++)
                {
                    var u = GetUCore(AccVoltage, rotated[col], rotated[row], 0, Math.PI, NonLocalAbsorptionTheta, NonLocalAbsorptionPhi, cache: false, fixedOrientation: false).Imag;
                    potentialMatrix[row + col * n] += ImaginaryOne * u;
                    if (row != col) potentialMatrix[col + row * n] += ImaginaryOne * Conjugate(u);
                }
    }
    private const int NonLocalAbsorptionTheta = 60, NonLocalAbsorptionPhi = -64; // 261231Cl 追加

    /// <summary>MasterPattern 前計算で借りた Complex 配列を返却する。</summary>
    private static void ReturnMasterPatternBuffer(Complex[]? buffer)
    {
        if (buffer != null)
            Shared.Return(buffer); // (260321Ch)
    }

    // 260331Cl SymmOper, GetMasterPatternSquareSymmetryOperations, TransformMasterPatternSquareIndex は EbsdMasterPattern へ移動

    /// <summary>
    /// 格子上の各方向を、その orbit 内で最小 index の exact representative へ写す。 // (260327Ch)
    /// 六方格子の場合、無効セル (|u+v| > N) は -1 にマッピングされスキップ対象となる。 // 260331Cl
    /// </summary>
    // private int[] CreateMasterPatternSymmetryRepresentativeDirectionMapping(int beamDirectionCount, int hemisphereLength, int gridSize) // 261118Cl 変更前 (試験から写しの代表を見るため internal に)
    internal int[] CreateMasterPatternSymmetryRepresentativeDirectionMapping(int beamDirectionCount, int hemisphereLength, int gridSize)
    {
        if (beamDirectionCount <= 0 || hemisphereLength <= 0 || gridSize <= 0)
            return [];

        bool isHex = MasterPattern.ShouldUseHexGrid(Crystal.Symmetry); // 260331Cl
        int N = isHex ? (gridSize - 1) / 2 : 0;

        var mapping = new int[beamDirectionCount];
        for (int i = 0; i < beamDirectionCount; i++)
            mapping[i] = i;

        // 260331Cl 六方格子の無効セルを -1 にマーク
        if (isHex)
        {
            for (int i = 0; i < beamDirectionCount; i++)
            {
                int localIndex = i % hemisphereLength;
                var (u, v) = MasterPattern.HexFromLinearIndex(localIndex, N);
                if (!MasterPattern.IsValidHexCell(u, v, N))
                    mapping[i] = -1;
            }
        }

        if (isHex)
        {
            var hexOps = MasterPattern.GetMasterPatternHexSymmetryOperations(Crystal.Symmetry);
            if (hexOps.Length <= 1)
                return mapping;

            for (int i = 0; i < beamDirectionCount; i++)
            {
                if (mapping[i] == -1) continue; // 無効セルはスキップ
                var representativeIndex = i;
                for (int opIndex = 1; opIndex < hexOps.Length; opIndex++)
                {
                    var transformedIndex = MasterPattern.TransformMasterPatternHexIndex(i, hemisphereLength, gridSize, hexOps[opIndex]);
                    if (transformedIndex < representativeIndex)
                        representativeIndex = transformedIndex;
                }
                mapping[i] = representativeIndex;
            }
        }
        else
        {
            var operations = MasterPattern.GetMasterPatternSquareSymmetryOperations(Crystal.Symmetry);
            if (operations.Length <= 1)
                return mapping;

            for (int i = 0; i < beamDirectionCount; i++)
            {
                var representativeIndex = i;
                for (int opIndex = 1; opIndex < operations.Length; opIndex++)
                {
                    var transformedIndex = MasterPattern.TransformMasterPatternSquareIndex(i, hemisphereLength, gridSize, operations[opIndex]);
                    if (transformedIndex < representativeIndex)
                        representativeIndex = transformedIndex;
                }
                mapping[i] = representativeIndex;
            }
        }
        return mapping;
    }

    #region お蔵入り // (260327Ch) 旧 ebsd_DoWork と専用 helper は ebsdNew 本命化に伴いコメントアウトして退避
    /*
    /// <summary>
    /// BeamDirections が 1 個の正方格子なのか、+Z/-Z の 2 枚の正方格子なのかを判定する。
    /// MasterPattern の全球計算では半球ごとに独立した格子として扱わないと代表方向の共有が崩れ、
    /// 横縞のようなアーティファクトが出るため、この判定を使って mapping を切り替える。
    /// </summary>
    private static bool TryGetBeamDirectionSquareLayout(int beamDirectionCount, out int hemisphereCount, out int gridSize)
    {
        hemisphereCount = 1;
        gridSize = (int)Math.Sqrt(Math.Max(0, beamDirectionCount));
        if (gridSize > 0 && gridSize * gridSize == beamDirectionCount)
            return true;

        if (beamDirectionCount % 2 == 0)
        {
            var hemisphereLength = beamDirectionCount / 2;
            var hemisphereGridSize = (int)Math.Sqrt(hemisphereLength);
            if (hemisphereGridSize > 0 && hemisphereGridSize * hemisphereGridSize == hemisphereLength)
            {
                hemisphereCount = 2; // (260321Ch) 全球 MasterPattern では +Z と -Z を別々の正方格子として扱う
                gridSize = hemisphereGridSize;
                return true;
            }
        }

        hemisphereCount = 1;
        gridSize = Math.Max(1, gridSize);
        return false;
    }

    /// <summary>
    /// EBSD の事前計算で共有する代表方向の index を作る。
    /// 全球 MasterPattern の場合でも、各半球内で近傍方向をまとめるようにして
    /// Rosca-Lambert 格子の行列構造が崩れないようにする。
    /// </summary>
    private static int[] CreateEbsdRepresentativeDirectionMapping(int beamDirectionCount, int blockSize)
    {
        if (beamDirectionCount <= 0)
            return [];

        if (TryGetBeamDirectionSquareLayout(beamDirectionCount, out var hemisphereCount, out var gridSize))
        {
            var mapping = new int[beamDirectionCount];
            var hemisphereLength = gridSize * gridSize;
            for (int i = 0; i < beamDirectionCount; i++)
            {
                var hemisphereIndex = Math.Min(hemisphereCount - 1, i / hemisphereLength);
                var localIndex = i - hemisphereIndex * hemisphereLength;
                var w = localIndex % gridSize;
                var h = localIndex / gridSize;
                var wIndex = Math.Min((w / blockSize) * blockSize + blockSize / 2, gridSize - 1);
                var hIndex = Math.Min((h / blockSize) * blockSize + blockSize / 2, gridSize - 1);
                mapping[i] = hemisphereIndex * hemisphereLength + wIndex + hIndex * gridSize; // (260321Ch)
            }
            return mapping;
        }

        // int width = (int)Math.Sqrt(beamDirectionCount); // (260321Ch) 旧案: 全方向を 1 枚の正方格子と仮定していた
        var fallbackWidth = Math.Max(1, (int)Math.Sqrt(beamDirectionCount));
        var fallbackHeight = Math.Max(1, (int)Math.Ceiling((double)beamDirectionCount / fallbackWidth));
        var results = new int[beamDirectionCount];
        for (int i = 0; i < beamDirectionCount; i++)
        {
            var w = i % fallbackWidth;
            var h = Math.Min(fallbackHeight - 1, i / fallbackWidth);
            var wIndex = Math.Min((w / blockSize) * blockSize + blockSize / 2, fallbackWidth - 1);
            var hIndex = Math.Min((h / blockSize) * blockSize + blockSize / 2, fallbackHeight - 1);
            results[i] = Math.Min(beamDirectionCount - 1, wIndex + hIndex * fallbackWidth); // (260321Ch) 非正方格子では安全側に index を丸める
        }
        return results;
    }

    /// <summary>
    /// EBSD (Electron Backscatter Diffraction) 計算用
    ///
    /// 【物理的背景】
    /// EBSDでは、入射電子が結晶内部の原子と非弾性散乱し、原子位置に「点光源」が生じる。この点光源から放出された電子が、
    /// 結晶のポテンシャル中をコヒーレントに回折しながら結晶表面に到達し、検出器で菊池パターンとして観測される。
    ///
    /// これはCBED（収束電子回折）とは根本的に異なる。CBEDでは外部から平面波が入射するのに対し、EBSDでは結晶内部が光源である。
    ///
    /// 【相反定理 (Reciprocity Theorem) の利用】
    /// 検出器方向 k̂_f に向かう電子の強度を直接計算する代わりに、相反定理により「k̂_f 方向から逆向きに平面波を入射させたときの、
    /// 結晶内部の原子位置における波動関数の強度」を計算する。これにより、CBED と同じ固有値問題の枠組みを利用できる。
    ///
    /// 【強度の計算式】
    /// I(k̂_f, t) = Σ_n σ_n  Σ_{j,j'} β_n^(j) conj(β_n^(j')) F_{jj'}(t)
    ///
    /// ここで：
    ///   n : 原子のインデックス（全対称等価位置を含む）
    ///   j, j' : ブロッホ状態のインデックス
    ///   σ_n : 原子 n の後方散乱断面積 (∝ Z² × Occ)
    ///   β_n^(j) = α_j × μ_n^(j) : 励起振幅 × ブロッホ波場
    ///   α_j = [C⁻¹]_{j,0} : 平面波 ψ_0 に対するブロッホ状態 j の励起振幅
    ///   μ_n^(j) = Σ_g C_g^(j) exp(2πi g·r_n) : 原子位置 r_n でのブロッホ波場
    ///   C_g^(j) : 固有ベクトル（ブロッホ状態 j の平面波 g 成分）
    ///   g·r_n = h_g x_n + k_g y_n + l_g z_n : ミラー指数と分率座標の内積
    ///
    ///   F_{jj'}(t) = [exp(λ_{jj'} t) - 1] / λ_{jj'} : 厚さ依存因子
    ///   λ_{jj'} = 2πi(γ_j - conj(γ_j')) : ブロッホ状態間の結合定数
    ///   γ_j : 固有値（ブロッホ状態 j の結晶内波数の z 成分）
    ///
    /// 【交差項の物理的意味】
    ///   j = j' (対角項) : F_{jj}(t) は単調関数 → パターンの全体的なコントラスト
    ///   j ≠ j' (交差項) : F_{jj'}(t) は振動関数 → 菊池バンドの厚さ依存変化
    ///   交差項がないと、パターン形状が厚さに依存しなくなる。
    ///
    /// 【計算効率の工夫】
    /// 上式を S_{jj'} = Σ_n σ_n β_n^(j) conj(β_n^(j')) と分離すると、
    ///   I(t) = Σ_{j,j'} S_{jj'} × F_{jj'}(t) = Tr(S · F(t))
    /// となり、原子依存部(S)と厚さ依存部(F)が分離される。
    /// S は方向ごとに1回、F は厚さごとに計算するだけでよい。
    ///
    /// さらに、位相因子 exp(2πi g·r_n) はビームのミラー指数と原子の分率座標
    /// だけで決まり検出器方向に依存しないため、beamsPreliminary の段階で
    /// 事前計算してキャッシュし、全検出器方向で再利用する。
    ///
    /// β と S の計算は行列積として定式化でき (B = P·C·diag(α), S = B†·diag(σ)·B ← 260922Cl 訂正: 正しくは S = Bᵀ·diag(σ)·conj(B))、
    /// ネイティブの Eigen ライブラリの BLAS ルーチンで高速に実行される。
    /// </summary>
    //private void ebsd_DoWork(object sender, DoWorkEventArgs e)
    //{
    //    //UseNonLocalAbsorption=true;
    //    //IncludeTDSBackground=true;

    //    var (solver, thread, voltages) = ((Solver, int, double[]))e.Argument;

    //    Disks = new CBED_Disk[voltages.Length][];
    //    int count = 0;

    //    var beamDirectionsP = BeamDirections.AsParallel();
    //    // int width = (int)Math.Sqrt(BeamDirections.Length); // (260321Ch) 旧案: 方向集合が常に 1 枚の正方格子だと仮定していた
    //    // int height = width; // (260321Ch)
    //    // double radius = width / 2.0; // (260321Ch)

    //    #region solver, thread の設定
    //    // CBED と同じソルバー選択ロジック。
    //    // Eigen ネイティブライブラリが利用可能なら優先的に使用する。
    //    if (solver == Solver.Auto || (!EigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen)))
    //    {
    //        if (EigenEnabled)
    //            (solver, thread) = (Solver.Eigen_Eigen, ProcessorCount);
    //        else
    //            (solver, thread) = (Solver.Eigen_MKL, MklEnabled ? Math.Max(1, ProcessorCount / 4) : ProcessorCount);
    //    }
    //    var reportString = $"{solver}{thread}";
    //    #endregion

    //    #region 原子情報の事前準備
    //    // 結晶内の全原子位置（対称操作で生成された等価位置を含む）と、
    //    // 各原子の後方散乱断面積 σ を収集する。
    //    //
    //    // 後方散乱断面積は Rutherford 散乱の近似としてBrowning (1994) の弾性散乱断面積の
    //    // 経験的フィット σ ∝ Z^1.7 × Occ とする。
    //    // Z : 原子番号, Occ : 占有率
    //    // これは、重い原子ほど強く後方散乱するという物理を反映している。
    //    var atomSites = new List<(double x, double y, double z, double sigma)>();
    //    foreach (var atoms in Crystal.Atoms)
    //    {
    //        double sigma = Math.Pow(atoms.AtomicNumber, 1.7) * atoms.Occ;
    //        foreach (var atom in atoms.Atom)   // atoms.Atom[] は対称操作で展開された全等価位置
    //            atomSites.Add((atom.X, atom.Y, atom.Z, sigma));
    //    }
    //    var atomArray = atomSites.ToArray();
    //    int nAtoms = atomArray.Length;

    //    // σ 配列は全検出器方向で共通なので、ループ外で1回だけ作成する。
    //    var sigmaArray = new double[nAtoms];
    //    for (int n = 0; n < nAtoms; n++)
    //        sigmaArray[n] = atomArray[n].sigma;

    //    // TDS バックグラウンド格納用 (IncludeTDSBackground=true のとき使用)
    //    double[][] ebsdBackground = null;
    //    #endregion

    //    // 加速電圧ごとのループ (電圧依存性を調べる場合に複数)
    //    for (int vIndex = 0; vIndex < voltages.Length; vIndex++)
    //    {
    //        AccVoltage = voltages[vIndex];

    //        // 真空中の電子の波数 k_vac (相対論補正込み)
    //        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);

    //        // 結晶内平均ポテンシャル U_0 (屈折効果を与える)
    //        // 結晶に入った電子は U_0 分だけ運動エネルギーが増加し、波数が変化する。
    //        var u0 = getU(AccVoltage).Real.Real;

    //        // ポテンシャルのキャッシュをクリア
    //        uDictionary.Clear();

    //        #region beamsPreliminary: g ベクトルの事前計算
    //        // 検出器ピクセルを grid×grid のブロックに分割し、各ブロックの中心方向で
    //        // 代表的な g ベクトル集合を計算する。
    //        // Find_gVectors は計算コストが高い (全逆格子点を探索) ため、
    //        // 全ピクセルで個別に呼ぶのではなくグリッド化して計算量を削減する。
    //        //
    //        // また、位相因子 P[n,g] = exp(2πi g·r_n) をここで事前計算する。
    //        // この値はビームのミラー指数 (h,k,l) と原子の分率座標 (x,y,z) だけで決まり、
    //        // 検出器方向（入射方向）には依存しない。
    //        // したがって、全検出器方向で使い回すことで Complex.Exp の呼び出しを大幅に削減できる。
    //        //
    //        // 格納順序: column-major (Eigen の既定に合わせる)
    //        //   phaseNG[g * nAtoms + n] = P(n, g) = exp(2πi(h_g x_n + k_g y_n + l_g z_n))
    //        //
    //        // 位相因子の符号について:
    //        //   getU では構造因子を exp(+2πi g·r_n) で定義 (2024/05/24 に変更済み)。
    //        //   ブロッホ波の平面波展開 ψ^(j)(r) = Σ_g C_g^(j) exp(+2πi g·r) と同じ符号。
    //        //   ポテンシャルのフーリエ逆変換 V(r) = Σ_g U_g exp(-2πi g·r) とは逆符号だが、
    //        //   これはフーリエ変換/逆変換の規約の違いであり、物理的に整合している。
    //        // var grid = Math.Max(1, EbsdRepresentativeDirectionBlockSize); // (260321Ch) 旧案: master 用の試験条件を既存 ebsd_DoWork に持ち込んでいた
    //        var grid = 3; // (260321Ch) 既存 ebsd_DoWork は従来どおり固定表面・3x3 代表方向共有に戻す
    //        // var mapping = beamDirectionsP.Select((_, i) => { ... }).ToArray(); // (260321Ch) 旧案: 全球でも 1 枚の正方格子として index を丸めていた
    //        var mapping = CreateEbsdRepresentativeDirectionMapping(BeamDirections.Length, grid); // (260321Ch) 全球時は半球ごとに代表方向を共有する

    //        var mappingSet = new HashSet<int>(mapping);// HashSet<int> に変換することで O(1) のルックアップになる。

    //        var beamsPreliminary = beamDirectionsP.Select((e, i) =>
    //            {

    //                if (!mappingSet.Contains(i))
    //                    return (null, null, null);

    //                // var localSurface = GetEbsdSurfaceNormal(e); // (260321Ch) 旧案: master 用の局所表面法線を既存 ebsd_DoWork に導入していた
    //                // var beams = Find_gVectors(BaseRotation, getVecK0(kvac, u0, e, localSurface), localSurface, MaxNumOfBloch); // (260321Ch)
    //                var beams = Find_gVectors(BaseRotation, getVecK0(kvac, u0, e), MaxNumOfBloch); // (260321Ch) 既存経路は固定表面版を維持する
    //                var potentialMatrix = UseNonLocalAbsorption ? getPotentialMatrix(beams, 0, Math.PI) : getPotentialMatrix(beams);

    //                var bLen = beams.Length;
    //                var phaseNG = new Complex[nAtoms * bLen];
    //                for (int n = 0; n < nAtoms; n++)
    //                {
    //                    var (xn, yn, zn, _) = atomArray[n];
    //                    for (int g = 0; g < bLen; g++)
    //                    {
    //                        var (h, k, l) = beams[g].Index;
    //                        phaseNG[g * nAtoms + n] = Exp(TwoPiI * (h * xn + k * yn + l * zn));
    //                    }
    //                }
    //                return (beams, potentialMatrix, phaseNG);
    //            }).ToArray();
    //        #endregion

    //        #region muBack: TDS 後方散乱行列の事前計算 (260316Cl 追加)
    //        // STEM 整合型 TDS バックグラウンドを計算するため、各グリッドセルの
    //        // ビーム集合に対して U'_back 行列を事前計算する。
    //        // U'_back[i,j] = getU(kV, g_i-g_j, null, π/2, π).Imag.Conjugate()
    //        // は後方半球 (θ∈[π/2,π]) への TDS 散乱行列要素。
    //        //
    //        // uDictionary のキャッシュは角度範囲を区別しないため、
    //        // 標準ポテンシャル計算と衝突しないよう前後で Clear する。
    //        Complex[][] muBackArrays = null;
    //        double tdsCoeff = 0;
    //        if (IncludeTDSBackground)
    //        {
    //            tdsCoeff = 2 * Math.PI / kvac;
    //            uDictionary.Clear();
    //            muBackArrays = new Complex[beamsPreliminary.Length][];

    //            // 全グリッドセルを並列計算。uDictionary (ConcurrentDictionary) は
    //            // スレッドセーフなので、異なるグリッドセル間でキャッシュを共有できる。
    //            Parallel.ForEach(mappingSet, idx =>
    //            {
    //                var bp = beamsPreliminary[idx].Item1;
    //                if (bp == null) return;
    //                var baseLen = bp.Length;
    //                var muBack = new Complex[baseLen * baseLen];

    //                // Toeplitz 構造: muBack[i,j] = f(g_i - g_j)。
    //                // ローカルキャッシュで同一 g-g' 差の重複計算と Beam 生成を回避。
    //                var localCache = new Dictionary<int, Complex>();
    //                for (int col = 0; col < baseLen; col++)
    //                    for (int row = 0; row < baseLen; row++)
    //                    {
    //                        var key = compose(bp[row].H - bp[col].H, bp[row].K - bp[col].K, bp[row].L - bp[col].L);
    //                        if (!localCache.TryGetValue(key, out var val))
    //                        {
    //                            val = getU(AccVoltage, bp[row] - bp[col], null, Math.PI / 2, Math.PI, 30, 12).Imag.Conjugate();
    //                            localCache[key] = val;
    //                        }
    //                        muBack[col * baseLen + row] = val;
    //                    }
    //                muBackArrays[idx] = muBack;
    //            });
    //            uDictionary.Clear();
    //        }
    //        #endregion

    //        #region 各検出器方向での EBSD 強度計算
    //        // 各検出器方向 k̂_f に対して、相反定理により「k̂_f から逆向きに平面波を
    //        // 入射させたときの、原子位置でのブロッホ波場強度」を計算する。
    //        //
    //        // 処理の流れ:
    //        //   1. k̂_f に対応する K₀ ベクトルを計算
    //        //   2. 各ビームの励起誤差 (P, Q) を再計算 (reset_gVectors)
    //        //   3. 固有値問題マトリックス A を構築 (getEigenMatrix)
    //        //   4. A の固有値 γ_j と固有ベクトル C_g^(j) を求める
    //        //   5. 励起振幅 α_j = [C⁻¹]_{j,0} を計算
    //        //   6. S 行列と F 行列から各厚さでの強度 I(t) を計算
    //        //     (ネイティブの場合は 5-6 を NativeWrapper.EBSDSolver で一括実行)

    //        if (IncludeTDSBackground)
    //            ebsdBackground = new double[BeamDirections.Length][];

    //        var ebsdIntensity = beamDirectionsP.Select((beamDirection, i) =>
    //        {
    //            if (bwEBSD.CancellationPending) return null;

    //            // 結晶内での K₀ ベクトルを計算。
    //            // K₀ は真空中の波数ベクトル k_vac を、結晶の平均内部ポテンシャル U₀ による
    //            // 屈折を考慮して修正したもの。表面法線方向の成分のみが変化する。
    //            // var localSurface = GetEbsdSurfaceNormal(beamDirection); // (260321Ch) 旧案: master 用の局所表面法線を既存 ebsd_DoWork に導入していた
    //            // var vecK0 = getVecK0(kvac, u0, beamDirection, localSurface); // (260321Ch)
    //            var vecK0 = getVecK0(kvac, u0, beamDirection); // (260321Ch) 既存経路は固定表面の屈折モデルへ戻す

    //            // この検出器方向に対応するグリッドセルの事前計算結果を取得
    //            var (beamsBase, potentialMatrix, phaseNG) = beamsPreliminary[mapping[i]];

    //            // 各ビームの励起誤差 (P, Q) を、この検出器方向の K₀ に対して再計算する。
    //            // P = 2 n·(K₀+g) : ビームが出射面から出ていく条件 (P > 0)
    //            // Q = K₀² - |K₀+g|² : 励起誤差に関連する量 (ブラッグ条件で Q = 0)
    //            // P > 0 のビームのみ選択する (出射面から出ないビームは物理的に寄与しない)。
    //            // var beams = reset_gVectors(beamsBase, BaseRotation, vecK0, localSurface).Where(e => e.P > 0).ToArray(); // (260321Ch) 旧案: master 用の局所表面法線で P を判定していた
    //            var beams = reset_gVectors(beamsBase, BaseRotation, vecK0).Where(e => e.P > 0).ToArray(); // (260321Ch) 既存経路は固定表面版へ戻す

    //            var bLen = beams.Length;
    //            if (bLen == 0) return null;

    //            var psi0Native = new Complex[bLen];
    //            psi0Native[0] = One;

    //            var eigenMatrix = Shared.Rent(bLen * bLen);
    //            try
    //            {
    //                // 固有値問題マトリックス A を構築。
    //                // A_{gg'} = U_{g'-g}/P_{g'} + δ_{gg'} Q_g/P_g
    //                // ここで U_{g'-g} は結晶ポテンシャルのフーリエ係数。
    //                // この行列の固有値 γ_j がブロッホ状態の結晶内波数 z 成分、
    //                // 固有ベクトル C_g^(j) がブロッホ状態の平面波成分を与える。
    //                getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix);

    //                Complex[] eigenValues, eigenVectors, alpha;

    //                if (solver == Solver.Eigen_Eigen && EigenEnabled)
    //                {
    //                    // Eigen ネイティブライブラリで固有値分解
    //                    (eigenValues, eigenVectors) = NativeWrapper.EigenSolver(bLen, eigenMatrix);

    //                    // 逆行列 C⁻¹ を計算し、α_j = [C⁻¹]_{j,0} (0列目の j 行目) を取得。
    //                    // α_j は「平面波 ψ₀ = (1,0,...,0)ᵀ がブロッホ状態 j をどれだけ励起するか」
    //                    // を表す。column-major なので [C⁻¹]_{j,0} = eigenVectorsInv[j]。
    //                    // var eigenVectorsInv = NativeWrapper.Inverse(bLen, eigenVectors); // (260321Ch) 旧実装: α のためだけに逆行列全体を作っていた
    //                    // alpha = new Complex[bLen];
    //                    // for (int j = 0; j < bLen; j++)
    //                    //     alpha[j] = eigenVectorsInv[j];
    //                    alpha = NativeWrapper.PartialPivLuSolve(bLen, eigenVectors, psi0Native); // (260321Ch)
    //                }
    //                else
    //                {
    //                    // MathNet.Numerics による固有値分解 (MKL バックエンド or マネージド)
    //                    var evd = new DMat(bLen, bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray()).Evd(Symmetricity.Asymmetric);
    //                    eigenValues = ((DVec)evd.EigenValues).Values;
    //                    eigenVectors = ((DMat)evd.EigenVectors).Values;

    //                    // LU 分解で C α = ψ₀ を直接解く (逆行列を明示的に作らない)
    //                    var psi0 = new DVec(new Complex[bLen]) { [0] = One };
    //                    alpha = ((DVec)(evd.EigenVectors as DMat).LU().Solve(psi0)).Values;
    //                }

    //                // beamsBase → beams のインデックスマッピング。
    //                // reset_gVectors 後に P > 0 でフィルタされたため、beams は beamsBase の
    //                // 部分集合になっている。事前計算した phaseNG は beamsBase のインデックスを
    //                // 使っているので、beams[g] が beamsBase の何番目に対応するかを調べる。
    //                // (reset_gVectors は P, Q のみ再計算し、ミラー指数 Index は不変)
    //                var baseLen = beamsBase.Length;
    //                var gMap = new int[bLen];
    //                for (int g = 0; g < bLen; g++)
    //                {
    //                    var idx = beams[g].Index;
    //                    for (int gb = 0; gb < baseLen; gb++)
    //                        if (beamsBase[gb].Index == idx) { gMap[g] = gb; break; }
    //                }

    //                // phaseNG からフィルタ後のビームに対応する列だけを抽出する。
    //                // column-major: phaseFiltered[g * nAtoms + n] = P(n, g)
    //                // これにより、C++ の Eigen::Map<MatrixXcd>(phaseFiltered, nAtoms, bLen) で
    //                // 正しく nAtoms × bLen の行列として読み込まれる。
    //                var phaseFiltered = new Complex[nAtoms * bLen];
    //                for (int n = 0; n < nAtoms; n++)
    //                    for (int g = 0; g < bLen; g++)
    //                        phaseFiltered[g * nAtoms + n] = phaseNG[gMap[g] * nAtoms + n];

    //                // TDS 後方散乱行列を beamsBase からフィルタ後のビームに抽出
    //                Complex[] muBackFiltered = null;
    //                if (IncludeTDSBackground && muBackArrays?[mapping[i]] is Complex[] muBackBase)
    //                {
    //                    muBackFiltered = new Complex[bLen * bLen];
    //                    for (int col = 0; col < bLen; col++)
    //                        for (int row = 0; row < bLen; row++)
    //                            muBackFiltered[col * bLen + row] = muBackBase[gMap[col] * baseLen + gMap[row]];
    //                }

    //                // EBSD 強度を計算。
    //                // ネイティブ版 (_EBSDSolver) では、以下の処理が Eigen の行列演算で一括実行される:
    //                //   B = P · C · diag(α)         ... β_n^(j) の行列 (nAtoms × bLen)
    //                //   S = B† · diag(σ) · B        ... S 行列 (bLen × bLen, Hermitian)
    //                //   I(t) = Σ_{jj'} S_{jj'} F_{jj'}(t)  ... 各厚さの強度
    //                // 260316Cl TDS 一括計算対応: EigenEnabled && TDS の場合は _EBSDSolverWithTDS で
    //                // 弾性 + TDS を一度に計算し、F 行列 (exp(λt)) の重複を排除。
    //                // 260316Cl以前のコード:
    //                //double[] intensity;
    //                //if (EigenEnabled)
    //                //    intensity = NativeWrapper.EBSDSolver(
    //                //        eigenValues, eigenVectors, alpha,
    //                //        phaseFiltered, sigmaArray, Thicknesses);
    //                //else
    //                //    intensity = EBSDSolverManaged(
    //                //        bLen, nAtoms, eigenValues, eigenVectors, alpha,
    //                //        phaseFiltered, sigmaArray, Thicknesses);
    //                double[] intensity;
    //                if (EigenEnabled && muBackFiltered != null)
    //                {
    //                    // Eigen BLAS で弾性 + TDS を一括計算。
    //                    // C†×U'_back×C を Eigen の行列積で高速実行し、
    //                    // 弾性信号と TDS で同じ F_{jj'}(t) を共有して exp(λt) の重複を排除。
    //                    var result = NativeWrapper.EBSDSolverWithTDS(eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, muBackFiltered, tdsCoeff, Thicknesses);
    //                    intensity = result.intensity;
    //                    ebsdBackground[i] = result.tdsIntensity;
    //                }
    //                else if (EigenEnabled)
    //                {
    //                    intensity = NativeWrapper.EBSDSolver(eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses);
    //                }
    //                else
    //                {
    //                    intensity = EBSDSolverManaged(bLen, nAtoms, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses);
    //                    // Managed フォールバック時の TDS 計算
    //                    if (muBackFiltered != null)
    //                        ebsdBackground[i] = ComputeTDSMatrixBackground(bLen, eigenValues, eigenVectors, alpha, muBackFiltered, tdsCoeff, Thicknesses);
    //                }

    //                // 旧実装では Disks への格納時に実数強度へ落とすため表面位相の差は見えないが、
    //                // crystal-fixed master では局所表面法線に応じた境界条件を明示的に残しておく。
    //                // for (int t = 0; t < Thicknesses.Length; t++) // (260321Ch) 旧案: 固定 Surface.Z を使っていた
    //                //     for (int b = 0; b < bLen; b++)
    //                //         result[t * bLen + b] *= Exp(PiI * (beams[b].P - 2 * kvac * Surface.Z) * Thicknesses[t]);

    //                if (Interlocked.Increment(ref count) % 50 == 0)
    //                    bwEBSD.ReportProgress(count, reportString);

    //                return intensity;
    //            }
    //            finally { Shared.Return(eigenMatrix); }
    //        }).ToArray();
    //        #endregion

    //        #region Disk への格納
    //        // 各厚さの結果を CBED_Disk 構造に格納する。
    //        // CBED_Disk.Amplitudes は本来は振幅(Complex)だが、EBSD では強度の
    //        // 平方根を実部に入れ、虚部を 0 とすることで既存の描画コードと互換性を保つ。
    //        Disks[vIndex] = new CBED_Disk[Thicknesses.Length];
    //        Parallel.For(0, Thicknesses.Length, t =>
    //        {
    //            var amplitudes = new Complex[BeamDirections.Length];
    //            for (int r = 0; r < BeamDirections.Length; r++)
    //                if (ebsdIntensity[r] is not null)
    //                {
    //                    // 260316Cl TDS バックグラウンドを加算 (STEM 整合型)。
    //                    // 260316Cl以前のコード:
    //                    //amplitudes[r] = new Complex(Math.Sqrt(Math.Max(0, ebsdIntensity[r][t])), 0);
    //                    var signal = ebsdIntensity[r][t];
    //                    var tds = ebsdBackground?[r]?[t] ?? 0;
    //                    amplitudes[r] = new Complex(Math.Sqrt(Math.Max(0, signal + tds)), 0);
    //                }

    //            Disks[vIndex][t] = new CBED_Disk([0, 0, 0], new Vector3DBase(0, 0, 0),
    //                Thicknesses[t], amplitudes);
    //            Disks[vIndex][t].Amplitudes = Disks[vIndex][t].RawAmplitudes;
    //        });
    //        #endregion

    //        if (bwEBSD.CancellationPending)
    //            e.Cancel = true;
    //    }
    //}
    */

    #endregion

    /// <summary>
    /// crystal-fixed master pattern 用の新しい EBSD 計算経路。
    /// 各 exit direction ごとに結晶を固定表面座標系へ回してから既存の固定表面 EBSD を解くことで、
    /// Find_gVectors の候補選別と K0 計算を「局所表面近似」に頼らず扱う。
    /// </summary>
    private void ebsdNew_DoWork(object? sender, DoWorkEventArgs e)
    {
        var (solver, thread, voltages) = ((Solver, int, double[]))e.Argument!;
        // 261118Cl 追加 (codex2 第 5 回): 後方源の軸の方式は構築の開始時に 1 度だけ読んで固定し、使った方式を記録する (MasterPattern・保存の情報へ)
        bool backSourceAxis = MasterBackSourceAxisCorrection;
        // EbsdBackSourceAxisUsed = ... (ここで決めていた。261118Cl codex2 第 6 回: 着衣の裾を採るかが決まった後に記録する。下の dressedTailRunScope の直後)

        // Disks = new CBED_Disk[voltages.Length][]; // 261223Cl 変更前
        if (EbsdPlaneOutput == null) Disks = new CBED_Disk[voltages.Length][]; // 261223Cl 変更: 平面へ直接書くときは使わない
        // int count = 0; // 261223Cl 変更前
        long count = 0; // 261223Cl 変更: 分割数 8192 では方向 1.3 億 × 16 エネルギーで int を超える
        int lastProgressStep = -1;
        void reportDirections(long done, string text) // 261223Cl 追加
        {
            if (EbsdPlaneOutput == null) { bwEBSDNew.ReportProgress((int)Math.Min(int.MaxValue, done), text); return; }
            // 割合で、0.1 % 進むごとに 1 回だけ知らせる (50 方向ごとでは、分割数 384 で最大約 9 万回、8192 では数千万回も画面のスレッドへ届く)
            int scaled = (int)((double)done / ((long)BeamDirections!.Length * voltages.Length) * EbsdPlaneProgressScale), step = scaled / (EbsdPlaneProgressScale / 1000);
            if (Interlocked.Exchange(ref lastProgressStep, step) != step) bwEBSDNew.ReportProgress(scaled, text);
        }
        // 261118Cl 追加 (codex2 第 7 回): native の使用・研究用の EVD の口・試験の口は開始時に 1 度だけ読み、solver の選択・実行・記録に同じ値を使う
        //   (旧は方向のループと積分の分岐で EigenEnabled・EbsdEigenSolverResearchHook を読み直していた)
        bool eigenEnabled = EigenEnabled;
        var evdHook = EbsdEigenSolverResearchHook;
        var evdCheckFlags = EbsdEvdCheckFlagsForTest;
        var statusForTest = EbsdNumericStatusForTest;

        #region solver, thread の設定
        // if (solver == Solver.Auto || (!EigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更前
        if (solver == Solver.Auto || (!eigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更: 入口で読んだ値
        {
            // if (EigenEnabled) // 261118Cl 変更前
            if (eigenEnabled) // 261118Cl 変更
                // (solver, thread) = (Solver.Eigen_Eigen, ProcessorCount); // 261231Cl 変更前
                solver = Solver.Eigen_Eigen; // 261231Cl 変更: 指定した並列の本数を守る (下で決める)
            else
                //(solver, thread) = (Solver.Eigen_MKL, MklEnabled ? Math.Max(1, ProcessorCount / 4) : ProcessorCount);//260712Cl 変更前: PC/4 は MKL 内側スレッド無制限時代のオーバーサブスクリプション対策の名残
                // (solver, thread) = (Solver.Eigen_MKL, ProcessorCount);//260712Cl 変更 (codex 助言): 内側=1 保証後は外側=PC が正。EBSD は N が小さく EVD scratch のメモリ増も軽微 // 261231Cl 変更前
                solver = Solver.Eigen_MKL; // 261231Cl 変更
        }
        if (thread <= 0) thread = ProcessorCount; // 261231Cl 追加
        var reportString = $"{SolverLabel(solver)}{thread}"; //260611Cl 旧: $"{solver}{thread}" (MKL 不在時の managed 実行を可視化)
        // 261118Cl 追加 (codex2 の単位 6・7 の第 1 段): 数値の検査の backend は構築の開始時に固定する。新しい DLL なら EVD・α は検査つき、積分は生値で受けて
        //   源ごとに集計し、旧い意味の丸め (NativeWrapper.LegacyEbsdClamp) を当てて使う (見える値は従来と同じ)。旧い DLL なら従来の入口のまま (生値は見えない)
        //   261118Cl (第 7 回): 段の非成功・観測した値の NaN・±∞ はその方向で止めて NumericFailureException で構築を失敗させる (次の段・マスターへ渡さない)
        bool numericRaw = eigenEnabled && NativeWrapper.NumericChecksAvailable;
        bool evdChecked = numericRaw && solver == Solver.Eigen_Eigen && evdHook == null;
        var numeric = new NumericRunStatsCollector("EBSD")
        {
            IntegratorBackend = eigenEnabled ? (numericRaw ? "native-raw" : "native-legacy") : "managed-raw", // managed の積分器も生値で受ける (再注入はどの経路でも managed の生値)
            EvdBackend = solver == Solver.Eigen_Eigen && eigenEnabled ? (evdHook != null ? "research-hook" : evdChecked ? "native-checked" : "native-legacy-unchecked") : "managed-MathNet",
            RawCapable = numericRaw || !eigenEnabled, // 261118Cl 変更 (第 8 回、旧 RawObserved)
        };
        NativeWrapper.NativeSolveStatus StatusFor(NumericStage stage, int direction, NativeWrapper.NativeSolveStatus status) => statusForTest == null ? status : statusForTest(stage, direction, status);
        NumericFailureException Failed(NumericFailure f) // 失敗の場所 (電圧 kV・方向) を文に入れる
        {
            var d = BeamDirections[f.Direction];
            return new NumericFailureException(f, $"EBSD numeric failure at {voltages[f.VoltageIndex]:g6} kV, direction #{f.Direction} ({d!.X:f5}, {d.Y:f5}, {d.Z:f5}): {f}");
        }
        EbsdNumericStats = null;
        var runState = NumericRunState.Failed; // 最後の電圧まで終えたら Completed (取消は e.Cancel で見る)
        // 261118Cl 追加 (codex2 第 8 回 §5「出荷前の穴」): 模型・候補の打ち切り方などの全体の設定を構築の開始時に固定する (σ_n・後方源の 3 点・getU が
        //   同じ模型を使う。走行中に画面で模型を替えても混ざらない)。既に固定されていればそのまま、終わったら元に戻す
        var previousPinned = pinnedRunSettings;
        pinnedRunSettings ??= RunSettings.Capture();
        try
        {
        // var beamDirectionsP = BeamDirections.AsParallel().WithDegreeOfParallelism(thread); // (260321Ch) 旧実装: PLINQ の Select(...).ToArray() を使っていた
        var directionOptions = new ParallelOptions { MaxDegreeOfParallelism = thread }; // (260321Ch) 明示的な Parallel.For で各方向を埋める
        #endregion

        #region 原子情報の事前準備
        // var atomSites = new List<(double x, double y, double z, double sigma)>(); // 260919Cl 変更前: sigma = Z^1.7·Occ (無次元の任意重み。TDS 項 2π/k·U'_back と 7〜8 桁ずれていた)
        var atomSites = new List<(double x, double y, double z)>(); // 260919Cl 変更: σ_n は電圧に依存するので電圧ループ内で sigmaArray に入れる
        foreach (var atoms in Crystal.Atoms)
        {
            foreach (var atom in atoms.Atom)
                atomSites.Add((atom.X, atom.Y, atom.Z));
        }
        var atomArray = atomSites.ToArray();
        int nAtoms = atomArray.Length;

        var sigmaArray = new double[nAtoms];
        // for (int n = 0; n < nAtoms; n++) // 260919Cl 変更前
        //     sigmaArray[n] = atomArray[n].sigma;

        double[]?[]? ebsdBackground = null;
        #endregion

        if (BeamDirections!.Length % 2 != 0)
            throw new InvalidOperationException("MasterPattern directions must contain both hemispheres."); // (260327Ch)
        var hemisphereLength = BeamDirections.Length / 2;
        var directionGridSize = (int)Math.Sqrt(hemisphereLength);
        if (directionGridSize * directionGridSize != hemisphereLength)
            throw new InvalidOperationException("MasterPattern directions must be stored as two hemisphere grids."); // (260327Ch)
        // var symmetryRepresentativeMapping = CreateMasterPatternSymmetryRepresentativeDirectionMapping(BeamDirections.Length, hemisphereLength, directionGridSize); // (260327Ch) exact grid symmetry representative // 261107Cl 変更前
        // 261107Cl 変更 (codex2 第 11 回): 任意方向の直接計算 (格子でない方向の並びを渡す道具) は、真の結晶のまま対称の写像だけ切る (恒等の写像)。
        //   旧は道具の側で結晶を P1 にして写像を恒等にしていたが、有心格子を P1 にするとビームの枠の一部が 000 と切り離された候補に取られる。
        var symmetryRepresentativeMapping = EbsdUseMasterPatternSymmetry
            ? CreateMasterPatternSymmetryRepresentativeDirectionMapping(BeamDirections.Length, hemisphereLength, directionGridSize) // (260327Ch) exact grid symmetry representative
            //: Enumerable.Range(0, BeamDirections.Length).ToArray(); // 261217Cl 変更前
            // 261217Cl 変更 (N1-43): 方向の無いセル (六方格子の六角形の外) は、対称の写像と同じく -1 (解かない)。以前は基準の向きで解き、着衣の裾の経路では NRE
            : Enumerable.Range(0, BeamDirections.Length).Select(i => BeamDirections[i] == null ? -1 : i).ToArray();
        var symmetryRepresentativeWeights = new int[BeamDirections.Length]; // (260327Ch) 進捗報告と埋め戻しに使う orbit サイズ
        var symmetryRepresentativeIndices = new List<int>();
        for (int i = 0; i < BeamDirections.Length; i++)
        {
            var representativeIndex = symmetryRepresentativeMapping[i];
            if (representativeIndex < 0) continue; // 260331Cl 六方格子の無効セルをスキップ
            symmetryRepresentativeWeights[representativeIndex]++;
            if (representativeIndex == i)
                symmetryRepresentativeIndices.Add(i); // (260327Ch) orbit ごとの最小 index を代表点に採用
        }
        // 261217Cl 追加 (N2-102): 方向の無いセル (-1) の数。進捗は全セル基準 (最後の通知は全セル数) なので、各電圧の初めに一度だけ完了に足す
        //   (以前は解かないセルが数えられず、最後の通知が出なかった。対称を使うときも同じ)
        var invalidCellCount = symmetryRepresentativeMapping.Count(r => r < 0);

        var dressedTail = EbsdDressedTailResearch; // 261109Cl 追加 (研究用の口、既定 null): 着衣つきの裾の方式。走行の初めに 1 回だけ読む
        var beamSelectionHook = EbsdBeamSelectionResearchHook; // 261118Cl 追加 (codex2 第 15 回): ビーム選択の研究用の口も走行の初めに 1 回だけ読む (記録と実行を一致させる)
        if (dressedTail != null && (double.IsFinite(SourceSmearingSigmaNm) || UseNonLocalAbsorption || IncludeAbsorbedFluxBackground)) // 261109Cl: 後方 TDS 行列 (IncludeTDSBackground) は対応済み
            throw new NotSupportedException("EbsdDressedTailResearch does not support non-local absorption, absorbed-flux reinjection or source smearing yet.");
        BeamSelectionPool? dressedTailPool = null; // 261109Cl 追加: エネルギーの間で共有する候補のプール
        // 261110Cl 追加: 本番の新方式 (EbsdBeamSelection = DressedTail)。研究用の口が無いときだけ。開始前に使えるか・作業の数を決め、使えなければ従来へ戻して理由を残す
        //   (codex2 第 31 回: 戻す判断は開始前・マスター全体で。途中の失敗は従来へ戻さず失敗として止める)
        EbsdBeamSelectionUsed = dressedTail != null ? EbsdBeamSelectionMethod.DressedTail : EbsdBeamSelectionMethod.Legacy;
        EbsdBeamSelectionFallbackReason = null; EbsdBeamSelectionWorkers = dressedTail?.MaxParallelBlocks ?? 0;
        DressedTailNativeRun? dressedTailRun = null;
        if (dressedTail == null && EbsdBeamSelection == EbsdBeamSelectionMethod.DressedTail)
        {
            var (dtOpt, dtRun, dtReason) = TryCreateDressedTailProduction(thread, IncludeTDSBackground);
            if (dtOpt != null) { dressedTail = dtOpt; dressedTailRun = dtRun; EbsdBeamSelectionUsed = EbsdBeamSelectionMethod.DressedTail; EbsdBeamSelectionWorkers = dtOpt.MaxParallelBlocks; }
            else if (EbsdBeamSelectionRequireDressedTail) throw new InvalidOperationException("The dressed-tail beam selection is required but cannot be used: " + dtReason); // 261110Cl 追加 (codex2 第 32 回)
            else EbsdBeamSelectionFallbackReason = dtReason;
        }
        using var dressedTailRunScope = dressedTailRun; // 261110Cl 追加: 構築の終わり (例外でも) に native の表と作業領域を返す
        if (dressedTail != null) // 261118Cl 追加 (codex2 第 7 回): 着衣の裾は従来の集計を通らない (検査つき・生値の入口を使わない) ので、native-raw と記録しない
        {
            numeric.IntegratorBackend = numeric.EvdBackend = "dressed-tail (not checked)";
            numeric.RawCapable = false;
        }
        // 261118Cl 追加 (codex2 第 6 回): 後方源の軸の方式は、実際の分岐が決まってから記録する。着衣の裾の diffF は方向に依らない 1 枚の表 (軸 = 結晶の z) なので、
        //   切り替えが on でも裾を採ったら結晶の z と記録する
        EbsdBackSourceAxisUsed = !IncludeTDSBackground || double.IsFinite(SourceSmearingSigmaNm) ? ""
            : backSourceAxis && dressedTail == null ? BackSourceAxisIncident : BackSourceAxisCrystalZ;
        // EbsdBeamCandidateCutUsed = dressedTail == null ? pinnedRunSettings.CandidateCut.ToString() : ""; // 261118Cl 変更前 (codex2 第 15 回: 研究用の口・診断の倍率では設定値と実行が食い違う)
        EbsdBeamCandidateCutUsed = dressedTail != null ? "" // 261118Cl 追加: 打ち切り方も記録する (実際に通る分岐を、固定した設定から)
            : beamSelectionHook != null ? BeamCandidateCutResearchHook
            : pinnedRunSettings.CandidateMultiplier != 0 ? $"Diagnostic x{pinnedRunSettings.CandidateMultiplier}"
            : QuadraticBeamEnumeration ? $"Quadratic/{pinnedRunSettings.CandidateCut}" // 261126Cl 追加 (段 C の比較版で計算したことを記録に残す)
            : pinnedRunSettings.CandidateCut.ToString();

        for (int vIndex = 0; vIndex < voltages.Length; vIndex++)
        {
            AccVoltage = voltages[vIndex];
            count += invalidCellCount; // 261217Cl 追加 (N2-102)

            var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
            // var u0 = getU(AccVoltage).Real.Real;
            // uDictionary.Clear();
            // 261014Cl 変更: 先にキャッシュを空にする。getU(double) は電圧に依らない鍵 (0,0,0) で貯めるので、旧の順では 2 つ目以降の電圧が前の電圧の U0 (K0 の屈折) を使っていた
            uDictionary.Clear();
            var u0 = getU(AccVoltage).Real.Real;

            #region 260919Cl 追加: 後方散乱源の重み σ_n を物理スケールで計算
            // σ_n = (2π/k)·(γ_rel/πV)·Occ_n·f'_n,back(0)  [1/nm]
            //   f'_n,back(0) = 後方半球 (θ=π/2..π) で積分した TDS 吸収形状因子 (CreateMasterPatternMuBack の g=h=0 成分と同じ積分)。
            //   これで Σ_n σ_n = (2π/k)·U'_0,back となり、局所源 Σσ_n|ψ(r_n)|² と非局所源 (2π/k)ψ†U'_backψ が同じ単位・同じ規格化になる
            //   (平面波極限で両者 = μ_back·t)。旧 Z^1.7 は無次元の任意重みで、非局所項が 1e-7 倍程度にしか見えなかった。
            //   DW 因子 [1−exp(−2M)] は後方散乱角 (s≈k0) では 1 に飽和するので、B 未設定 (m=0) の原子には下限 1e-3 nm² を入れて
            //   「後方散乱源が 0 になる」非物理を避ける (10 kV 以上で exp(−m·k0²) ≤ 1e-3 なので積分値は DW=1 と実質同じ)。
            {
                var gammaRel = 1 + UniversalConstants.e0 * AccVoltage * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
                double sigmaScale = 2 * Math.PI / kvac * gammaRel / Math.PI / Crystal.Volume;
                var zeroVec = new Vector3DBase(0, 0, 0);
                int siteIndex = 0;
                // 261118Cl 追加 (codex2 第 3 回): 模型と研究用の倍率は区画の入口で 1 度だけ読む (原子ごとに読み直さない)
                // var ionModel = _elasticIonModel; var absModel = AbsorptionElasticModel; var researchScale = BackscatterSourceScaleForResearch; // 261118Cl 変更前
                // var ionModel = pinnedRunSettings?.Ion ?? _elasticIonModel; // 261225Cl 変更前 (後方散乱の源は、いつも中性原子の因子)
                var absModel = pinnedRunSettings?.Absorption ?? AbsorptionElasticModel; var researchScale = BackscatterSourceScaleForResearch; // 261118Cl 変更 (第 8 回): 構築の開始時に固定した模型
                foreach (var atoms in Crystal.Atoms)
                {
                    double m = Math.Max(atoms.Dsf?.BisoEffective ?? 0, DiffuseScatteringFactor.BisoFloorNm2); // getU の g=0 と同じ m [nm²] (選択規則は Dsf.BisoEffective に集約)。B 未設定の原子は下限で持ち上げるので、その場合 Σσ_n は (2π/k)U'_0,back (=0) より大きい
                    // int sub = _elasticIonModel == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261118Cl 変更前
                    // var fBack = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][sub].FactorImaginaryAnnular(AccVoltage, zeroVec, m, Math.PI / 2, Math.PI, 30, 12); // 261118Cl 変更前
                    // int sub = ionModel == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261118Cl 変更 // 261225Cl 変更前
                    var fBack = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][0].FactorImaginaryAnnular(AccVoltage, zeroVec, m, Math.PI / 2, Math.PI, 30, 12, model: absModel); // 261118Cl 変更
                    double sigma = sigmaScale * atoms.Occ * fBack;
                    // if (BackscatterSourceScaleForResearch != null) sigma *= BackscatterSourceScaleForResearch(atoms.AtomicNumber, AccVoltage); // 261107Cl 追加 (研究用の口、既定 null) // 261118Cl 変更前
                    if (researchScale != null) sigma *= researchScale(atoms.AtomicNumber, AccVoltage); // 261118Cl 変更: 入口で読んだ参照
                    foreach (var _ in atoms.Atom)
                        sigmaArray[siteIndex++] = sigma;
                }
            }
            #endregion
            double sigmaSum = 0; foreach (var v in sigmaArray) sigmaSum += v; // 260919Cl 追加: Σσ_n = (2π/k)U'_0,back。吸収フラックス再注入の単位深さあたり強度
            // 261118Cl 追加 (codex2 第 7 回): 再注入の重みは、0 は正当なゼロの源、NaN・負・∞ は不正な重みとして止める (旧は全部 0 の源にしていた)
            if (IncludeAbsorbedFluxBackground && dressedTail == null && !(sigmaSum >= 0 && double.IsFinite(sigmaSum)))
            {
                // throw new NumericFailureException(new NumericFailure(vIndex, -1, ...), ...); // 261118Cl 変更前 (集計に記録していなかった。codex2 第 8 回)
                var weightFailure = new NumericFailure(vIndex, -1, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.Args, NumericQuantity.EbsdReinjection);
                numeric.RecordFailure(weightFailure); // 261118Cl 変更: 例外と同じ失敗を集計にも
                throw new NumericFailureException(weightFailure, $"EBSD numeric failure at {voltages[vIndex]:g6} kV: the absorbed-flux reinjection weight Σσ = {sigmaSum} is not a finite non-negative number");
            }
            // 261118Cl 追加 (codex2 第 8 回): 局所の源 (Σσ_n|ψ(r_n)|²) を使うときは、各席の σ_n の有限性・非負性が源の非負性の前提なので入口で確かめる
            if (dressedTail == null && (!IncludeTDSBackground || double.IsFinite(SourceSmearingSigmaNm)))
                for (int n = 0; n < sigmaArray.Length; n++)
                    if (!(sigmaArray[n] >= 0 && double.IsFinite(sigmaArray[n])))
                    {
                        var sigmaFailure = new NumericFailure(vIndex, -1, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.Args, NumericQuantity.EbsdLocal);
                        numeric.RecordFailure(sigmaFailure);
                        throw new NumericFailureException(sigmaFailure, $"EBSD numeric failure at {voltages[vIndex]:g6} kV: the local backscattering weight σ of site #{n} = {sigmaArray[n]} is not a finite non-negative number");
                    }
            // var reinjectionScale = new double[Thicknesses.Length]; // 261118Cl 追加 (codex2 第 7 回) // 261118Cl 変更 (第 8 回): 局所の源にも同じ平面波の尺度を使うので名前を変えた
            // 261118Cl (codex2 第 7・8 回): 平面波の尺度 Σσ·t。再注入 (失われる前の流束) と局所の源 (平面波の極限の値) の生値の尺度
            var planeWaveScale = new double[Thicknesses!.Length];
            for (int t = 0; t < planeWaveScale.Length; t++) planeWaveScale[t] = sigmaSum * Thicknesses[t];

            var referenceSurface = Vector3DBase.Normarize(Surface); // (260321Ch) 新経路では固定表面系を基準に、等価な beam / surface 条件へ変換する
            var referenceBeamDirection = Vector3DBase.Normarize(-referenceSurface); // (260321Ch) 固定表面に対する法線出射方向
            var (referenceAxisU, referenceAxisV) = GetSurfaceTangentialAxes(referenceSurface); // (260321Ch) 接平面の方位も含めて局所座標系を固定する

            //var blockSize = Math.Max(1, EbsdRepresentativeDirectionBlockSize); // (260321Ch) MasterPattern 用の代表方向共有サイズ // 261231Cl 変更前
            // 261231Cl 変更: 非局所の吸収は入射方向ごとに積分するので、ポテンシャル行列を近くの画素と共有しない
            var blockSize = UseNonLocalAbsorption ? 1 : Math.Max(1, EbsdRepresentativeDirectionBlockSize);
            if (IncludeTDSBackground)
                ebsdBackground = new double[BeamDirections.Length][];
            double tdsCoeff = IncludeTDSBackground ? 2 * Math.PI / kvac : 0; // (260321Ch)
            double[][] ebsdIntensity;

            if (dressedTail != null) // 261109Cl 追加: 着衣つきの裾の方式 (従来の beams・ポテンシャル行列・後方 TDS 行列を確保する前に分岐)
            {
                int vIndexLocal = vIndex;
                ebsdIntensity = SolveEbsdDressedTailVoltage(dressedTail, ref dressedTailPool, kvac, u0,
                    referenceSurface, referenceBeamDirection, referenceAxisU, referenceAxisV,
                    symmetryRepresentativeIndices, symmetryRepresentativeMapping, hemisphereLength, directionGridSize,
                    atomArray, sigmaArray, tdsCoeff, ebsdBackground, thread, i =>
                    {
                        var completedDirectionCount = Interlocked.Add(ref count, symmetryRepresentativeWeights[i]);
                        if (completedDirectionCount / 50 != (completedDirectionCount - symmetryRepresentativeWeights[i]) / 50
                            || completedDirectionCount == (long)BeamDirections.Length * (vIndexLocal + 1))
                            // bwEBSDNew.ReportProgress(completedDirectionCount, reportString); // 261223Cl 変更前
                            reportDirections(completedDirectionCount, reportString);
                    });
                if (bwEBSDNew.CancellationPending) { e.Cancel = true; return; }
            }
            else
            { // 261109Cl 追加: 従来の経路 (字下げは変えない)
            #region beamsPreliminary
            // if (grid == 1 && !IncludeTDSBackground) { ... } else { ... } // (260321Ch) 旧実装: blockSize=1 だけ専用経路に分けていた
            // if (BeamDirections.Length % 2 != 0) throw ... // (260327Ch) 電圧ごとに不変なのでループ外へ移動
            // var hemisphereLength = BeamDirections.Length / 2; // (260327Ch)
            // var directionGridSize = (int)Math.Sqrt(hemisphereLength); // (260327Ch)
            var mapping = new int[BeamDirections.Length];
            Array.Fill(mapping, -1); // (260327Ch) symmetry representative だけ preliminary mapping を持つ
            var representativeIndices = new List<int>();
            var representativeIndexToDense = new Dictionary<int, int>();
            foreach (var symmetryRepresentativeIndex in symmetryRepresentativeIndices)
            {
                var hemisphereOffset = symmetryRepresentativeIndex / hemisphereLength * hemisphereLength;
                var localIndex = symmetryRepresentativeIndex - hemisphereOffset;
                var w = localIndex % directionGridSize;
                var h = localIndex / directionGridSize;
                var wIndex = Math.Min((w / blockSize) * blockSize + blockSize / 2, directionGridSize - 1);
                var hIndex = Math.Min((h / blockSize) * blockSize + blockSize / 2, directionGridSize - 1);
                var representativeIndex = hemisphereOffset + wIndex + hIndex * directionGridSize; // (260327Ch) symmetry representative に対してだけ近傍共有を作る
                // 261118Cl 追加 (codex2 第 15 回 §4 の 2): 六方格子ではブロックの中心が六角形の外の無効なセル (方向 null) に落ちうる (格子 > 512 の三方・六方の外周)。
                //   旧はその null の方向を代表に解いた値を写した (Mg の格子 13・ブロック 3 でブロック 1 と 50 % 超の差)。そのときは画素そのものを代表にする
                if (BeamDirections[representativeIndex] == null)
                    representativeIndex = symmetryRepresentativeIndex;
                if (!representativeIndexToDense.TryGetValue(representativeIndex, out var denseIndex))
                {
                    denseIndex = representativeIndices.Count;
                    representativeIndexToDense.Add(representativeIndex, denseIndex);
                    representativeIndices.Add(representativeIndex);
                }
                mapping[symmetryRepresentativeIndex] = denseIndex;
            }

            // 261107Cl 追加: 代表方向を塊に分けて「前計算 → 後方 TDS 行列 → 解く → 返す」を繰り返す (旧は全代表方向の前計算を同時に持ち、峰が G² と 1/対称の数に比例した。
            //   G512・16×40 の Si で確保 86 GB)。方向ごとの計算は独立なので値は変わらない。塊の大きさは EbsdRepresentativeChunkSize (0 = 自動)。
            //   解く側は代表方向を前計算の番号 (mapping) の順に並べ、塊ごとにその範囲だけ解く (blockSize > 1 で 1 つの前計算を複数の代表が共有しても塊をまたがない)。
            var chunkSize = ResolveEbsdRepresentativeChunkSize(representativeIndices.Count, nAtoms);
            var orderedSymmetryRepresentatives = symmetryRepresentativeIndices.OrderBy(index => mapping[index]).ToArray(); // OrderBy は安定
            // var beamsPreliminary = new (Vector3DBase EquivalentSurface, Vector3DBase EquivalentVecK0, Beam[] Beams, Complex[] PotentialMatrix, Complex[] PhaseNG)[representativeIndices.Count]; // 261107Cl 変更前
            var beamsPreliminary = new (Vector3DBase EquivalentSurface, Vector3DBase EquivalentVecK0, Beam[] Beams, Complex[] PotentialMatrix, Complex[] PhaseNG)[Math.Min(chunkSize, representativeIndices.Count)];
            var representativeOptions = directionOptions;
            Complex[]?[]? muBackArrays = null;
            BackSourceNode[]?[]? backNodeArrays = null; // 261118Cl 追加 (codex2 第 5 回): 軸を合わせる後方源の表 (代表ごと)
            // 261118Cl 追加 (後方源の検証の批判の段): Δhkl ごとの 3 点は方向に依らないので、入れ物は塊をまたいで電圧ごとに 1 つ
            //   (旧は塊ごとに作り直し、異方性の単斜晶で 3 点の評価が塊の数だけ繰り返されて時間が ×2.3〜2.5 になった)
            //var backNodeCacheForVoltage = IncludeTDSBackground && backSourceAxis && !double.IsFinite(SourceSmearingSigmaNm) ? new ConcurrentDictionary<int, Lazy<BackSourceNode>>() : null; // 261118Cl: 値は Lazy (同時の評価の重複を防ぐ) // 261126Cl 変更前
            var backNodeCacheForVoltage = IncludeTDSBackground && backSourceAxis && !double.IsFinite(SourceSmearingSigmaNm) ? new ConcurrentDictionary<long, Lazy<BackSourceNode>>() : null; // 261118Cl: 値は Lazy (同時の評価の重複を防ぐ) // 261126Cl
            var potentialCacheForVoltage = new ConcurrentDictionary<long, Complex>(); // 261219Cl 追加: 局所形式の U の表 (指数の差 → 行列要素)。電圧で値が変わるので電圧ごと
            var nonLocalPlan = UseNonLocalAbsorption ? CreateStemNonLocalKernelPlan(AccVoltage, 0, Math.PI, NonLocalAbsorptionTheta, NonLocalAbsorptionPhi) : null; // 261231Cl 追加
            ebsdIntensity = new double[BeamDirections.Length][]; // 261107Cl 移動 (旧は解くループの直前)
            int orderedPosition = 0; // 261107Cl 追加: orderedSymmetryRepresentatives の中の、次の塊の先頭
            for (int chunkStart = 0; chunkStart < representativeIndices.Count; chunkStart += chunkSize) // 261107Cl 追加
            {
            int chunkEnd = Math.Min(chunkStart + chunkSize, representativeIndices.Count), chunkLength = chunkEnd - chunkStart; // 261107Cl 追加
            int orderedStart = orderedPosition; // 261107Cl 追加: この塊の前計算 [chunkStart, chunkEnd) を使う代表方向の範囲 [orderedStart, orderedPosition)
            while (orderedPosition < orderedSymmetryRepresentatives.Length && mapping[orderedSymmetryRepresentatives[orderedPosition]] < chunkEnd)
                orderedPosition++;
            int orderedEnd = orderedPosition;
            try
            {
                // Parallel.For(0, representativeIndices.Count, representativeOptions, (denseIndex, state) => // 261107Cl 変更前
                Parallel.For(0, chunkLength, representativeOptions, (denseIndex, state) => // 261107Cl: denseIndex は塊の中の番号
                {
                    if (bwEBSDNew.CancellationPending)
                    {
                        state.Stop();
                        return;
                    }

                    // var representativeIndex = representativeIndices[denseIndex]; // 261107Cl 変更前
                    var representativeIndex = representativeIndices[chunkStart + denseIndex];
                    var direction = BeamDirections[representativeIndex];
                    var (equivalentBeamDirection, equivalentSurface) = GetCrystalFixedMasterEquivalentBeamAndSurface(direction, referenceSurface, referenceBeamDirection, referenceAxisU, referenceAxisV); // (260321Ch)
                    var equivalentVecK0 = getVecK0(kvac, u0, equivalentBeamDirection, equivalentSurface); // (260321Ch)
                    // var beams = Find_gVectors(BaseRotation, equivalentVecK0, equivalentSurface, MaxNumOfBloch); // (260321Ch) BaseRotation を固定して gCache を再利用する // 261108Cl 変更前
                    // var beams = EbsdBeamSelectionResearchHook is { } beamHook // 261108Cl 追加: ビーム選択の研究用の口 (既定 null で従来の Find_gVectors) // 261118Cl 変更前
                    var beams = beamSelectionHook is { } beamHook // 261118Cl 変更 (codex2 第 15 回): 走行の初めに読んだ口を使う
                        ? beamHook(this, equivalentVecK0, equivalentSurface, MaxNumOfBloch)
                        : Find_gVectors(BaseRotation!, equivalentVecK0, equivalentSurface, MaxNumOfBloch); // (260321Ch) BaseRotation を固定して gCache を再利用する
                    // var potentialMatrix = UseNonLocalAbsorption ? getPotentialMatrix(beams, 0, Math.PI) : getPotentialMatrix(beams); // (260321Ch) 旧実装
                    // var potentialMatrix = RentMasterPatternPotentialMatrix(beams); // (260321Ch) // 261219Cl 変更前
                    // var potentialMatrix = RentMasterPatternPotentialMatrix(beams, potentialCacheForVoltage); // 261219Cl 変更: 指数の差で引く表を方向をまたいで使う // 261231Cl 変更前
                    var potentialMatrix = RentMasterPatternPotentialMatrix(beams, potentialCacheForVoltage, equivalentVecK0, nonLocalPlan); // 261231Cl 変更
                    var phaseNG = CreatePhaseFactors(atomArray, nAtoms, beams); // (260321Ch)
                    beamsPreliminary[denseIndex] = (equivalentSurface, equivalentVecK0, beams, potentialMatrix, phaseNG);
                });

                #endregion

                #region muBack
                if (IncludeTDSBackground)
                {
                    uDictionary.Clear();
                    muBackArrays = new Complex[beamsPreliminary.Length][];
                    // var backNodeCache = MasterBackSourceAxisCorrection ? new ConcurrentDictionary<int, (Complex V0, Complex V45, Complex V90)>() : null; // 261118Cl 追加 (1 時間より前の版)
                    // 261118Cl 変更 (codex2 第 5 回): 軸を合わせるときは行列の代わりに Δhkl ごとの 3 点の表 (backNodeArrays) を作り、画素ごとの軸で組む (ブロック共有の画素も自分の軸で)
                    // var backNodeCache = backSourceAxis && !double.IsFinite(SourceSmearingSigmaNm) ? new ConcurrentDictionary<int, BackSourceNode>() : null; // 261118Cl 変更前 (塊ごとに作り直していた)
                    var backNodeCache = backNodeCacheForVoltage; // 261118Cl 変更: 電圧ごとの入れ物
                    if (backNodeCache != null) backNodeArrays = new BackSourceNode[beamsPreliminary.Length][];

                    Parallel.For(0, beamsPreliminary.Length, representativeOptions, idx =>
                    {
                        var bp = beamsPreliminary[idx].Beams;
                        if (bp == null) return;
                        // muBackArrays[idx] = CreateMasterPatternMuBack(AccVoltage, bp); // (260321Ch) // 260919Cl 変更前
                        muBackArrays[idx] = double.IsFinite(SourceSmearingSigmaNm)
                            ? CreateSmearedLocalSourceMatrix(bp, atomArray, sigmaArray, tdsCoeff, SourceSmearingSigmaNm) // 260919Cl 追加 (試行): ぼかした局所源 (非局所源より優先)
                            // : CreateMasterPatternMuBack(AccVoltage, bp); // (260321Ch) // 261118Cl 変更前
                            // : CreateMasterPatternMuBack(AccVoltage, bp, backNodeCache == null ? null : beamsPreliminary[idx].EquivalentVecK0, backNodeCache); // 261118Cl 変更 (1 時間より前の版: 代表の軸で組んでいた)
                            : backNodeCache == null ? CreateMasterPatternMuBack(AccVoltage, bp) : null; // 261118Cl 変更: 軸を合わせるときは下の表だけ
                        if (backNodeCache != null && !double.IsFinite(SourceSmearingSigmaNm))
                            backNodeArrays![idx] = CreateMasterPatternMuBackNodes(AccVoltage, bp, backNodeCache); // 261118Cl 追加
                    });
                    uDictionary.Clear();
                }
                #endregion

                #region 各方向での EBSD 強度計算
                // ebsdIntensity = beamDirectionsP.Select((beamDirection, i) => ...).ToArray(); // (260321Ch) 旧実装: PLINQ ベース
                var threadLocalBeams = new ThreadLocal<Beam[]?>(() => null, true); // (260321Ch) 方向ごとの rent/return をやめ、スレッドごとに作業配列を再利用する
                var threadLocalGMap = new ThreadLocal<int[]?>(() => null, true); // (260321Ch)
                var threadLocalPhaseFiltered = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalMuBackFiltered = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalEigenMatrix = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalPsi0 = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalAlpha = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalEigenValues = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalEigenVectors = new ThreadLocal<Complex[]?>(() => null, true); // (260321Ch)
                var threadLocalNumeric = new ThreadLocal<NumericStatsAccumulator>(() => new NumericStatsAccumulator(), true); // 261118Cl 追加: worker ごとの数値の集計
                try
                {
                    // ebsdIntensity = new double[BeamDirections.Length][]; // 261107Cl 変更前 (塊のループの前へ移動)
                    // Parallel.For(0, symmetryRepresentativeIndices.Count, directionOptions, (representativeDenseIndex, state) => // 261107Cl 変更前
                    Parallel.For(0, orderedEnd - orderedStart, directionOptions, (representativeDenseIndex, state) => // 261107Cl: この塊の前計算を使う代表方向だけ
                    {
                        if (bwEBSDNew.CancellationPending)
                        {
                            state.Stop();
                            return;
                        }

                        // var i = symmetryRepresentativeIndices[representativeDenseIndex]; // (260327Ch) exact symmetry representative だけ動力学計算する // 261107Cl 変更前
                        var i = orderedSymmetryRepresentatives[orderedStart + representativeDenseIndex]; // 261107Cl
                        var acc = threadLocalNumeric.Value!; // 261118Cl 追加: この worker の数値の集計
                        acc.Directions++; // 261118Cl 追加 (codex2 第 7 回): 実験の分母 (ビームが無くて戻った方向も別に数える)

                        // 260321Cl: beamsBase / potentialMatrix / phaseNG は代表方向から共有 (Phase 1 の blockSize 近似)
                        //           equivalentVecK0 / equivalentSurface は各方向で個別計算 (バグ修正: 旧実装は代表の K0 を全方向に流用していた)
                        // var (_, _, beamsBase, potentialMatrix, phaseNG) = beamsPreliminary[mapping[i]]; // 261107Cl 変更前
                        // var muBackBase = IncludeTDSBackground ? muBackArrays?[mapping[i]] : null; // 261107Cl 変更前
                        var (_, _, beamsBase, potentialMatrix, phaseNG) = beamsPreliminary[mapping[i] - chunkStart]; // 261107Cl: 塊の中の番号
                        var muBackBase = IncludeTDSBackground ? muBackArrays?[mapping[i] - chunkStart] : null;
                        var backNodeBase = IncludeTDSBackground ? backNodeArrays?[mapping[i] - chunkStart] : null; // 261118Cl 追加
                        var baseLen = beamsBase?.Length ?? 0;
                        if (baseLen == 0)
                        {
                            acc.NoBeamDirections++; // 261118Cl 追加
                            return;
                        }

                        // 260321Cl 追加: 各方向固有の等価ビーム方向・表面法線・K0 を計算
                        var direction_i = BeamDirections[i];
                        var (equivalentBeamDirection_i, equivalentSurface_i) = GetCrystalFixedMasterEquivalentBeamAndSurface(
                            direction_i, referenceSurface, referenceBeamDirection, referenceAxisU, referenceAxisV);
                        var equivalentVecK0_i = getVecK0(kvac, u0, equivalentBeamDirection_i, equivalentSurface_i);

                        // var beams = ArrayPool<Beam>.Shared.Rent(baseLen); // (260321Ch) 旧実装: 方向ごとに rent/return していた
                        var beams = threadLocalBeams.Value;
                        if (beams is null || beams.Length < baseLen)
                        {
                            if (beams != null)
                                ArrayPool<Beam>.Shared.Return(beams); // (260321Ch)
                            beams = ArrayPool<Beam>.Shared.Rent(baseLen); // (260321Ch)
                            threadLocalBeams.Value = beams; // (260321Ch)
                        }

                        var bLen = 0;
                        double[] intensity;
                        double[]? background = null;

                        reset_gVectors(baseLen, beamsBase!, BaseRotation!, equivalentVecK0_i, equivalentSurface_i, ref beams); // 260321Cl: 旧 equivalentVecK0/Surface → 各方向固有の値

                        for (int beamIndex = 0; beamIndex < baseLen; beamIndex++)
                            if (beams[beamIndex].P > 0)
                                beams[bLen++] = beams[beamIndex]; // (260321Ch) 元の順序を保ったまま前方へ詰める

                        if (bLen == 0)
                        {
                            acc.NoBeamDirections++; // 261118Cl 追加
                            return;
                        }

                        var gMap = threadLocalGMap.Value;
                        if (gMap is null || gMap.Length < bLen)
                        {
                            if (gMap != null)
                                ArrayPool<int>.Shared.Return(gMap); // (260321Ch)
                            gMap = ArrayPool<int>.Shared.Rent(bLen); // (260321Ch)
                            threadLocalGMap.Value = gMap; // (260321Ch)
                        }

                        int baseIndex = 0;
                        for (int g = 0; g < bLen; g++)
                        {
                            var idx = beams[g].Index;
                            while (baseIndex < baseLen && beamsBase![baseIndex].Index != idx)
                                baseIndex++;
                            if (baseIndex >= baseLen)
                                throw new InvalidOperationException("Filtered beam could not be mapped back to beamsBase."); // (260321Ch)
                            gMap[g] = baseIndex;
                        }

                        int phaseFilteredLength = nAtoms * bLen;
                        var phaseFiltered = threadLocalPhaseFiltered.Value;
                        if (phaseFiltered is null || phaseFiltered.Length < phaseFilteredLength)
                        {
                            if (phaseFiltered != null)
                                Shared.Return(phaseFiltered); // (260321Ch)
                            phaseFiltered = Shared.Rent(phaseFilteredLength); // (260321Ch)
                            threadLocalPhaseFiltered.Value = phaseFiltered; // (260321Ch)
                        }
                        var phaseFilteredSpan = phaseFiltered.AsSpan(0, phaseFilteredLength); // (260321Ch) Span で利用範囲だけを扱う
                        for (int g = 0; g < bLen; g++)
                            phaseNG.AsSpan(gMap[g] * nAtoms, nAtoms).CopyTo(phaseFilteredSpan.Slice(g * nAtoms, nAtoms)); // (260321Ch)

                        Complex[]? muBackFiltered = null;
                        // if (muBackBase != null) // 261118Cl 変更前
                        if (muBackBase != null || backNodeBase != null) // 261118Cl 変更: 軸を合わせる表からも組む
                        {
                            int muBackFilteredLength = bLen * bLen;
                            muBackFiltered = threadLocalMuBackFiltered.Value;
                            if (muBackFiltered is null || muBackFiltered.Length < muBackFilteredLength)
                            {
                                if (muBackFiltered != null)
                                    Shared.Return(muBackFiltered); // (260321Ch)
                                muBackFiltered = Shared.Rent(muBackFilteredLength); // (260321Ch)
                                threadLocalMuBackFiltered.Value = muBackFiltered; // (260321Ch)
                            }
                            if (backNodeBase == null)
                                for (int col = 0; col < bLen; col++)
                                {
                                    int dstColOffset = col * bLen;
                                    int srcColOffset = gMap[col] * baseLen;
                                    for (int row = 0; row < bLen; row++)
                                        muBackFiltered[dstColOffset + row] = muBackBase![srcColOffset + gMap[row]]; // (260321Ch)
                                }
                            else
                            {
                                // 261118Cl 追加 (codex2 第 5 回): この画素の入射の向き (正負は問わない) を軸に、Δhkl ごとの 3 点から組む (ブロック共有の画素も自分の軸)
                                double kl = equivalentVecK0_i.Length, ax = equivalentVecK0_i.X / kl, ay = equivalentVecK0_i.Y / kl, az = equivalentVecK0_i.Z / kl;
                                for (int col = 0; col < bLen; col++)
                                {
                                    int dstColOffset = col * bLen;
                                    int srcColOffset = gMap[col] * baseLen;
                                    for (int row = 0; row < bLen; row++)
                                        muBackFiltered[dstColOffset + row] = backNodeBase[srcColOffset + gMap[row]].At(ax, ay, az);
                                }
                            }
                        }

                        int eigenMatrixLength = bLen * bLen;
                        var eigenMatrix = threadLocalEigenMatrix.Value;
                        if (eigenMatrix is null || eigenMatrix.Length < eigenMatrixLength)
                        {
                            if (eigenMatrix != null)
                                Shared.Return(eigenMatrix); // (260321Ch)
                            eigenMatrix = Shared.Rent(eigenMatrixLength); // (260321Ch)
                            threadLocalEigenMatrix.Value = eigenMatrix; // (260321Ch)
                        }
                        // getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix); // 260602Cl 変更前: pooled potentialMatrix は長さ不一致で毎回ローカル再計算され非局所吸収を喪失していた
                        getEigenMatrix(bLen, beams, gMap, baseLen, potentialMatrix, ref eigenMatrix); // 260602Cl: 事前計算済み basePotential から gMap で部分抽出 (再計算ゼロ・非局所吸収を保持)

                        Complex[]? eigenValues, eigenVectors, alpha;
                        // if (solver == Solver.Eigen_Eigen && EigenEnabled) // 261118Cl 変更前
                        if (solver == Solver.Eigen_Eigen && eigenEnabled) // 261118Cl 変更 (codex2 第 7 回): 入口で読んだ値
                        {
                            eigenValues = threadLocalEigenValues.Value;
                            if (eigenValues is null || eigenValues.Length < bLen)
                            {
                                if (eigenValues != null)
                                    Shared.Return(eigenValues); // (260321Ch)
                                eigenValues = Shared.Rent(bLen); // (260321Ch)
                                threadLocalEigenValues.Value = eigenValues; // (260321Ch)
                            }

                            eigenVectors = threadLocalEigenVectors.Value;
                            if (eigenVectors is null || eigenVectors.Length < eigenMatrixLength)
                            {
                                if (eigenVectors != null)
                                    Shared.Return(eigenVectors); // (260321Ch)
                                eigenVectors = Shared.Rent(eigenMatrixLength); // (260321Ch)
                                threadLocalEigenVectors.Value = eigenVectors; // (260321Ch)
                            }

                            // NativeWrapper.EigenSolver(bLen, eigenMatrix, ref eigenValues, ref eigenVectors); // (260321Ch) 固有値・固有ベクトルもスレッドごとに再利用する // 261107Cl 変更前
                            // if (EbsdEigenSolverResearchHook is { } evdHook) // 261107Cl 追加: 研究用の口 (既定 null で従来の経路) // 261118Cl 変更前
                            if (evdHook != null) // 261118Cl 変更 (codex2 第 7 回): 入口で読んだ口
                                evdHook(bLen, eigenMatrix, eigenValues, eigenVectors);
                            else if (evdChecked) // 261118Cl 追加 (単位 6): 検査つき (未収束・非有限は出力を NaN で埋めて状態を返す。旧は未収束のとき未初期化の領域を写した)
                            {   // 261118Cl (第 7 回): 失敗ならこの方向で止める (境界・積分を呼ばない)
                                if (acc.Status(NumericStage.Evd, StatusFor(NumericStage.Evd, i, NativeWrapper.EigenSolverChecked(bLen, eigenMatrix, eigenValues, eigenVectors, evdCheckFlags)), vIndex, i) is { } evdFailure)
                                    throw Failed(evdFailure);
                            }
                            else
                                NativeWrapper.EigenSolver(bLen, eigenMatrix, ref eigenValues, ref eigenVectors); // (260321Ch) 固有値・固有ベクトルもスレッドごとに再利用する

                            // var psi0Native2 = new Complex[bLen]; // (260321Ch) 旧実装: 方向ごとに毎回 new していた
                            var psi0Native2 = threadLocalPsi0.Value;
                            if (psi0Native2 is null || psi0Native2.Length < bLen)
                            {
                                if (psi0Native2 != null)
                                    Shared.Return(psi0Native2); // (260321Ch)
                                psi0Native2 = Shared.Rent(bLen); // (260321Ch)
                                threadLocalPsi0.Value = psi0Native2; // (260321Ch)
                            }
                            psi0Native2.AsSpan(0, bLen).Clear(); // (260321Ch)
                            psi0Native2[0] = One; // (260321Ch)

                            alpha = threadLocalAlpha.Value;
                            if (alpha is null || alpha.Length < bLen)
                            {
                                if (alpha != null)
                                    Shared.Return(alpha); // (260321Ch)
                                alpha = Shared.Rent(bLen); // (260321Ch)
                                threadLocalAlpha.Value = alpha; // (260321Ch)
                            }
                            // NativeWrapper.PartialPivLuSolve(bLen, eigenVectors, psi0Native2, ref alpha); // (260321Ch) // 261118Cl 変更前
                            if (evdChecked) // 261118Cl 変更 (単位 6): 検査つき (ゼロピボット・非有限を状態で返す)
                            {   // 261118Cl (第 7 回): 失敗ならこの方向で止める (積分を呼ばない)
                                if (acc.Status(NumericStage.Boundary, StatusFor(NumericStage.Boundary, i, NativeWrapper.PartialPivLuSolveChecked(bLen, eigenVectors, psi0Native2, alpha)), vIndex, i) is { } boundaryFailure)
                                    throw Failed(boundaryFailure);
                            }
                            else
                                NativeWrapper.PartialPivLuSolve(bLen, eigenVectors, psi0Native2, ref alpha); // (260321Ch)
                        }
                        else
                        {
                            var evd = new DMat(bLen, bLen, eigenMatrix.AsSpan(0, eigenMatrixLength).ToArray()).Evd(Symmetricity.Asymmetric);
                            eigenValues = ((DVec)evd.EigenValues).Values;
                            eigenVectors = ((DMat)evd.EigenVectors).Values;

                            var psi0 = new DVec(new Complex[bLen]) { [0] = One };
                            alpha = ((DVec)(evd.EigenVectors as DMat)!.LU().Solve(psi0)).Values;
                        }

                        if (eigenEnabled && muBackFiltered != null && numericRaw)
                        {
                            // 261118Cl 追加 (単位 7 の第 1 段): 生値で受けて TDS の源を集計し、旧い意味の丸めを当てる (局所の 0 配列は計算済みの印なので集計から外す)
                            //   (第 7 回): 状態が非成功なら出力を評価せずに止める (出力は保証されない)。観測した値に NaN・±∞ が有れば止める
                            int tLen = Thicknesses.Length;
                            intensity = new double[tLen]; background = new double[tLen];
                            if (acc.Status(NumericStage.Integrator, StatusFor(NumericStage.Integrator, i, NativeWrapper.EBSDSolverWithTDSRaw(bLen, eigenValues, eigenVectors, alpha, Array.Empty<Complex>(), Array.Empty<double>(), muBackFiltered, tdsCoeff, Thicknesses, intensity, background)), vIndex, i) is { } integratorFailure)
                                throw Failed(integratorFailure);
                            // 261118Cl 変更 (codex2 第 8 回): 尺度は渡した源の行列の (000,000) から t·(2π/k)·Re μ_back(000,000) (B = 0 では物理的な後方 TDS の源は 0)
                            var tdsScale = new double[tLen]; for (int t = 0; t < tLen; t++) tdsScale[t] = Thicknesses[t] * tdsCoeff * muBackFiltered[0].Real;
                            if (acc.Observe(NumericQuantity.EbsdTds, NumericObservation.Raw, background, vIndex, i, tdsScale) is { } tdsFailure)
                                throw Failed(tdsFailure);
                            acc.Exclude(NumericQuantity.EbsdLocal, tLen);
                            for (int t = 0; t < tLen; t++) background[t] = NativeWrapper.LegacyEbsdClamp(background[t]);
                        }
                        // else if (EigenEnabled && muBackFiltered != null) // 261118Cl 変更前
                        else if (eigenEnabled && muBackFiltered != null) // 261118Cl 変更 (codex2 第 7 回): 入口で読んだ値
                        {
                            // var result = NativeWrapper.EBSDSolverWithTDS(bLen, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, muBackFiltered, tdsCoeff, Thicknesses); // 261106Ch previous
                            // 261106Ch: 非局所源があれば局所値は Disk 格納で使われない。原子源0個として省略し、計算済み判定用の0配列は保持する。
                            var result = NativeWrapper.EBSDSolverWithTDS(bLen, eigenValues, eigenVectors, alpha, Array.Empty<Complex>(), Array.Empty<double>(), muBackFiltered, tdsCoeff, Thicknesses);
                            intensity = result.intensity;
                            background = result.tdsIntensity;
                        }
                        else if (eigenEnabled && numericRaw)
                        {
                            // 261118Cl 追加 (単位 7 の第 1 段): 局所の源を生値で受けて集計し、旧い意味の丸めを当てる (第 7 回: 失敗・非有限なら止める)
                            intensity = new double[Thicknesses.Length];
                            if (acc.Status(NumericStage.Integrator, StatusFor(NumericStage.Integrator, i, NativeWrapper.EBSDSolverRaw(bLen, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses, intensity)), vIndex, i) is { } integratorFailure)
                                throw Failed(integratorFailure);
                            if (acc.Observe(NumericQuantity.EbsdLocal, NumericObservation.Raw, intensity, vIndex, i, planeWaveScale) is { } localFailure) // 261118Cl (第 8 回): 尺度 Σσ·t
                                throw Failed(localFailure);
                            for (int t = 0; t < intensity.Length; t++) intensity[t] = NativeWrapper.LegacyEbsdClamp(intensity[t]);
                        }
                        // else if (EigenEnabled) // 261118Cl 変更前
                        else if (eigenEnabled) // 261118Cl 変更 (codex2 第 7 回): 入口で読んだ値
                        {
                            intensity = NativeWrapper.EBSDSolver(bLen, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses); // (260321Ch)
                        }
                        else
                        {
                            // intensity = EBSDSolverManaged(bLen, nAtoms, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses); // 261106Ch 変更前
                            // 261106Ch: native と同様、非局所源で置換される局所計算を省く。0配列は計算済みセルの印として残す。
                            // intensity = muBackFiltered is null // 261118Cl 変更前
                            //     ? EBSDSolverManaged(bLen, nAtoms, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses)
                            //     : new double[Thicknesses.Length];
                            // if (muBackFiltered != null)
                            //     background = ComputeTDSMatrixBackground(bLen, eigenValues, eigenVectors, alpha, muBackFiltered, tdsCoeff, Thicknesses);
                            // 261118Cl 変更 (codex2 第 7 回): managed の局所・TDS も生値で受けて集計し (非有限なら止める)、従来の丸め Math.Max(0, ·) を当てる (見える値は同じ)
                            if (muBackFiltered is null)
                            {
                                intensity = EBSDSolverManagedRaw(bLen, nAtoms, eigenValues, eigenVectors, alpha, phaseFiltered, sigmaArray, Thicknesses);
                                if (acc.Observe(NumericQuantity.EbsdLocal, NumericObservation.Raw, intensity, vIndex, i, planeWaveScale) is { } localFailure) // 261118Cl (第 8 回): 尺度 Σσ·t
                                    throw Failed(localFailure);
                                for (int t = 0; t < intensity.Length; t++) intensity[t] = Math.Max(0, intensity[t]);
                            }
                            else
                            {
                                intensity = new double[Thicknesses.Length];
                                acc.Exclude(NumericQuantity.EbsdLocal, intensity.Length);
                                background = ComputeTDSMatrixBackgroundRaw(bLen, eigenValues, eigenVectors, alpha, muBackFiltered, tdsCoeff, Thicknesses);
                                var tdsScale = new double[background.Length]; for (int t = 0; t < tdsScale.Length; t++) tdsScale[t] = Thicknesses[t] * tdsCoeff * muBackFiltered[0].Real; // 261118Cl (第 8 回)
                                if (acc.Observe(NumericQuantity.EbsdTds, NumericObservation.Raw, background, vIndex, i, tdsScale) is { } tdsFailure)
                                    throw Failed(tdsFailure);
                                for (int t = 0; t < background.Length; t++) background[t] = Math.Max(0, background[t]);
                            }
                        }

                        // 260919Cl 追加: 吸収で失われたフラックスを拡散背景として再注入 (局所源・非局所源のどちらにも同じ量を足す)
                        if (IncludeAbsorbedFluxBackground)
                        {
                            // var diffuse = ComputeAbsorbedFluxBackground(bLen, eigenValues, eigenVectors, alpha, sigmaSum, Thicknesses); // 261106Ch 変更前
                            var pOverP0 = new double[bLen]; // 261106Ch: 行割りした Bloch 系の生存フラックスを使う (再注入 opt-in のみ)
                            for (int g = 0; g < bLen; g++) pOverP0[g] = beams[g].P / beams[0].P;
                            // var diffuse = ComputeAbsorbedFluxBackground(bLen, eigenValues, eigenVectors, alpha, sigmaSum, Thicknesses, pOverP0); // 261118Cl 変更前
                            // 261118Cl 変更 (codex2 第 7 回): 再注入の源を生値で受けて集計し (非有限なら止める)、従来の丸め Math.Max(0, ·) を当てる (Σσ > 0 では見える値は同じ。
                            //   Σσ が不正な重みなら電圧の入口で止めている)
                            var diffuse = ComputeAbsorbedFluxBackgroundRaw(bLen, eigenValues, eigenVectors, alpha, sigmaSum, Thicknesses, pOverP0);
                            // 261118Cl 変更 (codex2 第 8 回): 有意な負 (x < −EbsdReinjectionNegativeTolerance·Σσ·t) は失敗、それ未満の負は数えて表示上 0
                            if (acc.Observe(NumericQuantity.EbsdReinjection, NumericObservation.Raw, diffuse, vIndex, i, planeWaveScale, EbsdReinjectionNegativeTolerance) is { } reinjectionFailure)
                                throw Failed(reinjectionFailure);
                            for (int t = 0; t < diffuse.Length; t++) diffuse[t] = Math.Max(0.0, diffuse[t]);
                            var dst = background ?? intensity; // 非局所源が有るときは intensity は使われない (Disk 格納部で background が優先)
                            for (int t = 0; t < diffuse.Length; t++) dst[t] += diffuse[t];
                        }
                        // 261118Cl 追加 (単位 7): 足した後の値 (各源を丸めた後の和)。非有限ならマスターへ渡さずに止める
                        if (acc.Observe(NumericQuantity.EbsdTotal, NumericObservation.AfterClamp, background ?? intensity, vIndex, i) is { } totalFailure)
                            throw Failed(totalFailure);

                        if (background != null)
                            ebsdBackground![i] = background;

                        ebsdIntensity[i] = intensity;

                        var completedDirectionCount = Interlocked.Add(ref count, symmetryRepresentativeWeights[i]); // (260327Ch) progress は full grid 基準で進める
                        if (completedDirectionCount / 50 != (completedDirectionCount - symmetryRepresentativeWeights[i]) / 50
                            || completedDirectionCount == (long)BeamDirections.Length * (vIndex + 1))
                            // bwEBSDNew.ReportProgress(completedDirectionCount, reportString); // 261223Cl 変更前
                            reportDirections(completedDirectionCount, reportString);
                    });

                    // 261107Cl 変更前 (埋め戻しは全部の塊が終わってから。塊のループの後へ移動):
                    // for (int i = 0; i < BeamDirections.Length; i++)
                    // {
                    //     var representativeIndex = symmetryRepresentativeMapping[i];
                    //     if (representativeIndex < 0 || representativeIndex == i) // 260331Cl 無効セル (-1) もスキップ
                    //         continue;
                    //
                    //     ebsdIntensity[i] = ebsdIntensity[representativeIndex]; // (260327Ch) 未計算方向は exact representative から埋め戻す
                    //     if (ebsdBackground != null)
                    //         ebsdBackground[i] = ebsdBackground[representativeIndex]; // (260327Ch)
                    // }
                }
                finally
                {
                    foreach (var beams in threadLocalBeams.Values.OfType<Beam[]>()) // (260403Ch) null 除外は OfType に寄せる
                        ArrayPool<Beam>.Shared.Return(beams);
                    foreach (var gMap in threadLocalGMap.Values.OfType<int[]>())
                        ArrayPool<int>.Shared.Return(gMap);
                    foreach (var phaseFiltered in threadLocalPhaseFiltered.Values.OfType<Complex[]>())
                        Shared.Return(phaseFiltered);
                    foreach (var muBackFiltered in threadLocalMuBackFiltered.Values.OfType<Complex[]>())
                        Shared.Return(muBackFiltered);
                    foreach (var eigenMatrix in threadLocalEigenMatrix.Values.OfType<Complex[]>())
                        Shared.Return(eigenMatrix);
                    foreach (var psi0 in threadLocalPsi0.Values.OfType<Complex[]>())
                        Shared.Return(psi0);
                    foreach (var alpha in threadLocalAlpha.Values.OfType<Complex[]>())
                        Shared.Return(alpha);
                    foreach (var eigenValues in threadLocalEigenValues.Values.OfType<Complex[]>())
                        Shared.Return(eigenValues);
                    foreach (var eigenVectors in threadLocalEigenVectors.Values.OfType<Complex[]>())
                        Shared.Return(eigenVectors);

                    threadLocalBeams.Dispose(); // (260321Ch)
                    threadLocalGMap.Dispose(); // (260321Ch)
                    threadLocalPhaseFiltered.Dispose(); // (260321Ch)
                    threadLocalMuBackFiltered.Dispose(); // (260321Ch)
                    threadLocalEigenMatrix.Dispose(); // (260321Ch)
                    threadLocalPsi0.Dispose(); // (260321Ch)
                    threadLocalAlpha.Dispose(); // (260321Ch)
                    threadLocalEigenValues.Dispose(); // (260321Ch)
                    threadLocalEigenVectors.Dispose(); // (260321Ch)
                    foreach (var acc in threadLocalNumeric.Values) numeric.Merge(acc); // 261118Cl 追加: Parallel.For が戻った後 (単一のスレッド) に合わせる
                    threadLocalNumeric.Dispose();
                }
                #endregion
            }
            finally
            {
                foreach (var preliminary in beamsPreliminary)
                {
                    ReturnMasterPatternBuffer(preliminary.PotentialMatrix); // (260321Ch)
                    ReturnMasterPatternBuffer(preliminary.PhaseNG); // (260321Ch)
                }

                if (muBackArrays != null)
                    foreach (var muBack in muBackArrays)
                        ReturnMasterPatternBuffer(muBack); // (260321Ch)
                Array.Clear(beamsPreliminary); // 261107Cl 追加: 次の塊 (最後の塊は短い) に前の塊の参照を残さない
                muBackArrays = null; // 261107Cl 追加
                backNodeArrays = null; // 261118Cl 追加
            }
            if (bwEBSDNew.CancellationPending) break; // 261107Cl 追加
            } // 261107Cl 追加: 塊のループの終わり
            if (bwEBSDNew.CancellationPending) { e.Cancel = true; return; } // 261107Cl 追加 (codex2 第 11 回): 中断したら残りのエネルギーへ進まない (途中の Disks は完成として渡さない)
            } // 261109Cl 追加: 従来の経路の終わり

            for (int i = 0; i < BeamDirections.Length; i++) // 261107Cl 移動 (旧は解くループの直後): 未計算方向は exact representative から埋め戻す
            {
                var representativeIndex = symmetryRepresentativeMapping[i];
                if (representativeIndex < 0 || representativeIndex == i) // 260331Cl 無効セル (-1) もスキップ
                    continue;

                ebsdIntensity[i] = ebsdIntensity[representativeIndex]; // (260327Ch)
                if (ebsdBackground != null)
                    ebsdBackground[i] = ebsdBackground[representativeIndex]; // (260327Ch)
            }

            #region Disk への格納
            if (EbsdPlaneOutput is { } planes) // 261223Cl 追加: 強度を平面へ直接書く
                Parallel.For(0, Thicknesses.Length, t =>
                {
                    int half = BeamDirections.Length / 2, plane = vIndex * Thicknesses.Length + t;
                    var (positive, negative) = (new float[half], new float[half]);
                    for (int r = 0; r < BeamDirections.Length; r++)
                        if (ebsdIntensity[r] is not null)
                            (r < half ? positive : negative)[r < half ? r : r - half] = (float)Math.Max(0, ebsdBackground?[r]?[t] ?? ebsdIntensity[r][t]);
                    (planes.Positive[plane], planes.Negative[plane]) = (positive, negative);
                });
            else
            {
            Disks![vIndex] = new CBED_Disk[Thicknesses.Length];
            Parallel.For(0, Thicknesses.Length, t =>
            {
                var amplitudes = new Complex[BeamDirections.Length];
                for (int r = 0; r < BeamDirections.Length; r++)
                    if (ebsdIntensity[r] is not null)
                    {
                        var signal = ebsdIntensity[r][t];
                        // var tds = ebsdBackground?[r]?[t] ?? 0; // 260919Cl 変更前: 局所源 + 非局所源を加算していた (同じ後方散乱過程の二重計上)
                        // amplitudes[r] = new Complex(Math.Sqrt(Math.Max(0, signal + tds)), 0); // 260919Cl 変更前
                        var value = ebsdBackground?[r]?[t] ?? signal; // 260919Cl 変更: 非局所源 (2π/k·ψ†U'_backψ) が有ればそれで局所源 Σσ_n|ψ(r_n)|² を置換する
                        amplitudes[r] = new Complex(Math.Sqrt(Math.Max(0, value)), 0);
                    }

                Disks[vIndex]![t] = new CBED_Disk([0, 0, 0], new Vector3DBase(0, 0, 0),
                    Thicknesses[t], amplitudes);
                Disks[vIndex]![t]!.Amplitudes = Disks[vIndex]![t]!.RawAmplitudes;
            });
            } // 261223Cl
            #endregion

            // if (bwEBSDNew.CancellationPending) // 261107Cl 変更前: 印を付けるだけでエネルギーのループを続けていた
            //     e.Cancel = true;
            if (bwEBSDNew.CancellationPending) { e.Cancel = true; return; } // 261107Cl
        }
        runState = NumericRunState.Completed; // 261118Cl 追加 (codex2 第 7 回)
        }
        catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException))
        {
            // 261118Cl 追加 (codex2 第 7 回): 数値の失敗は Parallel.For の包みを外して渡す (完了の通知の Error が NumericFailureException になる)。
            //   複数の worker が同時に失敗したら、(電圧, 方向, 段) の順の最初
            var first = ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a);
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(first);
        }
        finally
        {
            EbsdNumericStats = numeric.Build(e.Cancel ? NumericRunState.Cancelled : runState); // 261118Cl 追加: 取消・失敗でも集計を残す (第 7 回: run の終わり方も)
            pinnedRunSettings = previousPinned; // 261118Cl 追加 (第 8 回): 固定を元に戻す
        }
    }

    /// <summary>
    /// EigenEnabled = false (ネイティブライブラリなし) の場合のフォールバック。
    /// マネージドコードで EBSD 強度を計算する。
    ///
    /// 計算手順:
    ///   1. S 行列の構築 : S_{jj'} = Σ_n σ_n β_n^(j) conj(β_n^(j'))
    ///   2. λ の事前計算 : λ_{jj'} = 2πi(γ_j - conj(γ_j'))
    ///   3. 強度の計算   : I(t) = Real{ Σ_{jj'} S_{jj'} × F_{jj'}(t) }
    ///
    /// ネイティブ版 (_EBSDSolver) と数学的に等価だが、C# の手動ループで実行されるため
    /// Eigen の BLAS ルーチンを使うネイティブ版より遅い。
    /// </summary>
    /// <param name="bLen">ブロッホ波の数 (= 考慮する逆格子ベクトルの数)</param>
    /// <param name="nAtoms">原子の数 (対称等価位置を含む)</param>
    /// <param name="eigenValues">固有値 γ_j (bLen 個)</param>
    /// <param name="eigenVectors">固有ベクトル C_g^(j) (bLen×bLen, column-major)</param>
    /// <param name="alpha">励起振幅 α_j (bLen 個)</param>
    /// <param name="phaseNG">位相因子 P[n,g] = exp(2πi g·r_n) (nAtoms×bLen, column-major)</param>
    /// <param name="sigma">後方散乱断面積 σ_n (nAtoms 個)</param>
    /// <param name="thicknesses">厚さの配列 (tLen 個, nm 単位)</param>
    /// <returns>各厚さでの EBSD 強度 (tLen 個)。261118Cl: 丸めの前の生値 (旧い意味の丸めは <see cref="EBSDSolverManaged"/>)</returns>
    // private static double[] EBSDSolverManaged( // 261118Cl 変更前 (本体を生値の版にし、旧い名前は丸めの包みにした)
    internal static double[] EBSDSolverManagedRaw( // 261118Cl 変更 (codex2 第 7 回): 生値の本体
        int bLen, int nAtoms,
        Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, double[] thicknesses)
    {
        int tLen = thicknesses.Length;

        #region Step 1: S 行列の計算
        // ================================================================
        // Step 1: S 行列の計算
        //
        // S_{jj'} = Σ_n σ_n β_n^(j) conj(β_n^(j'))
        //
        // β_n^(j) = α_j × μ_n^(j)
        //         = α_j × Σ_g C_g^(j) exp(2πi g·r_n)
        //
        // 物理的意味:
        //   μ_n^(j) はブロッホ状態 j の波動関数を原子位置 r_n で評価した値。
        //   α_j はそのブロッホ状態の励起振幅。
        //   β_n^(j) はこれらの積で、「原子 n における状態 j の寄与」を表す。
        //   S_{jj'} は全原子にわたる β の相関を集約したもの。
        //
        // 行列積としての解釈:
        //   B[n,j] = β_n^(j) = Σ_g P[n,g] × C[g,j] × α_j
        //   S = B† diag(σ) B // 260922Cl 訂正: これは S の複素共役 (= 転置)。正しくは下の行。ネイティブ版がこの式で実装されていて強度を誤っていた (Temari の監査で発覚)
        //   S = Bᵀ diag(σ) conj(B)   (260922Cl)
        //   ネイティブ版ではこの行列積を Eigen の BLAS で高速に計算する。
        //
        // メモリ最適化:
        //   B 全体 (nAtoms×bLen) を保持せず、原子ごとに β_n を
        //   stackalloc した Span に計算し、即座に S に蓄積する。
        //   これにより GC プレッシャーを回避する。
        // ================================================================
        var S = new Complex[bLen * bLen];
        Span<Complex> betaN = stackalloc Complex[bLen];
        for (int n = 0; n < nAtoms; n++)
        {
            double sig = sigma[n];
            // β_n^(j) を原子 n について計算
            for (int j = 0; j < bLen; j++)
            {
                // μ_n^(j) = Σ_g C_g^(j) × P(n,g)
                // eigenVectors[j * bLen + g] = C_g^(j) (column-major: j列目のg行目)
                // phaseNG[g * nAtoms + n] = P(n,g) (column-major: g列目のn行目)
                Complex mu = 0;
                for (int g = 0; g < bLen; g++)
                    mu += eigenVectors[j * bLen + g] * phaseNG[g * nAtoms + n];
                betaN[j] = alpha[j] * mu;
            }

            // S に蓄積: S_{jj'} += σ_n × β_n^(j) × conj(β_n^(j'))
            // S は Hermitian (S_{jj'} = conj(S_{j'j})) だが、
            // 最終的に Tr(S·F) の実部だけを使うので、全要素を計算して問題ない。
            // 260922Cl 訂正: 使うのは Σ_jj' S_jj' F_jj' = Tr(S·Fᵀ) (添字をそろえた和)。Tr(S·F) = Σ S_jj' F_j'j ではない (S, F とも Hermitian なので両者は一般に異なる)
            for (int j = 0; j < bLen; j++)
            {
                var bj = betaN[j];
                for (int jp = 0; jp < bLen; jp++)
                    S[j * bLen + jp] += sig * bj * betaN[jp].Conjugate();
            }
        }
        #endregion

        #region Step 2: λ_{jj'} の事前計算
        // ================================================================
        // Step 2: λ_{jj'} の事前計算
        //
        // λ_{jj'} = 2πi (γ_j - conj(γ_j'))
        //         = 2πi (Re(γ_j) - Re(γ_j')) + 2πi · i · (Im(γ_j) + Im(γ_j'))
        //         = 2πi (Re(γ_j) - Re(γ_j')) - 2π (Im(γ_j) + Im(γ_j'))
        //
        // 実部: -2π(Im(γ_j) + Im(γ_j'))  → 減衰を制御
        //   Im(γ_j) > 0 なので実部は負 → exp(λt) は t とともに減衰
        //
        // 虚部: 2π(Re(γ_j) - Re(γ_j'))   → 振動を制御
        //   j ≠ j' のとき Re(γ_j) ≠ Re(γ_j') → 振動的な厚さ依存性
        //   これが菊池バンドの厚さ変化を生む
        //
        // j = j' のとき:
        //   λ_{jj} = -4π Im(γ_j) (純実数、負)
        //   F_{jj}(t) = [1 - exp(-4π Im(γ_j) t)] / (4π Im(γ_j))
        //   → 単調に t とともに増加（飽和あり）
        //
        // 吸収の物理 (電子回折の場合):
        //   Im(γ_j) > 0 のブロッホ状態は結晶内で減衰する。
        //   type-1 状態（原子位置に集中）は TDS による吸収が最大 → Im(γ) が最大。
        //   これはX線のボルマン効果（type-1 が最小吸収）とは逆。
        // ================================================================
        var lambda = new Complex[bLen * bLen];
        for (int j = 0; j < bLen; j++)
            for (int jp = 0; jp < bLen; jp++)
                lambda[j * bLen + jp] = TwoPiI * (eigenValues[j] - eigenValues[jp].Conjugate());
        #endregion

        #region Step 3: 各厚さでの強度計算
        // ================================================================
        // Step 3: 各厚さでの強度計算
        //
        // I(t) = Real{ Σ_{jj'} S_{jj'} × F_{jj'}(t) }
        //
        // F_{jj'}(t) = [exp(λ_{jj'} t) - 1] / λ_{jj'}
        //
        // λ_{jj'} ≈ 0 の場合 (縮退した固有値):
        //   ロピタルの定理より F → t
        //
        // I(t) は S の Hermitian 性から理論的に実数。
        // 数値誤差で微小な負値が出ることがあるため、呼び出し側が 0 でクランプする (ここでは生値を返す)。(261230Cl 訂正)
        // ================================================================
        var intensity = new double[tLen];
        for (int t = 0; t < tLen; t++)
        {
            double thick = thicknesses[t];
            Complex sum = 0;
            for (int j = 0; j < bLen; j++)
                for (int jp = 0; jp < bLen; jp++)
                {
                    var lam = lambda[j * bLen + jp];
                    // var F = lam.MagnitudeSquared() < 1e-30 ? thick : (Exp(lam * thick) - One) / lam; // 261106Ch 変更前
                    var F = BlochWaveIntegral.Evaluate(lam, thick); // 261106Ch: |λt| に基づく安定な厚さ積分
                    sum += S[j * bLen + jp] * F;
                }
            // intensity[t] = Math.Max(0, sum.Real); // 261118Cl 変更前 (丸めは包みの EBSDSolverManaged へ)
            intensity[t] = sum.Real; // 261118Cl 変更: 生値
        }
        #endregion

        return intensity;
    }

    /// <summary>261118Cl 追加 (codex2 第 7 回): <see cref="EBSDSolverManagedRaw"/> に旧い意味の丸め Math.Max(0, ·) (NaN は通す) を当てる薄い包み (署名・値とも従来どおり。道具・試験が反射で呼ぶ)</summary>
    private static double[] EBSDSolverManaged(
        int bLen, int nAtoms,
        Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, double[] thicknesses)
    {
        var intensity = EBSDSolverManagedRaw(bLen, nAtoms, eigenValues, eigenVectors, alpha, phaseNG, sigma, thicknesses);
        for (int t = 0; t < intensity.Length; t++) intensity[t] = Math.Max(0, intensity[t]);
        return intensity;
    }


    /// <summary>
    /// 260919Cl 追加: 吸収で干渉性チャネルから失われたフラックスの、拡散背景としての寄与 D(t) (各厚さ、tLen 個)。
    /// 261106Ch: pOverP0 を渡す本番経路は N(z) を J(z)=Σ_g(P_g/P_0)|ψ_g|² に置き換える。
    /// 行割りした方程式では J が無吸収で保存される。以下の密度 N の説明は pOverP0=null の旧規約だけに当たる。
    /// 干渉性の波の単位胞平均密度 N(z) = Σ_g |ψ_g(z)|² = Re Σ_jj' T_jj' exp(λ_jj' z)、T_jj' = α_j conj(α_j') Σ_g C_g^j conj(C_g^j')、
    /// λ_jj' = 2πi(γ_j − conj γ_j') (EBSDSolverManaged と同じ)。N(0) = 1 で吸収により単調減少する。
    /// 失われた分 1 − N(z) は方向情報を持たない拡散電子として、原子で平均の後方散乱率 Σσ_n を持つ:
    ///   D(t) = Σσ_n ∫_0^t (1 − N(z)) dz = Σσ_n [ t − Re Σ_jj' T_jj' F_jj'(t) ]。
    /// チャネリングが無い極限 (|ψ|²≡1) では干渉性項と合わせて dI/dz = Σσ_n となり、フラックスが保存する。
    /// 晶帯軸では 1s 状態の吸収が大きく N が速く減るので D も大きい。再注入は同じ方向 k に足されるため、晶帯軸の相対輝度はほぼ変わらない (実測: Si 不変、Fe3O4 で僅増)。
    /// </summary>
    // private static double[] ComputeAbsorbedFluxBackground(int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double sigmaSum, double[] thicknesses) // 261106Ch 旧シグネチャ
    // private static double[] ComputeAbsorbedFluxBackground(int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double sigmaSum, double[] thicknesses, double[] pOverP0 = null) // 261106Ch: null は旧密度規約 // 261118Cl 変更前
    /// <remarks>261118Cl 変更 (codex2 第 7 回): 本体は丸めの前の生値 Σσ·Re Σ T (t − F) を返す。重み Σσ = 0 は正当なゼロの源として 0 を返し、NaN・負・∞ の重みは
    /// そのまま掛ける (呼び出し側が不正な重みとして止める)。旧い意味 (NaN・負の重みも 0、値に Math.Max(0, ·)) は包みの <see cref="ComputeAbsorbedFluxBackground"/></remarks>
    internal static double[] ComputeAbsorbedFluxBackgroundRaw(int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double sigmaSum, double[] thicknesses, double[]? pOverP0 = null) // 261106Ch: null は旧密度規約
    {
        int tLen = thicknesses.Length;
        var result = new double[tLen];
        // if (!(sigmaSum > 0) || bLen <= 0) return result; // 261118Cl 変更前 (NaN・負の重みも 0 にしていた。この判定は包みへ)
        if (bLen <= 0 || sigmaSum == 0) return result; // 261118Cl 変更: 正当なゼロの源だけ
        if (pOverP0 != null && pOverP0.Length < bLen) // 261106Ch: 反射と重みの対応を途中で欠落させない
            throw new ArgumentException("Flux weights must cover every beam.", nameof(pOverP0));
        int bLen2 = bLen * bLen;
        var T = Shared.Rent(bLen2); // T_jj' = α_j conj(α_j') Σ_g C_g^j conj(C_g^j')。Hermitian (T_j'j = conj T_jj') なので jp ≤ j だけ作る (ArrayPool: 方向ごとの並列呼び出し)
        var expGamma = Shared.Rent(bLen * tLen); // E[j,t] = exp(2πi γ_j t)。exp(λ_jj' t) = E[j,t]·conj(E[j',t]) なので指数は bLen·tLen 回で済む
        var sum = Shared.Rent(tLen);
        try
        {
            for (int j = 0; j < bLen; j++)
            {
                var aj = alpha[j];
                for (int jp = 0; jp <= j; jp++)
                {
                    Complex g = 0;
                    // for (int gi = 0; gi < bLen; gi++) // 261106Ch 変更前: 密度の和は非等Pで保存しない
                    //     g += eigenVectors[j * bLen + gi] * eigenVectors[jp * bLen + gi].Conjugate();
                    if (pOverP0 == null) // 261106Ch: 旧ハーネスの密度規約を保持
                        for (int gi = 0; gi < bLen; gi++)
                            g += eigenVectors[j * bLen + gi] * eigenVectors[jp * bLen + gi].Conjugate();
                    else
                        for (int gi = 0; gi < bLen; gi++)
                            g += pOverP0[gi] * eigenVectors[j * bLen + gi] * eigenVectors[jp * bLen + gi].Conjugate();
                    T[j * bLen + jp] = aj * alpha[jp].Conjugate() * g;
                }
            }
            for (int j = 0; j < bLen; j++)
                for (int t = 0; t < tLen; t++)
                    expGamma[j * tLen + t] = Exp(TwoPiI * eigenValues[j] * thicknesses[t]);
            // D(t)/Σσ = t − Re Σ T F = Re Σ_jj' T_jj' (t − F_jj'(t))  (Σ T = N(0) = 1 を使う。t と ΣTF を別々に持つと弱吸収で桁落ちする)
            //   t − F = t − (e^{λt} − 1)/λ。|λt| が小さいときは級数 −(λt²/2)(1 + λt/3 + (λt)²/12) で評価 (λ=0 で厳密に 0)。
            //   Hermitian 対称 (T_j'j = conj T_jj'、(t−F)_j'j = conj (t−F)_jj') により実部は対角 + 2×下三角。
            Array.Clear(sum, 0, tLen);
            for (int j = 0; j < bLen; j++)
                for (int jp = 0; jp <= j; jp++)
                {
                    var lam = TwoPiI * (eigenValues[j] - eigenValues[jp].Conjugate());
                    var tj = jp == j ? T[j * bLen + jp] : 2 * T[j * bLen + jp];
                    for (int t = 0; t < tLen; t++)
                    {
                        double thick = thicknesses[t];
                        var lt = lam * thick;
                        Complex tMinusF = lt.MagnitudeSquared() < 1e-6
                            ? -(lt * thick / 2) * (1 + lt / 3 + lt * lt / 12)
                            : thick - (expGamma[j * tLen + t] * expGamma[jp * tLen + t].Conjugate() - One) / lam;
                        sum[t] += tj * tMinusF;
                    }
                }
            for (int t = 0; t < tLen; t++)
                // result[t] = sigmaSum * Math.Max(0.0, sum[t].Real); // 261118Cl 変更前 (丸めは包みへ)
                result[t] = sigmaSum * sum[t].Real; // 261118Cl 変更: 生値
        }
        finally { Shared.Return(T); Shared.Return(expGamma); Shared.Return(sum); }
        return result;
    }

    /// <summary>261118Cl 追加 (codex2 第 7 回): <see cref="ComputeAbsorbedFluxBackgroundRaw"/> の旧い意味の包み (署名・値とも従来どおり。道具・試験が反射で呼ぶ)。
    /// Σσ が正でなければ (NaN を含む) 0、そうでなければ Math.Max(0, Σσ·s)。Σσ が正で有限なら旧の Σσ·Math.Max(0, s) とビットまで同じ (NaN は通す)</summary>
    private static double[] ComputeAbsorbedFluxBackground(int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double sigmaSum, double[] thicknesses, double[]? pOverP0 = null)
    {
        if (!(sigmaSum > 0) || bLen <= 0) return new double[thicknesses.Length];
        var result = ComputeAbsorbedFluxBackgroundRaw(bLen, eigenValues, eigenVectors, alpha, sigmaSum, thicknesses, pOverP0);
        for (int t = 0; t < result.Length; t++) result[t] = Math.Max(0.0, result[t]);
        return result;
    }

    /// <summary>
    /// STEM 整合型 TDS バックグラウンドを U' 行列形式で計算する。 (260316Cl 追加)
    /// EigenEnabled=false の Managed フォールバック時に使用。
    /// EigenEnabled=true の場合は _EBSDSolverWithTDS (C++ Eigen) で一括計算される。
    ///
    /// 【物理モデル — STEM と同じ枠組み】
    /// Bloch波が結晶内を伝搬する際、TDS により散乱される電子のうち
    /// 後方半球 (θ ∈ [π/2, π]) に散乱される成分を計算する。
    /// STEM-HAADF で検証済みの手法 (tc†·U'·tc の深さ積分) と同じ行列形式を用いる。
    ///
    /// 【計算式】
    ///   I_TDS(t) = coeff × Re{ Σ_{jj'} M_{jj'} × F_{jj'}(t) }   ← 260922Cl 訂正: 誤り。正しくは F_{j'j}(t) (下記)
    ///   I_TDS(t) = coeff × Re{ Σ_{jj'} M_{jj'} × F_{j'j}(t) }   (260922Cl)
    ///
    /// ここで:
    ///   M_{jj'} = α_j* × [C† · U'_back · C]_{jj'} × α_{j'}
    ///   F_{jj'}(t) = [exp(λ_{jj'} t) - 1] / λ_{jj'}   ← コヒーレント信号と同じ F 行列
    ///   λ_{jj'} = 2πi (γ_j - conj(γ_{j'}))
    ///   coeff = 2π / k_vac
    /// 260922Cl: ψ†Uψ = Σ_jj' conj(α_j e^{2πiγ_j z}) (C†UC)_jj' α_j' e^{2πiγ_j' z} の指数は 2πi(γ_j' − conj γ_j) = λ_{j'j}。
    ///   旧実装は λ_{jj'} と組んでいて (Tr(M·Fᵀ) の代わりに Tr(M·F))、ネイティブの _EBSDSolverWithTDS も同じ誤りだった (Temari の監査で発覚)。
    ///
    /// U'_back は後方散乱半球の TDS 散乱行列:
    ///   U'_back[i,j] = getU(kV, g_i - g_j, null, π/2, π).Imag.Conjugate()
    ///   FactorImaginaryAnnular で θ ∈ [π/2, π] の角度範囲を積分。
    ///
    /// 【STEM との整合性】
    ///   STEM: I_TDS = ∫ tc†(z) · U'_det · tc(z) dz  (検出器角度範囲)
    ///   EBSD: I_TDS = ∫ tc†(z) · U'_back · tc(z) dz (後方散乱半球)
    ///   同じ F 行列を使うため、コヒーレント信号と同じ 1/μ スケーリングを持ち、
    ///   信号と同じオーダーの強度が得られる (260919Cl: σ_n の物理スケール化で実際にそうなった)。
    /// 260919Cl 注記: σ_n を物理スケール ((2π/k)(γ/πV)Occ·f'_back(0)) にしたので、本関数の出力は局所源の非局所版として
    ///   同じ単位になる。IncludeTDSBackground=true では加算ではなく局所源を置換する (Disk への格納部参照)。
    /// </summary>
    // private static double[] ComputeTDSMatrixBackground( // 261118Cl 変更前 (本体を生値の版にし、旧い名前は丸めの包みにした)
    internal static double[] ComputeTDSMatrixBackgroundRaw( // 261118Cl 変更 (codex2 第 7 回): 生値の本体 (旧い意味の丸めは ComputeTDSMatrixBackground)
        int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] muBack, double coeff, double[] thicknesses)
    {
        int tLen = thicknesses.Length;
        int bLen2 = bLen * bLen;
        var tdsIntensity = new double[tLen];

        // ArrayPool で一時行列をレンタルし GC 圧力を削減
        // (この関数は全検出器方向から並列呼び出しされるため重要)
        var tmp = Shared.Rent(bLen2);
        var M = Shared.Rent(bLen2);
        try
        {
            // Step 1: tmp = C† · muBack  (bLen × bLen)  — O(bLen³)
            // eigenVectors は column-major: eigenVectors[j * bLen + g] = C_g^(j)
            // muBack は column-major: muBack[col * bLen + row] = U'_back[row, col]
            // tmp[j, g2] = Σ_g conj(C[g,j]) × muBack[g, g2]
            for (int j = 0; j < bLen; j++)
                for (int g2 = 0; g2 < bLen; g2++)
                {
                    Complex s = 0;
                    for (int g = 0; g < bLen; g++)
                        s += eigenVectors[j * bLen + g].Conjugate() * muBack[g2 * bLen + g];
                    tmp[g2 * bLen + j] = s;
                }

            // Step 2: M_{jj'} = coeff × α_j* × [tmp · C]_{jj'} × α_{j'}  — O(bLen³)
            // M は厚さに依存しないため、厚さループの外で1回だけ計算する。
            for (int j = 0; j < bLen; j++)
            {
                var alphaJ_conj = coeff * alpha[j].Conjugate();
                for (int jp = 0; jp < bLen; jp++)
                {
                    Complex s = 0;
                    for (int g2 = 0; g2 < bLen; g2++)
                        s += tmp[g2 * bLen + j] * eigenVectors[jp * bLen + g2];
                    M[j * bLen + jp] = alphaJ_conj * s * alpha[jp];
                }
            }

            // Step 3: I_TDS(t) = Re{ Σ_{jj'} M_{jj'} × F_{j'j}(t) }  — O(bLen² × tLen)  (260922Cl 修正: 旧 F_{jj'})
            for (int t = 0; t < tLen; t++)
            {
                double thick = thicknesses[t];
                Complex sum = 0;
                for (int j = 0; j < bLen; j++)
                {
                    var gammaJ = eigenValues[j];
                    for (int jp = 0; jp < bLen; jp++)
                    {
                        // var lam = TwoPiI * (gammaJ - eigenValues[jp].Conjugate()); // 260922Cl 変更前 (λ_{jj'})
                        var lam = TwoPiI * (eigenValues[jp] - gammaJ.Conjugate()); // 260922Cl 修正: λ_{j'j}
                        // var F = lam.MagnitudeSquared() < 1e-30 ? thick : (Exp(lam * thick) - One) / lam; // 261106Ch 変更前
                        var F = BlochWaveIntegral.Evaluate(lam, thick); // 261106Ch: |λt| に基づく安定な厚さ積分
                        sum += M[j * bLen + jp] * F;
                    }
                }
                // tdsIntensity[t] = Math.Max(0, sum.Real); // 261118Cl 変更前 (丸めは包みへ)
                tdsIntensity[t] = sum.Real; // 261118Cl 変更: 生値
            }
        }
        finally { Shared.Return(tmp); Shared.Return(M); }

        return tdsIntensity;
    }

    /// <summary>261118Cl 追加 (codex2 第 7 回): <see cref="ComputeTDSMatrixBackgroundRaw"/> に旧い意味の丸め Math.Max(0, ·) (NaN は通す) を当てる薄い包み (署名・値とも従来どおり)</summary>
    private static double[] ComputeTDSMatrixBackground(
        int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] muBack, double coeff, double[] thicknesses)
    {
        var tdsIntensity = ComputeTDSMatrixBackgroundRaw(bLen, eigenValues, eigenVectors, alpha, muBack, coeff, thicknesses);
        for (int t = 0; t < tdsIntensity.Length; t++) tdsIntensity[t] = Math.Max(0, tdsIntensity[t]);
        return tdsIntensity;
    }

    #endregion

    #region 平行ビーム電子回折

    /// <summary>平行ビームの電子回折計算</summary>
    public Beam[] GetDifractedBeamAmpriltudes(int maxNumOfBloch, double voltage, Matrix3D rotation, double thickness) =>
        GetDiffractedBeams(CaptureDiffractionSettings(maxNumOfBloch, voltage, rotation), rotation, thickness); // 261201Cl 変更: 条件の読み取りと本体を分けた

    /// <summary>261201Cl 追加 (GetDifractedBeamAmpriltudes から切り出し): 読み取り済みの条件での平行ビームの計算</summary>
    private Beam[] GetDiffractedBeams(DiffractionEigenSettings settings, Matrix3D rotation, double thickness)
    {
        var (maxNumOfBloch, voltage) = (settings.MaxNumOfBloch, settings.Voltage);
        // var settings = new DiffractionEigenSettings(maxNumOfBloch, voltage, rotation.Tuple, Surface.Tuple,
        //     ElasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode); // 261106Ch 追加 // 261118Cl 変更前
        // var settings = new DiffractionEigenSettings(… 6 行。CaptureDiffractionSettings と同じ); // 261201Cl 変更前
        // if (AccVoltage != voltage) // 261106Ch 変更前: 模型の切替後も以前の U と固有解が残った
        // 261106Ch: U は hkl・電圧・模型の関数。方位・表面・N だけの変更では再計算せず従来の cache 利得を保つ。
        // 261130Cl 変更 (codex2 第 16 回の低): 条件は 1 度だけ読む (null の確かめの後に読み直すと、同時の通知で null に戻って例外になりうる)
        var prevSettings = eigenSettings;
        if (AccVoltage != voltage || prevSettings == null || settings.IonModel != prevSettings.IonModel
            || settings.AbsorptionModel != prevSettings.AbsorptionModel
            || settings.FactorTable != prevSettings.FactorTable // 261128Cl 追加
            || settings.StructureVersion != prevSettings.StructureVersion) // 261130Cl 追加 (コード 8、codex2 第 15 回): 構造の版が違えば U も作り直す
            uDictionary.Clear();

        var k_vac = UniversalConstants.Convert.EnergyToElectronWaveNumber(voltage);
        var u0 = getU(voltage).Real.Real;
        var vecK0 = getVecK0(k_vac, u0);

        int dim;
        //if (MaxNumOfBloch != maxNumOfBloch || AccVoltage != voltage || EigenValues == null || Beams.Length != EigenValues.Length || EigenVectors == null || !rotation.Equals(BaseRotation)) // 261105Cl 変更前
        // 261105Cl 修正: STEM (StemDoWork) は Beams を |g|² 順に並べ替えた別の配列で置き換え、固有解は消さない。N・電圧・方位が同じだと上の条件を通り、
        //  Find_gVectors の順で作った固有ベクトルの振幅を、並び順の違う Beams に入れていた (透過波 000 以外の反射の強度・位相が入れ替わる。
        //  HRTEM → STEM → HRTEM、回折 → STEM → 回折 で同じ Crystal.Bethe を使うと起きる。Si 200 kV・[001] から 0.5°・N=50 で 37/50 反射が誤り)。
        //  PED が Beams を置き換えたときも同じ。固有解を作ったときの Beams 配列のままでなければ作り直す。
        // if (MaxNumOfBloch != maxNumOfBloch || AccVoltage != voltage || EigenValues == null || Beams.Length != EigenValues.Length || EigenVectors == null || !rotation.Equals(BaseRotation)
        //     || !ReferenceEquals(Beams, eigenBeams)) // 261106Ch 変更前
        if (MaxNumOfBloch != maxNumOfBloch || AccVoltage != voltage || EigenValues == null || Beams?.Length != EigenValues.Length || EigenVectors == null || !rotation.Equals(BaseRotation!)
            || saedBoundaryAlpha?.Length != EigenValues.Length // 261203Cl: 読み戻した計算物には一時キャッシュがない
            || !ReferenceEquals(Beams, eigenBeams) || settings != eigenSettings) // 261106Ch: 表面と模型も固有解の条件
        // 261118Cl 変更 (codex2 第 10 回): 新しいビームの組と固有解は一時の変数に作り、振幅まで有限と確かめてから Beams・固有解・条件をまとめて公開する
        //   (旧は EVD の前に公開の Beams を差し替えていたので、失敗すると Psi の無い新しい組が残り、反射の表などがそれを読んだ)。
        //   旧の段取り (Beams = Find_gVectors(…) → EVD → eigenBeams/eigenSettings) は下のコメントに残す
        {
            eigenSettings = null; // 261106Ch 追加: 途中で失敗した解を次の呼び出しで再利用しない
            MaxNumOfBloch = maxNumOfBloch;
            AccVoltage = voltage;
            BaseRotation = new Matrix3D(rotation);
            // Thickness = thickness; // 261118Cl 変更前 (codex2 第 11 回: 失敗すると前の結果に新しい厚さが付いた。成功の後に書く)

            //uDictionary.Clear();
            //計算対象のg-Vectorsを決める。
            // Beams = Find_gVectors(BaseRotation, vecK0); // 261118Cl 変更前
            // if (Beams == null || Beams.Length == 0) return []; // 261118Cl 変更前
            // var potentialMatrix = getEigenMatrix(Beams); // 261118Cl 変更前
            // dim = Beams.Length; // 261118Cl 変更前
            // (旧: settings.EigenPath == "native-checked" なら CheckedEigenWithInverse、else if (EigenEnabled && maxNumOfBloch < 400) なら NativeWrapper.EigenSolver + Inverse、
            //  それ以外は MathNet の Evd。その後に状態を返さない経路の有限性 → eigenBeams = Beams; eigenSettings = settings。261118Cl 変更前)
            var newBeams = Find_gVectors(BaseRotation, vecK0);
            // if (newBeams == null || newBeams.Length == 0) { Beams = newBeams; return []; } // 反射の無い正当な結果 (固有解の条件は null のまま) // 261118Cl 変更前 (第 11 回)
            // 261118Cl 変更 (codex2 第 11 回): 反射の無い正当な結果では、前の組の固有解も残さない (空の Beams と前の固有解の組を公開しない)。公開した Beams を返す
            if (newBeams == null || newBeams.Length == 0)
            {
                // (Beams, EigenValues, EigenVectors, EigenVectorsInverse, eigenBeams, Thickness) = ([], [], [], [], null, thickness); // 261203Cl 変更前
                (Beams, EigenValues, EigenVectors, saedBoundaryAlpha, eigenBeams, Thickness) = ([], [], [], [], null, thickness); // 261203Cl 変更
                return Beams;
            }
            dim = newBeams.Length;
            // var (values, vectors, inverse) = DiffractionEigen(settings.EigenPath, dim, getEigenMatrix(newBeams), "SAED", voltage, thickness, -1); // 261130Cl 変更前
            // var potentialMatrix = getEigenMatrix(newBeams); // 261130Cl 変更: 試験の口を挟むために分けた // 261201Cl 変更前
            // 261201Cl 変更 (B1): 異方性の原子がある結晶で Tensor のとき、吸収を入射の向きのテンソルの値に替える (異方性の原子が無ければ null で、従来とビット単位で同じ)
            var tensor = settings.AnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor ? GetTensorAbsorption(voltage, settings.IonModel, settings.AbsorptionModel) : null;
            var potentialMatrix = getEigenMatrix(newBeams, tensor == null ? null : GetTensorPotentialMatrix(newBeams, tensor, rotation.Inverse() * vecK0)); // n = 内部の入射ベクトルを結晶のデカルトへ戻したもの
            AfterPotentialMatrixHookForTest?.Invoke("SAED"); // 261130Cl 追加 (試験専用、codex2 第 15 回)
            // var (values, vectors, inverse) = DiffractionEigen(settings.EigenPath, dim, potentialMatrix, "SAED", voltage, thickness, -1); // 261203Cl 変更前
            var (values, vectors, alpha) = DiffractionEigen(settings.EigenPath, dim, potentialMatrix, "SAED", voltage, thickness, -1); // 261203Cl 変更
            // var psiNew = DiffractionAmplitudes(newBeams, values, vectors, inverse, thickness); // 261203Cl 変更前
            var psiNew = DiffractionAmplitudes(newBeams, values, vectors, alpha, thickness); // 261203Cl 変更
            // RequireFiniteDiffraction(psiNew, "SAED", voltage, thickness, -1, "amplitude of beam"); // 261118Cl 変更前 (第 11 回)
            RequireFiniteDiffraction(psiNew, "SAED", voltage, thickness, -1, "amplitude of beam", checkIntensity: true); // 261118Cl 変更 (codex2 第 11 回): 強度の有限性も
            for (int i = 0; i < dim; i++) newBeams[i].Psi = psiNew[i]; // 261118Cl 変更 (codex2 第 11 回): 公開の前に Psi を入れる (旧は公開の後に書いた)
            // (Beams, EigenValues, EigenVectors, EigenVectorsInverse) = (newBeams, values, vectors, inverse); // 261203Cl 変更前
            (Beams, EigenValues, EigenVectors, saedBoundaryAlpha) = (newBeams, values, vectors, alpha); // 261203Cl 変更
            eigenBeams = Beams; // 261105Cl 追加: この固有解がどの Beams 配列 (並び順) に対応するか
            eigenSettings = settings; // 261106Ch 追加: 固有値分解に成功してから条件を記録 (261118Cl: 振幅の検査の後)
            Thickness = thickness; // 261118Cl 追加 (codex2 第 11 回): 成功した結果の厚さ
            // for (int i = 0; i < dim; i++) Beams[i].Psi = psiNew[i]; // 261118Cl 変更前 (公開の後に書いていた)
            return Beams;
        }

        dim = Beams.Length;
        // 261118Cl 変更 (codex2 第 10 回): 振幅の式は DiffractionAmplitudes へ (新しい組と同じ式)。旧の式は DiffractionAmplitudes の中のコメント
        // var psiValues = DiffractionAmplitudes(Beams, EigenValues, EigenVectors, EigenVectorsInverse, thickness); // 261203Cl 変更前
        var psiValues = DiffractionAmplitudes(Beams, EigenValues, EigenVectors, saedBoundaryAlpha, thickness); // 261203Cl 変更
        // 261118Cl 追加 (codex2 第 9 回): 公開する前に振幅の有限性を確かめる (失敗なら Beams の Psi を書かない。固有解は検査済みなので次の厚さで使い回せる)
        // RequireFiniteDiffraction(psiValues, "SAED", voltage, thickness, -1, "amplitude of beam"); // 261118Cl 変更前 (第 11 回)
        RequireFiniteDiffraction(psiValues, "SAED", voltage, thickness, -1, "amplitude of beam", checkIntensity: true); // 261118Cl 変更 (codex2 第 11 回): 強度の有限性も

        for (int i = 0; i < Beams.Length && i < dim; i++)
            Beams[i].Psi = psiValues[i];
        Thickness = thickness; // 261118Cl 追加 (codex2 第 11 回): 厚さだけを変えて成功したときも、結果の厚さを今の値に (旧は作り直したときだけ書いた)

        return Beams;
    }

    /// <summary>261201Cl 追加 (B1 段 5 の測定で見つかった): 厚さ t の振幅 V·diag(exp(2πiγt))·V⁻¹e₀ (出射面の位相 P を掛ける前)。SAED と PED で共用。
    /// 行列とベクトルの積は逐次で足す。旧は MathNet の行列積で、200×200 でも並列に分けるので、スレッドプールの人数が増えると (22 → 32) 厚さだけの再計算が 0.19 → 0.7 ms に遅くなった (逐次は 0.06 ms、2026-12-01)。
    /// 入射波は e₀ なので alpha = V⁻¹e₀ は column-major の逆行列の第一列 (261106Ch)</summary>
    // private static Complex[] BlochAmplitudes(int dim, Complex[] eigenValues, Complex[] eigenVectors, Complex[] eigenVectorsInverse, double thickness) // 261203Cl 変更前
    private static Complex[] BlochAmplitudes(int dim, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double thickness) // 261203Cl 変更
    {
        var psi = new Complex[dim];
        for (int n = 0; n < dim; n++)
        {
            // var a = Exp(TwoPiI * eigenValues[n] * thickness) * eigenVectorsInverse[n]; // 261203Cl 変更前
            var a = Exp(TwoPiI * eigenValues[n] * thickness) * alpha[n]; // 261203Cl 変更
            var column = eigenVectors.AsSpan(n * dim, dim);
            for (int g = 0; g < column.Length; g++)
                psi[g] += column[g] * a;
        }
        return psi;
    }

    /// <summary>261118Cl 追加 (codex2 第 10 回、GetDifractedBeamAmpriltudes から切り出し): 厚さ t の出射面の振幅 ψ = P(t)·V·diag(exp(2πiγt))·V⁻¹e₀ (検査は呼び出し側)。
    /// 出射面での境界条件を考慮した位相 exp(πiP_g t) を掛ける (20230827)</summary>
    // private static Complex[] DiffractionAmplitudes(Beam[] beams, Complex[] eigenValues, Complex[] eigenVectors, Complex[] eigenVectorsInverse, double thickness) // 261203Cl 変更前
    private static Complex[] DiffractionAmplitudes(Beam[] beams, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha, double thickness) // 261203Cl 変更
    {
        // 261201Cl 変更前 (261106Ch・261111Cl の形): gamma_alpha = exp(2πiγt)·α を DVec に作り、DiagonalMatrix p = exp(πiPt) と DMat(V) の積 p.Multiply(V.Multiply(gamma_alpha))
        // var psiValues = BlochAmplitudes(beams.Length, eigenValues, eigenVectors, eigenVectorsInverse, thickness); // 261203Cl 変更前
        var psiValues = BlochAmplitudes(beams.Length, eigenValues, eigenVectors, alpha, thickness); // 261203Cl 変更
        for (int g = 0; g < beams.Length; g++)
            psiValues[g] *= Exp(PiI * beams[g].P * thickness);
        return psiValues;
    }

    #endregion

    #region Precession electron diffraction

    /// <summary>261201Cl 追加: PED の全方位の反射の和集合 (最初に現れた順。g・Q・P は基準の方位、U′ は Tensor のとき歳差の軸での値)、その反射が最初に現れた方位の Beam、方位 k の i 番目の反射の番号。EigenValuesPED と同じ寿命</summary>
    private (List<Beam> First, List<Beam> Owner, int[][] Slot) pedUnion;

    /// <summary>270101Cl 追加: PED の固有解 (厚さを変えたときに使い回す。約 16 × 方位の数 × 反射の数² byte) を残す上限の、物理メモリに対する割合。超えるときは方位ごとに振幅だけを残す</summary>
    internal double PedEigenMemoryShare { get; init; } = 0.25;

    /// <summary>270101Cl 追加: PED の固有解を手放す (次の計算で解き直す)。結晶ごとに持つので、描かなくなった結晶の分を画面が手放す</summary>
    public void ReleasePrecessionEigen()
    {
        pedEigenSettings = null;
        (EigenValuesPED, EigenVectorsPED, pedBoundaryAlpha) = (null, null, null);
    }

    public Beam[] GetPrecessionElectronDiffraction(int maxNumOfBloch, double voltage, Matrix3D baseRotation, double thickness, double semiangle, int step)
    {
        // var settings = new DiffractionEigenSettings(maxNumOfBloch, voltage, baseRotation.Tuple, Surface.Tuple,
        //     ElasticIonModel, AbsorptionElasticModel, BeamCandidateMultiplier, BeamBoundaryTieMode); // 261106Ch 追加 // 261118Cl 変更前
        // var settings = new DiffractionEigenSettings(… 5 行。吸収の形を除いて CaptureDiffractionSettings と同じ); // 261201Cl 変更前
        var settings = CaptureDiffractionSettings(maxNumOfBloch, voltage, baseRotation); // 261201Cl 変更 (B1、作者の決定 12-01): 異方性の原子の吸収の形も (PED の全部の半角で SAED と同じ式)
        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(voltage);
        uDictionary.Clear(); // 261014Cl 追加: getU は電圧に依らない鍵で貯めるので、U0 を読む前に空にする (前の電圧・MeanAbsorptionLengthNm の最後のエネルギーの値を使わない)
        var u0 = getU(voltage).Real.Real;

        if (AccVoltage != voltage)
            uDictionary.Clear();

        // var useEigen = EigenEnabled && maxNumOfBloch < 400; // 261118Cl 変更前 (codex2 第 10 回: 可変の EigenEnabled を読み直していた)
        // var useEigen = settings.EigenPath != "managed"; // 261118Cl 変更: 計算の初めに決めた経路から // 261203Cl 変更前 (並列の数を経路で分けなくなったので使わない)

        // var stepP = ParallelEnumerable.Range(0, step).WithDegreeOfParallelism(useEigen ? Environment.ProcessorCount : Math.Max(1, Environment.ProcessorCount / 4)); // 261203Cl 変更前
        // 261203Cl 変更 (作者 12-03): MathNet の経路も全部の CPU で。ProcessorCount / 4 は MKL の内側のスレッドが無制限だった頃の名残 (技術基準 §2)。
        //   いまの MKL は内側 1 スレッド (MathNetProviderManager.Initialize)、MKL が無ければ native なので (DiffractionEigenPath)、どちらも 1 方位 1 スレッド
        var stepP = ParallelEnumerable.Range(0, step).WithDegreeOfParallelism(Environment.ProcessorCount);

        // if (MaxNumOfBloch != maxNumOfBloch || AccVoltage != voltage || EigenValuesPED == null || EigenValuesPED.Length != step
        //     || EigenVectorsPED == null || EigenVectorsPED.Length != step || semiangle != SemianglePED || !baseRotation.Equals(BaseRotation)) // 261106Ch 変更前
        // 261106Ch: PED(A) → 平行ビーム(B) → PED(B) では共有フィールドは B でも PED 固有解は A のまま。
        // 261118Cl 変更 (codex2 第 10 回): 方位ごとのビームの組と固有解は一時の配列に作り、最終の強度まで有限と確かめてから
        //   BeamsPED・EigenValuesPED などをまとめて公開する (旧は計算の前に公開の配列を差し替えていた)。反射の無い方位は EVD に渡さず空の組 (SAED と同じ扱い)
        // DVec[] valuesPED = EigenValuesPED; DMat[] vectorsPED = EigenVectorsPED, inversePED = EigenVectorsInversePED; Beam[][] beamsPED = BeamsPED; // 261203Cl 変更前
        DVec?[] valuesPED = EigenValuesPED!; DMat?[] vectorsPED = EigenVectorsPED!; Complex[]?[] alphaPED = pedBoundaryAlpha!; Beam[][] beamsPED = BeamsPED!; // 261203Cl 変更
        bool rebuilt = false; // 261118Cl 追加: 固有解を作り直したか (作り直したら下で公開する)
        var union = pedUnion; // 261201Cl 追加: 全方位の反射の和集合 (固有解と同じ寿命)
        var psiPED = new Complex[step][]; // 270101Cl 移動 (下から)
        var keepEigen = 16.0 * step * maxNumOfBloch * maxNumOfBloch <= PedEigenMemoryShare * GC.GetGCMemoryInfo().TotalAvailableMemoryBytes; // 270101Cl 追加
        if (MaxNumOfBloch != maxNumOfBloch || AccVoltage != voltage || EigenValuesPED == null || EigenValuesPED.Length != step
            || EigenVectorsPED == null || EigenVectorsPED.Length != step || semiangle != SemianglePED || !baseRotation.Equals(BaseRotation!)
            || BeamsPED?.Length != step || pedBoundaryAlpha?.Length != step || settings != pedEigenSettings // 261203Cl: 非直列化の α も再利用の条件
            // 261217Cl 追加 (N1-45・N2-110): 公開の配列の要素を外から消したとき (固有値・固有ベクトル・α の null が方位ごとに揃っていない) も作り直す (以前は NRE)。
            //   反射の無い方位は 3 つとも null。α は外から消せないので、固有値と固有ベクトルを両方消しても α との食い違いで見分けられる。
            //   N2-116: 方位ごとの反射 (公開の BeamsPED[k]) を外から消した・差し替えたときも、和集合の番号 (Slot) と数が合わなければ作り直す
            || Enumerable.Range(0, step).Any(k => (EigenValuesPED[k] is null) != (EigenVectorsPED[k] is null) || (EigenValuesPED[k] is null) != (pedBoundaryAlpha![k] is null)
                || BeamsPED![k]?.Length != pedUnion.Slot[k].Length))
        {
            pedEigenSettings = null; // 261106Ch 追加: 途中で失敗した配列を有効な固有解として扱わない
            MaxNumOfBloch = maxNumOfBloch;
            AccVoltage = voltage;
            BaseRotation = new Matrix3D(baseRotation);
            // Thickness = thickness; // 261118Cl 変更前 (codex2 第 11 回: 厚さと半角は成功した結果に付ける。下で書く)
            // SemianglePED = semiangle;

            // EigenValuesPED = new DVec[step]; // 261118Cl 変更前 (4 行: 計算の前に公開の配列を差し替えていた)
            // EigenVectorsPED = new DMat[step];
            // EigenVectorsInversePED = new DMat[step];
            // BeamsPED = new Beam[step][];
            // (valuesPED, vectorsPED, inversePED, beamsPED) = (new DVec[step], new DMat[step], new DMat[step], new Beam[step][]); // 261203Cl 変更前
            (valuesPED, vectorsPED, alphaPED, beamsPED) = (new DVec[step], new DMat[step], new Complex[step][], new Beam[step][]); // 261203Cl 変更
            rebuilt = true;
            // 261201Cl 追加 (B1、作者の決定 12-01): Tensor のとき、各方位の行列の吸収を、その方位の内部の入射の向きの値に替える (半角 0 の特例は無い)
            var tensor = settings.AnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor ? GetTensorAbsorption(voltage, settings.IonModel, settings.AbsorptionModel) : null;
            var toCrystal = BaseRotation.Inverse();

            try { // 261118Cl 追加 (codex2 第 9 回): 数値の失敗は並列の包みを外して渡す (字下げは変えない)
            stepP.ForAll(k =>
            {
                var (sin, cos) = Math.SinCos(2.0 * Math.PI * k / step);
                // var beamRotation = Matrix3D.Rot(new Vector3DBase(cos, sin, 0), SemianglePED); // 261118Cl 変更前
                var beamRotation = Matrix3D.Rot(new Vector3DBase(cos, sin, 0), semiangle); // 261118Cl 変更 (codex2 第 11 回): 引数をそのまま (SemianglePED は成功の後に書く)
                //計算対象のg-Vectorsを決める。
                var vecK0 = getVecK0(kvac, u0, beamRotation * new Vector3D(0, 0, -1));
                // (旧: BeamsPED[k] = Find_gVectors(…) → getEigenMatrix → settings.EigenPath == "native-checked" なら CheckedEigenWithInverse、else if (useEigen) なら
                //  NativeWrapper.EigenSolver + Inverse、それ以外は MathNet の Evd → 状態を返さない経路の有限性。261118Cl 変更前)
                var beamsK = Find_gVectors(BaseRotation, vecK0, MaxNumOfBloch) ?? [];
                beamsPED[k] = beamsK;
                if (beamsK.Length == 0) return; // 261118Cl 追加: 反射の無い方位 (固有解は null のまま。振幅も強度も足さない)
                var dim = beamsK.Length;
                // var (val, vec, inv) = DiffractionEigen(settings.EigenPath, dim, getEigenMatrix(beamsK), "PED", voltage, thickness, k); // 261130Cl 変更前
                // var potentialK = getEigenMatrix(beamsK); // 261130Cl 変更: 試験の口を挟むために分けた // 261201Cl 変更前
                var potentialK = getEigenMatrix(beamsK, tensor == null ? null : GetTensorPotentialMatrix(beamsK, tensor, toCrystal * vecK0)); // 261201Cl 変更 (B1)
                if (k == 0) AfterPotentialMatrixHookForTest?.Invoke("PED"); // 261130Cl 追加 (試験専用、codex2 第 15 回)
                // var (val, vec, inv) = DiffractionEigen(settings.EigenPath, dim, potentialK, "PED", voltage, thickness, k); // 261203Cl 変更前
                var (val, vec, alpha) = DiffractionEigen(settings.EigenPath, dim, potentialK, "PED", voltage, thickness, k); // 261203Cl 変更
                // (valuesPED[k], vectorsPED[k], inversePED[k]) = (new DVec(val), new DMat(dim, dim, vec), new DMat(dim, dim, inv)); // 261203Cl 変更前
                if (keepEigen) // 270101Cl 追加
                (valuesPED[k], vectorsPED[k], alphaPED[k]) = (new DVec(val), new DMat(dim, dim, vec), alpha); // 261203Cl 変更
                else
                {
                    psiPED[k] = BlochAmplitudes(dim, val, vec, alpha, thickness);
                    RequireFiniteDiffraction(psiPED[k], "PED", voltage, thickness, k, "amplitude of beam", checkIntensity: true);
                }
            });
            }
            catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException))
            {
                var first = ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a);
                System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(first);
                throw;
            }
            // 261201Cl 追加: 全方位の反射の和集合 (最初に現れた順) を、固有解を作ったときに 1 度だけ作る。厚さだけの再計算では、番号で足すだけ
            //  (旧は厚さを変えるたびに、全方位の反射を hkl の辞書で集め直し、g・P・Q も計算し直していた)
            // (B1): 返すビーム (全方位の強度の平均) の U′ は、Tensor では方位ごとに違うので、歳差の軸 (基準の方位) の内部の入射での値にする (半角 0 で SAED と同じ。最初に現れた方位に依らない)
            var axisUPrime = tensor?.UPrime(toCrystal * getVecK0(kvac, u0, new Vector3D(0, 0, -1)), beamsPED.SelectMany(b => b).Select(b => b.Index).ToHashSet());
            var number = new Dictionary<(int H, int K, int L), int>(); var unique = new List<Beam>(); var owner = new List<Beam>(); var mat = BaseRotation * Crystal.MatrixInverseTransposed;
            union = (unique, owner, [.. beamsPED.Select(beamsK => beamsK.Select(b =>
            {
                if (!number.TryGetValue(b.Index, out int n))
                {
                    number.Add(b.Index, n = unique.Count);
                    owner.Add(b);
                    var g = mat * b.Index; // 基準の方位での g・Q・P
                    unique.Add(new Beam(b.Index, g, (b.Ureal, axisUPrime == null ? b.Uimag : axisUPrime[b.Index]), getQP(g, kvac, u0)));
                }
                return n;
            }).ToArray())]);
            // pedEigenSettings = settings; // 261106Ch 追加: 全方位の固有値分解に成功してから条件を記録 // 261118Cl 変更前 (公開と一緒に下へ)
        }

        //各方向でのbeamの振幅を求める
        // 261118Cl 変更 (codex2 第 9 回): 全方位の振幅を一時の配列に作って有限性を確かめ、全部が成功してから BeamsPED の Psi に書く (途中の失敗で一部だけ書き換えない)
        try { // 字下げは変えない
        stepP.ForAll(k =>
        {
            // if (EigenValuesPED[k] is not null) // 261118Cl 変更前 (公開の配列を読んでいた)
            if (valuesPED[k] is not null)
            {
                // 261201Cl 変更前 (261106Ch・261118Cl の形): gamma_alpha = exp(2πiγt)·α (α = 逆行列の第一列) を DVec に作り、vectorsPED[k].Multiply(gamma_alpha)
                // var psiK = BlochAmplitudes(valuesPED[k].Count, valuesPED[k].Values, vectorsPED[k].Values, inversePED[k].Values, thickness); // 261203Cl 変更前
                var psiK = BlochAmplitudes(valuesPED[k]!.Count, valuesPED[k]!.Values, vectorsPED[k]!.Values, alphaPED[k]!, thickness); // 261203Cl 変更
                // RequireFiniteDiffraction(psiK, "PED", voltage, thickness, k, "amplitude of beam"); // 261118Cl 変更前 (第 11 回)
                RequireFiniteDiffraction(psiK, "PED", voltage, thickness, k, "amplitude of beam", checkIntensity: true); // 261118Cl 変更 (codex2 第 11 回): 強度の有限性も
                psiPED[k] = psiK;
            }
        });
        }
        catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException))
        {
            var first = ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a);
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(first);
            throw;
        }
        // for (int k = 0; k < step; k++) // 261118Cl 追加: 全方位が成功してから公開 // 261118Cl 変更前 (codex2 第 10 回: 最終の強度の検査の後へ)
        //     if (psiPED[k] is { } psiK)
        //         for (int i = 0; i < BeamsPED[k].Length && i < psiK.Length; i++)
        //             BeamsPED[k][i].Psi = psiK[i];

        //最後に全てのビームをまとめる
        // var compiled = new Dictionary<(int h, int k, int l), Beam>(); // 261118Cl 変更前 (公開中の BeamsPED の Beam の intensity を書き換えていた。旧の 11 行)
        // foreach (var beamsEach in BeamsPED.Where(beams => beams is not null))
        //     foreach (var beam in beamsEach)
        //     {
        //         if (!compiled.TryGetValue(beam.Index, out Beam value))
        //         {
        //             compiled.Add(beam.Index, beam);
        //             compiled[beam.Index].intensity = beam.Psi.MagnitudeSquared() / step;
        //         }
        //         else
        //             value.intensity += beam.Psi.MagnitudeSquared() / step;
        //     }
        // 261118Cl 変更 (codex2 第 10 回): 強度の和は一時の場所に (足す順は、方位の順・方位の中の反射の順で、従来と同じ)
        // 261201Cl 変更前: 毎回 compiled = Dictionary<hkl, (最初に現れた Beam, 和)> に集めて、mat * hkl と getQP から返すビームを作っていた (261118Cl の形、29 行)
        var sum = new double[union.First.Count];
        for (int k = 0; k < step; k++)
        {
            var slot = union.Slot[k];
            var psiK = psiPED[k];
            if (slot.Length > 0 && (psiK is null || psiK.Length != slot.Length || beamsPED[k].Length != slot.Length)) // 261118Cl 追加 (codex2 第 12 回): 反射のある方位は振幅がそろっていること
                throw DiffractionFailed("PED", voltage, thickness, new NumericFailure(0, k, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.Unknown), $"missing amplitudes ({psiK?.Length ?? 0} of {slot.Length}); ");
            for (int i = 0; i < slot.Length; i++)
                sum[slot[i]] += psiK[i].MagnitudeSquared() / step;
        }

        //返すビームを作る。強度は全方位の平均、g・Q・P は基準の方位での値 (union.First が持つ) (261230Cl 訂正)
        var beams = new List<Beam>(sum.Length);
        for (int n = 0; n < sum.Length; n++)
        {
            var f = union.First[n];
            var psi = new Complex(Math.Sqrt(sum[n]), 0);
            if (!double.IsFinite(psi.Real)) // 261118Cl 追加 (codex2 第 10 回): 二乗和の平方根 (最終の値) の有限性
                throw DiffractionFailed("PED", voltage, thickness, new NumericFailure(0, -1, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput), $"non-finite averaged intensity of {f.Index}; ");
            beams.Add(new Beam(f.Index, new Vector3DBase(f.Vec!.X, f.Vec.Y, f.Vec.Z), (f.Ureal, f.Uimag), (f.Q, f.P)) { Psi = psi }); // 返すビームは呼び出しごとに新しく作る
        }
        // for (int i = 0; i < beams.Count; i++) // 261118Cl 変更前 (上の foreach へ)
        // {
        //     var g = mat * beams[i].Index;
        //     var (Q, P) = getQP(g, kvac, u0);
        //     var psi = new Complex(Math.Sqrt(beams[i].intensity), 0);
        //     beams[i] = new Beam(beams[i].Index, g, (beams[i].Ureal, beams[i].Uimag), (Q, P)) { Psi = psi };
        // }

        // 261118Cl 追加 (codex2 第 10 回): ここまで全部が成功してから公開する (固有解・方位ごとの組・Psi・条件)
        // 261118Cl 変更 (codex2 第 11 回): 作り直した組には公開の前に Psi を入れる (使い回しの組は公開中の要素を書く)。厚さと半角は成功した結果に付ける
        for (int k = 0; k < step; k++)
            if (psiPED[k] is { } psiK)
                for (int i = 0; i < beamsPED[k].Length && i < psiK.Length; i++)
                    beamsPED[k][i].Psi = psiK[i];
        if (rebuilt)
        {
            // (EigenValuesPED, EigenVectorsPED, EigenVectorsInversePED, BeamsPED) = (valuesPED, vectorsPED, inversePED, beamsPED); // 261203Cl 変更前
            (EigenValuesPED, EigenVectorsPED, pedBoundaryAlpha, BeamsPED) = (valuesPED, vectorsPED, alphaPED, beamsPED); // 261203Cl 変更
            pedUnion = union; // 261201Cl 追加
            // pedEigenSettings = settings; // 261106Ch: 全方位の固有値分解に成功してから条件を記録 (261118Cl: 最終の値の検査の後) // 270101Cl 変更前
            pedEigenSettings = keepEigen ? settings : null; // 270101Cl 変更: 固有解を残さなければ、次は解き直す
        }
        (Thickness, SemianglePED) = (thickness, semiangle); // 261118Cl 追加 (codex2 第 11 回)
        // for (int k = 0; k < step; k++) // 261118Cl 変更前 (第 11 回: 公開の後に Psi を書いていた)
        //     if (psiPED[k] is { } psiK)
        //         for (int i = 0; i < BeamsPED[k].Length && i < psiK.Length; i++)
        //             BeamsPED[k][i].Psi = psiK[i];
        // foreach (var (first, intensity) in compiled.Values) first.intensity = intensity; // 旧と同じく最初に現れた Beam に和を残す (外から読む所は無い) // 261201Cl 変更前
        for (int n = 0; n < sum.Length; n++) union.Owner[n].intensity = sum[n]; // 261201Cl 変更: 旧と同じく、公開した方位ごとの組の中で最初に現れた Beam に和を残す

        //並び替え
        beams.Sort((a, b) =>
        {
            var c = a.Rating - b.Rating;
            return (c > 0) ? 1 : (c < 0) ? -1 : 0;
        });
        Beams = [.. beams];
        return Beams;
    }

    /// <summary>261231Cl 追加: 歳差の円錐を分ける数の目安 (36 の倍数、36〜1080)。半頂角 × 厚さに比例させる。係数 0.16 /(mrad・nm) は、Si・金・かんらん石・
    /// ざくろ石などの 36 条件 (厚さ 10〜100 nm、80〜300 kV) で、1152 方位との回折強度の差の合計が 0.5 % 以内に収まった値 (弱い HOLZ の反射の精度は保証しない)</summary>
    /// <param name="semiangle">歳差の円錐の半頂角 (rad)</param>
    /// <param name="thickness">試料の厚さ (nm)</param>
    public static int RecommendedPrecessionSteps(double semiangle, double thickness)
        => Math.Max(36, (int)Math.Ceiling(Math.Min(0.16 * semiangle * 1000 * thickness, 1080) / 36 - 1e-9) * 36); // 1e-9: 17.5 mrad・90 nm (ちょうど 252) が丸めで 288 にならないように

    /// <summary>261231Cl 追加: 結晶と今の計算の設定を写した、別の BetheMethod。背景で計算しても、この BetheMethod の結果 (画面の表示に使う) を書き換えない</summary>
    public BetheMethod CreateDetached() => new(new Crystal(Crystal))
    {
        pinnedRunSettings = RunSettings.Capture(), pinnedAnisotropicAbsorption = AnisotropicAbsorption,
        Surface = new Vector3D(Surface.X, Surface.Y, Surface.Z), UseNonLocalAbsorption = UseNonLocalAbsorption,
        PedEigenMemoryShare = 0, // 1 回だけ解くので、固有解は残さない
    };

    /// <summary>261231Cl 追加: 歳差の強度の、方位の数による違い。step 方位で 1 回だけ解き、方位を 3 つおき・1 つおきに間引いた平均 (step/4・step/2 方位の計算と同じ値) と並べる。
    /// 透過波 (000) は除き、step 方位での強度の大きい順</summary>
    public ((int H, int K, int L) Index, double Quarter, double Half, double Full)[] ComparePrecessionSteps(int maxNumOfBloch, double voltage, Matrix3D baseRotation, double thickness, double semiangle, int step)
    {
        if (step < 8 || step % 4 != 0) throw new ArgumentOutOfRangeException(nameof(step), "A multiple of 4 (8 or more) is required.");
        GetPrecessionElectronDiffraction(maxNumOfBloch, voltage, baseRotation, thickness, semiangle, step);
        var (first, _, slot) = pedUnion;
        var sum = new (double Quarter, double Half, double Full)[first.Count];
        for (int k = 0; k < step; k++)
            for (int i = 0; i < slot[k].Length; i++)
            {
                var intensity = BeamsPED![k][i].Psi.MagnitudeSquared() / step;
                ref var s = ref sum[slot[k][i]];
                s.Full += intensity;
                if (k % 2 == 0) s.Half += 2 * intensity;
                if (k % 4 == 0) s.Quarter += 4 * intensity;
            }
        return [.. first.Select((b, n) => (b.Index, sum[n].Quarter, sum[n].Half, sum[n].Full)).Where(r => r.Index != (0, 0, 0)).OrderByDescending(r => r.Full)];
    }

    #endregion

    #region STEM シミュレーション
    private void Stem_ProgressChanged(object? sender, ProgressChangedEventArgs e) => StemProgressChanged?.Invoke(sender, e);

    /// <summary>261219Cl 追加: 整数の 3 成分の列 (指数 hkl) が整数の和と差で作る部分格子に、与えた指数が入るかを判定する関数を返す。
    /// 生成元を 1 本ずつ Hermite の標準形 (行の階段形、軸は正、軸より右の成分は下の行の軸を法として縮めた形) に入れ、判定は軸の順に割り切れるかで見る。
    /// 生成元が無ければ (0,0,0) だけが入る</summary>
    internal static Func<(int H, int K, int L), bool> IntegerSpanMembership(IEnumerable<(int H, int K, int L)> generators)
    {
        var basis = IntegerSublattice.HermiteBasis(generators);
        return idx => IntegerSublattice.Contains(basis, idx.H, idx.K, idx.L);
    }

    //private void Stem_RunWorkerCompleted(object sender, RunWorkerCompletedEventArgs e) => StemCompleted?.Invoke(sender, e); // 261105Cl 変更前
    // 261105Cl 修正: STEM は TDS の吸収ポテンシャル U'(q+g_i−g_j) を ADF 検出器の角度範囲 [inner, outer] に限って求め、通常の U と同じ鍵
    //  (compose(g), int.MaxValue) で uDictionary に入れたまま終わっていた (StemDoWork の Clear は計算の前だけ)。電圧が同じだと
    //  GetDifractedBeamAmpriltudes は uDictionary を空にしないので、STEM の後に同じ Crystal.Bethe で求めた回折・HRTEM の吸収が、
    //  検出器の範囲に限った U' と全立体角の U' の混ざった行列になっていた (implementation-questions A1。Si 200 kV・[001]・N=100・
    //  検出器 40–150 mrad の後で |ψ000|² 0.894、正しくは 0.834)。成功・取り消し・失敗のどれで終わっても空にする。
    private void Stem_RunWorkerCompleted(object? sender, RunWorkerCompletedEventArgs e) // 261105Cl
    { // 261105Cl 追加
        // 261105Cl 追記: その後 STEM は RunSTEM で作る専用の複製 (自分の uDictionary を持つ) で走るようにしたので、共有のキャッシュはもう汚れない。下の Clear は念のため残す (次の計算で U を作り直すだけ)
        uDictionary.Clear(); // 261105Cl 追加
        // 261105Cl 追加: STEM は専用の複製で走るので、このインスタンスの Beams は STEM の計算に使ったビームではない。計算に使ったビームの一覧は
        //  StemBeams で公開する (このインスタンスの Beams には書かない。完了の処理は UI のない環境ではスレッドプールで走るので、Beams に書くと
        //  同じインスタンスで計算中の回折と食い違う)。成功したときだけ更新する
        // if (e.Error is null && !e.Cancelled && lastStemRun?.Beams is { } stemBeams) // 261105Cl // 261219Cl 変更前 (2 行)
        //     StemBeams = stemBeams; // 261105Cl
        if (e.Error is null && !e.Cancelled && lastStemRun is { } stemRun) // 261219Cl 変更: 行列共有の方法では 1 つの一覧が無いので null (前の計算の一覧を残さない)
            StemBeams = stemRun.Beams;
        lastStemRun = null; // 261105Cl
        StemCompleted?.Invoke(sender, e); // 261105Cl
    } // 261105Cl 追加

    public void CancelSTEM()
    {
        if (bwSTEM.IsBusy)
            bwSTEM.CancelAsync();
    }
    //260801Cl 旧シグネチャ: public void RunSTEM(..., Solver solver = Solver.Auto, int thread = 1)
    //260801Cl 旧シグネチャ2 (v0a): public void RunSTEM(..., Solver solver = Solver.Auto, int thread = 1, StemIonizationRequest ionization = null) — 1 チャネルのみ
    //261105Cl 追加: sourceSize = 実効光源サイズの半値全幅 FWHM (nm)、resolution = 1 画素の大きさ (nm)。像は FWHM = sourceSize の Gaussian でぼかす
    //261210Cl 旧シグネチャ3: public void RunSTEM(..., Solver solver = Solver.Auto, int thread = 1, StemIonizationRequest[] ionizations = null)
    //261210Cl 追加 (作者の判断 (2)・(3)、12-10): holzBothSides = HOLZ を両側に入れる基底 (実験的)、tdsKernel = TDS の検出器の核 (実験的)。
    //  null なら研究用の環境変数 (RECIPRO_STEM_HOLZ_BOTHSIDES=1・RECIPRO_STEM_TDS_NONLOCAL=1) を読み、どちらも無ければ既定 (片側・局所)。値は受理のときに固定する
    //  261211Cl 変更: holzBothSides の既定 (null) は両側 (規則つき) になった。片側は false か環境変数 RECIPRO_STEM_HOLZ_BOTHSIDES=0
    //261210Cl 旧シグネチャ4: public void RunSTEM(..., Solver solver = Solver.Auto, int thread = 1, StemIonizationRequest[] ionizations = null, bool? holzBothSides = null, StemTdsKernel? tdsKernel = null)
    //261210Cl 変更 (作者の判断 12-10「指定を守る」): thread の既定を 1 → 0。thread = 並列の本数の上限で、0 以下は全 CPU。正の値は solver が Auto でも守る
    //  (以前は Auto のとき thread を CPU 数で上書きしていた。画面・試験は thread を渡さないので、既定 0 で今までどおり全 CPU)
    //261211Cl 旧シグネチャ5: public void RunSTEM(..., StemIonizationRequest[] ionizations = null, bool? holzBothSides = null, StemTdsKernel? tdsKernel = null)
    //261211Cl 追加 (作者の判断 12-11、decision_holz_ring_261211.md §7): holzImportance = 規則つき両側の基底を「同じ物差し」(収束の円で平均した一次の振幅の大きい順) で選ぶか。
    //  null なら既定 true (研究用の環境変数 RECIPRO_STEM_BASIS=length で旧の |g| の順)。値は受理のときに固定する
    //261219Cl 追加: options = 計算の方法 (Auto・行列共有・入射方向別)。null は入射方向別の方法 (以前からの呼び出しと試験は変わらない)。new StemCalculationOptions() は Auto で、null とは違う。
    //  画面と MCP は Auto を渡す。holzBothSides・holzImportance・solver・tdsKernel = Midpoint を指定すると、入射方向別の方法を選んだとみなす (Auto は入射方向別になる)。
    //  Auto で行列共有の方法が使えないときは入射方向別の方法で計算して理由を結果に残し、Coset の指定で使えないときは、理由を付けてここで断る (ワーカーは始めない)
    public void RunSTEM(int maxNumOfBloch, double voltage, double cs, double delta, double sliceThickness, Size imageSize, double resolution, double sourceSize,
        Matrix3D baseRotation, double[] thicknesses, double[] defocusses,
        Vector3DBase[] beamDirections, double convergenceAngle, double detAngleInner, double detAngleOuter,
        Solver solver = Solver.Auto, int thread = 0, StemIonizationRequest[]? ionizations = null,//260801Cl 多チャネル配列受理へ変更 (§5.9-1、codex 20巡。オーバーロードでなくデフォルト引数の規約) //261210Cl thread の既定 1 → 0 (全 CPU)
        bool? holzBothSides = null, StemTdsKernel? tdsKernel = null, // 261210Cl 追加
        // bool? holzImportance = null) // 261211Cl 追加 // 261219Cl 変更前
        bool? holzImportance = null, StemCalculationOptions? options = null) // 261219Cl 追加
    {
        if (bwSTEM.IsBusy) return;//260711Cl 追加: busy 時は instance state を変更せず抜ける (旧: 判定前に Thicknesses 等を代入しており、実行中 worker が参照する state を二重呼び出しが書き換え得た。codex 指摘)
        //260801Cl 多チャネル検査 (codex 20巡): defensive copy → null 要素 / 非有限・負 tolerance / 重複 (Z,Shell) を hard error → 全チャネル同期 Resolve (fail-fast、worker を起動しない)
        var requests = ionizations is null || ionizations.Length == 0 ? [] : (StemIonizationRequest[])ionizations.Clone();
        foreach (var r in requests)
        {
            if (r is null) throw new ArgumentException("STEM-EDX: ionizations contains a null request", nameof(ionizations));
            if (!double.IsFinite(r.HermitianTolerance) || r.HermitianTolerance < 0)//NaN は残差比較 (hermMax > tol) をすり抜けるため run 前に拒否
                throw new ArgumentException($"STEM-EDX: HermitianTolerance must be finite and >= 0 (got {r.HermitianTolerance})", nameof(ionizations));
        }
        // 261220Cl 追加 (codex2 a31 §2-4): 角度などの誤りもここで断る (検出器の内角と外角が逆だと、弾性は 0、TDS は意味の無い値になっていた)
        CheckStemInput(convergenceAngle, detAngleInner, detAngleOuter);
        if (!(voltage > 0 && double.IsFinite(voltage))) throw new ArgumentException("The accelerating voltage must be positive.", nameof(voltage));
        if (!(resolution > 0 && double.IsFinite(resolution)) || imageSize.Width < 1 || imageSize.Height < 1) throw new ArgumentException("The pixel size and the image size must be positive.", nameof(resolution));
        ArgumentNullException.ThrowIfNull(beamDirections); // 261220Cl 追加
        if (!(sourceSize >= 0 && double.IsFinite(sourceSize))) throw new ArgumentException("The source size must be finite and not negative.", nameof(sourceSize));
        if (!(delta >= 0 && double.IsFinite(delta)) || !double.IsFinite(cs)) throw new ArgumentException("Cs and the chromatic defocus spread must be finite (the spread not negative).", nameof(cs));
        // 261219Cl 追加 (codex2 a25): 厚さ・焦点の誤りはここで断る (NaN の厚さは深さのループが終わらない)
        if (thicknesses is not { Length: > 0 } || thicknesses.Any(t => !(t >= 0 && double.IsFinite(t)))) throw new ArgumentException("The thicknesses must be finite and not negative.", nameof(thicknesses));
        if (defocusses is not { Length: > 0 } || defocusses.Any(d => !double.IsFinite(d))) throw new ArgumentException("The defocus values must be finite.", nameof(defocusses));
        if (requests.Select(r => r.Channel).Distinct().Count() != requests.Length)
            throw new ArgumentException("STEM-EDX: duplicate (Z, Shell) channels are not allowed — pass each channel once", nameof(ionizations));
        // 261220Cl 追加 (codex2 a34 A-10): 像の配列 (厚さ × 焦点 × 画素、弾性・TDS・合計・EDX のチャネル) が物理メモリに入らない指定は、確保の前に断る (画素の数は配列の添字の範囲にも収まること)
        long stemPixels = (long)imageSize.Width * imageSize.Height;
        // 261222Cl 変更: EDX は、弾性散乱の波による分・一様な寄与・その和の 3 枚 (旧 3 + requests.Length)
        if (stemPixels > Array.MaxLength || 8.0 * (3 + 3 * requests.Length) * stemPixels * thicknesses.Length * defocusses.Length > PhysicalMemory().total)
            throw new ArgumentException($"The images ({thicknesses.Length} thickness x {defocusses.Length} defocus values, {imageSize.Width} x {imageSize.Height} pixels) are too large for the memory of this computer.", nameof(imageSize));
        // 261217Cl 追加 (N1-44): 計算する方向 (円の中、StemDoWork の inside と同じ判定) の null は受け付けない (以前は対称の計算などで NRE)。円の外は計算しないので null でよい
        int stemDiameter = (int)Math.Sqrt(beamDirections.Length);
        // 261220Cl 変更 (codex2 a34 A-10): 方向の数が正方形でない指定と、円の中の有限でない方向・長さ 0 の方向も断る (RunCBED と同じ)
        if (stemDiameter < 1 || stemDiameter * stemDiameter != beamDirections.Length) throw new ArgumentException($"the number of beam directions ({beamDirections.Length}) must be a positive square number", nameof(beamDirections));
        for (int i = 0; i < beamDirections.Length; i++)
            // if (beamDirections[i] is null && CbedInside(i, stemDiameter)) // 261220Cl 変更前 (2 行)
            //     throw new ArgumentException("beam directions inside the convergence disk must not be null", nameof(beamDirections));
            if (CbedInside(i, stemDiameter) && !(beamDirections[i] is { } dir && double.IsFinite(dir.X) && double.IsFinite(dir.Y) && double.IsFinite(dir.Z) && dir.Length2 > 0))
                throw new ArgumentException("each beam direction inside the convergence disk must be a finite non-zero vector", nameof(beamDirections));
        var ionData = new IonizationData[requests.Length];
        for (int i = 0; i < requests.Length; i++)
            ionData[i] = IonizationDataProvider.Resolve(requests[i].Channel, voltage);
        var runId = Interlocked.Increment(ref _stemRunCounter);
        //MaxNumOfBloch = maxNumOfBloch; // 261105Cl 変更前 (6 行): 共有のインスタンスの状態を書き換えて worker に渡していた
        //
        //AccVoltage = voltage;
        //BaseRotation = new Matrix3D(baseRotation);
        //BeamDirections = (Vector3DBase[])beamDirections.Clone();//260801Cl 呼び出し元配列の参照を worker に渡さない (§5.4。旧: 参照代入)
        //Thicknesses = (double[])thicknesses.Clone();//260801Cl 同上
        // 261105Cl 変更: STEM の worker は、ここで作るこの実行専用の浅い複製 (stem) で走らせる。ReciPro では回折・像シミュレータが結晶ごとに
        //  1 つの Crystal.Bethe を共有し、STEM の実行中も回折シミュレータは操作できる。以前は worker がこのインスタンスの Beams・BaseRotation・
        //  AccVoltage・MaxNumOfBloch・BeamDirections・Thicknesses・uDictionary を計算の途中で何度も読み書きしていたので、実行中に別の条件で
        //  GetDifractedBeamAmpriltudes を呼ぶと Beams が置き換わって worker が範囲外の例外で止まったり (N が違うとき)、U のキャッシュが別の電圧の値で
        //  埋まったりした。逆に STEM は検出器の範囲に限った U' を共有のキャッシュへ書き、回折の計算を汚していた (A1)。
        //  複製は MemberwiseClone なので設定 (Surface、吸収のモデルなど) はこの時点の値をそのまま引き継ぎ、実行ごとに変わる状態は下で複製にだけ入れる。
        //  U のキャッシュは複製専用の新しい辞書にする。共有のまま残るのは Crystal (原子・格子。回折の計算は書き換えない)、BackgroundWorker (進捗と
        //  取り消しはこのインスタンスの bwSTEM を通る)、gCacheLock (gCacheSnapshot は不変オブジェクトの差し替えなので共有しても安全) と静的な設定。
        //  このインスタンスの MaxNumOfBloch・AccVoltage・BaseRotation・BeamDirections・Thicknesses は書き換えない (回折の固有解の再利用の判定や、
        //  CBED の結果を読む ReciPro の Spot ID を乱さないため)。結果 (ResultStem) だけを、worker の最後にこのインスタンスへ公開する。
        var stem = (BetheMethod)MemberwiseClone(); // 261105Cl 追加
        // 261221Ch 変更前
        // stem.stemOwner = this; // 261105Cl 追加
        stem.lastStemRun = null; // 261105Cl 追加 (MemberwiseClone で前回の複製への参照を引き継がない)
        // stem.uDictionary = []; // 261105Cl 追加 // 261118Cl 変更前
        stem.uDictionary = new(); // 261118Cl 変更: UCache
        stem.Beams = null; // 261105Cl 追加
        stem.MaxNumOfBloch = maxNumOfBloch; // 261105Cl 追加
        stem.AccVoltage = voltage; // 261105Cl 追加
        stem.BaseRotation = new Matrix3D(baseRotation); // 261105Cl 追加
        // stem.BeamDirections = (Vector3DBase[])beamDirections.Clone(); // 261105Cl 追加 (260801Cl と同じく呼び出し元の配列の参照は渡さない) // 261212Cl 変更前
        stem.BeamDirections = [.. beamDirections.Select(d => d is null ? null : new Vector3DBase(d.X, d.Y, d.Z))]; // 261212Cl 変更 (束 S1.4): 方向も写す (Vector3DBase は書き換えられる。CBED と同じ)
        // 261221Ch 変更前
        // stem.Thicknesses = (double[])thicknesses.Clone(); // 261105Cl 追加
        stem.Thicknesses = [.. thicknesses]; // 261221Ch: 並べ替える前の写しを結果にも使う。
        var inputThicknesses = stem.Thicknesses;
        defocusses = [.. defocusses];
        stem.Surface = new Vector3D(Surface); // 261105Cl 追加 (Surface は可変のオブジェクト)
        stem.UseLocalSurfacePerBeamDirection = false; // 261111Cl 追加 (codex2 第 41 回): EBSD 用の方向ごとの局所の法線は STEM では使わない (K0 の屈折と P・深さの位相の法線を固定の Surface にそろえる)
        // stem.CrystalRotation = new Matrix3D(Crystal.RotationMatrix); // 261105Cl 追加: 像の原点のずらし (StemDoWork) に使う結晶の向き // 261231Cl 変更前
        stem.CrystalRotation = new Matrix3D(baseRotation); // 261231Cl 変更: 計算に使う引数の方位にそろえる (結晶の今の方位と違うと、像の原点だけがずれた。画面と AI 連携からの計算では同じ値)
        stem.stemAnisotropicAbsorption = AnisotropicAbsorption; // 261207Cl 追加 (B1 の STEM、設計書 §9): 異方性の吸収の形を受理のときに固定する (実行中のオプションの切替を拾わない)
        stem.pinnedRunSettings = RunSettings.Capture(); // 261207Cl 追加 (codex2 第 48 回): イオン・吸収の弾性の模型なども受理のときに固定する (節点の Tensor と getU の核が同じ設定を使う。CBED と同じ)
        // 261212Cl 追加 (束 S1.4、C7): 研究用の環境変数は受理のときに 1 度だけ読む。worker の中の読み取りもすべて StemEnv (この値) にした
        stem.stemEnvironment = CaptureStemEnvironment();
        // 261212Cl 追加 (束 S1.4): 結晶も受理した時点の写しにする (CBED と同じ)。以前は元の結晶を共有していたので、計算中に主画面で原子変位 B をリセットするなど
        //  同じ結晶をその場で書き換えると、書き換えの前後の値が 1 枚の像に混ざった (Si・N50 の開始直後の書き換えで像が最大 33 % 変わった)
        stem.Crystal = new Crystal(Crystal);
        // stem.stemHolzBothSides = holzBothSides ?? Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_BOTHSIDES") == "1"; // 261210Cl 追加 (作者の判断 (2)) // 261211Cl 変更前
        // stem.stemHolzTotal = StemHolzTotalForTest ?? Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_TOTAL") == "1"; // 261210Cl 追加 (codex2 第 19 回 (a)): 両側の本数の規則も受理のときに固定 // 261211Cl 変更前
        //261211Cl 変更 (作者の判断 12-11、decision_holz_default_261211.md): 既定を「規則つき両側」(候補を g → −g で閉じ、総数 N+1 本) に。
        //  片側の TDS の偏り (Si −2 %・Au −4〜6 %) は本数を増やしても止まるが、両側の誤差は本数とともに減る。研究用の環境変数で旧の基底に戻せる:
        //  RECIPRO_STEM_HOLZ_BOTHSIDES=0 = 片側 (旧の既定)、RECIPRO_STEM_HOLZ_TOTAL=0 = 公称の N 本の選びを閉じる旧の両側 (総数 1.4〜1.8 倍)
        stem.stemHolzBothSides = holzBothSides ?? stem.StemEnv("RECIPRO_STEM_HOLZ_BOTHSIDES") != "0";
        stem.stemHolzTotal = StemHolzTotalForTest ?? stem.StemEnv("RECIPRO_STEM_HOLZ_TOTAL") != "0";
        stem.stemHolzImportance = holzImportance ?? stem.StemEnv("RECIPRO_STEM_BASIS") != "length"; // 261211Cl 追加 (作者の判断 12-11)
        stem.stemTdsKernel = tdsKernel ?? (stem.StemEnv("RECIPRO_STEM_TDS_NONLOCAL") == "1" ? StemTdsKernel.Midpoint : StemTdsKernel.Local); // 261210Cl 追加 (作者の判断 (3))
        stem.StemUseSymmetry = StemUseSymmetry && stem.StemEnv("RECIPRO_STEM_SYMMETRY") != "0"; // 261210Cl 追加 (codex2 第 11 回 §2): 晶帯軸の対称を受理のときに固定
        // 261219Cl 追加: 計算の方法を受理のときに決める
        // 261221Ch 変更前
        // stem.stemCosetPlan = null; stem.stemMethodReason = ""; stem.stemMethodObstacle = StemCosetObstacle.None;
        // if (options is { Method: not StemMethod.Conventional })
        // {
            // (stem.stemCosetPlan, stem.stemMethodObstacle, var methodReason) = stem.PlanStemCoset(options, convergenceAngle, solver, thread, requests.Length, holzBothSides != null || holzImportance != null, tdsKernel,
                // checked(thicknesses.Length * defocusses.Length), imageSize.Width * imageSize.Height, requests.Any(r => r.CaptureRawIq));
            // if (stem.stemCosetPlan == null && options.Method == StemMethod.Coset && stem.stemMethodObstacle == StemCosetObstacle.Memory) // 261220Cl 追加: 呼ぶ側がメモリの不足と分かる型
                // throw new InsufficientMemoryException($"The shared-matrix STEM method cannot be used: {methodReason}.");
            // if (stem.stemCosetPlan == null && options.Method == StemMethod.Coset) throw new InvalidOperationException($"The shared-matrix STEM method cannot be used: {methodReason}.");
            // stem.stemMethodReason = methodReason;
        // }
        // 261221Ch 変更: 予測と同じ判定を受理した写しでやり直す。明示指定の不成立だけはエラー。
        stem.stemRequestedStep = options?.AngularStep ?? double.NaN; // 261222Cl 追加
        // 261225Cl 変更 (作者の決定 12-25): 行列共有は、原子の層の積み重ねで計算する (StructureMatrix は、試験の比較用に残した以前の計算)
        var refused = (Obstacle: StemCosetObstacle.None, Reason: ""); bool layered = options is { Method: not StemMethod.Conventional, StructureMatrix: false }; if (options != null && !Enum.IsDefined(options.Method)) throw new ArgumentOutOfRangeException(nameof(options), options.Method, "Unknown STEM method.");
        if (layered) { refused = StemLayerObstacle(solver, holzBothSides != null || holzImportance != null, tdsKernel, requests.Any(r => r.CaptureRawIq)); stem.stemMultislice = refused.Obstacle == StemCosetObstacle.None; stem.stemMultisliceHow = StemHow(options!); }
        else stem.stemMultislice = false;
        if (!stem.stemMultislice && stem.stemRequestedStep == 0) stem.stemRequestedStep = double.NaN; // 自動の刻みは行列共有だけ。入射方向別では、渡された方向の格子の刻み
        if (stem.stemMultislice && double.IsNaN(stem.stemRequestedStep)) // 261223Cl 追加: 方向の刻みの指定が無ければ、渡された方向の格子の、中央の行の隣どうしの間隔 (1 方向だけなら収束半角)
        {
            int c = stemDiameter / 2; stem.stemRequestedStep = c > 0 && beamDirections[c * stemDiameter + c - 1] is { } left && beamDirections[c * stemDiameter + c] is { } right ? Math.Asin(Math.Min(1, Math.Abs(right.X - left.X))) : convergenceAngle;
        }
        if (stem.stemMultislice && stem.stemRequestedStep != 0) CheckStemInput(convergenceAngle, detAngleInner, detAngleOuter, stem.stemRequestedStep); // 261224Cl 追加 // 261225Cl 変更: 0 = 自動
        (stem.stemCosetPlan, var obstacle, var reason) = layered ? (null, refused.Obstacle, refused.Reason) : stem.PlanStemCoset(options, convergenceAngle, solver, thread, requests.Length,
            holzBothSides != null || holzImportance != null, tdsKernel, checked(thicknesses.Length * defocusses.Length), imageSize.Width * imageSize.Height, requests.Any(r => r.CaptureRawIq));
        if (stem.stemCosetPlan == null && !stem.stemMultislice && options?.Method == StemMethod.Coset)
        {
            string message = $"The shared-matrix STEM method cannot be used: {reason}.";
            throw obstacle == StemCosetObstacle.Memory ? new InsufficientMemoryException(message) : new InvalidOperationException(message);
        }
        if (stem.stemCosetPlan == null && !stem.stemMultislice && !(sliceThickness > 0 && double.IsFinite(sliceThickness))) // 261220Cl 追加 (codex2 a34 A-10): 入射方向別の方法だけが使う
            throw new ArgumentException("The slice thickness must be positive.", nameof(sliceThickness));
        if (stem.stemCosetPlan == null && tdsKernel == StemTdsKernel.Momentum)
            // 261221Ch 変更前
            // throw new InvalidOperationException("The momentum-resolved TDS kernel needs the shared-matrix STEM method" + (stem.stemMethodReason == "" ? "." : $", which cannot be used: {stem.stemMethodReason}."));
            throw new InvalidOperationException("The momentum-resolved TDS kernel needs the shared-matrix STEM method" + (reason == "" ? "." : $", which cannot be used: {reason}."));
        // 261220Cl 追加 (codex2 a31 §2-3): 入射方向別の方法は深さを薄いほうから積み上げるので、厚さを並べ替えて計算し、結果を指定の順に戻す
        // (以前は、厚い順など昇順でない指定で、薄くなる所からの TDS と EDX が誤っていた。行列共有の方法は自分で並べ替える)
        stem.stemThicknessRank = null;
        // 261221Ch 変更前
        // if (stem.stemCosetPlan == null && thicknesses.Zip(thicknesses.Skip(1)).Any(x => x.First > x.Second))
        if (stem.stemCosetPlan == null && !stem.stemMultislice && inputThicknesses.Zip(inputThicknesses.Skip(1)).Any(x => x.First > x.Second)) // 261221Ch
        {
            // 261221Ch 変更前
            // int[] order = [.. Enumerable.Range(0, thicknesses.Length).OrderBy(i => thicknesses[i])];
            // stem.Thicknesses = [.. order.Select(i => thicknesses[i])];
            // stem.stemThicknessRank = [.. thicknesses.Select((_, i) => Array.IndexOf(order, i))];
            int[] order = [.. Enumerable.Range(0, inputThicknesses.Length).OrderBy(i => inputThicknesses[i])]; // 261221Ch
            stem.Thicknesses = [.. order.Select(i => inputThicknesses[i])];
            stem.stemThicknessRank = [.. inputThicknesses.Select((_, i) => Array.IndexOf(order, i))];
        }
        // 261212Cl 追加 (束 S1.4): 受理した条件の記録 (結果に付けて公開する)。基底の選び方と TDS の核は、計算で決まる分があるので完了時に StemBasisSummary から足す (RunInfo.Basis)
        // 261221Ch 変更前
        // stem.stemConditions = RunConditions.Create("STEM", stem.Crystal, voltage, maxNumOfBloch, stem.BaseRotation, stem.pinnedRunSettings, stem.NetCellCharge(), stem.stemAnisotropicAbsorption,
        // 261222Cl 追加 (作者の決定 12-22): STEM-EDX の像に、熱散漫散乱を受けた電子による一様な寄与を足す。そのために、残った電子の深さの積分を求める仮のチャネルを最後に加える (熱振動する原子が無ければ寄与は 0 なので加えない)
        var asked = requests;
        if (requests.Length > 0 && !stem.stemMultislice && !stem.Crystal.IsStaticLattice) (requests, ionData) = ([.. requests, new(CoherentPathShape.Data.Target)], [.. ionData, CoherentPathShape.Data]);
        var input = new StemInput(stem, runId, solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter,
            inputThicknesses, defocusses, imageSize, resolution, sourceSize, requests, ionData, options?.Method ?? StemMethod.Conventional, obstacle, reason); // 261221Ch 追加
        stem.stemConditions = RunConditions.Create("STEM", stem.Crystal, voltage, stem.stemMultislice ? 0 : maxNumOfBloch, stem.BaseRotation, stem.pinnedRunSettings, stem.NetCellCharge(), stem.stemAnisotropicAbsorption,
            [FormattableString.Invariant($"convergence {convergenceAngle * 1E3:g6} mrad"), FormattableString.Invariant($"detector {detAngleInner * 1E3:g6}-{detAngleOuter * 1E3:g6} mrad"),
             FormattableString.Invariant($"Cs {cs * 1E-6:g6} mm"), FormattableString.Invariant($"chromatic defocus spread {delta:g6} nm"), FormattableString.Invariant($"source size FWHM {sourceSize * 1E3:g6} pm"),
             // FormattableString.Invariant($"requested TDS slice {sliceThickness:g6} nm"), $"direction grid {(int)Math.Sqrt(beamDirections.Length)} x {(int)Math.Sqrt(beamDirections.Length)}", // 261219Cl 変更前
             $"method requested {input.Requested}, used {input.Model.Method}, approximation: {input.Model.Approximation}", // 261221Ch 追加
             .. stem.stemMultislice ? new[] { stem.stemRequestedStep == 0 ? "angular step: automatic" : FormattableString.Invariant($"requested angular step {stem.stemRequestedStep * 1E3:g6} mrad") } : stem.stemCosetPlan is { } cosetPlan // 261219Cl 変更: 行列共有の方法は深さの刻みも正方の方向の格子も使わない
                 ? new[] { $"direction grid: {cosetPlan.Grid.Summary()}" }
                 // : [FormattableString.Invariant($"requested TDS slice {sliceThickness:g6} nm"), $"direction grid {(int)Math.Sqrt(beamDirections.Length)} x {(int)Math.Sqrt(beamDirections.Length)}", // 261222Cl 変更前
                 : [FormattableString.Invariant($"requested TDS slice {sliceThickness:g6} nm"), $"requested direction grid {(int)Math.Sqrt(beamDirections.Length)} x {(int)Math.Sqrt(beamDirections.Length)}", // 261222Cl 変更: 渡された正方の格子。使った格子は結果の DirectionGrid
                    // 261221Ch 変更前
                    // .. stem.stemMethodReason == "" ? Array.Empty<string>() : [$"per-direction method because {stem.stemMethodReason}"]],
             // .. RunConditions.ImageParameters(thicknesses, defocusses, imageSize, resolution), .. requests.Select(r => $"EDX Z={r.Channel.Z} {r.Channel.Shell}")],
                    .. reason == "" ? Array.Empty<string>() : [$"per-direction method because {reason}"]],
             .. RunConditions.ImageParameters(inputThicknesses, defocusses, imageSize, resolution), .. asked.Select(r => $"EDX Z={r.Channel.Z} {r.Channel.Shell}")], // 261222Cl 変更: 仮のチャネルは書かない
            stem.stemEnvironment, stem.stemMultislice ? [] : StemEnvironmentNotDefault(stem.stemEnvironment, asked, stem.stemHolzBothSides), stem.stemMultislice); // 261223Cl 変更
        lastStemRun = stem; // 261105Cl 追加: 完了時に、使ったビームの一覧をこのインスタンスへ渡すため (Stem_RunWorkerCompleted)
        //bwSTEM.RunWorkerAsync((solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, ionization, ionData, runId));//260801Cl 変更前 (1 チャネル)
        //bwSTEM.RunWorkerAsync((solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, Thicknesses, (double[])defocusses.Clone(), imageSize, resolution, sourceSize, requests, ionData, runId)); // 261105Cl 変更前
        // 261221Ch 変更前
        // bwSTEM.RunWorkerAsync((solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, stem.Thicknesses, (double[])defocusses.Clone(), imageSize, resolution, sourceSize, requests, ionData, runId, stem)); // 261105Cl stem を追加
        bwSTEM.RunWorkerAsync(input); // 261221Ch
    }

    /// <summary>261220Cl 追加: 指定の順の i 番目の厚さが、計算の順 (昇順) の何番目か。昇順で指定されたときと、行列共有の方法では null (RunSTEM の複製だけが持つ)</summary>
    private int[]? stemThicknessRank;

    /// <summary>261220Cl 追加 (codex2 a31 §1-3): 入射方向の正方の格子の、一辺の数の上限</summary>
    public const int StemMaxDirectionsAcross = 2000;

    /// <summary>261220Cl 追加 (codex2 a31 §1-3・§2-4): STEM の角度の指定の誤りを例外 (英語の文) にする。<see cref="RunSTEM"/> のほか、画面が入射方向の配列を作る前にも呼ぶ</summary>
    /// <param name="angularStep">入射方向の格子の刻み rad。NaN なら見ない</param>
    public static void CheckStemInput(double convergenceAngle, double detAngleInner, double detAngleOuter, double angularStep = double.NaN)
    {
        static string mrad(double v) => FormattableString.Invariant($"{v * 1e3:g6} mrad");
        if (!(convergenceAngle > 0 && convergenceAngle < Math.PI / 2)) throw new ArgumentException($"The convergence angle must be positive and smaller than 90° (now {mrad(convergenceAngle)}).");
        if (!(detAngleInner >= 0 && detAngleInner < detAngleOuter && detAngleOuter <= Math.PI / 2))
            throw new ArgumentException($"The inner angle of the STEM detector must be smaller than the outer angle (now {mrad(detAngleInner)} and {mrad(detAngleOuter)}).");
        if (double.IsNaN(angularStep)) return;
        if (!(angularStep > 0 && angularStep < convergenceAngle)) throw new ArgumentException($"The angular resolution ({mrad(angularStep)}) must be smaller than the convergence angle ({mrad(convergenceAngle)}).");
        if (2.1 * convergenceAngle / angularStep is var across && across > StemMaxDirectionsAcross)
            throw new ArgumentException(FormattableString.Invariant($"The angular resolution {mrad(angularStep)} divides the probe cone into {across:f0} x {across:f0} incident directions; the limit is {StemMaxDirectionsAcross} x {StemMaxDirectionsAcross}. Use a coarser angular resolution."));
    }

    /// <summary>261220Cl 追加 (codex2 a31 §2-5): 光源の大きさ (Gauss の半値全幅 fwhm、nm) が STEM 像の空間周波数 q (q2 = q²、nm⁻²) の成分を弱める割合 exp(−2π²σ²q²)、σ = fwhm / √(8 ln 2)</summary>
    internal static double SourceSizeEnvelope(double fwhm, double q2) => fwhm > 0 ? Math.Exp(-Math.PI * Math.PI * fwhm * fwhm * q2 / (4 * Math.Log(2))) : 1;

    /// <summary>261212Cl 追加 (束 S1.4、C7): STEM の計算が見る研究用の環境変数の名前。ここに無い名前は StemEnv が例外にする (読み取りと記録の漏れを防ぐ)</summary>
    private static readonly string[] StemEnvironmentNames =
    [
        "RECIPRO_STEM_HOLZ_BOTHSIDES", "RECIPRO_STEM_HOLZ_TOTAL", "RECIPRO_STEM_BASIS", "RECIPRO_STEM_TDS_NONLOCAL", "RECIPRO_STEM_SYMMETRY",
        "RECIPRO_STEM_BEAMSEL", "RECIPRO_STEM_HOLZ_PAIRQ", "RECIPRO_STEM_TDS_ZPHASE", "RECIPRO_STEM_TDS_PHI", "RECIPRO_STEM_ALLSLICE", "RECIPRO_STEM_QNMAX",
        "RECIPRO_STEM_SKIP_UNUSED", "RECIPRO_STEM_TDS_LOG", "RECIPRO_STEM_USTREAM", "RECIPRO_STEM_TDS_EXTINCT", "RECIPRO_STEM_TDS_FOLD", "RECIPRO_STEM_EDX_HERMTOL",
        "RECIPRO_STEM_PDISC", // 261219Cl 追加 (研究): 方向ごとの基底を出射の横の波数 p = K⊥ + g⊥ の固定の円で打ち切る
    ];
    /// <summary>261212Cl 追加: 上の環境変数のうち設定されているものを読む</summary>
    private static Dictionary<string, string> CaptureStemEnvironment() =>
        StemEnvironmentNames.Select(n => (n, v: Environment.GetEnvironmentVariable(n))).Where(x => !string.IsNullOrEmpty(x.v)).ToDictionary(x => x.n, x => x.v!);
    /// <summary>261212Cl 追加: この STEM の実行が受理のときに読んだ環境変数 (RunSTEM の複製だけが持つ)</summary>
    private Dictionary<string, string> stemEnvironment = [];
    /// <summary>261212Cl 追加: 受理のときに読んだ値 (設定されていなければ null)</summary>
    private string? StemEnv(string name) => stemEnvironment.TryGetValue(name, out var v) ? v
        : StemEnvironmentNames.Contains(name) ? null : throw new ArgumentException($"{name} is not listed in StemEnvironmentNames.");
    /// <summary>261220Cl 追加 (StemDoWorkCore から移した。行列共有の方法と共有): STEM-EDX の、I(−q) = I(q)* からのずれの許容値。要求の値 (0.01 まで) か、研究用の環境変数 (受理のときに読んだ値。有限の正の値だけ。NaN は残差の比較をすり抜ける)</summary>
    private double StemEdxTolerance(StemIonizationRequest request) => double.TryParse(StemEnv("RECIPRO_STEM_EDX_HERMTOL"), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var v)
        && double.IsFinite(v) && v > 0 ? v : Math.Min(request.HermitianTolerance, 0.01);
    /// <summary>261212Cl 追加: 計算の値を変える環境変数のうち、既定と違う値のもの ("名前=値")。基底の選び方と TDS の核の 4 つは、マクロの引数でも決まるので StemBasisSummary の実際の値で示す。
    /// 速さだけを変えるもの (SYMMETRY・ALLSLICE・FOLD など。像は丸めの範囲で同じ) は入れない</summary>
    private static IEnumerable<string> StemEnvironmentNotDefault(Dictionary<string, string> env, StemIonizationRequest[] edx, bool holzBothSides)
    {
        static bool number(string v, out double x) => double.TryParse(v, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out x);
        return env.Where(e => e.Key switch
        {
            "RECIPRO_STEM_BEAMSEL" => e.Value is "legacy" or "q" or "gxy" or "u" or "gd",
            "RECIPRO_STEM_HOLZ_PAIRQ" => holzBothSides && number(e.Value, out var x) && x > 0,
            "RECIPRO_STEM_TDS_ZPHASE" => e.Value == "0",
            "RECIPRO_STEM_TDS_PHI" => int.TryParse(e.Value, out var n) && n != 0 && n != -48,
            "RECIPRO_STEM_QNMAX" => number(e.Value, out _),
            "RECIPRO_STEM_PDISC" => number(e.Value.TrimEnd('z'), out var pd) && pd > 0, // 261219Cl 追加
            "RECIPRO_STEM_EDX_HERMTOL" => number(e.Value, out var x) && double.IsFinite(x) && x > 0 && edx.Any(r => x != Math.Min(r.HermitianTolerance, 0.01)),
            _ => false,
        }).Select(e => $"{e.Key}={e.Value}");
    }
    /// <summary>261212Cl 追加 (束 S1.4): この STEM の実行が受理した条件 (RunSTEM の複製だけが持つ)</summary>
    private RunConditions? stemConditions;

    /// <summary>261222Cl 追加: 指定された方向の刻みの上限 (rad、NaN = 指定なし)。入射方向別の方法が、逆格子にそろえた格子を作るときに使う (RunSTEM の複製だけが持つ)</summary>
    private double stemRequestedStep = double.NaN;

    // 261221Ch 変更前
    // /// <summary>261105Cl 追加: STEM 専用の複製 (RunSTEM で作る) のとき、結果を公開する元のインスタンス。それ以外は null</summary> (261230Cl 訂正: 下の StemInput の説明になっていたので、旧コードの stemOwner と一緒にコメントへ)
    // private BetheMethod? stemOwner;
    // 261221Ch 追加: 受理した計算だけの値。Worker に結晶・方向・基準方位と実際の基底の選択を固定済み。
    internal sealed record StemInput(BetheMethod Worker, long RunId, Solver Solver, int Threads, double Cs, double Delta, double Slice,
        double Convergence, double Inner, double Outer, double[] Thicknesses, double[] Defocusses, Size Size, double Resolution, double SourceSize,
        StemIonizationRequest[] Requests, IonizationData[] Ions, StemMethod Requested, StemCosetObstacle Obstacle, string Reason)
    {
        internal (StemMethod Method, string Approximation) Model { get; } = Worker.stemMultislice ? (StemMethod.Coset, Worker.stemMultisliceHow.FrozenPhonons ? "frozen-phonon multislice" : "periodic scattering matrices of the atomic layers with multiple diffuse scattering") : Worker.stemCosetPlan == null
            ? (StemMethod.Conventional, "P row scaling") : (StemMethod.Coset, "square-root diagonal, common 2k"); // 261221Ch 追加
        internal Matrix3D Rotation { get; } = new(Worker.BaseRotation!); // 261221Ch 追加
        internal double WaveLength { get; } = UniversalConstants.Convert.EnergyToElectronWaveLength(Worker.AccVoltage); // 261222Cl 追加: プローブの繰り返しの周期 λ/Δθ 用 (受理の前に stem.AccVoltage を入れてある)
    }

    /// <summary>261105Cl 追加: 直近の RunSTEM が作った専用の複製 (完了時に StemBeams を受け取るため)。それ以外は null</summary>
    private BetheMethod? lastStemRun;

    /// <summary>261207Cl 追加 (B1 の STEM): STEM 専用の複製が使う異方性の吸収の形 (RunSTEM が受理のときに <see cref="AnisotropicAbsorption"/> を写す)</summary>
    private AnisotropicAbsorptionModel stemAnisotropicAbsorption = AnisotropicAbsorptionModel.DirectionalB;

    /// <summary>261210Cl 追加 (作者の判断 (2)、12-10): STEM 専用の複製が HOLZ を両側に入れる基底で走るか (RunSTEM が受理のときに固定する。既定 false = 片側)。
    /// true のとき、既定の選び (|g| の順、投影の重複除去あり) の集合を g → −g (Friedel の対) で閉じる。
    /// 261210Cl 変更: 旧文の「投影の重複除去を外し」は査読 (12-10) で取りやめた案だったので直した
    /// 261211Cl 変更 (作者の判断 12-11): RunSTEM の既定は true (両側)。片側は holzBothSides: false か RECIPRO_STEM_HOLZ_BOTHSIDES=0</summary>
    private bool stemHolzBothSides;

    /// <summary>261210Cl 追加 (研究、results_261209.md (an)): 両側の本数の規則。true = 閉じた後の総数を N+1 本に (候補全体を閉じ、|g| の順に同点の殻ごと採る)、
    /// false = 公称の N 本の既定の選びを閉じる (総数は 1.4〜1.8 倍)。両側でないときは使わない。RunSTEM が受理のときに固定する
    /// 261211Cl 変更 (作者の判断 12-11): 既定は true。旧の両側 (false) は研究用の環境変数 RECIPRO_STEM_HOLZ_TOTAL=0 だけ</summary>
    private bool stemHolzTotal;

    /// <summary>261211Cl 追加 (作者の判断 12-11、decision_holz_ring_261211.md §7): 規則つき両側 (<see cref="stemHolzTotal"/>) の N+1 本を「同じ物差し」で選ぶか。
    /// true = 収束の円で平均した一次の振幅 ⟨min(1, |U_g|/|Q_g − 2τ cosθ |g_xy||)⟩ の大きい順 (g と −g の組)、false = |g| の小さい順 (旧)。RunSTEM が受理のときに固定する。
    /// 既定 true。旧の |g| の順は holzImportance: false か研究用の環境変数 RECIPRO_STEM_BASIS=length</summary>
    private bool stemHolzImportance;

    /// <summary>261210Cl 追加 (作者の判断 (3)、12-10): STEM 専用の複製が使う TDS の検出器の核 (RunSTEM が受理のときに固定する。既定 = 局所)</summary>
    private StemTdsKernel stemTdsKernel = StemTdsKernel.Local;

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10、codex2 第 11 回 §2): STEM のプローブの伝播で晶帯軸の対称を使う (既定 true)。
    /// CBED と同じ判定 (<see cref="CbedSymmetryOps"/>: 表面の法線・収束の方向の格子・ビームの組・実際に解くポテンシャル行列 (並進の位相込み) を正確に移す操作) が通れば、
    /// 各軌道の代表の方向だけ固有値の問題を解き、残りの方向は振幅 (と固有ベクトル) を位相込みで写す (ψ_{Tg}(Td) = ψ_g(d) exp(+2πi h_{Tg}·w))。
    /// 写した振幅は直接解いた値と丸めの範囲で同じで、弾性・TDS・EDX の下流は変わらない (強度だけを写すのではないので方向の間の交差の項も正しい)。
    /// 方向ごとに V が変わる Tensor の吸収と、非局所の吸収 (UseNonLocalAbsorption) のときは使わない。研究用: 環境変数 RECIPRO_STEM_SYMMETRY=0 で使わない (受理のときに固定)</summary>
    public bool StemUseSymmetry { get; set; } = true;

    /// <summary>261210Cl 追加 (試験専用、既定 null = 環境変数 RECIPRO_STEM_TDS_ZPHASE に従う): STEM の TDS・EDX の深さの位相の有無を、この個体 (と RunSTEM の複製) だけで固定する。
    /// 環境変数はプロセス全体に効き、並んで走る別の試験の STEM の物理まで変えるので、試験はこちらを使う</summary>
    internal bool? StemDepthPhaseForTest { get; set; }

    /// <summary>261210Cl 追加 (試験専用、既定 true): STEM の TDS で、面内の成分が同じ q (HOLZ の層だけが違う q) を 1 回の行列積にまとめる (StemDoWork の tdsLayerGroups)。
    /// false なら q ごとに計算する (まとめの前後の像を比べるため)。個体ごと (RunSTEM の複製へ写る)</summary>
    internal bool StemMergeTdsLayersForTest { get; set; } = true;

    /// <summary>261210Cl 追加 (試験専用、既定 true): STEM の TDS の行列積の単位 (上の層のまとめの群、または q) を、晶帯軸の対称の操作 (<see cref="StemUseSymmetry"/> の伝播の操作) で写す
    /// (StemDoWork の tdsDerived。写す組ごとに U とエントリを実際に照合し、正確な時だけ)。false なら写さず全部を計算する (前後の像を比べるため)</summary>
    internal bool StemTdsOrbitsForTest { get; set; } = true;

    /// <summary>261210Cl 追加 (試験専用、既定 true): STEM の TDS で、行列積の単位を自分自身へ写す晶帯軸の対称の操作で、単位の中のエントリ (入射の方向 k) を軌道に畳む
    /// (StemDoWork の tdsFold。代表の k だけを行列積に渡し、レンズ関数に軌道の位相の和を掛ける)。<see cref="StemTdsOrbitsForTest"/> が false なら使わない。
    /// false なら畳まない (前後の像を比べるため)。研究用: 環境変数 RECIPRO_STEM_TDS_FOLD=0 でも使わない</summary>
    internal bool StemTdsFoldForTest { get; set; } = true;

    /// <summary>261210Cl 追加 (試験専用、既定 true): STEM で、像に使わない入射の方向 (絞りの外で、どの K+q の 4 近傍にもならない方向) の固有値の問題を解かない
    /// (StemDoWork の needDir。対称を使うときは使う方向の代表だけを解く)。false なら円の中の方向を全部解く (前後の像を比べるため)。
    /// 研究用: 環境変数 RECIPRO_STEM_SKIP_UNUSED=0 でも全部を解く。深さの検算の口 (StemDepthResearchHook) があるときは使わない</summary>
    internal bool StemSkipUnusedDirectionsForTest { get; set; } = true;

    /// <summary>261210Cl 追加 (試験用): 両側の本数の規則 (<see cref="stemHolzTotal"/>) を環境変数 RECIPRO_STEM_HOLZ_TOTAL に代えて指定する (null = 環境変数)</summary>
    internal bool? StemHolzTotalForTest { get; set; }

    /// <summary>261210Cl 追加 (試験専用、既定 true): STEM の TDS で、行列積の単位の層 q_l のうち、q_l を自分自身へ写し位相 c_l ≠ 1 を掛ける晶帯軸の対称の操作で
    /// エントリの全部が移り U_l も照合に通る層を、単位の和から外す (エントリの和が 0 になる層の対称消滅。StemDoWork の tdsExtinct)。<see cref="StemTdsOrbitsForTest"/> が false なら使わない。
    /// false なら外さない (前後の像を比べるため)。研究用: 環境変数 RECIPRO_STEM_TDS_EXTINCT=0 でも使わない</summary>
    internal bool StemTdsLayerExtinctionForTest { get; set; } = true;

    /// <summary>261210Cl 追加 (試験専用、既定 null = 自動の選択 (と環境変数 RECIPRO_STEM_ALLSLICE)): STEM の全スライスの透過係数の物化 (useAllSliceTc) を固定する。
    /// false なら画面の既定の条件 (N80・薄いスライス) と同じ slice-major の作り直しの経路で走る (TDS のまとめと軌道をその経路でも確かめるため)</summary>
    internal bool? StemAllSliceForTest { get; set; }

    /// <summary>261222Cl 追加 (試験専用、既定 null = 自動): 入射方向別の方法で、投影した逆格子にそろえた方向の格子 (K+q を格子点から直接取る) を使うかを固定する。
    /// false = 渡された正方の格子と K+q の 4 点の補間 (従来。前後の像を比べるため)、true = そろえた格子を必ず使う (使えなければ例外)</summary>
    internal bool? StemLatticeGridForTest { get; set; }

    /// <summary>261222Cl 追加 (試験専用、既定 true): 逆格子にそろえた方向の格子で、組 (K, K+q) にレンズの重み (<see cref="StemDirectionGrid.LensWeights"/>) を掛ける。入射方向別と行列共有の両方の方法に効く。
    /// false = 重み 1 (格子点が円の中かどうかだけで数える。前後の像を比べるため)</summary>
    internal bool StemLensWeightsForTest { get; set; } = true;

    /// <summary>261220Cl 追加 (試験専用、既定 null = 実際の値): STEM の計画が見る物理メモリの全体と空き (バイト)</summary>
    internal Func<(long total, long free)>? StemPhysicalMemoryForTest { get; set; } // 261220Cl 変更: 計画と実行のあいだで空きが変わる場合も試せるように、関数にした

    /// <summary>261210Cl 追加 (作者の判断 12-10「試作して測る」→「周期則 48 点を既定に」。既定 null = 環境変数 RECIPRO_STEM_TDS_PHI、それも無ければ 48 点の周期則):
    /// STEM の TDS の検出器の核 (局所・中点の両方) の φ の求積。正の値は Gauss–Legendre の点の数 (20 = 12-10 までの既定)、負の −M は M 点の等しい重みの周期則
    /// (M が 4 の倍数なら晶帯軸の 4mm の操作で核が丸めの範囲で写り、TDS の単位を 90° 回転と対角の鏡映でも写せる)。
    /// 実測 (Si、div 132、80–200 mrad): 256 点の周期則に対し GL20 の像の誤差は ≤ 5e-10 (両側・中点の N80 で 7e-8)、48 点は ≤ 1.1e-12。
    /// 写せる単位が増えて N300 は 51 → 24 s、両側の N300 は 134 → 55 s ([001] の N80 は変わらない)</summary>
    internal int? StemTdsPhiPointsForTest { get; set; }

    /// <summary>261105Cl 追加: 直近に成功した STEM の計算で使ったビームの一覧 (計算は専用の複製で走るので、このインスタンスの Beams とは別)。
    /// STEM をまだ計算していなければ null</summary>
    public Beam[]? StemBeams { get; private set; }

    /// <summary>261105Cl 追加: STEM 専用の複製が持つ、RunSTEM の引数の方位 (baseRotation)。それ以外は null</summary>
    private Matrix3D? CrystalRotation;

    /// <summary>261111Cl 追加 (研究用): STEM の TDS の深さの積分を固有解から解析的に検算するための中身 (codex2 第 40・41 回)。
    /// EigenVectorsTimesAlpha[k] は列優先 (列 β に α_β を掛けた固有ベクトル)、CommonCarrier[k] = n·K0、Inelastic[q, t, d] はスライスの和で求めた値</summary>
    public sealed record StemDepthResearchData(int BLen, int DLen, double[] Thicknesses, double Kvac,
        Complex[]?[] EigenValues, Complex[]?[] EigenVectorsTimesAlpha, double[] CommonCarrier, double[] QNormal,
        int[]?[] EntryK, int[]?[] EntryN4, double[]?[] EntryR4, Complex[]?[] EntryLenz,
        Action<int, Complex[]> FillU, Complex[,,] Inelastic, bool DepthPhase);

    /// <summary>261111Cl 追加 (研究用、既定 null): 設定すると、STEM が旧来の経路 (固有ベクトルを保持する。RECIPRO_STEM_ALLSLICE=0 など) で走ったとき、
    /// 非弾性の段の後に <see cref="StemDepthResearchData"/> を渡して呼ぶ (結果は変えない)</summary>
    public static Action<StemDepthResearchData>? StemDepthResearchHook { get; set; }

    // public unsafe void StemDoWork(object sender, DoWorkEventArgs e) // 261207Cl 変更前: 本体をそのまま入口にしていた
    /// <summary>261207Cl 追加 (codex2 第 49 回): bwSTEM の DoWork の入口。本体 (<see cref="StemDoWorkCore"/>) を RunSTEM が作った実行専用の複製で走らせる。
    /// 本体はラムダが捕まえる変数の入れ物をメソッドの入口で作るので、以前のように本体の中で複製へ転送すると、使わない入れ物 (約 0.7 KB) を毎回 1 個余分に作っていた</summary>
    public void StemDoWork(object? sender, DoWorkEventArgs e)
    {
        // 261221Ch 変更前
        // var stem = (((Solver, int, double, double, double, double, double, double, double[], double[], Size, double, double, StemIonizationRequest[], IonizationData[], long, BetheMethod))e.Argument!).Item17;
        // if (stem.stemCosetPlan != null) // 261219Cl 追加: 行列共有の方法
        // {
            // var (_, thread, cs, delta, _, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, requests, ionData, runId, _)
                // = ((Solver, int, double, double, double, double, double, double, double[], double[], Size, double, double, StemIonizationRequest[], IonizationData[], long, BetheMethod))e.Argument!;
            // stem.StemCosetDoWork(e, thread, cs, delta, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, requests, ionData, runId); // 261220Cl 変更: requests・ionData を渡す
            // return;
        // }
        // stem.StemDoWorkCore(sender, e); // 複製の中では this == stem
        // 261221Ch 変更: どちらも完成した結果だけを所有元へ戻す。途中の例外は BackgroundWorker に任せる。
        var input = (StemInput)e.Argument!;
        if (input.Worker.stemMultislice) input.Worker.StemMultisliceDoWork(e, input); // 261223Cl 追加
        else if (input.Model.Method == StemMethod.Coset) input.Worker.StemCosetDoWork(e, input);
        else input.Worker.StemDoWorkCore(e, input);
        if (e.Cancel || bwSTEM.CancellationPending) e.Cancel = true;
        else Volatile.Write(ref _resultStem, (StemSimulationResult)e.Result!);
        e.Result = null;
    }

    // 261221Ch 変更前
    // private unsafe void StemDoWorkCore(object? sender, DoWorkEventArgs e) // 261207Cl 変更: 本体 (旧 StemDoWork)
    private unsafe void StemDoWorkCore(DoWorkEventArgs e, StemInput input) // 261221Ch 変更
    {
        //MathNetの行列の内部は、1列目の要素、2列目の要素、という順番で格納されている

        //var (solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, ionization, ionData, runId)
        //    = ((Solver, int, double, double, double, double, double, double, double[], double[], Size, double, double, StemIonizationRequest, IonizationData, long))e.Argument;//260801Cl 変更前 (1 チャネル)
        //var (solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, requests, ionData, runId)
        //    = ((Solver, int, double, double, double, double, double, double, double[], double[], Size, double, double, StemIonizationRequest[], IonizationData[], long))e.Argument;//260801Cl 多チャネル化 (codex 20巡) // 261105Cl 変更前
        // 261221Ch 変更前
        // var (solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter, thicknesses, defocusses, imageSize, resolution, sourceSize, requests, ionData, runId, stem)
            // = ((Solver, int, double, double, double, double, double, double, double[], double[], Size, double, double, StemIonizationRequest[], IonizationData[], long, BetheMethod))e.Argument!; // 261105Cl stem を追加
        var (_, _, solver, thread, cs, delta, sliceThickness, convergenceAngle, detAngleInner, detAngleOuter,
            _, defocusses, imageSize, resolution, sourceSize, requests, ionData, _, _, _) = input; // 261221Ch
        var thicknesses = Thicknesses!; // 入射方向別の積分だけ厚さの昇順
        // 261105Cl 追加: 本体は RunSTEM が作ったこの実行専用の複製で走らせる (共有のインスタンスの状態を読み書きしない。RunSTEM の説明を参照)。
        //  複製の中では this == stem。e (取り消しの e.Cancel) と sender はそのまま渡す。
        // if (!ReferenceEquals(stem, this)) // 261207Cl 変更前 (5 行): 転送は入口 (StemDoWork) へ移した
        // {
        //     stem.StemDoWork(sender, e); // 261105Cl 追加
        //     return; // 261105Cl 追加
        // }

        var diameterPix = (int)Math.Sqrt(BeamDirections!.Length);
        var radiusPix = diameterPix / 2.0;
        StemDirectionGrid? latticeGrid = null; // 261222Cl 追加 (段階 3 の ③): 投影した逆格子にそろえた方向の格子。ビームを選んだ後 (入射面の波動関数の前) で決める
        // bool inside(int i) => (i % diameterPix - radiusPix + 0.5) * (i % diameterPix - radiusPix + 0.5) + (i / diameterPix - radiusPix + 0.5) * (i / diameterPix - radiusPix + 0.5) <= radiusPix * radiusPix; // 261222Cl 変更前
        bool inside(int i) => latticeGrid != null // 261222Cl 変更: そろえた格子の点は、どれも入射の方向 (StemDirectionGrid の extraRadius = 0)
            || (i % diameterPix - radiusPix + 0.5) * (i % diameterPix - radiusPix + 0.5) + (i / diameterPix - radiusPix + 0.5) * (i / diameterPix - radiusPix + 0.5) <= radiusPix * radiusPix;

        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
        uDictionary.Clear(); // 261014Cl 追加: getU は電圧に依らない鍵で貯めるので、U0 を読む前に空にする (前の電圧・MeanAbsorptionLengthNm の最後のエネルギーの値を使わない)
        var u0 = getU(AccVoltage).Real.Real;
        var vecK0 = getVecK0(kvac, u0);
        //計算対象のg-Vectorsを決める。indexが小さく、かつsg(励起誤差)の小さいg-vectorを抽出する
        // Beams = [.. Find_gVectors(BaseRotation, vecK0).OrderBy(e => e.Vec.Length2)]; // 261111Cl 変更前 (CBED と同じ選び方 = エワルド球の近くの候補から |g| × Q² の小さい順)
        //261111Cl 変更 (作者の判断 2026-11-11、STEM の設計書 §19・§20): STEM のビームは |g| の小さい順に選ぶ。
        //  CBED と同じ選び方は Q ≈ 0 の HOLZ の環のビームを優先し、HAADF の TDS に効く |g| の小さいビーム (HOLZ の層の中心付近・面内の高い |g|) を後回しにしていた
        //  (Si [001] 40〜120 mrad で N80 の誤差 6.2 % → 1.4 %・N1000 でも 2 % ずれて収束しなかった、SrTiO₃ [001] 64〜200 mrad で N500 6.4 % → 0.7〜1.1 %。
        //  Si を 5 mrad 傾けたときと ABF (弾性が主) では同程度)。候補は CBED と同じ選び方の 8 倍の本数から取る (エワルド球の殻の外と後ろ向きは入らない)。
        //  研究用: 環境変数 RECIPRO_STEM_BEAMSEL = legacy (CBED と同じ選び方) / q (|Q| の順) / gxy (面内の |g_xy| の順) / u (CBED と同じ N 本 ∪ |g| の順の N 本)
        var stemBeamSel = StemEnv("RECIPRO_STEM_BEAMSEL"); // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
        var stemTieMode = pinnedRunSettings?.TieMode ?? BeamBoundaryTieMode; // 261210Cl 追加 (codex2 第 19 回 (a)): 境の殻の規則は受理のときに固定した値 (Find_gVectors と同じ)
        List<Beam>? stemClosePool = null; // 261210Cl 追加: 両側の本数の規則 (下の閉じの所、RECIPRO_STEM_HOLZ_TOTAL=1) で閉じる元の候補 (|g| の順の既定の選びのときだけ)
        if (stemBeamSel == "legacy")
            Beams = [.. Find_gVectors(BaseRotation!, vecK0).OrderBy(e => e.Vec!.Length2)];
        else if (stemBeamSel == "u")
        {
            var def = Find_gVectors(BaseRotation!, vecK0);
            var seen = new HashSet<(int H, int K, int L)>(def.Select(b => b.Index));
            Beams = [.. def.Concat(Find_gVectors(BaseRotation!, vecK0, MaxNumOfBloch * 8).OrderBy(e => e.Vec!.Length2).Take(MaxNumOfBloch + 1).Where(b => seen.Add(b.Index))).OrderBy(e => e.Vec!.Length2)];
        }
        else
        {
            var cand = Find_gVectors(BaseRotation!, vecK0, MaxNumOfBloch * 8);
            IEnumerable<Beam> ordered = stemBeamSel switch
            {
                "q" => cand.OrderBy(e => Math.Abs(e.Q)),
                "gxy" => cand.OrderBy(e => e.Vec!.X * e.Vec.X + e.Vec.Y * e.Vec.Y).ThenBy(e => Math.Abs(e.Q)),
                // _ => cand.OrderBy(e => e.Vec.Length2), // 既定 = |g| の小さい順 // 261111Cl 変更前 (夕方)
                _ => cand.OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index), // 既定 = |g| の小さい順 // 261111Cl 変更 (夕方): 同じ |g| の順を指数で決める (候補の並びに依らない)
            };
            var selList = ordered.ToList();
            if (stemBeamSel is not ("q" or "gxy" or "gd")) stemClosePool = selList; // 261210Cl 追加
            int take = Math.Min(MaxNumOfBloch + 1, selList.Count);
            // 既定 (|g| の順) は、同じ |g| の殻を途中で切らない (切ると像の対称が崩れる。CBED と同じ選び方も、末尾の同点の組を BeamBoundaryTieMode に従って丸ごと扱う) (261230Cl 訂正)
            // if (stemBeamSel is not ("q" or "gxy") && take < selList.Count) // 261112Cl 変更前
            // {
            //     double cut = selList[take].Vec.Length2;
            //     while (take > 1 && Math.Abs(selList[take - 1].Vec.Length2 - cut) <= 1e-9 * cut) take--;
            // }
            //261112Cl 変更: 境をまたぐ殻は BeamBoundaryTieMode に従う (既定 IncludeGroup = 丸ごと採る、DropGroup = 丸ごと捨てる)
            if (stemBeamSel is not ("q" or "gxy") && take < selList.Count)
            {
                double cut = selList[take].Vec!.Length2;
                // if (BeamBoundaryTieMode == BeamBoundaryTieMode.IncludeGroup) // 261210Cl 変更前 (静的な値を読み直していた)
                if (stemTieMode == BeamBoundaryTieMode.IncludeGroup)
                    while (take < selList.Count && Math.Abs(selList[take].Vec!.Length2 - selList[take - 1].Vec!.Length2) <= 1e-9 * cut) take++;
                else
                    while (take > 1 && Math.Abs(selList[take - 1].Vec!.Length2 - cut) <= 1e-9 * cut) take--;
            }
            // Beams = [.. selList.Take(take).OrderBy(e => e.Vec.Length2)]; // 261111Cl 変更前 (夕方)
            Beams = [.. selList.Take(take).OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index)]; // 261111Cl 変更 (夕方): 同じ |g| の順を指数で決める
            //261111Cl 追加 (研究用、RECIPRO_STEM_BEAMSEL=gd): |g| の順の N 本に、CBED と同じ選び方の N 本のうち ADF の検出器に落ちうるビーム
            //  (|g_xy| が 内角 − 収束角 〜 外角 + 収束角) を足す。HOLZ の環が検出器の中にある結晶 (磁鉄鉱 [001] 40〜120 mrad で環は約 77 mrad) では、
            //  |g| の順は N が環に届くまで HAADF の弾性の分 (磁鉄鉱で約 6 %) を欠く (設計書 §23)
            if (stemBeamSel == "gd")
            {
                double lam = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), convR = Math.Sin(convergenceAngle) / lam;
                double lo = Math.Max(0, Math.Sin(detAngleInner) / lam - convR), hi = Math.Sin(detAngleOuter) / lam + convR;
                var seen = new HashSet<(int H, int K, int L)>(Beams.Select(b => b.Index));
                Beams = [.. Beams.Concat(Find_gVectors(BaseRotation!, vecK0).Where(b =>
                {
                    double gxy = Math.Sqrt(b.Vec!.X * b.Vec.X + b.Vec.Y * b.Vec.Y);
                    return gxy >= lo && gxy <= hi && seen.Add(b.Index);
                })).OrderBy(e => e.Vec!.Length2)];
            }
        }
        // 261210Cl 追加 (作者の判断 (2)、12-10、研究 results_261209.md §4 (l)〜(s)): HOLZ を両側に入れる基底 (実験的)。選んだ集合を g → −g (Friedel の対) で閉じる。
        //  エワルドの殻の窓と |g| の順の選びは、HOLZ をエワルド球の側 (FOLZ の帯) しか入れない。共鳴から外れた ±l の仮想のビームは一次の振幅の符号が逆で、
        //  両側がそろえば打ち消し合うが、片側だけだと一次の偏りが残る (Si [001]・200 kV・85–120 mrad の深い層の TDS の生成で約 −2 %)。
        //  窓を広げるだけでは直らない (今度は l=+2 の帯が片側だけ入る)。閉じた集合は晶帯軸に対して l について対称になる (どの向き・格子でも同じ規則)。
        //  閉じるのは既定の選び (投影の重複除去あり) そのもの = 既定の基底の上位集合 (査読 12-10: 重複除去を外す版は、層の間隔が窓より狭い結晶 (4H-SiC [0001] など) で
        //  同じ (h,k) の列の層が枠を食い合い、既定のビームを落として面内の範囲が縮んだ。Si [001] では同じ集合 (N600 → 925 本、N1000 → 1709 本))
        bool totalRule = stemHolzBothSides && stemClosePool != null && stemHolzTotal; // 261210Cl 追加: 両側の本数の規則を使ったか (下の説明、要約にも渡す)
        if (stemHolzBothSides)
        {
            //261210Cl 追加 (研究、RECIPRO_STEM_HOLZ_TOTAL=1、results_261209.md (am)): 本数の規則 = 閉じた後の総数を N+1 本に (公称の N 本を閉じると 1.4〜1.8 倍になり、時間が約 2 倍)。
            //  この N で得た候補全体 (Find_gVectors の 8N 本) を閉じ、|g| の順に N+1 本を同点の殻ごと採る。|−g| = |g| で対は同じ殻に入るので、採った集合は閉じたまま。
            //  (小さい公称の n で閉じた旧の両側とは、候補の数と投影の重複除去が n で変わるので、一般には同じ集合にならない。codex2 第 19 回 (a))。U は採った負の側だけ計算する
            IReadOnlyList<Beam> src = totalRule ? stemClosePool! : Beams;
            // var have = new HashSet<(int H, int K, int L)>(Beams.Select(b => b.Index)); // 261210Cl 変更前 (本数の規則を足す前、以下 3 行も)
            // var closed = new List<Beam>(Beams.Length * 2);
            // closed.AddRange(Beams);
            var have = new HashSet<(int H, int K, int L)>(src.Select(b => b.Index));
            var closed = new List<Beam>(src.Count * 2);
            closed.AddRange(src);
            var added = new HashSet<(int H, int K, int L)>(); // 261210Cl 追加: 閉じて足した負の側 (U は採った後に計算する)
            double k0_2f = vecK0.Length2;
            var (kXf, kYf, kZf) = vecK0.Tuple;
            var (sXf, sYf, sZf) = Surface.Tuple;
            //261210Cl 追加 (研究、RECIPRO_STEM_HOLZ_PAIRQ=f、codex2 第 20 回 (b) の D½): 相手 −g を足すのは |Q_g| > f·2k|g_z| の g だけ (g_z = 入射の向きの成分)。
            //  共鳴に近い HOLZ のビームの相手を省き、同じ総数で l=+1 の共鳴の環に本数を回せるかを見る。変数が無ければすべて閉じる (ZOLZ は g_z = 0 なので常に閉じる)
            double pairQ = double.TryParse(StemEnv("RECIPRO_STEM_HOLZ_PAIRQ"), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var pairQv) ? pairQv : 0; // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            double kLenF = Math.Sqrt(k0_2f), nXf = kXf / kLenF, nYf = kYf / kLenF, nZf = kZf / kLenF;
            // foreach (var b in Beams) // 261210Cl 変更前
            foreach (var b in src)
            {
                var idx = (-b.Index.H, -b.Index.K, -b.Index.L);
                if (!have.Add(idx)) continue;
                if (pairQ > 0 && Math.Abs(b.Q) <= pairQ * 2 * kLenF * Math.Abs(b.Vec!.X * nXf + b.Vec.Y * nYf + b.Vec.Z * nZf)) continue; // 261210Cl 追加 (研究、上の D½)
                var g = new Vector3DBase(-b.Vec!.X, -b.Vec.Y, -b.Vec.Z);
                double vX = g.X + kXf, vY = g.Y + kYf, vZ = g.Z + kZf;
                double q = k0_2f - (vX * vX + vY * vY + vZ * vZ), p = 2 * (sXf * vX + sYf * vY + sZf * vZ); // Find_gVectors と同じ式
                // closed.Add(new Beam(idx, g, getU(AccVoltage, idx, g), (q, p))); // 261210Cl 変更前
                closed.Add(new Beam(idx, g, default, (q, p))); // 261210Cl 変更: U は採った後に計算する
                added.Add(idx);
            }
            // Beams = [.. closed.OrderBy(e => e.Vec.Length2).ThenBy(e => e.Index)]; // 261210Cl 変更前
            var sorted = closed.OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index).ToList();
            if (totalRule && MaxNumOfBloch + 1 < sorted.Count) // 261210Cl 追加: 同点の殻は既定の選びと同じ規則 (受理のときに固定した TieMode)
            {
                int take = MaxNumOfBloch + 1;
                double cut = sorted[take].Vec!.Length2;
                if (stemTieMode == BeamBoundaryTieMode.IncludeGroup)
                    while (take < sorted.Count && Math.Abs(sorted[take].Vec!.Length2 - sorted[take - 1].Vec!.Length2) <= 1e-9 * cut) take++;
                else
                    while (take > 1 && Math.Abs(sorted[take - 1].Vec!.Length2 - cut) <= 1e-9 * cut) take--;
                sorted.RemoveRange(take, sorted.Count - take);
            }
            //261211Cl 追加 (作者の判断 12-11「既定にする (検証の後)」、decision_holz_ring_261211.md §7、研究 results_261209.md (au)〜(ax) の 8p): 同じ物差しの基底。
            //  |g| の順は、検出器に落ちる共鳴の HOLZ の環 (|g| が大きい) を入れられず、環の強い組 (低い DW・大きな胞・軽い原子) で HAADF が 10〜18 % ずれた。
            //  候補 = 閉じた候補 (8N 本) + N < 600 では |g| の小さい順に 4800 本 (を g → −g で閉じる)。各ビームの重要度を、収束の円の上で平均した一次の振幅
            //  A_g = ⟨min(1, |U_g| / |Q_g − 2τ cosθ |g_xy||)⟩ (τ = k sin α、θ = 円の方位、重み (2/π) sin²θ、θ の中点則 64 点) とし、g と −g の組 (重要度は和) を大きい順に
            //  総数 N+1 本まで採る (同点 = 対称で同値な軌道は丸ごと。境の殻の規則 TieMode は使わない)。共鳴の環と ZOLZ・低次の HOLZ を同じ物差しで並べる (調整した定数なし)。
            //  ただし重要度で決めるのは層ごとの本数までで、ZOLZ はその本数のまま |g| の小さい順 (U = 0 は除く) に詰め直す (下。results_261209.md (ay))。
            //  15 組 (Au・Si・SrTiO₃・Be・CeO₂・GaAs・Fe₃O₄、N300〜600) の HAADF (TDS と全体) の誤差 (像の平均 / 画素) の平均・最大:
            //  |g| の順 4.9 / 4.5・16 / 14 % → 2.8 / 3.1・6.0 / 6.4 %。
            //  弱点: 強い低次の HOLZ に頼る組 (CeO₂・SrTiO₃ の N300 前後) は 1〜2 % 悪い。費用: 選びは +0.1〜0.7 s、ビームが環まで散るので TDS の q が増え、同じ N で全体が 1.0〜1.8 倍
            if (totalRule && stemHolzImportance)
            {
                const int nTheta = 64;
                double kc = Math.Sin(convergenceAngle) / UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage);
                var pool = new Dictionary<(int H, int K, int L), Beam>();
                foreach (var b in closed) pool.TryAdd(b.Index, b);
                var fresh = new HashSet<(int H, int K, int L)>(); // 候補を広げて入ったもの (U が未計算なら採った後に計算する)
                if (MaxNumOfBloch < 600)
                    foreach (var b in Find_gVectors(BaseRotation!, vecK0, 4800))
                        if (pool.TryAdd(b.Index, b)) fresh.Add(b.Index);
                foreach (var b in pool.Values.ToList()) // 組の相手 −g を足す (上の閉じと同じ式)
                {
                    var idx = (-b.Index.H, -b.Index.K, -b.Index.L);
                    if (pool.ContainsKey(idx)) continue;
                    var g = new Vector3DBase(-b.Vec!.X, -b.Vec.Y, -b.Vec.Z);
                    double vX = g.X + kXf, vY = g.Y + kYf, vZ = g.Z + kZf;
                    pool[idx] = new Beam(idx, g, default, (k0_2f - (vX * vX + vY * vY + vZ * vZ), 2 * (sXf * vX + sYf * vY + sZf * vZ)));
                    added.Add(idx);
                }
                var score = new Dictionary<(int H, int K, int L), double>(pool.Count);
                foreach (var b in pool.Values)
                {
                    if (b.Index == (0, 0, 0)) continue;
                    double u = (added.Contains(b.Index) || b.Ureal == Complex.Zero ? getU(AccVoltage, b.Index, b.Vec!).Real : b.Ureal).Magnitude;
                    double gn = b.Vec!.X * nXf + b.Vec.Y * nYf + b.Vec.Z * nZf, gxy = Math.Sqrt(Math.Max(0, b.Vec.Length2 - gn * gn)), sum = 0;
                    for (int i = 0; i < nTheta; i++)
                    {
                        double th = Math.PI * (i + 0.5) / nTheta, sn = Math.Sin(th), q = Math.Abs(b.Q - 2 * kc * Math.Cos(th) * gxy);
                        sum += sn * sn * (q <= u ? 1 : u / q);
                    }
                    score[b.Index] = sum * 2 / nTheta; // ∫(2/π) sin²θ dθ = 1 の中点則
                }
                var units = new List<(Beam G, Beam? M, double W)>(pool.Count / 2 + 1);
                foreach (var b in pool.Values)
                {
                    var idx = (-b.Index.H, -b.Index.K, -b.Index.L);
                    if (b.Index == (0, 0, 0)) units.Add((b, null, double.MaxValue));
                    else if (b.Index.CompareTo(idx) > 0) units.Add((b, pool[idx], score[b.Index] + score[idx])); // 組は 1 度だけ
                }
                var taken = new List<Beam>(MaxNumOfBloch + 32);
                double lastW = double.NaN;
                foreach (var (bg, bm, w) in units.OrderByDescending(e => e.W).ThenBy(e => e.G.Index))
                {
                    if (taken.Count >= MaxNumOfBloch + 1 && Math.Abs(w - lastW) > 1e-9 * Math.Abs(lastW)) break; // 同点 (対称で同値な軌道) は丸ごと
                    taken.Add(bg);
                    if (bm != null) taken.Add(bm);
                    lastW = w;
                }
                // ZOLZ の詰め直し: 重要度で決めた ZOLZ の本数はそのままに、ZOLZ を |g| の小さい順 (殻は丸ごと) に採り直す。原子列のチャネリングの状態は ZOLZ の連続した |g| の円盤で
                //  表され、一次の振幅で間引くと |U| の小さい低次の反射 (GaAs の 200 など) が落ちて像の形と列の間の配分が崩れる (画素の誤差 GaAs N300 で 17 %、SrTiO₃ で Sr の列 −5 %・Ti の列 +5 %)。
                //  U = 0 (消滅則) の ZOLZ は入れない (Si の 200 型・Fe₃O₄ の映進の消滅が本数を食い、ZOLZ の届く範囲が狭まるため)。
                //  261219Cl 変更: ただし U ≠ 0 の ZOLZ の反射が整数の和で作る部分格子に入る U = 0 の反射は入れる。映進・らせんの消滅で運動学的に禁制でも、
                //  ZOLZ の中の二重回折で励起される反射 (Si [110] の 002 = 1-11 − 1-1-1、ルチル [001] の 100 = 210 − 110) で、外すと物理が違ううえ、
                //  入射の方向 K と K+q で基底の並びが食い違い、全角度の流束が画素ごとに 1 からずれていた (静止格子・N80・40 nm で Si [110] +17 %/−12 %、
                //  刻みを細かくしても N を増やしても変わらない)。外すのは、部分格子の外の剰余類 (Si [001] の 200 型・Fe₃O₄ [001] の映進の消滅) だけ:
                //  そこへは ZOLZ の中のどの U ≠ 0 の差でも移れないので、ZOLZ だけの基底では励起されない (従来どおり)
                {
                    bool Zolz(Beam b) => Math.Abs(b.Vec!.X * nXf + b.Vec.Y * nYf + b.Vec.Z * nZf) < 1e-6;
                    double u0Abs = getU(AccVoltage, (0, 0, 0), new Vector3DBase(0, 0, 0)).Real.Magnitude;
                    bool Live(Beam b) => b.Index == (0, 0, 0)
                        || (added.Contains(b.Index) || b.Ureal == Complex.Zero ? getU(AccVoltage, b.Index, b.Vec!).Real : b.Ureal).Magnitude > 1e-8 * u0Abs;
                    int nZolz = taken.Count(Zolz);
                    // var zs = pool.Values.Where(b => Zolz(b) && Live(b)).OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index).ToList(); // 261219Cl 変更前
                    var liveZ = pool.Values.Where(b => Zolz(b) && Live(b)).ToList(); // 261219Cl 追加
                    var coupled = IntegerSpanMembership(liveZ.Select(b => b.Index)); // 261219Cl 追加
                    var zs = pool.Values.Where(b => Zolz(b) && (Live(b) || coupled(b.Index))).OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index).ToList(); // 261219Cl 変更
                    int takeZ = Math.Min(nZolz, zs.Count);
                    while (takeZ < zs.Count && takeZ > 0 && Math.Abs(zs[takeZ].Vec!.Length2 - zs[takeZ - 1].Vec!.Length2) <= 1e-9 * zs[takeZ].Vec!.Length2) takeZ++; // 殻は丸ごと
                    taken = [.. taken.Where(b => !Zolz(b)).Concat(zs.Take(takeZ))];
                }
                foreach (var b in taken) if (fresh.Contains(b.Index) && b.Ureal == Complex.Zero) added.Add(b.Index);
                sorted = [.. taken.OrderBy(e => e.Vec!.Length2).ThenBy(e => e.Index)];
            }
            foreach (var b in sorted) // 261210Cl 追加
                if (added.Contains(b.Index)) (b.Ureal, b.Uimag) = getU(AccVoltage, b.Index, b.Vec!);
            Beams = [.. sorted];
        }
        // 261210Cl 追加 (作者の判断 (1)): 使った基底の要約 (結果・状態の欄・マクロに出す)
        var stemBasis = StemBasisSummary.Create(Beams, BaseRotation! * Crystal.MatrixInverseTransposed, vecK0, UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage),
            // detAngleInner, detAngleOuter, MaxNumOfBloch, stemHolzBothSides, stemTdsKernel); // 261210Cl 変更前
            // detAngleInner, detAngleOuter, MaxNumOfBloch, stemHolzBothSides, stemTdsKernel, totalRule); // 261210Cl 変更: 本数の規則も // 261211Cl 変更前
            //261211Cl 変更 (作者の判断 12-11「開示を先に」): 検出器の中の HOLZ の環の帯が基底に入っているかも調べる (弾性の U だけを、キャッシュを使わずに評価する。値と時間は変えない)
            detAngleInner, detAngleOuter, MaxNumOfBloch, stemHolzBothSides, stemTdsKernel, totalRule, convergenceAngle,
            (idx, vec) => GetUCore(AccVoltage, new Beam(idx, vec), null, double.NaN, double.NaN, 60, 20, cache: false, fixedOrientation: false, elasticOnly: true).Real.Magnitude,
            importanceRule: totalRule && stemHolzImportance) // 261211Cl 追加 (作者の判断 12-11): 同じ物差しの基底で選んだか
            with { StaticLattice = Crystal.IsStaticLattice }; // 261222Cl 追加

        int dLen = defocusses.Length, tLen = thicknesses.Length, bLen = Beams.Length;

        // 261222Cl 追加 (段階 3 の ③。改修計画 261221 §4 段階 3、codex2 a04 §6・a08 §7): 入射が晶帯軸に正確に沿い、表面がビームに垂直で、
        //  投影した逆格子にそろえた方向の格子 (StemDirectionGrid。行列共有の方法と同じ作り方) の上で、どのビームの投影も格子の整数の移動になるなら、
        //  渡された正方の格子の代わりにその格子で解く。K+q は 4 点の補間でなく格子点そのものになり、q と −q の組が同じ 2 つの方向を指すので、
        //  I(−q) = I(q)* が丸めの範囲で成り立つ (正方の格子では補間のために崩れ、Au [001]・0.4 mrad の L 殻の EDX は残差 0.0138 で止まった)。
        //  刻みは指定 (StemCalculationOptions.AngularStep、無ければ渡された格子の刻み) 以下 (基底に沿って細分の数を切り上げる)。HOLZ を格子に乗せる細分の繰り上げは方向の数 1.5 倍まで (StemDirectionGrid の既定)。
        //  乗らないとき (傾いた入射・面、指数の高い晶帯軸、HOLZ が乗らない、心出しで消える指数のビーム、研究用の q の指定) は従来の正方の格子と補間のまま
        // 261222Cl 変更: 使えるかの条件と格子の作成を PerDirectionGrid へ移した (画面と MCP の予測が、計算と同じ格子を答えるように)
        {
            int c = diameterPix / 2; // 渡された正方の格子の刻み = 中央の行の隣どうしの間隔 (行列共有の方法と同じ読み方)
            double step = !double.IsNaN(stemRequestedStep) ? stemRequestedStep
                : diameterPix >= 2 && BeamDirections[c * diameterPix + c - 1] is { } left && BeamDirections[c * diameterPix + c] is { } right ? Math.Asin(Math.Min(1, Math.Abs(right.X - left.X))) : double.NaN;
            if (PerDirectionGrid(convergenceAngle, step) is { } grid && Beams.All(b => grid.Shift(b.Index) is { OnGrid: true }))
            {
                latticeGrid = grid;
                BeamDirections = grid.Directions; // この実行の複製だけを置き換える (RunSTEM の呼び出し側の配列は変えない)
            }
        }
        if (StemLatticeGridForTest == true && latticeGrid == null) throw new InvalidOperationException("STEM (test): the lattice-aligned direction grid cannot be used for this crystal and orientation.");

        //入射面での波動関数を定義
        // var psi0 = ValueEnumerable.Range(0, Beams.Length).Select(g => g == 0 ? -One : 0).ToArray(); // 261111Cl 変更前
        var psi0 = Enumerable.Range(0, Beams.Length).Select(g => g == 0 ? -One : 0).ToArray(); // 261111Cl 変更: ZLinq を外したので標準 LINQ
        //ポテンシャルマトリックスを初期化
        uDictionary.Clear();
        // var potentialMatrix = getPotentialMatrix(Beams); // 261207Cl 変更前
        // 261207Cl 追加 (B1 の STEM、設計書 §9、codex2 第 47 回): Tensor のとき、異方性の原子があれば、プローブの伝播の吸収を
        //  CBED と同じ節点の表 (8 mrad、双線形) から収束の方向ごとに補間する (弾性の部分は従来と同じ)。環状の検出器の TDS の核と EDX の電離の核は従来のまま。
        //  (261222Cl: 検出器の TDS の局所の核も、席ごとの変位テンソルにした。下の localTensorKernel)
        //  中心は公称の入射 (0, 0, −1) を画素と同じ関数で内部入射方向へ写す
        Complex[]? potentialMatrix = null;
        CbedAbsorptionNodes? absorptionNodes = null;
        var stemAbsorptionDetail = "";
        Matrix3D? toCrystalDir = null;
        if (stemAnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor
            && GetTensorAbsorption(AccVoltage, pinnedRunSettings?.Ion ?? _elasticIonModel, pinnedRunSettings?.Absorption ?? AbsorptionElasticModel) is { } stemTensor) // 261207Cl (codex2 第 48 回): 受理のときに固定した模型
        {
            toCrystalDir = BaseRotation!.Inverse(); // 内部入射方向を結晶のデカルトへ戻す (Tensor のときだけ)
            absorptionNodes = new CbedAbsorptionNodes(this, Beams, stemTensor, toCrystalDir * getVecK0(kvac, u0, new Vector3DBase(0, 0, -1)),
                [.. Enumerable.Range(0, BeamDirections.Length).Where(inside).Select(i => toCrystalDir * getVecK0(kvac, u0, BeamDirections[i]))], () => bwSTEM.CancellationPending);
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; } // 未完成の表は使わない
            stemAbsorptionDetail = $"tensor absorption (probe propagation): {absorptionNodes.NodeCount} nodes ({CbedAbsorptionNodes.Step * 1e3:g3} mrad)"
                + (absorptionNodes.Direct ? $"; the node table exceeds {CbedAbsorptionNodes.NodeByteLimit >> 20} MiB, so every direction is computed directly"
                : absorptionNodes.DirectDirections > 0 ? $"; {absorptionNodes.DirectDirections} directions more than 60 degrees from the probe center are computed directly" : "")
                // + "; the annular-detector TDS and EDX kernels keep the previous absorption"; // 261212Cl 変更前 (「前回の計算の吸収」とも読めた)
                // + "; it does not apply to the detector TDS and EDX kernels"; // 261212Cl 変更 // 261222Cl 変更前
                + "; it does not apply to the EDX kernels"; // 261222Cl 変更: 検出器の TDS の核は、下で別に書く
        }
        else
            potentialMatrix = getPotentialMatrix(Beams);
        var directionPotential = absorptionNodes == null ? null : new ThreadLocal<Complex[]>(() => new Complex[bLen * bLen]); // 方向ごとの V (長さちょうど N²)

        #region solver, thread の設定
        bool stemEigenEnabled = EigenEnabled; // 261118Cl 追加 (codex2 第 9 回): native の使用は 1 度だけ読み、solver の選択・useNativeSolver・nativeHelpersEnabled に同じ値を使う
        // if (solver == Solver.Auto || (!EigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更前
        if (solver == Solver.Auto || (!stemEigenEnabled && (solver == Solver.Eigen_Eigen || solver == Solver.MtxExp_Eigen))) // 261118Cl 変更
        {
            // if (EigenEnabled) // 261118Cl 変更前
            if (stemEigenEnabled) // 261118Cl 変更
                //(solver, thread) = (Solver.Eigen_Eigen, ProcessorCount);//260711Cl 旧: (Solver.MtxExp_Eigen, ProcessorCount) — CBED 由来のコピペ。STEM は下流で eVal/eVec/α を用いるため MtxExp 経路が存在せず、Auto は EVD (Eigen_Eigen) へ解決するのが正
                //260711Cl 変更 (作者仕様): 大 bLen & MKL ダウンロード済み環境では MKL EVD へ自動切替 (実測でクロスオーバー以遠 ~2-3x)。
                //MKL 内側=1 は MathNetProviderManager がロード時に保証。MKL 経路は eVec 保持の旧構造で走る (メモリ増) 点は作者了承済
                // (solver, thread) = MklEnabled && bLen >= MklStemBlenThreshold ? (Solver.Eigen_MKL, ProcessorCount) : (Solver.Eigen_Eigen, ProcessorCount); // 261203Cl 変更前
                // (solver, thread) = (Solver.Eigen_Eigen, ProcessorCount); // 261203Cl 変更: 固定核の親で選ぶ // 261210Cl 変更前
                solver = Solver.Eigen_Eigen; //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数は下で決める (Auto でも指定を守る)
            else
                //(solver, thread) = (Solver.Eigen_MKL, MklEnabled ? Math.Max(1, ProcessorCount / 4) : ProcessorCount);//260712Cl 変更前: PC/4 は MKL 内側スレッド無制限時代の名残
                // (solver, thread) = (Solver.Eigen_MKL, ProcessorCount);//260712Cl 変更 (codex 助言): 内側=1 保証後は外側=PC が正 (native 無し環境限定の fallback) // 261210Cl 変更前
                solver = Solver.Eigen_MKL; //261210Cl 変更 (作者の判断 12-10「指定を守る」)
        }

        //(solver, thread) = EigenEnabled && bLen < 512 ? (Solver.Eigen_Eigen, ProcessorCount) : (Solver.Eigen_MKL, Math.Max(1, ProcessorCount / 4));//260711Cl 実験時の消し忘れ (solver/thread を無条件上書きし、上の Auto 解決とユーザー指定を無効化していた)。瀬戸さん確認のうえコメントアウト

        //260711Cl 追加: STEM は下流で eVal/eVec/α を用いるため MtxExp 経路が存在しない。明示指定された場合も EVD 系へ正規化する
        //(旧: MtxExp 指定は managed EVD 分岐に落ちる一方、進捗表示だけ MtxExp になっていた。codex レビュー指摘)
        // if (solver == Solver.MtxExp_Eigen) solver = EigenEnabled ? Solver.Eigen_Eigen : Solver.Eigen_MKL; // 261118Cl 変更前
        if (solver == Solver.MtxExp_Eigen) solver = stemEigenEnabled ? Solver.Eigen_Eigen : Solver.Eigen_MKL; // 261118Cl 変更
        else if (solver == Solver.MtxExp_MKL) solver = Solver.Eigen_MKL;
        //261210Cl 追加 (作者の判断 12-10「指定を守る」、codex2 第 13・16 回): thread が正なら STEM の本体の並列 (Parallel・PLINQ・native を呼ぶ worker) をその本数までに抑える。
        //  0 以下 (既定) は全 CPU。以前は solver が Auto のとき thread を CPU 数で上書きしていて、指定が効かなかった (画面は thread を渡さないので全 CPU のまま)
        if (thread <= 0) thread = ProcessorCount;
        var stemParallel = new ParallelOptions { MaxDegreeOfParallelism = thread };

        var reportString = $"{SolverLabel(solver)}{thread}"; //260611Cl 旧: $"{solver}{thread}" (MKL 不在時の managed 実行を可視化)

        //260802Cl 追加: 進捗通知を 1 か所へ集約 (設計書 §5.9-8。旧: 各所で bwSTEM.ReportProgress(percent, "Calculating ...") と
        //文字列を直接渡し、GUI が前方一致とチャネル番号のパースで復元していた)。ProgressPercentage と Fraction を
        //同じ値から作るので両者が食い違わない。ChannelCount は全ステージで載せる = GUI が Stage4 の配分を先に決められる
        void report(StemStage stage, double fraction, int chIndex = -1, IonizationChannelSpec? ch = null)
            => bwSTEM.ReportProgress((int)(1E6 * fraction),
                new StemProgressInfo(stage, fraction, stage == StemStage.EigenSolve ? reportString : null, chIndex, requests.Length, ch, ionData.Length > 0 && ionData[^1].Shape is CoherentPathShape)); // 261222Cl 変更: 仮のチャネルの有無も
        #endregion

        #region 260711Cl 追加 (全-slice tc 物化): slice 分割の前倒しと経路選択

        //261111Cl 追加 (codex2 第 40 回、作者の判断 2026-11-11): TDS・EDX の深さ方向の位相。
        //  スライスの振幅は各ビームの搬送波 exp(2πi n·(K0+g) z) を含むが、局所の吸収ポテンシャル U'(q+g_i−g_j) (3 次元の G) の z の位相 exp(2πi G_n z) を
        //  掛けていなかった。そのため HOLZ のビームが入ると q_n ≠ 0 の q の写しで ZOLZ どうしの強い組が振動せずに足され (N で収束しない)、
        //  晶帯軸から傾けた結晶では ZOLZ の g_n の搬送波の差でビームどうしの干渉の項が z で打ち消されていた (5 mrad で HAADF が数十 % 外れる)。
        //  既定: スライスの振幅から各ビームの搬送波を外し (共通の n·K0 は残す)、q ごとにスライスで exp(+2πi q_n z)·sinc(π q_n Δz) を掛け、
        //  スライスの中点で標本を取る (sinc はスライスの中の q の位相の積分。G_n の符号は getU の exp(+2πiG·r_a) と fillUq の共役の規約による)。
        //  環境変数 RECIPRO_STEM_TDS_ZPHASE=0 で旧式 (搬送波込み・q の位相なし・右端の和。比べ用)。弾性の像は出口の面の干渉なので変えない
        // var depthPhase = Environment.GetEnvironmentVariable("RECIPRO_STEM_TDS_ZPHASE") != "0"; // 261210Cl 変更前
        var depthPhase = StemDepthPhaseForTest ?? StemEnv("RECIPRO_STEM_TDS_ZPHASE") != "0"; // 261210Cl 変更: 試験は個体ごとに固定できる (StemDepthPhaseForTest) // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
        // var stemTdsNonLocal = Environment.GetEnvironmentVariable("RECIPRO_STEM_TDS_NONLOCAL") == "1";//261111Cl 追加 (研究用): TDS の検出器の核を非局所の形に (fillUq) // 261210Cl 変更前
        var stemTdsNonLocal = stemTdsKernel == StemTdsKernel.Midpoint; // 261210Cl 変更 (作者の判断 (3)): RunSTEM が受理のときに固定した核 (引数が無ければ同じ環境変数を読む)
        //261210Cl 追加 (作者の判断 12-10「周期則 48 点を既定に」、codex2 第 16 回 (d)): TDS の検出器の核の φ の求積 (既定 −48 = 48 点の周期則。正の値は Gauss–Legendre、20 は 12-10 までの既定)
        var stemTdsPhi = StemTdsPhiPointsForTest ?? (int.TryParse(StemEnv("RECIPRO_STEM_TDS_PHI"), out var tdsPhiEnv) && tdsPhiEnv != 0 ? tdsPhiEnv : -48); // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)

        //厚みを sliceThickness 程度で切り分ける (旧: 非弾性フェーズ冒頭で構築していたものを EVD 前へ移動。全-slice 物化経路では EVD 直後に使うため)
        var _thick = new double[Thicknesses!.Length][];
        var tStep = new double[Thicknesses.Length];
        for (int t = 0; t < Thicknesses.Length; t++)
        {
            var start = t == 0 ? 0 : Thicknesses[t - 1];
            var slices = Math.Max(1, (int)((Thicknesses[t] - start) / sliceThickness));
            tStep[t] = (Thicknesses[t] - start) / slices;
            // _thick[t] = [.. ValueEnumerable.Range(1, slices).Select(e => start + tStep[t] * e)]; // 261111Cl 変更前 (各スライスの右端)
            // _thick[t] = [.. ValueEnumerable.Range(1, slices).Select(e => start + tStep[t] * (depthPhase ? e - 0.5 : e))]; // 261111Cl 変更: 既定はスライスの中点 (中点則、codex2 第 40 回) // 261111Cl 変更前
            _thick[t] = [.. Enumerable.Range(1, slices).Select(e => start + tStep[t] * (depthPhase ? e - 0.5 : e))]; // 261111Cl 変更: 既定はスライスの中点 (中点則、codex2 第 40 回) // 261111Cl 変更: ZLinq を外したので標準 LINQ
        }
        var sliceTotal = 0;
        var sliceOffset = new int[Thicknesses.Length];
        for (int t = 0; t < Thicknesses.Length; t++) { sliceOffset[t] = sliceTotal; sliceTotal += _thick[t].Length; }

        // var useNativeSolver = solver == Solver.Eigen_Eigen && EigenEnabled; // 261118Cl 変更前
        var useNativeSolver = solver == Solver.Eigen_Eigen && stemEigenEnabled;//260711Cl 追加 (261118Cl: 入口で読んだ値): eigenMatrix の確保方法判定 (native 経路のみ pool 化。managed 経路は DMat が長さ一致を要求)
        // 261118Cl 追加 (codex2 第 7・8 回の順の 4): 新しい DLL なら全スライスの伝播と Eigen2 を検査つきの入口で解き、非成功・最終の振幅の NaN・±∞ は
        //   その方向で NumericFailureException で止める (managed の経路も最終の振幅の有限性を確かめる)。試験の旗は StemCheckFlagsForTest
        var stemChecked = useNativeSolver && NativeWrapper.NumericChecksAvailable;
        var stemCheckFlags = StemCheckFlagsForTest;
        var stemRegeneratedSliceHook = StemRegeneratedSliceHookForTest; // 261118Cl 追加 (試験専用、codex2 第 10 回)
        var depthResearchHook = StemDepthResearchHook; // 261210Cl 追加 (codex2 第 16 回 (a)): 可変の static なので実行の初めに一度だけ読む (作り直しの対称・まとめ・軌道の採否と最後の呼び出しで同じ値を使う)
        NumericFailureException StemFailed(NumericFailure f, Vector3DBase d, string what) =>
            new(f, $"STEM numeric failure at {AccVoltage:g6} kV, direction #{f.Direction} ({d.X:f5}, {d.Y:f5}, {d.Z:f5}): {what}{f}");
        void RequireFiniteStem(Complex[] a, int length, int direction, Vector3DBase d)
        {
            for (int r = 0; r < length; r++)
                if (!double.IsFinite(a[r].Real) || !double.IsFinite(a[r].Imaginary))
                    throw StemFailed(new NumericFailure(0, direction, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput, null, r / bLen), d, $"non-finite amplitude of beam #{r % bLen} at column #{r / bLen}; ");
        }
        NumericStage StageOf(NativeWrapper.NativeSolveStatus st) => NumericStages.OfCheckedPropagation(st).Failed; // 261118Cl 変更 (codex2 第 9 回): CBED と共有の写像 (入口・不明を分ける)

        //260711Cl 追加 (全-slice tc 物化, codex 協議の本命提案): EVD 直後に全 slice の透過係数を native GEMM 1回 (_CBEDSolver_Eigen) で
        //生成し、eVec/eVal/α を managed に保持しない。保持量は K_inside×N² (eVec) → S×K_all×N (tcSlice) となり、
        //S×K_all ≤ K_inside×N なら削減。非弾性フェーズの GenerateTC1B (slice×方向ごとの GEMV 再生成) も丸ごと不要になる。
        //環境変数 RECIPRO_STEM_ALLSLICE=0/1 で強制切替 (BetheBench A/B 検証用)。既定はメモリ見積で自動選択
        // var nativeHelpersEnabled = EigenEnabled; // 261118Cl 変更前
        var nativeHelpersEnabled = stemEigenEnabled;//260711Cl 追加 (261118Cl: 入口で読んだ値): 下流の native helper (GenerateTC1B/_STEM_InelasticQ/qEntry構築) 分岐も snapshot で統一 (mutable static の実行中変化対策。codex 指摘)
        var insideCount = 0;
        for (int i = 0; i < BeamDirections.Length; i++) if (inside(i)) insideCount++;
        var allSliceEnv = StemEnv("RECIPRO_STEM_ALLSLICE"); // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
        //261210Cl 移動 (作者の判断 12-10「予算内なら速い方」): useAllSliceTc・useUStream の決定と allThick・tcSlice の確保は、
        //  晶帯軸の対称と q の集合 (qList) を求めた後 (固有値の計算の直前、#region 経路の選択) へ移した (R と Q が要る)
        //260801Cl 追加: STEM-EDX (v0a) は全-slice 物化 + q-major streaming 経路限定 (設計書 §5.7-5)。
        //EVD より前に hard error で拒否する (Stage4 後の警告スキップは計算時間を浪費するため禁止。codex 16巡)。
        //旧経路 (MKL bLen≥500 / managed) fallback は v1 出荷ゲート。
        //260802Cl 修正: ionData は EDX 無しでも空配列 (RunSTEM が requests=[] から作る) なので
        //`is not null` だと EDX と無関係な通常 STEM まで巻き添えで落ちていた。
        //実際に踏める: 回折波 500 以上で Auto が MKL へ切替 / 全スライス物化の見送り / Eigen native 非搭載。
        //260802Cl 変更: slice-major 経路にも EDX を載せたので、残る制約は「native ヘルパが無い managed 経路」だけ。
        //if (ionData is not null && !useUStream)//260802Cl 変更前
        if (ionData is { Length: > 0 } && !nativeHelpersEnabled)
            throw new NotSupportedException(
                "STEM-EDX requires the native helpers (Crystallography.Native). The managed fallback path does not implement the ionization channel.");
        #endregion

        #region 固有値固有ベクトルの計算

        Complex[][] eVec = new Complex[BeamDirections.Length][], eVal = new Complex[BeamDirections.Length][], α = new Complex[BeamDirections.Length][];
        var k_vec = GC.AllocateUninitializedArray<Vector3DBase>(BeamDirections.Length);
        var kg_z = new double[BeamDirections.Length][];
        var kgzSlice = new double[BeamDirections.Length][];//261111Cl 追加: スライスの透過係数に掛ける搬送波 (既定は共通の n·K0 だけ、旧式は kg_z と同じ)
        // 261210Cl 追加 (作者の指示「高速化の道を」12-10、codex2 第 11 回 §2): 晶帯軸の対称 (従来の CBED の CbedLegacyUseSymmetry と同じ判定・同じ写し)。
        //  代表の方向だけ固有値の問題を解き、残りの方向は振幅を位相込みで写す (全スライスの経路では tc と tcSlice、固有ベクトルを持つ経路では tc・eVec・eVal・kg_z)。
        //  照合は実際に解くポテンシャル行列の全要素 (並進の位相込み)。方向ごとに V が変わる Tensor の吸収では使わない。
        //  非局所の吸収 (UseNonLocalAbsorption) は除外しない: STEM の伝播は常に局所の V (getPotentialMatrix(Beams)) を全方向で共有する (codex2 第 12 回 (A))
        (string Name, int[] DirMap, int[] BeamMap, (double, double, double) W, int[] K)[] symOps = [];
        int[]? symRepOf = null, symOpOf = null; // 方向 (BeamDirections の番号) → 代表の方向の番号 (代表は自分、円の外は −1) と、代表から写す操作の番号 (代表は −1)
        var stemSymmetryDetail = "";
        if (StemUseSymmetry && absorptionNodes == null)
        {
            var validToFull = Enumerable.Range(0, BeamDirections.Length).Where(inside).ToArray();
            var bIdx = new Dictionary<(int, int, int), int>(bLen); for (int b = 0; b < bLen; b++) bIdx[Beams[b].Index] = b;
            double vMax = 0; foreach (var z in potentialMatrix!) vMax = Math.Max(vMax, z.Magnitude);
            bool MatrixOk(int[] _, int[] bm, (double, double, double) w) // V_{Tg,Th} = exp(2πi(h_{Tg} − h_{Th})·w) V_{g,h} を全要素で (CBED と同じ)
            {
                var ph = Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * w.Item1 + k * w.Item2 + l * w.Item3))); }).ToArray();
                for (int col = 0; col < bLen; col++)
                    for (int row = 0; row < bLen; row++)
                        if ((potentialMatrix[bm[row] + bm[col] * bLen] - potentialMatrix[row + col * bLen] * ph[bm[row]] * Complex.Conjugate(ph[bm[col]])).Magnitude > 1e-9 * vMax) return false;
                return true;
            }
            symOps = CbedSymmetryOps(Beams.Select(b => b.Index).ToArray(), Beams.Select(b => b.Vec!.X).ToArray(), Beams.Select(b => b.Vec!.Y).ToArray(), Beams.Select(b => b.Vec!.Z).ToArray(),
                h => bIdx.TryGetValue(h, out var j) ? j : -1, (BaseRotation! * Crystal.MatrixInverseTransposed).Tuple, 25, validToFull.Select(i => BeamDirections[i]).ToList()!, Vector3DBase.Normarize(Surface), MatrixOk);
            if (symOps.Length > 0)
            {
                int nV = validToFull.Length;
                var repV = new int[nV]; var opV = new int[nV]; Array.Fill(repV, -1); Array.Fill(opV, -1);
                for (int v = 0; v < nV; v++) if (symOps.All(op => op.DirMap[v] >= v)) repV[v] = v; // 軌道の最小の番号の方向を代表に
                for (int v = 0; v < nV; v++)
                    if (repV[v] == v)
                        for (int k = 0; k < symOps.Length; k++) { int u = symOps[k].DirMap[v]; if (repV[u] < 0) { repV[u] = v; opV[u] = k; } }
                if (repV.Any(r => r < 0)) symOps = []; // 届かない方向があれば使わない (群として閉じていれば起きない)
                else
                {
                    symRepOf = new int[BeamDirections.Length]; symOpOf = new int[BeamDirections.Length]; Array.Fill(symRepOf, -1); Array.Fill(symOpOf, -1);
                    for (int v = 0; v < nV; v++) { symRepOf[validToFull[v]] = validToFull[repV[v]]; symOpOf[validToFull[v]] = opV[v]; }
                    stemSymmetryDetail = $"symmetry {string.Join(" ", symOps.Select(o => o.Name))}: {Enumerable.Range(0, nV).Count(v => repV[v] == v)} of {nV} directions solved";
                }
            }
        }
        //進捗状況報告用の各種定数を初期化
        int count = 0;
        // var tc = BeamDirections.AsParallel().WithDegreeOfParallelism(thread).Select((beamDirection, i) => // 261118Cl 変更前
        Complex[]?[] tc; // 261118Cl 変更: 数値の失敗を並列の包みから外すため try で囲む (字下げは変えない)
        // 261210Cl 追加: 解く方向 (円の中、対称を使うなら代表だけ) の一覧。旧は全方向の配列を並列の問い合わせへ渡したので、
        //  円の外 (すぐ返る) や写す方向が番号の範囲に偏ると、範囲ごとに分けたスレッドが遊んだ。k_vec は全方向で先に埋める
        for (int i = 0; i < BeamDirections.Length; i++) k_vec[i] = getVecK0(kvac, u0, BeamDirections[i]);
        var solveIdx = Enumerable.Range(0, BeamDirections.Length).Where(i => inside(i) && (symRepOf == null || symRepOf[i] == i)).ToArray();
        //261210Cl 移動 (作者の判断 12-10「予算内なら速い方」): ここから #region 経路の選択 の前までの k_xy・収差・絞り・検出器の関数・mat・qList は、
        //  経路の選択に Q (q の数) が要るので、固有値の計算の後から前へ移した。どれも固有値の結果に依らない (k_vec は上で全方向を埋めた)。中身は変えない
        var k_xy = k_vec.Select(e => e.ToPointD).ToArray();

        #region レンズ収差関数、収束絞り関数、検出器関数
        //レンズ収差関数 W
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), lambda2 = lambda * lambda;
        Complex Lenz(in PointD k, in PointD kq, in double defocus)
        {
            //大塚さんの資料「瀬戸先生・質問3への回答(瀬戸追記).docx」を参照
            double k2 = k.Length2, kq2 = kq.Length2;
            //球面収差の部分
            var tmp1 = -PiI * lambda * ((k2 - kq2) * defocus + cs * lambda2 * (k2 * k2 - kq2 * kq2) / 2);
            //色収差の部分
            var tmp2 = Math.PI * lambda * delta * (kq2 - k2);
            //tmp2 = -tmp2 * tmp2; // 261105Cl 変更前
            // 261105Cl 修正: ½ が抜けていた。delta は焦点ぶれの標準偏差 δ = Cc·σ_V/V (σ_V = ΔV_FWHM/2.355。GetHRTEMImage と ReciPro の
            //  FormImageSimulator.Delta と同じ δ)。焦点のずれ f が標準偏差 δ のガウス分布に従うとき、二つの部分波 (k と kq) の位相差
            //  exp(−iπλ f X) (X = k²−kq²、上の tmp1 の defocus の項) の平均は ⟨exp(−iπλ f X)⟩ = exp(−½(πλδX)²)。
            //  以前は exp(−(πλδX)²) で、δ を √2 倍したのと同じだった (200 kV・Cc 1.4 mm・ΔV 0.8 eV で、10/20/25 mrad の縁の包絡が
            //  0.915/0.242/0.031、正しくは 0.957/0.492/0.177)。HRTEM 側 (下の Quasi-coherent と TCC) は ½ が付いている。
            tmp2 = -tmp2 * tmp2 / 2; // 261105Cl
            return Exp(tmp1 + tmp2);
        }

        //収束絞り関数 A
        double conv = Math.Sin(convergenceAngle) / lambda, conv2 = conv * conv;
        bool A(in PointD k) => k.Length2 <= conv2;

        // 検出器関数 D
        double inner = Math.Sin(detAngleInner) / lambda, inner2 = inner * inner, outer = Math.Sin(detAngleOuter) / lambda, outer2 = outer * outer;
        //bool D(in PointD k) => k.Length2 >= inner2 && k.Length2 <= outer2; // 261209Cl 変更前: 両端を含む閉区間 (隣り合う環を足すと境界に乗ったビームを 2 度数えた)
        bool D(in PointD k) => k.Length2 >= inner2 && k.Length2 < outer2; // 261209Cl 変更 (Q2): 半開区間 [inner, outer) — 環を分けて足しても重複も欠けも無い

        #endregion

        //qList　計算対象のQを網羅 
        var mat = BaseRotation! * Crystal.MatrixInverseTransposed;
        //var qList = Beams.AsParallel().SelectMany(e1 => Beams.Select(e2 => (e1 - e2).Index)).Distinct() // 261124Cl 変更前: B² 個の対ごとに Beam と Vector3DBase を 1 個ずつ作って捨てていた (codex2 第 1 回 C1-25)
        // var qList = Beams.AsParallel().SelectMany(e1 => Beams.Select(e2 => (H: e1.H - e2.H, K: e1.K - e2.K, L: e1.L - e2.L))).Distinct() // 261124Cl 変更: 指数の差だけを作る (重複除去後の処理は同じ) // 261210Cl 変更前
        // 261222Cl 追加 (③): そろえた格子では、K と K+q がどちらも入射の方向 (収束の円の中の格子点) かを整数の座標で決める (q と −q で同じ組になる。浮動小数の円の判定は使わない)
        // 261222Cl 追加 (③): 組 (K, K+q) の重み (レンズの重み) と各点の重みは StemDirectionGrid が持つ (行列共有の方法と同じもの)。
        //  平行四辺形のセルを 64 本の線で切る求積 (LensFraction) は、六方の格子の 3 回・6 回の回転で値が変わり、写せる操作が減っていたので、ウィグナー・ザイツセルの厳密な面積に替えた (旧い式は 1 つ前の commit)
        double[]? latticeWeight = latticeGrid?.Weight;
        HashSet<(int, int)>? incidentPoints = latticeGrid == null ? null : [.. latticeGrid.Points.Where((_, i) => latticeWeight![i] > 0)]; // 261222Cl 変更: 重みが正の点
        (int I, int J) ShiftOf(Beam q) => latticeGrid!.Shift(q.Index) is var (u, v, _, _, _) ? (u, v) : throw new InvalidOperationException("STEM: q is not on the direction grid.");
        var qList = Beams.AsParallel().WithDegreeOfParallelism(thread).SelectMany(e1 => Beams.Select(e2 => (H: e1.H - e2.H, K: e1.K - e2.K, L: e1.L - e2.L))).Distinct() // 261124Cl 変更: 指数の差だけを作る (重複除去後の処理は同じ) //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            // .Select(e => new Beam(e, mat * e)).Where(e => k_xy.Any(e2 => A(e2) && A(e2 + e.Vec!.ToPointD))).OrderBy(e => e.Vec!.Length2).ToList(); // 261222Cl 変更前
            .Select(e => new Beam(e, mat * e)).Where(e => incidentPoints == null ? k_xy.Any(e2 => A(e2) && A(e2 + e.Vec!.ToPointD))
                : ShiftOf(e) is var (u, v) && incidentPoints.Any(p => incidentPoints.Contains((p.Item1 + u, p.Item2 + v)))) // 261222Cl 変更 (③)
            .OrderBy(e => e.Vec!.Length2).ToList();
        //261111Cl 追加 (研究用、既定 = 未設定): 環境変数 RECIPRO_STEM_QNMAX (nm⁻¹) を指定すると、q の集合をビームの差によらず、
        //  「K と K+q がともに収束絞りの中にある方向がある、|q_n| ≤ 指定値の格子のベクトル全部」にする
        //  (q の打ち切りと伝播の N を分けて収束を見る、codex2 第 41 回)。ビームの差に無い q は弾性の項を持たない
        if (double.TryParse(StemEnv("RECIPRO_STEM_QNMAX"), System.Globalization.NumberStyles.Float, // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            System.Globalization.CultureInfo.InvariantCulture, out var qnMaxResearch))
        {
            double qrMax = Math.Sqrt(4 * conv2 * 1.21 + qnMaxResearch * qnMaxResearch);
            int hqM = (int)Math.Ceiling(qrMax * Crystal.A), kqM = (int)Math.Ceiling(qrMax * Crystal.B), lqM = (int)Math.Ceiling(qrMax * Crystal.C);
            var qAll = new List<Beam>();
            for (int hq = -hqM; hq <= hqM; hq++)
                for (int kq = -kqM; kq <= kqM; kq++)
                    for (int lq = -lqM; lq <= lqM; lq++)
                    {
                        var qv = mat * (hq, kq, lq);
                        if (Math.Abs(Surface * qv) > qnMaxResearch + 1e-9) continue;
                        var qp = qv.ToPointD;
                        if (k_xy.Any(e2 => A(e2) && A(e2 + qp))) qAll.Add(new Beam((hq, kq, lq), qv));
                    }
            qList = [.. qAll.OrderBy(q => q.Vec!.Length2)];
            Console.Error.WriteLine($"[STEM QNMAX {qnMaxResearch}] q {qList.Count} (|q_n| > 1e-9: {qList.Count(q => Math.Abs(Surface * q.Vec!) > 1e-9)}), beams {Beams.Length}");
        }

        //261210Cl 移動 (作者の指示「高速化の道を」12-10、丸めの範囲で同じ手 ②): tcPArray と list (入射の方向 k ごとの q のエントリ = K+q の 4 近傍・比・レンズ関数) は
        //  幾何 (k_xy・qList・絞り A・レンズ関数・方向の格子) だけで決まるので、固有値の計算の後から前へ移し、使う方向だけを解く (下の needDir)。
        //  旧は固有値の後で「tc が null でない」方向を有効とした (tcPArray と flag) が、tc が null になるのは円の外 (inside が偽) と取り消しだけ
        //  (数値の失敗は例外で抜ける) なので、円の中かどうかで同じ集合になる。中身 (近傍・比・レンズ関数) は変えない
        //絞りの中の入射方向 (そろえた格子ではレンズの重みが正の方向) の番号 tcPArray と、それを並列に回す問い合わせ tcP (261230Cl 訂正)
        // var tcPArray = Enumerable.Range(0, BeamDirections.Length).Where(i => inside(i) && A(k_xy[i])).ToArray(); // 261222Cl 変更前
        var tcPArray = Enumerable.Range(0, BeamDirections.Length).Where(i => latticeGrid != null ? latticeWeight![i] > 0 : inside(i) && A(k_xy[i])).ToArray(); // 261222Cl 変更 (③): そろえた格子は格子の判定 (q の組と同じ)
        var tcP = tcPArray.AsParallel().WithDegreeOfParallelism(thread);

        #region listを計算
        var list = new List<(int qIndex, int[] N, double[] R, Complex[] Lenz)>[BeamDirections.Length];
        //有効なディスクを判定するフラグ (261210Cl 変更: 円の中。旧の tc が null でない方向と同じ)
        var flag = Enumerable.Range(0, BeamDirections.Length).Select(i => inside(i)).ToArray();
        //最大のK値(計算したK0ベクトルの中で最もXY成分が大きいもの)を求める。収束角ではないことに注意(5%大きい)。
        var maxK = k_xy.Max(e => e.X);
        double coeff1 = radiusPix - 0.5, coeff2 = (radiusPix - 0.5) / maxK, coeff3 = (uint)(diameterPix - 1);
        // double actualStep = 1.0 / (coeff2 * kvac); // 261221Ch 追加: 残差検査と実行記録に同じ方向余弦の差を渡す。 // 261222Cl 変更前
        double actualStep = latticeGrid?.EffectiveStep ?? 1.0 / (coeff2 * kvac); // 261222Cl 変更 (③): そろえた格子は基底に沿った間隔の大きい方
        var qShift = latticeGrid == null ? null : qList.Select(ShiftOf).ToArray(); // 261222Cl 追加 (③): q の格子の座標での移動
        // 261220Cl 追加 (codex2 a34 A-10): 方向と q の組の表は、方向の数 × 収束の円の面積 / 逆格子の面積 に比例する。作る前に大きさを見積もり (2 つの円の重なり)、空きメモリを超えるときは断る
        // (以前は、細かい角度の刻みで作っている途中にメモリが尽きた)。1 つの組 = 添字 4 個・比 4 個・焦点ごとのレンズ関数と、その配列の見出し
        {
            double radius = tcPArray.Max(i => k_xy[i].Length), pairs = tcPArray.Length * qList.Sum(q => q.Vec!.ToPointD.Length / (2 * radius) is var x && x < 1 ? 2 / Math.PI * (Math.Acos(x) - x * Math.Sqrt(1 - x * x)) : 0);
            double need = pairs * (176 + 16.0 * dLen), free = PhysicalMemory().free;
            if (need > 0.9 * free)
                throw new InsufficientMemoryException(FormattableString.Invariant($"Not enough memory: with {tcPArray.Length} incident directions, the per-direction STEM calculation needs about {need / 1e9:f1} GB for its interpolation table ({free / 1e9:f1} GB is free). Use a coarser angular resolution."));
        }
        tcP.ForAll(kIndex =>
        {
            list[kIndex] = [];
            if (latticeGrid != null) // 261222Cl 追加 (③): K+q は格子点そのもの (1 点に重み 1。使う側は 4 点を読むので、残りの 3 つは同じ点に重み 0)。
            {                        //  レンズ関数は両端の方向の k で作る (逆の組では引数が入れ替わるだけなので、ちょうど複素共役になる)
                var (pi, pj) = latticeGrid.Points[kIndex];
                for (int qIndex = 0; qIndex < qList.Count; qIndex++)
                {
                    int n = latticeGrid.IndexOf(pi + qShift![qIndex].I, pj + qShift[qIndex].J);
                    if (n < 0 || !(latticeWeight![n] > 0)) continue;
                    // 261222Cl 追加: 格子の座標の移動と q の投影が同じ点を指すか (向きや基底の取り違えを黙って通さない)。k_xy は 1/λ × 方向の面内の成分で、格子点は λ K の方向なので丸めの範囲で一致する
                    var kq = k_xy[kIndex] + qList[qIndex].Vec!.ToPointD;
                    if ((kq - k_xy[n]).Length > 1e-9 * (1 + kq.Length))
                        throw new InvalidOperationException(FormattableString.Invariant($"STEM: K+q {qList[qIndex].Index} does not fall on the direction grid ({(kq - k_xy[n]).Length:g3} nm^-1 off)."));
                    double pairWeight = latticeGrid.PairWeight(kIndex, n); // 261222Cl 追加: 組の重み
                    if (!(pairWeight > 0)) continue;
                    list[kIndex].Add((qIndex, [n, n, n, n], [pairWeight, 0, 0, 0], [.. defocusses.Select(d => Lenz(k_xy[kIndex], k_xy[n], d))]));
                }
                return;
            }
            foreach (var (qIndex, KQ) in qList.Select((b, i) => (m: i, KQ: k_xy[kIndex] + b.Vec!.ToPointD)).Where(e => A(e.KQ)))
            {
                double dX = Math.FusedMultiplyAdd(KQ.X, coeff2, coeff1), dY = Math.FusedMultiplyAdd(-KQ.Y, coeff2, coeff1);//K+Q の X,Y座標(実数)
                int x = (int)(Math.Floor(dX)), y = (int)(Math.Floor(dY));//左上近接のX,Y座標(整数)
                int n0 = y * diameterPix + x, n1 = n0 + 1, n2 = n0 + diameterPix, n3 = n2 + 1;//それぞれのインデックス
                if ((uint)x < coeff3 && (uint)y < coeff3 && flag[n0] && flag[n1] && flag[n2] && flag[n3])//4つのインデックスが範囲内であることを判定
                {
                    double xx = dX - x, yy = dY - y;
                    var r = new double[]
                    {
                        Math.FusedMultiplyAdd(-xx, 1 - yy, 1 - yy),
                        Math.FusedMultiplyAdd(-xx, yy, xx),
                        Math.FusedMultiplyAdd(-xx, yy, yy),
                        xx * yy
                    };//比率を計算
                    var lenz = defocusses.Select(d => Lenz(k_xy[kIndex], KQ, d)).ToArray();
                    list[kIndex].Add((qIndex, new int[] { n0, n1, n2, n3 }, r, lenz));
                }
            }
        });
        #endregion

        //261210Cl 追加 (作者の指示「高速化の道を」12-10、丸めの範囲で同じ手 ②): 像が読む方向 = 絞りの中の k (tcPArray) と、エントリの 4 近傍 (K+q の補間) の和。
        //  それ以外の円の中の方向 (絞りの外の縁で、どの K+q の近傍にもならない方向) は弾性・TDS・EDX のどこでも読まれないので、固有値の問題を解かない。
        //  対称を使うときは、使う方向の代表を解く (代表そのものが使わない方向でも、写した先が使うなら解く)。使わない方向の tc は null のまま、
        //  全スライスの経路では tcSlice のその列は書かず、どこからも読まない。深さの検算の口は全方向の固有ベクトルを渡すので、そのときは全部を解く
        bool[]? needDir = null; int stemSkippedDirections = 0;
        if (StemSkipUnusedDirectionsForTest && depthResearchHook == null && StemEnv("RECIPRO_STEM_SKIP_UNUSED") != "0") // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
        {
            needDir = new bool[BeamDirections.Length];
            foreach (var k in tcPArray)
            {
                needDir[k] = true;
                foreach (var (_, n, _, _) in list[k]) foreach (var j in n) needDir[j] = true;
            }
            var repNeed = needDir;
            if (symRepOf != null) { repNeed = new bool[BeamDirections.Length]; for (int i = 0; i < BeamDirections.Length; i++) if (needDir[i]) repNeed[symRepOf[i]] = true; }
            var solveAllCount = solveIdx.Length;
            solveIdx = [.. solveIdx.Where(i => repNeed[i])];
            stemSkippedDirections = solveAllCount - solveIdx.Length;
            if (StemEnv("RECIPRO_STEM_TDS_LOG") == "1") // 研究用 (BetheBench の記録) // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
                Console.Error.WriteLine($"[STEM EVD] solved {solveIdx.Length} of {solveAllCount} directions (skipped {stemSkippedDirections} unused)");
        }

        #region 経路の選択 (261210Cl 移動・変更)
        //260711Cl の全スライスの経路の説明は上の「全-slice tc 物化」のコメント
        // var useAllSliceTc = useNativeSolver && allSliceEnv != "0" &&
        //     (allSliceEnv == "1" || (long)sliceTotal * BeamDirections.Length <= (long)insideCount * bLen); //261210Cl 変更前
        // var useAllSliceTc = useNativeSolver && (StemAllSliceForTest ?? (allSliceEnv != "0" &&
        // (allSliceEnv == "1" || (long)sliceTotal * BeamDirections.Length <= (long)insideCount * bLen))); //261210Cl 変更: 試験は個体ごとに固定できる (StemAllSliceForTest) // 261210Cl 変更前 (2)
        //261210Cl 変更 (作者の判断 12-10「予算内なら速い方」、codex2 第 16 回 (b)): 全スライスの経路 (q-major) は実測でいつも速い
        //  (Si [001] の N80 で 1.6 倍、N300 の両側で 1.04 倍) が、全スライス・全方向の透過係数 16·S·K·N バイトを持つ。slice-major は固有ベクトル 16·R·N²
        //  (R = 作り直しの対称を使えば代表の数、使えなければ円の中の方向の数) と全 q の検出核 16·(1+C)·Q·N² (C = EDX のチャネル数) を持つ。
        //  q-major の見積もりが速い経路の予算 (物理メモリの 1/4 と、今の空き − 予備 (2 GiB と 15 % の大きい方) の小さい方) に収まれば q-major、
        //  収まらなければ見積もりの小さい方。どちらにも掛かる分 (出口の tc・像・qEntry・固有値の計算の作業域) は比べない。
        //  以前の規則 S·K ≤ K_inside·N は、固有ベクトルと全スライスの透過係数だけを比べていた (作り直しの対称と検出核より前)。
        //  RECIPRO_STEM_ALLSLICE=0/1 と試験の StemAllSliceForTest は従来どおり優先する
        long nB = bLen, nB2 = nB * nB, nWorker = thread;
        long nRep = depthResearchHook == null ? solveIdx.Length : insideCount, nCh = ionData?.Length ?? 0;
        long estAllSlice = 16 * ((long)sliceTotal * BeamDirections.Length * nB + 2 * nWorker * nB2)
            + (StemEnv("RECIPRO_STEM_USTREAM") == "0" ? 16 * (1 + nCh) * qList.Count * nB2 : 0); // 261220Cl 追加 (codex2 a46): 研究の切り替えで、検出核をまとめて持つとき
        long estSliceMajor = 16 * (nRep * nB2 + (1 + nCh) * qList.Count * nB2 + BeamDirections.Length * nB + nWorker * nB2);
        var (memTotal, memFree) = StemPhysicalMemoryForTest?.Invoke() ?? PhysicalMemory(); // 261220Cl 変更: 旧 PhysicalMemory()
        long memReserve = Math.Max(2L << 30, (long)(0.15 * memTotal)), fastBudget = Math.Min(memTotal / 4, memFree - memReserve);
        var useAllSliceTc = useNativeSolver && (StemAllSliceForTest ?? (allSliceEnv != "0" &&
            (allSliceEnv == "1" || estAllSlice <= fastBudget || estAllSlice <= estSliceMajor)))
            && (long)BeamDirections.Length * bLen <= Array.MaxLength; // 261220Cl 追加 (codex2 a34 A-10): この経路は全方向 × 全ビームの配列を使う。1 つの配列に入らない大きさなら、方向ごとに持つ経路へ
        // 261220Cl 変更 (codex2 a43 #3): 実際に選んだ経路の見積もりで断る (以前は 2 つの経路の小さいほうを見ていたので、配列の長さの制限や解き方で大きいほうを選んだときに通っていた)
        // if ((useAllSliceTc ? estAllSlice : estSliceMajor) is var estPath && estPath > memTotal) // 261220Cl 変更前: 空きが足りないと、ディスクへの退避で事実上終わらない計算を始めていた (codex2 a46 #3)
        if ((useAllSliceTc ? estAllSlice : estSliceMajor) is var estPath && estPath > memFree)
            throw new InsufficientMemoryException(FormattableString.Invariant($"Not enough memory: the per-direction STEM calculation needs about {estPath / 1e9:f1} GB with {BeamDirections.Length} incident directions and {bLen} beams ({memFree / 1e9:f1} GB is free). Close other programs, or use a coarser angular resolution or fewer beams."));
        // 260711Cl 追加 (説明は下の allThick の前) // 261212Cl 移動 (束 S1.4): 経路の説明の文にも使う
        var useUStream = useAllSliceTc && StemEnv("RECIPRO_STEM_USTREAM") != "0"; // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
        // var stemPathDetail = (useAllSliceTc ? "all-slice (q-major)" : "slice-major") + ": " + (... // 261212Cl 変更前 (RECIPRO_STEM_USTREAM=0 でも q-major と書いた)
        var stemPathDetail = (useUStream ? "all-slice (q-major)" : useAllSliceTc ? "all-slice (slice-major)" : "slice-major") + ": " + (!useNativeSolver ? "managed solver"
            : StemAllSliceForTest != null ? "fixed by test" : allSliceEnv is "0" or "1" ? $"RECIPRO_STEM_ALLSLICE={allSliceEnv}"
            : $"estimate {estAllSlice / 1e6:f0} MB all-slice, {estSliceMajor / 1e6:f0} MB slice-major; budget {fastBudget / 1e9:f1} GB (total {memTotal / 1e9:f1}, free {memFree / 1e9:f1}, reserve {memReserve / 1e9:f1})");
        //260711Cl 追加 (Phase4 q-major U streaming, codex 設計): U[Q×N²] を全 q 分保持せず、q ごとに Uq[N²] を rent して
        //全 segment×slice を処理してから返す (保持量 Q×N² → 同時 worker 数×N²)。全-slice 物化 (tcSlice) が前提。
        //slice の加算順・segment 累積順は旧経路と同一なので q ごとに数値等価。RECIPRO_STEM_USTREAM=0 で旧経路 (一括 U 構築) へ強制 (useUStream)
        double[]? allThick = null;   //ユーザー厚み (先頭 tLen 列, 弾性用) + 全 slice 厚み (非弾性用)
        Complex[][]? tcSlice = null; //tcSlice[s][kIndex*bLen+g]: slice s における全方向の透過係数 (column-major N×K_all, 有効列のみ書き込み)
        if (useAllSliceTc)
        {
            allThick = new double[tLen + sliceTotal];
            thicknesses.CopyTo(allThick, 0);
            for (int t = 0; t < Thicknesses.Length; t++)
                _thick[t].CopyTo(allThick, tLen + sliceOffset[t]);
            tcSlice = new Complex[sliceTotal][];
            for (int s = 0; s < sliceTotal; s++)
                tcSlice[s] = GC.AllocateUninitializedArray<Complex>(BeamDirections.Length * bLen);//無効列 (円外方向) は書き込まれないが読まれもしない (list 構築時に flag で除外済み)
        }
        #endregion

        try {
        // tc = BeamDirections.AsParallel().WithDegreeOfParallelism(thread).Select((beamDirection, i) => // 261210Cl 変更前
        tc = new Complex[BeamDirections.Length][]; // 261210Cl 変更: 本体は下の局所関数 solveDirection。負荷を分けながら solveIdx だけを回す
        double stemPdisc = double.TryParse(StemEnv("RECIPRO_STEM_PDISC")?.TrimEnd('z'), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var pdv) ? pdv : 0; // 261219Cl 追加 (研究)
        bool stemPdiscZolz = StemEnv("RECIPRO_STEM_PDISC")?.EndsWith('z') == true; // 261219Cl 追加 (研究): 末尾 z = HOLZ のビームも円の外として切り離す (投影の 2 次元の問題)
        Complex[]? solveDirection(Vector3DBase beamDirection, int i) // 261210Cl 変更 (本体と字下げは旧のラムダのまま)
        {
            var vecK0 = getVecK0(kvac, u0, beamDirection);
            k_vec[i] = vecK0;

            // if (Interlocked.Increment(ref count) % 10 == 0) report(StemStage.EigenSolve, (double)count / BeamDirections.Length);//進捗状況を報告 //260802Cl 型付き進捗へ // 261210Cl 変更前
            if (Interlocked.Increment(ref count) % 10 == 0) report(StemStage.EigenSolve, (double)count / solveIdx.Length);//進捗状況を報告 //260802Cl 型付き進捗へ // 261210Cl 変更: 解く方向の数で割る
            if (bwSTEM.CancellationPending) { e.Cancel = true; return null; }

            if (!inside(i)) return null;

            //var eigenMatrix = GC.AllocateUninitializedArray<Complex>(bLen * bLen);// Shared.Rent(bLen * bLen); //260711Cl 変更前: 方向ごとに新規確保 (累積 K×N²×16B の GC 圧。CBED は Pool、EBSD は ThreadLocal なのに STEM だけ野放しだった)
            var eigenMatrix = useNativeSolver ? Shared.Rent(bLen * bLen) : GC.AllocateUninitializedArray<Complex>(bLen * bLen);//260711Cl 変更: native 経路は ArrayPool 化 (getEigenMatrix は全要素書き込み・CBEDSolver2 は dim=psi0.Length 参照なので余長 rent 配列でも安全)
            var beams = ArrayPool<Beam>.Shared.Rent(bLen);
            try
            {
                reset_gVectors(bLen, Beams, BaseRotation!, vecK0, ref beams);
                // getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix); // 261207Cl 変更前
                if (absorptionNodes == null)
                    getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix);
                else
                {   // 261207Cl 追加 (B1 の STEM): この方向の内部入射方向で、節点の表から吸収を補間した V
                    var v = directionPotential!.Value!;
                    absorptionNodes.Fill(toCrystalDir! * vecK0, v);
                    getEigenMatrix(bLen, beams, ref eigenMatrix, v);
                }
                if (stemPdisc > 0) // 261219Cl 追加 (研究、RECIPRO_STEM_PDISC = p の円の半径 nm⁻¹): 共通の基底のうち |K⊥ + g⊥| が円の外のビームを、円の中のビームから切り離す
                {   //  (円の外は直進のビームとつながらないので振幅 0)。K と K+q (q は格子の差) が同じ p の集合を同じ行列で解くことになり、打ち切りが方向でずれない
                    var inDisc = new bool[bLen];
                    for (int g = 0; g < bLen; g++) { double px = vecK0.X + beams[g].Vec!.X, py = vecK0.Y + beams[g].Vec!.Y; inDisc[g] = px * px + py * py <= stemPdisc * stemPdisc && !(stemPdiscZolz && Math.Abs(beams[g].Vec!.Z) > 1e-9); }
                    if (!inDisc[0]) throw new InvalidOperationException("RECIPRO_STEM_PDISC: the incident beam is outside the disc.");
                    for (int c = 0; c < bLen; c++)
                        for (int r = 0; r < bLen; r++)
                            if (inDisc[r] != inDisc[c]) eigenMatrix[r + c * bLen] = 0;
                }

                //ポテンシャル行列の固有値、固有ベクトルを取得し、resultに格納
                Complex[] result;
                #region 各ソルバーによる計算
                //260711Cl 追加 (全-slice 物化): _CBEDSolver_Eigen は EVD → V·diag(α) → 全厚み列を GEMM 1回で返し、
                //V/λ/α を managed へ出さない (EigenFuncs.cpp:347)。eVec の全方向保持と後段の GenerateTC1B 再生成が消滅する
                if (useAllSliceTc)
                {
                    // var tgAll = NativeWrapper.CBEDSolver_Eigen(eigenMatrix, psi0, allThick);//[bLen × (tLen+sliceTotal)] column-major // 261118Cl 変更前
                    Complex[] tgAll;
                    if (stemChecked) // 261118Cl 変更 (codex2 第 8 回): 検査つき (全スライスの列まで)
                    {
                        tgAll = new Complex[bLen * allThick!.Length];
                        var st = NativeWrapper.CBEDSolver_EigenChecked(bLen, eigenMatrix, psi0, allThick, tgAll, stemCheckFlags);
                        if (st != NativeWrapper.NativeSolveStatus.Ok) throw StemFailed(new NumericFailure(0, i, StageOf(st), st), beamDirection, "");
                    }
                    else
                        tgAll = NativeWrapper.CBEDSolver_Eigen(eigenMatrix, psi0, allThick!);//[bLen × (tLen+sliceTotal)] column-major
                    if (bwSTEM.CancellationPending) { e.Cancel = true; return null; }//260711Cl 追加: EVD 直後にも確認 (キャンセル後の位相補正+scatter を省く。codex 指摘)
                    var _kgzA = new double[bLen];
                    for (int g = 0; g < bLen; g++)
                        _kgzA[g] = beams[g].P / 2;
                    //kg_z[i] = _kgzA;//260711Cl 全-slice 経路では下流 (GenerateTC1B/非Eigen再生成) が走らないため保持不要 (codex 指摘)
                    //位相補正 exp(2πi·kg_z·t)。旧経路では弾性 tc はラムダ末尾、slice 分は GenerateTC1B 内で適用していたのと同じ式
                    var kz0 = Surface * vecK0;//261111Cl 追加: 共通の搬送波 n·K0 (= P_000/2)
                    for (int c = 0; c < allThick!.Length; c++)
                    {
                        var th = allThick[c];
                        for (int g = 0; g < bLen; g++)
                            // tgAll[c * bLen + g] *= Exp(TwoPiI * _kgzA[g] * th); // 261111Cl 変更前
                            tgAll[c * bLen + g] *= Exp(TwoPiI * (depthPhase && c >= tLen ? kz0 : _kgzA[g]) * th); // 261111Cl 変更: スライスの列は各ビームの搬送波を外す (弾性の列はそのまま)
                    }
                    RequireFiniteStem(tgAll, bLen * allThick.Length, i, beamDirection); // 261118Cl 追加 (codex2 第 9 回で搬送波の位相の後へ): 使う直前の全列
                    //slice 列を共有バッファへ scatter (方向 i が自分の列を専有するため lock 不要)
                    for (int s = 0; s < sliceTotal; s++)
                        Array.Copy(tgAll, (tLen + s) * bLen, tcSlice![s], i * bLen, bLen);
                    //先頭 tLen 列 (ユーザー厚み) は弾性散乱用の tc として返す。eVal/eVec/α[i] は null のまま
                    return tgAll[..(tLen * bLen)];
                }
                //Eigen＿Eigenの場合
                //if (solver == Solver.Eigen_Eigen && EigenEnabled) //260711Cl 変更前: mutable static の EigenEnabled を再読していた (実行中に変化すると pool 余長配列が managed DMat に渡り得る。codex レビュー指摘)
                // if (useNativeSolver) // 261118Cl 変更前
                //     (eVal[i], eVec[i], α[i], result) = NativeWrapper.CBEDSolver2(eigenMatrix, psi0, thicknesses);
                if (stemChecked) // 261118Cl 変更 (codex2 第 8 回): 検査つきの Eigen2 (λ・V・α・Tg)
                {
                    eVal[i] = new Complex[bLen]; eVec[i] = new Complex[bLen * bLen]; α[i] = new Complex[bLen]; result = new Complex[bLen * tLen];
                    var st = NativeWrapper.CBEDSolver_Eigen2Checked(bLen, eigenMatrix, psi0, thicknesses, eVal[i], eVec[i], α[i], result, stemCheckFlags);
                    if (st != NativeWrapper.NativeSolveStatus.Ok) throw StemFailed(new NumericFailure(0, i, StageOf(st), st), beamDirection, "");
                }
                else if (useNativeSolver)
                    (eVal[i], eVec[i], α[i], result) = NativeWrapper.CBEDSolver2(eigenMatrix, psi0, thicknesses);
                //Eigen_MKL あるいは Eigen_Managedの場合    
                else
                {
                    var evd = new DMat(bLen, bLen, eigenMatrix).Evd(Symmetricity.Asymmetric);
                    (eVal[i], eVec[i]) = ((evd.EigenValues as DVec)!.Values, (evd.EigenVectors as DMat)!.Values);
                    α[i] = ((DVec)(evd.EigenVectors as DMat)!.LU().Solve(new DVec(psi0))).Values;// NativeWrapper.PartialPivLuSolve(bLen, eVectors[i], psi0);
                    var tg = new DMat(bLen, tLen);
                    for (int t = 0; t < tLen; t++)
                    {
                        var gammmaAlpha = new DVec([.. eVal[i].Select((ev, g) => Exp(TwoPiI * ev * thicknesses[t]) * α[i][g])]);//ガンマの対称行列×アルファを作成
                        tg.SetColumn(t, evd.EigenVectors * gammmaAlpha);//深さtにおけるψを求める
                    }
                    result = tg.Values;
                }
                #endregion

                //kg_z[i] = [.. beams.Where(e => e is not null).Select(e => e.P / 2)];//260711Cl 変更前: pool 配列の全長を走査するため、余長部分に stale な Beam が残ると余分な要素を拾っていた (後段は先頭 bLen しか使わないため数値影響はないが脆い。codex レビュー指摘)
                var _kgz = new double[bLen];//260711Cl 変更: 先頭 bLen だけを直接埋める
                for (int g = 0; g < bLen; g++)
                    _kgz[g] = beams[g].P / 2;
                kg_z[i] = _kgz;
                kgzSlice[i] = depthPhase ? Enumerable.Repeat(Surface * vecK0, bLen).ToArray() : _kgz;//261111Cl 追加

                //260711Cl 追加: EVD 直後 (eVec がキャッシュに温存されているうち) に α を畳み込む。
                //旧: 非弾性フェーズ冒頭の Parallel.For で全方向の eVec (大 N では GB 級) を cold sweep していた (該当箇所は 260711Cl でコメントアウト)
                for (int col = 0; col < bLen; col++)
                {
                    var _a = α[i][col];
                    for (int row = 0; row < bLen; row++)
                        eVec[i][col * bLen + row] *= _a;
                }

                //位相を考慮して、return
                //260711Cl 変更前: Tg (flat) を厚みごとの jagged 配列へコピーしていた (方向×厚み 個の配列確保 + 全要素コピー)
                //var _tc = thicknesses.Select((thickness, t) => new Complex[bLen]).ToArray();
                //for (int t = 0; t < tLen; t++)
                //    for (int g = 0; g < bLen; g++)
                //        _tc[t][g] = result[t * bLen + g] * Exp(TwoPiI * kg_z[i][g] * thicknesses[t]);
                //return _tc;
                //260711Cl 変更: flat のまま in-place で位相補正して返す (値・丸めは同一。以降 tc[k] は [t*bLen+g] で添字アクセス)
                for (int t = 0; t < tLen; t++)
                    for (int g = 0; g < bLen; g++)
                        result[t * bLen + g] *= Exp(TwoPiI * kg_z[i][g] * thicknesses[t]);
                // 261118Cl 追加 (codex2 第 8・9 回): 使う直前の値の有限性 (出射面の位相の後の弾性の振幅と、後でスライスの振幅を作り直す V·diag(α))
                RequireFiniteStem(result, bLen * tLen, i, beamDirection);
                RequireFiniteStem(eVec[i], bLen * bLen, i, beamDirection);
                return result;
            }
            finally { ArrayPool<Beam>.Shared.Return(beams); if (useNativeSolver) Shared.Return(eigenMatrix); }//260711Cl eigenMatrix の Pool 返却を追加

        // }).ToArray(); // 261210Cl 変更前
        } // 261210Cl 変更: 局所関数 solveDirection の終わり
        // 261210Cl 追加 (codex2 第 12 回 (A)): 段の始まりを知らせる (代表が 10 方向に満たないと「10 方向ごと」の知らせが 1 度も出ず、段の時間が測れない)
        report(StemStage.EigenSolve, 0);
        Partitioner.Create(solveIdx, true).AsParallel().WithDegreeOfParallelism(thread).ForAll(i => tc[i] = solveDirection(BeamDirections[i]!, i)); // 261210Cl 追加: 負荷を分けて解く (各方向は自分の要素だけ書く)
        }
        catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException))
        {
            // 261118Cl 追加: 数値の失敗は包みを外して渡す (複数の方向が同時に失敗したら順序の最初)
            var first = ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a);
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(first);
            throw;
        }
        finally { directionPotential?.Dispose(); } // 261207Cl 追加 (codex2 第 48 回): 方向ごとの V は伝播の後に要らない (取消・例外でも後始末する)
        // 261210Cl 追加 (codex2 第 12 回 (A)): 取り消しはここで確定して戻る (代表を解き終えた直後に来ると、どの方向もそれを見ずに終わり、写さない不完全な tc のまま次の段へ進んでいた)
        if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
        // 261210Cl 追加 (codex2 第 11 回 §2): 代表でない方向へ写す。ψ_{Tg}(Td) = ψ_g(d) exp(+2πi h_{Tg}·w) (CBED と同じ規約)。
        //  出射面の位相 exp(2πi P_g t/2) とスライスの搬送波 n·K0 は T で変わらない (T は法線とビームの幾何を正確に移す) ので、位相を掛けた後の値をそのまま写してよい。
        //  V·diag(α) (eVec) も行に同じ位相が掛かり、固有値と α は同じ。代表が失敗で null なら写した先も null (下流は null の方向を使わない)
        //261210Cl 追加 (作者の指示「高速化の道を」12-10): スライスを作り直す経路 (slice-major、画面の既定の N80) でも、作り直しは代表の方向だけにして、
        //  残りは全スライスの経路 (tcSlice の写し) と同じ式 TC_{Tk}(Tg) = TC_k(g)·ph[Tg] で写す (下の区分求積の symRegenMap)。スライスの搬送波は法線の成分
        //  n·K0 (T で変わらない) か各ビームの kg_z を BeamMap で並べたもの (旧式) なので、写した方向を作り直した値と丸めの範囲で同じ。
        //  そのときは代表でない方向の固有ベクトル (方向ごとに N²) を写して持たない (画面の既定でメモリが約 1/8)。深さの検算の口があるときは従来どおり全方向
        var symRegen = !useAllSliceTc && symRepOf != null && depthResearchHook == null;
        Complex[][]? symBeamPh = null; // 操作ごとの ph[b] = exp(2πi h_b·w)
        if (symRepOf != null)
        {
            var oPh = symOps.Select(op => Beams.Select(b => { var (h, k, l) = b.Index; return Exp(new Complex(0, 2 * Math.PI * (h * op.W.Item1 + k * op.W.Item2 + l * op.W.Item3))); }).ToArray()).ToArray();
            symBeamPh = oPh; //261210Cl 追加
            Parallel.For(0, BeamDirections.Length, new ParallelOptions { MaxDegreeOfParallelism = thread }, i =>
            {
                int r = symRepOf[i], op = symOpOf![i];
                // if (r < 0 || r == i || tc[r] == null) return; //261210Cl 変更前
                if (r < 0 || r == i || tc[r] == null || (needDir != null && !needDir[i])) return; //261210Cl 変更 (②): 使わない方向へは写さない
                var bm = symOps[op].BeamMap; var ph = oPh[op];
                var src = tc[r]!; var dst = new Complex[src.Length];
                for (int t = 0; t < tLen; t++) for (int b = 0; b < bLen; b++) dst[t * bLen + bm[b]] = src[t * bLen + b] * ph[bm[b]];
                if (useAllSliceTc)
                    for (int s = 0; s < sliceTotal; s++)
                    {
                        var col = tcSlice![s]; // 方向 i は自分の列 (i·bLen から bLen 個) だけを書き、代表 r の列は読むだけ
                        for (int b = 0; b < bLen; b++) col[i * bLen + bm[b]] = col[r * bLen + b] * ph[bm[b]];
                    }
                // else //261210Cl 変更前
                else if (!symRegen) //261210Cl 変更: 作り直しを代表だけにするときは写さない
                {
                    eVal[i] = eVal[r]; α[i] = α[r];
                    var ev = new Complex[bLen * bLen]; var evr = eVec[r];
                    for (int c = 0; c < bLen; c++) for (int b = 0; b < bLen; b++) ev[c * bLen + bm[b]] = evr[c * bLen + b] * ph[bm[b]];
                    eVec[i] = ev;
                    var kz = new double[bLen]; var kzr = kg_z[r];
                    for (int b = 0; b < bLen; b++) kz[bm[b]] = kzr[b];
                    kg_z[i] = kz;
                    kgzSlice[i] = depthPhase ? Enumerable.Repeat(Surface * k_vec[i], bLen).ToArray() : kz;
                }
                tc[i] = dst;
            });
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; } // 261210Cl 追加 (codex2 第 12 回 (A)): 写しの間の取り消しもここで確定する
        }
        #endregion

        //261210Cl 移動 (作者の判断 12-10「予算内なら速い方」): k_xy と、収差・絞り・検出器の関数 (Lenz・A・D) は、経路の選択の前 (固有値の計算の直前) へ移した

        #region qList, g_q_indexを作成
        //261210Cl 移動 (作者の判断 12-10「予算内なら速い方」): mat と qList (QNMAX の研究用の差し替えを含む) は、経路の選択の前 (固有値の計算の直前) へ移した (Q が要る)
        //261111Cl 追加: q の法線の成分 q_n と、スライス (t, si) の深さの位相の重み exp(2πi q_n z)·sinc(π q_n Δz) (旧式・q_n = 0 では 1)
        var qN = qList.Select(q => depthPhase ? Surface * q.Vec! : 0).ToArray();
        Complex DepthWeight(int qIndex, int t, int si)
        {
            double qn = qN[qIndex], x = Math.PI * qn * tStep[t];
            // return qn == 0 ? 1 : Exp(TwoPiI * qn * _thick[t][si]) * (Math.Sin(x) / x); // 261111Cl 変更前 (幅 0 の区間 (厚さの列の重なりや 0) で 0/0 = NaN、codex2 第 41 回)
            return qn == 0 ? 1 : Exp(TwoPiI * qn * _thick[t][si]) * (x == 0 ? 1 : Math.Sin(x) / x); // 261111Cl 変更
        }

        //g_q_index (あるq[m]に対して、g-qの反射は、Beams配列で何番目か)
        // var g_qIndex = qList.Select(q => Beams.Select((g1, n) => (g: n, g_q: Array.FindIndex(Beams, g2 => g2.Index == (g1 - q).Index))).Where(e => e.g_q != -1).ToArray()).ToArray(); // 260610Cl 変更前: Array.FindIndex (O(N)) を q×g1 の全組合せで呼ぶため O(Q·N²)
        // 260610Cl 変更: hkl→配列位置 の辞書で O(Q·N) に削減。Beams の hkl は一意 (Find_gVectors 由来) なので FindIndex の「最初の一致」と同一結果。Beam 一時生成 (g1 - q) も除去
        var beamIndexDic = new Dictionary<(int H, int K, int L), int>(Beams.Length);
        for (int n = 0; n < Beams.Length; n++)
            beamIndexDic.TryAdd(Beams[n].Index, n);
        var g_qIndex = qList.Select(q =>
        {
            var lst = new List<(int g, int g_q)>(Beams.Length);
            var (qH, qK, qL) = q.Index;
            for (int n = 0; n < Beams.Length; n++)
            {
                var (h, k, l) = Beams[n].Index;
                if (beamIndexDic.TryGetValue((h - qH, k - qK, l - qL), out var g_q))
                    lst.Add((n, g_q));
            }
            return lst.ToArray();
        }).ToArray();
        #endregion

        //261210Cl 移動 (②): 下の tcPArray・tcP・list・flag の計算は、固有値の計算の前 (#region 経路の選択 の前) へ移した (円の中の判定で同じ集合)。旧のコードは次のとおり
        // //必要な情報だけを追加してParallelにしたtcP
        // //260317Cl 変更: tcPArray.Lengthがループ内で毎回列挙されるのを防ぐためToArrayで具体化
        // var tcPArray = tc.Select((e, i) => (index: i, result: e, xy: k_xy[i])).Where(e => e.result is not null && A(e.xy)).Select(e => e.index).ToArray();
        // // var tcP = tcPArray.AsParallel(); // 261210Cl 変更前
        // var tcP = tcPArray.AsParallel().WithDegreeOfParallelism(thread); //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread

        // #region listを計算
        // var list = new List<(int qIndex, int[] N, double[] R, Complex[] Lenz)>[tc.Length];
        // //有効なディスクを判定するフラグ
        // var flag = tc.Select(e => e is not null).ToArray();
        // //最大のK値(計算したK0ベクトルの中で最もXY成分が大きいもの)を求める。収束角ではないことに注意(5%大きい)。
        // var maxK = k_xy.Max(e => e.X);
        // double coeff1 = radiusPix - 0.5, coeff2 = (radiusPix - 0.5) / maxK, coeff3 = (uint)(diameterPix - 1);
        // tcP.ForAll(kIndex =>
        // {
            // list[kIndex] = [];
            // foreach (var (qIndex, KQ) in qList.Select((b, i) => (m: i, KQ: k_xy[kIndex] + b.Vec.ToPointD)).Where(e => A(e.KQ)))
            // {
                // // double dX = KQ.X * coeff2 + coeff1, dY = -KQ.Y * coeff2 + coeff1;
                // double dX = Math.FusedMultiplyAdd(KQ.X, coeff2, coeff1), dY = Math.FusedMultiplyAdd(-KQ.Y, coeff2, coeff1);//K+Q の X,Y座標(実数)
                // int x = (int)(Math.Floor(dX)), y = (int)(Math.Floor(dY));//左上近接のX,Y座標(整数)
                // int n0 = y * diameterPix + x, n1 = n0 + 1, n2 = n0 + diameterPix, n3 = n2 + 1;//それぞれのインデックス
                // if ((uint)x < coeff3 && (uint)y < coeff3 && flag[n0] && flag[n1] && flag[n2] && flag[n3])//4つのインデックスが範囲内であることを判定
                // {
                    // double xx = dX - x, yy = dY - y;
                    // // var r = new double[] { (1 - xx) * (1 - yy), xx * (1 - yy), (1 - xx) * yy, xx * yy };
                    // var r = new double[]
                    // {
                        // Math.FusedMultiplyAdd(-xx, 1 - yy, 1 - yy),
                        // Math.FusedMultiplyAdd(-xx, yy, xx),
                        // Math.FusedMultiplyAdd(-xx, yy, yy),
                        // xx * yy
                    // };//比率を計算
                    // var lenz = defocusses.Select(d => Lenz(k_xy[kIndex], KQ, d)).ToArray();
                    // list[kIndex].Add((qIndex, new int[] { n0, n1, n2, n3 }, r, lenz));
                // }
            // }
        // });
        // #endregion

        #region 弾性散乱 の計算
        report(StemStage.ElasticQ, 0);//状況を報告 //260802Cl 型付き進捗へ
        Complex[,,] I_Elas = new Complex[qList.Count, tLen, dLen];
        count = 0;
        var weightedGrid = latticeGrid is { LensWeights: true } ? latticeGrid : null; var gShift = weightedGrid == null ? null : Beams.Select(ShiftOf).ToArray(); // 261222Cl 追加
        var threadLocalIElas = new ThreadLocal<Complex[]?>(() => null, true); // (260403Ch) 弾性項の一時配列はスレッドごとに使い回す
        // 260420Cl 追加: qIndex 毎のロックを事前確保して I_Elas/sum の加算を per-qIndex で直列化する。
        // 旧 lockObj1 (単一ロック) では全スレッドが qIndex 違いでも待機していたが、衝突するのは同一 qIndex 時のみのため粒度を細かくする。
        // var qIndexLocks = ValueEnumerable.Range(0, qList.Count).Select(_ => new Lock()).ToArray(); // 261111Cl 変更前
        var qIndexLocks = Enumerable.Range(0, qList.Count).Select(_ => new Lock()).ToArray(); // 261111Cl 変更: ZLinq を外したので標準 LINQ
        try
        {
            tcP.ForAll(kIndex =>
            {
                var iElas = threadLocalIElas.Value ??= Shared.Rent(tLen); // (260403Ch) tLen はこの呼び出し中で固定
                // 261222Cl 追加: 出口の波 K + g が検出器に入る割合。レンズの重みを使う格子では、セルのうち検出器の環に入る面積の割合 (縁にかからなければ 0 か 1)
                var share = new double[bLen]; var exit = weightedGrid == null ? null : new (double X, double Y)[bLen];
                for (int g = 0; g < bLen; g++)
                    if (weightedGrid == null) share[g] = D(Beams[g].Vec!.ToPointD + k_xy[kIndex]) ? 1 : 0;
                    else
                    {
                        exit![g] = weightedGrid.PointAt(weightedGrid.Points[kIndex].I + gShift![g].I, weightedGrid.Points[kIndex].J + gShift[g].J);
                        share[g] = weightedGrid.DetectorShare(exit[g], inner, outer);
                    }

                foreach (var (qIndex, n, r, lenz) in CollectionsMarshal.AsSpan(list[kIndex]))
                {
                    iElas.AsSpan(0, tLen).Clear(); // (260403Ch) 使用範囲だけ初期化する
                    // foreach (var (g, g_q) in g_qIndex[qIndex].Where(e => D(Beams[e.g].Vec.ToPointD + k_xy[kIndex]))) // 260610Cl 変更前: ホットループ内で Where + クロージャ (kIndex キャプチャ) をエントリごとに確保していた
                    foreach (var (g, g_q) in g_qIndex[qIndex]) // 260610Cl 変更: 判定を手書きループに展開してアロケーション除去 (結果は厳密に等価)
                    {
                        // if (!D(Beams[g].Vec!.ToPointD + k_xy[kIndex])) continue; // 260610Cl // 261222Cl 変更前
                        double s = share[g]; if (s == 0) continue; // 261222Cl 変更
                        if (s < 1 && r[0] < 1) s = weightedGrid!.DetectorWeight(kIndex, n[0], exit![g], inner, outer) / r[0]; // 261222Cl 追加: 入射の組も検出器も縁にかかるときは、全部の円に入る面積 (r[0] = 組の重みは下で掛かる)
                        if (s < 1)
                        {
                            for (int t = 0; t < tLen; t++) iElas[t] += s * r[0] * tc[kIndex]![t * bLen + g] * tc[n[0]]![t * bLen + g_q].Conjugate();
                            continue;
                        }
                        for (int t = 0; t < tLen; t++)
                        {
                            //i_Elas[t] += 1;
                            //iElas[t] += tc[kIndex][t][g] * (r[0] * tc[n[0]][t][g_q] + r[1] * tc[n[1]][t][g_q] + r[2] * tc[n[2]][t][g_q] + r[3] * tc[n[3]][t][g_q]).Conjugate();//260711Cl 変更前 (tc は jagged [t][g] だった)
                            int tb = t * bLen + g, tbq = t * bLen + g_q;//260711Cl tc の flat 化 ([t*bLen+g]) に伴う添字変換 (値は同一)
                            iElas[t] += tc[kIndex]![tb] * (r[0] * tc[n[0]]![tbq] + r[1] * tc[n[1]]![tbq] + r[2] * tc[n[2]]![tbq] + r[3] * tc[n[3]]![tbq]).Conjugate();
                        }
                    }
                    // lock (lockObj1) // 260420Cl 旧実装: 単一ロックで全 qIndex を直列化していた
                    lock (qIndexLocks[qIndex])
                        for (int t = 0; t < tLen; t++)
                            for (int d = 0; d < dLen; d++)
                                I_Elas[qIndex, t, d] += iElas[t] * lenz[d];
                }
                if (bwSTEM.CancellationPending) return;
                if (Interlocked.Increment(ref count) % 10 == 0) report(StemStage.ElasticQ, (double)count / tcPArray.Length);//状況を報告 //260802Cl 型付き進捗へ
            });
        }
        finally
        {
            foreach (var iElas in threadLocalIElas.Values.OfType<Complex[]>()) // (260403Ch)
                Shared.Return(iElas);
            threadLocalIElas.Dispose(); // (260403Ch)
        }
        #endregion

        #region 非弾性散乱を計算する場合
        var I_Inel = new Complex[qList.Count, tLen, dLen];

        if (!useUStream) report(StemStage.PotentialMatrix, 0);//状況を報告 //260802Cl 型付き進捗へ //260711Cl 変更: q-major streaming 時は一括構築フェーズが無い (Uq は非弾性フェーズ内で生成)
        var bLen2 = bLen * bLen;
        #region U行列の計算
        count = 0;
        //var U = new Complex[qList.Count * bLen2];//260711Cl 変更前
        var U = useUStream ? null : new Complex[qList.Count * bLen2];//260711Cl 変更 (Phase4 q-major streaming): 全 q 分の U (Q×N²×16B) を保持しない
        uDictionary.Clear();

        //260711Cl 追加 (Phase4): U の 1 q 分 (bLen×bLen) を dest[destOffset..] へ生成するローカル関数 (一括構築と q-major streaming で共用)。
        // 260602Cl 変更を継承: qList[qIndex] + Beams[i] - Beams[j] の Beam 一時生成 (要素ごと2個) を除去し、
        //   combined index と元の3ベクトルを渡す getU overload で cache hit 時は割り当てゼロにする。
        // 261210Cl 追加 (作者の指示 12-10、codex2 第 11 回 §1): 中点の核は検出器の節点の行列積でまとめて作る (等方の原子だけ。異方性の原子があれば null = 下の要素ごとの式)
        // var nonLocalPlan = stemTdsNonLocal && !StemNonLocalKernelDirectForTest ? CreateStemNonLocalKernelPlan(AccVoltage, detAngleInner, detAngleOuter) : null; // 261210Cl 変更前
        var nonLocalPlan = stemTdsNonLocal && !StemNonLocalKernelDirectForTest ? CreateStemNonLocalKernelPlan(AccVoltage, detAngleInner, detAngleOuter, nPhi: stemTdsPhi) : null; //261210Cl 変更: φ の求積 (試作)
        // 261222Cl 追加 (作者の決定 2026-12-22): 異方性の結晶の局所の核は、席ごとの変位テンソルで作る (説明は StemLocalTensorKernel)。等方の結晶と、吸収を DirectionalB にしたときは null = 従来の値
        var localTensorKernel = stemTdsNonLocal || absorptionNodes == null ? null : CreateStemLocalTensorKernel(AccVoltage, detAngleInner, detAngleOuter, BaseRotation!, stemTdsPhi);
        if (absorptionNodes != null)
            stemAbsorptionDetail += localTensorKernel == null ? "; the detector TDS kernel uses the scalar B along each reflection" : "; the detector TDS kernel uses the displacement tensor of each site"
                + (localTensorKernel.ScalarAtoms > 0 ? $" (scalar B for {localTensorKernel.ScalarAtoms} atoms with incomplete or non-physical tensors)" : "");
        void fillUq(int qIndex, Complex[] dest, int destOffset)
        {
            var (qh, qk, ql) = qList[qIndex].Index;
            var vq = qList[qIndex].Vec!;
            if (nonLocalPlan != null) // 261210Cl 追加
            {
                FillStemNonLocalUq(nonLocalPlan, Beams, (qh, qk, ql), vq, dest, destOffset);
                if (bwSTEM.CancellationPending) e.Cancel = true;
                return;
            }
            for (int j = 0; j < bLen; j++)
            {
                var (jh, jk, jl) = Beams[j].Index;
                var vj = Beams[j].Vec!;
                for (int i = 0; i < bLen; i++)
                {
                    var (ih, ik, il) = Beams[i].Index;
                    //局所形式
                    // U[qIndex * bLen2 + j * bLen + i] = getU(AccVoltage, qList[qIndex] + Beams[i] - Beams[j], null, detAngleInner, detAngleOuter).Imag.Conjugate(); // 260602Cl 変更前
                    //261111Cl 追加 (研究用、既定 = 未設定): RECIPRO_STEM_TDS_NONLOCAL=1 なら検出器の非局所の核 F(a, b) (FactorImaginaryAnnular の 2 ベクトルの形)。
                    //  a = g_i + q/2 (共役の側 K+Q)、b = g_j − q/2 (K の側)。入射の方向は重なりの平均 (K ≈ −q/2) とみなす。000 どうしでは局所の形 F(G/2, −G/2) と同じで、
                    //  違いはビーム対の平均の運動量 (g_i + g_j)/2 の分 (局所近似の評価、codex2 第 40・41 回)。キャッシュしない
                    if (stemTdsNonLocal)
                    {
                        // dest[destOffset + j * bLen + i] = getU(AccVoltage, new Beam((qh + ih, qk + ik, ql + il), vq / 2 + Beams[i].Vec), new Beam((jh, jk, jl), vj - vq / 2),
                        //     detAngleInner, detAngleOuter, cache: false).Imag.Conjugate(); // 261210Cl 変更前
                        dest[destOffset + j * bLen + i] = getU(AccVoltage, new Beam((qh + ih, qk + ik, ql + il), vq / 2 + Beams[i].Vec!), new Beam((jh, jk, jl), vj - vq / 2),
                            detAngleInner, detAngleOuter, nPhi: stemTdsPhi, cache: false).Imag.Conjugate(); //261210Cl 変更: φ の求積 (試作)
                        continue;
                    }
                    if (localTensorKernel != null) // 261222Cl 追加
                    {
                        dest[destOffset + j * bLen + i] = localTensorKernel.Imag((qh + ih - jh, qk + ik - jk, ql + il - jl), vq, Beams[i].Vec!, vj).Conjugate();
                        continue;
                    }
                    // dest[destOffset + j * bLen + i] = getU(AccVoltage, (qh + ih - jh, qk + ik - jk, ql + il - jl), vq, Beams[i].Vec, vj, detAngleInner, detAngleOuter).Imag.Conjugate(); // 261201Cl 変更前
                    // dest[destOffset + j * bLen + i] = GetUStemIndexKey(AccVoltage, (qh + ih - jh, qk + ik - jk, ql + il - jl), vq, Beams[i].Vec, vj, detAngleInner, detAngleOuter).Imag.Conjugate(); // 261201Cl 変更 (⑧ A): 向きが固定の走行 (RunSTEM の専用の個体) の高速経路。//共役とると、なぜかいい感じ。 // 261210Cl 変更前
                    dest[destOffset + j * bLen + i] = GetUStemIndexKey(AccVoltage, (qh + ih - jh, qk + ik - jk, ql + il - jl), vq, Beams[i].Vec!, vj, detAngleInner, detAngleOuter, nPhi: stemTdsPhi).Imag.Conjugate(); //261210Cl 変更: φ の求積 (試作)
                    //非局所形式
                    //U[qIndex * bLen2 + j * bLen + i] = getU(AccVoltage, qList[qIndex], -Beams[i] + Beams[j], detAngleInner, detAngleOuter).Imag.Conjugate();
                    //U[m][k++] = getU(AccVoltage, qList[m], -Beams[i] + Beams[j], detAngleInner, detAngleOuter).Imag;//非局所形式の場合
                }
                if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            }
        }
        if (!useUStream)//260711Cl 追加: q-major streaming 時は一括構築しない
        // Parallel.For(0, qList.Count, qIndex => // 261210Cl 変更前
        Parallel.For(0, qList.Count, stemParallel, qIndex => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
        {
            fillUq(qIndex, U!, qIndex * bLen2);//260711Cl 変更: ループ本体を fillUq へ抽出 (処理は同一)
            if (Interlocked.Increment(ref count) % 10 == 0) report(StemStage.PotentialMatrix, (double)count / qList.Count);//260711Cl 変更: 通知を q 単位へ集約 (数値影響なし) //260802Cl 型付き進捗へ
        });
        //260802Cl 追加: slice-major 経路でも EDX を回すため、TDS の U とまったく同じレイアウトで
        //U_ion をチャネルぶん構築する。q-major 経路では q ごとに都度作る (AccumulateInelasticQ の fillU) ので
        //ここは !useUStream のときだけ。メモリは (1 + チャネル数) × Q × N² になる (作者了承済み)。
        Complex[][]? U_ion = null;
        var I_EdxAll = new Complex[ionData!.Length][,,];
        if (!useUStream && ionData is { Length: > 0 })
        {
            U_ion = new Complex[ionData.Length][];
            for (int ch = 0; ch < ionData.Length; ch++)
            {
                var dstU = GC.AllocateUninitializedArray<Complex>(qList.Count * bLen2);
                var chDataLocal = ionData[ch];
                var cache = new ConcurrentDictionary<(int H, int K, int L), Complex>();//チャネル内限定 (指示書 §2-3)
                // Parallel.For(0, qList.Count, qIndex => // 261210Cl 変更前
                Parallel.For(0, qList.Count, stemParallel, qIndex => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                    FillIonizationUq(Beams, qList[qIndex].Index, mat, chDataLocal, kvac, dstU, qIndex * bLen2, cache));
                U_ion[ch] = dstU;
                I_EdxAll[ch] = new Complex[qList.Count, tLen, dLen];
                if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            }
        }
        #endregion

        #region 260610Cl 追加 (Phase2 候補A): list (k 単位) を q 単位に反転 — 260801Cl 区分求積ブロック内から hoist (EDX 別qパスと共用、設計書 §5.7-1)
        // _STEM_InelasticQ は q 単位で W_q = U_q×TC_sub を GEMM 計算するため、
        // 「この q を持つ全エントリ (kIndex, 近傍4点 n, 比率 r, レンズ関数)」を q ごとの平坦配列にまとめておく。
        // tcPArray の順に詰めるので順序は決定的。
        var qEntryK = new int[qList.Count][];
        var qEntryN4 = new int[qList.Count][];
        var qEntryR4 = new double[qList.Count][];
        var qEntryLenz = new Complex[qList.Count][];
        //if (EigenEnabled) //260711Cl 変更前: mutable static の再読 (codex 指摘)
        if (nativeHelpersEnabled)
        {
            var qCounts = new int[qList.Count];
            foreach (var kIndex in tcPArray)
                foreach (var (qIndex, _, _, _) in CollectionsMarshal.AsSpan(list[kIndex]))
                    qCounts[qIndex]++;
            for (int q = 0; q < qList.Count; q++)
                if (qCounts[q] > 0)
                {
                    qEntryK[q] = new int[qCounts[q]];
                    qEntryN4[q] = new int[qCounts[q] * 4];
                    qEntryR4[q] = new double[qCounts[q] * 4];
                    qEntryLenz[q] = new Complex[qCounts[q] * dLen];
                    qCounts[q] = 0;//以降は書き込み位置として再利用
                }
            foreach (var kIndex in tcPArray)
                foreach (var (qIndex, n, r, lenz) in CollectionsMarshal.AsSpan(list[kIndex]))
                {
                    var pos = qCounts[qIndex]++;
                    qEntryK[qIndex][pos] = kIndex;
                    for (int m = 0; m < 4; m++)
                    {
                        qEntryN4[qIndex][pos * 4 + m] = n[m];
                        qEntryR4[qIndex][pos * 4 + m] = r[m];
                    }
                    lenz.CopyTo(qEntryLenz[qIndex], pos * dLen);
                }
        }
        var activeQCount = qEntryK.Count(e => e is not null);
        var total = _thick.Sum(e => e.Length) * (nativeHelpersEnabled ? activeQCount : tcPArray.Length); // 260610Cl: 新経路は q 単位の進捗 //260711Cl EigenEnabled→snapshot
        #endregion

        //260802Cl 追加: TDS と EDX の q-major 累積は「どの U を作るか」と「どこへ書くか」以外まったく同じだった
        //(entry ガード・バッファ確保・slice ループ・native 呼び出し・係数・厚み方向の累積まで逐語一致)。
        //差分だけを引数にして 1 か所へ集約する。数値順序は一切変えていないので結果は bit 一致する。
        //261210Cl シグネチャ変更 (layerGroups を追加)。旧: void AccumulateInelasticQ(Action<int, Complex[]> fillU, Complex[,,] dst, StemStage stage, int chIndex = -1, IonizationChannelSpec channel = null)
        //261210Cl シグネチャ変更 (entries を追加)。旧: void AccumulateInelasticQ(Action<int, Complex[]> fillU, Complex[,,] dst, StemStage stage, int chIndex = -1, IonizationChannelSpec channel = null, int[][] layerGroups = null)
        void AccumulateInelasticQ(Action<int, Complex[]> fillU, Complex[,,] dst, StemStage stage,
            int chIndex = -1, IonizationChannelSpec? channel = null, int[][]? layerGroups = null,
            (int[][] K, int[][] N4, double[][] R4, Complex[][] Lenz)? entries = null)
        {
            //261210Cl 追加: 行列積に渡すエントリ (既定 = q ごとのエントリ。TDS は対称で畳んだもの = 下の tdsEnt*)
            var (eK, eN4, eR4, eLenz) = entries ?? (qEntryK, qEntryN4, qEntryR4, qEntryLenz);
            //worker ごとの正確長バッファ (ArrayPool.Rent は 2 の冪へ切り上げるため使わない。260712Cl codex 指摘)。
            //fillU は全 bLen² 要素を上書きするので q 間の再利用に初期化は要らない
            using var localUq = new ThreadLocal<Complex[]>(() => GC.AllocateUninitializedArray<Complex>(bLen2), false);
            //261210Cl 追加 (層をまとめる、下の tdsLayerGroups): 群の各 q の U (群の大きさの最大まで、使う時に作る)
            using var localUl = new ThreadLocal<Complex[][]>(() => new Complex[layerGroups?.Max(g => g.Length) ?? 1][], false);
            int itemCount = layerGroups?.Length ?? qList.Count, itemTotal = layerGroups?.Length ?? activeQCount; //261210Cl 追加
            count = 0;
            // Parallel.For(0, qList.Count, qIndex => //261210Cl 変更前
            //261210Cl 変更: 群があれば群ごとに回す (q が 1 つだけの群は従来と同じ処理)。群の作業域はメモリの見積り (tdsLayerGroups) と同じ数の worker で
            // Parallel.For(0, itemCount, new ParallelOptions { MaxDegreeOfParallelism = layerGroups != null ? Environment.ProcessorCount : -1 }, item => // 261210Cl 変更前
            Parallel.For(0, itemCount, new ParallelOptions { MaxDegreeOfParallelism = thread }, item => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            {
                if (layerGroups != null && layerGroups[item].Length > 1) //261210Cl 追加
                {
                    if (AccumulateLayerGroup(layerGroups[item]) && Interlocked.Increment(ref count) % 4 == 0) report(stage, (double)count / itemTotal, chIndex, channel); // 取り消しで途中まではまだ数えない
                    return;
                }
                var qIndex = layerGroups != null ? layerGroups[item][0] : item; //261210Cl 追加
                // var entryCount = qEntryK[qIndex]?.Length ?? 0; // 261210Cl 変更前
                var entryCount = eK[qIndex]?.Length ?? 0; //261210Cl 変更: 畳んだエントリ (畳まない時は q ごとのエントリと同じ配列)
                if (entryCount == 0 || bwSTEM.CancellationPending) return;
                var Uq = localUq.Value!;
                var sumD = new Complex[dLen];
                var sumS = qN[qIndex] != 0 ? new Complex[dLen] : null;//261111Cl 追加: スライス 1 枚分 (深さの位相の重みを掛けて足す。q_n = 0 では重み 1 なので直接)
                fillU(qIndex, Uq);
                if (bwSTEM.CancellationPending) return;
                for (int t = 0; t < Thicknesses.Length; t++)
                {
                    Array.Clear(sumD, 0, dLen);
                    for (int si = 0; si < _thick[t].Length; si++)
                    {
                        if (sumS != null) Array.Clear(sumS, 0, dLen);//261111Cl 追加
                        // fixed (Complex* _tc = tcSlice[sliceOffset[t] + si], _Uq = Uq, _sumD = sumD, _lenz = qEntryLenz[qIndex]) // 261111Cl 変更前
                        // fixed (Complex* _tc = tcSlice[sliceOffset[t] + si], _Uq = Uq, _sumD = sumS ?? sumD, _lenz = qEntryLenz[qIndex]) // 261111Cl 変更: q_n ≠ 0 ではスライス 1 枚分へ // 261210Cl 変更前
                        // fixed (int* _k = qEntryK[qIndex], _n4 = qEntryN4[qIndex]) // 261210Cl 変更前
                        // fixed (double* _r4 = qEntryR4[qIndex]) // 261210Cl 変更前
                        fixed (Complex* _tc = tcSlice![sliceOffset[t] + si], _Uq = Uq, _sumD = sumS ?? sumD, _lenz = eLenz[qIndex]) //261210Cl 変更: 畳んだエントリ
                        fixed (int* _k = eK[qIndex], _n4 = eN4[qIndex])
                        fixed (double* _r4 = eR4[qIndex])
                            NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _Uq, _tc, _k, _n4, _r4, _lenz, _sumD);
                        if (sumS != null)//261111Cl 追加: 深さの位相の重みを掛けて足す
                        {
                            var w = DepthWeight(qIndex, t, si);
                            for (int d = 0; d < dLen; d++) sumD[d] += sumS[d] * w;
                        }
                    }
                    var coeff = 2 * Math.PI / kvac * tStep[t];
                    for (int dIndex = 0; dIndex < dLen; dIndex++)
                    {
                        dst[qIndex, t, dIndex] = sumD[dIndex] * coeff;
                        if (t > 0)
                            dst[qIndex, t, dIndex] += dst[qIndex, t - 1, dIndex];
                    }
                }
                // if (Interlocked.Increment(ref count) % 4 == 0) report(stage, (double)count / activeQCount, chIndex, channel); //261210Cl 変更前
                if (Interlocked.Increment(ref count) % 4 == 0) report(stage, (double)count / itemTotal, chIndex, channel); //261210Cl 変更: 群の数で割る
            });

            //261210Cl 追加: 面内の成分 q_xy が同じ q の群を、スライスごとの U_eff = Σ_l w_l U_l (w_l は深さの位相の重み) で 1 回の行列積にする
            //  (エントリは代表 members[0] のもの。群を作る時に全員が一致することを確かめてある)。和は代表の dst へ入れ、残りの q の dst は 0 のまま。
            //  取り消されたら途中で戻り false (codex2 第 14 回: 途中で戻った群を終わったと数えない)
            bool AccumulateLayerGroup(int[] members)
            {
                if (bwSTEM.CancellationPending) return false;
                // int rep = members[0], L = members.Length, entryCount = qEntryK[rep].Length; // 261210Cl 変更前
                int rep = members[0], L = members.Length, entryCount = eK[rep].Length; //261210Cl 変更: 畳んだエントリ
                if (entryCount == 0) return true; //261210Cl 追加: 畳むと軌道がすべて消えることがある (寄与 0、dst は 0 のまま)
                var ul = localUl.Value!;
                for (int l = 0; l < L; l++)
                {
                    fillU(members[l], ul[l] ??= GC.AllocateUninitializedArray<Complex>(bLen2));
                    if (bwSTEM.CancellationPending) return false;
                }
                var uEff = localUq.Value!;
                bool phase = members.Any(m => qN[m] != 0);
                if (!phase) // どのスライスも重みは 1 (旧式、または全員 q_n = 0): U_eff は一度だけ作る
                {
                    ul[0].AsSpan(0, bLen2).CopyTo(uEff);
                    for (int l = 1; l < L; l++) { var u = ul[l]; for (int i = 0; i < bLen2; i++) uEff[i] += u[i]; }
                }
                var sumD = new Complex[dLen];
                for (int t = 0; t < Thicknesses.Length; t++)
                {
                    Array.Clear(sumD, 0, dLen);
                    for (int si = 0; si < _thick[t].Length; si++)
                    {
                        if (bwSTEM.CancellationPending) return false;
                        if (phase)
                        {
                            var w0 = DepthWeight(members[0], t, si); var u0 = ul[0];
                            for (int i = 0; i < bLen2; i++) uEff[i] = w0 * u0[i];
                            for (int l = 1; l < L; l++) { var w = DepthWeight(members[l], t, si); var u = ul[l]; for (int i = 0; i < bLen2; i++) uEff[i] += w * u[i]; }
                        }
                        // fixed (Complex* _tc = tcSlice[sliceOffset[t] + si], _Uq = uEff, _sumD = sumD, _lenz = qEntryLenz[rep]) // 261210Cl 変更前
                        // fixed (int* _k = qEntryK[rep], _n4 = qEntryN4[rep]) // 261210Cl 変更前
                        // fixed (double* _r4 = qEntryR4[rep]) // 261210Cl 変更前
                        fixed (Complex* _tc = tcSlice![sliceOffset[t] + si], _Uq = uEff, _sumD = sumD, _lenz = eLenz[rep]) //261210Cl 変更: 畳んだエントリ
                        fixed (int* _k = eK[rep], _n4 = eN4[rep])
                        fixed (double* _r4 = eR4[rep])
                            NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _Uq, _tc, _k, _n4, _r4, _lenz, _sumD);
                    }
                    var coeff = 2 * Math.PI / kvac * tStep[t];
                    for (int dIndex = 0; dIndex < dLen; dIndex++)
                    {
                        dst[rep, t, dIndex] = sumD[dIndex] * coeff;
                        if (t > 0)
                            dst[rep, t, dIndex] += dst[rep, t - 1, dIndex];
                    }
                }
                return true;
            }
        }

        //261210Cl 追加 (作者の指示「高速化の道を」12-10): TDS の q を、面内の成分 q_xy が同じもの (HOLZ の層 l だけが違う 3 次元の q) ごとにまとめる。
        //  エントリ (k、k+q の 4 近傍と比率、レンズ関数) は q_xy だけで決まり (list の K+Q は ToPointD)、像は q_xy のフーリエ成分しか見ない
        //  (Σ_q I(q) e^{2πi q_xy·r})。スライスごとの寄与は U について線形なので、U_eff = Σ_l w_l U_l で行列積 1 回にまとめられる
        //  (Si [001] で行列積の数は片側の HOLZ で約 1/1.5、両側で約 1/2.5)。和の順が変わるだけで、像は丸めの範囲で同じ。
        //  まとめた和は群の代表 (番号の最小) の I_Inel に入れ、残りの q は 0 (±q の残差は面内の成分の和 F(q_xy) で見る。下の MeasureProjectedHermitian (261230Cl 訂正))。
        //  群の全員は、採るエントリの k が同じで、補間 (近傍の番号 → 比率) とレンズ関数が 1e-12 で同じで、像の位相の差 2π|δq_xy|·|r| が画素の範囲で 1e-10 以下
        //  (codex2 第 14 回: 格子の線の上で Floor の側が変わると、比率 0 の近傍の番号は変わりうる。番号の列で比べると両側の HOLZ で 1/2.0 しか取れない)。
        //  作業域は q-major で 1 スレッドあたり (群の大きさ)·N² 増えるので、全スレッド (AccumulateInelasticQ の並列の上限) で物理メモリの 1/8 を超えるならまとめない。
        //  EDX は q ごとの I(q) を公開している (±q の対称化と残差の判定も q ごと) のでまとめない。
        //  深さの検算の口 (StemDepthResearchHook、q ごとの I_Inel を解析解と比べる) があるときもまとめない
        report(StemStage.InelasticQ, 0); //261210Cl 追加 (codex2 第 14 回): まとめと軌道の準備 (U の照合) も InelasticQ の段の時間に入れる (区分求積の中の通知から移した)
        var shift = ((CrystalRotation ?? Crystal.RotationMatrix) * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2).ToPointD; //261210Cl 移動 (像の合成の前から): 像の位相の照合にも使う
        // q の e1 番目のエントリと q2 の e2 番目のエントリの補間が、近傍の番号 → 比率 として同じか (dm があれば q の側の近傍の番号を dm で写す)。
        // 同じ番号の比率は足し、片側に無い番号は 0 とみなして両側の番号の和集合で比べる (比率 0 の近傍は無いのと同じ)
        bool sameInterp(int q, int e1, int q2, int e2, int[]? dm)
        {
            int[] n1 = qEntryN4[q], n2 = qEntryN4[q2];
            double[] r1 = qEntryR4[q], r2 = qEntryR4[q2];
            for (int side = 0; side < 2; side++)
                for (int m = 0; m < 4; m++)
                {
                    int nb = side == 0 ? (dm == null ? n1[e1 * 4 + m] : dm[n1[e1 * 4 + m]]) : n2[e2 * 4 + m];
                    double w1 = 0, w2 = 0;
                    for (int j = 0; j < 4; j++)
                    {
                        if ((dm == null ? n1[e1 * 4 + j] : dm[n1[e1 * 4 + j]]) == nb) w1 += r1[e1 * 4 + j];
                        if (n2[e2 * 4 + j] == nb) w2 += r2[e2 * 4 + j];
                    }
                    if (!(Math.Abs(w1 - w2) <= 1e-12)) return false;
                }
            return true;
        }
        bool sameLenz(int q, int e1, int q2, int e2)
        {
            for (int d = 0; d < dLen; d++)
                if (!((qEntryLenz[q2][e2 * dLen + d] - qEntryLenz[q][e1 * dLen + d]).Magnitude <= 1e-12 * (1 + qEntryLenz[q][e1 * dLen + d].Magnitude))) return false;
            return true;
        }
        int[][]? tdsLayerGroups = null;
        if (nativeHelpersEnabled && StemMergeTdsLayersForTest && depthResearchHook == null)
        {
            // 像の画素の位置 r = resolution·(画素の座標 − 中心) + shift の大きさの上限 (下の画素のループと同じ式)
            var rMax = resolution * Math.Sqrt(Math.Pow(imageSize.Width / 2.0 + 1, 2) + Math.Pow(imageSize.Height / 2.0 + 1, 2)) + Math.Sqrt(shift.X * shift.X + shift.Y * shift.Y);
            var byXy = new Dictionary<(long, long), List<int>>();
            for (int q = 0; q < qList.Count; q++)
                if (qEntryK[q] is { Length: > 0 })
                {
                    var key = ((long)Math.Round(qList[q].Vec!.X * 1e6), (long)Math.Round(qList[q].Vec!.Y * 1e6)); // nm⁻¹ の 10⁻⁶ (候補を探すだけ。同じかは sameEntries で)
                    if (!byXy.TryGetValue(key, out var lst)) byXy[key] = lst = [];
                    lst.Add(q);
                }
            bool sameEntries(int a, int b)
            {
                double dx = qList[a].Vec!.X - qList[b].Vec!.X, dy = qList[a].Vec!.Y - qList[b].Vec!.Y;
                if (!(2 * Math.PI * Math.Sqrt(dx * dx + dy * dy) * rMax <= 1e-10) || !qEntryK[a].AsSpan().SequenceEqual(qEntryK[b])) return false; // k は同じ順 (tcPArray の順) で詰めてある
                for (int e = 0; e < qEntryK[a].Length; e++)
                    if (!sameInterp(a, e, b, e, null) || !sameLenz(a, e, b, e)) return false;
                return true;
            }
            var groups = new List<List<int>>();
            foreach (var lst in byXy.Values)
            {
                var sub = new List<List<int>>();
                foreach (var q in lst) // 番号の小さい順
                {
                    var g = sub.Find(s => sameEntries(s[0], q));
                    if (g != null) g.Add(q); else sub.Add([q]);
                }
                groups.AddRange(sub);
            }
            int groupMax = groups.Count == 0 ? 1 : groups.Max(g => g.Count);
            // if (groupMax > 1 && (long)groupMax * bLen2 * 16 * Environment.ProcessorCount <= GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8) // 261210Cl 変更前
            if (groupMax > 1 && (long)groupMax * bLen2 * 16 * thread <= GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8) //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                tdsLayerGroups = [.. groups.OrderBy(g => g[0]).Select(g => g.ToArray())]; // 代表の |q| の小さい順 (エントリの多い q から)
        }

        //261210Cl 追加 (作者の指示「高速化の道を」12-10、codex2 第 12〜14 回の q の軌道): 晶帯軸の対称の操作 T (伝播の symOps) で、TDS の行列積の単位
        //  (上でまとめた群、無ければ q ごと) を写す。U_{Tq}[Ti, Tj] = c·ph[Ti]·conj(ph[Tj])·U_q[i, j] (c = exp(2πi h_{Tq}·w)、ph[b] = exp(2πi h_b·w)) で、
        //  エントリ (k、k+q の 4 近傍と比率、レンズ関数) が T で 1 対 1 に移れば、native の積 Σ conj(TC_{k+q})·U_q·TC_k はエントリごとに c 倍になり I(Tq) = c·I(q)
        //  (振幅の写し ψ_{Tg}(Tk) = ψ_g(k)·ph[Tg] は伝播の対称と同じ規約)。群は全員の c が等しい時だけ写す (Si [001] の y 鏡映は z に 1/4 の映進なので、
        //  l が 2 違う層で c が逆符号 → まとめた群は写さない)。正確さは仮定せずに確かめる: (1) 操作ごとに写せる単位を 2 つまで選んで全員の U_q と U_{Tq} を
        //  全要素で照合し、落ちた操作は使わない (局所の核の方位角の GL20 の求積は 90° 回転などで正確でない。codex2 第 13・14 回)。(2) 通った操作の辺 (像の c がそろい、
        //  エントリの写しが和集合の比較で通る) で、番号の小さい単位を根に幅優先でたどる。(3) たどった辺ごとに全員の U を照合し、落ちた単位は直接計算
        //  (その単位から写す子は、直接計算の値から写すので有効のまま)。写しは幅優先の順 (親が先)。照合の費用は U を作る 2 回分 (行列積の数 % 程度。
        //  slice-major では作った U をそのまま比べる)。EDX と深さの検算の口では使わない
        var tdsUnits = tdsLayerGroups; // 実際に行列積をする単位 (null = q ごと)
        (int Q, int Src, Complex Phase)[] tdsDerived = []; // 写す単位の代表の q、写し元の単位の代表の q、掛ける位相 (親が先の順)
        var tdsSolvedUnits = tdsLayerGroups?.Length ?? activeQCount;
        var tdsOrbitOps = "";
        int tdsOrbitRejected = 0, tdsEntryMismatch = 0;
        //261210Cl 追加 (下の tdsFold): TDS の行列積に渡すエントリ (畳まない q は q ごとのエントリと同じ配列)。EDX は q ごとのエントリのまま
        int[][] tdsEntK = qEntryK, tdsEntN4 = qEntryN4; double[][] tdsEntR4 = qEntryR4; Complex[][] tdsEntLenz = qEntryLenz;
        long tdsFoldColsBefore = 0, tdsFoldColsAfter = 0; int tdsFoldUnits = 0; //261210Cl 追加: 記録 (RECIPRO_STEM_TDS_LOG) の列の数
        int tdsExtinctLayers = 0, tdsExtinctUnits = 0; //261210Cl 追加 (下の層の対称消滅): 単位の和から外した層の数と、全員が消えて計算しない単位の数
        if (nativeHelpersEnabled && StemTdsOrbitsForTest && symOps.Length > 0 && depthResearchHook == null)
        {
            var units = tdsLayerGroups ?? [.. Enumerable.Range(0, qList.Count).Where(q => qEntryK[q] is { Length: > 0 }).Select(q => new[] { q })];
            var unitOf = new int[qList.Count]; Array.Fill(unitOf, -1);
            for (int u = 0; u < units.Length; u++) foreach (var q in units[u]) unitOf[q] = u;
            var qIdx = new Dictionary<(int, int, int), int>(qList.Count);
            for (int q = 0; q < qList.Count; q++) qIdx[qList[q].Index] = q;
            static Complex phaseOf((int h, int k, int l) h, (double X, double Y, double Z) w) => Exp(new Complex(0, 2 * Math.PI * (h.h * w.X + h.k * w.Y + h.l * w.Z)));
            static (int, int, int) mapIndex(int[] K, (int h, int k, int l) q) => (K[0] * q.h + K[1] * q.k + K[2] * q.l, K[3] * q.h + K[4] * q.k + K[5] * q.l, K[6] * q.h + K[7] * q.k + K[8] * q.l);
            var validToFullQ = Enumerable.Range(0, BeamDirections.Length).Where(inside).ToArray(); // symOps の DirMap は円の中の方向の番号の空間
            var dirFull = symOps.Select(op =>
            {
                var m = new int[BeamDirections.Length]; Array.Fill(m, -1);
                for (int v = 0; v < validToFullQ.Length; v++) m[validToFullQ[v]] = validToFullQ[op.DirMap[v]];
                return m;
            }).ToArray();
            var beamPh = symOps.Select(op => Beams.Select(b => phaseOf(b.Index, op.W)).ToArray()).ToArray();
            // 単位 u を操作 o で写した単位と、全員に共通の c (写せなければ −1)
            (int Unit, Complex C) imageOf(int u, int o)
            {
                int img = -1; Complex c = 0;
                foreach (var m in units[u])
                {
                    var hm = mapIndex(symOps[o].K, qList[m].Index);
                    if (!qIdx.TryGetValue(hm, out var qm) || unitOf[qm] < 0 || (img >= 0 && unitOf[qm] != img)) return (-1, 0);
                    img = unitOf[qm];
                    var cm = phaseOf(hm, symOps[o].W);
                    if (c != 0 && (cm - c).Magnitude > 1e-9) return (-1, 0);
                    c = cm;
                }
                return units[img].Length == units[u].Length ? (img, c) : (-1, 0);
            }
            // q のエントリが q2 のエントリ (T k、同じ補間の T n4、同じ lenz) に 1 対 1 で移るか (群の全員はエントリが同じなので代表どうしで見る)
            bool entriesMap(int q, int q2, int o)
            {
                int n = qEntryK[q].Length;
                if (qEntryK[q2].Length != n) return false;
                var dm = dirFull[o];
                var pos = new Dictionary<int, int>(n);
                for (int e2 = 0; e2 < n; e2++) pos[qEntryK[q2][e2]] = e2;
                for (int e1 = 0; e1 < n; e1++)
                    if (!pos.TryGetValue(dm[qEntryK[q][e1]], out var e2) || !sameInterp(q, e1, q2, e2, dm) || !sameLenz(q, e1, q2, e2)) return false;
                return true;
            }
            // U_{Tq} = c·ph[T·]·conj(ph[T·])·U_q を全要素で照合 (許容 1e-10·max|U_q|、非有限は落とす)。U を全 q 作ってある経路 (slice-major) ではそれを使う
            bool uMaps(int q, int q2, int o, Complex c, Complex[]? b1, Complex[]? b2)
            {
                ReadOnlySpan<Complex> u1, u2;
                // if (U == null) { fillUq(q, b1, 0); fillUq(q2, b2, 0); u1 = b1; u2 = b2; } // 261210Cl 変更前
                if (U == null) { fillUq(q, b1!, 0); if (q2 != q) fillUq(q2, b2!, 0); u1 = b1; u2 = q2 != q ? b2 : b1; } //261210Cl 変更: 自分自身へ写す照合 (tdsFold) は 1 回だけ作る
                else { u1 = U.AsSpan(q * bLen2, bLen2); u2 = U.AsSpan(q2 * bLen2, bLen2); }
                double mx = 0;
                for (int i = 0; i < bLen2; i++)
                {
                    // if (!double.IsFinite(u1[i].Real) || !double.IsFinite(u1[i].Imaginary) || !double.IsFinite(u2[i].Real) || !double.IsFinite(u2[i].Imaginary)) return false; // 261230Cl 変更前
                    if (!IsFinite(u1[i]) || !IsFinite(u2[i])) return false; // 261230Cl 変更 (Complex.IsFinite = 実部と虚部の両方が有限)
                    mx = Math.Max(mx, u1[i].Magnitude);
                }
                var bm = symOps[o].BeamMap; var ph = beamPh[o];
                for (int col = 0; col < bLen; col++)
                    for (int row = 0; row < bLen; row++)
                        if (!((u2[bm[row] + bm[col] * bLen] - c * ph[bm[row]] * Conjugate(ph[bm[col]]) * u1[row + col * bLen]).Magnitude <= 1e-10 * mx)) return false;
                return true;
            }
            bool unitMaps(int u, int o, Complex c, Complex[]? b1, Complex[]? b2) => units[u].All(m => uMaps(m, qIdx[mapIndex(symOps[o].K, qList[m].Index)], o, c, b1, b2));
            int nOps = symOps.Length;
            //261210Cl 移動 (下の層の対称消滅で使う): 作業域の本数 par と U の作業域 b1・b2 は、幾何の辺の後からここへ移した (中身は同じ)
            // 作業域は U を作り直す経路で 1 スレッドあたり 2·N²、物理メモリの 1/8 まで
            var par = (int)Math.Clamp(GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8 / Math.Max(1L, 2L * bLen2 * 16), 1, thread); //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            using var b1 = new ThreadLocal<Complex[]?>(() => U == null ? GC.AllocateUninitializedArray<Complex>(bLen2) : null);
            using var b2 = new ThreadLocal<Complex[]?>(() => U == null ? GC.AllocateUninitializedArray<Complex>(bLen2) : null);

            //261210Cl 追加 (作者の指示「高速化の道を」12-10、丸めの範囲で同じ手 ①、codex2 第 17 回 (a) の 2): 層の対称消滅。
            //  単位の層 q_l を自分自身へ写す操作 T (T q_l = q_l) で c_l = exp(2πi h_{q_l}·w) ≠ 1 のとき、単位のエントリ (入射の方向 k) の全部が T で 1 対 1 に移り
            //  (同じ補間・同じレンズ関数、下の畳みと同じ照合)、U_l が照合 (uMaps) に通れば、エントリごとに J_l(Tk) = c_l·J_l(k) なので、エントリの和は I_l = c_l·I_l = 0。
            //  その層を単位の U の和から外す (Si [001] の 4_1 らせん・d 映進は w_z = 1/4 なので l ≡ 2 (mod 4) の層が消える。例: q_xy = 0 の l = ±2)。
            //  消えるのは層とエントリを足した結果で、エントリごとの寄与は 0 でない (エントリが 1 つでも移らなければ外さない。円の縁で写らない k があると和は 0 にならない)。
            //  全員が消えた単位は計算しない (I = 0 のまま)。残った層は c がそろう操作が増えるので、下の畳み (tdsFold) と軌道がよく効く (codex2 の列挙で 141656 → 128984 列)。
            //  単位の代表 (units[u][0]、I を入れる q とエントリの番号) は残った層の先頭になる (群の層は面内の成分とエントリが同じなので、像と残差の測り方は変わらない)。
            //  研究用: 環境変数 RECIPRO_STEM_TDS_EXTINCT=0 で使わない
            if (StemTdsLayerExtinctionForTest && StemEnv("RECIPRO_STEM_TDS_EXTINCT") != "0") // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            {
                var keep = new bool[units.Length][];
                Parallel.For(0, units.Length, new ParallelOptions { MaxDegreeOfParallelism = par }, u =>
                {
                    var mem = units[u]; int q = mem[0], n = qEntryK[q].Length;
                    var kp = new bool[mem.Length]; Array.Fill(kp, true); keep[u] = kp;
                    if (n == 0 || bwSTEM.CancellationPending) return;
                    Dictionary<int, int>? pos = null;
                    for (int o = 0; o < nOps; o++)
                    {
                        List<(int I, Complex C)>? cand = null; // T で自分自身へ移り c ≠ 1 の層 (まだ消していないもの)
                        for (int i = 0; i < mem.Length; i++)
                        {
                            var h = qList[mem[i]].Index;
                            if (!kp[i] || mapIndex(symOps[o].K, h) != h) continue;
                            var c = phaseOf(h, symOps[o].W);
                            if ((c - 1).Magnitude > 1e-9) (cand ??= []).Add((i, c));
                        }
                        if (cand == null) continue;
                        if (pos == null) { pos = new Dictionary<int, int>(n); for (int e1 = 0; e1 < n; e1++) pos[qEntryK[q][e1]] = e1; }
                        var dm = dirFull[o]; bool all = true;
                        for (int e1 = 0; e1 < n && all; e1++)
                            all = pos.TryGetValue(dm[qEntryK[q][e1]], out var e2) && sameInterp(q, e1, q, e2, dm) && sameLenz(q, e1, q, e2);
                        if (!all) continue;
                        foreach (var (i, c) in cand)
                            if (uMaps(mem[i], mem[i], o, c, b1.Value, b2.Value)) kp[i] = false;
                    }
                });
                if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
                var reduced = new List<int[]>(units.Length);
                for (int u = 0; u < units.Length; u++)
                {
                    var m = units[u].Where((_, i) => keep[u][i]).ToArray();
                    tdsExtinctLayers += units[u].Length - m.Length;
                    if (m.Length > 0) reduced.Add(m); else tdsExtinctUnits++;
                }
                if (tdsExtinctLayers > 0)
                {
                    units = [.. reduced];
                    Array.Fill(unitOf, -1);
                    for (int u = 0; u < units.Length; u++) foreach (var q in units[u]) unitOf[q] = u;
                }
            }
            // 幾何の辺: 単位 u を操作 o で写した別の単位 (c がそろい、エントリが移る)。無ければ Img = −1
            var edges = new (int Img, Complex C)[units.Length][];
            // Parallel.For(0, units.Length, u => // 261210Cl 変更前
            Parallel.For(0, units.Length, stemParallel, u => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            {
                var row = new (int Img, Complex C)[nOps];
                for (int o = 0; o < nOps; o++)
                {
                    var (img, c) = imageOf(u, o);
                    var ok = img >= 0 && img != u && entriesMap(units[u][0], units[img][0], o);
                    if (img >= 0 && img != u && !ok) Interlocked.Increment(ref tdsEntryMismatch); // 診断: 位相はそろうがエントリが移らない辺 (円の縁の格子の線の上の点の採否など)
                    row[o] = ok ? (img, c) : (-1, 0);
                }
                edges[u] = row;
            });
            //261210Cl 移動 (層の対称消滅の前へ): par・b1・b2 の宣言は上へ移した。旧は次のとおり
            // // 作業域は U を作り直す経路で 1 スレッドあたり 2·N²、物理メモリの 1/8 まで
            // // var par = (int)Math.Clamp(GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8 / Math.Max(1L, 2L * bLen2 * 16), 1, Environment.ProcessorCount); // 261210Cl 変更前
            // var par = (int)Math.Clamp(GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / 8 / Math.Max(1L, 2L * bLen2 * 16), 1, thread); //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            // using var b1 = new ThreadLocal<Complex[]>(() => U == null ? GC.AllocateUninitializedArray<Complex>(bLen2) : null);
            // using var b2 = new ThreadLocal<Complex[]>(() => U == null ? GC.AllocateUninitializedArray<Complex>(bLen2) : null);
            // (1) 操作の選別
            var opOk = new bool[nOps];
            Parallel.For(0, nOps, new ParallelOptions { MaxDegreeOfParallelism = par }, o =>
            {
                int tried = 0; bool ok = true;
                for (int u = 0; u < units.Length && tried < 2 && ok && !bwSTEM.CancellationPending; u++)
                    if (edges[u][o].Img >= 0) { tried++; ok = unitMaps(u, o, edges[u][o].C, b1.Value, b2.Value); }
                opOk[o] = ok && tried > 0;
            });
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            // (2) 軌道を幅優先でたどる
            var src = new int[units.Length]; Array.Fill(src, -1); // 写し元の単位 (自分 = 直接計算)
            var opOf = new int[units.Length]; var cOf = new Complex[units.Length];
            var order = new List<int>(units.Length); // たどった順 (親が子より先)
            var queue = new Queue<int>();
            for (int r = 0; r < units.Length; r++)
            {
                if (src[r] >= 0) continue;
                src[r] = r; queue.Enqueue(r);
                while (queue.Count > 0)
                {
                    var u = queue.Dequeue();
                    for (int o = 0; o < nOps; o++)
                    {
                        var (img, c) = edges[u][o];
                        if (!opOk[o] || img < 0 || src[img] >= 0) continue;
                        (src[img], opOf[img], cOf[img]) = (u, o, c);
                        order.Add(img); queue.Enqueue(img);
                    }
                }
            }
            // (3) たどった辺ごとに U を照合
            var okU = new bool[order.Count];
            Parallel.For(0, order.Count, new ParallelOptions { MaxDegreeOfParallelism = par }, i =>
            {
                if (bwSTEM.CancellationPending) return;
                int v = order[i];
                okU[i] = unitMaps(src[v], opOf[v], cOf[v], b1.Value, b2.Value);
            });
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            for (int i = 0; i < order.Count; i++) if (!okU[i]) { src[order[i]] = order[i]; tdsOrbitRejected++; } // 照合に落ちた単位は直接計算
            tdsUnits = [.. Enumerable.Range(0, units.Length).Where(u => src[u] == u).Select(u => units[u])];
            tdsDerived = [.. order.Where(v => src[v] != v).Select(v => (units[v][0], units[src[v]][0], cOf[v]))];
            tdsSolvedUnits = tdsUnits.Length;
            tdsOrbitOps = string.Join(" ", Enumerable.Range(0, nOps).Where(o => opOk[o]).Select(o => symOps[o].Name));

            //261210Cl 追加 (作者の指示「高速化の道を」12-10、codex2 第 17 回 (a)): 単位を自分自身へ写す操作 T (群の全員で Tq = q、c が共通) で、単位の中のエントリ k を軌道に畳む。
            //  エントリの置換 (k → Tk、同じ補間・同じレンズ関数) と U の照合 (上の unitMaps) が通れば、エントリの寄与は J(Tk) = c·J(k) (単位を写す式の Tq = q の場合)。
            //  したがって軌道の代表 k₀ の 1 列だけを行列積に渡し、レンズ関数の行に軌道の位相の和 Σ_{k∈軌道} φ_k (φ は k₀ から c を掛けてたどった値) を掛ければ、
            //  単位の和 I(q) は丸めの範囲で同じ。たどりで同じ k に違う φ が来る軌道と、Σφ = 0 の軌道は寄与が 0 なので渡さない。
            //  Si [001] の両側の N433 で行列積の列 184316 → 141656 (codex2 第 17 回の列挙)。最大の単位 (q = 0、12208 列) も約 1/4 になり、並列の偏りも減る。
            //  照合の費用は単位ごと・操作ごとに U を作る 2 回分。研究用: 環境変数 RECIPRO_STEM_TDS_FOLD=0 で使わない
            if (StemTdsFoldForTest && StemEnv("RECIPRO_STEM_TDS_FOLD") != "0" && !bwSTEM.CancellationPending) // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            {
                var computed = Enumerable.Range(0, units.Length).Where(u => src[u] == u).ToArray();
                var folded = new (int[] K, int[] N4, double[] R4, Complex[] Lenz)?[computed.Length];
                Parallel.For(0, computed.Length, new ParallelOptions { MaxDegreeOfParallelism = par }, i =>
                {
                    if (bwSTEM.CancellationPending) return;
                    int u = computed[i], q = units[u][0], n = qEntryK[q].Length;
                    if (n < 2) return;
                    var pos = new Dictionary<int, int>(n);
                    for (int e1 = 0; e1 < n; e1++) pos[qEntryK[q][e1]] = e1;
                    // 辺 e → p[e] (k_{p[e]} = T k_e で補間とレンズが同じ。写らないエントリは −1)。J(p[e]) = c·J(e) はエントリの組ごとに成り立つので、
                    //  円の縁で写らないエントリがあっても、写る組の辺だけで軌道 (連結成分) を作ればよい (写らないエントリは自分だけの成分 = 畳まない)
                    var perms = new List<(int[] P, int[] Inv, Complex C)>();
                    for (int o = 0; o < nOps; o++)
                    {
                        var (img, c) = imageOf(u, o);
                        if (img != u) continue;
                        var dm = dirFull[o];
                        var p = new int[n]; var inv = new int[n]; Array.Fill(inv, -1);
                        int moved = 0;
                        for (int e1 = 0; e1 < n; e1++)
                        {
                            p[e1] = pos.TryGetValue(dm[qEntryK[q][e1]], out var e2) && sameInterp(q, e1, q, e2, dm) && sameLenz(q, e1, q, e2) ? e2 : -1;
                            if (p[e1] >= 0) { inv[p[e1]] = e1; if (p[e1] != e1 || (c - 1).Magnitude > 1e-9) moved++; }
                        }
                        if (moved > 0 && unitMaps(u, o, c, b1.Value, b2.Value)) perms.Add((p, inv, c));
                    }
                    if (perms.Count == 0) return;
                    var phi = new Complex[n]; var seen = new bool[n]; var stack = new Stack<int>();
                    var reps = new List<(int E, Complex W)>();
                    for (int e0 = 0; e0 < n; e0++)
                    {
                        if (seen[e0]) continue;
                        seen[e0] = true; phi[e0] = 1; stack.Push(e0);
                        bool vanishes = false; Complex wsum = 0;
                        while (stack.Count > 0)
                        {
                            var e1 = stack.Pop(); wsum += phi[e1];
                            foreach (var (p, inv, c) in perms)
                                for (int dir = 0; dir < 2; dir++) // 順の辺 (φ·c) と逆の辺 (φ/c = φ·conj(c))
                                {
                                    int e2 = dir == 0 ? p[e1] : inv[e1];
                                    if (e2 < 0) continue;
                                    var ph = dir == 0 ? c * phi[e1] : Conjugate(c) * phi[e1];
                                    if (!seen[e2]) { seen[e2] = true; phi[e2] = ph; stack.Push(e2); }
                                    else if (!((phi[e2] - ph).Magnitude <= 1e-9)) vanishes = true;
                                }
                        }
                        if (!vanishes && wsum.Magnitude > 1e-9) reps.Add((e0, wsum));
                    }
                    var K = new int[reps.Count]; var N4 = new int[reps.Count * 4]; var R4 = new double[reps.Count * 4]; var Lz = new Complex[reps.Count * dLen];
                    for (int r = 0; r < reps.Count; r++)
                    {
                        var (e1, w) = reps[r];
                        K[r] = qEntryK[q][e1];
                        Array.Copy(qEntryN4[q], e1 * 4, N4, r * 4, 4);
                        Array.Copy(qEntryR4[q], e1 * 4, R4, r * 4, 4);
                        for (int d = 0; d < dLen; d++) Lz[r * dLen + d] = qEntryLenz[q][e1 * dLen + d] * w;
                    }
                    folded[i] = (K, N4, R4, Lz);
                });
                if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
                if (folded.Any(f => f != null))
                {
                    (tdsEntK, tdsEntN4, tdsEntR4, tdsEntLenz) = ((int[][])qEntryK.Clone(), (int[][])qEntryN4.Clone(), (double[][])qEntryR4.Clone(), (Complex[][])qEntryLenz.Clone());
                    for (int i = 0; i < computed.Length; i++)
                    {
                        int q = units[computed[i]][0];
                        tdsFoldColsBefore += qEntryK[q].Length;
                        if (folded[i] is not { } f) { tdsFoldColsAfter += qEntryK[q].Length; continue; }
                        (tdsEntK[q], tdsEntN4[q], tdsEntR4[q], tdsEntLenz[q]) = f;
                        tdsFoldColsAfter += f.K.Length; tdsFoldUnits++;
                    }
                }
            }
        }
        if (nativeHelpersEnabled) total = _thick.Sum(e => e.Length) * ((tdsUnits?.Length ?? activeQCount) + (U_ion is not null ? activeQCount : 0)); //261210Cl 追加: slice-major の進捗 (TDS は単位ごと、EDX は q ごと)
        if (StemEnv("RECIPRO_STEM_TDS_LOG") == "1") // 研究用 (BetheBench の記録): 行列積の単位の数 // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            // Console.Error.WriteLine($"[STEM TDS] q {activeQCount}, layer groups {tdsLayerGroups?.Length ?? activeQCount}, solved {tdsSolvedUnits} (orbit ops: {(tdsOrbitOps == "" ? "none" : tdsOrbitOps)}; rejected by U {tdsOrbitRejected}, entry mismatches {tdsEntryMismatch}), path {(useUStream ? "q-major" : "slice-major")}"); // 261210Cl 変更前
            Console.Error.WriteLine($"[STEM TDS] q {activeQCount}, layer groups {tdsLayerGroups?.Length ?? activeQCount}, solved {tdsSolvedUnits} (orbit ops: {(tdsOrbitOps == "" ? "none" : tdsOrbitOps)}; rejected by U {tdsOrbitRejected}, entry mismatches {tdsEntryMismatch}), " +
                $"folded units {tdsFoldUnits} (columns {tdsFoldColsBefore} -> {tdsFoldColsAfter}), path {(useUStream ? "q-major" : "slice-major")}"); //261210Cl 変更: 畳みの列の数
        if (StemEnv("RECIPRO_STEM_TDS_LOG") == "1") // 261210Cl 追加 (研究用、①): 層の対称消滅 // 261212Cl 変更 (束 S1.4、C7): 受理のときに読んだ値 (旧 Environment.GetEnvironmentVariable)
            Console.Error.WriteLine($"[STEM TDS] extinct layers {tdsExtinctLayers} (units dropped {tdsExtinctUnits})");

        var PiecewiseQuadrature = true;
        if (PiecewiseQuadrature)
        #region 区分求積法アルゴリズム
        {
            // report(StemStage.InelasticQ, 0);//260802Cl 型付き進捗へ //261210Cl 変更前: 層のまとめの前へ移した

            // 各厚みを、指定された厚み程度で切り分ける 260711Cl: EVD 前へ移動 (_thick/tStep/sliceOffset/sliceTotal は上で構築済み)

            // あらかじめeVecにαを掛けておく。260711Cl: EVD ラムダ内 (計算直後) へ移動したため不要 (全 eVec の cold sweep を除去)

            #region 各種変数の設定
            //var tc_k = GC.AllocateUninitializedArray<Complex>(tc.Length * bLen);//260711Cl 変更前
            var tc_k = useAllSliceTc ? null : GC.AllocateUninitializedArray<Complex>(tc.Length * bLen);//260711Cl 変更: 全-slice 物化時は EVD 時に tcSlice へ生成済みのため不要
            //var validTc = list.Where(e1 => e1 is not null).SelectMany(e2 => e2.SelectMany(e3 => e3.N)).Distinct().ToList().AsParallel();//260711Cl 変更前
            // var validTc = useAllSliceTc ? null : list.Where(e1 => e1 is not null).SelectMany(e2 => e2.SelectMany(e3 => e3.N)).Distinct().ToList().AsParallel();//260711Cl 変更: 旧経路 (GenerateTC 再生成) 専用のため全-slice 物化時は構築しない (codex 指摘) // 261210Cl 変更前
            //261210Cl 変更 (codex2 第 16 回 (a)): native (_STEM_InelasticQ) が読む列は近傍 N4 と入射の列 K (エントリを持つ方向) の和集合。div 132 では K は N4 に含まれていたが一般には保証がない
            // var validTc = useAllSliceTc ? null : list.Select((e1, k) => (e1, k)).Where(p => p.e1 is { Count: > 0 }).SelectMany(p => p.e1.SelectMany(e3 => e3.N).Append(p.k)).Distinct().ToList().AsParallel(); // 261210Cl 変更前 (並列の本数を指定する前)
            var validTc = useAllSliceTc ? null : list.Select((e1, k) => (e1, k)).Where(p => p.e1 is { Count: > 0 }).SelectMany(p => p.e1.SelectMany(e3 => e3.N).Append(p.k)).Distinct().ToList().AsParallel().WithDegreeOfParallelism(thread); //261210Cl 並列の本数 thread
            //261210Cl 追加 (上の symRegen): 作り直す方向 = 使う方向の代表 (代表が使う方向に入っていなくても作る)、写す方向 = 使う方向のうち代表でないもの
            // var symRegenSet = symRegen ? validTc.Select(k => symRepOf[k]).Distinct().ToArray().AsParallel() : null; // 261210Cl 変更前
            var symRegenSet = symRegen ? validTc!.Select(k => symRepOf![k]).Distinct().ToArray().AsParallel().WithDegreeOfParallelism(thread) : null; //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            var symRegenMap = symRegen ? validTc!.Where(k => symRepOf![k] != k).ToArray() : null;
            // var total = _thick.Sum(e => e.Length) * tcPArray.Length; // 260610Cl 変更前: k 単位の進捗だった
            #endregion

            //260801Cl: qEntry 構築 (旧 ここ) は EDX 別qパスからも参照するため区分求積ブロックの外 (PiecewiseQuadrature 宣言の直前) へ hoist した (設計書 §5.7-1。構築内容・順序は不変)
            count = 0;


            #region メインのループ
            var sumLen = qList.Count * dLen; // 260402Cl ArrayPool 化
            var threadLocalExpKgz = new ThreadLocal<Complex[]?>(() => null, true); // (260402Ch) 非 Eigen 経路の指数配列はスレッド単位で再利用する
            var threadLocalExpLambda = new ThreadLocal<Complex[]?>(() => null, true); // (260402Ch)
            var threadLocalSumTmp = new ThreadLocal<Complex[]?>(() => null, true); // (260403Ch) 非弾性項の一時配列をスレッドごとに再利用する
            var threadLocalTcKq = new ThreadLocal<Complex[]?>(() => null, true); // (260403Ch)
            using var threadLocalUEff = new ThreadLocal<Complex[]>(() => GC.AllocateUninitializedArray<Complex>(bLen2)); //261210Cl 追加: slice-major で層をまとめた群の U_eff
            try
            {
                //260711Cl 追加 (Phase4 q-major U streaming, codex 設計): q 外側並列 × segment/slice 内側順次。
                //Uq[N²] を rent → 全 segment×slice を消費 → 返却、で U の全 q 保持 (Q×N²) が同時 worker 数×N² に減る。
                //sumD の slice 加算順・segment 累積順 (I_Inel[t] = sumD*coeff + I_Inel[t-1]) は旧経路と同一なので q ごとに数値等価。
                //active q (qEntryK 非 null) のみ処理するため、旧経路で発生していた inactive q の U 生成も消える
                if (useUStream)
                    //260802Cl 変更: 中身は AccumulateInelasticQ へ移した (EDX 側と逐語一致していたため)
                    // AccumulateInelasticQ((qIndex, Uq) => fillUq(qIndex, Uq, 0), I_Inel, StemStage.InelasticQ); //261210Cl 変更前
                    // AccumulateInelasticQ((qIndex, Uq) => fillUq(qIndex, Uq, 0), I_Inel, StemStage.InelasticQ, layerGroups: tdsUnits); //261210Cl 変更: 層をまとめ、対称で写す単位は除く (写しは下の厚さのループの後) // 261210Cl 変更前 (畳みの前)
                    AccumulateInelasticQ((qIndex, Uq) => fillUq(qIndex, Uq, 0), I_Inel, StemStage.InelasticQ, layerGroups: tdsUnits, entries: (tdsEntK, tdsEntN4, tdsEntR4, tdsEntLenz)); //261210Cl 変更: 単位の中のエントリを対称で畳む (tdsFold)
                else
                for (int t = 0; t < Thicknesses.Length; t++)
                {
                    //var sum = new Complex[qList.Count * dLen];//ゼロ初期化が必要 // 260402Cl 変更前
                    var sum = Shared.Rent(sumLen); // 260402Cl ArrayPool 化
                    Array.Clear(sum, 0, sumLen); // ゼロ初期化が必要 (+=で累積)
                    //260802Cl 追加: EDX も同じ slice ループで積む (TDS と同じ形・同じ native 呼び出し)
                    var sumEdx = U_ion?.Select(_ => Shared.Rent(sumLen)).ToArray();
                    if (sumEdx is not null) foreach (var se in sumEdx) Array.Clear(se, 0, sumLen);
                    try
                    {
                        //foreach (var thickness in _thick[t]) //260711Cl 変更前: 全-slice 物化で global slice index が要るため索引ループ化
                        for (int si = 0; si < _thick[t].Length; si++)
                        {
                            var thickness = _thick[t][si];
                            var sliceTc = useAllSliceTc ? tcSlice![sliceOffset[t] + si] : tc_k;//260711Cl この slice の透過係数バッファ (物化済み / 旧経路は下の ForAll で再生成)
                            // if (bwSTEM.CancellationPending) return; // 261210Cl 変更前: 本体から e.Cancel を立てずに戻り、完了の側が取り消しを成功として扱いえた (codex2 第 12 回 (A))
                            if (bwSTEM.CancellationPending) { e.Cancel = true; return; } // 261210Cl 変更

                            #region まず厚み_thick[t][_t]における透過係数_tc_kを計算 (260711Cl: 全-slice 物化時は EVD 時に生成済みのため skip)
                            //validTc = validTc.WithDegreeOfParallelism(1);
                            if (!useAllSliceTc)
                            // validTc.ForAll(kIndex => //261210Cl 変更前
                            (symRegenSet ?? validTc!).ForAll(kIndex => //261210Cl 変更: 対称を使うときは代表の方向だけ作り直す (残りは下で写す)
                            {
                                //if (EigenEnabled) //260711Cl 変更前: mutable static の再読 (codex 指摘)
                                if (nativeHelpersEnabled)
                                {
                                    fixed (Complex* _tc_k = tc_k, _eVal = eVal[kIndex], _eVec = eVec[kIndex])
                                    // fixed (double* _kg_z = kg_z[kIndex]) // 261111Cl 変更前
                                    fixed (double* _kg_z = kgzSlice[kIndex]) // 261111Cl 変更: スライスの透過係数は共通の搬送波だけ (既定)
                                        // NativeWrapper.GenerateTC1(bLen, thickness, _kg_z, _eVal, _eVec, _tc_k + kIndex * bLen); // 260610Cl 変更前: 呼び出しごとに Eigen Vec 2本を heap 確保し、diag×M の一時行列も生じ得た
                                        NativeWrapper.GenerateTC1B(bLen, thickness, _kg_z, _eVal, _eVec, _tc_k + kIndex * bLen); // 260610Cl 変更 (Phase2 候補M): thread_local workspace + a⊙(M·b) 評価順 (数学的に同一・丸めのみ僅差)
                                }
                                else
                                {
                                    var expKgz = threadLocalExpKgz.Value ??= Shared.Rent(bLen); // (260403Ch) bLen はこの呼び出し中で固定

                                    var expLambda = threadLocalExpLambda.Value ??= Shared.Rent(bLen); // (260403Ch) bLen はこの呼び出し中で固定

                                    for (int i = 0; i < bLen; i++)
                                    {
                                        // expKgz[i] = Exp(TwoPiI * kg_z[kIndex][i] * thickness); // 261111Cl 変更前
                                        expKgz[i] = Exp(TwoPiI * kgzSlice[kIndex][i] * thickness); // 261111Cl 変更: スライスの透過係数は共通の搬送波だけ (既定)
                                        expLambda[i] = Exp(TwoPiI * eVal[kIndex][i] * thickness);
                                        tc_k![kIndex * bLen + i] = 0;
                                    }

                                    for (int g = 0; g < bLen; g++)
                                        for (int j = 0; j < bLen; j++)
                                            tc_k![kIndex * bLen + g] += eVec[kIndex][j * bLen + g] * expKgz[g] * expLambda[j];
                                }
                            });
                            #endregion
                            // 261118Cl 追加 (codex2 第 10 回): 作り直したこのスライスの透過係数 (検査した V·diag(α) から作る値) の有限性を、非弾性の計算に渡す前に確かめる
                            //   (場所 = 方向・厚さの番号。スライスの番号は文に)
                            if (symRegenMap != null) //261210Cl 追加: 代表でない方向へ写す (全スライスの経路の tcSlice の写しと同じ式。方向 i は自分の列だけを書き、代表の列は読むだけ)
                                // Parallel.ForEach(symRegenMap, i => // 261210Cl 変更前
                                Parallel.ForEach(symRegenMap, stemParallel, i => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                                {
                                    int r = symRepOf![i];
                                    var bm = symOps[symOpOf![i]].BeamMap; var ph = symBeamPh![symOpOf[i]];
                                    for (int b = 0; b < bLen; b++) tc_k![i * bLen + bm[b]] = tc_k[r * bLen + b] * ph[bm[b]];
                                });
                            if (!useAllSliceTc)
                            {
                                stemRegeneratedSliceHook?.Invoke(tc_k!, t, si);
                                //261210Cl 追加 (codex2 第 16 回 (b)): 検査は並列で異常の有無だけを見て、あるときだけ下の逐次のループで最初の失敗を報告する (単スレッドの検査が N80 で約 0.2 s)
                                // if (validTc!.Any(kIndex => { for (int b = 0; b < bLen; b++) if (!double.IsFinite(tc_k![kIndex * bLen + b].Real) || !double.IsFinite(tc_k[kIndex * bLen + b].Imaginary)) return true; return false; })) // 261230Cl 変更前
                                if (validTc!.Any(kIndex => { for (int b = 0; b < bLen; b++) if (!IsFinite(tc_k![kIndex * bLen + b])) return true; return false; })) // 261230Cl 変更 (Complex.IsFinite)
                                foreach (var kIndex in validTc!)
                                    for (int b = 0; b < bLen; b++)
                                        // if (!double.IsFinite(tc_k![kIndex * bLen + b].Real) || !double.IsFinite(tc_k[kIndex * bLen + b].Imaginary)) // 261230Cl 変更前
                                        if (!IsFinite(tc_k![kIndex * bLen + b])) // 261230Cl 変更
                                            throw StemFailed(new NumericFailure(0, kIndex, NumericStage.ValueCheck, NativeWrapper.NativeSolveStatus.NonFiniteOutput, null, t), BeamDirections[kIndex]!,
                                                $"non-finite regenerated transmission coefficient of beam #{b} at slice #{si} of thickness #{t}; ");
                            }

                            //if (EigenEnabled) //260711Cl 変更前: mutable static の再読 (codex 指摘)
                            if (nativeHelpersEnabled)
                            {
                                // 260610Cl 変更 (Phase2 候補A): 旧実装はエントリ (k,q) ごとに BlendAndConjugate + RowVec_SqMat_ColVec の
                                //   P/Invoke 2回 (メモリバウンド GEMV ×数百万回) + per-qIndex lock で sum へ累積していた。
                                //   q 単位の native API _STEM_InelasticQ (W_q=U_q×TC_sub を列タイル GEMM → エントリごとに 4 dot →
                                //   sumD[d] += tmp·lenz まで native 内で完結) へ置換。sum の q スライスは q 専有なのでロック不要。
                                //   総和順序の入れ替えのみで数学的に等価 (BetheBench で検証)。旧経路は下の else (非 Eigen fallback) に残存。
                                // Parallel.For(0, qList.Count, qIndex => //261210Cl 変更前
                                //261210Cl 変更 (層のまとめと q の軌道を slice-major にも。画面の既定の N80 はこの経路): TDS は行列積の単位 (tdsUnits) ごと。
                                //  写す単位は回さない (厚さのループの後で写す)。まとめた群は worker の作業域に U_eff = Σ_l w_l(t, si)·U_l を作り、代表の sum へ直接積む。
                                //  EDX は q ごとの下の別のループ
                                // Parallel.For(0, tdsUnits?.Length ?? qList.Count, item => // 261210Cl 変更前
                                Parallel.For(0, tdsUnits?.Length ?? qList.Count, stemParallel, item => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                                {
                                    if (tdsUnits != null && tdsUnits[item].Length > 1) //261210Cl 追加
                                    {
                                        if (bwSTEM.CancellationPending) return;
                                        var members = tdsUnits[item];
                                        int rep = members[0];
                                        var uEff = threadLocalUEff.Value!;
                                        var w0 = DepthWeight(rep, t, si);
                                        for (int i = 0, o0 = rep * bLen2; i < bLen2; i++) uEff[i] = w0 * U![o0 + i];
                                        for (int l = 1; l < members.Length; l++)
                                        {
                                            var wl = DepthWeight(members[l], t, si);
                                            for (int i = 0, ol = members[l] * bLen2; i < bLen2; i++) uEff[i] += wl * U![ol + i];
                                        }
                                        // fixed (Complex* _tcG = sliceTc, _uG = uEff, _sumG = sum, _lenzG = qEntryLenz[rep]) // 261210Cl 変更前
                                        // fixed (int* _kG = qEntryK[rep], _n4G = qEntryN4[rep]) // 261210Cl 変更前
                                        // fixed (double* _r4G = qEntryR4[rep]) // 261210Cl 変更前
                                        //     NativeWrapper.STEM_InelasticQ(bLen, dLen, qEntryK[rep].Length, _uG, _tcG, _kG, _n4G, _r4G, _lenzG, _sumG + rep * dLen); // 261210Cl 変更前
                                        if (tdsEntK[rep].Length > 0) //261210Cl 変更: 畳んだエントリ (tdsFold。軌道がすべて消えた単位は寄与 0)
                                        fixed (Complex* _tcG = sliceTc, _uG = uEff, _sumG = sum, _lenzG = tdsEntLenz[rep])
                                        fixed (int* _kG = tdsEntK[rep], _n4G = tdsEntN4[rep])
                                        fixed (double* _r4G = tdsEntR4[rep])
                                            NativeWrapper.STEM_InelasticQ(bLen, dLen, tdsEntK[rep].Length, _uG, _tcG, _kG, _n4G, _r4G, _lenzG, _sumG + rep * dLen);
                                        if (Interlocked.Increment(ref count) % 100 == 0) report(StemStage.InelasticQ, (double)count / total);
                                        return;
                                    }
                                    var qIndex = tdsUnits != null ? tdsUnits[item][0] : item; //261210Cl 追加
                                    // var entryCount = qEntryK[qIndex]?.Length ?? 0; // 261210Cl 変更前
                                    var entryCount = tdsEntK[qIndex]?.Length ?? 0; //261210Cl 変更: 畳んだエントリ (tdsFold)
                                    if (entryCount == 0 || bwSTEM.CancellationPending) return;
                                    //261111Cl 追加: q_n ≠ 0 ではスライス 1 枚分を一時の領域に積み、深さの位相の重みを掛けて足す (q_n = 0 では直接)
                                    var weighted = qN[qIndex] != 0;
                                    var w = weighted ? DepthWeight(qIndex, t, si) : 1;
                                    var tmpArr = weighted ? new Complex[dLen] : null;//スライス 1 枚分 (dLen = 焦点の数に上限が無いのでヒープに置く)
                                    //fixed (Complex* _tc_k = tc_k, _U = U, _sum = sum, _lenz = qEntryLenz[qIndex]) //260711Cl 変更前
                                    // fixed (Complex* _tc_k = sliceTc, _U = U, _sum = sum, _lenz = qEntryLenz[qIndex], tmpD = tmpArr)//260711Cl 変更: 全-slice 物化時は物化済みバッファ、旧経路では tc_k (sliceTc==tc_k) //261111Cl tmpD を追加 // 261210Cl 変更前
                                    // fixed (int* _k = qEntryK[qIndex], _n4 = qEntryN4[qIndex]) // 261210Cl 変更前
                                    // fixed (double* _r4 = qEntryR4[qIndex]) // 261210Cl 変更前
                                    fixed (Complex* _tc_k = sliceTc, _U = U, _sum = sum, _lenz = tdsEntLenz[qIndex], tmpD = tmpArr) //261210Cl 変更: 畳んだエントリ (tdsFold)
                                    fixed (int* _k = tdsEntK[qIndex], _n4 = tdsEntN4[qIndex])
                                    fixed (double* _r4 = tdsEntR4[qIndex])
                                    {
                                        // NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _U + qIndex * bLen2, _tc_k, _k, _n4, _r4, _lenz, _sum + qIndex * dLen); // 261111Cl 変更前
                                        NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _U + qIndex * bLen2, _tc_k, _k, _n4, _r4, _lenz, weighted ? tmpD : _sum + qIndex * dLen); // 261111Cl 変更
                                        if (weighted) // 261111Cl 追加
                                            for (int d = 0; d < dLen; d++) { _sum[qIndex * dLen + d] += tmpD[d] * w; tmpD[d] = 0; }
                                    }
                                    //261210Cl 変更前 (EDX は下の q ごとの別のループへ移した。中身は同じ):
                                    // //260802Cl 追加: 同じ slice・同じ透過係数で EDX チャネルも積む。native 呼び出しは TDS と同一で、
                                    // //違うのは U (U_ion[ch]) と出力先 (sumEdx[ch]) だけ
                                    // if (U_ion is not null)
                                    //     for (int ch = 0; ch < U_ion.Length; ch++)
                                    //         fixed (Complex* _tcE = sliceTc, _Ui = U_ion[ch], _sumE = sumEdx[ch], _lenzE = qEntryLenz[qIndex], tmpE = tmpArr) //261111Cl tmpE を追加
                                    //         fixed (int* _kE = qEntryK[qIndex], _n4E = qEntryN4[qIndex])
                                    //         fixed (double* _r4E = qEntryR4[qIndex])
                                    //         {
                                    //             // NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _Ui + qIndex * bLen2, _tcE, _kE, _n4E, _r4E, _lenzE, _sumE + qIndex * dLen); // 261111Cl 変更前
                                    //             NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _Ui + qIndex * bLen2, _tcE, _kE, _n4E, _r4E, _lenzE, weighted ? tmpE : _sumE + qIndex * dLen); // 261111Cl 変更
                                    //             if (weighted) // 261111Cl 追加
                                    //                 for (int d = 0; d < dLen; d++) { _sumE[qIndex * dLen + d] += tmpE[d] * w; tmpE[d] = 0; }
                                    //         }
                                    if (Interlocked.Increment(ref count) % 100 == 0) report(StemStage.InelasticQ, (double)count / total);//状況を報告 //260802Cl 型付き進捗へ
                                });
                                //260802Cl 追加: 同じ slice・同じ透過係数で EDX チャネルも積む。native 呼び出しは TDS と同一で、
                                //違うのは U (U_ion[ch]) と出力先 (sumEdx[ch]) だけ
                                //261210Cl 変更: TDS のループ (単位ごと) から分けて q ごとに回す
                                if (U_ion is not null)
                                    // Parallel.For(0, qList.Count, qIndex => // 261210Cl 変更前
                                    Parallel.For(0, qList.Count, stemParallel, qIndex => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                                    {
                                        var entryCount = qEntryK[qIndex]?.Length ?? 0;
                                        if (entryCount == 0 || bwSTEM.CancellationPending) return;
                                        var weighted = qN[qIndex] != 0;
                                        var w = weighted ? DepthWeight(qIndex, t, si) : 1;
                                        var tmpArr = weighted ? new Complex[dLen] : null;
                                        for (int ch = 0; ch < U_ion.Length; ch++)
                                            fixed (Complex* _tcE = sliceTc, _Ui = U_ion[ch], _sumE = sumEdx![ch], _lenzE = qEntryLenz[qIndex], tmpE = tmpArr) //261111Cl tmpE を追加
                                            fixed (int* _kE = qEntryK[qIndex], _n4E = qEntryN4[qIndex])
                                            fixed (double* _r4E = qEntryR4[qIndex])
                                            {
                                                NativeWrapper.STEM_InelasticQ(bLen, dLen, entryCount, _Ui + qIndex * bLen2, _tcE, _kE, _n4E, _r4E, _lenzE, weighted ? tmpE : _sumE + qIndex * dLen); // 261111Cl 変更
                                                if (weighted) // 261111Cl 追加
                                                    for (int d = 0; d < dLen; d++) { _sumE[qIndex * dLen + d] += tmpE[d] * w; tmpE[d] = 0; }
                                            }
                                        if (Interlocked.Increment(ref count) % 100 == 0) report(StemStage.InelasticQ, (double)count / total);
                                    });
                            }
                            else // 260610Cl: 非 Eigen (managed fallback) は従来経路のまま (内側の if (nativeHelpersEnabled) 分岐は到達しない。261230Cl 訂正)
                            tcP.ForAll(kIndex =>
                            {
                                var sumTmpLength = list[kIndex].Count * dLen;
                                var sumTmp = threadLocalSumTmp.Value;
                                if (sumTmp is null || sumTmp.Length < sumTmpLength)
                                {
                                    if (sumTmp != null)
                                        Shared.Return(sumTmp); // (260403Ch)
                                    // Complex[] sumTmp = Shared.Rent(list[kIndex].Count * dLen), tc_kq = Shared.Rent(bLen); // (260403Ch) 変更前
                                    sumTmp = Shared.Rent(sumTmpLength); // (260403Ch) スレッドごとの一時バッファを使い回す
                                    threadLocalSumTmp.Value = sumTmp; // (260403Ch)
                                }

                                var tc_kq = threadLocalTcKq.Value ??= Shared.Rent(bLen); // (260403Ch) bLen はこの呼び出し中で固定

                                fixed (Complex* _tc_k = tc_k, _U = U, _tc_kq = tc_kq)
                                    for (int i = 0; i < list[kIndex].Count; i++)
                                    {
                                        Complex tmp;
                                        var (qIndex, n, r, lenz) = list[kIndex][i];
                                        //厚み_thick[t][_t]における透過係数_tc_kqを計算
                                        //if (EigenEnabled) //260711Cl 変更前: mutable static の再読 (codex 指摘)
                                        if (nativeHelpersEnabled)
                                        {
                                            NativeWrapper.BlendAndConjugate(bLen, _tc_k + n[0] * bLen, _tc_k + n[1] * bLen, _tc_k + n[2] * bLen, _tc_k + n[3] * bLen, r[0], r[1], r[2], r[3], _tc_kq);
                                            tmp = NativeWrapper.RowVec_SqMat_ColVec(bLen, _tc_kq, _U + qIndex * bLen2, _tc_k + kIndex * bLen);
                                        }
                                        else
                                        {
                                            MathNet.Numerics.LinearAlgebra.Vector<Complex> tc_kq_vec = new DVec(bLen);
                                            for (int j = 0; j < 4; j++)
                                                tc_kq_vec += (new DVec(tc_k![(n[j] * bLen)..((n[j] + 1) * bLen)]).Conjugate() * r[j]);
                                            tmp = tc_kq_vec * (new DMat(bLen, bLen, U![(qIndex * bLen2)..((qIndex + 1) * bLen2)]) * new DVec(tc_k![(kIndex * bLen)..((kIndex + 1) * bLen)]));
                                        }
                                        if (qN[qIndex] != 0) tmp *= DepthWeight(qIndex, t, si);//261111Cl 追加: 深さの位相の重み
                                        for (int dIndex = 0; dIndex < dLen; dIndex++)
                                            sumTmp[i * dLen + dIndex] = tmp * lenz[dIndex];
                                    }
                                // 260420Cl 変更: per-qIndex ロック化 (詳細は qIndexLocks 初期化箇所)
                                {
                                    var lst = list[kIndex];
                                    var cnt = lst.Count;
                                    for (int i = 0; i < cnt; i++)
                                    {
                                        var qIdx = lst[i].qIndex;
                                        lock (qIndexLocks[qIdx])
                                            for (int d = 0; d < dLen; d++)
                                                sum[qIdx * dLen + d] += sumTmp[i * dLen + d];
                                    }
                                }
                                // lock (lockObj1) // 260420Cl 旧実装
                                //     for (int i = 0; i < list[kIndex].Count; i++)
                                //         for (int d = 0; d < dLen; d++)
                                //             sum[list[kIndex][i].qIndex * dLen + d] += sumTmp[i * dLen + d];

                                if (Interlocked.Increment(ref count) % 1000 == 0) report(StemStage.InelasticQ, (double)count / total);//状況を報告 //260802Cl 型付き進捗へ
                            });

                        }

                        var coeff = 2 * Math.PI / kvac * tStep[t];
                        // Parallel.For(0, qList.Count, qIndex => // 261210Cl 変更前
                        Parallel.For(0, qList.Count, stemParallel, qIndex => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
                        {
                            for (int dIndex = 0; dIndex < dLen; dIndex++)
                            {
                                I_Inel[qIndex, t, dIndex] = sum[qIndex * dLen + dIndex] * coeff;
                                if (t > 0)
                                    I_Inel[qIndex, t, dIndex] += I_Inel[qIndex, t - 1, dIndex];
                            }
                            //260802Cl 追加: EDX も TDS と同じ式で厚み方向へ累積する
                            if (U_ion is not null)
                                for (int ch = 0; ch < U_ion.Length; ch++)
                                    for (int dIndex = 0; dIndex < dLen; dIndex++)
                                    {
                                        I_EdxAll[ch][qIndex, t, dIndex] = sumEdx![ch][qIndex * dLen + dIndex] * coeff;
                                        if (t > 0)
                                            I_EdxAll[ch][qIndex, t, dIndex] += I_EdxAll[ch][qIndex, t - 1, dIndex];
                                    }
                        });
                    }
                    finally
                    {
                        Shared.Return(sum); // (260402Ch) cancel / 例外時も返却する
                        if (sumEdx is not null) foreach (var se in sumEdx) Shared.Return(se);//260802Cl 追加
                    }
                }
                //261210Cl 追加: 対称で写す単位 I(Tq) = c·I(q) (まとめた群は群の和どうし)。全厚さの累積の後に、たどった順 (親が先) で
                if (!bwSTEM.CancellationPending)
                    foreach (var (qDst, qSrc, cPh) in tdsDerived)
                        for (int t = 0; t < tLen; t++)
                            for (int d = 0; d < dLen; d++)
                                I_Inel[qDst, t, d] = cPh * I_Inel[qSrc, t, d];
            }
            finally
            {
                foreach (var expKgz in threadLocalExpKgz.Values.OfType<Complex[]>()) // (260403Ch)
                    Shared.Return(expKgz);
                foreach (var expLambda in threadLocalExpLambda.Values.OfType<Complex[]>())
                    Shared.Return(expLambda);
                foreach (var sumTmp in threadLocalSumTmp.Values.OfType<Complex[]>())
                    Shared.Return(sumTmp);
                foreach (var tcKq in threadLocalTcKq.Values.OfType<Complex[]>())
                    Shared.Return(tcKq);
                threadLocalExpKgz.Dispose(); // (260402Ch)
                threadLocalExpLambda.Dispose(); // (260402Ch)
                threadLocalSumTmp.Dispose(); // (260403Ch)
                threadLocalTcKq.Dispose(); // (260403Ch)
            }

            #endregion
            #endregion

        }
        if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
        #endregion

        //261111Cl 追加 (研究用、既定 null): 深さの積分の解析的な検算 (固有ベクトルを保持している旧来の経路のときだけ)
        // if (StemDepthResearchHook is { } depthHook && !useAllSliceTc && eVec.Any(v => v is not null)) // 261210Cl 変更前
        if (depthResearchHook is { } depthHook && !useAllSliceTc && eVec.Any(v => v is not null)) // 261210Cl 変更: 初めに読んだ値 (codex2 第 16 回 (a))
            depthHook(new StemDepthResearchData(bLen, dLen, Thicknesses, kvac, eVal, eVec, [.. k_vec.Select(v => Surface * v)], qN,
                qEntryK, qEntryN4, qEntryR4, qEntryLenz, (q, u) => fillUq(q, u, 0), I_Inel, depthPhase));

        //260802Cl 追加 (作者指示: 物理としての正しさを優先): 弾性・TDS にも設計書 §3.4 の規律を適用する。
        //像 I(r) は実数の強度なので、そのフーリエ係数は I(−q)=I(q)* を**厳密に**満たさなければならない。
        //破れるのは k+q の振幅を有限方向格子から 4 点 bilinear 補間で得ているからで、非対称は O(h²) の純粋な数値誤差。
        //従って Σ_q I(q)e^{2πiq·r} の虚部には物理的内容が無い。ここでは残差を実測して記録するだけで、値は変えない
        //(合成側で .Real を取るのが直交射影であり、q 集合が ±完備なら「対称化してから合成」と数学的に同一なので、
        //  配列そのものを書き換える必要はない)。EDX と違い hard fail はしない: 残差が大きいのは欠陥ではなく
        //  ユーザーが選んだ角度分解能が粗いという意味なので、報告してユーザーの判断に委ねる。
        var qIndexOfAll = new Dictionary<(int, int, int), int>(qList.Count);
        for (int i = 0; i < qList.Count; i++) qIndexOfAll[qList[i].Index] = i;
        //261210Cl シグネチャ変更 (projected を追加)。旧: static (double Herm, double Q0Imag) MeasureHermitian(Complex[,,] iq, List<Beam> qs, Dictionary<(int, int, int), int> indexOf, int tLen2, int dLen2)
        // 261221Ch 変更前
        // static (double Herm, double Q0Imag) MeasureHermitian(Complex[,,] iq, List<Beam> qs,
            // Dictionary<(int, int, int), int> indexOf, int tLen2, int dLen2, bool projected = false)
        int qZeroIndex = qList.FindIndex(e1 => e1.Index == (0, 0, 0));
        int qLen = qList.Count, tdLen = Thicknesses.Length * dLen;
        // 261221Ch 追加: [q,t,d] の後ろの 2 軸は連続。弾性と EDX で同じ辞書を使い、コピーせずに検査する。
        (double Herm, double Q0Imag, double Scale) MeasureHermitian(Complex[,,] iq, IonizationChannelSpec? channel = null, int incident = 0)
        {
            // 261221Ch 追加
            ReadOnlySpan<Complex> Coefficients(int q, bool reverse)
            {
                var (h, k, l) = qList[q].Index;
                if (reverse && !qIndexOfAll.TryGetValue((-h, -k, -l), out q)) return default;
                return MemoryMarshal.CreateReadOnlySpan(ref iq[q, 0, 0], tdLen);
            }
            return MeasureStemResidual(qLen, qZeroIndex, new double[tdLen], Coefficients, channel, incident, () => bwSTEM.CancellationPending);
        }

        // 261221Ch 追加: TDS は投影してから測る。
        static (double Herm, double Q0Imag) MeasureProjectedHermitian(Complex[,,] iq, List<Beam> qs, int tLen2, int dLen2)
        {
            //261210Cl 追加 (codex2 第 14 回): projected なら、像が見る面内の成分 F(q_xy) = Σ_{q_xy が同じ q} I(q) で測る (キーは 10⁻⁶ nm⁻¹ の丸め。
            //  Round は符号に対称なので −q_xy のキーは符号を変えたもの)。TDS の I(q) は層のまとめ (群の和を代表の q に入れる) と q の軌道で q ごとの値が
            //  変わるが、F は丸めの範囲で変わらない。分母は max|F|、q_xy = 0 の虚部は F(0) の虚部
            // 261221Ch 変更前
            // if (projected)
            // {
            int n = tLen2 * dLen2;
            var F = new Dictionary<(long, long), Complex[]>();
            for (int q = 0; q < qs.Count; q++)
            {
                var key = ((long)Math.Round(qs[q].Vec!.X * 1e6), (long)Math.Round(qs[q].Vec!.Y * 1e6));
                if (!F.TryGetValue(key, out var f)) F[key] = f = new Complex[n];
                for (int t = 0, i = 0; t < tLen2; t++)
                    for (int d = 0; d < dLen2; d++, i++)
                        f[i] += iq[q, t, d];
            }
            double scaleF = 0;
            foreach (var f in F.Values) foreach (var v in f) scaleF = Math.Max(scaleF, v.Magnitude); // 非有限があれば NaN が残り、残差も NaN になる (codex2 第 15 回)
            if (scaleF == 0) return (0, 0);
            double hermF = 0, q0F = 0;
            foreach (var (key, f) in F)
            {
                if (key == (0, 0))
                {
                    foreach (var v in f) q0F = Math.Max(q0F, Math.Abs(v.Imaginary) / scaleF);
                    continue;
                }
                if (!F.TryGetValue((-key.Item1, -key.Item2), out var g)) continue; // −q_xy が無い (集合の切り詰め)
                for (int i = 0; i < n; i++) hermF = Math.Max(hermF, (f[i] - Conjugate(g[i])).Magnitude / scaleF);
            }
            return (hermF, q0F);
            // 261221Ch 変更前
            // }
            // double scale = 0;
            // for (int q = 0; q < qs.Count; q++)
                // for (int t = 0; t < tLen2; t++)
                    // for (int d = 0; d < dLen2; d++)
                        // scale = Math.Max(scale, iq[q, t, d].Magnitude);
            // if (scale <= 0) return (0, 0);
            // double herm = 0, q0 = 0;
            // for (int q = 0; q < qs.Count; q++)
            // {
                // var (qh, qk, ql) = qs[q].Index;
                // if ((qh, qk, ql) == (0, 0, 0))
                // {
                    // for (int t = 0; t < tLen2; t++)
                        // for (int d = 0; d < dLen2; d++)
                            // q0 = Math.Max(q0, Math.Abs(iq[q, t, d].Imaginary) / scale);
                    // continue;
                // }
                // if (!indexOf.TryGetValue((-qh, -qk, -ql), out var neg)) continue;//−q が無い q は残差を定義できない (集合の切り詰め)
                // for (int t = 0; t < tLen2; t++)
                    // for (int d = 0; d < dLen2; d++)
                        // herm = Math.Max(herm, (iq[q, t, d] - Conjugate(iq[neg, t, d])).Magnitude / scale);
            // }
            // return (herm, q0);
        }
        // 261221Ch 変更前
        // var (elaHerm, elaQ0) = MeasureHermitian(I_Elas, qList, qIndexOfAll, tLen, dLen);
        var (elaHerm, elaQ0, _) = MeasureHermitian(I_Elas);
        // var (tdsHerm, tdsQ0) = MeasureHermitian(I_Inel, qList, qIndexOfAll, tLen, dLen); //261210Cl 変更前
        // 261221Ch 変更前
        // var (tdsHerm, tdsQ0) = MeasureHermitian(I_Inel, qList, qIndexOfAll, tLen, dLen, projected: true); //261210Cl 変更: 面内の成分 F(q_xy) で (層のまとめ・q の軌道に依らない)
        var (tdsHerm, tdsQ0) = MeasureProjectedHermitian(I_Inel, qList, tLen, dLen);

        #region 各ピクセルの計算
        int width = imageSize.Width, height = imageSize.Height;
        var image_ela = Thicknesses.Select(e => defocusses.Select(e2 => GC.AllocateUninitializedArray<double>(width * height)).ToArray()).ToArray();
        var image_tds = Thicknesses.Select(e => defocusses.Select(e2 => GC.AllocateUninitializedArray<double>(width * height)).ToArray()).ToArray();

        //double cX = width / 2.0, cY = height / 2.0, radiusPix2 = radiusPix * radiusPix; // 261209Cl 変更前
        double cX = width / 2.0, cY = height / 2.0; // 261209Cl 変更
        //261209Cl 追加 (Q2、作者回答 §8): ADF (ela/tds/both) の規格化除数を、方向格子に内接する円の半径² (= div²/4) から
        //  N₀ = q=(0,0,0) の有効なエントリの数 (絞りの中で 4 近傍の補間がそろう入射方向の数。EDX の edxImageNorm と同じ量) へ改めた。
        //  これで像は「入射電子 1 個あたりの検出確率」になり、全面の検出器・厚さ 0 で 1 になる。
        //  旧値は新値の N₀/radiusPix² 倍 (radiusPix² < N₀。div32: 688/256、div48: 1568/576、div64: 2828/1024) で div に依存するので、
        //  旧版の TIFF とは一律の倍率では比べられない。qEntryK は native の経路でしか作らないので、list から数える。
        // 261221Ch 変更前
        // var qZeroAdf = qList.FindIndex(e1 => e1.Index == (0, 0, 0));
        // 261221Ch 変更前
        // int incidentDirectionCount = 0;
        int incidentDirectionCount = 0, vacuumHits = 0;
        double weightedIncident = 0, weightedVacuum = 0; // 261222Cl 追加 (③): そろえた格子の、q=0 の組の重みの和 (像を割る数) と、そのうち検出器に入る分
        // 261221Ch 変更前
        // if (qZeroAdf >= 0)
            // foreach (var kIndex in tcPArray)
                // foreach (var (qIndex, _, _, _) in CollectionsMarshal.AsSpan(list[kIndex]))
                    // if (qIndex == qZeroAdf) incidentDirectionCount++;
        foreach (var kIndex in tcPArray)
            // foreach (var (qIndex, _, _, _) in CollectionsMarshal.AsSpan(list[kIndex])) // 261222Cl 変更前
            foreach (var (qIndex, _, rq, _) in CollectionsMarshal.AsSpan(list[kIndex])) // 261222Cl 変更 (試作): 組の重みも読む
                if (qIndex == qZeroIndex && rq[0] is var rq0)
                {
                    incidentDirectionCount++;
                    if (D(k_xy[kIndex])) vacuumHits++;
                    // if (latticeWeight != null) { weightedIncident += rq0; if (D(k_xy[kIndex])) weightedVacuum += rq0; } // 261222Cl 変更前
                    if (latticeWeight != null) { weightedIncident += rq0; weightedVacuum += D(k_xy[kIndex]) ? rq0 : 0; } // 261222Cl 変更: 縁を面積で数える格子は、下で置き換える
                }
        if (incidentDirectionCount == 0)
            throw new InvalidOperationException("STEM: q=(0,0,0) のエントリが無い — 像を入射電子 1 個あたりへ規格化できない");
        if (weightedGrid?.Vacuum(inner, outer) is var (vacuumShare, vacuumCount)) (weightedVacuum, vacuumHits) = (vacuumShare * weightedIncident, vacuumCount); // 261222Cl 追加: 検出器の縁も面積で (行列共有の方法と同じ関数)
        string directionGridText = latticeGrid?.RunText ?? $"{incidentDirectionCount} directions on a square grid (K+q interpolated)"; // 261222Cl 追加: 結果の記録に残す、使った方向の格子 (数は IncidentDirectionCount と同じ)
        // double adfNorm = incidentDirectionCount; // 261222Cl 変更前
        double adfNorm = latticeWeight != null ? weightedIncident : incidentDirectionCount; // 261222Cl 変更 (③): そろえた格子は q=0 の組の重みの和 (重み 1 なら数と同じ)
        //261218Cl 追加 (codex2 261218 a2 §D-1): 真空 (厚さ 0) で検出器に入る入射電子の割合を、同じ離散化 (q=0 の有効なエントリの方向と半開区間の D) で数える。
        //  真空では T_g(k) = δ_g0 なので弾性像は一様で Σ_{q=0 のエントリ} D(k) / N₀ (q≠0 の項は T_{−q} = 0、q=0 のレンズ因子は 1)。BF・ABF の真空の基準
        // 261221Ch 変更前
        // int vacuumHits = 0;
        // 261221Ch 変更前
        // if (qZeroAdf >= 0)
            // foreach (var kIndex in tcPArray)
                // foreach (var (qIndex, _, _, _) in CollectionsMarshal.AsSpan(list[kIndex]))
                    // if (qIndex == qZeroAdf && D(k_xy[kIndex])) vacuumHits++;
        //var shift = (Crystal.RotationMatrix * (Crystal.A_Axis + Crystal.B_Axis + Crystal.C_Axis) / 2).ToPointD; // 261105Cl 変更前: 実行中に結晶を回すと途中の向きを読んだ
        // var shift = ((CrystalRotation ?? Crystal.RotationMatrix) * (Crystal.A_Axis + Crystal.B_Axis + Crystal.C_Axis) / 2).ToPointD; // 261105Cl 変更: RunSTEM の時点の向き //261210Cl 変更前: 層のまとめの前へ移した (同じ式)
        // 260610Cl 変更: (1) q·r は t,d 非依存なので位相計算を t,d ループの外 (画素×q 単位) へ。
        //   (2) 行方向は等間隔 (Δ(q·r) = q.X·resolution) なので位相回転再帰 (複素乗算1回/画素/q) に置換し、
        //       Exp は行頭と 256 画素ごとの再アンカーのみに削減。位相ドリフトは 256·eps ~ 1e-13 オーダー。
        //   (3) q を外側ループにして I_Elas/I_Inel の (t,d) 連続アクセス化。各 (t,d) 加算器への q 加算順序は従来と同一。
        // 261221Ch 変更前
        // int qLen = qList.Count, tdLen = Thicknesses.Length * dLen;
        var qVecXY = new PointD[qLen];
        var sourceEnvelope = new double[qLen]; // 261220Cl 追加 (codex2 a31 §2-5): 光源の大きさは、像の Fourier 係数に Gauss の伝達関数を掛けて入れる (行頭などで位相を作り直すときに掛ける)
        var stepPhasor = new Complex[qLen];
        for (int qIndex = 0; qIndex < qLen; qIndex++)
        {
            qVecXY[qIndex] = qList[qIndex].Vec!.ToPointD;
            sourceEnvelope[qIndex] = SourceSizeEnvelope(sourceSize, qVecXY[qIndex].Length2); // 261220Cl 追加
            stepPhasor[qIndex] = Exp(qVecXY[qIndex].X * resolution * TwoPiI);//x が 1 画素進むときの位相回転
        }
        //260802Cl 追加: .Real 化で丸め/有限 q 打切り由来の小負値が出得るので、clamp 前の最小値を診断として残す (EDX と同じ作法)
        double minPixEla = 0, minPixTds = 0;
        //260802Cl 追加: 捨てている虚部の大きさ。像は実数なので Im は純粋な数値誤差であり、
        //旧 .Magnitude 合成が信号へ足し込んでいた量は最輝点で (maxIm/maxRe)²/2、f 倍暗い画素ではその f² 倍になる
        double maxImEla = 0, maxReEla = 0, maxImTds = 0, maxReTds = 0;
        var minPixLockRef = new Lock();
        // Parallel.For(0, height, y => // 261210Cl 変更前
        Parallel.For(0, height, stemParallel, y => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
        {
            Complex[] phasor = Shared.Rent(qLen), elasAcc = Shared.Rent(tdLen), tdsAcc = Shared.Rent(tdLen);
            double localMinEla = 0, localMinTds = 0, lImEla = 0, lReEla = 0, lImTds = 0, lReTds = 0;
            try
            {
                for (int x = 0; x < width; x++)
                {
                    if (x % PhaseReanchor == 0)//行頭と PhaseReanchor 画素ごとに Exp で位相を再アンカー (ドリフト抑制)
                    {
                        var rVec = new PointD(resolution * (x - cX), -resolution * (y - cY)) + shift;//Y座標はマイナス。
                        for (int qIndex = 0; qIndex < qLen; qIndex++)
                            // phasor[qIndex] = Exp(qVecXY[qIndex] * rVec * TwoPiI); // 261220Cl 変更前
                            phasor[qIndex] = Exp(qVecXY[qIndex] * rVec * TwoPiI) * sourceEnvelope[qIndex]; // 261220Cl 変更: 光源の大きさ
                    }
                    elasAcc.AsSpan(0, tdLen).Clear();
                    tdsAcc.AsSpan(0, tdLen).Clear();
                    for (int qIndex = 0; qIndex < qLen; qIndex++)
                    {
                        var tmp = phasor[qIndex];
                        int i = 0;
                        for (int t = 0; t < Thicknesses.Length; t++)
                            for (int d = 0; d < dLen; d++, i++)
                            {
                                elasAcc[i] += I_Elas[qIndex, t, d] * tmp;
                                tdsAcc[i] += I_Inel[qIndex, t, d] * tmp;
                            }
                        phasor[qIndex] *= stepPhasor[qIndex];//次の x へ位相を回転
                    }
                    int j = 0;
                    for (int t = 0; t < Thicknesses.Length; t++)
                        for (int d = 0; d < dLen; d++, j++)
                        {
                            //260802Cl 変更 (作者指示: 物理としての正しさを優先。旧: elasAcc[j].Magnitude / radiusPix2):
                            //  Σ_q I(q)e^{2πiq·r} は I(q) が Hermitian なら実数。補間の非対称が乗せる虚部 b は純粋な数値誤差なので、
                            //  .Real (直交射影) で厳密に落とすのが正しい。.Magnitude = √(a²+b²) ≥ |a| は
                            //   ① b² を信号へ足し込む片側バイアス (平均しても消えない)
                            //   ② 暗部ほど b/a が大きくコントラストを潰す
                            //   ③ |a₁+ib₁|+|a₂+ib₂| ≠ (a₁+a₂) で Both の線形性を壊す
                            //   ④ 絶対値なので、ビーム数不足・q 集合切り詰めの証拠である負値を消してしまう
                            //  という 4 点で誤り (設計書 §3.4 が EDX について書いているのと同じ理由)。
                            //  なお q 集合が ±完備なら「I(q) を対称化してから合成」と .Real は数学的に同一。
                            //double vEla = elasAcc[j].Real / radiusPix2, vTds = tdsAcc[j].Real / radiusPix2; // 261209Cl 変更前
                            //double iEla = Math.Abs(elasAcc[j].Imaginary) / radiusPix2, iTds = Math.Abs(tdsAcc[j].Imaginary) / radiusPix2; // 261209Cl 変更前
                            double vEla = elasAcc[j].Real / adfNorm, vTds = tdsAcc[j].Real / adfNorm; // 261209Cl 変更 (Q2): 入射方向数 N₀ で割る
                            double iEla = Math.Abs(elasAcc[j].Imaginary) / adfNorm, iTds = Math.Abs(tdsAcc[j].Imaginary) / adfNorm; // 261209Cl 変更
                            if (iEla > lImEla) lImEla = iEla;
                            if (Math.Abs(vEla) > lReEla) lReEla = Math.Abs(vEla);
                            if (iTds > lImTds) lImTds = iTds;
                            if (Math.Abs(vTds) > lReTds) lReTds = Math.Abs(vTds);
                            if (vEla < localMinEla) localMinEla = vEla;
                            if (vTds < localMinTds) localMinTds = vTds;
                            image_ela[t][d][x + y * width] = vEla;
                            image_tds[t][d][x + y * width] = vTds;
                        }
                }
            }
            finally
            {
                Shared.Return(phasor); Shared.Return(elasAcc); Shared.Return(tdsAcc);
                lock (minPixLockRef)
                {
                    if (localMinEla < minPixEla) minPixEla = localMinEla;
                    if (localMinTds < minPixTds) minPixTds = localMinTds;
                    if (lImEla > maxImEla) maxImEla = lImEla;
                    if (lReEla > maxReEla) maxReEla = lReEla;
                    if (lImTds > maxImTds) maxImTds = lImTds;
                    if (lReTds > maxReTds) maxReTds = lReTds;
                }
            }
        });

        //ガウスブラーを適用
        // 261105Cl 修正: sourceSize は実効光源サイズの半値全幅 (FWHM。FormImageSimulator は STEM_SourceSizeFWHM を渡す) だが、
        //  GaussianBlurFast の第 3 引数は半値半幅 (HWHM。カーネル exp(−d²·ln2/hwhm²)) なので、ぼかしが 2 倍に広がっていた。FWHM/2 を渡す。
        // 261220Cl 変更 (codex2 a31 §2-5): 画素にした後の像をぼかすのをやめ、上の sourceEnvelope (Fourier 係数に掛ける Gauss) で入れる。
        // 以前は半値全幅が画素の 2/3 より小さいと全く効かず、視野の端では外側の像が入らなかった (下は変更前)
        //if (sourceSize > 0)
        //    for (int t = 0; t < Thicknesses.Length; t++)
        //        for (int d = 0; d < dLen; d++)
        //        {
        //            //ImageProcess.GaussianBlurFast(ref image_ela[t][d], width, sourceSize / resolution); // 261105Cl 変更前
        //            //ImageProcess.GaussianBlurFast(ref image_tds[t][d], width, sourceSize / resolution); // 261105Cl 変更前
        //            //ImageProcess.GaussianBlurFast(ref image_ela[t][d], width, sourceSize / resolution / 2); // 261105Cl // 261210Cl 変更前
        //            //ImageProcess.GaussianBlurFast(ref image_tds[t][d], width, sourceSize / resolution / 2); // 261105Cl // 261210Cl 変更前
        //            ImageProcess.GaussianBlurFast(ref image_ela[t][d], width, sourceSize / resolution / 2, thread); // 261210Cl 変更: ぼかしも並列の本数 thread を守る
        //            ImageProcess.GaussianBlurFast(ref image_tds[t][d], width, sourceSize / resolution / 2, thread); // 261210Cl 変更
        //        }

        //260802Cl 追加: 弾性・TDS は非負量なので、丸め/有限 q 打切り由来の小負値だけ 0 へ寄せる。
        //旧 .Magnitude は絶対値なので負値そのものが存在せず、異常の証拠も同時に消していた。量は MinPixel* で可視化する
        // for (int t = 0; t < Thicknesses.Length; t++) // 261218Cl 変更前 (下で診断を取りながら同じ処理)
        //     for (int d = 0; d < dLen; d++)
        //         for (int i = 0; i < width * height; i++)
        //         {
        //             if (image_ela[t][d][i] < 0) image_ela[t][d][i] = 0;
        //             if (image_tds[t][d][i] < 0) image_tds[t][d][i] = 0;
        //         }
        //261218Cl 変更 (codex2 261218 a3 §G-1): 0 にする直前 (光源のぼかしの後) の像ごとの最小・最大・負の画素の割合・0 にしたことによる平均の増分を残す。
        //  MinPixel* (ReferenceQuality) はぼかしの前の値なので、ぼかしの後の最大と比べると時点がずれた
        // 261220Cl 追加 (codex2 a31 §2-3): 厚さの昇順で計算した像を、指定の順に戻す (RunSTEM の stemThicknessRank)
        T[] inOrder<T>(T[] a) => stemThicknessRank is { } rank ? [.. rank.Select(i => a[i])] : a;
        Complex[,,] inOrderQ(Complex[,,] a)
        {
            if (stemThicknessRank is not { } rank) return a;
            var b = new Complex[a.GetLength(0), a.GetLength(1), a.GetLength(2)];
            for (int q = 0; q < a.GetLength(0); q++) for (int t = 0; t < a.GetLength(1); t++) for (int d = 0; d < a.GetLength(2); d++) b[q, t, d] = a[q, rank[t], d];
            return b;
        }
        (image_ela, image_tds) = (inOrder(image_ela), inOrder(image_tds));
        var clampStats = ClampStemImages(image_ela, image_tds); // 261219Cl 変更: 行列共有の方法と共有する関数へ移した (BetheMethod.StemCosetRun.cs。処理は同じ)

        // 261221Ch 変更前
        // var image_both = Thicknesses.Select(e => defocusses.Select(e2 => GC.AllocateUninitializedArray<double>(width * height)).ToArray()).ToArray();
        // for (int t = 0; t < Thicknesses.Length; t++)
            // for (int d = 0; d < dLen; d++)
                // for (int i = 0; i < width * height; i++)
                    // image_both[t][d][i] = image_ela[t][d][i] + image_tds[t][d][i];

        #endregion

        #region STEM-EDX 別qパス (260801Cl 追加、260801Cl 多チャネル化 = codex 20巡)
        //設計書 §3.4/§5.3/§5.7: 既存 STEM (Stage1-4 + 画像合成) 完了後の別 q パス。tcSlice / qEntry / Lenz を共有するが、
        //既存 ela/tds/both の数値経路・バッファ・加算順には一切触れない (EDX on でも byte-exact が回帰ゲート)。
        //多チャネル: チャネル外側ループ・q 内側 (§5.3 worker-local Uq バッファ 1 本を殻ごと順次再利用)。
        //uIonCache はチャネルごとに新規 (持ち越し禁止)。1 チャネルでも失敗すれば throw → aggregate 未公開 = 全結果非公開。
        var edxSignals = new StemSignalMap[requests.Length];
        var edxQIndices = requests.Length == 0 ? [] : qList.Select(e1 => e1.Index).ToArray();
        var edxQEntryCounts = requests.Length == 0 ? [] : qEntryK.Select(e1 => e1?.Length ?? 0).ToArray();
        //260802Cl 追加: EDX 実空間像の規格化除数 (py_multislice との外部比較で判明した絶対規格化の欠陥を修正)。
        //像は image(R) = Re[Σ_q I(q) e^{2πiq·R}] / N。N は「入射プローブの強度を 1 に規格化する数」= 絞り内の入射方向数
        //であり、これは q=0 の qEntry 数そのもの。従来は ADF 側から複製した radiusPix² (= div²/4) を使っていたが、
        //radiusPix² は「方向格子に内接する円の半径の 2 乗」であって方向数ではない。両者の比は entries/radiusPix²
        //( div→∞ で π/1.05² ≈ 2.85 に収束) なので、像の絶対値が約 2.7 倍過大かつ div 依存になっていた。
        //実測 (SrTiO₃ [001] 200 kV, t=0.3905 nm, O-K): div 24/32/48/64 で像平均/(σtN/V) = 2.59/2.70/2.74/2.78 と
        //div とともに動いたのに対し、I(q=0)/entries/(σtN/V) は全 div で 1.00586 一定 = 生の q 空間量は正しかった。
        //ADF (ela/tds/both) 側の radiusPix² は**変更しない** — 相対強度表示の既存規約であり、§6.2 の byte-exact 回帰対象。
        //  → 261209Cl: ADF 側も同じ N₀ で割るよう改めた (Q2、作者回答 §8)。上の incidentDirectionCount と edxImageNorm は同じ数になる
        // 261221Ch 変更前
        // var qZeroIndex = qList.FindIndex(e1 => e1.Index == (0, 0, 0));
        // 261221Ch 変更前
        // if (requests.Length > 0 && (qZeroIndex < 0 || edxQEntryCounts[qZeroIndex] == 0))
            // throw new InvalidOperationException("STEM-EDX: q=(0,0,0) が qList に無い、またはエントリ数 0 — 像の絶対規格化ができない");
        // var edxImageNorm = requests.Length == 0 ? 1.0 : edxQEntryCounts[qZeroIndex];
        int edxImageNorm = edxQEntryCounts.ElementAtOrDefault(qZeroIndex); // 261221Ch: q=0 と入射本数を MeasureStemResidual で検査
        //−q 対応付けの hkl 辞書は qList にしか依存しないのでチャネルループの外で 1 度だけ作る (§5.7-6。純粋な hkl→index で浮動小数は通らない)
        // 261221Ch 変更前
        // var qIndexOf = new Dictionary<(int, int, int), int>(qList.Count);
        // for (int i = 0; i < qList.Count; i++) qIndexOf.Add(qList[i].Index, i);
        //worker-local Uq バッファはチャネル間で再利用する (§5.3。TDS パスの同名バッファとは別物なので名前を分ける)
        // 261221Ch 変更前
        // using var threadLocalUqEdx = new ThreadLocal<Complex[]>(() => GC.AllocateUninitializedArray<Complex>(bLen2), false);
        for (int chIndex = 0; chIndex < requests.Length; chIndex++)
        {
            var ionization = requests[chIndex];
            var chData = ionData[chIndex];
            //260802Cl 変更: 暫定の文字列プロトコル (旧: var edxStage = $"Calculating I_EDX(Q) (ch {chIndex + 1}/{requests.Length})") を廃し型付き通知へ
            IonizationChannelSpec? shown = chData.Shape is CoherentPathShape ? null : ionization.Channel; // 261222Cl 追加: 仮のチャネルは名前を出さない
            report(StemStage.IonizationQ, 0, chIndex, shown);
            //260802Cl 変更: q-major 経路ではここで積む。slice-major 経路では既に TDS と同じ slice ループで
            //積み終わっている (I_EdxAll[chIndex]) ので、そのまま受け取る = 経路によらず以降の後処理は共通。
            Complex[,,] I_Edx;
            if (I_EdxAll[chIndex] is not null)
                I_Edx = I_EdxAll[chIndex];
            else
            {
                I_Edx = new Complex[qList.Count, tLen, dLen];
                var uIonCache = new ConcurrentDictionary<(int H, int K, int L), Complex>();//uDictionary とは完全分離 (指示書 §2-3)。channel-scoped
                AccumulateInelasticQ((qIndex, Uq) => FillIonizationUq(Beams, qList[qIndex].Index, mat, chData, kvac, Uq, 0, uIonCache),
                    I_Edx, StemStage.IonizationQ, chIndex, shown); // 261222Cl 変更: 旧 ionization.Channel
            }
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; }

            //260801Cl 追加: 対称化前スナップショット (fixture 凍結用、設計書 §6.3。対称化が共役・符号バグを隠すのを防ぐ。通常 run は null)
            var iqRaw = ionization.CaptureRawIq ? (Complex[,,])I_Edx.Clone() : null;
            //260801Cl codex 17巡: 許容値は 0.01 を上限に「厳しくする方向のみ」許可 (緩和で §3.4 の fail 原則を骨抜きにしない)。StemSignalMap へ記録するため iScale 判定の外へ hoist
            //260805Cl 追加 (作者指示の収差検討用): 環境変数 RECIPRO_STEM_EDX_HERMTOL で cap を実験的に外せる
            //escape hatch。未設定なら従来どおり (§3.4 の fail 原則は不変)。収差位相は ±q の補間誤差の相殺を
            //壊して残差を押し上げる (実測: Au 200kV Cs1mm Δf-57.8nm で div53²=2.9e-2/132²=1.2e-2、Cs=0 なら 3e-4)。
            //その残差が「対称化平均で消える良性ノイズ」かを div 収束で実測するための診断用 (EdxCheck aberr、指示書 §2.5)。
            //var hermTol = Math.Min(ionization.HermitianTolerance, 0.01);//260805Cl 変更前
            // 261221Ch 変更前
            // var hermTol = StemEdxTolerance(ionization); // 261220Cl 変更: 式を StemEdxTolerance へ移し、行列共有の方法と共有

            //±q 対称化 (§3.4 の順序厳守: 独立計算 → 残差記録 → 許容超過は補正せず fail → 合格時のみ対称化 → q=0 実部固定)
            // 261221Ch 変更前
            // double iScale = 0;
            // for (int qIndex = 0; qIndex < qList.Count; qIndex++)
                // for (int t = 0; t < tLen; t++)
                    // for (int d = 0; d < dLen; d++)
                        // iScale = Math.Max(iScale, I_Edx[qIndex, t, d].Magnitude);
            // double hermMax = 0, q0ImagMax = 0;
            // if (iScale > 0)
            // {
                //pass1: 残差計測のみ (書き換えない)
                // for (int qIndex = 0; qIndex < qList.Count; qIndex++)
                // {
                    // var (qh, qk, ql) = qList[qIndex].Index;
                    // if ((qh, qk, ql) == (0, 0, 0))
                    // {
                        // for (int t = 0; t < tLen; t++)
                            // for (int d = 0; d < dLen; d++)
                                // q0ImagMax = Math.Max(q0ImagMax, Math.Abs(I_Edx[qIndex, t, d].Imaginary) / iScale);
                        // continue;
                    // }
                    // if (!qIndexOf.TryGetValue((-qh, -qk, -ql), out var neg))
                        // throw new InvalidOperationException($"STEM-EDX: qList lacks the -q partner of ({qh},{qk},{ql}) — cannot symmetrize (hard fail)");
                    // for (int t = 0; t < tLen; t++)
                        // for (int d = 0; d < dLen; d++)
                            // hermMax = Math.Max(hermMax, (I_Edx[qIndex, t, d] - Conjugate(I_Edx[neg, t, d])).Magnitude / iScale);
                // }
                //実測: 残差は方向グリッド div に対しほぼ O(h²) (div=10: 0.107 / 20: 0.018 / 32: 0.0093 / 48: 0.0017、bilinear 補間誤差由来) → GUI は EDX 時 div≥48 を既定に
                // if (hermMax > hermTol || q0ImagMax > hermTol) // 261221Ch 変更前
                    // throw new InvalidOperationException($"STEM-EDX: non-Hermitian residual {hermMax:e3} (q=0 imag {q0ImagMax:e3}) exceeds tolerance {hermTol:e3} — refusing to symmetrize over a defect (設計書 §3.4). Increase the probe sampling (division) to reduce the bilinear-interpolation asymmetry.");
                // 261221Ch 変更: 入力値ではなく k+q を格子に写す係数から実際の Δk / k を求める。自動で退避済みなら自動は勧めない。
                // StemEdxResidualException.Check(ionization.Channel, hermMax, q0ImagMax, hermTol,
                    // 261221Ch 変更前
                    // 1.0 / (coeff2 * kvac), StemMethod.Conventional, suggestAuto: stemMethodObstacle == StemCosetObstacle.None);
                    // actualStep, input.Model.Method, suggestAuto: input.Obstacle == StemCosetObstacle.None); // 261221Ch
            var (hermMax, q0ImagMax, iScale) = MeasureHermitian(I_Edx, ionization.Channel, edxImageNorm);
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            var hermTol = CheckStemEdx(input, chIndex, actualStep, hermMax, q0ImagMax,
                Enumerable.Range(0, tdLen).Select(j => (I_Edx[qZeroIndex, j / dLen, j % dLen].Real, iScale)));
            // 261221Ch 変更前
            // if (iScale > 0)
            // {
                //pass2: 対称化 Ī(q)=(I(q)+I(−q)*)/2、q=0 は実部固定
                // var done = new bool[qList.Count];
                // for (int qIndex = 0; qIndex < qList.Count; qIndex++)
                // {
                    // if (done[qIndex]) continue;
                    // var (qh, qk, ql) = qList[qIndex].Index;
                    // if ((qh, qk, ql) == (0, 0, 0))
                    // {
                        // for (int t = 0; t < tLen; t++)
                            // for (int d = 0; d < dLen; d++)
                                // I_Edx[qIndex, t, d] = I_Edx[qIndex, t, d].Real;
                        // done[qIndex] = true;
                        // continue;
                    // }
                    // var neg = qIndexOf[(-qh, -qk, -ql)];
                    // for (int t = 0; t < tLen; t++)
                        // for (int d = 0; d < dLen; d++)
                        // {
                            // var avg = (I_Edx[qIndex, t, d] + Conjugate(I_Edx[neg, t, d])) / 2;
                            // I_Edx[qIndex, t, d] = avg;
                            // I_Edx[neg, t, d] = Conjugate(avg);
                        // }
                    // done[qIndex] = done[neg] = true;
                // }
            // 261221Ch: q=0 は実部固定。対は元の順で番号が小さい側から一度だけ平均する。
            for (int q = 0; iScale > 0 && q < qLen; q++)
            {
                var (h, k, l) = edxQIndices[q];
                int neg = qIndexOfAll[(-h, -k, -l)];
                if (neg < q) continue;
                for (int t = 0; t < tLen; t++)
                    for (int d = 0; d < dLen; d++)
                    {
                        if (q == neg) I_Edx[q, t, d] = I_Edx[q, t, d].Real;
                        else
                        {
                            var avg = (I_Edx[q, t, d] + Conjugate(I_Edx[neg, t, d])) / 2;
                            I_Edx[q, t, d] = avg;
                            I_Edx[neg, t, d] = Conjugate(avg);
                        }
                    }
            }
                //総発生量 (q=0 成分) の有意な負値は hard fail (§5.7-12)
                // 261221Ch 変更前
                // if (qIndexOf.TryGetValue((0, 0, 0), out var q0Index))
                    // for (int t = 0; t < tLen; t++)
                        // for (int d = 0; d < dLen; d++)
                            // if (I_Edx[q0Index, t, d].Real < -1e-9 * iScale)
                                // throw new InvalidOperationException($"STEM-EDX: total vacancy generation is significantly negative (t={t}, d={d}: {I_Edx[q0Index, t, d].Real:e3})");
            // 261221Ch 変更前
            // }

            //実空間合成 (既存パターンの複製。§3.4: 実部採用 — .Magnitude は絶対規格化と線形性を壊すため使わない)
            var image_edx = Thicknesses.Select(e1 => defocusses.Select(e2 => GC.AllocateUninitializedArray<double>(width * height)).ToArray()).ToArray();
            // 261221Ch 変更前
            // var minPix = double.PositiveInfinity;
            // var minPixLock = new Lock();
            // Parallel.For(0, height, y => // 261210Cl 変更前
            Parallel.For(0, height, stemParallel, y => //261210Cl 変更 (作者の判断 12-10「指定を守る」): 並列の本数 thread
            {
                Complex[] phasor = Shared.Rent(qLen), acc = Shared.Rent(tdLen);
                // 261221Ch 変更前
                // var localMin = double.PositiveInfinity;
                try
                {
                    for (int x = 0; x < width; x++)
                    {
                        if (x % PhaseReanchor == 0)//行頭と PhaseReanchor 画素ごとに位相再アンカー (既存と同一)
                        {
                            var rVec = new PointD(resolution * (x - cX), -resolution * (y - cY)) + shift;
                            for (int qIndex = 0; qIndex < qLen; qIndex++)
                                // phasor[qIndex] = Exp(qVecXY[qIndex] * rVec * TwoPiI); // 261220Cl 変更前
                                phasor[qIndex] = Exp(qVecXY[qIndex] * rVec * TwoPiI) * sourceEnvelope[qIndex]; // 261220Cl 変更: 光源の大きさ
                        }
                        acc.AsSpan(0, tdLen).Clear();
                        for (int qIndex = 0; qIndex < qLen; qIndex++)
                        {
                            var tmp = phasor[qIndex];
                            int i = 0;
                            for (int t = 0; t < Thicknesses.Length; t++)
                                for (int d = 0; d < dLen; d++, i++)
                                    acc[i] += I_Edx[qIndex, t, d] * tmp;
                            phasor[qIndex] *= stepPhasor[qIndex];
                        }
                        int j = 0;
                        for (int t = 0; t < Thicknesses.Length; t++)
                            for (int d = 0; d < dLen; d++, j++)
                            {
                                //var v = acc[j].Real / radiusPix2;//260802Cl 変更前 (ADF 側からの複製。方向数でなく内接円半径² で割っていた)
                                // var v = acc[j].Real / edxImageNorm;//260802Cl 変更: 絞り内の入射方向数で割る = 入射電子 1 個あたりの量になる // 261222Cl 変更前
                                var v = acc[j].Real / (latticeWeight != null ? weightedIncident : edxImageNorm); // 261222Cl 変更 (③): そろえた格子は q=0 の組の重みの和
                                // 261221Ch 変更前
                                // if (v < localMin) localMin = v;
                                image_edx[t][d][x + y * width] = v;
                            }
                    }
                }
                finally
                {
                    Shared.Return(phasor); Shared.Return(acc);
                    // 261221Ch 変更前
                    // lock (minPixLock) { if (localMin < minPix) minPix = localMin; }
                }
            });

        // 261220Cl 変更 (codex2 a31 §2-5): 画素にした後の像をぼかすのをやめ、上の sourceEnvelope (Fourier 係数に掛ける Gauss) で入れる。
        // 以前は半値全幅が画素の 2/3 より小さいと全く効かず、視野の端では外側の像が入らなかった (下は変更前)
        //    if (sourceSize > 0)
        //        for (int t = 0; t < Thicknesses.Length; t++)
        //            for (int d = 0; d < dLen; d++)
        //                //ImageProcess.GaussianBlurFast(ref image_edx[t][d], width, sourceSize / resolution); // 261105Cl 変更前
        //                //ImageProcess.GaussianBlurFast(ref image_edx[t][d], width, sourceSize / resolution / 2); // 261105Cl 修正: sourceSize は FWHM、引数は HWHM (弾性・TDS 像と同じ) // 261210Cl 変更前
        //                ImageProcess.GaussianBlurFast(ref image_edx[t][d], width, sourceSize / resolution / 2, thread); // 261210Cl 変更: ぼかしも並列の本数 thread を守る

            //丸め/有限 q 打切り由来の小負値のみ clamp (量は MinPixelBeforeClamp で診断可視化)
            // 261220Cl 変更 (codex2 a34 A-9・a50 ④): 弾性・TDS の像と同じ処理で、有限でない画素は失敗にし、0 にした負の画素を像ごとに記録する (厚さは指定の順)
            // 261221Ch 変更前
            // image_edx = inOrder(image_edx);
            // StemClampStats[] edxClamp = [.. image_edx.SelectMany((x, t) => x.Select((plane, d) => ClampStemPlane(plane, t, d, false)))];

            //edxResult = new StemEdxResult {...};//260801Cl 変更前 (v0a の 1 チャネル内部形。git 履歴 4e0f39e 参照)
            // edxSignals[chIndex] = new StemSignalMap
            // {
                // Data = chData,
                //Quantity = SignalQuantity.IonizationVacanciesGenerated,//260925Cl 変更前
                // Quantity = XrayLineSeries.IsLineSeries(chData.Target.Shell) ? SignalQuantity.XrayPhotonsGenerated : SignalQuantity.IonizationVacanciesGenerated,//260925Cl 変更: 線の系列は光子の生成数
                // Normalization = SignalNormalization.ModelAbsoluteNotAudited,
                // Image = new StemImageStack(new Size(width, height), image_edx), // 261220Cl 変更: 指定の厚さの順 (上で並べ替えた)
                // ClampStats = edxClamp, // 261220Cl 追加
                // HermitianResidualMax = hermMax,
                // HermitianToleranceApplied = hermTol,
                // QZeroImagMax = q0ImagMax,
                // MinPixelBeforeClamp = double.IsPositiveInfinity(minPix) ? 0 : minPix,
                // UsedTailExtrapolation = ShapeFlags(chData).Tail, // 261220Cl 変更: 式を ShapeFlags へ移し、行列共有の方法と共有 (下の 2 つも)
                //260810Cl 追加: dataset v5 は外挿しない代わりに s>s_cert を 0 で打ち切り、
                //その領域の上界 ε を宣言する。**外挿フラグと違って「誤差の大きさ」が付く**
                // TruncatedBeyondSMax = ShapeFlags(chData).Truncated,
                // TruncationBound = ShapeFlags(chData).Bound,
                // Iq = inOrderQ(I_Edx),//対称化後の生値 (検証・回帰用、§6.2) // 261220Cl 変更: 指定の厚さの順
                // IqBeforeSymmetrization = iqRaw is null ? null : inOrderQ(iqRaw),//fixture 用 (通常 null)
            // };
            edxSignals[chIndex] = BuildStemSignal(input, chIndex, inOrder(image_edx), hermMax, q0ImagMax, hermTol,
                inOrderQ(I_Edx), iqRaw is null ? null : inOrderQ(iqRaw));
        }
        #endregion

        //ResultEDX = edxResult; StemLastRunId = runId; ResultSTEM = (...);//260801Cl 変更前 (隣接 3 代入は CLR 的に原子的でない)
        // 261221Ch 変更前
        //260801Cl 変更 (codex 20巡): publish 直前の最終 cancel 確認 → 完全構築済み aggregate を単一 Volatile.Write で一度だけ公開 (§5.5)。
        //失敗・cancel 時はここに到達しない = 以前の成功結果が残る (部分公開・混在公開の瞬間を作らない)
        // if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
        //Volatile.Write(ref _resultStem, new StemSimulationResult // 261105Cl 変更前
        // Volatile.Write(ref (stemOwner ?? this)._resultStem, new StemSimulationResult // 261105Cl 変更: 専用の複製で走っているので、元のインスタンスへ公開する
        // {
            // RunId = runId,
            // Size = new Size(width, height),
            // Resolution = resolution,
            // Thicknesses = [.. inOrder(thicknesses)], // 261220Cl 変更: 指定の厚さの順
            // Defocusses = [.. defocusses],
            // Rotation = new Matrix3D(BaseRotation!),
            // ImageEla = new StemImageStack(new Size(width, height), image_ela),
            // ImageTDS = new StemImageStack(new Size(width, height), image_tds),
            // ImageBoth = new StemImageStack(new Size(width, height), image_both),
            // EdxSignals = edxSignals,
        // 261221Ch 変更: 共通の組立てと公開は最後に一度。角度の刻みは実際の正方格子から求める。
        // e.Result = new StemSimulationResult(input, image_ela, image_tds, edxSignals, incidentDirectionCount, vacuumHits, actualStep) // 261222Cl 変更前
        e.Result = new StemSimulationResult(input, image_ela, image_tds, edxSignals, incidentDirectionCount, vacuumHits, actualStep, latticeWeight != null ? weightedVacuum / weightedIncident : null,
            latticeWeight != null ? weightedIncident : null) // 261222Cl 変更 (③): そろえた格子は重みつき (真空の割合と、像を割った重みの和)
        {
            QIndices = edxQIndices,
            QEntryCounts = edxQEntryCounts,
            //260802Cl 追加: 参照像の数値品質 (角度分解能が粗いほど残差が大きい)
            ReferenceQuality = new StemReferenceQuality(elaHerm, elaQ0, tdsHerm, tdsQ0, minPixEla, minPixTds,
                maxReEla > 0 ? maxImEla / maxReEla : 0, maxReTds > 0 ? maxImTds / maxReTds : 0),
            AbsorptionDetail = stemAbsorptionDetail, // 261207Cl 追加 (B1 の STEM)
            // 261221Ch 変更前
            // IncidentDirectionCount = incidentDirectionCount, // 261209Cl 追加 (Q2)
            // VacuumFraction = (double)vacuumHits / incidentDirectionCount, // 261218Cl 追加
            // VacuumDirectionCount = vacuumHits, // 261218Cl 追加 (codex2 a3 §F-2)
            // ClampStats = [.. clampStats], // 261218Cl 追加 (codex2 a3 §G-1) // 261219Cl 変更前
            ClampStats = clampStats,
            // 261221Ch 変更前
            // MethodReason = stemMethodReason, MethodObstacle = stemMethodObstacle, // 261219Cl 追加
            Basis = stemBasis, // 261210Cl 追加 (作者の判断 (1))
            SymmetryDetail = stemSymmetryDetail, // 261210Cl 追加 (codex2 第 11 回 §2)
            TdsLayerGroups = (activeQCount, tdsLayerGroups?.Length ?? activeQCount, tdsSolvedUnits), // 261210Cl 追加 (層をまとめた行列積の単位の数と、対称で写さずに計算した数)
            TdsOrbitDetail = $"{(tdsOrbitOps == "" ? "none" : tdsOrbitOps)}; rejected by U {tdsOrbitRejected}; entry mismatches {tdsEntryMismatch}", // 261210Cl 追加 (試験と診断用)
            TdsFold = (tdsFoldUnits, tdsFoldColsBefore, tdsFoldColsAfter), // 261210Cl 追加 (試験と診断用。単位の中のエントリの畳み)
            SkippedDirections = stemSkippedDirections, // 261210Cl 追加 (試験と診断用。②)
            TdsExtinct = (tdsExtinctLayers, tdsExtinctUnits), // 261210Cl 追加 (試験と診断用。① 層の対称消滅)
            Run = RunInfo.Create(stemConditions!, Beams, (useNativeSolver ? $"native ({NativeWrapper.LoadedNativeLibrary}), {(stemChecked ? "checked" : "unchecked")}" : "managed") + $"; {SolverLabel(solver)}; TDS path {(useUStream ? "q-major" : "slice-major")}",
                // 261221Ch 変更前
                // stemAbsorptionDetail, stemBasis.SettingsText, [.. new[] { stemBasis.SelectionNotDefault, stemBasis.TdsKernelNotDefault }.Where(x => x != "")]), // 261212Cl 追加 (束 S1.4): 受理した条件と、実際に使ったもの
                // stemAbsorptionDetail, FormattableString.Invariant($"{stemBasis.SettingsText}, angular step {actualStep * 1e3:g6} mrad"), // 261222Cl 変更前
                stemAbsorptionDetail, FormattableString.Invariant($"{stemBasis.SettingsText}, angular step {actualStep * 1e3:g6} mrad, ") // 261222Cl 変更 (③): どちらの方向の格子か
                    + directionGridText,
                [.. new[] { stemBasis.SelectionNotDefault, stemBasis.TdsKernelNotDefault }.Where(x => x != "")]), // 261221Ch
            PathDetail = stemPathDetail, // 261210Cl 追加 (作者の判断 12-10「予算内なら速い方」)
            DirectionGrid = directionGridText, LatticeAligned = latticeGrid != null, // 261222Cl 追加
        // 261221Ch 変更前
        // });
        };

        return;
    }

    #endregion

    #region ポテンシャルイメージ

    // public double[][] GetPotentialImage(IEnumerable<Beam> beams, Size size, double res, bool phase = true) // 261230Cl 変更前
    /// <param name="rot">261230Cl 追加: beams を求めたときの方位。像の原点を決める。省略すると結晶の今の方位 (従来と同じ)</param>
    public double[][] GetPotentialImage(IEnumerable<Beam> beams, Size size, double res, bool phase = true, Matrix3D? rot = null)
    {
        int width = size.Width, height = size.Height;
        var gList = beams.Select(b => (b.Ureal, b.Uimag, b.Vec!.ToPointD)).ToList();

        // var images = ValueEnumerable.Range(0, 4).Select(d => new double[width * height]).ToArray(); // 261111Cl 変更前
        var images = Enumerable.Range(0, 4).Select(d => new double[width * height]).ToArray(); // 261111Cl 変更: ZLinq を外したので標準 LINQ

        if (Crystal.A_Axis == null) Crystal.SetAxis(); // 261217Cl 追加 (N1-46): 軸の無い結晶では作る (Crystal.SetPlanes などと同じ。以前は NRE)
        // var shift = Crystal.RotationMatrix * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2; // 261230Cl 変更前
        var shift = (rot ?? Crystal.RotationMatrix) * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2; // 261230Cl 変更: 方位を渡されたら、像の原点もその方位で決める
        double cX = width / 2.0, cY = height / 2.0;
        // 260610Cl 変更: 行方向は等間隔 (x が 1 進むと Δr.X = -res) なので位相回転再帰 (複素乗算1回/画素/g) に置換。
        //   Exp は行頭と 256 画素ごとの再アンカーのみ (位相ドリフト ~1e-13 オーダー)。行単位の並列化に変更
        int gLen = gList.Count;
        var stepPhasor = new Complex[gLen];
        for (int g = 0; g < gLen; g++)
            stepPhasor[g] = Exp(gList[g].Item3.X * -res * TwoPiI);//x が 1 画素進むときの位相回転
        Parallel.For(0, height, y =>
        {
            var phasor = Shared.Rent(gLen);
            try
            {
                //double rY = -(height - 1 - y - cY) * res + shift.Y;//単位格子軸の0.5倍だけシフトさせておく // 261231Cl 変更前: HRTEM 像より 1 画素上にずれていた
                double rY = (y - cY) * res + shift.Y;//単位格子軸の0.5倍だけシフトさせておく // 261231Cl 変更 (作者の決定): HRTEM 像と同じ位置
                for (int x = 0; x < width; x++)
                {
                    if (x % PhaseReanchor == 0)//行頭と PhaseReanchor 画素ごとに Exp で位相を再アンカー (ドリフト抑制)
                    {
                        var r = new PointD(-(x - cX) * res + shift.X, rY);
                        for (int g = 0; g < gLen; g++)
                            phasor[g] = Exp(gList[g].Item3 * r * TwoPiI);
                    }
                    Complex sumCry = default, sumTher = default;
                    for (int g = 0; g < gLen; g++)
                    {
                        var (uCry, uTher, _) = gList[g];
                        var exp = phasor[g];
                        sumCry += uCry * exp;
                        sumTher += uTher * exp;
                        phasor[g] *= stepPhasor[g];//次の x へ位相を回転
                    }
                    int n = y * width + x;
                    images[0][n] = phase ? sumCry.Magnitude : sumCry.Real;
                    images[1][n] = phase ? sumCry.Phase : sumCry.Imaginary;
                    images[2][n] = phase ? sumTher.Magnitude : sumTher.Real;
                    images[3][n] = phase ? sumTher.Phase : sumTher.Imaginary;
                }
            }
            finally { Shared.Return(phasor); }
        });
        return images;
    }
    #endregion

    #region HRTEM Simulation

    /// <summary>261212Cl 追加 (束 S1.4): <see cref="ResultHRTEM"/> を計算した条件と、実際に使ったもの (まだ計算していなければ null)</summary>
    public RunInfo? HrtemRunInfo { get; private set; }

    /// <param name="BlochNum">ブロッホ波の数</param>
    /// <param name="AccVol">加速電圧(kv)</param>
    /// <param name="aperture">対物絞りの半頂角 (mrad), シフト</param>
    /// <param name="size">イメージのサイズ</param>
    /// <param name="res">イメージの解像度 (nm/pix)</param>
    /// <param name="cs">球面収差 (nm)</param>
    /// <param name="beta">Illumination semiangle (単位は rad)</param>
    /// <param name="delta">Cc * ΔV/V 単位は nm</param>
    /// <param name="thicknesses">配列で与える. 単位はnm</param>
    /// <param name="defocusses">配列で与える. 単位はnm</param>
    /// <param name="quasiMode">trueの時はQuasi-coherent mode, falseの時はTransmission cross coefficient</param>
    // public void GetHRTEMImage(int BlochNum, double AccVol, Matrix3D rot, (double R, double X, double Y) aperture, Size size, double res, double cs, double beta, double delta, double[] thicknesses, double[] defocusses,
    //                                bool quasiMode = true, bool native = true) // 261211Cl 変更前
    /// <param name="maxThreads">261211Cl 追加: 画素の並列の本数の上限 (0 = 制限なし)。MCP の仕事が上限を守るため (Parallel.For は呼び出し元のスケジューラーの上限に従わない)</param>
    /// <param name="cancel">261211Cl 追加: 厚さごと・画素の並列の途中で取消を受ける (OperationCanceledException)</param>
    public void GetHRTEMImage(int BlochNum, double AccVol, Matrix3D rot, (double R, double X, double Y) aperture, Size size, double res, double cs, double beta, double delta, double[] thicknesses, double[] defocusses,
                                   bool quasiMode = true, bool native = true, int maxThreads = 0, CancellationToken cancel = default)
    {
        if (thicknesses.Length == 0) throw new ArgumentException("HRTEM needs at least one thickness", nameof(thicknesses)); // 261217Cl 追加 (N1-26): 以前は Beams の無いまま (または前の計算の Beams で) 記録を作った
        var parallel = new ParallelOptions { MaxDegreeOfParallelism = maxThreads > 0 ? maxThreads : -1, CancellationToken = cancel }; // 261211Cl 追加
        int width = size.Width, height = size.Height;
        // double rambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), rambdaSq = rambda * rambda; // 260610Cl 変更前: フィールド AccVoltage は内部の GetDifractedBeamAmpriltudes 呼び出しまで未設定 (新規インスタンスでは 0 → λ=∞ で全画素 NaN)。直前に別電圧で計算済みの場合も誤った波長で包絡関数を計算していた
        double rambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVol), rambdaSq = rambda * rambda; // 260610Cl 変更: 引数 AccVol を使用
        double deltaSq = delta * delta, betaSq = beta * beta;
        var k = new PointD(0, 0);//入射ベクトルKのXY成分
        var defLen = defocusses.Length;
        var tLen = thicknesses.Length;

        var _images = new double[tLen][][];
        Complex[]? tccPhase = null; // 261106Ch: 固定した方位・絞り・焦点で厚さに依らない Kai(g,d) だけを保持 (O(ND))。
        PointD[]? tccVectors = null; // 261106Ch: 対の幾何を反射ごとに保持 (O(N))。
        double[]? tccLengthsSquared = null; // 261106Ch
        // 261212Cl 追加 (束 S1.4): 受理した条件の記録 (像と一緒に公開する)
        bool nativeImaging = native && EigenEnabled;
        var conditions = RunConditions.Create("HRTEM", Crystal, AccVol, BlochNum, rot, pinnedRunSettings ?? RunSettings.Capture(), NetCellCharge(), AnisotropicAbsorption,
            [$"{(quasiMode ? "linear image model" : "transmission cross coefficient (TCC)")}", FormattableString.Invariant($"Cs {cs * 1E-6:g6} mm"), FormattableString.Invariant($"chromatic defocus spread {delta:g6} nm"),
             FormattableString.Invariant($"illumination semi-angle {beta * 1E3:g6} mrad"), double.IsPositiveInfinity(aperture.R) ? "objective aperture open"
                : FormattableString.Invariant($"objective aperture {aperture.R * 1E3:g6} mrad, shift {aperture.X * 1E3:g6}, {aperture.Y * 1E3:g6} mrad"),
             .. RunConditions.ImageParameters(thicknesses, defocusses, new Size(width, height), res)]);
        var settings = CaptureDiffractionSettings(BlochNum, AccVol, rot); // 261201Cl 追加 (B1): 厚さの列の途中で異方性の吸収の形の設定が変わっても、列の全部を始めの形で計算する
        for (int t = 0; t < tLen; t++)
        {
            cancel.ThrowIfCancellationRequested(); // 261211Cl 追加
            // var beams = GetDifractedBeamAmpriltudes(BlochNum, AccVol, rot, thicknesses[t]);//2回目以降は固有値計算済みなので高速 // 261201Cl 変更前
            var beams = GetDiffractedBeams(settings, rot, thicknesses[t]);//2回目以降は固有値計算済みなので高速
            beams = ExtractInsideBeams(beams, AccVol, aperture.R, aperture.X, aperture.Y);

            var gList = new List<(Complex Psi, PointD Vec, Complex[] Lenz)>();
            if (quasiMode)//Quasi-coherent modeの時
                foreach (var g in beams)
                {
                    var qSq = (k + g.Vec!.ToPointD).Length2;
                    gList.Add((g.Psi, k + g.Vec.ToPointD, defocusses.Select(defocus =>
                        Exp(-PiI * rambda * qSq * (cs * rambdaSq * qSq / 2.0 + defocus))//球面収差
                        * Math.Exp(-PiSq * betaSq * qSq * (defocus + rambdaSq * cs * qSq) * (defocus + rambdaSq * cs * qSq))//Es 空間的インコヒーレンス (β: 照射の収束半角) // 261105Cl コメント修正: 旧「Ec 時間的」(下の行と逆になっていた。計算は不変)
                        * Math.Exp(-PiSq * rambdaSq * deltaSq * qSq * qSq / 2)//Ec 時間的インコヒーレンス (δ: 焦点ぶれ) // 261105Cl コメント修正: 旧「Es 空間的」
                         ).ToArray()));
                }

            else//Transmission cross coefficient modelの時
            {
                // 261106Ch: 各厚さでは Psi だけが変わり、採用反射とレンズ位相は共通。
                // 全ペアの TCC (O(N²D)) や全厚さの係数は保持せず、位相の重複 exp を除く。
                if (tccPhase is null)
                {
                    tccPhase = new Complex[beams.Length * defLen];
                    tccVectors = new PointD[beams.Length];
                    tccLengthsSquared = new double[beams.Length];
                    for (int g = 0; g < beams.Length; g++)
                    {
                        tccVectors[g] = k + beams[g].Vec!.ToPointD;
                        double qSq = tccLengthsSquared[g] = tccVectors[g].Length2;
                        for (int d = 0; d < defLen; d++)
                            tccPhase[g * defLen + d] = Exp(-PiI * rambda * qSq * (cs * rambdaSq * qSq / 2.0 + defocusses[d]));
                    }
                }
                //var vecDic = new Dictionary<(int H, int K, int L), PointD>(); // 261106Ch 変更前
                // 261106Ch: TCC の同じ差反射 q = g-h を先に足す。位相 exp(2πiq·r) はペアに依らないので、
                // 有限和の並べ替えだけで画素ごとの加算を全ペア数から異なる q の数へ減らす (近似・打ち切りを加えない)。
                var termIndex = new Dictionary<(int H, int K, int L), int>();
                for (var gNum = 0; gNum < beams.Length; gNum++)
                    for (var hNum = gNum; hNum < beams.Length; hNum++)
                    {
                        Beam g = beams[gNum], h = beams[hNum];
                        // PointD q1 = k + g.Vec.ToPointD, q2 = k + h.Vec.ToPointD; // 261106Ch 変更前
                        // double q1Sq = q1.Length2, q2Sq = q2.Length2; // 261106Ch 変更前
                        PointD q1 = tccVectors![gNum], q2 = tccVectors[hNum]; // 261106Ch
                        double q1Sq = tccLengthsSquared![gNum], q2Sq = tccLengthsSquared[hNum];
                        //gNum==hNumの時は、g.Psi.Magnitude2() が画素に伝わるだけなので、最後に強度を0~2^16に規格化する場合は、あってもなくても関係ない
                        var psi = gNum == hNum ? g.Psi.MagnitudeSquared() : 2 * g.Psi * Conjugate(h.Psi);

                        //indexが同じものがあるかどうかを検索し、無い場合のみvecを計算する
                        var index = (g.H - h.H, g.K - h.K, g.L - h.L);
                        //if (!vecDic.TryGetValue(index, out var vec)) // 261106Ch 変更前
                        //{
                        //    vec = (g.Vec - h.Vec).ToPointD;
                        //    vecDic.Add(index, vec);
                        //}
                        if (!termIndex.TryGetValue(index, out var term)) // 261106Ch
                        {
                            term = gList.Count;
                            termIndex.Add(index, term);
                            gList.Add((One, (g.Vec! - h.Vec!).ToPointD, new Complex[defLen]));
                        }

                        // 261106Ch 変更前: 同じ Kai を各ペア・厚さで再計算し、ペアごとの一時 lenz 配列を作っていた。
                        // var lenz = defocusses.Select(defocus =>
                        //     Exp(-PiI * rambda * q1Sq * (cs * rambdaSq * q1Sq / 2.0 + defocus)) *  //Kai1
                        //     Exp(PiI * rambda * q2Sq * (cs * rambdaSq * q2Sq / 2.0 + defocus)) *  //kai2
                        //     Math.Exp(-PiSq * betaSq * (defocus * (q1 - q2) + rambdaSq * cs * (q1Sq * q1 - q2Sq * q2)).Length2) *  //Es
                        //     Math.Exp(-PiSq * rambdaSq * deltaSq * (q1Sq - q2Sq) * (q1Sq - q2Sq) / 2.0) //Ec
                        //     ).ToArray();
                        // gList.Add((psi, vec, lenz)); // q 集約前の実装
                        var temporal = Math.Exp(-PiSq * rambdaSq * deltaSq * (q1Sq - q2Sq) * (q1Sq - q2Sq) / 2.0); // 261106Ch: Ec は焦点に依らない
                        var coefficients = gList[term].Lenz; // 261106Ch: Psi を係数へ畳み込み、solver に渡す Psi は 1
                        for (int d = 0; d < defLen; d++)
                        {
                            var lenz = tccPhase[gNum * defLen + d] * Conjugate(tccPhase[hNum * defLen + d]) *
                                Math.Exp(-PiSq * betaSq * (defocusses[d] * (q1 - q2) + rambdaSq * cs * (q1Sq * q1 - q2Sq * q2)).Length2) * temporal;
                            coefficients[d] += psi * lenz; // 261106Ch: g,h の加算順と光学因子の乗算順を保つ
                        }
                    }
            }
            gList.Sort((g1, g2) =>
            {
                double x = g1.Vec.X - g2.Vec.X, y = g1.Vec.Y - g2.Vec.Y;
                return (y > 0 || (y == 0 && x > 0)) ? 1 : (y < 0 || (y == 0 && x < 0)) ? -1 : 0;
            });

            _images[t] = [.. defocusses.Select(d => new double[width * height])];
            // 261106Ch: 絞りを通る反射がなければ強度は全画素で 0。native wrapper は空の係数配列では
            // defocus 数を復元できず 0/0 になるため、初期化したゼロ像をそのまま保持する。
            if (gList.Count == 0) continue;

            //各ピクセルの計算
            double cX = width / 2.0, cY = height / 2.0;
            // var shift = Crystal.RotationMatrix * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2; // 261230Cl 変更前
            var shift = rot * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2; // 261230Cl 変更: 像の原点も引数の方位で決める (結晶の今の方位と違う rot を渡すと、像がずれていた)
            // if (native && EigenEnabled)//ネイティブC++で実行 3倍速い // 261212Cl 変更前
            if (nativeImaging)//ネイティブC++で実行 3倍速い // 261212Cl 変更: 入口で読んだ値 (記録と同じ)
            {
                var (gPsi, gVec, gLenz) = NativeWrapper.HRTEM_Helper(gList);
                // 260610Cl 変更 (Phase2 候補B-native): 旧実装は画素ごとの座標配列 rVec を組み立てて _HRTEMSolverQuasi/Tcc を呼び、
                //   native 側は画素×ビームごとに cos/sin + 画素ごとに vector<double> 2本の heap 確保が発生していた。
                //   等間隔グリッド前提 (始点+刻み) を渡す grid 版 API に置換し、行方向は位相回転再帰
                //   (256 画素ごとに再アンカー、数値差 ~1e-13 オーダー) で sincos を行頭のみに削減。
                int rowChunk = Math.Max(1, height / (ProcessorCount * 4));
                // Parallel.For(0, (height + rowChunk - 1) / rowChunk, chunk => // 261211Cl 変更前
                Parallel.For(0, (height + rowChunk - 1) / rowChunk, parallel, chunk =>
                {
                    int rowStart = chunk * rowChunk, rows = Math.Min(rowChunk, height - rowStart);
                    double startX = -res * cX + shift.X, startY = -res * (rowStart - cY) + shift.Y;//Y座標はマイナス。
                    var results = NativeWrapper.HRTEM_SolverGrid(gPsi, gVec, gLenz, width, rows, startX, startY, res, -res, quasiMode);
                    for (var i = 0; i < defLen; i++)
                        results.AsSpan(i * rows * width, rows * width).CopyTo(_images[t][i].AsSpan(rowStart * width, rows * width));
                });
            }
            else//Managed
            {
                var threadLocalSums = new ThreadLocal<Complex[]?>(() => null, true); // (260402Ch) ピクセルごとの一時配列をスレッド単位で再利用する
                try
                {
                    // Parallel.For(0, width * height, n => // 261211Cl 変更前
                    Parallel.For(0, width * height, parallel, n =>
                    {
                        PointD r = new((n % width - cX) * res + shift.X, -(n / width - cY) * res + shift.Y), _vec = new(double.NaN, double.NaN);//Y座標はマイナス。
                        var sums = threadLocalSums.Value ??= Shared.Rent(defLen); // (260403Ch) defLen はこの呼び出し中で固定
                        sums.AsSpan(0, defLen).Clear(); // (260402Ch) 各画素の加算前に使用範囲だけ初期化する
                        var exp = new Complex(0, 0);
                        foreach (var (Psi, Vec, Lenz) in gList)
                        {
                            if (_vec != Vec)
                                exp = Exp(Vec * r * TwoPiI);

                            for (var (i, f) = (0, Psi * exp); i < defLen; i++)
                                sums[i] += f * Lenz[i];

                            _vec = Vec;
                        }
                        for (var i = 0; i < defLen; i++)
                            _images[t][i][n] = quasiMode ? sums[i].MagnitudeSquared() : Math.Abs(sums[i].Real);
                    });
                }
                finally
                {
                    foreach (var sums in threadLocalSums.Values.OfType<Complex[]>()) // (260403Ch)
                        Shared.Return(sums);
                    threadLocalSums.Dispose(); // (260402Ch)
                }
            }
        }

        // 261212Cl 追加 (束 S1.4): Beams は絞りの前の全ビーム (固有値の問題に入れたもの)。記録を作り終えてから像と一緒に公開する (途中で例外が出れば、どちらも前のまま)
        // var run = RunInfo.Create(conditions, Beams!, (固有値の問題の経路) + $"; image formation {…}", (Tensor の吸収の有無)); // 270102Cl 変更前 (2 行。経路と吸収の文は RunInfoOf へ)
        var run = RunInfoOf(conditions, Beams!, settings, $"; image formation {(nativeImaging ? "native" : "managed")}");
        ResultHRTEM = (new Size(width, height), res, thicknesses.ToArray(), defocusses.ToArray(), new Matrix3D(rot), _images);
        HrtemRunInfo = run;
    }

    /// <summary>270102Cl 追加 (GetHRTEMImage から切り出し): 平行ビームの固有値の問題を解いた計算の記録</summary>
    private RunInfo RunInfoOf(RunConditions conditions, Beam[] beams, DiffractionEigenSettings settings, string step = "") =>
        RunInfo.Create(conditions, beams, (settings.EigenPath == "managed" ? "eigenvalue problem managed" : $"eigenvalue problem native ({NativeWrapper.LoadedNativeLibrary}), checked") + step,
            settings.AnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor && GetTensorAbsorption(conditions.VoltageKv, settings.IonModel, settings.AbsorptionModel) != null ? "tensor absorption" : "");

    /// <summary>270102Cl 追加: 平行ビーム・歳差・ポテンシャルの像の計算の記録 (保存する図・像に付ける)。計算の直後に、計算に渡したものと同じ条件で呼ぶ (散乱因子・吸収の模型は今の設定を記録する)</summary>
    /// <param name="potentialImage">ポテンシャルの像か (回折の計算を解いた結果を使わず、吸収は反射ごとの B)</param>
    public RunInfo DescribeRun(string method, Beam[] beams, double voltage, Matrix3D rotation, int requestedBeams, IEnumerable<string> parameters, bool potentialImage = false)
    {
        var settings = CaptureDiffractionSettings(requestedBeams, voltage, rotation);
        var conditions = RunConditions.Create(method, Crystal, voltage, requestedBeams, rotation, pinnedRunSettings ?? RunSettings.Capture(), NetCellCharge(), settings.AnisotropicAbsorption, parameters);
        var run = RunInfoOf(conditions, beams, settings);
        return potentialImage ? run with { Solver = "Fourier synthesis", Absorption = run.Absorption == "" ? "" : "directional B of each reflection (the tensor absorption is not used for the potential)" } : run;
    }
    #endregion Image Simulation

    #region ポテンシャル U

    /// <summary>260811Cl 追加: <see cref="getU(in double, in Beam, in Beam, double, double, int, int, bool)"/> (261230Cl 訂正) が組む
    /// **虚部の出所**。現状は熱散漫散乱 (TDS) だけ — 虚部は <c>es.FactorImaginary*</c> (Debye-Waller に基づく
    /// TDS 吸収形状因子) からしか作られておらず、mean absorption も経験的 damping も足していない。
    /// <para>
    /// ⚠ **虚部に別の減衰を足したら、ここを必ず更新すること。**
    /// ALCHEMI の非チャネリング項は「虚部で失われた流束は全部まだ試料内にいる」と仮定して再注入するので、
    /// TDS 以外が混ざったまま再注入すると静かに過大評価になる。宣言が TDS 以外を含めば
    /// <see cref="AlchemiReduction.Yield"/> が実行時に落ちて気付ける (<see cref="AbsorptionSource"/> の注記)。
    /// </para></summary>
    public AbsorptionSource ImaginaryPotentialAbsorption => AbsorptionSource.TdsRedistributable;

    /// <summary>
    /// ポテンシャルUを求める。h, inner, outerを省略した場合は、通常のポテンシャルを計算する。
    /// hのみを省略すると局所形式の非弾性ポテンシャル、全て省略しない場合は非局所形式のポテンシャルを計算。
    /// </summary>
    // 260316Cl nTheta, nPhi 引数を追加 (後方散乱用に求積点数を削減するため)
    // 260316Cl以前のシグネチャ:
    // public (Complex Real, Complex Imag) getU(in double kV, in Beam g, in Beam h = null, double inner = double.NaN, double outer = double.NaN)
    // 261108Cl cache 引数を追加 (ビーム選択の研究用の差の表 = 数百万件を uDictionary に入れないため。既定 true = 従来と同じ)。
    // 261109Cl cache:false は uDictionary を読みもしない (鍵に電圧・積分角度が無いため。研究用の表を本体のキャッシュの状態から独立させる)。旧シグネチャ:
    // public (Complex Real, Complex Imag) getU(in double kV, in Beam g, in Beam h = null, double inner = double.NaN, double outer = double.NaN, int nTheta = 60, int nPhi = 20)
    // 261201Cl 変更 (作者の決定「根っこの形にする」、⑧ A): 環状 (検出器の角度範囲) の値は、同じ HKL でも実際のベクトル (検出器の軸に対する向き) で変わる。公開の入口は、キャッシュの間に
    //  結晶の向きが変わったかどうかを知らないので、環状はキャッシュを読み書きせず、毎回その場のベクトルで評価する (以前は HKL だけで引き、同じ個体で向きを変えて呼ぶと古い値を返した。誤差 0.0162·S)。
    //  走行の中で向きが固定だと分かっている内部の呼び出しだけが、HKL の鍵の GetUCore (fixedOrientation: true) を使う。全立体角は向きに依らないので従来どおり。
    //  ⑧ A の途中の版 (実際のベクトルを鍵に入れる形、14f0988) は採らなかった: 鍵と表が増え、EBSD の従来の軸の後方源が丸めの差で当たらず約 3 倍遅くなった
    public (Complex Real, Complex Imag) getU(in double kV, in Beam g, in Beam? h = null, double inner = double.NaN, double outer = double.NaN, int nTheta = 60, int nPhi = 20, bool cache = true)
        => GetUCore(kV, g, h, inner, outer, nTheta, nPhi, cache, fixedOrientation: false);

    /// <summary>getU (Beam 版) の本体 (261201Cl: 公開の入口から分けた)。<paramref name="fixedOrientation"/> = true は、このキャッシュの寿命の間 (Clear まで)、同じ HKL が同じ行列
    /// (BaseRotation × MatrixInverseTransposed) から得た同じ格子ベクトルを表すと分かっている呼び出しだけが渡す (EBSD の従来の軸の後方源・非局所吸収、STEM の局所 TDS)。
    /// そのときだけ、環状でも HKL の鍵で引く。引数は値で受ける (公開の入口の in のままだと、評価の途中で呼び元の変数が替わったとき、鍵と値の条件が食い違いうる。codex2 第 29 回)</summary>
    // private (Complex Real, Complex Imag) GetUCore(double kV, Beam g, Beam h, double inner, double outer, int nTheta, int nPhi, bool cache, bool fixedOrientation) // 261201Cl 旧シグネチャ
    /// <param name="elasticOnly">261201Cl 追加 (B1): 弾性の部分だけを求める (Imag は 0)。キャッシュの条件も別なので、吸収を含む値とは混ざらない</param>
    private (Complex Real, Complex Imag) GetUCore(double kV, Beam g, Beam? h, double inner, double outer, int nTheta, int nPhi, bool cache, bool fixedOrientation, bool elasticOnly = false)
    {
        //var key1 = compose(g.Index); // 261126Cl 変更前 (2 行。下の bucket の後へ)
        //var key2 = h is null ? int.MaxValue : compose(h.Index);
        // 261118Cl 追加 (codex2 第 2 回の単位 3): 鍵に電圧・積分角度・求積点数・模型を入れる (条件 UContext ごとの入れ物 + index の組)。研究用の元素ごとの倍率が掛かる annular は値の同一性を保証できないので迂回する
        // 261118Cl (codex2 第 3 回): 模型 (弾性のイオン・吸収) は uCtx を作るときに 1 度だけ読み、下の評価はすべて uCtx の値を使う (評価の途中で設定が変わっても、鍵と値の模型が食い違わない)。
        //   研究用の倍率も 1 度だけ読み、判定と呼び出しで同じ参照を使う。入れ物は入口で 1 度だけ取り、探すところから格納までそれを使う
        //   (途中で Clear されたら、値は捨てられる古い世代へ入り、新しい世代には入らない)
        // var uCtx = UContextOf(kV, inner, outer, nTheta, nPhi); // 261201Cl 変更前
        var uCtx = UContextOf(kV, inner, outer, nTheta, nPhi, elasticOnly); // 261201Cl 変更 (B1)
        var researchScale = BackscatterSourceScaleForResearch;
        bool annular = !double.IsNaN(inner * outer);
        // var bucket = cache && !(researchScale != null && annular) ? uDictionary.Get(uCtx) : null; // 261201Cl 変更前
        var bucket = cache && (!annular || fixedOrientation && researchScale == null) ? uDictionary.Get(uCtx) : null; // 261201Cl 変更: 環状は、向きが固定の走行の内部の呼び出しだけがキャッシュを使う
        // 261126Cl 変更 (codex2 の査読 k1): 鍵はキャッシュを使う時だけ作る (cache:false などの直接の評価を、鍵の範囲 (±2²⁰) の検査で止めない)
        var ukey = bucket == null ? default : new UKey(compose(g.Index), h is null ? NoHKey : compose(h.Index));
        // if (!uDictionary.TryGetValue((key1, key2), out (Complex real, Complex imag) U)) // 261109Cl 変更前: cache:false でも読み出しはしていた (鍵に電圧・積分角度が無いので、前の電圧や後方散乱の値を拾いうる)
        (Complex real, Complex imag) U = default;
        // if (!cache || !uDictionary.TryGetValue((key1, key2), out U)) // 261109Cl 変更 (codex2 第18回): cache:false は読み書きとも迂回 // 261118Cl 変更前
        //if (bucket == null || !bucket.Map.TryGetValue((key1, key2), out U)) // 261118Cl 変更: 完全な鍵 (入口で得た入れ物) // 261126Cl 変更前
        if (bucket == null || !bucket.Map.TryGetValue(ukey, out U)) // 261126Cl
        {
            EvaluateUHookForTest?.Invoke(); // 261201Cl 追加 (試験専用)
            var index = h is null ? g.Index : g.Index.Minus(h.Index);// (g.H - h.H, g.K - h.K, g.L - h.L) ;

            var s2 = h is null ? g.Vec!.Length2 / 4 : (g.Vec! - h.Vec!).Length2 / 4;
            //var k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV);
            //double a = Crystal.A, b = Crystal.B, c = Crystal.C; // 261230Cl 変更前 (使っていない)

            //260614Cl IonFull で単位胞が非中性 (Σq≠0) のときは単極子を足さず IonScreened (有限部分のみ) にフォールバックする。
            //  g≠0 の裸単極子は単位胞電荷中性 Σq=0 を前提とし、非中性では周期格子の正味電荷で ill-defined になるため。
            //  有限部分 (es.Factor) は Σq に依らず well-defined なので維持。判定は uDictionary キャッシュミス時 (= 計算実体時) に毎回行うので
            //  原子編集 (AddAtoms/DeleteAtoms) にも追従し、static モデルの per-instance キャッシュとも鮮度が一致する。
            // bool addMonopole = _elasticIonModel == ElasticIonModel.IonFull && Math.Abs(NetCellCharge()) <= 1e-6; // 261118Cl 変更前
            bool addMonopole = uCtx.Ion == ElasticIonModel.IonFull && Math.Abs(NetCellCharge()) <= 1e-6; // 261118Cl 変更: 入口で読んだ模型

            Complex fReal = 0, fImag = 0;
            foreach (var atoms in Crystal.Atoms)
            {
                //260613Cl ElasticIonModel 分岐: Neutral=中性原子(sub→0 強制, [z][0] は常に中性エントリ) / IonScreened(旧挙動)=割当イオンの有限部分 / IonFull=有限+g≠0 単極子
                // int sub = _elasticIonModel == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261118Cl 変更前
                int sub = uCtx.Ion == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261118Cl 変更: 入口で読んだ模型
                var es = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][sub];//5 gaussian
                var esAbs = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][0]; // 261225Cl 追加: 吸収 (下の imag) は、イオンの割り当てがあっても中性原子の因子から (ElasticIonModel の説明)
                //var es = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][atoms.SubNumberElectron];//260613Cl 旧: 常に割当イオン (= IonScreened 固定)
                //var es = AtomStatic.ElectronScatteringEightGaussian[atoms.AtomicNumber];//8 gaussian
                // var real = es.Factor(s2);//弾性散乱因子 (Peng 有限部分) // 261128Cl 変更前
                // 261128Cl 変更 (作者の決定 11-28): 中性原子 (sub = 0) の弾性の実部は Kirkland (相対論 HF、s ≤ 6 Å⁻¹ で DHF と 0.1 % 以内)。
                //  イオン (sub ≠ 0) は Kirkland に表が無いので Peng のまま。吸収 (下の imag) は従来どおり es (Peng の ES) から
                var real = uCtx.FactorTable == ElasticFactorTable.Kirkland && sub == 0
                    ? AtomStatic.ElectronScatteringKirkland[atoms.AtomicNumber].Factor(s2) : es.Factor(s2);//弾性散乱因子
                //260613Cl IonFull: Mott-Bethe 単極子 (AtomStatic.MottBetheMonopoleCoefficient·ΔZ/s² [nm]) を g≠0 のみ加算。s2==0 ⇔ g==0 が自動ハード分岐 → u0(平均内部ポテンシャル)は従来の有限部分和のまま不変。
                //260614Cl 非中性結晶では addMonopole=false で単極子を落とす (IonScreened フォールバック)。
                if (addMonopole && es.Valence != 0 && s2 > 0)
                    real += AtomStatic.MottBetheMonopoleCoefficient * es.Valence / s2;

                var dsf = atoms.Dsf;
                var zero = dsf.IsZero;
                double imag = zero ? 0 : double.NaN, m = zero ? 0 : double.NaN;
                foreach (var atom in atoms.Atom)
                {
                    if (!zero)
                    {
                        if ((!dsf.UseIso && index != (0, 0, 0)) || double.IsNaN(imag))//非等方でg≠0の時、あるいは初めての時
                        {
                            if (dsf.UseIso)
                                m = dsf.Biso;
                            else if (index == (0, 0, 0))
                                //m = double.IsNaN(dsf.Biso) ? dsf.Biso000 : dsf.Biso; // 261105Cl 変更前
                                m = dsf.BisoEffective; // 261105Cl 変更: 非等方で Iso が 0 以下のときも B_eq (選択規則は Dsf.BisoEffective に集約)
                            else
                            {
                                var (H, K, L) = atom.Operation.ConvertPlaneIndex(index);
                                m = (dsf.B11 * H * H + dsf.B22 * K * K + dsf.B33 * L * L + 2 * dsf.B12 * H * K + 2 * dsf.B23 * K * L + 2 * dsf.B31 * L * H) / s2;
                            }
                            // if (double.IsNaN(m)) // 261201Cl 変更前
                            if (!(m > 0)) // 261201Cl 変更 (作者の決定): 負の B (CIF の負の U_iso、正定値でない ADP の g の方向) も 0 とみなす (g = 0 の BisoEffective と同じ規則)。旧は exp(+…) で U′ が非有限になった
                                m = 0;

                            // imag = m == 0 ? 0 : double.IsNaN(inner * outer) ? es.FactorImaginary(kV, s2, m) : // 261110Cl 変更前
                            // imag = m == 0 ? 0 : double.IsNaN(inner * outer) ? FactorImaginaryMemo(es, atoms.AtomicNumber, sub, kV, s2, m) : // 261110Cl 変更: (元素, 電圧, s², m) で記憶 (値は同じ) // 261118Cl 変更前
                            //     h is null ? es.FactorImaginaryAnnular(kV, g.Vec, m, inner, outer, nTheta, nPhi) : es.FactorImaginaryAnnular(kV, g.Vec, h.Vec, m, inner, outer, nTheta, nPhi);//非弾性散乱因子 答えは無次元
                            // if (BackscatterSourceScaleForResearch != null && !double.IsNaN(inner * outer)) // 261107Cl 追加 (研究用の口、既定 null): annular の分だけ元素ごとの倍率
                            //     imag *= BackscatterSourceScaleForResearch(atoms.AtomicNumber, kV);
                            // 261118Cl 変更 (codex2 第 3 回): 吸収の模型と研究用の倍率は入口で読んだ値を渡す
                            // 261225Cl 変更: es・sub → esAbs・0 (以下 3 行)
                            imag = m == 0 || elasticOnly ? 0 : !annular ? FactorImaginaryMemo(esAbs, atoms.AtomicNumber, 0, kV, s2, m, uCtx.Absorption) :
                                h is null && !cache ? FactorImaginaryAnnularMemo(esAbs, atoms.AtomicNumber, 0, kV, g.Vec!, m, inner, outer, nTheta, nPhi, uCtx.Absorption) : // 261219Cl 追加: 指数の鍵で記憶しない呼び出し (後方源の 3 点) は、長さの等しい G をまとめて記憶する
                                h is null ? esAbs.FactorImaginaryAnnular(kV, g.Vec!, m, inner, outer, nTheta, nPhi, model: uCtx.Absorption) : esAbs.FactorImaginaryAnnular(kV, new(g.Vec!.X, g.Vec.Y, -g.Vec.Z), new(h.Vec!.X, h.Vec.Y, -h.Vec.Z), m, inner, outer, nTheta, nPhi, model: uCtx.Absorption);//非弾性散乱因子 答えは無次元 // 261231Cl 変更: 2 ベクトルの積分は z を入射の向きに測る (実験室の −z)。以前は z の符号が逆で、高次ラウエ帯の反射の核が誤っていた
                            if (researchScale != null && annular) // 261107Cl 追加 (研究用の口、既定 null): annular の分だけ元素ごとの倍率
                                imag *= researchScale(atoms.AtomicNumber, kV);
                        }
                    }
                    var d = Exp(-m * s2 + TwoPiI * (atom * index)) * atoms.Occ; //20240524 位相項 (TwoPiI・・・)の符号をプラスに変更 (これで、対称心の結晶の計算が上手くいくはず 三菱・中村)
                    fReal += real * d;
                    fImag += imag * d;
                }
            }
            //係数については、 Kirklandの教科書のp120参照
            //相対論補正
            var gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;

            U = (fReal * gamma / Math.PI / Crystal.Volume, fImag * gamma / Math.PI / Crystal.Volume);
            // if (kV > 0) // 261108Cl 変更前
            // if (kV > 0 && cache) // 261118Cl 変更前
            //     uDictionary.TryAdd((key1, key2), U);
            if (kV > 0 && bucket != null) // 261118Cl 変更: 完全な鍵で格納 (入口で得た入れ物へ)
                bucket.Map.TryAdd(ukey, U); // 261126Cl (key1, key2) → ukey
        }
        return U;
    }
    /// <summary>261110Cl 追加: 局所形式の非弾性散乱因子 (FactorImaginary、約 900 点の数値積分) の記憶。値は (元素, 電荷, 電圧, s², m) だけで決まる純粋な関数なので、
    /// 鍵が同じなら同じ値 (ビット単位) を返す。ビーム選択の新方式の差の表 (数十万の d、|d|² の種類は数千) や大きな N の行列で同じ s² が何度も現れる。
    /// 件数が上限を超えたら空にする (プロセス全体で共有、スレッドに安全)。弾性の因子の模型 (AbsorptionElasticModel、プロセス全体の切り替え) も鍵に入れる</summary>
    static readonly ConcurrentDictionary<(int z, int sub, double kV, double s2, double m, AbsorptionElasticModel model), double> s_factorImaginaryMemo = new();
    const int FactorImaginaryMemoLimit = 2_000_000;
    static int s_factorImaginaryMemoCount; // 261219Cl 追加
    // static double FactorImaginaryMemo(AtomStatic.ES es, int z, int sub, double kV, double s2, double m) // 261118Cl 変更前 (模型は鍵を作るときと積分の求積点で別々に読んでいた)
    static double FactorImaginaryMemo(AtomStatic.ES es, int z, int sub, double kV, double s2, double m, AbsorptionElasticModel model) // 261118Cl 変更 (codex2 第 3 回): 模型は呼び出し側で読んだ値を鍵と積分の両方に使う
    {
        // var key = (z, sub, kV, s2, m, AbsorptionElasticModel); // 261118Cl 変更前
        var key = (z, sub, kV, s2, m, model);
        if (s_factorImaginaryMemo.TryGetValue(key, out var v)) return v;
        // v = es.FactorImaginary(kV, s2, m); // 261118Cl 変更前
        v = es.FactorImaginary(kV, s2, m, model: model);
        // if (s_factorImaginaryMemo.Count >= FactorImaginaryMemoLimit) s_factorImaginaryMemo.Clear(); // 261219Cl 変更前 (Count は辞書の全部の錠を取るので、並列の作業が互いに待っていた)
        // s_factorImaginaryMemo.TryAdd(key, v);
        if (s_factorImaginaryMemo.TryAdd(key, v) && Interlocked.Increment(ref s_factorImaginaryMemoCount) >= FactorImaginaryMemoLimit) // 261219Cl 変更: 件数は足した側で数える
        {
            Interlocked.Exchange(ref s_factorImaginaryMemoCount, 0);
            s_factorImaginaryMemo.Clear();
        }
        return v;
    }

    /// <summary>261219Cl 追加: 環状 (EBSD の後方半球など) の局所形式の非弾性散乱因子の記憶。値は鍵だけで決まる純粋な関数。
    /// 後方源の 3 点 (<see cref="BackSourceAxisNodes"/>) は G の長さと軸との角だけで決まるので、対称で長さの等しい G (立方晶で最大 48 個、どの結晶でも ±G の 2 個) の積分が 1 回で済む</summary>
    static readonly ConcurrentDictionary<(int z, int sub, double kV, (double x, double y, double z) g, double m, (double inner, double outer, int nTheta, int nPhi) range, AbsorptionElasticModel model), double> s_factorAnnularMemo = new();
    static int s_factorAnnularMemoCount;
    const int FactorAnnularMemoLimit = 300_000;
    static double FactorImaginaryAnnularMemo(AtomStatic.ES es, int z, int sub, double kV, Vector3DBase g, double m, double inner, double outer, int nTheta, int nPhi, AbsorptionElasticModel model)
    {
        var key = (z, sub, kV, (g.X, g.Y, g.Z), m, (inner, outer, nTheta, nPhi), model);
        if (s_factorAnnularMemo.TryGetValue(key, out var v)) return v;
        v = es.FactorImaginaryAnnular(kV, new Vector3DBase(key.Item4.X, key.Item4.Y, key.Item4.Z), m, inner, outer, nTheta, nPhi, model: model); // 鍵と同じ座標の写し (Vector3DBase は書き換えられる)
        if (s_factorAnnularMemo.TryAdd(key, v) && Interlocked.Increment(ref s_factorAnnularMemoCount) >= FactorAnnularMemoLimit)
        {
            Interlocked.Exchange(ref s_factorAnnularMemoCount, 0);
            s_factorAnnularMemo.Clear();
        }
        return v;
    }

    /// <summary>局所ポテンシャル形式で計算</summary>
    public (Complex Real, Complex Imag) getU(Beam g) => getU(AccVoltage, g);

    /// <summary>g=0 のuの値を得る</summary>
    // public (Complex Real, Complex Imag) getU(double voltage) => getU(voltage, new Beam((0, 0, 0), new Vector3DBase(0, 0, 0))); // 261118Cl 変更前
    // 261118Cl 変更 (codex2 第 2 回の単位 2): uDictionary の鍵には当時は電圧が入らず (今は UContext で入る。261230Cl 訂正)、キャッシュから読むと前の計算の電圧の U0 を返しえた。
    //   RunAlchemi は読む前に Clear していなかったので、同じ BetheMethod で先に別の電圧の SAED を計算すると U0 が 14 % 違い、
    //   ALCHEMI の結果が相対 4.6e-6 ずれた (tools/AlchemiCheck staleu0)。U0 は 1 回の計算で 1 度しか読まないので、常にその電圧で評価する
    public (Complex Real, Complex Imag) getU(double voltage) => getU(voltage, new Beam((0, 0, 0), new Vector3DBase(0, 0, 0)), cache: false);

    /// <summary>261220Ch 追加: MC 開始時に吸収長用の構造と散乱模型を固定する。エネルギーは MC の後で決まる。</summary>
    public static BetheMethod ForMonteCarloAbsorption(Crystal crystal)
    {
        var settings = RunSettings.Capture();
        var copy = new Crystal(crystal);
        copy.FillMissingB();
        return new BetheMethod(copy) { pinnedRunSettings = settings };
    }

    /// <summary>260923Cl 追加: Bloch 波の平均吸収長 λ_abs(E) = K/(2π U'_0) [nm] (強度の減衰、経路長) をエネルギー格子 [keV] ごとに返す。
    /// U'_0 は g = 0 の吸収ポテンシャル (熱散漫、<see cref="AbsorptionElasticModel"/> に従う)、K は真空の波数 (結晶内との差は U₀/2K² ≈ 10⁻⁴)。
    /// EBSD の源の深さを「最後のコヒーレンス破壊事象」で取るとき、MC の生存確率とマスターパターンの平均吸収の二重計上を除くのに使う
    /// (<see cref="EbsdMonteCarloDistribution.FillPathLengthWeights"/>)。U'_0 ≤ 0 (B 未設定など) のエネルギーは +∞ (補正なし)。</summary>
    public double[] MeanAbsorptionLengthNm(double[] energiesKeV)
    {
        var result = new double[energiesKeV.Length];
        for (int i = 0; i < energiesKeV.Length; i++)
        {
            double kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(energiesKeV[i]);
            uDictionary.Clear(); // 以前の鍵は電圧を含まず、エネルギーごとに空にする必要があった。今は電圧も鍵 (UContext) に入り、下の getU はキャッシュを使わない (261230Cl 訂正)
            double uPrime0 = getU(energiesKeV[i]).Imag.Real;
            result[i] = uPrime0 > 0 ? kvac / (2 * Math.PI * uPrime0) : double.PositiveInfinity;
        }
        uDictionary.Clear();
        uDictionary.Clear(); // 261014Cl 追加: 最後のエネルギーの U を残さない (呼び出し元の AccVoltage と食い違うため)
        return result;
    }

    /// <summary>
    /// 260316Cl 追加
    /// Find_gVectors の最終ループ向け最適化オーバーロード (h=null, inner/outer=NaN の場合)。
    /// uDictionary のキャッシュヒット時は new Beam() のヒープ割り当てを一切行わない。
    /// キャッシュミス時 (初回のみ) は既存メソッドに委譲するため、ロジックの重複はない。
    /// Beam は class (参照型) なので、旧実装 getU(kV, new Beam(index, vec)) は
    /// Find_gVectors の最終ループで count 回のヒープ割り当てを発生させていた。
    /// </summary>
    public (Complex Real, Complex Imag) getU(in double kV, in (int h, int k, int l) index, in Vector3DBase vec)
    {
        var key1 = compose(index);
        //const int key2 = int.MaxValue; // h = null に相当するキー // 261126Cl 変更前
        const long key2 = NoHKey; // h = null に相当するキー // 261126Cl
        // キャッシュヒット → Beam 生成なしで即返却 (= 割り当てゼロ)
        // if (uDictionary.TryGetValue((key1, key2), out (Complex real, Complex imag) U)) // 261118Cl 変更前
        if (uDictionary.Get(UContextOf(kV, double.NaN, double.NaN, 60, 20)).Map.TryGetValue(new UKey(key1, key2), out (Complex real, Complex imag) U)) // 261118Cl 変更: 完全な鍵 (全立体角・この電圧・今の模型) // 261126Cl (key1, key2) → UKey
            return U;
        // キャッシュミス (初回のみ) → 既存メソッドに委譲。一時 Beam は 1 度だけ生成される。
        return getU(kV, new Beam(index, vec));
    }

    /// <summary>
    /// 260602Cl 追加: STEM 非弾性 U 行列向け。combined index と元の3つの逆格子ベクトル
    /// (vq=qList[q], vi=Beams[i], vj=Beams[j]) を受け取り、局所 annular ポテンシャル U'(q+g_i-g_j) を返す。
    /// 旧実装は getU(kV, qList[q] + Beams[i] - Beams[j], null, inner, outer) で要素ごとに Beam を
    /// 2個ヒープ割り当てしていた (O(qList×bLen²) の GC 圧)。本 overload は cache hit 時に vec 計算もせず
    /// 即返却し、miss 時のみ vec = vq + vi - vj と Beam を1度だけ生成する。
    /// キー計算 (compose) は旧実装と同一なので結果は厳密に不変。
    /// 261201Cl 変更 (⑧ A): 上の「cache hit 時に即返却」「結果は厳密に不変」は、全立体角 (inner・outer が NaN) と STEM の fillUq (private の GetUStemIndexKey) だけの話。
    /// 環状の公開の呼び出しは、キャッシュせず、合成したベクトル vq + vi − vj をその場で毎回評価する (Beam 版の公開の入口と同じ。cache: true でも環状は毎回評価する)
    /// </summary>
    public (Complex Real, Complex Imag) getU(in double kV, in (int h, int k, int l) index,
        in Vector3DBase vq, in Vector3DBase vi, in Vector3DBase vj,
        double inner, double outer, int nTheta = 60, int nPhi = 20)
    {
        //var key1 = compose(index); // 261126Cl 変更前 (3 行。鍵は下の条件の右辺で作る = 研究用の倍率で迂回する時は作らない)
        //const int key2 = int.MaxValue; // h = null に相当するキー
        // if (uDictionary.TryGetValue((key1, key2), out (Complex real, Complex imag) U)) // 261118Cl 変更前: 角度範囲を区別せず、同じ index の全立体角の値を返しえた (A1 と同じ型)
        //if (BackscatterSourceScaleForResearch == null && uDictionary.Get(UContextOf(kV, inner, outer, nTheta, nPhi)).Map.TryGetValue((key1, key2), out (Complex real, Complex imag) U)) // 261118Cl 変更: 角度範囲・求積点数まで含む鍵 // 261126Cl 変更前
        // if (BackscatterSourceScaleForResearch == null && uDictionary.Get(UContextOf(kV, inner, outer, nTheta, nPhi)).Map.TryGetValue(new UKey(compose(index), NoHKey), out (Complex real, Complex imag) U)) // 261126Cl // 261201Cl 変更前 (3 行。STEM の高速経路へ移した)
        //     return U; // cache hit → vec 計算・割り当てゼロ
        // return getU(kV, new Beam(index, vq + vi - vj), null, inner, outer, nTheta, nPhi); // miss 時のみ vec/Beam を生成
        if (!double.IsNaN(inner * outer)) // 261201Cl 変更 (⑧ A): 環状はキャッシュせず、その場のベクトルで評価する
            return getU(kV, new Beam(index, vq + vi - vj), null, inner, outer, nTheta, nPhi);
        return GetUStemIndexKey(kV, index, vq, vi, vj, inner, outer, nTheta, nPhi); // 全立体角: 値は向きに依らないので、HKL だけで引く
    }

    /// <summary>261201Cl 追加 (⑧ A): STEM の fillUq の高速経路 (旧の公開の三ベクトル版の本体)。RunSTEM の専用の個体の中で結晶の向きが固定なので、合成 HKL だけで引く。
    /// 当たれば割り当てゼロ、外れたときだけ vec = vq + vi − vj と Beam を作る</summary>
    private (Complex Real, Complex Imag) GetUStemIndexKey(double kV, (int h, int k, int l) index, Vector3DBase vq, Vector3DBase vi, Vector3DBase vj, double inner, double outer, int nTheta = 60, int nPhi = 20)
    {
        if (BackscatterSourceScaleForResearch == null && uDictionary.Get(UContextOf(kV, inner, outer, nTheta, nPhi)).Map.TryGetValue(new UKey(compose(index), NoHKey), out (Complex real, Complex imag) U))
            return U;
        return GetUCore(kV, new Beam(index, vq + vi - vj), null, inner, outer, nTheta, nPhi, cache: true, fixedOrientation: true);
    }

    //private readonly ConcurrentDictionary<(int Key1, int Key2), (Complex Real, Complex Imag)> uDictionary = []; // 261105Cl 変更前
    // private ConcurrentDictionary<(int Key1, int Key2), (Complex Real, Complex Imag)> uDictionary = []; // 261105Cl readonly を外した: STEM 専用の複製 (RunSTEM) に新しいキャッシュを持たせるため // 261118Cl 変更前
    private UCache uDictionary = new(); // 261118Cl 変更: 完全な鍵 (条件 UContext ごとの入れ物 + index の組)

    /// <summary>261118Cl 追加 (codex2 第 2 回の単位 3): <see cref="uDictionary"/> の条件の部分の鍵。以前の鍵は index の組 (Key1, Key2) だけで、電圧・積分角度・模型を含まず、
    /// 呼び出し側の Clear の時機に正しさを頼っていた。その結果、検出器範囲の U′ が全立体角の値として残った不具合 (A1) と、前の電圧の U0 を使った不具合
    /// (2f804a1・RunAlchemi) が実際に起きた。全立体角 (inner/outer が NaN) のときは角度と求積点数を正規化して 1 つの鍵にそろえる。
    /// 結晶の中身 (原子・B) の変更は鍵に入らないので、既存の Clear (計算の開始時) を寿命の管理として残す</summary>
    // internal readonly record struct UContext(double KV, double Inner, double Outer, int NTheta, int NPhi, ElasticIonModel Ion, AbsorptionElasticModel Absorption) // 261128Cl 変更前
    internal readonly record struct UContext(double KV, double Inner, double Outer, int NTheta, int NPhi, ElasticIonModel Ion, AbsorptionElasticModel Absorption,
        ElasticFactorTable FactorTable = ElasticFactorTable.Kirkland, // 261128Cl 追加: 弾性の散乱因子の表も鍵に
        bool ElasticOnly = false) // 261201Cl 追加 (B1): 弾性の部分だけの値 (Imag は 0) を、吸収を含む値と別の入れ物に
    {
        /// <summary>ハッシュを計算せずに比べる (NaN どうしは同じとみなす)</summary>
        public bool Same(in UContext o) => KV == o.KV && NTheta == o.NTheta && NPhi == o.NPhi && Ion == o.Ion && Absorption == o.Absorption && FactorTable == o.FactorTable && ElasticOnly == o.ElasticOnly // 261128Cl 変更: 表も。261201Cl: 弾性だけかも
            && (Inner == o.Inner || double.IsNaN(Inner) && double.IsNaN(o.Inner)) && (Outer == o.Outer || double.IsNaN(Outer) && double.IsNaN(o.Outer));
    }

    /// <summary>261118Cl 追加: <see cref="UContext"/> を作る (全立体角なら角度と点数を正規化)。
    /// 261118Cl 変更 (単位 4): static をやめ、run の開始時に固定した設定 (<see cref="pinnedRunSettings"/>) があればそちらの模型を使う</summary>
    private UContext UContextOf(double kV, double inner, double outer, int nTheta, int nPhi, bool elasticOnly = false) // 261201Cl 変更 (B1): elasticOnly を足した (旧: (kV, inner, outer, nTheta, nPhi))
    {
        bool annular = !double.IsNaN(inner * outer);
        var pinned = pinnedRunSettings;
        return new UContext(kV, annular ? inner : double.NaN, annular ? outer : double.NaN, annular ? nTheta : 0, annular ? nPhi : 0,
            pinned?.Ion ?? _elasticIonModel, pinned?.Absorption ?? AbsorptionElasticModel, pinned?.FactorTable ?? ElasticFactorTable, elasticOnly); // 261128Cl 変更: 表も
    }

    /// <summary>261118Cl 追加: getU のキャッシュ。条件 (<see cref="UContext"/>) ごとの入れ物の中を、従来どおり index の組 (UKey = long 2 つ。261230Cl 訂正) で引く。
    /// 1 回の計算の中では条件が変わらないので、直前に使った入れ物を覚えて条件の比較だけで済ませる (ハッシュは入れ物を替えるときだけ)。
    /// 9 つの欄の鍵を毎回ハッシュする形では、キャッシュに当たる getU が 5.2 → 8.4 ns に遅くなった (BenchmarkDotNet、UCacheKeyBenchmark)。
    /// <para>261118Cl 変更 (codex2 第 3 回): 入れ物の一覧と「直前の入れ物」をまとめて 1 つの世代 (<see cref="Generation"/>) にし、Clear は世代の参照を
    /// 新しいものへ差し替えるだけにした。以前は Clear (一覧を空にし、直前を null に) と、別のスレッドの「入れ物を取る → 直前に書く」が重なると、
    /// 消したはずの入れ物が直前として戻りえた。また getU は格納のときに入れ物を取り直していたので、Clear の前の条件で計算した値が新しい一覧へ入りえた。
    /// 今は getU が入口で <see cref="Get"/> を 1 度だけ呼び、探すところから格納までその入れ物を使う。Clear と重なった値は古い世代に入り、読まれずに捨てられる</para></summary>
    internal sealed class UCache // 261118Cl: テスト (Crystallography.Tests) から世代の切り離しを検査するため internal
    {
        public sealed class Bucket(UContext ctx)
        {
            public readonly UContext Ctx = ctx;
            //public readonly ConcurrentDictionary<(int Key1, int Key2), (Complex Real, Complex Imag)> Map = new(); // 261126Cl 変更前
            //public readonly ConcurrentDictionary<(int Key1, int Key2), (Complex Real, Complex Imag)> Map = new(); // 261126Cl 変更前
            public readonly ConcurrentDictionary<UKey, (Complex Real, Complex Imag)> Map = new(); // 261126Cl 変更: 64 bit の鍵 2 つ (軽い hash の専用の型)
        }
        private sealed class Generation
        {
            public readonly ConcurrentDictionary<UContext, Bucket> Buckets = new();
            public volatile Bucket? Last;
        }
        private volatile Generation gen = new();

        /// <summary>条件 ctx の入れ物を今の世代から得る。呼び出し側は、得た入れ物を探すところから格納まで使い続けること</summary>
        public Bucket Get(in UContext ctx)
        {
            var g = gen;
            var b = g.Last;
            if (b != null && b.Ctx.Same(ctx)) return b;
            b = g.Buckets.GetOrAdd(ctx, static c => new Bucket(c));
            g.Last = b;
            return b;
        }

        /// <summary>世代ごと差し替える (古い世代を使っている途中の getU は、そのまま古い世代へ書いて終わる)</summary>
        public void Clear() => gen = new Generation();
    }

    #region STEM-EDX U_ion (260801Cl 追加)

    /// <summary>260801Cl 追加: STEM-EDX U_ion 行列要素 (設計書 §3.3 の確定式)。getU / uDictionary から完全独立。
    /// U(G) = k_vac/(2πV_cell) Σ_a Occ_a e^{−M_a(G)} σ F(s) e^{−2πiG·r_a}、G = q+g_i−g_j、s = |G|/2。
    /// 負位相 e^{−2πiG·r_a} を直接生成 (既存 getU の「正位相を作って共役」という経験的規約を持ち込まない)。
    /// γ 補正は掛けない (σ/F の E0 依存に相対論効果込み、§3.3)。G は combined hkl から正準再構築する
    /// (vq+vi−vj の浮動小数和はスレッド到達順で最下位ビットが揺れるため使わない、§5.7-4)。</summary>
    public Complex ComputeIonizationU(in (int h, int k, int l) index, in Matrix3D mat, IonizationData data, in double kvac)//260801Cl internal→public (EdxCheck harness から検証するため)
    {
        if (data.Shape is CoherentPathShape) return index == (0, 0, 0) ? kvac / (2 * Math.PI) : 0; // 261222Cl 追加: どこでも同じ確率の電離
        var vec = mat * index;      //正準 G ベクトル (qList 構築と同じ mat = BaseRotation * MatrixInverseTransposed)
        var s2 = vec.Length2 / 4;   //(|G|/2)² [nm⁻²] (GetUCore の s2 と同一定義。261230Cl 訂正)
        Span<double> sv = stackalloc double[1], fv = stackalloc double[1];
        sv[0] = Math.Sqrt(s2);      //s = |G|/2 [nm⁻¹]
        data.Shape.Evaluate(sv, fv);
        Complex structureSum = 0;
        foreach (var atoms in Crystal.Atoms)
        {
            if (atoms.AtomicNumber != data.Target.Z) continue;//元素フィルタ付き独立実装 (設計書 §2)
            //DWF exp(−M_a(G)) は GetUCore (261230Cl 訂正) と同一の m 算出 (等方 Biso / 非等方 B11..B31)。
            //TDS の (1−exp) 構造や m==0 → imag=0 の分岐は持ち込まない (§3.2: G=0 で 1、総断面積は熱振動で消えない)
            var dsf = atoms.Dsf;
            var zero = dsf.IsZero;
            double m = zero ? 0 : double.NaN;
            foreach (var atom in atoms.Atom)
            {
                if (!zero && ((!dsf.UseIso && index != (0, 0, 0)) || double.IsNaN(m)))//非等方でg≠0の時、あるいは初めての時
                {
                    if (dsf.UseIso)
                        m = dsf.Biso;
                    else if (index == (0, 0, 0))
                        //m = double.IsNaN(dsf.Biso) ? dsf.Biso000 : dsf.Biso; // 261105Cl 変更前
                        m = dsf.BisoEffective; // 261105Cl 変更: 非等方で Iso が 0 以下のときも B_eq (選択規則は Dsf.BisoEffective に集約)
                    else
                    {
                        var (H, K, L) = atom.Operation.ConvertPlaneIndex(index);
                        m = (dsf.B11 * H * H + dsf.B22 * K * K + dsf.B33 * L * L + 2 * dsf.B12 * H * K + 2 * dsf.B23 * K * L + 2 * dsf.B31 * L * H) / s2;
                    }
                    // if (double.IsNaN(m)) // 261201Cl 変更前
                    if (!(m > 0)) // 261201Cl 変更: 負の B も 0 とみなす (getU と同じ規則)
                        m = 0;
                }
                structureSum += Exp(-m * s2 - TwoPiI * (atom * index)) * atoms.Occ;//負位相直生成
            }
        }
        return kvac / (2 * Math.PI * Crystal.Volume) * data.TotalCrossSectionNm2 * fv[0] * structureSum;
    }

    /// <summary>260801Cl 追加: 1 つの q に対する EDX U_ion 行列 (bLen×bLen) を dest[destOffset..] へ column-major で生成する
    /// (dest[destOffset + j*bLen + i] = U(i,j)、fillUq / native _STEM_InelasticQ と同じレイアウト契約)。
    /// cache は run-scoped の combined-hkl キャッシュ (uDictionary と完全分離)。値は正準再構築 G から決定的に計算されるため、
    /// ConcurrentDictionary の勝者スレッドに依らず同一値になる。</summary>
    public void FillIonizationUq(Beam[] beams, in (int h, int k, int l) qIndex, in Matrix3D mat, IonizationData data, in double kvac,
        Complex[] dest, int destOffset, ConcurrentDictionary<(int H, int K, int L), Complex> cache)//260801Cl internal→public (EdxCheck harness から検証するため)
    {
        var bLen = beams.Length;
        for (int j = 0; j < bLen; j++)
        {
            var (jh, jk, jl) = beams[j].Index;
            for (int i = 0; i < bLen; i++)
            {
                var (ih, ik, il) = beams[i].Index;
                var hkl = (qIndex.h + ih - jh, qIndex.k + ik - jk, qIndex.l + il - jl);
                if (!cache.TryGetValue(hkl, out var u))
                {
                    u = ComputeIonizationU(hkl, mat, data, kvac);
                    cache.TryAdd(hkl, u);
                }
                dest[destOffset + j * bLen + i] = u;
            }
        }
    }

    #endregion
    #endregion

    #region ポテンシャルのマトリックス
    private Complex[] getPotentialMatrix(Beam[] b)
    {
        var potentialMatrix = GC.AllocateUninitializedArray<Complex>(b.Length * b.Length);
        getPotentialMatrix(b.Length, b, ref potentialMatrix);
        return potentialMatrix;
    }

    private void getPotentialMatrix(int dim, Beam[] b, ref Complex[] potentialMatrix)
    {
        for (int col = 0; col < dim; col++)
            for (int row = 0; row < dim; row++)
            {
                var (Real, Imag) = getU(b[col] - b[row]);
                potentialMatrix[row + col * dim] = row == col ? ImaginaryOne * Imag : Real + ImaginaryOne * Imag;
            }
    }

    // 261231Cl 変更前: 非局所形式のポテンシャルの行列。結晶の座標の g・h をそのまま積分へ渡していて、入射の向きが合わなかった → AddNonLocalAbsorption
    // private Complex[] getPotentialMatrix(Beam[] b, double nonLocalInner, double nonLocalOuter)
    // {
    //     var potentialMatrix = GC.AllocateUninitializedArray<Complex>(b.Length * b.Length);
    //     getPotentialMatrix(b.Length, b, ref potentialMatrix, nonLocalInner, nonLocalOuter);
    //     return potentialMatrix;
    // }
    //
    // private void getPotentialMatrix(int dim, Beam[] b, ref Complex[] potentialMatrix,
    //     double nonLocalInner, double nonLocalOuter)
    // {
    //     for (int col = 0; col < dim; col++)
    //         for (int row = 0; row < dim; row++)
    //         {
    //             // getU(kV, g, h, inner, outer) は h != null のとき非局所形式で虚部を計算:
    //             //   実部: f_e(|g-h|²/4) × 位相因子  → 局所形式と同一
    //             //   虚部: ∫∫ f(k-g)f(k-h)(1-exp(-2M...)) sinθ dθdφ → g,h の両方に依存
    //             // var (Real, Imag) = getU(AccVoltage, b[col], b[row], nonLocalInner, nonLocalOuter); // 261201Cl 変更前
    //             var (Real, Imag) = GetUCore(AccVoltage, b[col], b[row], nonLocalInner, nonLocalOuter, 60, 20, cache: true, fixedOrientation: true); // 261201Cl 変更 (⑧ A): 呼び出し側 (EBSD の非局所吸収) は BaseRotation を固定して解くので、HKL の対の鍵で引く
    //             potentialMatrix[row + col * dim] = row == col ? ImaginaryOne * Imag : Real + ImaginaryOne * Imag;
    //         }
    // }
    #endregion

    #region 固有値問題対象のマトリックス
    /// <summary>固有値問題マトリックスを求める. パフォーマンス上の理由から、一次元配列にしている。(261230Cl 訂正)</summary>
    private Complex[] getEigenMatrix(Beam[] b, Complex[]? potentialMatrix = null)
    {
        var eigenMatrix = GC.AllocateUninitializedArray<Complex>(b.Length * b.Length);
        getEigenMatrix(b.Length, b, ref eigenMatrix, potentialMatrix);
        return eigenMatrix;
    }
    /// <summary>固有値問題マトリックスを求める. パフォーマンス上の理由から、一次元配列にしている。メモリ節約したい場合はeigenMatrixをShared.Rentして渡すこと。(261230Cl 訂正)</summary>
    private void getEigenMatrix(int dim, Beam[] b, ref Complex[] eigenMatrix, Complex[]? potentialMatrix = null)
    {
        bool isNull = potentialMatrix is null || potentialMatrix.Length != dim * dim;
        if (isNull)
        {
            potentialMatrix = Shared.Rent(dim * dim);
            getPotentialMatrix(dim, b, ref potentialMatrix);
        }
        //A行列を決定
        // 260829Cl 変更: P の除算を列側 (b[col].P) から行側 (b[row].P) へ修正。
        //   線形化 Bethe 方程式 γP_g C_g = Q_g C_g + Σ_h (Û_{g−h}+iU'_{g,h}) C_h の行列は行 g を P_g で割る
        //   A = D_P⁻¹B̃ で、固有ベクトル成分がそのまま平面波振幅 C_g になる (公開マニュアル appendix a3-bloch-wave と同一)。
        //   2021 年の 1 次元配列化 (column-major 消費化) の際にループ字面が据え置かれ、列割り M = B̃D_P⁻¹ = D_P·A·D_P⁻¹
        //   へ退行していた。固有値は相似変換で不変だが、固有列が P_g C_g となり回折振幅に P_g/P_0 が乗る
        //   (無吸収の保存量が本来の Σ P_g|ψ_g|² でなく非物理な Σ|ψ_g|²/P_g になっていた)。
        //   分子 (row=g, col=h) = Û_{g−h} は 20240524 の位相符号修正以降正しく、対角 Q_g/P_g は row==col なので不変。
        //   検証: tools/BetheDivCheck (無吸収流束不変量 + 修正前後の per-beam ψ 比 = P_0/P_g)。
        // 260829Cl 変更前 (260321Cl: 逆数を事前計算し除算→乗算へ):
        // for (int col = 0; col < dim; col++)
        // {
        //     var invP = 1.0 / b[col].P;
        //     var colBase = col * dim;
        //     for (int row = 0; row < dim; row++)
        //         eigenMatrix[colBase + row] = potentialMatrix[colBase + row] * invP;
        //     eigenMatrix[colBase + col] += b[col].Q * invP; // 260321Cl: 対角成分に Q/P を加算
        // }
        var invP = ArrayPool<double>.Shared.Rent(dim);
        for (int i = 0; i < dim; i++)
            invP[i] = 1.0 / b[i].P;
        for (int col = 0; col < dim; col++)
        {
            var colBase = col * dim;
            for (int row = 0; row < dim; row++)
                eigenMatrix[colBase + row] = potentialMatrix![colBase + row] * invP[row];
            eigenMatrix[colBase + col] += b[col].Q * invP[col]; // 対角成分に Q/P を加算 (行割りでも Q_g/P_g のまま)
        }
        ArrayPool<double>.Shared.Return(invP);
        if (isNull)
            Shared.Return(potentialMatrix!);
    }

    /// <summary>
    /// 260602Cl 追加: 事前計算済み basePotential (baseLen×baseLen, column-major) から gMap で指定した
    /// bLen 個のビーム部分集合を抽出して固有値問題行列を組む。EBSD のように beamsBase を P>0 で
    /// フィルタした場合でも、非局所吸収を含む basePotential を再計算せずそのまま部分抽出できる。
    /// 旧経路は getEigenMatrix(bLen, beams, ref eigenMatrix, pooledPotential) を呼んでいたが、
    /// pooled 配列は長さが bLen*bLen と一致しないため毎回ローカル形式で再計算され、
    /// UseNonLocalAbsorption=true のときに非局所吸収を静かに喪失していた。
    /// </summary>
    /// <param name="bLen">フィルタ後ビーム数</param>
    /// <param name="beams">フィルタ後ビーム配列 (P,Q を持つ。pooled の可能性があるので [0,bLen) のみ参照)</param>
    /// <param name="gMap">beams[g] が basePotential 内で対応する beamsBase インデックス</param>
    /// <param name="baseLen">basePotential の論理次元 (column-major のストライド)</param>
    /// <param name="basePotential">baseLen×baseLen のポテンシャル行列 (局所/非局所どちらでも可)</param>
    /// <param name="eigenMatrix">出力先 (bLen*bLen 以上の長さ)</param>
    private static void getEigenMatrix(int bLen, Beam[] beams, int[] gMap, int baseLen, Complex[] basePotential, ref Complex[] eigenMatrix)
    {
        // 前提: gMap は単射 (beamsBase は hkl 一意、P>0 フィルタは順序保存の部分集合)。よって row==col のとき
        // gMap[row]==gMap[col] となり base 対角 (Real を含まない i*Imag) を、row≠col では base 非対角を読む。
        // beams を並べ替えるとこの単射前提と呼び出し側の gMap 構築 (単調探索) が崩れるので並べ替えないこと。
        // 260829Cl 変更: P の除算を列側から行側へ修正 (通常版 getEigenMatrix と同じ退行の修正。理由はそちらのコメント参照)。
        // 260829Cl 変更前:
        // for (int col = 0; col < bLen; col++)
        // {
        //     var invP = 1.0 / beams[col].P;
        //     var colBase = col * bLen;
        //     var srcCol = gMap[col] * baseLen;
        //     for (int row = 0; row < bLen; row++)
        //         eigenMatrix[colBase + row] = basePotential[srcCol + gMap[row]] * invP;
        //     eigenMatrix[colBase + col] += beams[col].Q * invP; // 対角に Q/P を加算
        // }
        var invP = ArrayPool<double>.Shared.Rent(bLen);
        for (int i = 0; i < bLen; i++)
            invP[i] = 1.0 / beams[i].P;
        for (int col = 0; col < bLen; col++)
        {
            var colBase = col * bLen;
            var srcCol = gMap[col] * baseLen;
            for (int row = 0; row < bLen; row++)
                eigenMatrix[colBase + row] = basePotential[srcCol + gMap[row]] * invP[row];
            eigenMatrix[colBase + col] += beams[col].Q * invP[col]; // 対角に Q/P を加算 (行割りでも Q_g/P_g のまま)
        }
        ArrayPool<double>.Shared.Return(invP);
    }


    #endregion

    #region 候補となるg vectorsの検索
    // 261030Cl 変更: 方向の集合を FrozenSet から配列にした (BFS は foreach で回すだけで Contains は使わない)。
    //  FrozenSet は要素が 10 以下 (F・A・B・C・RH・Hex・P) では書いた順のまま列挙するが、12 要素の I はハッシュの順で列挙し、
    //  その順がプロセスごとに変わっていた (ValueTuple のハッシュの種がプロセスごと)。BFS の展開の順と候補の並びが変わり、
    //  I 格子の結晶だけ Find_gVectors の結果がプロセスの間で一致しなかった (BetheBench で Fe (alpha) の CBED が相対 0.76、パイロープ 0.98)。
    //  配列は書いた順で列挙するので、I 以外は従来とビット単位で同じ、I は書いた順に固定される。
    // static readonly FrozenSet<(int h, int k, int l)> directionF = new[] { (1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1), (-1, 1, 1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionA = new[] { (0, 1, 1), (0, 1, -1), (0, -1, 1), (0, -1, -1), (1, 0, 0), (-1, 0, 0) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionB = new[] { (1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1), (0, 1, 0), (0, -1, 0) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionC = new[] { (1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0), (0, 0, 1), (0, 0, -1) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionI = new[] { (1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0), (0, 1, 1), (0, 1, -1), (0, -1, 1), (0, -1, -1), (1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionRH = new[] { (1, 0, 1), (0, -1, 1), (-1, 1, 1), (-1, 0, -1), (0, 1, -1), (1, -1, -1) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionHex = new[] { (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (1, -1, 0), (-1, 1, 0), (0, 0, 1), (0, 0, -1) }.ToFrozenSet();
    // static readonly FrozenSet<(int h, int k, int l)> directionP = new[] { (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1) }.ToFrozenSet();
    static readonly (int h, int k, int l)[] directionF = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1), (-1, 1, 1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1)];
    static readonly (int h, int k, int l)[] directionA = [(0, 1, 1), (0, 1, -1), (0, -1, 1), (0, -1, -1), (1, 0, 0), (-1, 0, 0)];
    static readonly (int h, int k, int l)[] directionB = [(1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1), (0, 1, 0), (0, -1, 0)];
    static readonly (int h, int k, int l)[] directionC = [(1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0), (0, 0, 1), (0, 0, -1)];
    static readonly (int h, int k, int l)[] directionI = [(1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0), (0, 1, 1), (0, 1, -1), (0, -1, 1), (0, -1, -1), (1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1)];
    static readonly (int h, int k, int l)[] directionRH = [(1, 0, 1), (0, -1, 1), (-1, 1, 1), (-1, 0, -1), (0, 1, -1), (1, -1, -1)];
    static readonly (int h, int k, int l)[] directionHex = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (1, -1, 0), (-1, 1, 0), (0, 0, 1), (0, 0, -1)];
    static readonly (int h, int k, int l)[] directionP = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)];
    //static int compose(int h, int k, int l) => ((h + 255) << 20) + ((k + 255) << 10) + l + 255; // 261126Cl 変更前 (3 行)
    //static int compose((int h, int k, int l) index) => ((index.h + 255) << 20) + ((index.k + 255) << 10) + index.l + 255;
    //static (int h, int k, int l) decompose(int key) => ((key >> 20) - 255, ((key << 12) >> 22) - 255, ((key << 22) >> 22) - 255);
    // 261126Cl 変更 (作者の決定 11-25「±255 キー」・codex2 の 11-25 の議論 観点 F §3): hkl の鍵を 64 bit (各成分 21 bit、−2²⁰ 〜 2²⁰−1) にする。
    //  旧の 32 bit は k・l の欄が 10 bit しか無く、例えば (0,0,257) が (0,0,−767) に復号され、(0,0,512) と (0,1,−512) が同じ鍵になった
    //  (探索で別の指数を付ける・getU と後方源の辞書で別の値を引く)。各成分を正にずらして上から h, k, l の順に詰めるので、鍵の大小は (h,k,l) の
    //  辞書順のまま (旧と同じ。|h|,|k|,|l| ≤ 255 なら同点の並びも旧と同じ)。範囲の外は例外 (黙って壊さない)。h = null は負の値 NoHKey
    const int KeyBias = 1 << 20; // 261126Cl 追加
    const long KeyMask = (1L << 21) - 1; // 261126Cl 追加
    /// <summary>261126Cl 追加: getU の h = null (局所) を表す鍵。有効な鍵はすべて 0 以上なので重ならない</summary>
    const long NoHKey = -1L;
    static long compose(int h, int k, int l)
    {
        if ((uint)(h + KeyBias) > KeyMask || (uint)(k + KeyBias) > KeyMask || (uint)(l + KeyBias) > KeyMask)
            throw new ArgumentOutOfRangeException(nameof(h), $"hkl ({h}, {k}, {l}) is outside the range of the hkl key (±{KeyBias}).");
        return ((long)(h + KeyBias) << 42) | ((long)(k + KeyBias) << 21) | (long)(l + KeyBias);
    }
    static long compose((int h, int k, int l) index) => compose(index.h, index.k, index.l);
    static (int h, int k, int l) decompose(long key) => ((int)(key >> 42) - KeyBias, (int)((key >> 21) & KeyMask) - KeyBias, (int)(key & KeyMask) - KeyBias);

    /// <summary>261126Cl 追加: getU のキャッシュの鍵 (g の鍵, h の鍵 または <see cref="NoHKey"/>)。ValueTuple&lt;long, long&gt; は既定の比較器と
    /// HashCode.Combine を通るので、旧の (int, int) より読み出しが約 15 % 遅かった (BDN の UCacheKeyBenchmark)。等値と hash を直接書く</summary>
    internal readonly struct UKey(long key1, long key2) : IEquatable<UKey>
    {
        public readonly long Key1 = key1, Key2 = key2;
        public bool Equals(UKey other) => Key1 == other.Key1 && Key2 == other.Key2;
        public override bool Equals(object? obj) => obj is UKey other && Equals(other);
        //public override int GetHashCode() => unchecked((int)Key1 ^ (int)(Key1 >> 32) * 31 ^ ((int)Key2 ^ (int)(Key2 >> 32)) * -1640531535); // 261126Cl 変更前 (非局所の (0,i,0)・(0,j,0) で 65,536 組が 2,048 種の hash に偏った。codex2 の査読 k2)
        // 261126Cl: 2 つの鍵を splitmix64 で混ぜる。Key1 を先に混ぜてから Key2 と合わせ、もう一度混ぜる (Key1 の掛け算と xor だけを先にすると、
        //  長い a 軸の偶数反射 (H だけが変わる) で下位のビットが固定され、約 105 万組が 80 万種に偏った。codex2 の査読 k3)
        public override int GetHashCode() => unchecked((int)Mix(Mix((ulong)Key1) ^ (ulong)Key2)); // 261126Cl: キャストも unchecked の中 (/checked+ でビルドしても NoHKey = −1 で例外にしない。codex2 の査読 k4)
        static ulong Mix(ulong x)
        {
            unchecked
            {
                x += 0x9E3779B97F4A7C15UL;
                x ^= x >> 30; x *= 0xBF58476D1CE4E5B9UL;
                x ^= x >> 27; x *= 0x94D049BB133111EBUL;
                return x ^ (x >> 31);
            }
        }
        public static implicit operator UKey((long Key1, long Key2) t) => new(t.Key1, t.Key2);
    }

    /// <summary>261118Cl 追加 (codex2 第 10 回、Find_gVectors の殻の単位の打ち切りから切り出し): |g| の昇順の索引 order を走査し、殻ごとに選ぶ。
    /// 殻 = 殻の最初の点の |g| × (1 + 1e-9) (= 殻の外端。殻ごとに固定) までの点。殻の外端が coverRadius を越えたら、その殻から先は使わない (殻ごとに 1 回だけ比べる)。
    /// include(i) を満たす点を add(i) に渡し (add は今の数を返す)、limit 本目を渡した殻は終わりまで採る</summary>
    internal static void SelectShellCut(int[] order, Func<int, double> length, Func<int, bool> include, double coverRadius, int limit, Func<int, int> add)
    {
        double shellEnd = double.NegativeInfinity;
        bool limitReached = false;
        for (int o = 0; o < order.Length; o++)
        {
            int i = order[o];
            double len = length(i);
            if (len > shellEnd) // 新しい殻の始まり
            {
                if (limitReached) break; // limit 本目を含む殻を終わりまで採った
                shellEnd = len * (1 + 1E-9);
                // if (shellEnd > coverRadius) break; // 覆い切っていない殻から先は使わない // 261118Cl 変更前 (codex2 第 11 回)
                if (shellEnd >= coverRadius) break; // 覆い切っていない殻から先は使わない。261118Cl 変更 (codex2 第 11 回): 保証は |g| < R なので、外端がちょうど R の殻も外す
            }
            if (include(i) && add(i) >= limit)
                limitReached = true;
        }
    }

    /// <summary>261118Cl 追加 (codex2 第 10 回): Find_gVectors の殻の単位の打ち切りの候補 (<see cref="SelectShellCut"/> で選び、評価値 |g|·Q² と一緒に pool へ。足りなければ借り直す)。返り値は候補の数</summary>
    //private static int ShellCutCandidates(int[] order, (int key, double gX, double gY, double gZ, double gLen)[] gCache, int cacheCount, double coverRadius, int limit, // 261126Cl 変更前
    private static int ShellCutCandidates(int[] order, (long key, double gX, double gY, double gZ, double gLen)[] gCache, int cacheCount, double coverRadius, int limit, // 261126Cl
        Vector3DBase vecK0, Vector3DBase surface, double maxQ, ref (int cacheIndex, double rating)[] pool)
    {
        double k0_2 = vecK0.Length2;
        var (kX, kY, kZ) = vecK0.Tuple;
        var (sX, sY, sZ) = surface.Tuple;
        var buffer = pool;
        int count = 0;
        SelectShellCut(order, i => gCache[i].gLen, i =>
        {
            if (i >= cacheCount) return false; // この cacheLimit の範囲の外 (大きく作ったキャッシュの残り)
            var (_, gX, gY, gZ, _) = gCache[i];
            double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
            double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ);
            return Math.Abs(q) < maxQ && Dot3(sX, vX, sY, vY, sZ, vZ) > 0;
        }, coverRadius, limit, i =>
        {
            if (count == buffer.Length) // 殻の残りで上限を越える分は借り直す
            {
                var bigger = ArrayPool<(int cacheIndex, double rating)>.Shared.Rent(buffer.Length * 2);
                buffer.AsSpan(0, count).CopyTo(bigger);
                ArrayPool<(int cacheIndex, double rating)>.Shared.Return(buffer);
                buffer = bigger;
            }
            var (_, gX, gY, gZ, gLen) = gCache[i];
            double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
            double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ);
            buffer[count++] = (i, gLen * q * q);
            return count;
        });
        pool = buffer;
        return count;
    }

    /// <summary>格子タイプに対応する direction セットを返す。260318Cl 追加。261030Cl: 列挙の順を固定するため配列で返す</summary>
    // private FrozenSet<(int h, int k, int l)> GetDirection() // 261030Cl 旧シグネチャ
    private (int h, int k, int l)[] GetDirection()
    {
        // 261230Cl 変更前
        //if (Crystal.Symmetry.LatticeTypeStr == "F") return directionF;
        //else if (Crystal.Symmetry.LatticeTypeStr == "A") return directionA;
        //else if (Crystal.Symmetry.LatticeTypeStr == "B") return directionB;
        //else if (Crystal.Symmetry.LatticeTypeStr == "C") return directionC;
        //else if (Crystal.Symmetry.LatticeTypeStr == "I") return directionI;
        //else if (Crystal.Symmetry.LatticeTypeStr == "R" && Crystal.Symmetry.SpaceGroupHMsubStr == "H") return directionRH;
        //else if (Crystal.Symmetry.CrystalSystemStr == "trigonal" || Crystal.Symmetry.CrystalSystemStr == "hexagonal") return directionHex;
        //else return directionP;
        return Crystal.Symmetry.LatticeTypeStr switch // 261230Cl 変更
        {
            "F" => directionF,
            "A" => directionA,
            "B" => directionB,
            "C" => directionC,
            "I" => directionI,
            "R" when Crystal.Symmetry.SpaceGroupHMsubStr == "H" => directionRH,
            _ when Crystal.Symmetry.CrystalSystemStr is "trigonal" or "hexagonal" => directionHex,
            _ => directionP,
        };
    }

    /// <summary>
    /// baseRotation に基づく BFS 探索キャッシュを構築する。エワルド球テストは行わず、
    /// 逆格子点の座標 (gX, gY, gZ) と gLen を記録する。260318Cl 追加
    /// 261004Cl 変更: フィールドを直接書き換えず、完成したスナップショットを返す (呼び出し側がロック内で 1 回だけ差し替える)
    /// 261028Cl 変更 (M1a2 の査読 M1・m2): diagnostic = 診断 (BeamCandidateMultiplier ≠ 0) の呼び出しが作る。hkl の鍵の範囲は、今は diagnostic に依らず compose が常に検査する (261230Cl 訂正)。
    /// 覆い切った半径 (CoverRadius) をスナップショットに記録する
    /// </summary>
    // private void Build_gCache(Matrix3D baseRotation, int cacheLimit) // 261004Cl 旧シグネチャ
    // private GCacheSnapshot Build_gCache(Matrix3D baseRotation, int cacheLimit) // 261028Cl 旧シグネチャ
    private GCacheSnapshot Build_gCache(Matrix3D baseRotation, int cacheLimit, bool diagnostic = false)
    {
        var direction = GetDirection();

        var mat = baseRotation * Crystal.MatrixInverseTransposed;
        if (QuadraticBeamEnumeration && !diagnostic) // 261126Cl 追加 (段 C・比較版)
            return BuildQuadraticGCache(mat, direction, cacheLimit);
        var (m11, m12, m13, m21, m22, m23, m31, m32, m33) = mat.Tuple;
        // matCache = mat.Tuple; // 261004Cl 旧: BFS の前に方位だけ先に更新していた (競合の原因)

        var shift = direction.Max(dir => (mat * dir).Length) * 0.5;

        //var outer = new PriorityQueue<int, double>(); // 261126Cl 変更前
        var outer = new PriorityQueue<long, double>(); // 261126Cl
        outer.Enqueue(compose(0, 0, 0), 0);
        //var whole = new HashSet<int>(cacheLimit * 2) { compose(0, 0, 0) }; // 261126Cl 変更前
        var whole = new HashSet<long>(cacheLimit * 2) { compose(0, 0, 0) }; // 261126Cl
        //var candidates = new List<(int key, double gX, double gY, double gZ, double gLen)>(cacheLimit) { (compose(0, 0, 0), 0, 0, 0, 0) }; // 261126Cl 変更前
        var candidates = new List<(long key, double gX, double gY, double gZ, double gLen)>(cacheLimit) { (compose(0, 0, 0), 0, 0, 0, 0) }; // 261126Cl

        var checkpoints = new List<(int Count, double Cover)>(); // 261118Cl 追加 (codex2 第 9 回)
        while (whole.Count < cacheLimit && outer.Count > 0)
        {
            if (!outer.TryPeek(out _, out var minGlen))
                break;
            var min = minGlen + shift * 3;
            while (outer.Count > 0 && outer.TryPeek(out _, out var currentGlen) && currentGlen < min)
            {
                outer.TryDequeue(out var key, out _);
                var (h1, k1, l1) = decompose(key);
                foreach (var (h2, k2, l2) in direction)
                {
                    int h = h1 + h2, k = k1 + k2, l = l1 + l2;
                    var newKey = compose(h, k, l);
                    // 261028Cl 追加 (査読 m2): 診断の大きいキャッシュで hkl が鍵の範囲 (各成分 10 ビット: k, l は −255〜256) を越えたら止める
                    // (越えると鍵が重なり、訪問済みの判定と hkl が黙って壊れる)。従来 (diagnostic = false) は検査しない (挙動を変えない)
                    // 261126Cl 変更: 鍵を 64 bit にしたので、範囲 (±2²⁰) の検査は compose が常に行う (旧の診断の時だけの往復の検査は不要)
                    //if (diagnostic && decompose(newKey) != (h, k, l))
                    //    throw new InvalidOperationException($"Find_gVectors (diagnostic BeamCandidateMultiplier): hkl ({h}, {k}, {l}) is outside the range of the BFS cache key. Lower the multiplier or N.");
                    if (whole.Add(newKey))
                    {
                        double gX = Dot3(m11, h, m12, k, m13, l), gY = Dot3(m21, h, m22, k, m23, l), gZ = Dot3(m31, h, m32, k, m33, l);
                        double gLen = Math.Sqrt(gX * gX + gY * gY + gZ * gZ);
                        candidates.Add((newKey, gX, gY, gZ, gLen));
                        outer.Enqueue(newKey, gLen);
                    }
                }
            }
            checkpoints.Add((candidates.Count, outer.TryPeek(out _, out var frontNow) ? frontNow - 6 * shift : double.PositiveInfinity)); // 261118Cl 追加: 一巡の終わりの (数, 覆い切った半径)
        }

        // gCache = [.. candidates]; // 261004Cl 旧
        // return new GCacheSnapshot(mat.Tuple, [.. candidates]); // 261028Cl 変更前
        // 261028Cl 追加 (査読 M1): 覆い切った半径。前線 (outer) の最小の |g| より 6·shift 以上小さい格子点は、すべてキャッシュにある
        // (原点から格子点へ、線分に沿って方向の集合の基底 3 本で進む道は線分から 3 本の長さの和 (≤ 6·shift) 以内に収まる。
        //  その道の点は前線より内側なので展開済みで、隣の点はすべて whole に入っている)
        var coverRadius = outer.TryPeek(out _, out var front) ? front - 6 * shift : double.PositiveInfinity;
        // return new GCacheSnapshot(mat.Tuple, [.. candidates], diagnostic, coverRadius); // 261118Cl 変更前
        // return new GCacheSnapshot(mat.Tuple, [.. candidates], diagnostic, coverRadius, [.. checkpoints]); // 261118Cl 変更: 一巡ごとの記録も // 261118Cl 変更前 (第 10 回)
        return new GCacheSnapshot(mat.Tuple, [.. candidates], diagnostic, coverRadius, [.. checkpoints], direction); // 261118Cl 変更 (codex2 第 10 回): 近傍の列も
    }

    /// <summary>261126Cl 追加 (段 C・比較版): 心出しで許す格子点の K (= cacheLimit、000 を含む) 番目を含む殻を最後まで返す。殻は Shell と同じく
    /// 殻の最初の長さ s に対して s(1+1e-9) までで、覆い切った半径は殻の外端の次の double。点は (|g|, h, k, l) の順で、座標は Build_gCache と同じ丸め</summary>
    private GCacheSnapshot BuildQuadraticGCache(Matrix3D mat, (int h, int k, int l)[] direction, int cacheLimit)
    {
        //var (allowed, centering) = CenteringExtinctionRule(Crystal, includeHidden: false); // 261126Cl 変更前 (2 行)
        //int multiplicity = centering switch { "F" => 4, "RH" => 3, "A" or "B" or "C" or "I" => 2, _ => 1 };
        // 261126Cl 変更 (codex2 の議論 e2): 心出しは、呼び出し側が取った近傍の列 (direction) から決める (Crystal.Symmetry を読み直さない。
        //  構築の途中で対称性が替わっても、近傍の列とキャッシュの点の格子が食い違わない)。規則は CenteringExtinctionRule と同じ
        (Func<int, int, int, bool> allowed, int multiplicity) = direction switch
        {
            _ when ReferenceEquals(direction, directionF) => ((h, k, l) => ((h ^ k) & 1) == 0 && ((k ^ l) & 1) == 0, 4),
            _ when ReferenceEquals(direction, directionI) => ((h, k, l) => ((h + k + l) & 1) == 0, 2),
            _ when ReferenceEquals(direction, directionA) => ((h, k, l) => ((k + l) & 1) == 0, 2),
            _ when ReferenceEquals(direction, directionB) => ((h, k, l) => ((h + l) & 1) == 0, 2),
            _ when ReferenceEquals(direction, directionC) => ((h, k, l) => ((h + k) & 1) == 0, 2),
            _ when ReferenceEquals(direction, directionRH) => ((h, k, l) => ((-h + k + l) % 3 + 3) % 3 == 0, 3),
            _ => ((Func<int, int, int, bool>)((_, _, _) => true), 1), // directionP・directionHex (菱面体の軸の R も含む)
        };
        double det = Math.Abs(mat.Determinant());
        if (!(det > 0) || !double.IsFinite(det))
            throw new ArithmeticException("Singular reciprocal basis.");
        var inverse = mat.Inverse();
        double a = inverse.Row1.Length, b = inverse.Row2.Length, c = inverse.Row3.Length;
        double probe = 1.03 * Math.Cbrt(cacheLimit * (double)multiplicity * det * (3 / (4 * Math.PI)));
        if (!(probe > 0) || !double.IsFinite(probe) || !(a > 0 && b > 0 && c > 0) || !double.IsFinite(a + b + c))
            throw new ArithmeticException("Invalid reciprocal search bounds.");
        // 極端に長い軸では体積の近似が大きすぎる。最初の試行だけは整数の箱の体積でも絞る
        while ((2 * Math.Floor(probe * a) + 1) * (2 * Math.Floor(probe * b) + 1) * (2 * Math.Floor(probe * c) + 1) > 16.0 * multiplicity * cacheLimit)
            probe *= 0.5;

        for (; double.IsFinite(probe) && probe > 0; probe *= 1.25)
        {
            var points = global::Crystallography.Crystal.EnumerateReciprocalPoints(
                mat.E11, mat.E21, mat.E31, mat.E12, mat.E22, mat.E32, mat.E13, mat.E23, mat.E33,
                a, b, c, probe, halfSpace: false, betheAllowed: allowed);
            if (points.Count < cacheLimit - 1) continue;

            var checkpoints = new List<(int Count, double Cover)> { (1, Math.BitIncrement(0.0)) };
            int keep = 0;
            while (keep < points.Count)
            {
                double end = points[keep].len * (1 + 1E-9);
                if (!(end < probe)) break; // この殻の外端までまだ列挙していない
                do { keep++; } while (keep < points.Count && points[keep].len <= end);
                double cover = Math.BitIncrement(end);
                checkpoints.Add((keep + 1, cover));
                if (keep + 1 < cacheLimit) continue;

                var items = new (long key, double gX, double gY, double gZ, double gLen)[keep + 1];
                items[0] = (compose(0, 0, 0), 0, 0, 0, 0);
                for (int i = 0; i < keep; i++)
                {
                    var p = points[i];
                    items[i + 1] = (compose(p.h, p.k, p.l), p.x, p.y, p.z, p.len);
                }
                return new GCacheSnapshot(mat.Tuple, items, false, cover, [.. checkpoints], direction);
            }
        }
        throw new ArithmeticException("Could not bracket the requested reciprocal shell.");
    }

    /// <summary>候補となるgVectorを検索する.</summary>
    /// <param name="baseRotation">結晶方位</param>
    /// <param name="vecK0">ビーム方位</param>
    /// <param name="maxNumOfBloch">指定しない場合は MaxNumOfBloch を使用 </param>
    public Beam[] Find_gVectors(Matrix3D baseRotation, Vector3DBase vecK0, int maxNumOfBloch = -1)
        => Find_gVectors(baseRotation, vecK0, Surface, maxNumOfBloch); // (260321Ch) 旧来の固定表面経路は wrapper として残す

    /// <summary>
    /// 候補となる gVector を検索する。
    /// 固定表面 EBSD では Surface を、結晶固定 master では方向ごとの局所表面法線を与える。
    /// </summary>
    public Beam[] Find_gVectors(Matrix3D baseRotation, Vector3DBase vecK0, Vector3DBase surface, int maxNumOfBloch = -1)
    {
        if (maxNumOfBloch == -1)
            maxNumOfBloch = MaxNumOfBloch;
        // 261028Cl 追加: 診断用の静的な設定 (BeamCandidateMultiplier・BeamBoundaryTieMode) は冒頭で 1 回だけ読み、この呼び出しの中では同じ値を使う
        // var candidateMultiplier = BeamCandidateMultiplier; // 261118Cl 変更前
        // var tieMode = BeamBoundaryTieMode;
        var pinnedSettings = pinnedRunSettings; // 261118Cl 変更 (単位 4): run の開始時に固定した設定があればそれを使う
        var candidateMultiplier = pinnedSettings?.CandidateMultiplier ?? BeamCandidateMultiplier;
        var tieMode = pinnedSettings?.TieMode ?? BeamBoundaryTieMode;
        var cutMode = pinnedSettings?.CandidateCut ?? BeamCandidateCut; // 261118Cl 追加
        var diagnostic = candidateMultiplier != 0; // 261028Cl 追加 (査読 M1): 倍率の指定あり = 診断 (候補をちょうど N × 倍率 個集める)。0 = 従来

        // 260318Cl 変更: BFS 探索 (Phase 1) とエワルド球スクリーニング (Phase 2) を分離
        // baseRotationとmaxNumOfBloch が BFS キャッシュを再利用し、vecK0 依存のスクリーニングのみ実行

        var mat = baseRotation * Crystal.MatrixInverseTransposed;

        #region Phase 1: キャッシュ構築 (baseRotation が変わった場合のみ)
        // var cacheLimit = Math.Max(maxNumOfBloch * 8, 6_250) * candidateMultiplier; // 261028Cl m1a2 impl の版 (倍率に比例させた。殻の候補は点の数の 2/3 乗にしか増えず、N ≳ 200 で頭打ちになった)
        // 261028Cl 変更 (査読 M1): 従来の式に戻す。診断も同じ大きさから始め、候補が上限に届かなければ Phase 2 で必要なだけ広げる
        var cacheLimit = Math.Max(maxNumOfBloch * 64, 50_000);
        // if (gCache == null || matCache != mat.Tuple || gCache.Length < cacheLimit) // 261004Cl 旧
        //     Build_gCache(baseRotation, cacheLimit);
        // 261004Cl 変更: スナップショットを 1 回だけ読み、この呼び出しの中では同じ配列を使い続ける (他スレッドの差し替えと混ざらない)。
        // 再構築が要るときはロックの中で確認し直し、構築は 1 スレッドだけが行う。
        // 261028Cl 変更 (査読 M1): 従来と診断はキャッシュを共有しない (Diagnostic が違えば作り直す)。従来どうしは従来どおり、長さが足りれば使い回す
        // (診断が広げた大きいキャッシュを従来の呼び出しが使い回すと、候補が尽きる条件で候補が増え、結果が呼び出しの順に依存するため)
        var snapshot = gCacheSnapshot;
        // if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit) // 261028Cl 変更前
        // if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit || snapshot.Diagnostic != diagnostic) // 261118Cl 変更前
        if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit || snapshot.Diagnostic != diagnostic || !ReferenceEquals(snapshot.Directions, GetDirection())) // 261118Cl 変更 (codex2 第 10 回): 格子型 (近傍の列) も
        {
            lock (gCacheLock)
            {
                snapshot = gCacheSnapshot;
                // if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit) // 261028Cl 変更前
                //     gCacheSnapshot = snapshot = Build_gCache(baseRotation, cacheLimit);
                // if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit || snapshot.Diagnostic != diagnostic) // 261118Cl 変更前
                if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < cacheLimit || snapshot.Diagnostic != diagnostic || !ReferenceEquals(snapshot.Directions, GetDirection())) // 261118Cl 変更 (codex2 第 10 回)
                    gCacheSnapshot = snapshot = Build_gCache(baseRotation, cacheLimit, diagnostic);
            }
        }
        var gCache = snapshot.Items;
        // 261118Cl 追加 (codex2 第 9 回): 従来・殻の呼び出しは、この cacheLimit で新しく作ったときと同じ範囲 (先頭 cacheCount 点) と覆い切った半径 (coverRadius) だけを使う
        //   (旧は、大きい N や別の方式が作った大きいキャッシュをそのまま使い、結果がキャッシュの履歴に依存した)。診断は自分のキャッシュを広げるので全部を使う
        var (cacheCount, coverRadius) = diagnostic ? (gCache.Length, snapshot.CoverRadius) : snapshot.EffectiveFor(cacheLimit);
        #endregion

        #region Phase 2: キャッシュ済み候補に対してエワルド球テストのみ実行
        // var limit = maxNumOfBloch * 8; // 261028Cl 変更前
        // var limit = maxNumOfBloch * candidateMultiplier; // 261028Cl 変更前 (m1a2 impl の版)
        var limit = maxNumOfBloch * (diagnostic ? candidateMultiplier : 8); // 261028Cl 変更: 候補の上限 = 従来 8N、診断 N × 倍率
        // var pool = ArrayPool<(int cacheIndex, float rating)>.Shared.Rent(limit); // cacheIndex slot にキャッシュインデックスを格納 // 261111Cl 変更前
        //261111Cl 変更: 評価値を double で選ぶ。float では別の値の組どうしが同じ値に丸まり、境で選ばれる組が候補の並び
        //  (QuickSelect の同値の扱い) に依存しうる。下の末尾の同点の組の判定は double でしているので、それに揃える
        var pool = ArrayPool<(int cacheIndex, double rating)>.Shared.Rent(limit); // cacheIndex slot にキャッシュインデックスを格納
        var beamsSpan = pool.AsSpan(0, limit);

        double k0_2 = vecK0.Length2, k0 = vecK0.Length;
        var shift = GetDirection().Max(dir => (mat * dir).Length) * 0.5;
        var maxQ = Math.Abs(k0_2 - (k0 + shift) * (k0 + shift));

        var (kX, kY, kZ) = vecK0.Tuple;
        // var (sX, sY, sZ) = Surface.Tuple; // (260321Ch) 旧案: 常に固定平面表面法線を使っていた
        var (sX, sY, sZ) = surface.Tuple;
        int count = 0;
        bool shellCut = !diagnostic && cutMode == BeamCandidateCutMode.Shell; // 261118Cl 追加
        // for (int i = 0; i < gCache.Length && count < limit; i++) { ... } // 261028Cl 変更前: 1 回だけ探す (本体は下の for と同じ)
        // 261118Cl 追加 (codex2 第 7・8 回): 殻の単位の打ち切り。|g| の順に走査し、通過した 8N 本目の |g| の殻 (相対 1e-9) を最後まで採る。
        //   殻の外端 (または候補が尽きたらエワルドの殻 2k0 + shift) までキャッシュが覆い切っていなければ、キャッシュを広げて探し直す
        // 261118Cl 変更 (codex2 第 9 回): キャッシュは広げない。この cacheLimit で覆い切った半径 coverRadius (相対 1e-9 の丸めの幅ごと) に収まる完全な殻だけを使い、
        //   |g| の順に通過の 8N 本目の殻を丸ごと採る。殻が半径をまたぐなら、その殻から先は丸ごと外す。候補が尽きたら半径の中の通過した候補を全部採る (どれも対称)
        if (shellCut)
        {
            count = 0;
            // (261118Cl 第 9 回の版: 点ごとに gLen·(1 + 1e-9) > coverRadius で止め、上限の点の |g| = cutLen から cutLen·(1 + 1e-9) まで採っていた。
            //  codex2 第 10 回: 同じ丸めの幅の 2 点が coverRadius/(1 + 1e-9) の両側にあると、殻の片方だけを採れた → 殻の外端を殻の最初の点で 1 度決めて比べる)
            //   (従来の経路の変数をラムダで捕まえないよう、別の関数で選ぶ)
            count = ShellCutCandidates(snapshot.ByLength, gCache, cacheCount, coverRadius, limit, vecK0, surface, maxQ, ref pool);
        }
        if (shellCut) beamsSpan = pool.AsSpan(0, count);
        while (!shellCut) // 261028Cl 変更 (査読 M1): 診断では、候補が上限に届かないうちにキャッシュの端まで来たら、キャッシュを広げて探し直す // 261118Cl: 殻の単位の打ち切りでは通らない
        {
            count = 0;
            // for (int i = 0; i < gCache.Length && count < limit; i++) // 261118Cl 変更前
            for (int i = 0; i < (diagnostic ? gCache.Length : cacheCount) && count < limit; i++) // 261118Cl 変更 (codex2 第 9 回): この cacheLimit の範囲だけ
            {
                var (_, gX, gY, gZ, gLen) = gCache[i];
                double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
                double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ);

                if (Math.Abs(q) < maxQ && Dot3(sX, vX, sY, vY, sZ, vZ) > 0)
                    // beamsSpan[count++] = (i, (float)(gLen * q * q)); // キャッシュインデックスを格納 // 261111Cl 変更前
                    beamsSpan[count++] = (i, gLen * q * q); // キャッシュインデックスを格納 // 261111Cl 変更: double
            }
            // 上限に届いた・従来・キャッシュがエワルドの殻 (|v| < k0 + shift なので |g| < 2k0 + shift) を覆い切った・上限の大きさ、のどれかなら終わり
            if (count == limit || !diagnostic || snapshot.CoverRadius >= 2 * k0 + shift || gCache.Length >= MaxDiagnosticCacheLength)
                break;
            // 殻の候補は点の数の 2/3 乗に比例するので、足りない比の 1.5 乗の 2 割増し (少なくとも 2 倍) に広げる
            var grown = (int)Math.Min(MaxDiagnosticCacheLength, gCache.Length * Math.Max(2.0, 1.2 * Math.Pow(limit / Math.Max(count, 1.0), 1.5)));
            lock (gCacheLock)
            {
                snapshot = gCacheSnapshot;
                // if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < grown || !snapshot.Diagnostic) // 261118Cl 変更前
                if (snapshot == null || snapshot.Mat != mat.Tuple || snapshot.Items.Length < grown || !snapshot.Diagnostic || !ReferenceEquals(snapshot.Directions, GetDirection())) // 261118Cl 変更 (codex2 第 10 回)
                    gCacheSnapshot = snapshot = Build_gCache(baseRotation, grown, true);
            }
            gCache = snapshot.Items;
        }
        //261111Cl 追加: 候補の上限 (従来 8N) で止めたとき、途中まで入った |g| の殻の残りも候補に足す (同じ |g| の組を候補の段で丸ごと採る)。
        //  キャッシュは BFS の発見の順で |g| の厳密な順ではないので、上限で止めると同じ |g| の殻 (対称で等価なビーム) の一部だけが候補に入り、
        //  評価値の小さいビーム (エワルド球に近い HOLZ のビームなど) で殻の一部だけが選ばれて、晶帯軸で対称が崩れていた
        //  (Si [001] で (−11,−17,1) の殻の 8 本のうち 3 本だけ、など。200 kV で N の約 5 %、BeamBoundaryTieTests)。
        //  残りのキャッシュから、集めた候補のどれかと |g| が相対 1e-9 で等しく、かつ評価値も同点 (下の tieTol) で、エワルドの条件を満たすものを足す
        //  (= その向きで等価なビーム。晶帯軸を外れた向きでは同じ |g| でも評価値が違うので足さず、従来と同じ候補になる。
        //  |g| だけで足すと、乱数の向きでも立方晶で約 4 割の場合にビームが 1〜6 本入れ替わった)。
        //  診断 (倍率の指定あり) は従来どおり、ちょうど N × 倍率 個のまま
        // if (!diagnostic && count == limit) // 261118Cl 変更前
        if (!diagnostic && !shellCut && count == limit) // 261118Cl 変更: 殻の単位の打ち切りでは殻は丸ごと入っているので補完しない
        {
            var lens = new (double gLen, double rating)[count];
            for (int c = 0; c < count; c++)
                lens[c] = (gCache[beamsSpan[c].cacheIndex].gLen, beamsSpan[c].rating);
            Array.Sort(lens);
            double maxLen = lens[^1].gLen * (1 + 1E-9);
            List<(int cacheIndex, double rating)>? shellRest = null;
            // for (int i = beamsSpan[count - 1].cacheIndex + 1; i < gCache.Length; i++) // 261118Cl 変更前
            for (int i = beamsSpan[count - 1].cacheIndex + 1; i < cacheCount; i++) // 261118Cl 変更 (codex2 第 9 回): この cacheLimit の範囲だけ
            {
                var (_, gX, gY, gZ, gLen) = gCache[i];
                if (gLen > maxLen)
                    continue;
                double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
                double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ);
                if (!(Math.Abs(q) < maxQ && Dot3(sX, vX, sY, vY, sZ, vZ) > 0))
                    continue;
                double rating = gLen * q * q, lo = gLen * (1 - 1E-9);
                // 同じ |g| (相対 1e-9) の候補の中に、評価値が同点のものがあるか
                int pos = Array.BinarySearch(lens, (lo, double.NegativeInfinity));
                if (pos < 0) pos = ~pos;
                bool tied = false;
                for (int c = pos; c < lens.Length && lens[c].gLen <= gLen * (1 + 1E-9) && !tied; c++)
                    tied = Math.Abs(lens[c].rating - rating) <= tieTol(rating);
                if (tied)
                    (shellRest ??= []).Add((i, rating));
            }
            if (shellRest != null)
            {
                if (count + shellRest.Count > pool.Length)
                {
                    var bigger = ArrayPool<(int cacheIndex, double rating)>.Shared.Rent(count + shellRest.Count);
                    pool.AsSpan(0, count).CopyTo(bigger);
                    ArrayPool<(int cacheIndex, double rating)>.Shared.Return(pool);
                    pool = bigger;
                }
                foreach (var e in shellRest)
                    pool[count++] = e;
                beamsSpan = pool.AsSpan(0, count);
            }
        }
        beamsSpan = beamsSpan[..count];
        // 261028Cl 追加 (査読 M1): 候補探索の結果を記録する (記録だけで結果は変えない)。上限に届かず殻も覆い切っていない = 候補の範囲がキャッシュの大きさで決まった
        // var shellCovered = snapshot.CoverRadius >= 2 * k0 + shift; // 261118Cl 変更前
        var shellCovered = coverRadius >= 2 * k0 + shift; // 261118Cl 変更: この cacheLimit で覆い切った半径
        lastBeamCandidateScan = (count, limit, gCache.Length, shellCovered);
        if (count < limit && !shellCovered) // 261118Cl: 殻の単位の打ち切りでも、上限に届かずエワルドの殻を覆い切っていなければ数える
            Interlocked.Increment(ref beamCandidateExhaustedCount);
        #endregion

        // ---- 261118Cl 変更前 (codex2 第 15・16 回、番兵の正準化): 下の SelectCanonicalBeams に置き換えた旧の本文 (N+1 本の部分選択 → 重複除去 → 番兵の補充 → 同点の組) ----
//        bool hasSentinel = count > maxNumOfBloch; // 261118Cl 追加 (codex2 第 9 回): 候補が N 本以下なら N+1 本目の番兵は無い (旧は最後の本物のビームを番兵として落とし、000 だけなら空を返した)
//        count = Math.Min(count, maxNumOfBloch + 1);
//        // 260623Cl 修正: 候補ビーム数 (beamsSpan.Length) が要求数 count 以下のとき、QuickSelect.Execute は
//        // n (=count) が source.Length 以上だと "n is bigger than source.Length" を投げる (Validation は n < Length 前提)。
//        // これは反射が少ない条件 (例: spinel の PED 動力学計算) で実際に発生し、PED スクショ撮影を落としていた。
//        // count == Length は「全候補を使う」意味で部分選択が不要なので、その場合は QuickSelect をスキップする
//        // (どのみち下の beams.Sort で並べ替えるため、選別をしないことによる順序差は結果に影響しない)。
//        if (count < beamsSpan.Length)
//            QuickSelect.Execute(beamsSpan, count, static (a, b) => a.rating.CompareTo(b.rating));
//        // QuickSelect.Execute(beamsSpan, count, static (a, b) => a.rating.CompareTo(b.rating)); // 260623Cl 旧: 無条件呼び出し (count==Length で throw)
//
//        var beams = GC.AllocateUninitializedArray<Beam>(count).AsSpan();
//        for (int i = 0; i < count; i++)
//        {
//            var (key, gX, gY, gZ, _) = gCache[beamsSpan[i].cacheIndex];
//            var (h, k, l) = decompose(key);
//            double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
//            double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ), p = 2 * Dot3(sX, vX, sY, vY, sZ, vZ);
//            var g = new Vector3DBase(gX, gY, gZ);
//            beams[i] = new Beam((h, k, l), g, getU(AccVoltage, (h, k, l), g), (q, p));
//        }
//        // 261028Cl 追加: 診断用 (IncludeGroup) では、N+1 本に入らなかった残りの候補を、借りた配列を返す前に写しておく (既定の DropGroup では写さない)
//        // var restCandidates = tieMode == BeamBoundaryTieMode.IncludeGroup ? beamsSpan[count..].ToArray() : null; // 261118Cl 変更前 (codex2 第 11 回: 重複除去の後に、借りた配列を返す前で写す)
//        // ArrayPool<(int key, float rating)>.Shared.Return(pool); // 261111Cl 変更前
//        // ArrayPool<(int key, double rating)>.Shared.Return(pool); // 261111Cl 変更: double // 261118Cl 変更前 (下へ移した)
//
//        // beams.Sort(static (a, b) => a.Rating.CompareTo(b.Rating)); // 261111Cl 変更前
//        //261111Cl 変更: 同じ評価値の順を指数で決める。不安定な並べ替えなので、同値の順が QuickSelect の出力の並びに依存し、
//        //  共有の QuickSelect の同値の扱いの変更 (Crystallography 6b0d049) で STEM-EDX のビームの並びが変わった (集合は同じ)
//        beams.Sort(static (a, b) => a.Rating.CompareTo(b.Rating) is var c && c != 0 ? c : a.Index.CompareTo(b.Index));
//
//        #region 接平面内座標が同じものを削除
//        const double duplicateTol = 1E-6;
//        var uniqueXY = new HashSet<long>(beams.Length * 2);
//        var (axisU, axisV) = GetSurfaceTangentialAxes(surface); // (260321Ch) local-surface master ではグローバル XY ではなく接平面基底で重複を判定する
//        int uniqueCount = 0;
//        for (int i = 0; i < beams.Length; i++)
//        {
//            var b = beams[i];
//            // long xKey = (long)Math.Round(b.Vec.X / duplicateTol, MidpointRounding.AwayFromZero); // (260321Ch) 旧案: 固定 (001) 表面を仮定してグローバル XY で比較していた
//            // long yKey = (long)Math.Round(b.Vec.Y / duplicateTol, MidpointRounding.AwayFromZero); // (260321Ch)
//            var tangentialU = b.Vec * axisU; // (260321Ch) 方向ごとの局所表面に沿った第 1 基底への射影
//            var tangentialV = b.Vec * axisV; // (260321Ch) 方向ごとの局所表面に沿った第 2 基底への射影
//            long xKey = (long)Math.Round(tangentialU / duplicateTol, MidpointRounding.AwayFromZero);
//            long yKey = (long)Math.Round(tangentialV / duplicateTol, MidpointRounding.AwayFromZero);
//            long xyKey = (xKey << 32) ^ (yKey & 0xFFFFFFFFL);
//
//            if (uniqueXY.Add(xyKey))
//                beams[uniqueCount++] = b;
//        }
//        beams = beams[..uniqueCount];
//        // if (hasSentinel && uniqueCount < count) Interlocked.Increment(ref sentinelDuplicateCount); // 261118Cl 追加 (診断用) // 261118Cl 変更前 (1 時間より前の版)
//        // 261118Cl 追加 (codex2 第 11 回 §2): 番兵は「一意な反射の N+1 本目」。N+1 本の候補の中で重複除去が本数を減らしたら (旧は残った本物の反射が番兵として落ちた。
//        //   opx の [100] 晶帯軸ちょうどで 448 条件中 2 回)、残りの候補から評価値の順に一意な反射を足して N+1 本にそろえる (足りなければ番兵は無い)。
//        //   重複の無い通常の呼び出しはここを通らない (結果は不変)
//        var restSpan = beamsSpan[count..];
//        if (hasSentinel && uniqueCount < count)
//        {
//            Interlocked.Increment(ref sentinelDuplicateCount); // 診断用: 番兵を含む候補で重複除去が効いた
//            var rest = restSpan.ToArray();
//            var restKeys = new (double Rating, (int, int, int) Hkl)[rest.Length]; // (評価値, 指数) の順に並べる (ラムダで gCache を捕まえない: 従来の経路まで閉包になる)
//            for (int r = 0; r < rest.Length; r++) restKeys[r] = (rest[r].rating, decompose(gCache[rest[r].cacheIndex].key));
//            Array.Sort(restKeys, rest);
//            var refilled = new List<Beam>(beams.ToArray());
//            int used = 0;
//            for (; used < rest.Length && refilled.Count < maxNumOfBloch + 1; used++)
//            {
//                var (key, gX, gY, gZ, _) = gCache[rest[used].cacheIndex];
//                var g = new Vector3DBase(gX, gY, gZ);
//                long xKey = (long)Math.Round(g * axisU / duplicateTol, MidpointRounding.AwayFromZero);
//                long yKey = (long)Math.Round(g * axisV / duplicateTol, MidpointRounding.AwayFromZero);
//                if (!uniqueXY.Add((xKey << 32) ^ (yKey & 0xFFFFFFFFL)))
//                    continue;
//                var (h, k, l) = decompose(key);
//                double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
//                double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ), p = 2 * Dot3(sX, vX, sY, vY, sZ, vZ);
//                refilled.Add(new Beam((h, k, l), g, getU(AccVoltage, (h, k, l), g), (q, p)));
//            }
//            refilled.Sort(static (a, b) => a.Rating.CompareTo(b.Rating) is var c && c != 0 ? c : a.Index.CompareTo(b.Index));
//            beams = refilled.ToArray();
//            hasSentinel = beams.Length > maxNumOfBloch;
//            restSpan = rest.AsSpan(used); // 境の同値の組の補完 (IncludeGroup) は、足さなかった残りから探す
//        }
//        // 261118Cl 変更 (上から移した): 境の同値の組の補完に使う残りの候補を写してから、借りた配列を返す
//        var restCandidates = tieMode == BeamBoundaryTieMode.IncludeGroup ? restSpan.ToArray() : null;
//        ArrayPool<(int key, double rating)>.Shared.Return(pool);
//        #endregion
//
//        //261111Cl 追加: 同点とみなす幅。従来の絶対 1e-6 に、評価値に比例する分を足す。評価値 |g|·Q² の丸めの誤差は q = k0² − |k0+g|² の桁落ち
//        //  (約 4e-11 nm⁻²) の 2|g||Q| 倍で、評価値が 1e7 を超えると対称で等価なビームどうしの差が 1e-6 を超えうる (組が切れて一部だけ残る)
//        static double tieTol(double r) => 1E-6 + 1E-11 * Math.Abs(r);
//        if (!hasSentinel) // 261118Cl 追加: 番兵が無いときは全部 (同点の組の補完も要らない: 候補を全部選んでいる)
//            return [.. beams];
//        int n = beams.Length - 1;
//        for (int i = beams.Length - 1; i >= 1; i--)
//            // if (Math.Abs(beams[i].Rating - beams[i - 1].Rating) > 1E-6) // 261111Cl 変更前
//            if (Math.Abs(beams[i].Rating - beams[i - 1].Rating) > tieTol(beams[i].Rating)) // 261111Cl 変更
//            {
//                n = i;
//                break;
//            }
//
//        #region 261028Cl 追加: 末尾の同点の組を丸ごと入れる (BeamBoundaryTieMode.IncludeGroup、261112Cl から既定。DropGroup はここを通らない)
//        if (tieMode == BeamBoundaryTieMode.IncludeGroup)
//        {
//            // 末尾の組の始まり j (beams[j..] は隣どうしの Rating の差が 1e-6 以下でつながる)。上の n と同じ判定だが、全部が同点のときは j = 0 になる
//            int j = beams.Length - 1;
//            // while (j >= 1 && !(Math.Abs(beams[j].Rating - beams[j - 1].Rating) > 1E-6)) // 261111Cl 変更前
//            while (j >= 1 && !(Math.Abs(beams[j].Rating - beams[j - 1].Rating) > tieTol(beams[j].Rating))) // 261111Cl 変更: 上の n と同じ幅
//                j--;
//            if (j < beams.Length - 1) // 組が 2 本以上 = N 本目以前とつながって境をまたぐ。組が番兵 1 本だけなら下の従来の返り値 (番兵だけを落とす)
//            {
//                // N+1 本に入らなかった残りの候補から、組につながるものを足す: Rating (Beam.Rating と同じ式 |g|·Q²) が [組の最小 − 1e-6, 組の最大 + 1e-6] にあるもの。
//                // 昇順に見て、足すたびに組の最大を伸ばす。接平面内座標の重複は上と同じ鍵で除く。候補探索の上限 (従来 8N、診断 N × 倍率) の外にある組の残りは足せない
//                // double lo = beams[j].Rating - 1E-6, hi = beams[^1].Rating; // 261111Cl 変更前
//                double lo = beams[j].Rating - tieTol(beams[j].Rating), hi = beams[^1].Rating; // 261111Cl 変更: 上と同じ幅
//                var extra = new List<(double Rating, int CacheIndex)>();
//                foreach (var (cacheIndex, _) in restCandidates)
//                {
//                    var (_, gX, gY, gZ, gLen) = gCache[cacheIndex];
//                    double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
//                    double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ), rating = gLen * q * q;
//                    if (rating >= lo)
//                        extra.Add((rating, cacheIndex));
//                }
//                extra.Sort();
//                var included = new List<Beam>(beams.ToArray());
//                foreach (var (rating, cacheIndex) in extra)
//                {
//                    // if (rating > hi + 1E-6) // 261111Cl 変更前
//                    if (rating > hi + tieTol(hi)) // 261111Cl 変更: 上と同じ幅
//                        break;
//                    var (key, gX, gY, gZ, _) = gCache[cacheIndex];
//                    var g = new Vector3DBase(gX, gY, gZ);
//                    long xKey = (long)Math.Round(g * axisU / duplicateTol, MidpointRounding.AwayFromZero);
//                    long yKey = (long)Math.Round(g * axisV / duplicateTol, MidpointRounding.AwayFromZero);
//                    if (!uniqueXY.Add((xKey << 32) ^ (yKey & 0xFFFFFFFFL)))
//                        continue;
//                    hi = Math.Max(hi, rating);
//                    var (h, k, l) = decompose(key);
//                    double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
//                    double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ), p = 2 * Dot3(sX, vX, sY, vY, sZ, vZ);
//                    included.Add(new Beam((h, k, l), g, getU(AccVoltage, (h, k, l), g), (q, p)));
//                }
//                // return [.. included]; // 261112Cl 変更前
//                //261112Cl 変更: 足した分も (評価値, 指数) の順に並べる (DropGroup の返り値と同じ順。IncludeGroup を既定にしたので)
//                included.Sort(static (a, b) => a.Rating.CompareTo(b.Rating) is var c && c != 0 ? c : a.Index.CompareTo(b.Index));
//                return [.. included];
//            }
//        }
//        #endregion
//        return [.. beams[..n]];
        // ---- 261118Cl 変更前 ここまで ----
        // 261118Cl 変更 (codex2 第 15・16 回、番兵の正準化): 選び方を純粋な規約 SelectCanonicalBeams に切り出した (旧の本文は上にコメントで残す)。
        //   旧は評価値で N+1 本を部分選択 (QuickSelect) してから重複除去・番兵の補充・同点の組の補完をしたので、同じ評価値・同じ接平面の鍵の候補の
        //   どれが残るかが部分選択の並びに依存し (正準でない)、000 も評価値 0 の反射 (ブラッグ条件ちょうど) より後ろになりえた。DropGroup は全部が同点のとき
        //   先頭の N 本を返した。通常 (重複も境の同点の取り違えも無い) の結果は旧と同じ (評価値の式・接平面の鍵の式・並べ方は旧と同じ演算)
        int candidateCount = beamsSpan.Length;
        var ratings = new double[candidateCount];
        var hkls = new (int H, int K, int L)[candidateCount];
        var tangentKeys = new long[candidateCount];
        const double duplicateTol = 1E-6;
        var (axisU, axisV) = GetSurfaceTangentialAxes(surface); // (260321Ch) local-surface master ではグローバル XY ではなく接平面基底で重複を判定する
        var (uX, uY, uZ) = axisU.Tuple;
        var (wX, wY, wZ) = axisV.Tuple;
        for (int i = 0; i < candidateCount; i++)
        {
            var (cacheIndex, rating) = beamsSpan[i];
            var (key, gX, gY, gZ, _) = gCache[cacheIndex];
            ratings[i] = rating; // = Beam.Rating (|g|·Q²、同じ演算)
            hkls[i] = decompose(key);
            long xKey = (long)Math.Round((gX * uX + gY * uY + gZ * uZ) / duplicateTol, MidpointRounding.AwayFromZero); // = Vec * axisU (同じ演算の順)
            long yKey = (long)Math.Round((gX * wX + gY * wY + gZ * wZ) / duplicateTol, MidpointRounding.AwayFromZero);
            tangentKeys[i] = (xKey << 32) ^ (yKey & 0xFFFFFFFFL);
        }
        var (selected, duplicateWithinSentinel) = SelectCanonicalBeams(ratings, hkls, tangentKeys, maxNumOfBloch, tieMode);
        if (duplicateWithinSentinel)
            Interlocked.Increment(ref sentinelDuplicateCount); // 診断用: 番兵までの候補で重複除去が効いた
        var result = GC.AllocateUninitializedArray<Beam>(selected.Length);
        for (int r = 0; r < selected.Length; r++)
        {
            var (_, gX, gY, gZ, _) = gCache[beamsSpan[selected[r]].cacheIndex];
            var (h, k, l) = hkls[selected[r]];
            double vX = gX + kX, vY = gY + kY, vZ = gZ + kZ;
            double q = k0_2 - Dot3(vX, vX, vY, vY, vZ, vZ), p = 2 * Dot3(sX, vX, sY, vY, sZ, vZ);
            var g = new Vector3DBase(gX, gY, gZ);
            result[r] = new Beam((h, k, l), g, getU(AccVoltage, (h, k, l), g), (q, p));
        }
        ArrayPool<(int cacheIndex, double rating)>.Shared.Return(pool);
        return result;
        //261111Cl 追加 (261118Cl 旧の場所から移した): 同点とみなす幅。上の候補の殻の補完が使う (SelectCanonicalBeams にも同じ式)
        static double tieTol(double r) => 1E-6 + 1E-11 * Math.Abs(r);
    }

    /// <summary>261118Cl 追加 (codex2 第 15・16 回、番兵の正準化): <see cref="Find_gVectors(Matrix3D, Vector3DBase, Vector3DBase, int)"/> の候補
    /// (評価値・指数・接平面の鍵) から返すビームを選ぶ純粋な規約。返り値は候補の番号を返す順に並べたものと、番兵までの候補で重複除去が効いたか (診断用)。
    /// 1. 000 を先頭に、残りを (評価値, 指数 (符号つきの辞書順)) の全順序で並べる (000 は入射ビーム: 呼び手は配列の先頭に入射の振幅を置く)。
    /// 2. 接平面の鍵ごとに最初の 1 本を残す (正準な代表。000 があればその鍵の代表は 000)。
    /// 3. 一意な列が N 本以下なら全部。N+1 本目を番兵とし、番兵から前へ「隣との評価値の差が tieTol 以下」でつながる組 [j..N] を見る。組が番兵だけなら先頭の N 本。
    ///    IncludeGroup: 番兵から後ろへ、それまでの最大の評価値 hi に対し hi + tieTol(hi) 以下のものも含め、組を丸ごと返す (N を越えてよい)。
    ///    DropGroup: 組を丸ごと外した先頭の j 本。組が先頭までつながる (j = 0) なら 000 だけ (000 が無ければ空)</summary>
    internal static (int[] Selected, bool DuplicateWithinSentinel) SelectCanonicalBeams(double[] ratings, (int H, int K, int L)[] hkls, long[] tangentKeys,
        int maxNumOfBloch, BeamBoundaryTieMode tieMode)
    {
        int n = ratings.Length;
        var keys = new (int NotZero, double Rating, int H, int K, int L, int Index)[n];
        for (int i = 0; i < n; i++)
        {
            var (h, k, l) = hkls[i];
            keys[i] = (h == 0 && k == 0 && l == 0 ? 0 : 1, ratings[i], h, k, l, i);
        }
        Array.Sort(keys); // 000 → 評価値 → 指数 (指数は一意なので全順序)
        var seen = new HashSet<long>(Math.Min(n, 2 * maxNumOfBloch + 2));
        var unique = new List<int>(Math.Min(n, 2 * maxNumOfBloch + 2));
        bool duplicateWithinSentinel = false;
        foreach (var key in keys)
        {
            // 番兵 (一意な N+1 本目) を置いた後は、IncludeGroup の後ろへの連鎖 (直前の一意な評価値 + tieTol 以下) に入りうるものだけを見る
            //   (全候補 (N240 で約 1,900 本) の重複の判定を最後まで続けると、旧の 1.4 倍の時間がかかった。返す列は同じ)
            if (unique.Count > maxNumOfBloch && (tieMode != BeamBoundaryTieMode.IncludeGroup || key.Rating > ratings[unique[^1]] + tieTol(ratings[unique[^1]])))
                break;
            if (seen.Add(tangentKeys[key.Index]))
                unique.Add(key.Index);
            // else if (unique.Count <= maxNumOfBloch) // 261118Cl 変更前 (codex2 第 17 回: 候補が最初から N 本以下でも数えた。旧の診断は番兵のある (候補 > N) ときだけ)
            else if (unique.Count <= maxNumOfBloch && n > maxNumOfBloch)
                duplicateWithinSentinel = true;
        }
        if (unique.Count <= maxNumOfBloch) // 番兵が無い: 全部
            return ([.. unique], duplicateWithinSentinel);

        //261111Cl: 同点とみなす幅。絶対 1e-6 に評価値に比例する分を足す (評価値 |g|·Q² の丸めの誤差は q の桁落ちの 2|g||Q| 倍)
        static double tieTol(double r) => 1E-6 + 1E-11 * Math.Abs(r);
        double R(int u) => ratings[unique[u]];
        int s = maxNumOfBloch, j = s;
        while (j >= 1 && !(Math.Abs(R(j) - R(j - 1)) > tieTol(R(j))))
            j--;
        if (j == s) // 組が番兵だけ: 番兵を落として N 本
            return ([.. unique.GetRange(0, s)], duplicateWithinSentinel);
        if (tieMode == BeamBoundaryTieMode.IncludeGroup)
        {
            double hi = R(s);
            int e = s + 1;
            while (e < unique.Count && !(R(e) > hi + tieTol(hi)))
            {
                hi = Math.Max(hi, R(e));
                e++;
            }
            return ([.. unique.GetRange(0, e)], duplicateWithinSentinel);
        }
        if (j == 0) // DropGroup で組が先頭までつながる: 000 だけを残す
            return (hkls[unique[0]] == (0, 0, 0) ? [unique[0]] : [], duplicateWithinSentinel);
        return ([.. unique.GetRange(0, j)], duplicateWithinSentinel);
    }

    /// <summary>
    /// 指定した表面法線に対する接平面直交基底を返す。
    /// fixed-surface EBSD では XY 軸に近い基底が返り、local-surface master では
    /// 各方向で自然に回る接平面座標系が得られる。
    /// </summary>
    private static (Vector3DBase AxisU, Vector3DBase AxisV) GetSurfaceTangentialAxes(Vector3DBase surface)
    {
        var normal = Vector3DBase.Normarize(surface ?? new Vector3DBase(0, 0, 1));
        var reference = Math.Abs(normal.Z) < 0.9
            ? new Vector3DBase(0, 0, 1)
            : new Vector3DBase(0, 1, 0); // (260321Ch) 法線とほぼ平行にならない参照軸を選ぶ
        var axisU = Vector3DBase.VectorProduct(reference, normal);
        if (axisU.Length2 < 1E-20)
            axisU = Vector3DBase.VectorProduct(new Vector3DBase(1, 0, 0), normal); // (260321Ch) 念のための退避経路
        axisU = Vector3DBase.Normarize(axisU);
        var axisV = Vector3DBase.Normarize(Vector3DBase.VectorProduct(normal, axisU));
        return (axisU, axisV);
    }

    #endregion

    #region 絞りの内部にあるビームのみ選び取る (HRTEM シミュレータから呼ばれる)
    public static Beam[] ExtractInsideBeams(Beam[] beams, double acc, double radius, double shiftX, double shiftY)
    {
        if (double.IsInfinity(radius))
            return [.. beams];
        else
        {
            var rambda = UniversalConstants.Convert.EnergyToElectronWaveLength(acc);
            var center = new PointD(2 * Math.Sin(shiftX / 2) / rambda, 2 * Math.Sin(shiftY / 2) / rambda);
            var r = 2 * Math.Sin(radius / 2) / rambda;
            return [.. beams.Where(b => (b.Vec!.ToPointD - center).Length2 < r * r)];
        }
    }
    #endregion

    #region P, Q のリセットやゲット

    /// <summary>引数のBeamsとrotationをもとに、PとQだけセットして返す。ほかのパラメータは放置.</summary>
    public Beam[] reset_gVectors(Beam[] beams, Matrix3D baseRotation, Vector3DBase vecK0)
    {
        var newBeams = GC.AllocateUninitializedArray<Beam>(beams.Length);
        reset_gVectors(beams.Length, beams, baseRotation, vecK0, Surface, ref newBeams); // (260321Ch) 固定表面版 wrapper
        return newBeams;
    }

    /// <summary>引数の Beams と rotation をもとに、指定した表面法線で P と Q を再計算する。</summary>
    public Beam[] reset_gVectors(Beam[] beams, Matrix3D baseRotation, Vector3DBase vecK0, Vector3DBase surface)
    {
        var newBeams = GC.AllocateUninitializedArray<Beam>(beams.Length);
        reset_gVectors(beams.Length, beams, baseRotation, vecK0, surface, ref newBeams); // (260321Ch)
        return newBeams;
    }

    public void reset_gVectors(int dim, Beam[] beams, Matrix3D baseRotation, Vector3DBase vecK0, ref Beam[] newBeams)
        => reset_gVectors(dim, beams, baseRotation, vecK0, Surface, ref newBeams); // (260321Ch) 固定表面版 wrapper

    /// <summary>指定した表面法線で P, Q を再計算する内部実装。</summary>
    public void reset_gVectors(int dim, Beam[] beams, Matrix3D baseRotation, Vector3DBase vecK0, Vector3DBase surface, ref Beam[] newBeams)
    {
        // var mat = baseRotation * Crystal.MatrixInverseTransposed; // (260321Ch) 旧実装: 毎回 g = mat * hkl を再計算していた
        //var (m11, m12, m13, m21, m22, m23, m31, m32, m33) = mat.Tuple;
        for (int i = 0; i < dim; i++)
        {
            var g = beams[i].Vec!; // (260321Ch) beamsBase は同じ baseRotation から作られているので既存 Vec をそのまま使う

            var prms = getQP(g, vecK0, surface);
            if (newBeams[i] == null)
                newBeams[i] = new Beam(beams[i].Index, beams[i].Vec!, (beams[i].Ureal, beams[i].Uimag), prms); // (260321Ch) 初回だけ生成する
            else
            {
                newBeams[i].Index = beams[i].Index; // (260321Ch)
                newBeams[i].Vec = beams[i].Vec; // (260321Ch)
                newBeams[i].Ureal = beams[i].Ureal; // (260321Ch)
                newBeams[i].Uimag = beams[i].Uimag; // (260321Ch)
                newBeams[i].Q = prms.Q; // (260321Ch)
                newBeams[i].P = prms.P; // (260321Ch)
                newBeams[i].Psi = default; // (260321Ch)
                newBeams[i].intensity = 0; // (260321Ch)
                newBeams[i].Lenz = new Complex(1, 0); // (260321Ch)
            }
        }
    }



    private static double getQ(in Vector3DBase g, in Vector3DBase vecK0) => vecK0.Length2 - (vecK0 + g).Length2;

    /// <summary>指定した表面法線に対する P を求める。</summary>
    private static double getP(in Vector3DBase g, in Vector3DBase vecK0, Vector3DBase surface) => 2 * surface * (vecK0 + g);

    /// <summary>指定した表面法線に対する Q, P を求める。</summary>
    private static (double Q, double P) getQP(in Vector3DBase g, in Vector3DBase vecK0, Vector3DBase surface) => (getQ(g, vecK0), getP(g, vecK0, surface));

    public (double Q, double P) getQP(in Vector3DBase g, double kvac, double u0, Vector3DBase? beamDirection = null)
        => getQP(g, getVecK0(kvac, u0, beamDirection), GetEbsdSurfaceNormal(beamDirection)); // (260321Ch) local-surface mode に追従する

    #endregion

    #region K0ベクトルを求める
    /// <summary>K0ベクトルを求める。K0ベクトルは、XY方向を保存したままZ方向のみ変化する。</summary>
    public Vector3DBase getVecK0(double kvac, double u0, Vector3DBase? beamDirection = null)
        => getVecK0(kvac, u0, beamDirection, GetEbsdSurfaceNormal(beamDirection)); // (260321Ch) local-surface mode に追従する

    /// <summary>指定した表面法線に対して K0 ベクトルを求める。</summary>
    public Vector3DBase getVecK0(double kvac, double u0, Vector3DBase? beamDirection, Vector3DBase surface)
    {
        // |k0|^2 - |kvac|^2 = u0
        // vecK0 = vecKvac + x * vecSurface
        //   =>   x^2 + 2 x * vecKvac - u0 = 0
        // を満たすxを求めれば良い。
        var vecKvac = (beamDirection == null) ? new Vector3DBase(0, 0, -kvac) : kvac * beamDirection;
        // var b = Surface * vecKvac; // (260321Ch) 旧案: 固定平面表面に対する屈折のみを考えていた
        var b = surface * vecKvac;
        var x = Math.Sqrt(b * b + u0) - b;
        return vecKvac + x * surface; // (260321Ch)
    }

    #endregion

    #region Beamクラス

    public class Beam
    {
        public int H => Index.H;
        public int K => Index.K;

        public int L => Index.L;

        public (int H, int K, int L) Index;

        /// <summary>逆格子ベクトル</summary>
        public Vector3DBase? Vec;

        /// <summary>励起誤差</summary>
        public double S => Math.Sqrt(P * P / 4 + Q) - P / 2;

        public Complex Ureal;

        public Complex Uimag;

        /// <summary>k0^2 - (k0 + g)^2 = - g (2 k0 +g) (2 k0 S 励起誤差とわずかに定義が違う)</summary>
        public double Q;

        /// <summary>2 n (k0 + g) 大塚さんの資料参考</summary>
        public double P;

        /// <summary>振幅</summary>
        public Complex Psi;

        /// <summary>強度を保存する(PED計算の時のみ使用)</summary>
        public double intensity = 0;


        /// <summary>
        /// レンズ関数 
        /// 球面収差関数 × 時間的インコヒーレンス包絡関数 × 空間的インコヒーレンス包絡関数 
        /// </summary>
        public Complex Lenz = new(1, 0);

        //public double Rating => Vec!.Length * Q * Q; // 261217Cl 変更前
        public double Rating => VecOrThrow.Length * Q * Q; // 261217Cl 変更 (N1-25)

        /// <summary>261217Cl 追加 (N1-25): 逆格子ベクトルを使う計算の入口。Q・P だけで作った Beam (<see cref="Beam(double, double)"/>) では InvalidOperationException (以前は NRE)</summary>
        private Vector3DBase VecOrThrow => Vec ?? throw new InvalidOperationException("The beam has no reciprocal vector (it was made from Q and P only).");

        public Beam(in (int H, int K, int L) index, Vector3DBase vec, in (Complex Real, Complex Imag) u, in (double Q, double P) prms)
        {
            Index = index;
            Vec = vec;
            Ureal = u.Real;
            Uimag = u.Imag;
            Q = prms.Q;
            P = prms.P;
        }

        public Beam(in (int H, int K, int L) index, Vector3DBase vec)
        {
            Index = index;
            Vec = vec;
        }

        public Beam(Vector3D vec)
        {
            Index = vec.Index;
            Vec = vec;
        }

        public Beam(double q, double p)
        {
            Q = q;
            P = p;
        }
        public Beam((double Q, double P) prms) : this(prms.Q, prms.P) { }

        public Vector3D ConvertToVector3D()
        {
            //var g = new Vector3D(Vec!.X, Vec.Y, Vec.Z); // 261217Cl 変更前
            var vec = VecOrThrow; // 261217Cl 変更 (N1-25)
            var g = new Vector3D(vec.X, vec.Y, vec.Z);
            g.d = 1 / g.Length;
            g.Text = $"{H} {K} {L}";
            g.Index = (H, K, L);
            g.F = Psi;
            g.RawIntensity = Psi.MagnitudeSquared();
            g.Tag = S;
            g.Flag1 = true;
            g.Argb = Color.White.ToArgb();
            return g;
        }

        //public static Beam operator -(Beam b1) => new((-b1.H, -b1.K, -b1.L), -b1.Vec!); // 261217Cl 変更前 (3 行)
        //public static Beam operator -(Beam b1, Beam b2) => new((b1.H - b2.H, b1.K - b2.K, b1.L - b2.L), b1.Vec! - b2.Vec!);
        //public static Beam operator +(Beam b1, Beam b2) => new((b1.H + b2.H, b1.K + b2.K, b1.L + b2.L), b1.Vec! + b2.Vec!);
        public static Beam operator -(Beam b1) => new((-b1.H, -b1.K, -b1.L), -b1.VecOrThrow); // 261217Cl 変更 (N1-25)
        public static Beam operator -(Beam b1, Beam b2) => new((b1.H - b2.H, b1.K - b2.K, b1.L - b2.L), b1.VecOrThrow - b2.VecOrThrow);
        public static Beam operator +(Beam b1, Beam b2) => new((b1.H + b2.H, b1.K + b2.K, b1.L + b2.L), b1.VecOrThrow + b2.VecOrThrow);

        //public override string ToString() // 261217Cl 変更前
        //     => $"{H} {K} {L}, (x, y, z)=({Vec!.X}, {Vec.Y}, {Vec.Z}), Length={Vec.Length}, Q={Q} ";
        public override string ToString() // 261217Cl 変更 (N1-25): 逆格子ベクトルの無い Beam も表示する (デバッガの表示で NRE にしない)
             => Vec is null ? $"{H} {K} {L}, Q={Q}, P={P} " : $"{H} {K} {L}, (x, y, z)=({Vec.X}, {Vec.Y}, {Vec.Z}), Length={Vec.Length}, Q={Q} ";
    }

    #endregion

    #region CBED_Diskクラス
    public class CBED_Disk(int[] hkl, Vector3DBase vec, double thickness, Complex[] amplitudes)
    {
        public readonly int H = hkl[0], K = hkl[1], L = hkl[2];

        public readonly double Thickness = thickness;

        public readonly Vector3DBase G = vec;

        public Complex[]? Amplitudes;

        public readonly Complex[] RawAmplitudes = amplitudes;
    }
    #endregion

}

