// 261217Cl 変更: null 許容の注釈
#region using
using MathNet.Numerics;
using System;
using System.Collections.Frozen;
using System.Collections.Generic;
using System.Drawing;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Threading;
using System.Threading.Tasks;
using System.Xml.Serialization;
#endregion

namespace Crystallography;

[Serializable()]
public class Crystal : IEquatable<Crystal>, ICloneable, IComparable<Crystal>
{
    #region オーバーライド
    public object Clone()
    {
        Crystal crystal = (Crystal)this.MemberwiseClone();
        crystal.Atoms = new Atoms[Atoms.Length];
        for (int i = 0; i < Atoms.Length; i++)
            crystal.Atoms[i] = (Atoms)Atoms[i].Clone();
        //crystal.EOSCondition = this.EOSCondition.Clone();
        crystal.ElasticStiffnessArray = this.ElasticStiffnessArray;
        crystal.ElementValences = ElementValences?.ToArray() ?? []; // 261025Cl 追加: MemberwiseClone だと配列を共有するので、コピー先の価数を変えても元が変わらないよう複製
        crystal.bethe = null; // 261111Cl 追加: MemberwiseClone だと元の結晶の BetheMethod (中の結晶は元の結晶) を共有していた。複製は必要になったときに自分用を作る (Bethe プロパティ)

        return crystal;
    }

    // (260320Ch) null 比較でも安全に扱えるようにする
    public int CompareTo(Crystal? o) => o is null ? 1 : Residual.CompareTo(o.Residual);

    #region Equalsオーバーライド
    public bool Equals(Crystal? o)
    {
        if (o == null)
            return false;
        // 260605Cl 旧実装は最初の1原子が一致した時点で return true となり、全原子一致を確認していなかった（バグ）。
        if (A != o.A || B != o.B || C != o.C || Alpha != o.Alpha || Beta != o.Beta || Gamma != o.Gamma ||
            SymmetrySeriesNumber != o.SymmetrySeriesNumber || Name != o.Name || JournalName != o.JournalName ||
            PublSectionTitle != o.PublSectionTitle || ChemicalFormulaSum != o.ChemicalFormulaSum || Density != o.Density)
            return false;
        if (Atoms.Length != o.Atoms.Length)
            return false;
        for (int l = 0; l < Atoms.Length; l++)
            if (Atoms[l].X != o.Atoms[l].X || Atoms[l].Y != o.Atoms[l].Y || Atoms[l].Z != o.Atoms[l].Z ||
                Atoms[l].Occ != o.Atoms[l].Occ || Atoms[l].Label != o.Atoms[l].Label || Atoms[l].SubNumberElectron != o.Atoms[l].SubNumberElectron)
                return false;
        return true;
    }
    public override bool Equals(object? obj)
    {
        if (obj is Crystal o)
            return Equals(o);
        else
            return false;
    }

    public override int GetHashCode()
    {
        // 260605Cl 旧実装は Atoms 配列の参照ハッシュを含むため、内容が等しい結晶でも別ハッシュになり Equals と非整合だった。
        // Equals が一致を要求するフィールドのみで構成し、配列参照を排除して整合性とゼロ割り当てを確保する。
        return HashCode.Combine(A, B, C, Alpha, Beta, Gamma, SymmetrySeriesNumber, Atoms.Length);
    }

    public static bool operator ==(Crystal? left, Crystal? right)
    {
        if (left is null)
            return right is null;

        return left.Equals(right);
    }

    public static bool operator !=(Crystal? left, Crystal? right) => !(left == right);

    public static bool operator <(Crystal? left, Crystal? right) => left is null ? right is not null : left.CompareTo(right) < 0;

    public static bool operator <=(Crystal? left, Crystal? right) => left is null || left.CompareTo(right) <= 0;

    public static bool operator >(Crystal? left, Crystal? right) => left is not null && left.CompareTo(right) > 0;

    public static bool operator >=(Crystal? left, Crystal? right) => left is null ? right is null : left.CompareTo(right) >= 0;
    #endregion

    // (260320Ch) Name 未設定時の NullReferenceException を防ぐ
    public override string ToString() => Name ?? string.Empty;

    #endregion

    #region プロパティ、フィールド

    #region PDIndexer関連

    /// <summary>フレキシブルモード. PDIndexerで利用</summary>
    [NonSerialized]
    [XmlIgnore]
    public bool FlexibleMode = false;

    /// <summary>保護される結晶であるかどうか. PDIndexerで利用</summary>
    public bool Reserved = false;

    /// <summary>残差. AtomicPositionFinderから呼ばれる。</summary>
    public double Residual = 0;

    /// <summary>全体的な回折強度.  PDIndexerから呼ばれる.</summary>
    [NonSerialized]
    [XmlIgnore]
    public double DiffractionPeakIntensity = -1;


    [NonSerialized]
    [XmlIgnore]
    public double Consistency, VolumeRatio, WeightRatio, MolRatio;//fittingFormのところで使用

    #endregion

    #region 結晶面、晶帯軸、逆格子点ベクトル、菊池線ベクトルなど
    /// <summary></summary>
    [NonSerialized]
    [XmlIgnore]
    public List<Plane> Plane = [];

    public List<Plane> FlexiblePlane = [];

    /// <summary>軸ベクトル配列</summary>
    [NonSerialized]
    [XmlIgnore]
    public List<Vector3D> VectorOfAxis = [];

    /// <summary>面ベクトル配列</summary>
    [NonSerialized]
    [XmlIgnore]
    public List<Vector3D> VectorOfPlane = [];

    /// <summary>逆格子点ベクトル (kinematical)</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3D[] VectorOfG = [];

    /// <summary>逆格子点ベクトル (kinematical)のパラレルクエリ。VectorOfGを初期化すると、これもセットで初期化される。</summary>
    [NonSerialized]
    [XmlIgnore]
    public ParallelQuery<Vector3D>? VectorOfG_P;


    /// <summary>菊池線ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public List<Vector3D> VectorOfG_KikuchiLine = [];

    /// <summary>極ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public List<Vector3D> VectorOfPole = [];
    #endregion

    #region ベーテ法
    ///// <summary>ベーテ法による動力学回折を提供するフィールド</summary>
    //[NonSerialized]
    //[XmlIgnore]
    //public BetheMethod Bethe; // 261111Cl 変更前: 結晶を作るたびにコンストラクタで BetheMethod (BackgroundWorker を含む) を作っていた

    // 261111Cl 追加: Bethe の裏のフィールド。初回アクセスまで null。Clone でも null に戻す
    [NonSerialized]
    private BetheMethod? bethe;

    /// <summary>ベーテ法による動力学回折を提供する。
    /// 261111Cl 変更: フィールドから遅延生成のプロパティへ。初回アクセスで作る (DB の読み込みなどで大量の結晶を作っても、使わない結晶には作らない)。
    /// 並列の初回アクセスでも CompareExchange で 1 個に定まる (競争に負けて作った分は捨てる。実行はしていない)。
    /// BetheMethod のコンストラクタは結晶の参照を持つだけで、格子や原子は計算のたびに読むので、作る時点が遅れても結果は変わらない。
    /// null を代入すると、次のアクセスで作り直す。</summary>
    [XmlIgnore]
    [System.Diagnostics.CodeAnalysis.AllowNull]
    public BetheMethod Bethe
    {
        get
        {
            var b = Volatile.Read(ref bethe);
            if (b != null) return b;
            b = new BetheMethod(this);
            return Interlocked.CompareExchange(ref bethe, b, null) ?? b;
        }
        set => Volatile.Write(ref bethe, value);
    }
    #endregion

    #region 格子定数関係
    /// <summary>格子定数</summary>
    public double A, B, C, Alpha, Beta, Gamma;

    /// <summary>格子定数の誤差</summary>
    public double A_err, B_err, C_err, Alpha_err, Beta_err, Gamma_err;
    public (double A, double B, double C, double Alpha, double Beta, double Gamma) CellValue
    {
        get => (A, B, C, Alpha, Beta, Gamma);
        set { A = value.A; B = value.B; C = value.C; Alpha = value.Alpha; Beta = value.Beta; Gamma = value.Gamma; }
    }

    /// <summary>初期格子定数</summary>
    [NonSerialized]
    [XmlIgnore]
    public double InitialA, InitialB, InitialC, InitialAlpha, InitialBeta, InitialGamma;

    /// <summary>初期格子定数の誤差</summary>
    [NonSerialized]
    [XmlIgnore]
    public double InitialA_err, InitialB_err, InitialC_err, InitialAlpha_err, InitialBeta_err, InitialGamma_err;

    [NonSerialized]
    [XmlIgnore]
    public double CellVolumeSquare;

    [NonSerialized]
    [XmlIgnore]
    private double sigma11, sigma22, sigma33, sigma23, sigma31, sigma12;

    /// <summary>単位格子体積(nm^3)</summary>
    [NonSerialized]
    [XmlIgnore]
    public double Volume, Volume_err;

    /// <summary>a軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? A_Axis;

    /// <summary>b軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? B_Axis;

    /// <summary>c軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? C_Axis;

    /// <summary>a*軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? A_Star;

    /// <summary>b*軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? B_Star;

    /// <summary>c*軸ベクトル</summary>
    [NonSerialized]
    [XmlIgnore]
    public Vector3DBase? C_Star;

    /// <summary>逆格子行列 (1行目にa*, 2行目にb*, 3行目にｃ*)</summary>
    [NonSerialized]
    [XmlIgnore]
    public Matrix3D MatrixInverse = new();

    /// <summary>逆格子行列の転置行列</summary>
    [NonSerialized]
    [XmlIgnore]
    public Matrix3D MatrixInverseTransposed = new();

    /// <summary>実格子行列 (1列目にa, 2列目にb, 3列目にｃ)</summary>
    [NonSerialized]
    [XmlIgnore]
    public Matrix3D MatrixReal = new();
    #endregion

    #region 対称性関係
    /// <summary>空間群の通し番号</summary>
    public int SymmetrySeriesNumber = 0;

    /// <summary>対称性</summary>
    [NonSerialized]
    [XmlIgnore]
    public Symmetry Symmetry;
    #endregion

    #region 回転状態
    public Matrix3D RotationMatrix = new();
    #endregion

    #region 結晶の名称、色、文献情報
    /// <summary>結晶の名称</summary>
    public string Name = "";
    /// <summary>結晶の色</summary>
    public int Argb;

    public string? Note = "";

    public string PublAuthorName = "";

    public string PublSectionTitle = "";

    public string? Journal;//細かく分けられない場合これをつかう。分けられるときは以下を使う。
    public string JournalName = "";
    public string JournalVolume = "";
    public string JournalIssue = "";
    public string JournalYear = "";
    public string JournalPageFirst = "";
    public string JournalPageLast = "";

    public (string? Summary, string Name, string Volume, string JIssue, string Year, string PageFirst, string PageLast)
        JournalInformation => (Journal, JournalName, JournalVolume, JournalIssue, JournalYear, JournalPageFirst, JournalPageLast);
    #endregion

    #region 密度、化学組成関連
    /// <summary>密度 (g/cc)</summary>
    [NonSerialized]
    [XmlIgnore]
    public double Density, Density_err;

    [NonSerialized]
    [XmlIgnore]
    public double WeightPerFormula;

    [NonSerialized]
    [XmlIgnore]
    public string ChemicalFormulaSum = "";//計算可能な場合は。

    [NonSerialized]
    [XmlIgnore]
    public string ChemicalFormulaStructural = "";

    [NonSerialized]
    [XmlIgnore]
    public int ChemicalFormulaZ;

    /// <summary>元素名配列</summary>
    [NonSerialized]
    [XmlIgnore]
    public string[]? ElementName;

    /// <summary>元素番号配列</summary>
    [NonSerialized]
    [XmlIgnore]
    public double[]? ElementNum;

    /// <summary>261025Cl 追加: 化学組成フォーム (酸化物などへの形式的換算) でユーザーが手入力した元素ごとの価数。手入力した元素だけを持つ。
    /// アプリの結晶リスト (XML) にだけ保存し、Crystal2 (アプリ間の送受信・配布データベース) には載せない (作者決定 261025: 古い版との互換のため)。</summary>
    public ElementValence[] ElementValences = [];

    /// <summary>261025Cl 追加: 元素 (原子番号 Z) の手入力価数 (分数も double で持つ。例 8/3)</summary>
    [Serializable()]
    public struct ElementValence
    {
        /// <summary>原子番号。261026Cl 説明を追加</summary>
        public int Z;
        /// <summary>手入力の価数 (正: 陽イオン、負: 陰イオン、0: 質量だけ数える)。261026Cl 説明を追加</summary>
        public double Valence;
        /// <summary>原子番号と価数を指定して作る。261026Cl 説明を追加</summary>
        public ElementValence(int z, double valence) { Z = z; Valence = valence; }
    }
    #endregion

    #region 原子情報
    /// <summary>原子の情報を取り扱うAtomsクラスの配列</summary>
    public Atoms[] Atoms = [];

    /// <summary>原子の情報を取り扱うAtomsクラスのParallelQuery</summary>
    [NonSerialized]
    [XmlIgnore]
    public ParallelQuery<Atoms>? AtomsP;
    #endregion

    #region 結合情報、格子面、描画境界の情報　StructureViewerで使用
    /// <summary>結合の情報を取り扱うBondクラスの配列</summary>
    public Bonds[]? Bonds = [];

    public Bound[]? Bounds;

    public LatticePlane[]? LatticePlanes;
    #endregion

    #region 歪みテンソル、応力テンソル、弾性定数

    /// <summary>格子歪みテンソル</summary>
    public Matrix3D Strain = new(0, 0, 0, 0, 0, 0, 0, 0, 0);

    /// <summary>応力テンソル</summary>
    public Matrix3D Stress = new(0, 0, 0, 0, 0, 0, 0, 0, 0);

    /// <summary>ヒル定数</summary>
    /// <remarks>261106Cl 追記 (作者の決定 C6): 新しく作る結晶の既定は 0.5 (Hill 平均)。格子定数を受け取るコンストラクタ (CIF・データベース・結晶の欄・マクロなど、新しく作る経路はすべてここを通る) で設定する。
    /// ここ (引数なしのコンストラクタ = 結晶リストの XML の読み込み) の 0 は変えない: 0 の値は XML に書かない (<see cref="ShouldSerializeHillCoefficient"/>) ので、
    /// 要素の無い保存済みの結晶を 0 のまま読むため (既定を 0.5 にすると、0 で保存した結晶が黙って 0.5 に変わる)</remarks>
    public double HillCoefficient = 0;

    /// <summary>弾性定数 (保存用)</summary>
    public double[]? ElasticStiffnessArray = new double[21];

    /// <summary>261106Cl 追加 (作者の決定 C8-3): 弾性コンプライアンス (保存用。上三角の 21 成分を ElasticStiffnessArray と同じ順に、単位 GPa⁻¹)。
    /// 結晶の欄でコンプライアンスを入力・表示していたときだけ持ち (それ以外は null)、入力した値をそのまま保つ。
    /// 逆行列の無いコンプライアンス (一部の欄が 0 など) は剛性に直せず、剛性 (ElasticStiffnessArray) は全部 0 になるので、以前はこの値が失われていた。
    /// 持っているときは計算 (応力 → 歪み) もこちらを使う。剛性 (<see cref="ElasticStiffness"/>) を設定すると消す (剛性と食い違う古い値を残さない)。
    /// 古いデータはこの要素を持たない (null = 従来どおり剛性だけ)。この要素を知らない古い版・姉妹アプリの古い版は読み飛ばす (剛性はそのまま読める)</summary>
    public double[]? ElasticComplianceArray = null;

    /// <summary>261106Cl 追加: 弾性コンプライアンスの 6×6 行列 (<see cref="ElasticComplianceArray"/> が無ければ null)。null を設定すると消す</summary>
    [XmlIgnore]
    public double[,]? ElasticCompliance
    {
        get
        {
            if (ElasticComplianceArray is not { Length: 21 } a) return null;
            var mtx = new double[6, 6];
            for (int i = 0, n = 0; i < 6; i++)
                for (int j = i; j < 6; j++, n++)
                    mtx[i, j] = mtx[j, i] = a[n];
            return mtx;
        }
        set
        {
            if (value == null) { ElasticComplianceArray = null; return; }
            var a = new double[21];
            for (int i = 0, n = 0; i < 6; i++)
                for (int j = i; j < 6; j++, n++)
                    a[n] = value[i, j];
            ElasticComplianceArray = a;
        }
    }

    /// <summary>弾性定数マトリックス</summary>
    [XmlIgnore]
    public double[,] ElasticStiffness
    {
        set
        {
            ElasticComplianceArray = null; // 261106Cl 追加 (C8-3): 剛性を設定したら、前に入力したコンプライアンスは消す (食い違いを残さない。CrystalControl は剛性の後に設定し直す)
            ElasticStiffnessArray = [
                 value[0, 0],value[0, 1], value[0, 2] ,value[0, 3] , value[0, 4] ,value[0, 5] ,
                 value[1, 1], value[1, 2] ,value[1, 3] , value[1, 4] ,value[1, 5] ,
                 value[2, 2] ,value[2, 3] , value[2, 4] ,value[2, 5] ,
                 value[3, 3] , value[3, 4] ,value[3, 5] ,
                 value[4, 4] ,value[4, 5] ,
                  value[5, 5]
                ];
        }
        get
        {
            var mtx = new double[6, 6];
            if (ElasticStiffnessArray is not { Length: 21 }) return mtx; // 261217Cl 追加 (N2-18・N2-48): 配列が無いときは 0 (既定の値と同じ。以前は NRE)
            mtx[0, 0] = ElasticStiffnessArray[0];
            mtx[0, 1] = mtx[1, 0] = ElasticStiffnessArray[1];
            mtx[0, 2] = mtx[2, 0] = ElasticStiffnessArray[2];
            mtx[0, 3] = mtx[3, 0] = ElasticStiffnessArray[3];
            mtx[0, 4] = mtx[4, 0] = ElasticStiffnessArray[4];
            mtx[0, 5] = mtx[5, 0] = ElasticStiffnessArray[5];
            mtx[1, 1] = ElasticStiffnessArray[6];
            mtx[1, 2] = mtx[2, 1] = ElasticStiffnessArray[7];
            mtx[1, 3] = mtx[3, 1] = ElasticStiffnessArray[8];
            mtx[1, 4] = mtx[4, 1] = ElasticStiffnessArray[9];
            mtx[1, 5] = mtx[5, 1] = ElasticStiffnessArray[10];
            mtx[2, 2] = ElasticStiffnessArray[11];
            mtx[2, 3] = mtx[3, 2] = ElasticStiffnessArray[12];
            mtx[2, 4] = mtx[4, 2] = ElasticStiffnessArray[13];
            mtx[2, 5] = mtx[5, 2] = ElasticStiffnessArray[14];
            mtx[3, 3] = ElasticStiffnessArray[15];
            mtx[3, 4] = mtx[4, 3] = ElasticStiffnessArray[16];
            mtx[3, 5] = mtx[5, 3] = ElasticStiffnessArray[17];
            mtx[4, 4] = ElasticStiffnessArray[18];
            mtx[4, 5] = mtx[5, 4] = ElasticStiffnessArray[19];
            mtx[5, 5] = ElasticStiffnessArray[20];
            return mtx;
        }
    }
    #endregion

    #region EOS関連
    /// <summary>EOSのパラメータ</summary>
    public EOS? EOSCondition = new();

    /// <summary>EOSを利用するかどうか</summary>
    public bool DoesUseEOS = false;
    #endregion

    #region 多結晶体に関する情報 
    /// <summary>方位とサイズを保持したCrystalliteクラス配列 (多結晶体計算時に用いる)</summary>
    [NonSerialized]
    [XmlIgnore]
    public Crystallite? Crystallites;

    public double AngleResolution = 2;
    public int SubDivision = 4;

    /// <summary>結晶子のサイズ (単位:nm)</summary>
    public double GrainSize = 100;

    public int id = 0;

    //260604Cl Reduce XML size: omit default-valued members on serialize
    public bool ShouldSerializeReserved() => Reserved;
    public bool ShouldSerializeResidual() => Residual != 0;
    public bool ShouldSerializeRotationMatrix() => RotationMatrix == null || !(RotationMatrix.E11 == 1 && RotationMatrix.E22 == 1 && RotationMatrix.E33 == 1 && RotationMatrix.E12 == 0 && RotationMatrix.E13 == 0 && RotationMatrix.E21 == 0 && RotationMatrix.E23 == 0 && RotationMatrix.E31 == 0 && RotationMatrix.E32 == 0);
    public bool ShouldSerializeStrain() => Strain != null && !(Strain.E11 == 0 && Strain.E12 == 0 && Strain.E13 == 0 && Strain.E21 == 0 && Strain.E22 == 0 && Strain.E23 == 0 && Strain.E31 == 0 && Strain.E32 == 0 && Strain.E33 == 0);
    public bool ShouldSerializeStress() => Stress != null && !(Stress.E11 == 0 && Stress.E12 == 0 && Stress.E13 == 0 && Stress.E21 == 0 && Stress.E22 == 0 && Stress.E23 == 0 && Stress.E31 == 0 && Stress.E32 == 0 && Stress.E33 == 0);
    public bool ShouldSerializeHillCoefficient() => HillCoefficient != 0;
    public bool ShouldSerializeElasticStiffnessArray() => ElasticStiffnessArray != null && System.Array.Exists(ElasticStiffnessArray, v => v != 0);
    public bool ShouldSerializeElasticComplianceArray() => ElasticComplianceArray != null && System.Array.Exists(ElasticComplianceArray, v => v != 0); // 261106Cl 追加 (C8-3)
    public bool ShouldSerializeBounds() => Bounds != null && Bounds.Length > 0;
    public bool ShouldSerializeLatticePlanes() => LatticePlanes != null && LatticePlanes.Length > 0;
    public bool ShouldSerializeDoesUseEOS() => DoesUseEOS;
    public bool ShouldSerializeAngleResolution() => AngleResolution != 2;
    public bool ShouldSerializeSubDivision() => SubDivision != 4;
    public bool ShouldSerializeGrainSize() => GrainSize != 100;
    public bool ShouldSerializeid() => id != 0;
    public bool ShouldSerializeNote() => !string.IsNullOrEmpty(Note);
    public bool ShouldSerializePublAuthorName() => !string.IsNullOrEmpty(PublAuthorName);
    public bool ShouldSerializePublSectionTitle() => !string.IsNullOrEmpty(PublSectionTitle);
    public bool ShouldSerializeJournalName() => !string.IsNullOrEmpty(JournalName);
    public bool ShouldSerializeJournalVolume() => !string.IsNullOrEmpty(JournalVolume);
    public bool ShouldSerializeJournalIssue() => !string.IsNullOrEmpty(JournalIssue);
    public bool ShouldSerializeJournalYear() => !string.IsNullOrEmpty(JournalYear);
    public bool ShouldSerializeJournalPageFirst() => !string.IsNullOrEmpty(JournalPageFirst);
    public bool ShouldSerializeJournalPageLast() => !string.IsNullOrEmpty(JournalPageLast);
    #endregion

    #region MillerBravais指数が可能かどうか
    public bool MillerBravaisCapable => SymmetryStatic.MillerBravaisCapable(SymmetrySeriesNumber);
    #endregion

    #endregion プロパティ、フィールド

    #region コンストラクタ

    public Crystal()
    {
        Symmetry = SymmetryStatic.Symmetries[0];
        Plane = [];
        Atoms = [];
        //ElasticStiffnessArray = new double[21]; // 261111Cl 変更前: フィールドの初期化子 (new double[21]) と二重に確保していた
        //Bethe = new BetheMethod(this); // 261111Cl 変更前: Bethe は初回アクセスで作る (Bethe プロパティ)
        A = B = C = Alpha = Beta = Gamma = 0;
        Name = "";
        Argb = Color.Black.ToArgb();
    }

    public Crystal(
        (double A, double B, double C, double Alpha, double Beta, double Gamma) cell,
        int symmetrySeriesNumber,
        string name,
        Color col)
        : this()
    {
        A = cell.A; B = cell.B; C = cell.C; Alpha = cell.Alpha; Beta = cell.Beta; Gamma = cell.Gamma;
        Name = name;
        Argb = col.ToArgb();
        SymmetrySeriesNumber = symmetrySeriesNumber;
        Symmetry = SymmetryStatic.Symmetries[SymmetrySeriesNumber];

        // 261106Cl 追加 (作者の決定 C6): 新しく作る結晶の Hill 係数の既定は 0.5 (Hill 平均)。格子定数を受け取るコンストラクタはすべてここを通る
        // (CIF の読み込み・データベースとアプリ間の受け渡し (Crystal2 は Hill 係数を持たない)・結晶の欄の作り直し・マクロ)。
        // 引数なしのコンストラクタ (結晶リストの XML の読み込み) は 0 のまま (保存済みの結晶を保存されている値のまま読むため。フィールドの注記参照)
        HillCoefficient = 0.5;

        SetAxis();
    }
    public Crystal(
        (double A, double B, double C, double Alpha, double Beta, double Gamma) cell,
        (double A, double B, double C, double Alpha, double Beta, double Gamma)? err,
        int symmetrySeriesNumber,
        string name,
        Color col)
        : this(cell, symmetrySeriesNumber, name, col)
    {
        if (err != null)
        {
            A_err = err.Value.A; B_err = err.Value.B; C_err = err.Value.C; Alpha_err = err.Value.Alpha; Beta_err = err.Value.Beta; Gamma_err = err.Value.Gamma;
        }
    }

    public Crystal(
      (double A, double B, double C, double Alpha, double Beta, double Gamma) cell,
      (double A, double B, double C, double Alpha, double Beta, double Gamma)? err,
      int symmetrySeriesNumber,
      string name,
      Color col,
      Matrix3D rot,
      Atoms[] atoms,
      (string? Note, string Authors, string? Journal, string Title) reference,
      Bonds[] bonds)
      : this(cell, err, symmetrySeriesNumber, name, col)
    {
        Atoms = atoms;
        for (int i = 0; i < atoms.Length; i++)
            Atoms[i].ResetSymmetry(symmetrySeriesNumber);
        SyncDsfCell(); // 261105Cl 追加: 原子の温度因子にこの結晶の格子を持たせる (呼び出し側が古い格子で Dsf を作っていても揃う)

        AtomsP = Atoms.AsParallel();

        Note = reference.Note; PublAuthorName = reference.Authors; Journal = reference.Journal; PublSectionTitle = reference.Title;
        RotationMatrix = new Matrix3D(rot);
        GetFormulaAndDensity();
        Bonds = bonds;
    }


    public Crystal(
      (double A, double B, double C, double Alpha, double Beta, double Gamma) cell,
      (double A, double B, double C, double Alpha, double Beta, double Gamma)? err,
      int symmetrySeriesNumber,
      string name,
      Color col,
      Matrix3D rot,
      Atoms[] atoms,
      (string? Note, string Authors, string? Journal, string Title) reference,
      Bonds[] bonds,
      Bound[] bounds,
      LatticePlane[] latticePlane,
      EOS eos)
      : this(cell, err, symmetrySeriesNumber, name, col, rot, atoms, reference, bonds)
    {

        Bounds = bounds;
        for (int i = 0; i < Bounds.Length; i++)
            Bounds[i].Reset(this);
        LatticePlanes = latticePlane;
        for (int i = 0; i < LatticePlanes.Length; i++)
            LatticePlanes[i].Reset(this);

        EOSCondition = eos;
    }
    public Crystal(Crystal cry)
    {
        A = cry.A; B = cry.B; C = cry.C; Alpha = cry.Alpha; Beta = cry.Beta; Gamma = cry.Gamma;
        A_err = cry.A_err; B_err = cry.B_err; C_err = cry.C_err; Alpha_err = cry.Alpha_err; Beta_err = cry.Beta_err; Gamma_err = cry.Gamma_err;
        Name = cry.Name; Note = cry.Note; Argb = cry.Argb;
        SetAxis();

        SymmetrySeriesNumber = cry.SymmetrySeriesNumber;
        Symmetry = SymmetryStatic.Symmetries[SymmetrySeriesNumber];

        //Atoms = cry.Atoms; // 261105Cl 変更前
        // 261105Cl 変更: 原子 (温度因子を含む) を複製して持つ。以前は元の結晶と同じ Atoms を共有していたため、複製側の編集や格子の同期が元の結晶を書き換えた
        Atoms = [.. cry.Atoms.Select(a => (Atoms)a.Clone())];
        SyncDsfCell();
        //Bethe = new BetheMethod(this); // 261105Cl 追加: 通常のコンストラクタ (this()) を通らないので Bethe が null のままで、複製した結晶の動力学計算・CBED が例外になっていた
        // 261111Cl 変更: 上の行は不要になった。Bethe は初回アクセスでこの結晶用に作るので、複製した結晶でも動力学計算・CBED は動く (null にはならない)

        PublAuthorName = cry.PublAuthorName;
        Journal = cry.Journal;
        PublSectionTitle = cry.PublSectionTitle;
        // 261226Cl 追加: 雑誌の細目・多結晶の設定・EOS を使うかも引き継ぐ (どれも結晶リストの XML に保存される項目。以前は既定の値に戻った)
        (JournalName, JournalVolume, JournalIssue, JournalYear, JournalPageFirst, JournalPageLast) = (cry.JournalName, cry.JournalVolume, cry.JournalIssue, cry.JournalYear, cry.JournalPageFirst, cry.JournalPageLast);
        (GrainSize, AngleResolution, SubDivision, DoesUseEOS, Reserved, Residual) = (cry.GrainSize, cry.AngleResolution, cry.SubDivision, cry.DoesUseEOS, cry.Reserved, cry.Residual);

        GetFormulaAndDensity();

        //Bonds = cry.Bonds; // 261105Cl 変更前 (4 行)
        //LatticePlanes = cry.LatticePlanes;
        //Bounds = cry.Bounds;
        //ElasticStiffnessArray = cry.ElasticStiffnessArray;
        // 261105Cl 変更 (監査 #21): 結合・境界面・格子面・弾性定数を複製して持つ (以前は元の結晶と共有し、複製側の編集が元を書き換えた)。
        // XML に保存できる型なので Deep.Copy で複製し、境界面・格子面はこの結晶に結び付け直す (通常のコンストラクタと同じ Reset(this))。
        // 方位・EOS・歪み・応力も引き継ぐ (以前は方位が単位行列に戻り、EOS などが消えた)
        Bonds = cry.Bonds == null ? null : [.. cry.Bonds.Select(b => Deep.Copy(b))];
        LatticePlanes = cry.LatticePlanes == null ? null : [.. cry.LatticePlanes.Select(p => Deep.Copy(p))];
        Bounds = cry.Bounds == null ? null : [.. cry.Bounds.Select(b => Deep.Copy(b))];
        if (Bounds != null) foreach (var b in Bounds) b.Reset(this);
        if (LatticePlanes != null) foreach (var p in LatticePlanes) p.Reset(this);
        ElasticStiffnessArray = cry.ElasticStiffnessArray?.ToArray();
        ElasticComplianceArray = cry.ElasticComplianceArray?.ToArray(); // 261106Cl 追加 (C8-3): 入力したコンプライアンスも複製して持つ
        RotationMatrix = new Matrix3D(cry.RotationMatrix);
        EOSCondition = cry.EOSCondition == null ? null : Deep.Copy(cry.EOSCondition);
        Strain = new Matrix3D(cry.Strain);
        Stress = new Matrix3D(cry.Stress);
        HillCoefficient = cry.HillCoefficient;
        ElementValences = cry.ElementValences?.ToArray() ?? []; // 261025Cl 追加: 複製 (ReciPro の Duplicate など) でも、化学組成フォームで手入力した価数を引き継ぐ (Clone と同じ)
        // 261105Cl 追加 (監査 A13): 読み込み時の格子定数 (「Revert cell constants」の戻り先) も引き継ぐ。以前は 0 のままで、複製した結晶では Revert が何もしなかった
        (InitialA, InitialB, InitialC, InitialAlpha, InitialBeta, InitialGamma) = (cry.InitialA, cry.InitialB, cry.InitialC, cry.InitialAlpha, cry.InitialBeta, cry.InitialGamma);
        (InitialA_err, InitialB_err, InitialC_err, InitialAlpha_err, InitialBeta_err, InitialGamma_err) = (cry.InitialA_err, cry.InitialB_err, cry.InitialC_err, cry.InitialAlpha_err, cry.InitialBeta_err, cry.InitialGamma_err);
    }

    #endregion コンストラクタ

    #region Crystal2クラスに変換
    /// <summary>Crystal2クラスに変換します。</summary>
    public Crystal2 ToCrystal2() => Crystal2.FromCrystal(this);
    #endregion

    #region 各軸のベクトルや補助定数(sigmaなど)を設定
    /// <summary>格子定数から、各軸のベクトルや補助定数(sigmaなど)を設定する</summary>
    [System.Diagnostics.CodeAnalysis.MemberNotNull(nameof(A_Axis), nameof(B_Axis), nameof(C_Axis), nameof(A_Star), nameof(B_Star), nameof(C_Star))]
    public void SetAxis()
    {
        #region まず、対称性に即した格子定数になるように強制する
        switch (Symmetry.CrystalSystemStr)
        {
            case "monoclinic":
                switch (Symmetry.MainAxis)
                {
                    case "a":
                        Beta = Gamma = Math.PI / 2;
                        Beta_err = Gamma_err = 0;
                        break;

                    case "b":
                        Alpha = Gamma = Math.PI / 2;
                        Alpha_err = Gamma_err = 0;

                        break;

                    case "c":
                        Alpha = Beta = Math.PI / 2;
                        Alpha_err = Beta_err = 0;
                        break;
                }
                break;

            case "orthorhombic":
                Alpha = Beta = Gamma = Math.PI / 2;
                Alpha_err = Beta_err = Gamma_err = 0;
                break;

            case "tetragonal":
                B = A;
                B_err = A_err;
                Alpha = Beta = Gamma = Math.PI / 2;
                Alpha_err = Beta_err = Gamma_err = 0;
                break;

            case "trigonal":
                switch (Symmetry.SpaceGroupHMStr.Contains("Rho") && Symmetry.SpaceGroupHMStr.Contains('R'))
                {
                    case false:
                        B = A;
                        B_err = A_err;
                        Alpha = Beta = Math.PI / 2;
                        Gamma = Math.PI * 2.0 / 3.0;
                        Alpha_err = Beta_err = Gamma_err = 0;
                        break;

                    case true:
                        C = B = A;
                        C_err = B_err = A_err;

                        Alpha = Beta = Gamma;
                        Alpha_err = Beta_err = Gamma_err;
                        break;
                }
                break;

            case "hexagonal":
                B = A;
                B_err = A_err;
                Alpha = Beta = Math.PI / 2;
                Gamma = Math.PI * 2.0 / 3.0;
                Alpha_err = Beta_err = Gamma_err = 0;
                break;

            case "cubic":
                C = B = A;
                C_err = B_err = A_err;
                Alpha = Beta = Gamma = Math.PI / 2;
                Alpha_err = Beta_err = Gamma_err = 0;
                break;
        }
        #endregion

        var (SinAlpha, CosAlpha) = Math.SinCos(Alpha);
        var (SinBeta, CosBeta) = Math.SinCos(Beta);
        var (SinGamma, CosGamma) = Math.SinCos(Gamma);
        double a2 = A * A; double b2 = B * B; var c2 = C * C;

        C_Axis = new Vector3DBase(0, 0, C);
        B_Axis = new Vector3DBase(0, B * SinAlpha, B * CosAlpha);
        A_Axis = new Vector3DBase(
        A * Math.Sqrt(1 - CosBeta * CosBeta - (CosGamma - CosAlpha * CosBeta) * (CosGamma - CosAlpha * CosBeta) / SinAlpha / SinAlpha),
        A * (CosGamma - CosAlpha * CosBeta) / SinAlpha,
        A * CosBeta);

        MatrixReal = new Matrix3D(A_Axis, B_Axis, C_Axis);
        MatrixInverse = Matrix3D.Inverse(MatrixReal);
        MatrixInverseTransposed = MatrixInverse.Transpose();

        A_Star = new Vector3DBase(MatrixInverse.E11, MatrixInverse.E12, MatrixInverse.E13);
        B_Star = new Vector3DBase(MatrixInverse.E21, MatrixInverse.E22, MatrixInverse.E23);
        C_Star = new Vector3DBase(MatrixInverse.E31, MatrixInverse.E32, MatrixInverse.E33);

        sigma11 = b2 * c2 * SinAlpha * SinAlpha;
        sigma22 = c2 * a2 * SinBeta * SinBeta;
        sigma33 = a2 * b2 * SinGamma * SinGamma;
        sigma23 = a2 * B * C * (CosBeta * CosGamma - CosAlpha);
        sigma31 = A * b2 * C * (CosGamma * CosAlpha - CosBeta);
        sigma12 = A * B * c2 * (CosAlpha * CosBeta - CosGamma);
        CellVolumeSquare = a2 * b2 * c2 * (1 - CosAlpha * CosAlpha - CosBeta * CosBeta - CosGamma * CosGamma + 2 * CosAlpha * CosBeta * CosGamma);
        Volume = Math.Sqrt(CellVolumeSquare);
        SyncDsfCell(); // 261105Cl 追加: 格子が変わったら温度因子の係数も合わせる (XML 読込後の Reset、Deep.Copy 後の SetAxis もここを通る)
        // 261129Cl 追加 (コード 8): 格子 (逆格子・体積・Dsf の格子) を整え終えた。ただし格子の 6 つの値が前回の SetAxis から変わったときだけ知らせる
        //  (FormMain の SetNearestUVW などが格子を変えずに「計算済みにしておく」目的で呼ぶので、そのたびに U のキャッシュを捨てないため)
        var axis = (A, B, C, Alpha, Beta, Gamma);
        // if (lastNotifiedAxis is { } prev && prev != axis) NotifyStructureChanged(); // 261130Cl 変更前 (codex2 第 15 回の低: 前回値の無い初回 (引数なしの構築の後など) は解を登録済みでも知らせなかった)
        if (lastNotifiedAxis != axis) NotifyStructureChanged(); // 261130Cl 変更: 初回も知らせる (解の登録が無ければすぐ戻る)
        lastNotifiedAxis = axis;
    }
    /// <summary>261129Cl 追加: 前回の SetAxis の格子の値 (変わったときだけ NotifyStructureChanged を呼ぶため)</summary>
    [XmlIgnore]
    private (double, double, double, double, double, double)? lastNotifiedAxis;

    /// <summary>261105Cl 追加: 全原子の温度因子 (Dsf) に、この結晶の格子 (nm, rad) を持たせる。
    /// U 型の異方性を無次元の β に直す係数 (2π² a*_i a*_j) と B_eq (Hamilton) の計量は Dsf.Cell から作るが、Cell は XML に保存されない ([XmlIgnore]) ため、
    /// 結晶リストの読込・Deep.Copy の後は係数が 0 のままで、U 型の異方性が効かなかった (β = 0)。結晶の生成と SetAxis のたびに設定し直す。</summary>
    private void SyncDsfCell()
    {
        if (Atoms == null) return;
        var cell = CellValue;
        foreach (var atoms in Atoms)
            if (atoms?.Dsf != null)
                atoms.Dsf.Cell = cell;
    }
    #endregion

    #region 結晶幾何学関連

    /// <summary>(h,k,l)面の面間隔を計算します</summary>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <returns></returns>
    public double GetLengthPlane(int h, int k, int l)
    {
        if ((h == 0 && k == 0 && l == 0) || A * B * C == 0 || CellVolumeSquare <= 0) return 0;
        return Symmetry.CrystalSystemStr switch//場合分けしたほうが早いかな？
        {
            "cubic" => A / Math.Sqrt(h * h + k * k + l * l),
            "tetragonal" => 1 / Math.Sqrt((h * h + k * k) / A / A + l * l / C / C),//260605Cl typo修正 "tetragoanl"→"tetragonal"(高速分岐が死んで一般式に落ちていた。値は標準的なtetragonal d式で正)
            "orthorhombic" => 1 / Math.Sqrt(h * h / A / A + k * k / B / B + l * l / C / C),
            _ => Math.Sqrt(1.0 / (h * h * sigma11 + k * k * sigma22 + l * l * sigma33 + 2 * k * l * sigma23 + 2 * l * h * sigma31 + 2 * h * k * sigma12) * CellVolumeSquare),
        };
    }

    /// <summary>(h1 k1 l1)面と(h2 l2 k2)面のなす角を計算します</summary>
    /// <param name="h1"></param>
    /// <param name="k1"></param>
    /// <param name="l1"></param>
    /// <param name="h2"></param>
    /// <param name="k2"></param>
    /// <param name="l2"></param>
    /// <returns></returns>
    public double GetAnglePlanes(int h1, int k1, int l1, int h2, int k2, int l2)
    {
        if (A * B * C == 0 || (h1 == 0 && k1 == 0 && l1 == 0) || (h2 == 0 && k2 == 0 && l2 == 0) || (h1 == h2 && k1 == k2 && l1 == l2) || CellVolumeSquare <= 0) return 0;
        double temp = GetLengthPlane(h1, k1, l1) * GetLengthPlane(h2, k2, l2) / CellVolumeSquare * (h1 * h2 * sigma11 + k1 * k2 * sigma22 + l1 * l2 * sigma33 + (k1 * l2 + l1 * k2) * sigma23 + (l1 * h2 + h1 * l2) * sigma31 + (h1 * k2 + k1 * h2) * sigma12);
        if (temp >= 1 || temp <= -1) return 0;
        return Math.Acos(temp);
    }

    /// <summary>軸[pqr]の周期の長さ</summary>
    /// <param name="u"></param>
    /// <param name="v"></param>
    /// <param name="w"></param>
    /// <returns></returns>
    public double GetLengthAxis(int u, int v, int w)
    {
        if (A * B * C == 0 || (u == 0 && v == 0 && w == 0)) return 0;
        return Math.Sqrt(u * u * A * A + v * v * B * B + w * w * C * C + 2 * v * w * B * C * Math.Cos(Alpha) + 2 * w * u * C * A * Math.Cos(Beta) + 2 * u * v * A * B * Math.Cos(Gamma));
    }

    /// <summary>二軸のなす角</summary>
    /// <param name="u1"></param>
    /// <param name="v1"></param>
    /// <param name="w1"></param>
    /// <param name="u2"></param>
    /// <param name="v2"></param>
    /// <param name="w2"></param>
    /// <returns></returns>
    public double GetAngleAxes(int u1, int v1, int w1, int u2, int v2, int w2)
    {
        if (A * B * C == 0 || (u1 == 0 && v1 == 0 && w1 == 0) || (u2 == 0 && v2 == 0 && w2 == 0) || (u1 == u2 && v1 == v2 && w1 == w2)) return 0;
        //return Math.Acos(1.0 / GetLengthAxis(u1, v1, w1) / GetLengthAxis(u2, v2, w2) * (u1 * u2 * A * A + v1 * v2 * B * B + w1 * w2 * C * C + (v1 * w2 + w1 * v2) * B * C * Math.Cos(Alpha) + (w1 * u2 + u1 * w2) * C * A * Math.Cos(Beta) + (u1 * v2 + v1 * u2) * A * B * Math.Cos(Gamma))); // 261105Cl 変更前
        // 261105Cl 変更: 平行・反平行 ([111] と [222] など) では丸めで cos が ±1 をわずかに超え、Acos が NaN になっていた (立方晶の |u|,|v|,|w| ≤ 3 で 2 割) ので [-1, 1] に収める
        return Math.Acos(Math.Clamp(1.0 / GetLengthAxis(u1, v1, w1) / GetLengthAxis(u2, v2, w2) * (u1 * u2 * A * A + v1 * v2 * B * B + w1 * w2 * C * C + (v1 * w2 + w1 * v2) * B * C * Math.Cos(Alpha) + (w1 * u2 + u1 * w2) * C * A * Math.Cos(Beta) + (u1 * v2 + v1 * u2) * A * B * Math.Cos(Gamma)), -1, 1));
    }

    /// <summary>面の垂線と軸のなす角</summary>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <param name="u"></param>
    /// <param name="v"></param>
    /// <param name="w"></param>
    /// <returns></returns>
    public double GetAnglePlaneAxis(int h, int k, int l, int u, int v, int w)
    {
        if (A * B * C == 0 || (h == 0 && k == 0 && l == 0) || (u == 0 && v == 0 && w == 0)) return 0;
        //return Math.Acos(GetLengthPlane(h, k, l) / GetLengthAxis(u, v, w) * (h * u + k * v + l * w)); // 261105Cl 変更前
        return Math.Acos(Math.Clamp(GetLengthPlane(h, k, l) / GetLengthAxis(u, v, w) * (h * u + k * v + l * w), -1, 1)); // 261105Cl 変更: 法線と軸が平行・反平行のとき NaN にならないよう [-1, 1] に収める
    }

    /// <summary>2面から成る晶帯軸 [uvw] = (h₁k₁l₁) × (h₂k₂l₂) (教科書の向き。261105Cl)。2 本の軸 [u₁v₁w₁], [u₂v₂w₂] を渡すと、両方を含む面 (hkl) = [u₁v₁w₁] × [u₂v₂w₂] を返す。</summary>
    /// <param name="h1"></param>
    /// <param name="k1"></param>
    /// <param name="l1"></param>
    /// <param name="h2"></param>
    /// <param name="k2"></param>
    /// <param name="l2"></param>
    /// <returns></returns>
    public static string GetZoneAxis(int h1, int k1, int l1, int h2, int k2, int l2)
    {
        int u, v, w, z;
        //u = l1 * k2 - k1 * l2; v = h1 * l2 - l1 * h2; w = k1 * h2 - h1 * k2; // 261105Cl 変更前: −(h₁×h₂) を返していた (監査 B16)
        u = k1 * l2 - l1 * k2; v = l1 * h2 - h1 * l2; w = h1 * k2 - k1 * h2; // 261105Cl 変更: 教科書の向き h₁×h₂ (Spot ID v1 の ZoneAxis も同じ向きに揃えた)
        for (z = 2; z <= Math.Abs(u) || z <= Math.Abs(v) || z <= Math.Abs(w); z++)
            if ((u % z == 0) && (v % z == 0) && (w % z == 0))
            {
                u /= z; v /= z; w /= z; z = 1;
            }
        return $" {u} {v} {w}";
    }

    /// <summary>a,b,c軸ベクトルからhkl面の方向ベクトル計算</summary>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <param name="a"></param>
    /// <param name="b"></param>
    /// <param name="c"></param>
    /// <returns></returns>
    public static Vector3D CalcHklVector(int h, int k, int l, Vector3D a, Vector3D b, Vector3D c)
        => new(
            -h * (b.Z * c.Y - b.Y * c.Z) - k * (c.Z * a.Y - c.Y * a.Z) - l * (a.Z * b.Y - a.Y * b.Z),
            -h * (b.X * c.Z - b.Z * c.X) - k * (c.X * a.Z - c.Z * a.X) - l * (a.X * b.Z - a.Z * b.X),
            -h * (b.Y * c.X - b.X * c.Y) - k * (c.Y * a.X - c.X * a.Y) - l * (a.Y * b.X - a.X * b.Y)
            );

    /// <summary>hkl面の方向ベクトル計算</summary>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <returns></returns>
    //public Vector3D CalcHklVector(int h, int k, int l) // 261217Cl 変更前 (式の本体を、軸を確かめるブロックの本体に)
    //    => new(
    public Vector3D CalcHklVector(int h, int k, int l)
    {
        if (A_Axis == null) SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (SetPlanes・SetVectorOfG と同じ。以前は NRE)
        return new(
            -h * (B_Axis!.Z * C_Axis!.Y - B_Axis.Y * C_Axis.Z) - k * (C_Axis.Z * A_Axis!.Y - C_Axis.Y * A_Axis.Z) - l * (A_Axis.Z * B_Axis.Y - A_Axis.Y * B_Axis.Z),
            -h * (B_Axis.X * C_Axis.Z - B_Axis.Z * C_Axis.X) - k * (C_Axis.X * A_Axis.Z - C_Axis.Z * A_Axis.X) - l * (A_Axis.X * B_Axis.Z - A_Axis.Z * B_Axis.X),
            -h * (B_Axis.Y * C_Axis.X - B_Axis.X * C_Axis.Y) - k * (C_Axis.Y * A_Axis.X - C_Axis.X * A_Axis.Y) - l * (A_Axis.Y * B_Axis.X - A_Axis.X * B_Axis.Y)
            );
    }

    /// <summary>既約かどうか判定</summary>
    /// <param name="a"></param>
    /// <param name="b"></param>
    /// <param name="c"></param>
    /// <returns></returns>
    public static bool CheckIrreducible(int a, int b, int c)
    {
        //for (int n = 2; n <= new[] { Math.Abs(a), Math.Abs(b), Math.Abs(c) }.Max(); n++)
        // (260320Ch) 一時配列を作らずに最大値を求める
        var max = Math.Max(Math.Abs(a), Math.Max(Math.Abs(b), Math.Abs(c)));
        for (int n = 2; n <= max; n++)
            if (a % n == 0 && b % n == 0 && c % n == 0)
                return false;
        return true;
    }

    /// <summary>二組の(hkl)が既約かどうかを判定</summary>
    /// <param name="index1"></param>
    /// <param name="index2"></param>
    /// <returns></returns>
    public static bool CheckIrreducible((int h, int k, int l) index1, (int h, int k, int l) index2)
    {
        if (index1.h == index2.h && index1.k == index2.k && index1.l == index2.l)
            return false;

        int coeff1 = 0, coeff2 = 0;
        if (index1.h != 0 && index2.h != 0)
        {
            coeff1 = index1.h / index2.h;
            coeff2 = index2.h / index1.h;
        }
        else if (index1.k != 0 && index2.k != 0)
        {
            coeff1 = index1.k / index2.k;
            coeff2 = index2.k / index1.k;
        }
        else if (index1.l != 0 && index2.l != 0)
        {
            coeff1 = index1.l / index2.l;
            coeff2 = index2.l / index1.l;
        }

        if (Math.Abs(coeff1) > 1)
            return !(index2.h * coeff1 == index1.h && index2.k * coeff1 == index1.k && index2.l * coeff1 == index1.l);
        else if (Math.Abs(coeff2) > 1)
            return !(index1.h * coeff2 == index2.h && index1.k * coeff2 == index2.k && index1.l * coeff2 == index2.l);
        else
            return true;
    }


    #endregion 結晶幾何学関連

    #region 軸ベクトルの計算

    /// <summary>引数で指定された指数の軸ベクトルを計算し、VectorOfAxisに格納</summary>
    /// <param name="indices"></param>
    public void SetVectorOfAxis((int U, int V, int W)[] indices)
    {
        if (A_Axis == null) return;
        VectorOfAxis = [];
        foreach (var (U, V, W) in indices)
            VectorOfAxis.Add(new Vector3D(U * A_Axis + V * B_Axis! + W * C_Axis!) { Index = (U, V, W) });
    }

    /// <summary>引数で指定されたuMax,vMax,wMaxの範囲で軸ベクトルを計算し、VectorOfAxisに格納</summary>
    /// <param name="uMax"></param>
    /// <param name="vMax"></param>
    /// <param name="wMax"></param>
    public void SetVectorOfAxis(int uMax, int vMax, int wMax, bool IncludeEquivalentAxes = true)
    {
        if (A_Axis == null) return;
        var indices = new HashSet<(int h, int k, int l)>();

        for (int u = -uMax; u <= uMax; u++)
            for (int v = -vMax; v <= vMax; v++)
                for (int w = -wMax; w <= wMax; w++)
                    if (CheckIrreducible(u, v, w) && !(u == 0 && v == 0 && w == 0))
                    {
                        if (IncludeEquivalentAxes)
                            foreach (var index in SymmetryStatic.GenerateEquivalentAxes((u, v, w), Symmetry,false))
                                indices.Add(index);
                        else
                            indices.Add((u, v, w));
                    }
        SetVectorOfAxis([.. indices]);
    }

    #endregion 軸ベクトルの計算

    #region 面ベクトルの計算

    /// <summary>引数で指定された指数の面ベクトルを計算し、VectorOfPlaneに格納</summary>
    /// <param name="indices"></param>
    public void SetVectorOfPlane((int h, int k, int l)[] indices, WaveSource waveSource)
    {
        if (A_Star == null) SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (SetPlanes・SetVectorOfG と同じ。以前は NRE)
        VectorOfPlane = [];
        foreach (var (h, k, l) in indices)
        {
            var vec = new Vector3D(h * A_Star! + k * B_Star! + l * C_Star!);
            vec.F = GetStructureFactor(waveSource, Atoms, (h, k, l), vec.Length2 / 4.0);
            vec.RawIntensity = vec.F.MagnitudeSquared();
            vec.Index = (h, k, l);
            VectorOfPlane.Add(vec);
        }

        if (VectorOfPlane.Count > 0)
        {
            var max = VectorOfPlane.Max(v => v.RawIntensity);
            if (max > 0)
                VectorOfPlane.ForEach(v => v.RelativeIntensity = v.RawIntensity / max);
        }
    }

 

    /// <summary>引数で指定されたhMax,kMax,lMaxの範囲で軸ベクトルを計算し、VectorOfAxisに格納</summary>
    /// <param name="hMax"></param>
    /// <param name="kMax"></param>
    /// <param name="lMax"></param>
    public void SetVectorOfPlane(int hMax, int kMax, int lMax, WaveSource waveSource, bool IncludeEquivalentPlanes = true)
    {
        var indices = new HashSet<(int h, int k, int l)>(); 
        for (int h = -hMax; h <= hMax; h++)
            for (int k = -kMax; k <= kMax; k++)
                for (int l = -lMax; l <= lMax; l++)
                    if (CheckIrreducible(h, k, l) && !(h  == 0 && k  == 0 && l  == 0))
                    {
                        if (IncludeEquivalentPlanes)
                            foreach (var index in SymmetryStatic.GenerateEquivalentPlanes((h, k, l), Symmetry, false))
                                indices.Add(index);
                        else
                            indices.Add((h, k, l));
                    }
        SetVectorOfPlane([.. indices], waveSource);
    }


    /// <summary>261111Cl 追加: 要素数の見積もり count から HashSet / List の初期容量を決める。見積もりを 2 割増し + 64 とし、upper (従来の固定値) を上限にする。
    /// double のまま比べてから int にするので、count が NaN・∞ のときは upper になる</summary>
    /// <summary>261124Cl 追加 (C1-03): 逆格子 G = h a* + k b* + l c* のうち |G| &lt; gMax の点を、原点を除いて全部返す (|G| の昇順)。
    /// |h| ≤ gMax·a (a は実格子の軸長。G·a = h より) などで h, k の範囲を決め、各 (h, k) で |G|² &lt; gMax² を l の二次不等式として解く。
    /// 範囲は丸めに備えて 1 ずつ広げ、最後に |G| &lt; gMax で確かめる。halfSpace なら h &gt; 0、または h = 0 で k &gt; 0、または h = k = 0 で l &gt; 0 の半分だけ</summary>
    internal static List<(int h, int k, int l, double x, double y, double z, double len)> EnumerateReciprocalPoints(
        double aX, double aY, double aZ, double bX, double bY, double bZ, double cX, double cY, double cZ,
        //double a, double b, double c, double gMax, bool halfSpace) // 261126Cl 変更前
        double a, double b, double c, double gMax, bool halfSpace,
        Func<int, int, int, bool>? betheAllowed = null) // 261126Cl 追加: 指定したら Bethe の列挙 (段 C)。心出しで許す点だけ、Build_gCache と同じ丸めの座標・長さ、(長さ, h, k, l) の順
    {
        var list = new List<(int h, int k, int l, double x, double y, double z, double len)>();
        if (!(gMax > 0)) return list;
        double m11 = aX * aX + aY * aY + aZ * aZ, m22 = bX * bX + bY * bY + bZ * bZ, m33 = cX * cX + cY * cY + cZ * cZ;
        double m12 = aX * bX + aY * bY + aZ * bZ, m13 = aX * cX + aY * cY + aZ * cZ, m23 = bX * cX + bY * cY + bZ * cZ;
        if (!(m33 > 0)) return list;
        double g2 = gMax * gMax;
        // 261126Cl 追加 (段 C): l にも実格子の軸の長さからの上限を使い、根を int にする前に挟む
        int lBox = 0;
        if (betheAllowed != null)
        {
            double extent = gMax * Math.Max(a, Math.Max(b, c));
            if (!double.IsFinite(extent) || extent >= int.MaxValue - 3 || !double.IsFinite(g2))
                throw new ArgumentOutOfRangeException(nameof(gMax), "Reciprocal search bounds exceed the supported range.");
            lBox = (int)Math.Ceiling(gMax * c) + 1;
        }
        int hMax = (int)Math.Ceiling(gMax * a) + 1, kMax = (int)Math.Ceiling(gMax * b) + 1;
        for (int h = halfSpace ? 0 : -hMax; h <= hMax; h++)
            for (int k = halfSpace && h == 0 ? 0 : -kMax; k <= kMax; k++)
            {
                double bq = m13 * h + m23 * k, c0 = m11 * h * h + 2 * m12 * h * k + m22 * k * k - g2;
                double disc = bq * bq - m33 * c0;
                //if (disc < 0) continue; // 261126Cl 変更前 (3 行)
                //double sq = Math.Sqrt(disc);
                //int lLo = (int)Math.Floor((-bq - sq) / m33) - 1, lHi = (int)Math.Ceiling((-bq + sq) / m33) + 1;
                int lLo, lHi; // 261126Cl
                if (betheAllowed == null) // 261126Cl: 従来 (SetPlanes・SetVectorOfG) は変えない
                {
                    if (disc < 0) continue;
                    double sq = Math.Sqrt(disc);
                    lLo = (int)Math.Floor((-bq - sq) / m33) - 1;
                    lHi = (int)Math.Ceiling((-bq + sq) / m33) + 1;
                }
                else // 261126Cl 追加 (段 C): 接する行は判別式の符号の丸めで捨てず、l の箱の中で実際の長さで判定する
                {
                    double size = Math.Abs(h) * Math.Sqrt(m11) + Math.Abs(k) * Math.Sqrt(m22);
                    double margin = 128 * 2.2204460492503131e-16 * (bq * bq + m33 * (g2 + size * size));
                    if (!double.IsFinite(margin) || !double.IsFinite(disc))
                        throw new ArithmeticException("Non-finite reciprocal quadratic.");
                    if (disc < -margin) continue;
                    lLo = -lBox;
                    lHi = lBox;
                    if (disc > margin)
                    {
                        double sq = Math.Sqrt(disc + margin);
                        double lo = Math.Max(-lBox, Math.Floor((-bq - sq) / m33) - 1);
                        double hi = Math.Min(lBox, Math.Ceiling((-bq + sq) / m33) + 1);
                        if (lo > hi) continue;
                        lLo = (int)lo;
                        lHi = (int)hi;
                    }
                }
                if (halfSpace && h == 0 && k == 0) lLo = Math.Max(lLo, 1);
                for (int l = lLo; l <= lHi; l++)
                {
                    if (h == 0 && k == 0 && l == 0) continue;
                    if (betheAllowed != null) // 261126Cl 追加 (段 C): Build_gCache と同じ丸め (入れ子の FMA) の座標と長さ
                    {
                        if (!betheAllowed(h, k, l)) continue;
                        double gx = BetheMethod.Dot3(aX, h, bX, k, cX, l), gy = BetheMethod.Dot3(aY, h, bY, k, cY, l), gz = BetheMethod.Dot3(aZ, h, bZ, k, cZ, l);
                        double length = Math.Sqrt(gx * gx + gy * gy + gz * gz);
                        if (length < gMax) list.Add((h, k, l, gx, gy, gz, length));
                        continue;
                    }
                    double x = h * aX + k * bX + l * cX, y = h * aY + k * bY + l * cY, z = h * aZ + k * bZ + l * cZ, len2 = x * x + y * y + z * z;
                    if (len2 < g2) list.Add((h, k, l, x, y, z, Math.Sqrt(len2)));
                }
            }
        //list.Sort((p, q) => p.len.CompareTo(q.len)); // 261126Cl 変更前
        if (betheAllowed == null) list.Sort((p, q) => p.len.CompareTo(q.len)); // 261126Cl
        else list.Sort(static (p, q) => (p.len, p.h, p.k, p.l).CompareTo((q.len, q.h, q.k, q.l))); // 261126Cl 追加 (段 C): 同じ長さは符号つき (h,k,l) の辞書順 (全順序)
        return list;
    }

    /// <summary>261124Cl 追加: 逆格子の点がおよそ count 個入る球の半径 (半空間なら半分の体積)。count が多すぎる列挙を避けるために、まずこの半径で数える</summary>
    private static double EnumerationRadius(double count, double volume, bool halfSpace)
    {
        var r = Math.Cbrt(count / ((halfSpace ? 2.0 : 4.0) / 3.0 * Math.PI * volume));
        return r > 0 && double.IsFinite(r) ? r : double.PositiveInfinity;
    }

    private static int EstimateCapacity(double count, double upper) => (int)(count * 1.2 + 64 < upper ? count * 1.2 + 64 : upper);

    //readonly FrozenSet<(int h, int k, int l)> directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]; // 261111Cl 変更前
    // 261111Cl 変更: 結晶ごとに FrozenSet を作らず static readonly 配列にする。foreach で回すだけなので、列挙順はこの並びに決まる (旧の FrozenSet も同じ順だった)
    static readonly (int h, int k, int l)[] directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)];
    /// <summary>261111Cl 追加: SetVectorOfG の探索方向 ((-1, 0, 0) を除いた 5 方向)。旧は呼ぶたびにローカルで ToFrozenSet していた</summary>
    static readonly (int h, int k, int l)[] directionsWithoutMinusH = [(1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)];
    /// <summary>面間隔d_limit以上の面を検索、ソートする。</summary>
    /// <param name="dMax">この値以上の面を検索する</param>
    /// <param name="dMin">この値以下の面を検索する</param>
    /// <param name="excludeEquivalentPlane">trueのときは結晶学的に等価な面を排除する</param>
    /// <param name="excludeForbiddenPlane">trueのときは消滅則に引っかかる面を排除する</param>
    /// <param name="excludeSameDistance">trueのときは結晶学的には非等価だが、面間隔がまったく同じ面を排除する</param>
    /// <param name="combineAdjacentPeak">trueのときは、近いピークを結合する</param>
    /// <param name="horizontalAxis">横軸の単位を指定する</param>
    /// <param name="horizontalThreshold">指定された横軸単位における差がこの閾値以下の面どうしを統合する</param>
    /// <param name="horizontalParameter">横軸が角度の時は入射線の波長を、エネルギーの時は取り出し角を指定する</param>
    public void SetPlanes(double dMax, double dMin, bool excludeEquivalentPlane, bool excludeForbiddenPlane, bool excludeSameDistance, bool combineAdjacentPeak,
        HorizontalAxis horizontalAxis, double horizontalThreshold, double horizontalParameter, int _maxNum = 8000)
    {
        if (A_Star == null) SetAxis();
        if (double.IsNaN(MatrixInverse.Column1.X)) return;

        double aX = A_Star.X, aY = A_Star.Y, aZ = A_Star.Z;
        double bX = B_Star!.X, bY = B_Star.Y, bZ = B_Star.Z;
        double cX = C_Star!.X, cY = C_Star.Y, cZ = C_Star.Z;

        var gMax = 1 / dMin;
        var gMin = 1 / dMax;

        //// (260322Ch) 小さな LINQ 割り当てを避けるため、6方向を直接走査して最大シフトを求める
        //var shift = 0.0;
        //foreach (var dir in directions)
        //{
            //var candidate = (MatrixInverse * dir).Length;
            //if (candidate > shift)
                //shift = candidate;
        //}

        //var maxNum = _maxNum;
        //// (260322Ch) frontier は sorted List のまま使い、毎回の Min/FindLastIndex を避けて先頭から処理する
        //var outer = new List<(int H, int K, int L, double len)>() { (0, 0, 0, 0) };
        ////var whole = new HashSet<(int H, int K, int L)>((int)(maxNum * 8)) { (0, 0, 0) }; //全ての hkl を検索するため、composeを使えないことに注意 // 261111Cl 変更前
        ////var listPlane = new List<Plane>((int)(maxNum * 1.5)); // 261111Cl 変更前
        //// 261111Cl 変更: 容量を球内の逆格子点数 ≈ 4π/3·r³·Volume から見積もる (従来値が上限)。毎回 LOH に 64000 / 12000 要素を確保していた。
        //// whole は半径 gMax + 3·shift (処理する点 < gMax + 2·shift、その隣 + shift) の球に、listPlane は半径 gMax の球に収まる。容量は結果に影響しない
        //var whole = new HashSet<(int H, int K, int L)>(EstimateCapacity(4.0 / 3.0 * Math.PI * Math.Pow(gMax + 3 * shift, 3) * Volume, maxNum * 8.0)) { (0, 0, 0) }; //全ての hkl を検索するため、composeを使えないことに注意
        //var listPlane = new List<Plane>(EstimateCapacity(4.0 / 3.0 * Math.PI * Math.Pow(gMax, 3) * Volume, maxNum * 1.5));

        //while (listPlane.Count < maxNum && outer.Count > 0 && outer[0].len < gMax)
        //{
            //var minG = outer[0].len;
            //// (260322Ch) sort 済みの先頭から閾値を超えるまで進めればよいので、全体走査を避ける
            //var end = 1;
            //var expandLimit = minG + shift * 2;
            //while (end < outer.Count && outer[end].len < expandLimit)
                //end++;

            //foreach (var (h1, k1, l1, _) in CollectionsMarshal.AsSpan(outer)[..end])
            //{
                //foreach (var (h2, k2, l2) in directions)
                //{
                    //int h = h1 + h2, k = k1 + k2, l = l1 + l2;
                    //if (whole.Add((h, k, l)))
                    //{
                        //double x = h * aX + k * bX + l * cX, y = h * aY + k * bY + l * cY, z = h * aZ + k * bZ + l * cZ;
                        //var len = Math.Sqrt(x * x + y * y + z * z);
                        //outer.Add((h, k, l, len));
                        //if (len < gMax && len > gMin)
                        //{
                            ////var root = SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out var indices); // 261111Cl 変更前
                            //var root = SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out int multiplicity); // 261111Cl 変更: 等価面の配列を作らない版 (root と多重度は旧と同じ)
                            //// (260322Ch) 禁制面を除外しない場合は消滅則チェックを省略して割り当てを減らす
                            //var hasExtinction = excludeForbiddenPlane && Symmetry.HasExtinction(h, k, l);//260605Cl 旧: CheckExtinctionRule(h,k,l).Length != 0 (bool判定のみなので割り当て無しのHasExtinctionへ)
                            //if ((!excludeEquivalentPlane || root) && !hasExtinction)
                            //{
                                //listPlane.Add(new Plane
                                //{
                                    //IsRootIndex = root,
                                    //h = h,
                                    //k = k,
                                    //l = l,
                                    //d = 1 / len,
                                    //strHKL = $"{h} {k} {l}",
                                    ////Multi = [indices.Length], // 261111Cl 変更前
                                    //Multi = [multiplicity], // 261111Cl
                                //});
                            //}
                        //}
                    //}
                //}
            //}
            //outer.RemoveRange(0, end);
            //outer.Sort((e1, e2) => e1.len.CompareTo(e2.len));
        //}
        // 261124Cl 変更 (codex2 査読 C1-03、作者の決定 2026-11-24 = 二次式で範囲を解く): 上の幅優先の探索 (コメント) は、原点から隣の格子点へ広げるので、
        //  斜交格子では範囲の外を通らないと届かない点 (例 a=b=1 nm, γ=30° の (110) = 1.035 nm⁻¹ が gMax = 1.5 nm⁻¹ で抜ける) を落としていた。
        //  球 |G| < gMax の中の格子点を、h, k ごとに l の範囲を二次不等式で求めて全部列挙し、短い順に採る。maxNum に届いたら、その長さの反射までで止める
        var maxNum = _maxNum;
        var listPlane = new List<Plane>(EstimateCapacity(4.0 / 3.0 * Math.PI * Math.Pow(gMax, 3) * Volume, maxNum * 1.5));
        double gEnum = Math.Min(gMax, EnumerationRadius(maxNum * 2.0, Volume, false));
        while (true)
        {
            listPlane.Clear();
            double cutLen = double.NaN;
            foreach (var (h, k, l, _, _, _, len) in EnumerateReciprocalPoints(aX, aY, aZ, bX, bY, bZ, cX, cY, cZ, A, B, C, gEnum, false))
            {
                if (!double.IsNaN(cutLen) && len > cutLen * (1 + 1e-12)) break; // maxNum 本目と同じ長さの反射までは採る (等価な反射を途中で切らない)
                if (len <= gMin) continue;
                var root = SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out int multiplicity);
                var hasExtinction = excludeForbiddenPlane && Symmetry.HasExtinction(h, k, l);
                if ((!excludeEquivalentPlane || root) && !hasExtinction)
                {
                    listPlane.Add(new Plane { IsRootIndex = root, h = h, k = k, l = l, d = 1 / len, strHKL = $"{h} {k} {l}", Multi = [multiplicity] });
                    if (listPlane.Count == maxNum) cutLen = len;
                }
            }
            if (listPlane.Count >= maxNum || gEnum >= gMax) break;
            gEnum = Math.Min(gMax, gEnum * 1.5); // まだ足りない: 半径を広げて数え直す
        }

        listPlane.Sort();

        if (excludeSameDistance)//全くおなじ結晶面面間隔をもつもの(511と333とか)を排除する
        {
            int i = 0;
            while (i < listPlane.Count - 1)
            {
                if (listPlane[i].d == listPlane[i + 1].d)
                    listPlane.RemoveAt(i + 1);
                else
                    i++;
            }
        }

        if (combineAdjacentPeak)//d値の近いピークを結合する
        {
            //260605Cl Angle/EnergyXray/d の3ブロック(ほぼ同一・各約25行)を、横軸メトリックの delegate と inclusive(<=)フラグで1ループに統合。
            // 変更前の3ブロックは git 履歴(commit 2b6a29d4)参照。メトリック式は旧と同式・同順、最小ペア選択のタイブレーク(先勝ち)、
            // 終了条件(Angle/EnergyXray は < 、d は <=)、merge後に再sortしない点まで保存。メトリックは旧の2回計算を1回に。
            Func<double, double>? metric = null;
            bool inclusive = false;//d のみ minDif <= threshold (Angle/EnergyXray は minDif < threshold)
            if (horizontalAxis == HorizontalAxis.Angle && horizontalThreshold > 0 && horizontalParameter > 0)
                metric = d => Math.Asin(horizontalParameter / d / 2.0) * 2;
            else if (horizontalAxis == HorizontalAxis.EnergyXray && horizontalThreshold > 0 && horizontalParameter > 0)
                metric = d => UniversalConstants.Convert.DspacingToXrayEnergy(d, horizontalParameter);
            else if (horizontalAxis == HorizontalAxis.d && horizontalThreshold >= 0)
            {
                metric = d => d;
                inclusive = true;
            }

            if (metric != null)
            {
                // 261111Cl 変更: 1 組結合するたびに全隣接対の metric (Asin など) を計算し直していたのを、各面の metric と隣接対の差を配列に 1 回だけ計算し、
                // 結合した所 (結合後の面とその両隣の差) だけ更新する。差の式は旧と同じ Math.Abs(metric(d_i) - metric(d_{i+1})) なので値はビット一致。
                // 最小の差の対は旧と同じく「minDif > dif」で先頭から探す (同じ差なら最初の対)。旧のループは下の #region にコメントで残す
                var metricValues = new List<double>(listPlane.Count);
                foreach (var p in listPlane)
                    metricValues.Add(metric(p.d));
                var difs = new List<double>(Math.Max(listPlane.Count - 1, 0));
                for (int i = 0; i < listPlane.Count - 1; i++)
                    difs.Add(Math.Abs(metricValues[i] - metricValues[i + 1]));

                double minDif;
                do
                {
                    minDif = double.PositiveInfinity;
                    int k = 0;
                    for (int i = 0; i < difs.Count; i++)
                    {
                        var dif = difs[i];
                        if (minDif > dif)
                        {
                            minDif = dif;
                            k = i;
                        }
                    }
                    if (inclusive ? minDif <= horizontalThreshold : minDif < horizontalThreshold)
                    {
                        listPlane[k].d = (listPlane[k].d + listPlane[k + 1].d) / 2.0;
                        listPlane[k].strHKL += " + " + listPlane[k + 1].strHKL;
                        int[] multiplisity = new int[listPlane[k].Multi.Length + listPlane[k + 1].Multi.Length];
                        listPlane[k].Multi.CopyTo(multiplisity, 0);
                        listPlane[k + 1].Multi.CopyTo(multiplisity, listPlane[k].Multi.Length);
                        listPlane[k].Multi = multiplisity;

                        listPlane.RemoveAt(k + 1);

                        // 結合した所だけ更新: 面 k の metric を計算し直し、面 k+1 を除く。差は (k, k+1) の対を除き、(k-1, k) と (k, k+1) を計算し直す
                        metricValues[k] = metric(listPlane[k].d);
                        metricValues.RemoveAt(k + 1);
                        difs.RemoveAt(k);
                        if (k < difs.Count)
                            difs[k] = Math.Abs(metricValues[k] - metricValues[k + 1]);
                        if (k > 0)
                            difs[k - 1] = Math.Abs(metricValues[k - 1] - metricValues[k]);
                    }
                } while (inclusive ? minDif <= horizontalThreshold : minDif < horizontalThreshold);

                #region 261111Cl 変更前
                //double minDif;
                //do
                //{
                //    minDif = double.PositiveInfinity;
                //    int k = 0;
                //    for (int i = 0; i < listPlane.Count - 1; i++)
                //    {
                //        var dif = Math.Abs(metric(listPlane[i].d) - metric(listPlane[i + 1].d));
                //        if (minDif > dif)
                //        {
                //            minDif = dif;
                //            k = i;
                //        }
                //    }
                //    if (inclusive ? minDif <= horizontalThreshold : minDif < horizontalThreshold)
                //    {
                //        listPlane[k].d = (listPlane[k].d + listPlane[k + 1].d) / 2.0;
                //        listPlane[k].strHKL += " + " + listPlane[k + 1].strHKL;
                //        int[] multiplisity = new int[listPlane[k].Multi.Length + listPlane[k + 1].Multi.Length];
                //        listPlane[k].Multi.CopyTo(multiplisity, 0);
                //        listPlane[k + 1].Multi.CopyTo(multiplisity, listPlane[k].Multi.Length);
                //        listPlane[k].Multi = multiplisity;
                //
                //        listPlane.RemoveAt(k + 1);
                //    }
                //} while (inclusive ? minDif <= horizontalThreshold : minDif < horizontalThreshold);
                #endregion
            }
        }

        for (int n = 0; n < listPlane.Count; n++)
        {
            listPlane[n].F2[0] = -1;
            listPlane[n].IsFittingChecked = false;
            listPlane[n].IsFittingSelected = false;
            listPlane[n].num = n;
            listPlane[n].SerchRange = 0.10;
            listPlane[n].SerchOption = listPlane[n].peakFunction.Option = PeakFunctionForm.PseudoVoigt;
            listPlane[n].Intensity = -1;
        }

        //if (Plane != null) // 261124Cl 変更前: 新旧の一覧を行の番号だけで対応づけていたので、先頭の反射が 1 つ外れると、探索幅・観測強度・フィット結果が
        //    for (int n = 0; n < Plane.Count && n < listPlane.Count; n++) //  1 つずつ別の反射へ移った (PDIndexer の査読 C-06 = ReciPro の査読 C1-08)
        //    {
        //        listPlane[n].SerchRange = Plane[n].SerchRange;
        //        listPlane[n].FWHM = Plane[n].FWHM;
        //        listPlane[n].SerchOption = Plane[n].SerchOption;
        //        listPlane[n].IsFittingChecked = Plane[n].IsFittingChecked;
        //        listPlane[n].simpleParameter = Plane[n].simpleParameter;
        //        listPlane[n].peakFunction = Plane[n].peakFunction;
        //        listPlane[n].Intensity = Plane[n].Intensity;
        //        listPlane[n].observedIntensity = Plane[n].observedIntensity;
        //    }
        // 261124Cl 変更: 指数の文字列 (結合した反射は構成するすべての指数を含む) が完全に一致する反射だけに引き継ぐ。
        //  結合・分離で構成が変わった反射は、新しい反射として既定の設定から始める (作者の決定は codex2 の推す最小修正どおり)
        if (Plane != null)
        {
            var old = new Dictionary<string, Plane>();
            foreach (var p in Plane)
                if (p.strHKL != null) old.TryAdd(p.strHKL, p);
            foreach (var q in listPlane)
                if (q.strHKL != null && old.TryGetValue(q.strHKL, out var p))
                {
                    q.SerchRange = p.SerchRange;
                    q.FWHM = p.FWHM;
                    q.SerchOption = p.SerchOption;
                    q.IsFittingChecked = p.IsFittingChecked;
                    q.simpleParameter = p.simpleParameter;
                    q.peakFunction = p.peakFunction;
                    q.Intensity = p.Intensity;
                    q.observedIntensity = p.observedIntensity;
                }
        }
        Plane = listPlane;
    }
    #endregion 面ベクトルの計算

    #region Plane[]のd値を計算する。計算する面の範囲は変えない
    public void SetPlanes()
    {
        for (int i = 0; i < Plane.Count; i++)
            Plane[i].d = GetLengthPlane(Plane[i].h, Plane[i].k, Plane[i].l);
    }

    #endregion

    #region 逆格子ベクトルの計算

    /// <summary>h, k, l の指数をIntひとつに変換する。(hkl) & h>0 あるいは (0kl) & k > 0 あるいは (00l) & l > 0 の指数しか取り扱わないことに注意</summary>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <returns></returns>
    static int composeKey(in int h, in int k, in int l) => ((h > 0) || (h == 0 && k > 0) || (h == 0 && k == 0 && l > 0)) ? ((h + 255) << 20) + ((k + 255) << 10) + l + 255 : -1;
    static (int h, int k, int l) decomposeKey(in int key) => (((key << 2) >> 22) - 255, ((key << 12) >> 22) - 255, ((key << 22) >> 22) - 255);

    private readonly Lock lockObj = new();


    /// <summary>dMin以上の逆格子ベクトルを計算し、wavesorceに従って、構造因子を計算</summary>
    /// <param name="dMin"></param>
    /// <param name="wavesource"></param>
    public void SetVectorOfG(double dMin, WaveSource wavesource, int maxNum = 25000, double xrayEnergyKeV = double.NaN, bool anomalousDispersion = true)  => SetVectorOfG(dMin, double.PositiveInfinity, wavesource, maxNum, xrayEnergyKeV, anomalousDispersion);//260606Cl xrayEnergyKeV 追加 / anomalousDispersion 追加(既定ON=正しい物理。false で従来動作)

    /// <summary>dMin以上、dMax以下の範囲で逆格子ベクトルを計算し、wavesorceに従って、構造因子を計算</summary>
    /// <param name="dMin"></param>
    /// <param name="dMax"></param>
    /// <param name="wavesource"></param>
    public void SetVectorOfG(double dMin, double dMax, WaveSource wavesource, int maxNum = 25000, double xrayEnergyKeV = double.NaN, bool anomalousDispersion = true)//260606Cl xrayEnergyKeV 追加(X線異常分散用) / anomalousDispersion 追加(既定ON。false で従来=分散なし)
    {
        if (double.IsNaN(dMin)) return;

        if (A_Star == null) SetAxis();

        double aX = A_Star.X, aY = A_Star.Y, aZ = A_Star.Z;
        double bX = B_Star!.X, bY = B_Star.Y, bZ = B_Star.Z;
        double cX = C_Star!.X, cY = C_Star.Y, cZ = C_Star.Z;

        double gMax = 1 / dMin, gMax2 = gMax * gMax;

        //#region directionを初期化
        ////var directions = new[] { (1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1) }.ToFrozenSet();//(-1, 0, 0)は除いておく // 261111Cl 変更前
        //var directions = directionsWithoutMinusH; //(-1, 0, 0)は除いておく // 261111Cl 変更: static readonly 配列 (同じ 5 方向・同じ順)
        //#endregion

        ////260605Cl 小さな LINQ 割り当てを避け、各方向を直接走査して最大シフトを求める(SetPlanes と同形・shift値は bit 一致)
        //var shift = 0.0;
        //foreach (var dir in directions)
        //{
            //var candidate = (MatrixInverse * dir).Length;
            //if (candidate > shift)
                //shift = candidate;
        //}

        //var zeroKey = (255 << 20) + (255 << 10) + 255;
        ////var gHash = new HashSet<int>((int)(maxNum * 1.5)) { zeroKey }; // 261111Cl 変更前
        ////var gList = new List<(int key, double x, double y, double z, double len)>((int)(maxNum * 1.5)) { (zeroKey, 0, 0, 0, 0) }; // 261111Cl 変更前
        //// 261111Cl 変更: 容量を半球内の逆格子点数 ≈ 4π/3·r³·Volume/2 から見積もる (従来値 37500 が上限。LOH を避ける)。gHash は半径 gMax + shift、gList は半径 gMax の半球に収まる。
        //// gList が途中で伸びても、走査中の outer (旧配列の Span) の値は変わらないので結果は同じ
        //var gHash = new HashSet<int>(EstimateCapacity(2.0 / 3.0 * Math.PI * Math.Pow(gMax + shift, 3) * Volume, maxNum * 1.5)) { zeroKey };
        //var gList = new List<(int key, double x, double y, double z, double len)>(EstimateCapacity(2.0 / 3.0 * Math.PI * Math.Pow(gMax, 3) * Volume, maxNum * 1.5)) { (zeroKey, 0, 0, 0, 0) };
        //int start = 0, end = 1;
        //var outer = CollectionsMarshal.AsSpan(gList)[start..end];
        //while (gList.Count < maxNum && outer.Length > 0)
        //{
            //foreach (var (key1, _, _, _, _) in outer)
            //{
                //var (h1, k1, l1) = decomposeKey(key1);
                //foreach (var (h2, k2, l2) in directions)
                //{
                    //int h = h1 + h2, k = k1 + k2, l = l1 + l2, key2 = composeKey(h, k, l);
                    //if (key2 > 0 && gHash.Add(key2))
                    //{
                        //double x = h * aX + k * bX + l * cX, y = h * aY + k * bY + l * cY, z = h * aZ + k * bZ + l * cZ, len2 = x * x + y * y + z * z;
                        //if (len2 < gMax2)
                            //gList.Add((key2, x, y, z, Math.Sqrt(len2)));
                    //}
                //}
            //}
            //start += end;
            //outer = CollectionsMarshal.AsSpan(gList)[start..];
            //outer.Sort((e1, e2) => e1.len.CompareTo(e2.len));
            //for (end = 0; end < outer.Length && outer[end].len < outer[0].len + shift * 2; end++)
                //;
            //outer = outer[..end];
        //}
        //gList.RemoveAt(0);// 000スポットを削除
        // 261124Cl 変更 (codex2 査読 C1-03・C1-11、作者の決定 2026-11-24 = 二次式で範囲を解く): 上の幅優先の探索 (コメント) は斜交格子で範囲内の点を落とし、
        //  指数を 10 ビットずつの鍵に詰めていたので |k|, |l| > 255 で別の指数に化けた (k = 257 → −767)。半空間 (h > 0、または h = 0 で k > 0、…) の
        //  球 |G| < gMax の格子点を二次不等式で全部列挙し、指数はそのまま持つ。maxNum に届いたら、その長さの反射までで止める
        double gEnum = Math.Min(gMax, EnumerationRadius(maxNum * 2.0, Volume, true));
        List<(int h, int k, int l, double x, double y, double z, double len)> gList;
        while (true)
        {
            gList = EnumerateReciprocalPoints(aX, aY, aZ, bX, bY, bZ, cX, cY, cZ, A, B, C, gEnum, true);
            if (gList.Count >= maxNum || gEnum >= gMax) break;
            gEnum = Math.Min(gMax, gEnum * 1.5);
        }
        if (gList.Count > maxNum)
        {
            int n = maxNum;
            double cut = gList[n - 1].len * (1 + 1e-12);
            while (n < gList.Count && gList[n].len <= cut) n++;
            gList.RemoveRange(n, gList.Count - n);
        }
        if (!double.IsInfinity(dMax))
        {
            //var i = gList.FindIndex(g => g.len > 1 / dMax); // 261124Cl 変更前: すべての候補が dMax より長い d を持つと FindIndex が -1 を返し、何も除かれず全件が残っていた (codex2 第 1 回 C1-10)
            //if (i > 0)
            //    gList.RemoveRange(0, i);
            double gMin = 1 / dMax; // 261124Cl 変更: 候補ごとに判定する (並び順にも依存しない)。境界 (len == 1/dMax) は従来どおり除く
            gList.RemoveAll(g => g.len <= gMin);
        }
        VectorOfG = new Vector3D[gList.Count * 2];
        //260605Cl 生成・F計算・最大値reductionを1つの Parallel.For に融合(旧: 生成→F→Max→正規化の最大4走査。旧実装は親 ReciPro リポ (junction時代) の commit 442e0d90)。
        //260606Cl ±両側は常に独立計算: X線異常分散(f'/f'')有効時は F(−G)≠conj(F(+G)) (Bijvoet 差) のため、−側を Conjugate で埋める共役融合は撤廃。
        // Neutron は複素散乱長があり得るため元々両側独立。globalMax>0 ガードで旧 0/0=NaN を回避。
        bool calcF = wavesource != WaveSource.None;
        //260605Cl Neutron散乱因子は s2非依存なので site ごとに1回だけ事前計算し全反射で使い回す(反射ごとの isotope 加重和を回避)
        var neutronFactors = wavesource == WaveSource.Neutron ? Atoms.Select(a => a.GetAtomicScatteringFactorForNeutron()).ToArray() : null;
        //260606Cl X線異常分散 f'/f'' は (Z,energy) のみ依存=全反射でループ不変 → サイトごとに1回だけ事前計算(neutronFactors と同型)。Parallel.For 内の native 呼び(反射数×元素数)を回避。anomalousDispersion=false なら null(=分散なし=従来動作)。
        var xrayDispFactors = IsXrayDispersionActive(wavesource, xrayEnergyKeV, anomalousDispersion)
            ? Atoms.Select(a => (fp: Xraylib.Fprime(a.AtomicNumber, xrayEnergyKeV), fpp: Xraylib.Fdoubleprime(a.AtomicNumber, xrayEnergyKeV))).ToArray() : null;
        double globalMax = 0;
        var maxLock = new Lock();
        Parallel.For(0, gList.Count,
            () => 0.0,
            (i, _, localMax) =>
            {
                //var (key, x, y, z, glen) = gList[i]; // 261124Cl 変更前
                //var (h, k, l) = decomposeKey(key);
                var (h, k, l, x, y, z, glen) = gList[i]; // 261124Cl 変更: 指数をそのまま持つ
                var rule = Symmetry.GetFirstExtinctionRule(h, k, l);
                var plus = new Vector3D(x, y, z, false) { Index = (h, k, l), d = 1 / glen, ExtinctionRule = rule, Text = $"{h} {k} {l}" };
                var minus = new Vector3D(-x, -y, -z, false) { Index = (-h, -k, -l), d = 1 / glen, ExtinctionRule = rule, Text = $"{-h} {-k} {-l}" };
                if (calcF && rule is null)//禁制でない反射のみ構造因子を計算(禁制は F=0, RawIntensity=0 のまま)
                {
                    var f = GetStructureFactor(wavesource, Atoms, (h, k, l), plus.Length2 / 4.0, neutronFactors, xrayEnergyKeV, xrayDispFactors, anomalousDispersion);
                    plus.F = f;
                    plus.RawIntensity = f.MagnitudeSquared();
                    var fm = GetStructureFactor(wavesource, Atoms, (-h, -k, -l), minus.Length2 / 4.0, neutronFactors, xrayEnergyKeV, xrayDispFactors, anomalousDispersion);//260606Cl −側も独立計算(±共役撤廃)
                    minus.F = fm;
                    minus.RawIntensity = fm.MagnitudeSquared();
                    if (plus.RawIntensity > localMax) localMax = plus.RawIntensity;
                    if (minus.RawIntensity > localMax) localMax = minus.RawIntensity;
                }
                VectorOfG[i * 2] = plus;
                VectorOfG[i * 2 + 1] = minus;
                return localMax;
            },
            localMax => { lock (maxLock) { if (localMax > globalMax) globalMax = localMax; } });

        if (calcF && globalMax > 0)//全0(全禁制/全ゼロF)なら正規化スキップ → 旧 0/0=NaN を回避(RelativeIntensity は既定1のまま)
            Parallel.ForEach(VectorOfG, _g => _g.RelativeIntensity = _g.RawIntensity / globalMax);
        VectorOfG_P = VectorOfG.AsParallel();
    }

    #endregion

    #region 菊池線逆格子ベクトルの計算

    //d_limit以上の範囲で菊池線逆格子ベクトルを計算
    public void SetVectorOfG_KikuchiLine(double d_limit, WaveSource wavesource)
    {
        if (A_Star == null) SetAxis();
        // 261111Cl 追加: d_limit が 0 以下・NaN のときは空にして返す。.NET 9 以降は double → int の変換が飽和するので、0 のとき A / 0 = ∞ が
        // int.MaxValue になり下のループが終わらなかった (.NET 8 までは int.MinValue になって 1 回も回らず、空のまま返っていた。その挙動と同じ)
        //if (!(d_limit > 0))// 261112Cl 変更前
        // 261112Cl 変更: d_limit が極小の正の値 (1e-300 など) でも A / d_limit が int の範囲を超えて飽和し、ループが事実上終わらなかった。
        //  .NET 8 までは範囲外の変換が int.MinValue になって空のまま返っていたので、それと同じに空にする
        if (!(d_limit > 0) || !(A / d_limit < int.MaxValue && B / d_limit < int.MaxValue && C / d_limit < int.MaxValue))
        {
            VectorOfG_KikuchiLine = [];
            return;
        }
        int hMax = (int)(A / d_limit);
        int kMax = (int)(B / d_limit);
        int lMax = (int)(C / d_limit);
        VectorOfG_KikuchiLine = [];
        for (int h = 0; h <= hMax; h++)
            for (int k = h == 0 ? 0 : -kMax; k <= kMax; k++)
                for (int l = (h == 0 && k == 0) ? 1 : -lMax; l <= lMax; l++)
                {
                    var temp = (h * A_Star + k * B_Star! + l * C_Star!).ToVector3D();
                    if ((temp.d = temp.Length) < 1 / d_limit)
                    {
                        temp.d = 1 / temp.Length;
                        temp.Text = $"{h} {k} {l}";
                        temp.Index = (h, k, l);
                        temp.ExtinctionRule = Symmetry.GetFirstExtinctionRule(h, k, l);//260605Cl 旧: temp.Extinction = Symmetry.CheckExtinctionRule(h, k, l)

                        VectorOfG_KikuchiLine.Add(temp);
                    }
                }
        if (VectorOfG_KikuchiLine.Count == 0)
            return;


        Parallel.ForEach(VectorOfG_KikuchiLine, _g =>
        {
            _g.F = _g.ExtinctionRule is null ? GetStructureFactor(wavesource, Atoms, _g.Index, _g.Length2 / 4.0) : 0;//260605Cl 旧: _g.Extinction.Length == 0
            _g.RawIntensity = _g.F.MagnitudeSquared();
        });

        var maxIntensity = VectorOfG_KikuchiLine.Max(v => v.RawIntensity);
        //Parallel.ForEach(VectorOfG_KikuchiLine, _g => _g.RelativeIntensity = _g.RawIntensity / maxIntensity); // 261124Cl 変更前: 全反射の強度が 0 だと 0/0 で NaN (codex2 第 1 回 C1-27)
        Parallel.ForEach(VectorOfG_KikuchiLine, _g => _g.RelativeIntensity = maxIntensity > 0 ? _g.RawIntensity / maxIntensity : 0); // 261124Cl

        VectorOfG_KikuchiLine.Sort((g1, g2) => g1.RelativeIntensity.CompareTo(g2.RelativeIntensity));
    }

    #endregion

    #region 261201Cl 追加 (cdb4): 粉末回折線の位置と強度 (結晶データベースに入れる)
    /// <summary>粉末回折線の符号。d = LineD0 exp(符号/LineKD)、強度 = LineKI^(−符号)</summary>
    public const double LineD0 = 0.05, LineKD = 9000, LineKI = 1.04;

    /// <summary>粉末回折線 (d > 0.08 nm) の位置と X 線の強度を、データベースに入れる符号で返す。線が無ければ (原子が無いなど) null。
    /// <para>強度は m|F|²d²/V² (LP を含まない。異常分散なし)。同じ位置の符号になった線は 1 本にまとめる。ln d の幅 0.35 の帯ごとに強い 12 本まで、最強の 0.002 倍より弱い線は帯の強い 4 本までを残す。
    /// 面の列挙に本数の上限はつけない (既定の 8000 では、COD の標本の 23 % の登録が 0.08 nm に届かず打ち切られた)</para></summary>
    public (ushort[]? D, byte[]? I) GetPowderLines()
    {
        const double dMin = 0.08, band = 0.35;
        if (Atoms == null || Atoms.Length == 0) return (null, null);
        SetPlanes(1000, dMin, true, true, false, true, HorizontalAxis.d, 1e-9, 0.154, int.MaxValue / 4);
        SetPeakIntensity(WaveSource.Xray, WaveColor.FlatWhite, 0.154, null);

        var w = new Dictionary<ushort, double>();
        foreach (var p in Plane)
            if (p.RawIntensity > 0 && double.IsFinite(p.RawIntensity))
            {
                var code = (ushort)Math.Clamp(Math.Round(Math.Log(p.d / LineD0) * LineKD), 0, ushort.MaxValue);
                w[code] = w.GetValueOrDefault(code) + p.RawIntensity;
            }
        if (w.Count == 0) return (null, null);

        var max = w.Values.Max();
        var lines = w.GroupBy(e => (int)Math.Floor(Math.Log(LineD0 * Math.Exp(e.Key / LineKD)) / band))
            .SelectMany(g => g.OrderByDescending(e => e.Value).ThenByDescending(e => e.Key).Take(12).Where((e, i) => e.Value >= 0.002 * max || i < 4 && e.Value > 1e-9 * max))
            .OrderByDescending(e => e.Key).ToArray();
        return ([.. lines.Select(e => e.Key)], [.. lines.Select(e => (byte)Math.Clamp(Math.Round(-Math.Log(e.Value / max) / Math.Log(LineKI)), 0, 255))]);
    }
    #endregion

    #region 261201Cl 廃止 (cdb4): 強度の強い d の一覧 (GetPowderLines に置き替えた)

    ///// <summary>現在の結晶構造で強度が上位最大16位までのものを検索し、返す</summary>
    ///// <param name="waveLength">X線の波長を指定 単位はnm </param>
    ///// <param name="maxNum"> 計算する結晶面の数 </param>
    ///// <param name="maxTwoThetaDeg">261105Cl 追加: 数える反射の 2θ の上限 (度)。2θ → 180° では LP 因子 (1+cos²2θ)/(sin2θ sinθ) が発散するので、
    ///// 上限が無いと実在しない強い反射が上位を占める (2025-12 に作った AMCSD.cdb3 では d ≈ λ/2 の値が上位に並んでいた)</param>
    ///// <returns></returns>
    ////public float[] GetDspacingList(double waveLength, int maxNum = 512, int bestNum = 16) // 261105Cl 変更前
    //public float[] GetDspacingList(double waveLength, int maxNum = 512, int bestNum = 16, double maxTwoThetaDeg = 150)
    //{
    //    var gMax = 2 * Math.Sin(maxTwoThetaDeg / 360 * Math.PI) / waveLength; // 261105Cl 追加: 2θ の上限に当たる |g|
    //    double aX = A_Star.X, aY = A_Star.Y, aZ = A_Star.Z, bX = B_Star.X, bY = B_Star.Y, bZ = B_Star.Z, cX = C_Star.X, cY = C_Star.Y, cZ = C_Star.Z;
    //    var outer = new List<(int H, int K, int L, double gLen)>() { (0, 0, 0, 0) };
    //    var whole = new HashSet<(int H, int K, int L)>() { (0, 0, 0) }; 
    //    var min = 0.0;
    //    var list = new List<(double D, double intensity)>(maxNum * 2);

    //    //260605Cl 小さな LINQ 割り当てを避け、各方向を直接走査して最大シフトを求める(SetPlanes と同形・shift値は bit 一致)
    //    var shift = 0.0;
    //    foreach (var dir in directions)
    //    {
    //        var candidate = (MatrixInverse * dir).Length;
    //        if (candidate > shift)
    //            shift = candidate;
    //    }

    //    //while (list.Count < maxNum) // 261105Cl 変更前
    //    while (list.Count < maxNum && outer[0].gLen <= gMax) // 261105Cl 変更: 2θ の上限より外の面しか残っていなければ止める (小さい格子では maxNum に届かない)
    //    {
    //        min = outer[0].gLen + shift;
    //        var end = outer.FindLastIndex(o => o.gLen - min < 0) + 1;
    //        foreach (var (h1, k1, l1, _) in CollectionsMarshal.AsSpan(outer)[..end])
    //            foreach (var (h2, k2, l2) in directions)
    //            {
    //                int h = h1 + h2, k = k1 + k2, l = l1 + l2;
    //                if (whole.Add((h, k, l)))
    //                {
    //                    double x = h * aX + k * bX + l * cX, y = h * aY + k * bY + l * cY, z = h * aZ + k * bZ + l * cZ;
    //                    double gLen2 = x * x + y * y + z * z, gLen = Math.Sqrt(gLen2);
    //                    outer.Add((h, k, l, gLen));

    //                    //if (SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out var indices)) // 261105Cl 変更前
    //                    // 261105Cl 変更: 粉末の X 線では h と −h の強度が等しい (Friedel 則) ので、対称心を足した群 (Laue 群) で同じ面とみなす
    //                    // (多重度もその群で数える)。以前は非中心対称の結晶で同じ d が 2 回ずつ並んでいた。2θ の上限より外は数えない
    //                    //if (gLen <= gMax && SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out var indices, addInversion: true)) // 261111Cl 変更前
    //                    if (gLen <= gMax && SymmetryStatic.IsRootPlane((h, k, l), Symmetry, out int multiplicity, addInversion: true)) // 261111Cl 変更: 等価面の配列を作らない版
    //                        if (!Symmetry.HasExtinction(h, k, l))//260605Cl 旧: Symmetry.CheckExtinctionRule(h, k, l).Length == 0
    //                        {
    //                            double sinTheta = waveLength / 2 * gLen, twoTheta = 2 * Math.Asin(sinTheta), cosTwoTheta = 1 - 2 * sinTheta * sinTheta, sinTwoTheta = Math.Sin(twoTheta);
    //                            var F2 = GetStructureFactor(WaveSource.Xray, Atoms, (h, k, l), gLen2 / 4.0).MagnitudeSquared();
    //                            //var intensity = F2 * indices.Length  * (1 + cosTwoTheta * cosTwoTheta) / sinTwoTheta / sinTheta;  // 261111Cl 変更前
    //                            var intensity = F2 * multiplicity * (1 + cosTwoTheta * cosTwoTheta) / sinTwoTheta / sinTheta; // 261111Cl
    //                            list.Add((1 / gLen, intensity));
    //                        }
    //                }
    //            }
    //        outer.RemoveRange(0, end);
    //        outer.Sort((e1, e2) => e1.gLen.CompareTo(e2.gLen));
    //    }

    //    // 261105Cl 追加: 数学的に同じ d (立方晶の 333 と 511 のように、等価でない面の d が一致する場合) は 1 つにまとめ、強度を足す
    //    // (粉末のピークとしては 1 本)。以前は同じ d が上位に 2 回以上並んでいた。相対差 1e-6 未満を同じ d とする: 格子定数は有効数字 6〜8 桁で
    //    // 与えられるので、理想構造 (AMCSD の Pyroxene-ideal など) の数学的に同じ d も 1e-8〜1e-7 ずれる。この差はどの回折計でも分けられない
    //    list.Sort((e1, e2) => e1.D.CompareTo(e2.D));
    //    var merged = new List<(double D, double intensity)>(list.Count);
    //    foreach (var e in list)
    //    {
    //        if (merged.Count > 0 && Math.Abs(e.D - merged[^1].D) < 1e-6 * e.D)
    //            merged[^1] = (merged[^1].D, merged[^1].intensity + e.intensity);
    //        else
    //            merged.Add(e);
    //    }
    //    list = merged;

    //    //強度の順にソート
    //    list.Sort((e1, e2) => e2.intensity.CompareTo(e1.intensity));
    //    return [.. list[..Math.Min(list.Count, bestNum)].Select(e => (float)e.D)];
    //}
    #endregion

    #region 261129Cl 追加 (コード 8、codex2 第 13 回の B): 構造の編集の完了を、この結晶を使う全部の BetheMethod へ知らせる
    /// <summary>この結晶の参照を持つ BetheMethod (遅延生成の <see cref="Bethe"/> も、公開の new BetheMethod(crystal) も) を弱参照で覚える表。
    /// 結晶の参照の同一性で引く (Clone・同じ値の別の結晶は別)。BetheMethod も結晶も、これのせいで生き残らない</summary>
    static readonly System.Runtime.CompilerServices.ConditionalWeakTable<Crystal, List<WeakReference<BetheMethod>>> s_solvers = new();

    /// <summary>構造の版の番号。<see cref="NotifyStructureChanged"/> のたびに 1 つ進む。同じ結晶の参照のまま原子・B・格子を書き換えたことを、
    /// 画面の計算結果の鍵 (例 CBED の CompletedMatchesCurrent) が見分けるために使う</summary>
    [XmlIgnore]
    public long StructureVersion => Interlocked.Read(ref structureVersion);
    private long structureVersion;

    /// <summary>BetheMethod のコンストラクタが呼ぶ (結晶の参照を持つ解を覚える)</summary>
    internal void RegisterSolver(BetheMethod solver)
    {
        var list = s_solvers.GetValue(this, _ => []);
        lock (list)
        {
            list.RemoveAll(w => !w.TryGetTarget(out _));
            list.Add(new WeakReference<BetheMethod>(solver));
        }
    }

    /// <summary>構造 (原子・占有率・B・格子・空間群・イオン) の編集を完了したことを知らせ、この結晶を使う全部の BetheMethod の
    /// U のキャッシュと SAED/PED の固有解の再利用の条件を捨てる (<see cref="BetheMethod.ClearUCache"/>)。保証するのは、この後に始めた計算。
    /// 既知の編集の入口 (AddAtoms・DeleteAtoms・RandomizeAllAtomicPositionKeepingWykoff・ReCoordinateAtom・SetAxis・RevertInitialCellConstants) は自分で呼ぶ。
    /// 外のコードが原子 (Atoms の X/Y/Z・Occ・Dsf・SubNumberElectron など) を直接書き換えたときは、等価位置などを整えた後に呼ぶこと。
    /// 登録の無い結晶ではすぐに戻る (使っていない結晶の編集は安い)</summary>
    public void NotifyStructureChanged()
    {
        Interlocked.Increment(ref structureVersion); // 解の登録が無くても進める (画面の結果の鍵が使う)
        if (!s_solvers.TryGetValue(this, out var list)) return;
        BetheMethod[] alive;
        lock (list)
        {
            list.RemoveAll(w => !w.TryGetTarget(out _));
            alive = [.. list.Select(w => w.TryGetTarget(out var b) ? b : null!).Where(b => b != null)];
        }
        foreach (var b in alive) b.ClearUCache();
    }
    #endregion

    /// <summary>261220Cl 追加: 熱振動のない静止格子か (占有率が 0 でなく、有効な原子変位パラメータ <see cref="DiffuseScatteringFactor.BisoEffective"/> を持つ席が 1 つも無い)。
    /// 動力学の計算では熱散漫散乱 (TDS) が 0 になる。画面の案内・MCP の注記・<see cref="RunConditions"/> で共通の判定</summary>
    public bool IsStaticLattice => !Atoms.Any(a => a.Occ != 0 && (a.Dsf?.BisoEffective ?? 0) > 0);

    /// <summary>261225Cl 追加 (作者の決定 12-25): 0.5 Å 以内に重なる原子の占有率の和が 1 を超える、実在しない席の一覧。違う元素の席が重なるもの ("Zr1 (Zr 1) + Si1 (Si 1)") と、
    /// 同じ席の等価な原子どうしが近すぎるもの ("O4 (O 1) × 2") の両方。計算はできるが、その位置の散乱は 2 個分以上になる。画面の確認・MCP の注記・<see cref="RunConditions"/> で共通の判定。
    /// <para>混晶や分かれた席 (和が 1 以下) は入らない。水や OH を O と同じ座標の H で表す記録があり、散乱も弱いので、H は数えない</para></summary>
    /// <param name="limit">占有率の和の上限 (丸めや分析値の端数の分だけ 1 より大きくしてある)</param>
    public string[] GetOverfilledSites(double limit = 1.1)
    {
        if (A_Star == null || B_Star == null || C_Star == null || A_Axis == null || B_Axis == null || C_Axis == null) SetAxis();
        const double near = 0.05; // nm
        double nx = near * A_Star.Length, ny = near * B_Star.Length, nz = near * C_Star.Length; // 座標の差がこれを超えたら、near より遠い (距離を計算しないで済ませる)
        var sites = Atoms.Where(a => a.AtomicNumber != 1 && a.Occ > 0 && a.Atom is { Length: > 0 }).ToArray();
        var found = new List<string>();
        foreach (var site in sites)
        {
            var p = site.Atom[0]; // 席の中の原子は等価なので、先頭の 1 個のまわりだけ見ればよい
            double sum = 0;
            var here = new List<string>();
            foreach (var other in sites)
            {
                int count = 0;
                foreach (var q in other.Atom)
                {
                    double x = q.X - p.X, y = q.Y - p.Y, z = q.Z - p.Z; // 近い組だけを探すので、端数を丸めた 1 つの像で足りる
                    if (Math.Abs(x -= Math.Round(x)) <= nx && Math.Abs(y -= Math.Round(y)) <= ny && Math.Abs(z -= Math.Round(z)) <= nz && (x * A_Axis + y * B_Axis + z * C_Axis).Length < near) count++;
                }
                if (count == 0) continue;
                sum += count * other.Occ;
                here.Add(FormattableString.Invariant($"{(string.IsNullOrWhiteSpace(other.Label) ? AtomStatic.AtomicName(other.AtomicNumber) : other.Label.Trim())} ({AtomStatic.AtomicName(other.AtomicNumber)} {other.Occ:0.###}){(count > 1 ? $" × {count}" : "")}"));
            }
            var text = string.Join(" + ", here);
            if (sum > limit && !found.Contains(text)) found.Add(text);
        }
        return [.. found];
    }

    /// <summary>261212Cl 追加 (作者の決定 12-09 Q3): B が未設定の席 (<see cref="DiffuseScatteringFactor.IsMissing"/>) に等方の 0.5 Å²
    /// (<see cref="DiffuseScatteringFactor.DefaultBisoNm2"/>) を入れ、補った席の記録を返す (無ければ "")。例 "B = 0.5 Å² assumed at 2 of 3 atom sites: Si1, O1"。
    /// 菊池と EBSD は**計算用の写し**に対して呼び、元の結晶は変えない。元の結晶に対して呼ぶのは、利用者が明示に選んだときだけ</summary>
    public string FillMissingB()
    {
        var filled = new List<string?>();
        foreach (var a in Atoms)
        {
            if (!DiffuseScatteringFactor.IsMissing(a.Dsf)) continue;
            a.Dsf ??= new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0, 0, new double[6], new double[6], CellValue);
            a.Dsf.UseIso = true; // 型 (U・B) と誤差は残す
            a.Dsf.Iso = a.Dsf.OriginalType == DiffuseScatteringFactor.Type.B ? DiffuseScatteringFactor.DefaultBisoNm2 : DiffuseScatteringFactor.DefaultBisoNm2 / (8 * Math.PI * Math.PI);
            filled.Add(string.IsNullOrWhiteSpace(a.Label) ? a.ElementName : a.Label.Trim());
        }
        if (filled.Count == 0) return "";
        NotifyStructureChanged();
        return FormattableString.Invariant($"B = {DiffuseScatteringFactor.DefaultBisoNm2 * 100:g3} Å² assumed at {filled.Count} of {Atoms.Length} atom sites: {string.Join(", ", filled)}");
    }

    #region 原子の追加/削除

    //引数の原子を加える

    public bool AddAtoms(Atoms atoms, bool RenewFormulaAndDensity = true)
    {
        if (Atoms.Length > 0)
        {
            Atoms[] temp = new Atoms[Atoms.Length + 1];
            Array.Copy(Atoms, temp, Atoms.Length);
            temp[Atoms.Length] = atoms;
            temp[Atoms.Length].ID = Atoms[^1].ID + 1;
            Atoms = temp;
            if (RenewFormulaAndDensity)
                GetFormulaAndDensity();
            NotifyStructureChanged(); // 261129Cl 追加 (コード 8)
            return true;
        }
        else
        {
            Atoms = new Atoms[1];
            Atoms[0] = atoms;
            if (RenewFormulaAndDensity)
                GetFormulaAndDensity();
            NotifyStructureChanged(); // 261129Cl 追加 (コード 8)
            return true;
        }
    }

    public bool AddAtoms(string label, int atomicNumber, int subXray, int subElectron, double[]? isotope, double x, double y, double z, double occ, DiffuseScatteringFactor dsf)
    {
        return AddAtoms(label, atomicNumber, subXray, subElectron, isotope, x, y, z, occ, dsf, true);
    }

    //引数の原子を加える
    public bool AddAtoms(string label, int atomicNumber, int subXray, int subElectron, double[]? isotope, double x, double y, double z, double occ, DiffuseScatteringFactor dsf, bool RenewFormulaAndDensity)
    {
        Atoms atoms = new(label, atomicNumber, subXray, subElectron, isotope, SymmetrySeriesNumber, new Vector3D(x, y, z), occ, dsf);
        return AddAtoms(atoms, RenewFormulaAndDensity);
    }

    //引数の原子を削除する
    public bool DeleteAtoms(Atoms atoms)
    {
        for (int i = 0; i < Atoms.Length; i++)
        {
            if (Atoms[i].ID == atoms.ID)
            {
                var temp = new Atoms[Atoms.Length - 1];
                Array.Copy(Atoms, 0, temp, 0, i);
                Array.Copy(Atoms, i + 1, temp, i, temp.Length - i);
                Atoms = temp;//260605Cl Atoms = temp が欠落しており削除が無反映だったバグを修正
                AtomsP = Atoms.AsParallel();//260605Cl 公開フィールドの一貫性維持のため更新
                GetFormulaAndDensity();
                NotifyStructureChanged(); // 261129Cl 追加 (コード 8)
                return true;
            }
        }
        return false;
    }

    /// <summary>ワイコフ位置を保ったまま、原子位置を乱数的に変化させる</summary>
    /// <param name="seed"></param>
    public void RandomizeAllAtomicPositionKeepingWykoff(Random r)
    {
        for (int i = 0; i < Atoms.Length; i++)
            Atoms[i].RandomizeKeepingWykoff(r);
        NotifyStructureChanged(); // 261129Cl 追加 (コード 8): 全サイトを動かし終えた
    }

    /// <summary>原子の位置を再調整して、もっとも原点位置に近い原子をAtoms[i]=0に入れる</summary>
    public void ReCoordinateAtom()
    {
        for (int i = 0; i < Atoms.Length; i++)
        {
            double minR = double.PositiveInfinity;
            double r;
            int k = -1;
            for (int j = 0; j < Atoms[i].Atom.Length; j++)
                if ((r = Atoms[i].Atom[j].Length2) < minR)
                {
                    minR = r;
                    k = j;
                }
            if (k >= 0)
            {
                Atoms[i].X = Atoms[i].Atom[k].X;
                Atoms[i].Y = Atoms[i].Atom[k].Y;
                Atoms[i].Z = Atoms[i].Atom[k].Z;
            }
        }
        NotifyStructureChanged(); // 261129Cl 追加 (コード 8): 代表の座標を替え終えた
    }


    #endregion

    #region 構造因子の計算

    [NonSerialized]
    [XmlIgnore]
    private const double TwoPi = 2 * Math.PI;

    private static void AddStructureFactorContribution(ref double realSum, ref double imagSum, Complex amplitude, double phase)
    {
        var (sinPhase, cosPhase) = Math.SinCos(TwoPi * phase);
        realSum += amplitude.Real * cosPhase + amplitude.Imaginary * sinPhase;
        imagSum += amplitude.Imaginary * cosPhase - amplitude.Real * sinPhase;
    }

    //260605Cl 実数振幅(Xray/Electron は散乱因子が実数)用。amplitude.Imaginary==0 のとき上の複素版から虚部乗算を省いたもの。
    // 値は厳密同一(x + 0.0*y == x、a + (-b) == a - b は IEEE で厳密)。内側ホットループ(Multiplicity×サイト×反射)の乗算を削減。
    private static void AddStructureFactorContributionReal(ref double realSum, ref double imagSum, double amplitude, double phase)
    {
        var (sinPhase, cosPhase) = Math.SinCos(TwoPi * phase);
        realSum += amplitude * cosPhase;
        imagSum -= amplitude * sinPhase;
    }

    //260606Cl X線異常分散込みの原子散乱因子: f = f0 + 0.1·Occ·(f' − i·f'')。電子単位→内部nm系へ ×0.1、f0 と同じ Occ 重み。
    // exp(−2πi g·r) 規約のため f'' は負符号(International Tables の +規約と一致させる、検証済)。f'/f'' が NaN(範囲外/xraylib無効)なら該当項 0。
    private static Complex XrayDispersionFactor(double f0, double occ, double fPrime, double fDoublePrime)
        => new(f0 + (double.IsNaN(fPrime) ? 0 : 0.1 * occ * fPrime), double.IsNaN(fDoublePrime) ? 0 : -0.1 * occ * fDoublePrime);

    //260606Cl X線異常分散(f'/f'')を適用するかの統一判定。SetVectorOfG / SetPeakIntensity / GetStructureFactor(2版)で共有し、correctness-sensitive な条件の二重管理を防ぐ。
    private static bool IsXrayDispersionActive(WaveSource wave, double xrayEnergyKeV, bool anomalousDispersion)
        => anomalousDispersion && wave == WaveSource.Xray && double.IsFinite(xrayEnergyKeV) && xrayEnergyKeV > 0 && Xraylib.Enabled;

    //(h,k,l)の構造散乱因子(熱散漫散乱込み)のF (複素数) を計算する (h, k, lが非整数の場合に対応させたテストコード)
    /// <summary>構造因子を求める s2の単位はnm^-2</summary>
    /// <param name="wave"></param>
    /// <param name="atomsArray"></param>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <param name="s2">単位はnm^-2</param>
    /// <returns></returns>
    public static Complex GetStructureFactor(WaveSource wave, Atoms[] atomsArray, (double h, double k, double l) index, double s2, double xrayEnergyKeV = double.NaN, bool anomalousDispersion = true)//260606Cl xrayEnergyKeV 追加(X線異常分散用, NaN=分散なし) / anomalousDispersion 追加(既定ON。false で従来動作)
    {
        (double h, double k, double l) = index;
        //s2 = (sin(theta)/ramda)^2 = 1 / 4 /d^2
        if (atomsArray.Length == 0)
            return new Complex(0, 0);
        double realSum = 0, imagSum = 0;
        Complex f = 0;
        int atomicNum = -1, subNum = -1;
        double occ = double.NaN;// (260715Ch) 散乱因子は Occ 込みなので、同元素・同イオンでも占有率が違うサイトは再計算する
        bool xrayDisp = IsXrayDispersionActive(wave, xrayEnergyKeV, anomalousDispersion);//260606Cl 異常分散の有効判定(anomalousDispersion=false で従来動作)

        foreach (var atoms in atomsArray)
        {
            if (wave == WaveSource.Electron)
            {
                //if (atoms.AtomicNumber != atomicNum || atoms.SubNumberElectron != subNum)// (260715Ch) 旧: Occ が異なる連続サイトで先頭サイトの因子を再利用していた
                if (atoms.AtomicNumber != atomicNum || atoms.SubNumberElectron != subNum || atoms.Occ != occ)// (260715Ch)
                {
                    f = new Complex(atoms.GetAtomicScatteringFactorForElectron(s2), 0);
                    atomicNum = atoms.AtomicNumber;
                    subNum = atoms.SubNumberElectron;
                    occ = atoms.Occ;// (260715Ch)
                }
            }
            else if (wave == WaveSource.Xray)
            {
                //if (atoms.AtomicNumber != atomicNum || atoms.SubNumberXray != subNum)// (260715Ch) 旧: Occ が異なる連続サイトで先頭サイトの因子を再利用していた
                if (atoms.AtomicNumber != atomicNum || atoms.SubNumberXray != subNum || atoms.Occ != occ)// (260715Ch)
                {
                    double f0 = atoms.GetAtomicScatteringFactorForXray(s2);//WK·Occ (nm単位)
                    f = xrayDisp//260606Cl 異常分散込み(なければ f0 のみ)
                        ? XrayDispersionFactor(f0, atoms.Occ, Xraylib.Fprime(atoms.AtomicNumber, xrayEnergyKeV), Xraylib.Fdoubleprime(atoms.AtomicNumber, xrayEnergyKeV))
                        : new Complex(f0, 0);
                    atomicNum = atoms.AtomicNumber;
                    subNum = atoms.SubNumberXray;
                    occ = atoms.Occ;// (260715Ch)
                }
            }
            else
                f = atoms.GetAtomicScatteringFactorForNeutron();


            if (atoms.Dsf.UseIso)
            {
                var T = Math.Exp(-atoms.Dsf.Biso * s2);
                // if (double.IsNaN(T)) // 261202Cl 変更前
                if (!(T <= 1)) // 261202Cl 変更 (作者の決定): 負の B (負の U_iso) も 0 とみなす (動力学の getU と同じ規則)。旧は T > 1 で高角の強度が膨らんだ
                    T = 1;
                var amplitude = f * T;
                foreach (var atom in atoms.Atom)
                    AddStructureFactorContribution(ref realSum, ref imagSum, amplitude, h * atom.X + k * atom.Y + l * atom.Z);
            }
            else
            {
                foreach (var atom in atoms.Atom)
                {
                    var (H, K, L) = atom.Operation.ConvertPlaneIndex(h, k, l);
                    var T = Math.Exp(-(atoms.Dsf.B11 * H * H + atoms.Dsf.B22 * K * K + atoms.Dsf.B33 * L * L
                        + 2 * atoms.Dsf.B12 * H * K + 2 * atoms.Dsf.B23 * K * L + 2 * atoms.Dsf.B31 * L * H));
                    // if (double.IsNaN(T)) // 261202Cl 変更前
                    if (!(T <= 1)) // 261202Cl 変更 (作者の決定): 負の B (正定値でない ADP の、この面の方向) も 0 とみなす (動力学の getU と同じ規則)。旧は T > 1 で高角の強度が膨らんだ
                        T = 1;
                    AddStructureFactorContribution(ref realSum, ref imagSum, f * T, h * atom.X + k * atom.Y + l * atom.Z);
                }
            }
        }
        return new Complex(realSum, imagSum);
    }
    /// <summary>構造散乱因子(熱散漫散乱込み)のF (複素数) を求める s2の単位はnm^-2</summary>
    /// <param name="wave"></param>
    /// <param name="atomsArray"></param>
    /// <param name="h"></param>
    /// <param name="k"></param>
    /// <param name="l"></param>
    /// <param name="s2">単位はnm^-2</param>
    /// <returns></returns>
    private static Complex GetStructureFactor(WaveSource wave, Atoms[] atomsArray, (int h, int k, int l) index, double s2, Complex[]? neutronFactors = null, double xrayEnergyKeV = double.NaN, (double fp, double fpp)[]? xrayDispFactors = null, bool anomalousDispersion = true)//260606Cl xrayEnergyKeV/xrayDispFactors 追加(X線異常分散用, NaN/null=分散なし。xrayDispFactors は SetVectorOfG が事前計算したループ不変 f'/f'') / anomalousDispersion 追加(既定ON。false で従来動作)
    {
        //260605Cl 実数振幅高速パス(Xray/Electron)＋Neutron散乱因子の事前計算対応で再構成。旧構造は直上の public double 版(未最適化)と同形、変更前は commit 87045348 参照。
        // neutronFactors: wave==Neutron のとき呼び出し側(SetVectorOfG)が atomsArray と同順で事前計算した散乱因子(s2非依存)。null なら従来どおり都度計算。
        (int h, int k, int l) = index;
        //s2 = (sin(theta)/ramda)^2 = 1 / 4 /d^2
        if (atomsArray.Length == 0)
            return new Complex(0, 0);
        double realSum = 0, imagSum = 0;
        Complex f = 0;
        int atomicNum = -1, subNum = -1;
        double occ = double.NaN;// (260715Ch) 散乱因子は Occ 込みなので、同元素・同イオンでも占有率が違うサイトは再計算する
        // 260606Cl X線異常分散(f'/f'')有効時は虚部を持つので複素経路へ。電子は実数のまま、中性子は従来どおり複素。anomalousDispersion=false で従来動作。
        bool xrayDisp = IsXrayDispersionActive(wave, xrayEnergyKeV, anomalousDispersion);
        bool realAmp = wave == WaveSource.Electron || (wave == WaveSource.Xray && !xrayDisp);

        for (int n = 0; n < atomsArray.Length; n++)
        {
            var atoms = atomsArray[n];
            if (wave == WaveSource.Electron)
            {
                //if (atoms.AtomicNumber != atomicNum || atoms.SubNumberElectron != subNum)// (260715Ch) 旧: Occ が異なる連続サイトで先頭サイトの因子を再利用していた
                if (atoms.AtomicNumber != atomicNum || atoms.SubNumberElectron != subNum || atoms.Occ != occ)// (260715Ch)
                {
                    f = new Complex(atoms.GetAtomicScatteringFactorForElectron(s2), 0);
                    atomicNum = atoms.AtomicNumber;
                    subNum = atoms.SubNumberElectron;
                    occ = atoms.Occ;// (260715Ch)
                }
            }
            else if (wave == WaveSource.Xray)
            {
                //if (atoms.AtomicNumber != atomicNum || atoms.SubNumberXray != subNum)// (260715Ch) 旧: Occ が異なる連続サイトで先頭サイトの因子を再利用していた
                if (atoms.AtomicNumber != atomicNum || atoms.SubNumberXray != subNum || atoms.Occ != occ)// (260715Ch)
                {
                    double f0 = atoms.GetAtomicScatteringFactorForXray(s2);//WK·Occ (nm単位)
                    if (xrayDisp)//260606Cl 異常分散込み。f'/f'' はループ不変 → SetVectorOfG が事前計算した xrayDispFactors[n] を優先(無ければ都度 native 呼び)
                    {
                        var (fp, fpp) = xrayDispFactors != null ? xrayDispFactors[n] : (Xraylib.Fprime(atoms.AtomicNumber, xrayEnergyKeV), Xraylib.Fdoubleprime(atoms.AtomicNumber, xrayEnergyKeV));
                        f = XrayDispersionFactor(f0, atoms.Occ, fp, fpp);
                    }
                    else
                        f = new Complex(f0, 0);
                    atomicNum = atoms.AtomicNumber;
                    subNum = atoms.SubNumberXray;
                    occ = atoms.Occ;// (260715Ch)
                }
            }
            else
                f = neutronFactors != null ? neutronFactors[n] : atoms.GetAtomicScatteringFactorForNeutron();//s2非依存。事前計算済みなら使い回す

            if (atoms.Dsf.UseIso)
            {
                var T = Math.Exp(-atoms.Dsf.Biso * s2);
                // if (double.IsNaN(T)) // 261202Cl 変更前
                if (!(T <= 1)) // 261202Cl 変更 (作者の決定): 負の B (負の U_iso) も 0 とみなす (動力学の getU と同じ規則)。旧は T > 1 で高角の強度が膨らんだ
                    T = 1;
                if (realAmp)
                {
                    var ampR = f.Real * T;
                    foreach (var atom in atoms.Atom)
                        AddStructureFactorContributionReal(ref realSum, ref imagSum, ampR, h * atom.X + k * atom.Y + l * atom.Z);
                }
                else
                {
                    var amplitude = f * T;
                    foreach (var atom in atoms.Atom)
                        AddStructureFactorContribution(ref realSum, ref imagSum, amplitude, h * atom.X + k * atom.Y + l * atom.Z);
                }
            }
            else
            {
                foreach (var atom in atoms.Atom)
                {
                    var (H, K, L) = atom.Operation.ConvertPlaneIndex(h, k, l);
                    var T = Math.Exp(-(atoms.Dsf.B11 * H * H + atoms.Dsf.B22 * K * K + atoms.Dsf.B33 * L * L
                        + 2 * atoms.Dsf.B12 * H * K + 2 * atoms.Dsf.B23 * K * L + 2 * atoms.Dsf.B31 * L * H));
                    // if (double.IsNaN(T)) // 261202Cl 変更前
                    if (!(T <= 1)) // 261202Cl 変更 (作者の決定): 負の B (正定値でない ADP の、この面の方向) も 0 とみなす (動力学の getU と同じ規則)。旧は T > 1 で高角の強度が膨らんだ
                        T = 1;
                    var ph = h * atom.X + k * atom.Y + l * atom.Z;
                    if (realAmp)
                        AddStructureFactorContributionReal(ref realSum, ref imagSum, f.Real * T, ph);
                    else
                        AddStructureFactorContribution(ref realSum, ref imagSum, f * T, ph);
                }
            }
        }
        return new Complex(realSum, imagSum);
    }
    /// <summary>構造散乱因子(熱散漫散乱込み)のF (複素数) を求める s2の単位はnm^-2</summary>
    /// <param name="index"></param>
    /// <param name="waveSource"></param>
    /// <returns></returns>
    public Complex GetStructureFactor(WaveSource waveSource, (int h, int k, int l) index, double xrayEnergyKeV = double.NaN, bool anomalousDispersion = true)//260606Cl xrayEnergyKeV 追加 / anomalousDispersion 追加(既定ON。false で従来動作)
    {
        if (A_Star == null) SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (SetPlanes・SetVectorOfG と同じ。以前は NRE)
        var vec = index.h * A_Star! + index.k * B_Star! + index.l * C_Star!;
        return GetStructureFactor(waveSource, Atoms, index, vec.Length2 / 4.0, null, xrayEnergyKeV, null, anomalousDispersion);
    }

    /// <summary>粉末回折実験における(h,k,l)の回折強度と位置を計算する</summary>
    /// <param name="ramda">波長</param>
    public void SetPeakIntensity(WaveSource waveSource, WaveColor waveColor, double ramda, Profile? whiteProfile, double xrayEnergyKeV = double.NaN, bool anomalousDispersion = true)//260606Cl xrayEnergyKeV/anomalousDispersion 追加(X線異常分散用, 既定ON。energy 未指定 or false で従来=分散なし)
    {
        if (Atoms == null || Atoms.Length == 0 || Plane == null || Plane.Count == 0) return;

        //260606Cl X線異常分散 f'/f'' を事前計算(Z,energy のみ依存=ループ不変。SetVectorOfG と同型)。条件を満たさなければ null=従来動作(分散なし)。
        //⚠粉末では Friedel 対 (hkl)/(−h−k−l) が同一 2θ に重なるため、代表反射の |F|² 変化(f' シフト+f'' 付加)を反映する近似。Bijvoet 非対称の多重度平均までは行わない。
        var xrayDispFactors = IsXrayDispersionActive(waveSource, xrayEnergyKeV, anomalousDispersion)
            ? Atoms.Select(a => (fp: Xraylib.Fprime(a.AtomicNumber, xrayEnergyKeV), fpp: Xraylib.Fdoubleprime(a.AtomicNumber, xrayEnergyKeV))).ToArray() : null;

        Span<Range> ranges = stackalloc Range[4]; // 261111Cl 追加: 結合した面の "h k l" を空白で切る範囲 (下のループで使い回す)
        for (int i = 0; i < Plane.Count; i++)
        {
            var sinTheta = ramda / 2 / Plane[i].d;
            var twoTheta = Plane[i].XCalc = 2 * Math.Asin(sinTheta);
            var (sinTwoTheta,cosTwoTheta)= Math.SinCos(twoTheta);
            
            //var s = Plane[i].strHKL.Split('+', true); // 261111Cl 変更前 (4 行)
            //Plane[i].F2 = new double[s.Length];
            //Plane[i].F = new Complex[s.Length];
            //Plane[i].eachIntensity = new double[s.Length];
            // 261111Cl 変更: '+' を含まない (結合していない) 面は分割しない (s = null。数は空文字列なら 0、それ以外は 1 で旧の Split と同じ)
            //var strHKL = Plane[i].strHKL!; // 261217Cl 変更前
            // 261217Cl 変更 (N2-19): strHKL の無い面 (直接作った面・FlexiblePlane の読み込み) は NRE になっていた。結合していない 1 つの面として、面の h k l で計算する
            var strHKL = Plane[i].strHKL ?? $"{Plane[i].h} {Plane[i].k} {Plane[i].l}";
            var s = strHKL.Contains('+') ? strHKL.Split('+', true) : null;
            var sLength = s?.Length ?? (strHKL.Length == 0 ? 0 : 1);
            Plane[i].F2 = new double[sLength];
            Plane[i].F = new Complex[sLength];
            Plane[i].eachIntensity = new double[sLength];
            var d2 = Plane[i].d * Plane[i].d;

            //for (int j = 0; j < s.Length; j++) // 261111Cl 変更前
            for (int j = 0; j < sLength; j++) // 261111Cl
            {
                //if (s.Length == 1) // 261111Cl 変更前
                if (sLength == 1) // 261111Cl
                    Plane[i].F[j] = GetStructureFactor(waveSource, Atoms, (Plane[i].h, Plane[i].k, Plane[i].l), 1 / d2 / 4.0, null, xrayEnergyKeV, xrayDispFactors, anomalousDispersion);//260606Cl 異常分散 f'/f'' を反映(既定ON)
                else
                {
                    //var hkl = s[j].Split(' ', true); // 261111Cl 変更前 (2 行)
                    //int h = Convert.ToInt32(hkl[0]), k = Convert.ToInt32(hkl[1]), l = Convert.ToInt32(hkl[2]);
                    // 261111Cl 変更: 空白で切るのは span で行う。strHKL は現在のカルチャで書いた "h k l" なので、旧 (Convert.ToInt32) と同じく現在のカルチャで読む
                    var part = s![j].AsSpan();
                    if (part.Split(ranges, ' ', StringSplitOptions.RemoveEmptyEntries) < 3)
                        throw new IndexOutOfRangeException(); // 旧の hkl[2] と同じ例外
                    var culture = System.Globalization.CultureInfo.CurrentCulture;
                    int h = int.Parse(part[ranges[0]], System.Globalization.NumberStyles.Integer, culture),
                        k = int.Parse(part[ranges[1]], System.Globalization.NumberStyles.Integer, culture),
                        l = int.Parse(part[ranges[2]], System.Globalization.NumberStyles.Integer, culture);
                    Plane[i].F[j] = GetStructureFactor(waveSource, Atoms, (h, k, l), 1 / d2 / 4.0, null, xrayEnergyKeV, xrayDispFactors, anomalousDispersion);//260606Cl 異常分散 f'/f'' を反映(既定ON)
                }

                Plane[i].F2[j] = Plane[i].F[j].MagnitudeSquared();

                if (waveSource == WaveSource.Xray)
                {
                    if (waveColor == WaveColor.Monochrome)
                        Plane[i].eachIntensity[j] = Plane[i].F2[j] * Plane[i].Multi[j] / CellVolumeSquare * (1 + cosTwoTheta * cosTwoTheta) / sinTwoTheta / sinTheta;
                    else if (waveColor == WaveColor.FlatWhite)
                        Plane[i].eachIntensity[j] = Plane[i].F2[j] * Plane[i].Multi[j] / CellVolumeSquare * d2;
                }
                else if (waveSource == WaveSource.Electron)
                {
                    Plane[i].eachIntensity[j] = Plane[i].F2[j] * Plane[i].Multi[j] / CellVolumeSquare / sinTwoTheta / sinTheta;
                }
                else if (waveSource == WaveSource.Neutron)
                {
                    if (waveColor == WaveColor.Monochrome)
                        Plane[i].eachIntensity[j] = Plane[i].F2[j] * Plane[i].Multi[j] / CellVolumeSquare / sinTwoTheta / sinTheta;
                    else
                        Plane[i].eachIntensity[j] = Plane[i].F2[j] * Plane[i].Multi[j] / CellVolumeSquare * d2 * d2;
                }
            }

            Plane[i].RawIntensity = 0;
            //for (int j = 0; j < s.Length; j++) // 261111Cl 変更前
            for (int j = 0; j < sLength; j++) // 261111Cl
                Plane[i].RawIntensity += Plane[i].eachIntensity[j];
        }

        var max = Plane.Max(p => p.RawIntensity);
        if (!(max > 0)) max = 1; // 261124Cl 追加: 全反射の強度が 0 のときの 0/0 (NaN) を避ける (値は 0 のまま。codex2 第 1 回 C1-27)
        for (int i = 0; i < Plane.Count; i++)
        {
            Plane[i].Intensity = Plane[i].RawIntensity / max;
            for (int j = 0; j < Plane[i].eachIntensity.Length; j++)
                Plane[i].eachIntensity[j] /= max;
        }
    }

    #endregion

    #region 対称性・原子位置・組成などの再計算
    /// <summary>対称性、原子の位置、組成などを再計算する</summary>
    internal void Reset()
    {
        Symmetry = SymmetryStatic.Symmetries[SymmetrySeriesNumber];
        SetAxis();
        for (int i = 0; i < Atoms.Length; i++)
        {
            if (Symmetry.CrystalSystemStr == "hexagonal" || Symmetry.CrystalSystemStr == "trigonal")
            {
                //double value66667; // 261111Cl 変更前 (12 行): 原子ごとに文字列を現在のカルチャで読んでいた
                //double value33333;
                //if (Miscellaneous.IsDecimalPointComma)
                //{
                //    _ = double.TryParse(",66667", out value66667);
                //    _ = double.TryParse(",33333", out value33333);
                //}
                //else
                //{
                //    _ = double.TryParse(".66667", out value66667);
                //    _ = double.TryParse(".33333", out value33333);
                //}
                // 261111Cl 変更: 定数にする (小数点が '.' か ',' のカルチャでは読んだ値とビット一致)。小数点がそのどちらでもないカルチャでは
                // 旧は読めずに 0 になり、座標 0 の原子を 2/3 へ動かしていた
                const double value66667 = 0.66667, value33333 = 0.33333;

                if (Atoms[i].X == value66667) Atoms[i].X = 2.0 / 3.0;
                if (Atoms[i].X == value33333) Atoms[i].X = 1.0 / 3.0;
                if (Atoms[i].Y == value66667) Atoms[i].Y = 2.0 / 3.0;
                if (Atoms[i].Y == value33333) Atoms[i].Y = 1.0 / 3.0;
            }
            Atoms[i].ResetSymmetry(SymmetrySeriesNumber);
        }
        GetFormulaAndDensity();
        NotifyStructureChanged(); // 261129Cl 追加 (コード 8): 空間群・等価位置を展開し終えた
    }


    /// <summary>現在の原子種と格子定数から、組成と密度を計算します。</summary>
    public void GetFormulaAndDensity()
    {
        if (Atoms == null || Atoms.Length == 0) return;

        //var dic = new Dictionary<string, double>(); // 261111Cl 変更前
        // 261111Cl 変更: 元素の並び (= 組成式の並び) を最初に現れた順に保証する。Dictionary の列挙順は (削除が無ければ挿入順だが) 仕様では保証されない
        var dic = new OrderedDictionary<string, double>();

        for (int i = 0; i < Atoms.Length; i++)
        {
            //var key = Atoms[i].ElementName!.Split(' ', true)[1]; // 261217Cl 変更前
            // 261217Cl 変更 (N2-41): 元素記号は原子番号から引く。ElementName ("26: Fe") は ResetSymmetry の前 (AddAtoms(new Atoms()) など) は null で NRE、
            // 原子番号 0 (元素の無い原子) の "0: " では [1] が範囲外だった。元素記号の無い原子 (原子番号 0 など) は組成に入れない
            var key = AtomStatic.AtomicName(Atoms[i].AtomicNumber);
            if (key.Length == 0)
                continue;
            var num = Atoms[i].Multiplicity * Atoms[i].Occ;
            if (!dic.TryAdd(key, num))
                dic[key] += num;
        }

        ElementName = [.. dic.Keys];
        ElementNum = [.. dic.Values];

        if (dic.Count == 0) // 261217Cl 追加 (N2-86): 組成に数える原子が無い (元素記号の無い原子だけ) ときは、前の組成・密度を残さない
        {
            ChemicalFormulaSum = "";
            ChemicalFormulaZ = 0;
            Density = 0;
            WeightPerFormula = 0;
            return;
        }

        if (ElementNum.Sum() == 0)
            return;


        //整数で割れるところまでわる
        if (ElementName != null)
        {
            var Num = ElementNum.ToArray();

            //まずNumの最小値をさがす
            // 261024Cl 変更: 原子数がちょうど 0 の元素 (占有率 0 のサイトしか無い元素) だけを最小値探索から除く。含めると n=0 になって
            // 約分されず (例: Mg4 Fe0 O4 が Z=1 のまま)、先頭元素が 0 で他が 3 の倍数だと下の is3times 分岐で 0 除算
            // (DivideByZeroException、例: コランダムで Al の占有率 0) になっていた。割り切れるかの判定では 0 を残してよい (0 % i == 0)。
            // 負・NaN は従来どおり扱う (原子数 0 の元素が無い結晶の結果は旧コードと完全に同じ)。
            int n = int.MaxValue;
            foreach (double var in Num)
                //if (n > var) // 261024Cl 変更前
                if (var != 0 && n > var)
                    n = (int)var;
            // 261024Cl 追加: 有限で 0 でない原子数が無い (NaN・∞ と 0 だけ等) と n が int.MaxValue のまま残り、下の for の i が
            // int を一周して終わらない (旧コードからの無限ループ)。そのときは約分しない
            if (n == int.MaxValue)
                n = 0;

            //次に2から順番にわっていく
            for (int i = 2; i <= n; i++)
            {
                bool IsDivisor = true;
                foreach (double var in Num)
                    if (var % i != 0) IsDivisor = false;
                if (IsDivisor)
                {
                    for (int j = 0; j < Num.Length; j++) Num[j] = Num[j] / i;
                    i--;
                }
            }

            //単位格子あたりの組成式の数Zは
            // 261024Cl 変更: 基準は原子数が 0 でない先頭の元素 (旧: 常に先頭。先頭が 0 だと 0/0 になっていた。0 の元素が無ければ旧と同じ先頭)。
            // 全元素を同じ数で割っているので、0 でない元素ならどれを基準にしても同じ Z になる (ElementNum.Sum() != 0 なので必ず見つかる)
            var k = Math.Max(0, Array.FindIndex(Num, v => v != 0));
            //ChemicalFormulaZ = (int)(ElementNum[0] / Num[0]); // 261024Cl 変更前
            ChemicalFormulaZ = (int)(ElementNum[k] / Num[k]);

            //組成式 Fe21.333333333 O32  Fe2O3   *32/3 のように表示させる
            bool is3times = true;
            int denom = 0;
            for (int i = 0; i < Num.Length; i++)
                if (Math.Abs((Num[i] / 3.0)) % 1.0 > 0.000000001)
                    is3times = false;

            // 261024Cl 追加: *x/3 表記の基準は、3 倍して整数化した値が 0 にならない先頭の元素 (原子数 0 の元素が無ければ旧と同じ先頭)。
            // 無いとき (極小の原子数しか無い) は分母が 0 になり 0 除算していた (旧コードから) ので、*x/3 表記にしない
            var k3 = Array.FindIndex(Num, v => (int)(v * 3 + 0.1) != 0);
            if (k3 < 0)
                is3times = false;

            if (is3times == true)
            {
                //denom = (int)(Num[0] * 3 + 0.1); // 261024Cl 変更前
                denom = (int)(Num[k3] * 3 + 0.1); // 261024Cl 変更: 基準を上の k3 に
                for (int i = 0; i < Num.Length; i++)
                    Num[i] = (int)(Num[i] * 3 + 0.1);
                //まずNumの最小値をさがす
                int m = int.MaxValue;
                //foreach (double var in Num) // 261024Cl 変更前
                //    if (m > var)
                //        m = (int)var;
                // 261024Cl 変更: 元の原子数がちょうど 0 の元素だけ除く (上の n と同じ理由)。3 倍して切り捨てた結果の 0 (極小の原子数) は
                // 旧来どおり含める (= 原子数 0 の元素が無い結晶は旧コードと同じ結果)
                for (int i = 0; i < Num.Length; i++)
                    if (ElementNum[i] != 0 && m > Num[i])
                        m = (int)Num[i];
                if (m == int.MaxValue) // 261024Cl 追加: 上の n と同じ無限ループ対策
                    m = 0;

                //次に2から順番にわっていく
                for (int i = 2; i <= m; i++)
                {
                    bool IsDivisor = true;
                    foreach (double var in Num)
                        if (var % i != 0)
                            IsDivisor = false;
                    if (IsDivisor)
                    {
                        for (int j = 0; j < Num.Length; j++)
                            Num[j] = Num[j] / i;
                        i--;
                    }
                }
                //denom /= (int)Num[0]; // 261024Cl 変更前 (先頭が 0 だと 0 除算)
                denom /= (int)Num[k3]; // 261024Cl 変更: Num[k3] は 0 でない整数を約分したもの (割り切れる時だけ割る) なので 0 にならない
            }

            //ChemicalFormulaSum = ""; // 261111Cl 変更前 (8 行)
            //for (int i = 0; i < Num.Length; i++)
            //{
            //    if (Num[i] == 1)
            //        ChemicalFormulaSum += ElementName[i] + " ";
            //    else
            //        ChemicalFormulaSum += $"{ElementName[i]}{Num[i].Round(12)} ";
            //}
            //ChemicalFormulaSum = ChemicalFormulaSum[0..^1];
            // 261111Cl 変更: 元素ごとに文字列をつなぎ直さず string.Join にする (各項の書式は同じ。旧の「項 + 空白」を並べて最後の空白を除いたものと同じ)
            var terms = new string[Num.Length];
            for (int i = 0; i < Num.Length; i++)
                terms[i] = Num[i] == 1 ? ElementName[i] : $"{ElementName[i]}{Num[i].Round(12)}";
            ChemicalFormulaSum = string.Join(" ", terms);

            if (is3times && denom != 3)
                ChemicalFormulaSum += $"  *{denom}/3";

            double TotalWeightPerUnitCell = 0;
            for (int i = 0; i < ElementName.Length; i++)
            {
                TotalWeightPerUnitCell += AtomStatic.AtomicWeight(ElementName[i]) * ElementNum[i];
            }
            Density = TotalWeightPerUnitCell / Math.Sqrt(CellVolumeSquare) / 6.0221367 / 100;
            WeightPerFormula = TotalWeightPerUnitCell / ChemicalFormulaZ;
        }
        return;
    }

    #endregion

    #region 多結晶体の関係
    public void SetCrystallites() => Crystallites = new Crystallite(this);

    public void SetCrystallites(double[] density) => Crystallites = new Crystallite(this, density);

    #endregion

    #region 初期格子定数の保存、読み込み
    public void SaveInitialCellConstants()
    {
        InitialA = A;
        InitialB = B;
        InitialC = C;
        InitialAlpha = Alpha;
        InitialBeta = Beta;
        InitialGamma = Gamma;
        InitialA_err = A_err;
        InitialB_err = B_err;
        InitialC_err = C_err;
        InitialAlpha_err = Alpha_err;
        InitialBeta_err = Beta_err;
        InitialGamma_err = Gamma_err;
    }

    public void RevertInitialCellConstants()
    {
        if (InitialA != 0)
        {
            A = InitialA;
            B = InitialB;
            C = InitialC;
            Alpha = InitialAlpha;
            Beta = InitialBeta;
            Gamma = InitialGamma;
            A_err = InitialA_err;
            B_err = InitialB_err;
            C_err = InitialC_err;
            Alpha_err = InitialAlpha_err;
            Beta_err = InitialBeta_err;
            Gamma_err = InitialGamma_err;
            SetAxis();
            GetFormulaAndDensity(); // 261105Cl 追加 (監査 A13): 体積が変わるので密度も計算し直す (以前は Revert 後も編集後の格子の密度が残った)
            // 261124Cl 追加: 同じインスタンスの格子を戻すので、作り済みの BetheMethod の U と SAED/PED の固有解を捨てる。
            //  固有解のキーは格子を区別しないため、戻す前の格子の固有解が再利用されていた (codex2 第 1・2 回 C1-04 案 A。根本の案 B は提案書へ)
            // Volatile.Read(ref bethe)?.ClearUCache(); // 261129Cl 変更前: 遅延生成の Bethe だけを消し、公開の new BetheMethod(crystal) は古い格子の解のままだった
            NotifyStructureChanged(); // 261129Cl 変更 (コード 8): この結晶を使う全部の BetheMethod (SetAxis の中でも呼ぶが、GetFormulaAndDensity の後に改めて)
        }
    }
    #endregion

    #region エクスポート

    public void ExportCIF(string filename)
    {
        using var sw = new StreamWriter(filename, false);
        sw.Write(ConvertCrystalData.ConvertToCIF(this));
    }


    #endregion

    #region 指定した原子(target)の近辺にある原子を探索し、相対座標、距離、ラベルを返す. (絶対座標でないことに注意)
    /// <summary>指定した原子(target)の近辺にある原子を探索し、相対座標(絶対座標でないことに注意)、距離、ラベルを返す.</summary>
    /// <param name="target"></param>
    /// <param name="maxLength"> nm 単位</param>
    /// <param name="position">探索の中心 (分率座標)。null なら target の第 1 等価位置 (target.Atom[0])。261105Cl 追加</param>
    /// <returns></returns>
    //public List<(double X, double Y, double Z, double Distance, string Label)> Search(Atoms target, double maxLength) // 261105Cl 変更前のシグネチャ
    public List<(double X, double Y, double Z, double Distance, string? Label)> Search(Atoms target, double maxLength, Vector3DBase? position = null)
    {
        //Vector3DBase pos = MatrixReal * target.Atom[0]; // 261105Cl 変更前: 常に第 1 等価位置の周り (構造ビューアでダブルクリックした原子が別の等価位置でも)
        Vector3DBase pos = MatrixReal * (position ?? target.Atom[0]); // 261105Cl 変更
        var maxLen2 = maxLength * maxLength;
        var result = new List<(double X, double Y, double Z, double Distance, string? Label)>();
        //まず、隣り合った単位格子の原子位置をすべて探索してresultリストに全部入れる 
        for (int max = 0; max < 8; max++)
        {
            bool flag = false;
            Parallel.For(-max, max + 1, xShift =>
            {
                for (int yShift = -max; yShift <= max; yShift++)
                    for (int zShift = -max; zShift <= max; zShift++)
                    {
                        if (Math.Abs(xShift) == max || Math.Abs(yShift) == max || Math.Abs(zShift) == max)
                        {
                            foreach (var atm in Atoms)
                                foreach (var v in atm.Atom)
                                {
                                    var diffPos = MatrixReal * (v + new Vector3DBase(xShift, yShift, zShift)) - pos;
                                    if (maxLen2 > (diffPos).Length2)
                                    {
                                        lock (lockObj)
                                        {
                                            result.Add((diffPos.X, diffPos.Y, diffPos.Z, diffPos.Length, atm.Label));
                                            flag = true;//一個でも見つけられたら続行　
                                        }
                                    }
                                }
                        }
                    }
            });
            if (flag == false && max > 2)
                break;
        }

        result.Sort((a1, a2) => a1.Distance.CompareTo(a2.Distance));
        return result;
    }
    #endregion
}
