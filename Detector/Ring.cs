// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

public class IntegralProperty
{
    //光学系全体に関係するところ
    /// <summary>線源の波長</summary>
    public double WaveLength;

    public WaveProperty? WaveProperty;

    /// <summary>カメラ長1 (サンプルからダイレクトスポットまでの距離)</summary>
    public double FilmDistance;

    /// <summary>カメラ長1 (サンプルからダイレクトスポットまでの距離)</summary>
    public double CameraLength1 => FilmDistance;

    public enum CameraEnum { FlatPanel, Gandolfi }

    public CameraEnum Camera { get; set; } = CameraEnum.FlatPanel;

    //IPの性質に関するところ

    /// <summary>ソース画像の幅</summary>
    public int SrcWidth;

    /// <summary>ソース画像の高さ</summary>
    public int SrcHeight;

    /// <summary>センター(Direct Spot)のx位置</summary>
    public double CenterX;

    /// <summary>センター(Direct Spot)のy位置</summary>
    public double CenterY;

    /// <summary>ピクセルサイズ</summary>
    public double PixSizeX, PixSizeY;

    /// <summary>ピクセルの歪み角度</summary>
    public double ksi = 0;

    /// <summary>IPの回転角度</summary>
    public double phi;

    /// <summary>IPの回転軸の角度;</summary>
    public double tau;

    public double GandolfiRadius { get; set; }

    /// <summary>湾曲パラメータ</summary>
    public double SpericalRadiusInverse { get; set; } = 0;

    //一次元化の方法

    /// <summary>trueの場合はコンセントリックモード　falseの場合はラディアルモード</summary>
    public bool ConcentricMode;

    /// <summary>コンセントリックモードの場合、start, end ,stepがアングルモードかd値モードか。　ラディアルモードの場合, RadiusとRadiusRangeがアングルモードかd値モードか (261230Cl 訂正)</summary>
    public HorizontalAxis Mode;

    public double StepAngle, StartAngle, EndAngle;
    public double StepLength, StartLength, EndLength;
    public double StepDspacing, StartDspacing, EndDspacing;

    public double RadialSectorAngle;
    public double RadialRadiusAngle, RadialRadiusAngleRange;
    public double RadialRadiusDspacing, RadialRadiusDspacingRange;

    /// <summary>trueの場合は矩形モード falseの場合はセクターモード</summary>
    public bool IsRectangle;

    public int ThresholdMax, ThresholdMin;

    public int Edge;
    public bool DoesExcludeEdge;

    public bool IsTiltCorrection;

    public bool IsBraggBrentanoMode;//ブラッグブレンターノモードで出力するかどうか

    //Rectangleモードのとき
    public bool IsFull;

    public double RectangleBand;//バンドの太さ
    public double RectangleAngle;
    public bool RectangleIsBothSide;//半直線かどうか

    //Sectorモードのとき
    public double SectorStartAngle;

    public double SectorEndAngle;

    public IntegralProperty()
    {
    }

    /// <summary>261130Cl 追加: 値の複製 (切り開きなど、条件の一部だけを変えて計算するときに元を書き換えないため)</summary>
    public IntegralProperty Clone() => (IntegralProperty)MemberwiseClone();
}

public static class Ring
{
    /// <summary>261124Cl 追加: start から end まで step 刻みのビンの数 (両端を含む)。(end − start)/step が丸めで整数より僅かに小さくなっても
    /// 1 点を落とさないよう、1e-9 の許容を足してから切り捨てる (旧は (int)((end − start)/step) + 1 で、rad で持つ角度の 10°〜30°/1° が 20 点になった)</summary>
    private static int binCount(double start, double end, double step) => (int)Math.Floor((end - start) / step + 1e-9) + 1;

    #region フィールド、メソッド、enum

    public enum Rotation { Clockwise, Counterclockwise }
    public enum Direction { Right, Left, Top, Bottom }

    private static readonly Lock lockObj = new();


    public enum ImageTypeEnum
    {
        #region 画像タイプ

        Unknown,
        Rigaku_RAxis_IV,
        Rigaku_RAxis_V,
        Fuji_BAS2000,
        Fuji_BAS2500,
        Brucker_CCD,
        Fuji_FDL,
        IPAImage,
        ITEX, //中身は単なるtiff
        RayonixSX200,
        FLA7000, //GEヘルスケアのgel形式 (tiff)
        Rigaku_RAxis_IV_Osc,//RAxisIVの揺動
        Tiff,

        /// <summary>MarresearchのMARファイル</summary>
        MAR,

        /// <summary>MarresearchのCCD</summary>
        MCCD,

        /// <summary>Perkin Elmer社のフラットパネル</summary>
        HIS,

        /// <summary>HDF5形式 (SACLAのbl3)</summary>
        HDF5,

        /// <summary>DigitalMicrograph</summary>
        DM,

        /// <summary>ADSC社</summary>
        ADSC,

        /// <summary>RadIcon社 (拡張子raw)</summary>
        RadIcon,

        /// <summary>Dexela社, (拡張子SMV)</summary>
        SMV,

        /// <summary>RadIcon社、PFで使用されている (references\ImageExsample\BL18c 柴咲さん )</summary>
        RadIconPF,

        /// <summary>MRC2014ファイル. FEI社のTEMのカメラで使われる. http://www.ccpem.ac.uk/mrc_format/mrc_format.php および \references\TalosF200\Manual を参照</summary>
        MRC,

        /// <summary>PILATUSで出力されたcbfファイルを、ADXVというソフトで変換したフォーマット (拡張子img). (references\ImageExsample\ADXV 柴咲さん )</summary>
        ADXV,

        /// <summary>NeXus Data Format (拡張子nxs), X-Spectrum社　LAMBDAX線検出器　. (\references\ImageExsample\LAMBDA (20250516平尾さんより))</summary>
        NXS,

        /// <summary>Rigaku 2D-PXD Image Header Format / d*TREK extended 系. (\references\ImageExsample\20260608平尾さんより))</summary>
        PXD,

        /// <summary>261231Cl 追加 (作者の決定): Rigaku RINT-RAPID II の展開した画像。番号は設定の保存に使われるので、末尾に足す</summary>
        Rigaku_RINT_RAPID_II,


        #endregion 画像タイプ
    }

    //public static WaitDlg wd;
    public static Size SrcImgSize;

    public static double[]? R2;
    public static double[] Intensity = [];
    public static double[] IntensityOriginal = [];
    public static Size SrcImgSizeOriginal;

    //バックグラウンド演算で使用
    public static double[] Background = [];

    public static double BackgroundCoeff = 1;

    //SequentialImage(*.his,*.h5)で利用する変数
    public static List<double[]>? SequentialImageIntensities = [];

    public static List<string>? SequentialImageNames = [];

    //HDF *h5ファイルでのみに使用する
    public static List<double>? SequentialImageEnergy = [];

    public static List<double>? SequentialImagePulsePower = [];
    public static bool PulsePowerNormarized = false;
    public static List<double[]> SequentialImageEnergySpectrum = [];

    public static SortedList<uint, int> Frequency = [];

    public static ImageTypeEnum ImageType = ImageTypeEnum.Unknown;

    public static bool[] IsValid = [];//有効な(マスクされていない点かどうか)

    public static bool[] IsSpots = [];//スポット状の点かどうか

    public static bool[] IsThresholdOver = [];//飽和しているかどうか (261230Cl 訂正)

    public static bool[] IsThresholdUnder = [];


    /// <summary>指定された積分領域(矩形、セクター)の範囲外の場合はtrue</summary>
    public static bool[] IsOutsideOfIntegralRegion = [];//積分エリアの外(或いは選択領域の外)


    /// <summary>指定された積分対象角度の範囲外の場合はtrue</summary>
    public static bool[] IsOutsideOfIntegralProperty = [];//エリアの外(或いは選択領域の外)
                                                              //public static ParallelQuery<bool> IsOutsideOfIntegralPropertyP;


    public static string Comments = "";

    //  public static double ScaleFactor = 1; //強度に乗ずる因子 (入射X線強度でノーマライズする場合)

    public static bool[]? IsCalcPosition;

    public static Rotation ChiRotation = Rotation.Clockwise;
    public static Direction ChiDirection = Direction.Right;

    /// <summary>261130Cl 追加: χ の基準方向を、右 (+x) から時計回り (画面の y は下向き) に測った角度 (rad) で返す</summary>
    public static double ChiOrigin(Direction direction) => direction switch
    {
        Direction.Bottom => Math.PI / 2,
        Direction.Left => Math.PI,
        Direction.Top => Math.PI * 3 / 2,
        _ => 0,
    };

    /// <summary>261130Cl 追加: 生の方位角 (右 (+x) から時計回り、rad) を、ChiDirection と ChiRotation に従う χ (rad, 0 ≤ χ < 2π) に変換する</summary>
    public static double AzimuthToChi(double azimuth)
    {
        var chi = azimuth - ChiOrigin(ChiDirection);
        if (ChiRotation == Rotation.Counterclockwise) chi = -chi;
        chi -= Math.Floor(chi / (2 * Math.PI)) * 2 * Math.PI;
        return chi < 2 * Math.PI ? chi : 0; // ごく小さい負の値は、丸めで 2π ちょうどになる
    }

    /// <summary>261130Cl 追加: χ (rad) を、生の方位角 (右 (+x) から時計回り、rad) に変換する。AzimuthToChi の逆 (2π の整数倍の差を除く)</summary>
    public static double ChiToAzimuth(double chi)
        => ChiOrigin(ChiDirection) + (ChiRotation == Rotation.Clockwise ? chi : -chi);

    #region 261204Cl 追加: 扇形の積分領域を、画素の面積の割合で扱うための部品
    // 以前は画素の中心が扇形に入るかどうかだけで決めていたので、弧の幅が画素 1 個に届かない細い扇形では画素が 1 つも入らず、プロファイルが全部 0 になった。
    // 今は、扇形に少しでも重なる画素を領域に入れ (SetInsideArea)、積分の側で画素を扇形の境界で切って、扇形に入る部分だけを配る

    /// <summary>261204Cl 追加: 扇形の積分領域。Start は生の方位角 (右 (+x) から時計回り、rad, 0 ≤ Start &lt; 2π)、Width は幅 (rad, 0 ≤ Width &lt; 2π)。
    /// Active が false なら扇形では切らない (矩形の領域、または 360° 以上の扇形)</summary>
    public readonly record struct SectorRegion(bool Active, double Start, double Width);

    /// <summary>261204Cl 追加: IntegralProperty の扇形 (χ の開始角度・終了角度) を、ChiDirection と ChiRotation に従って生の方位角の区間に直す。
    /// 終了 &lt; 開始のときは 360° を足す (以前の SetInsideArea と同じ)。開始 = 終了は幅 0 (領域は空)</summary>
    public static SectorRegion GetSectorRegion(IntegralProperty ip)
    {
        if (ip == null || ip.IsRectangle) return default;
        double width = ip.SectorEndAngle - ip.SectorStartAngle;
        if (width >= 2 * Math.PI - 1e-9) return default; // 全周 (SetInsideArea と同じ判定)
        if (width < 0)
            width -= Math.Floor(width / (2 * Math.PI)) * 2 * Math.PI;
        // 終了 = 開始 − 360° の整数倍は、丸めで 2π の近くか 0 のすぐ上 (例: 360.02° → 0.02° で 8.9e-16) になるので、どちらも幅 0 にそろえる。
        // 画面の角度は 0.01° (1.7e-4 rad) 刻みなので、1e-9 以下の幅は意図されたものではない
        if (width <= 1e-9 || width >= 2 * Math.PI - 1e-9) width = 0;
        // 時計回りは [開始, 開始 + 幅]、反時計回りは生の方位角では [基準 − (開始 + 幅), 基準 − 開始]
        var start = ChiToAzimuth(ChiRotation == Rotation.Clockwise ? ip.SectorStartAngle : ip.SectorStartAngle + width);
        start -= Math.Floor(start / (2 * Math.PI)) * 2 * Math.PI;
        if (start >= 2 * Math.PI) start = 0; // ごく小さい負の値は、丸めで 2π ちょうどになる
        return new SectorRegion(true, start, width);
    }

    /// <summary>261204Cl 追加: 方位角 azimuth (rad) のまわり ±window (0 &lt; window ≤ π) で扇形に入る区間を、azimuth からのずれ (rad) で小さい順に最大 2 個 result に書く。
    /// 区間の端が窓の外にあるときは ±∞ とする。戻り値は区間の数 (0 なら窓の中に扇形は無い)</summary>
    internal static int SectorIntervals(in SectorRegion sector, double azimuth, double window, Span<(double Lo, double Hi)> result)
    {
        double d = sector.Start - azimuth;
        d -= Math.Round(d / (2 * Math.PI)) * 2 * Math.PI; // −π ≤ d ≤ π
        int n = 0;
        for (int k = -1; k <= 1 && n < 2; k++) // 幅は 2π 未満、窓の幅は 2π 以下なので、重なるのは k = −1, 0 の高々 2 個
        {
            double lo = d + 2 * Math.PI * k, hi = lo + sector.Width;
            if (hi <= -window || lo >= window) continue;
            result[n++] = (lo <= -window ? double.NegativeInfinity : lo, hi >= window ? double.PositiveInfinity : hi);
        }
        return n;
    }

    /// <summary>261204Cl 追加: 方位角が azimuth で、方位の半幅が window 以下の画素が、扇形の外 (0)・中 (1)・境界にかかりうる (−1) のどれかを返す
    /// (window は上限なので、−1 でも実際には境界にかからないことがある)</summary>
    internal static int ClassifyBySector(in SectorRegion sector, double azimuth, double window)
    {
        if (!sector.Active) return 1;
        if (!(sector.Width > 0)) return 0;
        Span<(double Lo, double Hi)> intervals = stackalloc (double Lo, double Hi)[2];
        int n = SectorIntervals(sector, azimuth, Math.Min(window, Math.PI), intervals);
        if (n == 0) return 0;
        if (n == 1 && double.IsNegativeInfinity(intervals[0].Lo) && double.IsPositiveInfinity(intervals[0].Hi)) return 1;
        return -1;
    }

    /// <summary>261204Cl 追加: 凸多角形 src を半平面 a x + b y ≥ c で切り、残りの頂点を dst に書いて、その数を返す (Sutherland–Hodgman)。src と dst は重ねない</summary>
    internal static int ClipPolygonByHalfPlane(ReadOnlySpan<(double X, double Y)> src, double a, double b, double c, Span<(double X, double Y)> dst)
    {
        int n = 0;
        for (int m = 0; m < src.Length; m++)
        {
            var p1 = src[m];
            var p2 = src[m == src.Length - 1 ? 0 : m + 1];
            double f1 = a * p1.X + b * p1.Y - c, f2 = a * p2.X + b * p2.Y - c;
            if (f1 >= 0)
                dst[n++] = p1;
            if ((f1 >= 0) != (f2 >= 0))
            {
                double t = f1 / (f1 - f2);
                dst[n++] = (p1.X + t * (p2.X - p1.X), p1.Y + t * (p2.Y - p1.Y));
            }
        }
        return n;
    }

    /// <summary>261204Cl 追加: 扇形を、原点から伸びる 2 本の半直線に挟まれた幅 π 以下の部分 (高々 2 個) に分け、凸多角形 src をそれぞれで切る。
    /// 部分 k の頂点を dst[k] に書き、その数を count[k] に入れる。戻り値は部分の数。平面の方位角は atan2(Y, X)</summary>
    static int clipPolygonBySector(in SectorRegion sector, ReadOnlySpan<(double X, double Y)> src, Span<(double X, double Y)> dst0, Span<(double X, double Y)> dst1, Span<int> count)
    {
        Span<(double X, double Y)> temp = stackalloc (double X, double Y)[src.Length + 2];
        int pieces = sector.Width > Math.PI ? 2 : 1; // 幅が π を超える扇形は、2 つの半平面の共通部分で表せないので 2 つに分ける
        double w = sector.Width / pieces;
        for (int k = 0; k < pieces; k++)
        {
            double a0 = sector.Start + k * w, a1 = a0 + w;
            var (s0, c0) = Math.SinCos(a0);
            var (s1, c1) = Math.SinCos(a1);
            int n = ClipPolygonByHalfPlane(src, -s0, c0, 0, temp); // 半直線 a0 から方位角の増える側 (外積 ≥ 0)
            count[k] = ClipPolygonByHalfPlane(temp[..n], s1, -c1, 0, k == 0 ? dst0 : dst1); // 半直線 a1 から方位角の減る側
        }
        return pieces;
    }

    /// <summary>261204Cl 追加: 方位角が atan2(Y, X) の平面にある凸多角形 quad (画素) のうち、扇形に入る面積の割合 (0〜1)。
    /// 扇形の境界から十分に離れた画素は、境界で切らずに 0 か 1 を返す</summary>
    internal static double SectorAreaFraction(in SectorRegion sector, ReadOnlySpan<(double X, double Y)> quad)
    {
        if (!sector.Active) return 1;
        if (!(sector.Width > 0) || quad.Length < 3) return 0;
        double ox = 0, oy = 0;
        foreach (var p in quad) { ox += p.X; oy += p.Y; }
        (ox, oy) = (ox / quad.Length, oy / quad.Length);
        double q = Math.Sqrt(ox * ox + oy * oy), rMax = 0;
        foreach (var p in quad) rMax = Math.Max(rMax, Math.Sqrt((p.X - ox) * (p.X - ox) + (p.Y - oy) * (p.Y - oy)));
        if (!double.IsFinite(q) || !double.IsFinite(rMax)) return 0;
        if (q > 2 * rMax) // 方位の半幅は asin(rMax / q) ≤ 2 rMax / q
        {
            int c = ClassifyBySector(sector, Math.Atan2(oy, ox), 2 * rMax / q);
            if (c >= 0) return c;
        }
        double total = getArea(quad.Length, quad, ox); // 桁落ちを抑えるため、重心からの相対座標で求める
        if (!(total > 0)) return 0;
        Span<(double X, double Y)> piece0 = stackalloc (double X, double Y)[quad.Length + 4], piece1 = stackalloc (double X, double Y)[quad.Length + 4];
        Span<int> count = stackalloc int[2];
        int pieces = clipPolygonBySector(sector, quad, piece0, piece1, count);
        double inside = getArea(count[0], piece0, ox) + (pieces > 1 ? getArea(count[1], piece1, ox) : 0);
        return Math.Clamp(inside / total, 0, 1);
    }

    /// <summary>261204Cl 追加: SetInsideArea が積分領域 (IsOutsideOfIntegralRegion) を作ったときの扇形。積分の核 (GetProfileThreadWithTiltCorrectionNew・
    /// GetProfileThreadWithTiltCorrection・GetRadialProfile) は、渡された IntegralProperty の扇形の欄ではなく、これで画素を切る (kernelSector)。
    /// 領域を作った扇形と核が切る扇形を、必ずそろえるため (Find Parameter は、扇形の欄が既定値のままの自分の IntegralProperty で積分する)。
    /// 矩形・全周の領域と、SetInsideArea を呼ぶ前は Active = false (切らない)。領域の配列を SetInsideArea を通さずに書き換えたときは、default に戻すこと</summary>
    public static SectorRegion RegionSector;

    /// <summary>261204Cl 追加: SetInsideArea が領域を作ったときの検出器の幾何 (static の IP の写し。領域の画素は、この幾何で求めた四隅で決まる)。
    /// null は不明 (RegionSector だけを直接設定したとき) で、核は RegionSector をそのまま使う</summary>
    public static IntegralProperty? RegionGeometry;

    /// <summary>261204Cl 追加: 積分の核が画素を切る扇形。核の幾何 (static の IP) が、領域を作ったときの幾何 (RegionGeometry) と、画素の方位角を決める欄
    /// (中心・画素の大きさ・ξ・τ・φ・球面補正・検出器の形、円筒ならその半径) で一致するときは RegionSector を返す。違うときは default を返して切らず、
    /// 核は領域の画素をそのまま使う (この修正の前と同じ)。幾何が違うと、画素の方位角が領域を作ったときとずれ、領域と食い違う割合になるため。
    /// Find Parameter の Find Tilt は、本体の幾何で作った扇形の領域を、精密化の途中の傾き・画素の幾何で積分する (τ が 20° 違うと方位角は最大 1.8° ずれ、
    /// その幾何で切ると 1° の扇形は空になりうる)。カメラ長と波長は、画素の方位角に効かないので比べない</summary>
    static SectorRegion kernelSector()
    {
        var g = RegionGeometry;
        if (!RegionSector.Active || g == null || IP == null) return RegionSector;
        bool same = g.CenterX == IP.CenterX && g.CenterY == IP.CenterY && g.PixSizeX == IP.PixSizeX && g.PixSizeY == IP.PixSizeY && g.ksi == IP.ksi
            && g.tau == IP.tau && g.phi == IP.phi && g.SpericalRadiusInverse == IP.SpericalRadiusInverse && g.Camera == IP.Camera
            && (IP.Camera != IntegralProperty.CameraEnum.Gandolfi || g.GandolfiRadius == IP.GandolfiRadius);
        return same ? RegionSector : default;
    }

    /// <summary>261204Cl 追加: 画素 (i, j) のうち扇形に入る面積の割合 (0〜1)。SetInsideArea の領域と同じく、ConvertCoordinateFromDetectorToRealSpace の四隅を結ぶ
    /// 四角形で求める (球面補正・傾き・円筒も、領域と同じ形で効く)。事前に SetTiltParameter が必要。
    /// h は画素の中心から四隅までの距離の上限、(sinA, cosA)・(sinB, cosB) は扇形の両端 (Start と Start + Width) の方位の sin・cos。
    /// どちらの境界の半直線からも中心が h より遠い画素は、四隅を求めずに中心の側で 0 か 1 を返す (光軸を含む画素は、必ず四隅で調べる側に入る)</summary>
    static double pixelSectorFraction(in SectorRegion sector, int i, int j, double h, double sinA, double cosA, double sinB, double cosB, Span<(double X, double Y)> quad)
    {
        if (!sector.Active) return 1;
        if (!(sector.Width > 0)) return 0;
        var (X, Y, _) = ConvertCoordinateFromDetectorToRealSpace(i, j);
        // 半直線の向きとの外積 (正なら方位角の大きい側) と内積。|外積| ≤ h かつ 内積 ≥ −h でなければ、中心から h 以内の画素はその半直線に触れない
        double crossA = cosA * Y - sinA * X, crossB = cosB * Y - sinB * X;
        bool nearA = Math.Abs(crossA) <= h && cosA * X + sinA * Y >= -h, nearB = Math.Abs(crossB) <= h && cosB * X + sinB * Y >= -h;
        if (!nearA && !nearB) // 幅 π 以下の扇形は 2 つの半平面の共通部分、π を超える扇形は和集合 (座標が NaN の画素は 0)
            return (sector.Width <= Math.PI ? crossA >= 0 && crossB <= 0 : crossA >= 0 || crossB <= 0) ? 1 : 0;
        for (int k = 0; k < 4; k++) // 四隅 (i ∓ 0.5, j ∓ 0.5) を、左上・右上・右下・左下の順に
        {
            var (x, y, _) = ConvertCoordinateFromDetectorToRealSpace(i + (k is 1 or 2 ? 0.5 : -0.5), j + (k >= 2 ? 0.5 : -0.5));
            quad[k] = (x, y);
        }
        return SectorAreaFraction(sector, quad[..4]);
    }
    #endregion

    public static int xMax, xMin;
    public static int[]? yThreadMin;
    public static int[]? yThreadMax;
    public static IntegralProperty? IP;

    /// <summary>261217Cl 追加 (N2-23): 検出器の幾何 (IP) を設定する前に計算を呼んだときの例外 (以前は各所で NRE)</summary>
    private static InvalidOperationException NoIP() => new("Ring.IP (the detector geometry) is not set.");

    /// <summary>261217Cl 追加 (N2-45・N2-92): <see cref="SetFindTiltParameter"/> が最後まで準備したときの幾何と配列 (無い = 準備していない。EndLength が NaN だと途中で返す)。
    /// 後で別の計算 (GetProfile など) が IP・R2 などを差し替えたら、参照が食い違うので <see cref="GetProfileForFindTiltCorrection"/> は使わない</summary>
    private static (IntegralProperty IP, double[] R2, int[]? YMin, int[]? YMax, bool[]? IsCalc)? findTiltState;

    /*
		/// <summary>1ピクセルが相当する実空間(あるいは逆空間)の長さ (単位は PixelUnitで指定)</summary>
		public static double PixelScale;
		/// <summary>1ピクセルが相当する実空間(あるいは逆空間)の単位</summary>
		public static PixelUnitEnum PixelUnit;
		*/

    // DMファイルの為のプロパティ
    public static DigitalMicrograph.Property? DigitalMicrographProperty;

    //MRCファイルの為のプロパティ
    public static MRC? MRC;

    public static double TIA_PixelSize;

    /// <summary>生データのピクセルあたりのビット数</summary>
    public static int BitsPerPixels = 4;

    private static double TanKsi, SinTau, CosTau, SinPhi, CosPhi, Numer1, Numer2, Numer3, Denom1, Denom2;
    #endregion

    static Ring()
    {
        //IsValidP = IsValid.AsParallel();
        //IsSpotsP = IsSpots.AsParallel();
        //IsThresholdOverP = IsThresholdOver.AsParallel();
        //IsThresholdUnderP = IsThresholdUnder.AsParallel();

        //IsOutsideOfIntegralPropertyP = IsOutsideOfIntegralProperty.AsParallel();
        //IsOutsideOfIntegralRegionP = IsOutsideOfIntegralRegion.AsParallel();

    }


    #region CalcFreq　Frequencyを計算
    public static void CalcFreq()
    {
        if (Intensity == null || Intensity.Length == 0) return;
        Frequency.Clear();
        double unit = 1.2;
        var thread = Environment.ProcessorCount;

        #region 261111Cl 変更前 (画素ごとに Math.Pow と SortedList の二分探索をしていた)
        //Parallel.For(0, thread, i =>
        //{
        //    int start = Intensity.Length / thread * i;
        //    //260712Cl 末尾チャンクは Length まで処理 (旧: Length/thread*(i+1) は切り捨てで余り Length%thread 個が未集計だった)
        //    int end = i == thread - 1 ? Intensity.Length : Intensity.Length / thread * (i + 1);
        //    var freq = new SortedList<uint, int>();
        //    for (int j = start; j < end; j++)
        //    {
        //        uint value = (uint)Math.Pow(unit, (uint)Math.Log(Intensity[j], unit));

        //        //260317Cl 変更: ContainsKey+indexer → TryGetValue
        //        //if (freq.ContainsKey(value))
        //        //    freq[value] += 1;
        //        //else
        //        //    freq.Add(value, 1);
        //        if (freq.TryGetValue(value, out var cnt))
        //            freq[value] = cnt + 1;
        //        else
        //            freq.Add(value, 1);
        //    }
        //    //260317Cl 変更: ContainsKey+indexer → TryGetValue
        //    lock (lockObj)
        //    {
        //        foreach (uint j in freq.Keys)
        //            //if (Frequency.ContainsKey(j))
        //            //    Frequency[j] += freq[j];
        //            //else
        //            //    Frequency.Add(j, freq[j]);
        //            if (Frequency.TryGetValue(j, out var fv))
        //                Frequency[j] = fv + freq[j];
        //            else
        //                Frequency.Add(j, freq[j]);
        //    }
        //});
        #endregion

        // 261111Cl 画素ごとには指数 k = (uint)Math.Log(I, 1.2) (旧式と同じ式) だけを求め、スレッドごとの int[] で数える。
        //          キー (uint)Math.Pow(1.2, k) は最後に k ごとに 1 回だけ計算し、同じキーになる k は合算する (旧実装と同じ集計結果)。
        //          .NET 9 以降の飽和変換により: NaN・負・0・0<I<1 → k=0 → キー 1、+∞ → k=uint.MaxValue → キー uint.MaxValue。 (← 261111Cl fmt: この 2 行は下の変更で .NET 8 の区分に戻した)
        //          1.2^k は k≥122 で uint の範囲を超え、キーは uint.MaxValue に飽和する。よって k≥kMax(=255) は 1 つのビンにまとめても結果は同じ。
        // 261111Cl 変更 (作者承認・.NET 8 以前の区分に戻す): 2 か所の (uint)double を、.NET 8 以前の x64 (RyuJIT) の変換を明示的に書いたものに置き換える。
        //          旧 RyuJIT は x64 で double→uint を「64bit 整数への切り捨て変換 (cvttsd2si r64) の下位 32bit」として出力していた。
        //          cvttsd2si は NaN と long の範囲外 (|x| ≥ 2^63) で 0x8000000000000000 を返すので、その下位 32bit は 0。よって
        //          旧の (uint)x = (NaN または |x| ≥ 2^63) ? 0 : unchecked((uint)(long)x)  (-2^63 ちょうども下位 32bit は 0 で同じ)。
        //          これで: I が NaN・0 以下・+∞ → log は NaN か ±∞ → k=0 → キー 1。log が (-1, 0) (I がおよそ 1/1.2 〜 1) → k=0 → キー 1。
        //          log ≦ -1 (0 < I ≦ およそ 1/1.2。境目は Math.Log の丸めで決まる) → k = 2^32 - m (巨大) → 1.2^k = +∞ → キー 0。
        //          I ≧ 1 → k = floor(log) (0〜3893)。キーは 1.2^k < 2^63 (k ≦ 239) なら long へ切り捨てた値の下位 32bit (k ≧ 122 は 2^32 で折り返す)、k ≧ 240 は 0。
        //          k ≧ kMax(=255) のビン (巨大な k を含む) は全部キー 0 (1.2^255 ≈ 1.5e20 ≧ 2^63) なので、1 つのビンにまとめても結果は同じ。
        const int kMax = 255;
        var intensity = Intensity;
        var total = new int[kMax + 1];
        Parallel.For(0, thread, i =>
        {
            int start = intensity.Length / thread * i;
            int end = i == thread - 1 ? intensity.Length : intensity.Length / thread * (i + 1);
            var counts = new int[kMax + 1];
            for (int j = start; j < end; j++)
            {
                //counts[Math.Min((uint)Math.Log(intensity[j], unit), (uint)kMax)]++;
                var lg = Math.Log(intensity[j], unit);// 261111Cl 変更: 下の (uint) を .NET 8 以前の x64 の変換で
                counts[Math.Min(lg is >= -9223372036854775808.0 and < 9223372036854775808.0 ? unchecked((uint)(long)lg) : 0u, (uint)kMax)]++;
            }
            lock (lockObj)
                for (int k = 0; k <= kMax; k++)
                    total[k] += counts[k];
        });
        for (int k = 0; k <= kMax; k++)
            if (total[k] > 0)
            {
                //uint value = (uint)Math.Pow(unit, k);
                var pw = Math.Pow(unit, k);// 261111Cl 変更: 下の (uint) を .NET 8 以前の x64 の変換で (k ≧ 122 は折り返し、k ≧ 240 と +∞ は 0)
                uint value = pw is >= -9223372036854775808.0 and < 9223372036854775808.0 ? unchecked((uint)(long)pw) : 0u;
                Frequency[value] = Frequency.TryGetValue(value, out var fv) ? fv + total[k] : total[k];
            }
    }
    #endregion

    //傾き補正係数を計算
    public static void SetTiltParameter()
    {
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        TanKsi = Math.Tan(IP!.ksi);
        // 261230Cl 変更前
        //var (sinTau, cosTau) = Math.SinCos(IP.tau);
        //var (sinPhi, cosPhi) = Math.SinCos(IP.phi);
        //SinTau = sinTau;
        //CosTau = cosTau;
        //SinPhi = sinPhi;
        //CosPhi = cosPhi;
        (SinTau, CosTau) = Math.SinCos(IP.tau); // 261230Cl 変更
        (SinPhi, CosPhi) = Math.SinCos(IP.phi);
        Numer1 = CosPhi * SinPhi - CosPhi * CosTau * SinPhi;
        Numer2 = CosPhi * CosPhi + CosTau * SinPhi * SinPhi;
        Numer3 = CosPhi * CosPhi * CosTau + SinPhi * SinPhi;
        Denom1 = CosPhi * SinTau;
        Denom2 = -SinPhi * SinTau;
    }

    #region Find Spot
    //ピクセルステップの平均値と標準偏差をもとめてスポットを検出する
    public static void FindSpots(IntegralProperty iP, double DeviationFactor)
    {
        int i;

        IP = iP;
        int w = iP.SrcWidth;
        int h = iP.SrcHeight;
        var thread = Environment.ProcessorCount;

        //各スレッドの上限と下限を決める
        yThreadMin = new int[thread];
        yThreadMax = new int[thread];
        int yStep = IP.SrcHeight / thread;
        for (i = 0; i < thread; i++)
        {
            yThreadMin[i] = i * yStep;
            yThreadMax[i] = (i + 1) * yStep;
        }
        yThreadMax[thread - 1] = IP.SrcHeight;

        //まずどのピクセルがどのステップに属するかを決める
        var r = new int[IP.SrcHeight * IP.SrcWidth];
        var rMax = int.MinValue;
        var tempRMax = new int[thread];
        SetTiltParameter();

        Parallel.For(0, thread, i => FindSpotsThread0(yThreadMin[i], yThreadMax[i], ref r, ref tempRMax[i]));


        //rMaxの最大値をきめる
        rMax = tempRMax.Max();

        if (rMax == 0)
            return;

        rMax++;

        //Profile(各ステップごとの強度)とPixels(各ステップに寄与したピクセル数)を作成
        double[][] tempSumOfIntensity = new double[thread][];
        double[][] tempSumOfIntensitySquare = new double[thread][];
        double[][] tempContributedPixels = new double[thread][];
        for (i = 0; i < thread; i++)
        {
            tempSumOfIntensity[i] = new double[rMax];
            tempSumOfIntensitySquare[i] = new double[rMax];
            tempContributedPixels[i] = new double[rMax];
        }
        //ここからスレッド1起動
        Parallel.For(0, thread, i => FindSpotsThread1(yThreadMin[i], yThreadMax[i], r, ref tempSumOfIntensity[i], ref tempSumOfIntensitySquare[i], ref tempContributedPixels[i]));

        //Thread1の結果をまとめる
        double[] ContributedPixels = new double[rMax];
        double[] SumOfIntensity = new double[rMax];
        double[] SumOfIntensitySquare = new double[rMax];
        for (i = 0; i < rMax; i++)
            for (int t = 0; t < thread; t++)
            {
                SumOfIntensity[i] += tempSumOfIntensity[t][i];
                SumOfIntensitySquare[i] += tempSumOfIntensitySquare[t][i];
                ContributedPixels[i] += tempContributedPixels[t][i];
            }

        //標準偏差をもとめる
        double tempDeviation, tempAverage;
        double[] OverLimit = new double[rMax];
        double[] UnderLimit = new double[rMax];
        for (i = 0; i < rMax; i++)
            if (ContributedPixels[i] < 2.0)
            {
                //OverLimit[i] = 0; // 261204Cl 変更前 (2 行。画素が 2 個未満の輪では、強度が正の画素をすべてスポットにしていた)
                //UnderLimit[i] = 0;
                // 261204Cl 変更: 画素が 2 個未満の輪は標準偏差が求まらないので、スポットを探さない。扇形の領域は少しでも重なる画素を含むようになり、
                //   細い扇形では輪ごとに画素が 1 個のことが多い。以前の扱いでは、その画素がすべてスポットになり (周りもマスク)、プロファイルがまた全部 0 になった。
                //   画素が 2〜10 個ほどの輪でも、平均 + DeviationFactor σ を超える画素は数学的にほとんど出ないので、これで振る舞いがそろう
                OverLimit[i] = double.PositiveInfinity;
                UnderLimit[i] = double.NegativeInfinity;
            }
            else
            {
                tempDeviation = DeviationFactor * Math.Sqrt(
                    (ContributedPixels[i] * SumOfIntensitySquare[i] - SumOfIntensity[i] * SumOfIntensity[i])
                    / ContributedPixels[i] / (ContributedPixels[i] - 1)
                    );
                tempAverage = SumOfIntensity[i] / ContributedPixels[i];
                OverLimit[i] = tempAverage + tempDeviation;
                UnderLimit[i] = tempAverage - tempDeviation;
            }
        int n = 0;
        int total = w * h;
        int maskArea = 3;
        for (int p = 0; p < total; p++)
        {
            //if (!IsSpots[n] && !IsOutsideOfIntegralRegion[n]) // 261111Cl 変更前
            if (!IsSpots[n] && !IsOutsideOfIntegralRegion[n] && r[n] >= 0) // 261111Cl 番兵 -1 (半径が有限でない画素) は除く
                if (Intensity[n] > OverLimit[r[n]])
                {
                    IsSpots[n] = true;

                    for (i = -maskArea; i <= maskArea; i++)
                        for (int j = -maskArea; j <= maskArea; j++)
                        {
                            if (i * i + j * j < maskArea * maskArea)
                                //if (n + i + j * w >= 0 && n + i + j * w < total)
                                if ((uint)(n % w + i) < (uint)w && n + i + j * w >= 0 && n + i + j * w < total) // 260718Cl: x 方向の境界チェックが無く、画像左右端のスポットで前後の行の反対端画素を誤マスクしていた (水平ラップアラウンド) ため列境界条件を追加
                                    IsSpots[n + i + j * w] = true;
                        }
                }
            n++;
        }
    }

    //private delegate void FindSpotsThread0Delegate(int yMin, int yMax, ref int[] r, ref int rMax);

    public static void FindSpotsThread0(int yMin, int yMax, ref int[] r, ref int rMax)
    {
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        double centerX = IP!.CenterX;
        double centerY = IP.CenterY;
        rMax = ushort.MinValue;
        double X, Y, tempY2TanKsi, numer4, tempY2numer1, tempY2numer3, tempY2denom1plusFD, tempX, tempY2;
        double FD = IP.FilmDistance;
        double pixX = IP.PixSizeX;
        double pixY = IP.PixSizeY;
        int i, j;
        int w = IP.SrcWidth;
        int n = yMin * IP.SrcWidth; ;
        for (j = yMin; j < yMax; j++)
        {
            tempY2 = (j - centerY) * pixY;
            tempY2TanKsi = tempY2 * TanKsi;
            tempY2numer1 = tempY2 * Numer1;
            tempY2numer3 = tempY2 * Numer3;
            tempY2denom1plusFD = tempY2 * Denom1 + FD;

            for (i = 0; i < w; i++)
            {
                tempX = (i - centerX) * pixX + tempY2TanKsi;
                numer4 = FD / (tempY2denom1plusFD + tempX * Denom2);
                X = tempY2numer1 * numer4 + tempX * Numer2 * numer4;
                Y = tempX * Numer1 * numer4 + tempY2numer3 * numer4;

                //r[n] = (ushort)(Math.Sqrt(X * X + Y * Y) / pixX + 0.5); // 261111Cl 変更前
                // 261111Cl NaN ガード: 半径が有限でない画素は番兵 -1 にして、統計 (FindSpotsThread1) とスポット判定から外す
                //          (旧: (ushort)NaN は 0 になり、中心のビン 0 に黙って入っていた)
                double rr = Math.Sqrt(X * X + Y * Y) / pixX + 0.5;
                r[n] = double.IsFinite(rr) ? (ushort)rr : -1;
                if (rMax < r[n])
                    rMax = r[n];
                n++;
            }
        }
    }

    //260712Cl 削除: ソリューション内で未参照のデッドコード (FindSpotsThread1 は Parallel.For のラムダから直接呼ばれる。対の FindSpotsThread0Delegate は既にコメントアウト済み)
    //private delegate void FindSpotsThread1Delegate(int yMin, int yMax, int[] r, ref double[] SumOfIntensity, ref double[] SumOfIntensitySquare, ref double[] pixels);

    public static void FindSpotsThread1(int yMin, int yMax, int[] r, ref double[] SumOfIntensity, ref double[] SumOfIntensitySquare, ref double[] pixels)
    {
        int i, j;
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        int w = IP!.SrcWidth;
        int n = yMin * IP.SrcWidth; ;
        for (j = yMin; j < yMax; j++)
            for (i = 0; i < w; i++)
            {
                //if (!IsSpots[n] && !IsOutsideOfIntegralRegion[n]) // 261111Cl 変更前
                if (!IsSpots[n] && !IsOutsideOfIntegralRegion[n] && r[n] >= 0) // 261111Cl 番兵 -1 (半径が有限でない画素) は除く
                {
                    SumOfIntensity[r[n]] += Intensity[n];
                    SumOfIntensitySquare[r[n]] += Intensity[n] * Intensity[n];
                    pixels[r[n]]++;
                }
                n++;
            }
    }
    #endregion

    #region 画像の回転・反転
    /// <summary>画像を、反転、回転させる. rotateは0: 無回転、1:90度回転, 2: 180度回転、 3: 270度回転</summary>
    public static double[] FlipAndRotate(double[] src, int width, bool flipV, bool flipH, int rotate)
    {
        int height = src.Length / width;
        var flag = (flipV ? 2 : 0) + (flipH ? 1 : 0);
        if (flag == 0 && rotate == 0)
            return [.. src];
        else
        {
            #region 261111Cl 変更前 (画素ごとに Func を 2 回呼び、タプルを経由していた)
            //Func<int, int, (int x, int y)> convertIndexFlip = flag switch
            //{
            //    0 => (w, h) => (w, h),
            //    1 => (w, h) => (width - w - 1, h),
            //    2 => (w, h) => (w, height - h - 1),
            //    _ => (w, h) => (width - w - 1, height - h - 1)
            //};

            //Func<(int x, int y), int> convertIndexRotate = rotate switch
            //{
            //    0 => p => width * p.y + p.x,
            //    1 => p => height * p.x + height - p.y - 1,
            //    2 => new Func<(int x, int y), int>(p => (height - p.y - 1) * width + (width - p.x - 1)),
            //    _ => p => height * (width - p.x - 1) + p.y
            //};


            //var result = GC.AllocateUninitializedArray<double>(src.Length);
            //if (flag != 0 || rotate != 0)
            //    for (int h = 0; h < height; h++)
            //        for (int w = 0; w < width; w++)
            //            result[convertIndexRotate(convertIndexFlip(w, h))] = src[h * width + w];
            //return result;
            #endregion

            // 261111Cl 反転・回転の 8 通りとも、転送先の添字は dest = base + sx*x + sy*y の線形式になる。
            //          反転後の座標を fx = fx0 + ax*x, fy = fy0 + ay*y と置き、旧 convertIndexRotate の式へ代入して base/sx/sy を求める。
            var result = GC.AllocateUninitializedArray<double>(src.Length);
            if (width <= 0 || height <= 0)
            {
                result.AsSpan().Clear(); // 旧実装は書き込みなし (未初期化のまま) だった
                return result;
            }
            var (fx0, ax) = (flag & 1) != 0 ? (width - 1, -1) : (0, 1); // 左右反転 (flipH)
            var (fy0, ay) = (flag & 2) != 0 ? (height - 1, -1) : (0, 1); // 上下反転 (flipV)
            var (baseIndex, sx, sy) = rotate switch
            {
                0 => (width * fy0 + fx0, ax, width * ay),                                  // width * fy + fx
                1 => (height * fx0 + height - fy0 - 1, height * ax, -ay),                  // height * fx + height - fy - 1
                2 => ((height - fy0 - 1) * width + (width - fx0 - 1), -ax, -width * ay),   // (height - fy - 1) * width + (width - fx - 1)
                _ => (height * (width - fx0 - 1) + fy0, -height * ax, ay)                  // height * (width - fx - 1) + fy
            };
            Parallel.For(0, height, h =>
            {
                var srcRow = src.AsSpan(h * width, width);
                int d = baseIndex + sy * h;
                if (sx == 1)
                    srcRow.CopyTo(result.AsSpan(d, width));
                else if (sx == -1)
                {
                    var dst = result.AsSpan(d - width + 1, width);
                    srcRow.CopyTo(dst);
                    dst.Reverse();
                }
                else
                    for (int w = 0; w < width; w++)
                        result[d + sx * w] = srcRow[w];
            });
            // src.Length が width で割り切れないとき、末尾の余りは旧実装では未初期化のまま返っていた。ゼロで埋める。
            result.AsSpan(width * height).Clear();
            return result;
        }
    }
    #endregion

    #region 偏光補正
    public static double[] CorrectPolarization(int rotate, double[]? intensity = null)
    {
        intensity ??= Intensity;

        SetTiltParameter();

        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        double fd = IP!.FilmDistance, fd2 = fd * fd;
        double sizeX = IP.PixSizeX, sizeY = IP.PixSizeY;
        double centX = IP.CenterX, centY = IP.CenterY;

        //補正式は、Icorr = I / (sin(kai)^2 + cos(kai)^2 * cos(2th)^2 )
        // sin(kai)^2 = y^2 /  (x^2 + y^2)
        // cos(2th)^2 = fd^2 / (x^2 + y^2 + fd^2)
        // cos(kai)^2 = x^2 / (x^2 + y^2)
        //まとめると分母の部分は、 1 - x2 / (x2 + y2 + fd2))

        //20190906追記
        //補正式は、Icorr = I / (sin(kai)^2 + cos(kai)^2 * cos(2th)^2 ) / cos(2th)

        //260712Cl 全画素で呼ばれるループ不変の Func デリゲート (JIT インライン化を阻害) を、ループ外の bool 分岐に置換。
        //         演算内容・順序は同一なので結果はビット一致。574行「Parallel.Forを使わないほうが早い」の直列方針は維持。
        //旧: Func<double, double, double> coeff1 = rotate == 0 || rotate == 2 ?
        //        (x2, y2) => 2 * (y2 + fd2) / (x2 + y2 + 2 * fd2) :
        //        (x2, y2) => 2 * (x2 + fd2) / (x2 + y2 + 2 * fd2);
        bool horizontal = rotate == 0 || rotate == 2;

        var result = new double[intensity.Length];
        //Parallel.Forを使わないほうが早い
        int i = 0;
        for (int pixY = 0; pixY < SrcImgSize.Height; pixY++)
        {
            double tempY = (pixY - centY) * sizeY;
            double temp4 = tempY * Denom1 + fd;
            double temp5 = tempY * Numer1;
            double temp6 = tempY * Numer3;
            double temp7 = tempY * TanKsi;

            if (IP.Camera == IntegralProperty.CameraEnum.Gandolfi) // 261130Cl 追加: 円筒では散乱方向 (X, Y, Z) から直接求める (平面の式と同じ係数を Z²/fd² 倍した形)
            {
                for (int pixX = 0; pixX < SrcImgSize.Width; pixX++, i++)
                {
                    var (X, Y, Z) = convertGandolfi(pixX, pixY);
                    double X2 = X * X, Y2 = Y * Y, Z2 = Z * Z;
                    result[i] = intensity[i] / (2 * ((horizontal ? Y2 : X2) + Z2) / (X2 + Y2 + 2 * Z2));
                }
                continue;
            }

            for (int pixX = 0; pixX < SrcImgSize.Width; pixX++)
            {
                double tempX = (pixX - centX) * sizeX + temp7;
                double temp8 = fd / (temp4 + tempX * Denom2);
                double x = (temp5 + tempX * Numer2) * temp8;
                double y = (tempX * Numer1 + temp6) * temp8;
                double x2 = x * x, y2 = y * y;
                double coeff = horizontal ? 2 * (y2 + fd2) / (x2 + y2 + 2 * fd2) : 2 * (x2 + fd2) / (x2 + y2 + 2 * fd2);
                result[i] = intensity[i] / coeff;// *coeff2(x * x, y * y);
                i++;
            }
        }
        return result;
    }
    #endregion

    #region SetMask

    //static bool[] tempArray = new bool[1];

    /// <summary>
    /// スポットや閾値超のピクセルをマスクする関数
    /// このメソッドの前に適切にIsOutsideOfIntegralRegionとIsOutsideOfIntegralPropertyが設定されている必要がある。(261230Cl 訂正)
    /// </summary>
    public static void SetMask(bool OmitSpots, bool OmitTheresholdMin, bool OmitTheresholdMax)
    {
       
        if (IsValid.Length != IsOutsideOfIntegralRegion.Length)
            return;

        var len = IsOutsideOfIntegralRegion.Length;

        //260712Cl Enumerable.Repeat 初期化 + 最大4回の全画素パスを1パスに融合 (bool 演算のみで結果は完全同一、メモリ帯域を節約)。
        //         Omit* フラグは反復間不変で JIT の分岐予測によりほぼゼロコスト。
        //旧:
        //IsValid = [..Enumerable.Repeat(true, len)] ;
        //if (OmitSpots)
        //{
        //    for (int i = 0; i < len; i++)
        //        if (IsOutsideOfIntegralRegion[i] || IsOutsideOfIntegralProperty[i] || IsSpots[i])
        //            IsValid[i] = false;
        //}
        //else
        //{
        //    for (int i = 0; i < len; i++)
        //        if (IsOutsideOfIntegralRegion[i] || IsOutsideOfIntegralProperty[i])
        //            IsValid[i] = false;
        //}
        //if (OmitTheresholdMin)
        //    for (int i = 0; i < len; i++)
        //        if (IsThresholdUnder[i])
        //            IsValid[i] = false;
        //if (OmitTheresholdMax)
        //    for (int i = 0; i < len; i++)
        //        if (IsThresholdOver[i])
        //            IsValid[i] = false;
        // 261111Cl 参照する配列がすべて len 以上あるときは、IsValid (長さは上で一致を確認済み) をその場で書き換え、
        //          Vector<byte> で論理和をとる。どれかが短い・null のときは、旧来のスカラー版 (下) で例外の出方まで旧来どおりにする。
        //          bool の中身は 0/1 を仮定しない (0 以外を true とみなす C# の bool 演算と同じ)。出力は 0/1。
        if (IsOutsideOfIntegralRegion is { } region && IsOutsideOfIntegralProperty is { } property && property.Length >= len
            && (!OmitSpots || IsSpots is { } s0 && s0.Length >= len)
            && (!OmitTheresholdMin || IsThresholdUnder is { } u0 && u0.Length >= len)
            && (!OmitTheresholdMax || IsThresholdOver is { } o0 && o0.Length >= len))
        {
            var dst = System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(IsValid.AsSpan(0, len));
            var r = System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(region.AsSpan(0, len));
            var p = System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(property.AsSpan(0, len));
            var s = OmitSpots ? System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(IsSpots.AsSpan(0, len)) : default;
            var u = OmitTheresholdMin ? System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(IsThresholdUnder.AsSpan(0, len)) : default;
            var o = OmitTheresholdMax ? System.Runtime.InteropServices.MemoryMarshal.Cast<bool, byte>(IsThresholdOver.AsSpan(0, len)) : default;
            int i = 0;
            if (System.Numerics.Vector.IsHardwareAccelerated)
            {
                int vc = System.Numerics.Vector<byte>.Count;
                for (; i <= len - vc; i += vc)
                {
                    var v = new System.Numerics.Vector<byte>(r[i..]) | new System.Numerics.Vector<byte>(p[i..]);
                    if (OmitSpots) v |= new System.Numerics.Vector<byte>(s[i..]);
                    if (OmitTheresholdMin) v |= new System.Numerics.Vector<byte>(u[i..]);
                    if (OmitTheresholdMax) v |= new System.Numerics.Vector<byte>(o[i..]);
                    (System.Numerics.Vector.Equals(v, System.Numerics.Vector<byte>.Zero) & System.Numerics.Vector<byte>.One).CopyTo(dst[i..]);
                }
            }
            for (; i < len; i++)
                dst[i] = (r[i] | p[i] | (OmitSpots ? s[i] : 0) | (OmitTheresholdMin ? u[i] : 0) | (OmitTheresholdMax ? o[i] : 0)) == 0 ? (byte)1 : (byte)0;
            return;
        }
        var valid = new bool[len];
        for (int i = 0; i < len; i++)
            valid[i] = !(IsOutsideOfIntegralRegion[i] || IsOutsideOfIntegralProperty[i]
                      || (OmitSpots && IsSpots[i])
                      || (OmitTheresholdMin && IsThresholdUnder[i])
                      || (OmitTheresholdMax && IsThresholdOver[i]));
        IsValid = valid;
    }

    /// <summary>
    /// 261130Cl 追加: 積分領域 (矩形・扇形・端)、スポット、しきい値だけで決めた有効画素の配列を新しく作って返す。
    /// SetMask と違い、1D の積分角度範囲 (IsOutsideOfIntegralProperty) は使わず、IsValid も書き換えない (切り開き画像は自分の 2θ 範囲に従う)
    /// </summary>
    public static bool[] GetValidPixelsInRegion(bool omitSpots, bool omitThresholdMin, bool omitThresholdMax)
    {
        var valid = new bool[IsOutsideOfIntegralRegion.Length];
        for (int i = 0; i < valid.Length; i++)
            valid[i] = !(IsOutsideOfIntegralRegion[i] || (omitSpots && IsSpots[i]) || (omitThresholdMin && IsThresholdUnder[i]) || (omitThresholdMax && IsThresholdOver[i]));
        return valid;
    }

    #endregion

    #region SetInsideArea
    /// <summary>
    /// 積分領域以外をマスクする関数　マスクするのは、次の三点
    /// ・指定した矩形あるいはセクター外の領域　
    /// ・エッジ領域　
    /// ・積分角度範囲に含まれない領域
    /// </summary>
    /// <param name="IP">IPのプロパティ</param>
    /// <param name="calcRegion">指定した矩形あるいはセクター外の領域を計算するかどうか</param>
    /// <param name="calcEdge">エッジ領域を計算するかどうか</param>
    /// <param name="calcProperty">積分角度範囲に含まれない領域を計算するかどうか</param>
    public static void SetInsideArea(IntegralProperty IP, bool calcRegion = true, bool calcEdge = true, bool calcProperty = true)
    {
        // 261217Cl 追加 (N2-23): 引数の幾何を static の IP にする (FindSpots・GetConcenrticProfile などと同じ)。以前は領域を引数で、画素の四隅を
        //   static の IP で求めていて、static の IP が未設定なら NRE、引数と違えば 2 つの幾何が混ざった (IPAnalyzer は同じものを渡す)
        Ring.IP = IP;
        var thread = Environment.ProcessorCount;
        if (calcRegion)
        {
            RegionSector = GetSectorRegion(IP); // 261204Cl 追加: 領域を作る扇形を覚え、積分の核はこれで画素を切る (矩形・全周なら切らない)
            RegionGeometry = Ring.IP?.Clone(); // 261204Cl 追加: 扇形の画素は、static の IP の幾何で決める (下の SetTiltParameter と ConvertCoordinateFromDetectorToRealSpace)
            //IsOutsideOfIntegralRegion.Clear();
            if (IP.IsRectangle && IP.IsFull)
                IsOutsideOfIntegralRegion=new bool[IP.SrcWidth * IP.SrcHeight];
            else
            {
                IsOutsideOfIntegralRegion=Enumerable.Repeat(true, IP.SrcWidth * IP.SrcHeight).ToArray();

                int Height = IP.SrcHeight;
                int Width = IP.SrcWidth;

                var CenterX = IP.CenterX;
                var CenterY = IP.CenterY;
                var Band = IP.RectangleBand;
                if (IP.IsRectangle)
                #region Rectangleモードのとき
                {
                    bool IsXY = false;
                    double tan = Math.Tan(IP.RectangleAngle);
                    var (sin, cos) = Math.SinCos(IP.RectangleAngle);
                    double wx = Math.Abs(Band / sin);
                    double wy = Math.Abs(IP.RectangleBand / cos);
                    double cx, cy;
                    if (Math.Abs(tan) > 1)
                        IsXY = true;//縦方向に近い場合はTrue
                    int jWidth;
                    int startI, endI, midI;
                    int startJ, endJ, midJ;
                    if (IsXY)
                    {
                        double MinusCenterYPerTanPlusCenterX = -CenterY / tan + CenterX;

                        if (IP.RectangleIsBothSide)
                        {//IsXYがTrueで全直線モード
                            for (int j = 0; j < Height; j++)
                            {
                                cx = j / tan + MinusCenterYPerTanPlusCenterX;
                                startI = Math.Max(0, (int)(cx - wx + 0.5));
                                endI = Math.Min(Width, (int)(cx + wx + 1.5));
                                jWidth = j * Width;
                                for (int i = startI; i < endI; i++)//バンドの内側のとき
                                    IsOutsideOfIntegralRegion[i + jWidth] = false;
                            }
                        }
                        else
                        {//IsXYがTrueで半直線モード
                            double CenterXPerTanPlusCenterY = CenterX / tan + CenterY;
                            if (sin > 0)//下に伸びた半直線のときは
                            {
                                startJ = Math.Max(0, (int)(CenterY - Band * Math.Abs(cos) + 0.5));//スタート地点
                                midJ = (int)(CenterY + Band * Math.Abs(cos) + 0.5);//中間地点
                                for (int j = startJ; j < Height; j++)
                                {
                                    cx = j / tan + MinusCenterYPerTanPlusCenterX;
                                    startI = Math.Max(0, (int)(cx - wx + 0.5));
                                    endI = Math.Min(Width, (int)(cx + wx + 1.5));
                                    jWidth = j * Width;
                                    if (j > midJ)
                                        for (int i = startI; i < endI; i++)//バンドの内側のとき
                                            IsOutsideOfIntegralRegion[i + jWidth] = false;
                                    else
                                        for (int i = startI; i < endI; i++)//バンドの内側のとき
                                            if (j + i / tan > CenterXPerTanPlusCenterY)
                                                IsOutsideOfIntegralRegion[i + jWidth] = false;
                                }
                            }
                            else//上に伸びた半直線のときは
                            {
                                midJ = (int)(CenterY - Band * Math.Abs(cos) + 0.5);
                                endJ = Math.Min(Height, (int)(CenterY + Band * Math.Abs(cos) + 0.5));
                                for (int j = 0; j < endJ; j++)
                                {
                                    cx = j / tan + MinusCenterYPerTanPlusCenterX;
                                    startI = Math.Max(0, (int)(cx - wx + 0.5));
                                    endI = Math.Min(Width, (int)(cx + wx + 1.5));
                                    jWidth = j * Width;
                                    if (j < midJ)
                                        for (int i = startI; i < endI; i++)//バンドの内側のとき
                                            IsOutsideOfIntegralRegion[i + jWidth] = false;
                                    else
                                        for (int i = startI; i < endI; i++)//バンドの内側のとき
                                            if (j + i / tan < CenterXPerTanPlusCenterY)
                                                IsOutsideOfIntegralRegion[i + jWidth] = false;
                                }
                            }
                        }
                    }
                    else//IsXYがFalse
                    {
                        double CenterYMinusTanCenterX = CenterY - tan * CenterX;
                        if (IP.RectangleIsBothSide)
                        {
                            for (int i = 0; i < Width; i++)
                            {
                                cy = tan * i + CenterYMinusTanCenterX;
                                startJ = Math.Max(0, (int)(cy - wy + 0.5));
                                endJ = Math.Min(Height, (int)(cy + wy + 1.5));
                                for (int j = startJ; j < endJ; j++)//バンドの内側のとき
                                    IsOutsideOfIntegralRegion[i + j * Width] = false;
                            }
                        }
                        else
                        {//半直線モードのとき
                            double CenterYTanPlusCenterX = CenterY * tan + CenterX;

                            if (cos > 0)//右に伸びた半直線のときは
                            {
                                startI = Math.Max(0, (int)(CenterX - Band * Math.Abs(sin) + 0.5));
                                midI = (int)(CenterX + Band * Math.Abs(sin) + 0.5);
                                for (int i = startI; i < Width; i++)
                                {
                                    cy = tan * i + CenterYMinusTanCenterX;
                                    startJ = Math.Max(0, (int)(cy - wy + 0.5));
                                    endJ = Math.Min(Height, (int)(cy + wy + 1.5));
                                    if (i > midI)
                                        for (int j = startJ; j < endJ; j++)//バンドの内側のとき
                                            IsOutsideOfIntegralRegion[i + j * Width] = false;
                                    else
                                        for (int j = startJ; j < endJ; j++)
                                            if (i + j * tan > CenterYTanPlusCenterX)
                                                IsOutsideOfIntegralRegion[i + j * Width] = false;
                                }
                            }
                            else//左に伸びた半直線のときは
                            {
                                midI = (int)(CenterX - Band * Math.Abs(sin) + 0.5);
                                //260712Cl バグ修正: Math.Max→Math.Min (対称な上下ケース 731行 endJ=Math.Min(Height,...) と揃える。
                                //         旧 Math.Max では endI が常に Width 以上になり、右端付近で i が範囲外→隣行の誤書き込み/末尾行で IndexOutOfRange)
                                endI = Math.Min(Width, (int)(CenterX + Band * Math.Abs(sin) + 0.5));
                                for (int i = 0; i < endI; i++)
                                {
                                    cy = tan * i + CenterYMinusTanCenterX;
                                    startJ = Math.Max(0, (int)(cy - wy + 0.5));
                                    endJ = Math.Min(Height, (int)(cy + wy + 1.5));
                                    if (i < midI)
                                        for (int j = startJ; j < endJ; j++)//バンドの内側のとき
                                            IsOutsideOfIntegralRegion[i + j * Width] = false;
                                    else
                                        for (int j = startJ; j < endJ; j++)
                                            if (i + j * tan < CenterYTanPlusCenterX)
                                                IsOutsideOfIntegralRegion[i + j * Width] = false;
                                }
                            }
                        }
                    }
                }

                #endregion Rectangleモードのとき
                else if (IP.SectorEndAngle - IP.SectorStartAngle >= 2 * Math.PI - 1e-9) // 261130Cl 追加: 開始から終了まで 360° 以上の扇形は全周 (下の処理では開始と終了の境界が重なり、領域が空になっていた)
                    Array.Clear(IsOutsideOfIntegralRegion);
                else
                #region Sectorモードのとき

                {
                    #region 261204Cl 変更前 (画素の中心が扇形に入るかどうかだけで決めていた。弧の幅が画素 1 個に届かない細い扇形では、画素が 1 つも入らずプロファイルが全部 0 になった)
                    ////カイ角を考慮して、StartAngle, EndAngleを設定
                    //double startAngle = ChiRotation == Rotation.Clockwise ? IP.SectorStartAngle : -IP.SectorEndAngle;
                    //double endAngle = ChiRotation == Rotation.Clockwise ? IP.SectorEndAngle : -IP.SectorStartAngle;
                    //if (ChiDirection == Direction.Bottom)
                    //{
                    //    startAngle += Math.PI / 2;
                    //    endAngle += Math.PI / 2;
                    //}
                    //else if (ChiDirection == Direction.Left)
                    //{
                    //    startAngle += Math.PI;
                    //    endAngle += Math.PI;
                    //}
                    //else if (ChiDirection == Direction.Top)
                    //{
                    //    startAngle += Math.PI * 3d / 2d;
                    //    endAngle += Math.PI * 3d / 2d;
                    //}

                    ////startAngle, endAngleを -piからpiの範囲に変換する
                    //while (startAngle > Math.PI) startAngle -= 2 * Math.PI;
                    //while (startAngle < -Math.PI) startAngle += 2 * Math.PI;
                    //while (endAngle > Math.PI) endAngle -= 2 * Math.PI;
                    //while (endAngle < -Math.PI || endAngle < startAngle) endAngle += 2 * Math.PI;

                    ////ピクセル座標x,yを 球面座標に変換するFuncを定義
                    //var (sinStartAngle, cosStartAngle) = Math.SinCos(startAngle);
                    //var (sinEndAngle, cosEndAngle) = Math.SinCos(endAngle);
                    //double X1 = cosStartAngle, Y1 = sinStartAngle;
                    //double X2 = cosEndAngle, Y2 = sinEndAngle;
                    ////260712Cl 条件式の両腕に紛れ込んでいた冗長な自己代入 (func = ...) を削除 (意味は同一)
                    //Func<double, double, bool> func = endAngle - startAngle < Math.PI ?
                    //    (x, y) => x * Y1 - y * X1 < 0 && x * Y2 - y * X2 > 0 :
                    //    (x, y) => x * Y1 - y * X1 < 0 || x * Y2 - y * X2 > 0;

                    //SetTiltParameter();
                    //Parallel.For(0, Height, j =>
                    //{
                    //    for (int i = 0; i < Width; i++)
                    //    {
                    //        var (X, Y, Z) = ConvertCoordinateFromDetectorToRealSpace(i, j);
                    //        if (func(X, Y))
                    //            IsOutsideOfIntegralRegion[i + j * Width] = false;
                    //    }
                    //});
                    #endregion
                    // 261204Cl 変更: 画素 (四隅を結ぶ四角形) が扇形に少しでも重なれば領域に入れる。扇形に入る割合は、積分の側で画素を扇形の境界で切って数える
                    //   (GetProfileThreadWithTiltCorrectionNew・GetProfileThreadWithTiltCorrection・GetRadialProfile)。画面の表示 (Filter4) も、この画素を領域の中として描く
                    var sector = RegionSector; // = GetSectorRegion(IP)
                    SetTiltParameter();
                    if (!sector.Active)
                        Array.Clear(IsOutsideOfIntegralRegion); // 全周 (上で済んでいるはずだが念のため)
                    else if (sector.Width > 0) // 幅 0 (開始 = 終了) は領域が空のまま
                    {
                        // 画素の中心から四隅までの距離の上限 (mm)。境界の半直線から中心がこれより遠い画素は、中心だけで決まる (pixelSectorFraction)。
                        // 四隅を求める幾何 (static の IP。引数の IP と同じものが渡される) の画素で求める
                        double h = 0.5 * Math.Sqrt(Math.Pow(Ring.IP!.PixSizeX + Ring.IP.PixSizeY * Math.Abs(TanKsi), 2) + Ring.IP.PixSizeY * Ring.IP.PixSizeY);
                        var (sinA, cosA) = Math.SinCos(sector.Start);
                        var (sinB, cosB) = Math.SinCos(sector.Start + sector.Width);
                        Parallel.For(0, Height, j =>
                        {
                            Span<(double X, double Y)> quad = stackalloc (double X, double Y)[4];
                            for (int i = 0; i < Width; i++)
                                if (pixelSectorFraction(sector, i, j, h, sinA, cosA, sinB, cosB, quad) > 0)
                                    IsOutsideOfIntegralRegion[i + j * Width] = false;
                        });
                    }
                }

                #endregion Sectorモードのとき
            }
        }

        if (calcEdge)
        #region エッジを除去するとき

        {
            if (IP.DoesExcludeEdge)
            {
                int n = IP.Edge;
                //上辺
                for (int i = 0; i < Ring.IP!.SrcHeight && i < n; i++)
                    for (int j = 0; j < Ring.IP.SrcWidth; j++)
                        IsOutsideOfIntegralRegion[(i * Ring.IP.SrcWidth) + j] = true;
                //下辺
                for (int i = Math.Max(0, Ring.IP.SrcHeight - n); i < Ring.IP.SrcHeight; i++)
                    for (int j = 0; j < Ring.IP.SrcWidth; j++)
                        IsOutsideOfIntegralRegion[(i * Ring.IP.SrcWidth) + j] = true;
                //左辺
                for (int j = 0; j < Ring.IP.SrcWidth && j < n; j++)
                    for (int i = 0; i < Ring.IP.SrcHeight; i++)
                        IsOutsideOfIntegralRegion[(i * Ring.IP.SrcWidth) + j] = true;
                //右辺
                for (int j = Math.Max(0, Ring.IP.SrcWidth - n); j < Ring.IP.SrcWidth; j++)
                    for (int i = 0; i < Ring.IP.SrcHeight; i++)
                        IsOutsideOfIntegralRegion[(i * Ring.IP.SrcWidth) + j] = true;
            }
        }
        #endregion エッジを除去するとき

        if (calcProperty)
        #region 積分角度範囲を除去するとき
        {
            IsOutsideOfIntegralProperty=new bool[IP.SrcWidth * IP.SrcHeight];

            //フラットパネルカメラの場合
            if (IP.Camera == IntegralProperty.CameraEnum.FlatPanel)
            {
                SetTiltParameter();

                double startCos, endCos;
                if (IP.ConcentricMode)
                {
                    if (IP.Mode == HorizontalAxis.Angle)
                    {
                        startCos = Math.Cos(IP.StartAngle);
                        endCos = Math.Cos(IP.EndAngle);
                    }
                    else if (IP.Mode == HorizontalAxis.Length)
                    {
                        startCos = IP.FilmDistance / Math.Sqrt(IP.StartLength * IP.StartLength + IP.FilmDistance * IP.FilmDistance);
                        endCos = IP.FilmDistance / Math.Sqrt(IP.EndLength * IP.EndLength + IP.FilmDistance * IP.FilmDistance);
                    }
                    else
                    {
                        if (IP.WaveLength / 2.0 / IP.StartDspacing > 1.0)
                            endCos = -1;
                        else
                            endCos = Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / IP.StartDspacing));

                        startCos = Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / IP.EndDspacing));
                    }
                }
                else
                {
                    if (IP.Mode == HorizontalAxis.Angle)
                    {
                        //startCos = Math.Cos(IP.RadialRadiusAngle - IP.RadialRadiusAngleRange); // 261231Cl 変更前
                        startCos = Math.Cos(Math.Max(0, IP.RadialRadiusAngle - IP.RadialRadiusAngleRange)); // 261231Cl 変更: 2θ − 半幅 が負のときは中心 (0°) から
                        endCos = Math.Cos(IP.RadialRadiusAngle + IP.RadialRadiusAngleRange);
                    }
                    else
                    {
                        //startCos = Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing + IP.RadialRadiusDspacingRange / 2))); // 261124Cl 変更前
                        //endCos = Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing - IP.RadialRadiusDspacingRange / 2)));
                        // 261124Cl 修正 (所見 3): 積分 (GetRadialProfile) と UI は d ± 半幅。画素の除外だけ半幅の半分になっていたのを揃える。
                        //          内側の境界 d − 半幅 が λ/2 以下なら、角度モードの同心円と同じく上限なし (cos = −1)
                        startCos = Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing + IP.RadialRadiusDspacingRange)));
                        double dInner = IP.RadialRadiusDspacing - IP.RadialRadiusDspacingRange;
                        endCos = dInner > IP.WaveLength / 2.0 ? Math.Cos(2 * Math.Asin(IP.WaveLength / 2.0 / dInner)) : -1;
                    }
                }
                double endCos2 = endCos * endCos, startCos2 = startCos * startCos;

                if (startCos < 0) startCos2 = -startCos2;
                if (endCos < 0) endCos2 = -endCos2;

                //double centerX = IP.CenterX, centerY = IP.CenterY, pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY, // 261230Cl 変更前 (startAngle・stepAngle は未使用)
                //    startAngle = IP.StartAngle, stepAngle = IP.StepAngle, fd = IP.FilmDistance;
                double centerX = IP.CenterX, centerY = IP.CenterY, pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY, fd = IP.FilmDistance; // 261230Cl 変更

                int width = IP.SrcWidth, height = IP.SrcHeight;

                for(int j=0; j<height; j++)
                //Parallel.For(0, height, j =>
                {
                    var tempY = (j - centerY) * pixSizeY;//IP平面上の座標系におけるY位置
                    var tempY2TanKsi = tempY * TanKsi;
                    var numer1TempY = Numer1 * tempY;
                    var numer3TempY = Numer3 * tempY;
                    var denom1tempYFD = Denom1 * tempY + fd;
                    var jWidth = j * width;

                    for (int i = 0; i < width; i++)
                    {
                        var tempX = (i - centerX) * pixSizeX + tempY2TanKsi;//IP平面上の座標系におけるX位置
                        //以下のx,y,zがピクセル中心の空間位置
                        var x = Numer2 * tempX + numer1TempY;
                        var y = Numer1 * tempX + numer3TempY;
                        var z = Denom2 * tempX + denom1tempYFD;

                        var cos2 = z > 0 ? z * z / (x * x + y * y + z * z) : -z * z / (x * x + y * y + z * z);

                        if (startCos2 < cos2 || cos2 < endCos2)
                            IsOutsideOfIntegralProperty[i + jWidth] = true;
                    }
                }
                //);
            }//フラットパネルモードここまで
             //Gandolfiモードの時
            else
            {
                SetTiltParameter();
                double centerX = IP.CenterX, centerY = IP.CenterY;
                double pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY;
                int width = IP.SrcWidth;
                double r = IP.GandolfiRadius;
                double CL = IP.FilmDistance;

                var m1 = new Matrix3D(CosTau, SinTau * SinPhi, SinTau * CosPhi, 0, CosPhi, -SinPhi, -SinTau, CosTau * SinPhi, CosTau * CosPhi);

                //ピクセル座標を実空間座標に変換するFunc
                var convPixelToReal = new Func<double, double, Vector3DBase>((x, y) => m1 * new Vector3DBase(
                                 Math.Sin((x - centerX) * pixSizeX / r) * r,
                                 pixSizeY * (-y + centerY),
                                 (Math.Cos((x - centerX) * pixSizeX / r) - 1) * r));
                //実空間座標をcos2Θに変換するFunc (261230Cl 訂正)
                var convRealToCos = new Func<Vector3DBase, double>((v) => (v.Z + CL) / Math.Sqrt(v.X * v.X + v.Y * v.Y + (v.Z + CL) * (v.Z + CL)));

                // 261231Cl 変更前 (2 行): ラディアルモードでも、同心円モードの範囲で除外していた
                //double maxCos = Math.Cos(IP.StartAngle);
                //double minCos = Math.Cos(IP.EndAngle);
                // 261231Cl 変更 (作者の決定): ラディアルモードの範囲は、平面の検出器と同じく 2θ または d の ± 半幅
                double startAngle = IP.StartAngle, endAngle = IP.EndAngle;
                if (!IP.ConcentricMode && IP.Mode == HorizontalAxis.Angle)
                    (startAngle, endAngle) = (Math.Max(0, IP.RadialRadiusAngle - IP.RadialRadiusAngleRange), Math.Min(Math.PI, IP.RadialRadiusAngle + IP.RadialRadiusAngleRange));
                else if (!IP.ConcentricMode)
                {
                    double angle(double d) => d > IP.WaveLength / 2.0 ? 2 * Math.Asin(IP.WaveLength / 2.0 / d) : Math.PI; // λ/2 以下の d は回折しない
                    (startAngle, endAngle) = (angle(IP.RadialRadiusDspacing + IP.RadialRadiusDspacingRange), angle(IP.RadialRadiusDspacing - IP.RadialRadiusDspacingRange));
                }
                double maxCos = Math.Cos(startAngle), minCos = Math.Cos(endAngle);

                //積分角度範囲 (StartAngle〜EndAngle) の外の画素を除外する (261230Cl 訂正)
                Parallel.For(0, thread, i =>
                {
                    //260712Cl バグ修正: 切り上げ除算に (旧 IP.SrcHeight/thread は切り捨てで下端 SrcHeight%thread 行が未処理→
                    //         既定 false=積分対象のまま残り、角度範囲外であるべき下端画素が積分に混入していた。FindSpots 355行等の正しい端数処理と揃える)
                    int hUnit = (IP.SrcHeight + thread - 1) / thread;
                    for (int y = hUnit * i; y < Math.Min(hUnit * (i + 1), IP.SrcHeight); y++)
                        for (int x = 0; x < IP.SrcWidth; x++)
                        {
                            var cos = convRealToCos(convPixelToReal(x, y));
                            if (cos < minCos || cos > maxCos)
                                IsOutsideOfIntegralProperty[x + y * IP.SrcWidth] = true;
                        }
                });
            }
        }

        #endregion 積分角度範囲を除去するとき
    }
    /// <summary>ピクセル座標(detX, detY)を実空間座標(X,Y,Z)に変換する。事前にピクセルサイズや、SetTiltParameterが設定されている必要がある。</summary>
    /// <param name="ip">261130Cl 追加: 使う条件。null なら IP と、SetTiltParameter で設定済みの係数。指定したときは静的な状態を読み書きせず、その条件だけで計算する</param>
    //public static (double X, double Y, double Z) ConvertCoordinateFromDetectorToRealSpace(double detX, double detY) // 261130Cl 変更前
    public static (double X, double Y, double Z) ConvertCoordinateFromDetectorToRealSpace(double detX, double detY, IntegralProperty? ip = null)
    {
        double tanKsi = TanKsi, sinTau = SinTau, cosTau = CosTau, sinPhi = SinPhi, cosPhi = CosPhi;
        if (ip != null)
        {
            tanKsi = Math.Tan(ip.ksi);
            (sinTau, cosTau) = Math.SinCos(ip.tau);
            (sinPhi, cosPhi) = Math.SinCos(ip.phi);
        }
        else
            //ip = IP!; // 261217Cl 変更前
            ip = IP ?? throw NoIP(); // 261217Cl 変更 (N2-23)
        if (ip.Camera == IntegralProperty.CameraEnum.Gandolfi) // 円筒の検出器
            return convertGandolfi(detX, detY, ip, sinTau, cosTau, sinPhi, cosPhi);
        double numer1 = cosPhi * sinPhi - cosPhi * cosTau * sinPhi, numer2 = cosPhi * cosPhi + cosTau * sinPhi * sinPhi, numer3 = cosPhi * cosPhi * cosTau + sinPhi * sinPhi,
            denom1 = cosPhi * sinTau, denom2 = -sinPhi * sinTau; // 261130Cl 追加 (SetTiltParameter と同じ式)

        // 261130Cl 変更: 以下の IP と静的な係数を、引数の条件 (ip と小文字の係数) に変えた
        var tempY = (detY - ip.CenterY) * ip.PixSizeY;//IP平面上の座標系におけるY位置
        // var tempX = (detX - IP.CenterX) * IP.PixSizeX + tempY * TanKsi;
        var tempX = Math.FusedMultiplyAdd(detX - ip.CenterX, ip.PixSizeX, tempY * tanKsi);//IP平面上の座標系におけるX位置

        //以下のx,y,zが空間位置
        // var realX = Numer2 * tempX + Numer1 * tempY;
        // var realY = Numer1 * tempX + Numer3 * tempY;
        // var realZ = Denom2 * tempX + Denom1 * tempY + IP.FilmDistance;
        var realX = Math.FusedMultiplyAdd(numer2, tempX, numer1 * tempY);
        var realY = Math.FusedMultiplyAdd(numer1, tempX, numer3 * tempY);
        var realZ = Math.FusedMultiplyAdd(denom2, tempX, Math.FusedMultiplyAdd(denom1, tempY, ip.FilmDistance));

        //if (IP.SpericalRadiusInverse != 0) //球面補正が必要な場合 // 261130Cl 変更前
        if (ip.SpericalRadiusInverse != 0 && (realX != 0 || realY != 0 || realZ != ip.FilmDistance)) //球面補正が必要な場合 // 261130Cl 変更: 中心 (距離 0) は動かない。下の 0/0 を避ける
        {
            var fd = ip.FilmDistance;
            //IPの法線ベクトル
            (double X, double Y, double Z) detector_normal = (denom2, denom1, -cosTau);
            //検出器中心(0,0,FD)からピクセルまでの距離
            double distance2 = realX * realX + realY * realY + (realZ - fd) * (realZ - fd), distance = Math.Sqrt(distance2);
            double angle = distance * ip.SpericalRadiusInverse;
            var (sinAngle, cosAngle) = Math.SinCos(angle);
            //検出器のダイレクトスポット方向に縮める割合
            double coeff_detector_palallel = sinAngle / distance / ip.SpericalRadiusInverse;
            //検出器の法線方向に進む距離
            double slide_detector_normal = (1 - cosAngle) / ip.SpericalRadiusInverse;
            //(0,0,FD)から(X,Y,Z)のベクトルにcoeff_detector_palalleをかけた後、detector_normalの方向にslide_detector_normalだけ進める。
            realX = Math.FusedMultiplyAdd(realX, coeff_detector_palallel, detector_normal.X * slide_detector_normal);
            realY = Math.FusedMultiplyAdd(realY, coeff_detector_palallel, detector_normal.Y * slide_detector_normal);
            realZ = Math.FusedMultiplyAdd(realZ - fd, coeff_detector_palallel, fd + detector_normal.Z * slide_detector_normal);
        }
        return (realX, realY, realZ);
    }

    /// <summary>261130Cl 追加: Gandolfi カメラ (半径 GandolfiRadius の円筒) のピクセル座標を、実空間座標 (X 右, Y 下, Z 光軸) に変換する。
    /// GetProfileGandlfi の convPixelToReal (Y が上向き、Z の原点が検出器中心) と同じ点。事前に SetTiltParameter が必要</summary>
    private static (double X, double Y, double Z) convertGandolfi(double detX, double detY) => convertGandolfi(detX, detY, IP!, SinTau, CosTau, SinPhi, CosPhi);

    private static (double X, double Y, double Z) convertGandolfi(double detX, double detY, IntegralProperty ip, double sinTau, double cosTau, double sinPhi, double cosPhi)
    {
        var r = ip.GandolfiRadius;
        var (sin, cos) = Math.SinCos((detX - ip.CenterX) * ip.PixSizeX / r);
        double h = sin * r, v = (ip.CenterY - detY) * ip.PixSizeY, w = (cos - 1) * r;
        var a = sinTau * h + cosTau * w;
        return (cosTau * h - sinTau * w, -(sinPhi * a + cosPhi * v), ip.FilmDistance + cosPhi * a - sinPhi * v);
    }

    /// <summary>
    /// 261130Cl 追加: 円筒の 1 画素を 64×64 に分け、1 点ずつ 2θ と χ のビンに配る。接平面で切る方法が使えない画素のため
    /// (光軸を含む・光軸に近い画素と、画素の中で 2θ が極大・極小になる折り返しの画素)。分母は検出器の面積
    /// </summary>
    /// <param name="sector">261204Cl 追加: 扇形の積分領域。Active なら、扇形に入る点だけを配る</param>
    //private static void distributeGandolfiPixel(int i, int j, double intensity, double[][] profile, double[][] pixels, double chiOrigin, bool clipLower) // 261204Cl 変更前
    private static void distributeGandolfiPixel(int i, int j, double intensity, double[][] profile, double[][] pixels, double chiOrigin, bool clipLower, SectorRegion sector = default)
    {
        const int n = 64;
        int division = profile.Length;
        double p = intensity / (n * n), w = IP!.PixSizeX * IP.PixSizeY / (n * n);
        for (int b = 0; b < n; b++)
            for (int a = 0; a < n; a++)
            {
                var (x, y, z) = convertGandolfi(i - 0.5 + (a + 0.5) / n, j - 0.5 + (b + 0.5) / n);
                if (sector.Active) // 261204Cl 追加
                {
                    var rel = Math.Atan2(y, x) - sector.Start;
                    rel -= Math.Floor(rel / (2 * Math.PI)) * 2 * Math.PI;
                    if (!(rel < sector.Width)) continue;
                }
                var bin = Math.Floor((Math.Atan2(Math.Sqrt(x * x + y * y), z) - IP.StartAngle) / IP.StepAngle + 0.5);
                if (bin < 0 && !clipLower) bin = 0;
                if (!(bin >= 0 && bin < R2!.Length)) continue;
                int k = 0;
                if (division > 1)
                {
                    k = (int)Math.Floor((Math.Atan2(y, x) - chiOrigin) / (2 * Math.PI) * division + 0.5) % division;
                    if (k < 0) k += division;
                }
                profile[k][(int)bin] += p;
                pixels[k][(int)bin] += w;
            }
    }

    #endregion

    #region CircumferentialBlur 円周方向ににじませた画像を作成
    /// <summary>円周方向ににじませた画像を作成(完全に歪んでいない正方形ピクセルを仮定)</summary>
    public static void CircumferentialBlur(double theta)
    {
        double[] pixels = new double[Intensity.Length]; //260712Cl new double[] はゼロ初期化済みのため冗長な初期化ループを削除

        double sin3theta = Math.Sin(3 * theta);

        int baseIndex = 0;
        PointD[] pos = new PointD[pixels.Length];
        double[] r = new double[pixels.Length];
        double[] phi = new double[pixels.Length];
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        for (int j = 0; j < IP!.SrcHeight; j++)
            for (int i = 0; i < IP.SrcWidth; i++)
            {
                pos[baseIndex] = new PointD(i - IP.CenterX, j - IP.CenterY);
                r[baseIndex] = pos[baseIndex].Length;
                phi[baseIndex] = Math.Atan2(pos[baseIndex].Y, pos[baseIndex].X);
                baseIndex++;
            }

        baseIndex = 0;
        for (int j = 0; j < IP.SrcHeight; j++)
        {
            for (int i = 0; i < IP.SrcWidth; i++)
            {
                int rMax = (int)Math.Ceiling(r[baseIndex] * sin3theta);

                List<double> blurRatio = [];
                List<int> blurIndex = [];
                for (int y = Math.Max(j - rMax, 0); y <= Math.Min(j + rMax, SrcImgSize.Height - 1); y++)
                    for (int x = Math.Max(i - rMax, 0); x <= Math.Min(i + rMax, SrcImgSize.Width - 1); x++)
                    {
                        int index = y * SrcImgSize.Width + x;
                        if ((pos[baseIndex] - pos[index]).Length2 < r[baseIndex] * sin3theta * r[baseIndex] * sin3theta)
                        {
                            double rDev = Math.Abs(r[index] - r[baseIndex]);
                            if (rDev / 0.5 < 3)
                            {
                                double phiDev = Math.Abs(phi[index] - phi[baseIndex]);
                                if (phiDev > theta * 4)
                                    phiDev = Math.Abs(phiDev - Math.PI * 2);
                                if (phiDev / theta < 3)
                                {
                                    blurRatio.Add(Math.Exp(-phiDev / theta * phiDev / theta - rDev * rDev / 0.25));
                                    blurIndex.Add(index);
                                }
                            }
                        }
                    }
                if (blurIndex.Count == 0) // 261130Cl 追加: 直射の中心に重なる画素 (r = 0) は近傍が無く 0 になっていた。元の値を残す
                {
                    pixels[baseIndex] = Intensity[baseIndex];
                    baseIndex++;
                    continue;
                }
                double[] blur = Statistics.Normarize([.. blurRatio]);
                for (int k = 0; k < blur.Length; k++)
                    pixels[baseIndex] += Intensity[blurIndex[k]] * blur[k];
                baseIndex++;
            }
        }

        Array.Copy(pixels, Intensity, pixels.Length); //260712Cl 手動コピーを Array.Copy に (長さは冒頭で一致確保済み)
    }

    #endregion

    #region GetCorrectedImageArray 傾き補正やピクセル補正を除去して正確なイメージを作り出す
    /// <summary>傾き補正やピクセル補正を除去して正確なイメージを作り出すメソッド</summary>
    public static double[] GetCorrectedImageArray(IntegralProperty iP, double resolution, Size size, PointD center)
    {
        double[] pixels = new double[size.Height * size.Width]; //260712Cl new double[] はゼロ初期化済みのため冗長な初期化ループを削除

        IP = iP;
        SetTiltParameter();

        PointD[] pixelVertex = new PointD[4];

        for (int j = 0; j < iP.SrcHeight; j++)
        {
            double tempY2Upper = (j - IP.CenterY - 0.5) * IP.PixSizeY;
            double tempY2TanKsiUpper = tempY2Upper * TanKsi;
            double tempY2numer1Upper = tempY2Upper * Numer1;
            double tempY2numer3Upper = tempY2Upper * Numer3;
            double tempY2denom1plusFDUpper = tempY2Upper * Denom1 + IP.FilmDistance;

            double tempY2Lower = (j - IP.CenterY + 0.5) * IP.PixSizeY;
            double tempY2TanKsiLower = tempY2Lower * TanKsi;
            double tempY2numer1Lower = tempY2Lower * Numer1;
            double tempY2numer3Lower = tempY2Lower * Numer3;
            double tempY2denom1plusFDLower = tempY2Lower * Denom1 + IP.FilmDistance;

            double tempX = 0, numer4 = 0;

            for (int i = 0; i < iP.SrcWidth; i++)
            //if (IsValid[j * IP.SrcWidth + i])
            {
                //4隅の点を計算
                if (i == 0)
                {
                    tempX = (i - IP.CenterX - 0.5) * IP.PixSizeX + tempY2TanKsiUpper;
                    numer4 = IP.FilmDistance / (tempY2denom1plusFDUpper + tempX * Denom2);
                    pixelVertex[0] = new PointD((tempY2numer1Upper + tempX * Numer2) * numer4, (tempX * Numer1 + tempY2numer3Upper) * numer4);

                    tempX = (i - IP.CenterX - 0.5) * IP.PixSizeX + tempY2TanKsiLower;
                    numer4 = IP.FilmDistance / (tempY2denom1plusFDLower + tempX * Denom2);
                    pixelVertex[3] = new PointD((tempY2numer1Lower + tempX * Numer2) * numer4, (tempX * Numer1 + tempY2numer3Lower) * numer4);
                }
                else
                {
                    pixelVertex[0] = pixelVertex[1];
                    pixelVertex[3] = pixelVertex[2];
                }
                tempX = (i - IP.CenterX + 0.5) * IP.PixSizeX + tempY2TanKsiUpper;
                numer4 = IP.FilmDistance / (tempY2denom1plusFDUpper + tempX * Denom2);
                pixelVertex[1] = new PointD((tempY2numer1Upper + tempX * Numer2) * numer4, (tempX * Numer1 + tempY2numer3Upper) * numer4);

                tempX = (i - IP.CenterX + 0.5) * IP.PixSizeX + tempY2TanKsiLower;
                numer4 = IP.FilmDistance / (tempY2denom1plusFDLower + tempX * Denom2);
                pixelVertex[2] = new PointD((tempY2numer1Lower + tempX * Numer2) * numer4, (tempX * Numer1 + tempY2numer3Lower) * numer4);

                int maxX = int.MinValue, minX = int.MaxValue, maxY = int.MinValue, minY = int.MaxValue;
                foreach (PointD pt in pixelVertex)
                {
                    //求めた4隅の点から、所属する可能性のあるX,Yピクセルの上限、下限を決める
                    int pixX = (int)Math.Floor(pt.X / resolution + center.X + 0.5);
                    int pixY = (int)Math.Floor(pt.Y / resolution + center.Y + 0.5);
                    minX = Math.Min(minX, pixX);
                    maxX = Math.Max(maxX, pixX);
                    minY = Math.Min(minY, pixY);
                    maxY = Math.Max(maxY, pixY);
                }

                if (minX < size.Width && maxX >= 0 && minY < size.Height && maxY >= 0)
                {
                    double totalArea = Geometry.GetPolygonalArea(pixelVertex);
                    double intensity = Intensity[j * IP.SrcWidth + i];

                    for (int pixX = Math.Max(0, minX); pixX <= Math.Min(size.Width - 1, maxX); pixX++)
                        for (int pixY = Math.Max(0, minY); pixY <= Math.Min(size.Height - 1, maxY); pixY++)
                        {
                            PointD[] tempPixelVertex;
                            tempPixelVertex = Geometry.GetPolygonDividedByLine(pixelVertex, 1, 0, (pixX - center.X - 0.5) * resolution);
                            tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, -1, 0, -(pixX - center.X + 0.5) * resolution);
                            tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, 0, 1, (pixY - center.Y - 0.5) * resolution);
                            tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, 0, -1, -(pixY - center.Y + 0.5) * resolution);

                            //面積比を求めて強度を割り振り
                            double currentArea = Geometry.GetPolygonalArea(tempPixelVertex);
                            double ratio = currentArea / totalArea;
                            pixels[pixY * size.Width + pixX] += ratio * intensity;
                        }
                }
            }
        }

        return pixels;
    }
    #endregion


    /// <summary>傾き補正やピクセル補正を除去して切り開き画像を作り出すメソッド</summary>
    //public static double[] GetUnrolledImageArray(IntegralProperty iP, int chiDivision, double startTheta, double endTheta, double stepTheta) // 261130Cl 変更前
    /// <param name="valid">261130Cl 追加: 使う画素 (GetValidPixelsInRegion など)。null なら IsValid</param>
    public static double[] GetUnrolledImageArray(IntegralProperty iP, int chiDivision, double startTheta, double endTheta, double stepTheta, bool[]? valid = null)
    {
        // 261130Cl 変更: 渡された iP と静的な状態 (IP, R2) を書き換えず、複製に切り開きの条件を設定して計算し、終わったら戻す。
        //   以前は共有の iP の StartAngle/EndAngle/StepAngle を上書きし、Mode は元のまま使っていた (同じ条件でも、元が d 値モードだと列の配分が変わった)
        var (oldIP, oldR2) = (IP, R2);
        try { return getUnrolledImageArray(iP, chiDivision, startTheta, endTheta, stepTheta, valid); }
        finally
        {
            (IP, R2) = (oldIP, oldR2);
            if (IP != null) SetTiltParameter();
        }
    }

    private static double[] getUnrolledImageArray(IntegralProperty iP, int chiDivision, double startTheta, double endTheta, double stepTheta, bool[]? valid)
    {
        iP = iP.Clone(); // 261130Cl 追加
        iP.ConcentricMode = true; // 261130Cl 追加
        iP.Mode = HorizontalAxis.Angle; // 261130Cl 追加
        iP.StartAngle = startTheta;
        iP.EndAngle = endTheta;
        iP.StepAngle = stepTheta;
        IP = iP;
        SetTiltParameter();
        //R2 = new double[(int)((endTheta - startTheta) / stepTheta) + 1]; // 261124Cl 変更前 (codex2 の査読): ここだけ切り捨ての式が残り、プロファイルより 1 列少なかった
        R2 = new double[binCount(startTheta, endTheta, stepTheta)]; // 261124Cl
        for (int i = 0; i < R2.Length; i++)
            R2[i] = (i + 0.5) * stepTheta + startTheta;
        int height = chiDivision;
        int width = R2.Length;
        //int thread = Environment.ProcessorCount; // 261111Cl 変更前 (下の Parallel.For とともに)
        //int yStep = IP.SrcHeight / thread + 1;

        var profiles = new double[height * width];
        var pixels = new double[height * width];

        #region 261111Cl 変更前 (スレッド数で行を均等に固定分割し、lock で終わった順に合算していた → 負荷が偏り、実行ごとに結果が丸め誤差で揺れた)
        //Parallel.For(0, thread, i =>
        //{
        //    (double[][] Profile, double[][] Pixels) = GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, i * yStep, Math.Min((i + 1) * yStep, iP.SrcHeight), chiDivision);
        //    lock (lockObj)
        //        for (int h = 0; h < height; h++)
        //            for (int w = 0; w < width; w++)
        //                if (Pixels[h][w] > 0)
        //                {
        //                    pixels[h * width + w] += Pixels[h][w];
        //                    profiles[h * width + w] += Profile[h][w];
        //                }
        //});
        #endregion
        // 261111Cl 行を区間に分けて動的に配り、区間の番号順に合算する (内側の計算・合算の条件は旧来どおり)
        ForEachRowChunkOrdered(0, iP.SrcHeight, 2L * height * width,
            //(y0, y1) => GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, y0, y1, chiDivision), // 261130Cl 変更前
            (y0, y1) => GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, y0, y1, chiDivision, valid, true),
            r =>
            {
                for (int h = 0; h < height; h++)
                    for (int w = 0; w < width; w++)
                        if (r.Pixels[h][w] > 0)
                        {
                            pixels[h * width + w] += r.Pixels[h][w];
                            profiles[h * width + w] += r.Profile[h][w];
                        }
            //}); // 261130Cl 変更前
            }, valid: valid);
        double[] destPixels = new double[height * width];
        for (int i = 0; i < destPixels.Length; i++)
            if (pixels[i] > 0)
                destPixels[i] = profiles[i] / pixels[i];

        return destPixels;
    }

    #region UnrolledImageArray ガンドルフィ
    // 261230Cl 変更前 (未使用)
    //private static double[] GetUnrolledImageArrayGandlofi(IntegralProperty iP, int yMin, int yMax, double sectorStep, double startTheta, double endTheta, double stepTheta)
    //{
    //    int unrolledImageHeight = (int)(2 * Math.PI / sectorStep) * 2;
    //    int unrolledImageWidth = (int)((endTheta - startTheta) / stepTheta);
    //    double[] pixels = new double[unrolledImageWidth * unrolledImageHeight];
        /*int width = iP.SrcWidth;
			double centerX = IP.CenterX, centerY = IP.CenterY;
			double pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY;
			double r = IP.GandolfiRadius;
			double CL = IP.FilmDistance;
			Matrix3D m1 = new Matrix3D(CosTau, SinTau * SinPhi, SinTau * CosPhi, 0, CosPhi, -SinPhi, -SinTau, CosTau * SinPhi, CosTau * CosPhi);
			//ピクセル座標を実空間座標に変換するFunc
			Func<double, double, Vector3DBase> convPixelToReal;
			if (SinTau == 0 && SinPhi == 0)
				convPixelToReal = new Func<double, double, Vector3DBase>((x, y) => new Vector3DBase(
							 Math.Sin((x - centerX) * pixSizeX / r) * r,
							 pixSizeY * (-y + centerY),
							 (Math.Cos((x - centerX) * pixSizeX / r) - 1) * r));
			else
				convPixelToReal = new Func<double, double, Vector3DBase>((x, y) => m1 * new Vector3DBase(
								 Math.Sin((x - centerX) * pixSizeX / r) * r,
								 pixSizeY * (-y + centerY),
								 (Math.Cos((x - centerX) * pixSizeX / r) - 1) * r));

			//桁落ち回避のための係数
			double c = 1000;

			//実空間座標を、極座標系 (すなわち、2θとχ)に変換
			var Vector3DToPolar = new Func<Vector3DBase, PointD>((v) => new PointD(Math.Acos((v.Z + CL) / Math.Sqrt(v.X * v.X + v.Y * v.Y + (v.Z + CL) * (v.Z + CL))) * c, Math.Atan2(v.Y, v.X) + Math.PI * 2));

			//ピクセル座標=>実空間の変換と、実空間＝＞2Θの変換を先にやっておく
			var realVertex = new Vector3DBase[(width + 1) * (yMax - yMin + 1)];
			for (int y = yMin; y < yMax + 1; y++)
				for (int x = 0; x < width + 1; x++)
					realVertex[x + (y - yMin) * (width + 1)] = convPixelToReal(x - 0.5, y - 0.5);

			
			for (int i = 0; i < pixels.Length; i++)
				pixels[i] = 0;

			var pixelVertexPolar = new PointD[4];//極座標

			for (int y = yMin; y < yMax; y++)
			{
				for (int x = 0; x < IP.SrcWidth; x++)
				{
					//四隅の座標を求める
					var pixelVertex = new[] {
							realVertex[x - xMin + (y - yMin) * (width + 1)],

							realVertex[x - xMin + 1 + (y - yMin) * (width + 1)],
						realVertex[x - xMin + 1 + (y - yMin + 1) * (width + 1)],
							realVertex[x - xMin + (y - yMin + 1) * (width + 1)]
						};
					for (int i = 0; i < 4; i++)
						pixelVertexPolar[i] = Vector3DToPolar(pixelVertex[i]);//極座標に変換

					double max = pixelVertexPolar.Max(p => p.Y), min = pixelVertexPolar.Min(p => p.Y);

					if (max - min > Math.PI)
						for (int i = 0; i < 4; i++)
							if (max - pixelVertexPolar[i].Y > Math.PI)
								pixelVertexPolar[i].Y += Math.PI * 2;

					int maxX = int.MinValue, minX = int.MaxValue, maxY = int.MinValue, minY = int.MaxValue;
					foreach (PointD pt in pixelVertexPolar) //求めた4隅の点から、所属する可能性のあるt,rピクセルの上限、下限を決める
					{
						//ここでpixYに含まれる範囲は (pixY-0.5)*sweepStep から(pixY+0.5)*sweepStepまで
						int pixY = (int)Math.Floor(pt.Y / sectorStep + 0.5);
						minY = Math.Min(minY, pixY - 0);
						maxY = Math.Max(maxY, pixY + 0);

						//ここでpixXに含まれる範囲は (pixX-0.5)*thetaStep から(pixX+0.5)*thetaStepまで
						int pixX = (int)Math.Floor((pt.X / c - startTheta) / stepTheta + 0.5);
						minX = Math.Min(minX, pixX - 0);
						maxX = Math.Max(maxX, pixX + 0);
					}

					if (minX >= 0 && maxX < unrolledImageWidth && minY >= 0 && maxY < unrolledImageHeight)
					{
						double intensity = Intensity[x + y * width];

						double totalArea = Geometriy.GetPolygonalArea(pixelVertexPolar);

						if (minX == maxX && minY == maxY)//すっぽり収まった場合は、
							pixels[minY * unrolledImageWidth + minX] += intensity;
						else
						{
							for (int pixY = Math.Max(minY, 0); pixY <= Math.Min(maxY, unrolledImageHeight - 1); pixY++)
							{
								PointD[] pixelVertexPolarTemp1;
								if (maxY == minY)
									pixelVertexPolarTemp1 = pixelVertexPolar;
								else
								{
									//まずpixY(すなわちχ角)で定義される放射状の2本の直線の定義
									pixelVertexPolarTemp1 = Geometriy.GetPolygonDividedByLine(pixelVertexPolar, 0, 1, (pixY - 0.5) * sectorStep);
									pixelVertexPolarTemp1 = Geometriy.GetPolygonDividedByLine(pixelVertexPolarTemp1, 0, -1, -(pixY + 0.5) * sectorStep);
								}

								if (pixelVertexPolarTemp1.Length > 2)
								{
									if (maxX == minX)
										pixels[pixY * unrolledImageWidth + maxX] += Geometriy.GetPolygonalArea(pixelVertexPolarTemp1) / totalArea * intensity;
									else
									{
										//さらに2θ範囲の上限、下限を表す同心円状の2直線の定義

										PointD[] pixelVertexPolarTemp2;
										for (int pixX = Math.Max(0, minX); pixX <= Math.Min(unrolledImageWidth - 1, maxX); pixX++)
										{
											double maxR = ((pixX + 0.5) * stepTheta + startTheta) * c;
											double minR = ((pixX - 0.5) * stepTheta + startTheta) * c;
											pixelVertexPolarTemp2 = Geometriy.GetPolygonDividedByLine(pixelVertexPolarTemp1, 1, 0, minR);
											pixelVertexPolarTemp2 = Geometriy.GetPolygonDividedByLine(pixelVertexPolarTemp2, -1, 0, -maxR);

											//面積比を求めて強度を割り振り
											pixels[pixY * unrolledImageWidth + pixX] += Geometriy.GetPolygonalArea(pixelVertexPolarTemp2) / totalArea * intensity;
										}
									}
								}
							}
						}
					}
				}
			}*/
    //    return pixels;
    //}
    #endregion

    #region お蔵入り GetUnrolledImageArrayThread
    /// <summary>傾き補正やピクセル補正を除去して切り開き画像を作り出すメソッドのスレッド</summary>
    private static double[] GetUnrolledImageArrayThread(IntegralProperty iP, int width, int height, int startH, int endH, double sectorStep, double startTheta, double endTheta, double stepTheta)
    {
        double[] pixels = new double[height * width];
        /*	for (int i = 0; i < pixels.Length; i++)
                pixels[i] = 0;

            PointD[] pixelVertex = new PointD[4];
            PointD[] pixelVertexPolar = new PointD[4];

            for (int j = startH; j < endH; j++)
            {
                double tempY2Upper = (j - IP.CenterY - 0.5) * IP.PixSizeY;
                double tempY2TanKsiUpper = tempY2Upper * TanKsi;
                double tempY2numer1Upper = tempY2Upper * Numer1;
                double tempY2numer3Upper = tempY2Upper * Numer3;
                double tempY2denom1plusFDUpper = tempY2Upper * Denom1 + IP.FilmDistance;

                double tempY2Lower = (j - IP.CenterY + 0.5) * IP.PixSizeY;
                double tempY2TanKsiLower = tempY2Lower * TanKsi;
                double tempY2numer1Lower = tempY2Lower * Numer1;
                double tempY2numer3Lower = tempY2Lower * Numer3;
                double tempY2denom1plusFDLower = tempY2Lower * Denom1 + IP.FilmDistance;

                double tempX = 0, numer4 = 0;
                double x, y, l2, sphericalCorrection;
                for (int i = 0; i < IP.SrcWidth; i++)
                {
                    //4隅の点を計算
                    if (i == 0)
                    {
                        tempX = (i - IP.CenterX - 0.5) * IP.PixSizeX + tempY2TanKsiUpper;
                        numer4 = IP.FilmDistance / (tempY2denom1plusFDUpper + tempX * Denom2);
                        x = (tempY2numer1Upper + tempX * Numer2) * numer4;
                        y = (tempX * Numer1 + tempY2numer3Upper) * numer4;
                        l2 = x * x + y * y;
                        sphericalCorrection = IP.FilmDistance / (IP.FilmDistance - l2 * IP.SpericalRadiusInverse / 2.0);

                        pixelVertex[0] = RotateFlip(new PointD(x * sphericalCorrection, y * sphericalCorrection));

                        pixelVertexPolar[0] = RectangularToPolarCordinate(pixelVertex[0]);

                        tempX = (i - IP.CenterX - 0.5) * IP.PixSizeX + tempY2TanKsiLower;
                        numer4 = IP.FilmDistance / (tempY2denom1plusFDLower + tempX * Denom2);
                        x = (tempY2numer1Lower + tempX * Numer2) * numer4;
                        y = (tempX * Numer1 + tempY2numer3Lower) * numer4;
                        l2 = x * x + y * y;
                        pixelVertex[3] = RotateFlip(new PointD(x * sphericalCorrection, y * sphericalCorrection));
                        pixelVertexPolar[3] = RectangularToPolarCordinate(pixelVertex[3]);
                    }
                    else
                    {
                        pixelVertex[0] = pixelVertex[1];
                        pixelVertex[3] = pixelVertex[2];
                        pixelVertexPolar[0] = pixelVertexPolar[1];
                        pixelVertexPolar[3] = pixelVertexPolar[2];
                    }

                    tempX = (i - IP.CenterX + 0.5) * IP.PixSizeX + tempY2TanKsiUpper;
                    numer4 = IP.FilmDistance / (tempY2denom1plusFDUpper + tempX * Denom2);
                    x = (tempY2numer1Upper + tempX * Numer2) * numer4;
                    y = (tempX * Numer1 + tempY2numer3Upper) * numer4;
                    l2 = x * x + y * y;
                    sphericalCorrection = IP.FilmDistance / (IP.FilmDistance - l2 * IP.SpericalRadiusInverse / 2.0);
                    pixelVertex[1] = RotateFlip(new PointD(x * sphericalCorrection, y * sphericalCorrection));
                    pixelVertexPolar[1] = RectangularToPolarCordinate(pixelVertex[1]);

                    tempX = (i - IP.CenterX + 0.5) * IP.PixSizeX + tempY2TanKsiLower;
                    numer4 = IP.FilmDistance / (tempY2denom1plusFDLower + tempX * Denom2);
                    x = (tempY2numer1Lower + tempX * Numer2) * numer4;
                    y = (tempX * Numer1 + tempY2numer3Lower) * numer4;
                    l2 = x * x + y * y;
                    sphericalCorrection = IP.FilmDistance / (IP.FilmDistance - l2 * IP.SpericalRadiusInverse / 2.0);
                    pixelVertex[2] = RotateFlip(new PointD(x * sphericalCorrection, y * sphericalCorrection));
                    pixelVertexPolar[2] = RectangularToPolarCordinate(pixelVertex[2]);

                    double max = Math.Max(Math.Max(pixelVertexPolar[0].X, pixelVertexPolar[1].X), Math.Max(pixelVertexPolar[2].X, pixelVertexPolar[3].X));
                    double min = Math.Min(Math.Min(pixelVertexPolar[0].X, pixelVertexPolar[1].X), Math.Min(pixelVertexPolar[2].X, pixelVertexPolar[3].X));
                    if (max - min > Math.PI)
                        for (int n = 0; n < 4; n++)
                            if (max - pixelVertexPolar[n].X > Math.PI)
                                pixelVertexPolar[n].X += Math.PI * 2;

                    int maxX = int.MinValue, minX = int.MaxValue, maxY = int.MinValue, minY = int.MaxValue;
                    foreach (PointD pt in pixelVertexPolar) //求めた4隅の点から、所属する可能性のあるt,rピクセルの上限、下限を決める
                    {
                        //ここでpixYに含まれる範囲は (pixY-0.5)*sweepStep から(pixY+0.5)*sweepStepまで
                        int pixY = (int)Math.Floor(pt.X / sectorStep + 0.5);
                        minY = Math.Min(minY, pixY);
                        maxY = Math.Max(maxY, pixY);

                        //ここでpixXに含まれる範囲は (pixX-0.5)*thetaStep から(pixX+0.5)*thetaStepまで
                        int pixX = (int)Math.Floor((Math.Atan(pt.Y / iP.FilmDistance) - startTheta) / stepTheta + 0.5);
                        minX = Math.Min(minX, pixX);
                        maxX = Math.Max(maxX, pixX);
                    }

                    if (minX >= 0 && maxX < width && minY >= 0 && maxY < height)
                    {
                        double intensity = Intensity[j * IP.SrcWidth + i];
                        if (minX == maxX && minY == maxY)
                            pixels[minY * width + maxX] += intensity;
                        else
                        {
                            double totalArea = Geometriy.GetPolygonalArea(pixelVertex);
                            for (int pixY = Math.Max(minY, 0); pixY <= Math.Min(maxY, height - 1); pixY++)
                            {
                                double a1, b1, a2, b2;
                                PointD[] pixelVertex1;
                                if (maxY == minY)
                                    pixelVertex1 = pixelVertex;
                                else
                                {
                                    //まずpixXで定義される放射状の2本の直線の定義
                                    double lowerAngle = (pixY - 0.5) * sectorStep;
                                    double upperAngle = (pixY + 0.5) * sectorStep;
                                    var (sinLower, cosLower) = Math.SinCos(lowerAngle);
                                    var (sinUpper, cosUpper) = Math.SinCos(upperAngle);
                                    a1 = -sinLower;
                                    b1 = cosLower;
                                    a2 = sinUpper;
                                    b2 = -cosUpper;
                                    pixelVertex1 = Geometriy.GetPolygonDividedByLine(pixelVertex, a1, b1, 0);
                                    pixelVertex1 = Geometriy.GetPolygonDividedByLine(pixelVertex1, a2, b2, 0);
                                }

                                if (pixelVertex1.Length > 2)
                                {
                                    if (maxX == minX)
                                        pixels[pixY * width + maxX] += Geometriy.GetPolygonalArea(pixelVertex1) / totalArea * intensity;
                                    else
                                    {
                                        //さらに2θ範囲の上限、下限を表す同心円状の2直線の定義
                                        var (sinCenter, cosCenter) = Math.SinCos(pixY * sectorStep);
                                        a1 = cosCenter;
                                        b1 = sinCenter;

                                        PointD[] pixelVertex2;
                                        double beforeArea = 0;
                                        for (int pixX = Math.Max(0, minX); pixX <= Math.Min(width - 1, maxX); pixX++)
                                        {
                                            double maxR = Math.Tan((pixX + 0.5) * stepTheta + startTheta) * IP.FilmDistance;
                                            pixelVertex2 = Geometriy.GetPolygonDividedByLine(pixelVertex1, -a1, -b1, -maxR);

                                            //面積比を求めて強度を割り振り
                                            double currentArea = Geometriy.GetPolygonalArea(pixelVertex2);
                                            double ratio = (currentArea - beforeArea) / totalArea;
                                            pixels[pixY * width + pixX] += ratio * intensity;
                                            beforeArea = currentArea;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        */
        return pixels;
    }

    #endregion

    #region 261111Cl 追加: 行を区間に分けて動的に配り、区間の番号順に合算する
    /// <summary>
    /// 261111Cl 追加: 行 [<paramref name="yStart"/>, <paramref name="yEnd"/>) を区間 (チャンク) に分け、空いたスレッドへ区間を 1 つずつ配って
    /// <paramref name="compute"/>(区間の先頭行, 末尾行+1) で部分和を求め、それを<b>区間の番号順に</b> <paramref name="merge"/> で合算する。
    /// <para>・区間の切り方は「有効画素 (IsValid) の配置」と「部分和の大きさ」だけで決まり、合算の順も番号順に固定なので、
    ///   スレッド数や終わった順に依らず結果はビット一致する (旧実装はスレッド数で均等に固定分割し、一部は lock で終わった順に足していた)。</para>
    /// <para>・有効画素 (IsValid) の無い行は先頭と末尾から除き、有効画素の無い区間は計算も合算もしない
    ///   (その区間の部分和は全部 +0 で、+0 を足しても和は変わらないので結果は同じ)。</para>
    /// <para>・合算は、番号の若い方から揃った分をその場で行う (lock を TryEnter で取れたスレッドが担当し、取れなければ次の区間の計算へ進む)。
    ///   部分和を全区間ぶん溜めないので、メモリは概ね「スレッド数 × 部分和」で済む。</para>
    /// </summary>
    /// <param name="doublesPerChunk">1 区間の部分和が持つ double の個数 (強度と画素数の配列の合計。区間ごとに確保する作業配列があればその分も足す)。区間数の上限を決めるのに使う</param>
    /// <param name="maxDegreeOfParallelism">並列度の上限 (-1 は既定)。結果には影響しない</param>
    /// <param name="valid">261130Cl 追加: 有効画素の配列。null なら IsValid</param>
    //private static void ForEachRowChunkOrdered<T>(int yStart, int yEnd, long doublesPerChunk, Func<int, int, T> compute, Action<T> merge, int maxDegreeOfParallelism = -1) // 261130Cl 変更前
    private static void ForEachRowChunkOrdered<T>(int yStart, int yEnd, long doublesPerChunk, Func<int, int, T> compute, Action<T> merge, int maxDegreeOfParallelism = -1, bool[]? valid = null)
    {
        valid ??= IsValid; // 261130Cl 追加 (以下の IsValid を valid に変更)
        if (yStart >= yEnd) return;
        int width = IP!.SrcWidth;
        bool canCheckValid = valid != null && width > 0 && yStart >= 0 && (long)yEnd * width <= valid.Length;
        // 有効画素の無い行を先頭と末尾から除く (結果は同一。扇形や片側の矩形のマスクで、区間を有効な範囲に集める)
        if (canCheckValid)
        {
            while (yStart < yEnd && !valid.AsSpan(yStart * width, width).Contains(true)) yStart++;
            while (yEnd > yStart && !valid.AsSpan((yEnd - 1) * width, width).Contains(true)) yEnd--;
        }
        int rows = yEnd - yStart;
        if (rows <= 0) return;

        // 行ごとの有効画素数の累積 (cum[k] = 行 yStart .. yStart+k-1 の有効画素数)。区間を有効画素の数でほぼ均等に切るのに使う
        long[]? cum = null;
        long validCount = 0;
        if (canCheckValid)
        {
            cum = new long[rows + 1];
            for (int k = 0; k < rows; k++)
                cum[k + 1] = cum[k] + MemoryExtensions.Count(valid.AsSpan((yStart + k) * width, width), true);
            validCount = cum[rows];
        }

        // 区間数: 多いほど負荷が均されるが、区間ごとに部分和の確保 (GC)・係数掛け・合算 (直列) がかかる。
        //   (1) 最大 256 区間、かつ 行数/2 以下。
        //   (2) 「区間数 × doublesPerChunk」が 2^21 個 (16 MB) を超えないように抑える (ただし 32 区間までは許す。旧実装の 32 スレッド相当)。
        //   (3) 区間ごとの手間 (部分和 doublesPerChunk 個 + 固定分 4096 個) が区間の計算量 (有効画素 1 個 ≈ 部分和 16 個分) を超えないよう、
        //       有効画素が少ないときは区間を減らす。
        //   2048×2048 画像の実測 (JIT の段階の影響を除く) で、扇形 (36 分割) は 64〜160 区間、展開画像 (360 分割) は 32 区間付近が速く、
        //   256 区間では 1.7〜5 倍遅くなった。有効画素が約 8,500 個の細い帯では 8 区間 (展開画像は 1〜2 区間) 付近が速かった。
        //   どれもスレッド数には依らない (区間の切り方が変わると和の順が変わるため)。
        const int maxChunks = 256, minRowsPerChunk = 2, minChunksForMemory = 32;
        const long memoryBudget = 1L << 21, fixedCostPerChunk = 4096, costPerValidPixel = 16;
        long capByMemory = Math.Max(minChunksForMemory, memoryBudget / Math.Max(1, doublesPerChunk));
        int chunkCount = (int)Math.Min(Math.Min(maxChunks, (rows + minRowsPerChunk - 1) / minRowsPerChunk), capByMemory);
        if (cum != null)
            chunkCount = (int)Math.Min(chunkCount, Math.Max(1, validCount * costPerValidPixel / (Math.Max(0, doublesPerChunk) + fixedCostPerChunk)));

        // 区間の境界 (行 yStart からの相対)。有効画素が数えられるときは有効画素の数でほぼ均等に、数えられないときは行数で均等に切る。
        //   (区間の長さを行数で揃えると、扇形などのマスクで区間ごとの仕事が大きく違い、少ない区間数では負荷が均されない。
        //    また Gandolfi は画素ごとにクラスを確保するので、区間を細かくすると GC が増えて遅くなった)
        var bounds = new int[chunkCount + 1];
        bounds[chunkCount] = rows;
        if (cum != null)
        {
            // 区間 k の終わり = 累積が validCount * k / chunkCount 以上になる最初の行。各区間に少なくとも 1 行を残す
            for (int k = 1, b = 0; k < chunkCount; k++)
            {
                long target = validCount * k / chunkCount;
                while (b < rows && cum[b] < target) b++;
                bounds[k] = Math.Clamp(b, bounds[k - 1] + 1, rows - (chunkCount - k));
                b = bounds[k];
            }
        }
        else
        {
            int chunkRows = (rows + chunkCount - 1) / chunkCount;
            chunkCount = (rows + chunkRows - 1) / chunkRows;
            bounds = new int[chunkCount + 1];
            for (int k = 0; k <= chunkCount; k++)
                bounds[k] = Math.Min(k * chunkRows, rows);
        }

        var results = new T[chunkCount];
        var computed = new bool[chunkCount];// 部分和がある (有効画素のある区間)
        var ready = new bool[chunkCount];// 区間の処理が済んだ
        int nextMerge = 0;
        var mergeLock = new Lock();

        // Partitioner.Create(from, to, 1) は区間を番号の若い順に 1 つずつ配る
        Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, chunkCount, 1), new ParallelOptions { MaxDegreeOfParallelism = maxDegreeOfParallelism }, range =>
        {
            int c = range.Item1;
            int y0 = yStart + bounds[c], y1 = yStart + bounds[c + 1];
            if (cum == null || cum[bounds[c + 1]] > cum[bounds[c]])
            {
                results[c] = compute(y0, y1);
                computed[c] = true;
            }
            Volatile.Write(ref ready[c], true);
            if (mergeLock.TryEnter())
            {
                try
                {
                    for (; nextMerge < chunkCount && Volatile.Read(ref ready[nextMerge]); nextMerge++)
                        if (computed[nextMerge])
                        {
                            merge(results[nextMerge]);
                            results[nextMerge] = default!;
                        }
                }
                finally { mergeLock.Exit(); }
            }
        });
        // 残り (lock が取れずに保留された分) を番号順に合算
        for (; nextMerge < chunkCount; nextMerge++)
            if (computed[nextMerge])
            {
                merge(results[nextMerge]);
                results[nextMerge] = default!;
            }
    }
    #endregion

    public static Profile GetProfile(IntegralProperty iP)
    {
        if (iP.ConcentricMode)
            return GetConcenrticProfile(iP);
        else
            return GetRadialProfile(iP);
    }

    #region GetRadialProfile
    private static Profile GetRadialProfile(IntegralProperty iP)
    {
        IP = iP;
        double minR, maxR;
        // 261231Cl 追加: 2θ の位置の、検出器の上での半径。90° 以上 (asin の範囲外の NaN も) は平面の検出器に届かないので、どの画素より大きい値にする
        //   (以前は tan が負になり、90° より手前の画素の強度まで 0 になった)
        //double radius(double twoTheta) => twoTheta < Math.PI / 2 ? Math.Min(Math.Tan(twoTheta) * iP.FilmDistance, 1E9) : 1E9; // 261231Cl 変更前: 円筒でも平面の式だった
        // 261231Cl 変更 (作者の決定): 円筒 (Gandolfi) では、画素も範囲もステレオ投影 (半径 2·FD·tan(2θ/2)) に移して切る。2θ が 90° を超える画素も扱える
        bool gandolfi = iP.Camera == IntegralProperty.CameraEnum.Gandolfi;
        double radius(double twoTheta) =>
            gandolfi ? twoTheta < Math.PI ? Math.Min(2 * Math.Tan(twoTheta / 2) * iP.FilmDistance, 1E9) : 1E9 :
            twoTheta < Math.PI / 2 ? Math.Min(Math.Tan(twoTheta) * iP.FilmDistance, 1E9) : 1E9;
        if (IP.Mode == HorizontalAxis.Angle)
        {
            //minR = Math.Tan(IP.RadialRadiusAngle - IP.RadialRadiusAngleRange) * IP.FilmDistance; // 261231Cl 変更前
            minR = radius(IP.RadialRadiusAngle - IP.RadialRadiusAngleRange); // 261231Cl 変更
            //maxR = Math.Tan(IP.RadialRadiusAngle + IP.RadialRadiusAngleRange) * IP.FilmDistance; // 261231Cl 変更前
            maxR = radius(IP.RadialRadiusAngle + IP.RadialRadiusAngleRange); // 261231Cl 変更
        }
        else
        {
            // 261231Cl 変更前 (2 行)
            //minR = IP.FilmDistance * Math.Tan(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing + IP.RadialRadiusDspacingRange)));
            //maxR = IP.FilmDistance * Math.Tan(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing - IP.RadialRadiusDspacingRange)));
            // 261231Cl 変更 (3 行)
            minR = radius(2 * Math.Asin(IP.WaveLength / 2.0 / (IP.RadialRadiusDspacing + IP.RadialRadiusDspacingRange)));
            double dInner = IP.RadialRadiusDspacing - IP.RadialRadiusDspacingRange;
            maxR = dInner > 0 ? radius(2 * Math.Asin(IP.WaveLength / 2.0 / dInner)) : 1E9;
        }

        double step = iP.RadialSectorAngle / 180.0 * Math.PI;
        //Profile(各ステップごとの強度)とPixels(各ステップに寄与したピクセル数)を作成
        int length = (int)(360.0 / iP.RadialSectorAngle + 0.5);
        //のりしろ部分を作るために2倍の配列を確保
        double[] tempProfileIntensity = new double[length * 2]; //260712Cl new double[] はゼロ初期化済みのため冗長な初期化ループを削除
        //このとき、tempProfileIntensity[i]は (i-0.5)*stepから(i+0.5)*stepの角度範囲内の強度を意味する

        // 261111Cl 4 隅の点の配列はループの外で 1 回だけ確保して使い回す (毎画素 4 要素とも上書きする。
        //          Geometry.GetPolygonDividedByLine/GetPolygonalArea は読むだけで、新しい配列を返す)。4 角度は stackalloc
        PointD[] pixelVertex = new PointD[4];
        Span<double> angles = stackalloc double[4];

        // 261204Cl 追加: 扇形の積分領域。境界にかかる画素は、扇形で切った部分だけを配る。扇形は領域を作ったときのもの (渡された IP の扇形の欄は使わない。
        //   幾何が領域を作ったときと違えば切らない: kernelSector)
        var sector = kernelSector();
        double sectorH = 0.5 * Math.Sqrt(Math.Pow(IP.PixSizeX + IP.PixSizeY * Math.Abs(TanKsi), 2) + IP.PixSizeY * IP.PixSizeY); // 画素の中心から四隅までの距離の上限
        var (sectorSinA, sectorCosA) = Math.SinCos(sector.Start);
        var (sectorSinB, sectorCosB) = Math.SinCos(sector.Start + sector.Width);
        Span<(double X, double Y)> quad = stackalloc (double X, double Y)[4], clip0 = stackalloc (double X, double Y)[8], clip1 = stackalloc (double X, double Y)[8];
        Span<int> clipCount = stackalloc int[2];

        for (int j = 0; j < IP.SrcHeight; j++)
        {
            for (int i = 0; i < IP.SrcWidth; i++)
                if (IsValid[j * IP.SrcWidth + i])
                {
                    double intensity = Intensity[j * IP.SrcWidth + i];

                    //4隅の点を計算
                    //PointD[] pixelVertex = new PointD[4]; // 261111Cl 変更前 (ループの外へ)
                    int n = 0;
                    bool behind = false; // 261231Cl 追加
                    for (double yshift = -0.5; yshift < 0.6; yshift++)
                    {
                        double tempY2 = (j - IP.CenterY + yshift) * IP.PixSizeY;
                        double tempY2TanKsi = tempY2 * TanKsi;
                        double tempY2numer1 = tempY2 * Numer1;
                        double tempY2numer3 = tempY2 * Numer3;
                        double tempY2denom1plusFD = tempY2 * Denom1 + IP.FilmDistance;
                        for (double xshift = -0.5; xshift < 0.6; xshift++)
                        {
                            if (gandolfi) // 261231Cl 追加: 円筒の四隅の方向を、ステレオ投影 (上の radius と同じ) に移す
                            {
                                var (gx, gy, gz) = convertGandolfi(i + xshift, j + yshift);
                                double scale = 2 * IP.FilmDistance / (Math.Sqrt(gx * gx + gy * gy + gz * gz) + gz);
                                pixelVertex[n++] = new PointD(gx * scale, gy * scale);
                                continue;
                            }
                            double tempX = (i - IP.CenterX + xshift) * IP.PixSizeX + tempY2TanKsi;
                            double numer4 = IP.FilmDistance / (tempY2denom1plusFD + tempX * Denom2);
                            behind |= numer4 is not (> 0 and < double.PositiveInfinity); // 261231Cl 追加 (2θ = 90° ちょうどは +∞)
                            pixelVertex[n++] = new PointD((tempY2numer1 + tempX * Numer2) * numer4, (tempX * Numer1 + tempY2numer3) * numer4);
                        }
                    }
                    if (behind) continue; // 261231Cl 追加: 大きく傾けた検出器の 2θ ≥ 90° の画素は、平面に投影すると方位が 180° 反転するので数えない
                    (pixelVertex[3], pixelVertex[2]) = (pixelVertex[2], pixelVertex[3]);
                    double totalArea = Geometry.GetPolygonalArea(pixelVertex);

                    //求めた4隅の点から、ステップの指数の上限、下限を設定
                    //List<double> angles = []; // 261111Cl 変更前 (画素ごとに List を確保していた。Span.Sort は List.Sort と同じ ArraySortHelper で並びは同一)
                    //foreach (PointD pt in pixelVertex)
                    //    angles.Add(Math.Atan2(pt.Y, pt.X));
                    for (int k = 0; k < 4; k++) // 261111Cl
                        angles[k] = Math.Atan2(pixelVertex[k].Y, pixelVertex[k].X);
                    angles.Sort();
                    if (angles[3] - angles[0] > Math.PI * 1.5)
                    {
                        //for (int k = 0; k < angles.Count; k++) // 261111Cl 変更前
                        for (int k = 0; k < angles.Length; k++)
                            if (angles[k] < 0)
                                angles[k] += Math.PI * 2;
                        angles.Sort();
                    }

                    //int startIndex = (int)((angles[0] + Math.PI * 2) / step - 1); // 261111Cl 変更前
                    //int endIndex = (int)((angles[3] + Math.PI * 2) / step + 2);
                    // 261111Cl NaN ガード: 旧 (.NET 8 以前) は (int)NaN = int.MinValue で配列外の例外になっていたが、.NET 9 以降は 0 に飽和して
                    //          添字 0 付近へ黙って加算してしまう。NaN (4 隅の座標が NaN) の画素はスキップする。
                    double startPos = (angles[0] + Math.PI * 2) / step - 1, endPos = (angles[3] + Math.PI * 2) / step + 2;
                    if (!double.IsFinite(startPos) || !double.IsFinite(endPos))
                        continue;
                    int startIndex = (int)startPos;
                    int endIndex = (int)endPos;
                    if (length < 8) // 261130Cl 追加: 粗い刻みでは、同じ扇形を二度数えないように一周分で止める
                        endIndex = Math.Min(endIndex, startIndex + length - 1);

                    // 261204Cl 追加: 扇形の積分領域の境界にかかる画素は、扇形で切った部分 (幅が π を超える扇形は 2 つに分けた部分) だけを配る
                    PointD[]? piece0 = pixelVertex, piece1 = null;
                    if (sector.Active)
                    {
                        // 扇形に掛かるかどうかは、SetInsideArea の領域と同じ形 (ConvertCoordinateFromDetectorToRealSpace の四隅: 平面は球面補正をした四隅、円筒は円筒の四隅) で決める
                        var fraction = pixelSectorFraction(sector, i, j, sectorH, sectorSinA, sectorCosA, sectorSinB, sectorCosB, quad);
                        if (!(fraction > 0)) continue; //画素全体が扇形の外
                        if (fraction < 1)
                        {
                            // この関数の画素 (pixelVertex) は、平面では球面補正をしない式で投影した形なので、
                            // 領域の形とは方位が δ だけずれる (傾きと球面補正があるとき。円筒では方位が同じなので 0)。δ は画素の中心での方位のずれで、画素の中では一定とみなす。 // 261231Cl 変更
                            // 扇形を画素ごとに −δ だけ回して切る (隣り合う扇形も同じ δ で回すので、和は全周のまま)
                            var (X, Y, _) = ConvertCoordinateFromDetectorToRealSpace(i, j);
                            double tY = (j - IP.CenterY) * IP.PixSizeY, tX = (i - IP.CenterX) * IP.PixSizeX + tY * TanKsi;
                            //double delta = Math.Atan2(Y, X) - Math.Atan2(tX * Numer1 + tY * Numer3, tY * Numer1 + tX * Numer2); // 261231Cl 変更前
                            double delta = gandolfi ? 0 : Math.Atan2(Y, X) - Math.Atan2(tX * Numer1 + tY * Numer3, tY * Numer1 + tX * Numer2); // 261231Cl 変更
                            for (int k = 0; k < 4; k++)
                                quad[k] = (pixelVertex[k].X, pixelVertex[k].Y);
                            int pieces = clipPolygonBySector(sector with { Start = sector.Start - delta }, quad, clip0, clip1, clipCount);
                            piece0 = new PointD[clipCount[0]];
                            for (int k = 0; k < piece0.Length; k++) piece0[k] = new PointD(clip0[k].X, clip0[k].Y);
                            if (pieces > 1)
                            {
                                piece1 = new PointD[clipCount[1]];
                                for (int k = 0; k < piece1.Length; k++) piece1[k] = new PointD(clip1[k].X, clip1[k].Y);
                            }
                        }
                    }
                    for (int pieceIndex = 0; pieceIndex < 2; pieceIndex++) // 261204Cl 追加: 扇形で切った部分ごと (下のループは字下げを変えずに、この中に入れた)
                    {
                    var piece = pieceIndex == 0 ? piece0 : piece1;
                    if (piece == null || piece.Length < 3) continue;
                    for (int index = startIndex; index <= endIndex; index++)
                    {
                        PointD[] tempPixelVertex;
                        //まずindexで定義される放射状の2本の直線の定義
                        double lowerAngle = (index - 0.5) * step;
                        double upperAngle = (index + 0.5) * step;
                        var (sinLower, cosLower) = Math.SinCos(lowerAngle);
                        var (sinUpper, cosUpper) = Math.SinCos(upperAngle);
                        double a1 = -sinLower, b1 = cosLower;
                        double a2 = sinUpper, b2 = -cosUpper;
                        //tempPixelVertex = pixelVertex; // 261130Cl 変更: 刻みが全周 (扇形 1 個) のときは方位で切らない (上下の境界が同じ直線になり、何も残らない) // 261204Cl 変更前
                        tempPixelVertex = piece; // 261204Cl 変更: 扇形で切った部分を配る
                        if (length > 1)
                        {
                        //tempPixelVertex = Geometry.GetPolygonDividedByLine(pixelVertex, a1, b1, 0); // 261204Cl 変更前
                        tempPixelVertex = Geometry.GetPolygonDividedByLine(piece, a1, b1, 0); // 261204Cl 変更
                        tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, a2, b2, 0);
                        }

                        //さらに角度範囲の上限、下限を表す同心円状の2直線
                        //var (sinCenter, cosCenter) = Math.SinCos(index * step); // 261130Cl 変更前
                        // 261130Cl 変更: 粗い刻みでは、扇形の中央でなく画素の中心の方位で半径を測る
                        var (sinCenter, cosCenter) = length < 8 ? Math.SinCos(Math.Atan2(pixelVertex[0].Y + pixelVertex[2].Y, pixelVertex[0].X + pixelVertex[2].X)) : Math.SinCos(index * step);
                        a1 = cosCenter;
                        b1 = sinCenter;
                        tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, a1, b1, minR);
                        tempPixelVertex = Geometry.GetPolygonDividedByLine(tempPixelVertex, -a1, -b1, -maxR);

                        //面積比を求めて強度を割り振り
                        double currentArea = Geometry.GetPolygonalArea(tempPixelVertex);
                        double ratio = currentArea / totalArea;
                        //tempProfileIntensity[index] += ratio * intensity; // 261130Cl 変更前 (刻みが 90° 以上のとき、配列の外に書いて例外になった)
                        tempProfileIntensity[index < tempProfileIntensity.Length ? index : index % length] += ratio * intensity;
                    }
                    } // 261204Cl 追加: 扇形で切った部分のループの終わり
                }
        }

        var profile = new Profile();
        for (int i = 0; i < length; i++)
            profile.Pt.Add(new PointD(i * step / Math.PI * 180, tempProfileIntensity[i] + tempProfileIntensity[i + length]));

        //double shift = 0; // 261230Cl 変更前 (下の switch 式で決める)
        //if (ChiRotation == Rotation.Counterclockwise) // 261124Cl 変更前 (X を i と length−i−1 で入れ替えると、χ が 1 ビンずれる: 0° が 359° に付く)
        //    for (int i = 0; i < length / 2; i++)
        //    {
        //        double temp = profile.Pt[i].X;
        //        //profile.Pt[i].X = profile.Pt[length - i - 1].X;
        //        profile.Pt[i] = new PointD(profile.Pt[length - i - 1].X, profile.Pt[i].Y);
        //        //profile.Pt[length - i - 1].X = temp;
        //        profile.Pt[length - i - 1] = new PointD(temp, profile.Pt[length - i - 1].Y);
        //    }
        // 261124Cl 修正 (所見 4): 反時計回りは χ' = (360° − χ) mod 360° に変換してから、下の原点のずらしを掛ける
        if (ChiRotation == Rotation.Counterclockwise)
            for (int i = 1; i < length; i++)
                profile.Pt[i] = new PointD(360 - profile.Pt[i].X, profile.Pt[i].Y);

        // 261230Cl 変更前
        //if (ChiRotation == Rotation.Clockwise)
        //{
        //    if (ChiDirection == Direction.Bottom) shift = -90;
        //    else if (ChiDirection == Direction.Left) shift = -180;
        //    else if (ChiDirection == Direction.Top) shift = -270;
        //}
        //else
        //{
        //    if (ChiDirection == Direction.Bottom) shift = -270;
        //    else if (ChiDirection == Direction.Left) shift = -180;
        //    else if (ChiDirection == Direction.Top) shift = -90;
        //}
        double shift = ChiDirection switch // 261230Cl 変更
        {
            Direction.Bottom => ChiRotation == Rotation.Clockwise ? -90 : -270,
            Direction.Left => -180,
            Direction.Top => ChiRotation == Rotation.Clockwise ? -270 : -90,
            _ => 0,
        };

        for (int i = 0; i < length; i++)
        {
            //profile.Pt[i].X += shift;
            profile.Pt[i] += new PointD(shift, 0);

            if (profile.Pt[i].X < 0)
                //profile.Pt[i].X += 360;
                profile.Pt[i] += new PointD(360, 0);
        }
        profile.Sort();

        return profile;
    }
    #endregion

    /// <summary>2theta-intensity histogram</summary>
    private static Profile GetConcenrticProfile(IntegralProperty iP)
    {
        //var thread = Environment.ProcessorCount; // 261111Cl 変更前 (スレッド数での固定分割をやめた)


        IP = iP;

        //積分領域全体のx上限,x下限, y上限、y下限を決める
        int xMin = int.MaxValue, yMin = int.MaxValue, xMax = int.MinValue, yMax = int.MinValue;
        // 261111Cl 画素ごとの % と / をやめ、行ごとに IndexOf(true)/LastIndexOf(true) で端を求める (結果は同一)
        if (IP.SrcWidth > 0)
        {
            for (int start = 0, row = 0; start < IsValid.Length; start += IP.SrcWidth, row++)
            {
                var span = IsValid.AsSpan(start, Math.Min(IP.SrcWidth, IsValid.Length - start));
                int first = span.IndexOf(true);
                if (first < 0) continue;
                xMin = Math.Min(first, xMin);
                yMin = Math.Min(row, yMin);
                xMax = Math.Max(span.LastIndexOf(true), xMax);
                yMax = Math.Max(row, yMax);
            }
        }
        else // 261111Cl 幅が 0 以下のときは旧来のループのまま (0 除算の例外も旧来どおり)
        for (int i = 0; i < IsValid.Length; i++)
            if (IsValid[i])
            {
                xMin = Math.Min(i % IP.SrcWidth, xMin);
                yMin = Math.Min(i / IP.SrcWidth, yMin);
                xMax = Math.Max(i % IP.SrcWidth, xMax);
                yMax = Math.Max(i / IP.SrcWidth, yMax);
            }

        #region 261111Cl 変更前 (スレッド数で行を均等に固定分割していた。下の ForEachRowChunkOrdered に置き換え)
        //        thread = Environment.ProcessorCount;
        //#if (DEBUG)
        //        thread = 1;
        //#endif

        //        //各スレッドの上限と下限を決める
        //        int[] yThreadMin = new int[thread];
        //        int[] yThreadMax = new int[thread];
        //        // 260712Cl 修正: 旧実装は (1) 最終スレッドを全域に拡張しないため剰余行が脱落し、(2) 包含的な yMax を排他的上限に使うため最終行も脱落していた。
        //        // 姉妹メソッド FindSpots(L356-359) と同じく、区間を [yMin, yMax] 包含として端数分だけ広げ、最終スレッドを yMax+1(排他) まで拡張する。
        //        // int yStep = (yMax - yMin) / thread; ... yThreadMax[i] = Math.Min(yMin + (i + 1) * yStep, yMax); // 260712Cl 変更前
        //        int yStep = (yMax - yMin + 1) / thread;
        //        for (int i = 0; i < thread; i++)
        //        {
        //            yThreadMin[i] = yMin + i * yStep;
        //            yThreadMax[i] = yMin + (i + 1) * yStep;
        //        }
        //        yThreadMax[thread - 1] = yMax + 1;// 最終行 yMax まで含める排他的上限 (下流ループは j < yThreadMax)
        #endregion
        // 261111Cl 並列度 (結果には影響しない)。旧来どおり DEBUG ビルドでは 1 スレッドで計算する
        int maxDegreeOfParallelism = -1;
#if (DEBUG)
        maxDegreeOfParallelism = 1;
#endif

        //フラットパネルモードの時
        if (IP.Camera == IntegralProperty.CameraEnum.FlatPanel)
        {
            //角度、距離、d値モードごとに、ステップの区切り位置(角度・d値モードは2θ、距離モードは中心からの距離の2乗)を設定する (261230Cl 訂正)
            if (IP.Mode == HorizontalAxis.Angle)
            {
                //R2 = new double[(int)((IP.EndAngle - IP.StartAngle) / IP.StepAngle) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
                R2 = new double[binCount(IP.StartAngle, IP.EndAngle, IP.StepAngle)]; // 261124Cl
                for (int i = 0; i < R2.Length; i++)
                    R2[i] = (i + 0.5) * IP.StepAngle + IP.StartAngle;//2016/12/27 変更
            }
            else if (IP.Mode == HorizontalAxis.d)//d-spacing modeのとき
            {
                //R2 = new double[(int)((IP.EndDspacing - IP.StartDspacing) / IP.StepDspacing) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
                R2 = new double[binCount(IP.StartDspacing, IP.EndDspacing, IP.StepDspacing)]; // 261124Cl
                //for (int i = R2.Length - 1; i >= 0; i--) // 261124Cl 変更前
                //    R2[R2.Length - 1 - i] = 2 * Math.Asin(IP.WaveLength / 2 / (IP.StartDspacing + (i + 0.5) * IP.StepDspacing));
                // 261124Cl 修正 (IPAnalyzer の査読の所見 1): R2[k] は角度のビン k の上側の境界。d と 2θ は逆順なので、d の出力 i (中心 dᵢ) の
                //          上側の角度の境界は dᵢ − step/2 から作る (旧は dᵢ + step/2 で、dᵢ + step の信号が dᵢ のビンに入っていた)。
                //          d ≤ λ/2 (sin が 1 を超える・d ≤ 0) は π とする (NaN にしない)。境界が 2θ より π/2 以上先なら積分の側で切らない。
                for (int i = R2.Length - 1; i >= 0; i--)
                {
                    double dBoundary = IP.StartDspacing + (i - 0.5) * IP.StepDspacing;
                    R2[R2.Length - 1 - i] = dBoundary > IP.WaveLength / 2 ? 2 * Math.Asin(IP.WaveLength / 2 / dBoundary) : Math.PI;
                }
            }
            else if (IP.Mode == HorizontalAxis.Length)
            {
                //R2 = new double[(int)((IP.EndLength - IP.StartLength) / IP.StepLength) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
                R2 = new double[binCount(IP.StartLength, IP.EndLength, IP.StepLength)]; // 261124Cl
                for (int i = 0; i < R2.Length; i++)
                {
                    double temp = IP.StartLength + (i + 0.5) * IP.StepLength;
                    R2[i] = temp * temp;
                }
            }
            else // 261217Cl 追加 (N2-44): 角度・d・長さ以外のモードはビンの境界を作れない。以前は R2 を作らずに使い、初回は NRE、2 回目からは前の計算の境界を使っていた
                throw new NotSupportedException($"The flat-panel integration does not support the horizontal axis '{IP.Mode}'.");
        }
        else//ガンドルフィーモードの時
        {
            //角度ステップの区切り位置を設定する
            //R2 = new double[(int)((IP.EndAngle - IP.StartAngle) / IP.StepAngle) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
            R2 = new double[binCount(IP.StartAngle, IP.EndAngle, IP.StepAngle)]; // 261124Cl
            for (int i = 0; i < R2.Length; i++)
                //R2[i] = (i - 0.5) * IP.StepAngle + IP.StartAngle; // 261130Cl 変更前 (GetProfileGandlfi は R2 を長さにしか使わず、境界は自分で作っていた)
                R2[i] = (i + 0.5) * IP.StepAngle + IP.StartAngle; // 261130Cl 変更: 新しい核では、平面と同じくビン i の上側の境界
        }
        int length = R2!.Length;

        #region 261111Cl 変更前 (スレッドごとの部分和。区間ごとの部分和は ForEachRowChunkOrdered の中で確保する)
        ////Profile(各ステップごとの強度)とPixels(各ステップに寄与したピクセル数)を作成
        //var tempProfileIntensity = new double[thread][][];
        //var tempContibutedPixels = new double[thread][][];
        //for (int i = 0; i < thread; i++)
        //{
        //    tempProfileIntensity[i] = new double[1][];
        //    tempContibutedPixels[i] = new double[1][];
        //    tempProfileIntensity[i][0] = new double[length];
        //    tempContibutedPixels[i][0] = new double[length];
        //}
        #endregion

        SetTiltParameter();

        double[] ProfileIntensity = new double[R2.Length];
        double[] ContributedPixels = new double[R2.Length];


        if (iP.Mode != HorizontalAxis.Angle)
        {
            //計算する交点をきめる
            IsCalcPosition = new bool[(IP.SrcHeight + 1) * (IP.SrcWidth + 1)];
            //int h = IP.SrcHeight; // 261230Cl 変更前 (未使用)
            int w = IP.SrcWidth;
            int jw, jw1, j1w1;

            // 260712Cl 修正: 排他的上限のままだと有効領域の最終行 yMax・最終列 xMax の交点が未計算になり積分から漏れる。包含的上限 (<=) に統一。
            for (int j = yMin; j <= yMax; j++)
            {
                jw = j * w;
                jw1 = j * (w + 1);
                j1w1 = (j + 1) * (w + 1);
                for (int i = xMin; i <= xMax; i++)
                    if (IsValid[jw + i])
                        IsCalcPosition[jw1 + i] = IsCalcPosition[jw1 + i + 1] = IsCalcPosition[j1w1 + i] = IsCalcPosition[j1w1 + i + 1] = true;
            }
        }

        //FlatPanelモードの時
        if (iP.Camera == IntegralProperty.CameraEnum.FlatPanel)
        {
            #region 261111Cl 変更前 (スレッド数で固定分割した行を並列に計算し、スレッドの番号順に合算していた)
            //if (IP.Mode == HorizontalAxis.Angle || IP.Mode == HorizontalAxis.d)
            //{
            //    // NativeWrapper.Histogram 版は managed 実装より速くならなかったため、managed 実装を採用。

            //    // 260712Cl 修正: xMax は有効領域の最大列(包含的)。下流は i < xMax の排他ループなので最終列が漏れる。xMax+1 を渡して最終列も積分する。
            //    Parallel.For(0, thread, i =>
            //            (tempProfileIntensity[i], tempContibutedPixels[i]) = GetProfileThreadWithTiltCorrectionNew(xMin, xMax + 1, yThreadMin[i], yThreadMax[i]));
            //}

            //else if (IP.Mode == HorizontalAxis.Length)
            //    // 260712Cl 修正: 同上 (最終列 xMax を含めるため xMax+1)
            //    Parallel.For(0, thread, i
            //        =>  GetProfileThreadWithTiltCorrection(xMin, xMax + 1, yThreadMin[i], yThreadMax[i], ref tempProfileIntensity[i][0], ref tempContibutedPixels[i][0]));


            //for (int i = 0; i < thread; i++)
            //    for (int j = 0; j < length; j++)
            //    {
            //        ProfileIntensity[j] += tempProfileIntensity[i][0][j];
            //        ContributedPixels[j] += tempContibutedPixels[i][0][j];
            //    }
            #endregion
            // 261111Cl 行 [yMin, yMax] を区間に分けて動的に配り、区間の番号順に合算する (内側の計算は旧来どおり)
            if (IP.Mode == HorizontalAxis.Angle || IP.Mode == HorizontalAxis.d)
            {
                // NativeWrapper.Histogram 版は managed 実装より速くならなかったため、managed 実装を採用。

                // 260712Cl 修正: xMax は有効領域の最大列(包含的)。下流は i < xMax の排他ループなので最終列が漏れる。xMax+1 を渡して最終列も積分する。
                ForEachRowChunkOrdered(yMin, yMax + 1, 2L * length,
                    (y0, y1) => GetProfileThreadWithTiltCorrectionNew(xMin, xMax + 1, y0, y1),
                    r =>
                    {
                        for (int j = 0; j < length; j++)
                        {
                            ProfileIntensity[j] += r.Profile[0][j];
                            ContributedPixels[j] += r.Pixels[0][j];
                        }
                    }, maxDegreeOfParallelism);
            }
            else if (IP.Mode == HorizontalAxis.Length)
                // 260712Cl 修正: 同上 (最終列 xMax を含めるため xMax+1)
                // 261111Cl 区間ごとに交点の作業配列 (幅+1)×2 を 3 本確保するので、その分も区間の大きさに数える
                ForEachRowChunkOrdered(yMin, yMax + 1, 2L * length + 6L * (IP.SrcWidth + 1),
                    (y0, y1) =>
                    {
                        var p = new double[length];
                        var x = new double[length];
                        GetProfileThreadWithTiltCorrection(xMin, xMax + 1, y0, y1, ref p, ref x);
                        return (Profile: p, Pixels: x);
                    },
                    r =>
                    {
                        for (int j = 0; j < length; j++)
                        {
                            ProfileIntensity[j] += r.Profile[j];
                            ContributedPixels[j] += r.Pixels[j];
                        }
                    }, maxDegreeOfParallelism);
        }
        //Gandolfiモードの時
        else
        {
            #region 261111Cl 変更前 (有効画素の数でスレッドに行を割り振り、lock で終わった順に合算していた → 実行ごとに結果が丸め誤差で揺れた。
            //                     また、有効画素を割り振られなかったスレッドが x=0 列と固定分割の行を計算してしまう不具合があった)
            //int[] xThreadMin = new int[thread], xThreadMax = new int[thread];
            ////まず、IsValidなピクセル数をカウント
            ////int average = IsValid.Count(b => b) / thread; // 261111Cl 変更前
            //int average = MemoryExtensions.Count(IsValid.AsSpan(), true) / thread; // 261111Cl 要素ごとのデリゲート呼び出しをやめ、ベクトル化された Span.Count に
            //int y = 0;
            //for (int i = 0; i < thread; i++)
            //{
            //    int count = 0;
            //    for (; y < iP.SrcHeight; y++)
            //    {
            //        for (int x = 0; x < IP.SrcWidth; x++)
            //        {
            //            if (IsValid[x + y * iP.SrcWidth])
            //            {
            //                if (count == 0)
            //                {
            //                    xThreadMin[i] = xThreadMax[i] = x;
            //                    yThreadMin[i] = yThreadMax[i] = y;
            //                }
            //                xThreadMin[i] = Math.Min(xThreadMin[i], x);
            //                xThreadMax[i] = Math.Max(xThreadMax[i], x);
            //                yThreadMax[i] = Math.Max(yThreadMax[i], y);
            //                count++;
            //            }
            //        }
            //        if (i != thread - 1 && count > average)
            //        {
            //            y++;
            //            break;
            //        }
            //    }
            //}

            //Parallel.For(0, thread, i =>
            //{
            //    GetProfileGandlfi(xThreadMin[i], xThreadMax[i] + 1, yThreadMin[i], yThreadMax[i] + 1, ref tempProfileIntensity[i][0], ref tempContibutedPixels[i][0]);
            //    lock (lockObj)
            //    {
            //        for (int j = 0; j < length; j++)
            //        {
            //            ProfileIntensity[j] += tempProfileIntensity[i][0][j];
            //            ContributedPixels[j] += tempContibutedPixels[i][0][j];
            //        }
            //    }
            //});
            #endregion
            // 261111Cl 行 [yMin, yMax] を区間に分けて動的に配り、区間の番号順に合算する。列は有効領域全体の [xMin, xMax]
            //          (GetProfileGandlfi の画素ごとの寄与は画素の位置だけで決まり、渡す範囲には依らない)
            //          区間ごとに区切りの表 3 本 (長さ length) を確保し、区間の境で重なる頂点 1 行分を計算し直す (頂点 1 個 ≈ 三角関数 3 回と確保で double 約 40 個分) ので、
            //          その分も区間の手間に数える
            //ForEachRowChunkOrdered(yMin, yMax + 1, 5L * length + 40L * ((long)xMax - xMin + 2), // 261130Cl 変更前 (17 行)
            //    (y0, y1) =>
            //    {
            //        var p = new double[length];
            //        var x = new double[length];
            //        GetProfileGandlfi(xMin, xMax + 1, y0, y1, ref p, ref x);
            //        return (Profile: p, Pixels: x);
            //    },
            //    r =>
            //    {
            //        for (int j = 0; j < length; j++)
            //        {
            //            ProfileIntensity[j] += r.Profile[j];
            //            ContributedPixels[j] += r.Pixels[j];
            //        }
            //    }, maxDegreeOfParallelism);
            // 261130Cl 変更 (作者の決定): 円筒に対応させた共通の核で積分する。旧 GetProfileGandlfi は、1 画素が複数のビンにまたがるとき
            //   赤道上の画素の強度を両端のビンだけに入れていた (中央のビンが 0 になり、平均の 2θ もずれた)。分母の単位 (検出器の面積 mm²) は旧と同じ
            ForEachRowChunkOrdered(yMin, yMax + 1, 2L * length,
                (y0, y1) => GetProfileThreadWithTiltCorrectionNew(xMin, xMax + 1, y0, y1, clipLower: true),
                r =>
                {
                    for (int j = 0; j < length; j++)
                    {
                        ProfileIntensity[j] += r.Profile[0][j];
                        ContributedPixels[j] += r.Pixels[0][j];
                    }
                }, maxDegreeOfParallelism);
        }

        //Profile変数に代入
        Profile profile = new();

        //フラットパネルモードの時
        if (IP.Camera == IntegralProperty.CameraEnum.FlatPanel)
        {
            if (IP.Mode == HorizontalAxis.Angle)//角度モードのとき
                for (int i = 0; i < length; i++)
                {
                    //double cosTwoTheta = Math.Cos(i * IP.StepAngle + IP.StartAngle);
                    //double temp = ProfileIntensity[i] / ContributedPixels[i] / cosTwoTheta/ cosTwoTheta/ cosTwoTheta; //cos2Θの3乗で割ることによって、BB光学系と一致させる
                    //20161227 変更
                    var temp = ProfileIntensity[i] / ContributedPixels[i];
                    //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
                    if (!double.IsFinite(temp)) // 261230Cl 変更
                        temp = 0;
                    double x = (i * IP.StepAngle + IP.StartAngle) / Math.PI * 180.0;
                    profile.Pt.Add(new PointD(x, temp));
                    profile.Err.Add(new PointD(x, temp / Math.Sqrt(ProfileIntensity[i])));
                }
            else if (IP.Mode == HorizontalAxis.d)//d値のモードのとき
                for (int i = 0; i < length; i++)
                {
                    double tempD = i * IP.StepDspacing + IP.StartDspacing;
                    double temp = ProfileIntensity[length - 1 - i] / ContributedPixels[length - 1 - i];
                    //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
                    if (!double.IsFinite(temp)) // 261230Cl 変更
                        temp = 0;
                    profile.Pt.Add(new PointD(tempD * 10, temp));
                    // 260712Cl 修正: d値モードは強度を反転(length-1-i)して出力するのに、誤差だけ鏡像位置 ProfileIntensity[i] の統計で割っていた。Pt と同じビンを参照させる。
                    // profile.Err.Add(new PointD(tempD * 10, temp / Math.Sqrt(ProfileIntensity[i]))); // 260712Cl 変更前
                    profile.Err.Add(new PointD(tempD * 10, temp / Math.Sqrt(ProfileIntensity[length - 1 - i])));
                }
            else if (IP.Mode == HorizontalAxis.Length)//Lengthモードのとき
                for (int i = 0; i < length; i++)
                {
                    var temp = ProfileIntensity[i] / ContributedPixels[i];
                    //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
                    if (!double.IsFinite(temp)) // 261230Cl 変更
                        temp = 0;
                    double x = i * IP.StepLength + IP.StartLength;
                    profile.Pt.Add(new PointD(x, temp));
                    profile.Err.Add(new PointD(x, temp / Math.Sqrt(ProfileIntensity[i])));
                }

        }
        //ガンドルフィーモードの時
        else
        {
            for (int i = 0; i < length; i++)
            {
                double temp = ProfileIntensity[i] / ContributedPixels[i];
                //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
                if (!double.IsFinite(temp)) // 261230Cl 変更
                    temp = 0;
                double x = (i * IP.StepAngle + IP.StartAngle) / Math.PI * 180.0;
                profile.Pt.Add(new PointD(x, temp));
                profile.Err.Add(new PointD(x, temp / Math.Sqrt(ProfileIntensity[i])));
            }
        }
        //tempProfileIntensity = null; // 261111Cl 変更前 (スレッドごとの部分和は無くなった)
        //tempContibutedPixels = null;
        return profile;
    }

    public static Profile[] GetConcenrticProfilesBySector(IntegralProperty iP, int chiDivision)
    {
        IP = iP;
        //var thread = Environment.ProcessorCount; // 261111Cl 変更前 (下の Parallel.For とともに)
        //int yStep = IP.SrcHeight / thread + 1;

        //R2 = new double[(int)((IP.EndAngle - IP.StartAngle) / IP.StepAngle) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
        R2 = new double[binCount(IP.StartAngle, IP.EndAngle, IP.StepAngle)]; // 261124Cl
        for (int i = 0; i < R2.Length; i++)
            R2[i] = (i + 0.5) * IP.StepAngle + IP.StartAngle;//2016/12/27 変更

        int length = R2.Length;

        SetTiltParameter();

        var profiles = new double[chiDivision, length];
        var pixels = new double[chiDivision, length];

        #region 261111Cl 変更前 (スレッド数で行を均等に固定分割し、lock で終わった順に合算していた → 負荷が偏り、実行ごとに結果が丸め誤差で揺れた)
        //Parallel.For(0, thread, i =>
        //{
        //    var (tempProfile, tempPixels) = GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, i * yStep, Math.Min((i + 1) * yStep, iP.SrcHeight), chiDivision);
        //    lock (lockObj)
        //        for (int h = 0; h < chiDivision; h++)
        //            for (int w = 0; w < length; w++)
        //                if (tempPixels[h][w] > 0)
        //                {
        //                    pixels[h, w] += tempPixels[h][w];
        //                    profiles[h, w] += tempProfile[h][w];
        //                }

        //});
        #endregion
        // 261111Cl 行を区間に分けて動的に配り、区間の番号順に合算する (内側の計算・合算の条件は旧来どおり)
        ForEachRowChunkOrdered(0, iP.SrcHeight, 2L * chiDivision * length,
            //(y0, y1) => GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, y0, y1, chiDivision), // 261130Cl 変更前
            (y0, y1) => GetProfileThreadWithTiltCorrectionNew(0, iP.SrcWidth, y0, y1, chiDivision, clipLower: IP.Camera == IntegralProperty.CameraEnum.Gandolfi), // 261130Cl 変更: 1D (GetConcenrticProfile) と同じ条件
            r =>
            {
                for (int h = 0; h < chiDivision; h++)
                    for (int w = 0; w < length; w++)
                        if (r.Pixels[h][w] > 0)
                        {
                            pixels[h, w] += r.Pixels[h][w];
                            profiles[h, w] += r.Profile[h][w];
                        }
            });
        var destProfiles = new Profile[chiDivision];
        for (int j = 0; j < chiDivision; j++)
        {
            destProfiles[j] = new Profile();
            for (int i = 0; i < length; i++)
            {
                double temp = profiles[j, i] / pixels[j, i];
                //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
                if (!double.IsFinite(temp)) // 261230Cl 変更
                    temp = 0;
                double x = (i * IP.StepAngle + IP.StartAngle) / Math.PI * 180.0;
                destProfiles[j].Pt.Add(new PointD(x, temp));
                destProfiles[j].Err.Add(new PointD(x, temp / Math.Sqrt(profiles[j, i])));
            }
        }

        return destProfiles;
    }

    #region GetProfile　Gandlfi用
    /// <summary>ガンドルフィーカメラ用の計算 (261130Cl: 使われていない。GetProfileThreadWithTiltCorrectionNew に置き換えた)</summary>
    private static void GetProfileGandlfi(int xMin, int xMax, int yMin, int yMax, ref double[] profile, ref double[] pixels)
    {
        double centerX = IP!.CenterX, centerY = IP.CenterY;
        double pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY;
        int width = IP.SrcWidth;
        double r = IP.GandolfiRadius;
        //double phi = IP.phi;
        //double tau = IP.tau;
        double CL = IP.FilmDistance;

        var m1 = new Matrix3D(CosTau, SinTau * SinPhi, SinTau * CosPhi, 0, CosPhi, -SinPhi, -SinTau, CosTau * SinPhi, CosTau * CosPhi);

        //ピクセル座標を実空間座標に変換するFunc
        Func<double, double, Vector3DBase> convPixelToReal;
        if (SinTau == 0 && SinPhi == 0)
            convPixelToReal = new Func<double, double, Vector3DBase>((x, y) => new Vector3DBase(
                         Math.Sin((x - centerX) * pixSizeX / r) * r,
                         pixSizeY * (-y + centerY),
                         (Math.Cos((x - centerX) * pixSizeX / r) - 1) * r));
        else
            convPixelToReal = new Func<double, double, Vector3DBase>((x, y) => m1 * new Vector3DBase(
                             Math.Sin((x - centerX) * pixSizeX / r) * r,
                             pixSizeY * (-y + centerY),
                             (Math.Cos((x - centerX) * pixSizeX / r) - 1) * r));
        //実空間座標を2Θに変換するFunc
        var convRealToTwoTheta = new Func<Vector3DBase, double>((v) => Math.Acos((v.Z + CL) / Math.Sqrt(v.X * v.X + v.Y * v.Y + (v.Z + CL) * (v.Z + CL))));

        //角度ステップの区切り位置を設定する
        //int length = (int)((IP.EndAngle - IP.StartAngle) / IP.StepAngle) + 1; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
        int length = binCount(IP.StartAngle, IP.EndAngle, IP.StepAngle); // 261124Cl
        //var divisions = new List<double>(); // 261111Cl 変更前
        //var divisions = new double[length]; // 261111Cl 二分探索のため配列で持つ
        //var tan = new double[length];
        //var sec = new double[length];
        //for (int i = 0; i < length; i++)
        // 261124Cl 修正 (所見 5): divisions[i] はビン i の下側の境界。length 個のビンには length + 1 個の境界が要る (旧は最終ビンの上側の境界が無く、最終ビンに強度が入らなかった)
        var divisions = new double[length + 1];
        var tan = new double[length + 1];
        var sec = new double[length + 1];
        for (int i = 0; i <= length; i++)
        {
            //divisions.Add((i - 0.5) * IP.StepAngle + IP.StartAngle); // 261111Cl 変更前
            divisions[i] = (i - 0.5) * IP.StepAngle + IP.StartAngle;
            tan[i] = Math.Tan(divisions[i]) * Math.Tan(divisions[i]);
            sec[i] = 1 / Math.Cos(divisions[i]) / Math.Cos(divisions[i]);
        }
        // 261111Cl divisions が狭義単調増加 (NaN なし) のときだけ二分探索を使う。そうでなければ旧来の線形探索。
        bool divisionsIncreasing = true;
        //for (int i = 1; i < length; i++) // 261124Cl 変更前
        for (int i = 1; i <= length; i++) // 261124Cl 境界は length + 1 個
            if (!(divisions[i - 1] < divisions[i])) { divisionsIncreasing = false; break; }

        // 261111Cl 追加: Matrix3D の乗算と同じ a1*b1 + a2*b2 + a3*b3 (FMA の入れ子)。下の m2 をスカラーで書き下すのに使う
        static double dot3(double a1, double b1, double a2, double b2, double a3, double b3)
            => Math.FusedMultiplyAdd(a1, b1, Math.FusedMultiplyAdd(a2, b2, a3 * b3));

        //ピクセル座標=>実空間の変換と、実空間＝＞2Θの変換を先にやっておく
        var realCenter = new Vector3DBase[(xMax - xMin) * (yMax - yMin)];
        var realVertex = new Vector3DBase[(xMax - xMin + 1) * (yMax - yMin + 1)];
        var twoThetaCenter = new double[(xMax - xMin) * (yMax - yMin)];
        var twoThetaVertex = new double[(xMax - xMin + 1) * (yMax - yMin + 1)];
        var isValidVertex = new bool[(xMax - xMin + 1) * (yMax - yMin + 1)];

        for (int y = yMin; y < yMax; y++)
            for (int x = xMin; x < xMax; x++)
                if (IsValid[x + y * width])
                {
                    int index = x - xMin + (y - yMin) * (xMax - xMin);
                    realCenter[index] = convPixelToReal(x, y);
                    twoThetaCenter[index] = convRealToTwoTheta(realCenter[index]);
                    isValidVertex[x - xMin + (y - yMin) * (xMax - xMin + 1)] = isValidVertex[x - xMin + 1 + (y - yMin) * (xMax - xMin + 1)] =
                    isValidVertex[x - xMin + (y - yMin + 1) * (xMax - xMin + 1)] = isValidVertex[x - xMin + 1 + (y - yMin + 1) * (xMax - xMin + 1)] = true;
                }
        for (int y = yMin; y < yMax + 1; y++)
            for (int x = xMin; x < xMax + 1; x++)
            {
                int index = x - xMin + (y - yMin) * (xMax - xMin + 1);
                if (isValidVertex[index])
                {
                    realVertex[index] = convPixelToReal(x - 0.5, y - 0.5);
                    twoThetaVertex[index] = convRealToTwoTheta(realVertex[index]);
                }
            }

        for (int y = yMin; y < yMax; y++)
            for (int x = xMin; x < xMax; x++)
            {
                if (IsValid[x + y * width])
                {
                    var intensity = Intensity[x + y * width];
                    // x, yピクセル座標を実空間に変換

                    //四隅の2Θを求める
                    #region 261111Cl 変更前 (画素ごとに 4 要素の配列を確保して MinMax)
                    //var twoTheta = new[] {
                    //    twoThetaVertex[x - xMin + (y - yMin) * (xMax - xMin + 1)],
                    //    twoThetaVertex[x - xMin + 1 + (y - yMin) * (xMax - xMin + 1)],
                    //    twoThetaVertex[x - xMin + 1 + (y - yMin + 1) * (xMax - xMin + 1)],
                    //    twoThetaVertex[x - xMin + (y - yMin + 1) * (xMax - xMin + 1)]
                    //};

                    //var (minTwoTheta, maxTwoTheta) = twoTheta.MinMax();
                    ////double maxTwoTheta = twoTheta.Max(), minTwoTheta = twoTheta.Min();
                    #endregion
                    // 261111Cl 4 値の最小・最大を Math.Min/Max で求める (2θ = Acos は -0 を返さないので順序に依らず同値)。
                    //          NaN を含むときだけ旧来の MinMax (SimdLinq) を使い、NaN の扱いを旧来どおりにする。
                    double tt0 = twoThetaVertex[x - xMin + (y - yMin) * (xMax - xMin + 1)],
                        tt1 = twoThetaVertex[x - xMin + 1 + (y - yMin) * (xMax - xMin + 1)],
                        tt2 = twoThetaVertex[x - xMin + 1 + (y - yMin + 1) * (xMax - xMin + 1)],
                        tt3 = twoThetaVertex[x - xMin + (y - yMin + 1) * (xMax - xMin + 1)];
                    double minTwoTheta, maxTwoTheta;
                    if (double.IsNaN(tt0) || double.IsNaN(tt1) || double.IsNaN(tt2) || double.IsNaN(tt3))
                    {
                        // (minTwoTheta, maxTwoTheta) = new[] { tt0, tt1, tt2, tt3 }.MinMax(); // 261111Cl 変更前 (SimdLinq)
                        // 261111Cl 変更: SimdLinq を外したので、旧の SimdLinq MinMax (4 要素・Vector256 の経路) をスカラーで正確に再現する。
                        //   旧: 4 値を 1 本の Vector256 に載せ、レーン 0 (tt0) から始めて「より小さい / 大きいなら置き換える」で畳んでいた。
                        //   NaN は比較が偽なので、tt0 が NaN なら結果も NaN、tt1〜tt3 の NaN は無視される (配列を確保しない以外は旧と同じ)。
                        //   ※ AVX2 の無い CPU (Vector128 の経路) では旧の結果が異なっていたが、その環境は対象外とする。
                        minTwoTheta = maxTwoTheta = tt0;
                        if (tt1 < minTwoTheta) minTwoTheta = tt1;
                        if (tt1 > maxTwoTheta) maxTwoTheta = tt1;
                        if (tt2 < minTwoTheta) minTwoTheta = tt2;
                        if (tt2 > maxTwoTheta) maxTwoTheta = tt2;
                        if (tt3 < minTwoTheta) minTwoTheta = tt3;
                        if (tt3 > maxTwoTheta) maxTwoTheta = tt3;
                    }
                    else
                    {
                        minTwoTheta = Math.Min(Math.Min(tt0, tt1), Math.Min(tt2, tt3));
                        maxTwoTheta = Math.Max(Math.Max(tt0, tt1), Math.Max(tt2, tt3));
                    }

                    //if (maxTwoTheta > divisions[0] && minTwoTheta < divisions[length - 1])//全区切り内にピクセルが(一部でも)収まっている場合（完全に範囲外の時は除外） // 261124Cl 変更前
                    if (maxTwoTheta > divisions[0] && minTwoTheta < divisions[length])//全区切り内にピクセルが(一部でも)収まっている場合（完全に範囲外の時は除外） // 261124Cl 最後の境界は divisions[length]
                    {
                        //最小インデックスと最大インデックスを求める
                        //int minIndex = Math.Max(0, divisions.FindLastIndex(d => d < minTwoTheta)); // 261111Cl 変更前
                        //int maxIndex = Math.Min(length - 1, divisions.FindIndex(d => d > maxTwoTheta)); // 261111Cl 変更前
                        // 261111Cl List の線形走査をやめ、二分探索で同じ添字を求める。ここでは min/max は NaN でない (上の比較が true)。
                        //          FindLastIndex(d < min) = (min 未満の個数) - 1、FindIndex(d > max) = (max 以下の個数) (全要素が max 以下なら -1)。
                        int minIndex, maxIndex;
                        if (divisionsIncreasing)
                        {
                            int bsMin = divisions.AsSpan().BinarySearch(minTwoTheta);
                            minIndex = Math.Max(0, (bsMin >= 0 ? bsMin : ~bsMin) - 1);
                            int bsMax = divisions.AsSpan().BinarySearch(maxTwoTheta);
                            int firstOver = bsMax >= 0 ? bsMax + 1 : ~bsMax;
                            //maxIndex = Math.Min(length - 1, firstOver < length ? firstOver : -1); // 261124Cl 変更前
                            maxIndex = firstOver <= length ? firstOver : -1;
                        }
                        else
                        {
                            minIndex = Math.Max(0, Array.FindLastIndex(divisions, d => d < minTwoTheta));
                            //maxIndex = Math.Min(length - 1, Array.FindIndex(divisions, d => d > maxTwoTheta)); // 261124Cl 変更前
                            maxIndex = Array.FindIndex(divisions, d => d > maxTwoTheta);
                        }
                        // 261124Cl 修正 (所見 5): 画素が最後の境界を越える (max 以上の境界が無い = −1) ときは、最後の境界まで切り分ける (旧はこの画素を丸ごと落としていた)。
                        //          境界より先の残りは範囲外なので加えない
                        if (maxIndex < 0)
                            maxIndex = length;

                        //最大インデックスと最小インデックスの差が1の場合(ピクセルがすっぽり一つの区切り内に収まるとき)
                        if (maxIndex - minIndex == 1 && divisions[minIndex] < minTwoTheta && divisions[maxIndex] > maxTwoTheta)
                        {
                            profile[minIndex] += intensity;
                            pixels[minIndex] += pixSizeX * pixSizeY;
                        }
                        //最大インデックスと最小インデックスの差が2以上の場合(ピクセルが一つの区切り内に収まらないとき)
                        else
                        {
                            var v = realCenter[x - xMin + (y - yMin) * (xMax - xMin)];
                            var v1 = realVertex[x - xMin + (y - yMin) * (xMax - xMin + 1)];
                            var v2 = realVertex[x - xMin + 1 + (y - yMin) * (xMax - xMin + 1)];

                            var arc = (x - centerX) * pixSizeX;
                            var (sinAR, cosAR) = Math.SinCos(arc / r);
                            double sinGamma = CosTau * cosAR + SinTau * sinAR, cosGamma = SinTau * cosAR - CosTau * sinAR;

                            double CLplusZ = CL + v.Z;
                            double A = v.X * CLplusZ, B = v.Y * CLplusZ, C = v.X * v.X + v.Y * v.Y;

                            double cosAlpha = -B * CosPhi + C * SinPhi, sinAlpha = (C * CosPhi + B * SinPhi) * cosGamma + A * sinGamma;
                            var temp = Math.Sqrt(cosAlpha * cosAlpha + sinAlpha * sinAlpha);
                            cosAlpha /= temp;
                            sinAlpha /= temp;

                            #region 261111Cl 変更前 (画素ごとに Matrix3D ×4 (Inverse・積を含む) と Vector3DBase ×9 を割り当てていた)
                            //Matrix3D m2 = new Matrix3D(-cosAlpha, sinAlpha, 0, -sinAlpha, -cosAlpha, 0, 0, 0, 1) *
                            //    new Matrix3D(sinGamma, cosGamma * SinPhi, cosGamma * CosPhi, 0, CosPhi, -SinPhi, -cosGamma, sinGamma * SinPhi, sinGamma * CosPhi).Inverse();

                            ////var p = new PointD[] { (m2 * (v1 - v)).ToPointD(), (m2 * (v2 - v)).ToPointD(), (m2 * (v3 - v)).ToPointD(), (m2 * (v4 - v)).ToPointD() };
                            //var p1 = (m2 * (v1 - v)).ToPointD;
                            //var p2 = (m2 * (v2 - v)).ToPointD;
                            //var p = new PointD[] { p1, p2, -p1, -p2 };

                            ////var vh = new Vector3DBase(sinGamma, cosGamma * SinPhi, cosGamma * CosPhi);
                            ////var vv = new Vector3DBase(0, CosPhi, -SinPhi);
                            //var vq = sinAlpha * new Vector3DBase(sinGamma, cosGamma * SinPhi, cosGamma * CosPhi) - cosAlpha * new Vector3DBase(0, CosPhi, -SinPhi);

                            //double vqZY2 = vq.X * v.X + vq.Y * v.Y;
                            //double vqZ2 = vq.Z * vq.Z;
                            #endregion
                            // 261111Cl 上の行列演算を、Matrix3D.Inverse と operator * (dot3 = FMA の入れ子) と同じ式・同じ順序のスカラー計算で書き下す (ビット一致)。
                            //          b = new Matrix3D(e11, e21, e31, e12, e22, e32, e13, e23, e33) の各要素
                            double b11 = sinGamma, b21 = cosGamma * SinPhi, b31 = cosGamma * CosPhi,
                                b12 = 0, b22 = CosPhi, b32 = -SinPhi,
                                b13 = -cosGamma, b23 = sinGamma * SinPhi, b33 = sinGamma * CosPhi;
                            // b.Inverse() (det == 0 なら単位行列)
                            double det = -b13 * b22 * b31 + b12 * b23 * b31 + b13 * b21 * b32 - b11 * b23 * b32 - b12 * b21 * b33 + b11 * b22 * b33;
                            double i11 = 1, i12 = 0, i13 = 0, i21 = 0, i22 = 1, i23 = 0, i31 = 0, i32 = 0, i33 = 1;
                            if (det != 0)
                            {
                                i11 = (-b23 * b32 + b22 * b33) / det;
                                i12 = (b13 * b32 - b12 * b33) / det;
                                i13 = (-b13 * b22 + b12 * b23) / det;
                                i21 = (b23 * b31 - b21 * b33) / det;
                                i22 = (-b13 * b31 + b11 * b33) / det;
                                i23 = (b13 * b21 - b11 * b23) / det;
                                i31 = (-b22 * b31 + b21 * b32) / det;
                                i32 = (b12 * b31 - b11 * b32) / det;
                                i33 = (-b12 * b21 + b11 * b22) / det;
                            }
                            // m2 = a * b.Inverse() の 1・2 行目 (a: E11=-cosα, E12=-sinα, E13=0, E21=sinα, E22=-cosα, E23=0)。3 行目は ToPointD で捨てるので不要
                            double m11 = dot3(-cosAlpha, i11, -sinAlpha, i21, 0.0, i31), m12 = dot3(-cosAlpha, i12, -sinAlpha, i22, 0.0, i32), m13 = dot3(-cosAlpha, i13, -sinAlpha, i23, 0.0, i33);
                            double m21 = dot3(sinAlpha, i11, -cosAlpha, i21, 0.0, i31), m22 = dot3(sinAlpha, i12, -cosAlpha, i22, 0.0, i32), m23 = dot3(sinAlpha, i13, -cosAlpha, i23, 0.0, i33);
                            // (m2 * (v1 - v)).ToPointD, (m2 * (v2 - v)).ToPointD
                            double d1x = v1.X - v.X, d1y = v1.Y - v.Y, d1z = v1.Z - v.Z;
                            double d2x = v2.X - v.X, d2y = v2.Y - v.Y, d2z = v2.Z - v.Z;
                            var p1 = new PointD(dot3(m11, d1x, m12, d1y, m13, d1z), dot3(m21, d1x, m22, d1y, m23, d1z));
                            var p2 = new PointD(dot3(m11, d2x, m12, d2y, m13, d2z), dot3(m21, d2x, m22, d2y, m23, d2z));
                            var p = new PointD[] { p1, p2, -p1, -p2 };

                            // vq = sinα * (sinγ, cosγ sinφ, cosγ cosφ) - cosα * (0, cosφ, -sinφ)
                            double vqX = sinAlpha * sinGamma - cosAlpha * 0.0,
                                vqY = sinAlpha * (cosGamma * SinPhi) - cosAlpha * CosPhi,
                                vqZ = sinAlpha * (cosGamma * CosPhi) - cosAlpha * -SinPhi;

                            double vqZY2 = vqX * v.X + vqY * v.Y;
                            double vqZ2 = vqZ * vqZ;
                            double totalArea = Geometry.GetPolygonalArea(p), residualArea = totalArea;
                            for (int i = minIndex; i <= maxIndex; i++)
                            {
                                if (divisions[i] < minTwoTheta)
                                { }
                                else if (divisions[i] > maxTwoTheta && i > 0)
                                {
                                    profile[i - 1] += intensity * residualArea / totalArea;
                                    pixels[i - 1] += residualArea;
                                }
                                else
                                {
                                    //double d1 = vqZY2 - tan[i] * vq.Z * CLplusZ; // 261111Cl 変更前
                                    double d1 = vqZY2 - tan[i] * vqZ * CLplusZ; // 261111Cl vq をスカラー化
                                    double d3 = sec[i] * vqZ2 - 1;
                                    double d2 = Math.Sqrt(d1 * d1 + d3 * (C - tan[i] * CLplusZ * CLplusZ));

                                    var d = Math.Abs((d1 + d2) / d3) < Math.Abs((d1 - d2) / d3) ? (d1 + d2) / d3 : (d1 - d2) / d3;

                                    p = Geometry.GetPolygonDividedByLine(p, 0, 1, d);
                                    var area = Geometry.GetPolygonalArea(p);
                                    if (i > 0)
                                    {
                                        profile[i - 1] += intensity * (residualArea - area) / totalArea;
                                        pixels[i - 1] += residualArea - area;
                                    }
                                    residualArea = area;
                                }
                            }
                        }
                    }
                }
            }
    }
    #endregion

    #region GetProfile 旧バージョン  FindParameterで使う
    /// <summary>TiltCorrectionの時にのみ呼ばれる</summary>
    /// <remarks>261217Cl 追記 (N2-98): <see cref="SetFindTiltParameter"/> の直後に、同じ幾何で呼ぶこと。間に幾何 (中心・刻みなど) の値・画像・マスク (SetMask) を
    /// 変えると、参照の検査は通っても準備の配列と食い違う (IPAnalyzer の FormFindParameter は準備と取得を続けて呼ぶ)</remarks>
    public static Profile GetProfileForFindTiltCorrection(IntegralProperty iP)
    {
        // 261217Cl 追加 (N2-45): SetFindTiltParameter が最後まで準備していないとき (呼んでいない・EndLength が NaN で途中で返した) は、
        //   前の計算の配列を使わずに例外にする (以前は初回は NRE、2 回目からは前の幾何の配列でプロファイルを作っていた)
        //   261217Cl 変更 (N2-92): 準備の後に別の計算が幾何・配列を差し替えたとき、別の幾何 (引数) を渡したときも同じ (以前は混ざった状態で計算した)
        if (findTiltState is not { } s || !ReferenceEquals(s.IP, iP) || !ReferenceEquals(s.IP, IP) || !ReferenceEquals(s.R2, R2)
            || !ReferenceEquals(s.YMin, yThreadMin) || !ReferenceEquals(s.YMax, yThreadMax) || !ReferenceEquals(s.IsCalc, IsCalcPosition)
            || IP == null || R2 == null || yThreadMin == null || yThreadMax == null || IsCalcPosition == null)
            throw new InvalidOperationException("Call SetFindTiltParameter with a finite end length (and the same geometry) right before GetProfileForFindTiltCorrection.");
        var thread = Environment.ProcessorCount;

        int i, j;
        //Profile(各ステップごとの強度)とPixels(各ステップに寄与したピクセル数)を作成
        int length = R2!.Length;
        double[] ProfileIntensity = new double[length];
        double[] ContributedPixels = new double[length];

        double[][] tempProfileIntensity = new double[thread][];
        double[][] tempContibutedPixels = new double[thread][];
        for (i = 0; i < thread; i++)
        {
            tempProfileIntensity[i] = new double[length];
            tempContibutedPixels[i] = new double[length];
        }

        //ここからスレッド起動
        Parallel.For(0, thread, i => GetProfileThreadWithTiltCorrection(xMin, xMax, yThreadMin![i], yThreadMax![i], ref tempProfileIntensity[i], ref tempContibutedPixels[i]));

        //各スレッドの結果をまとめる
        for (i = 0; i < R2.Length; i++)
            ContributedPixels[i] = ProfileIntensity[i] = 0;
        for (i = 0; i < thread; i++)
            for (j = 0; j < length; j++)
            {
                ProfileIntensity[j] += tempProfileIntensity[i][j];
                ContributedPixels[j] += tempContibutedPixels[i][j];
            }

        //Profile変数に代入
        Profile p = new();
        double temp;
        for (i = 0; i < length; i++)
        {
            temp = 10 * ProfileIntensity[i] / ContributedPixels[i];
            //if (double.IsNaN(temp) || double.IsInfinity(temp)) // 261230Cl 変更前
            if (!double.IsFinite(temp)) // 261230Cl 変更
                temp = 0;
            p.Pt.Add(new PointD(i * IP!.StepLength + IP.StartLength, temp));
        }
        return p;
    }

    // 261230Cl 変更前 (未使用)
    //private delegate void GetProfileThreadDelegateWithTiltCorrection(int xMin, int xMax, int yMin, int yMax, ref double[] profile, ref double[] pixels);

    /// <summary>2theta-intensity histgram (旧バージョン)</summary>
    public static void GetProfileThreadWithTiltCorrection(int xMin, int xMax, int yMin, int yMax, ref double[] profile, ref double[] pixels)
    {
        int i, j, k, width, kStart;
        double I, area1, area2;
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        if (R2 == null || IsCalcPosition == null) throw new InvalidOperationException("The bin boundaries (Ring.R2) or the intersections to compute are not set."); // 261217Cl 追加 (N2-93)
        width = IP!.SrcWidth;
        int jWidth;
        int xMax1 = xMax + 1;
        int width1 = width + 1;
        int width2 = width1 + 1;

        int length = R2!.Length;

        double x1, y1, x2, y2, x3, y3, x4, y4;
        double r1, r2, r3, r4;
        double sqrt;
        double Area;

        double x12, y12, x13, y13, x24, y24, x34, y34;
        //x12 = y12 = x13 = y13 = x24 = y24 = x34 = y34 = 0;

        double xx12, yy12, xy12, xx13, yy13, xy13, xx24, yy24, xy24, xx34, yy34, xy34;
        double xx12sq, yy12sq, xy12sq, xx13sq, yy13sq, xy13sq, xx24sq, yy24sq, xy24sq, xx34sq, yy34sq, xy34sq;
        double xxyy12, xxyy13, xxyy24, xxyy34;

        xx12 = yy12 = xy12 = xx13 = yy13 = xy13 = xx24 = yy24 = xy24 = xx34 = yy34 = xy34
            = xx12sq = yy12sq = xy12sq = xx13sq = yy13sq = xy13sq = xx24sq = yy24sq = xy24sq = xx34sq = yy34sq = xy34sq
            = xxyy12 = xxyy13 = xxyy24 = xxyy34 = 0;

        double FD = IP.FilmDistance;
        //傾き補正
        double tempY2TanKsi, numer4;
        double tempY2numer1, tempY2numer3, tempY2denom1plusFD;
        double tempX;
        double[]? IntersectionPointX = new double[(width + 1) * 2];
        double[]? IntersectionPointY = new double[(width + 1) * 2];
        double[]? IntersectionPointR2 = new double[(width + 1) * 2];
        double centerX = IP.CenterX;
        double centerY = IP.CenterY;
        double pixSizeX = IP.PixSizeX;
        double pixSizeY = IP.PixSizeY;

        double tempY2;
        int j1width1;

        // 261204Cl 追加: 扇形の積分領域。境界にかかる画素は、扇形に入る面積の割合を強度と分母の両方に掛ける
        //   (この核は画素を同心円で切る式が四角形専用なので、境界で切った形ではなく割合で扱う。扇形に入る部分の 2θ の分布は画素全体と同じとみなす)。
        //   割合は、SetInsideArea の領域と同じ形 (ConvertCoordinateFromDetectorToRealSpace の四隅) で求める。下の交点 (IntersectionPoint) の形は球面補正を
        //   半径の向きにしか掛けないので、それで求めると、傾きと球面補正があるときに方位が領域とずれ、細い扇形では割合が 0 になる画素が出るため
        var sector = kernelSector(); // 領域を作った扇形 (渡された IP の扇形の欄は使わない。Find Tilt のように幾何が領域を作ったときと違えば切らない)
        double sectorH = 0.5 * Math.Sqrt(Math.Pow(IP.PixSizeX + IP.PixSizeY * Math.Abs(TanKsi), 2) + IP.PixSizeY * IP.PixSizeY); // 画素の中心から四隅までの距離の上限
        var (sectorSinA, sectorCosA) = Math.SinCos(sector.Start);
        var (sectorSinB, sectorCosB) = Math.SinCos(sector.Start + sector.Width);
        Span<(double X, double Y)> quad = stackalloc (double X, double Y)[4];

        Func<double, int> getIndex;
        if (IP.Mode == HorizontalAxis.Angle)
            getIndex = r => (int)((Math.Atan(Math.Sqrt(r) / FD) - IP.StartAngle) / IP.StepAngle);
        else if (IP.Mode == HorizontalAxis.Length)
            getIndex = r => (int)((Math.Sqrt(r) - IP.StartLength) / IP.StepLength);
        else
            getIndex = r => (int)((IP.EndDspacing - IP.WaveLength / 2 / Math.Sin(Math.Atan(Math.Sqrt(r) / FD) / 2)) / IP.StepDspacing - 1);

        //最初の１行目のInterSectionだけ確保しておく
        j = yMin - 1;
        tempY2 = (j - centerY + 0.5) * pixSizeY;
        tempY2TanKsi = tempY2 * TanKsi;
        tempY2numer1 = tempY2 * Numer1;
        tempY2numer3 = tempY2 * Numer3;
        tempY2denom1plusFD = tempY2 * Denom1 + FD;
        int m;
        for (m = xMin; m < xMax1; m++)
            if (IsCalcPosition![(j + 1) * width1 + m])
            {
                tempX = (m - centerX - 0.5) * pixSizeX + tempY2TanKsi;
                numer4 = FD / (tempY2denom1plusFD + tempX * Denom2);
                double x = (tempY2numer1 + tempX * Numer2) * numer4;
                double y = (tempX * Numer1 + tempY2numer3) * numer4;
                double l2 = x * x + y * y;

                //以下は、l1(見かけのピーク位置mm)としたときの真の l1' = FD * sin(l1/radius) *radius / ( FD- radius * (1-cos(l1/radius)) )を変形
                // sin(l1/radius) => l1/radiu,  1- cos(l1/radius) => 2 sin^2 (l1/2/radius) を利用
                double sphericalCorrection = FD / (FD - l2 * IP.SpericalRadiusInverse / 2.0);

                IntersectionPointX[m + width1] = x * sphericalCorrection;
                IntersectionPointY[m + width1] = y * sphericalCorrection;
                IntersectionPointR2[m + width1] = IntersectionPointX[m + width1] * IntersectionPointX[m + width1] + IntersectionPointY[m + width1] * IntersectionPointY[m + width1];
            }

        //ここから積分開始
        for (j = yMin; j < yMax; j++)
        {
            tempY2 = (j - centerY + 0.5) * pixSizeY;
            tempY2TanKsi = tempY2 * TanKsi;
            tempY2numer1 = tempY2 * Numer1;
            tempY2numer3 = tempY2 * Numer3;
            tempY2denom1plusFD = tempY2 * Denom1 + FD;
            j1width1 = (j + 1) * width1;

            //260317Cl 変更: Array.Copy → Span.CopyTo
            IntersectionPointX.AsSpan(width1, width1).CopyTo(IntersectionPointX.AsSpan(0, width1));
            IntersectionPointY.AsSpan(width1, width1).CopyTo(IntersectionPointY.AsSpan(0, width1));
            IntersectionPointR2.AsSpan(width1, width1).CopyTo(IntersectionPointR2.AsSpan(0, width1));

            for (m = xMin; m < xMax1; m++)
                if (IsCalcPosition![j1width1 + m])
                {
                    tempX = (m - centerX - 0.5) * pixSizeX + tempY2TanKsi;
                    numer4 = FD / (tempY2denom1plusFD + tempX * Denom2);

                    double x = (tempY2numer1 + tempX * Numer2) * numer4;
                    double y = (tempX * Numer1 + tempY2numer3) * numer4;
                    double l2 = x * x + y * y;

                    //以下は、l1(見かけのピーク位置mm)　　l2 = FD * sin(l1/radius) *radius / ( FD- radius * (1-cos(l1/radius)) )を変形
                    double sphericalCorrection = FD / (FD - l2 * IP.SpericalRadiusInverse / 2.0);

                    IntersectionPointX[m + width1] = x * sphericalCorrection;
                    IntersectionPointY[m + width1] = y * sphericalCorrection;
                    //IntersectionPointX[m + width1] = tempY2numer1 * numer4 + tempX * numer2 * numer4;
                    //IntersectionPointY[m + width1] = tempX * numer1 * numer4 + tempY2numer3 * numer4;
                    IntersectionPointR2[m + width1] = IntersectionPointX[m + width1] * IntersectionPointX[m + width1] + IntersectionPointY[m + width1] * IntersectionPointY[m + width1];
                }

            jWidth = j * width;
            for (i = xMin; i < xMax; i++)
            {
                if (IsValid[i + jWidth])//マスクされていないとき
                {
                    I = Intensity[i + jWidth];

                    double sectorFraction = 1; // 261204Cl 追加: 画素のうち扇形に入る面積の割合
                    if (sector.Active)
                    {
                        sectorFraction = pixelSectorFraction(sector, i, j, sectorH, sectorSinA, sectorCosA, sectorSinB, sectorCosB, quad);
                        if (!(sectorFraction > 0)) continue;
                    }

                    //第一象限に持ってくる
                    if (IntersectionPointX[i] + IntersectionPointX[i + 1] + IntersectionPointX[i + width1] + IntersectionPointX[i + width2] > 0)
                        if (IntersectionPointY[i] + IntersectionPointY[i + 1] + IntersectionPointY[i + width1] + IntersectionPointY[i + width2] > 0)
                        {// X>0 Y>0
                            x1 = IntersectionPointX[i]; y1 = IntersectionPointY[i]; r1 = IntersectionPointR2[i];
                            x2 = IntersectionPointX[i + 1]; y2 = IntersectionPointY[i + 1]; r2 = IntersectionPointR2[i + 1];
                            x3 = IntersectionPointX[i + width1]; y3 = IntersectionPointY[i + width1]; r3 = IntersectionPointR2[i + width1];
                            x4 = IntersectionPointX[i + width2]; y4 = IntersectionPointY[i + width2]; r4 = IntersectionPointR2[i + width2];
                        }
                        else
                        {// X>0 Y<0
                            x3 = IntersectionPointX[i]; y3 = -IntersectionPointY[i]; r3 = IntersectionPointR2[i];
                            x4 = IntersectionPointX[i + 1]; y4 = -IntersectionPointY[i + 1]; r4 = IntersectionPointR2[i + 1];
                            x1 = IntersectionPointX[i + width1]; y1 = -IntersectionPointY[i + width1]; r1 = IntersectionPointR2[i + width1];
                            x2 = IntersectionPointX[i + width2]; y2 = -IntersectionPointY[i + width2]; r2 = IntersectionPointR2[i + width2];
                        }
                    else
                        if (IntersectionPointY[i] + IntersectionPointY[i + 1] + IntersectionPointY[i + width1] + IntersectionPointY[i + width2] > 0)
                    { // X<0 Y>0
                        x2 = -IntersectionPointX[i]; y2 = IntersectionPointY[i]; r2 = IntersectionPointR2[i];
                        x1 = -IntersectionPointX[i + 1]; y1 = IntersectionPointY[i + 1]; r1 = IntersectionPointR2[i + 1];
                        x4 = -IntersectionPointX[i + width1]; y4 = IntersectionPointY[i + width1]; r4 = IntersectionPointR2[i + width1];
                        x3 = -IntersectionPointX[i + width2]; y3 = IntersectionPointY[i + width2]; r3 = IntersectionPointR2[i + width2];
                    }
                    else
                    { // x<0 y<0
                        x4 = -IntersectionPointX[i]; y4 = -IntersectionPointY[i]; r4 = IntersectionPointR2[i];
                        x3 = -IntersectionPointX[i + 1]; y3 = -IntersectionPointY[i + 1]; r3 = IntersectionPointR2[i + 1];
                        x2 = -IntersectionPointX[i + width1]; y2 = -IntersectionPointY[i + width1]; r2 = IntersectionPointR2[i + width1];
                        x1 = -IntersectionPointX[i + width2]; y1 = -IntersectionPointY[i + width2]; r1 = IntersectionPointR2[i + width2];
                    }

                    //中心からの最短距離は

                    kStart = getIndex(r1);

                    if (kStart < 0)
                        kStart = 0;
                    if (kStart >= length)
                        kStart = length;

                    area2 = 0;
                    xx12sq = xx13sq = xx34sq = xx24sq = 10000000000;
                    xy12 = x2 * y1 - x1 * y2;
                    xy13 = x3 * y1 - x1 * y3;
                    xy34 = x4 * y3 - x3 * y4;
                    xy24 = x4 * y2 - x2 * y4;

                    //矩形の面積
                    Area = 0.5 * (xy13 - xy12 + xy34 - xy24);

                    for (k = kStart; k < length; k++)
                    {
                        if (R2[k] > r1)//r1よりは外側のとき
                        {
                            if (R2[k] > r4)//r4より外側のとき
                                area1 = Area;
                            else if (R2[k] < r2)//Pt2より内側のとき
                            {
                                //1-2との交点
                                if (xx12sq == 10000000000)
                                {
                                    xx12sq = (xx12 = x1 - x2) * xx12;
                                    yy12sq = (yy12 = y1 - y2) * yy12;
                                    xy12sq = xy12 * xy12;
                                    xxyy12 = xx12sq + yy12sq;
                                }
                                sqrt = Math.Sqrt(R2[k] * xxyy12 - xy12sq);
                                x12 = (xy12 * yy12 - xx12 * sqrt) / xxyy12;
                                y12 = (-xy12 * xx12 - yy12 * sqrt) / xxyy12;

                                if (R2[k] < r3)
                                {//1-2 1-3 のとき
                                 //1-3との交点
                                    if (xx13sq == 10000000000)
                                    {
                                        xx13sq = (xx13 = x1 - x3) * xx13;
                                        yy13sq = (yy13 = y1 - y3) * yy13;
                                        xy13sq = xy13 * xy13;
                                        xxyy13 = xx13sq + yy13sq;
                                    }
                                    sqrt = Math.Sqrt(R2[k] * xxyy13 - xy13sq);
                                    x13 = (xy13 * yy13 - xx13 * sqrt) / xxyy13;
                                    y13 = (-xy13 * xx13 - yy13 * sqrt) / xxyy13;

                                    area1 = 0.5 * (x12 * y13 - x12 * y1 + x13 * y1 - x13 * y12 + x1 * y12 - x1 * y13);
                                }
                                else
                                {//1-2 3-4 のとき
                                 //3-4との交点
                                    if (xx34sq == 10000000000)
                                    {
                                        xx34sq = (xx34 = x3 - x4) * xx34;
                                        yy34sq = (yy34 = y3 - y4) * yy34;
                                        xy34sq = xy34 * xy34;
                                        xxyy34 = xx34sq + yy34sq;
                                    }
                                    sqrt = Math.Sqrt(R2[k] * xxyy34 - xy34sq);
                                    x34 = (xy34 * yy34 - xx34 * sqrt) / xxyy34;
                                    y34 = (-xy34 * xx34 - yy34 * sqrt) / xxyy34;

                                    area1 = 0.5 * (x3 * y1 - x12 * y1 - x1 * y3 + x34 * y3 - x3 * y34 + x12 * y34 + x1 * y12 - x34 * y12);
                                }
                            }
                            else if (R2[k] < r3)//Pt3より内側のとき
                            {//1-3 2-4
                             //1-3
                                if (xx13sq == 10000000000)
                                {
                                    xx13sq = (xx13 = x1 - x3) * xx13;
                                    yy13sq = (yy13 = y1 - y3) * yy13;
                                    xy13sq = xy13 * xy13;
                                    xxyy13 = xx13sq + yy13sq;
                                }
                                sqrt = Math.Sqrt(R2[k] * xxyy13 - xy13sq);
                                x13 = (xy13 * yy13 - xx13 * sqrt) / xxyy13;
                                y13 = (-xy13 * xx13 - yy13 * sqrt) / xxyy13;
                                //2-4との交点
                                if (xx24sq == 10000000000)
                                {
                                    xx24sq = (xx24 = x2 - x4) * xx24;
                                    yy24sq = (yy24 = y2 - y4) * yy24;
                                    xy24sq = xy24 * xy24;
                                    xxyy24 = xx24sq + yy24sq;
                                }
                                sqrt = Math.Sqrt(R2[k] * xxyy24 - xy24sq);
                                x24 = (xy24 * yy24 - xx24 * sqrt) / xxyy24;
                                y24 = (-xy24 * xx24 - yy24 * sqrt) / xxyy24;

                                area1 = 0.5 * (x13 * y1 - x2 * y1 - x1 * y13 + x24 * y13 - x13 * y24 + x2 * y24 + x1 * y2 - x24 * y2);
                            }
                            else
                            {//2-4 3-4で確定
                             //2-4との交点
                                if (xx24sq == 10000000000)
                                {
                                    xx24sq = (xx24 = x2 - x4) * xx24;
                                    yy24sq = (yy24 = y2 - y4) * yy24;
                                    xy24sq = xy24 * xy24;
                                    xxyy24 = xx24sq + yy24sq;
                                }
                                sqrt = Math.Sqrt(R2[k] * xxyy24 - xy24sq);
                                x24 = (xy24 * yy24 - xx24 * sqrt) / xxyy24;
                                y24 = (-xy24 * xx24 - yy24 * sqrt) / xxyy24;
                                //3-4との交点
                                if (xx34sq == 10000000000)
                                {
                                    xx34sq = (xx34 = x3 - x4) * xx34;
                                    yy34sq = (yy34 = y3 - y4) * yy34;
                                    xy34sq = xy34 * xy34;
                                    xxyy34 = xx34sq + yy34sq;
                                }
                                sqrt = Math.Sqrt(R2[k] * xxyy34 - xy34sq);
                                x34 = (xy34 * yy34 - xx34 * sqrt) / xxyy34;
                                y34 = (-xy34 * xx34 - yy34 * sqrt) / xxyy34;

                                area1 = Area - 0.5 * (x24 * y4 - x24 * y34 + x4 * y34 - x4 * y24 + x34 * y24 - x34 * y4);
                            }
                            //profile[k] += (area1 - area2) / Area * I; // 261204Cl 変更前
                            //pixels[k] += (area1 - area2) / Area;
                            profile[k] += (area1 - area2) / Area * I * sectorFraction; // 261204Cl 変更: 扇形に入る割合を掛ける
                            pixels[k] += (area1 - area2) / Area * sectorFraction;
                            if (area1 >= Area) break;
                            area2 = area1;
                        }
                    }
                }
                else
                {
                    ;
                }
            }
        }

        IntersectionPointX = null;
        IntersectionPointY = null;
        IntersectionPointR2 = null;
        //GC.Collect();
    }

    #endregion

    #region GetProfile新バージョン
    /// <summary>2theta-intensity histgram (新バージョン)。
    /// 扇形 k は、ChiDirection を 0、ChiRotation を正の向きとする χ = k * 360° / chiDivision を中心とする (261130Cl)</summary>
    /// <param name="profile">profile[sector][2theta] </param>
    /// <param name="pixels">pixels[sector][2theta]</param>
    /// <param name="valid">261130Cl 追加: 使う画素。null なら IsValid</param>
    /// <param name="clipLower">261130Cl 追加: true のとき、ビン 0 の下端 (StartAngle − StepAngle/2) より低角の部分を捨てる (角度モード用)。false なら従来どおりビン 0 に含める</param>
    //public static (double[][] Profile, double[][] Pixels) GetProfileThreadWithTiltCorrectionNew(int xMin, int xMax, int yMin, int yMax, int chiDivision = 1) // 261130Cl 変更前
    public static (double[][] Profile, double[][] Pixels) GetProfileThreadWithTiltCorrectionNew(int xMin, int xMax, int yMin, int yMax, int chiDivision = 1, bool[]? valid = null, bool clipLower = false)
    {
        valid ??= IsValid; // 261130Cl 追加
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        if (R2 == null) throw new InvalidOperationException("The bin boundaries (Ring.R2) are not set."); // 261217Cl 追加 (N2-45): 準備の前に呼ばれた
        bool gandolfi = IP!.Camera == IntegralProperty.CameraEnum.Gandolfi; // 261130Cl 追加
        var profile = new double[chiDivision][];
        var pixels = new double[chiDivision][];
        //var chi = new double[chiDivision]; // 261130Cl 変更前 (χ の境界は下のループで、周回も含めた番号から直接求める)
        for (int i = 0; i < chiDivision; i++)
        {
            profile[i] = new double[R2!.Length];
            pixels[i] = new double[R2.Length];
            //chi[i] = (2 * i + 1) * Math.PI / chiDivision; // 261130Cl 変更前
        }
        var chiOrigin = ChiOrigin(ChiDirection); // 261130Cl 追加 (IPAnalyzer issue #11)

        int width = IP.SrcWidth;
        double centerX = IP.CenterX, centerY = IP.CenterY, pixSizeX = IP.PixSizeX, pixSizeY = IP.PixSizeY, startAngle = IP.StartAngle, stepAngle = IP.StepAngle, fd = IP.FilmDistance;

        //x方向に0.5ピクセル進んだ時の並進ベクトル
        double tX = pixSizeX / 2, tY = 0.0;
        (double X, double Y, double Z) slideX = (Numer2 * tX + Numer1 * tY, Numer1 * tX + Numer3 * tY, Denom2 * tX + Denom1 * tY);

        //Y方向に0.5ピクセル進んだ時の並進ベクトル
        tY = pixSizeY / 2;
        tX = pixSizeY * TanKsi / 2;

        (double X, double Y, double Z) slideY = (Numer2 * tX + Numer1 * tY, Numer1 * tX + Numer3 * tY, Denom2 * tX + Denom1 * tY);

        (double X, double Y, double Z)[] slide = new[] {
            (slideX.X + slideY.X, slideX.Y + slideY.Y, slideX.Z + slideY.Z),
            (slideX.X - slideY.X, slideX.Y - slideY.Y, slideX.Z - slideY.Z) };

        //IPの法線ベクトル
        (double X, double Y, double Z) detector_normal = (Denom2, Denom1, -CosTau);

        // 261130Cl 変更: 長さを 8 → 16 にする (下端での切断が 1 回増え、頂点が境界にちょうど重なると点が重複して増えうるため。値には影響しない)
        Span<(double X, double Y)> pt0 = stackalloc (double X, double Y)[16];
        Span<(double X, double Y)> pt1 = stackalloc (double X, double Y)[16];
        Span<(double X, double Y)> pt2 = stackalloc (double X, double Y)[16];
        Span<(double X, double Y)> pt3 = stackalloc (double X, double Y)[16];
        Span<(double X, double Y)> pt4 = stackalloc (double X, double Y)[16];

        // 261204Cl 追加: 扇形の積分領域。境界にかかる画素は、境界で切った部分だけを配る (ptBase は切る前の画素、ptClip は作業用、bands は扇形に入る方位のずれの区間)。
        //   扇形は領域を作ったときのもの (kernelSector。渡された IP の扇形の欄は使わない: Find Parameter などは、扇形の欄が既定値 (開始 = 終了 = 0、
        //   IsRectangle = false) のままの自分の IntegralProperty で呼ぶ。幾何が領域を作ったときと違えば切らない)
        var sector = kernelSector();
        Span<(double X, double Y)> ptBase = stackalloc (double X, double Y)[16];
        Span<(double X, double Y)> ptClip = stackalloc (double X, double Y)[16];
        Span<(double Lo, double Hi)> bands = stackalloc (double Lo, double Hi)[2];

        // 261111Cl d 値モードの startIndex を二分探索で求めるための準備。R2[1..] の先頭から、狭義単調増加で NaN を含まない区間の長さ r2Increasing を求める
        //          (d 値モードでは d ≤ λ/2 の境界がどれも π で、上端に同じ値が並びうる)。この区間を越える分は旧来どおり線形探索で続ける。(261230Cl 訂正)
        int r2Increasing = 0;
        if (R2!.Length > 1 && !double.IsNaN(R2[1]))
            for (r2Increasing = 1; 1 + r2Increasing < R2.Length && R2[r2Increasing] < R2[1 + r2Increasing]; r2Increasing++) ;

        //ここから積分開始
        for (int j = yMin; j < yMax; j++)
        {
            var tempY = (j - centerY) * pixSizeY;//IP平面上の座標系におけるY位置
            var tempY2TanKsi = tempY * TanKsi;
            var numer1TempY = Numer1 * tempY;
            var numer3TempY = Numer3 * tempY;
            var denom1tempYFD = Denom1 * tempY + fd;

            var jWidth = j * width;
            for (int i = xMin; i < xMax; i++)
            {
                //if (IsValid[i + jWidth])//マスクされていないとき // 261130Cl 変更前
                if (valid[i + jWidth])//マスクされていないとき
                {
                    var tempX = (i - centerX) * pixSizeX + tempY2TanKsi;//IP平面上の座標系におけるX位置
                                                                        //以下のx,y,zがピクセル中心の空間位置
                    var x = Math.FusedMultiplyAdd(Numer2, tempX, numer1TempY);
                    var y = Math.FusedMultiplyAdd(Numer1, tempX, numer3TempY);
                    var z = Math.FusedMultiplyAdd(Denom2, tempX, denom1tempYFD);
                    // var x = Numer2 * tempX + numer1TempY;
                    // var y = Numer1 * tempX + numer3TempY;
                    // var z = Denom2 * tempX + denom1tempYFD;

                    if (gandolfi) // 261130Cl 追加: 円筒の検出器
                        (x, y, z) = convertGandolfi(i, j);

                    #region 球面補正が必要な場合
                    //if (IP.SpericalRadiusInverse != 0) //球面補正が必要な場合 // 261130Cl 変更前
                    else if (IP.SpericalRadiusInverse != 0) //球面補正が必要な場合
                    {
                        //検出器中心(0,0,FD)からピクセルまでの距離
                        var distance = Math.Sqrt(x * x + y * y + (z - fd) * (z - fd));
                        var angle = distance * IP.SpericalRadiusInverse;
                        var (sinAngle, cosAngle) = Math.SinCos(angle);
                        //検出器のダイレクトスポット方向に縮める割合
                        var coeff_detector_palallel = sinAngle / distance / IP.SpericalRadiusInverse;
                        //検出器の法線方向に進む距離
                        var slide_detector_normal = (1 - cosAngle) / IP.SpericalRadiusInverse;
                        //(0,0,FD)から(X,Y,Z)のベクトルにcoeff_detector_palallelをかけた後、detector_normalの方向にslide_detector_normalだけ進める。
                        x = Math.FusedMultiplyAdd(x, coeff_detector_palallel, detector_normal.X * slide_detector_normal);
                        y = Math.FusedMultiplyAdd(y, coeff_detector_palallel, detector_normal.Y * slide_detector_normal);
                        z = Math.FusedMultiplyAdd(z - fd, coeff_detector_palallel, fd + detector_normal.Z * slide_detector_normal);
                    }
                    #endregion

                    double l2 = x * x + y * y + z * z, q = Math.Sqrt(x * x + y * y), l = Math.Sqrt(l2);
                    // 261124Cl 修正 (所見 2、作者決定 11-24「中心画素は積分から外す」): 直射の中心が画素の中心に重なる (q = 0) と、下の bNew = …/q が NaN になり、
                    //          扇形に分けるときは n4 が 0 にならず終わらなかった (分けないときもビン 0 が NaN → 0 になっていた)。この画素は積分しない。
                    if (!(q > 0))
                    {
                        if (gandolfi) // 261130Cl 追加: 円筒では、以前の Gandolfi の 1D と同じく中心の画素も積分する
                            //distributeGandolfiPixel(i, j, Intensity[i + jWidth], profile, pixels, chiOrigin, clipLower); // 261204Cl 変更前
                            distributeGandolfiPixel(i, j, Intensity[i + jWidth], profile, pixels, chiOrigin, clipLower, sector); // 261204Cl 変更: 扇形の領域も細かく分けた点ごとに判定する
                        continue;
                    }

                    //四隅の頂点座標を計算
                    if (gandolfi)
                    {
                        // 261130Cl 追加: 円筒上の四隅を 1 つずつ実空間に写し、画素中心の散乱方向に垂直な距離 fd の面へ投影する。X は 2θ の増える向き、Y は χ (右から時計回り) の増える向き
                        double exX = z / l * x / q, exY = z / l * y / q, exZ = -q / l, eyX = -y / q, eyY = x / q;
                        for (int k = 0; k < 4; k++)
                        {
                            var (a, b, c) = convertGandolfi(i + (k is 1 or 2 ? 0.5 : -0.5), j + (k >= 2 ? 0.5 : -0.5));
                            var s = fd * l / (a * x + b * y + c * z);
                            pt0[k] = ((a * exX + b * exY + c * exZ) * s, (a * eyX + b * eyY) * s);
                        }
                    }
                    else // 261130Cl 追加
                    for (int k = 0; k < 2; k++)
                    {
                        double a = x + slide[k].X, b = y + slide[k].Y, c = z + slide[k].Z;

                        var bNew = (b * x - a * y) / q;
                        var p = a * x + b * y + c * z;
                        var vxTemp = (a * a + b * b + c * c - bNew * bNew) * l2 / p / p - 1;
                        pt0[k].X = vxTemp > 0 ? fd * Math.Sqrt(vxTemp) : 0;
                        //pt0[k].Y = bNew * l * fd / p; // 261130Cl 変更前
                        // 261130Cl 修正 (作者の決定): 下の X は「2θ が小さい側が正」なので、Y も χ の小さい側を正にして向きを揃える (平行四辺形は点対称なので、両方を反転すれば正しい形になる)。
                        //   以前は X だけが反転していて、2θ と χ の両方の境界をまたぐ画素の配分が鏡像になっていた。χ で分けないとき (chiDivision = 1) は Y の符号によらず、値はビット一致
                        pt0[k].Y = -(bNew * l * fd / p);
                        if (c * l2 < z * p)
                            pt0[k].X = -pt0[k].X;
                        pt0[k + 2] = (-pt0[k].X, -pt0[k].Y);
                    }
                    var n0 = 4;
                    // 261130Cl 追加: 画素の X, Y の広がり。平面では点対称なので 2 点で足りる (旧と同じ式)
                    double maxX = Math.Max(Math.Abs(pt0[0].X), Math.Abs(pt0[1].X)), maxY = Math.Max(Math.Abs(pt0[0].Y), Math.Abs(pt0[1].Y));
                    if (gandolfi)
                    {
                        maxX = Math.Max(maxX, Math.Max(Math.Abs(pt0[2].X), Math.Abs(pt0[3].X)));
                        maxY = Math.Max(maxY, Math.Max(Math.Abs(pt0[2].Y), Math.Abs(pt0[3].Y)));

                        // 261130Cl 追加: 光軸に近い画素 (画素の中の χ の幅が約 ±20° 以上) と、折り返しの画素 (四隅の 2θ がすべて中心より大きいか、すべて小さい) は細かく分けて配る
                        if (maxY / fd / q * l > 0.36
                            || (pt0[0].X >= 0 && pt0[1].X >= 0 && pt0[2].X >= 0 && pt0[3].X >= 0)
                            || (pt0[0].X <= 0 && pt0[1].X <= 0 && pt0[2].X <= 0 && pt0[3].X <= 0))
                        {
                            //distributeGandolfiPixel(i, j, Intensity[i + jWidth], profile, pixels, chiOrigin, clipLower); // 261204Cl 変更前
                            distributeGandolfiPixel(i, j, Intensity[i + jWidth], profile, pixels, chiOrigin, clipLower, sector); // 261204Cl 変更: 扇形の領域も点ごとに判定する
                            continue;
                        }
                    }

                    var twoTheta = z >= 0 ? Math.Asin(q / l) : Math.PI - Math.Asin(q / l);//2θ算出
                    int startIndex;
                    //if (IP.Mode == HorizontalAxis.Angle) // 261130Cl 変更前
                    if (IP.Mode == HorizontalAxis.Angle || gandolfi) // 261130Cl 変更: 円筒のビンは常に 2θ で作る
                    {
                        //var devTwoTheta = Math.Atan(Math.Max(Math.Abs(pt0[0].X), Math.Abs(pt0[1].X)) / fd);//ピクセル内での2θの変動幅 // 261130Cl 変更前
                        var devTwoTheta = Math.Atan(maxX / fd);//ピクセル内での2θの変動幅
                        startIndex = Math.Max(0, (int)((twoTheta - devTwoTheta - startAngle) / stepAngle + 0.5));
                    }
                    else
                    {
                        //for (startIndex = 0; startIndex < R2.Length - 1; startIndex++) // 261111Cl 変更前
                        //    if (R2[startIndex + 1] > twoTheta)
                        //        break;
                        // 261111Cl 旧来の線形探索 (R2[s+1] > twoTheta となる最初の s。無ければ R2.Length-1) と同じ値を二分探索で求める。
                        //          単調区間 R2[1..1+r2Increasing) の中で twoTheta 以下の個数 = startIndex。区間を使い切ったら残りを線形探索で続ける。
                        //          twoTheta が NaN のときは比較がすべて false なので、区間を飛ばして線形探索 (結果は R2.Length-1) に回す。区間が空 (R2.Length<=1 など) も線形探索。
                        //if (double.IsNaN(twoTheta) || r2Increasing == 0) // 261204Cl 変更前 (画素の中心の 2θ から探していた)
                        //    startIndex = r2Increasing;
                        //else
                        //{
                        //    int bs = R2.AsSpan(1, r2Increasing).BinarySearch(twoTheta);
                        //    startIndex = bs >= 0 ? bs + 1 : ~bs;
                        //}
                        //if (startIndex >= r2Increasing)
                        //    for (startIndex = r2Increasing; startIndex < R2.Length - 1; startIndex++)
                        //        if (R2[startIndex + 1] > twoTheta)
                        //            break;
                        // 261204Cl 修正: 角度モードと同じく、画素の 2θ の下端 (中心 − 画素の中での 2θ の変動幅) から探す。以前は中心の 2θ から探したので、
                        //   中心のビンより 2 つ以上低いビンにかかる部分が、開始のビンにまとめて入っていた (画素の幅よりビンが細い大きい d で起きる)。
                        //   全周ではほかの画素が埋めるので少しぼやけるだけだが、細い扇形ではそのビンが空になり、強度が 0 になった
                        var twoThetaLow = twoTheta - Math.Atan(maxX / fd);
                        if (double.IsNaN(twoThetaLow) || r2Increasing == 0)
                            startIndex = r2Increasing;
                        else
                        {
                            int bs = R2.AsSpan(1, r2Increasing).BinarySearch(twoThetaLow);
                            startIndex = bs >= 0 ? bs + 1 : ~bs;
                        }
                        if (startIndex >= r2Increasing)
                            for (startIndex = r2Increasing; startIndex < R2.Length - 1; startIndex++)
                                if (R2[startIndex + 1] > twoThetaLow)
                                    break;
                    }
                    //var intensityPerArea = Intensity[i + jWidth] / getArea(4, pt0); // 261130Cl 変更前
                    var totalArea = getArea(4, pt0); // 261130Cl
                    var intensityPerArea = Intensity[i + jWidth] / totalArea;
                    // 261130Cl 追加: 分母 (pixels) に足す重み。平面は投影した面積 (立体角)、円筒は従来の Gandolfi と同じく検出器の面積
                    var weightPerArea = gandolfi ? pixSizeX * pixSizeY / totalArea : 1;

                    #region 261130Cl 追加: ビン 0 の下端より低角の部分を捨てる
                    if (clipLower)
                    {
                        var dLower = startAngle - stepAngle / 2 - twoTheta;
                        if (dLower >= Math.PI / 2) continue;//画素全体が下端より低角
                        if (dLower > -Math.PI / 2)
                        {
                            var c = Math.Tan(dLower) * fd;
                            int n2 = 0;
                            for (int m = 0; m < n0; m++)
                            {
                                (double X, double Y) p1 = pt0[m], p2 = m == n0 - 1 ? pt0[0] : pt0[m + 1];
                                if (p1.X >= c)
                                    pt2[n2++] = p1;
                                if ((p1.X < c && c <= p2.X) || (p1.X >= c && c > p2.X))
                                    pt2[n2++] = (c, (c * p2.Y - c * p1.Y - p1.X * p2.Y + p2.X * p1.Y) / (p2.X - p1.X));
                            }
                            if (n2 < 3) continue;
                            for (int n = 0; n < n2; n++)
                                pt0[n] = pt2[n];
                            n0 = n2;
                        }
                    }
                    #endregion

                    //var chiAngle = Math.Atan2(y, x); //ピクセル中心のChi角 // 261130Cl 変更前
                    var chiAngle = Math.Atan2(y, x) - chiOrigin; //ピクセル中心のChi角 // 261130Cl 変更: 基準方向から測る。回転の向きは最後に扇形の入れ替えで反映する
                    if (chiAngle < -2 * Math.PI) chiAngle += 2 * Math.PI; // 261130Cl 追加
                    if (chiAngle < 0) chiAngle += 2 * Math.PI;
                    //var devChiAngle = Math.Atan(Math.Max(Math.Abs(pt0[0].Y), Math.Abs(pt0[1].Y)) / fd / q * l); //ピクセル内でのChiの変動幅 // 261130Cl 変更前
                    var devChiAngle = Math.Atan(maxY / fd / q * l); //ピクセル内でのChiの変動幅
                    //var startChiIndex = Math.Max(0, (int)((chiAngle - devChiAngle) / 2 / Math.PI * chiDivision - 0.5)); //ピクセル中心のChi角 // 261130Cl 変更前
                    // 261130Cl 修正 (IPAnalyzer issue #11): 開始の扇形は負の番号も許し、配列に足すときだけ剰余をとる。
                    //   以前は 0 で止めていたので、χ = 0 をまたぐ画素の負側の部分が最後の扇形でなく扇形 0 に入っていた
                    var startChiIndex = (int)Math.Floor((chiAngle - devChiAngle) / 2 / Math.PI * chiDivision - 0.5);

                    #region 261204Cl 追加: 扇形の積分領域の境界にかかる画素は、境界で切って扇形に入る部分だけを配る
                    //   pt0 の平面は、画素中心の散乱方向に垂直で原点から fd の面 (X は 2θ、Y は方位角の増える向き。平面の pt0 は上で X・Y とも符号を反転して入れてあるが、
                    //   平行四辺形は点対称なので、集合としてはこの向きの画素と同じ)。この面の点 (X, Y) の方位角の中心からのずれ δ は
                    //   tan δ = Y / R、R = (fd q + X z) / l なので、「方位角が lo 以上」は −sin(lo) z/l X + cos(lo) Y ≥ sin(lo) fd q/l、「hi 以下」は符号を逆にした半平面になる
                    //   (方位角で分ける下の Y = d の線は、この式で X の項を落とした近似)
                    int nBands = 1, nBase = 0; // 区間の数。扇形で切らないときは 1 回だけ回す
                    bool clipBySector = false;
                    if (sector.Active)
                    {
                        double az = chiAngle + chiOrigin; // 画素中心の生の方位角 (2π の整数倍の差は問わない)
                        double rMin = (fd * q - maxX * Math.Abs(z)) / l; // 画素の中の R の下限
                        if (!(sector.Width > 0))
                            nBands = 0;
                        else if (rMin > 0)
                        {
                            // 画素の方位のずれは atan(maxY / rMin) ≤ maxY / rMin 以下。窓を π/2 以下にすると、片側が ±∞ の区間は片側の半平面だけで正しく切れる
                            nBands = SectorIntervals(sector, az, Math.Min(Math.PI / 2, maxY / rMin * (1 + 1e-9) + 1e-12), bands);
                            clipBySector = !(nBands == 1 && double.IsNegativeInfinity(bands[0].Lo) && double.IsPositiveInfinity(bands[0].Hi));
                        }
                        else
                        {
                            // 光軸を含む・光軸に近い画素: 扇形を幅 π 以下の部分 (高々 2 個) に分け、それぞれ両側の境界の半平面で切る (どの向きのずれでも正しい)
                            double d = sector.Start - az;
                            d -= Math.Round(d / (2 * Math.PI)) * 2 * Math.PI;
                            nBands = sector.Width > Math.PI ? 2 : 1;
                            for (int b = 0; b < nBands; b++)
                                bands[b] = (d + b * sector.Width / nBands, d + (b + 1) * sector.Width / nBands);
                            clipBySector = true;
                        }
                        if (nBands == 0) continue; //画素全体が扇形の外
                        if (clipBySector)
                        {
                            pt0[..n0].CopyTo(ptBase);
                            nBase = n0;
                        }
                    }
                    for (int band = 0; band < nBands; band++) // 261204Cl 追加: 扇形の区間ごと (下の 2θ のループは字下げを変えずに、この中に入れた)
                    {
                    if (clipBySector)
                    {
                        var (lo, hi) = bands[band];
                        ReadOnlySpan<(double X, double Y)> src = ptBase[..nBase];
                        int n = nBase;
                        if (!double.IsNegativeInfinity(lo))
                        {
                            var (sinLo, cosLo) = Math.SinCos(lo);
                            n = ClipPolygonByHalfPlane(src, -sinLo * z / l, cosLo, sinLo * fd * q / l, ptClip);
                            src = ptClip[..n];
                        }
                        if (!double.IsPositiveInfinity(hi))
                        {
                            var (sinHi, cosHi) = Math.SinCos(hi);
                            n = ClipPolygonByHalfPlane(src, sinHi * z / l, -cosHi, -sinHi * fd * q / l, pt0);
                        }
                        else
                            src.CopyTo(pt0);
                        n0 = n;
                        if (n0 < 3) continue; //この区間には画素が掛からない
                    }
                    #endregion

                    //矩形を x = c の直線(2シータの分割線) と y = d の直線(セクターの分割線)で切り取り、面積比を計算するループ
                    for (int k1 = startIndex; k1 < R2.Length; k1++)
                    {
                        //x が c1以下の矩形(pt1)と、c1以上の矩形(pt2)を生成
                        //var c = Math.Tan(R2[k1] - twoTheta) * fd; // 261124Cl 変更前
                        // 261124Cl 境界が 2θ より π/2 以上先 (d 値モードの π の境界など) は tan の符号が反転するので切らない (残りを全部このビンへ)。差は普通は画素の幅ほど
                        var dR2 = R2[k1] - twoTheta;
                        var c = dR2 < Math.PI / 2 ? Math.Tan(dR2) * fd : double.PositiveInfinity;

                        int n1 = 0, n2 = 0;

                        for (int m = 0; m < n0; m++)//pt1は、現在の2Θ範囲のポリゴン、pt2は次の範囲のポリゴン
                        {
                            (double X, double Y) p1 = pt0[m], p2 = m == n0 - 1 ? pt0[0] : pt0[m + 1];
                            if (p1.X < c)
                                pt1[n1++] = p1;
                            else
                                pt2[n2++] = p1;
                            if ((p1.X < c && c <= p2.X) || (p1.X >= c && c > p2.X))
                                pt1[n1++] = pt2[n2++] = (c, (c * p2.Y - c * p1.Y - p1.X * p2.Y + p2.X * p1.Y) / (p2.X - p1.X));
                        }

                        if (chiDivision == 1)//セクター分割をしない場合
                        {
                            var area = getArea(n1, pt1);
                            //pixels[0][k1] += area; // 261130Cl 変更前
                            pixels[0][k1] += area * weightPerArea;
                            profile[0][k1] += area * intensityPerArea;
                        }
                        else//セクター分割をする場合
                        {
                            int chiVisits = 0; // 261124Cl 追加 (所見 2): 一周を超えて回らないための上限
                            //for (int k2 = startChiIndex; k2 < chi.Length; k2++) // 261130Cl 変更前
                            for (int kk = startChiIndex; ; kk++)
                            {
                                if (++chiVisits > chiDivision + 1) // 261124Cl 開始の扇形から一周して元に戻るまで (chiDivision + 1 回) で打ち切る
                                    break;
                                int k2 = kk % chiDivision; // 261130Cl 追加
                                if (k2 < 0) k2 += chiDivision;
                                //var d = q / l * Math.Tan(chi[k2] - chiAngle) * fd; // 261130Cl 変更前
                                // 261130Cl 変更: 境界が画素中心から ±90° 以上離れているときは tan の周期で折り返るので、切らない (手前なら何も入らず、先なら残りを全部この扇形へ)。
                                //   以前は 2〜3 分割のとき、強度が消えたり別の扇形に入ったりした
                                var dChi = (2 * kk + 1) * Math.PI / chiDivision - chiAngle;
                                var d = dChi >= Math.PI / 2 ? double.PositiveInfinity : dChi <= -Math.PI / 2 ? double.NegativeInfinity : q / l * Math.Tan(dChi) * fd;
                                //矩形pt1を更に分割していく
                                int n3 = 0, n4 = 0;
                                for (int m = 0; m < n1; m++)//pt3は、現在の2Θ範囲のポリゴン、pt4は次の範囲のポリゴン
                                {
                                    (double X, double Y) p1 = pt1[m], p2 = m == n1 - 1 ? pt1[0] : pt1[m + 1];
                                    if (p1.Y < d)
                                        pt3[n3++] = p1;
                                    else
                                        pt4[n4++] = p1;
                                    if ((p1.Y < d && d <= p2.Y) || (p1.Y >= d && d > p2.Y))
                                        pt3[n3++] = pt4[n4++] = ((d * p2.X - d * p1.X - p1.Y * p2.X + p2.Y * p1.X) / (p2.Y - p1.Y), d);
                                }
                                var area = getArea(n3, pt3);
                                //pixels[k2][k1] += area; // 261130Cl 変更前
                                pixels[k2][k1] += area * weightPerArea;
                                profile[k2][k1] += area * intensityPerArea;

                                if (n4 == 0)//次のポリゴンが無かったら終了
                                    break;

                                //Array.Copy(pt4, pt1, n4);
                                for (int n = 0; n < n4; n++)
                                    pt1[n] = pt4[n];

                                n1 = n4;

                                //if (k2 == chiDivision - 1) // 261130Cl 変更前
                                //    k2 = -1;
                            }
                        }

                        if (n2 == 0)//次のポリゴンが無かったら終了
                            break;
                        //Array.Copy(pt2, pt0, n2);
                        for (int n = 0; n < n2; n++)
                            pt0[n] = pt2[n];

                        n0 = n2;

                        #region 20200430 上のコードで十分速度が出るので、お蔵入り 
                        /*
							if (R2[k] > twoTheta + devTwoTheta)
							{
								pixels[k] += area - area2;
								profile[k] += (area - area2) * intensityPerArea;
								break;
							}
							var c = Math.Tan(R2[k] - twoTheta) * fd;
							//var pt = new List<(double X, double Y)>();
							int n1 = 0;
							for (int m = 0; m < 4; m++)
							{
								(double X, double Y) p1 = v[m], p2 = m == 3 ? currPolygon[0] : v[m + 1];
								if (p1.X < c)
								{
									pt1[n1++]= p1;
									if (c <= p2.X)
										pt1[n1++] = (c, (c * p2.Y - c * p1.Y - p1.X * p2.Y + p2.X * p1.Y) / (p2.X - p1.X));
								}
								else if (c > p2.X)
									pt1[n1++] = (c, (c * p2.Y - c * p1.Y - p1.X * p2.Y + p2.X * p1.Y) / (p2.X - p1.X));
							}

							var area1 = Math.Abs(n1 switch
							{
								3 => pt1[0].X * (pt1[1].Y - pt1[2].Y) + pt1[1].X * (pt1[2].Y - pt1[0].Y) + pt1[2].X * (pt1[0].Y - pt1[1].Y),//0 - 1 - 2 が作る3角形
								4 => pt1[0].X * (pt1[1].Y - pt1[3].Y) + pt1[1].X * (pt1[2].Y - pt1[0].Y) + pt1[2].X * (pt1[3].Y - pt1[1].Y) + pt1[3].X * (pt1[0].Y - pt1[2].Y),// 0 - 1 - 2 -  3 が作る4角形
								5 => pt1[0].X * (pt1[1].Y - pt1[4].Y) + pt1[1].X * (pt1[2].Y - pt1[0].Y) + pt1[2].X * (pt1[3].Y - pt1[1].Y) + pt1[3].X * (pt1[4].Y - pt1[2].Y) + pt1[4].X * (pt1[0].Y - pt1[3].Y),// 0 - 1 - 2 - 3 - 4 が作る5角形
								_ => 0
							}) * 0.5;

							pixels[k] += area1 - area2;
							profile[k] += (area1 - area2) * intensityPerArea;
							area2 = area1;
							*/
                        #endregion
                    }
                    } // 261204Cl 追加: 扇形の区間のループの終わり
                }
            }
        }

        //var mag = 1 / (pixSizeX * pixSizeY);//係数 // 261130Cl 変更前
        var mag = gandolfi ? 1 : 1 / (pixSizeX * pixSizeY);//係数 // 261130Cl 変更: 円筒の分母は従来の Gandolfi と同じく検出器の面積 (mm²) のまま
        for (int i = 0; i < pixels.Length; i++)
            for (int j = 0; j < pixels[i].Length; j++)
                pixels[i][j] *= mag;

        //未実装 最後にChiRotationとChiDirectionを考慮して、行を入れ替え // 261130Cl 変更前
        // 261130Cl 実装 (IPAnalyzer issue #11): 反時計回りは χ' = (360° − χ) mod 360°。扇形 k の中心は k * 360° / chiDivision なので、0 を残して 1.. を逆順にする
        if (chiDivision > 1 && ChiRotation == Rotation.Counterclockwise)
        {
            Array.Reverse(profile, 1, chiDivision - 1);
            Array.Reverse(pixels, 1, chiDivision - 1);
        }

        return (profile, pixels);
    }

    /// <summary>ポリゴンの面積を求める</summary>
    /// <param name="ox">261204Cl 追加: X の原点をずらす量。原点から遠い小さな多角形の桁落ちを抑える (面積は ox によらない。既定の 0 なら以前とビット一致)</param>
    //private static double getArea(int n, Span<(double X, double Y)> pt) // 261204Cl 変更前
    private static double getArea(int n, ReadOnlySpan<(double X, double Y)> pt, double ox = 0)
    {
        if (n < 3) return 0;
        //var result = pt[0].X * (pt[1].Y - pt[n - 1].Y) + pt[n - 1].X * (pt[0].Y - pt[n - 2].Y); // 261204Cl 変更前 (3 行)
        //for (int i = 1; i < n - 1; i++)
        //    result += pt[i].X * (pt[i + 1].Y - pt[i - 1].Y);
        var result = (pt[0].X - ox) * (pt[1].Y - pt[n - 1].Y) + (pt[n - 1].X - ox) * (pt[0].Y - pt[n - 2].Y); // 261204Cl 変更: X を ox からの相対にする
        for (int i = 1; i < n - 1; i++)
            result += (pt[i].X - ox) * (pt[i + 1].Y - pt[i - 1].Y);
        return Math.Abs(result) * 0.5;
    }
    #endregion

    #region FindCenter
    public static PointD FindCenter(IntegralProperty iP, int radius, bool[] mask)
    {
        if (iP.CenterY < radius + 2 || iP.CenterY > iP.SrcHeight - radius - 2 || iP.CenterX < radius + 2 || iP.CenterX > iP.SrcWidth - radius - 2)
            return new PointD(iP.CenterX, iP.CenterY);

        // 261111Cl NaN ガード: 中心が NaN だと上の範囲判定をすべてすり抜ける。旧 (.NET 8 以前) は (int)NaN = int.MinValue で配列外の例外、
        //          .NET 9 以降は 0 に飽和して左上の画素を黙って使ってしまう。例外にはせず、上の範囲外と同じく現在の中心をそのまま返す。
        if (!double.IsFinite(iP.CenterX - radius) || !double.IsFinite(iP.CenterY - radius))
            return new PointD(iP.CenterX, iP.CenterY);
        int xStart = (int)(iP.CenterX - radius);
        int yStart = (int)(iP.CenterY - radius);

        double[,] tempIntensity = new double[radius * 2 + 1, radius * 2 + 1];
        for (int x = 0; x < radius * 2 + 1; x++)
            for (int y = 0; y < radius * 2 + 1; y++)
            {
                int pos = (yStart + y) * iP.SrcWidth + xStart + x;
                if (mask != null && mask[pos] == true)
                    tempIntensity[x, y] = double.NaN;
                else
                    tempIntensity[x, y] = Intensity[pos];
            }
        PointD offset = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(tempIntensity);
        if (double.IsNaN(offset.X))
            return new PointD(iP.CenterX, iP.CenterY);

        return new PointD(offset.X + xStart, offset.Y + yStart);
    }
    #endregion

    #region SetFindTiltParameter
    //FindTiltCorrection用の定数を先に決めておくメソッド
    public static void SetFindTiltParameter(IntegralProperty iP, double[] peaks, double serchRange)
    {
        findTiltState = null; // 261217Cl 追加 (N2-45): 最後まで準備したときだけ記録する
        //if (double.IsNaN(IP.EndLength))// 261112Cl 変更前: 下で IP = iP と差し替える前の、古い IP を見ていた
        if (double.IsNaN(iP.EndLength))// 261112Cl 変更: これから使う引数 iP を見る
            return;

        var thread = Environment.ProcessorCount;

        IP = iP;
        int i, j, k;
        int h = IP.SrcHeight;
        int w = IP.SrcWidth;

        //積分領域全体のy上限、y下限を決める
        int YMin, YMax;
        YMin = YMax = 0;
        #region 261111Cl 変更前 (画素ごと・列ごとのスカラー走査)
        //for (i = 0; i < IsValid.Length; i++)
        //    if (IsValid[i])
        //    {//マスクされていないポイントが見つかったら
        //        YMin = i / w;
        //        break;
        //    }
        //for (i = IsValid.Length - 1; i > -1; i--)
        //    if (IsValid[i])
        //    {//マスクされていないポイントが見つかったら
        //        YMax = i / w + 1;
        //        break;
        //    }

        //xMax = xMin = 0;
        //bool flag = true;
        //for (i = 0; i < w && flag; i++)
        //    for (j = YMin; j < YMax; j++)
        //        if (IsValid[i + j * w])
        //        {
        //            xMin = i;
        //            flag = false;
        //            break;
        //        }
        //flag = true;
        //for (i = w - 1; i > -1 && flag; i--)
        //    for (j = YMin; j < YMax; j++)
        //        if (IsValid[i + j * w])
        //        {
        //            xMax = i + 1;
        //            flag = false;
        //            break;
        //        }
        #endregion
        // 261111Cl Span の IndexOf/LastIndexOf (ベクトル化) で求める。xMin は [YMin,YMax) の各行の最初の true の列の最小値、
        //          xMax は各行の最後の true の列の最大値 + 1。見つからなければ旧来どおり 0 のまま (結果は同一)
        if ((i = IsValid.AsSpan().IndexOf(true)) >= 0)
            YMin = i / w;//マスクされていないポイントが見つかったら
        if ((i = IsValid.AsSpan().LastIndexOf(true)) >= 0)
            YMax = i / w + 1;//マスクされていないポイントが見つかったら

        xMax = xMin = 0;
        int xFirst = int.MaxValue, xLast = -1;
        for (j = YMin; j < YMax; j++)
        {
            var row = IsValid.AsSpan(j * w, Math.Min(w, IsValid.Length - j * w));
            int first = row.IndexOf(true);
            if (first < 0) continue;
            xFirst = Math.Min(xFirst, first);
            xLast = Math.Max(xLast, row.LastIndexOf(true));
        }
        if (xLast >= 0)
        {
            xMin = xFirst;
            xMax = xLast + 1;
        }

        //各スレッドの上限と下限を決める
        yThreadMin = new int[thread];
        yThreadMax = new int[thread];
        int yStep = (YMax - YMin) / thread;
        for (i = 0; i < thread; i++)
        {
            yThreadMin[i] = YMin + i * yStep;
            yThreadMax[i] = YMin + (i + 1) * yStep;
        }
        yThreadMax[thread - 1] = YMax;

        //フィッティングに必要のない範囲はマスクする(スレッドを利用)
        serchRange *= 2;//実際のサーチレンジよりちょっと多めに
        double[] peaksPlusRange2 = new double[peaks.Length];
        double[] peaksMinusRange2 = new double[peaks.Length];
        for (k = 0; k < peaks.Length; k++)
        {
            peaksPlusRange2[k] = (peaks[k] + serchRange) * (peaks[k] + serchRange);
            peaksMinusRange2[k] = (peaks[k] - serchRange) * (peaks[k] - serchRange);
        }

        //計算する交点をきめる
        IsCalcPosition = new bool[(h + 1) * (w + 1)];

        SetTiltParameter();

        Parallel.For(0, thread, i => SetFindTiltParameterThread(xMin, xMax, yThreadMin[i], yThreadMax[i], peaksPlusRange2, peaksMinusRange2));

        if (double.IsNaN(IP.EndLength))
            return;

        //配列R2を作成　各ステップの区切り位置の、中心からの距離の2乗を格納する配列 (261230Cl 訂正)
        //R2 = new double[(int)((IP.EndLength - IP.StartLength) / IP.StepLength) + 1]; // 261124Cl 変更前: rad の割り算の丸めで 1 点少なくなった (10°〜30°/1° が 21 点でなく 20 点)
        R2 = new double[binCount(IP.StartLength, IP.EndLength, IP.StepLength)]; // 261124Cl
        double temp;
        for (i = 0; i < R2.Length; i++)
        {
            temp = IP.StartLength + (i + 0.5) * IP.StepLength;
            R2[i] = temp * temp;
        }
        findTiltState = (iP, R2, yThreadMin, yThreadMax, IsCalcPosition); // 261217Cl 追加 (N2-45・N2-92)
    }

    public static void SetFindTiltParameterThread(int xMin, int xMax, int YMin, int YMax, double[] peaksPlusRange2, double[] peaksMinusRange2)
    {
        int i, j, k;
        if (IP == null) throw NoIP(); // 261217Cl 追加 (N2-23)
        if (IsCalcPosition == null) throw new InvalidOperationException("The intersections to compute (Ring.IsCalcPosition) are not set."); // 261217Cl 追加 (N2-93)
        //int h = IP!.SrcHeight; // 261230Cl 変更前 (未使用)
        int w = IP.SrcWidth;
        double X, Y, R, tempY2TanKsi, numer4, tempY2numer1, tempY2numer3, tempY2denom1plusFD, tempX, tempY2;
        double pixX = IP.PixSizeX;
        double pixY = IP.PixSizeY;
        double FD = IP.FilmDistance;
        double centerX = IP.CenterX;
        double centerY = IP.CenterY;
        int jw, jw1, j1w1;
        int peakLength = peaksMinusRange2.Length;
        for (j = YMin; j < YMax; j++)
        {
            jw = j * w;
            jw1 = j * (w + 1);
            j1w1 = (j + 1) * (w + 1);

            tempY2 = (j - centerY) * pixY;
            tempY2TanKsi = tempY2 * TanKsi;
            tempY2numer1 = tempY2 * Numer1;
            tempY2numer3 = tempY2 * Numer3;
            tempY2denom1plusFD = tempY2 * Denom1 + FD;

            for (i = xMin; i < xMax; i++)
                if (IsValid[jw + i])
                {
                    tempX = (i - centerX) * pixX + tempY2TanKsi;
                    numer4 = FD / (tempY2denom1plusFD + tempX * Denom2);
                    X = tempY2numer1 * numer4 + tempX * Numer2 * numer4;
                    Y = tempX * Numer1 * numer4 + tempY2numer3 * numer4;
                    R = X * X + Y * Y;

                    IsValid[jw + i] = false;

                    for (k = 0; k < peakLength; k++)
                        if (R < peaksPlusRange2[k] && R > peaksMinusRange2[k])
                        {
                            IsValid[jw + i] = true;
                            IsCalcPosition![jw1 + i] = true;
                            IsCalcPosition[jw1 + i + 1] = true;
                            IsCalcPosition[j1w1 + i] = true;
                            IsCalcPosition[j1w1 + i + 1] = true;
                            break;
                        }
                }
        }
    }

    #endregion

    #region バッググラウンド減算
    //260317Cl 変更: .Count()による全列挙を回避、引数をToArrayで具体化
    //public static double[] SubtractBackground(IEnumerable<double> src, IEnumerable<double> bg, double coeff = 1)
    public static double[] SubtractBackground(IEnumerable<double> src,
    IEnumerable<double> bg, double coeff = 1)
    {
        var srcArray = src as double[] ?? src.ToArray();
        var bgArray = bg as double[] ?? bg.ToArray();
        if (srcArray.Length != bgArray.Length)
            return [..srcArray];
        else
        {
            //return [.. srcArray.Select((s, i) => s - bgArray[i] * coeff)]; // 261111Cl 変更前
            // 261111Cl 要素ごとのデリゲート呼び出しをやめ、未初期化確保 + 素の for ループに (式 s - b*c は同一・FMA 不使用でビット一致)
            var result = GC.AllocateUninitializedArray<double>(srcArray.Length);
            for (int i = 0; i < result.Length; i++)
                result[i] = srcArray[i] - bgArray[i] * coeff;
            return result;
        }
    }
    #endregion

    #region バックグランド関数。 未完成
    // 260718Cl: 未完成・全リポで未使用の public メソッド。マクロ互換のため削除せず [Obsolete] 化。
    [System.Obsolete("Unused incomplete method; slated for removal.")]
    public static double[] GetBackground(double lower, double upper)
    {
        return [.. Intensity];

        /*
			//バックグラウンド形状を探し出す。
			List<PointD> pt = new List<PointD>();
			List<double> I = new List<double>();
			double diaX = Math.Min(IP.CenterX, IP.SrcWidth - IP.CenterX);
			double diaY = Math.Min(IP.CenterY, IP.SrcHeight - IP.CenterY);
			double maxX = Math.Sqrt(diaX * diaX + diaY * diaY) * upper;
			if (maxX <= 0)
				return RawData.ToArray();
			double maxI = double.NegativeInfinity;
			int length = RawData.Count / IP.SrcWidth;
			for (int i = 0; i < length; i++)
			{
				double r = maxX * ((1 - lower) * i / length + lower);

				double angle = i / 180.0 * Math.PI;
				int PosX, PosY;

				for (int j = 0; j < 360; j++)
				{
					angle += Math.PI / 180;
					var (sinAngle, cosAngle) = Math.SinCos(angle);
					PosX = (int)(IP.CenterX + r * cosAngle + 0.5);
					PosY = (int)(IP.CenterY + r * sinAngle + 0.5);
					bool flag = true;
					for (int k = pt.Count - 20; k < pt.Count && flag; k++)
					{
						if (k >= 0 && pt[k].X == Math.Abs(PosX - IP.CenterX) && pt[k].Y == Math.Abs(PosY - IP.CenterY))
							flag = false;
					}

					if (flag && PosX >= IP.SrcWidth * (1 - upper) & PosX < IP.SrcWidth * upper && PosY >= IP.SrcHeight * (1 - upper) & PosY < IP.SrcHeight * upper)
					{
						int counter = 0;
						double temp = 0;
						for (int h = -1; h <= 1; h++)
							for (int w = -1; w <= 1; w++)
								if (PosX + w >= IP.SrcWidth * (1 - upper) & PosX + w < IP.SrcWidth * upper && PosY + h >= IP.SrcHeight * (1 - upper) & PosY + h < IP.SrcHeight * upper)
								{
									temp += RawData[(PosX + w) + (PosY + h) * IP.SrcWidth];
									counter++;
								}
						I.Add(temp / counter);
						pt.Add(new PointD(Math.Abs(PosX - IP.CenterX), Math.Abs(PosY - IP.CenterY)));
						break;
					}
				}
			}

			//Iを「ならす」
			for (int j = 0; j < 5; j++)
			{
				double[] tempI = I.ToArray();
				for (int i = 20; i < I.Count - 20; i++)
				{
					//もしプラスマイナス5の点が50%ずれていたら
					if (Math.Abs(tempI[i - 20] + tempI[i + 20] - 2 * tempI[i]) / 2 / tempI[i] > 0.5)
						I[i] = -1;
				}

				for (int i = 0; i < I.Count; i++)
					if (I[i] == -1)
					{
						I.RemoveAt(i);
						pt.RemoveAt(i);
						i--;
					}
			}
			for (int i = 0; i < I.Count; i++)
				if (maxI < I[i])
					maxI = I[i];

			I.RemoveRange(0, 20);
			I.RemoveRange(I.Count - 20, 20);
			pt.RemoveRange(0, 20);
			pt.RemoveRange(pt.Count - 20, 20);

			//関数形は F0 = Ia * exp ( - 4 Log2 ( (x-X)^2 + C(y-Y)^2 ) / Ha^2 ) + Ib * exp ( - 4 Log2 ( (x-X)^2 + C(y-Y)^2 ) / Hb^2 )
			//評価値は Σ1/(F-F0)^2

			double Ra, Ca, Ia, Ha, Rb, Cb, Ib, Hb, Rc, Cc, Ic, Hc;
			double Ra_new, Ca_new, Ia_new, Ha_new, Rb_new, Cb_new, Ib_new, Hb_new, Rc_new, Cc_new, Ic_new, Hc_new;

			Ra = 0;
			Rb = maxX / 12;
			Rc = maxX / 6;
			Ca = Cb = Cc = 1;
			Ia = maxI * 0.5;
			Ib = maxI * 0.3;
			Ic = maxI * 0.2;
			Ha = maxX / 4;
			Hb = maxX;
			Hc = maxX * 4;

			double[,] diff = new double[12, pt.Count];
			Matrix Alpha = new Matrix(12, 12);
			Matrix Beta = new Matrix(12, 1);
			double[] ResidualCurrent = new double[pt.Count];
			double[] ResidualNew = new double[pt.Count];
			double ResidualSquareCurrent;
			double ResidualSquareNew = 0;
			int count = 0;
			double Ln2 = Math.Log(2);

			//現在の残差を計算
			ResidualSquareCurrent = 0;
			for (int i = 0; i < pt.Count; i++)
			{
				double x = pt[i].X, y = pt[i].Y;
				double x2 = x * x, y2 = y * y;
				double Ca2 = Ca * Ca, Cb2 = Cb * Cb, Cc2 = Cc * Cc;
				double Ra2 = Ra * Ra, Rb2 = Rb * Rb, Rc2 = Rc * Rc;
				double Aa = Math.Sqrt(x2 + Ca2 * y2);
				double Ab = Math.Sqrt(x2 + Cb2 * y2);
				double Ac = Math.Sqrt(x2 + Cc2 * y2);

				ResidualCurrent[i] = I[i] - (
					Ia * Math.Pow(2, (-4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha / Ha) +
					Ib * Math.Pow(2, (-4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb / Hb) +
					Ic * Math.Pow(2, (-4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc / Hc));
				ResidualSquareCurrent += ResidualCurrent[i] * ResidualCurrent[i];
			}
			double ramda = 1;

			while (ramda < 1000000000000 && count < 600)
			{
				count++;
				for (int i = 0; i < pt.Count; i++)//偏微分を作る
				{
					double x = pt[i].X, y = pt[i].Y;
					double x2 = x * x, y2 = y * y;
					double Ha2 = Ha * Ha, Hb2 = Hb * Hb, Hc2 = Hc * Hc;
					double Ha3 = Ha * Ha * Ha, Hb3 = Hb * Hb * Hb, Hc3 = Hc * Hc * Hc;
					double Ca2 = Ca * Ca, Cb2 = Cb * Cb, Cc2 = Cc * Cc;
					double Ra2 = Ra * Ra, Rb2 = Rb * Rb, Rc2 = Rc * Rc;
					double Aa = Math.Sqrt(x2 + Ca2 * y2);
					double Ab = Math.Sqrt(x2 + Cb2 * y2);
					double Ac = Math.Sqrt(x2 + Cc2 * y2);

					//∂F/∂Ia
					diff[0, i] = Math.Pow(2, (-4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha2);
					//∂F/∂Ca
					diff[1, i] = -(Math.Pow(2, 3 - (4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha2) * Ca * Ia * Ln2 * (1 - Ra / Aa) * y2) / Ha2;
					//∂F/∂Ra
					diff[2, i] = -(Math.Pow(2, 2 - (4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha2) * Ia * Ln2 * (-2 * Aa + 2 * Ra)) / Ha2;
					//∂F/∂Ha
					diff[3, i] = (Math.Pow(2, 3 - (4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha2) * Ia * Ln2 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha3;

					//∂F/∂Ib
					diff[4, i] = Math.Pow(2, (-4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb2);
					//∂F/∂Cb
					diff[5, i] = -(Math.Pow(2, 3 - (4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb2) * Cb * Ib * Ln2 * (1 - Rb / Ab) * y2) / Hb2;
					//∂F/∂Rb
					diff[6, i] = -(Math.Pow(2, 2 - (4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb2) * Ib * Ln2 * (-2 * Ab + 2 * Rb)) / Hb2;
					//∂F/∂Hc
					diff[7, i] = (Math.Pow(2, 3 - (4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb2) * Ib * Ln2 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb3;

					//∂F/∂Ic
					diff[8, i] = Math.Pow(2, (-4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc2);
					//∂F/∂Cc
					diff[9, i] = -(Math.Pow(2, 3 - (4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc2) * Cc * Ic * Ln2 * (1 - Rc / Ac) * y2) / Hc2;
					//∂F/∂Rc
					diff[10, i] = -(Math.Pow(2, 2 - (4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc2) * Ic * Ln2 * (-2 * Ac + 2 * Rc)) / Hc2;
					//∂F/∂Hc
					diff[11, i] = (Math.Pow(2, 3 - (4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc2) * Ic * Ln2 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc3;
				}

				//行列Alpha, Betaを作る
				for (int k = 0; k < 12; k++)
				{
					for (int l = 0; l < 12; l++)
					{
						Alpha.E[k, l] = 0;
						for (int i = 0; i < pt.Count; i++)
							Alpha.E[k, l] += diff[k, i] * diff[l, i];

						if (k == l)
							Alpha.E[k, l] *= (1 + ramda);
					}

					Beta.E[k, 0] = 0;
					for (int i = 0; i < pt.Count; i++)
						Beta.E[k, 0] += ResidualCurrent[i] * diff[k, i];
				}

				Matrix delta = Alpha.Inv() * Beta;
				if (delta.E.Length == 0)
					return RawData.ToArray();

				Ia_new = Ia + delta.E[0, 0];
				Ca_new = Ca + delta.E[1, 0];
				Ra_new = Ra + delta.E[2, 0];
				Ha_new = Ha + delta.E[3, 0];

				Ib_new = Ib + delta.E[4, 0];
				Cb_new = Cb + delta.E[5, 0];
				Rb_new = Rb + delta.E[6, 0];
				Hb_new = Hb + delta.E[7, 0];

				Ic_new = Ic + delta.E[8, 0];
				Cc_new = Cc + delta.E[9, 0];
				Rc_new = Rc + delta.E[10, 0];
				Hc_new = Hc + delta.E[11, 0];

				//あたらしいパラメータでの残差を計算
				ResidualSquareNew = 0;
				for (int i = 0; i < pt.Count; i++)
				{
					double x = pt[i].X, y = pt[i].Y;
					double x2 = x * x, y2 = y * y;
					double Ca2 = Ca_new * Ca_new, Cb2 = Cb_new * Cb_new, Cc2 = Cc_new * Cc_new;
					double Ra2 = Ra_new * Ra_new, Rb2 = Rb_new * Rb_new, Rc2 = Rc_new * Rc_new;
					double Aa = Math.Sqrt(x2 + Ca2 * y2);
					double Ab = Math.Sqrt(x2 + Cb2 * y2);
					double Ac = Math.Sqrt(x2 + Cc2 * y2);

					ResidualNew[i] = I[i] - (
					Ia_new * Math.Pow(2, (-4 * (-2 * Aa * Ra_new + Ra2 + x2 + Ca2 * y2)) / Ha_new / Ha_new) +
					Ib_new * Math.Pow(2, (-4 * (-2 * Ab * Rb_new + Rb2 + x2 + Cb2 * y2)) / Hb_new / Hb_new) +
					Ic_new * Math.Pow(2, (-4 * (-2 * Ac * Rc_new + Rc2 + x2 + Cc2 * y2)) / Hc_new / Hc_new));
					ResidualSquareNew += ResidualNew[i] * ResidualNew[i];
				}
				if (ResidualSquareCurrent > ResidualSquareNew)
					if (Math.Abs(ResidualSquareCurrent - ResidualSquareNew) / ResidualSquareCurrent > 0.0000000001)
					{
						ResidualSquareCurrent = ResidualSquareNew;
						ramda *= 0.3;
						for (int i = 0; i < pt.Count; i++)
							ResidualCurrent[i] = ResidualNew[i];
						Ia = Ia_new; Ca = Ca_new; Ra = Ra_new; Ha = Ha_new;
						Ib = Ib_new; Cb = Cb_new; Rb = Rb_new; Hb = Hb_new;
						Ic = Ic_new; Cc = Cc_new; Rc = Rc_new; Hc = Hc_new;
					}
					else
					{
						Ia = Ia_new; Ca = Ca_new; Ra = Ra_new; Ha = Ha_new;
						Ib = Ib_new; Cb = Cb_new; Rb = Rb_new; Hb = Hb_new;
						Ic = Ic_new; Cc = Cc_new; Rc = Rc_new; Hc = Hc_new;
						break;
					}
				else
					ramda *= 5;
			}

			ushort[] tempInt = new ushort[RawData.Count];
			int n = 0;
			for (int h = 0; h < IP.SrcHeight; h++)

				for (int w = 0; w < IP.SrcWidth; w++)
				{
					double x = Math.Abs(w - IP.CenterX);
					double y = Math.Abs(h - IP.CenterY);
					double x2 = x * x, y2 = y * y;
					double Ca2 = Ca * Ca, Cb2 = Cb * Cb, Cc2 = Cc * Cc;
					double Ra2 = Ra * Ra, Rb2 = Rb * Rb, Rc2 = Rc * Rc;
					double Aa = Math.Sqrt(x2 + Ca2 * y2);
					double Ab = Math.Sqrt(x2 + Cb2 * y2);
					double Ac = Math.Sqrt(x2 + Cc2 * y2);

					double bg =
				   Ia * Math.Pow(2, (-4 * (-2 * Aa * Ra + Ra2 + x2 + Ca2 * y2)) / Ha / Ha) +
				   Ib * Math.Pow(2, (-4 * (-2 * Ab * Rb + Rb2 + x2 + Cb2 * y2)) / Hb / Hb) +
				   Ic * Math.Pow(2, (-4 * (-2 * Ac * Rc + Rc2 + x2 + Cc2 * y2)) / Hc / Hc);

					if (x * x + y * y > 2500)
					{
						if (ConvertTable[(int)RawData[n]] - bg + 100 > 1)
							tempInt[n] = (ushourt)(ConvertTable[(int)RawData[n]] - bg + 100);
						else
							tempInt[n] = 1;
					}
					else
						tempInt[n] = ConvertTable[(int)RawData[n]];
					n++;
				}

			return tempInt;*/
    }
    #endregion

}
