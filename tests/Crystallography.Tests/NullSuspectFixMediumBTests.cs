using System.Drawing;
using System.IO;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: null 許容の作業で見つけた不具合の疑いのうち、優先度 中の組 B (準備の前に使う系) の直しを確かめる
/// (.project-guidance/reports/nullable_261217/bug_suspects.md)。結晶の軸 (N2-42・N1-46)、Ring (N2-23・N2-44・N2-45)、
/// 多結晶 (N2-32・N2-43)、組 A の査読の任意の指摘 (N2-88・N2-89)。Ring は static の状態を持つので、Ring の試験と同じ Collection で並列に走らせない</summary>
[Collection("Ring static state")]
public class NullSuspectFixMediumBTests : IDisposable
{
    // Ring の static の状態を試験の前の値に戻す (codex2 N2-96)
    private readonly IntegralProperty savedIP = Ring.IP;
    private readonly double[] savedR2 = Ring.R2;
    private readonly Size savedSize = Ring.SrcImgSize;
    private readonly double[] savedIntensity = Ring.Intensity;
    private readonly bool[] savedValid = Ring.IsValid, savedSpots = Ring.IsSpots, savedOver = Ring.IsThresholdOver, savedUnder = Ring.IsThresholdUnder,
        savedOutside = Ring.IsOutsideOfIntegralRegion, savedOutsideProperty = Ring.IsOutsideOfIntegralProperty, savedCalc = Ring.IsCalcPosition;
    private readonly (int Min, int Max) savedX = (Ring.xMin, Ring.xMax);
    private readonly int[] savedYMin = Ring.yThreadMin, savedYMax = Ring.yThreadMax;
    private readonly Ring.SectorRegion savedSector = Ring.RegionSector;
    private readonly IntegralProperty savedRegionGeometry = Ring.RegionGeometry;

    public NullSuspectFixMediumBTests() => (Ring.RegionSector, Ring.RegionGeometry) = (default, null);

    public void Dispose()
    {
        (Ring.IP, Ring.R2, Ring.SrcImgSize, Ring.Intensity) = (savedIP, savedR2, savedSize, savedIntensity);
        (Ring.IsValid, Ring.IsSpots, Ring.IsThresholdOver, Ring.IsThresholdUnder, Ring.IsOutsideOfIntegralRegion, Ring.IsCalcPosition) =
            (savedValid, savedSpots, savedOver, savedUnder, savedOutside, savedCalc);
        (Ring.yThreadMin, Ring.yThreadMax, Ring.RegionSector, Ring.RegionGeometry) = (savedYMin, savedYMax, savedSector, savedRegionGeometry);
        (Ring.IsOutsideOfIntegralProperty, Ring.xMin, Ring.xMax) = (savedOutsideProperty, savedX.Min, savedX.Max);
        if (savedIP != null) Ring.SetTiltParameter(); // 傾きの係数 (static) も前の幾何に戻す
    }

    private static Crystal GaAs() => ConvertCrystalData.ConvertFromCifText(CbedSymmetryTests.GaAsCif).ToCrystal();

    #region N2-42・N1-46: 軸 (SetAxis) の無い結晶
    /// <summary>引数なしで作り、格子定数だけを入れた結晶 (SetAxis の前。6 本の軸は null)</summary>
    private static Crystal WithoutAxes()
    {
        var c = new Crystal { A = 0.5, B = 0.6, C = 0.7, Alpha = Math.PI / 2, Beta = Math.PI / 2, Gamma = Math.PI / 2 };
        Assert.Null(c.A_Axis);
        Assert.Null(c.A_Star);
        return c;
    }

    /// <summary>N2-42: 軸を読む入口は、軸が無ければ SetAxis で作る (SetPlanes・SetVectorOfG と同じ)。結果は先に SetAxis を呼んだ結晶と同じ。以前は NRE</summary>
    [Theory]
    [InlineData("CalcHklVector")]
    [InlineData("GetStructureFactor")]
    [InlineData("SetVectorOfPlane")]
    [InlineData("FromZoneAxis")]
    [InlineData("LatticePlane")]
    [InlineData("Bound")]
    [InlineData("Euler")]
    public void CrystalWithoutAxes_SetsThemOnDemand(string entry)
    {
        var reference = WithoutAxes();
        reference.SetAxis();
        var c = WithoutAxes();
        switch (entry)
        {
            case "CalcHklVector":
                var v = c.CalcHklVector(1, 2, 3);
                var e = reference.CalcHklVector(1, 2, 3);
                Assert.Equal((e.X, e.Y, e.Z), (v.X, v.Y, v.Z));
                break;
            case "GetStructureFactor":
                Assert.Equal(0, c.GetStructureFactor(WaveSource.Xray, (1, 0, 0)).Magnitude); // 原子が無いので 0
                Assert.NotNull(c.A_Star);
                break;
            case "SetVectorOfPlane":
                c.SetVectorOfPlane([(1, 0, 0)], WaveSource.Xray);
                Assert.Single(c.VectorOfPlane);
                break;
            case "FromZoneAxis":
                Assert.Equal(CrystalOrientation.FromZoneAxis(reference, (0, 0, 1)).Rotation.ToArrayRowMajorOrder(),
                    CrystalOrientation.FromZoneAxis(c, (0, 0, 1)).Rotation.ToArrayRowMajorOrder());
                break;
            case "LatticePlane":
                Assert.Equal(new LatticePlane(true, reference, 1, 0, 0, 0, 0).PlaneParam, new LatticePlane(true, c, 1, 0, 0, 0, 0).PlaneParam);
                break;
            case "Bound":
                Assert.Equal(new Bound(true, reference, 1, 0, 0, false, 1, 0, 0).PlaneParams, new Bound(true, c, 1, 0, 0, false, 1, 0, 0).PlaneParams);
                break;
            case "Euler":
                var za = new ZoneAxis { u = 1, v = 1, w = 0, tilt1 = 0.1, tilt2 = 0.2 };
                Assert.Equal(Euler.SerchEulerAngleFromZoneAxes(za, reference).ToArrayRowMajorOrder(), Euler.SerchEulerAngleFromZoneAxes(za, c).ToArrayRowMajorOrder());
                break;
        }
    }

    /// <summary>N1-46: GetPotentialImage も軸の無い結晶で落ちない (以前は shift の計算で NRE)</summary>
    [Fact]
    public void PotentialImage_CrystalWithoutAxes_DoesNotThrow()
    {
        var images = WithoutAxes().Bethe.GetPotentialImage([], new Size(2, 2), 0.01);
        Assert.Equal(4, images.Length);
    }
    #endregion

    #region N2-23・N2-44・N2-45: Ring
    private const int N = 21;

    /// <summary>平面検出器・全面の矩形の幾何と、一様な画像・マスク無しの状態を置く</summary>
    private static IntegralProperty FlatPanel()
    {
        var ip = new IntegralProperty
        {
            WaveLength = 0.1, FilmDistance = 100, Camera = IntegralProperty.CameraEnum.FlatPanel,
            SrcWidth = N, SrcHeight = N, CenterX = 10, CenterY = 10, PixSizeX = 1, PixSizeY = 1,
            IsFull = true, IsRectangle = true, ConcentricMode = true,
            Mode = HorizontalAxis.Angle, StartAngle = 0.5 / 180 * Math.PI, EndAngle = 5.0 / 180 * Math.PI, StepAngle = 0.5 / 180 * Math.PI,
        };
        Ring.SrcImgSize = new Size(N, N);
        Ring.Intensity = Enumerable.Repeat(1.0, N * N).ToArray();
        Ring.IsSpots = new bool[N * N];
        Ring.IsThresholdOver = new bool[N * N];
        Ring.IsThresholdUnder = new bool[N * N];
        Ring.IsValid = new bool[N * N];
        return ip;
    }

    /// <summary>N2-23: SetInsideArea は引数の幾何を static の IP にする。扇形の領域は static の IP が未設定でも作れる
    /// (以前は SetTiltParameter で NRE。static の IP が別の幾何なら 2 つが混ざった)</summary>
    [Fact]
    public void SetInsideArea_UsesTheGivenGeometry()
    {
        var ip = FlatPanel();
        ip.IsRectangle = false; ip.IsFull = false; ip.SectorStartAngle = 0; ip.SectorEndAngle = Math.PI / 2;
        Ring.IP = null;
        Ring.SetInsideArea(ip, true, false, false);
        Assert.Same(ip, Ring.IP);
        Assert.True(Ring.RegionSector.Active);
        Assert.Contains(false, Ring.IsOutsideOfIntegralRegion);
        Assert.Contains(true, Ring.IsOutsideOfIntegralRegion);

        var other = FlatPanel();
        other.CenterX = 3;
        Ring.IP = other;
        Ring.SetInsideArea(ip, true, false, false);
        Assert.Same(ip, Ring.IP);
        Assert.Equal(ip.CenterX, Ring.RegionGeometry.CenterX);
    }

    /// <summary>N2-23: 幾何 (IP) の無いまま計算を呼ぶと InvalidOperationException (以前は NRE)</summary>
    [Fact]
    public void RingWithoutGeometry_Throws()
    {
        Ring.IP = null;
        Assert.Throws<InvalidOperationException>(Ring.SetTiltParameter);
        Assert.Throws<InvalidOperationException>(() => Ring.ConvertCoordinateFromDetectorToRealSpace(0, 0));
    }

    /// <summary>N2-44: 平面の検出器で角度・d・長さ以外のモードは NotSupportedException (以前は初回は NRE、2 回目からは前の計算のビンの境界を使った)</summary>
    [Fact]
    public void FlatPanelProfile_UnsupportedMode_Throws()
    {
        var ip = FlatPanel();
        Ring.IP = ip; Ring.SetInsideArea(ip); Ring.SetMask(false, false, false); // 直す前の版でも同じ準備になるよう IP を先に置く (N2-23 は別の試験)
        Assert.NotEmpty(Ring.GetProfile(ip).Pt); // 角度のモードの対照 (R2 が作られる)
        ip.Mode = HorizontalAxis.WaveNumber;
        Assert.Throws<NotSupportedException>(() => Ring.GetProfile(ip));
    }

    /// <summary>N2-45: SetFindTiltParameter が最後まで準備しなかった (EndLength が NaN) ときの GetProfileForFindTiltCorrection は InvalidOperationException。
    /// 以前は初回は NRE、2 回目からは前の幾何の配列でプロファイルを作った。ビンの境界の無いままの核も同じ</summary>
    [Fact]
    public void FindTiltProfile_WithoutPreparation_Throws()
    {
        var ip = FlatPanel();
        ip.StartLength = 1; ip.EndLength = double.NaN; ip.StepLength = 0.5;
        Ring.IP = ip; Ring.SetInsideArea(ip); Ring.SetMask(false, false, false); // 直す前の版でも同じ準備になるよう IP を先に置く (N2-23 は別の試験)
        Ring.SetFindTiltParameter(ip, [5.0], 1.0);
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileForFindTiltCorrection(ip));

        Ring.R2 = null;
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileThreadWithTiltCorrectionNew(0, N, 0, N));
    }

    /// <summary>N2-45・N2-92: 準備に成功した後でも、(1) 別の計算 (GetProfile) が幾何・配列を差し替えたとき、(2) 別の幾何を渡したとき、
    /// (3) EndLength が NaN で準備をやり直して途中で返したときは、GetProfileForFindTiltCorrection は InvalidOperationException (以前は混ざった状態で計算した)</summary>
    [Fact]
    public void FindTiltProfile_AfterTheStateChanged_Throws()
    {
        var ip = FlatPanel();
        ip.StartLength = 1; ip.EndLength = 10; ip.StepLength = 0.5;
        Ring.IP = ip; Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);

        void Prepare() => Ring.SetFindTiltParameter(ip, [5.0], 1.0);
        Prepare();
        Assert.NotEmpty(Ring.GetProfileForFindTiltCorrection(ip).Pt); // 対照: 直後なら計算できる

        Prepare();
        Ring.GetProfile(ip); // 別の計算が R2 などを作り直す
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileForFindTiltCorrection(ip));

        Prepare();
        var other = FlatPanel();
        other.StartLength = 1; other.EndLength = 10; other.StepLength = 0.5;
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileForFindTiltCorrection(other));

        Prepare();
        ip.EndLength = double.NaN;
        Prepare(); // 途中で返す
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileForFindTiltCorrection(ip));
    }

    /// <summary>N2-93: 旧版の核と準備の核も、配列の無いまま直接呼ぶと InvalidOperationException (以前は NRE)</summary>
    [Fact]
    public void OldTiltKernels_WithoutArrays_Throw()
    {
        Ring.IP = FlatPanel();
        Ring.R2 = null; Ring.IsCalcPosition = null;
        double[] profile = [], pixels = [];
        Assert.Throws<InvalidOperationException>(() => Ring.GetProfileThreadWithTiltCorrection(0, N, 0, N, ref profile, ref pixels));
        Assert.Throws<InvalidOperationException>(() => Ring.SetFindTiltParameterThread(0, N, 0, N, [1.0], [0.0]));
    }
    #endregion

    #region N2-32・N2-43: 多結晶
    private static AreaDetector Detector()
    {
        var wave = new WaveProperty { Source = WaveSource.Xray, WaveLength = 0.0154 };
        return new AreaDetector(64, 64, 0.5, new PointD(32, 32), wave, 50);
    }

    /// <summary>N2-43: SetGVector(crystal, …) は引数の結晶の粒径を使う。結晶の無い構築 (new Crystallite()) でも G を作れる (以前は BaseCrystal の NRE)</summary>
    [Fact]
    public void Crystallite_SetGVector_UsesTheGivenCrystal()
    {
        var c = GaAs();
        var cr = new Crystallite();
        cr.SetGVector(c, Detector(), false, true, false);
        Assert.NotEmpty(cr.G);
        var expectedHk2 = Math.Pow(1 / c.GrainSize / 2, 2); // 収束 0 なので Hk2 = (1/粒径/2)²
        Assert.Equal(expectedHk2, cr.G[0].Hk2, 12);
    }

    /// <summary>N2-90・N2-91: 作り直し (SetGVector) で前の G に従う配列 (ValidIndex・Pixel・スポットの形) を捨てる。G が空になっても、
    /// スポットの形を省いて作り直しても、前の配列を使わない (以前は前の番号で範囲外を読む・前の画像を返す・空の形で落ちる)</summary>
    [Fact]
    public void Crystallite_Recalculation_DropsThePreviousArrays()
    {
        var c = GaAs();
        c.AngleResolution = 30; c.SubDivision = 1; // 結晶子の数を小さくする
        var cr = new Crystallite(c);
        var det = Detector(); det.SetReciprocalSpace();
        cr.SetGVector(det);
        cr.SetDiffractedPixels(det);
        var first = cr.GetSimulatedPattern(det);
        Assert.NotNull(cr.ValidIndex);

        var tiny = new AreaDetector(2, 2, 0.001, new PointD(1, 1), new WaveProperty { Source = WaveSource.Xray, WaveLength = 0.0154 }, 1000);
        tiny.SetReciprocalSpace();
        cr.SetGVector(tiny); // 角度の範囲が狭く、逆格子ベクトルが無い
        Assert.Empty(cr.G);
        Assert.Null(cr.ValidIndex);
        Assert.Null(cr.Pixel);
        Assert.Throws<InvalidOperationException>(() => cr.GetSimulatedPattern(tiny)); // 以前は前の検出器の画像を返した
        cr.SetDiffractedPixels(tiny);
        Assert.All(cr.GetSimulatedPattern(tiny), v => Assert.Equal(0, v));

        cr.SetGVector(det, calcSpotShape: false); // 形を省く
        Assert.NotEmpty(cr.G);
        Assert.Null(cr.SpotShapesSortedIndex);
        Assert.Throws<InvalidOperationException>(() => cr.SetDiffractedPixels(det));

        cr.SetGVector(det);
        cr.SetDiffractedPixels(det);
        Assert.Equal(first, cr.GetSimulatedPattern(det)); // 作り直しても同じ画像
    }

    /// <summary>N2-95: 方位の配列の無い構築 (new Crystallite { BaseCrystal = c }) で SetDiffractedPixels を呼ぶと InvalidOperationException (以前は並列の中で NRE)</summary>
    [Fact]
    public void Crystallite_WithoutRotations_Throws()
    {
        var c = GaAs();
        var cr = new Crystallite { BaseCrystal = c };
        var det = Detector(); det.SetReciprocalSpace();
        cr.SetGVector(det);
        Assert.Throws<InvalidOperationException>(() => cr.SetDiffractedPixels(det));
    }

    /// <summary>N2-32: 準備の済んでいない状態 (SetGVector・SetDiffractedPixels の前) の計算は InvalidOperationException (以前は NRE)</summary>
    [Theory]
    [InlineData("SetDiffractedPixels")]
    [InlineData("GetSpotPosition")]
    [InlineData("setSpotShapes")]
    [InlineData("GetSimulatedPattern(index)")]
    [InlineData("GetSimulatedPattern")]
    public void Crystallite_WithoutPreparation_Throws(string entry)
    {
        var det = Detector();
        var cr = new Crystallite();
        Action call = entry switch
        {
            "SetDiffractedPixels" => () => cr.SetDiffractedPixels(det),
            "GetSpotPosition" => () => cr.GetSpotPosition(det, Matrix3D.IdentityMatrix),
            "setSpotShapes" => () => cr.setSpotShapes(det),
            "GetSimulatedPattern(index)" => () => cr.GetSimulatedPattern(det, [0], [1.0]),
            _ => () => cr.GetSimulatedPattern(det),
        };
        Assert.Throws<InvalidOperationException>(call);
    }
    #endregion

    #region N2-88・N2-89: 組 A の査読の任意の指摘
    /// <summary>N2-88: 重量比のモードで、分子量 0 の分子だけのとき (合計 0 で規格化しない) も、そのモル比は 0 (以前は入れた値が残った)</summary>
    [Fact]
    public void ZeroWeightMolecule_HasZeroMolarAbundance()
    {
        var compound = new Compound("test") { WeightMode = true };
        compound.AddMolecule(new Molecule("", 0, 0, 0.5), false, false);
        Assert.Equal(0, compound.Molecules[0].MolarWeight);
        Assert.Equal(0, compound.Molecules[0].MolarAbundance);
    }

    /// <summary>N2-89: 長さの表が無く、説明 (タグ 270) の型が文字でない壊れた TIFF も EndOfStreamException (以前は Cast&lt;char&gt; の InvalidCastException)</summary>
    [Fact]
    public void Tiff_WithNonTextDescription_IsDamaged()
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_desctype_{Guid.NewGuid():N}.tif");
        try
        {
            using (var w = new BinaryWriter(File.Create(path)))
            {
                void Tag(ushort id, ushort type, int count, int value) { w.Write(id); w.Write(type); w.Write(count); w.Write(value); }
                const ushort tags = 8;
                int pixelOffset = 8 + 2 + tags * 12 + 4;
                w.Write((ushort)0x4949); w.Write((ushort)42); w.Write(8); w.Write(tags);
                Tag(256, 4, 1, 2); Tag(257, 4, 1, 1); Tag(258, 3, 1, 32); Tag(259, 3, 1, 1);
                Tag(270, 3, 1, 7); // 説明を SHORT 型で置いた壊れたファイル
                Tag(273, 4, 1, pixelOffset); Tag(278, 4, 1, 1); Tag(339, 3, 1, 3); // 279 (StripByteCounts) を置かない
                w.Write(0);
                w.Write(1f); w.Write(2f);
            }
            Assert.Throws<EndOfStreamException>(() => new Tiff.Loader(path));
        }
        finally { File.Delete(path); }
    }
    #endregion
}
