using System;
using System.Drawing;
using System.Linq;
using System.Threading.Tasks;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261124Cl 追加 (IPAnalyzer の codex2 査読の所見 1〜5 の検証、作者決定 11-24): Ring の同心円・放射・扇形の積分を、
/// 合成した平面検出器の画像で確かめる。Ring は static の状態を持つので、このクラスの試験は並列に走らせない (Collection)</summary>
[Collection("Ring static state")]
//public class RingIntegrationTests(ITestOutputHelper output) // 261204Cl 変更前
// 261204Cl 変更: 試験の前後で Ring.RegionSector (積分の核が画素を切る扇形) と Ring.RegionGeometry (領域を作った幾何) を外す。
//   SetInsideArea を呼ばずに核を呼ぶ試験が、前の試験の扇形で切られたり、前の試験の幾何と比べられたりしないように
public class RingIntegrationTests : IDisposable
{
    readonly ITestOutputHelper output; // 261204Cl 追加

    public RingIntegrationTests(ITestOutputHelper output) // 261204Cl 追加
    {
        this.output = output;
        (Ring.RegionSector, Ring.RegionGeometry) = (default, null);
    }

    public void Dispose() => (Ring.RegionSector, Ring.RegionGeometry) = (default, null); // 261204Cl 追加

    const int N = 201;                 // 画像の一辺 (画素)
    const double Lambda = 0.1;          // 波長 (nm)
    const double FD = 100.0;            // カメラ長 (mm)
    const double Pix = 1.0;             // 画素の大きさ (mm)

    /// <summary>中心 (cx, cy) の平面検出器に、中心からのずれ (dx, dy) (画素) の関数 f の強度を描き (1 画素を 6 × 6 に分けた平均)、Ring の静的な状態に置く (261230Cl 訂正)</summary>
    static IntegralProperty Setup(double cx, double cy, Func<double, double, double> f)
    {
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = FD, Camera = IntegralProperty.CameraEnum.FlatPanel,
            SrcWidth = N, SrcHeight = N, CenterX = cx, CenterY = cy, PixSizeX = Pix, PixSizeY = Pix,
            IsFull = true, IsRectangle = true, ConcentricMode = true,
        };
        Ring.SrcImgSize = new Size(N, N);
        var img = new double[N * N];
        const int sub = 6;
        for (int y = 0; y < N; y++)
            for (int x = 0; x < N; x++)
            {
                double s = 0;
                for (int j = 0; j < sub; j++)
                    for (int i = 0; i < sub; i++)
                        s += f(x - 0.5 + (i + 0.5) / sub - cx, y - 0.5 + (j + 0.5) / sub - cy);
                img[x + y * N] = s / sub / sub;
            }
        Ring.Intensity = img;
        Ring.IsSpots = new bool[N * N];
        Ring.IsThresholdOver = new bool[N * N];
        Ring.IsThresholdUnder = new bool[N * N];
        Ring.IsValid = new bool[N * N]; // SetMask は IsValid の長さが合わないと何もしない
        Ring.IP = ip; // SetInsideArea の中の SetTiltParameter が static の IP を読む
        Ring.SetInsideArea(ip);
        Ring.SetMask(false, false, false);
        return ip;
    }

    static double TwoThetaOfD(double d) => 2 * Math.Asin(Lambda / 2 / d);
    static double RadiusOfD(double d) => FD * Math.Tan(TwoThetaOfD(d)) / Pix;

    /// <summary>所見 1: d 値モードのビンの付け方。d0 の細い輪のピークが d0 のビンに出ること</summary>
    [Fact]
    public void DspacingModePeakIsAtTheRingD()
    {
        double d0 = 0.20; // nm
        double r0 = RadiusOfD(d0);
        var ip = Setup(100.0, 100.0, (dx, dy) => 1 + 1000 * Math.Exp(-Math.Pow(Math.Sqrt(dx * dx + dy * dy) - r0, 2) / (2 * 0.3 * 0.3)));
        ip.Mode = HorizontalAxis.d; ip.StartDspacing = 0.15; ip.EndDspacing = 0.40; ip.StepDspacing = 0.01;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var p = Ring.GetProfile(ip);
        var peak = p.Pt.MaxBy(q => q.Y);
        output.WriteLine($"r0={r0:f2} px; peak at d={peak.X:f3} Å (expected {d0 * 10:f3})");
        foreach (var q in p.Pt.Where(q => Math.Abs(q.X - d0 * 10) < 0.35)) output.WriteLine($"  d={q.X:f3} I={q.Y:f2}");
        Assert.Equal(d0 * 10, peak.X, 3);
    }

    /// <summary>所見 1 の対照: 角度モードでは同じ輪のピークが 2θ(d0) のビンに出る</summary>
    [Fact]
    public void AngleModePeakIsAtTheRingTwoTheta()
    {
        double d0 = 0.20;
        double r0 = RadiusOfD(d0);
        var ip = Setup(100.0, 100.0, (dx, dy) => 1 + 1000 * Math.Exp(-Math.Pow(Math.Sqrt(dx * dx + dy * dy) - r0, 2) / (2 * 0.3 * 0.3)));
        ip.Mode = HorizontalAxis.Angle; ip.StartAngle = 10 / 180.0 * Math.PI; ip.EndAngle = 40 / 180.0 * Math.PI; ip.StepAngle = 0.5 / 180.0 * Math.PI;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var p = Ring.GetProfile(ip);
        var peak = p.Pt.MaxBy(q => q.Y);
        var expected = TwoThetaOfD(d0) / Math.PI * 180;
        output.WriteLine($"peak at 2θ={peak.X:f3}° (expected {expected:f3})");
        Assert.True(Math.Abs(peak.X - expected) <= 0.25 + 1e-9, $"peak {peak.X} vs {expected}");
    }

    /// <summary>所見 2: 直射の中心が整数画素に重なり、開始 2θ = 0 のとき、扇形に分けた積分が終わること</summary>
    [Fact]
    public async Task SectorIntegrationTerminatesWhenTheCenterIsOnAPixel()
    {
        var ip = Setup(100.0, 100.0, (dx, dy) => 1.0);
        ip.Mode = HorizontalAxis.Angle; ip.StartAngle = 0; ip.EndAngle = 20 / 180.0 * Math.PI; ip.StepAngle = 1 / 180.0 * Math.PI;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        // 終わらないときは 60 s で TimeoutException (旧は終わらなかった)
        var result = await Task.Run(() => Ring.GetConcenrticProfilesBySector(ip, 4)).WaitAsync(TimeSpan.FromSeconds(60));
        Assert.Equal(4, result.Length);
    }

    /// <summary>所見 2 の続き: 中心の画素を外したうえで、扇形ごとの強度が有限 (NaN が 0 に化けていない) であること</summary>
    [Fact]
    public void SectorProfilesAreFiniteWhenTheCenterIsOnAPixel()
    {
        var ip = Setup(100.0, 100.0, (dx, dy) => 1.0);
        ip.Mode = HorizontalAxis.Angle; ip.StartAngle = 0; ip.EndAngle = 20 / 180.0 * Math.PI; ip.StepAngle = 1 / 180.0 * Math.PI;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var full = Ring.GetProfile(ip);
        // 出力は立体角の補正を含む (一様な画像で ≈ 1/cos³2θ)。2θ ≤ 0.5° のビン 0 はほぼ 1 (旧は中心画素の NaN でビン 0 が 0)
        Assert.Equal(1.0, full.Pt[0].Y, 2);
        var sectors = Ring.GetConcenrticProfilesBySector(ip, 4);
        // 扇形ごとの値は、全周の値と画素の離散化の範囲 (5 %) で一致する
        foreach (var s in sectors)
            for (int i = 1; i < s.Pt.Count; i++)
                Assert.True(Math.Abs(s.Pt[i].Y / full.Pt[i].Y - 1) < 0.05, $"bin {i}: sector {s.Pt[i].Y} vs full {full.Pt[i].Y}");
    }

    /// <summary>所見 1 の端: d ≤ λ/2 の境界 (π) を含む範囲でも例外・NaN にならない</summary>
    [Fact]
    public void DspacingModeNearHalfWavelengthIsFinite()
    {
        var ip = Setup(100.0, 100.0, (dx, dy) => 1.0);
        ip.Mode = HorizontalAxis.d; ip.StartDspacing = 0.052; ip.EndDspacing = 0.40; ip.StepDspacing = 0.01; // 最初の境界 0.047 nm < λ/2
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var p = Ring.GetProfile(ip);
        Assert.All(p.Pt, q => Assert.True(double.IsFinite(q.Y)));
        // 検出器の内側 (d ≥ 0.13 nm) は、立体角の補正 1/cos³2θ に従う
        Assert.All(p.Pt.Where(q => q.X >= 1.3 && q.X <= 3.9), q =>
        {
            double c = Math.Cos(TwoThetaOfD(q.X / 10));
            Assert.True(Math.Abs(q.Y * c * c * c - 1) < 0.03, $"d={q.X}: {q.Y}");
        });
    }

    /// <summary>所見 3: 放射 (Radial) の d 値モードで、中心 d から半幅の 3/4 だけ離れた輪も積分される (旧は画素の除外が半幅の半分だった)</summary>
    [Fact]
    public void RadialDspacingUsesTheFullHalfWidth()
    {
        double Total(double dRing)
        {
            double r0 = RadiusOfD(dRing);
            var ip = Setup(100.0, 100.0, (dx, dy) => 1000 * Math.Exp(-Math.Pow(Math.Sqrt(dx * dx + dy * dy) - r0, 2) / (2 * 0.3 * 0.3)));
            ip.ConcentricMode = false; ip.Mode = HorizontalAxis.d; ip.RadialSectorAngle = 10;
            ip.RadialRadiusDspacing = 0.20; ip.RadialRadiusDspacingRange = 0.02;
            Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
            return Ring.GetProfile(ip).Pt.Sum(q => q.Y);
        }
        double inner = Total(0.20), outer = Total(0.215);
        output.WriteLine($"ring at d=0.200: {inner:f1}, ring at d=0.215: {outer:f1}");
        Assert.True(outer > 0.5 * inner, $"ring at 0.215 nm: {outer} vs {inner}");
    }

    /// <summary>261231Cl 追加: 放射モードで、範囲の端が 2θ = 90° を超える・0° を下回るときも、検出器の上にある部分は同じ値になる
    /// (以前は 90° を超えると tan が負になって全部 0、0° を下回ると中心の近くが抜けた)</summary>
    [Theory]
    [InlineData(60, 35, 57.4, 32.4)] // 25〜95° と 25〜89.8°
    [InlineData(5, 10, 7.5, 7.5)]    // −5〜15° と 0〜15°
    public void RadialRangeBeyondTheDetectorIsClipped(double center1, double range1, double center2, double range2)
    {
        double[] Values(double center, double range)
        {
            var ip = Setup(100.0, 100.0, (dx, dy) => 100 + dx);
            ip.ConcentricMode = false; ip.Mode = HorizontalAxis.Angle; ip.RadialSectorAngle = 10;
            ip.RadialRadiusAngle = center / 180 * Math.PI; ip.RadialRadiusAngleRange = range / 180 * Math.PI;
            Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
            return [.. Ring.GetProfile(ip).Pt.Select(q => q.Y)];
        }
        double[] a = Values(center1, range1), b = Values(center2, range2);
        Assert.Equal(b.Length, a.Length);
        Assert.True(b.Max() > 100, $"{b.Max()}");
        for (int i = 0; i < a.Length; i++)
            Assert.Equal(b[i], a[i], 1e-6 * b.Max());
    }

    /// <summary>261231Cl 追加: 大きく傾けた検出器で 2θ が 90° を超える画素は、反対の方位に数えない</summary>
    [Fact]
    public void RadialProfileSkipsPixelsBehindTheSample()
    {
        // カメラ長 50 mm・傾き 30° では、下の端 (0, −110 mm) の 2θ は約 93°。そこだけが光る画像の、85° ± 10° の放射プロファイル
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = 50, Camera = IntegralProperty.CameraEnum.FlatPanel, tau = Math.PI / 6,
            SrcWidth = 21, SrcHeight = 241, CenterX = 10, CenterY = 120, PixSizeX = Pix, PixSizeY = Pix, IsFull = true, IsRectangle = true,
            ConcentricMode = false, Mode = HorizontalAxis.Angle, RadialSectorAngle = 10, RadialRadiusAngle = 85 / 180.0 * Math.PI, RadialRadiusAngleRange = 10 / 180.0 * Math.PI,
        };
        double[] Values(int y0, int y1) // 行 y0〜y1 だけが光る
        {
            SetState(ip, [.. Enumerable.Range(0, 21 * 241).Select(k => k / 21 >= y0 && k / 21 <= y1 ? 1000.0 : 0)]);
            return [.. Ring.GetProfile(ip).Pt.Select(q => q.Y)];
        }
        double[] top = Values(0, 12), bottom = Values(228, 240);
        output.WriteLine(string.Join(" ", top.Select(v => $"{v:f0}"))); output.WriteLine(string.Join(" ", bottom.Select(v => $"{v:f0}")));
        Assert.True(top.Sum() == 0 || bottom.Sum() == 0); // 片側は 2θ > 90° で数えず、反対の側は 2θ が小さくて範囲の外
        Assert.True(top.Sum() + bottom.Sum() == 0);
    }

    /// <summary>261231Cl 追加: 画素の隅が 2θ = 90° ちょうど (投影の分母が 0) でも、プロファイルに NaN が混じらない</summary>
    [Fact]
    public void RadialProfileIsFiniteWhenAPixelCornerIsAtNinetyDegrees()
    {
        const double tau = Math.PI / 6;
        var ip = new IntegralProperty // 画素の隅の y = −100 mm で、カメラ長 − 100 sin τ = 0
        {
            WaveLength = Lambda, FilmDistance = 100 * Math.Sin(tau), Camera = IntegralProperty.CameraEnum.FlatPanel, tau = tau,
            SrcWidth = 21, SrcHeight = 241, CenterX = 10, CenterY = 120.5, PixSizeX = 1, PixSizeY = 1, IsFull = true, IsRectangle = true,
            ConcentricMode = false, Mode = HorizontalAxis.Angle, RadialSectorAngle = 10, RadialRadiusAngle = 85 / 180.0 * Math.PI, RadialRadiusAngleRange = 10 / 180.0 * Math.PI,
        };
        SetState(ip, [.. Enumerable.Repeat(1000.0, 21 * 241)]);
        var values = Ring.GetProfile(ip).Pt.Select(q => q.Y).ToArray();
        Assert.All(values, v => Assert.True(double.IsFinite(v)));
        Assert.True(values.Max() > 0);
    }

    /// <summary>所見 4: 反時計回りの χ で、+x 方向 (χ = 0°) の斑点が 0° に、+y 方向の斑点が時計回りと逆の角に出る</summary>
    [Fact]
    public void RadialCounterclockwiseChiIsTheMirrorOfClockwise()
    {
        double Peak(double sx, double sy, Ring.Rotation rot)
        {
            var ip = Setup(100.0, 100.0, (dx, dy) => 1000 * Math.Exp(-((dx - sx) * (dx - sx) + (dy - sy) * (dy - sy)) / (2 * 1.5 * 1.5)));
            ip.ConcentricMode = false; ip.Mode = HorizontalAxis.Angle; ip.RadialSectorAngle = 1;
            ip.RadialRadiusAngle = Math.Atan(50 / FD); ip.RadialRadiusAngleRange = 5 / 180.0 * Math.PI;
            Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
            var old = Ring.ChiRotation;
            try { Ring.ChiRotation = rot; return Ring.GetProfile(ip).Pt.MaxBy(q => q.Y).X; }
            finally { Ring.ChiRotation = old; }
        }
        double cw0 = Peak(50, 0, Ring.Rotation.Clockwise), ccw0 = Peak(50, 0, Ring.Rotation.Counterclockwise);
        double cw90 = Peak(0, 50, Ring.Rotation.Clockwise), ccw90 = Peak(0, 50, Ring.Rotation.Counterclockwise);
        output.WriteLine($"+x: CW {cw0}, CCW {ccw0};  +y: CW {cw90}, CCW {ccw90}");
        Assert.Equal(0, cw0, 6);
        Assert.Equal(0, ccw0, 6); // 旧は 359°
        Assert.Equal(360, cw90 + ccw90, 6);
    }

    /// <summary>261130Cl 追加 (IPAnalyzer issue #11): 切り開き画像の行と扇形プロファイルの番号が、χ の基準方向と回転の向きに従う (90° が行の整数倍にならない分割数でも)</summary>
    [Theory]
    [InlineData(360)]
    [InlineData(90)]
    public void UnrolledImageFollowsTheChiSettings(int division)
    {
        var (oldRotation, oldDirection) = (Ring.ChiRotation, Ring.ChiDirection);
        try
        {
            foreach (var azimuth in new[] { 20.0, 130.0, 250.0 }) // 斑点の方位 (右から時計回り、°)
            {
                var (sin, cos) = Math.SinCos(azimuth / 180 * Math.PI);
                var ip = Setup(100.3, 99.8, (dx, dy) => 1000 * Math.Exp(-(Math.Pow(dx - 60 * cos, 2) + Math.Pow(dy - 60 * sin, 2)) / (2 * 1.5 * 1.5)));
                ip.Mode = HorizontalAxis.Angle;
                double start = 10 / 180.0 * Math.PI, end = 40 / 180.0 * Math.PI, step = 0.5 / 180.0 * Math.PI;
                (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (start, end, step);
                Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
                foreach (var rotation in new[] { Ring.Rotation.Clockwise, Ring.Rotation.Counterclockwise })
                    foreach (var (direction, origin) in new[] { (Ring.Direction.Right, 0), (Ring.Direction.Bottom, 90), (Ring.Direction.Left, 180), (Ring.Direction.Top, 270) })
                    {
                        (Ring.ChiRotation, Ring.ChiDirection) = (rotation, direction);
                        var expected = ((rotation == Ring.Rotation.Clockwise ? azimuth - origin : origin - azimuth) + 720) % 360;

                        var image = Ring.GetUnrolledImageArray(ip, division, start, end, step);
                        var rows = image.Chunk(image.Length / division).Select(r => r.Sum()).ToArray();
                        var sectors = Ring.GetConcenrticProfilesBySector(ip, division).Select(q => q.Pt.Sum(r => r.Y)).ToArray();
                        foreach (var v in new[] { rows, sectors })
                        {
                            double s = 0, m = 0; // 期待値のまわり ±20° の重心 (行 k の中心は k * 360 / division)
                            for (int k = 0; k < division; k++)
                            {
                                var diff = (k * 360.0 / division - expected + 540) % 360 - 180;
                                if (Math.Abs(diff) < 20) { s += v[k]; m += v[k] * diff; }
                            }
                            Assert.True(s > 0.9 * v.Sum(), $"{rotation} {direction}: 斑点が χ = {expected} の近くに無い");
                            Assert.True(Math.Abs(m / s) < 0.5, $"{rotation} {direction}: ずれ {m / s}°");
                        }
                    }
            }
        }
        finally { (Ring.ChiRotation, Ring.ChiDirection) = (oldRotation, oldDirection); }
    }

    /// <summary>所見 5: Gandolfi の最終ビンにも強度が入る (旧は常に 0)</summary>
    [Fact]
    public void GandolfiLastBinIsFilled()
    {
        var ip = Setup(100.0, 100.0, (dx, dy) => 1.0);
        ip.Camera = IntegralProperty.CameraEnum.Gandolfi; ip.GandolfiRadius = FD;
        ip.Mode = HorizontalAxis.Angle; ip.StartAngle = 10 / 180.0 * Math.PI; ip.EndAngle = 30 / 180.0 * Math.PI; ip.StepAngle = 1 / 180.0 * Math.PI;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var p = Ring.GetProfile(ip);
        output.WriteLine(string.Join(" ", p.Pt.Select(q => $"{q.X:f0}:{q.Y:f3}")));
        // ビン数は Ring と同じ切り捨ての式 (20°/1° はラジアンでは 19.999… になり 20 点) // 261124Cl 変更前
        //Assert.Equal((int)((ip.EndAngle - ip.StartAngle) / ip.StepAngle) + 1, p.Pt.Count);
        // 261124Cl 変更 (作者の決定 2026-11-24): ビン数の切り捨てを直したので、両端を含む 10°〜30° の 21 点
        Assert.Equal(21, p.Pt.Count);
        Assert.Equal(1.0, p.Pt[^1].Y, 3); // 一様な画像なので 1 (旧は 0)
    }

    #region 261130Cl 追加: 切り開き・方位角分割・円筒の不変条件 (IPAnalyzer issue #11、codex2 との議論)

    static void SetState(IntegralProperty ip, double[] img)
    {
        int n = ip.SrcWidth * ip.SrcHeight;
        Ring.SrcImgSize = new Size(ip.SrcWidth, ip.SrcHeight);
        Ring.Intensity = img;
        (Ring.IsSpots, Ring.IsThresholdOver, Ring.IsThresholdUnder, Ring.IsValid) = (new bool[n], new bool[n], new bool[n], new bool[n]);
        Ring.IP = ip;
        Ring.SetInsideArea(ip);
        Ring.SetMask(false, false, false);
    }

    /// <summary>1 画素だけの検出器を、画素の中心が直射の中心から (dx, dy) 画素の位置になるように作る</summary>
    static IntegralProperty OnePixel(double dx, double dy, double px, double py, double tau = 0, double phi = 0, double ksi = 0, bool gandolfi = false) => new()
    {
        WaveLength = Lambda, FilmDistance = FD, GandolfiRadius = 80, Camera = gandolfi ? IntegralProperty.CameraEnum.Gandolfi : IntegralProperty.CameraEnum.FlatPanel,
        SrcWidth = 1, SrcHeight = 1, CenterX = -dx, CenterY = -dy, PixSizeX = px, PixSizeY = py, tau = tau, phi = phi, ksi = ksi,
        IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Angle,
    };

    /// <summary>核を直接呼び、(強度の分子, 分母) を返す。2θ のビン k の中心は start + k * step</summary>
    static (double[][] P, double[][] W) Kernel(IntegralProperty ip, double start, double step, int bins, int division)
    {
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (start, start + step * (bins - 1), step);
        Ring.IP = ip;
        Ring.SetTiltParameter();
        // 261204Cl 追加: 核は領域を作ったときの扇形で切るので、ip の扇形 (矩形なら切らない) を、ip の幾何で作った領域の扇形として渡す
        (Ring.RegionSector, Ring.RegionGeometry) = (Ring.GetSectorRegion(ip), ip.Clone());
        Ring.R2 = Enumerable.Range(0, bins).Select(i => start + (i + 0.5) * step).ToArray();
        var valid = new bool[ip.SrcWidth * ip.SrcHeight];
        Array.Fill(valid, true);
        return Ring.GetProfileThreadWithTiltCorrectionNew(0, ip.SrcWidth, 0, ip.SrcHeight, division, valid, true);
    }

    static readonly (Ring.Rotation Rotation, Ring.Direction Direction)[] ChiSettings =
        [.. from r in new[] { Ring.Rotation.Clockwise, Ring.Rotation.Counterclockwise }
            from d in new[] { Ring.Direction.Right, Ring.Direction.Bottom, Ring.Direction.Left, Ring.Direction.Top }
            select (r, d)];

    static void ForEachChiSetting(Action action)
    {
        var (r0, d0) = (Ring.ChiRotation, Ring.ChiDirection);
        try
        {
            foreach (var (r, d) in ChiSettings)
            {
                (Ring.ChiRotation, Ring.ChiDirection) = (r, d);
                action();
            }
        }
        finally { (Ring.ChiRotation, Ring.ChiDirection) = (r0, d0); }
    }

    /// <summary>χ と方位角の変換が互いに逆で、既定 (右・時計回り) では χ = 方位角</summary>
    [Fact]
    public void ChiAndAzimuthAreInverse()
    {
        ForEachChiSetting(() =>
        {
            for (double a = -720; a <= 720; a += 7.5)
            {
                var chi = Ring.AzimuthToChi(a / 180 * Math.PI);
                Assert.InRange(chi, 0, 2 * Math.PI - 1e-15);
                Assert.Equal(1, Math.Cos(Ring.ChiToAzimuth(chi) - a / 180 * Math.PI), 12);
            }
        });
        Assert.Equal(Math.PI / 2, Ring.AzimuthToChi(Math.PI / 2), 12);
        Assert.Equal(0, Ring.AzimuthToChi(-1e-20), 12);
    }

    /// <summary>χ で分けても、2θ ごとの強度と分母の合計は分けないときと同じ (継ぎ目の両側・粗い分割を含む。以前は 2〜3 分割で強度が消え、継ぎ目では別の行に入った)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SectorsConserveIntensityAndWeight(bool gandolfi)
    {
        ForEachChiSetting(() =>
        {
            foreach (var az in new[] { 0.0, 0.3, 45.5, 90, 150, 179.9, 185, 269.8, 359.9 })
                foreach (var division in new[] { 2, 3, 4, 7, 17, 360, 721 })
                {
                    var (sin, cos) = Math.SinCos(az / 180 * Math.PI);
                    var ip = OnePixel(30 * cos, 30 * sin, 1, 1, 0.1, 0.4, 0, gandolfi);
                    Ring.Intensity = [1.0];
                    var one = Kernel(ip, 0, 0.005, 120, 1);
                    var many = Kernel(ip, 0, 0.005, 120, division);
                    for (int k = 0; k < 120; k++)
                    {
                        Assert.Equal(one.P[0][k], many.P.Sum(p => p[k]), 12);
                        Assert.Equal(one.W[0][k], many.W.Sum(w => w[k]), 12);
                    }
                    Assert.Equal(1, many.P.Sum(p => p.Sum()), 12);
                }
        });
    }

    /// <summary>基準方向を 90° ずつ変えると、切り開きの行がちょうど N/4 ずつずれ、逆回りは行 k と N−k が入れ替わる (継ぎ目の行も含む)</summary>
    [Fact]
    public void RowsShiftExactlyWithTheOrigin()
    {
        const int division = 360;
        var rnd = new Random(1);
        var ip = Setup(100.3, 99.8, (dx, dy) => 0);
        Ring.Intensity = [.. Enumerable.Range(0, N * N).Select(_ => rnd.NextDouble())];
        double start = 5 / 180.0 * Math.PI, end = 40 / 180.0 * Math.PI, step = 0.5 / 180.0 * Math.PI;
        double[] origin = null;
        ForEachChiSetting(() =>
        {
            var image = Ring.GetUnrolledImageArray(ip, division, start, end, step);
            origin ??= image; // 最初は既定 (右・時計回り)
            int width = origin.Length / division;
            for (int h = 0; h < division; h++)
            {
                int src = ((int)Math.Round(Ring.ChiToAzimuth(h * Math.PI / 180) / Math.PI * 180) % 360 + 360) % 360;
                for (int w = 0; w < width; w++)
                    Assert.True(Math.Abs(origin[src * width + w] - image[h * width + w]) < 1e-9, $"{Ring.ChiRotation} {Ring.ChiDirection} row {h} col {w}");
            }
        });
    }

    /// <summary>2θ と χ の両方の境界をまたぐ画素の配分を、画素を細かく分けて 1 点ずつ分類した独立の参照と比べる (以前は配分が鏡像だった)。円筒も同じ</summary>
    [Theory]
    [InlineData(25, 45.5, 4, 1, 0, 0, 0, false)]
    [InlineData(25, 45.5, 1, 4, 0, 0, 0, false)]
    [InlineData(25, 120, 3, 1, 17, -23, 0, false)]
    [InlineData(40, 250, 1, 3, -17, 23, 5, false)]
    [InlineData(60, 30, 0.5, 0.5, 0, 0, 0, true)]
    [InlineData(60, 30, 2, 0.5, 17, -23, 0, true)]
    [InlineData(60, 200, 0.5, 2, -17, 23, 0, true)]
    [InlineData(190, 358, 1, 1, -17, 23, 0, true)] // 背面 (2θ > 90°)
    [InlineData(40, 0, 0.5, 0.5, 0, 0, 0, true)] // 赤道上 (以前の 1D では両端のビンだけに入った)
    public void PixelIsDistributedAsTheSubsampledReference(double mm, double az, double px, double py, double tauDeg, double phiDeg, double ksiDeg, bool gandolfi)
    {
        double rad = Math.PI / 180, tau = tauDeg * rad, phi = phiDeg * rad, tan = Math.Tan(ksiDeg * rad);
        var (sin, cos) = Math.SinCos(az * rad);
        double detY = mm * sin / py, detX = (mm * cos - mm * sin * tan) / px;
        var ip = OnePixel(detX, detY, px, py, tau, phi, ksiDeg * rad, gandolfi);
        Ring.Intensity = [1.0];

        #region 261204Cl 変更前 (独立の写像をこの試験の中に持っていた。同じ写像を扇形の試験と共有するため、Ray (下の 261204Cl の領域) へ移した)
        //// 独立の写像: 検出器の点 (中心からの画素数 u, v) → 散乱方向 (2θ, 方位角)。X 右、Y 下、Z 光軸
        //(double Theta, double Azimuth) ray(double u, double v)
        //{
        //    double X = u * px + v * py * tan, Y = v * py, Z = 0;
        //    if (gandolfi)
        //    {
        //        (X, Z) = (Math.Sin(u * px / 80) * 80, (Math.Cos(u * px / 80) - 1) * 80);
        //        // 縦軸まわりに τ、次に横軸まわりに φ
        //        (X, Z) = (X * Math.Cos(tau) - Z * Math.Sin(tau), X * Math.Sin(tau) + Z * Math.Cos(tau));
        //        (Y, Z) = (Y * Math.Cos(phi) - Z * Math.Sin(phi), Y * Math.Sin(phi) + Z * Math.Cos(phi));
        //    }
        //    else
        //    {
        //        // 検出器面内の φ 方向の軸まわりに τ: Rz(φ) Rx(τ) Rz(−φ)
        //        (X, Y) = (X * Math.Cos(phi) + Y * Math.Sin(phi), -X * Math.Sin(phi) + Y * Math.Cos(phi));
        //        (Y, Z) = (Y * Math.Cos(tau), Y * Math.Sin(tau));
        //        (X, Y) = (X * Math.Cos(phi) - Y * Math.Sin(phi), X * Math.Sin(phi) + Y * Math.Cos(phi));
        //    }
        //    Z += FD;
        //    return (Math.Atan2(Math.Sqrt(X * X + Y * Y), Z), Math.Atan2(Y, X));
        //}
        //var (theta0, azimuth0) = ray(detX, detY);
        #endregion
        var (theta0, azimuth0) = Ray(detX, detY, px, py, tau, phi, tan, gandolfi); // 261204Cl 変更
        // 2θ の境界の 1 つが画素の中心を通るようにする
        const int bins = 4, division = 360, sub = 800;
        double step = 0.4 * Math.Min(px, py) / FD, start = theta0 - 1.5 * step, outside = 0, maxDiff = 0;
        var (P, W) = Kernel(ip, start, step, bins, division);
        var reference = new double[division, bins];
        for (int a = 0; a < sub; a++)
            for (int b = 0; b < sub; b++)
            {
                //var (t, azimuth) = ray(detX - 0.5 + (a + 0.5) / sub, detY - 0.5 + (b + 0.5) / sub); // 261204Cl 変更前
                var (t, azimuth) = Ray(detX - 0.5 + (a + 0.5) / sub, detY - 0.5 + (b + 0.5) / sub, px, py, tau, phi, tan, gandolfi); // 261204Cl 変更
                int k = (int)Math.Floor((t - start) / step + 0.5), h = (int)Math.Floor(Ring.AzimuthToChi(azimuth) / (2 * Math.PI) * division + 0.5) % division;
                if (k < 0 || k >= bins) outside += 1.0 / sub / sub;
                else reference[h, k] += 1.0 / sub / sub;
            }
        for (int h = 0; h < division; h++)
            for (int k = 0; k < bins; k++)
                maxDiff = Math.Max(maxDiff, Math.Abs(reference[h, k] - P[h][k]));
        output.WriteLine($"2θ={theta0 / rad:f3}° azimuth={azimuth0 / rad:f3}° outside={outside:f4} sum P={P.Sum(p => p.Sum()):f4} max diff={maxDiff:f5}");
        Assert.True(maxDiff < 0.015, $"最大の差 {maxDiff}");
        Assert.InRange(P.Sum(p => p.Sum()) + outside, 0.985, 1.015);
        if (gandolfi) // 円筒の分母は検出器の面積
            Assert.Equal(px * py * P.Sum(p => p.Sum()), W.Sum(w => w.Sum()), 9);
    }

    /// <summary>切り開きの 2θ の下端より低角の強度は先頭の列に入らず、狭い範囲の計算は広い範囲の計算の同じ列と一致する</summary>
    [Fact]
    public void UnrolledColumnsDoNotDependOnTheRange()
    {
        var rnd = new Random(2);
        var ip = Setup(100.3, 99.8, (dx, dy) => 0);
        Ring.Intensity = [.. Enumerable.Range(0, N * N).Select(_ => rnd.NextDouble())];
        double rad = Math.PI / 180;
        var wide = Ring.GetUnrolledImageArray(ip, 72, 5 * rad, 40 * rad, 0.5 * rad);
        var narrow = Ring.GetUnrolledImageArray(ip, 72, 20 * rad, 25 * rad, 0.5 * rad);
        int ww = wide.Length / 72, nw = narrow.Length / 72;
        Assert.Equal((71, 11), (ww, nw));
        for (int h = 0; h < 72; h++)
            for (int w = 0; w < nw; w++)
                Assert.Equal(wide[h * ww + 30 + w], narrow[h * nw + w], 9);
    }

    /// <summary>切り開きは、渡した条件・静的な条件・IsValid を書き換えず、元の積分モード (角度・d・長さ・放射) と 1D の積分範囲に依らない</summary>
    [Fact]
    public void UnrolledImageIsIndependentOfThe1DSettings()
    {
        var rnd = new Random(3);
        var ip = Setup(100.3, 99.8, (dx, dy) => 0);
        Ring.Intensity = [.. Enumerable.Range(0, N * N).Select(_ => rnd.NextDouble())];
        double rad = Math.PI / 180;
        double[] unroll() => Ring.GetUnrolledImageArray(ip, 72, 5 * rad, 40 * rad, 0.5 * rad, Ring.GetValidPixelsInRegion(true, false, false));
        double[] reference = null;
        foreach (var (mode, concentric) in new[] { (HorizontalAxis.Angle, true), (HorizontalAxis.d, true), (HorizontalAxis.Length, true), (HorizontalAxis.Angle, false) })
        {
            (ip.Mode, ip.ConcentricMode) = (mode, concentric);
            (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (10 * rad, 12 * rad, 0.1 * rad);
            (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (0.2, 0.3, 0.01);
            (ip.StartLength, ip.EndLength, ip.StepLength) = (20, 30, 0.1);
            (ip.RadialRadiusAngle, ip.RadialRadiusAngleRange, ip.RadialSectorAngle) = (20 * rad, rad, 1);
            Ring.SetInsideArea(ip);
            Ring.SetMask(false, false, false);
            var valid = (bool[])Ring.IsValid.Clone();
            var before = Ring.GetProfile(ip).Pt.ToArray();
            var image = unroll();
            reference ??= image;
            Assert.Equal(reference, image);
            Assert.Equal(valid, Ring.IsValid);
            Assert.Same(ip, Ring.IP);
            Assert.Equal((10 * rad, 12 * rad, 0.1 * rad, mode, concentric), (ip.StartAngle, ip.EndAngle, ip.StepAngle, ip.Mode, ip.ConcentricMode));
            Assert.Equal(before, Ring.GetProfile(ip).Pt.ToArray());
        }
        // 領域とスポットの除外は効く
        Ring.IsSpots[100 * N + 160] = true;
        Assert.NotEqual(reference, unroll());
    }

    /// <summary>円筒: 一様な画像の 1D・切り開き・扇形はどれも 1/画素面積 で一定。切り開きの N = 1 は 1D と一致する</summary>
    [Fact]
    public void GandolfiUniformImageIsFlat()
    {
        double rad = Math.PI / 180;
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = FD, GandolfiRadius = FD, Camera = IntegralProperty.CameraEnum.Gandolfi, SrcWidth = 301, SrcHeight = 101,
            CenterX = 100.2, CenterY = 50.1, PixSizeX = 0.5, PixSizeY = 0.4, tau = 3 * rad, phi = -2 * rad, IsFull = true, IsRectangle = true, ConcentricMode = true,
            Mode = HorizontalAxis.Angle, StartAngle = 20 * rad, EndAngle = 45 * rad, StepAngle = 0.5 * rad,
        };
        var img = new double[301 * 101];
        Array.Fill(img, 1);
        SetState(ip, img);
        var p = Ring.GetProfile(ip);
        Assert.All(p.Pt, q => Assert.Equal(5, q.Y, 9)); // 1 / (0.5 * 0.4)
        Assert.All(Ring.GetConcenrticProfilesBySector(ip, 4), s => Assert.All(s.Pt.Where(q => q.Y != 0), q => Assert.Equal(5, q.Y, 9)));
        var rnd = new Random(4);
        Ring.Intensity = [.. img.Select(_ => rnd.NextDouble())];
        p = Ring.GetProfile(ip);
        var unrolled = Ring.GetUnrolledImageArray(ip, 1, ip.StartAngle, ip.EndAngle, ip.StepAngle);
        for (int i = 0; i < p.Pt.Count; i++)
            Assert.Equal(p.Pt[i].Y, unrolled[i], 9);
    }

    /// <summary>0°→360° の扇形は全周 (以前は領域が空になった)。350°→370° は継ぎ目をまたぐ 20° の扇形</summary>
    [Fact]
    public void FullCircleSectorKeepsEveryPixel()
    {
        double rad = Math.PI / 180;
        var ip = Setup(100.3, 99.8, (dx, dy) => 1);
        ip.IsRectangle = false;
        ForEachChiSetting(() =>
        {
            foreach (var (s, e) in new[] { (0.0, 360.0), (-180, 180), (90, 450) })
            {
                (ip.SectorStartAngle, ip.SectorEndAngle) = (s * rad, e * rad);
                Ring.SetInsideArea(ip, true, false, false);
                Assert.DoesNotContain(true, Ring.IsOutsideOfIntegralRegion);
            }
            foreach (var (s, e) in new[] { (350.0, 370.0), (350, 10), (-10, 10) })
            {
                (ip.SectorStartAngle, ip.SectorEndAngle) = (s * rad, e * rad);
                Ring.SetInsideArea(ip, true, false, false);
                double ratio = Ring.IsOutsideOfIntegralRegion.Count(b => !b) / (double)(N * N);
                Assert.InRange(ratio, 0.035, 0.075); // 円なら 20/360 = 0.056。正方形では軸の方向で約 0.044
            }
        });
    }

    /// <summary>球面補正をかけても中心は (0, 0, カメラ長) のまま (以前は 0/0 で NaN)。円周方向のぼかしで中心の画素が 0 にならない</summary>
    [Fact]
    public void TheCenterPixelIsDefined()
    {
        var ip = Setup(100, 100, (dx, dy) => 17);
        ip.SpericalRadiusInverse = 0.01;
        Ring.SetTiltParameter();
        Assert.Equal((0.0, 0.0, FD), Ring.ConvertCoordinateFromDetectorToRealSpace(100, 100));
        Ring.CircumferentialBlur(2 * Math.PI / 180);
        Assert.Equal(17, Ring.Intensity[100 * N + 100], 9);
    }

    /// <summary>円筒: 光軸を含む画素・光軸に近い画素・背面の極・折り返し (画素の中で 2θ が極大になる) の画素も、細分した参照と同じビンに入る。1D の総和も減らない (codex2 の 3 往復目)</summary>
    [Theory]
    [InlineData(0, 0, 100, 100, 1, 1, 0, 4, 2)]
    [InlineData(0.05, 0, 100, 100, 1, 1, 0, 0.6, 0.1)]
    [InlineData(0.05, 0.03, 100, 100, 1, 1, 0, 0.6, 0.1)]
    [InlineData(2.2, 0.4, 100, 100, 1, 1, 0.5, 2, 0.1)]
    [InlineData(314.2092653589793, 0, 100, 100, 1, 1, 179.4, 180, 0.1)] // 背面の極 (円周角 180°)
    [InlineData(209.43951023931953, 0, 100, 300, 4, 0.1, 29.98, 30.01, 0.001)] // 折り返し (円周角 120°)
    public void GandolfiPolePixelsAreKept(double arc, double y, double radius, double fd, double px, double py, double start, double end, double step)
    {
        double rad = Math.PI / 180;
        var ip = OnePixel(arc / px, y / py, px, py, 0, 0, 0, true);
        (ip.GandolfiRadius, ip.FilmDistance) = (radius, fd);
        Ring.Intensity = [1.0];
        int bins = (int)Math.Round((end - start) / step) + 1;
        foreach (int division in new[] { 1, 4 })
        {
            var (P, _) = Kernel(ip, start * rad, step * rad, bins, division);
            var reference = new double[division, bins];
            const int sub = 512;
            for (int b = 0; b < sub; b++)
                for (int a = 0; a < sub; a++)
                {
                    double t = (arc + ((a + 0.5) / sub - 0.5) * px) / radius, v = y + ((b + 0.5) / sub - 0.5) * py;
                    double X = radius * Math.Sin(t), Z = fd + radius * (Math.Cos(t) - 1);
                    int k = (int)Math.Floor((Math.Atan2(Math.Sqrt(X * X + v * v), Z) / rad - start) / step + 0.5);
                    int h = (int)Math.Floor(Ring.AzimuthToChi(Math.Atan2(v, X)) / (2 * Math.PI) * division + 0.5) % division;
                    if (k >= 0 && k < bins) reference[h, k] += 1.0 / sub / sub;
                }
            double sumP = P.Sum(p => p.Sum()), sumR = reference.Cast<double>().Sum();
            output.WriteLine($"N={division}: sum {sumP:f5} reference {sumR:f5}");
            for (int h = 0; h < division; h++)
                for (int k = 0; k < bins; k++)
                    Assert.True(Math.Abs(reference[h, k] - P[h][k]) < 0.035, $"N={division} row {h} bin {k}: {P[h][k]} / {reference[h, k]}");
            Assert.InRange(sumP - sumR, -0.01, 0.01);
        }
    }

    /// <summary>円筒の 1D は、d・長さの横軸が設定されていても 2θ の結果と同じ (低角側のビンが落ちない)</summary>
    [Fact]
    public void GandolfiProfileDoesNotDependOnTheAxisMode()
    {
        var ip = OnePixel(40.13 * Math.PI / 180 * FD / 2, 0, 2, 0.5, 0, 0, 0, true);
        (ip.GandolfiRadius, ip.StartAngle, ip.EndAngle, ip.StepAngle) = (FD, 39 * Math.PI / 180, 42 * Math.PI / 180, 0.1 * Math.PI / 180);
        (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing, ip.StartLength, ip.EndLength, ip.StepLength) = (0.1, 0.2, 0.01, 10, 20, 1);
        Ring.Intensity = [1.0];
        Ring.IsValid = [true];
        PointD[] expected = null;
        foreach (var mode in new[] { HorizontalAxis.Angle, HorizontalAxis.d, HorizontalAxis.Length })
        {
            ip.Mode = mode;
            Ring.IP = ip;
            var p = Ring.GetProfile(ip).Pt.ToArray();
            Assert.Equal(12, p.Count(q => q.Y > 0));
            Assert.Equal(expected ??= p, p);
        }
    }

    /// <summary>偏光補正は、円筒でも散乱方向から求める (平面でも同じ式と一致する)</summary>
    [Fact]
    public void PolarizationUsesTheScatteringDirection()
    {
        foreach (var gandolfi in new[] { false, true })
        {
            var ip = OnePixel(100, 30, 1, 1, 0.1, 0.2, 0, gandolfi);
            Ring.IP = ip;
            Ring.SrcImgSize = new Size(1, 1);
            Ring.Intensity = [1.0];
            Ring.SetTiltParameter();
            var (x, y, z) = Ring.ConvertCoordinateFromDetectorToRealSpace(0, 0);
            double cos2 = z * z / (x * x + y * y + z * z), cosChi2 = x * x / (x * x + y * y);
            foreach (var (index, cosP2) in new[] { (0, cosChi2), (1, 1 - cosChi2) })
                Assert.Equal((1 + cos2) / 2 / (1 - cosP2 * (1 - cos2)), Ring.CorrectPolarization(index)[0], 10);
        }
    }

    /// <summary>座標変換に条件を渡すと、静的な状態を読み書きせずに同じ結果になる</summary>
    [Fact]
    public void CoordinateConversionWithExplicitProperty()
    {
        foreach (var (gandolfi, sph) in new[] { (false, 0.0), (false, 0.002), (true, 0.0) })
        {
            var ip = OnePixel(50, 20, 0.9, 1.1, 0.1, 0.4, 0.02, gandolfi);
            ip.SpericalRadiusInverse = sph;
            Ring.IP = ip;
            Ring.SetTiltParameter();
            var expected = Ring.ConvertCoordinateFromDetectorToRealSpace(3, 4);
            var other = OnePixel(0, 0, 1, 1, -0.3, 0.1);
            Ring.IP = other;
            Ring.SetTiltParameter();
            var before = Ring.ConvertCoordinateFromDetectorToRealSpace(3, 4);
            Assert.Equal(expected, Ring.ConvertCoordinateFromDetectorToRealSpace(3, 4, ip));
            Assert.Same(other, Ring.IP);
            Assert.Equal(before, Ring.ConvertCoordinateFromDetectorToRealSpace(3, 4));
        }
    }

    /// <summary>放射積分: 粗い刻み (扇形 1〜4 個) でも例外にならず、各画素の強度が 1 回ずつ数えられる</summary>
    [Theory]
    [InlineData(360)]
    [InlineData(180)]
    [InlineData(120)]
    [InlineData(90)]
    public void RadialIntegrationWithCoarseSectors(double step)
    {
        foreach (var az in new[] { 1.5, 100, 200, 350 })
        {
            var (sin, cos) = Math.SinCos(az * Math.PI / 180);
            var ip = OnePixel(60 * cos, 60 * sin, 1, 1);
            (ip.ConcentricMode, ip.RadialSectorAngle, ip.RadialRadiusAngle, ip.RadialRadiusAngleRange) = (false, step, Math.Atan(0.6), 0.1);
            Ring.IP = ip;
            Ring.Intensity = [1.0];
            Ring.IsValid = [true];
            Ring.SetTiltParameter();
            var p = Ring.GetProfile(ip);
            Assert.Equal((int)Math.Round(360 / step), p.Pt.Count);
            Assert.Equal(1, p.Pt.Sum(q => q.Y), 6);
        }
    }

    #endregion

    #region 261204Cl 追加: 扇形の積分領域を画素の面積の割合で扱う (細い扇形でプロファイルが全部 0 になった不具合。作者の決定 2026-12-04: 画素を扇形の境界で切る)

    /// <summary>生の方位角 (右から時計回り、°) で [start, start + width] の扇形を、今の χ の設定での開始角度・終了角度にして ip に入れる</summary>
    static void SetSectorByAzimuth(IntegralProperty ip, double startDeg, double widthDeg)
    {
        double rad = Math.PI / 180;
        double startChi = Ring.ChiRotation == Ring.Rotation.Clockwise ? Ring.AzimuthToChi(startDeg * rad) : Ring.AzimuthToChi((startDeg + widthDeg) * rad);
        (ip.IsRectangle, ip.SectorStartAngle, ip.SectorEndAngle) = (false, startChi, startChi + widthDeg * rad);
    }

    /// <summary>独立の写像: 検出器の点 (中心からの画素数 u, v) → 散乱方向 (2θ, 方位角)。X 右、Y 下、Z 光軸 (球面補正は無し。PixelIsDistributedAsTheSubsampledReference から移した)</summary>
    static (double Theta, double Azimuth) Ray(double u, double v, double px, double py, double tau, double phi, double tan, bool gandolfi)
    {
        double X = u * px + v * py * tan, Y = v * py, Z = 0;
        if (gandolfi)
        {
            (X, Z) = (Math.Sin(u * px / 80) * 80, (Math.Cos(u * px / 80) - 1) * 80);
            (X, Z) = (X * Math.Cos(tau) - Z * Math.Sin(tau), X * Math.Sin(tau) + Z * Math.Cos(tau));
            (Y, Z) = (Y * Math.Cos(phi) - Z * Math.Sin(phi), Y * Math.Sin(phi) + Z * Math.Cos(phi));
        }
        else
        {
            (X, Y) = (X * Math.Cos(phi) + Y * Math.Sin(phi), -X * Math.Sin(phi) + Y * Math.Cos(phi));
            (Y, Z) = (Y * Math.Cos(tau), Y * Math.Sin(tau));
            (X, Y) = (X * Math.Cos(phi) - Y * Math.Sin(phi), X * Math.Sin(phi) + Y * Math.Cos(phi));
        }
        Z += FD;
        return (Math.Atan2(Math.Sqrt(X * X + Y * Y), Z), Math.Atan2(Y, X));
    }

    /// <summary>一様な画像では、0.01° の細い扇形でも領域に画素が入り、プロファイルのどのビンも全周のプロファイルとほぼ同じ値になる (以前は画素の中心で決めていたので、
    /// 画素の並びに揃った向きでは画素が 1 つも入らず全部 0、他の向きでも多くのビンが 0 だった)。2θ・d・Length・円筒のどれも同じ。
    /// 平面の 2θ・d は分母が投影した面積なので、一様な画像でも値は 5 でなく 2θ とともに増える (約 1/cos³2θ)。細い扇形はビンごとに 1〜2 個の画素の平均なので、
    /// 全周 (多数の画素の平均) とは画素の中の 2θ の幅の分だけ違う (2θ = 40° で 1 % ほど)。円筒は分母が検出器の面積なので、ちょうど 5 になる。
    /// 両端のビンは比べない: 2θ の範囲は画素の中心で選ぶ (既存の仕組み) ので、中心が範囲の外にある画素は扇形の幅によらず入らず、細い扇形では端のビンが空になりうる</summary>
    [Theory]
    [InlineData(100.3, 99.8)]
    [InlineData(100.0, 100.0)]
    [InlineData(100.5, 100.5)]
    public void NarrowSectorsAreNotEmpty(double cx, double cy)
    {
        double rad = Math.PI / 180;
        var ip = Setup(cx, cy, (dx, dy) => 5);
        var modes = new[] { "angle", "d", "length", "gandolfi" };
        void setMode(string mode)
        {
            (ip.Camera, ip.GandolfiRadius) = mode == "gandolfi" ? (IntegralProperty.CameraEnum.Gandolfi, FD) : (IntegralProperty.CameraEnum.FlatPanel, 0);
            (ip.Mode, ip.StartAngle, ip.EndAngle, ip.StepAngle) = (mode == "d" ? HorizontalAxis.d : mode == "length" ? HorizontalAxis.Length : HorizontalAxis.Angle, 5 * rad, 40 * rad, 0.25 * rad);
            (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (0.15, 1.0, 0.005); // 2θ では約 5.7°〜38.9°
            (ip.StartLength, ip.EndLength, ip.StepLength) = (10, 80, 0.5); // 2θ では約 5.7°〜38.7°
        }
        var full = modes.ToDictionary(m => m, m =>
        {
            setMode(m);
            ip.IsRectangle = true;
            Ring.SetInsideArea(ip);
            Ring.SetMask(false, false, false);
            return Ring.GetProfile(ip);
        });
        double worst = 0;
        ForEachChiSetting(() =>
        {
            foreach (var (s, w) in new[] { (0.0, 0.01), (45, 0.01), (90, 0.01), (13.7, 0.01), (359.995, 0.01), (200, 0.05), (10, 359.99) })
                foreach (var mode in modes)
                {
                    setMode(mode);
                    (ip.IsRectangle, ip.SectorStartAngle, ip.SectorEndAngle) = (false, s * rad, (s + w) * rad);
                    Ring.SetInsideArea(ip);
                    Ring.SetMask(false, false, false);
                    int inside = Ring.IsOutsideOfIntegralRegion.Count(b => !b);
                    Assert.True(inside > 50, $"{Ring.ChiRotation} {Ring.ChiDirection} χ={s}+{w}: 領域の画素 {inside}");
                    var p = Ring.GetProfile(ip);
                    Assert.Equal(full[mode].Pt.Count, p.Pt.Count);
                    // ビンの中心の 2θ (°)。X は 2θ (°)、d (Å)、Length (mm)
                    var angles = p.Pt.Select(q => mode == "d" ? 2 * Math.Asin(Lambda / 2 / (q.X / 10)) / rad : mode == "length" ? Math.Atan(q.X / FD) / rad : q.X).ToArray();
                    double lo = angles.Min() + 0.7, hi = angles.Max() - 0.7; // 画素の 2θ の幅 (0.6° 以下) より内側
                    int compared = 0;
                    for (int k = 0; k < p.Pt.Count; k++)
                    {
                        if (angles[k] < lo || angles[k] > hi) continue;
                        compared++;
                        double y = p.Pt[k].Y, yFull = full[mode].Pt[k].Y;
                        worst = Math.Max(worst, Math.Abs(y / yFull - 1));
                        Assert.True(Math.Abs(y / yFull - 1) < 0.03, $"{mode} {Ring.ChiRotation} {Ring.ChiDirection} χ={s}+{w}: 2θ={angles[k]:f3}° の値 {y} (全周 {yFull})");
                        if (mode == "gandolfi")
                            Assert.True(Math.Abs(y - 5) < 1e-9, $"{mode} {Ring.ChiRotation} {Ring.ChiDirection} χ={s}+{w}: 2θ={angles[k]:f3}° の値 {y} が 5 でない");
                    }
                    Assert.True(compared > 100, $"{mode}: 比べたビン {compared}");
                }
        });
        output.WriteLine($"全周との比の最大のずれ {worst:g3}");
    }

    /// <summary>扇形の境界がかかる画素の配分を、画素を細かく分けて 1 点ずつ判定した独立の参照と比べる (画素の中に収まる細い扇形、片側の境界、
    /// 幅が π を超える扇形の継ぎ目の細い隙間、光軸を含む画素、円筒、背面)。χ の設定によらず同じ値になる。
    /// 光軸から画素 1.5 個以内の画素は、扇形に入る割合 (ビンの合計) だけを比べる: 2θ の境界を直線で近似する既存の核は、扇形が無くてもビンごとの配分が
    /// 参照と 0.06〜0.18 ずれる (2θ の等高線が画素の中で大きく曲がるため)。扇形の境界は投影した面でも直線なので、扇形で切った割合は近くでも正確</summary>
    [Theory]
    [InlineData(25, 45.5, 1, 1, 0, 0, 0, false, -0.3, 0.5)]
    [InlineData(25, 45.5, 1, 1, 0, 0, 0, false, -0.005, 0.01)]
    [InlineData(25, 120, 3, 1, 17, -23, 0, false, -0.4, 90)]
    [InlineData(25, 120, 3, 1, 17, -23, 0, false, 0.3, 359.5)]
    [InlineData(40, 250, 1, 3, -17, 23, 5, false, -1, 1.5)]
    [InlineData(40, 0, 1, 1, 0, 0, 0, false, -0.2, 0.01)]
    [InlineData(0.3, 30, 1, 1, 0, 0, 0, false, 20, 100)]
    [InlineData(0.3, 30, 1, 1, 0, 0, 0, false, 20, 250)]
    [InlineData(0.6, 200, 1, 1, 5, 10, 0, false, -40, 30)]
    [InlineData(60, 30, 2, 0.5, 17, -23, 0, true, -0.3, 0.4)]
    [InlineData(60, 200, 0.5, 2, -17, 23, 0, true, 0.1, 300)]
    [InlineData(190, 358, 1, 1, -17, 23, 0, true, -0.2, 0.3)]
    public void SectorBoundaryPixelIsDistributedAsTheSubsampledReference(double mm, double az, double px, double py, double tauDeg, double phiDeg, double ksiDeg, bool gandolfi, double offsetDeg, double widthDeg)
    {
        double rad = Math.PI / 180, tau = tauDeg * rad, phi = phiDeg * rad, tan = Math.Tan(ksiDeg * rad);
        var (sin, cos) = Math.SinCos(az * rad);
        double detY = mm * sin / py, detX = (mm * cos - mm * sin * tan) / px;
        var ip = OnePixel(detX, detY, px, py, tau, phi, ksiDeg * rad, gandolfi);
        Ring.Intensity = [1.0];
        var (theta0, azimuth0) = Ray(detX, detY, px, py, tau, phi, tan, gandolfi);
        double start = azimuth0 / rad + offsetDeg; // 扇形の開始 (生の方位角、°)
        const int bins = 4, sub = 800;
        double step = 0.4 * Math.Min(px, py) / FD, binStart = theta0 - 1.5 * step;
        var reference = new double[bins];
        double insideAll = 0;
        for (int a = 0; a < sub; a++)
            for (int b = 0; b < sub; b++)
            {
                var (t, azimuth) = Ray(detX - 0.5 + (a + 0.5) / sub, detY - 0.5 + (b + 0.5) / sub, px, py, tau, phi, tan, gandolfi);
                var rel = (azimuth / rad - start) % 360;
                if (rel < 0) rel += 360;
                if (!(rel < widthDeg)) continue;
                insideAll += 1.0 / sub / sub;
                int k = (int)Math.Floor((t - binStart) / step + 0.5);
                if (k >= 0 && k < bins) reference[k] += 1.0 / sub / sub;
            }
        bool nearAxis = mm < 1.5 * Math.Max(px, py);
        double[] first = null;
        ForEachChiSetting(() =>
        {
            SetSectorByAzimuth(ip, start, widthDeg);
            var (P, W) = Kernel(ip, binStart, step, bins, 1);
            double maxDiff = Enumerable.Range(0, bins).Max(k => Math.Abs(P[0][k] - reference[k]));
            double sumP = P[0].Sum(), sumRef = reference.Sum();
            output.WriteLine($"{Ring.ChiRotation} {Ring.ChiDirection}: 2θ={theta0 / rad:f3}° az={azimuth0 / rad:f3}° inside={insideAll:f5} sum P={sumP:f5} ref={sumRef:f5} max diff={maxDiff:g3}");
            if (nearAxis)
                Assert.True(Math.Abs(sumP - sumRef) < 5e-4 && Math.Abs(sumRef - insideAll) < 1e-9, $"合計 {sumP} と参照 {sumRef} (扇形に入る割合 {insideAll})");
            else
            {
                Assert.True(maxDiff < 0.015 * Math.Max(insideAll, 0.002) + 2e-4, $"最大の差 {maxDiff} (扇形に入る割合 {insideAll})");
                Assert.True(Math.Abs(sumP - sumRef) < 0.02 * sumRef + 1e-4, $"合計 {sumP} と参照 {sumRef}");
            }
            if (first == null) first = P[0];
            else
                for (int k = 0; k < bins; k++)
                    Assert.Equal(first[k], P[0][k], 9); // χ の設定によらず同じ扇形
        });
    }

    /// <summary>円を任意の扇形 (0.01° の細いもの、継ぎ目をまたぐもの、π を超えるものを含む) に分けて積分すると、2θ ごとの強度と分母の合計は分けないときと同じ
    /// (境界にかかる画素は、隣り合う扇形にちょうど分けられる)。光軸の近くの画素も含む</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SectorsPartitionTheCircle(bool gandolfi)
    {
        const int n = 41, bins = 60;
        var rnd = new Random(7);
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = FD, GandolfiRadius = 80, Camera = gandolfi ? IntegralProperty.CameraEnum.Gandolfi : IntegralProperty.CameraEnum.FlatPanel,
            SrcWidth = n, SrcHeight = n, CenterX = 20.3, CenterY = 19.8, PixSizeX = 1, PixSizeY = 1.1, tau = 0.1, phi = 0.4, ksi = 0.02,
            IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Angle,
        };
        Ring.Intensity = [.. Enumerable.Range(0, n * n).Select(_ => rnd.NextDouble())];
        var full = Kernel(ip, 0, 0.005, bins, 1);
        ForEachChiSetting(() =>
        {
            foreach (var cuts in new[] { new[] { 0.0, 0.01, 123.4 }, new[] { 10.0, 200.0, 200.01 }, new[] { 45.0, 45.01, 45.02 }, new[] { 359.995, 90, 180 } })
            {
                var (sumP, sumW) = (new double[bins], new double[bins]);
                for (int c = 0; c < cuts.Length; c++)
                {
                    double from = cuts[c], to = cuts[(c + 1) % cuts.Length], width = ((to - from) % 360 + 360) % 360;
                    SetSectorByAzimuth(ip, from, width);
                    var (P, W) = Kernel(ip, 0, 0.005, bins, 1);
                    for (int k = 0; k < bins; k++) { sumP[k] += P[0][k]; sumW[k] += W[0][k]; }
                }
                for (int k = 0; k < bins; k++)
                {
                    Assert.True(Math.Abs(sumP[k] - full.P[0][k]) < 1e-9 * (1 + full.P[0][k]), $"{Ring.ChiRotation} {Ring.ChiDirection} [{string.Join(",", cuts)}] bin {k}: P {sumP[k]} ≠ {full.P[0][k]}");
                    Assert.True(Math.Abs(sumW[k] - full.W[0][k]) < 1e-9 * (1 + full.W[0][k]), $"{Ring.ChiRotation} {Ring.ChiDirection} [{string.Join(",", cuts)}] bin {k}: W {sumW[k]} ≠ {full.W[0][k]}");
                }
            }
        });
    }

    /// <summary>扇形の領域 (SetInsideArea) には、積分で強度が入る画素がすべて含まれる (境界にかかる画素を落とさない)。
    /// 領域の外の画素だけを有効にして積分すると、どの核でもプロファイルが 0 になることで確かめる: 2θ (新しい核)・長さ (古い核)・放射 (χ) と円筒、
    /// 平面は傾き・ξ に加えて球面補正もかける (長さ・放射の核は、扇形に入る割合を自分の画素の形ではなく領域と同じ形で求める。違う形で求めると、
    /// 傾きと球面補正があるときに方位が領域とずれ、領域の外に強度が出たり、領域の画素の割合が 0 になったりする)</summary>
    [Fact]
    public void RegionContainsEveryContributingPixel()
    {
        const int n = 41;
        foreach (var (gandolfi, spherical) in new[] { (false, 0.0), (false, 0.004), (true, 0.0) })
        {
            var ip = new IntegralProperty
            {
                WaveLength = Lambda, FilmDistance = FD, GandolfiRadius = 80, Camera = gandolfi ? IntegralProperty.CameraEnum.Gandolfi : IntegralProperty.CameraEnum.FlatPanel,
                SrcWidth = n, SrcHeight = n, CenterX = 20.3, CenterY = 19.8, PixSizeX = 1, PixSizeY = 1.1, tau = 0.1, phi = 0.4, ksi = 0.02, SpericalRadiusInverse = spherical,
                IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Angle, StartAngle = 0, EndAngle = 0.295, StepAngle = 0.005,
                StartLength = 0, EndLength = 35, StepLength = 0.5, RadialRadiusAngle = Math.Atan(0.15), RadialRadiusAngleRange = 0.1, RadialSectorAngle = 1,
            };
            SetState(ip, [.. Enumerable.Repeat(1.0, n * n)]);
            foreach (var (s, w) in new[] { (30.0, 0.01), (0, 0.01), (100, 40), (200, 300), (359.995, 0.01) })
            {
                Ring.IP = ip;
                (ip.Mode, ip.ConcentricMode) = (HorizontalAxis.Angle, true);
                SetSectorByAzimuth(ip, s, w);
                Ring.SetInsideArea(ip, true, false, false);
                Assert.Contains(false, Ring.IsOutsideOfIntegralRegion);
                foreach (var (mode, concentric) in gandolfi ? new[] { (HorizontalAxis.Angle, true) } : new[] { (HorizontalAxis.Angle, true), (HorizontalAxis.Length, true), (HorizontalAxis.Angle, false) })
                {
                    (ip.Mode, ip.ConcentricMode) = (mode, concentric);
                    Ring.IsValid = [.. Ring.IsOutsideOfIntegralRegion]; // 領域の外の画素だけ
                    var outside = Ring.GetProfile(ip);
                    Assert.All(outside.Pt, q => Assert.True(q.Y == 0, $"gandolfi={gandolfi} 球面補正 {spherical} {mode} concentric={concentric} 扇形 {s}+{w}: X={q.X} に領域の外から {q.Y}"));
                    Ring.IsValid = [.. Ring.IsOutsideOfIntegralRegion.Select(b => !b)]; // 領域の画素だけ (強度は入る)
                    Assert.True(Ring.GetProfile(ip).Pt.Sum(q => q.Y) > 0, $"gandolfi={gandolfi} 球面補正 {spherical} {mode} concentric={concentric} 扇形 {s}+{w}: プロファイルが 0");
                }
            }
        }
    }

    /// <summary>放射積分 (χ のプロファイル): 扇形の外の χ のビンには強度が入らず、扇形で円を分けた合計は分けないときと同じ</summary>
    [Fact]
    public void RadialProfileStaysInsideTheSector()
    {
        double rad = Math.PI / 180;
        var ip = Setup(100.3, 99.8, (dx, dy) => 5 + 0.01 * dx);
        (ip.ConcentricMode, ip.Mode, ip.RadialRadiusAngle, ip.RadialRadiusAngleRange, ip.RadialSectorAngle) = (false, HorizontalAxis.Angle, Math.Atan(0.5), 2 * rad, 1);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var full = Ring.GetProfile(ip).Pt.Select(q => q.Y).ToArray();
        // 扇形 [13.7°, 14.2°] は χ のビン 14 (13.5°〜14.5°) だけに入る (以前は境界の画素が隣のビンにもはみ出した)
        SetSectorByAzimuth(ip, 13.7, 0.5);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var one = Ring.GetProfile(ip);
        Assert.True(one.Pt.Single(q => Math.Abs(q.X - 14) < 1e-9).Y > 0);
        Assert.All(one.Pt.Where(q => Math.Abs(q.X - 14) > 1e-9), q => Assert.Equal(0, q.Y));
        // 円を分けた合計
        var sum = new double[full.Length];
        foreach (var (s, w) in new[] { (0.0, 0.01), (0.01, 123.39), (123.4, 236.6) })
        {
            SetSectorByAzimuth(ip, s, w);
            Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
            var p = Ring.GetProfile(ip).Pt.Select(q => q.Y).ToArray();
            for (int k = 0; k < sum.Length; k++) sum[k] += p[k];
        }
        for (int k = 0; k < sum.Length; k++)
            Assert.Equal(full[k], sum[k], 6);
    }

    /// <summary>開始 = 終了の扇形は空 (領域に画素が無い)。終了 &lt; 開始は 360° を足す (以前と同じ)。
    /// 終了 = 開始 − 360° も幅はちょうど 0 (画面と同じく 度 * π / 180 で作った角度。丸めで 2π の近くや 0 のすぐ上になっても、どちらかに揺れない)。
    /// 幅 0 の扇形 (RegionSector) のまま全画素を有効にしても、どの核 (2θ・d・長さ・放射・円筒) のプロファイルも 0 (扇形を外せば 0 でない)</summary>
    [Fact]
    public void ZeroWidthSectorIsEmptyAndReversedSectorWraps()
    {
        double rad = Math.PI / 180;
        var ip = Setup(100.3, 99.8, (dx, dy) => 1);
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (5 * rad, 40 * rad, 0.25 * rad); // Setup は 2θ の範囲が 0 のままで、全画素が範囲の外になる
        (ip.IsRectangle, ip.SectorStartAngle, ip.SectorEndAngle) = (false, 30 * rad, 30 * rad);
        Ring.SetInsideArea(ip, true, false, false);
        Assert.DoesNotContain(false, Ring.IsOutsideOfIntegralRegion);
        var r = Ring.GetSectorRegion(ip);
        Assert.True(r.Active);
        Assert.Equal(0, r.Width);
        (ip.SectorStartAngle, ip.SectorEndAngle) = (30 * rad, 10 * rad);
        Assert.Equal(340 * rad, Ring.GetSectorRegion(ip).Width, 12);
        //(ip.SectorStartAngle, ip.SectorEndAngle) = (370 * rad, 10 * rad); // 261204Cl 変更前 (2 行。12 桁の比較で、丸めの残りを見逃していた)
        //Assert.Equal(0, Ring.GetSectorRegion(ip).Width, 12);
        // 261204Cl 変更: 幅がちょうど 0 で、領域が空であること
        foreach (var (s, e) in new[] { (370.0, 10.0), (360.5, 0.5), (360.02, 0.02), (0.01, -359.99), (719.99, 359.99) })
        {
            (ip.SectorStartAngle, ip.SectorEndAngle) = (s * Math.PI / 180.0, e * Math.PI / 180.0);
            Assert.Equal(0.0, Ring.GetSectorRegion(ip).Width);
            Ring.SetInsideArea(ip, true, false, false);
            Assert.DoesNotContain(false, Ring.IsOutsideOfIntegralRegion);
        }
        // 幅 0 の扇形で切る核: 領域を無視して全画素を有効にしても、プロファイルは 0。扇形を外すと 0 でない (範囲と条件は正しく、0 は扇形による)
        (ip.SectorStartAngle, ip.SectorEndAngle) = (360.02 * Math.PI / 180.0, 0.02 * Math.PI / 180.0);
        foreach (var (mode, concentric, gandolfi) in new[] { (HorizontalAxis.Angle, true, false), (HorizontalAxis.d, true, false), (HorizontalAxis.Length, true, false), (HorizontalAxis.Angle, false, false), (HorizontalAxis.Angle, true, true) })
        {
            Ring.IP = ip;
            (ip.Camera, ip.GandolfiRadius) = gandolfi ? (IntegralProperty.CameraEnum.Gandolfi, FD) : (IntegralProperty.CameraEnum.FlatPanel, 0);
            (ip.Mode, ip.ConcentricMode) = (mode, concentric);
            (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (0.15, 1.0, 0.005);
            (ip.StartLength, ip.EndLength, ip.StepLength) = (10, 80, 0.5);
            (ip.RadialRadiusAngle, ip.RadialRadiusAngleRange, ip.RadialSectorAngle) = (Math.Atan(0.5), 2 * rad, 1);
            Ring.SetInsideArea(ip); // 検出器の形を変えたので、領域 (と領域を作った幾何) を作り直す
            Assert.True(Ring.RegionSector.Active && Ring.RegionSector.Width == 0);
            Array.Fill(Ring.IsValid, true);
            var p = Ring.GetProfile(ip);
            Assert.True(p.Pt.Count > 10, $"{mode} concentric={concentric} gandolfi={gandolfi}: 点 {p.Pt.Count}");
            Assert.All(p.Pt, q => Assert.True(q.Y == 0, $"{mode} concentric={concentric} gandolfi={gandolfi}: X={q.X} に {q.Y}"));
            var sector = Ring.RegionSector;
            Ring.RegionSector = default;
            Assert.True(Ring.GetProfile(ip).Pt.Sum(q => q.Y) > 0, $"{mode} concentric={concentric} gandolfi={gandolfi}: 扇形を外しても 0");
            Ring.RegionSector = sector;
        }
    }

    #region 261204Cl 追加: 積分の核が切る扇形を、領域を作ったときの扇形 (Ring.RegionSector) にした (codex2・ワークフローの査読の所見)

    /// <summary>積分の核は、領域を作ったときの扇形 (Ring.RegionSector) で画素を切り、渡した IntegralProperty の扇形の欄は読まない。
    /// Find Parameter は、扇形の欄が既定値 (開始 = 終了 = 0) のままの自分の IntegralProperty で積分するので、それでも主画面の扇形と同じプロファイルになること
    /// (渡された条件の扇形で切ると、幅 0 の扇形として全部 0 になった)。2θ・d・長さ・放射・円筒</summary>
    [Fact]
    public void ProfileUsesTheSectorOfTheRegion()
    {
        double rad = Math.PI / 180;
        var ip = Setup(100.3, 99.8, (dx, dy) => 5 + 0.01 * dx);
        foreach (var (mode, concentric, gandolfi) in new[] { (HorizontalAxis.Angle, true, false), (HorizontalAxis.d, true, false), (HorizontalAxis.Length, true, false), (HorizontalAxis.Angle, false, false), (HorizontalAxis.Angle, true, true) })
        {
            Ring.IP = ip;
            (ip.Camera, ip.GandolfiRadius) = gandolfi ? (IntegralProperty.CameraEnum.Gandolfi, FD) : (IntegralProperty.CameraEnum.FlatPanel, 0);
            (ip.Mode, ip.ConcentricMode) = (mode, concentric);
            (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (5 * rad, 40 * rad, 0.25 * rad);
            (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (0.15, 1.0, 0.005);
            (ip.StartLength, ip.EndLength, ip.StepLength) = (10, 80, 0.5);
            (ip.RadialRadiusAngle, ip.RadialRadiusAngleRange, ip.RadialSectorAngle) = (Math.Atan(0.5), 2 * rad, 1);
            SetSectorByAzimuth(ip, 13.7, 0.5);
            Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
            var expected = Ring.GetProfile(ip).Pt.ToArray();
            Assert.True(expected.Sum(q => q.Y) > 0, $"{mode} concentric={concentric} gandolfi={gandolfi}: プロファイルが 0");
            var findParameter = ip.Clone(); // Find Parameter の条件: 幾何と横軸は同じで、扇形の欄は既定値
            (findParameter.SectorStartAngle, findParameter.SectorEndAngle) = (0, 0);
            Assert.Equal(expected, Ring.GetProfile(findParameter).Pt.ToArray());
        }
    }

    /// <summary>長さ (Length) の核 (GetProfileThreadWithTiltCorrection。境界の画素には扇形に入る面積の割合を掛ける) でも、円を扇形に分けた強度と分母の合計は、
    /// 分けないときと同じ (傾き・ξ・球面補正あり。0.01° の細い扇形、継ぎ目をまたぐ扇形、π を超える扇形を含む)</summary>
    [Fact]
    public void LengthKernelSectorsPartitionTheCircle()
    {
        const int n = 41;
        var rnd = new Random(8);
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = FD, Camera = IntegralProperty.CameraEnum.FlatPanel, SrcWidth = n, SrcHeight = n, CenterX = 20.3, CenterY = 19.8,
            PixSizeX = 1, PixSizeY = 1.1, tau = 0.1, phi = 0.4, ksi = 0.02, SpericalRadiusInverse = 0.004,
            IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Length, StartLength = 0, EndLength = 35, StepLength = 0.5,
        };
        SetState(ip, [.. Enumerable.Range(0, n * n).Select(_ => rnd.NextDouble())]);
        Ring.GetProfile(ip); // ビンの境界 (R2) と、交点を求める位置 (全画素が有効) を作る
        (double[] P, double[] W) kernel()
        {
            var (p, w) = (new double[Ring.R2.Length], new double[Ring.R2.Length]);
            Ring.GetProfileThreadWithTiltCorrection(0, n, 0, n, ref p, ref w);
            return (p, w);
        }
        var full = kernel();
        Assert.True(full.P.Sum() > 0);
        ForEachChiSetting(() =>
        {
            foreach (var cuts in new[] { new[] { 0.0, 0.01, 123.4 }, new[] { 10.0, 200.0, 200.01 }, new[] { 45.0, 45.01, 45.02 }, new[] { 359.995, 90, 180 } })
            {
                var (sumP, sumW) = (new double[full.P.Length], new double[full.P.Length]);
                for (int c = 0; c < cuts.Length; c++)
                {
                    double from = cuts[c], to = cuts[(c + 1) % cuts.Length], width = ((to - from) % 360 + 360) % 360;
                    SetSectorByAzimuth(ip, from, width);
                    Ring.RegionSector = Ring.GetSectorRegion(ip);
                    var (P, W) = kernel();
                    for (int k = 0; k < P.Length; k++) { sumP[k] += P[k]; sumW[k] += W[k]; }
                }
                for (int k = 0; k < sumP.Length; k++)
                {
                    Assert.True(Math.Abs(sumP[k] - full.P[k]) < 1e-9 * (1 + full.P[k]), $"{Ring.ChiRotation} {Ring.ChiDirection} [{string.Join(",", cuts)}] bin {k}: P {sumP[k]} ≠ {full.P[k]}");
                    Assert.True(Math.Abs(sumW[k] - full.W[k]) < 1e-9 * (1 + full.W[k]), $"{Ring.ChiRotation} {Ring.ChiDirection} [{string.Join(",", cuts)}] bin {k}: W {sumW[k]} ≠ {full.W[k]}");
                }
            }
        });
    }

    /// <summary>傾きと球面補正があっても、0.01° の細い扇形のプロファイルは空にならない (2θ・d・長さは、内側のビンがすべて正)。
    /// 放射 (χ のビン 5°) は、細い扇形の強度の合計が、全周のプロファイルの同じビンの値の (扇形の幅 / ビンの幅) 倍になる (一様な画像。5 % 以内:
    /// 放射の 2θ の範囲の両端の画素は中心で選ぶ (既存の仕組み) ので、細い扇形では端の画素 1 個の有無で ±3 % ほど揺れる。傾き・球面補正の無いときも同じ)。
    /// 長さ・放射の核が扇形に入る割合を、自分の画素の形 (球面補正を半径の向きにだけ掛けた交点、補正をしない投影) でなく、領域と同じ形 (球面補正をした四隅) で
    /// 求めるのは、自分の形では方位が領域と最大で画素 1 個ほどずれ、割合が 0 になる画素が多く出るため (開発中の版で、傾き 8° と球面補正 0.004/mm のとき、
    /// 長さの内側のビンの 6 割が 0、放射の合計が 0〜4 割になった)</summary>
    [Theory]
    [InlineData(8, 0.004)]
    [InlineData(8, 0)]
    [InlineData(0, 0.004)]
    public void NarrowSectorsWithTiltAndSphericalCorrectionAreNotEmpty(double tauDeg, double spherical)
    {
        double rad = Math.PI / 180;
        var ip = Setup(100.3, 99.8, (dx, dy) => 5);
        (ip.tau, ip.phi, ip.ksi, ip.SpericalRadiusInverse) = (tauDeg * rad, 30 * rad, 0.5 * rad, spherical);
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (5 * rad, 33 * rad, 0.25 * rad);
        (ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (0.18, 1.0, 0.005); // 2θ では約 5.7°〜32.1°
        (ip.StartLength, ip.EndLength, ip.StepLength) = (10, 60, 0.5);
        (ip.RadialRadiusAngle, ip.RadialRadiusAngleRange, ip.RadialSectorAngle) = (Math.Atan(0.5), 2 * rad, 5);
        // 放射の全周のプロファイル (χ のビンごとの強度の合計)
        (ip.Mode, ip.ConcentricMode, ip.IsRectangle) = (HorizontalAxis.Angle, false, true);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var radialFull = Ring.GetProfile(ip).Pt.ToArray();
        var failures = new System.Collections.Generic.List<string>(); // どの横軸で落ちたかを、まとめて示す
        foreach (var s in new[] { 0.0, 45, 90, 13.7, 200, 359.995 })
            foreach (var (mode, concentric) in new[] { (HorizontalAxis.Angle, true), (HorizontalAxis.d, true), (HorizontalAxis.Length, true), (HorizontalAxis.Angle, false) })
            {
                Ring.IP = ip;
                (ip.Mode, ip.ConcentricMode) = (mode, concentric);
                SetSectorByAzimuth(ip, s, 0.01);
                Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
                var p = Ring.GetProfile(ip);
                if (!concentric)
                {
                    // 扇形 [s, s + 0.01°] は、χ のビン round((s + 0.005) / 5) (中心 ±2.5°) の中にある
                    double expected = radialFull[(int)Math.Round((s + 0.005) / 5) % radialFull.Length].Y * 0.01 / 5, total = p.Pt.Sum(q => q.Y);
                    output.WriteLine($"放射 χ={s}: 合計 {total:g5} / 全周のビンから {expected:g5} = {total / expected:f4}");
                    if (!(Math.Abs(total / expected - 1) < 0.05))
                        failures.Add($"放射 χ={s}: 細い扇形の合計 {total} が、全周のビンの値の幅の比の倍 {expected} と合わない");
                    continue;
                }
                // ビンの中心の 2θ (°)。X は 2θ (°)、d (Å)、Length (mm)。両端から画素 1 個分 (0.8°) より内側のビンを見る
                var angles = p.Pt.Select(q => mode == HorizontalAxis.d ? 2 * Math.Asin(Lambda / 2 / (q.X / 10)) / rad : mode == HorizontalAxis.Length ? Math.Atan(q.X / FD) / rad : q.X).ToArray();
                double lo = angles.Min() + 0.8, hi = angles.Max() - 0.8;
                int compared = 0, zero = 0;
                for (int k = 0; k < p.Pt.Count; k++)
                    if (angles[k] >= lo && angles[k] <= hi)
                    {
                        compared++;
                        if (!(p.Pt[k].Y > 0)) zero++;
                    }
                if (zero > 0 || compared <= 50)
                    failures.Add($"{mode} χ={s}: 内側のビン {compared} 個のうち {zero} 個が 0");
            }
        Assert.True(failures.Count == 0, string.Join("\n", failures));
    }

    /// <summary>d 値モードで、ビンが画素の 2θ の幅より細いとき (大きい d)、画素の強度が、画素を細かく分けた参照と同じ d のビンに配られる
    /// (以前は画素の中心の 2θ のビンから切り始めたので、それより低角の部分が開始のビンにまとめて入っていた。細い扇形では、低角側のビンが空になった)</summary>
    [Theory]
    [InlineData(25, 45.5, 1, 1, 0, 0, 0)]
    [InlineData(12, 200, 1, 1.2, 10, -30, 3)]
    [InlineData(40, 300, 0.5, 0.5, -5, 60, 0)]
    public void DspacingPixelIsDistributedAsTheSubsampledReference(double mm, double az, double px, double py, double tauDeg, double phiDeg, double ksiDeg)
    {
        double rad = Math.PI / 180, tau = tauDeg * rad, phi = phiDeg * rad, tan = Math.Tan(ksiDeg * rad);
        var (sin, cos) = Math.SinCos(az * rad);
        double detY = mm * sin / py, detX = (mm * cos - mm * sin * tan) / px;
        var ip = OnePixel(detX, detY, px, py, tau, phi, ksiDeg * rad);
        Ring.Intensity = [1.0];
        var (theta0, _) = Ray(detX, detY, px, py, tau, phi, tan, false);
        double d0 = Lambda / 2 / Math.Sin(theta0 / 2);
        // ビンの幅は、画素の 2θ の幅の約 1/6 (|dd/d2θ| = d / tanθ / 2)
        const int bins = 81, sub = 800;
        double step = d0 / Math.Tan(theta0 / 2) / 2 * Math.Min(px, py) / FD / 6, startD = d0 - 40 * step;
        (ip.Mode, ip.StartDspacing, ip.EndDspacing, ip.StepDspacing) = (HorizontalAxis.d, startD, startD + (bins - 1) * step, step);
        Ring.IP = ip;
        Ring.SetTiltParameter();
        // GetProfile と同じ境界: R2[m] は 2θ のビン m の上側の境界、2θ のビン m は d のビン bins − 1 − m
        Ring.R2 = new double[bins];
        for (int i = 0; i < bins; i++)
            Ring.R2[bins - 1 - i] = 2 * Math.Asin(Lambda / 2 / (startD + (i - 0.5) * step));
        var (P, _) = Ring.GetProfileThreadWithTiltCorrectionNew(0, 1, 0, 1, 1, [true]);
        var reference = new double[bins];
        double outside = 0;
        for (int a = 0; a < sub; a++)
            for (int b = 0; b < sub; b++)
            {
                var (t, _) = Ray(detX - 0.5 + (a + 0.5) / sub, detY - 0.5 + (b + 0.5) / sub, px, py, tau, phi, tan, false);
                int i = (int)Math.Floor((Lambda / 2 / Math.Sin(t / 2) - startD) / step + 0.5);
                if (i < 0 || i >= bins) outside += 1.0 / sub / sub;
                else reference[bins - 1 - i] += 1.0 / sub / sub;
            }
        double maxDiff = Enumerable.Range(0, bins).Max(m => Math.Abs(P[0][m] - reference[m]));
        int spanned = reference.Count(v => v > 0);
        output.WriteLine($"2θ={theta0 / rad:f3}° d={d0:f4} nm step={step:g3} 画素がかかるビン {spanned} outside={outside:g3} sum P={P[0].Sum():f5} max diff={maxDiff:g3}");
        Assert.True(spanned >= 5, $"画素がかかるビン {spanned}");
        Assert.True(outside == 0, $"範囲の外 {outside}");
        Assert.True(maxDiff < 0.015, $"最大の差 {maxDiff}");
        Assert.Equal(1, P[0].Sum(), 6);
    }

    /// <summary>凸四角形のうち扇形に入る面積の割合 (SectorAreaFraction) を、四角形を細かく分けて数えた参照と比べる
    /// (細い扇形、π を超える扇形、原点を含む四角形・原点に近い四角形・遠い四角形、境界が四角形にかかる扇形・かからない扇形)</summary>
    [Fact]
    public void SectorAreaFractionMatchesTheSubsampledReference()
    {
        var rnd = new Random(9);
        const int sub = 400;
        double worst = 0;
        for (int trial = 0; trial < 400; trial++)
        {
            // 平行四辺形: 中心 c、辺 u, v
            double r = trial % 3 == 0 ? rnd.NextDouble() * 0.8 : trial % 3 == 1 ? 1 + rnd.NextDouble() * 3 : 10 + rnd.NextDouble() * 100, a = rnd.NextDouble() * 2 * Math.PI;
            (double X, double Y) c = (r * Math.Cos(a), r * Math.Sin(a)), u = (0.5 + rnd.NextDouble(), rnd.NextDouble() - 0.5), v = (rnd.NextDouble() - 0.5, 0.5 + rnd.NextDouble());
            (double X, double Y)[] quad = [(c.X - u.X / 2 - v.X / 2, c.Y - u.Y / 2 - v.Y / 2), (c.X + u.X / 2 - v.X / 2, c.Y + u.Y / 2 - v.Y / 2),
                (c.X + u.X / 2 + v.X / 2, c.Y + u.Y / 2 + v.Y / 2), (c.X - u.X / 2 + v.X / 2, c.Y - u.Y / 2 + v.Y / 2)];
            if (trial % 2 == 0) Array.Reverse(quad); // 頂点の向きによらない
            // 扇形: 半分は境界の 1 本を四角形の中心の近くに置く
            double width = trial % 5 == 0 ? 2e-4 : trial % 5 == 1 ? Math.PI + rnd.NextDouble() * 3 : rnd.NextDouble() * Math.PI;
            double start = trial % 4 < 2 ? a - (trial % 4 == 0 ? 0 : width) + (rnd.NextDouble() - 0.5) * 2 / Math.Max(r, 0.5) : rnd.NextDouble() * 2 * Math.PI;
            start -= Math.Floor(start / (2 * Math.PI)) * 2 * Math.PI;
            var sector = new Ring.SectorRegion(true, start, width);
            double reference = 0;
            for (int i = 0; i < sub; i++)
                for (int j = 0; j < sub; j++)
                {
                    double s = (i + 0.5) / sub - 0.5, t = (j + 0.5) / sub - 0.5, x = c.X + s * u.X + t * v.X, y = c.Y + s * u.Y + t * v.Y;
                    double rel = Math.Atan2(y, x) - start;
                    rel -= Math.Floor(rel / (2 * Math.PI)) * 2 * Math.PI;
                    if (rel <= width) reference += 1.0 / sub / sub;
                }
            double f = Ring.SectorAreaFraction(sector, quad);
            worst = Math.Max(worst, Math.Abs(f - reference));
            Assert.True(Math.Abs(f - reference) < 0.006, $"trial {trial}: r={r:g3} 扇形 {start:g6}+{width:g6}: 割合 {f} / 参照 {reference}");
            Assert.InRange(f, 0, 1);
        }
        output.WriteLine($"参照との最大の差 {worst:g3}");
    }

    #endregion

    #region 261204Cl 追加: 最終の査読の所見 (Find Tilt の幾何・FindSpots・χ の分割・領域の正確さ)

    /// <summary>Find Parameter の Find Tilt のように、領域を作ったときと違う幾何 (精密化の途中の傾き) で積分するときは、扇形で画素を切らずに領域の画素を
    /// そのまま使う (扇形を外したときと同じプロファイル。この修正の前と同じ扱い)。その幾何で切ると、方位角 45° の付近では τ = 20° で方位角が約 1.8° ずれ、
    /// 1° の扇形の領域の画素は (半径 110 画素より外では) すべて扇形の外に落ちて、プロファイルが全部 0 になった。
    /// 幾何が同じなら、カメラ長が違っても (方位角に効かない) 境界の画素は切る (扇形を外したときと違う)。長さの核 (Find Tilt) と 2θ の核 (GetProfile)</summary>
    [Fact]
    public void KernelsUseTheRegionPixelsWholeWhenTheGeometryDiffers()
    {
        double rad = Math.PI / 180;
        // 主画面: 傾き 0 で、半径 125 画素の輪と、方位角 44.5°〜45.5° の扇形の領域
        var ip = Setup(100.3, 99.8, (dx, dy) => 5 + 1000 * Math.Exp(-Math.Pow(Math.Sqrt(dx * dx + dy * dy) - 125, 2) / (2 * 0.8 * 0.8)));
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (5 * rad, 60 * rad, 0.25 * rad);
        SetSectorByAzimuth(ip, 44.5, 1);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var valid = Ring.IsValid.ToArray(); // SetFindTiltParameter が書き換えるので、毎回戻す
        // Find Parameter の IntegralProperty: 扇形の欄は既定値、横軸は長さ (FormFindParameter.CollectEllipses と同じ条件)
        IntegralProperty findParameter(double tauDeg, double fd) => new()
        {
            WaveLength = Lambda, FilmDistance = fd, SrcWidth = N, SrcHeight = N, CenterX = ip.CenterX, CenterY = ip.CenterY, PixSizeX = Pix, PixSizeY = Pix,
            tau = tauDeg * rad, IsFull = true, ConcentricMode = true, Mode = HorizontalAxis.Length, StartLength = 1, StepLength = 0.25, EndLength = 150,
        };
        double[] findTilt(IntegralProperty f, double peak, bool cut)
        {
            var sector = Ring.RegionSector;
            if (!cut) Ring.RegionSector = default;
            Ring.IsValid = [.. valid];
            Ring.SetFindTiltParameter(f, [peak], 4); // 投影した半径が peak ± 8 mm の画素だけを積分する
            var y = Ring.GetProfileForFindTiltCorrection(f).Pt.Select(q => q.Y).ToArray();
            Ring.RegionSector = sector;
            return y;
        }
        // 幾何が違う (τ = 20°、φ = 0): 切らない。方位角 45° の半径 125 画素は、投影した半径が約 93 mm (画素の半径 111〜139 を積分する)
        var tilted = findParameter(20, FD);
        var profile = findTilt(tilted, 93, true);
        output.WriteLine($"τ = 20°: 合計 {profile.Sum():g5}、0 でない点 {profile.Count(v => v != 0)}");
        Assert.True(profile.Sum() > 0, "τ = 20° の Find Tilt のプロファイルが 0");
        Assert.Equal(findTilt(tilted, 93, false), profile);
        // 幾何が同じ (τ = 0。カメラ長だけ違う): 境界の画素を切る
        var same = findParameter(0, FD + 3);
        var cutProfile = findTilt(same, 125, true);
        output.WriteLine($"τ = 0: 合計 {cutProfile.Sum():g5}、0 でない点 {cutProfile.Count(v => v != 0)}");
        Assert.True(cutProfile.Sum() > 0, "τ = 0 の Find Tilt のプロファイルが 0");
        Assert.NotEqual(findTilt(same, 125, false), cutProfile);
        // 2θ の核も、幾何が違えば切らない
        var tiltedAngle = ip.Clone();
        tiltedAngle.tau = 20 * rad;
        Ring.IsValid = [.. valid];
        var angle = Ring.GetProfile(tiltedAngle).Pt.ToArray();
        Assert.True(angle.Sum(q => q.Y) > 0, "τ = 20° の 2θ のプロファイルが 0");
        var sector = Ring.RegionSector;
        Ring.RegionSector = default;
        Assert.Equal(Ring.GetProfile(tiltedAngle).Pt.ToArray(), angle);
        Ring.RegionSector = sector;
    }

    /// <summary>FindSpots は、領域の画素が 2 個未満の輪 (標準偏差が求まらない) ではスポットを探さない。細い扇形では輪ごとの画素が 1〜2 個なので、
    /// その画素をスポットにすると (周りもマスク)、プロファイルがまた全部 0 になる。全面の領域では、輪の中の明るい画素は今までどおりスポットになり (周りの 25 画素)、
    /// 光軸の画素 (画素 1 個の輪) はスポットにならない (以前は、強度が正なら必ずスポットになった)</summary>
    [Fact]
    public void FindSpotsSkipsRingsWithFewerThanTwoPixels()
    {
        double rad = Math.PI / 180;
        var rnd = new Random(11);
        var ip = Setup(100.3, 99.8, (dx, dy) => 100);
        // 一様な雑音 (幅 10、σ = 2.9)。平均からのずれは 1.7σ 以下なので、3σ を超える画素は無い
        Ring.Intensity = [.. Ring.Intensity.Select(v => v + rnd.NextDouble() * 10)];
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (5 * rad, 40 * rad, 0.25 * rad);
        // 細い扇形: スポットは 0 個で、プロファイルの内側のビンはすべて正
        SetSectorByAzimuth(ip, 13.7, 0.01);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        Ring.FindSpots(ip, 3);
        int region = Ring.IsOutsideOfIntegralRegion.Count(b => !b), spots = Ring.IsSpots.Count(b => b);
        output.WriteLine($"細い扇形: 領域の画素 {region}、スポット {spots}");
        Assert.True(region > 50);
        Assert.Equal(0, spots);
        Ring.SetMask(true, false, false);
        var p = Ring.GetProfile(ip);
        var inner = p.Pt.Where(q => q.X > 6 && q.X < 39).ToArray();
        Assert.True(inner.Length > 100 && inner.All(q => q.Y > 0), $"内側のビン {inner.Length} 個のうち 0 が {inner.Count(q => !(q.Y > 0))} 個");
        // 全面: 中心から右へ約 50 画素の明るい画素 1 つ
        Array.Clear(Ring.IsSpots);
        int bright = 150 + 100 * N, center = 100 + 100 * N;
        Ring.Intensity[bright] = 1000;
        ip.IsRectangle = true;
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        Ring.FindSpots(ip, 3);
        output.WriteLine($"全面: スポット {Ring.IsSpots.Count(b => b)}");
        Assert.True(Ring.IsSpots[bright]);
        Assert.False(Ring.IsSpots[center]); // 光軸の画素 (中心から 0.36 画素。輪 0 の画素はこれだけ)
        Assert.Equal(25, Ring.IsSpots.Count(b => b)); // 明るい画素と、そのまわりの半径 3 未満の 24 画素だけ
    }

    /// <summary>扇形の領域と χ の分割 (切り開き・扇形ごとのプロファイル) を組み合わせても、扇形から遠い χ の行 (行の中心が扇形の中心から 1.5 行より遠い) には
    /// 強度も分母も入らず、χ の行を足すと分けないとき (χ の分割 1) と同じ (平面と円筒、χ の 8 通りの設定)。主画面の経路 (SetInsideArea のあとの
    /// GetConcenrticProfilesBySector・GetUnrolledImageArray) でも、扇形から遠い χ の扇形・行は 0。2θ の範囲は光軸から画素 5 個ほどより外にする
    /// (光軸の近くの画素は χ の幅が広く、χ の行の境界の線は近似なので、隣の行に少しはみ出すことがある)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SectorRegionWithChiDivision(bool gandolfi)
    {
        const int n = 41, bins = 50, division = 72; // χ の行は 5°
        double rad = Math.PI / 180, start = 0.05, step = 0.005;
        var rnd = new Random(10);
        var ip = new IntegralProperty
        {
            WaveLength = Lambda, FilmDistance = FD, GandolfiRadius = 80, Camera = gandolfi ? IntegralProperty.CameraEnum.Gandolfi : IntegralProperty.CameraEnum.FlatPanel,
            SrcWidth = n, SrcHeight = n, CenterX = 20.3, CenterY = 19.8, PixSizeX = 1, PixSizeY = 1.1, tau = 0.1, phi = 0.4, ksi = 0.02,
            IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Angle,
        };
        var img = Enumerable.Range(0, n * n).Select(_ => rnd.NextDouble()).ToArray();
        Ring.Intensity = img;
        // 行 h の中心 (h × 5°) が、扇形の中心の χ から 7.5° より遠いか
        bool far(int h) { double d = Math.Abs(h * 360.0 / division - Ring.AzimuthToChi(13.95 * rad) / rad) % 360; return Math.Min(d, 360 - d) > 7.5; }
        double[] first = null;
        ForEachChiSetting(() =>
        {
            SetSectorByAzimuth(ip, 13.7, 0.5);
            var one = Kernel(ip, start, step, bins, 1);
            var (P, W) = Kernel(ip, start, step, bins, division);
            Assert.True(one.P[0].Sum() > 0);
            for (int k = 0; k < bins; k++)
            {
                double sumP = Enumerable.Range(0, division).Sum(h => P[h][k]), sumW = Enumerable.Range(0, division).Sum(h => W[h][k]);
                Assert.True(Math.Abs(sumP - one.P[0][k]) < 1e-9 * (1 + one.P[0][k]), $"{Ring.ChiRotation} {Ring.ChiDirection} bin {k}: χ の行の合計 P {sumP} ≠ {one.P[0][k]}");
                Assert.True(Math.Abs(sumW - one.W[0][k]) < 1e-9 * (1 + one.W[0][k]), $"{Ring.ChiRotation} {Ring.ChiDirection} bin {k}: χ の行の合計 W {sumW} ≠ {one.W[0][k]}");
            }
            for (int h = 0; h < division; h++)
                if (far(h))
                    Assert.True(P[h].All(v => v == 0) && W[h].All(v => v == 0), $"{Ring.ChiRotation} {Ring.ChiDirection}: 扇形から遠い χ の行 {h} に P {P[h].Sum()}, W {W[h].Sum()}");
            if (first == null) first = one.P[0];
            else
                for (int k = 0; k < bins; k++)
                    Assert.Equal(first[k], one.P[0][k], 9); // χ の設定によらず同じ扇形
        });
        // 主画面の経路: 扇形の領域を作ってから、扇形ごとのプロファイルと切り開き画像
        SetState(ip, img);
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (start, start + step * (bins - 1), step);
        SetSectorByAzimuth(ip, 13.7, 0.5);
        Ring.SetInsideArea(ip); Ring.SetMask(false, false, false);
        var profiles = Ring.GetConcenrticProfilesBySector(ip, division);
        var unrolled = Ring.GetUnrolledImageArray(ip, division, ip.StartAngle, ip.EndAngle, ip.StepAngle);
        Assert.Equal(division * bins, unrolled.Length);
        Assert.True(profiles.Sum(pr => pr.Pt.Sum(q => q.Y)) > 0 && unrolled.Sum() > 0);
        for (int h = 0; h < division; h++)
            if (far(h))
            {
                Assert.True(profiles[h].Pt.All(q => q.Y == 0), $"扇形ごとのプロファイル: 扇形から遠い χ の扇形 {h} が 0 でない");
                Assert.True(Enumerable.Range(0, bins).All(k => unrolled[h * bins + k] == 0), $"切り開き画像: 扇形から遠い χ の行 {h} が 0 でない");
            }
    }

    /// <summary>扇形の領域 (SetInsideArea) は、画素の四隅 (ConvertCoordinateFromDetectorToRealSpace) を結ぶ四角形が扇形に少しでも重なる画素と、ちょうど同じ
    /// (広すぎも狭すぎもしない)。重なりは、四隅のどれかが扇形の中にあるか、扇形の境界の半直線が四角形の辺と交わるかで、面積を使わずに独立に判定する。
    /// 平面 (傾き・ξ・縦横の違う画素・球面補正) と円筒、0.01° の細い扇形、π を超える扇形、0° をまたぐ扇形 (どの扇形も光軸を含む画素に重なる)</summary>
    [Fact]
    public void SectorRegionIsExactlyThePixelsTouchingTheSector()
    {
        double rad = Math.PI / 180;
        static bool overlaps(ReadOnlySpan<(double X, double Y)> q, double start, double width)
        {
            for (int k = 0; k < q.Length; k++)
            {
                double rel = Math.Atan2(q[k].Y, q[k].X) - start;
                rel -= Math.Floor(rel / (2 * Math.PI)) * 2 * Math.PI;
                if (rel < width) return true; // 四隅が扇形の中
            }
            for (int b = 0; b < 2; b++)
            {
                var (dy, dx) = Math.SinCos(start + b * width);
                for (int k = 0; k < q.Length; k++)
                {
                    var (p1, p2) = (q[k], q[(k + 1) % q.Length]);
                    double ex = p2.X - p1.X, ey = p2.Y - p1.Y, den = dx * ey - dy * ex;
                    if (den == 0) continue;
                    double t = (p1.X * ey - p1.Y * ex) / den, u = (p1.X * dy - p1.Y * dx) / den;
                    if (t > 0 && u > 0 && u < 1) return true; // 境界の半直線 (原点から距離 t) が辺と交わる
                }
            }
            return false;
        }
        var ip = Setup(100.3, 99.8, (dx, dy) => 1);
        Span<(double X, double Y)> quad = stackalloc (double X, double Y)[4];
        foreach (var (gandolfi, tauDeg, phiDeg, ksiDeg, py, spherical) in new[] { (false, 0.0, 0.0, 0.0, 1.0, 0.0), (false, 15, 40, 3, 1.3, 0.004), (true, 10, 20, 0, 1.0, 0) })
        {
            (ip.Camera, ip.GandolfiRadius) = gandolfi ? (IntegralProperty.CameraEnum.Gandolfi, 80) : (IntegralProperty.CameraEnum.FlatPanel, 0);
            (ip.tau, ip.phi, ip.ksi, ip.PixSizeY, ip.SpericalRadiusInverse) = (tauDeg * rad, phiDeg * rad, ksiDeg * rad, py, spherical);
            Ring.IP = ip;
            foreach (var (s, w) in new[] { (13.7, 0.01), (45.2, 0.01), (13.7, 0.5), (100.3, 90.0), (200.3, 250.0), (359.99, 0.03) })
            {
                SetSectorByAzimuth(ip, s, w);
                Ring.SetInsideArea(ip, true, false, false);
                var sector = Ring.RegionSector;
                int inside = 0, mismatch = 0;
                string example = "";
                for (int j = 0; j < N; j++)
                    for (int i = 0; i < N; i++)
                    {
                        for (int k = 0; k < 4; k++) // 左上・右上・右下・左下
                        {
                            var (x, y, _) = Ring.ConvertCoordinateFromDetectorToRealSpace(i + (k is 1 or 2 ? 0.5 : -0.5), j + (k >= 2 ? 0.5 : -0.5));
                            quad[k] = (x, y);
                        }
                        bool expected = overlaps(quad, sector.Start, sector.Width), actual = !Ring.IsOutsideOfIntegralRegion[i + j * N];
                        if (actual) inside++;
                        if (expected != actual && mismatch++ == 0) example = $"画素 ({i}, {j}): 重なり {expected}、領域 {actual}";
                    }
                output.WriteLine($"gandolfi={gandolfi} τ={tauDeg}° 球面補正 {spherical} 扇形 {s}+{w}: 領域の画素 {inside}、食い違い {mismatch}");
                Assert.True(inside > 0 && mismatch == 0, $"gandolfi={gandolfi} τ={tauDeg}° 扇形 {s}+{w}: 食い違い {mismatch} 個 ({example})");
            }
        }
    }

    #endregion

    #endregion
}
