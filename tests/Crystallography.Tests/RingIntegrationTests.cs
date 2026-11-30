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
public class RingIntegrationTests(ITestOutputHelper output)
{
    const int N = 201;                 // 画像の一辺 (画素)
    const double Lambda = 0.1;          // 波長 (nm)
    const double FD = 100.0;            // カメラ長 (mm)
    const double Pix = 1.0;             // 画素の大きさ (mm)

    /// <summary>中心 (cx, cy) の平面検出器に、半径 r0 (mm) の細い輪 (幅 sigma mm のガウス) と、弱い一様な背景を描く</summary>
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

        // 独立の写像: 検出器の点 (中心からの画素数 u, v) → 散乱方向 (2θ, 方位角)。X 右、Y 下、Z 光軸
        (double Theta, double Azimuth) ray(double u, double v)
        {
            double X = u * px + v * py * tan, Y = v * py, Z = 0;
            if (gandolfi)
            {
                (X, Z) = (Math.Sin(u * px / 80) * 80, (Math.Cos(u * px / 80) - 1) * 80);
                // 縦軸まわりに τ、次に横軸まわりに φ
                (X, Z) = (X * Math.Cos(tau) - Z * Math.Sin(tau), X * Math.Sin(tau) + Z * Math.Cos(tau));
                (Y, Z) = (Y * Math.Cos(phi) - Z * Math.Sin(phi), Y * Math.Sin(phi) + Z * Math.Cos(phi));
            }
            else
            {
                // 検出器面内の φ 方向の軸まわりに τ: Rz(φ) Rx(τ) Rz(−φ)
                (X, Y) = (X * Math.Cos(phi) + Y * Math.Sin(phi), -X * Math.Sin(phi) + Y * Math.Cos(phi));
                (Y, Z) = (Y * Math.Cos(tau), Y * Math.Sin(tau));
                (X, Y) = (X * Math.Cos(phi) - Y * Math.Sin(phi), X * Math.Sin(phi) + Y * Math.Cos(phi));
            }
            Z += FD;
            return (Math.Atan2(Math.Sqrt(X * X + Y * Y), Z), Math.Atan2(Y, X));
        }

        var (theta0, azimuth0) = ray(detX, detY);
        // 2θ の境界の 1 つが画素の中心を通るようにする
        const int bins = 4, division = 360, sub = 800;
        double step = 0.4 * Math.Min(px, py) / FD, start = theta0 - 1.5 * step, outside = 0, maxDiff = 0;
        var (P, W) = Kernel(ip, start, step, bins, division);
        var reference = new double[division, bins];
        for (int a = 0; a < sub; a++)
            for (int b = 0; b < sub; b++)
            {
                var (t, azimuth) = ray(detX - 0.5 + (a + 0.5) / sub, detY - 0.5 + (b + 0.5) / sub);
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
}
