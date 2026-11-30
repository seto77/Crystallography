using System;
using Xunit;

namespace Crystallography.Tests;

public sealed class PseudoVoigt2DTests // 261126Cl 追加
{
    private const double Eps = 2.2204460492503131e-16;
    private static readonly double C = Math.Pow(2, 2.0 / 3) - 1;
    private static readonly double Ln2 = Math.Log(2);

    private static void Close(double expected, double actual, double quadratureError = 0) // 261126Cl 追加
    {
        double tol = 64 * Eps * Math.Abs(expected) + quadratureError;
        Assert.True(Math.Abs(actual - expected) <= tol,
            $"expected={expected:R}, actual={actual:R}, tolerance={tol:R}");
    }

    [Theory]
    [InlineData(2.0, 2.0)]
    [InlineData(2.0, 0.75)]
    public void ValuesHalfHeightAndLegacyCurve(double hx, double hy) // 261126Cl 追加
    {
        const double x0 = 0.25, y0 = -0.5, t = 0.375, area = 12;
        double cs = Math.Cos(t), sn = Math.Sin(t);
        foreach (var (u, v) in new[] { (0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-1.5, 0.75), (3.0, -2.0) })
        {
            double[] xy = [x0 + hx * u * cs - hy * v * sn, y0 + hx * u * sn + hy * v * cs];
            double q = u * u + v * v, d = 1 / (Math.PI * hx * hy);
            double g = d * Ln2 * Math.Pow(2, -q);
            double oldL = 0.5 * d * Math.Pow(1 + C * q, -1.5);
            double l = C * oldL;
            Close(area * l, Marquardt.Lorenzian(xy[0], xy[1], x0, y0, hx, hy, t, area));
            if (hx == hy) Close(area * l, Marquardt.Lorenzian(xy[0], xy[1], x0, y0, hx, area));

            foreach (double eta in new[] { 0.0, 0.375, 1.0 })
            {
                double expected = area * ((1 - eta) * g + eta * l);
                double actual = Marquardt.PseudoVoigt(xy, x0, y0, hx, hy, t, eta, area);
                Close(expected, actual);
                if (hx == hy)
                    Close(expected, Marquardt.PseudoVoigt(xy[0], xy[1], x0, y0, hx, eta, area));
                if (q == 1)
                    Close(Marquardt.PseudoVoigt(new[] { x0, y0 }, x0, y0, hx, hy, t, eta, area) / 2, actual);

                double k = 1 - eta + eta / C;
                Close(area * ((1 - eta) * g + eta * oldL),
                    Marquardt.PseudoVoigt(xy, x0, y0, hx, hy, t, eta / (C * k), area * k));
            }
        }
    }

    [Theory]
    [InlineData(0.0)]
    [InlineData(0.375)]
    [InlineData(1.0)]
    public void IntegratedAreaIncludingTail(double eta) // 261126Cl 追加
    {
        const double hx = 2, hy = 0.75, area = 12, qMax = 8;
        const int n = 16384;
        const double step = qMax / n;
        // 楕円座標で角度積分を済ませると面積要素は π hx hy dq。
        double[] xy = new double[2];
        double sum = 0, compensation = 0;
        for (int i = 0; i <= n; i++)
        {
            xy[0] = hx * Math.Sqrt(i * step);
            int weight = i == 0 || i == n ? 1 : (i % 2 == 0 ? 2 : 4);
            double term = weight * Marquardt.PseudoVoigt(xy, 0, 0, hx, hy, 0, eta, area) - compensation;
            double next = sum + term;
            compensation = (next - sum) - term;
            sum = next;
        }
        double inside = Math.PI * hx * hy * step / 3 * sum;
        double tail = area * ((1 - eta) * Math.Pow(2, -qMax) + eta / Math.Sqrt(1 + C * qMax));
        double maxFourth = area * ((1 - eta) * Math.Pow(Ln2, 5) + eta * 945.0 / 32 * Math.Pow(C, 5));
        Close(area, inside + tail, qMax * Math.Pow(step, 4) * maxFourth / 180);
    }

    [Fact]
    public void AllSevenDerivatives() // 261126Cl 追加
    {
        // 正規化式を x0,y0,hx,hy,t,eta,A で記号微分し、80 桁評価後に double に丸めた値。
        foreach (var (eta, expected) in new (double, double[])[]
        {
            (0, [0.5001723196618556, -0.6051676894056406, 0.05236609322932006,
                 0.7358019351272665, -0.8089572966289432, -0.0635265934495308, 0.022811867205068236]),
            (0.375, [0.3774605813944862, -0.4566965001954532, 0.010627189201295318,
                     0.4974981545355265, -0.6104885846448, -0.0635265934495308, 0.020826661159770398]),
            (1, [0.17294101761553707, -0.2092445181784742, -0.05893765084541259,
                 0.10032518688262636, -0.2797073980045613, -0.0635265934495308, 0.017517984417607338])
        })
        {
            double[] actual = Marquardt.PseudoVoigtDiff(new[] { 2.0, -1.0 }, 0.25, -0.5, 1.5, 0.75, 0.375, eta, 12);
            Assert.Equal(7, actual.Length);
            for (int i = 0; i < expected.Length; i++) Close(expected[i], actual[i]);
        }
    }

    [Theory]
    [InlineData(-0.25, 0.0)]
    [InlineData(1.25, 1.0)]
    public void TwoDimensionalFitLimits(double input, double expected) // 261126Cl 追加
    {
        var circle = new Marquardt.Function(Marquardt.FuncType.PV2, 0, 0, 2, input, 12);
        var ellipse = new Marquardt.Function(Marquardt.FuncType.PV2E, 0, 0, 2, 1, 0, input, 12);
        circle.ApplyConstraints();
        ellipse.ApplyConstraints();
        Assert.Equal(expected, circle.Prms[3]);
        Assert.Equal(expected, ellipse.Prms[5]);
    }

    /// <summary>261126Cl 追加: IPAnalyzer の Find Center が使う中心検出 (FitPeakAsPseudoVoigtByMarcal2D) も同じ正規化した式。
    /// その式で作った楕円のピーク (サブピクセルの中心・背景なし) から中心を取り戻す。片側をマスク (NaN) しても取り戻す</summary>
    [Theory]
    [InlineData(0.0, false)]
    [InlineData(0.6, false)]
    [InlineData(0.6, true)]
    public void Marcal2DRecoversTheCenterOfItsOwnModel(double eta, bool maskLeftColumns)
    {
        const int n = 25;
        const double x0 = 12.3, y0 = 11.6, hk = 6, cc = 1.4, area = 50;
        double hx = hk / 2, hy = hk / (2 * Math.Sqrt(cc));
        var data = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                data[i, j] = maskLeftColumns && i < 4 ? double.NaN
                    : Marquardt.PseudoVoigt(new double[] { i, j }, x0, y0, hx, hy, 0, eta, area);
        var center = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(data);
        Assert.True(Math.Abs(center.X - x0) < 1e-4 && Math.Abs(center.Y - y0) < 1e-4, $"center = ({center.X}, {center.Y})");
    }

    [Fact]
    public void Marcal2DRejectsAllMaskedOrNonPositiveSums()
    {
        var masked = new double[5, 5];
        for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) masked[i, j] = double.NaN;
        Assert.True(double.IsNaN(FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(masked).X));
        Assert.True(double.IsNaN(FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(new double[5, 5]).X));
    }

    /// <summary>261126Cl 追加 (codex2 査読 s13 中 1): 一様な背景と片側のマスクがあっても、中心検出は背景の列を解かずに (残差と同じく固定して) 中心を大きく外さない。
    /// (上は旧仕様。261130Cl 変更: 規格化後の符号付き定数 B1 を有効画素の上で同時に推定する。傾きは 0)
    /// 以前の 9 列の正規方程式では X が約 0.015 ずれた (codex2 の独立計算)</summary>
    [Fact]
    public void Marcal2DWithFlatBackgroundAndMask()
    {
        const int n = 25;
        const double x0 = 12.3, y0 = 11.6, hk = 6, cc = 1.4, area = 50;
        double hx = hk / 2, hy = hk / (2 * Math.Sqrt(cc));
        var data = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                data[i, j] = i < 7 ? double.NaN : Marquardt.PseudoVoigt(new double[] { i, j }, x0, y0, hx, hy, 0, 0.6, area) + 0.03; // 一様な背景 0.03
        var center = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(data);
        //Assert.True(Math.Abs(center.X - x0) < 0.01 && Math.Abs(center.Y - y0) < 0.01, $"center = ({center.X}, {center.Y})"); // 261130Cl 変更前 (背景を解かない 6 列)
        Assert.True(Dist(center, x0, y0) <= 1e-4, $"center = ({center.X}, {center.Y})"); // 261130Cl 変更: 定数背景を解くので、真値まで 1e-4 px
    }

    private static double Dist(PointD p, double x, double y) => Math.Sqrt((p.X - x) * (p.X - x) + (p.Y - y) * (p.Y - y)); // 261130Cl 追加

    /// <summary>261130Cl 追加: 合成のピーク。β = 定数背景 ÷ 背景を除いた連続ピークの頂点の高さ。片側マスクは中心から maskPx より左の列</summary>
    private static double[,] Synthetic(int r, double x0, double y0, double hx, double hy, double eta, double beta, int maskPx)
    {
        int n = 2 * r + 1;
        double top = Marquardt.PseudoVoigt(new double[] { x0, y0 }, x0, y0, hx, hy, 0, eta, 1000), b = beta * top;
        var data = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                data[i, j] = maskPx > 0 && i < x0 - maskPx ? double.NaN : Marquardt.PseudoVoigt(new double[] { i, j }, x0, y0, hx, hy, 0, eta, 1000) + b;
        return data;
    }

    /// <summary>261130Cl 追加 (codex2 の設計 §5 の事前の線): 無雑音の孤立ピーク。幅 (Gauss 換算 σ 1.5・3 px)・η 0/0.6/1・円と軸比 0.75 (と転置)・β 0/0.02/0.2/1.0・
    /// 窓 r 5/8/12/20・片側マスクなし/2 px/4 px の組み合わせで、中心の誤差 ≤ 0.01 px</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(8)]
    [InlineData(12)]
    [InlineData(20)]
    public void Marcal2DSolvesConstantBackground(int r)
    {
        var bad = new System.Collections.Generic.List<string>();
        int count = 0;
        foreach (double sigma in new[] { 1.5, 3 })
            foreach (double eta in new[] { 0.0, 0.6, 1 })
                foreach (var (ax, ay) in new[] { (1.0, 1.0), (1, 0.75), (0.75, 1) })
                    foreach (double beta in new[] { 0, 0.02, 0.2, 1.0 })
                        foreach (int mask in new[] { 0, 2, 4 })
                        {
                            double x0 = r + 0.3, y0 = r - 0.4, h = Math.Sqrt(2 * Math.Log(2)) * sigma;
                            var c = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Synthetic(r, x0, y0, h * ax, h * ay, eta, beta, mask));
                            count++;
                            if (!(Dist(c, x0, y0) <= 0.01)) bad.Add($"σ{sigma} η{eta} {ax}:{ay} β{beta} mask{mask}: ({c.X - x0:F4}, {c.Y - y0:F4})");
                        }
        Assert.True(bad.Count == 0, $"{bad.Count}/{count}: " + string.Join("; ", bad));
    }

    /// <summary>261130Cl 追加: 同じ画素・同じマスクに正負の定数を足しても中心は変わらない (総和が正の範囲)。負の背景で裾が負の画素になってもよい</summary>
    [Theory]
    [InlineData(-0.02)]
    [InlineData(0.02)]
    [InlineData(0.5)]
    public void Marcal2DIsInvariantToAConstantOffset(double beta)
    {
        const double x0 = 8.3, y0 = 7.6, h = 1.7661; // σ 1.5 px
        var p0 = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Synthetic(8, x0, y0, h, h * 0.75, 0.0, 0, 4));
        var p1 = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Synthetic(8, x0, y0, h, h * 0.75, 0.0, beta, 4));
        Assert.True(Dist(p1, x0, y0) <= 1e-4 && Dist(p1, p0.X, p0.Y) <= 1e-4, $"({p0.X}, {p0.Y}) ({p1.X}, {p1.Y})");
    }

    /// <summary>261130Cl 追加 (codex2 f3 §4): 片側マスクの無雑音例。範囲の外へ出た成分だけを捨てて残りを採用する前の形 (724281c) では、300 回で打ち切られて
    /// 中心が 0.5〜8 px 外れていた (合成の無作為な 5,439 例から選んだ)。誤差 ≤ 0.01 px</summary>
    [Theory]
    [InlineData(8, 3.0, 10.8, 0.4, 0.6, 0.0, 'T', 11.3)]
    [InlineData(8, 14.1, 2.8, 0.6, 0.6, 0.02, 'B', 3.0)]
    [InlineData(5, 1.1, 1.5, 0.6, 0.0, 0.02, 'B', 2.0)]
    [InlineData(8, 12.2, 13.8, 0.9, 0.0, 0.02, 'R', 12.4)]
    [InlineData(8, 4.4, 4.1, 0.4, 0.2, 0.02, 'L', 3.9)]
    [InlineData(8, 7.6, 12.9, 0.9, 0.0, 0.2, 'L', 7.8)]
    [InlineData(5, 8.6, 2.7, 0.9, 0.6, 0.02, 'B', 3.2)]
    public void Marcal2DDoesNotFreezeAtABound(int r, double x0, double y0, double h, double eta, double beta, char side, double edge)
    {
        int n = 2 * r + 1;
        double b = beta * Marquardt.PseudoVoigt(new double[] { x0, y0 }, x0, y0, h, h, 0, eta, 1000);
        var data = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                bool masked = side switch { 'L' => i < edge, 'R' => i > edge, 'T' => j < edge, _ => j > edge };
                data[i, j] = masked ? double.NaN : Marquardt.PseudoVoigt(new double[] { i, j }, x0, y0, h, h, 0, eta, 1000) + b;
            }
        var c = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(data);
        Assert.True(Dist(c, x0, y0) <= 0.01, $"({c.X}, {c.Y})");
    }

    /// <summary>261130Cl 追加 (codex2 f3 §4): 良条件の無雑音例を転置・左右反転・90 度回転しても、逆に戻した中心は 1e-4 px 以内で同じ (反転の座標は n − 1 − x)</summary>
    [Fact]
    public void Marcal2DIsCovariantUnderRotationAndReflection()
    {
        const int r = 8, n = 2 * r + 1;
        const double x0 = 8.3, y0 = 7.4;
        var d = Synthetic(r, x0, y0, 2.1, 2.1, 0.3, 0.2, 0);
        double[,] Map(Func<int, int, (int, int)> m) { var q = new double[n, n]; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { var (a, b) = m(i, j); q[a, b] = d[i, j]; } return q; }
        var t = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Map((i, j) => (j, i)));
        var f = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Map((i, j) => (n - 1 - i, j)));
        var rot = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(Map((i, j) => (n - 1 - j, i)));
        Assert.True(Dist(t, y0, x0) <= 1e-4 && Dist(f, n - 1 - x0, y0) <= 1e-4 && Dist(rot, n - 1 - y0, x0) <= 1e-4, $"({t.X}, {t.Y}) ({f.X}, {f.Y}) ({rot.X}, {rot.Y})");
    }

    /// <summary>261130Cl 追加: 決まらない入力は NaN (一定の画像・有効 7 画素・一直線・負の総和)。ラッパーは元の中心をそのまま返す</summary>
    [Fact]
    public void Marcal2DRejectsDegenerateInputs()
    {
        double[,] Fill(Func<int, int, double> f) { var d = new double[11, 11]; for (int i = 0; i < 11; i++) for (int j = 0; j < 11; j++) d[i, j] = f(i, j); return d; }
        var cases = new[]
        {
            Fill((i, j) => 3),                                              // 正の一定画像
            Fill((i, j) => i == 5 && j < 4 || i == 6 && j < 3 ? 1 + i + j : double.NaN), // 有効 7 画素
            Fill((i, j) => i == j ? 1 + i % 3 : double.NaN),                // 一直線
            Fill((i, j) => -1 - (i + j) % 2),                               // 負の総和
        };
        foreach (var d in cases)
        {
            var p = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(d);
            Assert.True(double.IsNaN(p.X) && double.IsNaN(p.Y));
        }
        var flat = new double[60 * 60];
        Array.Fill(flat, 2);
        var c = new PointD(30.25, 29.75);
        var w = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(flat, 60, c, 5);
        Assert.Equal((c.X, c.Y), (w.X, w.Y));
    }

    /// <summary>261130Cl 追加 (codex2 の査読): 背景 0 の陰性対照。背景を解かない 6 列の版 (aa13932) が**同じ生配列・同じマスク**で返した中心を固定し (3 件とも 12.3, 11.6)、
    /// その値との距離と、真値との距離を別々に 1e-4 px 以内と検査する</summary>
    [Theory]
    [InlineData(0.0, 0, 12.3, 11.6)]
    [InlineData(0.6, 0, 12.3, 11.6)]
    [InlineData(0.6, 4, 12.3, 11.6)]
    public void Marcal2DWithoutBackgroundMatchesTheSixColumnFit(double eta, int maskColumns, double oldX, double oldY)
    {
        const double x0 = 12.3, y0 = 11.6, hk = 6, cc = 1.4;
        var data = new double[25, 25];
        for (int i = 0; i < 25; i++)
            for (int j = 0; j < 25; j++)
                data[i, j] = i < maskColumns ? double.NaN : Marquardt.PseudoVoigt(new double[] { i, j }, x0, y0, hk / 2, hk / (2 * Math.Sqrt(cc)), 0, eta, 50);
        var c = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(data);
        Assert.True(Dist(c, oldX, oldY) <= 1e-4, $"6 列の版との差: ({c.X}, {c.Y})");
        Assert.True(Dist(c, x0, y0) <= 1e-4, $"真値との差: ({c.X}, {c.Y})");
    }

    /// <summary>261126Cl 追加 (codex2 査読 s13 中 2): 範囲外の初期値 (η = 1.25) から始めても、Solve は η を [0,1] の中で返す</summary>
    [Fact]
    public void SolveKeepsEtaInsideTheConstraint()
    {
        var obs = new System.Collections.Generic.List<(double[] x, double y, double w)>();
        for (int i = -6; i <= 6; i++)
            for (int j = -6; j <= 6; j++)
            {
                var xy = new double[] { i, j };
                obs.Add((xy, Marquardt.PseudoVoigt(xy, 0, 0, 2, 1, 0, 1.25, 12), 1));
            }
        var f = new Marquardt.Function(Marquardt.FuncType.PV2E, 0, 0, 2, 1, 0, 1.25, 12);
        var result = Marquardt.Solve(obs.ToArray(), [f], Marquardt.Precision.Low);
        Assert.InRange(result.Prms[0][5], 0.0, 1.0);
    }
}
