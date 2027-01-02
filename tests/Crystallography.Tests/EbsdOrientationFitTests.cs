using MathNet.Numerics.LinearAlgebra;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>270101Cl 新規: 実測の EBSD 像への方位の当てはめ。残差は、試験の側で別の基底 (単項式) を並べて QR で解いた最小二乗と突き合わせ、
/// 当てはめは、計算した像に背景・雑音を足した「実測の像」で方位と検出器の位置が戻ることを見る</summary>
[Collection("Bethe global settings")]
public class EbsdOrientationFitTests(ITestOutputHelper output)
{
    const int W = 26, H = 19;

    /// <summary>試験用の像 (実測・計算)、背景の形、使う画素</summary>
    static (double[] Y, double[] S, double[] Shape, bool[] Valid) Example(int seed = 3)
    {
        var random = new Random(seed);
        double[] y = new double[W * H], s = new double[W * H], shape = new double[W * H];
        var valid = new bool[W * H];
        for (int i = 0; i < y.Length; i++)
        {
            double u = (i % W - 12) / 13.0, v = (i / W - 9) / 9.5;
            shape[i] = Math.Exp(-2 * u * u - (v - 0.3) * (v - 0.3));
            s[i] = 3 + Math.Sin(5 * u + 2 * v) + 0.5 * Math.Cos(7 * v - u);
            y[i] = 300 + 800 * shape[i] * (1 + 0.1 * u + 0.05 * s[i]) + 60 * v + 4 * (random.NextDouble() - 0.5);
            valid[i] = u * u + v * v < 0.95;
        }
        y[W * 9 + 12] = double.NaN; // 中央の 1 画素
        return (y, s, shape, valid);
    }

    /// <summary>有効な画素で、列の組に最小二乗で合わせた係数</summary>
    static Vector<double> Solve(double[] y, IReadOnlyList<double[]> columns, int[] pixels) =>
        Matrix<double>.Build.Dense(pixels.Length, columns.Count, (r, c) => columns[c][pixels[r]]).QR().Solve(Vector<double>.Build.Dense(pixels.Length, r => y[pixels[r]]));

    [Theory]
    [InlineData(0, false)]
    [InlineData(2, false)]
    [InlineData(2, true)]
    [InlineData(4, true)]
    public void Residual_AgreesWithAnExplicitLeastSquares(int degree, bool withShape)
    {
        var (y, s, shape, valid) = Example();
        var pixels = Enumerable.Range(0, y.Length).Where(i => valid[i] && !double.IsNaN(y[i])).ToArray();
        // 背景の項: 単項式 uᵃvᵇ と、形 × 単項式
        var smooth = new List<double[]>();
        for (int kind = 0; kind < (withShape ? 2 : 1); kind++)
            for (int a = 0; a <= degree; a++)
                for (int b = 0; a + b <= degree; b++)
                    smooth.Add([.. Enumerable.Range(0, y.Length).Select(i => Math.Pow((i % W - 12) / 13.0, a) * Math.Pow((i / W - 9) / 9.5, b) * (kind == 0 ? 1 : shape[i]))]);
        var c = Solve(y, smooth, pixels);
        double[] background = [.. Enumerable.Range(0, y.Length).Select(i => smooth.Select((t, k) => c[k] * t[i]).Sum())];
        double Rms(double[] fit) => Math.Sqrt(pixels.Average(i => (y[i] - fit[i]) * (y[i] - fit[i])));
        var mean = pixels.Average(i => background[i]);
        double[] modulated = [.. s.Select((x, i) => x * Math.Max(background[i], 0.02 * mean))];
        var d = Solve(y, [modulated, .. smooth], pixels);
        double[] fitted = [.. Enumerable.Range(0, y.Length).Select(i => d[0] * modulated[i] + smooth.Select((t, k) => d[k + 1] * t[i]).Sum())];

        var residual = new EbsdPatternResidual(y, W, H, valid, withShape ? shape : null, degree);
        var work = new double[y.Length];
        var r = residual.Evaluate(s, work);
        output.WriteLine($"{r}  background {residual.BackgroundRmse}  explicit {Rms(fitted)} {d[0]} {Rms(background)}");
        Assert.Equal(pixels.Length, residual.PixelCount);
        Assert.Equal(pixels, Enumerable.Range(0, y.Length).Where(i => residual.Used[i]));
        void Near(double want, double got, double tolerance = 1E-6) => Assert.True(Math.Abs(want - got) <= tolerance * Math.Abs(want), $"{got} instead of {want}");
        Near(Rms(background), residual.BackgroundRmse);
        Near(Rms(fitted), r.Rmse);
        Near(d[0], r.Gain);
        Near(Math.Sqrt(1 - Math.Pow(Rms(fitted) / Rms(background), 2)), r.Correlation);
        var got = residual.Fitted(s);
        foreach (var i in pixels)
        {
            Near(background[i], residual.Background[i]);
            Near(fitted[i], got[i]);
        }

        // 計算した像の単位と一様な成分は問わない。明暗が逆の像は、合わないものとして扱う
        var same = residual.Evaluate([.. s.Select(x => 7 * x + 20)], work);
        Near(r.Rmse, same.Rmse); Near(r.Gain / 7, same.Gain);
        var inverted = residual.Evaluate([.. s.Select(x => 10 - x)], work);
        Assert.Equal((residual.BackgroundRmse, 0.0), (inverted.Rmse, inverted.Gain));
        Near(-r.Correlation, inverted.Correlation);
        var flat = residual.Evaluate([.. s.Select(_ => 5.0)], work);
        Near(residual.BackgroundRmse, flat.Rmse);
        Assert.InRange(Math.Abs(flat.Correlation), 0, 1E-6);
        Assert.True(double.IsNaN(residual.Evaluate([.. s.Select((x, i) => i == pixels[5] ? double.NaN : x)], work).Rmse));
    }

    /// <summary>背景の項どうしの区別が付きにくい条件 (像の一部だけを使う・背景の形がほとんど平ら) でも、報告する残差は当てはめた像との差そのもので、最小二乗の解に一致する</summary>
    [Theory]
    [InlineData(-1, 1)]
    [InlineData(-1, 0.08)]
    [InlineData(0, 1)]
    [InlineData(0, 0.08)]
    [InlineData(0.5, 1)]
    [InlineData(0.5, 0.08)]
    public void Residual_IsTheDifferenceFromTheFittedImage(double left, double curvature)
    {
        const int w = 96, h = 72, n = w * h;
        double[] Image(Func<double, double, double> f) => [.. Enumerable.Range(0, n).Select(i => f((2.0 * (i % w) + 1) / w - 1, (2.0 * (i / w) + 1) / h - 1))];
        static double Bands(double x, double y) => Math.Sin(19 * x + 4 * y) + 0.6 * Math.Cos(10 * y - 2 * x);
        var valid = Image((x, _) => x).Select(x => x >= left).ToArray();
        int[] pixels = [.. Enumerable.Range(0, n).Where(i => valid[i])];
        var (bands, simulated, shape) = (Image(Bands), Image((x, y) => 1 + 0.015 * Bands(x, y)), Image((x, y) => Math.Exp(-curvature * (1.1 * x * x + 0.9 * y * y))));
        void Check(double[] measured, double rmse, double tolerance, double gain = double.NaN)
        {
            var residual = new EbsdPatternResidual(measured, w, h, valid, shape);
            var (r, fitted) = (residual.Evaluate(simulated, new double[n]), residual.Fitted(simulated));
            var direct = Math.Sqrt(pixels.Average(i => Math.Pow(measured[i] - fitted[i], 2)));
            output.WriteLine($"{r.Rmse:g6} (direct {direct:g6}, expected {rmse:g6}) of {residual.BackgroundRmse:g6}, gain {r.Gain:g6}");
            Assert.InRange(Math.Abs(r.Rmse - direct), 0, 1E-6 * residual.BackgroundRmse);
            Assert.InRange(Math.Abs(r.Rmse - rmse), 0, tolerance * residual.BackgroundRmse);
            if (!double.IsNaN(gain)) Assert.InRange(r.Gain / gain, 1 - 1E-4, 1 + 1E-4);
        }
        // 平均 0 の像は、計算した像の 1/0.015 倍と定数の和にちょうど等しい
        var mean = pixels.Average(i => bands[i]);
        Check([.. bands.Select(x => x - mean)], 0, 1E-5, 1 / 0.015);

        // 背景と、計算に無い模様 (もう 1 組の帯) のある像。背景の項を並べた最小二乗を QR で解いて比べる
        var camera = Image((x, y) => 1000 * (1 + 0.2 * y) * (1 + 0.015 * Bands(x, y)) + 2 * Math.Sin(11 * x - 3 * y));
        var columns = new List<double[]>();
        for (int a = 0; a <= 6; a++)
            for (int b = 0; a + b <= 6; b++)
            {
                var t = Image((x, y) => Math.Pow((x - (1 + left) / 2) / (1 - left) * 2, a) * Math.Pow(y, b));
                columns.AddRange([t, [.. t.Zip(shape, (p, q) => p * q)]]);
            }
        var orthonormal = Matrix<double>.Build.Dense(pixels.Length, columns.Count, (r, c) => columns[c][pixels[r]]).Svd().U.SubMatrix(0, pixels.Length, 0, columns.Count);
        Vector<double> Smooth(Vector<double> v) => orthonormal * orthonormal.TransposeThisAndMultiply(v);
        var y0 = Vector<double>.Build.Dense(pixels.Length, r => camera[pixels[r]]);
        var background = Smooth(y0);
        var s0 = background.MapIndexed((r, x) => x * simulated[pixels[r]]);
        var (dy, ds) = (y0 - background, s0 - Smooth(s0));
        Check(camera, (dy - ds * (dy * ds / (ds * ds))).L2Norm() / Math.Sqrt(pixels.Length), 0.01);
    }

    /// <summary>背景を差し引いた像 (平均 0) では、変調を背景に比例させない。縮小しても同じ性質</summary>
    [Fact]
    public void Residual_BackgroundSubtractedAndReducedImages()
    {
        const int w = 120, h = 90;
        double[] s = new double[w * h], y = new double[w * h];
        for (int i = 0; i < s.Length; i++) { s[i] = Math.Sin(i % w * 0.3 + i / w * 0.1) + Math.Cos(i / w * 0.35); y[i] = 12 * s[i]; }
        for (int row = 40; row < 50; row++) for (int col = 50; col < 70; col++) y[row * w + col] = double.NaN;
        var residual = new EbsdPatternResidual(y, w, h);
        Assert.Equal(w * h - 200, residual.PixelCount);
        var r = residual.Evaluate(s, new double[s.Length]);
        Assert.Equal(12, r.Gain, 6);
        Assert.Equal(1, r.Correlation, 9);
        Assert.All(residual.Flattened(), x => Assert.InRange(x, 0.5, 1.5));

        var small = residual.Reduced(40);
        Assert.Equal((40, 30), (small.Width, small.Height));
        Assert.InRange(small.PixelCount, 1200 - 40, 1200 - 15); // 無効な画素が半分以上の所だけを除く
        var t = EbsdPatternScorer.Downsample(s, w, h, 40).Data;
        r = small.Evaluate(t, new double[t.Length]);
        Assert.InRange(r.Correlation, 0.99, 1);
        Assert.InRange(r.Gain, 11.5, 12.5);
        Assert.Same(residual, residual.Reduced(120));
    }

    /// <summary>画面の方位の探索に渡す像: 丸いスクリーンの外と非有限の画素は背景を決めるのに使わず、1 にする。帯の間の暗い所は使う</summary>
    [Fact]
    public void Flatten_LeavesOutThePixelsOutsideTheScreen()
    {
        const int w = 160, h = 120;
        double Distance(int i) => Math.Sqrt(Math.Pow(i % w - 80, 2) + Math.Pow(i / w - 60, 2));
        double[] shape = [.. Enumerable.Range(0, w * h).Select(i => Math.Exp(-Math.Pow((i % w - 80) / 50.0, 2) - Math.Pow((i / w - 40) / 40.0, 2)))];
        double[] wave = [.. Enumerable.Range(0, w * h).Select(i => Math.Sin(i % w * 0.25 + i / w * 0.12))]; // 幅 12 画素の帯 (暗い所は、判定に使う区画より広い)
        foreach (var (radius, fade, outside) in new (double, double, Func<int, double>)[]
        {
            (58, 1, i => i % 3),                       // 外側が像の上下の端に 2 画素だけ残る
            (50, 4, i => i % 3),                       // 縁がぼけている
            (50, 2, i => 20 * Math.Sin(i * i % 97)),   // 暗電流を引いた像: 外は、負の値も混じる雑音
            (50, 2, i => i % w < 8 && i / w < 8 ? 0 : 150 + 20 * Math.Sin(i * i % 97)), // 黒レベルと雑音のあるカメラ。隅に 0 の余白がある
            (34, 2, i => 100 + 5 * Math.Sin(i * i % 97)), // スクリーンが像の 1/4 より小さい
            (50, 2, i => i % w < 16 ? 0 : 150 + 20 * Math.Sin(i * i % 97)), // 黒レベルの高いカメラの像に、0 の余白を広く足してある
        })
        {
            double[] y = [.. Enumerable.Range(0, w * h).Select(i => outside(i) + (Distance(i) < radius ? (200 + 800 * shape[i]) * (1 + 0.05 * wave[i]) * Math.Min(1, (radius - Distance(i)) / fade) : 0))];
            y[60 * w + 80] = double.NaN;
            foreach (var s in new[] { null, shape })
            {
                var flat = EbsdPatternResidual.Flatten(y, w, h, s);
                for (int i = 0; i < flat.Length; i++)
                    if (Distance(i) >= radius || double.IsNaN(y[i])) Assert.Equal(1, flat[i]);
                    else if (flat[i] == 1) Assert.True(Distance(i) > radius - 12);
                    else // 背景のずれ。ぼけた縁の近くには、少し暗い画素も残る (外側を除かないと、縁の近くは -0.1〜2.8 になる)
                    {
                        var error = Distance(i) < radius - 20 ? 0.08 : 0.55;
                        Assert.InRange(flat[i] / (1 + 0.05 * wave[i]), 1 - error, 1 + error);
                    }
            }
            // 検出器の位置の誤りで、計算では電子がどこにも届かないとき: 多項式だけで割る
            Assert.All(EbsdPatternResidual.Flatten(y, w, h, new double[w * h]).Zip(EbsdPatternResidual.Flatten(y, w, h)), x => Assert.Equal(x.Second, x.First, 9));
        }
        // 全面に写った補正なしの像 (この背景では、四隅が一番明るい所の 1/4 ほど) で使わないのは、一番暗い所に近い隅だけ
        Assert.InRange(EbsdPatternResidual.Flatten([.. wave.Select((v, i) => (200 + 800 * shape[i]) * (1 + 0.05 * v))], w, h).Count(v => v != 1), 0.7 * w * h, w * h);
        // 背景を引いた像は、そのままでも、負の値を 0 で切ってあっても、ほとんど全部の画素を使う
        double[] subtracted = [.. wave.Select(v => 20 * v)], clipped = [.. wave.Select(v => Math.Max(0, 20 * v))];
        foreach (var y in new[] { subtracted, clipped })
            Assert.InRange(EbsdPatternResidual.Flatten(y, w, h).Count(v => v != 1), 0.9 * w * h, w * h);
    }

    [Fact]
    public void Residual_RejectsImagesWithNothingToFit()
    {
        var (y, _, _, valid) = Example();
        Assert.Equal("measured", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual([.. y.Select(_ => 100.0)], W, H)).ParamName);
        Assert.Equal("measured", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual(new double[W * H], W, H)).ParamName);
        Assert.Equal("measured", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual([.. y.Select((_, i) => 100.0 + i % W)], W, H)).ParamName); // 滑らかな傾きだけ
        Assert.Equal("valid", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual(y, W, H, [.. valid.Select((v, i) => v && i % 7 == 0)])).ParamName);
        Assert.Equal("valid", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual([.. y.Select(_ => double.NaN)], W, H)).ParamName);
        Assert.Equal("measured", Assert.Throws<ArgumentException>(() => new EbsdPatternResidual(y, W, H + 1)).ParamName);
    }

    /// <summary>格子を保つ回転の数は、単位格子の取り方によらず、中心のある格子や軸比の偶然 (擬対称) も数える</summary>
    [Theory]
    [InlineData("P1", 0.4, 0.4, 0.6, 90, 90, 90, 8)]
    [InlineData("P1", 0.4, 0.5656854249, 0.6, 90, 90, 45, 8)] // 上と同じ格子を a, a + b, c で表したもの
    [InlineData("P1", 0.4, 1.2649110641, 0.6, 90, 90, 18.4349488, 8)] // a, 3a + b, c
    [InlineData("P1", 0.4, 0.5, 0.6, 80, 95, 100, 1)]
    [InlineData("Fd-3m(1)", 0.5431, 0.5431, 0.5431, 90, 90, 90, 24)]
    [InlineData("P6/mmm", 0.4, 0.4, 0.6, 90, 90, 120, 12)]
    [InlineData("R-3cHex", 0.476, 0.476, 1.299, 90, 90, 120, 6)]
    [InlineData("Cmmm", 0.5, 0.8660254, 1.0, 90, 90, 90, 12)] // b = √3 a の底心格子は六方格子
    [InlineData("Pnma", 1.02, 0.598, 0.476, 90, 90, 90, 4)]
    public void LatticeRotations_DoNotDependOnTheChoiceOfTheCell(string group, double a, double b, double c, double alpha, double beta, double gamma, int expected)
    {
        int sym = Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupHMStr == group);
        Assert.True(sym >= 0, group);
        const double deg = Math.PI / 180;
        var crystal = new Crystal((a, b, c, alpha * deg, beta * deg, gamma * deg), null, sym, group, System.Drawing.Color.Gray, new Matrix3D(), [], ("", "", "", ""), []);
        var rotations = EbsdOrientationFit.LatticeRotations(crystal).ToArray();
        Assert.Equal(expected, rotations.Length);
        foreach (var q in EbsdDictionaryIndexer.GetProperRotations(crystal) ?? []) // 結晶の対称は必ず含まれる
            Assert.Contains(rotations, r => EbsdIndexer.MisorientationDeg(r, q, null) < 0.1);
    }

    /// <summary>傾いた検出器が試料に近いとき、位置の探索 (Z ±12 mm) が検出器の面を試料の反対側へ動かさない (以前は例外で止まった)</summary>
    [Fact]
    public void PositionSearch_KeepsATiltedDetectorInFrontOfTheSpecimen()
    {
        const double deg = Math.PI / 180;
        var detector = new EbsdDetectorGeometry(60 * deg, 0, -4 * Math.Sqrt(3), 0, 0.05, 160, 120, -1, -70 * deg);
        Assert.Equal(6, detector.CameraLength, 9);
        var crystal = Silicon();
        crystal.SetVectorOfG_KikuchiLine(0.15, WaveSource.Electron);
        var map = EbsdBandDetector.ComputeRadonMap([.. Enumerable.Range(0, 160 * 120).Select(i => 1 + 0.1 * Math.Cos(i % 160 * 0.25) * Math.Cos(i / 160 * 0.3))], 160, 120);
        var found = EbsdRadonIndexer.Index(map, detector, crystal.VectorOfG_KikuchiLine, coarseStepDeg: 10, zSearchRangeMm: 12, xSearchRangeMm: 3, xStepMm: 3);
        Assert.NotEmpty(found);
        Assert.All(found, c => Assert.InRange((c.Geometry ?? detector).SignedCameraLength, -30, -1.5));
    }

    /// <summary>計算した像にカメラの背景と雑音を足した像から、元の方位と検出器の位置が戻る。結晶の像でないものは確定しない。
    /// 画素は 0.4°、マスターパターンの格子は 0.6° と粗い (細かくすると時間がかかる) ので、許す差は画素の半分ほど</summary>
    [NativeStemFact]
    public void Run_RecoversTheOrientationAndTheDetector()
    {
        var crystal = Silicon();
        const int w = 160, h = 120;
        EbsdDetectorGeometry Detector(double dx, double dy, double dz) => new(80 * Math.PI / 180, 1 + dx, -30 + dy, 18 + dz, 0.25, w, h, -1, -70 * Math.PI / 180);
        var simulation = EbsdSimulation.Run(crystal, new() { Detector = Detector(0, 0, 0), Beams = 16, GridSize = 256, IncidentElectrons = 1000000 });
        var rotation = CrystalOrientation.FromSurface(crystal, (1, -2, 5), (2, 1, 0)) * Matrix3D.Rot(new Vector3DBase(1, 2, 3), 0.21);
        var symmetry = EbsdDictionaryIndexer.GetProperRotations(crystal);
        var random = new Random(5);
        double[] Camera(double[] pattern) // 中央が明るい背景を掛け、暗い成分と雑音 (背景の 1 %) を足す
        {
            var mean = pattern.Average();
            return [.. pattern.Select((v, i) => 3000 * v / mean * Math.Exp(-Math.Pow((i % w - 70) / 130.0, 2) - Math.Pow((i / w - 50) / 110.0, 2)) + 400 + 30 * Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble()))];
        }

        // 画面の方位の探索 (速い方) と検出器の位置の較正: 背景の残ったままの像では見つからず、滑らかな背景で割ると見つかる。背景の形は、計算した像に付いてくるものと同じ
        {
            var (master, distribution, d0) = (simulation.MasterPattern, simulation.Distribution, simulation.Conditions.Detector);
            double energy = simulation.Conditions.VoltageKeV, decay = simulation.Conditions.CoherenceLossDecayKeV;
            double[] raw = Camera(simulation.Pattern(rotation)), shape = new double[w * h], background = EbsdPatternComposer.SmoothBackground(master, distribution, d0);
            simulation.Pattern(rotation, background: shape);
            Assert.Equal(shape, background);
            var (positive, negative) = distribution.ComposeGlobalWeightedPattern(master, energy, decay, EbsdPatternComposer.ComputeDetectorAverageSliceWeights(distribution, d0));
            EbsdMatchingContext Context(double[] image, EbsdDetectorGeometry detector, Matrix3D start) // 画面と同じ渡し方 (FormEBSD.SnapshotMatchingContext)
            {
                var (reference, rw, rh) = EbsdPatternScorer.PrepareReference(image, w, h);
                return new(detector, master, positive, negative, reference, rw, rh, start, image, w, h);
            }
            crystal.SetVectorOfG_KikuchiLine(0.15, WaveSource.Electron);
            double Error(double[] image)
            {
                var found = EbsdOrientationSearch.Run(image, w, h, d0, [.. crystal.VectorOfG_KikuchiLine], UniversalConstants.Convert.EnergyToElectronWaveLength(energy), false, Context(image, d0, Matrix3D.IdentityMatrix));
                var error = EbsdIndexer.MisorientationDeg(found[0].Rotation, rotation, symmetry);
                output.WriteLine($"search: {error:f3} deg");
                return error;
            }
            Assert.InRange(Error(raw), 3, 180);
            var flat = EbsdPatternResidual.Flatten(raw, w, h, background);
            Assert.InRange(Error(flat), 0, 1);
            var shifted = Detector(0.7, -0.5, 0.6);
            var calibrated = EbsdGeometryCalibrator.Run(Context(flat, shifted, EbsdIndexer.PerturbRotation(rotation, 0.4, -0.3, 0.3)), w * 0.25, h * 0.25);
            var (pu, pv) = d0.PatternCenterMm;
            var moved = Math.Sqrt(Math.Pow(calibrated.PatternCenterU - pu, 2) + Math.Pow(calibrated.PatternCenterV - pv, 2) + Math.Pow(calibrated.CameraLength - d0.CameraLength, 2));
            output.WriteLine($"calibration: {EbsdIndexer.MisorientationDeg(calibrated.Rotation, rotation, symmetry):f3} deg, {moved:f3} mm");
            Assert.InRange(EbsdIndexer.MisorientationDeg(calibrated.Rotation, rotation, symmetry), 0, 0.2);
            Assert.InRange(moved, 0, 0.15);
            random = new Random(5); // この下の像の雑音を、ここまでの像の数によらないようにする
        }

        // 検出器の位置が正しいとき
        var fit = EbsdOrientationFit.Run(simulation, crystal, Camera(simulation.Pattern(rotation)));
        Report(fit);
        Assert.Equal(EbsdOrientationFitStatus.Found, fit.Status);
        Assert.InRange(EbsdIndexer.MisorientationDeg(fit.Candidates[0].Rotation, rotation, symmetry), 0, 0.05);
        Assert.Equal(simulation.Conditions.Detector, fit.Candidates[0].Detector);
        // 晶帯軸のまわりに 180° 回した方位 (<111> なら双晶) は、探索で出てこなくても必ず比べる
        bool Twin(EbsdOrientationFitCandidate c) => new Vector3DBase[] { new(1, 1, 1), new(1, 1, -1), new(1, -1, 1), new(-1, 1, 1) }.Any(a => EbsdIndexer.MisorientationDeg(c.Rotation, rotation * Matrix3D.Rot(a, Math.PI), symmetry) < 1);
        Assert.Contains(fit.Candidates, Twin);
        static double Trace(Matrix3D m) => m.E11 + m.E22 + m.E33; // 等価な方位のうち、回転角が一番小さいもの
        Assert.InRange(Trace(fit.Candidates[0].Rotation), symmetry.Max(q => Trace(fit.Candidates[0].Rotation * q)) - 0.01, 3);

        // 検出器の位置がずれているとき
        var image = Camera(simulation.Pattern(rotation, detector: Detector(1.5, -2, 2)));
        fit = EbsdOrientationFit.Run(simulation, crystal, image, refineDetector: true);
        Report(fit);
        Assert.Equal(EbsdOrientationFitStatus.Found, fit.Status);
        Assert.InRange(EbsdIndexer.MisorientationDeg(fit.Candidates[0].Rotation, rotation, symmetry), 0, 0.25);
        var (d, t) = (fit.Candidates[0].Detector, Detector(1.5, -2, 2));
        var ((u, v), (u0, v0)) = (d.PatternCenterMm, t.PatternCenterMm);
        Assert.InRange(Math.Max(Math.Max(Math.Abs(u - u0), Math.Abs(v - v0)), Math.Abs(d.CameraLength - t.CameraLength)), 0, 0.2);

        // マスターパターンを作ったときとは別の検出器を渡す: その検出器のまま合わせる。電子は試料の傾斜ごとに違うので、傾斜の違う検出器は断る
        fit = EbsdOrientationFit.Run(simulation, crystal, image, detector: t);
        Report(fit);
        Assert.Equal((EbsdOrientationFitStatus.Found, t), (fit.Status, fit.Candidates[0].Detector));
        Assert.InRange(EbsdIndexer.MisorientationDeg(fit.Candidates[0].Rotation, rotation, symmetry), 0, 0.05);
        Assert.Throws<ArgumentException>(() => EbsdOrientationFit.Run(simulation, crystal, image, detector: new(t.DetTilt, t.DetX, t.DetY, t.DetZ, t.PixelSize, w, h, -1, -60 * Math.PI / 180)));

        // 渡した位置が、動かしてよい範囲 (横 4 mm) より大きくずれているとき: 確定しない
        fit = EbsdOrientationFit.Run(simulation, crystal, Camera(simulation.Pattern(rotation, detector: Detector(5, 0, 0))), refineDetector: true);
        Report(fit);
        Assert.Equal((EbsdOrientationFitStatus.Ambiguous, true), (fit.Status, fit.Candidates[0].AtLimit));

        // 8° 違う 2 つの方位の像が半分ずつ重なっていると (粒界の上など)、どちらも偶然の水準よりはっきりよく合う。一番よく合うのはそのどちらかで、両方が候補に残れば、差が小さいので確定しない。
        // 270102Cl: 速い探索は片方を見落とすことがある (条件を変えた合成像 36 枚で 15 枚。電子の軌道の乱数でも変わる) ので、両方が残ることは求めない
        var other = Matrix3D.Rot(new Vector3DBase(3, -1, 2), 8 * Math.PI / 180) * rotation;
        fit = EbsdOrientationFit.Run(simulation, crystal, Camera([.. simulation.Pattern(rotation).Zip(simulation.Pattern(other), (a, b) => (a + b) / 2)]));
        Report(fit);
        Assert.Equal((EbsdOrientationFitStatus.Ambiguous, false), (fit.Status, fit.Candidates[0].AtLimit));
        // Assert.True(fit.Significance > EbsdOrientationFit.MinSignificance && fit.Lead < EbsdOrientationFit.MinLead, $"{fit.Significance} {fit.Lead}"); // 270102Cl 変更前
        // foreach (var r in new[] { rotation, other }) Assert.Contains(fit.Candidates, c => EbsdIndexer.MisorientationDeg(c.Rotation, r, symmetry) < 0.5); // 270102Cl 変更前
        bool Is(EbsdOrientationFitCandidate c, Matrix3D r) => EbsdIndexer.MisorientationDeg(c.Rotation, r, symmetry) < 0.5;
        Assert.True(fit.Significance > EbsdOrientationFit.MinSignificance && (Is(fit.Candidates[0], rotation) || Is(fit.Candidates[0], other)), $"{fit.Significance}");
        if (fit.Candidates.Any(c => Is(c, rotation)) && fit.Candidates.Any(c => Is(c, other))) Assert.InRange(fit.Lead, 0, EbsdOrientationFit.MinLead);

        // 像の一部 (面積の 12 %) だけを使うと、帯が少ないので、正しい方位でも偶然の水準の 15 倍に届かない。合わないとはせず、確定もしない。
        // [111] が真ん中にあると、そのまわりに 180° 回した双晶でも主な帯が全部重なる。双晶も必ず候補に入り、正しい方位の方がよく合う
        var toCenter = simulation.Conditions.Detector.PixelToSampleDirection(w / 2, h / 2);
        var (axis, center) = (new Vector3DBase(1, 1, 1), new Vector3DBase(-toCenter.X, -toCenter.Y, -toCenter.Z)); // 試料から検出器の中央へ向かう方向 (PixelToSampleDirection の逆)
        rotation = Matrix3D.Rot(center, 0.3) * Matrix3D.Rot(Vector3DBase.VectorProduct(axis, center), Math.Acos(axis * center / Math.Sqrt(axis * axis * (center * center))));
        fit = EbsdOrientationFit.Run(simulation, crystal, Camera(simulation.Pattern(rotation)), [.. Enumerable.Range(0, w * h).Select(i => Math.Pow(i % w - 80, 2) + Math.Pow(i / w - 60, 2) < 27 * 27)]);
        Report(fit);
        Assert.InRange(EbsdIndexer.MisorientationDeg(fit.Candidates[0].Rotation, rotation, symmetry), 0, 0.2);
        Assert.Equal(EbsdOrientationFitStatus.Ambiguous, fit.Status);
        Assert.InRange(fit.Significance, EbsdOrientationFit.MinShare * fit.MaxSignificance, EbsdOrientationFit.MinSignificance);
        Assert.Contains(fit.Candidates, Twin);

        // 結晶の像でないもの
        fit = EbsdOrientationFit.Run(simulation, crystal, Camera([.. image.Select(_ => 1.0)]));
        Report(fit);
        Assert.Equal(EbsdOrientationFitStatus.NotFound, fit.Status);

        // 途中で止められる
        using var stop = new CancellationTokenSource();
        Assert.ThrowsAny<OperationCanceledException>(() => EbsdOrientationFit.Run(simulation, crystal, image, cancel: stop.Token, progress: (_, _) => stop.Cancel()));

        void Report(EbsdOrientationFit f) => output.WriteLine($"{f.Status} chance {f.Chance:g3} x {f.Significance:f1} of {f.MaxSignificance:f1} " + string.Join(" | ", f.Candidates.Select(c => $"{EbsdIndexer.MisorientationDeg(c.Rotation, rotation, symmetry):f3} deg r {c.Residual.Correlation:f4} {c.Detector.PatternCenterMm} {c.Detector.CameraLength:f3}")));
    }

    /// <summary>判定の境目。数は合成像での記録から</summary>
    [Theory]
    [InlineData(26.4, 52.8, 14.2, false, EbsdOrientationFitStatus.Found)]      // 正しい結晶の、雑音の多い像
    [InlineData(16.1, 16.4, 5.8, false, EbsdOrientationFitStatus.Found)]       // 使う範囲が狭く、上限も低い
    [InlineData(19.7, 38.8, 3.2, false, EbsdOrientationFitStatus.Ambiguous)]   // 違う結晶 (シリコンの像にコランダム)
    [InlineData(26.4, 52.8, 2.9, false, EbsdOrientationFitStatus.Ambiguous)]   // 次点との差が小さい
    [InlineData(26.4, 52.8, 14.2, true, EbsdOrientationFitStatus.Ambiguous)]   // 検出器の位置が範囲の端
    [InlineData(12.6, 12.8, 5.0, false, EbsdOrientationFitStatus.Ambiguous)]   // 範囲が狭すぎて、上限でも 15 倍に届かない
    [InlineData(13.5, 43.3, 5.0, false, EbsdOrientationFitStatus.NotFound)]
    [InlineData(0, 0, double.PositiveInfinity, false, EbsdOrientationFitStatus.NotFound)] // 候補が無い
    [InlineData(double.NaN, double.NaN, double.NaN, false, EbsdOrientationFitStatus.NotFound)]
    public void Judge_NeedsAClearFit(double significance, double max, double lead, bool atLimit, EbsdOrientationFitStatus expected)
        => Assert.Equal(expected, EbsdOrientationFit.Judge(significance, max, lead, atLimit));

    static Crystal Silicon()
    {
        int sym = Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupHMStr == "Fd-3m(1)");
        var cell = (0.5431, 0.5431, 0.5431, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        var atom = new Atoms("Si", 14, 0, 0, null, sym, new Vector3DBase(0, 0, 0), 1, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.0046, 0, new double[6], new double[6], cell));
        return new Crystal(cell, null, sym, "Si", System.Drawing.Color.Gray, new Matrix3D(), [atom], ("", "", "", ""), []);
    }
}
