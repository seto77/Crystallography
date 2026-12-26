using System;
using System.ComponentModel;
using System.Linq;
using System.Numerics;
using System.Runtime.ExceptionServices;
using System.Threading.Tasks;

namespace Crystallography;

public partial class BetheMethod
{
    /// <summary>261223Cl 追加: STEM を実空間の方法 (<see cref="StemMultislice"/>) で計算するか (RunSTEM の複製だけが持つ)</summary>
    private bool stemMultislice;
    /// <summary>261225Cl 追加: 実空間の方法の進め方 (RunSTEM の複製だけが持つ)</summary>
    private StemMultisliceOptions stemMultisliceHow = new();
    /// <summary>261225Cl 追加: 指定に合わせた進め方。刻みが 0 (自動) なら、粗い方向で解いて補間する。正の値なら、確かめのために、その刻みのすべての方向をそのまま解く</summary>
    private static StemMultisliceOptions StemHow(StemCalculationOptions options) => options.How ?? (options.AngularStep == 0 ? new() : new() { NodeSpacing = 0, FineStep = false });

    /// <summary>261225Cl 追加: 層ごとの計算で行列共有ができない理由。どれも、入射方向別の方法だけの設定が指定されたとき (黙って無視しない)</summary>
    private (StemCosetObstacle Obstacle, string Reason) StemLayerObstacle(Solver solver, bool conventionalBasis, StemTdsKernel? kernel, bool rawIq)
        => conventionalBasis ? (StemCosetObstacle.ConventionalSettings, "the HOLZ basis options apply to the per-direction method only")
            : rawIq ? (StemCosetObstacle.ConventionalSettings, "the Fourier coefficients of the EDX images (CaptureRawIq) are kept by the per-direction method only")
            : kernel != null ? (StemCosetObstacle.ConventionalSettings, "the TDS kernel is a setting of the per-direction method")
            : solver != Solver.Auto ? (StemCosetObstacle.ConventionalSettings, "a solver was specified for the per-direction method")
            : (new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12 ? (StemCosetObstacle.TiltedSurface, "the shared-matrix method takes the surfaces of the specimen as perpendicular to the beam; their direction cannot be given")
            : (StemCosetObstacle.None, "");

    /// <summary>261225Cl 追加: 層の取り方の要約。面は、ビームの来る側を向く、公約数の無い指数にする (層の計算の中では、ビームの進む側を向く (0 0 -2) など)</summary>
    private static StemLayerSummary LayerSummary(StemStack stack)
    {
        var (h, k, l) = stack.Plane; int common = (int)BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(h, k), l);
        return new((-h / common, -k / common, -l / common), stack.Tilt, stack.Period, stack.Layers.Length, stack.Limited);
    }

    /// <summary>261223Cl 追加: 実空間の方法 (<see cref="StemMultislice"/>) による STEM のワーカー (RunSTEM の複製で走る)</summary>
    private void StemMultisliceDoWork(DoWorkEventArgs e, StemInput input)
    {
        int threads = input.Threads > 0 ? input.Threads : Environment.ProcessorCount, signals = 1 + input.Ions.Length, nt = input.Thicknesses.Length, nf = input.Defocusses.Length; var options = new ParallelOptions { MaxDegreeOfParallelism = threads };
        double lambda = input.WaveLength, aperture = Math.Sin(input.Convergence) / lambda; var ring = (Inner: Math.Sin(input.Inner) / lambda, Outer: Math.Sin(input.Outer) / lambda);
        string label = FormattableString.Invariant($"{threads} threads"); void report(double x) => bwSTEM.ReportProgress((int)(1E6 * x), new StemProgressInfo(StemStage.Multislice, x, label));
        Complex Lens((double X, double Y) k, (double X, double Y) kq, double defocus) // ほかの方法と同じ式
        {
            double k2 = k.X * k.X + k.Y * k.Y, kq2 = kq.X * kq.X + kq.Y * kq.Y, blur = Math.PI * lambda * input.Delta * (kq2 - k2);
            return Complex.FromPolarCoordinates(Math.Exp(-blur * blur / 2), -Math.PI * lambda * ((k2 - kq2) * defocus + input.Cs * lambda * lambda * (k2 * k2 - kq2 * kq2) / 2));
        }
        report(0);
        try
        {
            // 1. 像の Fourier 係数
            var how = stemMultisliceHow with { Ladder = stemMultisliceHow.Ladder with { Symmetric = StemUseSymmetry }, CopyEntries = StemUseSymmetry, FreeMemory = StemPhysicalMemoryForTest?.Invoke().free ?? 0 }; var stack = how.Stack(Crystal, BaseRotation!, AccVoltage, pinnedRunSettings?.Ion ?? ElasticIonModel); var symmetry = stack.Symmetry(); if (!StemUseSymmetry) symmetry = symmetry[..1];
            var grid = StemIncidentGrid.ForStep(stack, aperture, stemRequestedStep > 0 ? stemRequestedStep : input.Convergence / 3, symmetry); var settings = StemSiteSettings.For(stack, AccVoltage, ring.Outer, aperture, input.Thicknesses.Max(), ring.Inner);
            var s = new StemMultislice(stack, AccVoltage, settings, grid, symmetry, [ring], [.. input.Thicknesses.Select(t => stack.Exits(t))], input.Defocusses, Lens, threads: threads, cancelled: () => bwSTEM.CancellationPending, report: x => report(0.95 * x), channels: input.Ions, how: how); grid = s.Grid; // 261225Cl: 自動では、もっと細かい格子に替わる

            // 2. 像。位置 r の強度 = Σ_Q F(Q) e^{2πi Q·r}、r = (画素の幅 × (x − 幅/2), −画素の幅 × (y − 高さ/2)) + 単位胞の中心。F(−Q) = F(Q)* なので、(h, k) の半分を 2 倍して足す。
            //  x と y の指数関数に分けて行列の積にし、行を少しずつ区切って求める
            int width = input.Size.Width, height = input.Size.Height, done = 0; const int strip = 64; double pixel = input.Resolution; var center = (BaseRotation! * (Crystal.A_Axis! + Crystal.B_Axis! + Crystal.C_Axis!) / 2).ToPointD;
            int[] half = [.. Enumerable.Range(0, s.Q.Length).Where(i => s.Index[i].H > 0 || s.Index[i].H == 0 && s.Index[i].K >= 0)]; int n = half.Length;
            var column = new Complex[checked(n * width)]; Parallel.For(0, width, options, x => { for (int i = 0; i < n; i++) column[x * n + i] = Complex.FromPolarCoordinates(1, 2 * Math.PI * s.Q[half[i]].X * pixel * (x - width / 2.0)); });
            double[] Image(Complex[] f)
            {
                var image = new double[height * width]; var row = new Complex[n * strip]; var product = new Complex[strip * width];
                for (int y0 = 0; y0 < height; y0 += strip)
                {
                    if (bwSTEM.CancellationPending) throw new OperationCanceledException();
                    int rows = Math.Min(strip, height - y0);
                    for (int i = 0; i < n; i++)
                    {
                        var (qx, qy) = s.Q[half[i]]; var c = (s.Index[half[i]] == (0, 0) ? 1 : 2) * SourceSizeEnvelope(input.SourceSize, qx * qx + qy * qy) * f[half[i]] * Complex.FromPolarCoordinates(1, 2 * Math.PI * (qx * center.X + qy * center.Y));
                        for (int y = 0; y < rows; y++) row[i * rows + y] = c * Complex.FromPolarCoordinates(1, -2 * Math.PI * qy * pixel * (y0 + y - height / 2.0));
                    }
                    StemMeanWaves.Gemm(NativeWrapper.GemmOperation.Normal, rows, width, n, row, rows, column, n, 0, product, rows);
                    for (int y = 0; y < rows; y++) for (int x = 0; x < width; x++) image[(y0 + y) * width + x] = product[x * rows + y].Real;
                }
                return image;
            }
            double[][][][] Images(Complex[][][][] f)
            {
                double[][][][] images = [.. Enumerable.Range(0, signals).Select(_ => Enumerable.Range(0, nt).Select(_ => new double[nf][]).ToArray())];
                Parallel.For(0, signals * nt * nf, options, i => { var (c, t, d) = (i / (nt * nf), i / nf % nt, i % nf); images[c][t][d] = Image(f[c][t][d]); report(0.95 + 0.05 * System.Threading.Interlocked.Increment(ref done) / (2 * signals * nt * nf)); });
                return images;
            }
            var (coherent, diffuse) = (Images(s.Elastic), Images(s.Diffuse)); bool scatters = s.Scatters;
            // 走査で平均した強度に対する、乱数による標準誤差の目安の割合
            double[][] error = [.. Enumerable.Range(0, signals).Select(c => Enumerable.Range(0, nt).Select(t => s.Error[c][t] is var v && v == 0 ? 0 : s.Mean(s.Elastic[c][t][0]) + s.Mean(s.Diffuse[c][t][0]) is > 0 and var sum ? v / sum : double.NaN).ToArray())];

            // 3. 結果
            var clamp = ClampStemImages(coherent[0], diffuse[0]);
            if (scatters) for (int c = 1; c < signals; c++) for (int t = 0; t < nt; t++) for (int f = 0; f < nf; f++) for (int i = 0; i < coherent[c][t][f].Length; i++) coherent[c][t][f][i] += diffuse[c][t][f][i]; // 電離は、2 つの分の和にしてから、負の画素を 0 にする
            StemSignalMap[] edx = [.. input.Ions.Select((_, c) => BuildStemSignal(input, c, coherent[c + 1], 0, 0, 0, diffuse: scatters ? diffuse[c + 1] : null, error: how.FrozenPhonons ? error[c + 1] : null))];
            double vacuum = 0; int counted = 0; for (int i = 0; i < grid.Points.Length; i++) if (grid.DetectorWeight(i, i, grid.Q[i], ring.Inner, ring.Outer) is > 1e-9 and var v) { vacuum += v; counted++; } // 真空で検出器に入る方向
            string directions = FormattableString.Invariant($"{grid.Points.Length} directions on the reciprocal lattice of the layers ({grid.M1} x {grid.M2} per cell)");
            string detail = FormattableString.Invariant($"{input.Model.Approximation}, {stack.Layers.Length} layers per {stack.Period:g5} nm; {directions}, solved at {s.Directions} directions ({s.Solved} groups; {s.Symmetry.Length} symmetry operations; {s.Entries.Solved} x {s.Entries.Turns} heights of the entrance surface); wave numbers up to {settings.Band:f0} nm-1 (incident waves {settings.WaveBand:f0} nm-1)")
                + (s.ExitDetail != "" ? "; " + s.ExitDetail : s.Exit is { } x ? FormattableString.Invariant($"; random runs through {x.Cells1} x {x.Cells2} cells ({x.N1} x {x.N2} points): ") + string.Join(", ", x.Surfaces.Where(y => y != null).Select(y => FormattableString.Invariant($"{y!.Runs} (up to {y.Depth} layers)"))) : "")
                + (scatters && how.FrozenPhonons ? "; estimated random error of the mean intensity " + string.Join(", ", input.Thicknesses.Select((t, i) => FormattableString.Invariant($"{(double.IsNaN(error[0][i]) ? "not known" : $"{(100 * error[0][i]).ToString("f2", System.Globalization.CultureInfo.InvariantCulture)} %")} ({t:g4} nm)"))) : "") + FormattableString.Invariant($"; exit waves {s.ExitSeconds:f1} s, incident waves {s.MeanSeconds:f1} s") + (stack.Limited == "" ? "" : "; the thermal vibration was limited to B = 20 A2 for " + stack.Limited);
            report(1);
            e.Result = new StemSimulationResult(input, coherent[0], diffuse[0], edx, grid.Points.Length, counted, grid.Step, vacuum, 1 / grid.Full)
            {
                QIndices = [], QEntryCounts = [], ClampStats = clamp, PathDetail = detail, LatticeAligned = true, DirectionGrid = directions, Layers = LayerSummary(stack) with { SolvedDirections = s.Directions, SolvedStep = s.SolvedStep, Interpolated = s.Interpolated }, StatisticalError = scatters && how.FrozenPhonons ? error[0] : [],
                ReferenceQuality = new StemReferenceQuality(double.NaN, double.NaN, double.NaN, double.NaN, clamp.Where(c => !c.Tds).Min(c => c.MinBeforeClamp), clamp.Where(c => c.Tds).Min(c => c.MinBeforeClamp), 0, 0),
                Run = new RunInfo(stemConditions!, 0, "", NativeWrapper.LoadedNativeLibrary is { Length: > 0 } library ? $"native ({library})" : "managed", "", detail, []),
            };
        }
        catch (OperationCanceledException) { e.Cancel = true; }
        catch (AggregateException ex) when (ex.InnerExceptions.Count > 0)
        {
            if (bwSTEM.CancellationPending) e.Cancel = true; else ExceptionDispatchInfo.Capture(ex.Flatten().InnerExceptions[0]).Throw();
        }
    }
}
