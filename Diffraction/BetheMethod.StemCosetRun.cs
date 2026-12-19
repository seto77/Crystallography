using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Drawing;
using System.Linq;
using System.Runtime.ExceptionServices;
using System.Threading;

namespace Crystallography;

/// <summary>261219Cl 新規: STEM の剰余類の方法 (BetheMethod.StemCoset.cs) を RunSTEM の 1 つの方法として使うための計画 (受理のとき) と実行 (ワーカー)。
/// 条件は受理のときにすべて決めて固定する。製品の経路は研究用の環境変数 RECIPRO_STEM_COSET_* を見ない</summary>
public partial class BetheMethod
{
    /// <summary>261219Cl 追加: 剰余類の方法で走る条件 (RunSTEM が受理のときに決める)</summary>
    /// <param name="Labels">1 回に解く行列の大きさの見積もり</param>
    /// <param name="Workers">同時に解く剰余類の数 (並列の本数とメモリの予算から)</param>
    /// <param name="MissingFolzAngle">像に効くのに基底に入っていない第 1 ラウエ帯の輪の角 (rad)。無ければ NaN</param>
    private sealed record StemCosetPlan(StemDirectionGrid Grid, double PMax, int HolzLayers, bool Thermal, StemTdsKernel Kernel, int Labels, int Workers, string MemoryDetail, double MissingFolzAngle);

    /// <summary>剰余類の方法で走るときの条件 (RunSTEM の複製だけが持つ)。null なら従来の方法</summary>
    private StemCosetPlan? stemCosetPlan;

    /// <summary>Auto が従来の方法を選んだ理由 (RunSTEM の複製だけが持つ)</summary>
    private string stemMethodReason = "";
    private StemCosetObstacle stemMethodObstacle;

    /// <summary>261219Cl 追加: <see cref="RunSTEM"/> がどの方法で計算するかを、計算せずに調べる (画面と MCP の案内・注記のため。値の誤りは RunSTEM と同じ例外)。
    /// options.AngularStep は必ず数で渡す。空きメモリも見るので、実際の計算までに変わることがある (使った方法は結果の Method)</summary>
    /// <param name="images">像の数 (厚さ × 焦点)</param>
    /// <param name="pixels">1 枚の画素の数</param>
    public StemMethodForecast ForecastStemMethod(StemCalculationOptions options, double voltage, Matrix3D baseRotation, double convergenceAngle, int images, int pixels,
        Solver solver = Solver.Auto, int thread = 0, bool edx = false, StemTdsKernel? tdsKernel = null)
    {
        ArgumentNullException.ThrowIfNull(options);
        if (options.Method == StemMethod.Conventional) return new(StemMethod.Conventional, StemCosetObstacle.None, "", 0, 0, double.NaN);
        if (double.IsNaN(options.AngularStep)) throw new ArgumentException("The angular step must be given.", nameof(options));
        var w = (BetheMethod)MemberwiseClone();
        (w.AccVoltage, w.BaseRotation) = (voltage, new Matrix3D(baseRotation));
        var (plan, obstacle, reason) = w.PlanStemCoset(options, convergenceAngle, solver, thread, edx, false, tdsKernel, images, pixels);
        return plan == null ? new(StemMethod.Conventional, obstacle, reason, 0, 0, double.NaN)
            : new(StemMethod.Coset, StemCosetObstacle.None, "", plan.Grid.CosetCount, plan.Labels, Math.Asin(Math.Min(1, plan.PMax * UniversalConstants.Convert.EnergyToElectronWaveLength(voltage))));
    }

    /// <summary>剰余類の方法の基底の半径 (nm⁻¹) の既定の下限。収束の円の外に 20 nm⁻¹ の余裕をとり、30 を下回らない
    /// (200 kV・25 mrad で 30。Si [001]・B = 0.5 Å²・40 nm までの BF・ABF・LAADF が凍結フォノンのコヒーレントな像と 1 % 以内で一致した値)</summary>
    private static double DefaultStemCosetPMax(double convergenceRadius) => Math.Max(30, convergenceRadius + 20);

    /// <summary>第 1 ラウエ帯 (FOLZ) の輪が像に効くとき、基底の半径を輪の半径の何倍まで広げるか。静止格子の Si [001]・200 kV・40 nm で、
    /// 30 nm⁻¹ (輪の 0.76 倍) では BF が 4.7 % 過大、1.26 倍では 1.5 倍との差が画素でも 0.2 % 以下</summary>
    private const double StemCosetFolzMargin = 1.25;

    /// <summary>FOLZ の輪まで基底を広げる条件: 輪での熱振動の減衰 exp(−B p²/2) (強度) がこれ以上。0.2 で BF の誤差が約 1 %。
    /// 室温の結晶 (Si の B = 0.5 Å² で 0.02) では輪が弱く、広げなくてよい</summary>
    private const double StemCosetFolzDamping = 0.2;

    /// <summary>剰余類の方法で解く行列の大きさの上限 (Auto と、FOLZ の輪まで広げるかの判定)。これを超えると固有値の問題 1 つに 1 分以上かかる</summary>
    private const int StemCosetAutoMaxLabels = 2500;

    /// <summary>HOLZ の投影を方向の格子に乗せるために、方向の数が増えてよい倍率</summary>
    private const double StemCosetGridGrowth = 4;

    /// <summary>剰余類の方法の TDS の深さの周波数の上限 f。全部を入れた像との差は 0.08 % 以下</summary>
    private const int StemCosetTdsMaxFrequency = 1;

    /// <summary>剰余類の方法が使えるかを調べて条件を決める。使えなければ Plan は null で、理由を英語で返す (指定の値そのものの誤りは例外)。
    /// RunSTEM の複製 (電圧・向き・結晶・設定を入れた後) で呼ぶ。
    /// <para>検出器の角では方法を変えない: Si [001]・200 kV・40 nm の 65–120 mrad で、凍結フォノンに対する合計は剰余類 +1 %・従来 −8 %、像の形の差も剰余類のほうが小さい (261219)。
    /// 弾性の像が基底の半径で切れる (30 nm⁻¹ = 75 mrad) のは従来の方法も同じで (N80 の 90–120 mrad の弾性は 3 %)、結果の要約に書く</para></summary>
    private (StemCosetPlan? Plan, StemCosetObstacle Obstacle, string Reason) PlanStemCoset(StemCalculationOptions options, double convergenceAngle, Solver solver, int thread, bool edx,
        bool conventionalBasis, StemTdsKernel? kernel, int images, int pixels)
    {
        // 指定の値の誤り (方法の選び方とは別に断る)
        if (!Enum.IsDefined(options.Method)) throw new ArgumentOutOfRangeException(nameof(options), options.Method, "Unknown STEM method.");
        if (options.HolzLayers is < 0 or > 8) throw new ArgumentOutOfRangeException(nameof(options), options.HolzLayers, "HolzLayers must be between 0 and 8.");
        if (!double.IsNaN(options.AngularStep) && !(options.AngularStep > 0 && options.AngularStep < convergenceAngle)) throw new ArgumentOutOfRangeException(nameof(options), options.AngularStep, "AngularStep must be positive and smaller than the convergence angle (or NaN).");
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
        double conv = Math.Sin(convergenceAngle) / lambda;
        if (!double.IsNaN(options.PMax) && !(options.PMax >= conv && options.PMax < 0.5 * kvac))
            throw new ArgumentOutOfRangeException(nameof(options), options.PMax, FormattableString.Invariant($"PMax must be between the radius of the probe aperture ({conv:g4} nm^-1) and half the wave number ({0.5 * kvac:g4} nm^-1), or NaN."));

        bool auto = options.Method == StemMethod.Auto;
        if (edx) return (null, StemCosetObstacle.Edx, "STEM-EDX is calculated with the conventional method");
        if (!NativeWrapper.Enabled) return (null, StemCosetObstacle.NoNativeLibrary, "the native library is not available");
        if (conventionalBasis) return (null, StemCosetObstacle.ConventionalSettings, "the HOLZ basis options apply to the conventional method only");
        if (kernel == StemTdsKernel.Midpoint) return (null, StemCosetObstacle.ConventionalSettings, "the midpoint TDS kernel belongs to the conventional method");
        if (solver != Solver.Auto) return (null, StemCosetObstacle.ConventionalSettings, "a solver was specified for the conventional method");
        if (UseNonLocalAbsorption) return (null, StemCosetObstacle.NonLocalAbsorption, "non-local absorption is not supported by the coset method");
        if ((new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12) return (null, StemCosetObstacle.TiltedSurface, "the specimen surface is not normal to the beam");
        if (Crystal.Atoms.Any(a => a.Occ != 0 && a.Dsf is { UseIso: false, IsZero: false })) return (null, StemCosetObstacle.AnisotropicDisplacement, "anisotropic displacement parameters are not supported by the coset method");

        double step = options.AngularStep;
        if (double.IsNaN(step)) // 渡された方向の格子 (一辺 w 点) の、中央の行の隣どうしの間隔
        {
            int width = (int)Math.Sqrt(BeamDirections!.Length), c = width / 2;
            if (width < 2 || BeamDirections[c * width + c - 1] is not { } left || BeamDirections[c * width + c] is not { } right) return (null, StemCosetObstacle.UnknownAngularStep, "the angular step of the direction grid is unknown");
            step = Math.Asin(Math.Min(1, Math.Abs(right.X - left.X)));
        }
        if (!(step > 0)) return (null, StemCosetObstacle.UnknownAngularStep, "the angular step is not positive");
        var grid = StemDirectionGrid.Create(Crystal, BaseRotation!, AccVoltage, convergenceAngle, step, maxGrowth: StemCosetGridGrowth);
        if (grid == null) return (null, StemCosetObstacle.NotZoneAxis, "the beam is not parallel to a low-index zone axis");
        int layers = options.HolzLayers;
        if (layers > 0 && !grid.HolzAligned) // 入射方向の間の、HOLZ を介した干渉項が欠ける。Coset の指定でも断る (0 層なら使える)
            return (null, StemCosetObstacle.HolzOffGrid, (grid.C1Rational == null || grid.C2Rational == null ? "the HOLZ reflections do not fall on a common direction grid for this zone axis" : "a direction grid common to the HOLZ reflections would need too many directions")
                + (auto ? "" : " (set the number of HOLZ layers to 0 to use the projected potential)"));

        // 基底の半径。熱振動が弱く FOLZ の輪が効くときは輪の外まで広げる (行列が大きくなりすぎるなら広げず、結果の要約に書く)
        double area = Math.Abs(grid.B1.X * grid.B2.Y - grid.B1.Y * grid.B2.X);
        double Labels(double p) => Math.PI * p * p / area * (2 * layers + 1); // 行列の大きさ = (基底の円の面積 / ZOLZ の胞の面積) × 層の数
        double pBase = DefaultStemCosetPMax(conv), pMax = double.IsNaN(options.PMax) ? pBase : options.PMax;
        double spacing = Math.Abs((BaseRotation! * Crystal.MatrixInverseTransposed * grid.H3).Z); // 層の間隔 ν。FOLZ の輪: √(k² − p²) = √(k² − K²) − ν
        double z = Math.Sqrt(kvac * kvac - conv * conv) - spacing, folz = layers > 0 && z > 0 ? Math.Sqrt(kvac * kvac - z * z) : double.NaN;
        double biso = Crystal.Atoms.Where(a => a.Occ != 0).Select(a => a.Dsf.IsZero || !(a.Dsf.Biso > 0) ? 0 : a.Dsf.Biso).DefaultIfEmpty(0).Min();
        bool folzMatters = folz > pMax && Math.Exp(-biso * folz * folz / 2) >= StemCosetFolzDamping;
        if (folzMatters && double.IsNaN(options.PMax) && StemCosetFolzMargin * folz is var wide && wide < 0.5 * kvac && Labels(wide) <= StemCosetAutoMaxLabels) (pMax, folzMatters) = (wide, false);
        if (!(pMax < 0.5 * kvac)) return (null, StemCosetObstacle.LowVoltage, "the accelerating voltage is too low for the coset method");

        // 大きさとメモリ。1 つの剰余類は parts 個の ZOLZ の剰余類に分かれ、出口の p はその全部で共通
        double labels = Labels(pMax), zolz = Math.PI * pMax * pMax / area;
        if (auto && labels > StemCosetAutoMaxLabels) return (null, StemCosetObstacle.TooManyBeams, FormattableString.Invariant($"the coset method would need about {labels:f0} beams per coset"));
        bool thermal = Crystal.Atoms.Any(a => a.Occ != 0 && !a.Dsf.IsZero && a.Dsf.Biso > 0);
        int parts = layers > 0 ? Math.Max(1, (int)Math.Round((double)grid.M1 * grid.M2 / grid.CosetCount)) : 1;
        int species = Crystal.Atoms.Where(a => a.Occ != 0).Select(a => (a.AtomicNumber, a.Dsf?.Biso ?? 0)).Distinct().Count();
        double exitP = zolz * parts, members = Math.Max(1, (double)grid.IncidentCount / grid.CosetCount), series = 16.0 * images; // images = 厚さ × 焦点
        // 固有分解 (行列・固有ベクトル・逆行列と作業領域) と TDS の行列の積 (W・W C・C†W C・S) の大きいほう + 部分ごとに残す固有ベクトル + 出口の核 + 出口の振幅と像の Fourier 係数
        double perWorker = 16 * labels * labels * ((thermal ? 8 : 6) + parts) + (thermal ? 8 * exitP * exitP * (species * (layers + 1) + species + 2) : 0) + series * (exitP * members + 2 * members * members);
        double shared = series * 2 * 4 * grid.IncidentCount + 5 * 8.0 * images * pixels; // 像の Fourier 係数 (q の数は入射方向の約 4 倍) と像
        var (total, free) = PhysicalMemory();
        double reserve = Math.Max(2L << 30, 0.15 * total), budget = Math.Min(total / 2.0, free - reserve) - shared;
        if (thread <= 0) thread = Environment.ProcessorCount;
        int workers = (int)Math.Min(thread, Math.Floor(budget / perWorker));
        string memory = FormattableString.Invariant($"estimate {perWorker / 1e9:f2} GB per worker, budget {budget / 1e9:f1} GB (total {total / 1e9:f1}, free {free / 1e9:f1})");
        if (workers < 1) return (null, StemCosetObstacle.Memory, $"not enough memory for the coset method ({memory})");
        return (new StemCosetPlan(grid, pMax, layers, thermal, kernel ?? StemTdsKernel.Momentum, (int)Math.Ceiling(labels), workers, memory, folzMatters ? Math.Asin(folz / kvac) : double.NaN), StemCosetObstacle.None, "");
    }

    /// <summary>剰余類の方法の STEM のワーカー (RunSTEM の複製で走る)。結果は完了の直前に 1 度だけ、元のインスタンスへ公開する</summary>
    private void StemCosetDoWork(DoWorkEventArgs e, int thread, double cs, double delta, double convergenceAngle, double detAngleInner, double detAngleOuter,
        double[] thicknesses, double[] defocusses, Size imageSize, double resolution, double sourceSize, long runId)
    {
        var plan = stemCosetPlan!;
        if (thread <= 0) thread = Environment.ProcessorCount;
        string label = FormattableString.Invariant($"coset method, {plan.Workers} threads");
        void report(double fraction) => bwSTEM.ReportProgress((int)(1E6 * fraction), new StemProgressInfo(StemStage.CosetMatrix, fraction, label));
        report(0);
        // 落とす状態の閾値は、いちばん薄い厚さに比例して下げる (TDS の強度は厚さに比例し、落とした分の相対誤差は薄いほど大きい。1 nm の Si の 80–250 mrad で 1.2e-3 だった)
        var settings = new StemCosetSettings(ExactKernel: plan.Kernel == StemTdsKernel.Momentum);
        settings = settings with { Prune = settings.Prune * Math.Min(1, thicknesses.Where(t => t > 0).DefaultIfEmpty(4).Min() / 4) };
        StemCosetResult? r;
        try
        {
            r = StemCosetCore(plan.Grid, plan.PMax, AccVoltage, cs, delta, imageSize, resolution, sourceSize, BaseRotation!, thicknesses, defocusses, convergenceAngle, [(detAngleInner, detAngleOuter)],
                thread, plan.HolzLayers, plan.PMax, plan.HolzLayers, plan.Thermal, StemCosetTdsMaxFrequency, settings, plan.Workers, () => bwSTEM.CancellationPending, x => report(0.95 * x)); // 残りの 5 % は像の合成
        }
        catch (AggregateException ex) when (ex.InnerExceptions.Count > 0) { ExceptionDispatchInfo.Capture(ex.InnerExceptions[0]).Throw(); throw; } // 並列のループの中の例外は、最初の 1 つを元の型で渡す
        if (r is null || bwSTEM.CancellationPending) { e.Cancel = true; return; }
        report(1);

        int pixels = imageSize.Width * imageSize.Height;
        var ela = r.ImageEla;
        var tds = r.ImageTdsByDetector?[0] ?? [.. thicknesses.Select(_ => defocusses.Select(_ => new double[pixels]).ToArray())];
        var clamp = ClampStemImages(ela, tds);
        var both = ela.Select((x, t) => x.Select((y, d) => { var v = new double[pixels]; for (int i = 0; i < pixels; i++) v[i] = y[i] + tds[t][d][i]; return v; }).ToArray()).ToArray();

        // 真空で検出器に入る入射方向の数 (像と同じ格子。角は従来と同じく sin θ で比べる)
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), inner2 = Math.Pow(Math.Sin(detAngleInner), 2), outer2 = Math.Pow(Math.Sin(detAngleOuter), 2);
        int vacuum = 0;
        for (int n = 0; n < plan.Grid.Points.Length; n++)
            if (plan.Grid.Incident[n] && plan.Grid.Directions[n] is var d && d.X * d.X + d.Y * d.Y is var s2 && s2 >= inner2 && s2 < outer2) vacuum++;

        var summary = new StemCosetSummary(plan.Kernel, plan.Thermal, plan.HolzLayers, Math.Min(StemCosetTdsMaxFrequency, 3 * plan.HolzLayers), plan.PMax, Math.Asin(Math.Min(1, plan.PMax * lambda)), detAngleInner, detAngleOuter,
            r.IncidentCount, r.CosetCount, r.SolvedCosets, r.SymmetryOrder, r.EigenCount, r.BlockMin, r.BlockMax, r.StatesKept, plan.Grid.EffectiveStep, plan.Grid.RequestedStep, plan.Grid.Zone, plan.MissingFolzAngle,
            plan.Thermal ? double.NaN : r.MaxFluxError, plan.Workers, r.EvdSeconds, r.TdsSeconds, r.TotalSeconds, r.Detail);
        if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
        Volatile.Write(ref (stemOwner ?? this)._resultStem, new StemSimulationResult
        {
            RunId = runId,
            Size = imageSize,
            Resolution = resolution,
            Thicknesses = [.. thicknesses],
            Defocusses = [.. defocusses],
            Rotation = new Matrix3D(BaseRotation!),
            ImageEla = new StemImageStack(imageSize, ela),
            ImageTDS = new StemImageStack(imageSize, tds),
            ImageBoth = new StemImageStack(imageSize, both),
            EdxSignals = [],
            QIndices = [],
            QEntryCounts = [],
            // I(−q) = I(q)* の残差は測っていない (NaN)。像の虚部 / 実部は弾性と TDS を合わせた最大。最小の画素は光源のぼかしの後の値
            ReferenceQuality = new StemReferenceQuality(double.NaN, double.NaN, double.NaN, double.NaN, clamp.Where(c => !c.Tds).Min(c => c.MinBeforeClamp), clamp.Where(c => c.Tds).Min(c => c.MinBeforeClamp), r.MaxImaginaryRatio, r.MaxImaginaryRatio),
            IncidentDirectionCount = r.IncidentCount,
            VacuumFraction = (double)vacuum / r.IncidentCount,
            VacuumDirectionCount = vacuum,
            ClampStats = clamp,
            Method = StemMethod.Coset,
            Coset = summary,
            PathDetail = plan.MemoryDetail,
            Run = new RunInfo(stemConditions!, r.BlockMax, "", $"native ({NativeWrapper.LoadedNativeLibrary})", "", summary.SettingsText, Array.AsReadOnly([.. new[] { summary.TdsKernelNotDefault }.Where(x => x != "")])),
        });
    }

    /// <summary>261219Cl 追加 (StemDoWorkCore の中の処理を関数にした): 弾性・TDS の像の負の画素を 0 にし、直前の最小・最大・負の画素の割合・平均の増分を像ごとに返す</summary>
    private static StemClampStats[] ClampStemImages(double[][][] ela, double[][][] tds)
    {
        var stats = new List<StemClampStats>();
        for (int t = 0; t < ela.Length; t++)
            for (int d = 0; d < ela[t].Length; d++)
                foreach (var (img, isTds) in new[] { (ela[t][d], false), (tds[t][d], true) })
                {
                    double mn = double.PositiveInfinity, mx = double.NegativeInfinity, increment = 0;
                    int negative = 0;
                    for (int i = 0; i < img.Length; i++)
                    {
                        var v = img[i];
                        if (v < mn) mn = v;
                        if (v > mx) mx = v;
                        if (v < 0) { negative++; increment -= v; img[i] = 0; }
                    }
                    stats.Add(new StemClampStats(t, d, isTds, mn, mx, (double)negative / img.Length, increment / img.Length));
                }
        return [.. stats];
    }
}
