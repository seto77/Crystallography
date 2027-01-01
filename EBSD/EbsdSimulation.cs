#region using
using System;
using System.Collections.Generic;
using System.IO.Compression;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using V3 = OpenTK.Mathematics.Vector3d;
using M3 = OpenTK.Mathematics.Matrix3d;
#endregion

namespace Crystallography;

/// <summary>261220Cl 追加: <see cref="EbsdSimulation"/> の計算の条件。既定は画面 (FormEBSD) の起動時の値と同じ</summary>
public sealed record EbsdSimulationConditions
{
    /// <summary>検出器の幾何。試料の傾斜 (<see cref="EbsdDetectorGeometry.SampleTilt"/>) もここに入る</summary>
    public EbsdDetectorGeometry Detector { get; init; } = DefaultDetector();
    /// <summary>加速電圧 [kV]</summary>
    public double VoltageKeV { get; init; } = 20;
    /// <summary>ビームの数 (1 方向あたりの Bloch 波の最大数)</summary>
    public int Beams { get; init; } = 32;
    /// <summary>マスターパターンの一辺の分割数</summary>
    // public int GridSize { get; init; } = 256; // 261223Cl 変更前
    public int GridSize { get; init; } = 384; // 261223Cl 変更: 画面の既定に合わせる
    /// <summary>モンテカルロの入射電子の数</summary>
    // public int IncidentElectrons { get; init; } = 10_000_000; // 261223Cl 変更前
    public int IncidentElectrons { get; init; } = 5_000_000; // 261223Cl 変更: 画面の既定に合わせる
    /// <summary>電子の追跡を打ち切るエネルギー [keV]</summary>
    public double CutOffKeV { get; init; } = 2;
    public bool UseNonLocalAbsorption { get; init; } = false;
    /// <summary>非局所の源 (熱散漫散乱の背景)</summary>
    public bool IncludeTDSBackground { get; init; } = true;
    /// <summary>蛍光体の応答 max(0, E − この値) で電子に重みをつける [keV]。NaN なら重みなし</summary>
    public double PhosphorDeadKeV { get; init; } = 2;
    /// <summary>エネルギー損失に伴うコントラストの減衰 [keV] (<see cref="EbsdPatternComposer.CoherenceLossDecayKeV"/>)。NaN なら減衰なし</summary>
    public double CoherenceLossDecayKeV { get; init; } = 0.8;

    /// <summary>画面の起動時の検出器 (傾斜 90°、中心 (0, −35, 30) mm、400 × 400 画素、0.1 mm/画素、左右反転のチェックなし)</summary>
    public static EbsdDetectorGeometry DefaultDetector(double sampleTiltDeg = -70)
        => new(Math.PI / 2, 0, -35, 30, 0.1, 400, 400, -1, sampleTiltDeg * Math.PI / 180);
}

/// <summary>
/// 261220Cl 追加: 動力学的 EBSD パターンの計算を、画面を使わずに一続きで行う (MCP の simulate_ebsd が使う)。
/// 手順と既定は画面 (FormEBSD の「マスターパターンを作成」と、検出器の範囲の描画) と同じ:
/// <para>① モンテカルロで後方散乱電子を作り、エネルギーと深さの格子・射出方向ごとの重みを決める</para>
/// <para>② その格子でマスターパターンを作る (結晶に固定。方位にも検出器にも依存しない)</para>
/// <para>③ 方位ごとに、検出器の画素の格子へ投影して重みつきで足す (<see cref="EbsdPatternComposer.ApplyWeightedModel2"/>)。①② をやり直さないので方位を何個でも描ける</para>
/// <para>⚠ 画面はまだこのクラスを使っていない (同じ部品を画面の側で組み立てている)。手順を変えるときは両方を直すこと。
/// 同じ .rpmp を使えば画面の値 (検出器の画素の格子で書き出す csv) と一致する。モンテカルロは乱数の種を決めていないので、計算し直した 2 回は統計の範囲で一致する</para>
/// </summary>
public sealed class EbsdSimulation
{
    public EbsdSimulationConditions Conditions { get; }
    public MasterPattern MasterPattern { get; }
    public EbsdMonteCarloDistribution Distribution { get; }
    /// <summary>試料から出てきた電子 (打ち切りエネルギーより上)</summary>
    public EbsdBackscatteredElectron[] Electrons { get; }
    /// <summary>マスターパターンの作成条件 (保存の見出し)</summary>
    public MasterPatternFileInfo Info { get; }

    readonly EbsdPatternComposer composer = new();

    EbsdSimulation(EbsdSimulationConditions conditions, MasterPattern masterPattern, EbsdMonteCarloDistribution distribution, EbsdBackscatteredElectron[] electrons, MasterPatternFileInfo info)
        => (Conditions, MasterPattern, Distribution, Electrons, Info) = (conditions, masterPattern, distribution, electrons, info);

    /// <summary>モンテカルロとマスターパターンの構築。元の結晶は書き換えない (B が未設定の席は、写しの中だけで 0.5 Å² とする。<see cref="MasterPattern.AssumedB"/>)</summary>
    /// <param name="threads">並列の本数の上限 (0 以下は全 CPU)。平面の並べ替えなど数秒の部分には効かない</param>
    /// <param name="progress">段の名前と進み (0〜100)。計算の糸から呼ばれる</param>
    /// <exception cref="InvalidOperationException">後方散乱電子が 1 本も無い</exception>
    public static EbsdSimulation Run(Crystal crystal, EbsdSimulationConditions conditions, int threads = 0, Action<string, int>? progress = null,
        string creator = "", CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(crystal);
        ArgumentNullException.ThrowIfNull(conditions);
        if (threads <= 0) threads = Environment.ProcessorCount;

        // ① モンテカルロ (FormEBSD.RunMonteCarloAndSetRangesAsync と同じ)
        const string stageMonteCarlo = "Monte Carlo", stageMaster = "master pattern";
        progress?.Invoke(stageMonteCarlo, 0);
        var mc = new Crystal(crystal); // 写しを作るときに組成と密度も計算される
        mc.FillMissingB();
        var (z, a, valence, j) = MonteCarlo.GetMeanAtomicParameters(mc.Atoms);
        double tilt = conditions.Detector.SampleTilt;
        var monte = new MonteCarlo(z, a, mc.Density, conditions.VoltageKeV, tilt, conditions.CutOffKeV,
            elasticScatteringModel: MonteCarlo.ElasticScatteringModels.MottNistSampler2023,
            inelasticScatteringModel: MonteCarlo.InelasticScatteringModels.DiscreteBulkDiimfpApproximation,
            valenceElectronCount: valence, atoms: mc.Atoms, meanIonizationPotentialEv: j);
        var electrons = EbsdBackscatterSimulator.Run(monte, conditions.IncidentElectrons, conditions.CutOffKeV, M3.CreateRotationX(tilt),
            progress == null ? null : (done, total) => progress(stageMonteCarlo, (int)(95L * done / total)), cancellationToken, threads);
        if (electrons.Length == 0) throw new InvalidOperationException("No backscattered electron left the specimen; no EBSD pattern can be formed.");
        var source = SourceDepths(electrons);
        var (energyLoss, _) = EbsdMonteCarloDistribution.ComputeRangesFromMC(source, conditions.VoltageKeV);
        var pathUpper = EbsdMonteCarloDistribution.ComputePathLengthUpperBound(source, tilt, conditions.Detector);
        var grid = EbsdMonteCarloDistribution.ComputeGridFromRanges(conditions.VoltageKeV, energyLoss, pathUpper);
        cancellationToken.ThrowIfCancellationRequested();
        var distribution = new EbsdMonteCarloDistribution(source, conditions.VoltageKeV, tilt, grid.energies, grid.depths, energyWeightDeadKeV: conditions.PhosphorDeadKeV);
        cancellationToken.ThrowIfCancellationRequested();

        // ② マスターパターン
        progress?.Invoke(stageMaster, 0);
        var request = new EBSD.MasterPatternBuildRequest(crystal, conditions.Beams, grid.energies, grid.depths, conditions.GridSize,
            // BetheMethod.EigenEnabled ? BetheMethod.Solver.Eigen_Eigen : BetheMethod.Solver.Eigen_MKL, threads, // 261231Cl 変更前 (Auto が並列の本数を全 CPU に書き換えていたので、解き方を名指ししていた)
            BetheMethod.Solver.Auto, threads, // 261231Cl 変更
            conditions.UseNonLocalAbsorption, conditions.IncludeTDSBackground);
        var master = BuildMasterPattern(request, progress == null ? null : p => progress(stageMaster, p), cancellationToken);
        var info = MasterPatternFileInfo.FromBuildRequest(request, conditions.VoltageKeV, creator, master);
        (info.McSampleTiltRad, info.McEnergyThresholdKeV, info.McIncidentCount) = (tilt, conditions.CutOffKeV, conditions.IncidentElectrons);
        return new EbsdSimulation(conditions, master, distribution, electrons, info);
    }

    /// <summary>保存したマスターパターン (電子つきの .rpmp) から作る。電圧・ビームの数などの作成条件はファイルのもの、検出器と重みの条件は <paramref name="conditions"/> のもの。
    /// 電子は試料の傾斜ごとに違うので、ファイルの傾斜と <paramref name="conditions"/> の傾斜が違えば <see cref="ArgumentException"/></summary>
    public static EbsdSimulation Load(string path, EbsdSimulationConditions conditions)
    {
        ArgumentNullException.ThrowIfNull(conditions);
        var (master, info, electrons) = MasterPatternFile.Load(path);
        if (electrons.Length == 0) throw new ArgumentException("The file has no backscattered electrons.", nameof(path));
        if (!(Math.Abs(info.McSampleTiltRad - conditions.Detector.SampleTilt) < 1E-9)) throw new ArgumentException("The electrons in the file were calculated for another sample tilt.", nameof(conditions));
        conditions = conditions with
        {
            VoltageKeV = info.BeamEnergyKeV, Beams = info.MaxNumOfBloch, GridSize = master.GridSize, IncidentElectrons = info.McIncidentCount, CutOffKeV = info.McEnergyThresholdKeV,
            UseNonLocalAbsorption = info.UseNonLocalAbsorption, IncludeTDSBackground = info.IncludeTDSBackground
        };
        var distribution = new EbsdMonteCarloDistribution(SourceDepths(electrons), conditions.VoltageKeV, conditions.Detector.SampleTilt, master.Energies, master.Depths, energyWeightDeadKeV: conditions.PhosphorDeadKeV);
        return new EbsdSimulation(conditions, master, distribution, electrons, info);
    }

    /// <summary>マスターパターンを電子と一緒に保存する (EBSD の画面で開ける)</summary>
    public void Save(string path, CompressionLevel compression = CompressionLevel.Fastest) => MasterPatternFile.Save(MasterPattern, path, Info.Clone(), Electrons, compression);

    /// <summary>③ 結晶の方位 (結晶の直交座標 → 試料の座標。<see cref="CrystalOrientation.FromSurface"/>) のパターン。検出器の画素の格子 (行優先、左上から) の値を返す。
    /// 画面の csv の書き出しと同じ量 (規格化・背景の平坦化なし)</summary>
    /// <param name="flattenFwhmPx">1 以上なら、画面の「背景の平坦化」と同じ手順で背景を差し引いた値を返す (ぼかしの FWHM、検出器の画素)。
    /// 縁が暗くならないように外側まで広げて計算し、菊池の変調を含まない背景を引いてから、ぼかした像を引く。値は負にもなる</param>
    /// <param name="detector">270101Cl 追加: 条件とは別の位置・大きさの検出器で描く (方位の当てはめで検出器の位置も動かすとき)。電子は試料の傾斜ごとに違うので、傾斜は条件と同じでなければならない</param>
    /// <param name="background">270101Cl 追加: null でなければ、菊池の変調を含まない滑らかな背景 (方位によらない) を書く。長さは検出器の画素の数。平坦化するときは書かない</param>
    // public double[] Pattern(Matrix3D rotation, double flattenFwhmPx = 0) // 270101Cl 旧シグネチャ
    public double[] Pattern(Matrix3D rotation, double flattenFwhmPx = 0, EbsdDetectorGeometry? detector = null, double[]? background = null)
    {
        // var d = Conditions.Detector; // 270101Cl 変更前
        var d = detector ?? Conditions.Detector;
        if (Math.Abs(d.SampleTilt - Conditions.Detector.SampleTilt) > 1E-9) throw new ArgumentException("The electrons were calculated for another sample tilt.", nameof(detector)); // 270101Cl 追加
        var flatten = flattenFwhmPx >= 1;
        var pad = flatten ? Math.Min((int)(flattenFwhmPx / 2 * 3), Math.Min(d.WidthPx, d.HeightPx) / 2) : 0;
        int width = d.WidthPx + 2 * pad, height = d.HeightPx + 2 * pad; // 両側に同じだけ広げるので、内側の画素の位置は変わらない
        var view = new EbsdRasterView(d.PixelSize / 2, d.PixelSize / 2, 0, 0, d.WidthPx * d.PixelSize / 2, d.HeightPx * d.PixelSize / 2, d.XMirror, d.DetX);
        composer.UpdateTiltCoefficients(d.DetTilt, d.SampleTilt, d.DetY, d.DetZ);
        composer.BuildLookupTable(MasterPattern, rotation, width, height, view);
        composer.BeamEnergyKeV = Conditions.VoltageKeV;
        composer.CoherenceLossDecayKeV = Conditions.CoherenceLossDecayKeV;
        var values = new double[checked(width * height)];
        // var background = flatten ? new double[values.Length] : null; // 270101Cl 変更前
        if (flatten) background = new double[values.Length];
        composer.ApplyWeightedModel2(values, width, height, MasterPattern, Distribution, view, background);
        if (!flatten) return values;
        for (int i = 0; i < values.Length; i++) values[i] -= background![i];
        values = ImageProcess.SubtractGaussianBackground(values, width, flattenFwhmPx);
        var inside = new double[d.WidthPx * d.HeightPx];
        for (int row = 0; row < d.HeightPx; row++) Array.Copy(values, (row + pad) * width + pad, inside, row * d.WidthPx, d.WidthPx);
        return inside;
    }

    /// <summary>検出器の中に写る晶帯軸を、その晶帯に属する反射の強さの和の大きい順に返す (像の明るさから測った順ではない)。位置は画素の中心を整数とする座標 (左上の画素の中心が (0, 0))。
    /// 写るのは試料から検出器へ向かう向きなので、指数の符号もその向きのもの</summary>
    public static List<((int U, int V, int W) Index, double Col, double Row)> ZoneAxes(Crystal crystal, Matrix3D rotation, EbsdDetectorGeometry detector, int maxCount = 12, int maxIndex = 3)
    {
        ArgumentNullException.ThrowIfNull(crystal);
        var c = new Crystal(crystal); // 反射の一覧を書き換えるので写しで
        c.SetVectorOfG_KikuchiLine(0.1, WaveSource.Electron);
        // 帯として目立つ反射だけ (画面の菊池線と同じく強い順)。晶帯軸の目録は反射の数の 2 乗で増える
        var strong = c.VectorOfG_KikuchiLine.Where(g => g.RelativeIntensity > 0).OrderByDescending(g => g.RelativeIntensity).ToList();
        if (strong.Count > 100) strong = [.. strong.TakeWhile(g => g.RelativeIntensity >= strong[99].RelativeIntensity * (1 - 1E-6))]; // 等価な反射を途中で切らない
        c.VectorOfG_KikuchiLine = strong;
        var result = new List<((int U, int V, int W) Index, double Col, double Row)>();
        foreach (var node in EbsdZoneAxisIndexer.BuildCatalog(c, 400, maxIndex).OrderByDescending(n => n.Weight).ThenBy(n => Math.Abs(n.Index.U) + Math.Abs(n.Index.V) + Math.Abs(n.Index.W)))
        {
            var s = rotation * new Vector3DBase(node.Dir.X, node.Dir.Y, node.Dir.Z);
            if (!(s.Z > 0)) continue; // 表面より下へ向かう方向 (検出器の、電子の届かない部分)
            if (detector.SampleDirectionToPixel(new V3(s.X, s.Y, s.Z)) is not { } p) continue;
            if (p.Col < -0.5 || p.Col > detector.WidthPx - 0.5 || p.Row < -0.5 || p.Row > detector.HeightPx - 0.5) continue;
            result.Add((node.Index, p.Col, p.Row));
            if (result.Count >= maxCount) break;
        }
        return result;
    }

    /// <summary>重みに使う源の深さ = 最後の非弾性散乱の深さ (無ければ最後の散乱の深さ)。画面の既定と同じ</summary>
    static (double Depth, V3 Vec, double Energy)[] SourceDepths(EbsdBackscatteredElectron[] electrons)
        => Array.ConvertAll(electrons, e => (e.HasLastInelasticEvent ? e.LastInelasticDepth : e.Depth, e.Vec, e.Energy));

    /// <summary><see cref="EBSD.RunMasterPatternBuild"/> (完了を知らせで返す) の終わりを待つ。画面の糸から呼ばれても止まらないように、知らせはスレッドプールで受ける</summary>
    static MasterPattern BuildMasterPattern(EBSD.MasterPatternBuildRequest request, Action<int>? progress, CancellationToken cancellationToken) => Task.Run(() =>
    {
        var ebsd = new EBSD();
        using var done = new ManualResetEventSlim();
        EBSD.MasterPatternCompletedEventArgs? result = null;
        ebsd.MasterPatternCompleted += (_, e) => { result = e; done.Set(); };
        if (progress != null) ebsd.MasterPatternProgressChanged += (_, e) => progress(e.ProgressPercentage);
        cancellationToken.ThrowIfCancellationRequested();
        ebsd.RunMasterPatternBuild(request);
        using (cancellationToken.Register(ebsd.CancelMasterPatternBuild)) done.Wait(); // 取消のときも、計算が止まるまで待つ
        if (result!.Error != null) System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(result.Error).Throw();
        cancellationToken.ThrowIfCancellationRequested();
        return result.MasterPattern ?? throw new InvalidOperationException("The master pattern was not built.");
    }, CancellationToken.None).GetAwaiter().GetResult();
}
