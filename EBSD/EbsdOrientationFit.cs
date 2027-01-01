#region using
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
#endregion

namespace Crystallography;

/// <summary>270101Cl 追加: 実測の像に合わせた方位の候補 1 つ</summary>
/// <param name="Rotation">結晶の直交座標 → 試料の座標 (<see cref="CrystalOrientation.FromSurface"/> と同じ)</param>
/// <param name="Detector">この方位で合わせた検出器 (位置を動かさないときは渡されたもの)</param>
/// <param name="Residual">元の解像度での残差</param>
/// <param name="AtLimit">検出器の位置が、動かしてよい範囲の端に達したか</param>
public sealed record EbsdOrientationFitCandidate(Matrix3D Rotation, EbsdDetectorGeometry Detector, EbsdPatternResidual.Value Residual, bool AtLimit);

/// <summary>270101Cl 追加: 当てはめの結果をどう扱うか。結晶相・加速電圧・傾斜・左右反転は正しいとみなしたうえでの判定 (1 枚の像からは確かめられない)</summary>
public enum EbsdOrientationFitStatus
{
    /// <summary>1 つの方位がはっきりよく合う</summary>
    Found,
    /// <summary>ほぼ同じくらい合う別の方位がある、検出器の位置が範囲の端に達した、または合い方がはっきりせず確かめられない (使う範囲が狭い、雑音が多い、結晶相が違うなど)</summary>
    Ambiguous,
    /// <summary>任意の方位と比べて、はっきりよく合う方位が無い</summary>
    NotFound,
}

/// <summary>
/// 270101Cl 追加: 実測の EBSD 像に最も合う結晶の方位を求める (MCP の fit_ebsd_orientation とマクロの EBSD.FitOrientation が使う)。
/// <para>① 滑らかな背景で割った像で、方位の候補を探す (<see cref="EbsdOrientationSearch"/>)。</para>
/// <para>② 候補を、縮小した像の生の画素の残差 (<see cref="EbsdPatternResidual"/>) が最小になるように動かし、対称で等価なものをまとめる。</para>
/// <para>③ 残りの上位を元の解像度で合わせ直し、残差の小さい順に並べる。</para>
/// 計算した像は、検出器で平均した重みの 1 枚のマスターパターン (画面の方位の探索と同じ)。画素ごとの重みの違いは滑らかなので、残差の背景の項が受け持つ
/// </summary>
public sealed class EbsdOrientationFit
{
    /// <summary>残差の小さい順。1 つも合わなければ空</summary>
    public IReadOnlyList<EbsdOrientationFitCandidate> Candidates { get; }
    /// <summary>元の解像度の残差の計算 (画素の数、背景だけの RMSE)</summary>
    public EbsdPatternResidual Residual { get; }
    /// <summary>偶然の水準: でたらめな方位の像と実測の像の、相関係数の二乗平均の平方根 (元の解像度、一番よく合う候補の検出器の位置で)</summary>
    public double Chance { get; }
    /// <summary>一番よく合う候補の相関が、偶然の水準の何倍か</summary>
    public double Significance => Candidates.Count == 0 ? 0 : Candidates[0].Residual.Correlation / Chance;
    /// <summary>この倍率の上限の目安: 実測の像が、一番よく合う候補の計算した像そのものだったときの値 (実際の像では、数 % 超えることがある)。見込む角が狭いほど、写る帯の少ない結晶ほど、でたらめな方位とも似るので小さい</summary>
    public double MaxSignificance { get; }
    /// <summary>確定とみなすのに要る、偶然の水準に対する相関の倍率: <see cref="ClearSignificance"/> か、<see cref="MaxSignificance"/> の <see cref="MinShare"/> 倍 (ただし <see cref="MinSignificance"/> 以上) の小さい方</summary>
    public double RequiredSignificance => Required(MaxSignificance);
    static double Required(double maxSignificance) => Math.Clamp(MinShare * maxSignificance, MinSignificance, ClearSignificance);
    /// <summary>倍率の境目。合成像での分布から決めた: 正しい結晶の正しい方位は、広く写った像でほとんどが 22 倍を超える。別の結晶の像に当てはめると、帯の一部が重なる方位で 20 倍ほどになる。
    /// 構造の似た結晶 (かんらん石とコランダムなど) ではそれも超えることがあるので、結晶相の確認にはならない (同じ像に正しい結晶を当てはめると、残差はもっと小さい)</summary>
    public const double MinSignificance = 15, ClearSignificance = 22;
    /// <summary>上限に対する割合。見込む角の狭い像は上限が低いので、そのこの割合を超えれば、合わないとはしない</summary>
    public const double MinShare = 0.7;
    /// <summary>確定とみなすのに要る、次点との差 (偶然の水準の何倍か)</summary>
    public const double MinLead = 3;
    /// <summary>一番よく合う方位と次点の、相関の差 (偶然の水準の何倍か)。次点が無ければ正の無限大</summary>
    public double Lead => Candidates.Count > 1 ? (Candidates[0].Residual.Correlation - Candidates[1].Residual.Correlation) / Chance : double.PositiveInfinity;
    public EbsdOrientationFitStatus Status => Judge(Significance, MaxSignificance, Lead, Candidates.Count > 0 && Candidates[0].AtLimit);
    internal static EbsdOrientationFitStatus Judge(double significance, double maxSignificance, double lead, bool atLimit) =>
        !(significance > Math.Min(MinSignificance, MinShare * maxSignificance)) ? EbsdOrientationFitStatus.NotFound
        : atLimit || lead < MinLead || significance <= Required(maxSignificance) ? EbsdOrientationFitStatus.Ambiguous
        : EbsdOrientationFitStatus.Found;
    readonly EbsdSimulation simulation;
    readonly float[] positive, negative;

    EbsdOrientationFit(IReadOnlyList<EbsdOrientationFitCandidate> candidates, EbsdPatternResidual residual, double chance, double maxSignificance, EbsdSimulation simulation, float[] positive, float[] negative)
        => (Candidates, Residual, Chance, MaxSignificance, this.simulation, this.positive, this.negative) = (candidates, residual, chance, maxSignificance, simulation, positive, negative);

    /// <summary>候補の計算した像 (残差の計算に使ったもの、強さの単位は任意)</summary>
    public double[] Simulated(EbsdOrientationFitCandidate c)
    {
        var v = new double[Residual.Width * Residual.Height];
        new EbsdPatternProjector(c.Detector, Residual.Width, Residual.Height).Project(simulation.MasterPattern, c.Rotation, positive, negative, v);
        return v;
    }

    /// <summary>検出器の中心を動かしてよい範囲 [mm]: 面内の横・縦と、試料からの距離 (距離は、渡された値の半分までのうち小さい方)</summary>
    public const double MaxShiftX = 4, MaxShiftY = 13, MaxShiftDistance = 4;

    /// <summary>方位を求める</summary>
    /// <param name="simulation">結晶のマスターパターンと電子の分布。検出器の画素の数は像と同じ</param>
    /// <param name="image">実測の像 (行優先、左上から)。背景の補正をしていないカメラの像でもよい</param>
    /// <param name="valid">使う画素 (null = 全部)</param>
    /// <param name="refineDetector">検出器の位置も合わせるか。1 枚の像では検出器の傾斜は決まらないので、位置 3 成分だけ</param>
    /// <param name="progress">段の名前と進み (0〜100)</param>
    /// <param name="detector">270101Cl 追加: マスターパターンを作ったときとは別の検出器で合わせる (1 つのマスターパターンで何枚も合わせるとき)。null なら作ったときの検出器。試料の傾斜は同じでなければならない</param>
    // public static EbsdOrientationFit Run(EbsdSimulation simulation, Crystal crystal, double[] image, bool[]? valid = null, bool refineDetector = false,
    //     CancellationToken cancel = default, Action<string, int>? progress = null) // 270101Cl 旧シグネチャ
    public static EbsdOrientationFit Run(EbsdSimulation simulation, Crystal crystal, double[] image, bool[]? valid = null, bool refineDetector = false,
        CancellationToken cancel = default, Action<string, int>? progress = null, EbsdDetectorGeometry? detector = null)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        ArgumentNullException.ThrowIfNull(crystal);
        // var detector = simulation.Conditions.Detector; // 270101Cl 変更前
        detector ??= simulation.Conditions.Detector;
        int width = detector.WidthPx, height = detector.HeightPx;
        // 試料の表面の延長面より下の画素には電子が届かないので使わない
        ArgumentNullException.ThrowIfNull(image);
        if (image.Length != width * height) throw new ArgumentException("The image must have the size of the detector.", nameof(image));
        var use = new bool[image.Length];
        for (int i = 0; i < use.Length; i++) use[i] = (valid == null || valid[i]) && detector.PixelToSampleDirection(i % width, i / width).Z < 0;
        var shape = new double[image.Length];
        // simulation.Pattern(Matrix3D.IdentityMatrix, background: shape); // 270101Cl 変更前
        simulation.Pattern(Matrix3D.IdentityMatrix, detector: detector, background: shape);
        var residual = new EbsdPatternResidual(image, width, height, use, shape);

        var weights = EbsdPatternComposer.ComputeDetectorAverageSliceWeights(simulation.Distribution, detector);
        var master = simulation.MasterPattern;
        var (positive, negative) = simulation.Distribution.ComposeGlobalWeightedPattern(master, simulation.Conditions.VoltageKeV, simulation.Conditions.CoherenceLossDecayKeV, weights);
        var c = new Crystal(crystal); // 反射の一覧を書き換えるので写しで
        c.SetVectorOfG_KikuchiLine(0.15, WaveSource.Electron); // 画面の方位の探索と同じ範囲
        Vector3D[] reflections = [.. c.VectorOfG_KikuchiLine];
        var symmetry = EbsdDictionaryIndexer.GetProperRotations(crystal); // 単位元は含まない。対称が無ければ null
        var flat = residual.Flattened();
        var (reference, rw, rh) = EbsdPatternScorer.PrepareReference(flat, width, height);
        var context = new EbsdMatchingContext(detector, master, positive, negative, reference, rw, rh, Matrix3D.IdentityMatrix, flat, width, height);
        var coarse = residual.Reduced(320);
        Matrix3D[] lattice = [.. LatticeRotations(crystal)];

        // 速い探索 (帯の線) で見つからないときだけ、マスターパターンの総当たりでも探す (帯がかすかな像では、線の検出が正しい方位を見落とすことがある)
        var fit = Search(false);
        return fit.Status == EbsdOrientationFitStatus.NotFound && Search(true) is { Status: not EbsdOrientationFitStatus.NotFound } second ? second : fit;

        EbsdOrientationFit Search(bool dictionary)
        {
            // ① 候補
            progress?.Invoke("orientation search", 0);
            var found = EbsdOrientationSearch.Run(flat, width, height, detector, reflections, UniversalConstants.Convert.EnergyToElectronWaveLength(simulation.Conditions.VoltageKeV), dictionary, context,
                symmetry, maxCandidates: 10, cancel: cancel, progress: p => progress?.Invoke("orientation search", (int)(100 * Math.Clamp(p, 0, 1))), options: refineDetector ? EbsdSearchOptions.GeometryRobust : null);

            // ② 縮小した像で全部の候補を合わせ、同じ方位をまとめる
            var list = new List<EbsdOrientationFitCandidate>();
            for (int i = 0; i < found.Count; i++)
            {
                progress?.Invoke("orientation refinement", 60 * i / found.Count);
                list.Add(Refine(coarse, found[i].Rotation, found[i].Geometry ?? detector, 0.5));
            }
            list = Distinct(list);
            // 帯の位置が同じで強さだけが違う方位は、探索が見落としていても必ず比べる:
            //  ・格子の形は同じで結晶の対称ではない回転 (水晶の c 軸まわり 180° など) の先
            //  ・一番よく合う方位を、像に写る晶帯軸のまわりに 180° 回した先。その晶帯の帯が全部重なるので、使う範囲が狭いと取り違える (立方晶の [111] の近くでの双晶など)。
            //    合わせる前の相関の高いものだけを合わせる
            // 一番よく合う方位がこれで替わったら、替わった方位の相手も比べる (270102Cl)
            const int finalists = 3;
            bool New(Matrix3D r) => !list.Any(x => EbsdIndexer.MisorientationDeg(x.Rotation, r, symmetry) < 1);
            foreach (var x in list.Take(finalists).ToArray())
                foreach (var s in lattice)
                    if (New(x.Rotation * s)) list.Add(Refine(coarse, x.Rotation * s, x.Detector, 0.5));
            list = Distinct(list);
            // if (list.Count > 0) // 270102Cl 変更前: 1 回だけ。探索が正しい方位も双晶も見落としたとき、回した先の双晶が一番になって、正しい方位まで届かないことがあった
            EbsdOrientationFitCandidate? compared = null;
            while (list.Count > 0 && list[0] != compared)
            {
                // var best = list[0]; // 270102Cl 変更前
                var best = compared = list[0];
                foreach (var s in lattice)
                    if (New(best.Rotation * s)) list.Add(Refine(coarse, best.Rotation * s, best.Detector, 0.5)); // 270102Cl 追加: 1 周目は上で済んでいる
                var projector = new EbsdPatternProjector(best.Detector, coarse.Width, coarse.Height);
                double[] pattern = new double[coarse.Width * coarse.Height], work = new double[pattern.Length];
                var turned = EbsdSimulation.ZoneAxes(crystal, best.Rotation, best.Detector, int.MaxValue)
                    .Select(z => best.Rotation * Matrix3D.Rot(crystal.MatrixReal * new Vector3DBase(z.Index.U, z.Index.V, z.Index.W), Math.PI)).Where(New)
                    .OrderByDescending(r => { projector.Project(master, r, positive, negative, pattern); return coarse.Evaluate(pattern, work).Correlation; });
                int count = 0;
                foreach (var r in turned)
                    if (New(r)) // 別の軸でも同じ方位になることがある
                    {
                        list.Add(Refine(coarse, r, best.Detector, 0.5));
                        if (++count == finalists) break;
                    }
                list = Distinct(list);
            }
            // list = Distinct(list); // 270102Cl 変更前 (上のくり返しの中へ)

            // ③ 元の解像度。対称で等価な方位は、回転角が一番小さいもので表す
            var final = new List<EbsdOrientationFitCandidate>();
            for (int i = 0; i < Math.Min(finalists, list.Count); i++)
            {
                progress?.Invoke("orientation refinement", 60 + 40 * i / Math.Min(finalists, list.Count));
                final.Add(Refine(residual, (symmetry ?? []).Select(s => list[i].Rotation * s).Append(list[i].Rotation).MaxBy(r => r.E11 + r.E22 + r.E33)!, list[i].Detector, 0.05));
            }
            final = Distinct(final);

            // 偶然の水準と、その倍率の上限
            double chance = double.NaN, maxSignificance = 0;
            if (final.Count > 0)
            {
                var projector = new EbsdPatternProjector(final[0].Detector, width, height);
                double[] pattern = new double[image.Length], work = new double[image.Length];
                projector.Project(master, final[0].Rotation, positive, negative, pattern);
                var ideal = new EbsdPatternResidual(residual.Fitted(pattern), width, height, use, shape);
                var random = new Random(1);
                double sum2 = 0, ideal2 = 0;
                const int count = 200;
                for (int i = 0; i < count; i++)
                {
                    cancel.ThrowIfCancellationRequested();
                    double[] q = new double[4]; // 一様な回転 = 向きの一様な四元数
                    for (int k = 0; k < 4; k++) q[k] = Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());
                    double angle = 2 * Math.Atan2(Math.Sqrt(q[1] * q[1] + q[2] * q[2] + q[3] * q[3]), q[0]);
                    projector.Project(master, Matrix3D.Rot(new Vector3DBase(q[1], q[2], q[3]), angle), positive, negative, pattern);
                    sum2 += Math.Pow(residual.Evaluate(pattern, work).Correlation, 2);
                    ideal2 += Math.Pow(ideal.Evaluate(pattern, work).Correlation, 2);
                }
                (chance, maxSignificance) = (Math.Sqrt(sum2 / count), 1 / Math.Sqrt(ideal2 / count));
            }
            return new(final, residual, chance, maxSignificance, simulation, positive, negative);
        }

        List<EbsdOrientationFitCandidate> Distinct(List<EbsdOrientationFitCandidate> source)
        {
            var kept = new List<EbsdOrientationFitCandidate>();
            foreach (var x in source.Where(x => x.Residual.Correlation > 0).OrderBy(x => x.Residual.Rmse))
                if (!kept.Any(k => EbsdIndexer.MisorientationDeg(k.Rotation, x.Rotation, symmetry) < 1)) kept.Add(x);
            return kept;
        }

        EbsdOrientationFitCandidate Refine(EbsdPatternResidual target, Matrix3D start, EbsdDetectorGeometry from, double stepDeg)
        {
            var projector = new EbsdPatternProjector(from, target.Width, target.Height);
            double[] pattern = new double[target.Width * target.Height], work = new double[pattern.Length];
            // 位置は、渡された検出器の位置からのずれ (面内の横・縦、試料からの距離) で表す。範囲の外から始まる候補は、端から始める
            var (u0, v0) = detector.PatternCenterMm;
            var (fu, fv) = from.PatternCenterMm;
            double l0 = detector.CameraLength;
            double[] limit = [MaxShiftX, MaxShiftY, Math.Min(MaxShiftDistance, l0 / 2)];
            double[] origin = [Math.Clamp(fu - u0, -limit[0], limit[0]), Math.Clamp(fv - v0, -limit[1], limit[1]), Math.Clamp(from.CameraLength - l0, -limit[2], limit[2])];
            EbsdDetectorGeometry Moved(double[] p)
            {
                var (x, y, z) = EbsdDetectorGeometry.FromPatternCenter(u0 + origin[0] + p[3], v0 + origin[1] + p[4], l0 + origin[2] + p[5], detector.DetTilt, detector.SignedCameraLength);
                return new(detector.DetTilt, x, y, z, detector.PixelSize, detector.WidthPx, detector.HeightPx, detector.XMirror, detector.SampleTilt);
            }
            double Outside(double[] p) => Enumerable.Range(0, 3).Sum(k => Math.Max(0, Math.Abs(origin[k] + p[3 + k]) - limit[k]));
            EbsdPatternResidual.Value At(double[] p)
            {
                cancel.ThrowIfCancellationRequested();
                if (refineDetector) projector.Rebuild(Moved(p));
                projector.Project(master, EbsdIndexer.PerturbRotation(start, p[0], p[1], p[2]), positive, negative, pattern);
                return target.Evaluate(pattern, work);
            }
            double Objective(double[] p) => refineDetector && Outside(p) is var o and > 0 ? 10 + o : At(p) is { Rmse: var e } && double.IsFinite(e) ? e / target.BackgroundRmse : 5;
            const int maxEvaluations = 400, restarts = 3; // 1 回ごとの上限と、刻みを縮めて張り直す回数
            double shift = stepDeg * 0.5; // mm
            double[] zero = new double[refineDetector ? 6 : 3], step = refineDetector ? [stepDeg, stepDeg, stepDeg, shift, shift, shift] : [stepDeg, stepDeg, stepDeg];
            var (best, _, _) = EbsdPatternScorer.NelderMeadRestart(Objective, zero, step, maxEvaluations, 1E-8, 1E-2, restarts);
            return new(EbsdIndexer.PerturbRotation(start, best[0], best[1], best[2]), refineDetector ? Moved(best) : from, At(best),
                refineDetector && Enumerable.Range(0, 3).Any(k => Math.Abs(origin[k] + best[3 + k]) > 0.98 * limit[k]));
        }
    }

    /// <summary>格子の形を 0.5 % 以内で保つ回転 (結晶の直交座標、単位元も含む)。単位格子の取り方によらないよう、簡約した原始格子で数える</summary>
    internal static IEnumerable<Matrix3D> LatticeRotations(Crystal crystal)
    {
        var primitive = Array.ConvertAll(KSubgroupFinder.GetPrimitiveBasis(crystal.SymmetrySeriesNumber), f => (double)f.Num / (double)f.Den); // 列が基底
        var v = new Vector3DBase[3];
        for (int i = 0; i < 3; i++) v[i] = crystal.MatrixReal * new Vector3DBase(primitive[i], primitive[3 + i], primitive[6 + i]);
        for (bool shorter = true; shorter;) // ほかの 2 本を足し引きして短くなるあいだ置き換える
        {
            shorter = false;
            for (int i = 0; i < 3; i++)
                for (int k = 0; k < 9; k++)
                {
                    var t = v[i] + (k % 3 - 1) * v[(i + 1) % 3] + (k / 3 - 1) * v[(i + 2) % 3];
                    if (t * t < v[i] * v[i] * (1 - 1E-9)) (v[i], shorter) = (t, true);
                }
        }
        var a = new Matrix3D(v[0].X, v[0].Y, v[0].Z, v[1].X, v[1].Y, v[1].Z, v[2].X, v[2].Y, v[2].Z); // 引数は列の順
        var inverse = a.Inverse();
        int[] w = new int[9];
        for (int n = 0; n < 19683; n++) // 簡約した格子の対称は、成分が -1・0・1 の 3×3 行列で表せる
        {
            for (int k = 0, m = n; k < 9; k++, m /= 3) w[k] = m % 3 - 1;
            if (w[0] * (w[4] * w[8] - w[5] * w[7]) - w[3] * (w[1] * w[8] - w[2] * w[7]) + w[6] * (w[1] * w[5] - w[2] * w[4]) != 1) continue;
            var r = a * new Matrix3D(w[0], w[1], w[2], w[3], w[4], w[5], w[6], w[7], w[8]) * inverse;
            Vector3DBase x = new(r.E11, r.E21, r.E31), y = new(r.E12, r.E22, r.E32), z = new(r.E13, r.E23, r.E33);
            const double tolerance = 0.005;
            if (Math.Abs(x * x - 1) > 2 * tolerance || Math.Abs(y * y - 1) > 2 * tolerance || Math.Abs(z * z - 1) > 2 * tolerance
                || Math.Abs(x * y) > tolerance || Math.Abs(y * z) > tolerance || Math.Abs(z * x) > tolerance) continue;
            z.NormarizeThis(); // わずかなゆがみを除く
            y -= y * z * z; y.NormarizeThis();
            x = Vector3DBase.VectorProduct(y, z);
            yield return new Matrix3D(x.X, x.Y, x.Z, y.X, y.Y, y.Z, z.X, z.Y, z.Z);
        }
    }
}
