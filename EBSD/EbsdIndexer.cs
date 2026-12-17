// 261217Cl 変更: null 許容の注釈
#region using
using System;
using System.Collections.Generic;
using System.Linq;
using V3 = OpenTK.Mathematics.Vector3d;
#endregion

namespace Crystallography;

/// <summary>指数付け候補 (結晶方位)。260724Cl 追加</summary>
public sealed class EbsdOrientationCandidate
{
    /// <summary>結晶→試料系の回転行列 (Crystal.RotationMatrix と同じ規約。FormMain.SetRotation へ渡せる)</summary>
    public Matrix3D Rotation = null!;

    /// <summary>総合スコア (大きいほど良い)</summary>
    public double Score;

    /// <summary>割り当てられたバンド数 / 検出バンド数</summary>
    public int AssignedBands, TotalBands;

    /// <summary>割当バンドの角度残差 RMS (deg)</summary>
    public double AngularRmsDeg;

    /// <summary>バンド index → 割当反射 (h,k,l)。未割当は含まない</summary>
    public Dictionary<int, (int H, int K, int L)> Assignments = [];

    /// <summary>ZNCC (Phase 3 で充填。未計算は NaN)</summary>
    public double Zncc = double.NaN;
    /// <summary>260922Cl 追加: 候補の方位と幾何から軽量に較正したあとの ZNCC (<see cref="EbsdSearchOptions.CalibrateTopCandidates"/>)。
    /// 較正していない候補は NaN。候補どうしは同じ解像度で測るので比べられる</summary>
    public double CalibratedZncc = double.NaN;

    public string AssignmentText => string.Join(", ", Assignments.OrderBy(p => p.Key).Select(p => $"{p.Key}:({p.Value.H} {p.Value.K} {p.Value.L})"));

    /// <summary>260921Cl 追加: 晶帯軸からの指数付け (EbsdZoneAxisIndexer) の結果なら true。
    /// Assignments の値は (h,k,l) ではなく [u,v,w] になり、表示の括弧も角括弧へ変わる</summary>
    public bool IsZoneAxis;
    /// <summary>260921Cl 追加: この候補に付随する検出器幾何。方位と一緒に幾何も最適化した探索だけが入れる。null なら幾何は動かさない。
    /// ⚠ **候補と別のリストで持たないこと。** 候補一覧を差し替えたときに古い幾何が残り、別の探索 (Radon 等) の候補を
    /// 選んだ瞬間に無関係な幾何が黙って適用される (260921Cl に実際に起きた: buttonFindOrientation_Click が候補だけ差し替えていた)。</summary>
    public EbsdDetectorGeometry? Geometry;

    /// <summary>260921Cl 追加: <see cref="Geometry"/> が元の幾何から動いた距離 [mm] (表示用)</summary>
    public double GeometryShiftMm;

    /// <summary>hkl のみの表示 (Radon 方位探索用: キーは強度順ランクでバンド番号でないため)。260724Cl 追加。
    /// 260921Cl: 晶帯軸の結果なら角括弧 [u v w] にする</summary>
    public string HklText => string.Join(" ", Assignments.OrderBy(p => p.Key).Select(p =>
        IsZoneAxis ? $"[{p.Value.H} {p.Value.K} {p.Value.L}]" : $"({p.Value.H} {p.Value.K} {p.Value.L})"));
}

/// <summary>
/// 検出バンドからの結晶方位候補探索 (pair-angle マッチ + Kabsch + 反復割当)。260724Cl 追加。GUI 非依存。
/// 参照カタログは VectorOfG_KikuchiLine から ±g・同方向調和反射をまとめた方向ノード (PlaneCatalog) を構築して使う。
/// </summary>
public static class EbsdIndexer
{
    /// <summary>pair-angle 対応に使う面間角の範囲 (rad)。260724Cl (/simplify): 理論側・観測側の 2 箇所に散っていた 8°/85° を一元化</summary>
    static readonly double MinPairAngle = 8 * Math.PI / 180, MaxPairAngle = 85 * Math.PI / 180;

    #region PlaneCatalog
    //sealed class PlaneNode //261111Cl 変更前 (private)
    internal sealed class PlaneNode //261111Cl: PreparedCatalog (internal) のフィールド型にするため internal 化
    {
        public V3 Direction;                 //結晶直交座標系の単位ベクトル (±は辞書順で正規化)
        public (int H, int K, int L)[] Indices = [];  //この方向の反射 (低次から)
        public double[] DValues = [];
        public double BestIntensity;
    }

    /// <summary>±g・同方向調和反射を 1 ノードにまとめ、強度上位 maxNodes 方向に制限したカタログを作る</summary>
    static List<PlaneNode> BuildCatalog(IEnumerable<Vector3D> kikuchiReflections, int maxNodes)
    {
        var nodes = new List<PlaneNode>();
        foreach (var g in kikuchiReflections)
        {
            var len = Math.Sqrt(g.X * g.X + g.Y * g.Y + g.Z * g.Z);
            if (len < 1E-12) continue;
            var dir = new V3(g.X / len, g.Y / len, g.Z / len);
            //±を統一 (辞書順で正の側へ)
            if (dir.Z < 0 || (dir.Z == 0 && dir.Y < 0) || (dir.Z == 0 && dir.Y == 0 && dir.X < 0)) dir = -dir;

            var node = nodes.FirstOrDefault(n => V3.Dot(n.Direction, dir) > 0.99995); //~0.6°
            if (node == null)
            {
                node = new PlaneNode { Direction = dir };
                nodes.Add(node);
            }
            node.Indices = [.. node.Indices, (g.Index.h, g.Index.k, g.Index.l)];
            node.DValues = [.. node.DValues, g.d];
            node.BestIntensity = Math.Max(node.BestIntensity, g.RelativeIntensity);
        }
        return [.. nodes.OrderByDescending(n => n.BestIntensity).Take(maxNodes)];
    }

    /// <summary>261111Cl 追加: 幾何に依らない前処理 (方向ノードのカタログと理論 pair-angle 表)。
    /// 同じ反射で幾何だけ変えて何度も指数付けするとき (EbsdRadonIndexer の検出器 X・Z 格子) に 1 回だけ作って使い回す。作成後は読むだけ (スレッド間で共有してよい)</summary>
    internal sealed class PreparedCatalog
    {
        internal List<PlaneNode> Catalog = null!;
        internal (int P, int Q, double Angle)[] PairAngles = null!;
        internal double[] AngleKeys = null!;
    }

    /// <summary>261111Cl 追加: <see cref="PreparedCatalog"/> を作る (旧 Index 内の BuildCatalog と理論 pair-angle 表の構築をそのまま移したもの)</summary>
    internal static PreparedCatalog PrepareCatalog(IEnumerable<Vector3D> kikuchiReflections, int maxCatalogNodes = 120)
    {
        var catalog = BuildCatalog(kikuchiReflections, maxCatalogNodes);
        //理論 pair-angle テーブル (角度昇順ソート)
        var pairs = new List<(int P, int Q, double Angle)>();
        for (int p = 0; p < catalog.Count; p++)
            for (int q = p + 1; q < catalog.Count; q++)
            {
                double ang = Math.Acos(Math.Clamp(Math.Abs(V3.Dot(catalog[p].Direction, catalog[q].Direction)), 0, 1));
                if (ang > MinPairAngle && ang < MaxPairAngle)
                    pairs.Add((p, q, ang));
            }
        var pairAngles = pairs.OrderBy(p => p.Angle).ToArray();
        return new PreparedCatalog { Catalog = catalog, PairAngles = pairAngles, AngleKeys = [.. pairAngles.Select(p => p.Angle)] };
    }
    #endregion

    #region バンド観測 (試料系法線 + sinθB 統計)
    sealed class BandObservation
    {
        public int BandIndex;
        public V3 NormalSample;   //符号不定・正規化
        public double SinBragg;    //エッジ点群の median (エッジ不明瞭なら NaN)
        public double SinBraggSigma;
        public double Weight;      //センター品質由来
    }

    static List<BandObservation> BuildObservations(IReadOnlyList<EbsdBand> bands, EbsdDetectorGeometry geometry)
    {
        var obs = new List<BandObservation>();
        for (int i = 0; i < bands.Count; i++)
        {
            var b = bands[i];
            var gLab = geometry.LineToLabNormal(b.LineA, b.LineB, b.LineC);
            var sinArr = b.EdgePoints.Select(e => geometry.SinBraggFromEdgePoint(gLab, e.Col, e.Row)).OrderBy(v => v).ToArray();
            double sinB = double.NaN, sigma = double.NaN;
            if (sinArr.Length >= 2 && b.WidthQuality > 0.05)
            {
                sinB = sinArr[sinArr.Length / 2];
                var mad = sinArr.Select(v => Math.Abs(v - sinB)).OrderBy(v => v).ElementAt(sinArr.Length / 2);
                sigma = Math.Max(1.4826 * mad, sinB * 0.2); //最低 20% 相対
            }
            obs.Add(new BandObservation
            {
                BandIndex = i,
                NormalSample = geometry.LabToSample(gLab).Normalized(),
                SinBragg = sinB,
                SinBraggSigma = sigma,
                Weight = 0.3 + 0.7 * b.CenterQuality,
            });
        }
        return obs;
    }
    #endregion

    /// <summary>
    /// バンド群から方位候補を探索する。
    /// kikuchiReflections = Crystal.VectorOfG_KikuchiLine、waveLength = 電子波長 (**nm**)。
    /// 260725Cl 訂正: doc が (Å) となっていたが実装は nm。根拠 = 既定値 0.00859 が 20 kV の λ[nm] であること、
    /// 消費式 waveLength/(2·DValues[m]) の DValues が Vector3D.d (nm) であること、呼び出し側 (EbsdRadonIndexer.Index /
    /// EbsdOrientationSearch) も nm を渡していること。Å を渡すと幅尤度 widthFactor が全バンドで頭打ちになり静かに劣化する。
    /// 返り値はスコア降順 (misorientation 3° 以内の重複は除去済み。対称等価は含まれ得る)。
    /// </summary>
    public static List<EbsdOrientationCandidate> Index(IReadOnlyList<EbsdBand> bands, EbsdDetectorGeometry geometry,
        IEnumerable<Vector3D> kikuchiReflections, double waveLength,
        int maxCandidates = 10, int maxCatalogNodes = 120, double pairTolDeg = 1.5, double assignTolDeg = 2.5,
        System.Threading.CancellationToken cancel = default)
    {
        //260725Ch: 公開探索入口の物理量・個数前提を、配列確保や三角関数計算より前に検証
        ArgumentNullException.ThrowIfNull(bands);
        ArgumentNullException.ThrowIfNull(geometry);
        ArgumentNullException.ThrowIfNull(kikuchiReflections);
        if (!(waveLength > 0) || !double.IsFinite(waveLength)) throw new ArgumentOutOfRangeException(nameof(waveLength));
        if (maxCandidates <= 0) throw new ArgumentOutOfRangeException(nameof(maxCandidates));
        if (maxCatalogNodes < 2) throw new ArgumentOutOfRangeException(nameof(maxCatalogNodes));
        if (!(pairTolDeg > 0) || !double.IsFinite(pairTolDeg)) throw new ArgumentOutOfRangeException(nameof(pairTolDeg));
        if (!(assignTolDeg > 0) || !double.IsFinite(assignTolDeg)) throw new ArgumentOutOfRangeException(nameof(assignTolDeg));

        //261111Cl 変更: 幾何に依らない前処理 (カタログ・理論 pair-angle 表) を PrepareCatalog へ、本体を IndexWithCatalog へ分けた。
        //  演算と順序は旧実装と同一 (EbsdRadonIndexer が検出器の格子点ごとに同じカタログを作り直していたのを 1 回にするため)
        return IndexWithCatalog(bands, geometry, PrepareCatalog(kikuchiReflections, maxCatalogNodes), waveLength, maxCandidates, pairTolDeg, assignTolDeg, cancel);
    }

    /// <summary>261111Cl 追加: 前処理済みカタログ (<see cref="PrepareCatalog"/>) で <see cref="Index"/> の本体を実行する。
    /// 同じ prepared を複数スレッドから同時に渡してよい (prepared は読むだけ、作業バッファは呼び出しごとに確保)</summary>
    internal static List<EbsdOrientationCandidate> IndexWithCatalog(IReadOnlyList<EbsdBand> bands, EbsdDetectorGeometry geometry,
        PreparedCatalog prepared, double waveLength,
        int maxCandidates = 10, double pairTolDeg = 1.5, double assignTolDeg = 2.5,
        System.Threading.CancellationToken cancel = default)
    {
        ArgumentNullException.ThrowIfNull(bands);
        ArgumentNullException.ThrowIfNull(geometry);
        ArgumentNullException.ThrowIfNull(prepared);
        if (!(waveLength > 0) || !double.IsFinite(waveLength)) throw new ArgumentOutOfRangeException(nameof(waveLength));
        if (maxCandidates <= 0) throw new ArgumentOutOfRangeException(nameof(maxCandidates));
        if (!(pairTolDeg > 0) || !double.IsFinite(pairTolDeg)) throw new ArgumentOutOfRangeException(nameof(pairTolDeg));
        if (!(assignTolDeg > 0) || !double.IsFinite(assignTolDeg)) throw new ArgumentOutOfRangeException(nameof(assignTolDeg));

        //var catalog = BuildCatalog(kikuchiReflections, maxCatalogNodes); //261111Cl 変更前 (PrepareCatalog へ移動)
        var catalog = prepared.Catalog; //261111Cl
        var obs = BuildObservations(bands, geometry);
        if (catalog.Count < 2 || obs.Count < 2) return [];

        //260724Cl (/simplify): ScoreAndAssign は seed 毎に数千回呼ばれるため、作業バッファを 1 回確保して使い回す (GC churn 削減。呼び出しは逐次)
        var predictedBuf = new V3[catalog.Count];
        var usedObsBuf = new bool[obs.Count];
        var usedNodeBuf = new bool[catalog.Count];
        var assignPairBuf = new List<(int ObsIdx, int NodeIdx, double Ang)>(); //260725Ch: seed ごとの候補ペア List 確保を再利用
        var assignedBuf = new List<(int BandIndex, (int H, int K, int L) Hkl)>(); //261111Cl 追加: 割当の一時記録 (候補と辞書は割当数が足りると決まってから作る)

        #region 理論 pair-angle テーブル (角度昇順ソート)
        //261111Cl 変更前 (PrepareCatalog へ移動。式・順序は同一):
        //var pairs = new List<(int P, int Q, double Angle)>();
        //for (int p = 0; p < catalog.Count; p++)
        //    for (int q = p + 1; q < catalog.Count; q++)
        //    {
        //        double ang = Math.Acos(Math.Clamp(Math.Abs(V3.Dot(catalog[p].Direction, catalog[q].Direction)), 0, 1));
        //        if (ang > MinPairAngle && ang < MaxPairAngle)
        //            pairs.Add((p, q, ang));
        //    }
        //var pairAngles = pairs.OrderBy(p => p.Angle).ToArray();
        //var angleKeys = pairAngles.Select(p => p.Angle).ToArray();
        var pairAngles = prepared.PairAngles; //261111Cl
        var angleKeys = prepared.AngleKeys; //261111Cl
        #endregion

        #region 観測ペア → 理論ペア対応 → seed 回転 → 全バンド割当スコア
        double pairTol = pairTolDeg * Math.PI / 180, assignTol = assignTolDeg * Math.PI / 180;
        var candidates = new List<EbsdOrientationCandidate>();
        //観測ペアは品質上位から (組合せ爆発防止のため上位 8 バンドまで)
        var topObs = obs.OrderByDescending(o => o.Weight).Take(8).ToList();

        for (int i = 0; i < topObs.Count; i++)
            for (int j = i + 1; j < topObs.Count; j++)
            {
                cancel.ThrowIfCancellationRequested();
                var oi = topObs[i]; var oj = topObs[j];
                double angObs = Math.Acos(Math.Clamp(Math.Abs(V3.Dot(oi.NormalSample, oj.NormalSample)), 0, 1));
                if (angObs < MinPairAngle || angObs > MaxPairAngle) continue;

                int lo = LowerBound(angleKeys, angObs - pairTol), hi = UpperBound(angleKeys, angObs + pairTol);
                for (int k = lo; k < hi; k++)
                {
                    var (p, q, _) = pairAngles[k];
                    //(i→p, j→q) と (i→q, j→p) の両対応 × ± 符号 4 通り
                    /*260725Ch 変更前: マッチした理論ペアごとに 2/2/2 要素の配列を三重に確保していた
                    foreach (var (np, nq) in new[] { (p, q), (q, p) })
                        foreach (var si in new[] { 1.0, -1.0 })
                            foreach (var sj in new[] { 1.0, -1.0 })
                            {
                                var r = SolveWahba([(si * oi.NormalSample, catalog[np].Direction, oi.Weight), (sj * oj.NormalSample, catalog[nq].Direction, oj.Weight)]);
                                if (r == null) continue;
                                var cand = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf);
                                if (cand != null && cand.AssignedBands >= 3)
                                    candidates.Add(cand);
                            }
                    */
                    //260725Ch: 列挙順 (+/+, +/-, -/+, -/-) は維持したまま固定長配列を整数ループへ置換
                    for (int swap = 0; swap < 2; swap++)
                    {
                        int np = swap == 0 ? p : q, nq = swap == 0 ? q : p;
                        for (int signMask = 0; signMask < 4; signMask++)
                        {
                            double si = (signMask & 2) == 0 ? 1.0 : -1.0;
                            double sj = (signMask & 1) == 0 ? 1.0 : -1.0;
                            var r = SolveWahba([(si * oi.NormalSample, catalog[np].Direction, oi.Weight), (sj * oj.NormalSample, catalog[nq].Direction, oj.Weight)]);
                            if (r == null) continue;
                            //var cand = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf, assignPairBuf); //261111Cl 変更前
                            //261111Cl: 割当 3 本未満の seed は捨てるので、ScoreAndAssign 側で候補を作らずに null を返させる (判定は従来と同じ)
                            var cand = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf, assignPairBuf, assignedBuf, minAssigned: 3);
                            if (cand != null && cand.AssignedBands >= 3)
                                candidates.Add(cand);
                        }
                    }
                }
            }
        #endregion

        #region 上位 seed の反復精緻化 (weighted Kabsch × 2) → 重複除去 → 上位返却
        var refinedList = new List<EbsdOrientationCandidate>();
        foreach (var cand in candidates.OrderByDescending(c => c.Score).Take(60))
        {
            cancel.ThrowIfCancellationRequested();
            var current = cand;
            for (int iter = 0; iter < 2; iter++)
            {
                var eqs = new List<(V3 m, V3 g, double w)>();
                foreach (var (bandIdx, hkl) in current.Assignments)
                {
                    var o = obs.First(x => x.BandIndex == bandIdx);
                    var node = catalog.First(n => n.Indices.Contains(hkl));
                    //観測法線の符号を現在回転に合わせる
                    var predicted = current.Rotation * node.Direction; //260724Cl (/simplify): 手書き MultiplySample → 既存の Matrix3D×Vector3d 演算子
                    var m = V3.Dot(o.NormalSample, predicted) >= 0 ? o.NormalSample : -o.NormalSample;
                    eqs.Add((m, node.Direction, o.Weight));
                }
                if (eqs.Count < 2) break;
                var r = SolveWahba([.. eqs]);
                if (r == null) break;
                //var next = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf); //260725Ch 変更前
                //var next = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf, assignPairBuf); //260725Ch //261111Cl 変更前
                var next = ScoreAndAssign(r, obs, catalog, waveLength, assignTol, predictedBuf, usedObsBuf, usedNodeBuf, assignPairBuf, assignedBuf); //261111Cl: 精緻化は割当 1 本以上で従来どおり候補を返す
                if (next == null || next.Score <= current.Score) break;
                current = next;
            }
            //重複除去 (misorientation < 3°)
            if (!refinedList.Any(c => MisorientationDeg(c.Rotation, current.Rotation) < 3))
                refinedList.Add(current);
        }
        return [.. refinedList.OrderByDescending(c => c.Score).Take(maxCandidates)];
        #endregion
    }

    /// <summary>回転 R (crystal→sample) の下で全バンドをカタログ方向へ一対一割当し、スコアを付ける。
    /// 260724Cl: 残差昇順の greedy 一対一 (複数バンドが同一理論面へ重複割当されて AssignedBands が水増しされるのを防ぐ。Codex 指摘)
    /// 260724Cl (/simplify) シグネチャ変更: predicted/usedObs/usedNode を呼び出し元バッファ受け取りに (旧: 呼び出し毎に new。数千回×catalog 長の GC churn)</summary>
    //260725Ch シグネチャ変更: pairs を呼び出し元で再利用する。旧: (..., V3[] predicted, bool[] usedObs, bool[] usedNode)
    //261111Cl シグネチャ変更 (assigned・minAssigned 追加)。旧:
    //static EbsdOrientationCandidate ScoreAndAssign(Matrix3D rot, List<BandObservation> obs, List<PlaneNode> catalog, double waveLength, double assignTol,
    //    V3[] predicted, bool[] usedObs, bool[] usedNode, List<(int ObsIdx, int NodeIdx, double Ang)> pairs)
    /// <param name="assigned">261111Cl 追加: 割当を一時記録する作業バッファ (呼び出し元で再利用)</param>
    /// <param name="minAssigned">261111Cl 追加: 割当数がこれ未満なら候補を作らずに null を返す (既定 1 = 従来どおり割当 0 本のときだけ null)</param>
    static EbsdOrientationCandidate? ScoreAndAssign(Matrix3D rot, List<BandObservation> obs, List<PlaneNode> catalog, double waveLength, double assignTol,
        V3[] predicted, bool[] usedObs, bool[] usedNode, List<(int ObsIdx, int NodeIdx, double Ang)> pairs,
        List<(int BandIndex, (int H, int K, int L) Hkl)> assigned, int minAssigned = 1)
    {
        //角度残差 < assignTol の全 (バンド, ノード) ペアを列挙
        //260724Cl (/simplify): cos は単調なので dot 比較でゲートし、Acos は通過ペア (通常数個) のみに遅延 (旧: obs×catalog 全ペアで Acos → 指数付け時間の主因)
        double cosAssignTol = Math.Cos(assignTol);
        for (int ni = 0; ni < catalog.Count; ni++) predicted[ni] = rot * catalog[ni].Direction; //既存の Matrix3D×Vector3d 演算子
        //var pairs = new List<(int ObsIdx, int NodeIdx, double Ang)>(); //260725Ch 変更前: 数千 seed ごとに確保
        pairs.Clear(); //260725Ch
        for (int oi = 0; oi < obs.Count; oi++)
            for (int ni = 0; ni < catalog.Count; ni++)
            {
                double d = Math.Abs(V3.Dot(obs[oi].NormalSample, predicted[ni]));
                if (d > cosAssignTol) pairs.Add((oi, ni, Math.Acos(Math.Min(d, 1))));
            }

        //var cand = new EbsdOrientationCandidate { Rotation = rot, TotalBands = obs.Count }; //261111Cl 変更前: 捨てる seed でも候補と辞書を確保していた
        assigned.Clear(); //261111Cl
        Array.Clear(usedObs); Array.Clear(usedNode);
        double score = 0, sqSum = 0; int n = 0;
        //foreach (var (oi, ni, ang) in pairs.OrderBy(p => p.Ang)) //261111Cl 変更前
        //261111Cl 変更: その場で並べ替える。(oi, ni) の組は一意で、pairs は (oi, ni) の辞書順に積んであるので、
        //  キー (Ang, oi, ni) の全順序の並べ替えは安定な OrderBy(Ang) と同じ並びになる (同点は積んだ順)
        System.Runtime.InteropServices.CollectionsMarshal.AsSpan(pairs).Sort(static (a, b) =>
        {
            int c = a.Ang.CompareTo(b.Ang);
            if (c != 0) return c;
            c = a.ObsIdx.CompareTo(b.ObsIdx);
            return c != 0 ? c : a.NodeIdx.CompareTo(b.NodeIdx);
        });
        foreach (var (oi, ni, ang) in pairs)
        {
            if (usedObs[oi] || usedNode[ni]) continue;
            usedObs[oi] = true; usedNode[ni] = true;
            var o = obs[oi]; var node = catalog[ni];

            //d (バンド幅) の soft likelihood: 調和反射のうち最も近い d を採用
            double widthFactor = 1;
            var hkl = node.Indices[0];
            if (!double.IsNaN(o.SinBragg))
            {
                double bestR = double.MaxValue;
                for (int m = 0; m < node.DValues.Length; m++)
                {
                    double r = Math.Abs(o.SinBragg - waveLength / (2 * node.DValues[m])) / o.SinBraggSigma;
                    if (r < bestR) { bestR = r; hkl = node.Indices[m]; }
                }
                widthFactor = Math.Exp(-0.5 * Math.Min(bestR, 4) * Math.Min(bestR, 4)) * 0.6 + 0.4; //幅不一致でも 0.4 は残す (角度主体)
            }

            double angFactor = 1 - ang / assignTol; //0..1
            score += o.Weight * angFactor * widthFactor;
            sqSum += ang * ang; n++;
            //cand.Assignments[o.BandIndex] = hkl; //261111Cl 変更前
            assigned.Add((o.BandIndex, hkl)); //261111Cl: 割当順に記録 (辞書へは同じ順で入れるので列挙順も同じ)
        }
        if (n == 0) return null;
        if (n < minAssigned) return null; //261111Cl 追加
        var cand = new EbsdOrientationCandidate { Rotation = rot, TotalBands = obs.Count }; //261111Cl: 割当数が足りると決まってから作る
        foreach (var (bandIndex, h) in assigned) cand.Assignments[bandIndex] = h; //261111Cl
        cand.AssignedBands = n;
        cand.AngularRmsDeg = Math.Sqrt(sqSum / n) * 180 / Math.PI;
        cand.Score = score;
        return cand;
    }

    #region 数学ユーティリティ

    /// <summary>Wahba/Kabsch: Σ w·m·gᵀ の SVD から R (g→m) を求める。m=試料系観測、g=結晶系。縮退時は null</summary>
    internal static Matrix3D? SolveWahba((V3 m, V3 g, double w)[] eqs) //260921Cl: EbsdZoneAxisIndexer からも使うので internal 化
    {
        var h = MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.Create(3, 3, 0);
        foreach (var (m, g, w) in eqs)
        {
            h[0, 0] += w * m.X * g.X; h[0, 1] += w * m.X * g.Y; h[0, 2] += w * m.X * g.Z;
            h[1, 0] += w * m.Y * g.X; h[1, 1] += w * m.Y * g.Y; h[1, 2] += w * m.Y * g.Z;
            h[2, 0] += w * m.Z * g.X; h[2, 1] += w * m.Z * g.Y; h[2, 2] += w * m.Z * g.Z;
        }
        var svd = h.Svd(true);
        //2 対応では H の rank=2 だが SVD は直交補空間を埋めるので回転は一意に決まる (符号は det 補正)
        if (svd.S[1] < 1E-10) return null; //rank<2 (平行ベクトル) は不定
        var u = svd.U; var vt = svd.VT;
        double det = (u * vt).Determinant();
        var d = MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.CreateDiagonal(3, 3, i => i == 2 ? det : 1);
        var r = u * d * vt;
        //Matrix3D の 9 引数コンストラクタは column-major (e11,e21,e31, e12,...) なので明示代入で行優先を避ける
        return new Matrix3D(
            r[0, 0], r[1, 0], r[2, 0],
            r[0, 1], r[1, 1], r[2, 1],
            r[0, 2], r[1, 2], r[2, 2]);
    }

    //260724Cl (/simplify): MultiplySample (行列×ベクトルの手書き展開) は既存の Matrix3D×Vector3d 演算子 (Matrix.cs、FMA 使用) の再実装だったため削除

    /// <summary>2 つの回転行列間の misorientation 角 (deg)。</summary>
    /// <param name="properSymmetries">260921Cl 追加: 結晶点群の proper 回転 (<see cref="EbsdDictionaryIndexer.GetProperRotations"/>、crystal Cartesian 系)。
    ///   渡すと r2·S の最小をとる (対称等価な方位を同一とみなす)。null なら対称考慮なし (従来の動作)</param>
    //旧シグネチャ: public static double MisorientationDeg(Matrix3D r1, Matrix3D r2)
    public static double MisorientationDeg(Matrix3D r1, Matrix3D r2, Matrix3D[]? properSymmetries = null)
    {
        //trace(R1ᵀ·R2)
        static double Angle(in Matrix3D r1, in Matrix3D r2)
        {
            double tr = r1.E11 * r2.E11 + r1.E21 * r2.E21 + r1.E31 * r2.E31
                      + r1.E12 * r2.E12 + r1.E22 * r2.E22 + r1.E32 * r2.E32
                      + r1.E13 * r2.E13 + r1.E23 * r2.E23 + r1.E33 * r2.E33;
            return Math.Acos(Math.Clamp((tr - 1) / 2, -1, 1)) * 180 / Math.PI;
        }
        double best = Angle(r1, r2);
        if (properSymmetries != null)
            foreach (var s in properSymmetries) best = Math.Min(best, Angle(r1, r2 * s));
        return best;
    }

    static readonly double GoldenAngle = Math.PI * (3 - Math.Sqrt(5)); //260725Cl 追加 (FibonacciSphereRotation 用)

    /// <summary>Fibonacci 球面格子の球点回転 (+z を格子点 di の方向 nHat へ回す回転)。260725Cl 追加 (/simplify):
    /// EbsdRadonIndexer.SeedRotation と EbsdDictionaryIndexer の重複実装を統合 (式・演算順は旧実装と同一 = ビット一致)</summary>
    internal static Matrix3D FibonacciSphereRotation(int di, int nSphere)
    {
        double z = 1 - 2.0 * (di + 0.5) / nSphere;
        double rxy = Math.Sqrt(Math.Max(0, 1 - z * z));
        double az = di * GoldenAngle;
        var nHat = new V3(rxy * Math.Cos(az), rxy * Math.Sin(az), z);
        var axis = V3.Cross(V3.UnitZ, nHat);
        return axis.Length < 1E-9
            ? (nHat.Z > 0 ? Matrix3D.IdentityMatrix : Matrix3D.Rot(new V3(1, 0, 0), Math.PI))
            : Matrix3D.Rot(axis.Normalized(), Math.Acos(Math.Clamp(nHat.Z, -1, 1)));
    }

    /// <summary>方位摂動 R' = Rot(ω̂,|ω|)·R0 (試料系左摂動、単位 deg)。260725Cl 追加 (/simplify):
    /// EbsdDictionaryIndexer.Perturb / EbsdRadonIndexer.Perturb / FormEBSD 側のローカル PerturbRotation の 3 重複を統合 (式・演算順は旧実装と同一)</summary>
    public static Matrix3D PerturbRotation(Matrix3D r0, double wxDeg, double wyDeg, double wzDeg)
    {
        double wx = wxDeg * Math.PI / 180, wy = wyDeg * Math.PI / 180, wz = wzDeg * Math.PI / 180;
        double len = Math.Sqrt(wx * wx + wy * wy + wz * wz);
        return len < 1E-12 ? r0 : Matrix3D.Rot(new V3(wx / len, wy / len, wz / len), len) * r0;
    }

    static int LowerBound(double[] arr, double v)
    {
        int lo = 0, hi = arr.Length;
        while (lo < hi) { int mid = (lo + hi) / 2; if (arr[mid] < v) lo = mid + 1; else hi = mid; }
        return lo;
    }

    static int UpperBound(double[] arr, double v)
    {
        int lo = 0, hi = arr.Length;
        while (lo < hi) { int mid = (lo + hi) / 2; if (arr[mid] <= v) lo = mid + 1; else hi = mid; }
        return lo;
    }

    #endregion
}
