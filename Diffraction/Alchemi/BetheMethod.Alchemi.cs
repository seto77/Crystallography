// 261217Cl 変更: null 許容の注釈
// 260807Cl 新規作成: ALCHEMI の **1D forward orientation engine** (A1′、設計 §5.3 / §5.4)。
//
// BetheMethod の partial として置いてあるのは、方位ループが AccVoltage / Crystal / BaseRotation /
// getEigenMatrix / getPotentialMatrix (いずれも private) を必要とするため。BetheMethod.cs 本体への
// 変更は `class` → `partial class` の 1 語だけで、ロジックは全部このファイルに閉じている
// (ロードマップの「solver 本体は新規ファイルに置き、BetheMethod.cs は薄い結線のみ」)。
//
// 既存 CBED / STEM / EBSD の worker・バッファ・総和順序には一切触れない (設計 §8 の別パス方式)。
// 骨格は cbed_DoWork から流用するが、**円形マスク・√N 正方格子の前提は持たない**
// (ALCHEMI は表面固定・入射傾斜・任意の 1D 配列)。(261230Cl 訂正)
//
// 流れ:
//   1. チャネル解決 (IonizationDataProvider)               … run 中は immutable
//   2. FixedUnion 基底 (走査の全方位で Find_gVectors して hkl の**真の union**を取る)
//   3. μ を (サイト × チャネル) ぶん **1 回だけ**組む       … μ は方位非依存 (AlchemiMuBuilder)
//   4. 方位ループ: reset_gVectors → getEigenMatrix → EVD → α = C⁻¹e₀ → AlchemiReduction.Yield
//   5. expanded-basis 診断 (代表 3 方位を 1.25 倍基底で再計算して差を測る)
//
// 同期実行の core だけを持つ。BackgroundWorker + イベント (設計 §5.3 の bwALCHEMI) は GUI (A4′) を
// 作るときに薄く被せる — 作者決定の着手順が「物理コア → 検証ツール → GUI」なので、
// まず CLI (AlchemiCheck) から素直に叩ける形にしてある。

using MathNet.Numerics.LinearAlgebra;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading;
using System.Threading.Tasks;
using static System.Buffers.ArrayPool<System.Numerics.Complex>;//BetheMethod.cs と同じ Shared (using 別名はファイル単位)
using DMat = MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix;
using DVec = MathNet.Numerics.LinearAlgebra.Complex.DenseVector;

namespace Crystallography;

public partial class BetheMethod
{
    #region ALCHEMI (260807Cl 追加)

    /// <summary>260807Cl 追加: 1D forward ALCHEMI シミュレーション (同期実行)。
    /// 既存 worker とは完全に別経路で、CBED/STEM/EBSD のバッファ・数値には触れない。
    /// 261118Cl 変更 (codex2 第 3・4 回の単位 4): <see cref="PrepareAlchemi"/> で入力を確定し、専用の BetheMethod で計算する
    /// (= <c>PrepareAlchemi(request).Run(progress, cancel)</c>)。以前はこの BetheMethod の共有の状態 (AccVoltage・BaseRotation・MaxNumOfBloch・
    /// Surface・Thicknesses・getU のキャッシュ) を書き換えて計算していたので、同じ結晶の SAED などと重なると互いの結果が混ざりえた。
    /// GUI のように計算を別のスレッドへ渡すときは、渡す前に UI のスレッドで <see cref="PrepareAlchemi"/> を呼ぶこと</summary>
    /// <param name="request">run 要求 (呼び出し後に書き換えても影響しないよう内部で必要分をコピーする)</param>
    /// <param name="progress">進捗通知 (null 可)。呼ばれるスレッドは不定</param>
    public AlchemiResult RunAlchemi(AlchemiRequest request, Action<AlchemiProgress>? progress = null, CancellationToken cancel = default)
        => PrepareAlchemi(request).Run(progress, cancel);

    /// <summary>261118Cl 追加 (単位 4): 入力を確定した ALCHEMI の run。<see cref="PrepareAlchemi"/> で作り、<see cref="Run"/> で計算する。
    /// 計算は専用の BetheMethod (結晶の写しの上) で行い、所有元の BetheMethod の状態には触れない。要求・結晶・全体の設定 (模型・ビーム選択) は
    /// 確定の時点の写しなので、その後に呼び出し側が変えても、この run には届かない。⚠ 同じ run の <see cref="Run"/> を並行に呼ばないこと</summary>
    public sealed class AlchemiRun
    {
        private readonly BetheMethod worker;
        /// <summary>確定した要求 (呼び出し側の要求の写し)。<see cref="AlchemiRequest.UseNativeSolver"/> は実際に使う値 (指定 かつ native が使える)</summary>
        public AlchemiRequest Request { get; }
        /// <summary>計算した結晶 (所有元の結晶の写し)</summary>
        public Crystal Crystal => worker.Crystal;
        internal AlchemiRun(BetheMethod worker, AlchemiRequest request) { this.worker = worker; Request = request; }
        /// <summary>確定した入力で計算する</summary>
        public AlchemiResult Run(Action<AlchemiProgress>? progress = null, CancellationToken cancel = default) => worker.RunAlchemiCore(Request, progress, cancel);
    }

    /// <summary>261118Cl 追加 (単位 4): ALCHEMI の入力を確定する。要求を深く複製して検査し、結晶の写し (<c>new Crystal(Crystal)</c>) の上に専用の
    /// BetheMethod を作って、今の全体の設定 (<see cref="RunSettings"/>) を固定する。native を使うかもここで確定する。
    /// 計算は返した <see cref="AlchemiRun.Run"/> で行う (別のスレッドで呼んでよい)</summary>
    public AlchemiRun PrepareAlchemi(AlchemiRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var snapshot = SnapshotAlchemiRequest(request);
        Validate(snapshot); // 複製した入力を検査する (検査の後に呼び出し側が書き換えても届かない)
        snapshot = snapshot with { UseNativeSolver = snapshot.UseNativeSolver && EigenEnabled };
        var worker = new BetheMethod(new Crystal(Crystal)) { pinnedRunSettings = RunSettings.Capture() };
        return new AlchemiRun(worker, snapshot);
    }

    /// <summary>261118Cl 追加 (単位 4): 要求を深く複製する (方位のビーム方向・表面・回転は成分まで、席の原子の添字は内側の配列まで)。
    /// ⚠ <see cref="AlchemiRequest.ChannelDataOverride"/> は配列だけを複製する。中の形状 (<see cref="IonizationData"/> の Shape) は任意の実装で
    /// 深く複製できないので、run の間は変えないこと (診断専用の口)</summary>
    private static AlchemiRequest SnapshotAlchemiRequest(AlchemiRequest r)
    {
        [return: System.Diagnostics.CodeAnalysis.NotNullIfNotNull(nameof(v))] static Vector3DBase? V(Vector3DBase? v) => v is null ? null : new Vector3DBase(v.X, v.Y, v.Z);
        return r with
        {
            BaseRotation = r.BaseRotation is null ? null! : new Matrix3D(r.BaseRotation),
            Orientations = r.Orientations?.Select(o => o is null ? null! : o with { BeamDirection = V(o.BeamDirection) }).ToArray()!,
            ThicknessesNm = r.ThicknessesNm?.ToArray()!,
            Sites = r.Sites?.Select(s => s is null ? null! : s with { AtomsIndices = s.AtomsIndices?.ToArray()! }).ToArray()!,
            Channels = r.Channels?.ToArray()!,
            Surface = V(r.Surface),
            ChannelDataOverride = r.ChannelDataOverride?.ToArray(),
            BasisOrientationIndices = r.BasisOrientationIndices?.ToArray(),
        };
    }

    /// <summary>261118Cl 追加 (単位 4): ALCHEMI の計算の本体 (旧 <see cref="RunAlchemi"/> の中身)。<see cref="PrepareAlchemi"/> が作った専用の
    /// BetheMethod の上で、確定した要求 (<see cref="SnapshotAlchemiRequest"/> の写し、UseNativeSolver は実際に使う値) で呼ぶ。
    /// この BetheMethod の共有の状態を書き換えるので、所有元の BetheMethod では呼ばない (テストの照合だけは例外)</summary>
    // 261118Cl 旧シグネチャ: public AlchemiResult RunAlchemi(AlchemiRequest request, Action<AlchemiProgress> progress = null, CancellationToken cancel = default)
    internal AlchemiResult RunAlchemiCore(AlchemiRequest request, Action<AlchemiProgress>? progress, CancellationToken cancel)
    {
        // ArgumentNullException.ThrowIfNull(request); // 261118Cl 変更前: 検査は PrepareAlchemi が複製した入力に対して行う
        // Validate(request);

        //--- run パラメータの確定 (private setter はここで代入する。設計 §2 の AccVoltage 注記) ---
        AccVoltage = request.IncidentEnergyKeV;
        BaseRotation = new Matrix3D(request.BaseRotation);
        MaxNumOfBloch = request.MaxNumOfBloch;
        Surface = new Vector3D(request.Surface.X, request.Surface.Y, request.Surface.Z);
        Thicknesses = [.. request.ThicknessesNm];
        var surface = new Vector3DBase(request.Surface.X, request.Surface.Y, request.Surface.Z);

        //--- 1. チャネル解決 (run 中は immutable。プロバイダ選択と範囲判定を実行中に持ち込まない) ---
        progress?.Invoke(new AlchemiProgress(AlchemiStage.ResolvingIonizationData, 0));
        var chData = new IonizationData[request.Channels.Length];
        //260813Cl: ChannelDataOverride は感度試験専用 (既定 null = 従来どおり)。
        //長さが合わないまま黙って片方だけ差し替わる事故を防ぐため、ここで弾く。
        if (request.ChannelDataOverride is { } ovr && ovr.Length != chData.Length)
            throw new ArgumentException(
                $"ChannelDataOverride の長さ {ovr.Length} が Channels の {chData.Length} と違う");
        for (int c = 0; c < chData.Length; c++)
            chData[c] = request.ChannelDataOverride?[c]
                        ?? IonizationDataProvider.Resolve(request.Channels[c], request.IncidentEnergyKeV);
        progress?.Invoke(new AlchemiProgress(AlchemiStage.ResolvingIonizationData, 1));
        cancel.ThrowIfCancellationRequested();

        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
        var u0 = getU(AccVoltage).Real.Real;

        //--- 2. FixedUnion 基底 ---
        progress?.Invoke(new AlchemiProgress(AlchemiStage.BuildingUnionBasis, 0));
        var (union, diagnostic) = BuildFixedUnion(request, request.Orientations, surface, kvac, u0, request.MaxNumOfBloch);
        progress?.Invoke(new AlchemiProgress(AlchemiStage.BuildingUnionBasis, 1));
        cancel.ThrowIfCancellationRequested();

        //--- 3-4. 本計算 ---
        var shape = new AlchemiTensorShape(request.Orientations.Length, request.ThicknessesNm.Length,
            request.Sites.Length, request.Channels.Length);
        var (dyn, dech, lcoh, mu00) = SolveOrientations(request, chData, union, request.Orientations, shape,
            surface, kvac, u0, progress, cancel);

        //--- 5. expanded-basis 診断 (設計 §5.4: 中心・両端を 1.25 倍基底で再計算) ---
        var expandedMaxRel = double.NaN;
        var accepted = true;
        var warnings = new List<string>(diagnostic.Warnings);
        if (request.ExpandedBasisFactor > 1)
        {
            progress?.Invoke(new AlchemiProgress(AlchemiStage.ExpandedBasisCheck, 0));
            expandedMaxRel = CheckExpandedBasis(request, chData, surface, kvac, u0, dyn, dech, shape, cancel);
            accepted = expandedMaxRel <= request.ExpandedBasisTolerance;
            if (!accepted)
                warnings.Add($"expanded basis ({request.ExpandedBasisFactor:f2}x) changes the total yield by {expandedMaxRel:e2} "
                    + $"(> {request.ExpandedBasisTolerance:e1}) — not accepted for quantitative fitting (設計 §5.4)");
            progress?.Invoke(new AlchemiProgress(AlchemiStage.ExpandedBasisCheck, 1));
        }

        var total = new double[dyn.Length];
        for (int i = 0; i < total.Length; i++) total[i] = dyn[i] + dech[i];

        return new AlchemiResult
        {
            Shape = shape,
            Dynamic = dyn,
            Dechannelled = dech,
            Total = total,
            CoherentPathLengthNm = lcoh,
            Basis = diagnostic with { ExpandedBasisMaxRelDiff = expandedMaxRel, AcceptedForFit = accepted, Warnings = [.. warnings] },
            ChannelData = chData,
            Orientations = [.. request.Orientations],
            ThicknessesNm = [.. request.ThicknessesNm],
            Sites = [.. request.Sites],
            ModelTier = request.ModelTier,
            IncidentEnergyKeV = request.IncidentEnergyKeV,
            Mu00Nm2 = mu00,
            UnitCellVolumeNm3 = Crystal.Volume,
            AbsorptionSources = ImaginaryPotentialAbsorption,//260811Cl 追加: 何を再注入したのかを結果に残す
        };
    }

    private static void Validate(AlchemiRequest r)
    {
        if (r.Orientations is null || r.Orientations.Length == 0) throw new ArgumentException("ALCHEMI: no orientations");
        if (r.ThicknessesNm is null || r.ThicknessesNm.Length == 0) throw new ArgumentException("ALCHEMI: no thicknesses");
        if (r.Sites is null || r.Sites.Length == 0) throw new ArgumentException("ALCHEMI: no site hypotheses");
        if (r.Channels is null || r.Channels.Length == 0) throw new ArgumentException("ALCHEMI: no ionization channels");
        if (r.ThicknessesNm.Any(t => t < 0 || !double.IsFinite(t))) throw new ArgumentException("ALCHEMI: thickness must be finite and non-negative");
        //同一 (Z,Shell) の重複はチャネル表の作り間違いなので hard error (STEM-EDX と同じ規律)
        if (r.Channels.Distinct().Count() != r.Channels.Length) throw new ArgumentException("ALCHEMI: duplicate ionization channel");
        if (r.BaseRotation is null) throw new ArgumentException("ALCHEMI: BaseRotation is null");
        // 261217Cl 追加 (N1-20): 要素の null (以前は計算の途中で NRE)
        if (r.Orientations.Any(o => o?.BeamDirection is null)) throw new ArgumentException("ALCHEMI: an orientation or its beam direction is null");
        if (r.Surface is null) throw new ArgumentException("ALCHEMI: Surface is null");
        if (r.Sites.Any(s => s?.AtomsIndices is null)) throw new ArgumentException("ALCHEMI: a site hypothesis or its atom indices is null");
        if (r.Channels.Any(c => c is null)) throw new ArgumentException("ALCHEMI: an ionization channel is null");
    }

    /// <summary>
    /// 260807Cl 追加: FixedUnion 基底 (設計 §5.4)。
    /// **走査の全方位で Find_gVectors を呼んで hkl の真の union を取る** — 「基準方位で 1 回」は union ではなく、
    /// 落ちた g の誤差は方位相関を持つので回帰がサイト固有 ICP と誤認する (ランダムノイズより危険)。
    /// BaseRotation は固定なので gCache は共有され、2 方位目以降はエワルド球スクリーニングだけで済む。
    /// </summary>
    private (Beam[] Union, AlchemiBasisDiagnostic Diagnostic) BuildFixedUnion(
        AlchemiRequest request, AlchemiOrientation[] orientations, Vector3DBase surface,
        double kvac, double u0, int maxNumOfBloch)
    {
        var map = new Dictionary<(int H, int K, int L), Beam>(maxNumOfBloch * 2);
        int centerOnly = 0;
        var centerIndex = orientations.Length / 2;
        for (int i = 0; i < orientations.Length; i++)
        {
            //260812Cl: 基底に使う方位を request で限定できる (診断専用・既定 null = 全方位で従来どおり)。
            //中心方位は基底に入らなくても CenterOnlyBeamCount の報告のため常に Find_gVectors する
            var isBasisSource = request.BasisOrientationIndices == null || Array.IndexOf(request.BasisOrientationIndices, i) >= 0;
            if (!isBasisSource && i != centerIndex) continue;
            var beams = Find_gVectors(BaseRotation!, getVecK0(kvac, u0, orientations[i].BeamDirection, surface), surface, maxNumOfBloch);
            if (i == centerIndex) centerOnly = beams.Length;
            if (!isBasisSource) continue;//260812Cl
            foreach (var b in beams)
                map.TryAdd(b.Index, b);//Vec / Ureal / Uimag は方位非依存なので最初の 1 本で足りる (P,Q は方位ごとに reset)
        }
        if (!map.ContainsKey((0, 0, 0)))
            throw new InvalidOperationException("ALCHEMI: the 000 beam is missing from the union basis — the incident boundary condition psi_g(0) = delta_g0 cannot be imposed");

        //決定的な順序: |g|² → h → k → l。000 は |g|=0 なので必ず先頭に来る (psi0 = e0 の前提)
        var union = map.Values
            .OrderBy(b => b.Vec!.Length2).ThenBy(b => b.Index.H).ThenBy(b => b.Index.K).ThenBy(b => b.Index.L)
            .ToArray();

        //走査内 min|s| (union が無駄に太っていないかの指標)。P ≤ 0 はここで捕まえる
        var minS = new double[union.Length];
        Array.Fill(minS, double.PositiveInfinity);
        bool nonPositiveP = false;
        foreach (var o in orientations)
        {
            var vecK0 = getVecK0(kvac, u0, o.BeamDirection, surface);
            for (int g = 0; g < union.Length; g++)
            {
                var (q, p) = getQP(union[g].Vec!, vecK0, surface);
                if (p <= 0) { nonPositiveP = true; continue; }
                var s = Math.Abs(Math.Sqrt(p * p / 4 + q) - p / 2);
                if (s < minS[g]) minS[g] = s;
            }
        }

        //この基底が F(s) に要求する s の上限。G = g_h − g_g なので max s = max|g| (両端が対向するペア)。
        //⚠小さい単位胞 × 系統反射列では Find_gVectors が長い 1 次元の列を選ぶので、ビーム数が
        //  穏やかでも |g| が線形に伸びてテーブル上限 (dataset v5 以後は s ≤ 16 Å⁻¹) を越え得る。実測: β-AlCo (a=0.286nm)
        //  250 keV の h00 列は 250 beams で s = 8.00 Å⁻¹ に達し、tail 未収録の Co-L2 が hard fail した
        //  (上限が 8 Å⁻¹ だった旧い表のときの例。今は上限を超えた分を 0 とし、打ち切りの上界を示す。261230Cl 訂正)
        var maxSAngstrom = union.Max(b => b.Vec!.Length) * 0.1;

        var tiltSpan = orientations.Max(o => o.TiltRad) - orientations.Min(o => o.TiltRad);
        var warnings = new List<string>();
        //260810Cl: 表は s ≤ 16 A^-1 まで実データを持つ。そこを越えた分は外挿されず
        //**0 で打ち切られ、上界 ε が宣言される** (旧 dataset の指数 tail は撤回済み)。
        //MaxNumOfBloch は 1600 で頭打ちにしてあり、実測の最大要求は 10.54 A^-1 なので
        //通常この警告は出ない — 出たら基底か電圧の設定を疑うべき状況である
        if (maxSAngstrom > IonizationFsTable.SMaxAngstromInv)
            warnings.Add($"the basis needs F(s) up to s = {maxSAngstrom:f2} A^-1, beyond the tabulated range "
                + $"({IonizationFsTable.SMaxAngstromInv:f0} A^-1) — that part of the form factor is truncated to zero "
                + "and reported as a bound, not extrapolated. Reduce MaxNumOfBloch or narrow the scan.");
        //設計 §5.4 の初期目安 (警告閾値であって最終判定ではない — 最終判定は expanded-basis 収束誤差)
        if (tiltSpan > 30e-3)
            warnings.Add($"tilt span {tiltSpan * 1e3:f1} mrad exceeds 30 mrad — outside the guaranteed range of a fixed union basis (narrow the scan range)");
        else if (tiltSpan > 10e-3)
            warnings.Add($"tilt span {tiltSpan * 1e3:f1} mrad is in the 10-30 mrad range — a true union plus the expanded-basis check is mandatory here");
        if (union.Length > 4 * Math.Max(centerOnly, 1))
            warnings.Add($"the union basis is {(double)union.Length / Math.Max(centerOnly, 1):f1}x the centre-only basis ({centerOnly} -> {union.Length} beams) — the scan range may be too wide for a fixed basis");
        if (nonPositiveP)
            warnings.Add("some union beams have P <= 0 (back-directed) at part of the scan and were skipped in the excitation-error diagnostic");

        var diagnostic = new AlchemiBasisDiagnostic(
            union.Length, centerOnly, tiltSpan,
            minS.Where(double.IsFinite).DefaultIfEmpty(double.NaN).Max(), maxSAngstrom,
            AlchemiBasisDiagnostic.Hash(union.Select(b => b.Index)),
            double.NaN, true, [.. warnings]);
        return (union, diagnostic);
    }

    /// <summary>260807Cl 追加: 方位ループ本体。μ は方位非依存なのでここに入る前に 1 回だけ組む。</summary>
    private (double[] Dyn, double[] Dech, double[] Lcoh, double[] Mu00) SolveOrientations(
        AlchemiRequest request, IonizationData[] chData, Beam[] union, AlchemiOrientation[] orientations,
        AlchemiTensorShape shape, Vector3DBase surface, double kvac, double u0,
        //Action<AlchemiProgress>? progress, CancellationToken cancel) // 261231Cl 変更前
        Action<AlchemiProgress>? progress, CancellationToken cancel, int[]? enlargedCheckOf = null) // 261231Cl 変更: 広げた基底での確かめのとき、各方位の元の番号 (失敗を知らせるため)
    {
        int bLen = union.Length, tLen = request.ThicknessesNm.Length;
        int nSite = request.Sites.Length, nCh = request.Channels.Length;

        //--- 3. μ (サイト × チャネル) ---
        //μ は結晶固定量 = 方位に依らない。FixedUnion なら run 全体でここ 1 回きり (設計 §3.2 の batch 設計)
        progress?.Invoke(new AlchemiProgress(AlchemiStage.BuildingMuMatrices, 0));
        var muBuilder = new AlchemiMuBuilder(Crystal, [.. union.Select(b => b.Index)]);
        var mu = new Complex[nSite * nCh][];
        var mu00 = new double[nSite * nCh];
        var maxSAngstrom = union.Max(b => b.Vec!.Length) * 0.1;
        for (int s = 0; s < nSite; s++)
            for (int c = 0; c < nCh; c++)
            {
                //260810Cl: dataset v5 では s > s_cert は 0 打ち切り + ε 宣言なので、ここで
                //落ちるのは **運動学的に不可能な要求**だけになった (この E0 では Ewald 球上に
                //その散乱ベクトルを持つビーム対が存在しない = 電圧を上げるか基底を狭めるしかない)。
                //素の例外は「どのチャネルが、どこまでの s を要求して落ちたか」を伝えないので文脈を足す
                try { mu[s * nCh + c] = muBuilder.Build(chData[c], request.Sites[s], request.ModelTier); }
                catch (InvalidOperationException ex)
                {
                    throw new InvalidOperationException(
                        $"ALCHEMI: channel {chData[c].Target.ShortLabel} cannot cover this basis. "
                        + $"The {union.Length}-beam union needs F(s) up to s = {maxSAngstrom:f2} A^-1 "
                        + $"(tabulated to {IonizationFsTable.SMaxAngstromInv:f0} A^-1). "
                        + "Reduce MaxNumOfBloch, narrow the scan, or drop this channel. Inner: " + ex.Message, ex);
                }
                mu00[s * nCh + c] = muBuilder.Mu00(chData[c], request.Sites[s]);
                progress?.Invoke(new AlchemiProgress(AlchemiStage.BuildingMuMatrices, (double)(s * nCh + c + 1) / (nSite * nCh)));
            }
        cancel.ThrowIfCancellationRequested();

        //--- 4. 方位ループ ---
        uDictionary.Clear();
        var potentialMatrix = getPotentialMatrix(union);
        var psi0 = new Complex[bLen];
        psi0[0] = Complex.One;//境界条件 psi_g(0) = delta_g0 (union は 000 が先頭)

        var dyn = new double[shape.Length];
        var dech = new double[shape.Length];
        var lcoh = new double[shape.OrientationCount * tLen];
        int done = 0;
        var options = new ParallelOptions { CancellationToken = cancel };
        if (request.MaxDegreeOfParallelism > 0) options.MaxDegreeOfParallelism = request.MaxDegreeOfParallelism;

        // 261231Cl 追加 (作者の決定): 固有値計算の失敗 (NaN・±∞) があれば、欠けた曲線を返さずに計算を止めて、方位と段を知らせる (以前はその方位だけが黙って NaN になった)
        void RequireFinite(ReadOnlySpan<Complex> values, int oi, NumericStage stage, NativeWrapper.NativeSolveStatus status)
        {
            foreach (var v in values)
                if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                    throw new NumericFailureException(new NumericFailure(0, enlargedCheckOf?[oi] ?? oi, stage, status), string.Create(System.Globalization.CultureInfo.InvariantCulture,
                        $"ALCHEMI numeric failure ({Crystal?.Name?.Trim()}) at {AccVoltage:g6} kV, orientation #{enlargedCheckOf?[oi] ?? oi} (tilt {orientations[oi].TiltRad * 1000:g4} mrad), {bLen} beams{(enlargedCheckOf == null ? "" : " (check with more beams)")}: {stage} {status}"));
        }

        try // 261231Cl 追加
        {
        Parallel.For(0, orientations.Length, options, oi =>
        {
            var o = orientations[oi];
            var vecK0 = getVecK0(kvac, u0, o.BeamDirection, surface);
            var eigenMatrix = Shared.Rent(bLen * bLen);
            var beams = System.Buffers.ArrayPool<Beam>.Shared.Rent(bLen);
            try
            {
                reset_gVectors(bLen, union, BaseRotation!, vecK0, surface, ref beams);
                getEigenMatrix(bLen, beams, ref eigenMatrix, potentialMatrix);

                Complex[] eigenValues, eigenVectors, alpha;
                // if (request.UseNativeSolver && EigenEnabled) // 261118Cl 変更前
                if (request.UseNativeSolver) // 261118Cl 変更 (単位 4): 実際に使う値は PrepareAlchemi が確定した (指定 かつ native が使える)
                {
                    (eigenValues, eigenVectors) = NativeWrapper.EigenSolver(bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray());
                    alpha = NativeWrapper.PartialPivLuSolve(bLen, eigenVectors, psi0);
                }
                else
                {
                    var evd = new DMat(bLen, bLen, eigenMatrix.AsSpan()[..(bLen * bLen)].ToArray()).Evd(Symmetricity.Asymmetric);
                    eigenValues = ((DVec)evd.EigenValues).Values;
                    eigenVectors = ((DMat)evd.EigenVectors).Values;
                    alpha = ((DVec)((DMat)evd.EigenVectors).LU().Solve(new DVec((Complex[])psi0.Clone()))).Values;
                }
                AlchemiEigenHookForTest?.Invoke(oi, eigenValues, alpha); // 261231Cl 追加 (試験専用)
                RequireFinite(eigenValues, oi, NumericStage.Evd, NativeWrapper.NativeSolveStatus.NonFiniteEigen); // 261231Cl 追加 (3 行)
                RequireFinite(eigenVectors.AsSpan(0, bLen * bLen), oi, NumericStage.Evd, NativeWrapper.NativeSolveStatus.NonFiniteEigen);
                RequireFinite(alpha.AsSpan(0, bLen), oi, NumericStage.Boundary, NativeWrapper.NativeSolveStatus.NonFiniteSolve);

                //260811Cl: 虚部の出所を明示的に渡す。既定に頼らず毎回引き渡すのは、getU 側の宣言と
                //再注入側の前提を **1 本の線でつなぐ**ため (宣言が TDS 以外になった瞬間に Yield が落ちる)
                //260829Cl: P_g/P_0 も渡し、L_coh の生存流束を法線電流 Σ(P_g/P_0)|ψ_g|² で数える
                //(行割り修正後の厳密な保存量。系統列では P_g ≈ P_0 なので差は ~10⁻³ 以下)
                var pOverP0 = new double[bLen];
                for (int g = 0; g < bLen; g++)
                    pOverP0[g] = beams[g].P / beams[0].P;
                // var reduction = new AlchemiReduction(bLen, eigenValues, eigenVectors, alpha, request.ThicknessesNm,
                //     ImaginaryPotentialAbsorption, pOverP0); // 261111Cl 変更前
                //261111Cl 変更: 縮約の行列積も固有値計算と同じく request.UseNativeSolver に従う (managed を指定したら全部 managed。結果は丸め誤差の範囲で同じ)
                var reduction = new AlchemiReduction(bLen, eigenValues, eigenVectors, alpha, request.ThicknessesNm,
                    // ImaginaryPotentialAbsorption, pOverP0, useNative: request.UseNativeSolver && EigenEnabled); // 261118Cl 変更前
                    ImaginaryPotentialAbsorption, pOverP0, useNative: request.UseNativeSolver); // 261118Cl 変更 (単位 4): 確定した値
                var l = reduction.CoherentPathLengthNm();//方位あたり 1 回 (以後キャッシュ)
                for (int t = 0; t < tLen; t++) lcoh[oi * tLen + t] = l[t];

                for (int s = 0; s < nSite; s++)
                    for (int c = 0; c < nCh; c++)
                    {
                        var y = reduction.Yield(mu[s * nCh + c], mu00[s * nCh + c], Crystal.Volume, request.IncludeDechannelledComponent);
                        for (int t = 0; t < tLen; t++)
                        {
                            var i = shape.Index(oi, t, s, c);
                            dyn[i] = y.Dynamic[t];
                            dech[i] = y.Dechannelled[t];
                        }
                    }
                // 261231Cl 変更 (codex2): finally から移した。失敗した方位では知らせない (知らせる先が例外を投げると、元の失敗が消える)
                progress?.Invoke(new AlchemiProgress(AlchemiStage.SolvingOrientations,
                    (double)Interlocked.Increment(ref done) / orientations.Length));
            }
            finally
            {
                Shared.Return(eigenMatrix);
                System.Buffers.ArrayPool<Beam>.Shared.Return(beams);
                //progress?.Invoke(new AlchemiProgress(AlchemiStage.SolvingOrientations, // 261231Cl 変更前 (2 行)
                //    (double)Interlocked.Increment(ref done) / orientations.Length));
            }
        });
        }
        catch (AggregateException ae) when (ae.Flatten().InnerExceptions.All(x => x is NumericFailureException)) // 261231Cl 追加: 並列の包みを外し、番号の一番小さい方位の失敗を渡す
        {
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Throw(ae.Flatten().InnerExceptions.Cast<NumericFailureException>().Aggregate((a, b) => NumericFailure.Compare(b.Failure, a.Failure) < 0 ? b : a));
            throw;
        }
        return (dyn, dech, lcoh, mu00);
    }

    /// <summary>261231Cl 追加 (試験専用): 方位ごとの固有値計算の直後に呼ぶ (方位の番号、固有値、α)。失敗を注入する</summary>
    internal Action<int, Complex[], Complex[]>? AlchemiEigenHookForTest { get; set; }

    /// <summary>260807Cl 追加: expanded-basis 診断 (設計 §5.4)。
    /// 中心・両端の 3 方位を <see cref="AlchemiRequest.ExpandedBasisFactor"/> 倍の基底で解き直し、
    /// Total yield の最大相対差を返す。固定基底からの g 欠落は方位相関を持つので、
    /// この差が閾値を超えたら fit 不適格にする (曲線を混ぜて隠さない)。</summary>
    private double CheckExpandedBasis(AlchemiRequest request, IonizationData[] chData, Vector3DBase surface,
        double kvac, double u0, double[] dyn, double[] dech, AlchemiTensorShape shape, CancellationToken cancel)
    {
        var pick = new[] { 0, request.Orientations.Length / 2, request.Orientations.Length - 1 }.Distinct().ToArray();
        var subset = pick.Select((oi, i) => request.Orientations[oi] with { Index = i }).ToArray();
        var expandedMax = (int)Math.Round(request.MaxNumOfBloch * request.ExpandedBasisFactor);

        //⚠ union は「走査全体」で作る。部分集合だけで作ると基底が縮んで比較にならない
        var (expandedUnion, _) = BuildFixedUnion(request, request.Orientations, surface, kvac, u0, expandedMax);
        var subShape = new AlchemiTensorShape(subset.Length, shape.ThicknessCount, shape.SiteCount, shape.ChannelCount);
        var (exDyn, exDech, _, _) = SolveOrientations(request, chData, expandedUnion, subset, subShape,
            surface, kvac, u0, null, cancel, enlargedCheckOf: pick); // 261231Cl 変更: enlargedCheckOf を追加

        double worst = 0, scale = 0;
        for (int i = 0; i < pick.Length; i++)
            for (int t = 0; t < shape.ThicknessCount; t++)
                for (int s = 0; s < shape.SiteCount; s++)
                    for (int c = 0; c < shape.ChannelCount; c++)
                    {
                        var a = dyn[shape.Index(pick[i], t, s, c)] + dech[shape.Index(pick[i], t, s, c)];
                        var b = exDyn[subShape.Index(i, t, s, c)] + exDech[subShape.Index(i, t, s, c)];
                        worst = Math.Max(worst, Math.Abs(a - b));
                        scale = Math.Max(scale, Math.Abs(b));
                    }
        return scale > 0 ? worst / scale : worst;
    }

    #endregion
}
