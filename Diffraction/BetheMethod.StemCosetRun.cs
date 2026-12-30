using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Drawing;
using System.Linq;
using System.Runtime.ExceptionServices;
using System.Threading;
using Complex = System.Numerics.Complex; // 261221Ch 追加

namespace Crystallography;

/// <summary>261219Cl 新規: STEM の行列共有の方法 (BetheMethod.StemCoset.cs) を RunSTEM の 1 つの方法として使うための計画 (受理のとき) と実行 (ワーカー)。
/// 条件は受理のときにすべて決めて固定する。製品の経路は研究用の環境変数 RECIPRO_STEM_COSET_* を見ない</summary>
public partial class BetheMethod
{
    /// <summary>261219Cl 追加: 行列共有の方法で走る条件 (RunSTEM が受理のときに決める)</summary>
    /// <param name="Matrices">行列の個数 (ZOLZ の剰余類の数。対称で省く前)</param>
    /// <param name="Labels">1 つの行列の次元の見積もり</param>
    /// <param name="Workers">同時に計算する剰余類の数 (並列の本数とメモリの予算から。1 つの剰余類の中も並列)</param>
    /// <param name="MissingFolzAngle">像に効くのに基底に入っていない第 1 ラウエ帯の輪の角 (rad)。無ければ NaN</param>
    private sealed record StemCosetPlan(StemDirectionGrid Grid, double PMax, int HolzLayers, bool Thermal, StemTdsKernel Kernel, int Matrices, int Labels, int Workers, string MemoryDetail, double MissingFolzAngle)
    {
        /// <summary>層の数を自動で決めたか</summary>
        public bool AutoLayers { get; init; }
        /// <summary>自動で、輪が見えるのに第 1 ラウエ帯を入れられなかった理由 (無ければ None・空)</summary>
        public StemCosetObstacle LayerObstacle { get; init; }
        public string LayerReason { get; init; } = "";
        /// <summary>晶帯軸に沿う入射の、第 1 ラウエ帯の輪の半径 (nm⁻¹) と、そこでの熱振動の減衰 exp(−B p²/2)</summary>
        public double RingRadius { get; init; }
        public double RingDamping { get; init; }
        /// <summary>261220Cl 追加: 像に効く最初のラウエ帯の番号 (輪の半径と減衰はこの帯のもの)。<see cref="FirstLaueZone(StemDirectionGrid, Func{int, double})"/></summary>
        public int FirstLaueZone { get; init; } = 1;
        /// <summary>261219Cl 追加: 同時に計算する組に使ってよいメモリ (バイト)</summary>
        public double Budget { get; init; }
        /// <summary>261220Cl 追加 (codex2 a51 A-1): 基底の半径 (弾性散乱角の上限) を指定したか</summary>
        public bool RadiusGiven { get; init; }
        /// <summary>261220Cl 追加 (codex2 a50 ②): STEM-EDX を求めるときの基底の半径の既定 (nm⁻¹、求めないときは 0) と、自動でそれより狭めた理由 (狭めていなければ None・空)。
        /// 理由は、種類ごとに最も狭い半径で断られたときのもの。EdxObstacle は使った半径のすぐ上で断られた種類</summary>
        public double EdxRadius { get; init; }
        public StemCosetObstacle EdxObstacle { get; init; }
        public string EdxReason { get; init; } = "";
        /// <summary>261220Cl 追加: 占有率が 0 でない原子の等方性の B の最小 (nm²)。0 = 熱振動の無い原子がある。261222Cl 追記: 異方性の席は変位テンソルの面内の最小の主値で数える (面内のどれかの向きに揺れなければ 0)</summary>
        public double SmallestB { get; init; }
        /// <summary>261222Cl 追加: 熱振動の無い (B = 0 の) 原子があるか。面内のどれかの向きに揺れないだけの異方性の席 (SmallestB = 0 になる) は含めない</summary>
        public bool StaticAtoms { get; init; }
        /// <summary>261222Cl 追加: 輪が弱いとみなして入れなかったが、減衰が <see cref="StemCosetFaintFolz"/> 以上あるときの、輪を入れるのに要る基底の半径 (nm⁻¹)。それ以外は NaN</summary>
        public double FaintRingReach { get; init; } = double.NaN;
        /// <summary>261220Cl 追加: 入射の方向の、結晶の周期 (nm) = 1 / 層の間隔。同じ構造をくり返しただけの単位胞でも縮めない
        /// (像に効く最初のラウエ帯の番号で割ると、3 層に 1 層だけ微量の元素がある結晶のように、弾性散乱では見えない周期を見落とす。codex2 a51 A-3)</summary>
        public double Period { get; init; }
    }

    /// <summary>行列共有の方法で走るときの条件 (RunSTEM の複製だけが持つ)。null なら入射方向別の方法か、層ごとの計算 (<see cref="stemMultislice"/>) (261230Cl 訂正)</summary>
    private StemCosetPlan? stemCosetPlan;

    // 261221Ch 変更前
    /// <summary>Auto が入射方向別の方法を選んだ理由 (RunSTEM の複製だけが持つ)</summary>
    // private string stemMethodReason = "";
    // private StemCosetObstacle stemMethodObstacle;

    /// <summary>261219Cl 追加: <see cref="RunSTEM"/> がどの方法で計算するかを、計算せずに調べる (画面と MCP の案内・注記のため。値の誤りは RunSTEM と同じ例外)。
    /// options.AngularStep は必ず数で渡す。空きメモリも見るので、実際の計算までに変わることがある (使った方法は結果の Method)</summary>
    /// <param name="images">像の数 (厚さ × 焦点)</param>
    /// <param name="pixels">1 枚の画素の数</param>
    /// <param name="edxChannels">STEM-EDX のチャネルの数 (メモリの見積もりに使う)</param>
    /// <param name="conventionalBasis">入射方向別の方法だけの基底の指定 (RunSTEM の holzBothSides・holzImportance) を渡すつもりか</param>
    /// <param name="rawIq">EDX の像の Fourier 係数 (<see cref="StemIonizationRequest.CaptureRawIq"/>) を残すつもりか (残すのは入射方向別の方法だけ。261222Cl 追加)</param>
    public StemMethodForecast ForecastStemMethod(StemCalculationOptions options, double voltage, Matrix3D baseRotation, double convergenceAngle, int images, int pixels,
        Solver solver = Solver.Auto, int thread = 0, int edxChannels = 0, StemTdsKernel? tdsKernel = null, bool conventionalBasis = false, bool rawIq = false) // 261220Cl 変更: 旧 bool edx // 261222Cl 変更: rawIq を追加
    {
        ArgumentNullException.ThrowIfNull(options);
        // 261221Ch 変更前
        // if (options.Method == StemMethod.Conventional) return new(StemMethod.Conventional, StemCosetObstacle.None, "", 0, 0, double.NaN);
        // if (double.IsNaN(options.AngularStep)) throw new ArgumentException("The angular step must be given.", nameof(options));
        if (options.Method != StemMethod.Conventional && double.IsNaN(options.AngularStep)) throw new ArgumentException("The angular step must be given.", nameof(options)); // 261221Ch
        // 261225Cl 変更: 行列共有は、原子の層の積み重ねで計算する。層の取り方と、刻みを指定したときは入射方向の数と刻みを答える (自動の刻みは、レンズの条件と結晶で決まるので、計算の結果で示す)
        var refused = (Obstacle: StemCosetObstacle.None, Reason: ""); bool layered = options is { Method: not StemMethod.Conventional, StructureMatrix: false };
        if (layered && options.AngularStep != 0) CheckStemInput(convergenceAngle, 0, convergenceAngle, options.AngularStep);
        if (layered && (refused = StemLayerObstacle(solver, conventionalBasis, tdsKernel, rawIq)).Obstacle == StemCosetObstacle.None)
        {
            var stack = StemHow(options).Stack(Crystal, baseRotation, voltage); StemIncidentGrid? steps = null;
            if (options.AngularStep > 0) { var symmetry = stack.Symmetry(); steps = StemIncidentGrid.ForStep(stack, Math.Sin(convergenceAngle) / UniversalConstants.Convert.EnergyToElectronWaveLength(voltage), options.AngularStep, StemUseSymmetry ? symmetry : symmetry[..1]); }
            return new(StemMethod.Coset, StemCosetObstacle.None, "", 0, 0, double.NaN) { LatticeAligned = true, IncidentCount = steps?.Points.Length ?? 0, AngularStep = steps?.Step ?? double.NaN, Layers = LayerSummary(stack) };
        }
        var w = (BetheMethod)MemberwiseClone();
        (w.AccVoltage, w.BaseRotation, w.uDictionary) = (voltage, new Matrix3D(baseRotation), new()); // 261220Cl 変更: 構造因子の表も別にする (結晶のほかの計算と共有しない)
        var (plan, obstacle, reason) = layered ? (null, refused.Obstacle, refused.Reason) : w.PlanStemCoset(options, convergenceAngle, solver, thread, edxChannels, conventionalBasis, tdsKernel, images, pixels, rawIq); // 261222Cl 変更: rawIq
        // return plan == null ? new(StemMethod.Conventional, obstacle, reason, 0, 0, double.NaN) // 261222Cl 変更前
        // 261222Cl 変更: 入射方向別でも、逆格子にそろえた格子を使うなら、その方向の数と刻みを答える。HOLZ が乗らない格子は、使うビームによって正方の格子になりうるので、正方の格子として答える
        var aligned = plan == null && w.PerDirectionGrid(convergenceAngle, options.AngularStep) is { HolzAligned: true } g ? g : null;
        return plan == null ? new(StemMethod.Conventional, obstacle, reason, 0, 0, double.NaN) { LatticeAligned = aligned != null, IncidentCount = aligned?.IncidentCount ?? 0, AngularStep = aligned?.EffectiveStep ?? double.NaN }
            : new(StemMethod.Coset, StemCosetObstacle.None, "", plan.Matrices, plan.Labels, Math.Asin(Math.Min(1, plan.PMax * UniversalConstants.Convert.EnergyToElectronWaveLength(voltage))))
            { HolzLayers = plan.HolzLayers, HolzObstacle = plan.LayerObstacle, IncidentCount = plan.Grid.IncidentCount, AngularStep = plan.Grid.EffectiveStep, LatticeAligned = true };
    }

    /// <summary>261222Cl 追加 (StemDoWork から分けた。計算と予測で共通): 入射方向別の方法が、渡された正方の格子の代わりに使う、逆格子にそろえた格子。使えない条件 (傾いた入射・面、指数の高い晶帯軸、研究用の q の指定) なら null。
    /// 使うビームが全部この格子に乗るかは、計算のときに確かめる (HolzAligned なら、心出しで許されるビームは必ず乗る)</summary>
    /// <param name="step">刻みの上限 (rad)</param>
    private StemDirectionGrid? PerDirectionGrid(double convergenceAngle, double step)
        => StemLatticeGridForTest != false && StemEnv("RECIPRO_STEM_QNMAX") == null && step > 0 && step < convergenceAngle
            && (new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length <= 1e-12
            ? StemDirectionGrid.Create(Crystal, BaseRotation!, AccVoltage, convergenceAngle, step, lensWeights: StemLensWeightsForTest) : null;

    /// <summary>行列共有の方法の基底の半径 (nm⁻¹) の既定の下限 (像だけを求めるとき)。収束の円の外に 20 nm⁻¹ の余裕をとり、30 を下回らない
    /// (200 kV・25 mrad で 30。Si [001]・B = 0.5 Å²・40 nm までの BF・ABF・LAADF が凍結フォノンのコヒーレントな像と 1 % 以内で一致した値)</summary>
    private static double DefaultStemCosetPMax(double convergenceRadius) => Math.Max(30, convergenceRadius + 20);

    // 261220Ch 測定例を更新。半径だけを広げた比較と HOLZ の最高次数も上げた比較を分ける。
    /// <summary>261220Cl 追加: STEM-EDX も求めるときの、基底の半径 (nm⁻¹) の既定。電離は原子のすぐそばで起きるので、高い角へ散乱した波の一次の干渉が効き、像より広い基底が要る。
    /// 干渉の項は exp(−B p²/2) の程度で弱まるので、熱振動が弱いほど広くする (codex2 a50 B)。以下は [001] 入射で、入射方向の格子をそろえた単位胞平均の差の例。まず HOLZ の最高次数 L を 0 に固定し、基底の半径 p だけを変えた場合。
    /// <para>B ≥ 0.3 Å² では像だけのときより 10 nm⁻¹ 広い。B = 0.5 Å²・200 kV・25 mrad の p = 40 nm⁻¹ (約 100 mrad) で Au-L は 65 nm⁻¹ との差が最大 0.66 % (30 nm⁻¹ では 4.24 %)。300 kV・30 mrad では最大 1.17 %。</para>
    /// <para>0 &lt; B &lt; 0.3 Å² では 20 nm⁻¹ 広い。B = 0.2 Å²・200 kV・25 mrad・20 nm で p = 50 と 80 nm⁻¹ の差は SrTiO₃ の Sr-K で 0.32 %、Au-L で 0.78 %。</para>
    /// <para>B = 0 の原子があるときは 30 nm⁻¹ 広い。SrTiO₃ で全原子の B = 0、同じ入射条件・厚さで p = 60 と 90 nm⁻¹ の差は Ti-K で 0.79 %、Sr-K で 2.44 % (50 nm⁻¹ では 1.83 % と 4.88 %、40 nm⁻¹ では 4.34 % と 9.79 %)。</para>
    /// <para>B = 0 の Au [001] (200 kV・25 mrad・5 nm と 20 nm) で自動の L = 1・p = 60 nm⁻¹ と比較。Au-L・Au-M の平均差の絶対値は L = 1・p = 95 nm⁻¹ を参照にすると 1.5〜3.9 %、L = 3・p = 90 nm⁻¹ では 9.1〜24.5 %。
    /// 画素ごとの絶対差の最大を参照像の最大強度で割ると、それぞれ 4.4〜11.3 % と 29.1〜64.4 %。いずれも有限の基底同士の比較。</para></summary>
    /// <param name="smallestB">占有率が 0 でない原子の等方性の B の最小 (nm²)。異方性の席は、変位テンソルの面内の最小の主値 (261222Cl)</param>
    private static double EdxStemCosetPMax(double convergenceRadius, double smallestB) => DefaultStemCosetPMax(convergenceRadius) + (smallestB >= 0.003 ? 10 : smallestB > 0 ? 20 : 30);

    /// <summary>第 1 ラウエ帯 (FOLZ) の輪が像に効くとき、基底の半径を輪の半径の何倍まで広げるか。静止格子の Si [001]・200 kV・40 nm で、
    /// 30 nm⁻¹ (輪の 0.76 倍) では BF が 4.7 % 過大、1.26 倍では 1.5 倍との差が画素でも 0.2 % 以下</summary>
    private const double StemCosetFolzMargin = 1.25;

    /// <summary>FOLZ の輪が像に効く条件: 輪での熱振動の減衰 exp(−B p²/2) (強度) がこれ以上。このとき層の数の自動は第 1 ラウエ帯まで入れ、基底を輪の外まで広げる。
    /// 室温の結晶の多く (Si の B = 0.5 Å² で 0.02) では輪が弱い。層 0 と層 1 の像の差 (200 kV・25 mrad・40 nm まで・8 つの結晶。方向の格子は HOLZ に合わせた) は、B = 0.5 Å² で BF〜LAADF の平均が 1 % 以内、
    /// 80–250 mrad は層 0 のほうが 0〜5 % 高い。減衰が 0.5 になる Al2O3 [001] (B = 0.2 Å²) では BF が 40 nm で 1.7 % 高い</summary>
    private const double StemCosetFolzDamping = 0.2;

    /// <summary>261222Cl 追加: 輪を入れない条件のうち、輪を含む検出器の強度が数 % 以上低くなりうることを知らせる、減衰の下限。
    /// Zn と O の単位胞 (4.1 × 5.2 × 7.4 Å、輪 82 mrad)・200 kV・α 10 mrad で、層 0 の平均の強度は、輪の外まで広げた層 1 に対して次のとおり (60–120 mrad、10 nm と 30 nm)。
    /// 減衰 0.03 で +7 % と +1 %、0.05 で +5 % と −1 %、0.10 で +2 % と −4 %、0.15 で −2 % と −8 %、0.19 で −5 % と −10 %。薄い所で高いのは、投影ポテンシャルの近似による分</summary>
    private const double StemCosetFaintFolz = 0.1;

    /// <summary>行列共有の方法の行列の次元の上限 (Auto と、FOLZ の輪まで広げるかの判定)。行列は作らず FFT で伝播するので、伝播の時間は次元にほぼ比例する。
    /// これを超えるのは第 1 ラウエ帯の輪が遠い高い加速電圧・大きな単位胞</summary>
    // private const int StemCosetAutoMaxLabels = 2500; // 261219Cl 変更前 (固有分解では、これを超えると行列 1 つに 1 分以上かかった)
    private const int StemCosetAutoMaxLabels = 20000;

    /// <summary>261219Cl 追加 (codex2 a25): TDS を求めるときの、出口の横の波数 p の数の上限 (Auto と、FOLZ の輪まで広げるかの判定)。TDS の核は p × p の行列なので、時間は p の数の 2 乗より速く増える
    /// (スピネル [001] 200 kV・20 nm・32 並列で、468 個 3 秒、930 個 (層 1) 33 秒、1861 個 36 秒)。5000 個は単位胞の面内の面積がおよそ 1.8 nm²</summary>
    private const int StemCosetAutoMaxExit = 5000;
    /// <summary>出口の p の数の、どの指定でも超えられない上限 (核の配列の大きさが int に収まる)</summary>
    private const int StemCosetMaxExit = 40000;

    /// <summary>HOLZ の投影を方向の格子に乗せるために、方向の数が増えてよい倍率</summary>
    private const double StemCosetGridGrowth = 4;

    /// <summary>行列共有の方法が使えるかを調べて条件を決める。使えなければ Plan は null で、理由を英語で返す (指定の値そのものの誤りは例外)。
    /// RunSTEM の複製 (電圧・向き・結晶・設定を入れた後) で呼ぶ。
    /// <para>検出器の角では方法を変えない: Si [001]・200 kV・40 nm の 65–120 mrad で、凍結フォノンに対する合計は剰余類 +1 %・従来 −8 %、像の形の差も剰余類のほうが小さい (261219)。
    /// 弾性の像が基底の半径で切れる (30 nm⁻¹ = 75 mrad) のは入射方向別の方法も同じで (N80 の 90–120 mrad の弾性は 3 %)、結果の要約に書く</para></summary>
    // 261221Ch 変更前
    // private (StemCosetPlan? Plan, StemCosetObstacle Obstacle, string Reason) PlanStemCoset(StemCalculationOptions options, double convergenceAngle, Solver solver, int thread, int ions,
        // bool conventionalBasis, StemTdsKernel? kernel, int images, int pixels, bool rawIq = false)
    private (StemCosetPlan? Plan, StemCosetObstacle Obstacle, string Reason) PlanStemCoset(StemCalculationOptions? options, double convergenceAngle, Solver solver, int thread, int ions,
        bool conventionalBasis, StemTdsKernel? kernel, int images, int pixels, bool rawIq = false) // 261221Ch
    {
        if (options == null || options.Method == StemMethod.Conventional) return (null, StemCosetObstacle.None, ""); // 261221Ch 追加: 予測・確定共通
        // 指定の値の誤り (方法の選び方とは別に断る)
        if (!Enum.IsDefined(options.Method)) throw new ArgumentOutOfRangeException(nameof(options), options.Method, "Unknown STEM method.");
        if (options.HolzLayers is < 0 or > StemCalculationOptions.MaxHolzLayers) throw new ArgumentOutOfRangeException(nameof(options), options.HolzLayers, "HolzLayers must be between 0 and 8.");
        if (!double.IsNaN(options.AngularStep) && !(options.AngularStep > 0 && options.AngularStep < convergenceAngle)) throw new ArgumentOutOfRangeException(nameof(options), options.AngularStep, "AngularStep must be positive and smaller than the convergence angle (or NaN).");
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage);
        double conv = Math.Sin(convergenceAngle) / lambda;
        if (!double.IsNaN(options.PMax) && !(options.PMax >= conv && options.PMax < 0.5 * kvac))
            throw new ArgumentOutOfRangeException(nameof(options), options.PMax, FormattableString.Invariant($"PMax must be between the radius of the probe aperture ({conv:g4} nm^-1) and half the wave number ({0.5 * kvac:g4} nm^-1), or NaN."));

        bool auto = options.Method == StemMethod.Auto;
        if (!NativeWrapper.Enabled) return (null, StemCosetObstacle.NoNativeLibrary, "the native library is not available");
        if (conventionalBasis) return (null, StemCosetObstacle.ConventionalSettings, "the HOLZ basis options apply to the per-direction method only");
        if (rawIq) return (null, StemCosetObstacle.ConventionalSettings, "the Fourier coefficients of the EDX images (CaptureRawIq) are kept by the per-direction method only"); // 261220Cl 追加 (codex2 a49)
        if (kernel == StemTdsKernel.Midpoint) return (null, StemCosetObstacle.ConventionalSettings, "the midpoint TDS kernel belongs to the per-direction method");
        if (solver != Solver.Auto) return (null, StemCosetObstacle.ConventionalSettings, "a solver was specified for the per-direction method");
        if (UseNonLocalAbsorption) return (null, StemCosetObstacle.NonLocalAbsorption, "non-local absorption is not supported by the shared-matrix method");
        if ((new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12) return (null, StemCosetObstacle.TiltedSurface, "the specimen surface is not normal to the beam");
        // if (Crystal.Atoms.Any(a => a.Occ != 0 && a.Dsf is { UseIso: false, IsZero: false })) return (null, StemCosetObstacle.AnisotropicDisplacement, "anisotropic displacement parameters are not supported by the shared-matrix method"); // 261222Cl 変更前
        // 261222Cl 変更: 異方性の原子変位は、席ごとの変位テンソルで計算する (核は StemExactKernel、伝播の吸収は TensorAbsorption)。自動でも使う (12-22 作者の決定。基底の半径の収束と EDX を、水晶・ルチル・ZnO で等方の結晶と比べて確かめた)
        // 主値が負、または成分の欠けたテンソルは、熱振動として意味がないので断る
        Atoms[] aniso = [.. Crystal.Atoms.Where(a => a.Occ != 0 && a.Atom.Length > 0 && a.Dsf is { UseIso: false, IsZero: false })];
        // if (aniso.Length > 0 && auto) return (null, StemCosetObstacle.AnisotropicDisplacement, "for anisotropic displacement parameters the shared-matrix method is used only when it is selected"); // 261222Cl 変更前
        // 主値は等価な位置では同じなので、先頭の位置だけ調べる
        // (原子は Atoms の等値でなく参照で区別する。CIF の OH・水の席は、ラベル・座標・占有率の同じ H と O の 2 つの原子になり、等値の辞書では鍵が重なって例外になった)
        var anisoTensors = new Dictionary<Atoms, List<(double[]? B, List<Vector3D> Sites)>>(ReferenceEqualityComparer.Instance);
        foreach (var a in aniso)
        {
            var u = TensorAbsorption.CartesianU(Crystal, a.Dsf, a.Atom[0]); double trace = u[0, 0] + u[1, 1] + u[2, 2];
            if (!(trace > 0 && TensorAbsorption.IsPhysical(u))) return (null, StemCosetObstacle.AnisotropicDisplacement, "some anisotropic displacement parameters are incomplete or have a negative principal value");
            anisoTensors[a] = StemDisplacementGroups(a, BaseRotation!);
        }

        double step = options.AngularStep;
        if (double.IsNaN(step)) // 渡された方向の格子 (一辺 w 点) の、中央の行の隣どうしの間隔
        {
            int width = (int)Math.Sqrt(BeamDirections!.Length), c = width / 2;
            if (width < 2 || BeamDirections[c * width + c - 1] is not { } left || BeamDirections[c * width + c] is not { } right) return (null, StemCosetObstacle.UnknownAngularStep, "the angular step of the direction grid is unknown");
            step = Math.Asin(Math.Min(1, Math.Abs(right.X - left.X)));
        }
        if (!(step > 0)) return (null, StemCosetObstacle.UnknownAngularStep, "the angular step is not positive");
        var zolzGrid = StemDirectionGrid.Create(Crystal, BaseRotation!, AccVoltage, convergenceAngle, step, maxGrowth: 1, lensWeights: StemLensWeightsForTest); // 261222Cl 変更: レンズの重み
        if (zolzGrid == null) return (null, StemCosetObstacle.NotZoneAxis, "the beam is not parallel to a low-index zone axis");

        // 第 1 ラウエ帯 (FOLZ) の輪の半径 (ν = 層の間隔)。見えるかは晶帯軸に沿う入射の輪 √(2kν − ν²) の減衰で決め、基底の半径は収束の円の端の入射の輪 (√(k² − p²) = √(k² − K²) − ν) に届かせる
        // double spacing = Math.Abs((BaseRotation! * Crystal.MatrixInverseTransposed * zolzGrid.H3).Z); // 261220Cl 変更前
        // double ring = spacing < kvac ? Math.Sqrt(2 * kvac * spacing - spacing * spacing) : double.NaN;
        // double z = Math.Sqrt(kvac * kvac - conv * conv) - spacing, folz = z > 0 ? Math.Sqrt(kvac * kvac - z * z) : double.NaN;
        // double biso = Crystal.Atoms.Where(a => a.Occ != 0).Select(a => a.Dsf.IsZero || !(a.Dsf.Biso > 0) ? 0 : a.Dsf.Biso).DefaultIfEmpty(0).Min(); // 261222Cl 変更前
        // 261222Cl 変更: 異方性の原子は席ごとの変位テンソル (実験室の座標) で見積もる。isoB = 等方の原子の最小 (無ければ NaN)
        double[] isoAll = [.. Crystal.Atoms.Where(a => a.Occ != 0 && !anisoTensors.ContainsKey(a)).Select(a => a.Dsf.IsZero || !(a.Dsf.Biso > 0) ? 0 : a.Dsf.Biso)];
        double[][] tensors = [.. anisoTensors.Values.SelectMany(g => g.Select(x => x.B!))];
        double isoB = isoAll.Length > 0 ? isoAll.Min() : tensors.Length > 0 ? double.NaN : 0;
        // biso = 等方の B と、変位テンソルの面内の最小の主値のうち、最も小さいもの (EDX の基底の半径に使う。電離の干渉の減衰は面内の成分で決まる)。面内のどれかの向きに揺れない席 (主値が跡の 1e-6 以下) は、静止した原子と同じ 0 (最も広い基底) にする
        // double biso = tensors.Select(b => Math.Max(1e-9 * (b[0] + b[1] + b[2]), (b[0] + b[1]) / 2 - Math.Sqrt((b[0] - b[1]) * (b[0] - b[1]) / 4 + b[3] * b[3]))).Append(double.IsNaN(isoB) ? double.PositiveInfinity : isoB).Min(); // 261222Cl 変更前
        double biso = tensors.Select(b => (b[0] + b[1]) / 2 - Math.Sqrt((b[0] - b[1]) * (b[0] - b[1]) / 4 + b[3] * b[3]) is var least && least > 1e-6 * (b[0] + b[1] + b[2]) ? least : 0).Append(double.IsNaN(isoB) ? double.PositiveInfinity : isoB).Min();
        // double damping = ring > 0 && folz > 0 ? Math.Exp(-biso * ring * ring / 2) : 0; // 261220Cl 変更前
        // 261220Cl 変更 (codex2 a31 §2-2): 減衰は散乱ベクトル G の長さで決まる。輪の方位で平均し (⟨exp(−B|p − K|²/2)⟩ = exp(−B((p − K)² + ν²)/2)·e^{−x}I₀(x)、x = B p K)、晶帯軸に沿う入射と収束の円の端の入射の大きいほうをとる
        double height = Math.Abs((BaseRotation! * Crystal.MatrixInverseTransposed * zolzGrid.H3).Z);
        (double Ring, double Folz, double Damping) zoneRing(int l) // l 番目のラウエ帯の輪
        {
            double spacing = l * height, ring = spacing < kvac ? Math.Sqrt(2 * kvac * spacing - spacing * spacing) : double.NaN;
            double z = Math.Sqrt(kvac * kvac - conv * conv) - spacing, folz = z > 0 ? Math.Sqrt(kvac * kvac - z * z) : double.NaN;
            // double dampingAt(double p, double k) => Math.Exp(-biso * ((p - k) * (p - k) + spacing * spacing) / 2) * MathNet.Numerics.SpecialFunctions.BesselIScaled(0, biso * p * k); // 261222Cl 変更前
            // 261222Cl 変更: 異方性の席は、同じ平均 ⟨exp(−GᵀBG/2)⟩ を輪の方位 (と、入射が傾くときはその方位) の和で求める。原子の中の最大をとる。
            // 最小の主値をどの方位にも使うと減衰を何倍も弱く見積もり、輪が見えない結晶でも HOLZ の層を入れて、行列の次元が 10 倍になることがあった
            double dampingAt(double p, double k)
            {
                double most = double.IsNaN(isoB) ? 0 : Math.Exp(-isoB * ((p - k) * (p - k) + spacing * spacing) / 2) * MathNet.Numerics.SpecialFunctions.BesselIScaled(0, isoB * p * k);
                const int ringPoints = 48; int tilts = k > 0 ? 6 : 1;
                foreach (var b in tensors)
                {
                    double sum = 0;
                    for (int j = 0; j < tilts; j++)
                    {
                        var (sk, ck) = Math.SinCos(2 * Math.PI * j / tilts);
                        for (int i = 0; i < ringPoints; i++)
                        {
                            var (sp, cp) = Math.SinCos(2 * Math.PI * (i + 0.5) / ringPoints); double x = p * cp - k * ck, y = p * sp - k * sk, z = -spacing; // 進む向きの成分は層の間隔だけ減る
                            sum += Math.Exp(-(b[0] * x * x + b[1] * y * y + b[2] * z * z + 2 * (b[3] * x * y + b[4] * x * z + b[5] * y * z)) / 2);
                        }
                    }
                    most = Math.Max(most, sum / (tilts * ringPoints));
                }
                return most;
            }
            return (ring, folz, ring > 0 && folz > 0 ? Math.Max(dampingAt(ring, 0), dampingAt(folz, conv)) : 0);
        }
        // 261220Cl 変更 (codex2 a31 §1-2・a34 A-5): 散乱がほとんど消えている低い番号の帯は飛ばす。ビームの方向に同じ構造をくり返した単位胞で、以前は必要な帯を丸ごと落としていた
        var (first, ringVisible) = FirstLaueZone(zolzGrid, l => zoneRing(l).Damping);
        var (ring, folz, damping) = zoneRing(first);
        double last40 = EdxStemCosetPMax(conv, 1); StemDirectionGrid? holzGrid = null; // 261220Cl 追加: EDX のふつうの半径、HOLZ を入れる格子 (半径を変えて試すときに作り直さない)

        // if (options.HolzLayers is { } given) return given > 0 && ringVisible && plan(given, true) is { Plan: not null } reached ? reached : plan(given, false); // 261220Cl 変更前
        if (options.HolzLayers is { } given) return given >= first && ringVisible && plan(given, true) is { Plan: not null } reached ? reached : plan(given, false);
        // 層の数の自動: 輪が見えるときだけ第 1 ラウエ帯まで入れる。輪の外まで届く基底 → 既定の半径の基底 (輪は入らない) → 投影ポテンシャルの順に試し、入れられなかった理由を残す
        (StemCosetObstacle Obstacle, string Reason) refused = (StemCosetObstacle.None, "");
        // 261220Cl 追加 (codex2 a43): 自動でも、指定できる上限までにする (選ばれた層の数を指定して、同じ計算をもう一度できるように)
        if (ringVisible && first > StemCalculationOptions.MaxHolzLayers) refused = (StemCosetObstacle.TooManyBeams, FormattableString.Invariant($"more than {StemCalculationOptions.MaxHolzLayers} HOLZ layers would be needed to reach the first Laue zone with noticeable scattering"));
        else if (ringVisible)
            foreach (var reach in (bool[])[true, false])
            {
                var r = plan(first, reach); // 261220Cl 変更: 旧 plan(1, reach)
                if (r.Plan != null) return r;
                refused = (r.Obstacle, r.Reason);
            }
        var flat = plan(0, false);
        return flat.Plan == null ? flat : (flat.Plan with { LayerObstacle = refused.Obstacle, LayerReason = refused.Reason }, flat.Obstacle, flat.Reason);

        // 261220Cl 追加: EDX を求めるときは広い基底から順に試し、メモリや行列の大きさで使えなければ 10 nm⁻¹ ずつ狭める (最後は EDX なしのときと同じ半径)。狭めた理由は計画に残す (codex2 a50 ②。結果の要約・状態の欄・条件の記録に出る)
        (StemCosetPlan? Plan, StemCosetObstacle Obstacle, string Reason) plan(int layers, bool reach)
        {
            double last = DefaultStemCosetPMax(conv), target = ions > 0 ? EdxStemCosetPMax(conv, biso) : 0; var refusals = new List<(StemCosetObstacle Obstacle, string Reason)>();
            for (double radius = ions > 0 && double.IsNaN(options.PMax) ? target : last; ; radius -= 10)
            {
                var r = planAt(layers, reach, radius);
                if (r.Plan is { } p)
                    return (p with { EdxRadius = target, EdxObstacle = p.PMax < target && refusals.Count > 0 ? refusals[^1].Obstacle : StemCosetObstacle.None,
                        EdxReason = p.PMax < target ? string.Join("; ", refusals.GroupBy(x => x.Obstacle).Select(g => g.Last().Reason)) : "" }, r.Obstacle, r.Reason);
                refusals.Add((r.Obstacle, FormattableString.Invariant($"at {(reach ? Math.Max(radius, StemCosetFolzMargin * folz) : radius):g4} nm^-1, {r.Reason}"))); // 261220Cl 変更 (codex2 a51 A-2): 半径ごとに違う制限に当たることがある
                if (radius < last + 5 || r.Obstacle is StemCosetObstacle.HolzOffGrid or StemCosetObstacle.NoNativeLibrary) return r; // 半径を変えても同じ理由
            }
        }

        // reach = 基底の半径を輪の外まで広げる (半径の指定があるとき・輪が半波数の外のときは広げられない)
        (StemCosetPlan? Plan, StemCosetObstacle Obstacle, string Reason) planAt(int layers, bool reach, double defaultRadius) // 261220Cl 変更: 旧 plan。defaultRadius を追加
        {
            StemDirectionGrid grid;
            try { grid = layers == 0 ? zolzGrid : holzGrid ??= StemDirectionGrid.Create(Crystal, BaseRotation!, AccVoltage, convergenceAngle, step, maxGrowth: StemCosetGridGrowth, lensWeights: StemLensWeightsForTest)!; } // 261220Cl 変更: holzGrid
            catch (ArgumentOutOfRangeException) { return (null, StemCosetObstacle.HolzOffGrid, "a direction grid common to the HOLZ reflections would have too many directions (the projected potential, 0 HOLZ layers, can be used)"); }
            if (layers > 0 && !grid.HolzAligned) // 入射方向の間の、HOLZ を介した干渉項が欠ける。Coset の指定でも断る (0 層なら使える)
                return (null, StemCosetObstacle.HolzOffGrid, (grid.C1Rational == null || grid.C2Rational == null ? "the HOLZ reflections do not fall on a common direction grid for this zone axis" : "a direction grid common to the HOLZ reflections would need too many directions")
                    + " (the projected potential, 0 HOLZ layers, can be used)");

            // 基底の半径
            double area = Math.Abs(grid.B1.X * grid.B2.Y - grid.B1.Y * grid.B2.X);
            // double pMax = double.IsNaN(options.PMax) ? defaultRadius : options.PMax; // 261222Cl 変更前
            // 261222Cl 変更: レンズの重みでは、収束の円の少し外の方向も入射に入る。収束の円ちょうどまでの指定 (画面・マクロ・MCP の下限) でも計算できるよう、最も外の入射方向まで広げる (使った値が結果に残る)
            double pMax = Math.Max(double.IsNaN(options.PMax) ? defaultRadius : options.PMax, grid.IncidentRadius);
            if (reach)
            {
                double wide = Math.Max(pMax, StemCosetFolzMargin * folz);
                // if (!double.IsNaN(options.PMax) || !(wide < 0.5 * kvac)) return (null, StemCosetObstacle.None, ""); // 261220Cl 変更前
                if (!double.IsNaN(options.PMax)) return (null, StemCosetObstacle.None, "the elastic scattering limit was specified");
                pMax = wide; // 261220Cl 変更 (codex2 a51 A-1): 半波数の外なら、下で理由 (LowVoltage) を付けて断る
            }
            bool missingRing = ringVisible && (layers < first || folz > pMax); // 261220Cl 変更: 旧 layers == 0
            if (!(pMax < 0.5 * kvac)) return (null, StemCosetObstacle.LowVoltage, FormattableString.Invariant($"the basis radius must be smaller than half the electron wave number at this accelerating voltage ({0.5 * kvac:g4} nm^-1)")); // 261220Cl 変更 (codex2 a53 2-3): 断ったのはこの半径で、方法ではない

            // 大きさとメモリ。1 つの剰余類は parts 個の ZOLZ の剰余類に分かれ、出口の p はその全部で共通
            double zolz = Math.PI * pMax * pMax / area, labels = zolz * (2 * layers + 1); // 次元 = (基底の円の面積 / ZOLZ の胞の面積) × 層の数
            // bool thermal = Crystal.Atoms.Any(a => a.Occ != 0 && !a.Dsf.IsZero && a.Dsf.Biso > 0); // 261222Cl 変更前
            bool thermal = aniso.Length > 0 || Crystal.Atoms.Any(a => a.Occ != 0 && !a.Dsf.IsZero && a.Dsf.UseIso && a.Dsf.Biso > 0); // 261222Cl 変更
            int channels = ions > 0 && !Crystal.IsStaticLattice ? ions + 1 : ions; // 261222Cl 追加: 一様な寄与を求める仮のチャネル (RunSTEM と同じ条件) を含む数。メモリの見積もりに使う (ions は候補を試すたびに同じ値でなければならないので、書き換えない)
            bool deep = thermal || ions > 0; // 261220Cl 追加: 深さの積分 (TDS・電離) をする
            if (deep && !NativeWrapper.ComplexGemmAvailable) return (null, StemCosetObstacle.NoNativeLibrary, "the native library does not provide the matrix product needed for thermal diffuse scattering and EDX"); // 261219Cl 追加
            // int parts = layers > 0 ? Math.Max(1, (int)Math.Round((double)grid.M1 * grid.M2 / grid.CosetCount)) : 1; // 261220Cl 変更前 (収束の円の中に現れない組を数えていないので、収束角が小さいと 10 倍以上の過大な見積もりになった)
            // 261220Cl 変更 (codex2 a31 §2-1): 組の入射が、層の移動で実際に届く ZOLZ の剰余類の数 (実行のときと同じ数え方) の最大
            var groups = Enumerable.Range(0, grid.Points.Length).Where(n => grid.Incident[n]).GroupBy(n => layers > 0 ? (grid.Coset[n], 0) : (((grid.Points[n].I % grid.M1) + grid.M1) % grid.M1, ((grid.Points[n].J % grid.M2) + grid.M2) % grid.M2)).ToArray();
            int parts = groups.Max(g => grid.ExitResidues(g, layers));
            double exitP = zolz * parts; // 261219Cl 移動
            bool limited = auto || reach || options.HolzLayers is null && layers > 0 || ions > 0 && defaultRadius > last40 + 5; // 261220Cl 変更: 熱振動が弱いときに EDX のために広げる分 (最後の項) は、方法を指定したときも大きさを抑える
            // 261220Cl 変更 (codex2 a53 2-4): 断った条件と、理由に書く数をそろえた (以前は、方法を指定したときに核の大きさで断っても、行列の次元だけを書くことがあった)
            int maxExit = limited ? StemCosetAutoMaxExit : StemCosetMaxExit; bool labelsTooLarge = limited && labels > StemCosetAutoMaxLabels, exitTooLarge = deep && exitP > maxExit; // 261219Cl: TDS の核の大きさも見る
            if (labelsTooLarge || exitTooLarge)
                return (null, StemCosetObstacle.TooManyBeams, "the shared-matrix method would need " + string.Join(" and ", new[] { labelsTooLarge ? FormattableString.Invariant($"matrices of dimension about {labels:f0} (limit {StemCosetAutoMaxLabels})") : "", exitTooLarge ? FormattableString.Invariant($"a TDS/EDX kernel of dimension about {exitP:f0} (limit {maxExit})") : "" }.Where(x => x != "")));
            // int species = Crystal.Atoms.Where(a => a.Occ != 0).Select(a => (a.AtomicNumber, a.SubNumberElectron, a.Dsf?.Biso ?? 0)).Distinct().Count(); // 261219Cl 変更 (codex2 a27): イオン種も区別する // 261222Cl 変更前
            int species = Crystal.Atoms.Where(a => a.Occ != 0 && !anisoTensors.ContainsKey(a)).Select(a => (a.AtomicNumber, a.SubNumberElectron, a.Dsf?.Biso ?? 0)).Distinct().Count() + tensors.Length; // 261222Cl 変更: 異方性は、変位テンソルの違う席ごとに数える (Atoms をまたいで同じテンソルがあれば、少し多めの見積もり)
            int matrices = grid.Points.Select(x => (((x.I % grid.M1) + grid.M1) % grid.M1, ((x.J % grid.M2) + grid.M2) % grid.M2)).Distinct().Count();
            // double members = Math.Max(1, (double)grid.IncidentCount / (layers > 0 ? grid.CosetCount : matrices)), series = 16.0 * images; // images = 厚さ × 焦点 // 261219Cl 変更前 (平均)
            double members = groups.Max(g => g.Count()); // 組の入射方向の数 (最大)
            // 固有分解 (行列・固有ベクトル・逆行列と作業領域) と TDS の行列の積 (W・W C・C†W C・S) の大きいほう + 部分ごとに残す固有ベクトル + 出口の核 + 出口の振幅と像の Fourier 係数 // 261219Cl 変更前
            // double perWorker = 16 * labels * labels * ((thermal ? 8 : 6) + parts) + (thermal ? 8 * exitP * exitP * (species * (layers + 1) + species + 2) : 0) + series * (exitP * members + 2 * members * members);
            // 261219Cl 変更 (行列を作らない伝播): 組ごと = StemCosetGroupBytes (厚さと焦点の内訳は分からないので全部を厚さとみなす。並進の z の成分の種類は、層を入れるとき 4 とみなす。実行のときに実際の値で決め直す)。
            //   スレッドごと = 伝播の作業領域 (Vector の幅の列をまとめて、深さの出力の分の和) と TDS の区画の積
            // double perWorker = StemCosetGroupBytes(exitP, labels, members, layers > 0 ? 4 : 1, images, 1, 1, species, layers, layers, thermal); // 261220Cl 変更前
            // 261220Cl 変更: 核の層の差は、実行のときと同じ式 StemCosetKernelLayers で決める (codex2 a50 ①。一時 2·layers と多く数えていて、EDX の基底を早く狭めすぎた。製品は、層の間の結合 = layers、電離の核 = 0)。並進の z の成分は 6 回のらせんまで考えて 6 種類とみなす
            double perWorker = StemCosetGroupBytes(exitP, labels, members, layers > 0 ? 6 : 1, images, 1, 1, species, layers, StemCosetKernelLayers(layers, layers, thermal, channels, 0).Max, thermal, channels);
            if (thread <= 0) thread = Environment.ProcessorCount;
            double shared = StemCosetSharedBytes(labels, members, exitP, grid.IncidentCount, images, pixels, 2 * species + 4 + 2 * channels, thread, thermal, channels); // 261220Cl 変更: 式を StemCosetSharedBytes へ移した (実行のときと共有)。表 = TDS の核、実空間のポテンシャル、対称の照合 (U・U'・電離)、電離の核
            // var (total, free) = PhysicalMemory(); // 261220Cl 変更前
            // double reserve = Math.Max(2L << 30, 0.15 * total), budget = Math.Min(total / 2.0, free - reserve) - shared; // 261220Cl 変更前
            // 261220Cl 変更: 空きが予備 (全体の 15 %) より少なくても、空きの半分までは使う。1 組に要るのはふつう 0.1〜0.5 GB なので、以前は 64 GB の機械で空きが 10 GB を切っただけで使えなくなっていた
            var (total, free) = StemPhysicalMemoryForTest?.Invoke() ?? PhysicalMemory();
            double reserve = Math.Max(2L << 30, 0.15 * total), budget = Math.Min(total / 2.0, Math.Max(free - reserve, free / 2.0)) - shared;
            int workers = (int)Math.Min(thread, Math.Floor(budget / perWorker));
            string memory = FormattableString.Invariant($"estimate {perWorker / 1e9:f2} GB per group of directions, budget {budget / 1e9:f1} GB (total {total / 1e9:f1}, free {free / 1e9:f1})");
            if (workers < 1) return (null, StemCosetObstacle.Memory, $"not enough memory for the shared-matrix method ({memory})");
            return (new StemCosetPlan(grid, pMax, layers, thermal, kernel ?? StemTdsKernel.Momentum, matrices, (int)Math.Ceiling(labels), workers, memory, missingRing ? Math.Asin(folz / kvac) : double.NaN)
            { AutoLayers = options.HolzLayers is null, RingRadius = ring, RingDamping = damping, FirstLaueZone = first, Budget = budget, SmallestB = biso, StaticAtoms = isoB == 0, FaintRingReach = !ringVisible && damping >= StemCosetFaintFolz && (layers < first || folz > pMax) ? StemCosetFolzMargin * folz : double.NaN, Period = 1 / height, RadiusGiven = !double.IsNaN(options.PMax) }, StemCosetObstacle.None, "");
        }
    }

    /// <summary>261220Cl 追加 (codex2 a31 §1-2・a34 A-5): 像に効く最初のラウエ帯の番号 (<see cref="StemDirectionGrid.H3"/> の層を 1 と数える。ふつうは 1) と、その輪が見えるか。経験的な目安で、消滅則を調べるものではない。
    /// <para>帯の散乱の強さ = |G| ≤ 15 nm⁻¹ の弾性の構造因子の二乗和の、ゼロ次の帯 (透過を除く) に対する比。輪が見える = min(1, 25 × 比) × 熱振動の減衰 が <see cref="StemCosetFolzDamping"/> 以上。
    /// 比が 1/25 以上の最初の帯 (強い帯) までで、輪の見える最も番号の大きい帯をとる。その先も強い帯の番号の 4 倍まで調べ、見える散乱 (比 × 減衰) が手前の帯の合計の 5 倍を超える帯があれば、そこまで広げる
    /// (規則化や変位で周期が 2 倍・3 倍になった結晶では、手前の帯が弱い超格子の反射だけになる)。見える帯が無ければ、最初の強い帯 (それも無ければ 1) を返す。
    /// ビームの方向に同じ構造を n 回くり返した単位胞では、多くの場合 n になる</para></summary>
    /// <param name="damping">帯の番号から、輪での熱振動の減衰</param>
    private (int Zone, bool Visible) FirstLaueZone(StemDirectionGrid grid, Func<int, double> damping)
    {
        var mat = BaseRotation! * Crystal.MatrixInverseTransposed;
        var (b1, b2, b3) = (grid.B1, grid.B2, grid.B3);
        // 面内に大きな単位胞では、1 つの帯で調べる反射の数を抑える (画面の操作のたびに呼ばれるので、原子の数も見る)
        int reflections = Math.Clamp(400000 / Math.Max(1, Crystal.Atoms.Sum(a => a.Atom.Length)), 200, 2000);
        double det = Math.Abs(b1.X * b2.Y - b1.Y * b2.X), gMax = Math.Min(15, Math.Sqrt(reflections * det / Math.PI)), height = Math.Abs((mat * grid.H3).Z);
        int m1 = (int)(gMax * Math.Sqrt(b2.X * b2.X + b2.Y * b2.Y) / det) + 2, m2 = (int)(gMax * Math.Sqrt(b1.X * b1.X + b1.Y * b1.Y) / det) + 2;
        double strength(int l)
        {
            double sum = 0, r2 = Math.Min(gMax * gMax, 15 * 15 - l * l * height * height);
            // c の端数は (−½, ½] なので、層 l の中心は l·c だけずれる
            int o1 = (int)Math.Round(l * grid.C.C1), o2 = (int)Math.Round(l * grid.C.C2);
            for (int n1 = -m1 - o1; n1 <= m1 - o1; n1++)
                for (int n2 = -m2 - o2; n2 <= m2 - o2; n2++)
                {
                    double x = n1 * b1.X + n2 * b2.X + l * b3.X, y = n1 * b1.Y + n2 * b2.Y + l * b3.Y;
                    if (x * x + y * y > r2 || (n1, n2, l) == (0, 0, 0)) continue;
                    var hkl = (n1 * grid.H1.H + n2 * grid.H2.H + l * grid.H3.H, n1 * grid.H1.K + n2 * grid.H2.K + l * grid.H3.K, n1 * grid.H1.L + n2 * grid.H2.L + l * grid.H3.L);
                    sum += elastic(hkl);
                }
            return sum;
        }
        double elastic((int H, int K, int L) hkl) { var u = GetUCore(AccVoltage, new Beam(hkl, mat * hkl), null, double.NaN, double.NaN, 60, 20, cache: true, fixedOrientation: false, elasticOnly: true).Real; return u.Real * u.Real + u.Imaginary * u.Imaginary; }
        double strong = Math.Max(strength(0) / 25, 1e-6 * elastic((0, 0, 0))); // ゼロ次の帯に透過以外の反射がほとんど無いときは、平均のポテンシャルと比べる
        int zone = 0, visible = 0; double below = 0; // 最初の強い帯・輪の見える帯・手前の帯の見える散乱の合計
        for (int l = 1; l * height < 15 && l <= (zone > 0 ? 4 * zone : 64); l++)
        {
            double ratio = strong > 0 ? strength(l) / strong : 0, seen = ratio * damping(l);
            if (Math.Min(seen, damping(l)) >= StemCosetFolzDamping && (zone == 0 || seen > 5 * below)) visible = l;
            if (zone == 0 && ratio >= 1) zone = l;
            below += seen;
        }
        return visible > 0 ? (visible, true) : (Math.Max(zone, 1), false);
    }

    /// <summary>261220Cl 追加 (codex2 a34 A-7): 検出器の縁の角 (rad) に対応する面内の波数の二乗 (sin θ / λ)²。縁にちょうど乗る方向 (計算の順で 1e-16 程度ずれる) が、
    /// 出口の波でも真空の割合でも同じ側 (縁以上) に入るように、ごくわずかに小さくする</summary>
    private static double StemDetectorEdge(double angle, double lambda) => Math.Pow(Math.Sin(angle) / lambda, 2) * (1 - 1e-10);

    /// <summary>行列共有の方法の STEM のワーカー (RunSTEM の複製で走る)。結果は e.Result に入れ、元のインスタンスへの公開は、入口の <see cref="StemDoWork"/> が 1 度だけ行う (261230Cl 訂正)</summary>
    // 261221Ch 変更前
    // private void StemCosetDoWork(DoWorkEventArgs e, int thread, double cs, double delta, double convergenceAngle, double detAngleInner, double detAngleOuter,
        // double[] thicknesses, double[] defocusses, Size imageSize, double resolution, double sourceSize, StemIonizationRequest[] requests, IonizationData[] ionData, long runId) // 261220Cl 変更: requests・ionData を追加
    private void StemCosetDoWork(DoWorkEventArgs e, StemInput input) // 261221Ch 変更
    {
        var (requests, ionData, imageSize) = (input.Requests, input.Ions, input.Size); // 261221Ch
        var (detAngleInner, detAngleOuter) = (input.Inner, input.Outer);
        var plan = stemCosetPlan!;
        // 261221Ch 変更前
        // if (thread <= 0) thread = Environment.ProcessorCount;
        int thread = input.Threads > 0 ? input.Threads : Environment.ProcessorCount; // 261221Ch
        // string label = FormattableString.Invariant($"shared matrices, {plan.Workers} threads"); // 261219Cl 変更前 (Workers は同時に計算する剰余類の数になった)
        string label = FormattableString.Invariant($"shared matrices, {thread} threads");
        void report(double fraction) => bwSTEM.ReportProgress((int)(1E6 * fraction), new StemProgressInfo(StemStage.CosetMatrix, fraction, label));
        report(0);
        var settings = new StemCosetSettings(ExactKernel: plan.Kernel == StemTdsKernel.Momentum, Budget: plan.Budget, UseSymmetry: StemUseSymmetry, TensorAbsorption: stemAnisotropicAbsorption == AnisotropicAbsorptionModel.Tensor); // 261222Cl 変更: TensorAbsorption を追加 // 261220Cl 変更: UseSymmetry を追加 (入射方向別の方法と同じ指定に従う)
        StemCosetResult? r;
        try
        {
            // 261221Ch 変更前
            // r = StemCosetCore(plan.Grid, plan.PMax, AccVoltage, cs, delta, imageSize, resolution, sourceSize, BaseRotation!, thicknesses, defocusses, convergenceAngle, [(detAngleInner, detAngleOuter)],
            r = StemCosetCore(plan.Grid, plan.PMax, AccVoltage, input.Cs, input.Delta, imageSize, input.Resolution, input.SourceSize, BaseRotation!,
                input.Thicknesses, input.Defocusses, input.Convergence, [(detAngleInner, detAngleOuter)], // 261221Ch
                thread, plan.HolzLayers, plan.PMax, plan.HolzLayers, plan.Thermal, 3 * plan.HolzLayers, settings, plan.Workers, () => bwSTEM.CancellationPending, x => report(0.95 * x), ionData); // 残りの 5 % は像の合成
        }
        catch (AggregateException ex) when (ex.InnerExceptions.Count > 0) { ExceptionDispatchInfo.Capture(ex.InnerExceptions[0]).Throw(); throw; } // 並列のループの中の例外は、最初の 1 つを元の型で渡す
        if (r is null || bwSTEM.CancellationPending) { e.Cancel = true; return; }

        int pixels = imageSize.Width * imageSize.Height;
        var ela = r.ImageEla;
        // 261221Ch 変更前
        // var tds = r.ImageTdsByDetector?[0] ?? [.. thicknesses.Select(_ => defocusses.Select(_ => new double[pixels]).ToArray())];
        var tds = r.ImageTdsByDetector?[0] ?? [.. input.Thicknesses.Select(_ => input.Defocusses.Select(_ => new double[pixels]).ToArray())]; // 261221Ch
        var clamp = ClampStemImages(ela, tds);
        // 261221Ch 変更前
        // var both = ela.Select((x, t) => x.Select((y, d) => { var v = new double[pixels]; for (int i = 0; i < pixels; i++) v[i] = y[i] + tds[t][d][i]; return v; }).ToArray()).ToArray();

        // 261220Cl 追加: STEM-EDX。量の意味・規格化・負の画素の扱いは入射方向別の方法と同じ。I(−q) = I(q)* は対 (a, b) と (b, a) を両方足すので丸めの範囲で成り立つ (入射方向別のような補間の誤差は無い)
        var edx = new StemSignalMap[requests.Length];
        for (int c = 0; c < edx.Length; c++)
        {
            if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
            // 261221Ch 変更前
            // var planes = r.ImageIonByChannel![c]; double tolerance = StemEdxTolerance(requests[c]);
            // StemClampStats[] negative = [.. planes.SelectMany((x, t) => x.Select((plane, d) => ClampStemPlane(plane, t, d, false)))]; // 261220Cl 変更 (codex2 a50 ④): 負の画素を弾性・TDS の像と同じように記録する
            // if (r.IonHermitian![c] > tolerance || r.IonQ0Imag![c] > tolerance) throw new InvalidOperationException(FormattableString.Invariant($"STEM-EDX: non-Hermitian residual {r.IonHermitian[c]:e3} (q=0 imag {r.IonQ0Imag![c]:e3}) exceeds the tolerance {tolerance:e3}.")); // 261221Ch 変更前
            // 261221Ch 変更: この計算で組んだ格子の刻みを示す。
            // StemEdxResidualException.Check(requests[c].Channel, r.IonHermitian![c], r.IonQ0Imag![c], tolerance, plan.Grid.EffectiveStep, StemMethod.Coset);
            // if (r.IonMean![c].SelectMany(x => x).Zip(r.IonScale![c].SelectMany(x => x)).Any(x => x.First < -1e-9 * x.Second)) throw new InvalidOperationException("STEM-EDX: the total vacancy generation is significantly negative.");
            // var (tail, truncated, bound) = ShapeFlags(ionData[c]);
            // edx[c] = new StemSignalMap
            // {
                // Data = ionData[c], Quantity = XrayLineSeries.IsLineSeries(ionData[c].Target.Shell) ? SignalQuantity.XrayPhotonsGenerated : SignalQuantity.IonizationVacanciesGenerated,
                // Normalization = SignalNormalization.ModelAbsoluteNotAudited, Image = new StemImageStack(imageSize, planes), HermitianResidualMax = r.IonHermitian[c], HermitianToleranceApplied = tolerance,
                // 261221Ch 変更前
                // QZeroImagMax = r.IonQ0Imag[c], MinPixelBeforeClamp = negative.Min(x => x.MinBeforeClamp), ClampStats = negative, UsedTailExtrapolation = tail, TruncatedBeyondSMax = truncated, TruncationBound = bound, Iq = new System.Numerics.Complex[0, thicknesses.Length, defocusses.Length],
                // QZeroImagMax = r.IonQ0Imag[c], MinPixelBeforeClamp = negative.Min(x => x.MinBeforeClamp), ClampStats = negative, UsedTailExtrapolation = tail, TruncatedBeyondSMax = truncated, TruncationBound = bound,
                // Iq = new System.Numerics.Complex[0, input.Thicknesses.Length, input.Defocusses.Length], // 261221Ch
            // };
            double herm = r.IonHermitian![c], imag = r.IonQ0Imag![c];
            var totals = r.IonMean![c].SelectMany(x => x).Zip(r.IonScale![c].SelectMany(x => x));
            double tolerance = CheckStemEdx(input, c, plan.Grid.EffectiveStep, herm, imag, totals);
            edx[c] = BuildStemSignal(input, c, r.ImageIonByChannel![c], herm, imag, tolerance);
        }

        // 真空で検出器に入る入射方向の数 (像と同じ格子。角は従来と同じく sin θ で比べる)
        // double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), inner2 = Math.Pow(Math.Sin(detAngleInner), 2), outer2 = Math.Pow(Math.Sin(detAngleOuter), 2); // 261220Cl 変更前
        // 261220Cl 変更 (codex2 a31 §2-6・a34 A-7): 出口の波の判定 (StemCosetCore) と同じ縁 (面内の波数の二乗) で比べる
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(AccVoltage), inner2 = StemDetectorEdge(detAngleInner, lambda), outer2 = StemDetectorEdge(detAngleOuter, lambda);
        double e1x = plan.Grid.B1.X / plan.Grid.M1, e1y = plan.Grid.B1.Y / plan.Grid.M1, e2x = plan.Grid.B2.X / plan.Grid.M2, e2y = plan.Grid.B2.Y / plan.Grid.M2;
        int vacuum = 0;
        for (int n = 0; n < plan.Grid.Points.Length; n++)
            if (plan.Grid.Incident[n] && plan.Grid.Points[n] is var (i, j) && new PointD(i * e1x + j * e2x, i * e1y + j * e2y).Length2 is var k2 && k2 >= inner2 && k2 < outer2) vacuum++;
        double? vacuumShare = null; // 261222Cl 追加: 重みつきの格子では、縁を面積で数えた割合と、検出器にかかる方向の数
        if (plan.Grid.LensWeights) (vacuumShare, vacuum) = plan.Grid.Vacuum(Math.Sin(detAngleInner) / lambda, Math.Sin(detAngleOuter) / lambda);

        // 261222Cl 追加: 異方性の原子変位の扱い (結果の記録・状態の欄)
        string absorption = string.Join("; ", new[] { r.TensorAbsorption ? "tensor absorption (probe propagation, for incidence along the zone axis)" : "",
            r.DisplacementTensors > 0 ? FormattableString.Invariant($"detector TDS with the displacement tensor of each site ({r.DisplacementTensors} different tensors)")
            : plan.Kernel == StemTdsKernel.Local && plan.Thermal && Crystal.Atoms.Any(a => a.Occ != 0 && a.Dsf is { UseIso: false, IsZero: false }) ? "the local detector TDS kernel uses the B along each reflection, not the displacement tensor" : "" }.Where(x => x != "")); // 吸収を反射の方向の B にしたとき (DirectionalB)
        var summary = new StemCosetSummary(plan.Kernel, plan.Thermal, plan.HolzLayers, 3 * plan.HolzLayers, plan.PMax, Math.Asin(Math.Min(1, plan.PMax * lambda)), detAngleInner, detAngleOuter,
            r.IncidentCount, r.CosetCount, r.SolvedCosets, r.SymmetryOrder, r.EigenCount, r.BlockMin, r.BlockMax, r.StatesKept, plan.Grid.EffectiveStep, plan.Grid.RequestedStep, plan.Grid.Zone, plan.MissingFolzAngle,
            plan.Thermal ? double.NaN : r.MaxFluxError, thread, r.EvdSeconds, r.TdsSeconds, r.TotalSeconds, r.Detail)
        { AutoHolzLayers = plan.AutoLayers, HolzObstacle = plan.LayerObstacle, HolzReason = plan.LayerReason, FolzAngle = Math.Asin(Math.Min(1, plan.RingRadius * lambda)), FolzDamping = plan.RingDamping,
            FirstLaueZone = plan.FirstLaueZone, FluxError = plan.Thermal ? r.MaxFluxExcess : r.MaxFluxDiagonal, GroupsAtOnce = r.GroupsAtOnce, EdxChannels = edx.Count(x => x.Data.Shape is not CoherentPathShape), /* 261222Cl 変更: 旧 edx.Length (仮のチャネルを数えない) */ EdxRadius = plan.EdxRadius, EdxObstacle = plan.EdxObstacle, EdxReason = plan.EdxReason, RadiusGiven = plan.RadiusGiven, StaticAtoms = plan.StaticAtoms, RigidInPlane = !plan.StaticAtoms && plan.SmallestB == 0, FaintFolzLimit = double.IsNaN(plan.FaintRingReach) ? double.NaN : Math.Asin(Math.Min(1, plan.FaintRingReach * lambda)), Period = plan.Period }; // 261220Cl 追加 // 261222Cl 変更: 静止した原子と、面内のどれかの向きに揺れない席を分ける (旧 StaticAtoms = plan.SmallestB == 0)
        // 261221Ch 変更前
        // if (bwSTEM.CancellationPending) { e.Cancel = true; return; }
        // report(1); // 261220Cl 移動 (codex2 a50 ⑥): 像の検査の後
        // Volatile.Write(ref (stemOwner ?? this)._resultStem, new StemSimulationResult
        // {
            // RunId = runId,
            // Size = imageSize,
            // Resolution = resolution,
            // Thicknesses = [.. thicknesses],
            // Defocusses = [.. defocusses],
            // Rotation = new Matrix3D(BaseRotation!),
            // ImageEla = new StemImageStack(imageSize, ela),
            // ImageTDS = new StemImageStack(imageSize, tds),
            // ImageBoth = new StemImageStack(imageSize, both),
            // EdxSignals = edx, // 261220Cl 変更: 旧 []
            // QIndices = [], // q ごとの係数 (Iq) は入射方向別の方法だけが残す
            // QEntryCounts = [],
        report(1);
        // e.Result = new StemSimulationResult(input, ela, tds, edx, r.IncidentCount, vacuum, summary.AngularStep) // 261221Ch 変更 // 261222Cl 変更前
        e.Result = new StemSimulationResult(input, ela, tds, edx, r.IncidentCount, vacuum, summary.AngularStep, // 261222Cl 変更: 真空の割合 (縁も面積で) と、像を割った重みの和
            vacuumShare, r.IncidentWeight)
        {
            QIndices = [], QEntryCounts = [],
            // I(−q) = I(q)* の残差は測っていない (NaN)。像の虚部 / 実部は弾性と TDS を合わせた最大。最小の画素は光源のぼかしの後の値
            ReferenceQuality = new StemReferenceQuality(double.NaN, double.NaN, double.NaN, double.NaN, clamp.Where(c => !c.Tds).Min(c => c.MinBeforeClamp), clamp.Where(c => c.Tds).Min(c => c.MinBeforeClamp), r.MaxImaginaryRatio, r.MaxImaginaryRatio),
            // 261221Ch 変更前
            // IncidentDirectionCount = r.IncidentCount,
            // VacuumFraction = (double)vacuum / r.IncidentCount,
            // VacuumDirectionCount = vacuum,
            ClampStats = clamp,
            // 261221Ch 変更前
            // Method = StemMethod.Coset,
            Coset = summary,
            PathDetail = plan.MemoryDetail,
            DirectionGrid = plan.Grid.RunText, LatticeAligned = true, // 261222Cl 追加
            // 261222Cl 追加: 異方性の原子変位の扱い
            AbsorptionDetail = absorption,
            Run = new RunInfo(stemConditions!, r.BlockMax, "", $"native ({NativeWrapper.LoadedNativeLibrary})", absorption, summary.SettingsText, Array.AsReadOnly([.. new[] { summary.TdsKernelNotDefault, summary.EdxBasisNotDefault }.Where(x => x != "")])), // 261220Cl 変更: EdxBasisNotDefault
        // 261221Ch 変更前
        // });
        };
    }

    // 261221Ch 追加: 両方式とも、光源のぼけや対称化を掛ける前の係数で検査する。
    // read(q, true) は −q の列。各列は厚さ、焦点の順。q=0 に寄与する入射本数で像を規格化する。
    // channel が無い弾性の診断では記録のみ。−q がない組は従来どおり残差から除き、分母には含める。
    internal static (double Hermitian, double Imaginary, double Scale) MeasureStemResidual(int count, int zero, double[] planeScale,
        Func<int, bool, ReadOnlySpan<Complex>> read, IonizationChannelSpec? channel = null, int incident = 0, Func<bool>? cancel = null)
    {
        if (channel != null && (zero < 0 || incident <= 0))
            throw StemEdxResidualException.Failure(channel, Localization.Loc(
                en: "Cannot normalize the image.", ja: "像を規格化できません。", de: "Das Bild kann nicht normiert werden.",
                fr: "Impossible de normaliser l’image.", es: "No se puede normalizar la imagen.", pt: "Não é possível normalizar a imagem.",
                it: "Impossibile normalizzare l’immagine.", ru: "Не удалось нормировать изображение.",
                zhHans: "无法归一化图像。", zhHant: "無法將影像正規化。", ko: "영상을 정규화할 수 없습니다.") + $" (q=0, N={incident})");
        double diff = 0, imag = 0;
        for (int q = 0; q < count; q++)
        {
            if (q % 4096 == 0 && cancel?.Invoke() == true) return default;
            var a = read(q, false);
            var b = q == zero ? a : read(q, true);
            if (b.IsEmpty && channel != null)
                throw StemEdxResidualException.Failure(channel, Localization.Loc(
                en: "Missing −q coefficient.", ja: "−q の係数がありません。", de: "Der Koeffizient für −q fehlt.",
                fr: "Le coefficient de −q est absent.", es: "Falta el coeficiente de −q.", pt: "Falta o coeficiente de −q.",
                it: "Manca il coefficiente di −q.", ru: "Нет коэффициента для −q.",
                zhHans: "缺少 −q 的系数。", zhHant: "缺少 −q 的係數。", ko: "−q 계수가 없습니다.") + $" (#{q})");
            for (int i = 0; i < a.Length; i++)
            {
                planeScale[i] = Math.Max(planeScale[i], a[i].Magnitude);
                if (q == zero) imag = Math.Max(imag, Math.Abs(a[i].Imaginary));
                else if (!b.IsEmpty) diff = Math.Max(diff, (a[i] - Complex.Conjugate(b[i])).Magnitude);
            }
        }
        double scale = planeScale.Max();
        return scale == 0 ? default : (diff / scale, imag / scale, scale);
    }

    // 261221Ch 追加: 残差の分母は全体。負の総量の基準は従来通り、入射方向別は全体、行列共有は各面。
    private double CheckStemEdx(StemInput input, int c, double step, double herm, double imag, IEnumerable<(double Mean, double Scale)> totals)
    {
        var request = input.Requests[c];
        if (input.Ions[c].Shape is CoherentPathShape) return double.PositiveInfinity; // 261222Cl 追加: 仮のチャネルは判定しない (同じ波から作るので、格子の粗さは実際のチャネルの判定で分かる)
        double tolerance = StemEdxTolerance(request);
        StemEdxResidualException.Check(request.Channel, herm, imag, tolerance, step, input.Model.Method,
            suggestAuto: input.Model.Method == StemMethod.Conventional && input.Obstacle == StemCosetObstacle.None);
        foreach (var (mean, scale) in totals)
            if (mean < -1e-9 * scale)
                throw StemEdxResidualException.Failure(request.Channel, Localization.Loc(
                en: "The total number of vacancies is negative.", ja: "空孔の生成総数が負です。", de: "Die Gesamtzahl der Leerstellen ist negativ.",
                fr: "Le nombre total de lacunes est négatif.", es: "El número total de vacantes es negativo.", pt: "O número total de lacunas é negativo.",
                it: "Il numero totale di lacune è negativo.", ru: "Общее число вакансий отрицательно.",
                zhHans: "空位总数为负。", zhHant: "空位總數為負。", ko: "전체 공공 수가 음수입니다.") + $" ({mean:e3})");
        return tolerance;
    }

    /// <summary>261222Cl 追加 (作者の決定 12-22「既定で足す」): 仮のチャネル (<see cref="CoherentPathShape"/>) の像 L から一様な寄与 μ₀₀·(t − L) を作り、各チャネルの像へ足して、仮のチャネルを外す。
    /// 仮のチャネルが無いとき (EDX なし、または熱振動する原子が無いので L = t) は何もしない</summary>
    internal StemSignalMap[] AddUniformPart(StemInput input, StemSignalMap[] edx)
    {
        if (edx.Length == 0 || edx[^1].Data.Shape is not CoherentPathShape) return edx;
        double kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(AccVoltage); var mat = BaseRotation! * Crystal.MatrixInverseTransposed; var path = edx[^1].Image.Planes;
        return [.. edx[..^1].Select(s =>
        {
            double rate = 2 * Math.PI / kvac * ComputeIonizationU((0, 0, 0), mat, s.Data, kvac).Real;
            return s.WithDiffusePart([.. path.Select((x, t) => x.Select(plane => plane.Select(l => rate * (input.Thicknesses[t] - l)).ToArray()).ToArray())], rate);
        })];
    }

    // 261221Ch 追加: 入射本数で割った像を指定順で受ける。全殻の検査後にだけ StemDoWork で公開する。
    // private static StemSignalMap BuildStemSignal(StemInput input, int c, double[][][] planes, double herm, double imag,
    //     double tolerance, Complex[,,]? iq = null, Complex[,,]? raw = null) // 261224Cl 変更前
    /// <param name="diffuse">261224Cl 追加: planes のうちの、熱散漫散乱を受けた電子による分 (凍結フォノン・マルチスライス法)。null なら無い</param>
    /// <param name="error">261224Cl 追加: 走査で平均した強度の、乱数による誤差の目安の割合</param>
    private static StemSignalMap BuildStemSignal(StemInput input, int c, double[][][] planes, double herm, double imag,
        double tolerance, Complex[,,]? iq = null, Complex[,,]? raw = null, double[][][]? diffuse = null, double[]? error = null)
    {
        var data = input.Ions[c];
        var (tail, truncated, bound) = ShapeFlags(data);
        StemClampStats[] stats;
        try { stats = [.. planes.SelectMany((x, t) => x.Select((plane, d) => ClampStemPlane(plane, t, d, false)))]; }
        catch (NotFiniteNumberException)
        {
            throw StemEdxResidualException.Failure(data.Target, Localization.Loc(
                en: "The image contains a non-finite value.", ja: "像に有限でない値が含まれます。", de: "Das Bild enthält einen nicht endlichen Wert.",
                fr: "L’image contient une valeur non finie.", es: "La imagen contiene un valor no finito.", pt: "A imagem contém um valor não finito.",
                it: "L’immagine contiene un valore non finito.", ru: "В изображении есть неконечное значение.",
                zhHans: "图像包含非有限值。", zhHant: "影像含有非有限值。", ko: "영상에 유한하지 않은 값이 있습니다."));
        }
        return new StemSignalMap
        {
            Data = data, Quantity = XrayLineSeries.IsLineSeries(data.Target.Shell) ? SignalQuantity.XrayPhotonsGenerated : SignalQuantity.IonizationVacanciesGenerated,
            Normalization = SignalNormalization.ModelAbsoluteNotAudited, Image = new StemImageStack(input.Size, planes),
            HermitianResidualMax = herm, HermitianToleranceApplied = tolerance, QZeroImagMax = imag,
            MinPixelBeforeClamp = stats.Min(x => x.MinBeforeClamp), ClampStats = stats,
            UsedTailExtrapolation = tail, TruncatedBeyondSMax = truncated, TruncationBound = bound,
            Iq = iq ?? new Complex[0, input.Thicknesses.Length, input.Defocusses.Length], IqBeforeSymmetrization = raw,
            DiffusePart = diffuse == null ? null : new StemImageStack(input.Size, diffuse), StatisticalError = diffuse == null ? [] : error ?? [], // 261224Cl 追加
        };
    }

    /// <summary>261220Cl 追加 (StemDoWorkCore の中の式を 2 つの方法で共有): 電離の形状因子の評価で、表の外を外挿したか・0 で打ち切ったか・打ち切った分の上界</summary>
    private static (bool Tail, bool Truncated, double Bound) ShapeFlags(IonizationData data) => data.Shape switch
    {
        IonizationTableShape s => (s.UsedTailExtrapolation, s.TruncatedBeyondSMax, s.TruncationBound),
        IonizationLTotalShape s => (s.UsedTailExtrapolation, s.TruncatedBeyondSMax, s.TruncationBound),
        _ => (false, false, 0),
    };

    /// <summary>261219Cl 追加 (StemDoWorkCore の中の処理を関数にした): 弾性・TDS の像の負の画素を 0 にし、直前の最小・最大・負の画素の割合・平均の増分を像ごとに返す。
    /// 261220Cl 変更 (codex2 a31 §1-1): 有限でない画素があれば失敗にする (NaN は大小の比較をすり抜けるので、和で見る)</summary>
    private static StemClampStats[] ClampStemImages(double[][][] ela, double[][][] tds)
    {
        var stats = new List<StemClampStats>();
        for (int t = 0; t < ela.Length; t++)
            for (int d = 0; d < ela[t].Length; d++)
                foreach (var (img, isTds) in new[] { (ela[t][d], false), (tds[t][d], true) })
                    stats.Add(ClampStemPlane(img, t, d, isTds)); // 261220Cl 変更: 1 枚の処理を関数にした (STEM-EDX と共有)
        return [.. stats];
    }

    /// <summary>261220Cl 追加 (ClampStemImages から分けた): 1 枚の像の負の画素を 0 にし、その直前の診断を返す。有限でない画素があれば失敗にする</summary>
    internal static StemClampStats ClampStemPlane(double[] img, int thickness, int defocus, bool tds)
    {
        double mn = double.PositiveInfinity, mx = double.NegativeInfinity, increment = 0, kept = 0; // kept = 0 にしなかった画素の和
        int negative = 0;
        for (int i = 0; i < img.Length; i++)
        {
            var v = img[i];
            if (v < mn) mn = v;
            if (v > mx) mx = v;
            if (v < 0) { negative++; increment -= v; img[i] = 0; }
            else kept += v;
        }
        if (!double.IsFinite(kept + increment)) throw new NotFiniteNumberException("The STEM calculation produced values that are not finite numbers."); // 呼ぶ側が数値の失敗と分かる型
        return new StemClampStats(thickness, defocus, tds, mn, mx, (double)negative / img.Length, increment / img.Length, kept / img.Length);
    }
}
