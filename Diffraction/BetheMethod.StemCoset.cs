using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using static System.Numerics.Complex;

namespace Crystallography;

/// <summary>261219Cl 新規 (研究、codex2 a13 の案 S): STEM の弾性を、逆格子にそろえた入射方向の格子 (<see cref="StemDirectionGrid"/>) の
/// 剰余類ごとの散乱行列で求める。
/// <para>従来の経路は入射方向 K ごとに、K のまわりの g の円で打ち切った基底を解き、K+q の振幅を正方の格子から補間していた。
/// そのため K と K+q で出射の横の波数 p = K⊥ + g⊥ の集合がずれ (打ち切りの不整合)、Σ_g T_g(K) T*_{g−q}(K+q) が δ にならず、
/// 静止格子の全角度の検出器でも像が 1 からずれた (ルチル [001] で −52 %)。</para>
/// <para>ここでは剰余類 κ ごとに基底を固定のラベルの集合にし、共通の分母 2k₀ の近軸の行列を 1 度だけ固有分解する。
/// ラベルは 3 次元の逆格子ベクトル g = n₁h₁ + n₂h₂ + l·h₃ (κ からの相対。h₁・h₂ は ZOLZ、h₃ は最初の許される層) で、
/// 出射の横の波数は p = κ + g⊥、対角は Q/P = −|p|²/(2k₀) − g_n (g_n = 面の法線 · g、κ の定数は落とす。層 l に一次なので、層を一斉にずらしても
/// Floquet として等価。旧い −g_n²/(2k₀) はこれを崩していた、codex2 a14)。
/// 剰余類の入射方向 K_a はどれも p の集合の要素で、出射は T = C e^{2πiΓt} C⁻¹ B_in。同じ p の層は出口で位相 e^{2πi g_n t} をつけて
/// コヒーレントに足し (A_pa = Σ_l T_(p,l),a e^{2πi g_n t})、対の和 Σ_p D(p) A_pa A*_pb を従来と同じ q の表 (q = K_b − K_a) へ
/// レンズの因子つきで足し、従来と同じ合成 (Re Σ_q I_q e^{2πiq·r} / N₀、光源のぼかし) で像にする。</para>
/// <para>剰余類: HOLZ の層を入れて格子が整列していれば (<see cref="StemDirectionGrid.HolzAligned"/>) 3 次元の格子の投影を法とし、
/// そうでなければ ZOLZ の投影を法とする (このときは HOLZ の投影の差の q の項が無い)。入射方向が HOLZ の投影の位置にあると、
/// 入射のラベルの層は一意に決まらない (Si [001] で l = ±1)。既定は |l| が最小の層に振幅を等分する (層を全部入れれば選び方に依らない)。
/// 打ち切った層では入射によって層が片側に寄るので、研究の切り替え own は 3 次元の剰余類を ZOLZ の剰余類へ分けて固有分解し、
/// 各入射を自分の層 0 に置く (出口の p は 3 次元の剰余類の中で共通なので、HOLZ の投影の差の q の項も残る)。</para>
/// <para>層 |l| ≤ L で打ち切るときは、層の間の結合も |Δl| ≤ L に限る (研究の切り替え RECIPRO_STEM_COSET_LPOT)。こうすると、z 方向のポテンシャルを
/// |l| ≤ L で打ち切った直接の伝播と一致し、L ですぐ収束する。全部入れると層 ±L の間の |Δl| = 2L だけが入り、HOLZ の効果が過大になる
/// (Si [001]・熱振動ありの K = 0 の 000 で、HOLZ の効果が約 25 % 過大)。行列の (行 g, 列 h) は U_{h−g} (F(G) = Σ f e^{+2πi G·r} の約束)。</para>
/// <para>ZOLZ だけ (holzLayers = 0) で吸収が無ければ T は等長で、全角度の検出器の像は丸めの範囲で 1 になる。
/// HOLZ を入れたときのラベルの空間の等長は検出される流束を保証しないので、出口の p についての max |A^H A − I| を診断に出す。</para>
/// <para>TDS (261219Cl 追加、codex2 a14 §5・a15 §5): 検出器の局所の核 W(r, z) = (2π/k₀) U'_D を深さで積分する。B_ab = ∫₀^t A_a(z)† W(z) A_b(z) dz を、
/// 層の差と核の層を合わせた周波数 f = l' − l + d ごとに、固有値から解析的に積分する (深さの刻みが無い)。W の層は弾性と同じ |d| ≤ M、f は打ち切らない。
/// 剰余類の部分をまたぐ対は f ≠ 0 だけなので、胞の厚さ程度で振動して積もらない。検査は拡張したラベルの空間の T†T + B = I (丸めの範囲) と、
/// 出口の p に足し戻した A†A + B = I (有限の層の分だけ残る)。</para>
/// <para>研究用の範囲: 局所の吸収、局所の TDS の核、対称の利用なし、入射の面は z に垂直。</para></summary>
public partial class BetheMethod
{
    /// <summary>261219Cl 追加 (研究): 剰余類の散乱行列による STEM の弾性の結果</summary>
    /// <param name="ImageEla">弾性の像 [厚さ][焦点][画素] (入射電子 1 個あたり。検出器の並びの最初)</param>
    /// <param name="ImageElaByDetector">検出器ごとの弾性の像 [検出器][厚さ][焦点][画素] (261219Cl 追加)</param>
    /// <param name="ImageTdsByDetector">検出器ごとの TDS の像 (261219Cl 追加。tds = false なら null)</param>
    /// <param name="MaxBalanceError">全角度の核の収支 max |A†A + B − I| (出口の p。RECIPRO_STEM_COSET_BALANCE=1 のときだけ。261219Cl 追加)</param>
    /// <param name="MaxExtendedBalanceError">拡張したラベルの空間の収支 max |T†T + B₀ − I| (同上)</param>
    /// <param name="MaxFluxError">出口の p についての max |Σ_p A*_pa A_pb − δ_ab| (剰余類・厚さの最大)</param>
    public sealed record StemCosetResearchResult(double[][][] ImageEla, int IncidentCount, int CosetCount, int BlockMin, int BlockMax, double BlockMean,
        int MembersMin, int MembersMax, int QCount, double MaxFluxError, double MaxImaginaryRatio, double EvdSeconds, double TotalSeconds, string Detail,
        double[][][][] ImageElaByDetector, double[][][][]? ImageTdsByDetector = null, double MaxBalanceError = double.NaN, double MaxExtendedBalanceError = double.NaN, double TdsSeconds = 0);

    /// <summary>261219Cl 追加 (研究): 横の波数 p_i (行) と p_j (列) の間の、検出器の範囲の熱散漫散乱の核 K(i, j) = e^{−m|P_i − P_j|²/4} Σ_κ W f f − Σ_κ W f f e^{−m(x_i + x_j)}
    /// (x = |κ − P|²/4、κ は検出器の節点、原子 1 個あたり、構造の位相と係数は掛けない)。P の進む向きの成分は Ewald 球の上 ± layer/2 (行の側が +、列の側が −)。
    /// 戻り値は鍵 (散乱因子の表・m) ごとの np × np</summary>
    static unsafe double[][] StemExactKernel(StemNonLocalKernelPlan plan, (int Species, int M)[] keys, List<PointD> p, double[] pb, double layer)
    {
        int n = p.Count, nP = (n + 3) & ~3; const int KC = 256;
        var result = keys.Select(_ => new double[n * n]).ToArray();
        for (int si = 0; si < plan.SpeciesList.Length; si++)
        {
            var sp = plan.SpeciesList[si];
            double[] K1 = new double[nP * nP]; var K2 = sp.M.Select(_ => new double[nP * nP]).ToArray();
            double[][] F = [new double[nP * KC], new double[nP * KC]], X = [new double[nP * KC], new double[nP * KC]], E = [new double[nP * KC], new double[nP * KC]];
            int sides = layer == 0 ? 1 : 2;
            for (int c0 = 0; c0 < sp.NodeCount; c0 += KC)
            {
                int kc = Math.Min(KC, sp.NodeCount - c0), kcP = (kc + 3) & ~3;
                var sw = new double[kcP]; // √W (両側へ等分する)
                for (int q = 0; q < kc; q++) sw[q] = Math.Sqrt(sp.W[c0 + q]);
                for (int side = 0; side < sides; side++)
                {
                    Array.Clear(F[side], 0, nP * kcP);
                    for (int i = 0; i < n; i++)
                    {
                        double px = p[i].X, py = p[i].Y, pz = pb[i] + (side == 0 ? layer : -layer) / 2; int row = i * kcP;
                        for (int q = 0; q < kc; q++)
                        {
                            double dx = sp.Kx[c0 + q] - px, dy = sp.Ky[c0 + q] - py, dz = sp.Kz[c0 + q] - pz, x = (dx * dx + dy * dy + dz * dz) / 4;
                            F[side][row + q] = sw[q] * sp.Es.ElasticFactorWithTail(x / 100, true, plan.Model);
                            X[side][row + q] = x;
                        }
                    }
                }
                fixed (double* a = F[0], b = F[sides - 1], c = K1) GemmAccumulateABt(a, kcP, b, kcP, c, nP, nP, nP, kcP);
                for (int mi = 0; mi < sp.M.Length; mi++)
                {
                    for (int side = 0; side < sides; side++)
                    {
                        Array.Clear(E[side], 0, nP * kcP);
                        for (int i = 0; i < n; i++)
                            for (int q = i * kcP; q < i * kcP + kc; q++) E[side][q] = F[side][q] * Math.Exp(-sp.M[mi] * X[side][q]);
                    }
                    fixed (double* a = E[0], b = E[sides - 1], c = K2[mi]) GemmAccumulateABt(a, kcP, b, kcP, c, nP, nP, nP, kcP);
                }
            }
            for (int key = 0; key < keys.Length; key++)
                if (keys[key].Species == si)
                    for (int i = 0; i < n; i++)
                        for (int j = 0; j < n; j++)
                        {
                            double dx = p[i].X - p[j].X, dy = p[i].Y - p[j].Y, dz = pb[i] - pb[j] + layer;
                            result[key][i * n + j] = Math.Exp(-sp.M[keys[key].M] * (dx * dx + dy * dy + dz * dz) / 4) * K1[i * nP + j] - K2[keys[key].M][i * nP + j];
                        }
        }
        return result;
    }

    /// <summary>261219Cl 追加 (研究、codex2 a13 の案 S): 剰余類ごとの散乱行列で STEM の弾性の像を求める。説明は部分クラスの冒頭</summary>
    /// <param name="grid">入射方向の格子 (この結晶・この回転で作ったもの)</param>
    /// <param name="pMax">ZOLZ のラベルの p の円の半径 (nm⁻¹)。収束の円の半径 sin α / λ 以上</param>
    /// <param name="holzLayers">HOLZ の層を |l| ≤ holzLayers まで入れる (0 = ZOLZ だけ)</param>
    /// <param name="pMaxHolz">HOLZ のラベルの p の円の半径 (nm⁻¹、NaN = pMax)</param>
    /// <param name="detectors">検出器の並び (内・外の角 rad)。null なら (detAngleInner, detAngleOuter) の 1 つ。固有分解は共通 (261219Cl 追加)</param>
    /// <param name="potentialLayers">261219Cl 追加 (codex2 a15): ポテンシャルの z の Fourier 成分の上限 M (層の間の結合 |Δl| ≤ M)。負なら M = holzLayers (既定)。
    /// 波の層 L = holzLayers とそろえると、z のポテンシャルを |l| ≤ L で打ち切った直接の伝播と一致し、L ですぐ収束する</param>
    /// <param name="tds">261219Cl 追加: TDS の像も求める (検出器の局所の核。熱振動のある原子だけが寄与する)</param>
    /// <param name="tdsMaxFrequency">261219Cl 追加 (研究): TDS の深さの周波数 f = l' − l + d の上限。0 なら積もる項だけ (部分をまたぐ対は落ちる)</param>
    public StemCosetResearchResult StemCosetElasticResearch(StemDirectionGrid grid, double pMax, double voltage, double cs, double delta,
        Size imageSize, double resolution, double sourceSize, Matrix3D baseRotation, double[] thicknesses, double[] defocusses,
        double convergenceAngle, double detAngleInner, double detAngleOuter, int thread = 0, int holzLayers = 0, double pMaxHolz = double.NaN,
        // (double Inner, double Outer)[]? detectors = null, int potentialLayers = -1) // 261219Cl 変更前
        (double Inner, double Outer)[]? detectors = null, int potentialLayers = -1, bool tds = false, int tdsMaxFrequency = int.MaxValue)
    {
        ArgumentNullException.ThrowIfNull(grid);
        if (thread <= 0) thread = Environment.ProcessorCount;
        if (!NativeWrapper.Enabled) throw new InvalidOperationException("StemCosetElasticResearch needs the native library.");
        if ((new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12)
            throw new InvalidOperationException("StemCosetElasticResearch assumes the surface normal (0, 0, -1).");
        var swTotal = Stopwatch.StartNew();

        // 計算の写し (U のキャッシュ・電圧・回転を共有のインスタンスに書かない。RunSTEM と同じ考え方)
        var w = (BetheMethod)MemberwiseClone();
        w.uDictionary = new();
        w.Beams = null;
        w.AccVoltage = voltage;
        w.BaseRotation = new Matrix3D(baseRotation);
        w.Crystal = new Crystal(Crystal);
        double kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(voltage);
        double u0 = w.getU(voltage).Real.Real;
        double k0 = Math.Sqrt(kvac * kvac + u0);
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(voltage), lambda2 = lambda * lambda;
        double conv = Math.Sin(convergenceAngle) / lambda;
        double pH = double.IsNaN(pMaxHolz) ? pMax : pMaxHolz;
        if (pMax < conv || (holzLayers > 0 && pH < conv)) throw new ArgumentOutOfRangeException(nameof(pMax), "pMax must not be smaller than the convergence radius.");
        detectors ??= [(detAngleInner, detAngleOuter)];
        int kLen = detectors.Length; // 検出器の数 (k)。角は sin θ / λ で比べる (従来と同じ)
        var inner2 = detectors.Select(x => Math.Pow(Math.Sin(x.Inner) / lambda, 2)).ToArray();
        var outer2 = detectors.Select(x => Math.Pow(Math.Sin(x.Outer) / lambda, 2)).ToArray();
        var mat = baseRotation * w.Crystal.MatrixInverseTransposed;

        Complex Lenz(in PointD k, in PointD kq, double defocus) // StemDoWorkCore の Lenz と同じ式
        {
            double k2 = k.Length2, kq2 = kq.Length2;
            var tmp1 = -PiI * lambda * ((k2 - kq2) * defocus + cs * lambda2 * (k2 * k2 - kq2 * kq2) / 2);
            var tmp2 = Math.PI * lambda * delta * (kq2 - k2);
            tmp2 = -tmp2 * tmp2 / 2;
            return Exp(tmp1 + tmp2);
        }

        // 基底 (指数と投影)。b3 = c1 b1 + c2 b2
        var (h1, h2, h3) = (grid.H1, grid.H2, grid.H3);
        var b1 = (mat * h1).ToPointD; var b2 = (mat * h2).ToPointD; var b3 = (mat * h3).ToPointD;
        double detB = b1.X * b2.Y - b1.Y * b2.X;
        double f1 = Math.Sqrt(b2.X * b2.X + b2.Y * b2.Y) / Math.Abs(detB), f2 = Math.Sqrt(b1.X * b1.X + b1.Y * b1.Y) / Math.Abs(detB);
        int M1 = grid.M1, M2 = grid.M2;
        var e1 = new PointD(b1.X / M1, b1.Y / M1); var e2 = new PointD(b2.X / M2, b2.Y / M2);
        PointD KOf(int n) => new(grid.Points[n].I * e1.X + grid.Points[n].J * e2.X, grid.Points[n].I * e1.Y + grid.Points[n].J * e2.Y);
        static int FloorMod(int a, int m) => ((a % m) + m) % m;
        bool aligned = grid.HolzAligned, merged = holzLayers > 0 && aligned;
        // 層 l の格子の座標での移動 (l·m₁c₁, l·m₂c₂) (整列のときだけ整数)
        int mc1 = aligned ? M1 / grid.C1Rational!.Value.Den * grid.C1Rational.Value.Num : 0, mc2 = aligned ? M2 / grid.C2Rational!.Value.Den * grid.C2Rational.Value.Num : 0;
        int layerPeriod = aligned ? (int)(grid.C1Rational!.Value.Den / IntegerLattice.ExtGcd(grid.C1Rational.Value.Den, grid.C2Rational!.Value.Den).Gcd * grid.C2Rational.Value.Den) : 1;
        // string incidentRule = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_INCIDENT") ?? "split"; // 261219Cl 変更前
        string incidentRule = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_INCIDENT") ?? "own"; // 261219Cl 変更 (codex2 a14・a15): 既定は own。研究: 入射の層の扱い (split / plus / minus = 同点の層へ等分・+ 側・− 側、own = ZOLZ の剰余類へ分けて各入射を層 0 に)

        // 剰余類 (入射の方向だけ): HOLZ を入れて整列していれば 3 次元の格子の投影、そうでなければ ZOLZ の投影を法とする
        var cosetMap = new Dictionary<(int, int), List<int>>();
        for (int n = 0; n < grid.Points.Length; n++)
        {
            if (!grid.Incident[n]) continue;
            var key = merged ? (grid.Coset[n], 0) : (FloorMod(grid.Points[n].I, M1), FloorMod(grid.Points[n].J, M2));
            if (!cosetMap.TryGetValue(key, out var l)) cosetMap[key] = l = [];
            l.Add(n);
        }
        var cosets = cosetMap.OrderBy(kv => kv.Key).Select(kv => kv.Value.ToArray()).ToArray();
        int incidentCount = cosets.Sum(c => c.Length);
        int tLen = thicknesses.Length, dLen = defocusses.Length, tdLen = tLen * dLen, cLen = tds ? 2 * kLen : kLen, kdLen = cLen * tdLen; // 足し込みの添字は (c · tLen + t) · dLen + d。c = 検出器 (弾性)、その後に検出器 (TDS) // 261219Cl 変更: TDS の分を足した

        bool dump = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_DUMP") == "1"; // 研究の診断
        bool keepGn2 = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_GN2") == "1"; // 261219Cl 追加 (研究): 対角に旧い −g_n²/(2k₀) を残す
        // 261219Cl 追加 (研究): 層の差 |Δl| がこれを超える結合を落とす (既定は落とさない)。層 |l| ≤ L の Floquet では、結合を |Δl| ≤ L に揃えると
        // 層の数ですぐ収束し、z 方向のポテンシャルを |l| ≤ L で打ち切った直接の伝播と一致する (揃えないと層 ±L の間の |Δl| = 2L だけが入り、HOLZ の効果が過大)
        // 261219Cl 変更 (codex2 a15): 既定は引数の M (負なら L)。研究の切り替えは数 (int.MaxValue 相当の大きな数で全結合)
        int lpot = int.TryParse(Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_LPOT"), out var lpotEnv) ? lpotEnv : potentialLayers < 0 ? holzLayers : potentialLayers;
        // 261219Cl 追加: TDS の検出器の局所の核の表。W_G = (2π/k₀)·V'_G (行 i、列 j は G = g_i − g_j、V'_G = conj(U'_G)。従来の fillUq の共役と同じ約束)。
        // 鍵は G = N1 h1 + N2 h2 + d h3 の (N1, N2, d)。最後の 1 つ (balance) は全角度の吸収 U' そのもの (収支の検査用)
        bool balance = tds && Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_BALANCE") == "1";
        int wKinds = tds ? kLen + (balance ? 1 : 0) : 0, wM = Math.Min(Math.Max(lpot, 0), 2 * holzLayers);
        double pAll = holzLayers > 0 ? Math.Max(pMax, pH) : pMax, gn3 = -(mat * h3).Z;
        int wN1 = (int)Math.Ceiling(2 * pAll * f1 + wM) + 1, wN2 = (int)Math.Ceiling(2 * pAll * f2 + wM) + 1, wS1 = 2 * wN1 + 1, wS2 = 2 * wN2 + 1;
        var wTable = new Complex[wKinds][];
        bool exactKernel = tds && Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_TDSKERNEL") == "exact"; // 説明は下 (この表の後)
        for (int kind = exactKernel ? kLen : 0; kind < wKinds; kind++) // 261219Cl 変更 (codex2 a16 §8-1): 非局所の核のときは、検出器の局所の表を作らない (収支の検査の分だけ)
        {
            var table = wTable[kind] = new Complex[wS1 * wS2 * (2 * wM + 1)];
            int kd = kind;
            Parallel.For(0, (2 * wM + 1) * wS2, new ParallelOptions { MaxDegreeOfParallelism = thread }, line =>
            {
                int d = line / wS2 - wM, n2 = line % wS2 - wN2;
                for (int n1 = -wN1; n1 <= wN1; n1++)
                {
                    double gx = n1 * b1.X + n2 * b2.X + d * b3.X, gy = n1 * b1.Y + n2 * b2.Y + d * b3.Y;
                    if (gx * gx + gy * gy > 4 * pAll * pAll * (1 + 1e-9)) continue;
                    var hkl = (n1 * h1.H + n2 * h2.H + d * h3.H, n1 * h1.K + n2 * h2.K + d * h3.K, n1 * h1.L + n2 * h2.L + d * h3.L);
                    var beam = new Beam(hkl, mat * hkl);
                    var u = kd == kLen ? w.getU(voltage, beam) : w.getU(voltage, beam, null, detectors[kd].Inner, detectors[kd].Outer);
                    table[line * wS1 + n1 + wN1] = 2 * Math.PI / k0 * Conjugate(u.Imag);
                }
            });
        }
        // 261219Cl 追加 (研究): RECIPRO_STEM_COSET_TDSKERNEL=exact なら、検出器の核を p と p′ の両方に依る形 (Einstein 模型の 1 回の熱散漫散乱。近似なしの非局所) にする。
        // 剰余類の方式では出口の横の波数 p が正確に分かるので、入射方向の平均 (従来の中点の核) も要らない。W(p, p′) の d = 0 は検出器の節点ごとの共分散の和なので半正定値。
        // 層 d ≠ 0 を入れた全体は、|d| ≤ M・f の打ち切りのために厳密には保証されない (codex2 a16 §1-7。収支の検査 (balance) で B の最小固有値も出す)
        string exactPz = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_PZ") ?? "A"; // 研究 (a16 §1-6): 進む向きの成分。A = Ewald 球の上 ± d/2、flat = 0 ± d/2 (差が G と一致)、C = Ewald 球の上 (d を入れない)
        var exactPlans = new StemNonLocalKernelPlan[exactKernel ? kLen : 0]; var exactKeys = new (int Species, int M)[0]; var exactPhase = new Complex[0][];
        if (exactKernel)
        {
            int nTh = int.TryParse(Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_NTHETA"), out var eTh) ? eTh : 60, nPh = int.TryParse(Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_NPHI"), out var ePh) ? ePh : 20;
            for (int k = 0; k < kLen; k++)
                exactPlans[k] = w.CreateStemNonLocalKernelPlan(voltage, detectors[k].Inner, detectors[k].Outer, nTh, nPh) ?? throw new InvalidOperationException("The exact TDS kernel needs isotropic displacement parameters.");
            exactKeys = [.. exactPlans[0].Groups.Select(g => (g.Species, g.MIndex)).Distinct()];
            exactPhase = [.. exactKeys.Select(key => // Σ_原子 占有率·e^{−2πi G·r} × 係数 (鍵は wTable と同じ)
            {
                var table = new Complex[wS1 * wS2 * (2 * wM + 1)]; var grps = exactPlans[0].Groups.Where(g => (g.Species, g.MIndex) == key).ToArray();
                for (int d = -wM; d <= wM; d++) for (int n2 = -wN2; n2 <= wN2; n2++) for (int n1 = -wN1; n1 <= wN1; n1++)
                        {
                            int h = n1 * h1.H + n2 * h2.H + d * h3.H, kk = n1 * h1.K + n2 * h2.K + d * h3.K, l = n1 * h1.L + n2 * h2.L + d * h3.L;
                            Complex sum = 0;
                            foreach (var g in grps) for (int at = 0; at < g.X.Length; at++) sum += g.Coef * Exp(-TwoPiI * (g.X[at] * h + g.Y[at] * kk + g.Z[at] * l));
                            table[((d + wM) * wS2 + n2 + wN2) * wS1 + n1 + wN1] = 2 * Math.PI / k0 * exactPlans[0].Prefactor * sum;
                        }
                return table;
            })];
        }
        double maxBalance = 0, maxExtended = 0; long tdsTicks = 0, keptStates = 0, allStates = 0;
        double tdsPrune = double.TryParse(Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_PRUNE"), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var ePrune) ? ePrune : 3e-4; // 261219Cl 追加: TDS で落とす状態の励起 (振幅) の上限。TDS の像の相対誤差 (画素の L2) は 4 nm 以上で 2e-4 以下、1 nm の Si の 80-250 mrad で 1.2e-3 (Si・Au・SrTiO3 [001])。残る状態は 56〜81 %
        var eigLo = new double[Math.Max(wKinds, 1), tLen]; var eigHi = new double[Math.Max(wKinds, 1), tLen]; // 261219Cl 追加
        for (int k = 0; k < eigLo.GetLength(0); k++) for (int t = 0; t < tLen; t++) (eigLo[k, t], eigHi[k, t]) = (double.PositiveInfinity, double.NegativeInfinity);
        var diagSum = new double[tLen];
        var global = new Dictionary<(int DI, int DJ), Complex[]>();
        var globalLock = new object();
        int blockMin = int.MaxValue, blockMax = 0, membersMin = int.MaxValue, membersMax = 0, pMin = int.MaxValue, pMaxCount = 0; long blockSum = 0;
        double maxFlux = 0, maxFluxDiag = 0, maxFluxSame = 0; long evdTicks = 0; int evdCount = 0; // 流束の誤差: 全体・対角 (入射 1 つの物理の流束)・同じ部分の対

        Parallel.ForEach(cosets, new ParallelOptions { MaxDegreeOfParallelism = thread }, members =>
        {
            int r = members.Length;
            var (i0, j0) = grid.Points[members[0]];
            var dA = new (int DI, int DJ)[r]; var kA = new PointD[r];
            for (int a = 0; a < r; a++)
            {
                var (i, j) = grid.Points[members[a]];
                dA[a] = (i - i0, j - j0);
                kA[a] = KOf(members[a]);
            }
            // 固有分解の単位 (部分): 入射の扱いが own なら 3 次元の剰余類を ZOLZ の剰余類へ分け、各入射を自分の層 0 に置く
            // (層が入射に対して上下対称になる。固有分解は分けた数だけ増える)。それ以外は剰余類そのもの
            var subs = merged && incidentRule == "own"
                ? Enumerable.Range(0, r).GroupBy(a => (FloorMod(dA[a].DI, M1), FloorMod(dA[a].DJ, M2))).OrderBy(g => g.Key).Select(g => g.ToArray()).ToArray()
                : [Enumerable.Range(0, r).ToArray()];
            // 出口の p (同じ p の層をまとめ、剰余類の中で共通): 整列なら剰余類の起点からの格子の座標の移動、そうでなければラベルそのもの
            var pKey = new Dictionary<(int, int, int), int>(); var pP2 = new List<double>(); var pHkl = new List<(int H, int K, int L)>(); var pKeys = new List<(int, int, int)>(); var pPos = new List<PointD>(); // 261219Cl 追加: pPos = p の座標
            var subLabels = new List<(int N1, int N2, int L, double P2)>[subs.Length];
            var subPIndex = new int[subs.Length][];
            for (int s = 0; s < subs.Length; s++)
            {
                var kRef = kA[subs[s][0]]; var (oI, oJ) = dA[subs[s][0]];
                // ラベル (n1, n2, l): p = K_ref + n1 b1 + n2 b2 + l b3、|p| ≤ (l = 0 なら pMax、それ以外は pMaxHolz)。(|p|², l, n1, n2) の順に決定的に並べる
                var labels = new List<(int N1, int N2, int L, double P2)>();
                for (int l = -holzLayers; l <= holzLayers; l++)
                {
                    double rad = l == 0 ? pMax : pH;
                    var c = new PointD(kRef.X + l * b3.X, kRef.Y + l * b3.Y);
                    double reach = rad + Math.Sqrt(c.Length2);
                    int n1Max = (int)Math.Ceiling(reach * f1) + 1, n2Max = (int)Math.Ceiling(reach * f2) + 1;
                    for (int n1 = -n1Max; n1 <= n1Max; n1++)
                        for (int n2 = -n2Max; n2 <= n2Max; n2++)
                        {
                            double px = c.X + n1 * b1.X + n2 * b2.X, py = c.Y + n1 * b1.Y + n2 * b2.Y, p2 = px * px + py * py;
                            if (p2 <= rad * rad * (1 + 1e-12)) labels.Add((n1, n2, l, p2));
                        }
                }
                labels.Sort((x, y) => x.P2 != y.P2 ? x.P2.CompareTo(y.P2) : x.L != y.L ? x.L.CompareTo(y.L) : x.N1 != y.N1 ? x.N1.CompareTo(y.N1) : x.N2.CompareTo(y.N2));
                var pIndex = new int[labels.Count];
                for (int g = 0; g < labels.Count; g++)
                {
                    var (n1, n2, l, p2) = labels[g];
                    var key = aligned ? (M1 * n1 + l * mc1 + oI, M2 * n2 + l * mc2 + oJ, 0) : (n1, n2, l);
                    if (!pKey.TryGetValue(key, out pIndex[g]))
                    {
                        pKey[key] = pIndex[g] = pP2.Count; pP2.Add(p2); pKeys.Add(key); pPos.Add(new(kRef.X + n1 * b1.X + n2 * b2.X + l * b3.X, kRef.Y + n1 * b1.Y + n2 * b2.Y + l * b3.Y));
                        pHkl.Add((n1 * h1.H + n2 * h2.H + l * h3.H, n1 * h1.K + n2 * h2.K + l * h3.K, n1 * h1.L + n2 * h2.L + l * h3.L));
                    }
                }
                subLabels[s] = labels; subPIndex[s] = pIndex;
            }
            int np = pP2.Count;
            var det = new bool[kLen][];
            for (int k = 0; k < kLen; k++)
            {
                det[k] = new bool[np];
                for (int p = 0; p < np; p++) det[k][p] = pP2[p] >= inner2[k] && pP2[p] < outer2[k];
            }
            var ApAll = new Complex[tLen][]; // 出口の振幅 A_pa (np × r、列優先) を厚さごとに
            for (int t = 0; t < tLen; t++) ApAll[t] = new Complex[np * r];
            int localBlockMin = int.MaxValue, localBlockMax = 0; long localBlockSum = 0, localTicks = 0;
            var subEig = new (Complex[] Vals, Complex[] Vecs, Complex[] X)[subs.Length]; // 261219Cl 追加: TDS で使う固有値・固有ベクトル・入射の係数

            for (int s = 0; s < subs.Length; s++)
            {
                var sub = subs[s]; int rs = sub.Length; var labels = subLabels[s]; var pIndex = subPIndex[s]; int bLen = labels.Count;
                var at = new Dictionary<(int, int, int), int>(bLen);
                for (int g = 0; g < bLen; g++) at[(labels[g].N1, labels[g].N2, labels[g].L)] = g;
                // 入射のラベル: 部分の起点からの格子の座標の差 (Δi, Δj) = (M1 n1 + l mc1, M2 n2 + l mc2) を満たす |l| 最小の層 (同点は規則に従う)。
                // ZOLZ の剰余類 (own を含む) では層 0
                var inc = new List<(int Label, double Weight)>[rs];
                for (int u = 0; u < rs; u++)
                {
                    var d = (DI: dA[sub[u]].DI - dA[sub[0]].DI, DJ: dA[sub[u]].DJ - dA[sub[0]].DJ);
                    var cand = new List<int>();
                    if (!merged || incidentRule == "own") cand.Add(0);
                    else
                    {
                        for (int l = -layerPeriod; l <= layerPeriod; l++)
                            if ((d.DI - l * mc1) % M1 == 0 && (d.DJ - l * mc2) % M2 == 0) cand.Add(l);
                        int best = cand.Min(Math.Abs);
                        cand = cand.Where(l => Math.Abs(l) == best).ToList();
                        if (cand.Count > 1 && incidentRule != "split") cand = [incidentRule == "minus" ? cand.Min() : cand.Max()];
                    }
                    inc[u] = [];
                    foreach (var l in cand)
                    {
                        var key = ((d.DI - l * mc1) / M1, (d.DJ - l * mc2) / M2, l);
                        if (!at.TryGetValue(key, out var lab)) throw new InvalidOperationException("An incident direction is outside the basis.");
                        inc[u].Add((lab, 1.0 / cand.Count));
                    }
                }
                // 近軸の行列 (P = 2k₀、Q = −|p|² − 2k₀ g_n。getEigenMatrix は行を P で割り、対角へ Q/P を足す)。
                // 261219Cl 変更 (codex2 a14 §2-2): −g_n² を外した。対角が層の番号に一次でないと、層を一斉にずらしたときの Floquet の等価性が崩れる
                // (Si [001] 40 nm で約 1 rad の位相)。研究の比較用に RECIPRO_STEM_COSET_GN2=1 で旧い式に戻せる
                var beams = new Beam[bLen]; var gn = new double[bLen];
                for (int g = 0; g < bLen; g++)
                {
                    var (n1, n2, l, p2) = labels[g];
                    var hkl = (n1 * h1.H + n2 * h2.H + l * h3.H, n1 * h1.K + n2 * h2.K + l * h3.K, n1 * h1.L + n2 * h2.L + l * h3.L);
                    var vec = mat * hkl;
                    gn[g] = -vec.Z; // 面の法線 (0, 0, −1) · g
                    // beams[g] = new Beam(hkl, vec, default, (-p2 - 2 * k0 * gn[g] - gn[g] * gn[g], 2 * k0)); // 261219Cl 変更前
                    beams[g] = new Beam(hkl, vec, default, (-p2 - 2 * k0 * gn[g] - (keepGn2 ? gn[g] * gn[g] : 0), 2 * k0));
                }
                var H = new Complex[bLen * bLen];
                w.getEigenMatrix(bLen, beams, ref H);
                if (lpot < 2 * holzLayers) // 261219Cl 追加: |Δl| > lpot の結合を落とす (H は列優先。層の差は最大 2L なので、lpot ≥ 2L なら何もしない)
                    for (int c = 0; c < bLen; c++)
                        for (int r2 = 0; r2 < bLen; r2++)
                            if (Math.Abs(labels[c].L - labels[r2].L) > lpot) H[c * bLen + r2] = Complex.Zero;
                var sw = Stopwatch.StartNew();
                var vals = new Complex[bLen]; var vecs = new Complex[bLen * bLen]; var inv = new Complex[bLen * bLen];
                var st = NativeWrapper.EigenSolverChecked(bLen, H, vals, vecs);
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"EVD failed ({st}) in a coset of {rs} directions.");
                st = NativeWrapper.InverseChecked(bLen, vecs, inv);
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"Inverse failed ({st}) in a coset of {rs} directions.");
                sw.Stop();
                H = null!; // 大きな基底で同時に持つ行列を減らす
                // X = C⁻¹ B_in (bLen × rs、列優先)
                var X = new Complex[bLen * rs];
                for (int u = 0; u < rs; u++)
                    foreach (var (lab, wgt) in inc[u])
                        for (int g = 0; g < bLen; g++) X[u * bLen + g] += wgt * inv[lab * bLen + g];
                inv = null!;
                var Y = new Complex[bLen * rs]; var T = new Complex[bLen * rs];
                for (int t = 0; t < tLen; t++)
                {
                    for (int j = 0; j < bLen; j++)
                    {
                        var e = Exp(TwoPiI * vals[j] * thicknesses[t]);
                        for (int u = 0; u < rs; u++) Y[u * bLen + j] = e * X[u * bLen + j];
                    }
                    Gemm(NativeWrapper.GemmOperation.Normal, bLen, rs, bLen, vecs, Y, T); // T = C Y
                    // 同じ p の層を出口の位相 e^{2πi g_n t} つきで足す
                    var Ap = ApAll[t];
                    for (int g = 0; g < bLen; g++)
                    {
                        var ph = Exp(TwoPiI * gn[g] * thicknesses[t]);
                        for (int u = 0; u < rs; u++) Ap[sub[u] * np + pIndex[g]] += T[u * bLen + g] * ph;
                    }
                }
                if (tds) // 261219Cl 追加: 励起が小さい状態を落として TDS の行列積を減らす (層 ±l を主とする状態は、層 0 への入射ではほとんど励起されない)
                {
                    var keep = new List<int>();
                    for (int j = 0; j < bLen; j++)
                    {
                        double xm = 0, cn = 0;
                        for (int u = 0; u < rs; u++) xm = Math.Max(xm, X[u * bLen + j].Magnitude);
                        for (int g = 0; g < bLen; g++) { var v = vecs[j * bLen + g]; cn += v.Real * v.Real + v.Imaginary * v.Imaginary; }
                        if (xm * Math.Sqrt(cn) > tdsPrune) keep.Add(j);
                    }
                    int nk = keep.Count; var kv = new Complex[nk]; var kc = new Complex[nk * bLen]; var kx = new Complex[nk * rs];
                    for (int q = 0; q < nk; q++)
                    {
                        kv[q] = vals[keep[q]]; Array.Copy(vecs, keep[q] * bLen, kc, q * bLen, bLen);
                        for (int u = 0; u < rs; u++) kx[u * nk + q] = X[u * bLen + keep[q]];
                    }
                    subEig[s] = (kv, kc, kx); Interlocked.Add(ref keptStates, nk); Interlocked.Add(ref allStates, bLen);
                }
                localBlockMin = Math.Min(localBlockMin, bLen); localBlockMax = Math.Max(localBlockMax, bLen); localBlockSum += bLen; localTicks += sw.ElapsedTicks;
            }

            // 261219Cl 追加: TDS。B_ab(t) = Σ_f Σ_ij conj(X1_ia) [(C1† W_f C2)_ij F_ij(t)] X2_jb、F = ∫₀^t exp{2πi[γ2_j − conj(γ1_i) + f g₃]z} dz。
            // W_f の (行 i、列 j) は、横の差 p_i − p_j と層 d = f + l_i − l_j (|d| ≤ M) で決まる核 (波の層 l の位相 e^{2πi l g₃ z} と核の位相 e^{2πi d g₃ z} の積が f)
            var tdsB = new Complex[wKinds][][];
            double localBalance = 0, localExtended = 0; long localTdsTicks = 0;
            if (tds)
            {
                var swT = Stopwatch.StartNew();
                for (int kind = 0; kind < wKinds; kind++) tdsB[kind] = thicknesses.Select(_ => new Complex[r * r]).ToArray();
                int fMax = Math.Min(tdsMaxFrequency, 2 * holzLayers + wM);
                // 261219Cl 追加 (研究): 近似なしの核。[検出器][鍵][|d|] の np × np (行 i、列 j)。d < 0 は行と列を入れ替えたもの
                var exactK = new double[exactPlans.Length][][][];
                if (exactKernel)
                {
                    var pb = pPos.Select(q => Math.Sqrt(kvac * kvac - q.Length2) - kvac).ToArray(); // 進む向きの成分 (Ewald 球の上、kvac からの差)
                    for (int k = 0; k < kLen; k++)
                    {
                        exactK[k] = exactKeys.Select(_ => new double[wM + 1][]).ToArray();
                        for (int d = 0; d <= wM; d++)
                        {
                            if (exactPz == "C" && d > 0) { for (int q = 0; q < exactKeys.Length; q++) exactK[k][q][d] = exactK[k][q][0]; continue; }
                            var mats = StemExactKernel(exactPlans[k], exactKeys, pPos, exactPz == "flat" ? new double[np] : pb, d * gn3);
                            for (int q = 0; q < mats.Length; q++) exactK[k][q][d] = mats[q];
                        }
                    }
                }
                for (int s1 = 0; s1 < subs.Length; s1++)
                    for (int s2 = s1; s2 < subs.Length; s2++)
                    {
                        // 周波数 f と、横の差の整数の鍵のずれ (N1 = n1_i − n1_j + A1、N2 も同様)。部分の起点の差が格子に合う f だけが残る
                        var (dI, dJ) = (dA[subs[s1][0]].DI - dA[subs[s2][0]].DI, dA[subs[s1][0]].DJ - dA[subs[s2][0]].DJ);
                        var fs = new List<(int F, int A1, int A2)>();
                        for (int f = -fMax; f <= fMax; f++)
                        {
                            if (!aligned && f != 0) continue;
                            int a1 = dI - f * mc1, a2 = dJ - f * mc2;
                            if (a1 % M1 == 0 && a2 % M2 == 0) fs.Add((f, a1 / M1, a2 / M2));
                        }
                        if (fs.Count == 0) continue;
                        var (vals1, vecs1, X1) = subEig[s1]; var (vals2, vecs2, X2) = subEig[s2];
                        var lab1 = subLabels[s1]; var lab2 = subLabels[s2];
                        int nb1 = lab1.Count, nb2 = lab2.Count, rs1 = subs[s1].Length, rs2 = subs[s2].Length;
                        int ns1 = vals1.Length, ns2 = vals2.Length; // 261219Cl 変更: 残した状態の数 (nb = ラベルの数)
                        var Wf = new Complex[nb1 * nb2]; var WC = new Complex[nb1 * ns2]; var S = new Complex[ns1 * ns2];
                        var mf = fs.Select(_ => new Complex[ns1 * ns2]).ToArray();
                        var SX = new Complex[ns1 * rs2]; var B12 = new Complex[rs1 * rs2];
                        var ea1 = new Complex[ns1]; var ea2 = new Complex[ns2];
                        for (int kind = 0; kind < wKinds; kind++)
                        {
                            var table = wTable[kind];
                            bool exact = exactKernel && kind < kLen; var pi1 = subPIndex[s1]; var pi2 = subPIndex[s2];
                            for (int fi = 0; fi < fs.Count; fi++)
                            {
                                var (f, a1, a2) = fs[fi];
                                for (int j = 0; j < nb2; j++)
                                {
                                    var lj = lab2[j]; int col = j * nb1;
                                    for (int i = 0; i < nb1; i++)
                                    {
                                        var li = lab1[i]; int d = f + li.L - lj.L;
                                        // Wf[col + i] = d < -wM || d > wM ? Complex.Zero : table[((d + wM) * wS2 + li.N2 - lj.N2 + a2 + wN2) * wS1 + li.N1 - lj.N1 + a1 + wN1]; // 261219Cl 変更前
                                        if (d < -wM || d > wM) { Wf[col + i] = Complex.Zero; continue; }
                                        int ix = ((d + wM) * wS2 + li.N2 - lj.N2 + a2 + wN2) * wS1 + li.N1 - lj.N1 + a1 + wN1;
                                        if (!exact) { Wf[col + i] = table[ix]; continue; }
                                        Complex we = 0; int cell = d >= 0 ? pi1[i] * np + pi2[j] : pi2[j] * np + pi1[i]; // 261219Cl 追加: 近似なしの核
                                        for (int q = 0; q < exactKeys.Length; q++) we += exactPhase[q][ix] * exactK[kind][q][Math.Abs(d)][cell];
                                        Wf[col + i] = we;
                                    }
                                }
                                Gemm(NativeWrapper.GemmOperation.Normal, nb1, ns2, nb2, Wf, vecs2, WC);
                                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, ns1, ns2, nb1, vecs1, WC, mf[fi]);
                            }
                            for (int t = 0; t < tLen; t++)
                            {
                                double tt = thicknesses[t];
                                for (int i = 0; i < ns1; i++) ea1[i] = Conjugate(Exp(TwoPiI * vals1[i] * tt));
                                for (int j = 0; j < ns2; j++) ea2[j] = Exp(TwoPiI * vals2[j] * tt);
                                void AddF(int fi) // S += M_f ∘ F_f(t)
                                {
                                    double fg = fs[fi].F * gn3; var ef = Exp(TwoPiI * fg * tt); var m = mf[fi];
                                    for (int j = 0; j < ns2; j++)
                                    {
                                        var e2f = ea2[j] * ef; var g2 = vals2[j] + fg; int col = j * ns1;
                                        for (int i = 0; i < ns1; i++)
                                        {
                                            var x = TwoPiI * (g2 - Conjugate(vals1[i])); var y = x * tt;
                                            double my = Math.Abs(y.Real) + Math.Abs(y.Imaginary);
                                            var F = my < 1e-3 ? tt * (1 + y * (0.5 + y * (1.0 / 6 + y * (1.0 / 24 + y / 120)))) : (ea1[i] * e2f - 1) / x;
                                            S[col + i] += m[col + i] * F;
                                        }
                                    }
                                }
                                if (kind == kLen && s1 == s2) // 収支の検査 A: 拡張したラベルの空間 (f = 0 だけ)
                                {
                                    Array.Clear(S);
                                    AddF(fs.FindIndex(x => x.F == 0));
                                    Gemm(NativeWrapper.GemmOperation.Normal, ns1, rs2, ns2, S, X2, SX);
                                    Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, rs1, rs2, ns1, X1, SX, B12);
                                    var Y = new Complex[ns2 * rs2]; var T = new Complex[nb2 * rs2]; var TT = new Complex[rs2 * rs2];
                                    for (int u = 0; u < rs2; u++) for (int j = 0; j < ns2; j++) Y[u * ns2 + j] = ea2[j] * X2[u * ns2 + j];
                                    Gemm(NativeWrapper.GemmOperation.Normal, nb2, rs2, ns2, vecs2, Y, T);
                                    Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, rs2, rs2, nb2, T, T, TT);
                                    for (int u = 0; u < rs2; u++) for (int v = 0; v < rs2; v++)
                                            localExtended = Math.Max(localExtended, (TT[u * rs2 + v] + B12[u * rs2 + v] - (u == v ? 1 : 0)).Magnitude);
                                }
                                Array.Clear(S);
                                for (int fi = 0; fi < fs.Count; fi++) AddF(fi);
                                Gemm(NativeWrapper.GemmOperation.Normal, ns1, rs2, ns2, S, X2, SX);
                                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, rs1, rs2, ns1, X1, SX, B12);
                                var B = tdsB[kind][t];
                                for (int v = 0; v < rs2; v++)
                                    for (int u = 0; u < rs1; u++)
                                    {
                                        var val = B12[v * rs1 + u]; int a = subs[s1][u], bb = subs[s2][v];
                                        B[bb * r + a] = val;
                                        if (s1 != s2) B[a * r + bb] = Conjugate(val); // B はエルミート
                                    }
                            }
                        }
                    }
                subEig = null!;
                localTdsTicks = swT.ElapsedTicks;
            }

            // レンズの因子 (対 a, b と焦点 d)
            var lenz = new Complex[r * r * dLen];
            for (int a = 0; a < r; a++)
                for (int b = 0; b < r; b++)
                    for (int d = 0; d < dLen; d++)
                        lenz[(a * r + b) * dLen + d] = Lenz(kA[a], kA[b], defocusses[d]);
            var local = new Dictionary<(int, int), Complex[]>();
            var DA = new Complex[np * r]; var G = new Complex[r * r]; var U = new Complex[r * r];
            double localFlux = 0, localFluxDiag = 0, localFluxSame = 0; var localDiag = new double[tLen];
            var subOf = new int[r];
            for (int s = 0; s < subs.Length; s++) foreach (var a in subs[s]) subOf[a] = s;
            for (int t = 0; t < tLen; t++)
            {
                var Ap = ApAll[t];
                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, Ap, U); // 流束の検査
                for (int a = 0; a < r; a++)
                    for (int b = 0; b < r; b++)
                    {
                        double e = (U[b * r + a] - (a == b ? Complex.One : Complex.Zero)).Magnitude;
                        localFlux = Math.Max(localFlux, e);
                        if (a == b) localFluxDiag = Math.Max(localFluxDiag, e);
                        else if (subOf[a] == subOf[b]) localFluxSame = Math.Max(localFluxSame, e);
                    }
                if (balance) // 261219Cl 追加: 収支の検査 B (出口の p へ足し戻した後)
                    for (int a = 0; a < r; a++)
                        for (int b = 0; b < r; b++)
                            localBalance = Math.Max(localBalance, (U[b * r + a] + tdsB[kLen][t][b * r + a] - (a == b ? 1 : 0)).Magnitude);
                if (balance) // 261219Cl 追加 (a16 §1-7): 検出器ごとの B の最小・最大の固有値 (半正定値か)
                    for (int k = 0; k < wKinds; k++)
                    {
                        var ev = new MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix(r, r, (Complex[])tdsB[k][t].Clone()).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Hermitian).EigenValues;
                        double lo = ev.Min(x => x.Real), hi = ev.Max(x => x.Real);
                        lock (globalLock) { eigLo[k, t] = Math.Min(eigLo[k, t], lo); eigHi[k, t] = Math.Max(eigHi[k, t], hi); }
                    }
                if (dump && tds && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a3 && a3 >= 0) // 261219Cl 追加 (研究の診断): K = 0 の TDS (検出器ごと、balance なら最後に全角度) と弾性の合計
                    Console.Error.WriteLine(FormattableString.Invariant($"[COSET K0 TDS] t {thicknesses[t]:g6}: {string.Join(" ", Enumerable.Range(0, wKinds).Select(k => tdsB[k][t][a3 * r + a3].Real.ToString("f6", System.Globalization.CultureInfo.InvariantCulture)))} | elastic total {U[a3 * r + a3].Real:f6}"));
                if (dump && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a0 && a0 >= 0) // 研究の診断: K = 0 の入射の強いビーム (出口の p)
                    Console.Error.WriteLine($"[COSET K0] t {thicknesses[t]:g6}: " + string.Join(" ", Enumerable.Range(0, np).OrderByDescending(p => Ap[a0 * np + p].Magnitude).Take(12)
                        .Select(p => $"{pHkl[p].H},{pHkl[p].K},{pHkl[p].L}:{Ap[a0 * np + p].Magnitude * Ap[a0 * np + p].Magnitude:f5}")) +
                        $" total {Enumerable.Range(0, np).Sum(p => Ap[a0 * np + p].Magnitude * Ap[a0 * np + p].Magnitude):f6}");
                if (dump && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a2 && a2 >= 0) // 261219Cl 追加 (研究の診断): K = 0 の出口の個々のビーム (実験室の p = (h, k, 0) の投影) の強度。向きの検査
                {
                    var sbB = new System.Text.StringBuilder();
                    foreach (var (bh, bk) in new[] { (1, 1), (1, -1), (21, 1), (21, -1), (19, 7), (19, -7), (17, 11), (17, -11) })
                    {
                        var tv = mat * (bh, bk, 0); double best = double.MaxValue; int bp = -1;
                        for (int p = 0; p < np; p++)
                        {
                            double px = kA[0].X + pKeys[p].Item1 * e1.X + pKeys[p].Item2 * e2.X, py = kA[0].Y + pKeys[p].Item1 * e1.Y + pKeys[p].Item2 * e2.Y;
                            double dd2 = (px - tv.X) * (px - tv.X) + (py - tv.Y) * (py - tv.Y);
                            if (dd2 < best) { best = dd2; bp = p; }
                        }
                        sbB.Append(FormattableString.Invariant($" {bh},{bk}:{(best < 1e-12 ? Ap[a2 * np + bp].Magnitude * Ap[a2 * np + bp].Magnitude : double.NaN):e3}"));
                    }
                    Console.Error.WriteLine($"[COSET K0 BEAMS] t {thicknesses[t]:g6}:" + sbB);
                }
                if (dump && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a1 && a1 >= 0) // 研究の診断: K = 0 の出口を |p| の環 (nm⁻¹) と、ZOLZ の外の p (Si [001] の奇・奇) に分ける (abTEM の平面波と比べる)
                {
                    double[] edges = [0, 1e-9, 10, 20, 30, 34, 37, 40, 43, 50, double.MaxValue];
                    var ring = new double[edges.Length - 1]; double off = 0;
                    for (int p = 0; p < np; p++)
                    {
                        double i2 = Ap[a1 * np + p].Magnitude * Ap[a1 * np + p].Magnitude, pl = Math.Sqrt(pP2[p]);
                        for (int e = 0; e < ring.Length; e++) if (pl >= edges[e] && pl < edges[e + 1]) ring[e] += i2;
                        var (k1, k2, k3) = pKeys[p];
                        if (aligned ? (k1 - dA[a1].DI) % M1 != 0 || (k2 - dA[a1].DJ) % M2 != 0 : k3 != 0) off += i2;
                    }
                    Console.Error.WriteLine(FormattableString.Invariant($"[COSET RING] t {thicknesses[t]:g6}: 000 {ring[0]:f5} | rings {string.Join(" ", ring.Skip(1).Select(v => v.ToString("f5", System.Globalization.CultureInfo.InvariantCulture)))} | odd {off:f5} | total {ring.Sum():f5}"));
                }
                for (int k = 0; k < kLen; k++)
                {
                    for (int a = 0; a < r; a++)
                        for (int p = 0; p < np; p++) DA[a * np + p] = det[k][p] ? Ap[a * np + p] : Complex.Zero;
                    Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, DA, G); // G_ab = Σ_p D(p) A*_pa A_pb
                    if (k == 0)
                        for (int a = 0; a < r; a++) localDiag[t] += G[a * r + a].Real;
                    // 対 (a → K, b → K+q): 従来の I_Elas[q] += Σ_p D T_p(K) T*_p(K+q) × Lenz(K, K+q) = conj(G_ab) × Lenz
                    for (int a = 0; a < r; a++)
                        for (int b = 0; b < r; b++)
                        {
                            var q = (dA[b].DI - dA[a].DI, dA[b].DJ - dA[a].DJ);
                            if (!local.TryGetValue(q, out var acc)) local[q] = acc = new Complex[kdLen];
                            var v = Conjugate(G[b * r + a]);
                            for (int d = 0; d < dLen; d++) acc[(k * tLen + t) * dLen + d] += v * lenz[(a * r + b) * dLen + d];
                            if (tds) // 261219Cl 追加: TDS の対も同じ約束 (G_ab の代わりに B_ab)
                            {
                                var vt = Conjugate(tdsB[k][t][b * r + a]);
                                for (int d = 0; d < dLen; d++) acc[((kLen + k) * tLen + t) * dLen + d] += vt * lenz[(a * r + b) * dLen + d];
                            }
                        }
                }
            }
            lock (globalLock)
            {
                foreach (var (q, acc) in local)
                {
                    if (!global.TryGetValue(q, out var gacc)) global[q] = gacc = new Complex[kdLen];
                    for (int i = 0; i < kdLen; i++) gacc[i] += acc[i];
                }
                blockMin = Math.Min(blockMin, localBlockMin); blockMax = Math.Max(blockMax, localBlockMax); blockSum += localBlockSum; evdCount += subs.Length;
                pMin = Math.Min(pMin, np); pMaxCount = Math.Max(pMaxCount, np);
                membersMin = Math.Min(membersMin, r); membersMax = Math.Max(membersMax, r);
                maxFlux = Math.Max(maxFlux, localFlux); maxFluxDiag = Math.Max(maxFluxDiag, localFluxDiag); maxFluxSame = Math.Max(maxFluxSame, localFluxSame);
                evdTicks += localTicks; tdsTicks += localTdsTicks;
                maxBalance = Math.Max(maxBalance, localBalance); maxExtended = Math.Max(maxExtended, localExtended);
                for (int t = 0; t < tLen; t++) diagSum[t] += localDiag[t];
            }
        });

        if (balance)
            for (int k = 0; k < wKinds; k++)
                Console.Error.WriteLine($"[COSET B EIG] {(k < kLen ? $"detector {detectors[k].Inner * 1e3:f1}-{detectors[k].Outer * 1e3:f1}" : "total (local)")}: " + string.Join(" | ", thicknesses.Select((tt, t) => FormattableString.Invariant($"t {tt:g5} min {eigLo[k, t]:e2} max {eigHi[k, t]:e2}"))));
        if (dump) // 研究の診断: U_g (nm⁻²) と像の平均 (= Σ_a G_aa / N₀)
        {
            foreach (var hkl in new[] { (2, 2, 0), (4, 0, 0), (4, 2, 0), (4, 4, 0), (6, 2, 0), (8, 0, 0), (16, 0, 0), (32, 0, 0) })
            {
                var u = w.getU(voltage, new Beam(hkl, mat * hkl));
                Console.Error.WriteLine(FormattableString.Invariant($"[COSET U] {hkl}: |g| {(mat * hkl).Length:f4} nm^-1, U {u.Real.Real:e6} {u.Real.Imaginary:e6}, U' {u.Imag.Real:e6} {u.Imag.Imaginary:e6}"));
            }
            Console.Error.WriteLine("[COSET MEAN] " + string.Join(" ", diagSum.Select((v, t) => $"t {thicknesses[t]:g6}: {v / incidentCount:f6}")));
        }
        // 261219Cl 追加 (研究、codex2 a14 §6-4): 同じ U_G で深さ方向に直接伝播する参照 (numpy のマルチスライス) のために、
        // G = n1 h1 + n2 h2 + l h3 (|G⊥| ≤ gmax、|l| ≤ lmax) の U_G を書き出す。"path;gmax;lmax"。行は h k l Gx Gy Gz ReU ImU ReU' ImU'
        if (Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_UDUMP") is { Length: > 0 } uDump)
        {
            var parts = uDump.Split(';');
            double gMax = double.Parse(parts[1], System.Globalization.CultureInfo.InvariantCulture); int lMax = int.Parse(parts[2]);
            var sb = new System.Text.StringBuilder();
            sb.AppendLine(FormattableString.Invariant($"# k0 {k0:r} kvac {kvac:r} u0 {u0:r} voltage {voltage:r}"));
            for (int l = -lMax; l <= lMax; l++)
            {
                var c = new PointD(l * b3.X, l * b3.Y);
                double reach = gMax + Math.Sqrt(c.Length2);
                int n1Max = (int)Math.Ceiling(reach * f1) + 1, n2Max = (int)Math.Ceiling(reach * f2) + 1;
                for (int n1 = -n1Max; n1 <= n1Max; n1++)
                    for (int n2 = -n2Max; n2 <= n2Max; n2++)
                    {
                        var hkl = (n1 * h1.H + n2 * h2.H + l * h3.H, n1 * h1.K + n2 * h2.K + l * h3.K, n1 * h1.L + n2 * h2.L + l * h3.L);
                        var vec = mat * hkl;
                        if (vec.X * vec.X + vec.Y * vec.Y > gMax * gMax) continue;
                        var u = w.getU(voltage, new Beam(hkl, vec));
                        // sb.AppendLine(FormattableString.Invariant($"{hkl.Item1} {hkl.Item2} {hkl.Item3} {vec.X:r} {vec.Y:r} {vec.Z:r} {u.Real.Real:r} {u.Real.Imaginary:r} {u.Imag.Real:r} {u.Imag.Imaginary:r}")); // 261219Cl 変更前
                        sb.Append(FormattableString.Invariant($"{hkl.Item1} {hkl.Item2} {hkl.Item3} {vec.X:r} {vec.Y:r} {vec.Z:r} {u.Real.Real:r} {u.Real.Imaginary:r} {u.Imag.Real:r} {u.Imag.Imaginary:r}"));
                        if (tds) // 261219Cl 追加: 検出器ごとの局所の核 U'_D (Re Im)
                            foreach (var (din, dout) in detectors)
                            {
                                var ud = w.getU(voltage, new Beam(hkl, vec), null, din, dout).Imag;
                                sb.Append(FormattableString.Invariant($" {ud.Real:r} {ud.Imaginary:r}"));
                            }
                        sb.AppendLine();
                    }
            }
            System.IO.File.WriteAllText(parts[0], sb.ToString());
        }

        // 像の合成 (StemDoWorkCore と同じ: r = (res (x − cX), −res (y − cY)) + shift、Re Σ_q I_q e^{2πi q·r} / N₀、光源のぼかし)
        var qKeys = global.Keys.OrderBy(q => q.DI).ThenBy(q => q.DJ).ToArray();
        var qVec = qKeys.Select(q => new PointD(q.DI * e1.X + q.DJ * e2.X, q.DI * e1.Y + q.DJ * e2.Y)).ToArray();
        var qVal = qKeys.Select(q => global[q]).ToArray();
        int width = imageSize.Width, height = imageSize.Height;
        double cX = width / 2.0, cY = height / 2.0;
        var shift = (w.Crystal.RotationMatrix * (w.Crystal.A_Axis! + w.Crystal.B_Axis! + w.Crystal.C_Axis!) / 2).ToPointD;
        var image = Enumerable.Range(0, cLen).Select(_ => thicknesses.Select(_ => defocusses.Select(_ => new double[width * height]).ToArray()).ToArray()).ToArray(); // [k][t][d]
        double maxIm = 0, maxRe = 0; var imLock = new object();
        Parallel.For(0, height, new ParallelOptions { MaxDegreeOfParallelism = thread }, y =>
        {
            var acc = new Complex[kdLen];
            double lIm = 0, lRe = 0;
            for (int x = 0; x < width; x++)
            {
                var rVec = new PointD(resolution * (x - cX), -resolution * (y - cY)) + shift;
                Array.Clear(acc);
                for (int q = 0; q < qKeys.Length; q++)
                {
                    var e = Exp(qVec[q] * rVec * TwoPiI);
                    for (int i = 0; i < kdLen; i++) acc[i] += qVal[q][i] * e;
                }
                for (int k = 0; k < cLen; k++)
                    for (int t = 0; t < tLen; t++)
                        for (int d = 0; d < dLen; d++)
                        {
                            var v = acc[(k * tLen + t) * dLen + d] / incidentCount;
                            image[k][t][d][x + y * width] = v.Real;
                            lIm = Math.Max(lIm, Math.Abs(v.Imaginary)); lRe = Math.Max(lRe, Math.Abs(v.Real));
                        }
            }
            lock (imLock) { maxIm = Math.Max(maxIm, lIm); maxRe = Math.Max(maxRe, lRe); }
        });
        if (sourceSize > 0)
            for (int k = 0; k < cLen; k++)
                for (int t = 0; t < tLen; t++)
                    for (int d = 0; d < dLen; d++)
                        ImageProcess.GaussianBlurFast(ref image[k][t][d], width, sourceSize / resolution / 2, thread);
        swTotal.Stop();

        double blockMean = (double)blockSum / evdCount, evdSec = (double)evdTicks / Stopwatch.Frequency;
        var detail = FormattableString.Invariant($"coset S-matrix ({(holzLayers > 0 ? $"HOLZ |l| <= {holzLayers} (L), couplings |dl| <= {(lpot >= 2 * holzLayers ? "all" : lpot.ToString())} (M), p_max_holz {pH:g6}" : "ZOLZ")}, paraxial 2k0{(keepGn2 ? " + gn^2" : "")}, incident {incidentRule}): {grid.Summary()}; ") +
            FormattableString.Invariant($"p_max {pMax:g6} nm^-1, {cosets.Length} {(merged ? "3D" : "ZOLZ")} cosets ({evdCount} EVD), labels {blockMin}-{blockMax} (mean {blockMean:f1}), exit p {pMin}-{pMaxCount}, members {membersMin}-{membersMax}, ") +
            FormattableString.Invariant($"{incidentCount} incident, {kLen} detector(s), {qKeys.Length} q, max |A^H A - I| {maxFlux:e2} (diagonal {maxFluxDiag:e2}, same part {maxFluxSame:e2}), max |Im|/|Re| {(maxRe > 0 ? maxIm / maxRe : 0):e2}, EVD {evdSec:f2} s (summed over threads), total {swTotal.Elapsed.TotalSeconds:f2} s") +
            (tds ? FormattableString.Invariant($"; TDS: {(exactKernel ? "exact-momentum" : "local")} kernel |d| <= {wM}, |f| <= {Math.Min(tdsMaxFrequency, 2 * holzLayers + wM)}, {(double)tdsTicks / Stopwatch.Frequency:f2} s (summed over threads), states kept {(allStates > 0 ? 100.0 * keptStates / allStates : 0):f1} % (threshold {tdsPrune:e0}){(balance ? $", max |T^H T + B - I| {maxExtended:e2}, max |A^H A + B - I| {maxBalance:e2}" : "")}") : ""); // 261219Cl 追加
        return new StemCosetResearchResult(image[0], incidentCount, cosets.Length, blockMin, blockMax, blockMean, membersMin, membersMax, qKeys.Length,
            maxFlux, maxRe > 0 ? maxIm / maxRe : 0, evdSec, swTotal.Elapsed.TotalSeconds, detail, image[..kLen],
            tds ? image[kLen..] : null, balance ? maxBalance : double.NaN, balance ? maxExtended : double.NaN, (double)tdsTicks / Stopwatch.Frequency);

        // C (m × n) = op(A) (m × k) · B (k × n)、列優先。native の積が無ければ素直な 3 重の和
        static void Gemm(NativeWrapper.GemmOperation opA, int m, int n, int k, Complex[] a, Complex[] b, Complex[] c)
        {
            if (NativeWrapper.TryGemm64(opA, NativeWrapper.GemmOperation.Normal, m, n, k, Complex.One, a, opA == NativeWrapper.GemmOperation.Normal ? m : k, b, k, Complex.Zero, c, m, out var st))
            {
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"GEMM failed ({st}).");
                return;
            }
            for (int col = 0; col < n; col++)
                for (int row = 0; row < m; row++)
                {
                    var s = Complex.Zero;
                    for (int i = 0; i < k; i++)
                        s += (opA == NativeWrapper.GemmOperation.Normal ? a[i * m + row] : Conjugate(a[row * k + i])) * b[col * k + i];
                    c[col * m + row] = s;
                }
        }
    }
}
