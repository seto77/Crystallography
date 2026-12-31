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
/// 剰余類ごとにまとめて求める。
/// <para>解き方は 2 つあり、値は同じ (弾性 1e-8、TDS 1e-5 以内。試験 Propagation_MatchesTheEigenDecomposition)。製品は FFT の伝播 (BetheMethod.StemCosetPropagate.cs・StemCosetFft.cs): 行列を作らず、
/// H·ψ を層ごとの 2 次元 FFT の畳み込みで掛け、exp(2πiHt)ψ₀ を Chebyshev 展開で求め、TDS は深さの Gauss–Legendre の求積で足す。
/// 検証用は下に書く固有分解と解析的な深さの積分で、研究の入口だけが使う (RECIPRO_STEM_COSET_PROP=evd か、FFT の伝播の前提に合わない指定のとき) (261219Cl 追加) (261230Cl 訂正)</para>
/// <para>従来の経路は入射方向 K ごとに、K のまわりの g の円で打ち切った基底を解き、K+q の振幅を正方の格子から補間していた。
/// そのため K と K+q で出射の横の波数 p = K⊥ + g⊥ の集合がずれ (打ち切りの不整合)、Σ_g T_g(K) T*_{g−q}(K+q) が δ にならず、
/// 静止格子の全角度の検出器でも像が 1 からずれた (ルチル [001] で −52 %)。</para>
/// <para>ここでは剰余類 κ ごとに基底を固定のラベルの集合にし、共通の分母 2k₀ の近軸の行列 H を剰余類の入射方向すべてで共有する。
/// ラベルは 3 次元の逆格子ベクトル g = n₁h₁ + n₂h₂ + l·h₃ (κ からの相対。h₁・h₂ は ZOLZ、h₃ は最初の許される層) で、
/// 出射の横の波数は p = κ + g⊥、対角は Q/P = √(k₀² − |p|²) − k₀ − g_n (近軸なら −|p|²/(2k₀) − g_n。g_n = 面の法線 · g、κ の定数は落とす。層 l に一次なので、層を一斉にずらしても
/// Floquet として等価。旧い −g_n²/(2k₀) はこれを崩していた、codex2 a14)。
/// 剰余類の入射方向 K_a はどれも p の集合の要素で、出射は T = e^{2πiHt} B_in (固有分解では C e^{2πiΓt} C⁻¹ B_in)。同じ p の層は出口で位相 e^{2πi g_n t} をつけて
/// コヒーレントに足し (A_pa = Σ_l T_(p,l),a e^{2πi g_n t})、対の和 Σ_p D(p) A_pa A*_pb を従来と同じ q の表 (q = K_b − K_a) へ
/// レンズの因子つきで足し、従来と同じ合成 (Re Σ_q I_q e^{2πiq·r} / N₀、光源のぼかし) で像にする。</para>
/// <para>剰余類: HOLZ の層を入れて格子が整列していれば (<see cref="StemDirectionGrid.HolzAligned"/>) 3 次元の格子の投影を法とし、
/// そうでなければ ZOLZ の投影を法とする (このときは HOLZ の投影の差の q の項が無い)。入射方向が HOLZ の投影の位置にあると、
/// 入射のラベルの層は一意に決まらない (Si [001] で l = ±1)。研究の切り替え split は |l| が最小の層に振幅を等分する (層を全部入れれば選び方に依らない)。
/// 打ち切った層では入射によって層が片側に寄るので、own (製品の規則) は 3 次元の剰余類を ZOLZ の剰余類へ分けて解き、
/// 各入射を自分の層 0 に置く (出口の p は 3 次元の剰余類の中で共通なので、HOLZ の投影の差の q の項も残る)。</para>
/// <para>層 |l| ≤ L で打ち切るときは、層の間の結合も |Δl| ≤ L に限る (研究の切り替え RECIPRO_STEM_COSET_LPOT)。こうすると、z 方向のポテンシャルを
/// |l| ≤ L で打ち切った直接の伝播と一致し、L ですぐ収束する。全部入れると層 ±L の間の |Δl| = 2L だけが入り、HOLZ の効果が過大になる
/// (Si [001]・熱振動ありの K = 0 の 000 で、HOLZ の効果が約 25 % 過大)。行列の (行 g, 列 h) は U_{h−g} (F(G) = Σ f e^{+2πi G·r} の約束)。</para>
/// <para>ZOLZ だけ (holzLayers = 0) で吸収が無ければ T は等長で、全角度の検出器の像は丸めの範囲で 1 になる。
/// HOLZ を入れたときのラベルの空間の等長は検出される流束を保証しないので、出口の p についての max |A^H A − I| を診断に出す。</para>
/// <para>TDS (261219Cl 追加、codex2 a14 §5・a15 §5): 検出器の局所の核 W(r, z) = (2π/k₀) U'_D を深さで積分する。B_ab = ∫₀^t A_a(z)† W(z) A_b(z) dz を、
/// 層の差と核の層を合わせた周波数 f = l' − l + d ごとに積分する (FFT の伝播では求積、固有分解では固有値から解析的に)。W の層は弾性と同じ |d| ≤ M、f は打ち切らない。
/// 剰余類の部分をまたぐ対は f ≠ 0 だけなので、胞の厚さ程度で振動して積もらない。検査は拡張したラベルの空間の T†T + B = I (丸めの範囲) と、
/// 出口の p に足し戻した A†A + B = I (有限の層の分だけ残る)。</para>
/// <para>晶帯軸の対称で移り合う剰余類は、代表だけを解いて写す (<see cref="StemCosetSymmetry"/>。値は丸めの範囲で同じ)。</para>
/// <para>範囲: 吸収は局所の形、熱振動は等方または異方性 (261222Cl: 席ごとの変位テンソル。核は <see cref="StemExactKernel"/>、伝播の吸収は <see cref="TensorAbsorption"/>)、入射の面は z に垂直。製品の経路 (RunSTEM) は BetheMethod.StemCosetRun.cs。</para></summary>
public partial class BetheMethod
{
    /// <summary>261219Cl 追加: 剰余類の散乱行列による STEM の結果 (旧名 StemCosetResearchResult)</summary>
    /// <param name="ImageEla">弾性の像 [厚さ][焦点][画素] (入射電子 1 個あたり。検出器の並びの最初)</param>
    /// <param name="ImageElaByDetector">検出器ごとの弾性の像 [検出器][厚さ][焦点][画素] (261219Cl 追加)</param>
    /// <param name="ImageTdsByDetector">検出器ごとの TDS の像 (261219Cl 追加。tds = false なら null)</param>
    /// <param name="MaxBalanceError">全角度の核の収支 max |A†A + B − I| (出口の p。RECIPRO_STEM_COSET_BALANCE=1 のときだけ。261219Cl 追加)</param>
    /// <param name="MaxExtendedBalanceError">拡張したラベルの空間の収支 max |T†T + B₀ − I| (同上)</param>
    /// <param name="MaxFluxError">出口の p についての max |Σ_p A*_pa A_pb − δ_ab| (剰余類・厚さの最大)</param>
    /// <param name="IncidentWeight">像を割った数 = 入射の方向の重みの和 (261222Cl 追加)</param>
    /// <param name="ExitRatio">出口の横の波数の数の、メモリの見積もりに使った数に対する比 (組の最大。261219Cl 追加)</param>
    public sealed record StemCosetResult(double[][][] ImageEla, int IncidentCount, int CosetCount, int BlockMin, int BlockMax, double BlockMean,
        int MembersMin, int MembersMax, int QCount, double MaxFluxError, double MaxImaginaryRatio, double EvdSeconds, double TotalSeconds, string Detail,
        double[][][][] ImageElaByDetector, double[][][][]? ImageTdsByDetector = null, double MaxBalanceError = double.NaN, double MaxExtendedBalanceError = double.NaN, double TdsSeconds = 0,
        int EigenCount = 0, double StatesKept = 1, int SolvedCosets = 0, int SymmetryOrder = 1, double ExitRatio = 0,
        double MaxFluxDiagonal = 0, double MaxFluxExcess = 0, int GroupsAtOnce = 1,
        double[][][][]? ImageIonByChannel = null, double[][][]? IonMean = null, double[]? IonHermitian = null, double[]? IonQ0Imag = null, double[][][]? IonScale = null, double IncidentWeight = 0,
        bool TensorAbsorption = false, int DisplacementTensors = 0); // 261222Cl 追加: 伝播の吸収に変位テンソルを使ったか、検出器の核で区別した変位テンソルの数 (異方性の原子が無い、または局所の核で反射の方向の B を使ったなら 0)
    // 261220Cl 追加: 電離のチャネルごとの像・q = 0 の成分 (単位胞の平均の電離の数)・I(−q) = I(q)* の残差・q = 0 の虚部 (どちらもチャネルの最大の係数との比) // GroupsAtOnce = 同時に計算した組の数の上限 (261220Cl) // 261220Cl 追加: 入射 1 つの出口の全強度の、1 からのずれの最大と、1 を超えた分の最大 // 261219Cl 追加: 行列の数 (伝播・固有分解の単位)、TDS の和に入れた状態の割合 (固有分解のときだけ 1 未満)、解いた剰余類の数 (残りは対称で写した)、使った対称の操作の数 (恒等を含む)

    /// <summary>261219Cl 追加: 剰余類を減らす晶帯軸の対称の操作 1 つ。実験室の z を保つ回転・鏡映 S と並進 w で、ポテンシャルが U_{SG} = U_G e^{2πi SG·w} と移るもの</summary>
    /// <param name="A">S b₁ = A b₁ + C b₂、S b₂ = B b₁ + D b₂ (整数)</param>
    /// <param name="Shift">w の面内の成分 (nm、実験室)</param>
    /// <param name="Theta">g₃·w_z (g₃ = 層の間隔)。層 l の出口の位相は e^{2πi l θ}、TDS の周波数 f の項は e^{2πi f θ} だけ変わる</param>
    private readonly record struct StemCosetOperation(int A, int B, int C, int D, PointD Shift, double Theta);

    /// <summary>261219Cl 追加: 剰余類を減らすのに使える晶帯軸の対称の操作を求める (恒等は入れない)。
    /// <para>ZOLZ の基底 (b₁, b₂) の長さと角を保つ整数の行列を候補にし、HOLZ の基底 h₃ も格子に移るものを残し、並進 w を U の比から 1/48 の刻みで探して、
    /// 計算に使う U と U' の全部 (|G⊥| ≤ <paramref name="gMax"/>、層の差 ≤ <paramref name="layers"/>) で照合する。照合に通った操作だけを返すので、見落としは時間が延びるだけで値は変わらない。</para>
    /// <para>剰余類 κ の散乱行列 T が分かれば、Sκ のものは対角の位相の相似変換 T_{Sg,Sa} = T_{g,a} e^{−2πi(Sg−Sa)·w} で得られる (行列の (行 g, 列 h) が U_{h−g} で、対角は S で不変)。
    /// 出口で同じ p の層を足すときの位相と、TDS の f ≠ 0 の項に w_z の分だけが残り、あとは対 (a, b) の共通の位相 e^{2πi(K_b−K_a)·S⁻¹w} になる。
    /// 並進が z の成分を持つ操作 (らせん・映進) は、入射の層が 1 つに決まる own の規則のときだけ使える</para></summary>
    // private static List<StemCosetOperation> StemCosetSymmetry(BetheMethod w, StemDirectionGrid grid, Matrix3D mat, double voltage, int layers, double gMax, bool own, int thread, // 261222Cl 変更前
    private static List<StemCosetOperation> StemCosetSymmetry(Func<(int H, int K, int L), (Complex Real, Complex Imag)> potential, StemDirectionGrid grid, Matrix3D mat, int layers, double gMax, bool own, int thread, // 261222Cl 変更: 伝播に使うポテンシャルそのものを照合する
        Func<(int H, int K, int L), Complex>[]? extra = null, int extraLayers = 0, Func<bool>? stop = null) // extra は U と同じ正の原子位相で渡す。 261220Cl 追加: 一緒に照合する係数 (元素別の電離。弾性だけで偶然成り立つ対称を使わないため)。計算に使う層の差 (≤ extraLayers) だけを見る
    {
        int elasticLayers = layers; if (extra is { Length: > 0 }) layers = Math.Max(layers, extraLayers); // 261220Cl 追加 (codex2 a50 ③): U は elasticLayers まで、extra は extraLayers まで。表の外側は 0 のままで、どの操作でも一致する
        var ops = new List<StemCosetOperation>();
        var (h1, h2, h3) = (grid.H1, grid.H2, grid.H3);
        var b1 = (mat * h1).ToPointD; var b2 = (mat * h2).ToPointD; var b3 = (mat * h3).ToPointD;
        double g11 = b1 * b1, g22 = b2 * b2, g12 = b1 * b2, det = b1.X * b2.Y - b1.Y * b2.X, tol = 1e-9 * (g11 + g22);
        double f1 = Math.Sqrt(g22) / Math.Abs(det), f2 = Math.Sqrt(g11) / Math.Abs(det); var (c1, c2) = grid.C;
        double z1 = (mat * h1).Z, z2 = (mat * h2).Z, zTol = 1e-9 * Math.Sqrt(g11 + g22);
        // 照合する U の表 (n1, n2, 層の差)
        int N1 = (int)Math.Ceiling(gMax * f1 + layers) + 1, N2 = (int)Math.Ceiling(gMax * f2 + layers) + 1, S1 = 2 * N1 + 1, S2 = 2 * N2 + 1;
        var re = new Complex[S1 * S2 * (2 * layers + 1)]; var im = new Complex[re.Length]; var has = new bool[re.Length]; var ext = (extra ?? []).Select(_ => new Complex[re.Length]).ToArray(); // 261220Cl 追加: ext
        int At(int n1, int n2, int d) => ((d + layers) * S2 + n2 + N2) * S1 + n1 + N1;
        Parallel.For(0, (2 * layers + 1) * S2, new ParallelOptions { MaxDegreeOfParallelism = thread }, line =>
        {
            if (stop?.Invoke() == true) return; // 261220Cl 追加 (下で空の一覧を返す)
            int d = line / S2 - layers, n2 = line % S2 - N2;
            for (int n1 = -N1; n1 <= N1; n1++)
            {
                double gx = n1 * b1.X + n2 * b2.X + d * b3.X, gy = n1 * b1.Y + n2 * b2.Y + d * b3.Y;
                if (gx * gx + gy * gy > gMax * gMax * (1 + 1e-9)) continue;
                var hkl = (n1 * h1.H + n2 * h2.H + d * h3.H, n1 * h1.K + n2 * h2.K + d * h3.K, n1 * h1.L + n2 * h2.L + d * h3.L);
                int ix = At(n1, n2, d); has[ix] = true;
                // if (Math.Abs(d) <= elasticLayers) { var u = w.getU(voltage, new Beam(hkl, mat * hkl)); (re[ix], im[ix]) = (u.Real, u.Imag); } // 261222Cl 変更前
                if (Math.Abs(d) <= elasticLayers) (re[ix], im[ix]) = potential(hkl);
                if (Math.Abs(d) <= extraLayers) for (int x = 0; x < ext.Length; x++) ext[x][ix] = extra![x](hkl); // 261220Cl 追加
            }
        });
        if (stop?.Invoke() == true) return ops; // 261220Cl 追加: 途中の表は使わない
        var all = new List<(int N1, int N2, int D)>();
        for (int d = -layers; d <= layers; d++) for (int n2 = -N2; n2 <= N2; n2++) for (int n1 = -N1; n1 <= N1; n1++) if (has[At(n1, n2, d)]) all.Add((n1, n2, d));
        double uMax = all.Max(n => re[At(n.N1, n.N2, n.D)].Magnitude), vMax = all.Max(n => im[At(n.N1, n.N2, n.D)].Magnitude);
        if (!(uMax > 0)) return ops;
        var extMax = ext.Select(x => x.Max(v => v.Magnitude)).ToArray(); // 261220Cl 追加
        var strong = all.Where(n => n != (0, 0, 0) && re[At(n.N1, n.N2, n.D)].Magnitude > 1e-9 * uMax).OrderByDescending(n => re[At(n.N1, n.N2, n.D)].Magnitude).ToArray(); // 261220Cl 変更: 0 の成分は比が決まらないので除く
        (int N1, int N2, int D)[] fit = [.. strong.Take(16), .. strong.Where(n => n.D != 0).Take(8)]; // 並進の z の成分は層の差のある成分でしか決まらない
        const int G = 48;
        var unit = new Complex[G]; for (int q = 0; q < G; q++) unit[q] = Exp(TwoPiI * q / G);
        static int Mod(int a) => ((a % G) + G) % G;

        for (int code = 0; code < 81; code++)
        {
            if (stop?.Invoke() == true) return ops; // 261220Cl 追加 (codex2 a51 A-8)
            int a = code % 3 - 1, b = code / 3 % 3 - 1, c = code / 9 % 3 - 1, dd = code / 27 - 1;
            if ((a, b, c, dd) == (1, 0, 0, 1) || a * dd - b * c is not (1 or -1)) continue;
            // 長さと角 (S b₁ = a b₁ + c b₂、S b₂ = b b₁ + d b₂)
            if (Math.Abs(a * a * g11 + 2 * a * c * g12 + c * c * g22 - g11) > tol || Math.Abs(b * b * g11 + 2 * b * dd * g12 + dd * dd * g22 - g22) > tol
                || Math.Abs(a * b * g11 + (a * dd + b * c) * g12 + c * dd * g22 - g12) > tol) continue;
            if ((b != 0 || c != 0) && grid.M1 != grid.M2) continue; // 入射方向の格子が移らない
            if (Math.Abs(a * z1 + c * z2 - z1) > zTol || Math.Abs(b * z1 + dd * z2 - z2) > zTol) continue; // 261223Cl 追加: 傾き (面の法線に沿う成分) を変える操作は使えない
            double x1 = a * c1 + b * c2 - c1, x2 = c * c1 + dd * c2 - c2; int u1 = (int)Math.Round(x1), u2 = (int)Math.Round(x2);
            if (layers > 0 && Math.Abs(x1 - u1) + Math.Abs(x2 - u2) > 1e-7) continue; // HOLZ の投影が格子に移らない
            (int N1, int N2, int D) Map((int N1, int N2, int D) n) => (a * n.N1 + b * n.N2 + u1 * n.D, c * n.N1 + dd * n.N2 + u2 * n.D, n.D);
            bool ok = true;
            var ratio = new Complex[fit.Length]; var img = new (int N1, int N2, int D)[fit.Length];
            for (int i = 0; i < fit.Length && ok; i++)
            {
                img[i] = Map(fit[i]);
                if (Math.Abs(img[i].N1) > N1 || Math.Abs(img[i].N2) > N2 || !has[At(img[i].N1, img[i].N2, img[i].D)]) { ok = false; break; }
                ratio[i] = re[At(img[i].N1, img[i].N2, img[i].D)] / re[At(fit[i].N1, fit[i].N2, fit[i].D)];
                ok = Math.Abs(ratio[i].Magnitude - 1) < 1e-6;
            }
            if (!ok) continue;
            (int, int, int)? found = null;
            for (int q3 = 0; q3 < (layers > 0 ? G : 1) && found == null; q3++) for (int q2 = 0; q2 < G && found == null; q2++) for (int q1 = 0; q1 < G && found == null; q1++)
                    {
                        bool good = true;
                        for (int i = 0; i < fit.Length && good; i++) good = (ratio[i] - unit[Mod(img[i].N1 * q1 + img[i].N2 * q2 + img[i].D * q3)]).Magnitude < 1e-5;
                        for (int i = 0; i < all.Count && good; i++)
                        {
                            var n = all[i]; var m = Map(n);
                            if (Math.Abs(m.N1) > N1 || Math.Abs(m.N2) > N2 || !has[At(m.N1, m.N2, m.D)]) { good = false; break; }
                            int i0 = At(n.N1, n.N2, n.D), i1 = At(m.N1, m.N2, m.D); var ph = unit[Mod(m.N1 * q1 + m.N2 * q2 + m.D * q3)];
                            good = (re[i1] - re[i0] * ph).Magnitude <= 1e-9 * uMax && (im[i1] - im[i0] * ph).Magnitude <= 1e-9 * Math.Max(vMax, 1e-300);
                            for (int x = 0; x < ext.Length && good; x++) good = (ext[x][i1] - ext[x][i0] * ph).Magnitude <= 1e-9 * Math.Max(extMax[x], 1e-300); // 261220Cl 追加
                        }
                        if (good) found = (q1, q2, q3);
                    }
            if (found is not var (w1, w2, w3)) continue;
            double o1 = (double)w1 / G, o2 = (double)w2 / G, o3 = (double)w3 / G; // w·h₁, w·h₂, w·h₃
            double theta = layers > 0 ? c1 * o1 + c2 * o2 - o3 : 0; theta -= Math.Round(theta); // = g₃ w_z (h₃ の z の成分は −g₃)
            theta = Math.Round(theta, 9) + 0.0; // 261220Cl 変更 (codex2 a46): 同じ並進が丸めの差で別の種類に数えられないようにそろえる。旧: if (Math.Abs(theta) < 1e-9) theta = 0;
            if (theta != 0 && !own) continue;
            ops.Add(new(a, b, c, dd, new PointD((o1 * b2.Y - o2 * b1.Y) / det, (o2 * b1.X - o1 * b2.X) / det), theta));
        }
        return ops;
    }

    /// <summary>261219Cl 追加 (研究): 横の波数 p_i (行) と p_j (列) の間の、検出器の範囲の熱散漫散乱の核 K(i, j) = e^{−m|P_i − P_j|²/4} Σ_κ W f f − Σ_κ W f f e^{−m(x_i + x_j)}
    /// (x = |κ − P|²/4、κ は検出器の節点、原子 1 個あたり、構造の位相と係数は掛けない)。P の進む向きの成分は Ewald 球の上 ± layer/2 (行の側が +、列の側が −)。
    /// 結果は鍵 (散乱因子の表・m) ごとの np × np (<paramref name="emit"/> へ渡す) (261230Cl 訂正)
    /// <para>261222Cl 変更: 異方性の位置は、e^{−m|q|²/4} の代わりに席の変位テンソルの e^{−qᵀBq/4} を、3 つの q (p_i − p_j、κ − P_i、κ − P_j) の全部に使う (χ(q_i − q_j) − χ(q_i)χ(q_j) の形はそのまま)。
    /// 鍵ごとの行列は、まとめて返さずに 1 つずつ <paramref name="emit"/> (鍵の番号、行列、1 行の長さ) へ渡す (行列はその中だけで有効)。異方性の結晶では鍵が元素の数の何倍にもなるので、同時に持つ行列を <see cref="StemKernelBatch"/> 個までにする</para></summary>
    // static unsafe double[][] StemExactKernel(StemNonLocalKernelPlan plan, (int Species, int M)[] keys, List<PointD> p, double[] pb, double layer, Func<bool> stop) // 261222Cl 変更前
    internal static unsafe void StemExactKernel(StemNonLocalKernelPlan plan, (int Species, int M)[] keys, List<PointD> p, double[] pb, double layer, Func<bool> stop, Action<int, double[], int> emit)
    {
        if (p.Count > StemCosetMaxExit) throw new InsufficientMemoryException($"The TDS kernel would be too large ({p.Count} transverse wavevectors)."); // 261219Cl 追加: 配列の大きさ (int) があふれると、下の unsafe の書き込みが範囲を外れる
        int n = p.Count, nP = (n + 3) & ~3; const int KC = 256;
        // var result = keys.Select(_ => new double[n * n]).ToArray(); // 261222Cl 変更前
        for (int si = 0; si < plan.SpeciesList.Length; si++)
        {
            var sp = plan.SpeciesList[si];
            // double[] K1 = new double[nP * nP]; var K2 = sp.M.Select(_ => new double[nP * nP]).ToArray(); // 261222Cl 変更前
            double[] K1 = new double[nP * nP]; var K2 = Enumerable.Range(0, Math.Min(sp.M.Length, StemKernelBatch)).Select(_ => new double[nP * nP]).ToArray();
            double[][] F = [new double[nP * KC], new double[nP * KC]], X = [new double[nP * KC], new double[nP * KC]], E = [new double[nP * KC], new double[nP * KC]];
            int sides = layer == 0 ? 1 : 2;
            for (int m0 = 0; m0 < sp.M.Length; m0 += StemKernelBatch) // 261222Cl 追加: 鍵を小分けにする (以下 1 段深いのと同じ。K1 は最初の回だけ足す)
            {
            int m1 = Math.Min(sp.M.Length, m0 + StemKernelBatch);
            foreach (var x in K2) Array.Clear(x);
            for (int c0 = 0; c0 < sp.NodeCount; c0 += KC)
            {
                if (stop()) return; // 261219Cl 追加 (呼び出し側が stop を見て捨てる)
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
                if (m0 == 0) fixed (double* a = F[0], b = F[sides - 1], c = K1) GemmAccumulateABt(a, kcP, b, kcP, c, nP, nP, nP, kcP); // 261222Cl 変更: 最初の回だけ
                for (int mi = m0; mi < m1; mi++)
                {
                    if (mi > m0 && stop()) return;
                    var tensor = sp.Tensor[mi]; // 261222Cl 追加
                    for (int side = 0; side < sides; side++)
                    {
                        Array.Clear(E[side], 0, nP * kcP);
                        if (tensor == null)
                            for (int i = 0; i < n; i++)
                                for (int q = i * kcP; q < i * kcP + kc; q++) E[side][q] = F[side][q] * Math.Exp(-sp.M[mi] * X[side][q]);
                        else // 261222Cl 追加: 異方性の位置
                            for (int i = 0; i < n; i++)
                            {
                                double px = p[i].X, py = p[i].Y, pz = pb[i] + (side == 0 ? layer : -layer) / 2; int row = i * kcP;
                                for (int q = 0; q < kc; q++) E[side][row + q] = F[side][row + q] * Math.Exp(-Quarter(tensor, sp.Kx[c0 + q] - px, sp.Ky[c0 + q] - py, sp.Kz[c0 + q] - pz));
                            }
                    }
                    fixed (double* a = E[0], b = E[sides - 1], c = K2[mi - m0]) GemmAccumulateABt(a, kcP, b, kcP, c, nP, nP, nP, kcP);
                }
            }
            for (int key = 0; key < keys.Length; key++)
                // 261222Cl 変更: 結果は K2 の場所に作って渡す (旧: result[key][i * n + j] = e^{−m|P_i − P_j|²/4} K1 − K2)
                if (keys[key].Species == si && keys[key].M >= m0 && keys[key].M < m1)
                {
                    var k2 = K2[keys[key].M - m0]; var tensor = sp.Tensor[keys[key].M]; double m = sp.M[keys[key].M];
                    for (int i = 0; i < n; i++)
                    {
                        if ((i & 63) == 0 && stop()) return;
                        for (int j = 0; j < n; j++)
                        {
                            double dx = p[i].X - p[j].X, dy = p[i].Y - p[j].Y, dz = pb[i] - pb[j] + layer;
                            k2[i * nP + j] = Math.Exp(tensor == null ? -m * (dx * dx + dy * dy + dz * dz) / 4 : -Quarter(tensor, dx, dy, dz)) * K1[i * nP + j] - k2[i * nP + j];
                        }
                    }
                    emit(key, k2, nP);
                }
            }
        }
        static double Quarter(double[] b, double x, double y, double z) => (b[0] * x * x + b[1] * y * y + b[2] * z * z + 2 * (b[3] * x * y + b[4] * x * z + b[5] * y * z)) / 4; // qᵀBq/4
    }

    /// <summary>261222Cl 追加 (製品の計算と試験で共通): 逆格子の層の番号が 1 増えたときに、<see cref="StemExactKernel"/> の進む向きの成分に足す量 (nm⁻¹)。電子は実験室の −z へ進むので、層の代表 h₃ の z の成分の符号を変えたもの</summary>
    internal static double StemLayerStep(Matrix3D mat, (int H, int K, int L) h3) => -(mat * h3).Z;

    /// <summary>261222Cl 追加: <see cref="StemExactKernel"/> が同時に持つ、鍵ごとの行列の数の上限 (散乱因子は小分けの回数だけ計算し直す)</summary>
    private const int StemKernelBatch = 8;

    /// <summary>261219Cl 追加: 剰余類の計算の細かい設定。製品の経路 (RunSTEM) は既定の値をそのまま使い、環境変数を見ない。研究の入口 (<see cref="StemCosetElasticResearch"/>) は <see cref="FromEnvironment"/></summary>
    /// <param name="IncidentRule">入射の層の扱い (split / plus / minus = 同点の層へ等分・+ 側・− 側、own = ZOLZ の剰余類へ分けて各入射を層 0 に。codex2 a14・a15 で own に決めた)</param>
    /// <param name="KeepGn2">対角に旧い −g_n²/(2k₀) を残す</param>
    /// <param name="ExactKz">対角を √(k₀² − |p|²) − k₀ (真空の平面波の正確な進み方) にする。false は近軸の −|p|²/(2k₀)。
    /// 200 kV の像の差は 1e-3 以下、60 kV・40 nm では BF 0.8 %・高角の弾性 12 %。結合の分母は、エルミート性と収支のためにどちらも 2k₀ (codex2 a17 §4)</param>
    /// <param name="PotentialLayers">層の差 |Δl| がこれを超える結合を落とす (null = 引数の M)</param>
    /// <param name="ExactKernel">検出器の核を p と p′ の両方に依る形 (Einstein 模型の 1 回の熱散漫散乱) にする。false なら局所の核</param>
    /// <param name="NTheta">その核の θ の求積の点の数</param>
    /// <param name="NPhi">φ の点の数 (負は等しい重みの周期則)</param>
    /// <param name="NormalComponent">核の進む向きの成分 (codex2 a16 §1-6): A = Ewald 球の上 ± d/2、flat = 0 ± d/2 (差が G と一致)、C = Ewald 球の上 (d を入れない)。差は 0.08 % 以下</param>
    /// <param name="Prune">TDS で落とす状態の励起 (振幅) の上限。TDS の像の相対誤差 (画素の L2) は 4 nm 以上で 2e-4 以下、1 nm の Si の 80-250 mrad で 1.2e-3 (Si・Au・SrTiO3 [001])。残る状態は 56〜81 %</param>
    /// <param name="UseSymmetry">晶帯軸の対称で剰余類を減らす (<see cref="StemCosetSymmetry"/>)</param>
    /// <param name="Balance">収支と検出器の行列の固有値の検査をする</param>
    /// <param name="Dump">診断を標準エラーへ書く</param>
    /// <param name="UDump">U_G の表を書き出す先 ("path;gmax;lmax")</param>
    /// <param name="Fft">FFT の伝播で解く (製品)。false は行列の固有分解 (検証用)</param>
    /// <param name="NodeScale">TDS の深さの求積の点の数の倍率 (収束の検査用)</param>
    /// <param name="Segment">1 回の展開で進む深さの上限 (nm)</param>
    /// <param name="Tolerance">Chebyshev 展開の打ち切りの誤差 (振幅)</param>
    /// <param name="Limit">解く組の数の上限 (速さの測定用)</param>
    /// <param name="Budget">同時に計算する組に使ってよいメモリ (バイト)。0 = 見ない</param>
    /// <param name="TensorAbsorption">261222Cl 追加: 異方性の原子があるとき、伝播の吸収に席ごとの変位テンソルの値 (入射は晶帯軸に沿うとみなす) を使う (<see cref="AnisotropicAbsorption"/> と同じ意味)。false は反射の方向の B。検出器の核は、運動量を区別する形ならこの指定によらずテンソル、局所の形ならこの指定に従う</param>
    private sealed record StemCosetSettings(string IncidentRule = "own", bool KeepGn2 = false, bool ExactKz = true, int? PotentialLayers = null, bool ExactKernel = true,
        int NTheta = 20, int NPhi = -36, string NormalComponent = "A", double Prune = 3e-4, bool UseSymmetry = true, bool Balance = false, bool Dump = false, string UDump = "",
        bool Fft = true, double NodeScale = 1, double Segment = 50, double Tolerance = 1e-10, int Limit = int.MaxValue, double Budget = 0, int IonLayers = 0, bool TensorAbsorption = true) // 261222Cl 追加: TensorAbsorption // IonLayers = 電離の核の層の差 |d| の上限 (261220Cl)。0 = 深さ方向に平均した核 (製品)。0 でない値は検証用で、電離の数が負になることがある // NPhi は 4 回・6 回の対称の両方に合う数
    {
        /// <summary>研究の入口の設定: 環境変数 RECIPRO_STEM_COSET_* を読む (核の既定は局所、求積は 60 × 20)</summary>
        internal static StemCosetSettings FromEnvironment()
        {
            static string? V(string name) => Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_" + name) is { Length: > 0 } v ? v : null;
            static int? I(string name) => int.TryParse(V(name), out var n) ? n : null;
            static double? D(string name) => double.TryParse(V(name), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var x) ? x : null;
            return new(V("INCIDENT") ?? "own", V("GN2") == "1", V("KZ") != "paraxial", I("LPOT"), V("TDSKERNEL") == "exact", I("NTHETA") ?? 60, I("NPHI") ?? 20, V("PZ") ?? "A",
                //double.TryParse(V("PRUNE"), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var x) ? x : 3e-4, // 261230Cl 変更前
                D("PRUNE") ?? 3e-4, // 261230Cl 変更
                V("SYMMETRY") != "0", V("BALANCE") == "1", V("DUMP") == "1", V("UDUMP") ?? "",
                V("PROP") != "evd", D("NODES") ?? 1, D("SEGMENT") ?? 50, D("TOL") ?? 1e-10, I("LIMIT") ?? int.MaxValue, IonLayers: I("IONLAYERS") ?? 0, TensorAbsorption: V("ANISO") != "directional");
        }
    }

    /// <summary>261219Cl 追加 (研究、codex2 a13 の案 S): 剰余類ごとの散乱行列で STEM の弾性の像を求める。説明は部分クラスの冒頭。
    /// 261219Cl 変更: 本体は <see cref="StemCosetCore"/> へ。ここは研究の入口で、細かい設定を環境変数から読む</summary>
    /// <param name="grid">入射方向の格子 (この結晶・この回転で作ったもの)</param>
    /// <param name="pMax">ZOLZ のラベルの p の円の半径 (nm⁻¹)。収束の円の半径 sin α / λ 以上</param>
    /// <param name="holzLayers">HOLZ の層を |l| ≤ holzLayers まで入れる (0 = ZOLZ だけ)</param>
    /// <param name="pMaxHolz">HOLZ のラベルの p の円の半径 (nm⁻¹、NaN = pMax)</param>
    /// <param name="detectors">検出器の並び (内・外の角 rad)。null なら (detAngleInner, detAngleOuter) の 1 つ。波の伝播は共通 (261219Cl 追加)</param>
    /// <param name="potentialLayers">261219Cl 追加 (codex2 a15): ポテンシャルの z の Fourier 成分の上限 M (層の間の結合 |Δl| ≤ M)。負なら M = holzLayers (既定)。
    /// 波の層 L = holzLayers とそろえると、z のポテンシャルを |l| ≤ L で打ち切った直接の伝播と一致し、L ですぐ収束する</param>
    /// <param name="tds">261219Cl 追加: TDS の像も求める (検出器の局所の核。熱振動のある原子だけが寄与する)</param>
    /// <param name="tdsMaxFrequency">261219Cl 追加 (研究): TDS の深さの周波数 f = l' − l + d の上限。2 × 層の数 + 核の層の差の上限 (結合を層の数にそろえた TDS なら 3 × 層の数) より小さければ固有分解で解く (FFT の伝播は打ち切らない)。0 なら積もる項だけ (部分をまたぐ対は落ちる) (261230Cl 訂正)</param>
    public StemCosetResult StemCosetElasticResearch(StemDirectionGrid grid, double pMax, double voltage, double cs, double delta,
        Size imageSize, double resolution, double sourceSize, Matrix3D baseRotation, double[] thicknesses, double[] defocusses,
        double convergenceAngle, double detAngleInner, double detAngleOuter, int thread = 0, int holzLayers = 0, double pMaxHolz = double.NaN,
        // (double Inner, double Outer)[]? detectors = null, int potentialLayers = -1) // 261219Cl 変更前
        (double Inner, double Outer)[]? detectors = null, int potentialLayers = -1, bool tds = false, int tdsMaxFrequency = int.MaxValue, IonizationData[]? ions = null) // 261220Cl 追加: ions = 電離のチャネル
        => StemCosetCore(grid, pMax, voltage, cs, delta, imageSize, resolution, sourceSize, baseRotation, thicknesses, defocusses, convergenceAngle, detectors ?? [(detAngleInner, detAngleOuter)],
            thread, holzLayers, pMaxHolz, potentialLayers, tds, tdsMaxFrequency, StemCosetSettings.FromEnvironment(), ions: ions)!;

    /// <summary>261219Cl 追加: 剰余類の計算の本体 (旧 StemCosetElasticResearch の中身)。取り消されたら null</summary>
    /// <param name="workers">同時に計算する剰余類の数の上限 (メモリの見積もりから決める。0 = thread)。FFT の伝播は 1 つの剰余類の中も並列で、全体の並列の本数は thread を超えない</param>
    /// <param name="cancelled">取り消しの問い合わせ (剰余類・伝播の区間・核の周波数の区切りごとに見る)</param>
    /// <param name="progress">進み (0〜1) の通知</param>
    /// <param name="ions">261220Cl 追加: 電離 (STEM-EDX) のチャネル。出口の波から B = ∫A†W A dz を TDS と同じ求積で求める。W_G = (2π/k_vac)·<see cref="ComputeIonizationU"/> (熱振動が無くても 0 でない)。
    /// 電離の分を波から引くことはしない (吸収のモデルは変えない)</param>
    private StemCosetResult? StemCosetCore(StemDirectionGrid grid, double pMax, double voltage, double cs, double delta,
        Size imageSize, double resolution, double sourceSize, Matrix3D baseRotation, double[] thicknesses, double[] defocusses,
        double convergenceAngle, (double Inner, double Outer)[] detectors, int thread, int holzLayers, double pMaxHolz, int potentialLayers, bool tds, int tdsMaxFrequency,
        StemCosetSettings settings, int workers = 0, Func<bool>? cancelled = null, Action<double>? progress = null, IonizationData[]? ions = null)
    {
        ArgumentNullException.ThrowIfNull(grid);
        ions ??= []; // 261220Cl 追加
        int ionLen = ions.Length; bool deep = tds || ionLen > 0; // deep = 深さの積分 (TDS・電離) をする
        if (thread <= 0) thread = Environment.ProcessorCount;
        if (workers <= 0 || workers > thread) workers = thread;
        if (!NativeWrapper.Enabled) throw new InvalidOperationException("The shared-matrix STEM method needs the native library.");
        if ((new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12)
            throw new InvalidOperationException("The shared-matrix STEM method assumes the surface normal (0, 0, -1).");
        bool Stop() => cancelled?.Invoke() == true;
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
        if (pMax < grid.IncidentRadius * (1 - 1e-12)) throw new ArgumentOutOfRangeException(nameof(pMax), "pMax must not be smaller than the in-plane wave number of the outermost incident direction."); // 261222Cl 追加: レンズの重みの格子は、円の少し外の方向も入射に入る
        if (Math.Max(pMax, holzLayers > 0 ? pH : 0) >= kvac) throw new ArgumentOutOfRangeException(nameof(pMax), "pMax must be smaller than the wave number."); // 261219Cl 追加 (codex2 a16): 進む向きの成分 √(k² − p²) が無い
        int kLen = detectors.Length; // 検出器の数 (k)。角は sin θ / λ で比べる (従来と同じ)
        // var inner2 = detectors.Select(x => Math.Pow(Math.Sin(x.Inner) / lambda, 2)).ToArray(); // 261220Cl 変更前 (2 行)
        // var outer2 = detectors.Select(x => Math.Pow(Math.Sin(x.Outer) / lambda, 2)).ToArray();
        var (inner2, outer2) = (detectors.Select(x => StemDetectorEdge(x.Inner, lambda)).ToArray(), detectors.Select(x => StemDetectorEdge(x.Outer, lambda)).ToArray()); // 261220Cl 変更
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
        //PointD KOf(int n) => new(grid.Points[n].I * e1.X + grid.Points[n].J * e2.X, grid.Points[n].I * e1.Y + grid.Points[n].J * e2.Y); // 261230Cl 変更前 (使う 1 か所へ展開)
        static int FloorMod(int a, int m) => ((a % m) + m) % m;
        bool aligned = grid.HolzAligned, merged = holzLayers > 0 && aligned;
        // 層 l の格子の座標での移動 (l·m₁c₁, l·m₂c₂) (整列のときだけ整数)
        int mc1 = aligned ? M1 / grid.C1Rational!.Value.Den * grid.C1Rational.Value.Num : 0, mc2 = aligned ? M2 / grid.C2Rational!.Value.Den * grid.C2Rational.Value.Num : 0;
        int layerPeriod = aligned ? (int)(grid.C1Rational!.Value.Den / IntegerLattice.ExtGcd(grid.C1Rational.Value.Den, grid.C2Rational!.Value.Den).Gcd * grid.C2Rational.Value.Den) : 1;
        // string incidentRule = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_INCIDENT") ?? "split"; // 261219Cl 変更前
        if (thicknesses is not { Length: > 0 } || thicknesses.Any(x => !(x >= 0 && double.IsFinite(x)))) throw new ArgumentException("The thicknesses must be finite and not negative.", nameof(thicknesses)); // 261219Cl 追加 (codex2 a25)
        string incidentRule = settings.IncidentRule; // 261219Cl 変更: 環境変数は StemCosetSettings.FromEnvironment で読む (以下の設定も同じ)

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
        double incidentWeight = cosets.Sum(c => c.Sum(n => grid.Weight[n])); // 261222Cl 追加: 像を割る数 (重みを使わない格子では方向の数と同じ)
        int tLen = thicknesses.Length, dLen = defocusses.Length, tdLen = checked(tLen * dLen), ion1 = tds ? 2 * kLen : kLen, cLen = ion1 + ionLen, kdLen = checked(cLen * tdLen); // 足し込みの添字は (c · tLen + t) · dLen + d。c = 検出器 (弾性)、その後に検出器 (TDS)、最後 (ion1 から) に電離のチャネル (261220Cl) // 261219Cl 変更: TDS の分を足した

        bool dump = settings.Dump; // 研究の診断
        bool keepGn2 = settings.KeepGn2; // 261219Cl 追加 (研究): 対角に旧い −g_n²/(2k₀) を残す
        // 261219Cl 追加 (研究): 層の差 |Δl| がこれを超える結合を落とす (既定は落とさない)。層 |l| ≤ L の Floquet では、結合を |Δl| ≤ L に揃えると
        // 層の数ですぐ収束し、z 方向のポテンシャルを |l| ≤ L で打ち切った直接の伝播へ近づく (揃えないと層 ±L の間の |Δl| = 2L だけが入り、HOLZ の効果が過大)
        // 261220Cl 訂正 (codex2 a31 §1-1): 波の層も |l| ≤ L で打ち切るので、有限の L では直接の伝播と一致しない (旧文は「一致する」)。出口の全強度は入射から少しずれ (吸収なしで 1 + O(L で落とした経路))、
        // TDS の像の負の値もありうる。大きさは MaxFluxDiagonal・MaxFluxExcess と ClampStats で見る
        // 261219Cl 変更 (codex2 a15): 既定は引数の M (負なら L)。研究の切り替えは数 (int.MaxValue 相当の大きな数で全結合)
        //int lpot = settings.PotentialLayers is { } lpotEnv ? lpotEnv : potentialLayers < 0 ? holzLayers : potentialLayers; // 261230Cl 変更前
        int lpot = settings.PotentialLayers ?? (potentialLayers < 0 ? holzLayers : potentialLayers); // 261230Cl 変更
        // 261222Cl 追加: 伝播に使うポテンシャル (弾性の U と吸収の U')。異方性の原子があり TensorAbsorption なら、U' は席ごとの変位テンソルから、入射が晶帯軸に沿うとして 1 度だけ求める。
        // 入射方向別の方法は U' を方向ごとに変えるが、行列を共有するときは 1 組の U' しか使えない (等方の原子の U' は、どちらの方法でも向きに依らない |G| だけの値)
        Dictionary<(int H, int K, int L), Complex>? tensorAbsorption = null; Func<(int H, int K, int L), Complex> tensorOutside = null!; // tensorOutside = 表の外の反射 (研究の書き出しだけ)
        if (settings.TensorAbsorption && w.GetTensorAbsorption(voltage, w.pinnedRunSettings?.Ion ?? _elasticIonModel, w.pinnedRunSettings?.Absorption ?? AbsorptionElasticModel) is { } tensor)
        {
            double reach = 2 * (holzLayers > 0 ? Math.Max(pMax, pH) : pMax); int layers = Math.Min(Math.Max(lpot, 0), 2 * holzLayers); var needed = new List<(int H, int K, int L)>();
            for (int d = -layers; d <= layers; d++)
            {
                double far = reach + Math.Abs(d) * Math.Sqrt(b3.Length2); int m1 = (int)Math.Ceiling(far * f1) + 1, m2 = (int)Math.Ceiling(far * f2) + 1;
                for (int n2 = -m2; n2 <= m2; n2++) for (int n1 = -m1; n1 <= m1; n1++)
                    {
                        double gx = n1 * b1.X + n2 * b2.X + d * b3.X, gy = n1 * b1.Y + n2 * b2.Y + d * b3.Y;
                        if (gx * gx + gy * gy <= reach * reach * (1 + 1e-8)) needed.Add((n1 * h1.H + n2 * h2.H + d * h3.H, n1 * h1.K + n2 * h2.K + d * h3.K, n1 * h1.L + n2 * h2.L + d * h3.L));
                    }
            }
            var axis = baseRotation.Inverse() * new Vector3DBase(0, 0, -1);
            tensorAbsorption = tensor.UPrime(axis, needed, thread, Stop); tensorOutside = hkl => tensor.UPrime(axis, [hkl], 1)[hkl];
            if (Stop()) return null;
        }
        (Complex Real, Complex Imag) Potential((int H, int K, int L) hkl)
        {
            var beam = new Beam(hkl, mat * hkl);
            return tensorAbsorption == null ? w.getU(voltage, beam) // 固定した向きでない (h なし) ときの従来の値
                : (w.GetUCore(voltage, beam, null, double.NaN, double.NaN, 60, 20, cache: true, fixedOrientation: false, elasticOnly: true).Real, tensorAbsorption.TryGetValue(hkl, out var im) ? im : tensorOutside(hkl));
        }
        // 261219Cl 追加: TDS の検出器の局所の核の表。W_G = (2π/k₀)·V'_G (行 i、列 j は G = g_i − g_j、V'_G = conj(U'_G)。従来の fillUq の共役と同じ約束)。
        // 鍵は G = N1 h1 + N2 h2 + d h3 の (N1, N2, d)。検出器の次の 1 つ (balance) は全角度の吸収 U' そのもの (収支の検査用)。その後に電離のチャネルの核 (261230Cl 訂正)
        bool balance = tds && settings.Balance;
        // int wKinds = tds ? kLen + (balance ? 1 : 0) : 0, wM = …; // 261220Cl 変更前
        int ion0 = tds ? kLen + (balance ? 1 : 0) : 0, wKinds = ion0 + ionLen;
        // 261220Cl 変更 (codex2 a49): 電離の核の層の差は TDS と別に決める (wIon、既定 0 = 深さ方向に 1 周期で平均した核)。電離の確率は正の量だが、深さの Fourier 級数を途中 (|d| ≤ 1 など) で切ると
        // 負の所ができて、周期の途中の厚さで電離の数が負になりうる。平均した核なら必ず正で、厚さとともに単調に増える。層を増やした核との差は小さい (StemCosetEdxTests、説明は StemCosetSettings.IonLayers)
        // (codex2 a50: 「必ず正」は正確な核についての話。補間や打ち切りの誤差で生じた負の値は、StemSignalMap.ClampStats に残して知らせる)
        var (wCouple, wIon, wM) = StemCosetKernelLayers(lpot, holzLayers, tds, ionLen, settings.IonLayers); // 261220Cl 変更 (codex2 a50 ①): メモリの見積もり (PlanStemCoset) と同じ式
        // 261219Cl 追加 (codex2 a25): FFT の伝播の TDS は、出口の波が格子に整列している (同じ p の層が足される) ことと、深さの周波数を全部入れることが前提。そうでない研究の指定は固有分解で解く
        if (settings.Fft && deep && (holzLayers > 0 && !aligned || tdsMaxFrequency < 2 * holzLayers + wM)) settings = settings with { Fft = false }; // 261220Cl 変更: 旧 3 * holzLayers。ここへ移した
        int KindLayers(int kind) => kind < ion0 ? wCouple : wIon;
        double pAll = holzLayers > 0 ? Math.Max(pMax, pH) : pMax, gn3 = StemLayerStep(mat, h3); // 261222Cl 変更: 旧 -(mat * h3).Z
        int wN1 = (int)Math.Ceiling(2 * pAll * f1 + wM) + 1, wN2 = (int)Math.Ceiling(2 * pAll * f2 + wM) + 1, wS1 = 2 * wN1 + 1, wS2 = 2 * wN2 + 1;
        var wTable = new Complex[wKinds][];
        bool exactKernel = tds && settings.ExactKernel; // 説明は下 (この表の後)
        // 261222Cl 追加: 局所の核を選んだときの、異方性の結晶の核 (入射方向別の方法と同じ計算器・同じ節点)。等方の結晶と、吸収を反射の方向の B にしたときは null = 従来の値
        StemLocalTensorKernel?[] localTensor = [.. detectors.Select(d => tds && !exactKernel && tensorAbsorption != null ? w.CreateStemLocalTensorKernel(voltage, d.Inner, d.Outer, baseRotation, -48) : null)];
        for (int kind = exactKernel ? kLen : 0; kind < wKinds; kind++) // 261219Cl 変更 (codex2 a16 §8-1): 非局所の核のときは、検出器の局所の表を作らない (収支の検査の分だけ)
        {
            if (Stop()) return null; // 261220Cl 追加 (codex2 a50 ⑥)
            var table = wTable[kind] = new Complex[checked(wS1 * wS2 * (2 * wM + 1))];
            int kd = kind;
            Parallel.For(0, (2 * wM + 1) * wS2, new ParallelOptions { MaxDegreeOfParallelism = thread }, line =>
            {
                int d = line / wS2 - wM, n2 = line % wS2 - wN2;
                if (Math.Abs(d) > KindLayers(kd) || Stop()) return; // 261220Cl 追加
                for (int n1 = -wN1; n1 <= wN1; n1++)
                {
                    double gx = n1 * b1.X + n2 * b2.X + d * b3.X, gy = n1 * b1.Y + n2 * b2.Y + d * b3.Y;
                    if (gx * gx + gy * gy > 4 * pAll * pAll * (1 + 1e-9)) continue;
                    var hkl = (n1 * h1.H + n2 * h2.H + d * h3.H, n1 * h1.K + n2 * h2.K + d * h3.K, n1 * h1.L + n2 * h2.L + d * h3.L);
                    var beam = new Beam(hkl, mat * hkl);
                    if (kd >= ion0) // 261220Cl 追加: 電離の核。ComputeIonizationU は負の位相 e^{−2πiG·r} を直接作っているので、共役は付けない (exactPhase と同じ向き)。係数は入射方向別と同じ 2π/k_vac
                    { table[line * wS1 + n1 + wN1] = 2 * Math.PI / kvac * w.ComputeIonizationU(hkl, mat, ions[kd - ion0], kvac); continue; }
                    // var u = kd == kLen ? w.getU(voltage, beam) : w.getU(voltage, beam, null, detectors[kd].Inner, detectors[kd].Outer); // 261222Cl 変更前
                    // var u = kd == kLen ? Potential(hkl) : w.getU(voltage, beam, null, detectors[kd].Inner, detectors[kd].Outer); // 261222Cl 変更: 収支の検査は伝播と同じ吸収 // 261222Cl 変更前
                    var u = kd == kLen ? Potential(hkl) : localTensor[kd] is { } local ? (Real: Complex.Zero, Imag: local.Imag(hkl, beam.Vec!)) : w.getU(voltage, beam, null, detectors[kd].Inner, detectors[kd].Outer); // 261222Cl 変更: 異方性の結晶の局所の核は、席ごとの変位テンソルで
                    table[line * wS1 + n1 + wN1] = 2 * Math.PI / k0 * Conjugate(u.Imag);
                }
            });
        }
        // 261219Cl 追加 (研究): RECIPRO_STEM_COSET_TDSKERNEL=exact なら、検出器の核を p と p′ の両方に依る形 (Einstein 模型の 1 回の熱散漫散乱。近似なしの非局所) にする。
        // 剰余類の方式では出口の横の波数 p が正確に分かるので、入射方向の平均 (従来の中点の核) も要らない。W(p, p′) の d = 0 は検出器の節点ごとの共分散の和なので半正定値。
        // 層 d ≠ 0 を入れた全体は、|d| ≤ M・f の打ち切りのために厳密には保証されない (codex2 a16 §1-7。収支の検査 (balance) で B の最小固有値も出す)
        string exactPz = settings.NormalComponent; // 研究 (a16 §1-6): 進む向きの成分。A = Ewald 球の上 ± d/2、flat = 0 ± d/2 (差が G と一致)、C = Ewald 球の上 (d を入れない)
        var exactPlans = new StemNonLocalKernelPlan[exactKernel ? kLen : 0]; var exactKeys = new (int Species, int M)[0]; var exactPhase = new Complex[0][];
        if (exactKernel)
        {
            for (int k = 0; k < kLen; k++)
                exactPlans[k] = w.CreateStemNonLocalKernelPlan(voltage, detectors[k].Inner, detectors[k].Outer, settings.NTheta, settings.NPhi, baseRotation)!; // 261222Cl 変更: 異方性も席ごとのテンソルで入れる (旧: ?? throw new InvalidOperationException("The exact TDS kernel needs isotropic displacement parameters."))
            exactKeys = [.. exactPlans[0].Groups.Select(g => (g.Species, g.MIndex)).Distinct()];
            exactPhase = [.. exactKeys.Select(key => // Σ_原子 占有率·e^{−2πi G·r} × 係数 (鍵は wTable と同じ)
            {
                var table = new Complex[wS1 * wS2 * (2 * wM + 1)]; var grps = exactPlans[0].Groups.Where(g => (g.Species, g.MIndex) == key).ToArray();
                for (int d = -wM; d <= wM; d++) for (int n2 = -wN2; n2 <= wN2 && !Stop(); n2++) for (int n1 = -wN1; n1 <= wN1; n1++) // 261219Cl 変更 (codex2 a27): 取り消しを見る (途中の表は使わない)
                        {
                            int h = n1 * h1.H + n2 * h2.H + d * h3.H, kk = n1 * h1.K + n2 * h2.K + d * h3.K, l = n1 * h1.L + n2 * h2.L + d * h3.L;
                            Complex sum = 0;
                            foreach (var g in grps) for (int at = 0; at < g.X.Length; at++) sum += g.Coef * Exp(-TwoPiI * (g.X[at] * h + g.Y[at] * kk + g.Z[at] * l));
                            table[((d + wM) * wS2 + n2 + wN2) * wS1 + n1 + wN1] = 2 * Math.PI / k0 * exactPlans[0].Prefactor * sum;
                        }
                return table;
            })];
        }
        if (Stop()) return null; // 261220Cl 追加 (codex2 a50 ⑥): 途中までの表で先へ進まない
        double maxBalance = 0, maxExtended = 0; long tdsTicks = 0, keptStates = 0, allStates = 0;
        double tdsPrune = settings.Prune; // 261219Cl 追加
        var eigLo = new double[Math.Max(wKinds, 1), tLen]; var eigHi = new double[Math.Max(wKinds, 1), tLen]; // 261219Cl 追加
        for (int k = 0; k < eigLo.GetLength(0); k++) for (int t = 0; t < tLen; t++) (eigLo[k, t], eigHi[k, t]) = (double.PositiveInfinity, double.NegativeInfinity);
        var diagSum = new double[tLen];
        var global = new Dictionary<(int DI, int DJ), Complex[]>();
        var globalLock = new object();
        int blockMin = int.MaxValue, blockMax = 0, membersMin = int.MaxValue, membersMax = 0, pMin = int.MaxValue, pMaxCount = 0; long blockSum = 0;
        long kernelTicks = 0, chebTerms = 0, chebNodes = 0; // 261219Cl 追加 (研究)
        // 261219Cl 追加 (研究): 行列を作らずに FFT で H·ψ を掛ける準備 (実空間のポテンシャル)。並列は、組と、その中の入射の列の束の二重。同時に走る数は全体で thread まで
        var parallel = new ParallelOptions { MaxDegreeOfParallelism = thread, TaskScheduler = settings.Fft ? new ConcurrentExclusiveSchedulerPair(TaskScheduler.Default, thread).ConcurrentScheduler : TaskScheduler.Default };
        double normError = 0;
        var fft = !settings.Fft ? null : new StemCosetFft(pAll * f1, pAll * f2, (b3.X * b2.Y - b3.Y * b2.X) / detB, (b1.X * b3.Y - b1.Y * b3.X) / detB, lpot, holzLayers, (n1, n2, d) =>
        {
            if (n1 == 0 && n2 == 0 && d == 0) return Complex.Zero;
            double gx = -n1 * b1.X - n2 * b2.X + d * b3.X, gy = -n1 * b1.Y - n2 * b2.Y + d * b3.Y;
            if (gx * gx + gy * gy > 4 * pAll * pAll * (1 + 1e-9)) return Complex.Zero;
            var hkl = (-n1 * h1.H - n2 * h2.H + d * h3.H, -n1 * h1.K - n2 * h2.K + d * h3.K, -n1 * h1.L - n2 * h2.L + d * h3.L);
            // var (re, im) = w.getU(voltage, new Beam(hkl, mat * hkl)); return (re + ImaginaryOne * im) / (2 * k0); // 261222Cl 変更前
            var (re, im) = Potential(hkl); return (re + ImaginaryOne * im) / (2 * k0);
        }, parallel);
        double maxFlux = 0, maxFluxDiag = 0, maxFluxSame = 0, maxFluxExcess = 0; // 流束の誤差: 全体・対角 (入射 1 つの物理の流束)・同じ部分の対 // 261220Cl 追加: maxFluxExcess (261230Cl 訂正)
        long evdTicks = 0; int evdCount = 0;

        // 261219Cl 追加: 晶帯軸の対称で剰余類を減らす。代表の剰余類だけを解き、残りは足し込みの行き先 (q → Sq) と位相だけを変える
        // 261222Cl 追加: 異方性の結晶では、変位テンソルの進む向きの成分 (xz・yz・zz) も対称で移ることを確かめる。検出器の核はこれを使うが、層の差の無い U には現れない
        // (投影だけの対称で席を写すと、テンソルが合わないことがある)。進む向きに一定の成分 ζ を足した Q = (G⊥, G∥ + ζ) の減衰 e^{−QᵀBQ/4} を付けた構造因子が、同じ操作で移るかを見る。
        // 照合するのは電離と同じ層まで (ふつうは層の差 0 だけ)。層の差のある成分は、弾性の U の減衰 e^{−GᵀBG/4} の中の xz・yz・zz で照合される
        Complex DisplacementCheck((int H, int K, int L) hkl)
        {
            const double zeta = 5; var g = mat * hkl; double x = g.X, y = g.Y, z = zeta - g.Z; Complex sum = 0; var p = exactKernel ? exactPlans[0] : localTensor[0]!.Plan;
            foreach (var grp in p.Groups)
            {
                double m = p.SpeciesList[grp.Species].M[grp.MIndex]; var b = p.SpeciesList[grp.Species].Tensor[grp.MIndex] ?? [m, m, m, 0, 0, 0];
                double a = grp.Coef * p.SpeciesList[grp.Species].Es.ElasticFactorWithTail(g.Length2 / 400, true, p.Model) * Math.Exp(-(b[0] * x * x + b[1] * y * y + b[2] * z * z + 2 * (b[3] * x * y + b[4] * x * z + b[5] * y * z)) / 4);
                for (int at = 0; at < grp.X.Length; at++) sum += a * Exp(TwoPiI * (grp.X[at] * hkl.H + grp.Y[at] * hkl.K + grp.Z[at] * hkl.L));
            }
            return sum;
        }
        bool tensorKernel = exactKernel ? exactPlans[0].SpeciesList.Any(s => s.Tensor.Any(x => x != null)) : localTensor.Any(x => x != null); // 局所の核でも、席ごとの変位テンソルを使うときは照合する
        // var symmetry = settings.UseSymmetry && pAll > 0 ? StemCosetSymmetry(w, grid, mat, voltage, wCouple, 2 * pAll, incidentRule == "own" || holzLayers == 0, thread, // 261222Cl 変更前
        //     [.. ions.Select(ion => (Func<(int H, int K, int L), Complex>)(hkl => Conjugate(w.ComputeIonizationU(hkl, mat, ion, kvac))))], wIon, Stop) : [];
        var symmetry = settings.UseSymmetry && pAll > 0 ? StemCosetSymmetry(Potential, grid, mat, wCouple, 2 * pAll, incidentRule == "own" || holzLayers == 0, thread,
            [.. ions.Select(ion => (Func<(int H, int K, int L), Complex>)(hkl => Conjugate(w.ComputeIonizationU(hkl, mat, ion, kvac)))), .. tensorKernel ? [DisplacementCheck] : Array.Empty<Func<(int H, int K, int L), Complex>>()], wIon, Stop) : []; // 261220Cl 変更: 電離の係数も照合する (getU は正、電離は負の原子位相なので、共役にして同じ位相で移るようにする。codex2 a49)
        if (Stop()) return null; // 261220Cl 追加
        var cosetOf = new Dictionary<int, int>(); for (int c = 0; c < cosets.Length; c++) foreach (var n in cosets[c]) cosetOf[n] = c;
        var images = new List<StemCosetOperation?>?[cosets.Length]; // 代表の剰余類ごとの、写す操作 (null = 恒等)。代表でなければ null
        var assigned = new bool[cosets.Length];
        for (int c = 0; c < cosets.Length; c++)
        {
            if (assigned[c]) continue;
            assigned[c] = true; var list = images[c] = [null];
            foreach (var op in symmetry)
            {
                int target = -1; bool ok = true;
                foreach (var n in cosets[c]) // 剰余類の全員が、同じ 1 つの剰余類へ移るか
                {
                    var (i, j) = grid.Points[n]; int m = grid.IndexOf(op.A * i + op.B * j, op.C * i + op.D * j);
                    if (m < 0 || !cosetOf.TryGetValue(m, out var tc) || (target >= 0 && tc != target)) { ok = false; break; }
                    target = tc;
                }
                if (!ok || assigned[target] || cosets[target].Length != cosets[c].Length) continue;
                assigned[target] = true; list.Add(op);
            }
        }
        var work = Enumerable.Range(0, cosets.Length).Where(c => images[c] != null).Take(settings.Limit).ToArray(); // 261219Cl 追加 (研究): Limit = 速さの測定で解く組の数の上限 (像は途中までの和になる)
        // 261219Cl 追加 (codex2 a27): 組ごとの出口の p の数の見積もり。組に入射が無い ZOLZ の剰余類にも、層の移動 (l·mc1, l·mc2) で出口の波が現れるので、その分も数える (以前は入射のある剰余類だけで、HOLZ を入れると少なすぎた)
        double exitPerResidue = Math.PI * pAll * pAll / Math.Abs(detB), exitRatio = 0; var exitEstimate = new double[cosets.Length];
        foreach (var c in work) exitEstimate[c] = exitPerResidue * grid.ExitResidues(cosets[c], holzLayers); // 261220Cl 変更: 数え方を StemDirectionGrid へ移し、計画のときと共有
        if (settings.Fft && settings.Budget > 0) // 261219Cl 追加 (codex2 a25): 同時に走らせる組の数を、実際の大きさとメモリの予算から決める (計画のときは、並進の z の成分の種類が分からない)
        {
            int species = exactKernel ? exactKeys.Length : 0; // 261219Cl 変更 (codex2 a27): 核を作る鍵の数 (イオン種も区別する)
            double need = work.Max(c => StemCosetGroupBytes(exitEstimate[c], exitPerResidue * (2 * holzLayers + 1), cosets[c].Length,
                images[c]!.Select(o => o?.Theta ?? 0).Distinct().Count(), tLen, dLen, kLen, species, holzLayers, wM, tds, ionLen));
            // if (need > settings.Budget) throw new InvalidOperationException(FormattableString.Invariant($"Not enough memory for the shared-matrix STEM method ({need / 1e9:f1} GB for one group of directions, {settings.Budget / 1e9:f1} GB available).")); // 261220Cl 変更前
            // workers = (int)Math.Min(thread, Math.Floor(settings.Budget / need)); // 261220Cl 変更前
            // 261220Cl 変更 (codex2 a46 #10): 計画のあとで空きが減ることがあるので、今の空き (これから確保する共有の分を引く) と計画の予算の小さいほうで、同時に計算する組の数を決める。
            // 見積もりの差で計画の予算を超えただけなら、今の空きに入るかぎり 1 組ずつ計算する。入らないときだけ断る
            double labelCount = exitPerResidue * (2 * holzLayers + 1), shared = StemCosetSharedBytes(labelCount, work.Max(c => (double)cosets[c].Length), work.Max(c => exitEstimate[c]), incidentCount, tdLen, imageSize.Width * imageSize.Height, 0, thread, tds, ionLen);
            double room = Math.Max(0, 0.9 * (StemPhysicalMemoryForTest?.Invoke() ?? PhysicalMemory()).free - shared);
            if (need > room) throw new InsufficientMemoryException(FormattableString.Invariant($"Not enough memory for the shared-matrix STEM method ({need / 1e9:f2} GB for one group of directions, {room / 1e9:f2} GB available). Close other programs, or use a smaller calculation."));
            workers = (int)Math.Clamp(Math.Floor(Math.Min(settings.Budget, room) / need), 1, thread);
        }
        double doneWork = 0; // 261219Cl 追加: 進み (入射方向の数の重み。伝播は深さとともに、残りは核と足し込みの後に)
        void Advance(double work) { if (progress == null) return; lock (globalLock) { doneWork += work; progress(Math.Min(1, doneWork / incidentCount)); } }
        // Parallel.ForEach(cosets, new ParallelOptions { MaxDegreeOfParallelism = thread }, members => // 261219Cl 変更前
        // Parallel.ForEach(cosets, new ParallelOptions { MaxDegreeOfParallelism = workers }, members => // 261219Cl 変更前 (対称を使わない)
        Parallel.ForEach(work, new ParallelOptions { MaxDegreeOfParallelism = workers, TaskScheduler = parallel.TaskScheduler }, cosetIndex =>
        {
            if (Stop()) return;
            var members = cosets[cosetIndex]; var image = images[cosetIndex]!;
            var theta = image.Select(o => o?.Theta ?? 0).Distinct().ToArray(); // 並進の z の成分 (先頭は恒等の 0)。値ごとに出口の層の位相と TDS の f の位相を変えて足し直す
            int nz = theta.Length;
            int r = members.Length;
            var (i0, j0) = grid.Points[members[0]];
            var dA = new (int DI, int DJ)[r]; var kA = new PointD[r];
            for (int a = 0; a < r; a++)
            {
                var (i, j) = grid.Points[members[a]];
                dA[a] = (i - i0, j - j0);
                //kA[a] = KOf(members[a]); // 261230Cl 変更前
                kA[a] = new(i * e1.X + j * e2.X, i * e1.Y + j * e2.Y); // 261230Cl 変更
            }
            // 行列の単位 (部分): 入射の扱いが own なら 3 次元の剰余類を ZOLZ の剰余類へ分け、各入射を自分の層 0 に置く
            // (層が入射に対して上下対称になる。行列は分けた数だけ増える)。それ以外は剰余類そのもの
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
                //labels.Sort((x, y) => x.P2 != y.P2 ? x.P2.CompareTo(y.P2) : x.L != y.L ? x.L.CompareTo(y.L) : x.N1 != y.N1 ? x.N1.CompareTo(y.N1) : x.N2.CompareTo(y.N2)); // 261230Cl 変更前
                labels.Sort((x, y) => (x.P2, x.L, x.N1, x.N2).CompareTo((y.P2, y.L, y.N1, y.N2))); // 261230Cl 変更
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
            // 261222Cl 追加: 出口の p が検出器 k に入る割合。レンズの重みを使う格子では、p のセルのうち検出器の環に入る面積の割合 (縁にかからなければ 0 か 1)
            var share = Enumerable.Range(0, kLen).Select(k => pPos.Select((p, n) => grid.LensWeights ? grid.DetectorShare((p.X, p.Y), Math.Sin(detectors[k].Inner) / lambda, Math.Sin(detectors[k].Outer) / lambda) : det[k][n] ? 1.0 : 0).ToArray()).ToArray();
            // var ApAll = new Complex[tLen][]; // 261219Cl 変更前
            var ApAll = new Complex[nz][][]; // 出口の振幅 A_pa (np × r、列優先) を、並進の z の成分と厚さごとに
            for (int z = 0; z < nz; z++) ApAll[z] = thicknesses.Select(_ => new Complex[checked(np * r)]).ToArray();
            int localBlockMin = int.MaxValue, localBlockMax = 0; long localBlockSum = 0, localTicks = 0;
            var parts = new StemCosetPart[subs.Length]; // 261219Cl 追加 (研究): Chebyshev の伝播に渡すもの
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
                    // beams[g] = new Beam(hkl, vec, default, (-p2 - 2 * k0 * gn[g] - (keepGn2 ? gn[g] * gn[g] : 0), 2 * k0)); // 261219Cl 変更前
                    beams[g] = new Beam(hkl, vec, default, ((settings.ExactKz ? -p2 * 2 * k0 / (Math.Sqrt(k0 * k0 - p2) + k0) : -p2) - 2 * k0 * gn[g] - (keepGn2 ? gn[g] * gn[g] : 0), 2 * k0));
                }
                if (Stop()) return;
                if (settings.Fft) // 261219Cl 追加 (研究): 行列を作らない。対角 (Q/P + i U'₀/P) だけを渡す
                {
                    var B0 = new Complex[checked(bLen * rs)]; var u0i = ImaginaryOne * Potential((0, 0, 0)).Imag; // 261222Cl 変更: 旧 w.getU(voltage, new Beam((0, 0, 0), new Vector3DBase(0, 0, 0))).Imag
                    for (int u = 0; u < rs; u++) foreach (var (lab, wgt) in inc[u]) B0[u * bLen + lab] += wgt;
                    parts[s] = new(new([.. labels.Select(l => (l.N1, l.N2, l.L))], [.. beams.Select(b => (b.Q + u0i) / b.P)], holzLayers, fft!.N1, fft.N2), B0, sub, [.. labels.Select(l => l.L)], pIndex);
                    localBlockMin = Math.Min(localBlockMin, bLen); localBlockMax = Math.Max(localBlockMax, bLen); localBlockSum += bLen;
                    continue;
                }
                var H = new Complex[bLen * bLen];
                // w.getEigenMatrix(bLen, beams, ref H); // 261222Cl 変更前
                Complex[]? tensorV = null; // 261222Cl 追加: 異方性の吸収のときは、伝播 (FFT) と同じポテンシャルで行列を組む
                if (tensorAbsorption != null)
                {
                    tensorV = new Complex[bLen * bLen];
                    for (int c = 0; c < bLen; c++)
                        for (int r2 = 0; r2 < bLen; r2++)
                        {
                            if (Math.Abs(labels[c].L - labels[r2].L) > lpot) continue; // 下で落とす結合
                            var (re, im) = Potential((beams[c].H - beams[r2].H, beams[c].K - beams[r2].K, beams[c].L - beams[r2].L));
                            tensorV[c * bLen + r2] = r2 == c ? ImaginaryOne * im : re + ImaginaryOne * im;
                        }
                }
                w.getEigenMatrix(bLen, beams, ref H, tensorV);
                if (lpot < 2 * holzLayers) // 261219Cl 追加: |Δl| > lpot の結合を落とす (H は列優先。層の差は最大 2L なので、lpot ≥ 2L なら何もしない)
                    for (int c = 0; c < bLen; c++)
                        for (int r2 = 0; r2 < bLen; r2++)
                            if (Math.Abs(labels[c].L - labels[r2].L) > lpot) H[c * bLen + r2] = Complex.Zero;
                var sw = Stopwatch.StartNew();
                var vals = new Complex[bLen]; var vecs = new Complex[bLen * bLen]; var inv = new Complex[bLen * bLen];
                var st = NativeWrapper.EigenSolverChecked(bLen, H, vals, vecs);
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"EVD failed ({st}) for the matrix of dimension {bLen} shared by {rs} incident directions.");
                if (Stop()) return;
                st = NativeWrapper.InverseChecked(bLen, vecs, inv);
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"Inverse failed ({st}) for the matrix of dimension {bLen} shared by {rs} incident directions.");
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
                    for (int z = 0; z < nz; z++) // 261219Cl 変更: 並進の z の成分ごと (以下 1 段深くした)
                    {
                    var Ap = ApAll[z][t];
                    for (int g = 0; g < bLen; g++)
                    {
                        // var ph = Exp(TwoPiI * gn[g] * thicknesses[t]); // 261219Cl 変更前
                        var ph = Exp(TwoPiI * (gn[g] * thicknesses[t] + labels[g].L * theta[z]));
                        for (int u = 0; u < rs; u++) Ap[sub[u] * np + pIndex[g]] += T[u * bLen + g] * ph;
                    }
                    }
                }
                if (deep) // 261219Cl 追加: 励起が小さい状態を落として TDS の行列積を減らす (層 ±l を主とする状態は、層 0 への入射ではほとんど励起されない)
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
                Advance(0.6 * rs * image.Count);
                localBlockMin = Math.Min(localBlockMin, bLen); localBlockMax = Math.Max(localBlockMax, bLen); localBlockSum += bLen; localTicks += sw.ElapsedTicks;
            }

            // 261219Cl 追加: TDS。B_ab(t) = Σ_f Σ_ij conj(X1_ia) [(C1† W_f C2)_ij F_ij(t)] X2_jb、F = ∫₀^t exp{2πi[γ2_j − conj(γ1_i) + f g₃]z} dz。
            // W_f の (行 i、列 j) は、横の差 p_i − p_j と層 d = f + l_i − l_j (|d| ≤ M) で決まる核 (波の層 l の位相 e^{2πi l g₃ z} と核の位相 e^{2πi d g₃ z} の積が f)
            // var tdsB = new Complex[wKinds][][]; // 261219Cl 変更前
            var tdsB = new Complex[wKinds][][][]; // [種類][並進の z の成分][厚さ]
            double localBalance = 0, localExtended = 0; long localTdsTicks = 0;
            if (deep) // 261220Cl 変更: 旧 tds
            {
                var swT = Stopwatch.StartNew();
                for (int kind = 0; kind < wKinds; kind++) tdsB[kind] = theta.Select(_ => thicknesses.Select(_ => new Complex[r * r]).ToArray()).ToArray();
                int fMax = settings.Fft ? -1 : Math.Min(tdsMaxFrequency, 2 * holzLayers + wM);
                // 261219Cl 追加 (研究): 近似なしの核。[検出器][鍵][|d|] の np × np (行 i、列 j)。d < 0 は行と列を入れ替えたもの
                var exactK = new double[exactPlans.Length][][][];
                if (exactKernel)
                {
                    // var pb = pPos.Select(q => Math.Sqrt(kvac * kvac - q.Length2) - kvac).ToArray(); // 進む向きの成分 (Ewald 球の上、kvac からの差) // 261222Cl 変更前 (以下、鍵の全部の行列をここで作って exactK に持っていた。
                    // for (int k = 0; k < kLen; k++) … StemExactKernel(…) … exactK[k][q][d] = mats[q];) 今は、固有分解の経路だけが全部を持つ。FFT の経路は下で 1 つずつ足す
                    for (int k = 0; k < kLen && !settings.Fft; k++)
                    {
                        exactK[k] = exactKeys.Select(_ => new double[wM + 1][]).ToArray();
                        for (int d = 0; d <= wM; d++)
                        {
                            ExactKernelAt(k, d, (q, mat1, stride) => { var a = exactK[k][q][d] = new double[np * np]; for (int i = 0; i < np; i++) Array.Copy(mat1, i * stride, a, i * np, np); });
                            if (Stop()) return;
                        }
                    }
                }
                // 261222Cl 追加: 検出器 k・層の差 d ≥ 0 の、鍵ごとの核
                void ExactKernelAt(int k, int d, Action<int, double[], int> emit)
                    => StemExactKernel(exactPlans[k], exactKeys, pPos, exactPz == "flat" ? new double[np] : [.. pPos.Select(q => Math.Sqrt(kvac * kvac - q.Length2) - kvac)], exactPz == "C" ? 0 : d * gn3, Stop, emit); // 進む向きの成分 = Ewald 球の上 (kvac からの差)
                if (settings.Fft) // 261219Cl 追加: W_d(p, p′) を出口の p で作り、深さの求積で積分する
                {
                    var kernel = new StemCosetKernel(np, wM, [.. Enumerable.Range(0, wKinds).Select(KindLayers)]); const int T = StemCosetKernel.Size;
                    for (int kind = 0; kind < wKinds; kind++) for (int d = -KindLayers(kind); d <= KindLayers(kind); d++) for (int ti = 0; ti < kernel.Tiles; ti++) for (int tj = ti; tj < kernel.Tiles; tj++)
                                {
                                    if (tj == ti && Stop()) return;
                                    int ni = kernel.Length(ti), nj = kernel.Length(tj); var m = kernel[kind, d, ti, tj] = new Complex[ni * nj];
                                    if (exactKernel && kind < kLen) continue; // 261222Cl 追加: 近似なしの核は下で、鍵ごとに足す
                                    for (int j = 0; j < nj; j++)
                                        for (int i = 0; i < ni; i++)
                                        {
                                            int pi = ti * T + i, pj = tj * T + j, g1 = pKeys[pi].Item1 - pKeys[pj].Item1 - d * mc1, g2 = pKeys[pi].Item2 - pKeys[pj].Item2 - d * mc2; // p_i − p_j = N1 b1 + N2 b2 + d b3 (格子の座標)
                                            if (aligned) { if (g1 % M1 != 0 || g2 % M2 != 0) continue; g1 /= M1; g2 /= M2; } else if (d != 0) continue;
                                            int ix = ((d + wM) * wS2 + g2 + wN2) * wS1 + g1 + wN1;
                                            m[j * ni + i] = wTable[kind][ix]; // 261222Cl 変更: 近似なしの核は下へ移した
                                        }
                                }
                    // 261222Cl 変更: W_d(i, j) = Σ_鍵 位相(p_i − p_j)·K_d(i, j) を、鍵の行列を 1 つ作るたびに足す (以前は検出器 × 鍵 × 層の差の行列を全部持ってから足した)。−d は行と列を入れ替えたもの
                    if (exactKernel)
                        for (int kind = 0; kind < kLen; kind++) for (int layer = 0; layer <= wM; layer++)
                            {
                                if (layer > KindLayers(kind)) continue;
                                ExactKernelAt(kind, layer, (q, values, stride) =>
                                {
                                    for (int d = -layer; d <= layer; d += Math.Max(1, 2 * layer)) for (int ti = 0; ti < kernel.Tiles; ti++) for (int tj = ti; tj < kernel.Tiles; tj++)
                                            {
                                                if (tj == ti && Stop()) return;
                                                int ni = kernel.Length(ti), nj = kernel.Length(tj); var m = kernel[kind, d, ti, tj];
                                                for (int j = 0; j < nj; j++)
                                                    for (int i = 0; i < ni; i++)
                                                    {
                                                        int pi = ti * T + i, pj = tj * T + j, g1 = pKeys[pi].Item1 - pKeys[pj].Item1 - d * mc1, g2 = pKeys[pi].Item2 - pKeys[pj].Item2 - d * mc2;
                                                        if (aligned) { if (g1 % M1 != 0 || g2 % M2 != 0) continue; g1 /= M1; g2 /= M2; } else if (d != 0) continue;
                                                        m[j * ni + i] += exactPhase[q][((d + wM) * wS2 + g2 + wN2) * wS1 + g1 + wN1] * values[d >= 0 ? pi * stride + pj : pj * stride + pi];
                                                    }
                                            }
                                });
                                if (Stop()) return;
                            }
                    exactK = null!; Interlocked.Add(ref kernelTicks, swT.ElapsedTicks); Advance(0.2 * r * image.Count);
                    Propagate(kernel, 0.7);
                    if (Stop()) return;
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
                                if (Stop()) return;
                                var (f, a1, a2) = fs[fi];
                                for (int j = 0; j < nb2; j++)
                                {
                                    var lj = lab2[j]; int col = j * nb1;
                                    for (int i = 0; i < nb1; i++)
                                    {
                                        var li = lab1[i]; int d = f + li.L - lj.L;
                                        // Wf[col + i] = d < -wM || d > wM ? Complex.Zero : table[((d + wM) * wS2 + li.N2 - lj.N2 + a2 + wN2) * wS1 + li.N1 - lj.N1 + a1 + wN1]; // 261219Cl 変更前
                                        if (Math.Abs(d) > KindLayers(kind)) { Wf[col + i] = Complex.Zero; continue; } // 261220Cl 変更: 旧 wM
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
                                void AddF(int fi, double th = 0) // S += e^{2πi f θ} M_f ∘ F_f(t) // 261219Cl 変更: θ = 対称の操作の並進の z の成分
                                {
                                    double fg = fs[fi].F * gn3; var ef = Exp(TwoPiI * fg * tt); var m = mf[fi]; var cz = th == 0 ? Complex.One : Exp(TwoPiI * fs[fi].F * th);
                                    for (int j = 0; j < ns2; j++)
                                    {
                                        var e2f = ea2[j] * ef; var g2 = vals2[j] + fg; int col = j * ns1;
                                        for (int i = 0; i < ns1; i++)
                                        {
                                            var x = TwoPiI * (g2 - Conjugate(vals1[i])); var y = x * tt;
                                            double my = Math.Abs(y.Real) + Math.Abs(y.Imaginary);
                                            var F = my < 1e-3 ? tt * (1 + y * (0.5 + y * (1.0 / 6 + y * (1.0 / 24 + y / 120)))) : (ea1[i] * e2f - 1) / x;
                                            S[col + i] += th == 0 ? m[col + i] * F : m[col + i] * F * cz;
                                        }
                                    }
                                }
                                if (balance && kind == kLen && s1 == s2) // 収支の検査 A: 拡張したラベルの空間 (f = 0 だけ)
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
                                for (int z = 0; z < nz; z++) // 261219Cl 変更: 並進の z の成分ごと
                                {
                                    if (z > 0 && fs.Count == 1 && fs[0].F == 0) { foreach (var bc in subs[s2]) foreach (var ac in subs[s1]) { tdsB[kind][z][t][bc * r + ac] = tdsB[kind][0][t][bc * r + ac]; tdsB[kind][z][t][ac * r + bc] = tdsB[kind][0][t][ac * r + bc]; } continue; } // f = 0 だけなら同じ
                                    Array.Clear(S);
                                    for (int fi = 0; fi < fs.Count; fi++) AddF(fi, theta[z]);
                                    Gemm(NativeWrapper.GemmOperation.Normal, ns1, rs2, ns2, S, X2, SX);
                                    Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, rs1, rs2, ns1, X1, SX, B12);
                                    var B = tdsB[kind][z][t];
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
                    }
                subEig = null!;
                if (!settings.Fft) localTdsTicks = swT.ElapsedTicks;
            }

            else if (settings.Fft) // 261219Cl 追加: 弾性だけの伝播
            {
                Propagate(null, 0.9);
                if (Stop()) return;
            }
            parts = null!;
            void Propagate(StemCosetKernel? kernel, double share) // 組の中の部分をまとめて伝播する
            {
                var (ps, ts, terms, nodes, error) = StemCosetPropagate(parts, np, r, thicknesses, gn3, theta, ApAll, kernel, tdsB, 2 * holzLayers + wM, 2 * wCouple + Math.Max(wCouple, wM), settings.NodeScale, settings.Segment, settings.Tolerance, Stop, fft!, parallel, f => Advance(share * f * r * image.Count));
                localTicks += (long)(ps * Stopwatch.Frequency); localTdsTicks += (long)(ts * Stopwatch.Frequency);
                lock (globalLock) { chebTerms += terms; chebNodes += nodes; normError = Math.Max(normError, error); }
            }

            // レンズの因子 (対 a, b と焦点 d)。261222Cl 変更: 組の重み (2 つの円の重なりの面積の割合) も掛ける。弾性・TDS・電離のどの対もこの因子を通る
            var lenz = new Complex[checked(r * r * dLen)];
            for (int a = 0; a < r; a++)
                for (int b = 0; b < r; b++)
                {
                    double weight = grid.PairWeight(members[a], members[b]); // 261222Cl 追加
                    for (int d = 0; d < dLen; d++)
                        // lenz[(a * r + b) * dLen + d] = Lenz(kA[a], kA[b], defocusses[d]); // 261222Cl 変更前
                        lenz[(a * r + b) * dLen + d] = weight == 0 ? Complex.Zero : weight * Lenz(kA[a], kA[b], defocusses[d]);
                }
            // var local = new Dictionary<(int, int), Complex[]>(); // 261219Cl 変更前
            var locals = theta.Select(_ => new Dictionary<(int, int), Complex[]>()).ToArray(); // 並進の z の成分ごと
            var DA = new Complex[np * r]; var G = new Complex[r * r]; var U = new Complex[r * r];
            double localFlux = 0, localFluxDiag = 0, localFluxSame = 0, localFluxExcess = 0; var localDiag = new double[tLen];
            var subOf = new int[r];
            for (int s = 0; s < subs.Length; s++) foreach (var a in subs[s]) subOf[a] = s;
            for (int t = 0; t < tLen; t++)
            {
                var Ap = ApAll[0][t];
                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, Ap, U); // 流束の検査
                for (int a = 0; a < r; a++)
                    for (int b = 0; b < r; b++)
                    {
                        double e = (U[b * r + a] - (a == b ? Complex.One : Complex.Zero)).Magnitude;
                        localFlux = Math.Max(localFlux, e);
                        // if (a == b) localFluxDiag = Math.Max(localFluxDiag, e); // 261220Cl 変更前
                        if (a == b) (localFluxDiag, localFluxExcess) = (Math.Max(localFluxDiag, e), Math.Max(localFluxExcess, U[b * r + a].Real - 1));
                        else if (subOf[a] == subOf[b]) localFluxSame = Math.Max(localFluxSame, e);
                    }
                for (int z = 1; z < nz; z++) // 261220Cl 追加 (codex2 a34 A-1): 深さ方向の並進を含む対称操作で写す像は、別に足し合わせた出口の振幅を使う。その全体の強度も調べる
                    for (int a = 0; a < r; a++)
                    {
                        double sum = -1;
                        foreach (var v in ApAll[z][t].AsSpan(a * np, np)) sum += v.Real * v.Real + v.Imaginary * v.Imaginary;
                        (localFluxDiag, localFluxExcess) = (Math.Max(localFluxDiag, Math.Abs(sum)), Math.Max(localFluxExcess, sum));
                    }
                if (balance) // 261219Cl 追加: 収支の検査 B (出口の p へ足し戻した後)
                    for (int a = 0; a < r; a++)
                        for (int b = 0; b < r; b++)
                            localBalance = Math.Max(localBalance, (U[b * r + a] + tdsB[kLen][0][t][b * r + a] - (a == b ? 1 : 0)).Magnitude);
                if (balance) // 261219Cl 追加 (a16 §1-7): 検出器ごとの B の最小・最大の固有値 (半正定値か)
                    for (int k = 0; k < wKinds; k++)
                    {
                        var ev = new MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix(r, r, (Complex[])tdsB[k][0][t].Clone()).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Hermitian).EigenValues;
                        double lo = ev.Min(x => x.Real), hi = ev.Max(x => x.Real);
                        lock (globalLock) { eigLo[k, t] = Math.Min(eigLo[k, t], lo); eigHi[k, t] = Math.Max(eigHi[k, t], hi); }
                    }
                if (dump && tds && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a3 && a3 >= 0) // 261219Cl 追加 (研究の診断): K = 0 の TDS (検出器ごと、balance なら最後に全角度) と弾性の合計
                    Console.Error.WriteLine(FormattableString.Invariant($"[COSET K0 TDS] t {thicknesses[t]:g6}: {string.Join(" ", Enumerable.Range(0, wKinds).Select(k => tdsB[k][0][t][a3 * r + a3].Real.ToString("f6", System.Globalization.CultureInfo.InvariantCulture)))} | elastic total {U[a3 * r + a3].Real:f6}"));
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
                for (int z = 0; z < nz; z++) // 261219Cl 変更: 並進の z の成分ごと
                for (int k = 0; k < kLen; k++)
                {
                    Ap = ApAll[z][t]; var local = locals[z];
                    for (int a = 0; a < r; a++)
                        for (int p = 0; p < np; p++) DA[a * np + p] = share[k][p] is var s && s == 1 ? Ap[a * np + p] : s * Ap[a * np + p]; // 261222Cl 変更: 旧 det[k][p] ? Ap[a * np + p] : Complex.Zero
                    Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, DA, G); // G_ab = Σ_p D(p) A*_pa A_pb
                    if (k == 0)
                        for (int a = 0; a < r; a++) localDiag[t] += grid.Weight[members[a]] * G[a * r + a].Real * image.Count(o => (o?.Theta ?? 0) == theta[z]);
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
                                var vt = Conjugate(tdsB[k][z][t][b * r + a]);
                                for (int d = 0; d < dLen; d++) acc[((kLen + k) * tLen + t) * dLen + d] += vt * lenz[(a * r + b) * dLen + d];
                            }
                        }
                }
                for (int z = 0; z < nz; z++) // 261220Cl 追加: 電離の対も同じ約束 (q の入れ物は上の弾性のループが作ってある)
                    for (int c = 0; c < ionLen; c++)
                        for (int a = 0; a < r; a++)
                        {
                            if (a % 32 == 0 && Stop()) return; // 261220Cl 追加 (codex2 a51 A-8)
                            for (int b = 0; b < r; b++)
                            {
                                var acc = locals[z][(dA[b].DI - dA[a].DI, dA[b].DJ - dA[a].DJ)]; var v = Conjugate(tdsB[ion0 + c][z][t][b * r + a]);
                                for (int d = 0; d < dLen; d++) acc[((ion1 + c) * tLen + t) * dLen + d] += v * lenz[(a * r + b) * dLen + d];
                            }
                        }
            }
            // 261222Cl 追加: 入射の組も出口の p も縁にかかるときの補正。上では (組の重み) × (検出器の割合) の積で足したので、全部の円に入る面積との差を足す
            // (検出器の縁が収束の円の縁に重なる明視野・環状明視野で効く)
            if (grid.LensWeights)
                for (int k = 0; k < kLen; k++)
                {
                    int[] rim = [.. Enumerable.Range(0, np).Where(p => share[k][p] is > 0 and < 1)];
                    if (rim.Length == 0) continue;
                    double inner = Math.Sin(detectors[k].Inner) / lambda, outer = Math.Sin(detectors[k].Outer) / lambda;
                    var sum = new Complex[nz * tLen];
                    for (int a = 0; a < r; a++)
                    {
                        if (Stop()) return;
                        for (int b = a; b < r; b++)
                        {
                            double weight = grid.PairWeight(members[a], members[b]);
                            if (weight is 0 or 1) continue; // 組が縁にかからなければ、積のままで正しい
                            Array.Clear(sum);
                            foreach (int p in rim)
                            {
                                double excess = grid.DetectorWeight(members[a], members[b], (pPos[p].X, pPos[p].Y), inner, outer) - weight * share[k][p];
                                if (excess == 0) continue;
                                for (int z = 0; z < nz; z++) for (int t = 0; t < tLen; t++) { var A = ApAll[z][t]; sum[z * tLen + t] += excess * A[a * np + p] * Conjugate(A[b * np + p]); }
                            }
                            var q = (dA[b].DI - dA[a].DI, dA[b].DJ - dA[a].DJ);
                            for (int d = 0; d < dLen; d++)
                            {
                                var phase = Lenz(kA[a], kA[b], defocusses[d]);
                                for (int z = 0; z < nz; z++)
                                {
                                    var forward = locals[z][q]; var backward = locals[z][(-q.Item1, -q.Item2)]; // q の入れ物は上のループが作ってある
                                    for (int t = 0; t < tLen; t++)
                                    {
                                        var v = sum[z * tLen + t] * phase; int at = (k * tLen + t) * dLen + d;
                                        forward[at] += v; if (a != b) backward[at] += Conjugate(v);
                                    }
                                }
                            }
                        }
                    }
                }
            lock (globalLock)
            {
                // 261219Cl 変更: 写す操作ごとに、行き先 q' = S q と位相 e^{−2πi q'·w} をつけて足す (恒等はそのまま)
                foreach (var op in image)
                {
                    foreach (var (q, acc) in locals[Array.IndexOf(theta, op?.Theta ?? 0)])
                    {
                        var to = q; var ph = Complex.One;
                        if (op is { } o)
                        {
                            to = (o.A * q.Item1 + o.B * q.Item2, o.C * q.Item1 + o.D * q.Item2);
                            ph = Exp(-TwoPiI * ((to.Item1 * e1.X + to.Item2 * e2.X) * o.Shift.X + (to.Item1 * e1.Y + to.Item2 * e2.Y) * o.Shift.Y));
                        }
                        if (!global.TryGetValue(to, out var gacc)) global[to] = gacc = new Complex[kdLen];
                        for (int i = 0; i < kdLen; i++) gacc[i] += op == null ? acc[i] : acc[i] * ph;
                    }
                }
                blockMin = Math.Min(blockMin, localBlockMin); blockMax = Math.Max(blockMax, localBlockMax); blockSum += localBlockSum; evdCount += subs.Length;
                pMin = Math.Min(pMin, np); pMaxCount = Math.Max(pMaxCount, np); exitRatio = Math.Max(exitRatio, np / exitEstimate[cosetIndex]);
                membersMin = Math.Min(membersMin, r); membersMax = Math.Max(membersMax, r);
                maxFlux = Math.Max(maxFlux, localFlux); maxFluxDiag = Math.Max(maxFluxDiag, localFluxDiag); maxFluxSame = Math.Max(maxFluxSame, localFluxSame); maxFluxExcess = Math.Max(maxFluxExcess, localFluxExcess);
                evdTicks += localTicks; tdsTicks += localTdsTicks;
                maxBalance = Math.Max(maxBalance, localBalance); maxExtended = Math.Max(maxExtended, localExtended);
                for (int t = 0; t < tLen; t++) diagSum[t] += localDiag[t];
            }
            Advance((settings.Fft ? 0.1 : 0.4) * r * image.Count);
        });
        if (Stop()) return null;

        if (balance)
            for (int k = 0; k < wKinds; k++)
                Console.Error.WriteLine($"[COSET B EIG] {(k < kLen ? $"detector {detectors[k].Inner * 1e3:f1}-{detectors[k].Outer * 1e3:f1}" : k < ion0 ? "total (local)" : ions[k - ion0].Target.ShortLabel)}: " + string.Join(" | ", thicknesses.Select((tt, t) => FormattableString.Invariant($"t {tt:g5} min {eigLo[k, t]:e2} max {eigHi[k, t]:e2}"))));
        if (dump) // 研究の診断: U_g (nm⁻²) と像の平均 (= Σ_a G_aa / N₀)
        {
            foreach (var hkl in new[] { (2, 2, 0), (4, 0, 0), (4, 2, 0), (4, 4, 0), (6, 2, 0), (8, 0, 0), (16, 0, 0), (32, 0, 0) })
            {
                var u = Potential(hkl); // 261222Cl 変更: 旧 w.getU(voltage, new Beam(hkl, mat * hkl))
                Console.Error.WriteLine(FormattableString.Invariant($"[COSET U] {hkl}: |g| {(mat * hkl).Length:f4} nm^-1, U {u.Real.Real:e6} {u.Real.Imaginary:e6}, U' {u.Imag.Real:e6} {u.Imag.Imaginary:e6}"));
            }
            Console.Error.WriteLine("[COSET MEAN] " + string.Join(" ", diagSum.Select((v, t) => $"t {thicknesses[t]:g6}: {v / incidentWeight:f6}")));
        }
        // 261219Cl 追加 (研究、codex2 a14 §6-4): 同じ U_G で深さ方向に直接伝播する参照 (numpy のマルチスライス) のために、
        // G = n1 h1 + n2 h2 + l h3 (|G⊥| ≤ gmax、|l| ≤ lmax) の U_G を書き出す。"path;gmax;lmax"。行は h k l Gx Gy Gz ReU ImU ReU' ImU'
        if (settings.UDump is { Length: > 0 } uDump)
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
                        var u = Potential(hkl); // 261222Cl 変更: 旧 w.getU(voltage, new Beam(hkl, vec))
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
        var qVal = qKeys.Select(q => global[q]).ToArray();
        // 261220Cl 追加: 電離の q ごとの係数の検査 (像は実数なので I(−q) = I(q)*) と、q = 0 の成分 (像の 1 周期の平均 = 入射電子 1 個あたりの電離の数)。光源の大きさを掛ける前の係数で見る (codex2 a49: 掛けた後では、高い q の誤りが小さく見える)
        // 261220Cl 変更 (codex2 a50 ⑤): q = 0 の虚部は別に見る (入射方向別の方法と同じ分け方)。ionScale = 厚さ・焦点ごとの、係数の大きさの最大 (負の平均の判定の物差し)
        double[] ionHermitian = new double[ionLen], ionQ0Imag = new double[ionLen]; double[][][] ionMean = new double[ionLen][][], ionScale = new double[ionLen][][];
        int ionZero = Array.IndexOf(qKeys, (0, 0)); // 261221Ch 追加
        for (int c = 0; c < ionLen; c++)
        {
            if (Stop()) return null;
            // 261221Ch 変更前
            // int at0 = (ion1 + c) * tdLen; double herm = 0; var planeScale = new double[tdLen];
            // foreach (var v in qVal) for (int i = 0; i < tdLen; i++) planeScale[i] = Math.Max(planeScale[i], v[at0 + i].Magnitude);
            // double scale = planeScale.Max(); ionScale[c] = [.. Enumerable.Range(0, tLen).Select(t => Enumerable.Range(0, dLen).Select(d => planeScale[t * dLen + d] / incidentCount).ToArray())];
            // for (int q = 0; q < qKeys.Length; q++)
            // {
                // if (qKeys[q] == (0, 0)) continue;
                // if (q % 4096 == 0 && Stop()) return null; // 261220Cl 追加 (codex2 a51 A-8)
                // if (!global.TryGetValue((-qKeys[q].DI, -qKeys[q].DJ), out var partner)) throw new InvalidOperationException($"STEM-EDX: the -q partner of ({qKeys[q].DI}, {qKeys[q].DJ}) is missing."); // 対 (a, b) と (b, a) の両方を足すので、起きないはず
                // for (int i = 0; i < tdLen; i++) herm = Math.Max(herm, (qVal[q][at0 + i] - Conjugate(partner[at0 + i])).Magnitude);
            // }
            // var zero = global[(0, 0)]; ionMean[c] = [.. Enumerable.Range(0, tLen).Select(t => Enumerable.Range(0, dLen).Select(d => zero[at0 + t * dLen + d].Real / incidentCount).ToArray())];
            // if (scale > 0) (ionHermitian[c], ionQ0Imag[c]) = (herm / scale, Enumerable.Range(0, tdLen).Max(i => Math.Abs(zero[at0 + i].Imaginary)) / scale);
            int at0 = (ion1 + c) * tdLen;
            var planeScale = new double[tdLen];
            // 261221Ch 追加: この殻に対応する部分をコピーせずに渡す。
            ReadOnlySpan<Complex> Coefficients(int q, bool reverse)
            {
                var key = qKeys[q];
                var row = reverse ? global.GetValueOrDefault((-key.DI, -key.DJ)) : qVal[q];
                return row == null ? default : row.AsSpan(at0, tdLen);
            }
            (ionHermitian[c], ionQ0Imag[c], _) = MeasureStemResidual(qKeys.Length, ionZero, planeScale, Coefficients, ions[c].Target, incidentCount, cancelled);
            if (Stop()) return null;
            var zero = qVal[ionZero];
            ionScale[c] = [.. Enumerable.Range(0, tLen).Select(t => Enumerable.Range(0, dLen).Select(d => planeScale[t * dLen + d] / incidentWeight).ToArray())]; // 261222Cl 変更: 旧 incidentCount (下の行も)
            ionMean[c] = [.. Enumerable.Range(0, tLen).Select(t => Enumerable.Range(0, dLen).Select(d => zero[at0 + t * dLen + d].Real / incidentWeight).ToArray())];
        }
        // 261220Cl 追加 (codex2 a31 §2-5): 光源の大きさは、像の Fourier 係数に Gauss の伝達関数を掛けて入れる。以前は画素にした後の像をぼかしていたので、
        // 半値全幅が画素の 2/3 より小さいと全く効かず、視野の端では外側の像が入らなかった
        if (sourceSize > 0)
            for (int q = 0; q < qKeys.Length; q++)
            {
                double envelope = SourceSizeEnvelope(sourceSize, new PointD(qKeys[q].DI * e1.X + qKeys[q].DJ * e2.X, qKeys[q].DI * e1.Y + qKeys[q].DJ * e2.Y).Length2);
                for (int i = 0; i < kdLen; i++) qVal[q][i] *= envelope;
            }
        int width = imageSize.Width, height = imageSize.Height;
        double cX = width / 2.0, cY = height / 2.0;
        // var shift = (w.Crystal.RotationMatrix * (w.Crystal.A_Axis! + w.Crystal.B_Axis! + w.Crystal.C_Axis!) / 2).ToPointD; // 261231Cl 変更前
        // 261231Cl 変更: 計算に使う引数の方位にそろえる (結晶の今の方位と違うと、像の原点だけがずれた。RunSTEM・ポテンシャルと同じ)
        var shift = (w.BaseRotation! * (w.Crystal.A_Axis! + w.Crystal.B_Axis! + w.Crystal.C_Axis!) / 2).ToPointD;
        var image = Enumerable.Range(0, cLen).Select(_ => thicknesses.Select(_ => defocusses.Select(_ => new double[width * height]).ToArray()).ToArray()).ToArray(); // [k][t][d]
        double maxIm = 0, maxRe = 0; var imLock = new object();
        // 261219Cl 変更: e^{2πi q·r} = e^{2πi i e₁·r} e^{2πi j e₂·r} の 2 つの表から作る (指数関数は画素ごとに表の分だけ)
        int iMin = qKeys.Min(q => q.DI), iLen = qKeys.Max(q => q.DI) - iMin + 1, jMin = qKeys.Min(q => q.DJ), jLen = qKeys.Max(q => q.DJ) - jMin + 1;
        Parallel.For(0, height, new ParallelOptions { MaxDegreeOfParallelism = thread }, y =>
        {
            if (Stop()) return;
            var acc = new Complex[kdLen]; var ph1 = new Complex[iLen]; var ph2 = new Complex[jLen];
            double lIm = 0, lRe = 0;
            for (int x = 0; x < width; x++)
            {
                var rVec = new PointD(resolution * (x - cX), -resolution * (y - cY)) + shift;
                Array.Clear(acc);
                double r1 = e1 * rVec, r2 = e2 * rVec;
                for (int i = 0; i < iLen; i++) ph1[i] = Exp((i + iMin) * r1 * TwoPiI);
                for (int j = 0; j < jLen; j++) ph2[j] = Exp((j + jMin) * r2 * TwoPiI);
                for (int q = 0; q < qKeys.Length; q++)
                {
                    // var e = Exp(qVec[q] * rVec * TwoPiI); // 261219Cl 変更前
                    var e = ph1[qKeys[q].DI - iMin] * ph2[qKeys[q].DJ - jMin];
                    for (int i = 0; i < kdLen; i++) acc[i] += qVal[q][i] * e;
                }
                for (int k = 0; k < cLen; k++)
                    for (int t = 0; t < tLen; t++)
                        for (int d = 0; d < dLen; d++)
                        {
                            var v = acc[(k * tLen + t) * dLen + d] / incidentWeight; // 261222Cl 変更: 旧 incidentCount
                            image[k][t][d][x + y * width] = v.Real;
                            if (k < ion1) (lIm, lRe) = (Math.Max(lIm, Math.Abs(v.Imaginary)), Math.Max(lRe, Math.Abs(v.Real))); // 261220Cl 変更 (codex2 a50 ⑤): 弾性と TDS だけ (電離は上の残差で見る)
                        }
            }
            lock (imLock) { maxIm = Math.Max(maxIm, lIm); maxRe = Math.Max(maxRe, lRe); }
        });
        if (Stop()) return null;
        // if (sourceSize > 0) // 261220Cl 変更前
        //     for (int k = 0; k < cLen; k++)
        //         for (int t = 0; t < tLen; t++)
        //             for (int d = 0; d < dLen; d++)
        //                 ImageProcess.GaussianBlurFast(ref image[k][t][d], width, sourceSize / resolution / 2, thread);
        swTotal.Stop();

        double blockMean = (double)blockSum / evdCount, evdSec = (double)evdTicks / Stopwatch.Frequency;
        var detail = FormattableString.Invariant($"shared matrices ({(holzLayers > 0 ? $"HOLZ |l| <= {holzLayers} (L), couplings |dl| <= {(lpot >= 2 * holzLayers ? "all" : lpot.ToString())} (M), p_max_holz {pH:g6}" : "ZOLZ")}, {(settings.ExactKz ? "exact free propagation" : "paraxial")}, coupling 1/2k0{(keepGn2 ? " + gn^2" : "")}, incident {incidentRule}): {grid.Summary()}; ") +
            FormattableString.Invariant($"p_max {pMax:g6} nm^-1, {cosets.Length} {(merged ? "3D" : "ZOLZ")} groups of incident directions{(symmetry.Count > 0 ? $" ({work.Length} solved, {symmetry.Count + 1} symmetry operations)" : "")}, {evdCount} matrices, dimension {blockMin}-{blockMax} (mean {blockMean:f1}), exit p {pMin}-{pMaxCount}, members {membersMin}-{membersMax}, ") +
            FormattableString.Invariant($"{incidentCount} incident, {kLen} detector(s), {qKeys.Length} q, max |A^H A - I| {maxFlux:e2} ({(tds ? "includes the loss by absorption; " : "")}diagonal {maxFluxDiag:e2}, same part {maxFluxSame:e2}), max |Im|/|Re| {(maxRe > 0 ? maxIm / maxRe : 0):e2}, {(settings.Fft ? "propagation" : "EVD")} {evdSec:f2} s (summed over {(settings.Fft ? "groups" : "threads")}), total {swTotal.Elapsed.TotalSeconds:f2} s") +
            (tds ? FormattableString.Invariant($"; TDS: {(exactKernel ? "exact-momentum" : "local")} kernel |d| <= {wCouple}, |f| <= {(settings.Fft ? 2 * holzLayers + wCouple : Math.Min(tdsMaxFrequency, 2 * holzLayers + wCouple))}, {(double)tdsTicks / Stopwatch.Frequency:f2} s (summed over {(settings.Fft ? "groups" : "threads")}){(settings.Fft ? "" : $", states kept {(allStates > 0 ? 100.0 * keptStates / allStates : 0):f1} % (threshold {tdsPrune:e0})")}{(balance ? $", {(settings.Fft ? "" : $"max |T^H T + B - I| {maxExtended:e2}, ")}max |A^H A + B - I| {maxBalance:e2}" : "")}") : ""); // 261219Cl 追加
        if (ionLen > 0) detail += $"; ionization: {string.Join(", ", ions.Where(x => x.Shape is not CoherentPathShape).Select(x => x.Target.ShortLabel))} (local kernel |d| <= {wIon})"; // 261220Cl 追加
        if (settings.Fft) detail += FormattableString.Invariant($"; propagation by FFT ({fft!.N1} x {fft.N2} x {fft.Layers}, no matrix is stored): {(double)chebTerms / evdCount:f0} products per matrix, max |total intensity - 1| {normError:e1}{(tds ? " (includes absorption)" : "")}{(tds ? $", {(double)chebNodes / work.Length:f0} depth nodes, kernel {(double)kernelTicks / Stopwatch.Frequency:f2} s" : "")}");
        return new StemCosetResult(image[0], incidentCount, cosets.Length, blockMin, blockMax, blockMean, membersMin, membersMax, qKeys.Length,
            maxFlux, maxRe > 0 ? maxIm / maxRe : 0, evdSec, swTotal.Elapsed.TotalSeconds, detail, image[..kLen],
            tds ? image[kLen..ion1] : null, balance ? maxBalance : double.NaN, balance && !settings.Fft ? maxExtended : double.NaN, (double)tdsTicks / Stopwatch.Frequency,
            evdCount, allStates > 0 ? (double)keptStates / allStates : 1, work.Length, symmetry.Count + 1, exitRatio, maxFluxDiag, maxFluxExcess, GroupsAtOnce: workers,
            ImageIonByChannel: ionLen > 0 ? image[ion1..] : null, IonMean: ionLen > 0 ? ionMean : null, IonHermitian: ionHermitian, IonQ0Imag: ionQ0Imag, IonScale: ionScale, IncidentWeight: incidentWeight, // 261220Cl 追加
            TensorAbsorption: tensorAbsorption != null, DisplacementTensors: tensorKernel ? (exactKernel ? exactPlans[0] : localTensor[0]!.Plan).SpeciesList.Sum(s => s.Tensor.Count(x => x != null)) : 0); // 261222Cl 追加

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
