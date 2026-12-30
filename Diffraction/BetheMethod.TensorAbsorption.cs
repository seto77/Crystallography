// 261217Cl 変更: null 許容の注釈
using MathNet.Numerics.Integration;
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using static System.Numerics.Complex;

namespace Crystallography;

/// <summary>261201Cl 追加 (B1): 異方性の原子変位パラメータ (ADP) を持つ原子の、熱散漫散乱 (TDS) による吸収因子の形。
/// 異方性の原子が 1 つも無い結晶は、どちらでも同じ (従来の経路をそのまま使う)</summary>
public enum AnisotropicAbsorptionModel
{
    /// <summary>従来: 反射 g の方向の B を、積分の全部の散乱ベクトルにも使う (g ごとに別のガウス分布を使うことになり、吸収が熱で揺れる投影ポテンシャルの分散の形にならない)</summary>
    DirectionalB,
    // /// <summary>サイトごとの変位テンソルを、積分の全部の散乱ベクトルにそのまま使う (入射の向きで値が変わる)。平行ビーム (SAED・HRTEM) と PED だけで有効</summary> // 261202Cl 変更前
    /// <summary>サイトごとの変位テンソルを、積分の全部の散乱ベクトルにそのまま使う (入射の向きで値が変わる)。平行ビーム (SAED・HRTEM)・PED・CBED (LACBED と Spot ID の動力学の精密化を含む)・STEM の入射方向別の方法で有効 (261202Cl 変更: CBED を足した) (261230Cl 訂正)</summary>
    Tensor
}

public partial class BetheMethod
{
    /// <summary>261201Cl 追加 (B1): 異方性の原子の吸収因子の形 (グローバル設定)。<see cref="AbsorptionElasticModel"/> と同じく static で全結晶共有。
    /// 平行ビーム (<see cref="GetDifractedBeamAmpriltudes"/>・<see cref="GetHRTEMImage"/>) と PED (<see cref="GetPrecessionElectronDiffraction"/>) は計算の開始時に、
    /// CBED (<see cref="RunCBED"/>。LACBED と Spot ID の動力学の精密化を含む) は受理のときに 1 度読む (261202Cl 変更: CBED を足した。CBED は内部入射方向の節点の表 <see cref="CbedAbsorptionNodes"/> から補間)。
    /// 平行ビーム・PED では固有解の使い回しの条件に入る。公開の getU・EBSD・ALCHEMI・菊池は、どちらでも従来の値
    /// (261207Cl・261222Cl 追記: STEM (<see cref="RunSTEM"/>) も受理のときに 1 度読み、プローブの伝播の吸収と、検出器の TDS の局所の核に使う。ただし行列共有の層ごとの計算 (<see cref="StemMultislice"/>) は、この指定によらず席ごとの変位テンソルを使う (261230Cl 訂正))
    /// (261202Cl 変更前の 2 行: 「平行ビームと PED だけが、計算の開始時に 1 度読む。固有解の使い回しの条件に入る。公開の getU・CBED・STEM・EBSD・ALCHEMI・菊池は、どちらでも従来の値」)
    /// <para>既定は Tensor (作者の決定 2026-12-01。保留した 18 条件の採点に全部合格)。従来の値を再現するときは DirectionalB</para></summary>
    // public static AnisotropicAbsorptionModel AnisotropicAbsorption { get; set; } = AnisotropicAbsorptionModel.DirectionalB; // 261201Cl 変更前
    public static AnisotropicAbsorptionModel AnisotropicAbsorption { get; set; } = AnisotropicAbsorptionModel.Tensor; // 261201Cl 変更

    /// <summary>261201Cl 追加 (B1): 散乱因子の角度展開の記憶。結晶の構造 (原子・ADP・占有率・格子) に依らない値だけを持つので、原子の編集・ClearUCache・向きの変更では捨てなくてよい (電圧・吸収の模型が変われば作り直す)</summary>
    private AngularFactors? angularFactors;

    /// <summary>261201Cl 追加 (B1): 今の原子から作った、その 1 回の計算だけで使う吸収の計算器。異方性の原子が無い結晶では null (従来の経路をそのまま使う)</summary>
    private TensorAbsorption? GetTensorAbsorption(double kV, ElasticIonModel ion, AbsorptionElasticModel model)
    {
        if (Crystal.Atoms.All(a => a.Dsf.UseIso || a.Dsf.IsZero || a.Occ == 0)) return null;
        var f = angularFactors;
        if (f == null || f.KV != kV || f.Model != model) angularFactors = f = new AngularFactors(kV, model);
        var t = new TensorAbsorption(Crystal, ion, f);
        return t.HasAnisotropicSite ? t : null;
    }

    /// <summary>261201Cl 追加 (B1): SAED の固有値問題のポテンシャル行列 V (P で割る前、長さは厳密に N²、V[行 + 列 N])。弾性の部分は従来の getU、吸収だけをテンソルの値に替える。
    /// 対角は i U′₀。列 g_列 − 行 g_行 の Δ を使うのは getPotentialMatrix と同じ。各ビームの Uimag も、この計算で使った U′(+g) にする (Spot 詳細・CSV・吸収ポテンシャル像が同じ値を読む)</summary>
    private Complex[] GetTensorPotentialMatrix(Beam[] beams, TensorAbsorption tensor, Vector3DBase axisCrystal)
    {
        int n = beams.Length;
        var deltas = new HashSet<(int H, int K, int L)>();
        foreach (var c in beams) foreach (var r in beams) deltas.Add((c.H - r.H, c.K - r.K, c.L - r.L));
        var uPrime = tensor.UPrime(axisCrystal, deltas);
        var v = new Complex[n * n];
        for (int col = 0; col < n; col++)
            for (int row = 0; row < n; row++)
            {
                var d = (beams[col].H - beams[row].H, beams[col].K - beams[row].K, beams[col].L - beams[row].L);
                var absorption = ImaginaryOne * uPrime[d];
                v[row + col * n] = row == col ? absorption : GetUCore(AccVoltage, beams[col] - beams[row], null, double.NaN, double.NaN, 60, 20, cache: true, fixedOrientation: false, elasticOnly: true).Real + absorption; // 弾性の部分だけ (従来の吸収は計算しない)
            }
        foreach (var b in beams) b.Uimag = uPrime[b.Index];
        return v;
    }

    /// <summary>261202Cl 追加 (B1 の続き、設計書 §8): CBED の吸収の節点の表。円盤の方向ごとに入射の向きが変わるので、内部入射方向の接平面 (中心の向き n₀ のまわりの心射の座標) に
    /// 刻み <see cref="Step"/> の正方格子の節点を置き、節点ごとに Tensor の U′ (全 Δ) を 1 度だけ求め、各方向は周りの 4 節点から双線形で補間する。
    /// 重みは非負・和 1 の実数で、000 を含む全部の Δ に同じ重みを使う (U′(−G) = U′(G)* を保つ)。外挿はしない (節点は方向を囲む 4 つ)。
    /// <para>中心の向きの表 1 枚を使い回す案は 20 keV・半角 30 mrad で 0.34 % ずれて退けた。8 mrad の節点の補間は同じ条件で、方向ごとに組み直した値との差 0.0005 %、
    /// 実 G の球面積分の参照との差 0.0019 % (Tensor そのものの誤差と同じ大きさ。tools/B1AnisoAbsorptionCheck の cbed5・cbedint、2026-12-02)</para>
    /// <para>表は読むだけ (共有の Beam を書かない)。弾性の部分は <see cref="GetTensorPotentialMatrix"/> と同じ式で 1 度だけ作る</para></summary>
    internal sealed class CbedAbsorptionNodes // internal: 試験が NodeByteLimit を変える
    {
        /// <summary>節点の刻み [rad] (接平面の心射の座標)。開発の円盤で決めて固定した値 (保留の条件を開く前に固定、設計書 §8.3)</summary>
        public const double Step = 0.008;
        /// <summary>節点の表 (節点の数 × 異なる Δ の数 × 16 B) の上限。超えるときは表を作らず、全部の方向でその向きの U′ を直接求める (遅いが同じ式。codex2 第 44 回)</summary>
        internal static long NodeByteLimit { get; set; } = 1L << 30; // 試験は小さくして直接の経路を通す
        /// <summary>心射の座標を使う範囲 (中心の向きとの内積の絶対値)。これより外の方向 (中心から 60° 超) は、その向きの U′ を直接求める (codex2 第 44 回)</summary>
        private const double GnomonicLimit = 0.5;
        private readonly int n;
        private readonly double[] n0, e1, e2;
        private readonly TensorAbsorption tensor;
        private readonly List<(int H, int K, int L)> list = []; // 異なる Δ
        private readonly Dictionary<(int H, int K, int L), int> index = []; // Δ → 番号
        private readonly int[] deltaIndex; // 行列の要素 [row + col n] → Δ の番号
        private readonly Complex[] elastic; // 弾性の部分 (N²、対角は 0)
        private readonly Dictionary<(int I, int J), Complex[]> nodes = []; // 節点 → Δ ごとの U′
        private readonly Complex[] center = null!; // 円盤の公称の中心の向き n₀ の U′ (Δ ごと)
        /// <summary>作った節点の数</summary>
        public int NodeCount => nodes.Count;
        /// <summary>true = 表が予算を超えたので、全部の方向で U′ を直接求める</summary>
        public bool Direct { get; }
        /// <summary>U′ を直接求める方向の数 (心射の範囲の外の方向。<see cref="Direct"/> なら全部)</summary>
        public int DirectDirections { get; }

        /// <summary>axis0 = 円盤の公称の中心 (真空の入射 (0, 0, −1)) の内部入射方向、axes = 円の中の全方向の内部入射方向 (どちらも結晶のデカルト。符号は値に効かない)。
        /// cancel が true を返したら途中で止める (表は不完全なので、呼び出し側は取消を見て使わない)</summary>
        public CbedAbsorptionNodes(BetheMethod owner, Beam[] beams, TensorAbsorption tensor, Vector3DBase axis0, IReadOnlyList<Vector3DBase> axes, Func<bool> cancel)
        {
            n = beams.Length; this.tensor = tensor;
            n0 = Unit(axis0);
            // 接平面の軸: 実験室の x を結晶へ戻して n₀ に直交化 (画素の格子と節点の格子の向きをそろえる)。平行に近ければ実験室の y
            var lab = owner.BaseRotation!.Inverse();
            var t = Unit(lab * new Vector3DBase(1, 0, 0));
            if (Math.Abs(Dot(t, n0)) > 0.9) t = Unit(lab * new Vector3DBase(0, 1, 0));
            double d = Dot(t, n0);
            e1 = Unit(new Vector3DBase(t[0] - d * n0[0], t[1] - d * n0[1], t[2] - d * n0[2]));
            e2 = [n0[1] * e1[2] - n0[2] * e1[1], n0[2] * e1[0] - n0[0] * e1[2], n0[0] * e1[1] - n0[1] * e1[0]];

            // Δ の一覧と、行列の要素から Δ への対応。弾性の部分 (GetTensorPotentialMatrix と同じ式)。大きな N の準備の途中でも取消を受ける
            deltaIndex = new int[n * n]; elastic = new Complex[n * n];
            for (int col = 0; col < n; col++)
            {
                if (cancel()) return;
                for (int row = 0; row < n; row++)
                {
                    var dl = (beams[col].H - beams[row].H, beams[col].K - beams[row].K, beams[col].L - beams[row].L);
                    if (!index.TryGetValue(dl, out int q)) { index[dl] = q = list.Count; list.Add(dl); }
                    deltaIndex[row + col * n] = q;
                    if (row != col) elastic[row + col * n] = owner.GetUCore(owner.AccVoltage, beams[col] - beams[row], null, double.NaN, double.NaN, 60, 20, cache: true, fixedOrientation: false, elasticOnly: true).Real;
                }
            }
            // 要る節点 (重みが 0 でないもの)。中心 (0, 0) は結果のビームに書く U′ なので必ず作る。心射の範囲の外の方向は数えるだけ
            var need = new HashSet<(int, int)> { (0, 0) };
            int outside = 0;
            foreach (var a in axes)
            {
                var w = Weights(Unit(a));
                if (w == null) outside++; else foreach (var (key, _) in w) need.Add(key);
            }
            Direct = (long)need.Count * list.Count * 16 > NodeByteLimit;
            DirectDirections = Direct ? axes.Count : outside;
            if (Direct) { center = Fetch(new Vector3DBase(n0[0], n0[1], n0[2])); return; }
            foreach (var key in need.OrderBy(k => k.Item1).ThenBy(k => k.Item2))
            {
                if (cancel()) return;
                nodes[key] = Fetch(Node(key));
            }
            center = nodes[(0, 0)];
        }

        /// <summary>向き axis の U′ (Δ の番号の順)</summary>
        private Complex[] Fetch(Vector3DBase axis)
        {
            var u = tensor.UPrime(axis, list);
            var arr = new Complex[list.Count];
            for (int q = 0; q < arr.Length; q++) arr[q] = u[list[q]];
            return arr;
        }

        private static double[] Unit(Vector3DBase v) { double l = v.Length; return [v.X / l, v.Y / l, v.Z / l]; }
        private static double Dot(double[] a, double[] b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

        /// <summary>節点 (i, j) の向き = n₀ + i h e₁ + j h e₂ を正規化したもの</summary>
        private Vector3DBase Node((int I, int J) k)
        {
            double x = k.I * Step, y = k.J * Step;
            return new Vector3DBase(n0[0] + x * e1[0] + y * e2[0], n0[1] + x * e1[1] + y * e2[1], n0[2] + x * e1[2] + y * e2[2]);
        }

        /// <summary>方向 a (単位) を囲む 4 節点と双線形の重み (0 の重みは除く)。U′(n) = U′(−n) なので、中心と反対の半球の向きは裏返して扱う
        /// (局所法線では、屈折の後の内部入射方向の符号が中心と画素で揃わないことがある)。心射の範囲の外 (中心の向きとの内積の絶対値 ≤ <see cref="GnomonicLimit"/>) なら null</summary>
        private List<((int, int) Key, double W)>? Weights(double[] a)
        {
            double c = Dot(a, n0), z = Math.Abs(c), sgn = c < 0 ? -1 : 1;
            if (!(z > GnomonicLimit)) return null;
            double x = sgn * Dot(a, e1) / z / Step, y = sgn * Dot(a, e2) / z / Step;
            int i0 = (int)Math.Floor(x), j0 = (int)Math.Floor(y); double fx = x - i0, fy = y - j0;
            var r = new List<((int, int), double)>(4);
            if ((1 - fx) * (1 - fy) > 0) r.Add(((i0, j0), (1 - fx) * (1 - fy)));
            if (fx * (1 - fy) > 0) r.Add(((i0 + 1, j0), fx * (1 - fy)));
            if ((1 - fx) * fy > 0) r.Add(((i0, j0 + 1), (1 - fx) * fy));
            if (fx * fy > 0) r.Add(((i0 + 1, j0 + 1), fx * fy));
            return r;
        }

        /// <summary>方向 axis (内部入射方向、結晶のデカルト) のポテンシャル行列 V (P で割る前、長さ N²、V[行 + 列 N]) を v に書く。
        /// 表を作らなかったとき・心射の範囲の外の方向は、その向きの U′ を直接求める</summary>
        public void Fill(Vector3DBase axis, Complex[] v)
        {
            Array.Copy(elastic, v, n * n);
            var weights = Direct ? null : Weights(Unit(axis));
            if (weights == null)
            {
                var u = Fetch(axis);
                for (int k = 0; k < n * n; k++) v[k] += ImaginaryOne * u[deltaIndex[k]];
                return;
            }
            foreach (var (key, w) in weights)
            {
                var u = nodes[key];
                for (int k = 0; k < n * n; k++) v[k] += ImaginaryOne * (w * u[deltaIndex[k]]);
            }
        }

        /// <summary>結果の各ビームの Uimag を、円盤の公称の中心の向きの U′(+g) にする (スポットの詳細情報・CSV が読む値。SAED の Tensor と同じ +g の規約。codex2 第 44 回)</summary>
        public void SetCenterUimag(Beam[] beams)
        {
            foreach (var b in beams)
                if (index.TryGetValue(b.Index, out int q)) b.Uimag = center[q];
        }
    }

    /// <summary>261201Cl 追加 (B1): 入射の向きにも結晶の構造にも依らない部分。球面 |k₀ + p| = k₀ の求積点と、f₁f₂ の Legendre 展開を (Z、イオンのエントリ、|G|²) ごとに記憶する。
    /// <para>f₁f₂ = f(|p − G/2|) f(|p + G/2|) は、|p| と |G| を決めると μ = p̂·Ĝ の偶関数なので Σ a_l P_l(μ) (l = 0, 2, …, LMax)。a_l は G の向きにも入射の向きにも依らない。
    /// 向きは、加法定理 P_l(p̂·Ĝ) = Σ_m (2 − δ_m0) Q_lm(cosθ_p) Q_lm(cosθ_G) cos m(φ − ψ) で受ける (Q_lm = √((l−m)!/(l+m)!) P_l^m)</para></summary>
    internal sealed class AngularFactors
    {
        /// <summary>Legendre 展開の最大の次数 (偶数次だけ)、その項数、(l, m) の組の数。l ≤ 10 の打ち切りの誤差は、石英 [123] N150 の全 Δ (5・20・200 keV) で U′₀ の 5.2e-5 以下、階数 1・近階数 1 の高角の要素で 8.4e-4 (2026-12-01)</summary>
        public const int LMax = 10, Terms = LMax / 2 + 1, Pairs = Terms * Terms;
        private const int QuadMu = 16;
        private const double KeyScale = 1e9; // |G|² [nm⁻²] を丸める刻み。表は丸めた |G|² から作る (同じ鍵なら順序に依らず同じ値)
        private const long TableByteLimit = 128L << 20; // 記憶の上限。超えたら、新しい分は記憶しないで毎回計算する
        private static readonly double[] Edges = [0, 0.3, 1, 3, 9, 27, 81, 243, 729, double.PositiveInfinity]; // |p| [nm⁻¹] の区間の境 (FactorImaginary と同じ)
        private static readonly double[] muX = new double[QuadMu], muW = new double[QuadMu * Terms]; // ∫₀¹ の求積点と、(2l + 1) × 重み × P_l

        public readonly double KV;
        public readonly AbsorptionElasticModel Model;
        /// <summary>求積点の数と、それを Vector の幅に切り上げた数</summary>
        public readonly int Nodes, Padded;
        /// <summary>求積点の p の面内の大きさ (R) と縦の成分 (Z) [nm⁻¹]。Q[t Padded + k] = (2 − δ_m0) Q_lm(cosθ_p)、t = <see cref="Pair"/></summary>
        public readonly double[] R, Z, Q;
        private readonly double[] w;
        private readonly ConcurrentDictionary<(int Z, int Sub, long Key), double[]> table = new();
        private long bytes;

        /// <summary>(l, m) の番号 (l は偶数、0 ≤ m ≤ l)</summary>
        public static int Pair(int l, int m) => l / 2 * (l / 2) + m;
        public static long Key(double g2) => (long)Math.Round(g2 * KeyScale);

        static AngularFactors()
        {
            var rule = new GaussLegendreRule(0, 1, QuadMu); Span<double> y = stackalloc double[Pairs];
            for (int j = 0; j < QuadMu; j++)
            {
                muX[j] = rule.GetAbscissa(j); NormalizedLegendre(muX[j], y);
                for (int l = 0; l <= LMax; l += 2) muW[l / 2 * QuadMu + j] = (2 * l + 1) * rule.GetWeight(j) * y[Pair(l, 0)];
            }
        }

        /// <summary>Q_lm(x) = √((l−m)!/(l+m)!) P_l^m(x) を、偶数の l について並べる (Q_l0 = P_l)</summary>
        public static void NormalizedLegendre(double x, Span<double> y)
        {
            double s = Math.Sqrt(Math.Max(0, 1 - x * x)), mm = 1; // mm = Q_mm
            for (int m = 0; m <= LMax; m++)
            {
                if (m > 0) mm *= s * Math.Sqrt((2 * m - 1) / (2.0 * m));
                double a = 0, b = mm; // Q_{l−1,m}, Q_{l,m}
                for (int l = m; l <= LMax; l++)
                {
                    if ((l & 1) == 0) y[Pair(l, m)] = b;
                    (a, b) = (b, ((2 * l + 1) * x * b - Math.Sqrt(l * l - m * m) * a) / Math.Sqrt((l + 1) * (l + 1) - m * m));
                }
            }
        }

        public AngularFactors(double kV, AbsorptionElasticModel model)
        {
            (KV, Model) = (kV, model);
            double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV), gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
            var rr = new List<double>(); var zz = new List<double>(); var ww = new List<double>();
            for (int seg = 0; seg + 1 < Edges.Length && Edges[seg] < k0; seg++)
            {
                double ta = 2 * Math.Asin(Edges[seg] / k0), tb = Edges[seg + 1] >= k0 ? Math.PI : 2 * Math.Asin(Edges[seg + 1] / k0);
                var rule = new GaussLegendreRule(ta, tb, 12);
                for (int q = 0; q < 12; q++)
                {
                    var (st, ct) = Math.SinCos(rule.GetAbscissa(q));
                    rr.Add(k0 * st); zz.Add(k0 * (ct - 1)); ww.Add(gamma * k0 / 2 * 0.01 * rule.GetWeight(q) * st); // 0.01: f の単位 Å² と nm² の換算 (FactorImaginary と同じ)
                }
            }
            Nodes = rr.Count;
            int pad = Vector<double>.Count; Padded = (Nodes + pad - 1) / pad * pad;
            while (rr.Count < Padded) { rr.Add(0); zz.Add(0); ww.Add(0); }
            (R, Z, w) = ([.. rr], [.. zz], [.. ww]);
            Q = new double[Pairs * Padded]; Span<double> y = stackalloc double[Pairs];
            for (int k = 0; k < Nodes; k++)
            {
                NormalizedLegendre(Z[k] / Math.Sqrt(R[k] * R[k] + Z[k] * Z[k]), y);
                for (int l = 0; l <= LMax; l += 2) for (int m = 0; m <= l; m++) Q[Pair(l, m) * Padded + k] = (m == 0 ? 1 : 2) * y[Pair(l, m)];
            }
        }

        /// <summary>f₁f₂ の Legendre 展開 A[(l/2) Padded + k] = 2π w_k a_l(k)。末尾の Terms 個は Σ_k A_l(k) P_l(cosθ_p) (C₀ の係数: C₀ = Σ_l 末尾[l/2] P_l(cosθ_G))</summary>
        public double[] Get(int z, int sub, double g2)
        {
            long key = Key(g2);
            if (table.TryGetValue((z, sub, key), out var a)) return a;
            a = new double[Terms * Padded + Terms];
            double gg = key / KeyScale, g = Math.Sqrt(gg); var es = AtomStatic.ElectronScatteringPeng[z][sub];
            for (int k = 0; k < Nodes; k++)
            {
                double pp = R[k] * R[k] + Z[k] * Z[k], q0 = (pp + gg / 4) / 4, d = Math.Sqrt(pp) * g / 4; // |p ∓ G/2|²/4 = q0 ∓ d μ
                for (int j = 0; j < QuadMu; j++)
                {
                    double ff = es.ElasticFactorWithTail((q0 - d * muX[j]) / 100, true, Model) * es.ElasticFactorWithTail((q0 + d * muX[j]) / 100, true, Model) * w[k] * 2 * Math.PI;
                    for (int t = 0; t < Terms; t++) a[t * Padded + k] += ff * muW[t * QuadMu + j];
                }
                for (int t = 0; t < Terms; t++) a[Terms * Padded + t] += a[t * Padded + k] * Q[t * t * Padded + k]; // Pair(2t, 0) = t²
            }
            if (System.Threading.Interlocked.Read(ref bytes) < TableByteLimit && table.TryAdd((z, sub, key), a))
                System.Threading.Interlocked.Add(ref bytes, a.Length * 8L);
            return a;
        }
    }

    /// <summary>261201Cl 追加 (B1、案 Emix): 異方性の原子の TDS 吸収因子。原子 (変位テンソル・占有率・位置) は作るときに読み、1 回の計算だけで使う。
    /// <para>F(G) = (γ k₀/2) ∫dΩ f(q₁) f(q₂) [e^{−M(G)} − e^{−M(q₁) − M(q₂)}]、q₁ = p − G/2、q₂ = p + G/2、p = k₀(sinθcosφ, sinθsinφ, cosθ − 1)、M(q) = 2π² qᵀU q。
    /// M(q₁) + M(q₂) = M(G)/2 + 2M(p) なので、F = e^{−M/2} [ expm1(−M/2) C₀ − J ]、C₀ = ∫ f₁f₂、J = ∫ f₁f₂ expm1(−2M(p)) (桁落ちしない)。
    /// f₁f₂ は <see cref="AngularFactors"/> の Legendre 展開、熱振動の因子 expm1(−2M(p)) はサイトのテンソルの φ の Fourier 成分 (縦横の混合 U₁₃・U₂₃ も含む) で、J は (l, m) ごとの動径の積和になる。
    /// G は実際の向きのまま (面内近似をしない)。打ち切りは l ≤ 10 だけ</para></summary>
    internal sealed class TensorAbsorption
    {
        private const int LMax = AngularFactors.LMax, Terms = AngularFactors.Terms, Pairs = AngularFactors.Pairs;
        /// <summary>負の主値とみなす線 (トレースに対する比)。三角関数の固有値の式は、固有値が重なると桁が半分 (10⁻⁸) 落ちるので、階数 1 のテンソルを誤って落とさないよう 10⁻⁶ にする</summary>
        private const double NegativePrincipalLimit = -1e-6;

        /// <summary>同じ元素 (イオンのエントリを含む)・同じ変位テンソルのサイトの組 (並進・反転で結ばれる席は同じ組)</summary>
        private sealed class Group
        {
            public int Element, Sub;
            public double[,]? U; // デカルトの変位テンソル [nm²]。null = 従来の扱い (異方性の成分の欠測・負の主値のあるサイト)
            public Atoms Atoms = null!; public Vector3D First = null!; // 従来の扱いのときに使う
            public readonly List<(Vector3D Atom, double Occ)> Sites = [];
        }

        private readonly Crystal crystal;
        private readonly AngularFactors factors;
        private readonly Group[] groups;
        private readonly double prefactor;
        private readonly int padded;

        /// <summary>吸収を変えるべき原子 (異方性の表記で、占有率も B も 0 でなく、成分が揃い、主値が有意に負でない) があるか</summary>
        public bool HasAnisotropicSite { get; }

        public TensorAbsorption(Crystal c, ElasticIonModel ion, AngularFactors f)
        {
            (crystal, factors, padded) = (c, f, f.Padded);
            prefactor = (1 + UniversalConstants.e0 * f.KV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2) / Math.PI / c.Volume;
            var gs = new List<Group>(); bool anisotropic = false;
            foreach (var atoms in c.Atoms)
            {
                var dsf = atoms.Dsf;
                if (atoms.Occ == 0 || dsf.IsZero || dsf.UseIso && !(dsf.Biso > 0)) continue; // 占有率 0、または B = 0 (負・欠測も 0 とみなす。getU と同じ規則): 吸収 0
                // int sub = ion == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261225Cl 変更前
                const int sub = 0; // 261225Cl 変更: getU と同じく、吸収はいつも中性原子の因子
                foreach (var atom in atoms.Atom)
                {
                    var u = dsf.UseIso ? IsotropicU(dsf.Biso) : CartesianU(c, dsf, atom);
                    // 有意に負の主値 (非物理な ADP)、または成分の欠測 (CIF の ? は NaN。比較が偽になる) のサイトは従来の式のまま
                    if (u != null && !IsPhysical(u)) u = null; // 261222Cl 変更: 条件を IsPhysical へ移した (値は同じ)
                    anisotropic |= !dsf.UseIso && u != null; // 席をまとめる前に見る (まとめた組の先頭の原子の表記や、原子の並び順に依らない)
                    // 並進・反転で結ばれる席は同じテンソル (負号・並進はテンソルに効かない)。丸めず、値が同じものだけまとめる
                    var g = u == null ? null : gs.Find(x => x.Element == atoms.AtomicNumber && x.Sub == sub && x.U != null && Same(x.U, u));
                    if (g == null) gs.Add(g = new Group { Element = atoms.AtomicNumber, Sub = sub, U = u, Atoms = atoms, First = atom });
                    g.Sites.Add((atom, atoms.Occ));
                }
            }
            groups = [.. gs];
            HasAnisotropicSite = anisotropic;
        }

        /// <summary>等価位置の変位テンソル (結晶のデカルト、nm²)。対称操作の線形部を、位置の側 (ApplyMatrix) から取る</summary>
        internal static double[,] CartesianU(Crystal c, DiffuseScatteringFactor d, Vector3D atom) // 261222Cl 変更: 旧 private (STEM の行列共有の核でも使う)
        {
            double f = 1 / (2 * Math.PI * Math.PI);
            double[,] s = { { d.B11 * f, d.B12 * f, d.B31 * f }, { d.B12 * f, d.B22 * f, d.B23 * f }, { d.B31 * f, d.B23 * f, d.B33 * f } };
            var r = new double[3, 3];
            for (int j = 0; j < 3; j++)
            {
                var (x, y, z) = atom.Operation.ApplyMatrix(j == 0 ? 1.0 : 0, j == 1 ? 1.0 : 0, j == 2 ? 1.0 : 0);
                (r[0, j], r[1, j], r[2, j]) = (x, y, z);
            }
            double[,] a = { { c.A_Axis!.X, c.B_Axis!.X, c.C_Axis!.X }, { c.A_Axis.Y, c.B_Axis.Y, c.C_Axis.Y }, { c.A_Axis.Z, c.B_Axis.Z, c.C_Axis.Z } };
            var m = new double[3, 3]; var u = new double[3, 3];
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) m[i, j] += a[i, k] * r[k, j];
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) u[i, j] += m[i, k] * s[k, l] * m[j, l];
            return u;
        }

        private static double[,] IsotropicU(double b)
        {
            double u = b / (8 * Math.PI * Math.PI);
            return new double[3, 3] { { u, 0, 0 }, { 0, u, 0 }, { 0, 0, u } };
        }

        private static bool Same(double[,] a, double[,] b)
            => a[0, 0] == b[0, 0] && a[1, 1] == b[1, 1] && a[2, 2] == b[2, 2] && a[0, 1] == b[0, 1] && a[0, 2] == b[0, 2] && a[1, 2] == b[1, 2];

        /// <summary>対称 3×3 の最小の固有値 (三角関数の式)</summary>
        internal static double SmallestPrincipal(double[,] u) // 261222Cl 変更: 旧 private
        {
            double q = (u[0, 0] + u[1, 1] + u[2, 2]) / 3, p1 = u[0, 1] * u[0, 1] + u[0, 2] * u[0, 2] + u[1, 2] * u[1, 2];
            double p = Math.Sqrt(((u[0, 0] - q) * (u[0, 0] - q) + (u[1, 1] - q) * (u[1, 1] - q) + (u[2, 2] - q) * (u[2, 2] - q) + 2 * p1) / 6);
            if (p <= 1e-300) return q;
            double b00 = (u[0, 0] - q) / p, b11 = (u[1, 1] - q) / p, b22 = (u[2, 2] - q) / p, b01 = u[0, 1] / p, b02 = u[0, 2] / p, b12 = u[1, 2] / p;
            double det = b00 * (b11 * b22 - b12 * b12) - b01 * (b01 * b22 - b12 * b02) + b02 * (b01 * b12 - b11 * b02);
            return q + 2 * p * Math.Cos(Math.Acos(Math.Clamp(det / 2, -1, 1)) / 3 + 2 * Math.PI / 3);
        }

        /// <summary>261222Cl 追加: 熱振動の変位テンソルとして使えるか (成分が揃い、主値が有意に負でない)</summary>
        internal static bool IsPhysical(double[,] u) => SmallestPrincipal(u) >= NegativePrincipalLimit * (Math.Abs(u[0, 0]) + Math.Abs(u[1, 1]) + Math.Abs(u[2, 2])); // NaN は偽

        private static (int H, int K, int L) Half((int H, int K, int L) d) => d.H < 0 || d.H == 0 && (d.K < 0 || d.K == 0 && d.L < 0) ? (-d.H, -d.K, -d.L) : d;

        /// <summary>入射の向き axis (結晶のデカルト。符号は値に効かない) での、全部の Δhkl の U′ (getU の Imag と同じ単位・位相の符号)</summary>
        /// <param name="thread">261222Cl 追加: 並列の本数の上限 (−1 = 決めない)</param>
        /// <param name="stop">261222Cl 追加: 取り消し。true を返したら途中でやめて、空の表を返す (呼び出し側は表を使わずに抜ける)</param>
        // public Dictionary<(int H, int K, int L), Complex> UPrime(Vector3DBase axis, IReadOnlyCollection<(int H, int K, int L)> deltas) // 261222Cl 変更前
        public Dictionary<(int H, int K, int L), Complex> UPrime(Vector3DBase axis, IReadOnlyCollection<(int H, int K, int L)> deltas, int thread = -1, Func<bool>? stop = null)
        {
            var parallel = new ParallelOptions { MaxDegreeOfParallelism = thread };
            double len = axis.Length;
            double nx = axis.X / len, ny = axis.Y / len, nz = axis.Z / len;
            // ビームに垂直な面内の直交する 2 軸 (e1, e2)、n
            double tx = Math.Abs(nx) < 0.8 ? 1 : 0, ty = 1 - tx, td = tx * nx + ty * ny;
            double ax = tx - td * nx, ay = ty - td * ny, az = -td * nz, al = Math.Sqrt(ax * ax + ay * ay + az * az); ax /= al; ay /= al; az /= al;
            double bx = ny * az - nz * ay, by = nz * ax - nx * az, bz = nx * ay - ny * ax;
            var radial = new double[groups.Length][];
            Parallel.For(0, groups.Length, parallel, g => { if (groups[g].U != null) radial[g] = RadialMoments(groups[g].U!, (ax, ay, az), (bx, by, bz), (nx, ny, nz)); });

            var half = deltas.Select(Half).Distinct().ToArray();
            var f = new double[half.Length][];
            var mat = crystal.MatrixInverseTransposed;
            var gVec = new Vector3DBase[half.Length];
            for (int q = 0; q < half.Length; q++) gVec[q] = mat * half[q]; // 結晶のデカルトの逆格子ベクトル (向きに依らない)
            // 動径の積和は |G| だけで決まるので、|G| (丸めた鍵) が同じ Δ をまとめて 1 度だけ行う
            var shells = Enumerable.Range(0, half.Length).GroupBy(q => AngularFactors.Key(gVec[q].Length2)).Select(x => x.ToArray()).ToArray();
            Parallel.For(0, shells.Length, parallel, shell =>
            {
                if (stop != null && stop()) return; // 261222Cl 追加
                var members = shells[shell];
                double g2 = gVec[members[0]].Length2;
                // 各 Δ の向き: Yc[t] = Q_lm(cosθ_G) cos mψ、Ys[t] = … sin mψ
                var y = new double[members.Length * 2 * Pairs]; Span<double> leg = stackalloc double[Pairs];
                for (int i = 0; i < members.Length; i++)
                {
                    var gv = gVec[members[i]]; f[members[i]] = new double[groups.Length];
                    double g1 = gv.X * ax + gv.Y * ay + gv.Z * az, gp = gv.X * bx + gv.Y * by + gv.Z * bz, gz = gv.X * nx + gv.Y * ny + gv.Z * nz;
                    double gl = Math.Sqrt(g1 * g1 + gp * gp + gz * gz), psi = Math.Atan2(gp, g1); // G ∥ n では m ≥ 1 の Q_lm が 0 なので ψ は効かない
                    AngularFactors.NormalizedLegendre(gl == 0 ? 1 : Math.Clamp(gz / gl, -1, 1), leg);
                    for (int m = 0; m <= LMax; m++)
                    {
                        var (sn, cs) = Math.SinCos(m * psi);
                        for (int l = m + (m & 1); l <= LMax; l += 2)
                        {
                            int t = AngularFactors.Pair(l, m);
                            (y[i * 2 * Pairs + t], y[i * 2 * Pairs + Pairs + t]) = (leg[t] * cs, leg[t] * sn);
                        }
                    }
                }
                Span<double> coef = stackalloc double[2 * Pairs];
                for (int g = 0; g < groups.Length; g++)
                {
                    var grp = groups[g];
                    if (grp.U == null)
                    {
                        // 異方性の成分の欠測・有意に負の主値のサイト: 従来の式 (getU と同じ)
                        foreach (int q in members)
                        {
                            double s2 = gVec[q].Length2 / 4, mB = LegacyB(grp.Atoms.Dsf, grp.First, half[q], s2);
                            f[q][g] = mB == 0 ? 0 : FactorImaginaryMemo(AtomStatic.ElectronScatteringPeng[grp.Element][grp.Sub], grp.Element, grp.Sub, factors.KV, s2, mB, factors.Model) * Math.Exp(-mB * s2);
                        }
                        continue;
                    }
                    var a = factors.Get(grp.Element, grp.Sub, g2); var rad = radial[g];
                    for (int l = 0; l <= LMax; l += 2)
                        for (int m = 0; m <= l; m++)
                        {
                            int t = AngularFactors.Pair(l, m);
                            coef[t] = Dot(a, l / 2 * padded, rad, t * padded);
                            coef[Pairs + t] = m == 0 ? 0 : Dot(a, l / 2 * padded, rad, (Pairs + t) * padded);
                        }
                    var u = grp.U;
                    for (int i = 0; i < members.Length; i++)
                    {
                        var gv = gVec[members[i]]; var yi = y.AsSpan(i * 2 * Pairs, 2 * Pairs);
                        double c0 = 0, j = 0;
                        for (int t = 0; t < Terms; t++) c0 += a[Terms * padded + t] * yi[t * t]; // Pair(2t, 0) = t²
                        for (int t = 0; t < coef.Length; t++) j += coef[t] * yi[t];
                        double mg = 2 * Math.PI * Math.PI * (u[0, 0] * gv.X * gv.X + u[1, 1] * gv.Y * gv.Y + u[2, 2] * gv.Z * gv.Z + 2 * (u[0, 1] * gv.X * gv.Y + u[0, 2] * gv.X * gv.Z + u[1, 2] * gv.Y * gv.Z));
                        f[members[i]][g] = Math.Exp(-mg / 2) * (Expm1(-mg / 2) * c0 - j);
                    }
                }
            });
            if (stop != null && stop()) return []; // 261222Cl 追加: 途中の表は使わない
            var table = new Dictionary<(int, int, int), int>(half.Length);
            for (int q = 0; q < half.Length; q++) table[half[q]] = q;
            var result = new Dictionary<(int H, int K, int L), Complex>(deltas.Count);
            foreach (var d in deltas)
            {
                if (result.ContainsKey(d)) continue;
                var h = Half(d); var r = f[table[h]]; Complex v = 0;
                for (int g = 0; g < groups.Length; g++)
                {
                    if (r[g] == 0) continue;
                    Complex s = 0;
                    foreach (var (atom, occ) in groups[g].Sites) s += occ * Exp(TwoPiI * (atom * d));
                    v += r[g] * s;
                }
                result[d] = v * prefactor;
            }
            return result;
        }

        /// <summary>従来の m (getU と同じ規則: g = 0 は B_eq、ほかは g の方向の B)。
        /// 261222Cl 追記: 成分の欠けた (CIF の「?」= NaN) テンソルでは、欠けた成分に掛かる指数が 0 でも NaN になるので、どの g でも 0 を返す。つまりその席は熱振動が無いものとして扱い、TDS と吸収に寄与しない (getU も同じ)</summary>
        internal static double LegacyB(DiffuseScatteringFactor dsf, Vector3D atom, (int H, int K, int L) d, double s2) // 261222Cl 変更: 旧 private (STEM の局所の核の、テンソルの使えない原子でも使う)
        {
            if (d == (0, 0, 0)) return dsf.BisoEffective;
            var (h, k, l) = atom.Operation.ConvertPlaneIndex(d);
            double m = (dsf.B11 * h * h + dsf.B22 * k * k + dsf.B33 * l * l + 2 * dsf.B12 * h * k + 2 * dsf.B23 * k * l + 2 * dsf.B31 * l * h) / s2;
            return m > 0 ? m : 0; // 負・NaN は 0 (getU と同じ規則)
        }

        /// <summary>サイトのテンソルの角度平均に、球面の側の Q_lm を掛けたもの: r[t padded + k] = (2 − δ_m0) Q_lm(cosθ_p) ⟨expm1(−2M(p)) cos mφ⟩、r[(Pairs + t) padded + k] = … sin mφ
        /// (φ は [0, 2π)、p = k の節点の円周、t = (l, m) の番号)。φ と φ + π を組にして足す (縦横の混合の符号が反転する。偶数の m は和、奇数の m は差)</summary>
        private double[] RadialMoments(double[,] u, (double X, double Y, double Z) a, (double X, double Y, double Z) b, (double X, double Y, double Z) n)
        {
            double Quad((double X, double Y, double Z) p, (double X, double Y, double Z) q)
                => p.X * (u[0, 0] * q.X + u[0, 1] * q.Y + u[0, 2] * q.Z) + p.Y * (u[0, 1] * q.X + u[1, 1] * q.Y + u[1, 2] * q.Z) + p.Z * (u[0, 2] * q.X + u[1, 2] * q.Y + u[2, 2] * q.Z);
            double u11 = Quad(a, a), u22 = Quad(b, b), u12 = Quad(a, b), u33 = Quad(n, n), u13 = Quad(a, n), u23 = Quad(b, n);
            const double f4 = 4 * Math.PI * Math.PI; // 2M(p) = 4π² pᵀU p
            var r = new double[2 * Pairs * padded];
            Span<double> ec = stackalloc double[LMax + 1], es = stackalloc double[LMax + 1];
            for (int k = 0; k < factors.Nodes; k++)
            {
                double rk = factors.R[k], zk = factors.Z[k];
                double sweep = f4 * (Math.Abs(u11 - u22) + 2 * Math.Abs(u12)) * rk * rk + 2 * f4 * Math.Abs(rk * zk) * (Math.Abs(u13) + Math.Abs(u23));
                int nq = Math.Min(512, 32 + 16 * (int)Math.Sqrt(sweep));
                ec.Clear(); es.Clear();
                for (int q = 0; q < nq; q++)
                {
                    var (sn, cs) = Math.SinCos(Math.PI * (q + 0.5) / nq);
                    double b0 = -f4 * (rk * rk * (u11 * cs * cs + u22 * sn * sn + 2 * u12 * sn * cs) + u33 * zk * zk), mix = 2 * f4 * rk * zk * (u13 * cs + u23 * sn);
                    double e1 = Expm1(b0 - mix), e2 = Expm1(b0 + mix), even = 0.5 * (e1 + e2) / nq, odd = 0.5 * (e1 - e2) / nq, c = 1, s = 0;
                    for (int m = 0; m <= LMax; m++)
                    {
                        double e = (m & 1) == 0 ? even : odd;
                        ec[m] += e * c; es[m] += e * s;
                        (c, s) = (c * cs - s * sn, s * cs + c * sn); // cos mφ・sin mφ を漸化式で
                    }
                }
                for (int l = 0; l <= LMax; l += 2)
                    for (int m = 0; m <= l; m++)
                    {
                        int t = AngularFactors.Pair(l, m); double qlm = factors.Q[t * padded + k];
                        (r[t * padded + k], r[(Pairs + t) * padded + k]) = (qlm * ec[m], qlm * es[m]);
                    }
            }
            return r;
        }

        private double Dot(double[] a, int ia, double[] b, int ib)
        {
            var acc = Vector<double>.Zero; int w = Vector<double>.Count;
            for (int k = 0; k < padded; k += w) acc += new Vector<double>(a, ia + k) * new Vector<double>(b, ib + k);
            return Vector.Sum(acc);
        }

        private static double Expm1(double x) => Math.Abs(x) < 1e-5 ? x + x * x / 2 + x * x * x / 6 : Math.Exp(x) - 1;
    }
}
