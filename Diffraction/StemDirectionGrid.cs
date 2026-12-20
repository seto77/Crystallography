using System;
using System.Collections.Generic;
using System.Linq;

namespace Crystallography;

/// <summary>261219Cl 追加: 整数の 3 成分の格子 (指数 hkl の部分格子) の Hermite の標準形と、そこに入るかの判定 (拡張ユークリッドは既存の <see cref="IntegerLattice.ExtGcd"/>)。
/// 行の階段形で、軸は正、軸より右の成分は下の行の軸を法として 0 以上・軸未満に縮める</summary>
internal static class IntegerSublattice
{
    /// <summary>生成元の整数の和と差で作る格子の基底。basis[c] = 軸が c 列目の行 (c より左は 0)、無ければ null</summary>
    internal static long[]?[] HermiteBasis(IEnumerable<(int H, int K, int L)> generators)
    {
        var basis = new long[]?[3];
        foreach (var (h, k, l) in generators)
        {
            long[] v = [h, k, l];
            for (int c = 0; c < 3; c++)
            {
                if (v[c] == 0) continue;
                if (basis[c] is not { } r)
                {
                    if (v[c] < 0) for (int j = c; j < 3; j++) v[j] = -v[j];
                    basis[c] = v;
                    break;
                }
                var (g, x, y) = IntegerLattice.ExtGcd(r[c], v[c]);
                long a = r[c] / g, b = v[c] / g;
                long[] top = new long[3], rest = new long[3];
                for (int j = c; j < 3; j++) { top[j] = x * r[j] + y * v[j]; rest[j] = a * v[j] - b * r[j]; }
                basis[c] = top;
                v = rest; // rest[c] = 0
            }
            for (int c = 0; c < 3; c++) // 軸より右の成分を縮める (値の膨張を防ぐ)
                if (basis[c] is { } row)
                    for (int j = c + 1; j < 3; j++)
                        if (basis[j] is { } low)
                        {
                            long m = (long)Math.Floor((double)row[j] / low[j]);
                            if (m != 0) for (int i = j; i < 3; i++) row[i] -= m * low[i];
                        }
        }
        return basis;
    }

    /// <summary>基底 (HermiteBasis の形) の格子に v が入るか</summary>
    internal static bool Contains(long[]?[] basis, long h, long k, long l)
    {
        long[] v = [h, k, l];
        for (int c = 0; c < 3; c++)
        {
            if (v[c] == 0) continue;
            if (basis[c] is not { } r || v[c] % r[c] != 0) return false;
            long m = v[c] / r[c];
            for (int j = c; j < 3; j++) v[j] -= m * r[j];
        }
        return true;
    }

    /// <summary>2 次元の格子 (第 3 成分 0 の HermiteBasis) を法とした (i, j) の代表 (0 ≤ i' &lt; 軸、0 ≤ j' &lt; 軸)。格子の階数が 2 でなければ例外</summary>
    internal static (long I, long J) Reduce2(long[]?[] basis, long i, long j)
    {
        if (basis[0] is not { } r1 || basis[1] is not { } r2) throw new ArgumentException("The 2D lattice is not of full rank.");
        long k = (long)Math.Floor((double)i / r1[0]);
        i -= k * r1[0]; j -= k * r1[1];
        long n = (long)Math.Floor((double)j / r2[1]);
        j -= n * r2[1];
        return (i, j);
    }
}

/// <summary>261219Cl 追加: STEM の入射方向の格子を、晶帯軸に垂直に投影した逆格子にそろえて作る (codex2 a12 の案 P、a13)。
/// <para>方向は K = i·e₁ + j·e₂ (面内の波数 nm⁻¹、e_i = b_i / m_i)。b₁・b₂ は、格子の心出しで許される逆格子のうち ZOLZ (z·h = 0) の整数の基底を
/// 実際の回転で投影したもの (簡約済み)。最初の HOLZ の層の基底 h₃ の投影は b₃ = c₁b₁ + c₂b₂ (c は簡約で (−½, ½] へ)。</para>
/// <para>m_i·c_i が整数なら (HolzAligned)、どの逆格子ベクトル g の投影 g⊥ も格子の整数の移動になり、K + g⊥ は格子点に乗る
/// (補間が要らず、同じ剰余類の方向は同じ横の波数 p の集合を共有する)。そうでなければ ZOLZ だけが乗る。</para>
/// <para>入射の面の法線は z (真空の面内の波数 = 内部の面内の波数)。傾いた面は対象外。原子・ADP・ビーム・検出器・厚さは使わない。</para></summary>
public sealed class StemDirectionGrid
{
    /// <summary>晶帯軸 [u v w] (互いに素)。ビームの向き (−z) に平行な実格子の方向</summary>
    public (int U, int V, int W) Zone { get; private init; }
    /// <summary>心出しで許される逆格子の基底 (指数)。H1・H2 は ZOLZ (z·h = 0)、H3 は z·h3 = LayerUnit (許される最初の層)</summary>
    public (int H, int K, int L) H1 { get; private init; }
    public (int H, int K, int L) H2 { get; private init; }
    public (int H, int K, int L) H3 { get; private init; }
    /// <summary>z·h の、許される逆格子の中で最小の正の値 (層の指数の単位。Si [110] は F 格子で 2)</summary>
    public int LayerUnit { get; private init; }
    /// <summary>格子の心出し (P・F・I・A・B・C・RH)</summary>
    public string Centering { get; private init; } = "P";
    /// <summary>投影した基底 (面内 xy、nm⁻¹)</summary>
    public (double X, double Y) B1 { get; private init; }
    public (double X, double Y) B2 { get; private init; }
    public (double X, double Y) B3 { get; private init; }
    /// <summary>b₃ = c₁b₁ + c₂b₂ の係数</summary>
    public (double C1, double C2) C { get; private init; }
    /// <summary>c の既約分数 (分母 ≤ MaxDenominator で表せなければ null)</summary>
    public (int Num, int Den)? C1Rational { get; private init; }
    public (int Num, int Den)? C2Rational { get; private init; }
    /// <summary>細分の数 (e_i = b_i / m_i)</summary>
    public int M1 { get; private init; }
    public int M2 { get; private init; }
    /// <summary>刻みの要求だけから決めた細分の数 (整列のための繰り上げの前)</summary>
    public int M1Requested { get; private init; }
    public int M2Requested { get; private init; }
    /// <summary>m_i·c_i が整数 (すべての逆格子ベクトルの投影が格子の整数の移動になる)</summary>
    public bool HolzAligned { get; private init; }
    /// <summary>波長 nm・収束の半角 rad・要求した刻みの上限 rad</summary>
    public double Wavelength { get; private init; }
    public double ConvergenceAngle { get; private init; }
    public double RequestedStep { get; private init; }
    /// <summary>格子点の整数の座標 (i, j)。並びは j の昇順・同じ j の中で i の昇順 (決定的)</summary>
    public (int I, int J)[] Points { get; private init; } = [];
    /// <summary>格子点の単位ベクトル (λKx, λKy, −√(1 − λ²|K|²))。RunSTEM の beamDirections にそのまま渡せる</summary>
    public Vector3DBase[] Directions { get; private init; } = [];
    /// <summary>収束の円の中 (|K| ≤ sin α / λ、丸めの幅 1e-12 を含む) の点か</summary>
    public bool[] Incident { get; private init; } = [];
    /// <summary>剰余類の番号 (0 から)。HolzAligned なら全逆格子の投影を法とし、そうでなければ ZOLZ の投影を法とする</summary>
    public int[] Coset { get; private init; } = [];
    public int CosetCount { get; private init; }
    private Dictionary<(int, int), int> index = [];
    private (long H, long K, long L)[] inverseNumerator = [];
    private long determinant;
    /// <summary>有理判定の分母の上限</summary>
    public const int MaxDenominator = 32;

    private StemDirectionGrid() { }

    /// <summary>格子点 (i, j) の番号 (無ければ −1)</summary>
    public int IndexOf(int i, int j) => index.TryGetValue((i, j), out var n) ? n : -1;

    public int IncidentCount => Incident.Count(b => b);

    /// <summary>e₁・e₂ (面内の波数 nm⁻¹)</summary>
    public (double X, double Y) E1 => (B1.X / M1, B1.Y / M1);
    public (double X, double Y) E2 => (B2.X / M2, B2.Y / M2);

    /// <summary>実際の刻み (rad): max(|e₁|, |e₂|)·λ</summary>
    public double EffectiveStep => Math.Max(Math.Sqrt(E1.X * E1.X + E1.Y * E1.Y), Math.Sqrt(E2.X * E2.X + E2.Y * E2.Y)) * Wavelength;

    /// <summary>逆格子ベクトル g (指数) を基底 (h₁, h₂, h₃) の整数の係数 (n₁, n₂, l) に直す。g が許される逆格子に無ければ null</summary>
    public (long N1, long N2, long L)? Coordinates((int H, int K, int L) g)
    {
        long n1 = inverseNumerator[0].H * g.H + inverseNumerator[0].K * g.K + inverseNumerator[0].L * g.L;
        long n2 = inverseNumerator[1].H * g.H + inverseNumerator[1].K * g.K + inverseNumerator[1].L * g.L;
        long n3 = inverseNumerator[2].H * g.H + inverseNumerator[2].K * g.K + inverseNumerator[2].L * g.L;
        if (n1 % determinant != 0 || n2 % determinant != 0 || n3 % determinant != 0) return null;
        return (n1 / determinant, n2 / determinant, n3 / determinant);
    }

    /// <summary>g⊥ の格子の座標での移動 (u, v) = (m₁(n₁ + l c₁), m₂(n₂ + l c₂))。整数に丸めた値と、両方が整数か (OnGrid)。g が許される逆格子に無ければ null</summary>
    public (int I, int J, bool OnGrid, double U, double V)? Shift((int H, int K, int L) g)
    {
        if (Coordinates(g) is not var (n1, n2, l)) return null;
        if (HolzAligned) // m_i c_i は整数 (有理の分数から厳密に)
        {
            long i = M1 * n1 + l * (M1 / C1Rational!.Value.Den) * C1Rational.Value.Num;
            long j = M2 * n2 + l * (M2 / C2Rational!.Value.Den) * C2Rational.Value.Num;
            return ((int)i, (int)j, true, i, j);
        }
        double u = M1 * (n1 + l * C.C1), v = M2 * (n2 + l * C.C2);
        bool on = l == 0;
        return ((int)Math.Round(u), (int)Math.Round(v), on, u, v);
    }

    /// <summary>261220Cl 追加: 入射の組 (格子点の番号) が、層 |l| ≤ layers の移動で出口に届く ZOLZ の剰余類の数 (出口の横の波数の数の見積もりに使う。整列していない格子では層の数そのもの)</summary>
    internal int ExitResidues(IEnumerable<int> members, int layers)
    {
        if (layers == 0 || !HolzAligned) return layers == 0 ? members.Select(n => Residue(Points[n].I, Points[n].J)).Distinct().Count() : 2 * layers + 1;
        int c1 = M1 / C1Rational!.Value.Den * C1Rational.Value.Num, c2 = M2 / C2Rational!.Value.Den * C2Rational.Value.Num;
        return members.SelectMany(n => Enumerable.Range(-layers, 2 * layers + 1).Select(l => Residue(Points[n].I + l * c1, Points[n].J + l * c2))).Distinct().Count();
        (int, int) Residue(int i, int j) => (((i % M1) + M1) % M1, ((j % M2) + M2) % M2);
    }

    /// <summary>要約 (例 "zone [1 1 0] (F), b1 3.19 b2 3.19 nm⁻¹ at 70.5°, c = (1/2, 0), m = 6 x 6, aligned (HOLZ on grid), 1234 directions (1234 incident), 18 groups of incident directions, step 0.31 mrad")</summary>
    public string Summary()
    {
        static string R((int Num, int Den)? r, double v) => r is { } x ? (x.Den == 1 ? $"{x.Num}" : $"{x.Num}/{x.Den}") : v.ToString("g6");
        double l1 = Math.Sqrt(B1.X * B1.X + B1.Y * B1.Y), l2 = Math.Sqrt(B2.X * B2.X + B2.Y * B2.Y);
        double ang = Math.Acos(Math.Clamp((B1.X * B2.X + B1.Y * B2.Y) / (l1 * l2), -1, 1)) * 180 / Math.PI;
        return $"zone [{Zone.U} {Zone.V} {Zone.W}] ({Centering}), b1 {l1:g4} b2 {l2:g4} nm^-1 at {ang:f1} deg, c = ({R(C1Rational, C.C1)}, {R(C2Rational, C.C2)}), " +
            $"m = {M1} x {M2}{(M1 != M1Requested || M2 != M2Requested ? $" (requested {M1Requested} x {M2Requested})" : "")}, " +
            $"{(HolzAligned ? "aligned (HOLZ on grid)" : "partially aligned (ZOLZ on grid)")}, {Points.Length} directions ({IncidentCount} incident), {CosetCount} groups of incident directions, " +
            $"step {EffectiveStep * 1e3:g4} mrad (requested ≤ {RequestedStep * 1e3:g4})";
    }

    /// <summary>回転した結晶の、ビーム (−z) に平行な晶帯軸を求める (成分の比が分母 ≤ maxIndex の整数で、角度のずれが tolerance rad 以内)。無ければ null</summary>
    public static (int U, int V, int W)? FindZone(Crystal crystal, Matrix3D baseRotation, int maxIndex = 24, double tolerance = 1e-9)
    {
        // ZOLZ の条件 g_z = (mat の第 3 行)·hkl = 0 から、[uvw] は mat の第 3 行に比例する (mat = 回転 × 逆格子の行列、g = mat·hkl)
        var mat = baseRotation * crystal.MatrixInverseTransposed;
        double[] r = [mat.E31, mat.E32, mat.E33];
        double max = r.Max(Math.Abs);
        if (!(max > 0)) return null;
        for (int s = 1; s <= maxIndex; s++)
        {
            var z = r.Select(x => (int)Math.Round(x / max * s)).ToArray();
            if (z.All(x => x == 0)) continue;
            long g = Math.Abs(IntegerLattice.ExtGcd(IntegerLattice.ExtGcd(z[0], z[1]).Gcd, z[2]).Gcd);
            if (g != 1) continue; // 互いに素な組は小さい s で先に見つかる
            // 実際の方向とのずれ: 実格子の方向 R·(u a + v b + w c) と z 軸の角度
            var d = baseRotation * (crystal.MatrixReal * new Vector3DBase(z[0], z[1], z[2]));
            double angle = Math.Atan2(Math.Sqrt(d.X * d.X + d.Y * d.Y), Math.Abs(d.Z));
            if (angle <= tolerance) return d.Z < 0 ? (-z[0], -z[1], -z[2]) : (z[0], z[1], z[2]); // ビームは −z へ進む: [uvw] をビームの向きにそろえる
        }
        return null;
    }

    /// <summary>格子を作る。晶帯軸が見つからなければ (傾いた結晶、高い指数) null (呼び出し側は従来の正方の格子を使う)。
    /// 細分は m_i = max(1, ⌈|b_i| / h_max⌉) (h_max = sin(step)/λ)。HOLZ を格子に乗せるため m_i を c_i の分母の倍数へ繰り上げ、
    /// 方向の数の増え方が maxGrowth 倍以内なら採る (超えれば ZOLZ だけを乗せる)。点は |K| ≤ sin α / λ + extraRadius の格子点</summary>
    /// <param name="convergenceAngle">収束の半角 rad</param>
    /// <param name="requestedStep">刻みの上限 rad (基底に沿った格子の間隔をこれ以下にする)</param>
    /// <param name="extraRadius">収束の円の外へ広げる幅 (面内の波数 nm⁻¹)。0 = 入射の方向だけ</param>
    /// <param name="zone">晶帯軸を与える (null なら回転から求める)。与えた軸がビームに平行でなければ例外</param>
    public static StemDirectionGrid? Create(Crystal crystal, Matrix3D baseRotation, double voltage, double convergenceAngle, double requestedStep,
        double extraRadius = 0, double maxGrowth = 1.5, (int U, int V, int W)? zone = null)
    {
        ArgumentNullException.ThrowIfNull(crystal);
        ArgumentNullException.ThrowIfNull(baseRotation);
        if (!(convergenceAngle > 0) || !(requestedStep > 0) || !(extraRadius >= 0) || !(maxGrowth >= 1))
            throw new ArgumentOutOfRangeException(nameof(requestedStep), "Invalid grid parameters.");
        int zu, zv, zw;
        if (zone is var (gu, gv, gw))
        {
            long gz = Math.Abs(IntegerLattice.ExtGcd(IntegerLattice.ExtGcd(gu, gv).Gcd, gw).Gcd);
            if (gz == 0) throw new ArgumentException("The zone axis is zero.");
            var d = baseRotation * (crystal.MatrixReal * new Vector3DBase(gu, gv, gw));
            if (!(Math.Atan2(Math.Sqrt(d.X * d.X + d.Y * d.Y), Math.Abs(d.Z)) <= 1e-9))
                throw new ArgumentException($"The zone axis [{gu} {gv} {gw}] is not parallel to the beam.");
            int s = d.Z < 0 ? 1 : -1; // ビームの向き (−z) にそろえる
            (zu, zv, zw) = (s * (int)(gu / gz), s * (int)(gv / gz), s * (int)(gw / gz));
        }
        else if (FindZone(crystal, baseRotation) is var (fu, fv, fw)) (zu, zv, zw) = (fu, fv, fw);
        else return null;

        // 心出しで許される逆格子の基底 (行)。小さい箱の点で生成する (F・I・A・B・C・RH はどれも成分 2 以下の点で生成できる)
        var (allowed, centering) = BetheMethod.CenteringExtinctionRule(crystal, includeHidden: false);
        var gens = new List<(int, int, int)>();
        for (int h = -2; h <= 2; h++) for (int k = -2; k <= 2; k++) for (int l = -2; l <= 2; l++)
                    if ((h, k, l) != (0, 0, 0) && allowed(h, k, l)) gens.Add((h, k, l));
        var hb = IntegerSublattice.HermiteBasis(gens);
        if (hb.Any(r => r == null)) throw new InvalidOperationException("The reciprocal lattice is not of full rank.");
        long[][] A = [hb[0]!, hb[1]!, hb[2]!];
        // 許される h = n·A (行の組)。z·h = n·z′、z′_i = z·A_i
        long[] zp = [.. A.Select(a => zu * a[0] + zv * a[1] + zw * a[2])];
        long unit = Math.Abs(IntegerLattice.ExtGcd(IntegerLattice.ExtGcd(zp[0], zp[1]).Gcd, zp[2]).Gcd);
        long u = zp[0] / unit, v = zp[1] / unit, w = zp[2] / unit;
        // n の空間で、u n₁ + v n₂ + w n₃ = 0 の整数の基底 (n1, n2) と、= 1 の n3 (拡張ユークリッド)。n1 × n2 = (u, v, w)
        long[] n1, n2, n3;
        long g1 = IntegerLattice.ExtGcd(u, v).Gcd;
        if (g1 == 0) { n1 = [1, 0, 0]; n2 = [0, 1, 0]; n3 = [0, 0, w]; } // u = v = 0 → w = ±1
        else
        {
            long up = u / g1, vp = v / g1;
            var (_, al, be) = IntegerLattice.ExtGcd(up, vp); // up·al + vp·be = 1
            var (_, x, y) = IntegerLattice.ExtGcd(g1, w); // g1·x + w·y = 1 (gcd(g1, w) = 1)
            n1 = [vp, -up, 0]; n2 = [w * al, w * be, -g1]; n3 = [al * x, be * x, y];
        }
        long[] ToHkl(long[] n) => [n[0] * A[0][0] + n[1] * A[1][0] + n[2] * A[2][0], n[0] * A[0][1] + n[1] * A[1][1] + n[2] * A[2][1], n[0] * A[0][2] + n[1] * A[1][2] + n[2] * A[2][2]];
        long[] h1 = ToHkl(n1), h2 = ToHkl(n2), h3 = ToHkl(n3);

        var mat = baseRotation * crystal.MatrixInverseTransposed;
        (double X, double Y) Proj(long[] h) => (mat.E11 * h[0] + mat.E12 * h[1] + mat.E13 * h[2], mat.E21 * h[0] + mat.E22 * h[1] + mat.E23 * h[2]);
        static double Dot((double X, double Y) a, (double X, double Y) b) => a.X * b.X + a.Y * b.Y;
        static long[] Sub(long[] a, long[] b, long m) => [a[0] - m * b[0], a[1] - m * b[1], a[2] - m * b[2]];
        // ZOLZ の基底の簡約 (Lagrange–Gauss)。h1・h2 も同じ整数の操作で更新する
        var b1 = Proj(h1); var b2 = Proj(h2);
        for (int iter = 0; iter < 1000; iter++)
        {
            if (Dot(b1, b1) > Dot(b2, b2) * (1 + 1e-12)) { (b1, b2) = (b2, b1); (h1, h2) = (h2, h1); }
            long mu = (long)Math.Round(Dot(b1, b2) / Dot(b1, b1));
            if (mu == 0) break;
            h2 = Sub(h2, h1, mu); b2 = Proj(h2);
        }
        if (b1.X * b2.Y - b1.Y * b2.X < 0) { h2 = [-h2[0], -h2[1], -h2[2]]; b2 = Proj(h2); } // 右手系にそろえる
        double det2 = b1.X * b2.Y - b1.Y * b2.X;
        if (!(Math.Abs(det2) > 0)) throw new InvalidOperationException("The projected ZOLZ basis is degenerate.");
        // c = B⁻¹ b3 を (−½, ½] へ (h3 に ZOLZ を足しても z·h3 は変わらない)
        var b3 = Proj(h3);
        double c1 = (b3.X * b2.Y - b3.Y * b2.X) / det2, c2 = (b1.X * b3.Y - b1.Y * b3.X) / det2;
        long r1 = (long)Math.Ceiling(c1 - 0.5), r2 = (long)Math.Ceiling(c2 - 0.5);
        h3 = Sub(Sub(h3, h1, r1), h2, r2); b3 = Proj(h3); c1 -= r1; c2 -= r2;
        static (int Num, int Den)? Rational(double c)
        {
            for (int q = 1; q <= MaxDenominator; q++)
            {
                double p = Math.Round(c * q);
                if (Math.Abs(c * q - p) <= 1e-9 * q) return ((int)p, q); // 最小の q = 既約
            }
            return null;
        }
        var c1r = Rational(c1); var c2r = Rational(c2);

        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(voltage);
        double hMax = Math.Sin(requestedStep) / lambda, kc = Math.Sin(convergenceAngle) / lambda;
        double len1 = Math.Sqrt(Dot(b1, b1)), len2 = Math.Sqrt(Dot(b2, b2));
        int m1 = Math.Max(1, (int)Math.Ceiling(len1 / hMax * (1 - 1e-12))), m2 = Math.Max(1, (int)Math.Ceiling(len2 / hMax * (1 - 1e-12)));
        int a1 = m1, a2 = m2;
        bool aligned = false;
        if (c1r is { } x1 && c2r is { } x2)
        {
            int t1 = (m1 + x1.Den - 1) / x1.Den * x1.Den, t2 = (m2 + x2.Den - 1) / x2.Den * x2.Den;
            if ((double)t1 * t2 <= maxGrowth * m1 * m2) { a1 = t1; a2 = t2; aligned = true; }
        }

        // 格子点: |K| ≤ R (K = i e1 + j e2)。範囲は双対の基底の長さから
        (double X, double Y) e1 = (b1.X / a1, b1.Y / a1), e2 = (b2.X / a2, b2.Y / a2);
        double detE = e1.X * e2.Y - e1.Y * e2.X;
        double f1 = Math.Sqrt(e2.X * e2.X + e2.Y * e2.Y) / Math.Abs(detE), f2 = Math.Sqrt(e1.X * e1.X + e1.Y * e1.Y) / Math.Abs(detE); // |i| ≤ R·|f1|、|j| ≤ R·|f2|
        double R = kc + extraRadius, tol = 1e-12;
        int iMax = (int)Math.Ceiling(R * f1) + 1, jMax = (int)Math.Ceiling(R * f2) + 1;
        // if ((2.0 * iMax + 1) * (2.0 * jMax + 1) > 5e7) throw new ArgumentOutOfRangeException(nameof(requestedStep), "Too many directions for the requested step."); // 261220Cl 変更前 (方向 1 つに約 100 バイトの一覧を作るので、数 GB になりえた)
        if ((2.0 * iMax + 1) * (2.0 * jMax + 1) > 6e6) throw new ArgumentOutOfRangeException(nameof(requestedStep), "Too many directions for the requested step.");
        var points = new List<(int, int)>(); var dirs = new List<Vector3DBase>(); var inc = new List<bool>();
        for (int j = -jMax; j <= jMax; j++)
            for (int i = -iMax; i <= iMax; i++)
            {
                double kx = i * e1.X + j * e2.X, ky = i * e1.Y + j * e2.Y, k2 = kx * kx + ky * ky;
                if (k2 > R * R * (1 + tol)) continue;
                double sx = lambda * kx, sy = lambda * ky;
                points.Add((i, j));
                dirs.Add(new Vector3DBase(sx, sy, -Math.Sqrt(Math.Max(0, 1 - sx * sx - sy * sy))));
                inc.Add(k2 <= kc * kc * (1 + tol));
            }

        // 剰余類: 格子の座標での結合の格子 (m1, 0)・(0, m2)・(m1 c1, m2 c2) (HOLZ を乗せたときだけ) を法とする
        var cg = new List<(int, int, int)> { (a1, 0, 0), (0, a2, 0) };
        if (aligned) cg.Add((a1 / c1r!.Value.Den * c1r.Value.Num, a2 / c2r!.Value.Den * c2r.Value.Num, 0));
        var cb = IntegerSublattice.HermiteBasis(cg);
        var cosetIndex = new Dictionary<(long, long), int>();
        var coset = points.Select(p => { var key = IntegerSublattice.Reduce2(cb, p.Item1, p.Item2); if (!cosetIndex.TryGetValue(key, out var n)) cosetIndex[key] = n = cosetIndex.Count; return n; }).ToArray();

        // 指数 → (n1, n2, l) の逆行列 (余因子 / 行列式)。列 = h1, h2, h3
        long[,] Hm = { { h1[0], h2[0], h3[0] }, { h1[1], h2[1], h3[1] }, { h1[2], h2[2], h3[2] } };
        long det = Hm[0, 0] * (Hm[1, 1] * Hm[2, 2] - Hm[1, 2] * Hm[2, 1]) - Hm[0, 1] * (Hm[1, 0] * Hm[2, 2] - Hm[1, 2] * Hm[2, 0]) + Hm[0, 2] * (Hm[1, 0] * Hm[2, 1] - Hm[1, 1] * Hm[2, 0]);
        if (det == 0) throw new InvalidOperationException("The integer basis is singular.");
        (long, long, long) Cof(int r) // 逆行列の r 行 × det = 余因子行列の転置の r 行
        {
            long C(int i, int j) { int i1 = (i + 1) % 3, i2 = (i + 2) % 3, j1 = (j + 1) % 3, j2 = (j + 2) % 3; return Hm[i1, j1] * Hm[i2, j2] - Hm[i1, j2] * Hm[i2, j1]; }
            return (C(0, r), C(1, r), C(2, r));
        }

        return new StemDirectionGrid
        {
            Zone = (zu, zv, zw), Centering = centering, LayerUnit = (int)unit,
            H1 = ((int)h1[0], (int)h1[1], (int)h1[2]), H2 = ((int)h2[0], (int)h2[1], (int)h2[2]), H3 = ((int)h3[0], (int)h3[1], (int)h3[2]),
            B1 = b1, B2 = b2, B3 = b3, C = (c1, c2), C1Rational = c1r, C2Rational = c2r,
            M1 = a1, M2 = a2, M1Requested = m1, M2Requested = m2, HolzAligned = aligned,
            Wavelength = lambda, ConvergenceAngle = convergenceAngle, RequestedStep = requestedStep,
            Points = [.. points], Directions = [.. dirs], Incident = [.. inc], Coset = coset, CosetCount = cosetIndex.Count,
            index = points.Select((p, n) => (p, n)).ToDictionary(x => x.p, x => x.n),
            inverseNumerator = [Cof(0), Cof(1), Cof(2)], determinant = det,
        };
    }
}
