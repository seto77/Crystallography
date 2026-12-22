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
    /// <summary>収束の円の中 (|K| ≤ sin α / λ、丸めの幅 1e-12 を含む) の点か。261222Cl 変更: LensWeights の格子では、重みが正の点 (中心が円の少し外の点も入る)</summary>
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

    /// <summary>261222Cl 追加: レンズの重みを使う格子か。
    /// <para>走査透過電子顕微鏡の像の Fourier 係数 I(q) は、入射の方向 K と K+q がどちらも収束の円の中にある領域 (2 つの円の重なり。レンズ形) の積分である。
    /// 格子点が円の中かどうかだけで数えると、円の縁の凹凸のために、刻みに比例して不規則に振れる誤差が残る。
    /// そこで、点 K を「K に最も近い領域」(方向の格子のウィグナー・ザイツセル) の代表とみなし、組 (K, K+q) に、セルのうち両方が円の中に入る面積の割合を掛ける。</para>
    /// <para>ウィグナー・ザイツセルは格子だけで決まり、格子を保つ回転・鏡映でそのまま重なる。基底 e₁・e₂ の平行四辺形のセルは、六方の格子の 3 回・6 回の回転で重ならないので、
    /// 対称で移り合う組の重みが違ってしまい、代表だけを解いて写すことができない。</para></summary>
    public bool LensWeights { get; private init; }
    /// <summary>261222Cl 追加: 格子点の重み = セルのうち収束の円の中に入る面積の割合 (0〜1)。LensWeights でなければ、入射の点が 1</summary>
    public double[] Weight { get; private init; } = [];
    /// <summary>261222Cl 追加: 重みの和 (像を割る数。LensWeights でなければ入射の方向の数と同じ)</summary>
    public double IncidentWeight => Weight.Sum();
    /// <summary>261222Cl 追加: 入射の点の |K| の最大 (nm⁻¹)。LensWeights では、収束の円の半径よりセルの外接円の半径まで大きくなりうる</summary>
    public double IncidentRadius { get; private init; }
    /// <summary>261222Cl 追加: これ以下の重みは 0 とみなす。円の縁がセルの角をかすめる点が、丸めのために、対称で移り合う相手と違う側に入るのを防ぐ</summary>
    private const double NegligibleWeight = 1e-9;
    private DirectionCell cell = new((1, 0), (0, 1));
    private double aperture;

    /// <summary>261222Cl 追加: 入射の組 (格子点の番号 a・b、q = K_b − K_a) の重み。(a, b) と (b, a) は同じ値で、a = b なら <see cref="Weight"/></summary>
    public double PairWeight(int a, int b)
    {
        if (!(Weight[a] > 0 && Weight[b] > 0)) return 0;
        if (!LensWeights) return 1;
        if (a == b) return Weight[a];
        if (a > b) (a, b) = (b, a); // 引数の順で丸めが変わらないように
        return cell.Overlap([Disc(PointAt(Points[a].I, Points[a].J), aperture), Disc(PointAt(Points[b].I, Points[b].J), aperture)]);
    }

    /// <summary>261222Cl 追加: 格子の座標 (i, j) の面内の波数 (nm⁻¹)</summary>
    public (double X, double Y) PointAt(int i, int j) { var (e1, e2) = (E1, E2); return (i * e1.X + j * e2.X, i * e1.Y + j * e2.Y); }

    private static (double X, double Y, double R) Disc((double X, double Y) p, double radius) => (p.X, p.Y, radius);

    /// <summary>261222Cl 追加 (LensWeights の格子だけ): 出口の横の波数 p のセルのうち、検出器の環 inner ≤ |p′| &lt; outer (nm⁻¹) に入る面積の割合 (0〜1)。
    /// 検出器の縁も、収束の円の縁と同じように面積で数える (点が中かどうかで数えると、縁の凹凸の誤差が残る)</summary>
    public double DetectorShare((double X, double Y) p, double inner, double outer)
        => Math.Max(0, cell.Overlap([Disc(p, outer)]) - cell.Overlap([Disc(p, inner)]));

    /// <summary>261222Cl 追加 (LensWeights の格子だけ): 入射の組 (a, b) が、どちらも p に出て干渉するときの重み = セルのうち、a・b が収束の円の中、p が検出器の環の中にある面積の割合。
    /// 縁にかからなければ <see cref="PairWeight"/> × <see cref="DetectorShare"/> と同じ。検出器の縁が収束の円の縁に重なるとき (明視野 0〜α、環状明視野 α/2〜α) は、積ではなくこの値でないと、
    /// 円の縁の方向を検出器の外と数えて像が暗くなる</summary>
    public double DetectorWeight(int a, int b, (double X, double Y) p, double inner, double outer)
    {
        if (a > b) (a, b) = (b, a);
        var (discA, discB) = (Disc(PointAt(Points[a].I, Points[a].J), aperture), Disc(PointAt(Points[b].I, Points[b].J), aperture));
        return Math.Max(0, cell.Overlap([discA, discB, Disc(p, outer)]) - cell.Overlap([discA, discB, Disc(p, inner)]));
    }

    /// <summary>261222Cl 追加 (LensWeights の格子だけ): 試料が無いとき (真空) に検出器の環に入る入射電子の割合と、検出器にかかる入射方向の数。
    /// 数は、方向そのものが環の中にあるかではなく、そのセルが環にかかるかで数える (割合が 0 のときだけ 0 になる)</summary>
    public (double Share, int Count) Vacuum(double inner, double outer)
    {
        double sum = 0; int count = 0;
        for (int n = 0; n < Points.Length; n++)
            if (Weight[n] > 0 && DetectorWeight(n, n, PointAt(Points[n].I, Points[n].J), inner, outer) is var w && w > NegligibleWeight) { sum += w; count++; }
        return (sum / IncidentWeight, count);
    }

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

    /// <summary>261222Cl 追加: 結果の記録に残す 1 行 (使った方向の数と格子)。2 つの方法で同じ文</summary>
    public string RunText => FormattableString.Invariant($"{IncidentCount} directions on the projected reciprocal lattice ({M1} x {M2} per cell, K+q on the grid{(LensWeights ? ", aperture overlap weighted, detector edges by area" : "")})");

    /// <summary>要約 (例 "zone [1 1 0] (F), b1 3.19 b2 3.19 nm⁻¹ at 70.5°, c = (1/2, 0), m = 6 x 6, aligned (HOLZ on grid), 1234 directions (1234 incident), 18 groups of incident directions, step 0.31 mrad")</summary>
    public string Summary()
    {
        static string R((int Num, int Den)? r, double v) => r is { } x ? (x.Den == 1 ? $"{x.Num}" : $"{x.Num}/{x.Den}") : v.ToString("g6");
        double l1 = Math.Sqrt(B1.X * B1.X + B1.Y * B1.Y), l2 = Math.Sqrt(B2.X * B2.X + B2.Y * B2.Y);
        double ang = Math.Acos(Math.Clamp((B1.X * B2.X + B1.Y * B2.Y) / (l1 * l2), -1, 1)) * 180 / Math.PI;
        return $"zone [{Zone.U} {Zone.V} {Zone.W}] ({Centering}), b1 {l1:g4} b2 {l2:g4} nm^-1 at {ang:f1} deg, c = ({R(C1Rational, C.C1)}, {R(C2Rational, C.C2)}), " +
            $"m = {M1} x {M2}{(M1 != M1Requested || M2 != M2Requested ? $" (requested {M1Requested} x {M2Requested})" : "")}, " +
            $"{(HolzAligned ? "aligned (HOLZ on grid)" : "partially aligned (ZOLZ on grid)")}, {Points.Length} directions ({IncidentCount} incident), {CosetCount} groups of incident directions, " +
            $"step {EffectiveStep * 1e3:g4} mrad (requested ≤ {RequestedStep * 1e3:g4}){(LensWeights ? ", aperture overlap weighted, detector edges by area" : "")}"; // 261222Cl 変更: 重みの有無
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
    /// <param name="lensWeights">261222Cl 追加: レンズの重みを使う (<see cref="LensWeights"/>)。セルが収束の円にかかる点は、中心が円の外でも入射の方向に入れる</param>
    public static StemDirectionGrid? Create(Crystal crystal, Matrix3D baseRotation, double voltage, double convergenceAngle, double requestedStep,
        double extraRadius = 0, double maxGrowth = 1.5, (int U, int V, int W)? zone = null, bool lensWeights = false) // 261222Cl 変更: lensWeights を追加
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
        // double R = kc + extraRadius, tol = 1e-12; // 261222Cl 変更前
        var cell = new DirectionCell(e1, e2); // 261222Cl 追加
        double R = kc + (lensWeights ? Math.Max(extraRadius, cell.Radius) : extraRadius), tol = 1e-12, outside = kc + extraRadius, incidentRadius = 0; // 261222Cl 変更: 重みを使うなら、セルが円にかかる点まで調べる
        int iMax = (int)Math.Ceiling(R * f1) + 1, jMax = (int)Math.Ceiling(R * f2) + 1;
        // if ((2.0 * iMax + 1) * (2.0 * jMax + 1) > 5e7) throw new ArgumentOutOfRangeException(nameof(requestedStep), "Too many directions for the requested step."); // 261220Cl 変更前 (方向 1 つに約 100 バイトの一覧を作るので、数 GB になりえた)
        if ((2.0 * iMax + 1) * (2.0 * jMax + 1) > 6e6) throw new ArgumentOutOfRangeException(nameof(requestedStep), "Too many directions for the requested step.");
        var points = new List<(int, int)>(); var dirs = new List<Vector3DBase>(); var inc = new List<bool>(); var weights = new List<double>(); // 261222Cl 変更: weights を追加
        for (int j = -jMax; j <= jMax; j++)
            for (int i = -iMax; i <= iMax; i++)
            {
                double kx = i * e1.X + j * e2.X, ky = i * e1.Y + j * e2.Y, k2 = kx * kx + ky * ky;
                if (k2 > R * R * (1 + tol)) continue;
                // 261222Cl 追加: 重み。0 の点は、extraRadius で広げた範囲の中だけ残す
                double weight = lensWeights ? cell.Overlap([(kx, ky, kc)]) : k2 <= kc * kc * (1 + tol) ? 1 : 0;
                if (weight <= NegligibleWeight) { if (k2 > outside * outside * (1 + tol)) continue; weight = 0; }
                if (weight > 0) incidentRadius = Math.Max(incidentRadius, Math.Sqrt(k2));
                double sx = lambda * kx, sy = lambda * ky;
                points.Add((i, j));
                dirs.Add(new Vector3DBase(sx, sy, -Math.Sqrt(Math.Max(0, 1 - sx * sx - sy * sy))));
                // inc.Add(k2 <= kc * kc * (1 + tol)); // 261222Cl 変更前
                inc.Add(weight > 0); weights.Add(weight); // 261222Cl 変更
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
            LensWeights = lensWeights, Weight = [.. weights], IncidentRadius = incidentRadius, cell = cell, aperture = kc, // 261222Cl 追加
            index = points.Select((p, n) => (p, n)).ToDictionary(x => x.p, x => x.n),
            inverseNumerator = [Cof(0), Cof(1), Cof(2)], determinant = det,
        };
    }
}

/// <summary>261222Cl 追加: 平面の格子のウィグナー・ザイツセル (原点に最も近い領域。4 角形か 6 角形) と、それを動かしたものが円の中に入る面積。
/// <para>面積は解析的に求める (求積の誤差が無い)。すべての格子点で足すと、2 つの円の重なり (レンズ形) の面積に丸めの範囲で一致する。</para></summary>
internal sealed class DirectionCell
{
    private readonly (double X, double Y)[] corner; // 反時計回り
    /// <summary>セルの面積 (= |e₁ × e₂|)</summary>
    internal double Area { get; }
    /// <summary>外接円の半径</summary>
    internal double Radius { get; }
    internal int CornerCount => corner.Length;

    internal DirectionCell((double X, double Y) e1, (double X, double Y) e2)
    {
        static double Dot((double X, double Y) a, (double X, double Y) b) => a.X * b.X + a.Y * b.Y;
        // 基底の簡約 (Lagrange–Gauss)。簡約した基底なら、隣は ±a・±b・±(a + b)・±(a − b) だけで足りる
        var (a, b) = (e1, e2);
        for (int iter = 0; iter < 1000; iter++)
        {
            if (Dot(a, a) > Dot(b, b)) (a, b) = (b, a);
            double mu = Math.Round(Dot(a, b) / Dot(a, a));
            if (mu == 0) break;
            b = (b.X - mu * a.X, b.Y - mu * a.Y);
        }
        double size = 4 * Math.Sqrt(Dot(b, b));
        List<(double X, double Y)> polygon = [(-size, -size), (size, -size), (size, size), (-size, size)];
        for (int i = -1; i <= 1; i++)
            for (int j = -1; j <= 1; j++)
            {
                if (i == 0 && j == 0) continue;
                (double X, double Y) v = (i * a.X + j * b.X, i * a.Y + j * b.Y); // 隣の格子点 v より原点に近い側 (p·v ≤ |v|²/2) を残す
                double half = Dot(v, v) / 2, tol = 1e-12 * half; // 直交する格子では、対角の隣の線が角をちょうど通る。角を二重に作らない
                var next = new List<(double X, double Y)>();
                for (int n = 0; n < polygon.Count; n++)
                {
                    var p = polygon[n]; var q = polygon[(n + 1) % polygon.Count];
                    double dp = Dot(p, v) - half, dq = Dot(q, v) - half;
                    if (dp <= tol) next.Add(p);
                    if (dp < -tol && dq > tol || dp > tol && dq < -tol) { double t = dp / (dp - dq); next.Add((p.X + t * (q.X - p.X), p.Y + t * (q.Y - p.Y))); }
                }
                polygon = next;
            }
        corner = [.. polygon];
        Radius = corner.Max(p => Math.Sqrt(Dot(p, p)));
        for (int n = 0; n < corner.Length; n++) { var (p, q) = (corner[n], corner[(n + 1) % corner.Length]); Area += (p.X * q.Y - p.Y * q.X) / 2; }
    }

    /// <summary>セルの点 κ のうち、すべての円について、円の中心から見た位置 (X, Y) + κ が半径 R の円の中に入るものの面積の、セルの面積に対する割合 (0〜1)。
    /// <para>セルの座標で見ると、中心が −(X, Y) の円たちとセルの共通部分なので、その縁 (セルの辺と円弧) に沿って面積を足す (Green の定理)。</para></summary>
    internal double Overlap(ReadOnlySpan<(double X, double Y, double R)> discs)
    {
        const double Same = 1e-9; // 中心と半径がこの割合の範囲で同じ円は 1 つとみなす (円弧を二重に数えない)
        const double Touch = 1e-12; // 円と辺・円と円が、この割合の範囲で接しているだけなら、交わらないとみなす
        Span<(double X, double Y, double R)> disc = stackalloc (double, double, double)[discs.Length]; int count = 0;
        foreach (var (x, y, r) in discs)
        {
            double distance = Math.Sqrt(x * x + y * y);
            if (!(r > 0) || distance - Radius >= r) return 0; // セルが円の外
            if (distance + Radius <= r) continue; // セルが円の中: 何も切らない
            bool known = false;
            for (int k = 0; k < count && !known; k++) known = Math.Abs(disc[k].X + x) + Math.Abs(disc[k].Y + y) + Math.Abs(disc[k].R - r) <= Same * r;
            if (!known) disc[count++] = (-x, -y, r);
        }
        if (count == 0) return 1;

        int n = corner.Length; double sum = 0;
        // 辺が円と交わる位置 (p + t d の t)
        static bool Cross((double X, double Y) p, (double X, double Y) q, (double X, double Y, double R) c, out double t0, out double t1)
        {
            double dx = q.X - p.X, dy = q.Y - p.Y, x = p.X - c.X, y = p.Y - c.Y, l2 = dx * dx + dy * dy, half = x * dx + y * dy, disc = half * half - l2 * (x * x + y * y - c.R * c.R);
            (t0, t1) = (0, 0);
            if (disc <= Touch * l2 * c.R * c.R) return false; // 261222Cl 変更: 旧 disc <= 0。接しているだけのときの、丸めで決まる短い弦を交点にしない (切り落とす面積は R² の 1e-18 の程度)
            double root = Math.Sqrt(disc); (t0, t1) = ((-half - root) / l2, (-half + root) / l2);
            return true;
        }
        // セルの辺のうち、どの円の中にも入る部分
        for (int e = 0; e < n; e++)
        {
            var (p, q) = (corner[e], corner[(e + 1) % n]); double lo = 0, hi = 1;
            for (int c = 0; c < count; c++)
                if (Cross(p, q, disc[c], out var t0, out var t1)) (lo, hi) = (Math.Max(lo, t0), Math.Min(hi, t1)); else { hi = lo; break; }
            if (hi > lo) sum += (hi - lo) * (p.X * q.Y - p.Y * q.X) / 2;
        }
        // 円弧のうち、セルの中で、ほかの円の中にも入る部分。辺・ほかの円との交点で分け、間の弧ごとに中か外かを判定する。
        // 261222Cl 変更: 弧の 1 点だけで見ると、円がセルの辺 (またはほかの円) にちょうど接していて、その点が接点のとき、丸めで中にも外にもなる (収束の円の端が逆格子の中点に来る条件で、
        // 重みの和が 1〜14 % ずれた)。等間隔でない 3 点のうち、境界から最も離れた点で決める (1 つの弧は、接点を除いて全体が中か外なので、境界から離れた点の答えが正しい)
        Span<double> angle = stackalloc double[2 * 8 + 2 * discs.Length];
        for (int c = 0; c < count; c++)
        {
            var (ox, oy, r) = disc[c]; int cuts = 0;
            for (int e = 0; e < n; e++)
            {
                var (p, q) = (corner[e], corner[(e + 1) % n]);
                if (!Cross(p, q, disc[c], out var t0, out var t1)) continue;
                if (t0 is >= -1e-9 and <= 1 + 1e-9) angle[cuts++] = Math.Atan2(p.Y + t0 * (q.Y - p.Y) - oy, p.X + t0 * (q.X - p.X) - ox);
                if (t1 is >= -1e-9 and <= 1 + 1e-9) angle[cuts++] = Math.Atan2(p.Y + t1 * (q.Y - p.Y) - oy, p.X + t1 * (q.X - p.X) - ox);
            }
            for (int o = 0; o < count; o++)
            {
                if (o == c) continue;
                double dx = disc[o].X - ox, dy = disc[o].Y - oy, ro = disc[o].R, distance = Math.Sqrt(dx * dx + dy * dy);
                if (distance >= (r + ro) * (1 - Touch)) return 0; // 2 つの円が離れている
                if (distance <= Math.Abs(r - ro) + Touch * (r + ro)) continue; // 片方がもう片方を含む (交点なし)
                double open = Math.Acos(Math.Clamp((distance * distance + r * r - ro * ro) / (2 * distance * r), -1, 1)), toward = Math.Atan2(dy, dx);
                angle[cuts++] = Math.IEEERemainder(toward + open, 2 * Math.PI); angle[cuts++] = Math.IEEERemainder(toward - open, 2 * Math.PI);
            }
            if (cuts == 0) angle[cuts++] = 0; // 交点が無い: 円全体がセルとほかの円の中か、外
            var cut = angle[..cuts]; cut.Sort();
            for (int k = 0; k < cuts; k++)
            {
                double from = cut[k], to = k + 1 < cuts ? cut[k + 1] : cut[0] + 2 * Math.PI, span = to - from, decisive = 0;
                if (span <= 0) continue;
                for (int s = 0; s < 3; s++)
                {
                    double at = from + span * (s == 0 ? 0.31 : s == 1 ? 0.5 : 0.72), mx = ox + r * Math.Cos(at), my = oy + r * Math.Sin(at), margin = double.PositiveInfinity; // 境界までの距離 (中が正)
                    for (int e = 0; e < n; e++)
                    {
                        var (p, q) = (corner[e], corner[(e + 1) % n]); double dx = q.X - p.X, dy = q.Y - p.Y;
                        margin = Math.Min(margin, (dx * (my - p.Y) - dy * (mx - p.X)) / Math.Sqrt(dx * dx + dy * dy));
                    }
                    for (int o = 0; o < count; o++)
                        if (o != c) margin = Math.Min(margin, disc[o].R - Math.Sqrt((mx - disc[o].X) * (mx - disc[o].X) + (my - disc[o].Y) * (my - disc[o].Y)));
                    if (Math.Abs(margin) > Math.Abs(decisive)) decisive = margin;
                }
                if (!(decisive > 0)) continue;
                double x0 = ox + r * Math.Cos(from), y0 = oy + r * Math.Sin(from), x1 = ox + r * Math.Cos(to), y1 = oy + r * Math.Sin(to);
                sum += (x0 * y1 - y0 * x1) / 2 + r * r * (span - Math.Sin(span)) / 2; // 弦までの三角形 + 弓形
            }
        }
        return Math.Clamp(sum / Area, 0, 1);
    }
}
