using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using MathNet.Numerics.Integration;

namespace Crystallography;

/// <summary>261224Cl 新規: 補間の核 2 J₁(x)/x、x = 2π·Reach·d (半径 Reach の円の Fourier 変換) の表。補間の行列はほとんど特異 (固有値の下限が 1e-6 ほど) なので、表の誤差はそれよりずっと小さくする (3 次の補間で 1e-13 以下)</summary>
internal sealed class JincTable
{
    const int Fine = 256; readonly double scale; readonly double[] value, slope;
    /// <param name="reach">円の半径 (nm)</param>
    /// <param name="widest">引数 d の上限 (nm⁻¹)</param>
    public JincTable(double reach, double widest, ParallelOptions options)
    {
        scale = 2 * Math.PI * reach * Fine; int n = (int)Math.Ceiling(scale * widest) + 3; (value, slope) = (new double[n], new double[n]); value[0] = 1;
        Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(1, n), options, range => { for (int i = range.Item1; i < range.Item2; i++) { double x = i / (double)Fine; var j = BetheMethod.BesselJs(2, x); value[i] = 2 * j[1] / x; slope[i] = -2 * j[2] / x / Fine; } });
    }
    public double this[double d] { get { double u = d * scale; int i = (int)u; u -= i; double v = 1 - u; return v * v * (1 + 2 * u) * value[i] + u * u * (1 + 2 * v) * value[i + 1] + u * v * (v * slope[i] - u * slope[i + 1]); } }
}

/// <summary>261224Cl 新規: 収束した入射の波を、粗い方向の格子の点 (節点) だけで解いた結果から組み立てるための重み。
/// <para>像の Fourier 成分は F(Q) = ∫ L(κ − Q) L*(κ) B(κ, κ − Q) d²κ (積分は、2 つの方向がどちらも収束の円に入る範囲)。L はレンズの位相で細かく振動しうるが、結晶の中の計算から来る B は、Q を決めれば κ についてなめらかに変わる
/// (Fourier 変換が、半径 Reach ほどの円の中に収まる。散らす原子に届く波が、表面のその範囲から来るため)。そこで B を節点の値から補間し、積分をあらかじめ済ませて、F(Q) = Σ_節点 V_Q(節点) B(節点, 節点 − Q) の重み V にしておく。
/// レンズと絞りの縁は正確に積分されるので、方向の刻みによるプローブの折り返しは起こらない。</para>
/// <para>深さ z まで自由に進む波の B は e^{−2πi z (s(κ) − s(κ − Q))} の位相を持ち、κ について λzQ の速さで振動する。原子の列に沿って進む波には、この位相が無い。
/// そこで、厚さの半分だけ進んだ面を位相の基準にして (B から位相を抜き、同じ位相をレンズの因子に入れる)、どちらの波でも振動の速さを λtQ/2 以下にしておく。</para></summary>
internal sealed class StemLensNodes
{
    public readonly StemIncidentGrid Grid; public readonly double Reach, Spacing; public readonly int H1, K1, Wide; readonly Complex[]?[][] v; // [焦点][Q][節点 κ]
    public int Harmonics { get; }
    /// <summary>重みを作る手間 (浮動小数点の演算の数) と、Q を 1 つ解くのに要るメモリ (byte) の目安</summary>
    public double Work => solve.Sum(q => { double n = Own(q.H, q.K).Length; return n * n * n / 3; }); public double Bytes => 8.0 * Grid.Points.Length * Grid.Points.Length;
    readonly StemStack stack; readonly double aperture, floor; readonly double[] defocuses; readonly StemStack.Operation[] symmetry; readonly Func<(double X, double Y), (double X, double Y), double, Complex>? lens; readonly double middle; readonly Complex[] turn; readonly Dictionary<(int, int), int> index = []; readonly (int H, int K)[] solve; // solve = 解く Q (対称操作と符号の反転で移り合うものは 1 つだけ)

    /// <param name="aperture">収束の円の半径 (nm⁻¹)</param>
    /// <param name="spacing">節点の間隔の上限 (nm⁻¹)</param>
    /// <param name="middle">位相の基準にする面の深さ (nm)</param>
    public StemLensNodes(StemStack stack, double aperture, double spacing, StemStack.Operation[] symmetry, double[] defocuses, Func<(double X, double Y), (double X, double Y), double, Complex>? lens, double share = 0.75, double margin = 1.5, double floor = 1e-6, double middle = 0)
    {
        (this.stack, this.aperture, this.floor, this.defocuses, this.symmetry, this.lens, this.middle) = (stack, aperture, floor, defocuses, symmetry, lens, middle); int m1 = Math.Max(1, (int)Math.Ceiling(1 / (stack.Width.Across1 * spacing) - 1e-9)), m2 = Math.Max(1, (int)Math.Ceiling(1 / (stack.Width.Across2 * spacing) - 1e-9)); if (!symmetry.All(g => g.Fits(m1, m2))) m1 = m2 = Math.Max(m1, m2);
        double Length((double X, double Y) b) => Math.Sqrt(b.X * b.X + b.Y * b.Y); double h = Spacing = Math.Max(Length(stack.B1) / m1, Length(stack.B2) / m2); Reach = share / 2 / h;
        Grid = new(stack, aperture, m1, m2, margin * h); int n = Grid.Points.Length, nf = defocuses.Length; H1 = (int)(2 * aperture * Length(stack.A1)) + 1; K1 = (int)(2 * aperture * Length(stack.A2)) + 1; Wide = 2 * K1 + 1; int all = (2 * H1 + 1) * Wide;
        v = [.. Enumerable.Range(0, nf).Select(_ => new Complex[]?[all])]; for (int i = 0; i < n; i++) index[Grid.Points[i]] = i; turn = [.. Grid.Q.Select(q => Complex.FromPolarCoordinates(1, 2 * Math.PI * middle * stack.Rate(q.X, q.Y)))];
        var list = new List<(int H, int K)>(); for (int i = 0; i <= H1; i++) for (int j = -K1; j <= K1; j++) if (i > 0 || j >= 0) { double x = i * stack.B1.X + j * stack.B2.X, y = i * stack.B1.Y + j * stack.B2.Y; if (x * x + y * y < 4 * aperture * aperture * (1 - 1e-9) && stack.Common(i, j)) list.Add((i, j)); /* 261225Cl 変更: 像に足さない成分の重みは作らない */ } Harmonics = 2 * list.Count - 1;
        solve = [.. list.Where(q => symmetry.All(g => { var (a, b) = g.Wave(q.H, q.K); return (a > 0 || a == 0 && b >= 0 ? (a, b) : (-a, -b)).CompareTo(q) >= 0; }))];
    }
    /// <summary>差が Q = h B₁ + k B₂ の節点の対 (κ, κ − Q) の、κ の側の番号</summary>
    int[] Own(int h, int k) => [.. Enumerable.Range(0, Grid.Points.Length).Where(i => index.ContainsKey((Grid.Points[i].I - h * Grid.M1, Grid.Points[i].J - k * Grid.M2)))];

    /// <summary>重みを計算する</summary>
    public void Solve(ParallelOptions options)
    {
        int n = Grid.Points.Length, nf = defocuses.Length, m1 = Grid.M1, m2 = Grid.M2; double reach = Reach; var center = stack.Center(aperture); double widest = Grid.Q.Max(q => Math.Sqrt((q.X - center.X) * (q.X - center.X) + (q.Y - center.Y) * (q.Y - center.Y)));
        var kernel = new JincTable(reach, 2 * widest + 1e-6, options); double Kernel(double x, double y) => kernel[Math.Sqrt(x * x + y * y)]; // 節点は収束の円より外まであるので、引数の上限は節点どうしの距離で決まる
        Parallel.ForEach(solve, new ParallelOptions { MaxDegreeOfParallelism = StemMultislice.Workers(options.MaxDegreeOfParallelism, 0, Bytes), CancellationToken = options.CancellationToken }, item =>
        {
            var (hh, kk) = item; double qx = hh * stack.B1.X + kk * stack.B2.X, qy = hh * stack.B1.Y + kk * stack.B2.Y, q = Math.Sqrt(qx * qx + qy * qy), half = q / 2, tall = Math.Sqrt(aperture * aperture - half * half); var (ex, ey) = q > 0 ? (qx / q, qy / q) : (1.0, 0.0);
            // 節点の対 (κ, κ − Q)。位置は 2 つの中点
            int[] own = Own(hh, kk); int count = own.Length; double[] px = [.. own.Select(i => Grid.Q[i].X - qx / 2 - center.X)], py = [.. own.Select(i => Grid.Q[i].Y - qy / 2 - center.Y)];
            var matrix = new double[count * count]; for (int i = 0; i < count; i++) { for (int j = 0; j < i; j++) matrix[i * count + j] = Kernel(px[i] - px[j], py[i] - py[j]); matrix[i * count + i] = 1 + floor; }
            Factor(matrix, count); var even = new double[count]; Array.Fill(even, 1); Solve(matrix, count, even); double unity = even.Sum();
            for (int f = 0; f < nf; f++)
            {
                double defocus = defocuses[f]; Complex Lens(double x, double y) { double kx = center.X + x * ex - y * ey, ky = center.Y + x * ey + y * ex; var free = middle == 0 ? 1 : Complex.FromPolarCoordinates(1, -2 * Math.PI * middle * (stack.Rate(kx + qx / 2, ky + qy / 2) - stack.Rate(kx - qx / 2, ky - qy / 2))); return lens == null ? free : free * lens(stack.Transverse((kx - qx / 2, ky - qy / 2)), stack.Transverse((kx + qx / 2, ky + qy / 2)), defocus); } // (x, y): 中点の座標 (x は Q の向き)
                // レンズの因子の位相の傾き (nm) から、積分の点の数を決める
                double slope = 0; for (int i = -4; i <= 4; i++) for (int j = -4; j <= 4; j++)
                        {
                            double y = tall * j / 4, room = Math.Max(Math.Sqrt(Math.Max(aperture * aperture - y * y, 0)) - half, 0), x = room * i / 4; const double d = 1e-3; Complex a = Lens(x - d, y), b = Lens(x + d, y), c = Lens(x, y - d), e = Lens(x, y + d);
                            slope = Math.Max(slope, Math.Max(a == 0 || b == 0 ? 0 : (b / a).Magnitude > 0 ? Math.Abs((b / a).Phase) : 0, c == 0 || e == 0 ? 0 : Math.Abs((e / c).Phase)) / (2 * Math.PI * 2 * d));
                        }
                { double L(double x) => Math.Log(Math.Max(Lens(x, 0).Magnitude, 1e-300)); const double d = 1e-3; slope += 1.08 * Math.Sqrt(Math.Max(2 * L(0) - L(d) - L(-d), 0)) / d; } // 色収差の包絡線 (Q の向きの Gauss 関数 e^{−a²x²/2}) の細さの分。a の 1.08 倍で、包絡線の Fourier 変換が 1e-10 まで落ちる
                int Count(double width) { double w = 2 * Math.PI * (reach + slope) * width; return 12 + (int)Math.Ceiling(w / 2 + 3 * Math.Cbrt(w)); } int nx = Count(aperture - half), ny = Count(tall * Math.PI / 2); // e^{iwx} (|x| ≤ 1) を積分しきる点の数。y = tall·sin φ と置くので、φ の側では最大で π/2 倍速く振動する (行列がほとんど特異なので、積分の誤差は 1e-10 ほどまで落としておく)
                var (rx, ry) = (new GaussLegendreRule(-1, 1, nx), new GaussLegendreRule(-Math.PI / 2, Math.PI / 2, ny));
                double[] re = new double[count], im = new double[count]; Complex whole = 0;
                for (int j = 0; j < ny; j++)
                {
                    double y = tall * Math.Sin(ry.Abscissas[j]), wy = tall * Math.Cos(ry.Abscissas[j]) * ry.Weights[j], room = Math.Sqrt(aperture * aperture - y * y) - half; if (!(room > 0)) continue;
                    for (int i = 0; i < nx; i++)
                    {
                        double x = room * rx.Abscissas[i]; var u = Lens(x, y) * (wy * room * rx.Weights[i] / (Math.PI * aperture * aperture)); double sx = x * ex - y * ey, sy = x * ey + y * ex; whole += u;
                        for (int c = 0; c < count; c++) { double g = Kernel(sx - px[c], sy - py[c]); re[c] += g * u.Real; im[c] += g * u.Imaginary; }
                    }
                }
                Solve(matrix, count, re); Solve(matrix, count, im);
                { double a = (whole.Real - re.Sum()) / unity, b = (whole.Imaginary - im.Sum()) / unity; for (int c = 0; c < count; c++) { re[c] += a * even[c]; im[c] += b * even[c]; } } // 値が一定の量は正確に積分する (収束角が節点の間隔より小さいときに効く)
                // 対称操作で移り合う Q へ写す: V_{SQ}(Sκ) = V_Q(κ)、V_{−Q}(κ − Q) = V_Q(κ)*
                foreach (var g in symmetry)
                {
                    var (h, k) = g.Wave(hh, kk); if (v[f][(h + H1) * Wide + k + K1] != null) continue; Complex[] plus = new Complex[n], minus = new Complex[n];
                    for (int c = 0; c < count; c++) { var (i, j) = g.Wave(Grid.Points[own[c]].I, Grid.Points[own[c]].J, m1, m2); plus[index[(i, j)]] = new(re[c], im[c]); minus[index[(i - h * m1, j - k * m2)]] = new(re[c], -im[c]); }
                    v[f][(h + H1) * Wide + k + K1] = plus; if ((h, k) != (0, 0)) v[f][(-h + H1) * Wide - k + K1] = minus;
                }
            }
        });
        var zero = Enumerable.Range(0, nf).Select(f => v[f][H1 * Wide + K1]!).First(); for (int i = 0; i < n; i++) Grid.Weight[i] = zero[i].Real; // 走査で平均した強度の重み
    }
    /// <summary>節点の対 (a, b) (差 = Q = κ_a − κ_b) の値 B_ab に掛ける重み。円の重ならない Q では 0</summary>
    public Complex this[int f, int a, int b]
    {
        get
        {
            var (pa, pb) = (Grid.Points[a], Grid.Points[b]); int h = (pa.I - pb.I) / Grid.M1, k = (pa.J - pb.J) / Grid.M2; return Math.Abs(h) > H1 || Math.Abs(k) > K1 ? 0 : (v[f][(h + H1) * Wide + k + K1]?[a] ?? 0) * turn[a] * Complex.Conjugate(turn[b]);
        }
    }

    /// <summary>対称な正の行列 (下の三角) の Cholesky 分解。列を 64 本ずつまとめ、すでに決まった列の分は、4 行 × 3 列ずつの内積で引く</summary>
    internal static unsafe void Factor(double[] matrix, int n)
    {
        const int block = 64; int w = Vector<double>.Count;
        fixed (double* a = matrix) for (int j0 = 0; j0 < n; j0 += block)
            {
                int j1 = Math.Min(j0 + block, n);
                if (j0 > 0) for (int i = j0; i < n; i += 4)
                    {
                        int ni = Math.Min(4, n - i); for (int c = j0; c < Math.Min(j1, i + ni); c += 3)
                        {
                            int nc = Math.Min(3, j1 - c);
                            if (ni == 4 && nc == 3)
                            {
                                double* x0 = a + (long)i * n, x1 = x0 + n, x2 = x1 + n, x3 = x2 + n, y0 = a + (long)c * n, y1 = y0 + n, y2 = y1 + n; Vector<double> s00 = default, s01 = default, s02 = default, s10 = default, s11 = default, s12 = default, s20 = default, s21 = default, s22 = default, s30 = default, s31 = default, s32 = default; int k = 0;
                                for (; k + w <= j0; k += w)
                                {
                                    Vector<double> u0 = Vector.Load(y0 + k), u1 = Vector.Load(y1 + k), u2 = Vector.Load(y2 + k), z = Vector.Load(x0 + k); s00 = Vector.FusedMultiplyAdd(z, u0, s00); s01 = Vector.FusedMultiplyAdd(z, u1, s01); s02 = Vector.FusedMultiplyAdd(z, u2, s02);
                                    z = Vector.Load(x1 + k); s10 = Vector.FusedMultiplyAdd(z, u0, s10); s11 = Vector.FusedMultiplyAdd(z, u1, s11); s12 = Vector.FusedMultiplyAdd(z, u2, s12); z = Vector.Load(x2 + k); s20 = Vector.FusedMultiplyAdd(z, u0, s20); s21 = Vector.FusedMultiplyAdd(z, u1, s21); s22 = Vector.FusedMultiplyAdd(z, u2, s22);
                                    z = Vector.Load(x3 + k); s30 = Vector.FusedMultiplyAdd(z, u0, s30); s31 = Vector.FusedMultiplyAdd(z, u1, s31); s32 = Vector.FusedMultiplyAdd(z, u2, s32);
                                } // 64 は Vector<double> の幅の倍数なので、余りは出ない
                                x0[c] -= Vector.Sum(s00); x0[c + 1] -= Vector.Sum(s01); x0[c + 2] -= Vector.Sum(s02); x1[c] -= Vector.Sum(s10); x1[c + 1] -= Vector.Sum(s11); x1[c + 2] -= Vector.Sum(s12); x2[c] -= Vector.Sum(s20); x2[c + 1] -= Vector.Sum(s21); x2[c + 2] -= Vector.Sum(s22); x3[c] -= Vector.Sum(s30); x3[c + 1] -= Vector.Sum(s31); x3[c + 2] -= Vector.Sum(s32);
                            }
                            else for (int x = i; x < i + ni; x++) for (int y = c; y < c + nc; y++) a[(long)x * n + y] -= Dot(new(a + (long)x * n, j0), new(a + (long)y * n, j0));
                        }
                    }
                for (int j = j0; j < j1; j++)
                {
                    double* row = a + (long)j * n; double d = row[j] - Dot(new(row + j0, j - j0), new(row + j0, j - j0)); if (!(d > 0)) d = 1e-12; d = Math.Sqrt(d); row[j] = d; for (int i = j + 1; i < n; i++) { double* x = a + (long)i * n; x[j] = (x[j] - Dot(new(x + j0, j - j0), new(row + j0, j - j0))) / d; }
                }
            }
    }
    internal static double Dot(ReadOnlySpan<double> x, ReadOnlySpan<double> y) { var s = Vector<double>.Zero; int w = Vector<double>.Count, i = 0; for (; i + w <= x.Length; i += w) s = Vector.FusedMultiplyAdd(new Vector<double>(x[i..]), new Vector<double>(y[i..]), s); double sum = Vector.Sum(s); for (; i < x.Length; i++) sum += x[i] * y[i]; return sum; }
    internal static void Solve(double[] a, int n, Span<double> b)
    {
        for (int i = 0; i < n; i++) b[i] = (b[i] - Dot(new(a, i * n, i), b[..i])) / a[i * n + i];
        for (int i = n - 1; i >= 0; i--) { double x = b[i] /= a[i * n + i]; for (int j = 0; j < i; j++) b[j] -= a[i * n + j] * x; }
    }
}
