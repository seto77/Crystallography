using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Threading.Tasks;
using MathNet.Numerics.Integration;
using MathNet.Numerics.LinearAlgebra;
using VD = System.Numerics.Vector<double>;
using VF = System.Numerics.Vector<float>;

namespace Crystallography;

// 261225Cl 新規: StemLadder の部品 (席の種類ごとの表、源の波、行列の積)
internal static unsafe partial class StemLadder
{
    const double TwoPi = 2 * Math.PI; static readonly int w = VF.Count;
    /// <summary>席のモードのうち、源の関数で運ぶ下限と、自由に飛ぶ分に入れる下限 (どちらも、いちばん強いモードに対する比)</summary>
    const double ModeTolerance = 1e-4, FreeTolerance = 1e-7;

    // ───── 席の種類ごとの表 ─────

    /// <summary>席の種類 1 つの、透過関数の平均からの外れ δτ (熱振動・混じった原子・空席・分かれた位置)。角の成分 e^{ilθ} × 動径の節点で持つ (√(節点の重み) を含める)</summary>
    sealed class Emitter
    {
        /// <summary>角の成分の上限、席のまわりで等方か、散漫散乱の断面積 (nm²)</summary>
        public readonly int Top; public readonly bool Round; public readonly double Cross;
        /// <summary>帯域 (Band·Taper) より外へ散らされて、計算から失われる確率 1 − ⟨|1 + τ|²⟩ × 節点の重み [動径] と、その合計 (nm²)。原子 1 つの透過は、帯域を切る前は大きさ 1 なので、減った分がそれに当たる</summary>
        public readonly double[] Gone; public readonly double Beyond;
        /// <summary>平均の τ の、席のまわりで等方な成分 [動径]</summary>
        public readonly Complex[] Average;
        /// <summary>|l| ごとの共分散 Σ_点 p δτ_l(i) δτ_l(j)* (±l の平均)</summary>
        public readonly Matrix<Complex>[] E;
        /// <summary>等方の席の、|l| ごとのモード [l][番号][動径] (それぞれ +l と −l の 2 つのモードを表す)</summary>
        public readonly Complex[][][] Radial = [];
        /// <summary>等方でない席のモード [番号][l + Top][動径]。強い順で、はじめの Main 個は源の関数で運び、残りの弱いモードは自由に飛ぶ分 (Rest) だけに入れる</summary>
        public readonly Complex[][][] General = []; public readonly int Main;
        //public int Modes => Round ? Enumerable.Range(0, Top + 1).Sum(l => (l == 0 ? 1 : 2) * Radial[l].Length) : General.Length; // 261230Cl 変更前: 使われていない
        public Emitter(StemSiteTable t, StemSiteSettings set, ParallelOptions options)
        {
            double[] r = t.R, wr = t.WR; int nr = r.Length; Round = t.Occupants.All(o => o.X == 0 && o.Y == 0 && Math.Abs(o.Uxx - o.Uyy) + 2 * Math.Abs(o.Uxy) <= 1e-3 * (o.Uxx + o.Uyy));
            var points = new List<(double P, int A, double U, double Angle)>(); double far = 0;
            foreach (var (o, a) in t.Occupants.Select((o, a) => (o, a)))
            {
                void Add(double p, double x, double y) { double u = Math.Sqrt(x * x + y * y); points.Add((p, a, u, Math.Atan2(y, x))); far = Math.Max(far, u); }
                if (!(o.Variance.Max > 0)) Add(o.Fraction, o.X, o.Y);
                else if (Round) { var rule = new GaussLegendreRule(0, 4.5, 10 + (int)(0.5 * TwoPi * set.Band * 4.5 * Math.Sqrt((o.Uxx + o.Uyy) / 2))); double[] p = [.. rule.Abscissas.Select((x, i) => rule.Weights[i] * x * Math.Exp(-x * x / 2))]; for (int i = 0; i < p.Length; i++) Add(o.Fraction * p[i] / p.Sum(), rule.Abscissas[i] * Math.Sqrt((o.Uxx + o.Uyy) / 2), 0); }
                else { var (xx, yx, yy) = o.Amplitude; foreach (var (p, x, y) in StemSiteTable.Hexagonal(Math.Min(0.8, 7.255 / (TwoPi * Math.Sqrt(o.Variance.Max) * set.Band + 3)), 4)) Add(o.Fraction * p, o.X + xx * x, o.Y + yx * x + yy * y); }
            }
            if (t.Vacancy > 0) points.Add((t.Vacancy, -1, 0, 0)); double here = points.Sum(x => x.P); /* 熱振動だけの席では、占有率 */
            // どの原子も席の中心で振動するとき、点は ±u の組になり、δτ_l(−u) = (−1)^l δτ_l(u)。組の片方だけを 2 倍の重みで持ち、偶数と奇数の l を別々に扱う
            bool paired = false; if (!Round && t.Part != StemStack.Part.Static && t.Occupants.All(o => o.X == 0 && o.Y == 0)) { var half = points.Where(x => x.U == 0 || x.Angle > -Math.PI / 2 && x.Angle <= Math.PI / 2).Select(x => x.U == 0 ? x : x with { P = 2 * x.P }).ToList(); if (paired = Math.Abs(half.Sum(x => x.P) - here) < 1e-9 * here) points = half; }
            int K = points.Count, N = (int)(TwoPi * set.Band * set.Taper * Math.Min(far, t.Radius)) + 12, turns = 1; while (turns < 1.3 * N + 16) turns *= 2;
            var D = new Complex[K][][]; int wide = (turns + VD.Count) / VD.Count * VD.Count; var cos = new double[(N + 1) * wide]; for (int l = 0; l <= N; l++) for (int j = 0; j <= turns; j++) cos[l * wide + j] = Math.Cos(Math.PI * ((long)l * j % (2 * turns)) / turns) * (j == 0 || j == turns ? 0.5 : 1) / turns; // 余弦変換の表 (台形則の重みつき)
            Parallel.For(0, K, options, k => D[k] = Displaced(points[k].A < 0 ? null : t.Tau[points[k].A], points[k].U, r, N, turns, cos, wide)); Complex Turn(int k, int l) => Complex.FromPolarCoordinates(1, -l * points[k].Angle);
            Average = [.. Enumerable.Range(0, nr).Select(i => { Complex sum = 0; for (int k = 0; k < K; k++) sum += points[k].P * D[k][0][i]; return sum; })];
            Gone = new double[nr]; for (int k = 0; k < K; k++) if (points[k].A >= 0 && (t.Part != StemStack.Part.Static || !(t.Occupants[points[k].A].Variance.Max > 0))) for (int i = 0; i < nr; i++) { double sum = 2 * D[k][0][i].Real; for (int l = 0; l <= N; l++) sum += (l == 0 ? 1 : 2) * Square(D[k][l][i]); Gone[i] -= points[k].P * sum * wr[i]; } Beyond = Gone.Sum();
            E = new Matrix<Complex>[N + 1]; var spectra = new (double[] Value, Matrix<Complex> Vector)[N + 1]; double[] root = [.. wr.Select(Math.Sqrt)];
            if (Round)
            {
                for (int i = 0; i < nr; i++) { Complex m = 0; for (int k = 0; k < K; k++) m += points[k].P / here * D[k][0][i]; for (int k = 0; k < K; k++) D[k][0][i] -= m; }
                Parallel.For(0, N + 1, options, l =>
                {
                    var e = Matrix<Complex>.Build.Dense(nr, nr); for (int i = 0; i < nr; i++) for (int j = 0; j <= i; j++) { Complex s = 0; for (int k = 0; k < K; k++) s += points[k].P * D[k][l][i] * Complex.Conjugate(D[k][l][j]); e[i, j] = s * root[i] * root[j]; e[j, i] = Complex.Conjugate(e[i, j]); }
                    E[l] = e; var evd = e.Evd(Symmetricity.Hermitian); spectra[l] = ([.. evd.EigenValues.Select(x => x.Real)], evd.EigenVectors);
                });
                double limit = 1e-6 * spectra.Max(x => x.Value.Max()); Radial = [.. spectra.Select(x => Enumerable.Range(0, nr).Where(k => x.Value[k] > limit).OrderByDescending(k => x.Value[k]).Select(k => Enumerable.Range(0, nr).Select(i => x.Vector[i, k] * Math.Sqrt(x.Value[k])).ToArray()).ToArray())]; Top = Enumerable.Range(0, N + 1).Last(l => Radial[l].Length > 0);
            }
            else
            {
                // 点ごとの δτ [点][実部, 虚部][l, 動径] を、点 × 点の内積の行列の固有ベクトルで、少数のモードにまとめる。l は、組になっているときは偶数を先に、奇数を後に並べる
                int[] order = [.. Enumerable.Range(-N, 2 * N + 1).OrderBy(l => paired ? l & 1 : 0)], place = new int[2 * N + 1]; for (int n = 0; n < order.Length; n++) place[order[n] + N] = n * nr; int size = order.Length * nr, even = paired ? order.Count(l => (l & 1) == 0) * nr : size;
                var F = new double[K][][]; Parallel.For(0, K, options, k => { double[] re = new double[size], im = new double[size]; for (int l = -N; l <= N; l++) { Complex z = Turn(k, l); int at = place[l + N]; for (int i = 0; i < nr; i++) { Complex v = z * D[k][Math.Abs(l)][i] * root[i]; re[at + i] = v.Real; im[at + i] = v.Imaginary; } } F[k] = [re, im]; });
                if (t.Part == StemStack.Part.Static) // どの原子がいるかの乱れだけ: 原子ごとに、熱振動で平均した透過にまとめる
                {
                    var own = points.Select((x, k) => (x, k)).GroupBy(x => x.x.A).ToArray(); F = [.. own.Select(g => { double[][] f = [new double[size], new double[size]]; double p = g.Sum(x => x.x.P); foreach (var (x, k) in g) for (int c = 0; c < 2; c++) for (int i = 0; i < size; i++) f[c][i] += x.P / p * F[k][c][i]; return f; })]; points = [.. own.Select(g => (g.Sum(x => x.x.P), g.Key, 0.0, 0.0))]; K = points.Count;
                }
                double[][] mean = [new double[size], new double[size]]; for (int k = 0; k < K; k++) for (int c = 0; c < 2; c++) for (int i = 0; i < even; i++) mean[c][i] += points[k].P / here * F[k][c][i]; // 奇数の l の平均は、組どうしで打ち消し合って 0
                Parallel.For(0, K, options, k => { double p = Math.Sqrt(points[k].P); for (int c = 0; c < 2; c++) for (int i = 0; i < size; i++) F[k][c][i] = p * (F[k][c][i] - mean[c][i]); });
                var modes = new[] { (From: 0, To: even), (From: even, To: size) }.Where(x => x.To > x.From).SelectMany(part =>
                {
                    var gram = Matrix<Complex>.Build.Dense(K, K); Parallel.For(0, K, options, k => { for (int j = 0; j <= k; j++) { Complex z = Inner(F[j][0], F[j][1], F[k][0], F[k][1], part.From, part.To); gram[k, j] = z; gram[j, k] = Complex.Conjugate(z); } });
                    var evd = gram.Evd(Symmetricity.Hermitian); return Enumerable.Range(0, K).Select(v => (Value: evd.EigenValues[v].Real, V: v, evd.EigenVectors, Part: part));
                }).ToArray();
                double strongest = modes.Max(x => x.Value); modes = [.. modes.Where(x => x.Value > Math.Min(FreeTolerance, ModeTolerance) * strongest).OrderByDescending(x => x.Value)]; Main = modes.Count(x => x.Value > ModeTolerance * strongest);
                var full = new double[modes.Length][][]; Parallel.For(0, modes.Length, options, v => { double[][] f = full[v] = [new double[size], new double[size]]; var (_, n, vectors, part) = modes[v]; for (int k = 0; k < K; k++) Mix(vectors[k, n], F[k][0], F[k][1], f[0], f[1], part.From, part.To); });
                double[] power = [.. Enumerable.Range(0, N + 1).Select(l => full.Sum(f => Enumerable.Range(0, nr).Sum(i => { int p = place[N + l] + i, m = place[N - l] + i; return f[0][p] * f[0][p] + f[1][p] * f[1][p] + f[0][m] * f[0][m] + f[1][m] * f[1][m]; })))]; double all = power.Sum(); Top = Enumerable.Range(0, N + 1).Last(l => power.Skip(l).Sum() > 1e-6 * all);
                General = [.. full.Select(f => Enumerable.Range(-Top, 2 * Top + 1).Select(l => Enumerable.Range(place[l + N], nr).Select(i => new Complex(f[0][i], f[1][i])).ToArray()).ToArray())];
                Parallel.For(0, N + 1, options, l => // モードを間引く前の、全部の点から
                {
                    int[] at = l == 0 ? [place[N]] : [place[N - l], place[N + l]]; int count = at.Length * K; double[][] re = [.. Enumerable.Range(0, nr).Select(i => new double[count])], im = [.. Enumerable.Range(0, nr).Select(i => new double[count])]; for (int k = 0, n = 0; k < K; k++) foreach (int o in at) { for (int i = 0; i < nr; i++) { re[i][n] = F[k][0][o + i]; im[i][n] = F[k][1][o + i]; } n++; }
                    var e = E[l] = Matrix<Complex>.Build.Dense(nr, nr); for (int i = 0; i < nr; i++) for (int j = 0; j <= i; j++) { Complex z = Inner(re[i], im[i], re[j], im[j], 0, count) / at.Length; e[i, j] = z; e[j, i] = Complex.Conjugate(z); }
                });
            }
            for (int l = 0; l <= N; l++) Cross += (l == 0 ? 1 : 2) * E[l].Diagonal().Sum(x => x.Real);
        }
        /// <summary>Σ a b* (番号 from から to の手前まで)</summary>
        internal static Complex Inner(double[] ar, double[] ai, double[] br, double[] bi, int from, int to)
        {
            int w = VD.Count, i = from; var (r0, r1, i0, i1) = (VD.Zero, VD.Zero, VD.Zero, VD.Zero);
            for (; i + w <= to; i += w)
            {
                VD a = new(ar, i), b = new(ai, i), c = new(br, i), d = new(bi, i);
                r0 = Vector.FusedMultiplyAdd(a, c, r0); r1 = Vector.FusedMultiplyAdd(b, d, r1); i0 = Vector.FusedMultiplyAdd(b, c, i0); i1 = Vector.FusedMultiplyAdd(a, d, i1);
            }
            double re = Vector.Sum(r0 + r1), im = Vector.Sum(i0 - i1); for (; i < to; i++) { re += ar[i] * br[i] + ai[i] * bi[i]; im += ai[i] * br[i] - ar[i] * bi[i]; } return new(re, im);
        }
        /// <summary>y += c x (番号 from から to の手前まで)</summary>
        static void Mix(Complex c, double[] xr, double[] xi, double[] yr, double[] yi, int from, int to)
        {
            int w = VD.Count, i = from; VD cr = new(c.Real), ci = new(c.Imaginary);
            for (; i + w <= to; i += w) { VD a = new(xr, i), b = new(xi, i); (new VD(yr, i) + cr * a - ci * b).CopyTo(yr, i); (new VD(yi, i) + cr * b + ci * a).CopyTo(yi, i); }
            for (; i < to; i++) { yr[i] += c.Real * xr[i] - c.Imaginary * xi[i]; yi[i] += c.Real * xi[i] + c.Imaginary * xr[i]; }
        }
        /// <summary>散漫散乱の強さ × 2πk Δk (nm²) [k = (i + ½) Δk]。強さは波数の移り k だけで決まる (席のまわりの平均)</summary>
        public double[] Strength(int nk, double[] r, double[] wr, BesselTable bessel, ParallelOptions options)
        {
            int nr = r.Length; double[] root = [.. wr.Select(Math.Sqrt)], strength = new double[nk];
            double[][] e = [.. E.Take(Top + 1).Select(x => { var y = new double[nr * nr]; for (int i = 0; i < nr; i++) for (int j = 0; j < nr; j++) y[i * nr + j] = x[i, j].Real; return y; })];
            Parallel.For(0, nk, options, k => { double q = (k + 0.5) * Dk, sum = 0; var v = new double[nr]; for (int l = 0; l < e.Length; l++) { for (int i = 0; i < nr; i++) v[i] = root[i] * bessel[l, TwoPi * q * r[i]]; double part = 0; for (int i = 0; i < nr; i++) part += v[i] * System.Numerics.Tensors.TensorPrimitives.Dot<double>(e[l].AsSpan(i * nr, nr), v); sum += (l == 0 ? 1 : 2) * part; } strength[k] = Math.Max(sum, 0) * TwoPi * q * Dk; });
            return strength;
        }
        public const double Dk = 0.5;
        /// <summary>波数 q (1 nm⁻¹ おき) の平面波が、波数の移りの強さ strength の散乱で、環に入る断面積 [環][q]</summary>
        public static double[][] Into(double[] strength, (double Inner, double Outer)[] rings, double band, ParallelOptions options)
        {
            double[] edges = [.. rings.SelectMany(d => new[] { d.Inner, d.Outer }).Distinct().Order()]; int nq = (int)band + 3; double[] whole = new double[strength.Length + 1]; for (int k = 0; k < strength.Length; k++) whole[k + 1] = whole[k] + strength[k]; var within = new double[edges.Length][]; // 円の中に入る断面積 [縁][q]
            for (int e = 0; e < edges.Length; e++) within[e] = new double[nq]; Parallel.For(0, nq, options, q =>
            {
                for (int e = 0; e < edges.Length; e++)
                {
                    double edge = edges[e], sum = 0; int from = q < edge ? Math.Clamp((int)Math.Ceiling((edge - q) / Dk - 0.5), 0, strength.Length) : 0, to = Math.Clamp((int)Math.Ceiling((edge + q) / Dk - 0.5), 0, strength.Length); if (q < edge) sum = whole[from]; else from = Math.Clamp((int)Math.Ceiling((q - edge) / Dk - 0.5), 0, strength.Length); // 移り k < |縁 − q| は、円の中から始まれば全部、外からなら 0
                    for (int k = from; k < to; k++) { double x = (k + 0.5) * Dk; sum += strength[k] * (1 - Math.Acos(Math.Clamp((edge * edge - q * (double)q - x * x) / (2 * q * x), -1, 1)) / Math.PI); } within[e][q] = sum;
                }
            });
            return [.. rings.Select(d => within[Array.IndexOf(edges, d.Outer)].Zip(within[Array.IndexOf(edges, d.Inner)], (a, b) => a - b).ToArray())];
        }
        static double Square(Complex x) => x.Real * x.Real + x.Imaginary * x.Imaginary;
        /// <summary>u だけ動いた原子の透過 τ(|r − u|) の、角の成分 [l ≥ 0][動径] (u の向きを 0 として。±l で同じ)</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static Complex[][] Displaced(Complex[]? tau, double u, double[] r, int N, int turns, double[] cos, int wide)
        {
            int nr = r.Length, w = VD.Count; var d = new Complex[N + 1][]; for (int l = 0; l <= N; l++) d[l] = new Complex[nr]; if (tau == null) return d;
            double[] re = new double[wide], im = new double[wide]; // [角 πj/turns]
            for (int i = 0; i < nr; i++)
            {
                for (int j = 0; j <= turns; j++) { double x = Math.Sqrt(Math.Max(r[i] * r[i] + u * u - 2 * r[i] * u * Cos(j), 0)) / StemSiteTable.TauStep; int k = (int)x; Complex v = k + 1 < tau.Length ? tau[k] + (x - k) * (tau[k + 1] - tau[k]) : 0; re[j] = v.Real; im[j] = v.Imaginary; }
                for (int l = 0; l <= N; l++)
                {
                    var (a0, a1, b0, b1) = (VD.Zero, VD.Zero, VD.Zero, VD.Zero); ref double c = ref cos[l * wide], x = ref re[0], y = ref im[0]; int j = 0;
                    for (; j + 2 * w <= wide; j += 2 * w)
                    {
                        VD c0 = Vector.LoadUnsafe(ref c, (nuint)j), c1 = Vector.LoadUnsafe(ref c, (nuint)(j + w));
                        a0 = Vector.FusedMultiplyAdd(c0, Vector.LoadUnsafe(ref x, (nuint)j), a0); a1 = Vector.FusedMultiplyAdd(c1, Vector.LoadUnsafe(ref x, (nuint)(j + w)), a1);
                        b0 = Vector.FusedMultiplyAdd(c0, Vector.LoadUnsafe(ref y, (nuint)j), b0); b1 = Vector.FusedMultiplyAdd(c1, Vector.LoadUnsafe(ref y, (nuint)(j + w)), b1);
                    }
                    if (j < wide) { var c0 = Vector.LoadUnsafe(ref c, (nuint)j); a0 = Vector.FusedMultiplyAdd(c0, Vector.LoadUnsafe(ref x, (nuint)j), a0); b0 = Vector.FusedMultiplyAdd(c0, Vector.LoadUnsafe(ref y, (nuint)j), b0); }
                    d[l][i] = new(Vector.Sum(a0 + a1), Vector.Sum(b0 + b1));
                }
            }
            return d; double Cos(int j) => cos[wide + j] * (j == 0 || j == turns ? 2 : 1) * turns; // l = 1 の行から
        }
    }

    /// <summary>基底で表せない電子の動き: 平面波として (原子のまわりの細かい分布を忘れて) 飛び、散漫散乱で角度が変わる。Turn[e', e] = 殻 e の電子が 1 層で殻 e' へ移る確率、Lost[e', e] = そのうち、読み取りの基底で表せない分、Total = 1 層で散らされる確率、Again[e', e] = 散漫散乱で移る確率 (全部)、Out[e', e] = 弾性散乱で、運ぶ波の帯域の外へ出る確率</summary>
    sealed class Drift(int size, double total)
    {
        public readonly Matrix<double> Turn = Matrix<double>.Build.Dense(size, size), Lost = Matrix<double>.Build.Dense(size, size), Again = Matrix<double>.Build.Dense(size, size), Out = Matrix<double>.Build.Dense(size, size); readonly Dictionary<int, Matrix<double>> made = [];
        /// <summary>s 層を進んだ後の分布 = exp(s (Turn − Total))</summary>
        public Matrix<double> After(int s)
        {
            lock (made)
            {
                if (made.TryGetValue(s, out var p)) return p; int halves = Math.Max(0, (int)Math.Ceiling(Math.Log2(Math.Max(s * total, 1e-9) * 4))); var a = (Turn - total * Matrix<double>.Build.DenseIdentity(size)) * (s * Math.Pow(0.5, halves)); p = Matrix<double>.Build.DenseIdentity(size); var term = p; for (int k = 1; k < 14; k++) { term = term * a / k; p += term; } for (int k = 0; k < halves; k++) p *= p; return made[s] = p;
            }
        }
    }

    /// <summary>W_μν = Σ_モード Σ_ab conj(R_aμ) A_ab R_bν。A は検出器ごとに [b · 詰めた n + a] の実部と虚部 (a の束 ≥ b の束の分だけ)、W は [行 4 つの組][列][実部 4, 虚部 4]</summary>
    interface IReader { float[][] Read((nint Re, nint Im)[] A, int n, int threads); int Entries { get; } }

    /// <summary>等方の席: 角の成分 l を通して M = l + m なので、W_μν = Σ_l Σ_モード X_lμ† A X_lν。因数 X [l][μ] = (源の関数のはじめの番号, 関数の数, モードの数, [モード · 関数の数 + 関数] の実部と虚部) のまま持つ。
    /// (μ, ν, l) ごとに 関数 × 関数 の表へ展開すると、B の大きい原子で 10 GB を超える</summary>
    sealed class RoundReader(int size, RoundReader.Factor?[][] X) : IReader
    {
        public sealed record Factor(int A, int Count, int Modes, float[] Re, float[] Im);
        public int Entries => (int)X.Sum(x => x.Sum(f => (long)(f?.Re.Length ?? 0)));
        public float[][] Read((nint Re, nint Im)[] A, int n, int threads)
        {
            int pad = (n + w - 1) / w * w, rows = (size + 3) / 4 * 4; using var full = new NativeBuffer<float>(2L * n * pad); var result = new float[A.Length][];
            for (int d = 0; d < A.Length; d++)
            {
                full.Clear(); float* re = (float*)A[d].Re, im = (float*)A[d].Im, fr = full.P, fi = full.P + (long)n * pad; for (int b = 0; b < n; b++) for (int a = b / w * w; a < n; a++) if (a >= b) { float x = re[(long)b * pad + a], y = a == b ? 0 : im[(long)b * pad + a]; fr[(long)b * pad + a] = fr[(long)a * pad + b] = x; fi[(long)b * pad + a] = y; fi[(long)a * pad + b] = -y; }
                var sum = new float[2 * size * size]; Parallel.For(0, X.Length, new ParallelOptions { MaxDegreeOfParallelism = threads }, () => new float[2 * size * size], (l, _, own) => { Add(X[l], fr, fi, pad, own); return own; }, own => { lock (sum) for (int k = 0; k < sum.Length; k++) sum[k] += own[k]; });
                var to = result[d] = new float[2 * rows * size]; for (int mu = 0; mu < size; mu++) for (int nu = mu; nu < size; nu++) Put(to, size, mu, nu, sum[2 * (mu * size + nu)], mu == nu ? 0 : sum[2 * (mu * size + nu) + 1]);
            }
            return result;
        }
        /// <summary>角の成分 1 つの分。列 ν・モードごとに z = A x_ν を作り、各 μ ≤ ν の x_μ† z を足す</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        void Add(Factor?[] x, float* fr, float* fi, int pad, float[] to)
        {
            int low = int.MaxValue, high = 0; foreach (var f in x) if (f != null) { low = Math.Min(low, f.A); high = Math.Max(high, f.A + f.Count); } if (low > high) return; low = low / w * w; var z = stackalloc float[2 * pad]; float* zr = z, zi = z + pad;
            for (int nu = 0; nu < size; nu++) if (x[nu] is { } y) fixed (float* yr0 = y.Re, yi0 = y.Im) for (int k = 0; k < y.Modes; k++)
                        {
                            float* yr = yr0 + k * y.Count, yi = yi0 + k * y.Count; long at = (long)y.A * pad;
                            for (int a = low; a < high; a += w)
                            {
                                VF r = default, i = default; float* pr = fr + at + a, pi = fi + at + a;
                                for (int b = 0; b < y.Count; b++, pr += pad, pi += pad) { VF c = new(yr[b]), s = new(yi[b]), u = *(VF*)pr, v = *(VF*)pi; r = Vector.FusedMultiplyAdd(u, c, Vector.FusedMultiplyAdd(-v, s, r)); i = Vector.FusedMultiplyAdd(u, s, Vector.FusedMultiplyAdd(v, c, i)); }
                                *(VF*)(zr + a) = r; *(VF*)(zi + a) = i;
                            }
                            for (int mu = 0; mu <= nu; mu++) if (x[mu] is { } f) fixed (float* xr0 = f.Re, xi0 = f.Im)
                                    {
                                        float* xr = xr0 + k * f.Count, xi = xi0 + k * f.Count, tr = zr + f.A, ti = zi + f.A; float re = 0, im = 0; int a = 0;
                                        if (f.Count >= w) { VF r = default, i = default; for (; a + w <= f.Count; a += w) { VF u = *(VF*)(xr + a), v = *(VF*)(xi + a), p = *(VF*)(tr + a), q = *(VF*)(ti + a); r = Vector.FusedMultiplyAdd(u, p, Vector.FusedMultiplyAdd(v, q, r)); i = Vector.FusedMultiplyAdd(u, q, Vector.FusedMultiplyAdd(-v, p, i)); } re = Vector.Sum(r); im = Vector.Sum(i); }
                                        for (; a < f.Count; a++) { re += xr[a] * tr[a] + xi[a] * ti[a]; im += xr[a] * ti[a] - xi[a] * tr[a]; }
                                        to[2 * (mu * size + nu)] += re; to[2 * (mu * size + nu) + 1] += im;
                                    }
                        }
        }
    }
    /// <summary>等方でない席: モードごとに Y = A R、W += R† Y。R は [モード][μ の束][a][実部 w, 虚部 w]</summary>
    sealed class GeneralReader(int size, int count, NativeBuffer<float>[] R) : IReader
    {
        public int Entries => R.Length * size * count;
        public float[][] Read((nint Re, nint Im)[] A, int n, int threads)
        {
            int pad = (n + w - 1) / w * w, rows = (n + 3) / 4 * 4, batches = (size + w - 1) / w, wide = batches * w; using var y = new NativeBuffer<float>(2L * rows * wide); using var sum = new NativeBuffer<float>(2L * wide * wide);
            return [.. A.Select(x =>
            {
                float* re = (float*)x.Re, im = (float*)x.Im; var full = new float[2 * rows * n]; for (int b = 0; b < n; b++) for (int a = b / w * w; a < n; a++) if (a >= b) Put(full, n, a, b, re[(long)b * pad + a], a == b ? 0 : im[(long)b * pad + a]);
                sum.Clear(); fixed (float* pf = full) foreach (var r in R) { Apply(pf, rows, n, r.P, y.P, 2L * w * rows, batches); Rank(r.P, y.P, rows, size, sum.P, sum.P + (long)wide * wide); }
                var to = new float[2 * ((size + 3) / 4 * 4) * size]; for (int nu = 0; nu < size; nu++) for (int mu = nu; mu < size; mu++) Put(to, size, mu, nu, sum.P[(long)nu * wide + mu], mu == nu ? 0 : sum.P[(long)wide * wide + (long)nu * wide + mu]); return to;
            })];
        }
    }
    /// <summary>エルミート行列の (i, j) 成分とその共役を、[行 4 つの組][列][実部 4, 虚部 4] に入れる</summary>
    internal static void Put(float[] to, int size, int i, int j, float re, float im) { int x = i / 4 * 8 * size + 8 * j + i % 4, y = j / 4 * 8 * size + 8 * i + j % 4; to[x] = to[y] = re; to[x + 4] = im; if (i != j) to[y + 4] = -im; }
    static (float Re, float Im) Get(float[] from, int size, int i, int j) { int x = i / 4 * 8 * size + 8 * j + i % 4; return (from[x], from[x + 4]); }

    /// <summary>入射の波の基底ごとの、よく出る大きさ (StemSiteTable の基底の特異値)</summary>
    static double[] Strength(StemSiteTable t, StemSiteSettings s, BesselTable bessel)
    {
        int panels = Math.Max(6, (int)Math.Ceiling(s.WaveBand * t.Radius)); var sum = new double[t.Waves.Length];
        for (int e = 0; e < panels; e++) { var rule = new GaussLegendreRule(s.WaveBand * e / panels, s.WaveBand * (e + 1) / panels, 10); for (int i = 0; i < 10; i++) { double p = rule.Abscissas[i], outside = Math.Max(p - s.Aperture, 0) / s.WaveSpread, f = 1 / (1 + outside * outside); for (int mu = 0; mu < sum.Length; mu++) { var (m, b) = (Math.Abs(t.Waves[mu].M), t.Waves[mu].B); double v = 0; for (int k = 0; k < b.Length; k++) v += bessel[m, TwoPi * p * t.R[k]] * t.Size[k] * t.WR[k] * b[k]; sum[mu] += v * v * f * f * p * rule.Weights[i]; } } }
        return [.. sum.Select(Math.Sqrt)];
    }

    /// <summary>席 1 つの源の波: g_a(r)e^{iMθ} × (まわりの原子の平均の透過) の平面波の成分</summary>
    sealed class Source
    {
        const double Dq = 0.25; readonly (int L, Complex[] F)[][] table; readonly Species species; readonly double x0, y0; readonly int top; const int turns = 8; public int Count => species.Count;
        public Source(StemExitWaves exit, StemStack stack, Species s, int layer, int site, double band, BesselTable bessel, ParallelOptions options)
        {
            species = s; var place = stack.Layers[layer].Sites[site]; (x0, y0) = (place.X, place.Y); var t = exit.Tables[place.Type]; int nr = t.R.Length, nq = (int)(band / Dq) + 4; var around = exit.Around(layer, site, stack); var A = new Complex[2 * turns + 1][];
            for (int n = -turns; n <= turns; n++) A[n + turns] = [.. Enumerable.Range(0, nr).Select(i => { Complex sum = 0; int m = t.RingSize[i]; if (2 * Math.Abs(n) >= m) return sum; for (int k = 0; k < m; k++) sum += around[t.RingStart[i] + k] * Complex.FromPolarCoordinates(1, -TwoPi * (((long)n * k % m) + m) / m); return sum / m; })];
            // 角の成分 n は、源の関数ごとに、効くもの (振幅で 1e-4 以上) だけを使う
            var use = Enumerable.Range(0, s.Count).Select(a => Enumerable.Range(-turns, 2 * turns + 1).Where(n => { double sum = 0; for (int i = 0; i < nr; i++) { Complex v = s.G[a][i] * A[n + turns][i]; sum += t.WR[i] * (v.Real * v.Real + v.Imaginary * v.Imaginary); } return sum > 1e-8; }).ToArray()).ToArray(); top = Enumerable.Range(0, s.Count).Max(a => use[a].Max(n => Math.Abs(s.M[a] + n)));
            var J = new double[top + 1][]; Parallel.For(0, top + 1, options, l => { var j = J[l] = new double[nq * nr]; for (int q = 0; q < nq; q++) for (int i = 0; i < nr; i++) j[q * nr + i] = bessel[l, TwoPi * q * Dq * t.R[i]] * t.WR[i]; });
            table = new (int, Complex[])[s.Count][]; Parallel.For(0, s.Count, options, a => table[a] = [.. use[a].Select(n =>
            {
                int l = s.M[a] + n; double sign = l < 0 && (l & 1) != 0 ? -1 : 1; Complex turn = (((l % 4) + 4) % 4) switch { 0 => 1, 1 => -Complex.ImaginaryOne, 2 => -1, _ => Complex.ImaginaryOne }; var f = new Complex[nr]; for (int i = 0; i < nr; i++) f[i] = s.G[a][i] * A[n + turns][i] * turn * sign;
                return (l, Transform(J[Math.Abs(l)], f, nq));
            })]);
        }
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        static Complex[] Transform(double[] j, Complex[] f, int nq) { int nr = f.Length; var v = new Complex[nq]; for (int q = 0; q < nq; q++) { double re = 0, im = 0; for (int i = 0; i < nr; i++) { double b = j[q * nr + i]; re += b * f[i].Real; im += b * f[i].Imaginary; } v[q] = new(re, im); } return v; }

        /// <summary>psi は [束][平面波][実部 w, 虚部 w]</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public void Waves(StemMeanWaves.Coset c, float* psi)
        {
            int np = c.Count; new Span<float>(psi, checked((int)(2L * np * ((Count + w - 1) / w * w)))).Clear();
            // 平面波ごとの、位相 e^{ilφ} × 席の位置の位相と、表の補間 (4 点の Lagrange。原点の近くは表の端から) の係数
            var e = new Complex[(2 * top + 1) * np]; var from = new int[np]; var weight = new double[4 * np];
            for (int p = 0; p < np; p++)
            {
                double qx = c.Qx[p], qy = c.Qy[p], q = Math.Sqrt(qx * qx + qy * qy), u = q / Dq; Complex z = q > 0 ? new Complex(qx / q, qy / q) : 1, shift = Complex.FromPolarCoordinates(1, -TwoPi * (qx * x0 + qy * y0)); int i0 = from[p] = Math.Max((int)u - 1, 0); double x = u - i0;
                weight[4 * p] = -(x - 1) * (x - 2) * (x - 3) / 6; weight[4 * p + 1] = x * (x - 2) * (x - 3) / 2; weight[4 * p + 2] = -x * (x - 1) * (x - 3) / 2; weight[4 * p + 3] = x * (x - 1) * (x - 2) / 6;
                Complex up = shift, down = shift; e[top * np + p] = shift; for (int l = 1; l <= top; l++) { up *= z; down *= Complex.Conjugate(z); e[(top + l) * np + p] = up; e[(top - l) * np + p] = down; }
            }
            fixed (Complex* pe = e) fixed (double* pw = weight) fixed (int* pf = from)
                for (int a = 0; a < Count; a++)
                {
                    float* to = psi + 2L * np * w * (a / w) + a % w;
                    foreach (var (l, f) in table[a]) fixed (Complex* pt = f)
                        {
                            Complex* turn = pe + (long)(top + l) * np;
                            for (int p = 0; p < np; p++) { Complex* t = pt + pf[p]; double* v = pw + 4 * p; double re = v[0] * t[0].Real + v[1] * t[1].Real + v[2] * t[2].Real + v[3] * t[3].Real, im = v[0] * t[0].Imaginary + v[1] * t[1].Imaginary + v[2] * t[2].Imaginary + v[3] * t[3].Imaginary, cr = turn[p].Real, ci = turn[p].Imaginary; float* at = to + 2L * p * w; at[0] += (float)(re * cr - im * ci); at[w] += (float)(re * ci + im * cr); }
                        }
                }
        }
    }

    /// <summary>e^{−z} I_n(z) (n = 0〜top)。下向きの漸化式 I_{n−1} = I_{n+1} + (2n/z) I_n と、I_0 + 2ΣI_n = e^z による規格化</summary>
    internal static double[] ScaledBesselI(double z, int top)
    {
        var v = new double[top + 1]; if (z < 1e-12) { v[0] = 1; return v; }
        int start = top + 20 + (int)Math.Sqrt(80 * z + top * (double)top); double next = 0, now = 1e-300, sum = 0;
        for (int n = start; n >= 0; n--)
        {
            if (n <= top) v[n] = now; sum += n == 0 ? now : 2 * now; if (n == 0) break; (next, now) = (now, next + 2 * n / z * now);
            if (now > 1e200) { now *= 1e-250; next *= 1e-250; sum *= 1e-250; for (int i = n; i <= top; i++) v[i] *= 1e-250; }
        }
        for (int n = 0; n <= top; n++) v[n] /= sum; return v;
    }

    // ───── 単精度の積和 ─────

    /// <summary>conj(X)ᵀ Y を re・im [b · 詰めた n + a] に足す (結果がエルミートのとき用: a の束 ≥ b の束の分だけ)。X・Y は [束][行][実部 w, 虚部 w]。
    /// 261226Cl 追加: stride = 1 つの束の長さ (0 なら、行の数だけ)。b が first 〜 last − 1 の分だけを足すこともできる (first は w の倍数で、Y はその束から始まる。last が 0 なら n まで)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static void Rank(float* X, float* Y, int rows, int n, float* re, float* im, long strideX = 0, long strideY = 0, int first = 0, int last = 0)
    {
        int nb = (n + w - 1) / w, pad = nb * w; const int block = 256; if (strideX == 0) strideX = 2L * rows * w; if (strideY == 0) strideY = 2L * rows * w; if (last == 0) last = n;
        for (int r0 = 0; r0 < rows; r0 += block)
        {
            int count = Math.Min(block, rows - r0);
            for (int b = first; b < last; b += 4) { float* y = Y + (b - first) / w * strideY + 2L * r0 * w + b % w; for (int a = b / w; a < nb; a++) Four((VF*)(X + a * strideX + 2L * r0 * w), y, count, re + (long)b * pad + a * w, im + (long)b * pad + a * w, pad); }
        }
    }
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Four(VF* x, float* y, int count, float* re, float* im, int pad)
    {
        VF r0 = default, r1 = default, r2 = default, r3 = default, i0 = default, i1 = default, i2 = default, i3 = default; int step = 2 * VF.Count; float* z = y + VF.Count;
        for (int p = 0; p < count; p++, x += 2, y += step, z += step)
        {
            VF a = x[0], b = x[1], m = -b, c = new(y[0]), d = new(z[0]);
            r0 = Vector.FusedMultiplyAdd(b, d, Vector.FusedMultiplyAdd(a, c, r0)); i0 = Vector.FusedMultiplyAdd(m, c, Vector.FusedMultiplyAdd(a, d, i0)); c = new(y[1]); d = new(z[1]);
            r1 = Vector.FusedMultiplyAdd(b, d, Vector.FusedMultiplyAdd(a, c, r1)); i1 = Vector.FusedMultiplyAdd(m, c, Vector.FusedMultiplyAdd(a, d, i1)); c = new(y[2]); d = new(z[2]);
            r2 = Vector.FusedMultiplyAdd(b, d, Vector.FusedMultiplyAdd(a, c, r2)); i2 = Vector.FusedMultiplyAdd(m, c, Vector.FusedMultiplyAdd(a, d, i2)); c = new(y[3]); d = new(z[3]);
            r3 = Vector.FusedMultiplyAdd(b, d, Vector.FusedMultiplyAdd(a, c, r3)); i3 = Vector.FusedMultiplyAdd(m, c, Vector.FusedMultiplyAdd(a, d, i3));
        }
        *(VF*)re += r0; *(VF*)im += i0; *(VF*)(re + pad) += r1; *(VF*)(im + pad) += i1; *(VF*)(re + 2 * pad) += r2; *(VF*)(im + 2 * pad) += i2; *(VF*)(re + 3 * pad) += r3; *(VF*)(im + 3 * pad) += i3;
    }
    /// <summary>Y = W X。W は [行 4 つの組][列][実部 4, 虚部 4]、X・Y は [束][行][実部 w, 虚部 w] (行は 4 の倍数に詰めてある。stride = 1 つの束の長さ)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static void Apply(float* W, int rows, int size, float* X, float* Y, long stride, int batches)
    {
        for (int b = 0; b < batches; b++)
        {
            var x = (VF*)(X + b * stride); var y = (VF*)(Y + b * stride);
            for (int mu = 0; mu < rows; mu += 4)
            {
                VF r0 = default, r1 = default, r2 = default, r3 = default, i0 = default, i1 = default, i2 = default, i3 = default; float* v = W + 2L * mu * size;
                for (int nu = 0; nu < size; nu++, v += 8)
                {
                    VF re = x[2 * nu], im = x[2 * nu + 1], m = -im, c = new(v[0]), d = new(v[4]);
                    r0 = Vector.FusedMultiplyAdd(d, m, Vector.FusedMultiplyAdd(c, re, r0)); i0 = Vector.FusedMultiplyAdd(d, re, Vector.FusedMultiplyAdd(c, im, i0)); c = new(v[1]); d = new(v[5]);
                    r1 = Vector.FusedMultiplyAdd(d, m, Vector.FusedMultiplyAdd(c, re, r1)); i1 = Vector.FusedMultiplyAdd(d, re, Vector.FusedMultiplyAdd(c, im, i1)); c = new(v[2]); d = new(v[6]);
                    r2 = Vector.FusedMultiplyAdd(d, m, Vector.FusedMultiplyAdd(c, re, r2)); i2 = Vector.FusedMultiplyAdd(d, re, Vector.FusedMultiplyAdd(c, im, i2)); c = new(v[3]); d = new(v[7]);
                    r3 = Vector.FusedMultiplyAdd(d, m, Vector.FusedMultiplyAdd(c, re, r3)); i3 = Vector.FusedMultiplyAdd(d, re, Vector.FusedMultiplyAdd(c, im, i3));
                }
                y[2 * mu] = r0; y[2 * mu + 1] = i0; y[2 * mu + 2] = r1; y[2 * mu + 3] = i1; y[2 * mu + 4] = r2; y[2 * mu + 5] = i2; y[2 * mu + 6] = r3; y[2 * mu + 7] = i3;
            }
        }
    }
    /// <summary>検出器の 1 つの区間に入る平面波だけを取り出し、割合の平方根を掛けて [束][番号][実部 w, 虚部 w] に並べる</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Pack(float* psi, int np, int batches, (int P, float Root)[] list, float factor, float* to)
    {
        for (int b = 0; b < batches; b++) { var from = (VF*)(psi + 2L * np * w * b); var at = (VF*)to + 2L * list.Length * b; for (int i = 0; i < list.Length; i++, at += 2) { var (p, root) = list[i]; var v = new VF(root * factor); at[0] = v * from[2 * p]; at[1] = v * from[2 * p + 1]; } }
    }

    /// <summary>席の W を、対称操作 g で移した先の席の W に直す (回転: c'_μ = e^{−imφ} c_μ、鏡映: c'_μ̄ = e^{imφ} c_μ)</summary>
    static float[] Move(float[] W, StemSiteTable.Basis[] waves, int[] partner, StemStack.Operation g)
    {
        if (!g.Mirror && g.Angle == 0) return W; int size = waves.Length; var to = new float[W.Length]; Complex[] turn = [.. waves.Select(x => Complex.FromPolarCoordinates(1, (g.Mirror ? 1 : -1) * x.M * g.Angle))];
        for (int i = 0; i < size; i++) for (int j = i; j < size; j++) { var (re, im) = Get(W, size, i, j); Complex v = turn[i] * new Complex(re, im) * Complex.Conjugate(turn[j]); int a = g.Mirror ? partner[i] : i, b = g.Mirror ? partner[j] : j; Put(to, size, a, b, (float)v.Real, i == j ? 0 : (float)v.Imaginary); } return to;
    }
    /// <summary>源の基底の行列 A (a の束 ≥ b の束の分だけ) を、席を動かさない対称操作で平均する (κ をまとめた分を戻す)</summary>
    static void Average(float* A, int n, int[] M, int[] partner, StemStack.Operation[] group)
    {
        int pad = (n + w - 1) / w * w; float* re = A, im = A + (long)pad * pad; var x = new Complex[n * n]; for (int b = 0; b < n; b++) for (int a = b; a < n; a++) { var v = new Complex(re[(long)b * pad + a], a == b ? 0 : im[(long)b * pad + a]); x[b * n + a] = v; x[a * n + b] = Complex.Conjugate(v); }
        var sum = new Complex[n * n]; foreach (var g in group) { Complex[] turn = [.. M.Select(m => Complex.FromPolarCoordinates(1.0, (g.Mirror ? 1 : -1) * m * g.Angle))]; for (int b = 0; b < n; b++) { int to = g.Mirror ? partner[b] : b; Complex tb = Complex.Conjugate(turn[b]); for (int a = 0; a < n; a++) sum[to * n + (g.Mirror ? partner[a] : a)] += turn[a] * x[b * n + a] * tb; } }
        for (int b = 0; b < n; b++) for (int a = b / w * w; a < n; a++) { Complex v = sum[b * n + a] / group.Length; re[(long)b * pad + a] = (float)v.Real; im[(long)b * pad + a] = (float)v.Imaginary; }
    }
}
