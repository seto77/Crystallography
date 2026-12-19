using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261219Cl 新規: 行列共有の方法の行列 H を作らずに、H·ψ を FFT で掛ける。
/// <para>H の要素は、対角を除いて 2 つの反射の差だけで決まる (H_gh = U_{h−g}/2k₀)。つまり H·ψ は逆格子の格子の上の畳み込みで、ポテンシャルを掛ける実空間の積に直せる。
/// 近似は無い (格子の大きさを、円の中の 2 点の差がすべて入るだけ取る)。1 列あたりの計算は 8N² から 5 n² log₂n² 程度に減り、使うデータも CPU のキャッシュに収まる。</para>
/// <para>層 l をまたぐ結合は、層の差 d ごとのポテンシャル V_d(x) で表す: (Hψ)_l(x) = Σ_d V_d(x) ψ_{l+d}(x)。</para>
/// <para>複数の入射の列を SIMD の幅の本数ずつ同時に計算する (<see cref="Vector{T}"/> の 1 要素が 1 列)。</para></summary>
public partial class BetheMethod
{
    #region SIMD の幅の本数を同時に変換する 1 次元 FFT
    /// <summary>261219Cl 追加: 長さ N の複素 FFT (e^{−2πi jk/N}、規格化なし)。Stockham 法、基数 2・3・4・5。データは [実部, 虚部] の組の並び (1 要素 = Vector の幅の本数)</summary>
    internal sealed unsafe class LaneFft
    {
        public readonly int N; readonly int[] radix; readonly Vector<double>[][] tw;

        public LaneFft(int n)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
            N = n; radix = Factor(n) ?? throw new ArgumentOutOfRangeException(nameof(n)); tw = new Vector<double>[radix.Length][];
            for (int s = 0, l = 1; s < radix.Length; l *= radix[s], s++)
            {
                int r = radix[s]; var t = tw[s] = new Vector<double>[2 * l * (r - 1)];
                for (int j = 0, c = 0; j < l; j++) for (int p = 1; p < r; p++)
                    {
                        var (sin, cos) = Math.SinCos(-2 * Math.PI * ((long)j * p % (l * r)) / (l * r));
                        t[c++] = new(cos); t[c++] = new(sin);
                    }
            }
        }

        static int[]? Factor(int n)
        {
            var f = new List<int>();
            while (n % 4 == 0) { f.Add(4); n /= 4; }
            foreach (int p in new[] { 2, 3, 5 }) while (n % p == 0) { f.Add(p); n /= p; }
            return n == 1 ? [.. f] : null;
        }

        /// <summary>min 以上で、いちばん手間の少ない長さ</summary>
        public static int GoodSize(int min)
        {
            ArgumentOutOfRangeException.ThrowIfGreaterThan(min, 1 << 20);
            int best = 0; double cost = double.PositiveInfinity;
            for (int n = Math.Max(min, 2); n <= 2 * Math.Max(min, 2); n++)
                if (Factor(n) is { } f && (double)n * n * (2 + f.Sum(r => r switch { 2 => 5.0, 3 => 9.3, 4 => 8.5, _ => 13.6 })) is var c && c < cost) (best, cost) = (n, c);
            return best;
        }

        /// <summary>x (長さ 2N) を変換する。y は同じ大きさの作業場所。結果のある方 (x か y) を返す</summary>
        public Vector<double>* Forward(Vector<double>* x, Vector<double>* y)
        {
            int l = 1;
            for (int s = 0; s < radix.Length; s++)
            {
                int r = radix[s], m = N / (l * r);
                fixed (Vector<double>* t = tw[s])
                    switch (r)
                    {
                        case 2: Pass2(l, m, x, y, t); break;
                        case 3: Pass3(l, m, x, y, t); break;
                        case 4: Pass4(l, m, x, y, t); break;
                        default: Pass5(l, m, x, y, t); break;
                    }
                var tmp = x; x = y; y = tmp; l *= r;
            }
            return x;
        }

        static Vector<double> Fma(Vector<double> a, Vector<double> b, Vector<double> c) => Vector.FusedMultiplyAdd(a, b, c);
        static void Pass2(int l, int m, Vector<double>* x, Vector<double>* y, Vector<double>* t)
        {
            int s = 2 * l * m;
            for (int j = 0; j < l; j++, t += 2)
            {
                Vector<double> wr = t[0], wi = t[1];
                for (int k = 0; k < m; k++)
                {
                    var a = x + 2 * (j + l * k); var b = y + 2 * (j + 2 * l * k);
                    Vector<double> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1];
                    if (l > 1) { var u = br; br = Fma(u, wr, -(bi * wi)); bi = Fma(u, wi, bi * wr); }
                    b[0] = ar + br; b[1] = ai + bi; b[2 * l] = ar - br; b[2 * l + 1] = ai - bi;
                }
            }
        }
        static void Pass3(int l, int m, Vector<double>* x, Vector<double>* y, Vector<double>* t)
        {
            int s = 2 * l * m; var h = new Vector<double>(-0.5); var q = new Vector<double>(Math.Sqrt(0.75));
            for (int j = 0; j < l; j++, t += 4)
            {
                Vector<double> w1r = t[0], w1i = t[1], w2r = t[2], w2i = t[3];
                for (int k = 0; k < m; k++)
                {
                    var a = x + 2 * (j + l * k); var b = y + 2 * (j + 3 * l * k);
                    Vector<double> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1];
                    if (l > 1)
                    {
                        var u = br; br = Fma(u, w1r, -(bi * w1i)); bi = Fma(u, w1i, bi * w1r);
                        u = cr; cr = Fma(u, w2r, -(ci * w2i)); ci = Fma(u, w2i, ci * w2r);
                    }
                    Vector<double> pr = br + cr, pi = bi + ci, mr = (br - cr) * q, mi = (bi - ci) * q;
                    Vector<double> er = Fma(pr, h, ar), ei = Fma(pi, h, ai);
                    b[0] = ar + pr; b[1] = ai + pi;
                    b[2 * l] = er + mi; b[2 * l + 1] = ei - mr; // −i·m
                    b[4 * l] = er - mi; b[4 * l + 1] = ei + mr;
                }
            }
        }
        static void Pass4(int l, int m, Vector<double>* x, Vector<double>* y, Vector<double>* t)
        {
            int s = 2 * l * m;
            for (int j = 0; j < l; j++, t += 6)
            {
                Vector<double> w1r = t[0], w1i = t[1], w2r = t[2], w2i = t[3], w3r = t[4], w3i = t[5];
                for (int k = 0; k < m; k++)
                {
                    var a = x + 2 * (j + l * k); var b = y + 2 * (j + 4 * l * k);
                    Vector<double> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1], dr = a[3 * s], di = a[3 * s + 1];
                    if (l > 1)
                    {
                        var u = br; br = Fma(u, w1r, -(bi * w1i)); bi = Fma(u, w1i, bi * w1r);
                        u = cr; cr = Fma(u, w2r, -(ci * w2i)); ci = Fma(u, w2i, ci * w2r);
                        u = dr; dr = Fma(u, w3r, -(di * w3i)); di = Fma(u, w3i, di * w3r);
                    }
                    Vector<double> s0r = ar + cr, s0i = ai + ci, s1r = ar - cr, s1i = ai - ci, s2r = br + dr, s2i = bi + di, s3r = br - dr, s3i = bi - di;
                    b[0] = s0r + s2r; b[1] = s0i + s2i;
                    b[2 * l] = s1r + s3i; b[2 * l + 1] = s1i - s3r;
                    b[4 * l] = s0r - s2r; b[4 * l + 1] = s0i - s2i;
                    b[6 * l] = s1r - s3i; b[6 * l + 1] = s1i + s3r;
                }
            }
        }
        static void Pass5(int l, int m, Vector<double>* x, Vector<double>* y, Vector<double>* t)
        {
            int s = 2 * l * m;
            Vector<double> c1 = new(Math.Cos(2 * Math.PI / 5)), c2 = new(Math.Cos(4 * Math.PI / 5)), s1 = new(Math.Sin(2 * Math.PI / 5)), s2 = new(Math.Sin(4 * Math.PI / 5));
            for (int j = 0; j < l; j++, t += 8)
                for (int k = 0; k < m; k++)
                {
                    var a = x + 2 * (j + l * k); var b = y + 2 * (j + 5 * l * k);
                    Vector<double> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1], dr = a[3 * s], di = a[3 * s + 1], er = a[4 * s], ei = a[4 * s + 1];
                    if (l > 1)
                    {
                        var u = br; br = Fma(u, t[0], -(bi * t[1])); bi = Fma(u, t[1], bi * t[0]);
                        u = cr; cr = Fma(u, t[2], -(ci * t[3])); ci = Fma(u, t[3], ci * t[2]);
                        u = dr; dr = Fma(u, t[4], -(di * t[5])); di = Fma(u, t[5], di * t[4]);
                        u = er; er = Fma(u, t[6], -(ei * t[7])); ei = Fma(u, t[7], ei * t[6]);
                    }
                    Vector<double> p1r = br + er, p1i = bi + ei, m1r = br - er, m1i = bi - ei, p2r = cr + dr, p2i = ci + di, m2r = cr - dr, m2i = ci - di;
                    Vector<double> a1r = Fma(p1r, c1, Fma(p2r, c2, ar)), a1i = Fma(p1i, c1, Fma(p2i, c2, ai)), a2r = Fma(p1r, c2, Fma(p2r, c1, ar)), a2i = Fma(p1i, c2, Fma(p2i, c1, ai));
                    Vector<double> b1r = Fma(m1r, s1, m2r * s2), b1i = Fma(m1i, s1, m2i * s2), b2r = Fma(m1r, s2, -(m2r * s1)), b2i = Fma(m1i, s2, -(m2i * s1));
                    b[0] = ar + p1r + p2r; b[1] = ai + p1i + p2i;
                    b[2 * l] = a1r + b1i; b[2 * l + 1] = a1i - b1r;
                    b[4 * l] = a2r + b2i; b[4 * l + 1] = a2i - b2r;
                    b[6 * l] = a2r - b2i; b[6 * l + 1] = a2i + b2r;
                    b[8 * l] = a1r - b1i; b[8 * l + 1] = a1i + b1r;
                }
        }
    }
    #endregion

    /// <summary>261219Cl 追加: 1 つの行列 (ZOLZ の剰余類) の基底を、格子の線 (同じ層・同じ n₁) の並びに直したもの</summary>
    internal sealed class StemCosetLines
    {
        public readonly int N, Layers, LineCount; public readonly int[] Perm, Layer, LineStart, LineLength, LinePos1, LinePos2, LayerLines; public readonly double[] DiagRe, DiagIm;
        /// <param name="labels">(n₁, n₂, l) の並び (元の順)</param>
        /// <param name="diag">H の対角 (元の順)</param>
        public StemCosetLines((int N1, int N2, int L)[] labels, Complex[] diag, int holzLayers, int size1, int size2)
        {
            static int Mod(int a, int m) => ((a % m) + m) % m;
            N = labels.Length; Layers = 2 * holzLayers + 1;
            Perm = [.. Enumerable.Range(0, N).OrderBy(i => labels[i].L).ThenBy(i => labels[i].N1).ThenBy(i => labels[i].N2)];
            DiagRe = [.. Perm.Select(i => diag[i].Real)]; DiagIm = [.. Perm.Select(i => diag[i].Imaginary)]; Layer = [.. Perm.Select(i => labels[i].L)];
            var start = new List<int>(); var len = new List<int>(); var p1 = new List<int>(); var p2 = new List<int>(); LayerLines = new int[Layers + 1];
            for (int i = 0; i < N;)
            {
                var a = labels[Perm[i]]; int j = i + 1;
                while (j < N && labels[Perm[j]] is var b && b.L == a.L && b.N1 == a.N1 && b.N2 == a.N2 + j - i) j++;
                start.Add(i); len.Add(j - i); p1.Add(Mod(a.N1, size1)); p2.Add(Mod(a.N2, size2)); LayerLines[a.L + holzLayers + 1]++;
                i = j;
            }
            for (int l = 0; l < Layers; l++) LayerLines[l + 1] += LayerLines[l];
            (LineStart, LineLength, LinePos1, LinePos2, LineCount) = ([.. start], [.. len], [.. p1], [.. p2], start.Count);
            // 1 つの (層、n₁) に線は 1 本 (円の基底なら必ずそうなる。環のように途中が抜けた基底は扱えない)
            for (int l = 0; l < Layers; l++) if (LinePos1[LayerLines[l]..LayerLines[l + 1]] is var pos && pos.Distinct().Count() != pos.Length || len.Max() > size2) throw new InvalidOperationException("The beams of a layer must form a filled disk.");
        }
    }

    /// <summary>261219Cl 追加: 実空間のポテンシャル V_d(x) と、H·ψ の掛け算。計算全体で 1 つ (どの行列でも同じ)</summary>
    internal sealed unsafe class StemCosetFft
    {
        public readonly int N1, N2, M, Layers; readonly LaneFft f1, f2; readonly double[] vr, vi; // [(d + M) · N2 · N1 + y · N1 + x]、1/(N1 N2) 込み
        /// <summary>対角を除いた H のエルミート部・反エルミート部の値の範囲 (実空間の値から決まる確かな上下の限界)</summary>
        public readonly double ReLo, ReHi, ImLo, ImHi;

        /// <param name="h1">円の半径の、格子の座標での長さ (n₁ の向き)</param>
        /// <param name="c1">b₃ = c₁ b₁ + c₂ b₂ (投影)</param>
        /// <param name="element">(n₁, n₂, d) → 行 − 列 = (n₁, n₂)、列の層 − 行の層 = d の要素 (対角は 0)</param>
        public StemCosetFft(double h1, double h2, double c1, double c2, int m, int holzLayers, Func<int, int, int, Complex> element, ParallelOptions options)
        {
            M = Math.Min(m, 2 * holzLayers); Layers = 2 * holzLayers + 1;
            N1 = LaneFft.GoodSize((int)Math.Floor(4 * h1 + 1e-6) + 1); N2 = LaneFft.GoodSize((int)Math.Floor(4 * h2 + 1e-6) + 1); f1 = new(N1); f2 = new(N2);
            vr = new double[checked((2 * M + 1) * N1 * N2)]; vi = new double[vr.Length];
            static int Mod(int a, int q) => ((a % q) + q) % q;
            int nn = N1 * N2;
            Parallel.For(0, 2 * M + 1, options, dd =>
            {
                int d = dd - M; var k = new Complex[nn];
                int lo1 = (int)Math.Ceiling(d * c1 - 2 * h1 - 1e-7), hi1 = (int)Math.Floor(d * c1 + 2 * h1 + 1e-7), lo2 = (int)Math.Ceiling(d * c2 - 2 * h2 - 1e-7), hi2 = (int)Math.Floor(d * c2 + 2 * h2 + 1e-7);
                for (int n2 = lo2; n2 <= hi2; n2++) for (int n1 = lo1; n1 <= hi1; n1++) k[Mod(n2, N2) * N1 + Mod(n1, N1)] += element(n1, n2, d);
                Transform(k, N1, 1, N2, N1, f1); Transform(k, N2, N1, N1, 1, f2);
                for (int i = 0; i < nn; i++) (vr[dd * nn + i], vi[dd * nn + i]) = (k[i].Real / nn, k[i].Imaginary / nn);
            });
            (ReLo, ReHi, ImLo, ImHi) = (double.PositiveInfinity, double.NegativeInfinity, double.PositiveInfinity, double.NegativeInfinity);
            for (int i = 0; i < nn; i++) // 各点の Layers × Layers の帯行列の固有値の範囲。d の移動の行列のノルムは 2 cos(π/(⌊(Layers − 1)/d⌋ + 2))
            {
                double re = vr[M * nn + i], im = vi[M * nn + i], wr = 0, wi = 0;
                for (int d = 1; d <= M; d++)
                {
                    Complex p = new(vr[(M + d) * nn + i], vi[(M + d) * nn + i]), q = new(vr[(M - d) * nn + i], -vi[(M - d) * nn + i]); double f = 2 * Math.Cos(Math.PI / ((Layers - 1) / d + 2));
                    wr += f * ((p + q) / 2).Magnitude; wi += f * ((p - q) / 2).Magnitude;
                }
                ReLo = Math.Min(ReLo, (re - wr) * nn); ReHi = Math.Max(ReHi, (re + wr) * nn); ImLo = Math.Min(ImLo, (im - wi) * nn); ImHi = Math.Max(ImHi, (im + wi) * nn);
            }
        }

        /// <summary>長さ n (刻み step) の変換を、間隔 next で並んだ count 本について行う</summary>
        static void Transform(Complex[] a, int n, int step, int count, int next, LaneFft f)
        {
            int w = Vector<double>.Count; var buf = new Vector<double>[4 * n];
            fixed (Vector<double>* x = buf) fixed (Complex* pa = a)
                for (int s = 0; s < count; s += w)
                {
                    int cols = Math.Min(w, count - s); var d = (double*)x;
                    for (int i = 0; i < n; i++) for (int v = 0; v < w; v++) { var e = v < cols ? pa[(long)(s + v) * next + (long)i * step] : Complex.Zero; d[2 * i * w + v] = e.Real; d[(2 * i + 1) * w + v] = e.Imaginary; }
                    d = (double*)f.Forward(x, x + 2 * n);
                    for (int i = 0; i < n; i++) for (int v = 0; v < cols; v++) pa[(long)(s + v) * next + (long)i * step] = new(d[2 * i * w + v], d[(2 * i + 1) * w + v]);
                }
        }

        /// <summary>作業場所の大きさ (Vector の数)</summary>
        public int ScratchLength(StemCosetLines p) => checked(2 * (N2 * p.LineCount + (2 * Layers + 2) * Math.Max(N1, N2)));

        /// <summary>dst = α (H − c) src − β dst (β = 0 か 1)。src・dst は 2N 個 ([実部, 虚部] の組)</summary>
        public void Apply(StemCosetLines p, Vector<double>* src, Vector<double>* dst, double alpha, Complex c, bool subtract, Vector<double>* scratch)
        {
            int lines = p.LineCount, nm = Math.Max(N1, N2); var mid = scratch; var buf = scratch + 2 * N2 * lines;
            // 1. n₂ → y
            for (int q = 0; q < lines; q++)
            {
                new Span<Vector<double>>(buf, 2 * N2).Clear();
                int len = p.LineLength[q], pos = p.LinePos2[q], head = Math.Min(len, N2 - pos); var s = src + 2 * p.LineStart[q];
                new Span<Vector<double>>(s, 2 * head).CopyTo(new(buf + 2 * pos, 2 * head));
                if (head < len) new Span<Vector<double>>(s + 2 * head, 2 * (len - head)).CopyTo(new(buf, 2 * (len - head)));
                var r = f2.Forward(buf, buf + 2 * nm);
                for (int y = 0; y < N2; y++) { var m = mid + 2 * (y * lines + q); m[0] = r[2 * y]; m[1] = r[2 * y + 1]; }
            }
            // 2. n₁ → x、ポテンシャルを掛けて戻す (戻りも前進の FFT を使い、添字の符号を変えて読む)
            var wave = stackalloc Vector<double>*[Layers]; var product = buf + 2 * nm * 2 * Layers;
            fixed (double* pr = vr, pi = vi)
                for (int y = 0; y < N2; y++)
                {
                    var row = mid + 2 * y * lines;
                    for (int l = 0; l < Layers; l++)
                    {
                        var b = buf + 4 * nm * l; new Span<Vector<double>>(b, 2 * N1).Clear();
                        for (int q = p.LayerLines[l]; q < p.LayerLines[l + 1]; q++) { var b1 = b + 2 * p.LinePos1[q]; b1[0] = row[2 * q]; b1[1] = row[2 * q + 1]; }
                        wave[l] = f1.Forward(b, b + 2 * nm);
                    }
                    for (int l = 0; l < Layers; l++)
                    {
                        bool first = true;
                        for (int l2 = Math.Max(0, l - M); l2 <= Math.Min(Layers - 1, l + M); l2++)
                        {
                            double* kr = pr + ((l2 - l + M) * N2 + y) * N1, ki = pi + ((l2 - l + M) * N2 + y) * N1; var b = wave[l2];
                            if (first) for (int x = 0; x < N1; x++) { Vector<double> ar = b[2 * x], ai = b[2 * x + 1], ur = new(kr[x]), ui = new(ki[x]); product[2 * x] = Vector.FusedMultiplyAdd(ar, ur, -(ai * ui)); product[2 * x + 1] = Vector.FusedMultiplyAdd(ar, ui, ai * ur); }
                            else for (int x = 0; x < N1; x++)
                                {
                                    Vector<double> ar = b[2 * x], ai = b[2 * x + 1], ur = new(kr[x]), ui = new(ki[x]);
                                    product[2 * x] = Vector.FusedMultiplyAdd(ar, ur, Vector.FusedMultiplyAdd(-ai, ui, product[2 * x])); product[2 * x + 1] = Vector.FusedMultiplyAdd(ar, ui, Vector.FusedMultiplyAdd(ai, ur, product[2 * x + 1]));
                                }
                            first = false;
                        }
                        var r = f1.Forward(product, product + 2 * nm);
                        for (int q = p.LayerLines[l]; q < p.LayerLines[l + 1]; q++) { int i = p.LinePos1[q] == 0 ? 0 : 2 * (N1 - p.LinePos1[q]); row[2 * q] = r[i]; row[2 * q + 1] = r[i + 1]; }
                    }
                }
            // 3. y → n₂、対角を足して漸化式へ
            var al = new Vector<double>(alpha);
            fixed (double* dr = p.DiagRe, di = p.DiagIm)
                for (int q = 0; q < lines; q++)
                {
                    for (int y = 0; y < N2; y++) { var m = mid + 2 * (y * lines + q); buf[2 * y] = m[0]; buf[2 * y + 1] = m[1]; }
                    var r = f2.Forward(buf, buf + 2 * nm); int i0 = p.LineStart[q], len = p.LineLength[q];
                    for (int i = 0, pos = p.LinePos2[q]; i < len; i++, pos = pos + 1 == N2 ? 0 : pos + 1)
                    {
                        int g = i0 + i, e = pos == 0 ? 0 : 2 * (N2 - pos); Vector<double> sr = src[2 * g], si = src[2 * g + 1], gr = new(dr[g] - c.Real), gi = new(di[g] - c.Imaginary);
                        var hr = Vector.FusedMultiplyAdd(gr, sr, Vector.FusedMultiplyAdd(-gi, si, r[e])); var hi = Vector.FusedMultiplyAdd(gr, si, Vector.FusedMultiplyAdd(gi, sr, r[e + 1]));
                        if (subtract) { dst[2 * g] = Vector.FusedMultiplyAdd(al, hr, -dst[2 * g]); dst[2 * g + 1] = Vector.FusedMultiplyAdd(al, hi, -dst[2 * g + 1]); }
                        else { dst[2 * g] = al * hr; dst[2 * g + 1] = al * hi; }
                    }
                }
        }
    }

    /// <summary>261219Cl 追加: FFT で掛け算する Chebyshev の伝播 (1 つの行列の、全部の入射の列)。
    /// <para>スペクトルの範囲 (中心 c、半幅 R₀) は、対角の範囲 + 実空間のポテンシャルの値の範囲で決める確かな限界 (円の中への射影で数値域は広がらない)。</para>
    /// <para>吸収があると、漸化式の途中の値 T_k が増える。数値域が |実部| ≤ ρ = R₀/R、|虚部| ≤ δ = D₀/R の長方形に入るとき、
    /// ‖T_k‖ ≤ (1 + √2) cosh(k u)、u = asinh(δ/√(1 − ρ²)) (Crouzeix–Palencia の定理と Bernstein の楕円、codex2 a23 §3)。k u ≤ 2 に収まるように、R の倍率と区間の長さを決める</para></summary>
    internal sealed unsafe class StemCosetFftPropagator
    {
        const double MaxGrowth = 2; static readonly double[] scales = [1.002, 1.01, 1.03, 1.08];
        readonly StemCosetFft op; readonly StemCosetLines lines; readonly int rs; readonly Complex c; readonly double r0, d0; readonly ParallelOptions options; readonly Func<bool> stop; readonly Complex[] psi;
        public Complex[] Psi => psi; public int Terms { get; private set; }
        /// <summary>H の実部の範囲 (nm⁻¹)</summary>
        public double Lo { get; } public double Hi { get; }

        public StemCosetFftPropagator(StemCosetFft op, StemCosetPart part, ParallelOptions options, Func<bool> stop)
        {
            (this.op, lines, rs, this.options, this.stop, psi) = (op, part.Lines, part.Members.Length, options, stop, (Complex[])part.B.Clone());
            (Lo, Hi) = (lines.DiagRe.Min() + op.ReLo, lines.DiagRe.Max() + op.ReHi);
            double imLo = lines.DiagIm.Min() + op.ImLo, imHi = lines.DiagIm.Max() + op.ImHi;
            c = new((Lo + Hi) / 2, (imLo + imHi) / 2); r0 = Math.Max((Hi - Lo) / 2, 1e-6); d0 = (imHi - imLo) / 2;
        }

        double Growth(double scale) => d0 < 1e-12 * r0 ? 0 : Math.Asinh(d0 / (r0 * scale * Math.Sqrt(1 - 1 / (scale * scale)))); // u
        static int TermLimit(double tau) => (int)Math.Ceiling(tau + 12 * Math.Cbrt(Math.Max(tau, 1)) + 20);

        /// <summary>途中の値が増えすぎない区間の長さの上限 (nm)</summary>
        public double MaxStep()
        {
            double best = 0;
            foreach (var s in scales)
            {
                double u = Growth(s); if (u == 0) return double.PositiveInfinity;
                double k = MaxGrowth / u, lo = 0, hi = k; // TermLimit(τ) ≤ k となる最大の τ
                for (int i = 0; i < 60; i++) { double m = (lo + hi) / 2; if (m + 12 * Math.Cbrt(Math.Max(m, 1)) + 21 <= k) lo = m; else hi = m; }
                best = Math.Max(best, lo / (2 * Math.PI * r0 * s));
            }
            return Math.Max(best, 1 / (2 * Math.PI * r0)); // 下限は τ = 1 (ここまで短ければ項は 30 個ほどで、吸収が半幅と同じ大きさでも桁落ちは小さい)
        }

        /// <summary>今の深さから z だけ進んだ所の ψ を out へ (z は昇順、最後の z へ状態を進める)</summary>
        /// <param name="tol">打ち切りの誤差 (振幅) の上限</param>
        public void Advance(double[] z, Complex[] output, double tol)
        {
            int nz = z.Length, n = lines.N, w = Vector<double>.Count;
            double scale = scales[^1], u = 0;
            foreach (var s in scales) { scale = s; u = Growth(s); if (TermLimit(2 * Math.PI * r0 * s * z[^1]) * u <= MaxGrowth) break; }
            double r = r0 * scale; int kMax = TermLimit(2 * Math.PI * r * z[^1]);
            var js = z.Select(x => BesselJs(kMax, 2 * Math.PI * r * x)).ToArray();
            double bound = u == 0 ? 2 : 2 * (1 + Math.Sqrt(2));
            var last = js.Select(j => { int k = kMax; double tail = 0; while (k > 0 && (tail += bound * Math.Abs(j[k]) * Math.Cosh(k * u)) < tol) k--; return k; }).ToArray(); kMax = last.Max(); // 省く項の和 < tol
            // 261219Cl 追加 (codex2 a25): 項の大きさの和 × 丸め = 桁落ちの上限。MaxStep の下限の長さまで短くしても吸収が強すぎるときは、黙って桁を失わずに止める (ふつうの結晶では 1e-12 以下)
            var longest = js[^1]; double size = 0; for (int k = 0; k <= kMax; k++) size += bound * Math.Abs(longest[k]) * Math.Cosh(k * u);
            if (!(size * 1e-15 < 1e-8)) throw new InvalidOperationException(FormattableString.Invariant($"The propagation cannot be calculated accurately (absorption too strong: terms up to {size:e1})."));
            Terms += kMax;
            var phase = z.Select(x => Complex.Exp(new Complex(0, 2 * Math.PI) * c * x)).ToArray();
            Parallel.For(0, (rs + w - 1) / w, options, batch =>
            {
                if (stop()) return; // 261219Cl 追加 (codex2 a27): 作業域を確保する前に
                int u0 = batch * w, cols = Math.Min(w, rs - u0);
                var mem = (Vector<double>*)NativeMemory.AlignedAlloc((nuint)(((4 + 2L * nz) * n + op.ScratchLength(lines)) * sizeof(Vector<double>)), 64);
                try
                {
                    Vector<double>* t0 = mem, t1 = mem + 2 * n, acc = mem + 4 * n, scratch = acc + 2L * nz * n;
                    new Span<Vector<double>>(t0, 2 * n).Clear(); for (int q = 0; q < nz; q++) new Span<Vector<double>>(acc + 2L * q * n, 2 * n).Clear();
                    for (int i = 0; i < n; i++) for (int v = 0; v < cols; v++) { var a = psi[(u0 + v) * n + lines.Perm[i]]; ((double*)(t0 + 2 * i))[v] = a.Real; ((double*)(t0 + 2 * i + 1))[v] = a.Imaginary; }
                    for (int k = 0; k <= kMax; k++)
                    {
                        if ((k & 15) == 15 && stop()) return; // 取り消し: 出力は途中のまま (呼び出し側が stop を見て捨てる)
                        if (k == 1) op.Apply(lines, t0, t1, 1 / r, c, false, scratch);
                        else if (k > 1) { op.Apply(lines, t1, t0, 2 / r, c, true, scratch); var s = t0; t0 = t1; t1 = s; }
                        var t = k == 0 ? t0 : t1;
                        for (int q = 0; q < nz; q++) // out_q += (2 − δ) i^k J_k T_k
                        {
                            if (k > last[q]) continue;
                            var f = new Vector<double>((k == 0 ? 1 : 2) * ((k & 2) == 0 ? 1 : -1) * js[q][k]); var o = acc + 2L * q * n;
                            if ((k & 1) == 0) for (int i = 0; i < 2 * n; i++) o[i] = Vector.FusedMultiplyAdd(f, t[i], o[i]);
                            else for (int i = 0; i < 2 * n; i += 2) { o[i] = Vector.FusedMultiplyAdd(-f, t[i + 1], o[i]); o[i + 1] = Vector.FusedMultiplyAdd(f, t[i], o[i + 1]); }
                        }
                    }
                    for (int q = 0; q < nz; q++) for (int v = 0; v < cols; v++)
                        {
                            var a = (double*)(acc + 2L * q * n); var dst = output.AsSpan((q * rs + u0 + v) * n, n);
                            for (int i = 0; i < n; i++) dst[lines.Perm[i]] = new Complex(a[2L * i * w + v], a[(2L * i + 1) * w + v]) * phase[q];
                        }
                }
                finally { NativeMemory.AlignedFree(mem); }
            });
            if (!stop()) Array.Copy(output, psi.Length * (nz - 1), psi, 0, psi.Length);
        }

        /// <summary>今の波の、入射 1 つあたりの強度の和の最大 (吸収が無ければ 1 のまま。発散していないかの検査)</summary>
        // public double MaxNorm() => Enumerable.Range(0, rs).Max(v => { double s = 0; foreach (var a in psi.AsSpan(v * lines.N, lines.N)) s += a.Real * a.Real + a.Imaginary * a.Imaginary; return s; }); // 261219Cl 変更前
        public (double Max, double Deviation) MaxNorm() // 261219Cl 変更: 1 からのずれの最大も返す (最大だけでは、失われた強度が見えない)
        {
            var norms = Enumerable.Range(0, rs).Select(v => { double s = 0; foreach (var a in psi.AsSpan(v * lines.N, lines.N)) s += a.Real * a.Real + a.Imaginary * a.Imaginary; return s; }).ToArray();
            return (norms.Max(), norms.Max(s => Math.Abs(s - 1)));
        }
    }
}
