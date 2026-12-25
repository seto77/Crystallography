using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace Crystallography;

/// <summary>261223Cl 新規: 長さ N の複素 FFT (e^{−2πi jk/N}、規格化なし) を、SIMD の幅の本数だけ同時に行う。Stockham 法、基数 2・3・4・5。
/// データは [実部, 虚部] の組の並び (1 要素 = <see cref="Vector{T}"/> の幅の本数)。<see cref="BetheMethod"/> の LaneFft (倍精度だけ) を単精度でも使えるようにしたもの</summary>
internal sealed unsafe class LaneFft<T> where T : unmanaged, IBinaryFloatingPointIeee754<T>
{
    public readonly int N; readonly int[] radix; readonly Vector<T>[][] tw;
    static Vector<T> C(double x) => new(T.CreateTruncating(x));

    public LaneFft(int n)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        N = n; radix = Factor(n) ?? throw new ArgumentOutOfRangeException(nameof(n)); tw = new Vector<T>[radix.Length][];
        for (int s = 0, l = 1; s < radix.Length; l *= radix[s], s++)
        {
            int r = radix[s]; var t = tw[s] = new Vector<T>[2 * l * (r - 1)];
            for (int j = 0, c = 0; j < l; j++) for (int p = 1; p < r; p++)
                {
                    var (sin, cos) = Math.SinCos(-2 * Math.PI * ((long)j * p % (l * r)) / (l * r));
                    t[c++] = C(cos); t[c++] = C(sin);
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

    /// <summary>min 以上で multiple の倍数のうち、いちばん手間の少ない長さ</summary>
    public static int GoodSize(int min, int multiple = 1)
    {
        ArgumentOutOfRangeException.ThrowIfGreaterThan(min, 1 << 20); ArgumentOutOfRangeException.ThrowIfLessThan(multiple, 1); if (Factor(multiple) == null) throw new ArgumentOutOfRangeException(nameof(multiple)); // 2・3・5 以外の素因数があると、使える長さが無い
        int best = 0; double cost = double.PositiveInfinity;
        for (int n = (Math.Max(min, 2) + multiple - 1) / multiple * multiple; n <= 2 * Math.Max(min, 2) + multiple; n += multiple)
            if (Factor(n) is { } f && (double)n * n * (2 + f.Sum(r => r switch { 2 => 5.0, 3 => 9.3, 4 => 8.5, _ => 13.6 })) is var c && c < cost) (best, cost) = (n, c);
        return best;
    }

    /// <summary>x (長さ 2N) を変換する。y は同じ大きさの作業場所。結果のある方 (x か y) を返す</summary>
    public Vector<T>* Forward(Vector<T>* x, Vector<T>* y)
    {
        int l = 1;
        for (int s = 0; s < radix.Length; s++)
        {
            int r = radix[s], m = N / (l * r);
            fixed (Vector<T>* t = tw[s])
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

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Vector<T> Fma(Vector<T> a, Vector<T> b, Vector<T> c) => typeof(T) == typeof(double)
        ? Vector.FusedMultiplyAdd(a.As<T, double>(), b.As<T, double>(), c.As<T, double>()).As<double, T>()
        : Vector.FusedMultiplyAdd(a.As<T, float>(), b.As<T, float>(), c.As<T, float>()).As<float, T>();

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Pass2(int l, int m, Vector<T>* x, Vector<T>* y, Vector<T>* t)
    {
        int s = 2 * l * m;
        for (int j = 0; j < l; j++, t += 2)
        {
            Vector<T> wr = t[0], wi = t[1];
            for (int k = 0; k < m; k++)
            {
                var a = x + 2 * (j + l * k); var b = y + 2 * (j + 2 * l * k);
                Vector<T> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1];
                if (l > 1) { var u = br; br = Fma(u, wr, -(bi * wi)); bi = Fma(u, wi, bi * wr); }
                b[0] = ar + br; b[1] = ai + bi; b[2 * l] = ar - br; b[2 * l + 1] = ai - bi;
            }
        }
    }
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Pass3(int l, int m, Vector<T>* x, Vector<T>* y, Vector<T>* t)
    {
        int s = 2 * l * m; var h = C(-0.5); var q = C(Math.Sqrt(0.75));
        for (int j = 0; j < l; j++, t += 4)
        {
            Vector<T> w1r = t[0], w1i = t[1], w2r = t[2], w2i = t[3];
            for (int k = 0; k < m; k++)
            {
                var a = x + 2 * (j + l * k); var b = y + 2 * (j + 3 * l * k);
                Vector<T> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1];
                if (l > 1)
                {
                    var u = br; br = Fma(u, w1r, -(bi * w1i)); bi = Fma(u, w1i, bi * w1r);
                    u = cr; cr = Fma(u, w2r, -(ci * w2i)); ci = Fma(u, w2i, ci * w2r);
                }
                Vector<T> pr = br + cr, pi = bi + ci, mr = (br - cr) * q, mi = (bi - ci) * q;
                Vector<T> er = Fma(pr, h, ar), ei = Fma(pi, h, ai);
                b[0] = ar + pr; b[1] = ai + pi;
                b[2 * l] = er + mi; b[2 * l + 1] = ei - mr; // −i·m
                b[4 * l] = er - mi; b[4 * l + 1] = ei + mr;
            }
        }
    }
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Pass4(int l, int m, Vector<T>* x, Vector<T>* y, Vector<T>* t)
    {
        int s = 2 * l * m;
        for (int j = 0; j < l; j++, t += 6)
        {
            Vector<T> w1r = t[0], w1i = t[1], w2r = t[2], w2i = t[3], w3r = t[4], w3i = t[5];
            for (int k = 0; k < m; k++)
            {
                var a = x + 2 * (j + l * k); var b = y + 2 * (j + 4 * l * k);
                Vector<T> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1], dr = a[3 * s], di = a[3 * s + 1];
                if (l > 1)
                {
                    var u = br; br = Fma(u, w1r, -(bi * w1i)); bi = Fma(u, w1i, bi * w1r);
                    u = cr; cr = Fma(u, w2r, -(ci * w2i)); ci = Fma(u, w2i, ci * w2r);
                    u = dr; dr = Fma(u, w3r, -(di * w3i)); di = Fma(u, w3i, di * w3r);
                }
                Vector<T> s0r = ar + cr, s0i = ai + ci, s1r = ar - cr, s1i = ai - ci, s2r = br + dr, s2i = bi + di, s3r = br - dr, s3i = bi - di;
                b[0] = s0r + s2r; b[1] = s0i + s2i;
                b[2 * l] = s1r + s3i; b[2 * l + 1] = s1i - s3r;
                b[4 * l] = s0r - s2r; b[4 * l + 1] = s0i - s2i;
                b[6 * l] = s1r - s3i; b[6 * l + 1] = s1i + s3r;
            }
        }
    }
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Pass5(int l, int m, Vector<T>* x, Vector<T>* y, Vector<T>* t)
    {
        int s = 2 * l * m;
        Vector<T> c1 = C(Math.Cos(2 * Math.PI / 5)), c2 = C(Math.Cos(4 * Math.PI / 5)), s1 = C(Math.Sin(2 * Math.PI / 5)), s2 = C(Math.Sin(4 * Math.PI / 5));
        for (int j = 0; j < l; j++, t += 8)
            for (int k = 0; k < m; k++)
            {
                var a = x + 2 * (j + l * k); var b = y + 2 * (j + 5 * l * k);
                Vector<T> ar = a[0], ai = a[1], br = a[s], bi = a[s + 1], cr = a[2 * s], ci = a[2 * s + 1], dr = a[3 * s], di = a[3 * s + 1], er = a[4 * s], ei = a[4 * s + 1];
                if (l > 1)
                {
                    var u = br; br = Fma(u, t[0], -(bi * t[1])); bi = Fma(u, t[1], bi * t[0]);
                    u = cr; cr = Fma(u, t[2], -(ci * t[3])); ci = Fma(u, t[3], ci * t[2]);
                    u = dr; dr = Fma(u, t[4], -(di * t[5])); di = Fma(u, t[5], di * t[4]);
                    u = er; er = Fma(u, t[6], -(ei * t[7])); ei = Fma(u, t[7], ei * t[6]);
                }
                Vector<T> p1r = br + er, p1i = bi + ei, m1r = br - er, m1i = bi - ei, p2r = cr + dr, p2i = ci + di, m2r = cr - dr, m2i = ci - di;
                Vector<T> a1r = Fma(p1r, c1, Fma(p2r, c2, ar)), a1i = Fma(p1i, c1, Fma(p2i, c2, ai)), a2r = Fma(p1r, c2, Fma(p2r, c1, ar)), a2i = Fma(p1i, c2, Fma(p2i, c1, ai));
                Vector<T> b1r = Fma(m1r, s1, m2r * s2), b1i = Fma(m1i, s1, m2i * s2), b2r = Fma(m1r, s2, -(m2r * s1)), b2i = Fma(m1i, s2, -(m2i * s1));
                b[0] = ar + p1r + p2r; b[1] = ai + p1i + p2i;
                b[2 * l] = a1r + b1i; b[2 * l + 1] = a1i - b1r;
                b[4 * l] = a2r + b2i; b[4 * l + 1] = a2i - b2r;
                b[6 * l] = a2r - b2i; b[6 * l + 1] = a2i + b2r;
                b[8 * l] = a1r - b1i; b[8 * l + 1] = a1i + b1r;
            }
    }
}

/// <summary>261223Cl 新規: 64 バイト境界の作業用メモリ</summary>
internal sealed unsafe class NativeBuffer<T> : IDisposable where T : unmanaged
{
    public T* P { get; private set; } public readonly long Length;
    public NativeBuffer(long length) { Length = length; P = (T*)NativeMemory.AlignedAlloc((nuint)(length * sizeof(T)), 64); Clear(); }
    public void Clear() => NativeMemory.Clear(P, (nuint)(Length * sizeof(T)));
    public void Dispose() { if (P != null) NativeMemory.AlignedFree(P); P = null; GC.SuppressFinalize(this); }
    ~NativeBuffer() { if (P != null) NativeMemory.AlignedFree(P); }
}

/// <summary>261223Cl 新規: 等間隔の格子の上の波を、格子の点の間で読むための補間。1 つの向きにつき <see cref="Points"/> 点の、Kaiser–Bessel の核による重みつきの和。
/// 核は高い波数を弱めるので、先に逆空間で <see cref="Gain"/> (核の Fourier 変換の逆数) を掛けておく。残る誤差は、読む位置によって符号の変わる折り返しで、その二乗平均は、
/// 1 標本あたり 0.2 周期の波で 1e-4、0.33 周期で 5e-4、0.4 周期で 2e-3、0.4545 周期 (格子が帯域の 2.2 倍の細かさのときの、帯域の端) で 5e-2。強度の平均への影響は、その二乗</summary>
internal static class GridReader
{
    public const int Points = 6, Steps = 1024;
    const double beta = 10.4; // 帯域の端までの誤差が小さくなる値 (大きくすると、低い波数の誤差が減って端の誤差が増える)
    /// <summary>重み [小数部 × Steps][8] (小数部 f、整数部 i の位置を、格子の点 i − 2 〜 i + 3 から読む。残りの 2 つは 0)</summary>
    public static readonly float[] Weight = MakeWeight();
    static float[] MakeWeight()
    {
        static double I0(double x) { double sum = 1, term = 1; for (int k = 1; term > 1e-17 * sum; k++) { term *= x * x / (4.0 * k * k); sum += term; } return sum; }
        var w = new float[(Steps + 1) * 8]; double scale = 1 / Transform(0);
        for (int i = 0; i <= Steps; i++) for (int a = 0; a < Points; a++) { double x = 2 * (a - (Points / 2 - 1) - (double)i / Steps) / Points, r = 1 - x * x; w[i * 8 + a] = r >= 0 ? (float)(scale * I0(beta * Math.Sqrt(r))) : 0; }
        return w;
    }
    static double Transform(double f) { double r = Math.Sqrt(beta * beta - Math.PI * Math.PI * Points * Points * f * f); return Points * Math.Sinh(r) / r; }
    /// <summary>1 標本あたり f 周期の波に、先に掛けておく値</summary>
    public static double Gain(double f) => Transform(0) / Transform(f);
}

/// <summary>261223Cl 新規: 格子の点ごとに独立で乱雑な源 Values·(±1 ± i)。Values は Rows 行 × Blocks 束の範囲のくり返し (実空間の並びの実数)。符号は Seed で決まる</summary>
internal readonly unsafe struct NoiseSource(float* values, int rows, int blocks, ulong seed)
{
    public readonly float* Values = values; public readonly int Rows = rows, Blocks = blocks; public readonly ulong Seed = seed;
}

/// <summary>261223Cl 新規: 1 枚の大きな波 (単精度の複素数、N1 × N2) の 2 次元 FFT。
/// <para>実空間の並びは、第 2 の添字 j を SIMD の幅 W 本ずつの束にした [束][i][実部 W, 虚部 W]。逆空間の並びは、第 1 の添字を束にした [束][k][実部 W, 虚部 W]。
/// 束の中は 1 本の 1 次元 FFT の作業場所そのものなので、主記憶を何度も読まない。逆空間では、帯域の中にかかる束だけを変換する。</para></summary>
internal sealed unsafe class PlaneFft
{
    public readonly int N1, N2; public static int W => Vector<float>.Count;
    readonly LaneFft<float> f1, f2;
    /// <summary>逆空間で値を持つ束 (第 1 の添字 / W)</summary>
    public readonly int[] Used; readonly bool[] used; readonly float[] gain1, gain2;
    /// <summary>波 1 枚の float の数</summary>
    public long Size => 2L * N1 * N2;

    /// <param name="keep">逆空間の第 1 の添字 (−N1/2 〜 N1/2) の行に、値を持つ点があるか</param>
    public PlaneFft(int n1, int n2, Func<int, bool> keep)
    {
        if (n1 % W != 0 || n2 % W != 0) throw new ArgumentException("The sizes must be multiples of the SIMD width.");
        N1 = n1; N2 = n2; f1 = new(n1); f2 = new(n2); used = new bool[n1 / W];
        static float[] Gains(int n) => [.. Enumerable.Range(0, n).Select(i => (float)GridReader.Gain((double)Math.Min(i, n - i) / n))]; (gain1, gain2) = (Gains(n1), Gains(n2));
        for (int i = 0; i < n1; i++) if (keep(i <= n1 / 2 ? i : i - n1)) used[i / W] = true;
        Used = [.. Enumerable.Range(0, used.Length).Where(b => used[b])];
    }

    /// <summary>z ← F⁻¹[P · F[T·z]] (z・T は実空間の並び、P は逆空間の並び。1/(N1·N2) は P に入れておく)。read があれば、<see cref="GridReader"/> で読むための波も作る。
    /// spec・spec2・scratch は作業場所 (spec は Size、scratch は 2·max(N1, N2)·W)。
    /// source があれば、T·z に乱雑な源を足す</summary>
    public void Step(float* z, float* t, float* p, float* read, float* spec, float* spec2, float* scratch, NoiseSource source = default)
    {
        ToReciprocal(z, t, spec, scratch, source);
        var y = (Vector<float>*)scratch;
        foreach (int ib in Used)
        {
            var s = (Vector<float>*)spec + 2L * ib * N2; var q = (Vector<float>*)p + 2L * ib * N2;
            var r = f2.Forward(s, y);
            for (int k = 0; k < N2; k++) // 掛けて、逆変換のために実部と虚部を入れ替える (F⁻¹[a] = 入れ替え(F[入れ替え(a)]))
            {
                Vector<float> re = r[2 * k], im = r[2 * k + 1], pr = q[2 * k], pi = q[2 * k + 1];
                r[2 * k] = Vector.FusedMultiplyAdd(re, pi, im * pr); r[2 * k + 1] = Vector.FusedMultiplyAdd(re, pr, -(im * pi));
            }
            if (read != null) Compensate(r, (Vector<float>*)spec2 + 2L * ib * N2, ib);
            f2.Forward(r, r == s ? y : s); // 2 回の変換で必ず s に戻る
            if (read != null) Columns(spec2, ib, y);
        }
        FromSwapped(spec, z, scratch); if (read != null) FromSwapped(spec2, read, scratch);
    }

    /// <summary>x = F⁻¹[a] (a は逆空間の並びで、変えない)。reading なら、<see cref="GridReader"/> で読むための波にする</summary>
    public void ToReal(float* a, float* x, bool reading, float* spec, float* scratch)
    {
        var y = (Vector<float>*)scratch;
        foreach (int ib in Used)
        {
            var s = (Vector<float>*)spec + 2L * ib * N2; var c = (Vector<float>*)a + 2L * ib * N2;
            for (int k = 0; k < N2; k++) { Vector<float> re = c[2 * k], im = c[2 * k + 1]; s[2 * k] = im; s[2 * k + 1] = re; }
            if (reading) Compensate(s, s, ib);
            Columns(spec, ib, y);
        }
        FromSwapped(spec, x, scratch);
    }
    /// <summary>b ← a × 補間のための補正 (束 ib)</summary>
    void Compensate(Vector<float>* a, Vector<float>* b, int ib)
    {
        var g = new Vector<float>(gain1, ib * W);
        for (int k = 0; k < N2; k++) { var f = g * new Vector<float>(gain2[k]); b[2 * k] = a[2 * k] * f; b[2 * k + 1] = a[2 * k + 1] * f; }
    }
    /// <summary>束 ib を第 2 の向きに変換する (結果は同じ場所)</summary>
    void Columns(float* spec, int ib, Vector<float>* y)
    {
        var s = (Vector<float>*)spec + 2L * ib * N2; var r = f2.Forward(s, y);
        if (r != s) Buffer.MemoryCopy(r, s, 2L * N2 * sizeof(Vector<float>), 2L * N2 * sizeof(Vector<float>));
    }

    /// <summary>x·t (t が null なら x) に乱雑な源を足したもの (<see cref="Step"/>) を第 1 の向きに変換し、逆空間の並びへ移す (第 2 の向きはまだ)。x は壊れる</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    void ToReciprocal(float* x, float* t, float* spec, float* scratch, NoiseSource source)
    {
        int w = W; var y = (Vector<float>*)scratch; uint* start = stackalloc uint[w]; var top = new Vector<uint>(0x80000000);
        for (int jb = 0; jb < N2 / w; jb++)
        {
            var a = (Vector<float>*)x + 2L * jb * N1; var b = (Vector<float>*)t + 2L * jb * N1;
            if (t != null)
                for (int i = 0; i < N1; i++)
                {
                    Vector<float> re = a[2 * i], im = a[2 * i + 1], tr = b[2 * i], ti = b[2 * i + 1];
                    a[2 * i] = Vector.FusedMultiplyAdd(re, tr, -(im * ti)); a[2 * i + 1] = Vector.FusedMultiplyAdd(re, ti, im * tr);
                }
            if (source.Values != null) // 符号は xorshift32 (列ごとに別の種) の上の 2 ビット。どの 2 つも互いに相関が無い
            {
                for (int n = 0; n < w; n++) start[n] = (uint)SplitMix.Hash(source.Seed + (ulong)(jb * w + n)) | 1; var state = *(Vector<uint>*)start; var s = (Vector<uint>*)source.Values + (long)(jb % source.Blocks) * source.Rows;
                for (int i = 0, k = 0; i < N1; i++)
                {
                    state ^= Vector.ShiftLeft(state, 13); state ^= Vector.ShiftRightLogical(state, 17); state ^= Vector.ShiftLeft(state, 5);
                    a[2 * i] += Vector.AsVectorSingle(s[k] ^ (state & top)); a[2 * i + 1] += Vector.AsVectorSingle(s[k] ^ (Vector.ShiftLeft(state, 1) & top)); if (++k == source.Rows) k = 0;
                }
            }
            var r = f1.Forward(a, y);
            foreach (int ib in Used) Transpose((float*)(r + 2L * ib * w), (float*)((Vector<float>*)spec + 2L * (ib * N2 + jb * w)));
        }
    }

    /// <summary>第 2 の向きの逆変換が済んだもの (実部と虚部が入れ替わっている) から、実空間の並びの波を作る</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    void FromSwapped(float* spec, float* x, float* scratch)
    {
        int w = W; var y = (Vector<float>*)scratch;
        for (int jb = 0; jb < N2 / w; jb++)
        {
            var a = (Vector<float>*)x + 2L * jb * N1;
            for (int ib = 0; ib < used.Length; ib++)
                if (used[ib]) Transpose((float*)((Vector<float>*)spec + 2L * (ib * N2 + jb * w)), (float*)(a + 2L * ib * w));
                else NativeMemory.Clear(a + 2L * ib * w, (nuint)(2 * w * sizeof(Vector<float>)));
            var r = f1.Forward(a, y);
            for (int i = 0; i < N1; i++) { Vector<float> re = r[2 * i + 1], im = r[2 * i]; a[2 * i] = re; a[2 * i + 1] = im; }
        }
    }

    /// <summary>W 行 × W 列の複素数の転置。入力も出力も [行][実部 W, 虚部 W]</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    static void Transpose(float* a, float* b)
    {
        int w = W;
        if (w == 8 && Avx.IsSupported)
        {
            for (int c = 0; c < 2; c++) // 実部、虚部
            {
                float* s = a + 8 * c, d = b + 8 * c;
                Vector256<float> r0 = Avx.LoadVector256(s), r1 = Avx.LoadVector256(s + 16), r2 = Avx.LoadVector256(s + 32), r3 = Avx.LoadVector256(s + 48), r4 = Avx.LoadVector256(s + 64), r5 = Avx.LoadVector256(s + 80), r6 = Avx.LoadVector256(s + 96), r7 = Avx.LoadVector256(s + 112);
                Vector256<float> t0 = Avx.UnpackLow(r0, r1), t1 = Avx.UnpackHigh(r0, r1), t2 = Avx.UnpackLow(r2, r3), t3 = Avx.UnpackHigh(r2, r3), t4 = Avx.UnpackLow(r4, r5), t5 = Avx.UnpackHigh(r4, r5), t6 = Avx.UnpackLow(r6, r7), t7 = Avx.UnpackHigh(r6, r7);
                r0 = Avx.Shuffle(t0, t2, 0x44); r1 = Avx.Shuffle(t0, t2, 0xEE); r2 = Avx.Shuffle(t1, t3, 0x44); r3 = Avx.Shuffle(t1, t3, 0xEE);
                r4 = Avx.Shuffle(t4, t6, 0x44); r5 = Avx.Shuffle(t4, t6, 0xEE); r6 = Avx.Shuffle(t5, t7, 0x44); r7 = Avx.Shuffle(t5, t7, 0xEE);
                Avx.Store(d, Avx.Permute2x128(r0, r4, 0x20)); Avx.Store(d + 16, Avx.Permute2x128(r1, r5, 0x20)); Avx.Store(d + 32, Avx.Permute2x128(r2, r6, 0x20)); Avx.Store(d + 48, Avx.Permute2x128(r3, r7, 0x20));
                Avx.Store(d + 64, Avx.Permute2x128(r0, r4, 0x31)); Avx.Store(d + 80, Avx.Permute2x128(r1, r5, 0x31)); Avx.Store(d + 96, Avx.Permute2x128(r2, r6, 0x31)); Avx.Store(d + 112, Avx.Permute2x128(r3, r7, 0x31));
            }
            return;
        }
        for (int i = 0; i < w; i++) for (int j = 0; j < w; j++) { b[2 * w * j + i] = a[2 * w * i + j]; b[2 * w * j + w + i] = a[2 * w * i + w + j]; }
    }

    /// <summary>逆空間の並びでの (第 1 の添字 h1、第 2 の添字 h2。どちらも負でよい) の実部の位置 (虚部は + W)</summary>
    public long ReciprocalIndex(int h1, int h2) { int i = h1 < 0 ? h1 + N1 : h1, k = h2 < 0 ? h2 + N2 : h2, w = W; return ((long)(i / w) * N2 + k) * 2 * w + i % w; }
    /// <summary>実空間の並びでの (i, j) の実部の位置 (虚部は + W)</summary>
    public long RealIndex(int i, int j) { int w = W; return ((long)(j / w) * N1 + i) * 2 * w + j % w; }
}
