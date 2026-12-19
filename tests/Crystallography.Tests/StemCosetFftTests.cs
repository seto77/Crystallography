using System.Numerics;
using System.Runtime.InteropServices;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261219Cl 新規: STEM の行列共有の方法の FFT の部品 (BetheMethod.StemCosetFft.cs・StemCosetPropagate.cs) を、直接の計算と比べる。native は要らない</summary>
public unsafe class StemCosetFftTests(ITestOutputHelper output)
{
    /// <summary>FFT = 定義どおりの離散 Fourier 変換。基数 2・3・4・5 を通る長さで、並べた列ごとに違う値</summary>
    [Fact]
    public void LaneFft_MatchesTheDefinition()
    {
        var rng = new Random(1);
        foreach (int n in new[] { 1, 2, 3, 4, 5, 6, 8, 9, 15, 16, 20, 25, 27, 36, 48, 60, 75, 100, 120, 128, 135 })
        {
            int w = Vector<double>.Count;
            var x = (Vector<double>*)NativeMemory.AlignedAlloc((nuint)(4 * n * sizeof(Vector<double>)), 64);
            try
            {
                var d = (double*)x; var input = new Complex[w][];
                for (int v = 0; v < w; v++) { input[v] = new Complex[n]; for (int i = 0; i < n; i++) { input[v][i] = new(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5); d[2 * i * w + v] = input[v][i].Real; d[(2 * i + 1) * w + v] = input[v][i].Imaginary; } }
                var r = (double*)new BetheMethod.LaneFft(n).Forward(x, x + 2 * n);
                for (int v = 0; v < w; v++)
                    for (int k = 0; k < n; k++)
                    {
                        Complex s = 0; for (int i = 0; i < n; i++) s += input[v][i] * Complex.FromPolarCoordinates(1, -2 * Math.PI * ((long)i * k % n) / n);
                        Assert.True((s - new Complex(r[2 * k * w + v], r[(2 * k + 1) * w + v])).Magnitude < 1e-12 * Math.Sqrt(n) * 10, $"n = {n}, lane {v}, k = {k}");
                    }
            }
            finally { NativeMemory.AlignedFree(x); }
        }
        Assert.All(Enumerable.Range(1, 400), m => Assert.InRange(BetheMethod.LaneFft.GoodSize(m), m, 2 * Math.Max(m, 2)));
        Assert.Throws<ArgumentOutOfRangeException>(() => new BetheMethod.LaneFft(7));
    }

    /// <summary>斜交の格子 (b₁ = (1, 0)、b₂ = (0.37, 0.91)、b₃ = (0.45, 0.3)) の円の基底 (層 −L〜L) と、その行列の部品。
    /// 行列要素は (行 − 列の n₁・n₂、列の層 − 行の層) だけで決まる乱数。absorb = 反エルミートの部分の大きさの比、asymmetric ならエルミートでもない</summary>
    private static (BetheMethod.StemCosetLines Lines, BetheMethod.StemCosetFft Op, Complex[,] H) Make(double p, int layers, int m, double kx, double ky, double absorb, bool asymmetric, int seed)
    {
        double b2x = 0.37, b2y = 0.91, b3x = 0.45, b3y = 0.3, c2 = b3y / b2y, c1 = b3x - c2 * b2x;
        var labels = new List<(int N1, int N2, int L)>(); var diag = new List<Complex>(); int box = (int)(3 * p) + 4;
        for (int l = -layers; l <= layers; l++) for (int n1 = -box; n1 <= box; n1++) for (int n2 = -box; n2 <= box; n2++)
                {
                    double x = kx + n1 + n2 * b2x + l * b3x, y = ky + n2 * b2y + l * b3y;
                    if (x * x + y * y <= p * p) { labels.Add((n1, n2, l)); diag.Add(new(-0.02 * (x * x + y * y) - 0.1 * l, absorb * 0.05)); }
                }
        Complex Element(int n1, int n2, int d)
        {
            if (n1 == 0 && n2 == 0 && d == 0) return 0;
            static Complex Random(int a, int b, int c, int s) { var r = new Random(a * 73856093 ^ b * 19349663 ^ c * 83492791 ^ s); return new(r.NextDouble() - 0.5, r.NextDouble() - 0.5); }
            double f = 0.2 / (1 + n1 * n1 + n2 * n2 + d * d);
            if (asymmetric) return f * Random(n1, n2, d, seed);
            var u = Random(n1, n2, d, seed) + Complex.Conjugate(Random(-n1, -n2, -d, seed)); var v = Random(n1, n2, d, seed + 7) + Complex.Conjugate(Random(-n1, -n2, -d, seed + 7));
            return f * (u + Complex.ImaginaryOne * absorb * v);
        }
        // 円の半径の、格子の座標での長さ (b₂ を法とした b₁ の向きなど)
        double h1 = p * Math.Sqrt(b2x * b2x + b2y * b2y) / b2y, h2 = p / b2y;
        var op = new BetheMethod.StemCosetFft(h1, h2, c1, c2, m, layers, Element, new ParallelOptions { MaxDegreeOfParallelism = 2 });
        int n = labels.Count; var h = new Complex[n, n];
        for (int g = 0; g < n; g++) for (int k = 0; k < n; k++)
                h[g, k] = g == k ? diag[g] : Math.Abs(labels[k].L - labels[g].L) <= m ? Element(labels[g].N1 - labels[k].N1, labels[g].N2 - labels[k].N2, labels[k].L - labels[g].L) : 0;
        return (new BetheMethod.StemCosetLines([.. labels], [.. diag], layers, op.N1, op.N2), op, h);
    }

    private static Complex[] Multiply(Complex[,] h, ReadOnlySpan<Complex> x)
    {
        int n = x.Length; var y = new Complex[n];
        for (int g = 0; g < n; g++) { Complex s = 0; for (int k = 0; k < n; k++) s += h[g, k] * x[k]; y[g] = s; }
        return y;
    }

    /// <summary>FFT で掛けた H·ψ = 行列を作って掛けた値。エルミートでない一般の要素・斜交の格子・層 0〜2・層の間の結合の打ち切り</summary>
    [Fact]
    public void Apply_MatchesTheDenseMatrix()
    {
        foreach (var (p, layers, m, kx, ky) in new[] { (4.3, 0, 0, 0.0, 0.0), (5.1, 0, 0, 0.31, -0.22), (3.6, 1, 1, 0.2, 0.4), (3.2, 2, 1, -0.4, 0.1), (3.2, 2, 4, 0.0, 0.0), (0.9, 1, 2, 0.0, 0.0) })
        {
            var (lines, op, h) = Make(p, layers, m, kx, ky, 0.3, true, 11);
            int n = lines.N, w = Vector<double>.Count; var rng = new Random(5);
            var mem = (Vector<double>*)NativeMemory.AlignedAlloc((nuint)((4L * n + op.ScratchLength(lines)) * sizeof(Vector<double>)), 64);
            try
            {
                Vector<double>* src = mem, dst = mem + 2 * n; var x = new Complex[w][]; var before = new Complex[w][];
                for (int v = 0; v < w; v++)
                {
                    x[v] = new Complex[n]; before[v] = new Complex[n];
                    for (int i = 0; i < n; i++)
                    {
                        var a = x[v][lines.Perm[i]] = new(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5); var b = before[v][lines.Perm[i]] = new(rng.NextDouble(), rng.NextDouble());
                        ((double*)(src + 2 * i))[v] = a.Real; ((double*)(src + 2 * i + 1))[v] = a.Imaginary; ((double*)(dst + 2 * i))[v] = b.Real; ((double*)(dst + 2 * i + 1))[v] = b.Imaginary;
                    }
                }
                var c = new Complex(0.13, 0.02); const double alpha = 1.7;
                op.Apply(lines, src, dst, alpha, c, true, mem + 4 * n);
                double worst = 0;
                for (int v = 0; v < w; v++)
                {
                    var y = Multiply(h, x[v]);
                    for (int i = 0; i < n; i++) { int g = lines.Perm[i]; worst = Math.Max(worst, (alpha * (y[g] - c * x[v][g]) - before[v][g] - new Complex(((double*)(dst + 2 * i))[v], ((double*)(dst + 2 * i + 1))[v])).Magnitude); }
                }
                output.WriteLine($"p = {p}, layers {layers}, coupling {m}: N = {n}, FFT {op.N1} x {op.N2}, max difference {worst:e1}");
                Assert.True(worst < 1e-13, $"{worst:e2}");
            }
            finally { NativeMemory.AlignedFree(mem); }
        }
    }

    /// <summary>伝播 e^{2πiHz}ψ を、行列を作った Taylor 展開 (刻みを細かく) と比べる。吸収の有無・深さの系列・並列の数。列の数は並べる数の倍数でない</summary>
    [Fact]
    public void Propagator_MatchesTheDenseExponential()
    {
        foreach (var (absorb, layers) in new[] { (0.0, 0), (0.0, 1), (0.05, 1) })
        {
            var (lines, op, h) = Make(3.4, layers, layers, 0.2, -0.1, absorb, false, 3);
            int n = lines.N, cols = Vector<double>.Count + 1; var b = new Complex[n * cols]; for (int v = 0; v < cols; v++) b[v * n + 3 * v] = 1;
            var part = new BetheMethod.StemCosetPart(lines, b, [.. Enumerable.Range(0, cols)], [], []);
            double[] z = [0.7, 3.1, 11.0]; var results = new List<Complex[]>(); var options = new ParallelOptions { MaxDegreeOfParallelism = 4 };
            foreach (var threads in new[] { 1, 4 })
            {
                var prop = new BetheMethod.StemCosetFftPropagator(op, part, new ParallelOptions { MaxDegreeOfParallelism = threads }, () => false);
                var o = new Complex[b.Length * z.Length]; prop.Advance(z, o, 1e-12); results.Add(o);
                if (absorb == 0) Assert.True(prop.MaxNorm().Deviation < 1e-11); else Assert.True(prop.MaxNorm().Max < 1);
            }
            Assert.Equal(results[0], results[1]); // 並列の数に依らない
            var steps = new BetheMethod.StemCosetFftPropagator(op, part, options, () => false); // 1 つずつ進めても同じ
            double at = 0, worst = 0, split = 0;
            for (int q = 0; q < z.Length; q++)
            {
                var o = new Complex[b.Length]; steps.Advance([z[q] - at], o, 1e-12); at = z[q];
                split = Math.Max(split, o.Select((a, i) => (a - results[0][q * b.Length + i]).Magnitude).Max());
            }
            for (int v = 0; v < cols; v++)
            {
                var x = b.AsSpan(v * n, n).ToArray(); double depth = 0;
                for (int q = 0; q < z.Length; q++)
                {
                    int sub = (int)Math.Ceiling((z[q] - depth) / 0.1); double step = (z[q] - depth) / sub; depth = z[q];
                    for (int s = 0; s < sub; s++)
                    {
                        var term = (Complex[])x.Clone();
                        for (int k = 1; k < 25; k++) { term = Multiply(h, term); for (int i = 0; i < n; i++) { term[i] *= new Complex(0, 2 * Math.PI * step / k); x[i] += term[i]; } }
                    }
                    for (int i = 0; i < n; i++) worst = Math.Max(worst, (x[i] - results[0][(q * cols + v) * n + i]).Magnitude);
                }
            }
            output.WriteLine($"absorption {absorb}, layers {layers}: N = {n}, {steps.Terms} products, max difference {worst:e1}, split {split:e1}");
            Assert.True(worst < 1e-11 && split < 1e-11, $"{worst:e2} {split:e2}");
        }
    }

    /// <summary>円でない (途中の抜けた) 基底は扱えないので断る</summary>
    [Fact]
    public void Lines_RefuseABasisWithHoles()
        => Assert.Throws<InvalidOperationException>(() => new BetheMethod.StemCosetLines([(0, -2, 0), (0, 2, 0)], [0, 0], 0, 16, 16));

    /// <summary>TDS の深さの求積: 周波数 f の成分 e^{2πi f z} の [0, h] の積分が、決めた点の数で、上限の周波数まで解析解と合う (codex2 a25: 以前の ⌈Ωh⌉ + 5 点では上限の近くが合わなかった)</summary>
    [Fact]
    public void DepthQuadrature_IsAccurate()
    {
        double worst = 0, before = 0;
        foreach (double omegaH in new[] { 0.01, 0.3, 1, 2, 5, 10, 17.3, 24 }) // Ωh (周期)
            foreach (var (count, old) in new[] { (BetheMethod.StemCosetNodeCount(Math.PI / 2 * omegaH), false), ((int)Math.Ceiling(omegaH) + 5, true) })
            {
                var rule = new MathNet.Numerics.Integration.GaussLegendreRule(0, 1, count);
                for (int i = -20; i <= 20; i++)
                {
                    double f = omegaH * i / 20; // h = 1 とした周波数
                    var exact = i == 0 ? Complex.One : (Complex.Exp(new Complex(0, 2 * Math.PI * f)) - 1) / new Complex(0, 2 * Math.PI * f); var sum = Complex.Zero;
                    for (int k = 0; k < count; k++) sum += rule.GetWeight(k) * Complex.Exp(new Complex(0, 2 * Math.PI * f * rule.GetAbscissa(k)));
                    if (old) before = Math.Max(before, (sum - exact).Magnitude); else worst = Math.Max(worst, (sum - exact).Magnitude);
                }
            }
        output.WriteLine($"largest error {worst:e1} (rule before: {before:e1})");
        Assert.True(worst < 5e-7, $"{worst:e2}");
        Assert.True(before > 1e-3);
        Assert.InRange(BetheMethod.StemCosetNodeCount(Math.PI / 2 * 24), 40, 50);
    }
}
