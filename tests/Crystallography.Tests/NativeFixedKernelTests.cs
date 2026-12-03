using System.Diagnostics;
using System.Numerics;
using System.Runtime.InteropServices;
using MathNet.Numerics;
using Xunit;
using Xunit.Abstractions;
using static Crystallography.NativeWrapper;

namespace Crystallography.Tests;

/// <summary>261203Cl 新規: 同梱の固定核 (Crystallography.Native の vendor/zgeev。実効 N ≥ 320 (261203Cl 変更: 旧 384) の複素 EVD と検査つきの複素 GEMM) の契約。
/// AVX2・AVX512 の親では固定核、generic では Eigen を通るので、x64 の 3 種の親 (CRYSTALLOGRAPHY_NATIVE_FLAVOR = generic・avx2・avx512) で
/// 同じ試験が同じ結果を返すことを確かめる。この試験プロジェクトは x64 だけなので、ARM64 の親は実機の --smoke の自己検査 (NumericSelfTest の項目 8・9) だけ。
/// 固定核そのものの試験 (vendor/zgeev/recipe/smoke.c) は固定物を作り直すときにしか走らないので、製品の入口からの試験をここに置く
/// (codex2 見直し第 1・2 回、査読のワークフロー 12-03)</summary>
public class NativeFixedKernelTests
{
    private readonly ITestOutputHelper output;
    public NativeFixedKernelTests(ITestOutputHelper output)
    {
        this.output = output;
        output.WriteLine($"NativeWrapper.Enabled = {Enabled} ({LoadedNativeLibrary}); ComplexGemmAvailable = {ComplexGemmAvailable}");
    }

    /// <summary>固定核が入っている親 (Release|x64 の AVX2・AVX512) かどうか。自己検査 (NumericSelfTest の項目 8) と同じ判定</summary>
    private static bool FixedKernelParent => LoadedNativeLibrary is { } name && (name.Contains(".avx2.", StringComparison.OrdinalIgnoreCase) || name.Contains(".avx512.", StringComparison.OrdinalIgnoreCase));

    private const double Delta = 0.01;

    /// <summary>固有値が Gershgorin の円で互いに離れた n 次の行列 (列優先): 対角 dⱼ = jΔ + i(0.002 + 0.0001 (j mod 7))、Δ = 0.01、
    /// 非対角はエルミートで |hᵢⱼ| ≤ Δ/(8(n−1))。各固有値は dⱼ から Δ/8 以内にあり、実部の順に並べれば実装が違っても 1 対 1 に対応する</summary>
    private static Complex[] SeparatedMatrix(int n, int seed)
    {
        var rng = new Random(seed);
        var a = new Complex[n * n];
        double h = Delta / (8 * (n - 1)) / Math.Sqrt(2);
        for (int j = 0; j < n; j++)
        {
            a[j + n * j] = new Complex(j * Delta, 0.002 + 0.0001 * (j % 7));
            for (int i = 0; i < j; i++)
            {
                var z = new Complex((2 * rng.NextDouble() - 1) * h, (2 * rng.NextDouble() - 1) * h);
                a[i + n * j] = z; a[j + n * i] = Complex.Conjugate(z);
            }
        }
        return a;
    }

    private static Complex[] SortedValues(Complex[] values) => [.. values.OrderBy(z => z.Real)];

    /// <summary>EVD を解き、状態・native の残差・列のノルム・trace を確かめて固有値を返す。backend = diag[4]</summary>
    private static Complex[] Solve(int n, Complex[] a, out Complex[] vectors, out double backend)
    {
        var values = new Complex[n]; vectors = new Complex[n * n]; var diag = new double[5];
        var input = (Complex[])a.Clone();
        var st = EigenSolverChecked(n, a, values, vectors, NumericCheckFlags.VerifyResidual, diag);
        Assert.Equal(NativeSolveStatus.Ok, st);
        Assert.Equal(input, a); // 入力は書き換えない
        Assert.InRange(diag[2], 0, 1e-10);
        Complex trace = 0, sum = 0;
        for (int j = 0; j < n; j++)
        {
            double col = 0;
            for (int i = 0; i < n; i++) col += vectors[i + n * j].Real * vectors[i + n * j].Real + vectors[i + n * j].Imaginary * vectors[i + n * j].Imaginary;
            Assert.True(double.IsFinite(col) && col > 0, $"column {j} of the eigenvectors has norm² {col}"); // native の残差は分母が 0 だと 0 を返す
            trace += a[j + n * j]; sum += values[j];
        }
        Assert.True((sum - trace).Magnitude <= 1e-10 * Math.Max(1, trace.Magnitude), $"Σλ − trace = {(sum - trace).Magnitude:e2}");
        backend = diag[4];
        return values;
    }

    /// <summary>261203Cl 追加: 境目の実効 N。native の EfZgeevMinDim・自己検査の nBig と同じ値 (12-03 22:0x に 384 → 320、作者の回答)</summary>
    private const int SwitchDim = 320;

    /// <summary>境目 (実効 N = SwitchDim) の両側で、検査つきの EVD が合格し、使われた実装が親に合っていること</summary>
    [NativeNumericFact]
    public void Evd_PassesOnBothSidesOfTheSwitch()
    {
        // foreach (int n in new[] { 383, 384, 385 }) // 261203Cl 変更前
        foreach (int n in new[] { SwitchDim - 1, SwitchDim, SwitchDim + 1 }) // 261203Cl 変更: 境目 384 → 320
        {
            Solve(n, SeparatedMatrix(n, 1000 + n), out _, out var backend);
            output.WriteLine($"N = {n}: backend {backend}");
            // Assert.Equal(n >= 384 && FixedKernelParent ? 1.0 : 0.0, backend); // 261203Cl 変更前
            Assert.Equal(n >= SwitchDim && FixedKernelParent ? 1.0 : 0.0, backend);
        }
    }

    /// <summary>A384 = diag(A383, μ) の固有値は A383 の固有値に μ を足したもの。A383 は Eigen、A384 は (AVX2・AVX512 の親では) 固定核が解くので、
    /// 2 つの実装の固有値が丸めの範囲で合うことの確認になる。μ の固有ベクトルは最後の成分だけ
    /// (261203Cl: 境目が 320 になったので、変数名の A383・A384 はいまは A319・A320 を指す)</summary>
    [NativeNumericFact]
    public void Evd_DirectSumAcrossTheSwitchKeepsTheEigenvalues()
    {
        // const int n = 383; // 261203Cl 変更前
        const int n = SwitchDim - 1; // 261203Cl 変更: 境目 384 → 320
        var mu = new Complex(5, 0.002);
        var a383 = SeparatedMatrix(n, 77);
        var a384 = new Complex[(n + 1) * (n + 1)];
        for (int j = 0; j < n; j++) Array.Copy(a383, n * j, a384, (n + 1) * j, n); // 列の間隔が変わるので列ごとに写す
        a384[n + (n + 1) * n] = mu;

        var small = SortedValues(Solve(n, a383, out _, out _));
        var bigValues = Solve(n + 1, a384, out var bigVectors, out _);
        var big = SortedValues(bigValues);
        Assert.True((big[n] - mu).Magnitude <= 1e-10 * mu.Magnitude, $"μ: {big[n]}");
        double worst = 0;
        for (int j = 0; j < n; j++)
        {
            // 実装に依らない期待値 (Gershgorin): j 番目の固有値の実部は jΔ から Δ/8 以内。2 つの実装が同じ誤った値を返す退行も見分ける
            Assert.True(Math.Abs(small[j].Real - j * Delta) <= Delta / 8 + 1e-9, $"eigenvalue {j} = {small[j]} is outside its Gershgorin disc");
            worst = Math.Max(worst, (big[j] - small[j]).Magnitude / Math.Max(1, small[j].Magnitude));
        }
        output.WriteLine($"largest eigenvalue difference {worst:e2}");
        Assert.True(worst <= 1e-10, $"eigenvalues differ across the switch by {worst:e2}");

        int muColumn = Array.FindIndex(bigValues, z => (z - mu).Magnitude <= 1e-10 * mu.Magnitude);
        double head = 0;
        for (int i = 0; i < n; i++) head = Math.Max(head, bigVectors[i + (n + 1) * muColumn].Magnitude);
        Assert.True(head <= 1e-10 * bigVectors[n + (n + 1) * muColumn].Magnitude, $"the eigenvector of μ leaks into the A383 block ({head:e2})");
    }

    /// <summary>4 スレッドから同時に N = 384 を解く (作業域の貸出が混ざらないこと)。2 巡目は返却された作業域の再利用を通る。
    /// 呼び出しが戻らなくなる退行で試験が黙って止まらないよう、全員に共通の期限を置き、背景スレッドにして試験を落とす (codex2 見直し第 3 回)。
    /// ⚠ 貸出の枠は min(プロセスの affinity の CPU 数, 32) なので、「枠が空くのを待つ」道を通るのは affinity が 4 CPU 未満のときだけ。
    /// 固定物を作り直したら、2 CPU に絞って 1 回走らせる (vendor/zgeev/README.md の手順 6。4 本のうち 2 本が待つ。12-03 に AVX2・AVX512 で合格)</summary>
    [NativeNumericFact]
    public void Evd_ConcurrentCallsMatchSequentialOnes()
    {
        const int n = 384, threads = 4, limitMs = 120_000; // 逐次の 1 回は 0.1〜0.3 秒。期限は他の計算が走っている機械でも届く長さ
        int cpus = BitOperations.PopCount((ulong)Process.GetCurrentProcess().ProcessorAffinity);
        output.WriteLine($"CPUs in the process affinity mask: {cpus} -> the waiting path of the work-area lease is {(cpus < threads && FixedKernelParent ? "exercised" : "not exercised")}");
        var matrices = Enumerable.Range(0, threads).Select(t => SeparatedMatrix(n, 500 + t)).ToArray();
        var sequential = matrices.Select(m => SortedValues(Solve(n, m, out _, out _))).ToArray();
        for (int round = 0; round < 2; round++)
        {
            var results = new Complex[threads][];
            var errors = new Exception[threads];
            using var barrier = new Barrier(threads);
            var workers = Enumerable.Range(0, threads).Select(t => new Thread(() =>
            {
                try
                {
                    if (!barrier.SignalAndWait(limitMs)) throw new TimeoutException("the other workers did not reach the barrier");
                    results[t] = SortedValues(Solve(n, matrices[t], out _, out _));
                }
                catch (Exception e) { errors[t] = e; }
            }) { IsBackground = true }).ToArray();
            var clock = Stopwatch.StartNew();
            foreach (var w in workers) w.Start();
            for (int t = 0; t < threads; t++)
                Assert.True(workers[t].Join(Math.Max(0, limitMs - (int)clock.ElapsedMilliseconds)), $"round {round}, thread {t} did not return within {limitMs / 1000} s (a work-area lease that is never handed back?)");
            for (int t = 0; t < threads; t++)
            {
                Assert.True(errors[t] is null, $"round {round}, thread {t}: {errors[t]}");
                double worst = 0;
                for (int j = 0; j < n; j++) worst = Math.Max(worst, (results[t][j] - sequential[t][j]).Magnitude);
                Assert.True(worst <= 1e-12, $"round {round}, thread {t}: eigenvalues differ from the sequential run by {worst:e2}");
            }
        }
    }

    // ---- 検査つきの複素 GEMM: C = α op(A) op(B) + β C (列優先。opA ≠ Normal なら A は k×m、opB ≠ Normal なら B は n×k) ----

    private static Complex Op(GemmOperation op, Complex[] x, int ld, int row, int col) => op switch
    {
        GemmOperation.Normal => x[row + ld * col],
        GemmOperation.Transpose => x[col + ld * row],
        _ => Complex.Conjugate(x[col + ld * row]),
    };

    /// <summary>managed の三重ループの参照 (余白は start のまま)</summary>
    private static Complex[] Reference(GemmOperation opA, GemmOperation opB, int m, int n, int k, Complex alpha, Complex[] a, int lda, Complex[] b, int ldb, Complex beta, Complex[] start, int ldc)
    {
        var c = (Complex[])start.Clone();
        for (int j = 0; j < n; j++)
            for (int i = 0; i < m; i++)
            {
                Complex s = 0;
                for (int l = 0; l < k; l++) s += Op(opA, a, lda, i, l) * Op(opB, b, ldb, l, j);
                c[i + ldc * j] = alpha * s + (beta == Complex.Zero ? Complex.Zero : beta * start[i + ldc * j]);
            }
        return c;
    }

    /// <summary>rows×cols の行列を列の間隔 ld で置く。余白 (行 ≥ rows) は NaN (読まれないことの確認)</summary>
    private static Complex[] Padded(Random rng, int rows, int cols, int ld, bool nanPadding = true)
    {
        var x = new Complex[cols * ld];
        for (int i = 0; i < x.Length; i++)
            x[i] = i % ld < rows ? new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5) : nanPadding ? new Complex(double.NaN, double.NaN) : new Complex(7, -7);
        return x;
    }

    private static Complex32 To32(Complex z) => new((float)z.Real, (float)z.Imaginary);
    private static Complex To64(Complex32 z) => new(z.Real, z.Imaginary);

    /// <summary>有効な要素の最大の差と、余白がビットで元のままか</summary>
    private static (double Error, bool PaddingKept) Compare(Complex[] got, Complex[] expected, int m, int n, int ldc)
    {
        double err = 0; bool pad = true;
        for (int i = 0; i < got.Length; i++)
        {
            if (i % ldc >= m || i / ldc >= n) { pad &= got[i].Equals(expected[i]); continue; }
            var d = (got[i] - expected[i]).Magnitude;
            err = double.IsNaN(d) ? double.NaN : Math.Max(err, d);
        }
        return (err, pad);
    }

    /// <summary>ビットで同じか (NaN の余白を含む配列の「書き換えられていない」の判定)</summary>
    private static bool SameBytes<T>(T[] x, T[] y) where T : struct => MemoryMarshal.AsBytes(x.AsSpan()).SequenceEqual(MemoryMarshal.AsBytes(y.AsSpan()));

    private static bool ActiveAllNaN(Complex[] c, int m, int n, int ldc)
    {
        for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) if (!double.IsNaN(c[i + ldc * j].Real) || !double.IsNaN(c[i + ldc * j].Imaginary)) return false;
        return true;
    }

    /// <summary>9 通りの op の組 × 単・倍精度。余白つき、複素の α・β、長方形 (m・n・k が互いに違う)</summary>
    [NativeNumericFact]
    public void Gemm_AllOperationPairsMatchTheReference()
    {
        Assert.True(ComplexGemmAvailable, "the loaded native library has no checked GEMM entry points");
        const int m = 37, n = 29, k = 41;
        Complex alpha = new(0.7, -0.4), beta = new(-0.3, 0.2);
        var ops = new[] { GemmOperation.Normal, GemmOperation.Transpose, GemmOperation.ConjugateTranspose };
        foreach (var opA in ops)
            foreach (var opB in ops)
            {
                var rng = new Random(100 + 3 * (int)opA + (int)opB);
                int ra = opA == GemmOperation.Normal ? m : k, ca = opA == GemmOperation.Normal ? k : m, lda = ra + 2;
                int rb = opB == GemmOperation.Normal ? k : n, cb = opB == GemmOperation.Normal ? n : k, ldb = rb + 1, ldc = m + 3;
                var a = Padded(rng, ra, ca, lda); var b = Padded(rng, rb, cb, ldb); var start = Padded(rng, m, n, ldc, nanPadding: false);

                // 参照は native を呼ぶ前に作る (native が入力を書き換える退行で、期待値まで同じ向きにずれないように。codex2 見直し第 3 回)。
                // 呼び出しの後で A・B がビットで元のままかも見る
                var expected = Reference(opA, opB, m, n, k, alpha, a, lda, b, ldb, beta, start, ldc);
                var aBefore = (Complex[])a.Clone(); var bBefore = (Complex[])b.Clone();
                var c = (Complex[])start.Clone();
                Assert.True(TryGemm64(opA, opB, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, out var st));
                Assert.Equal(NativeSolveStatus.Ok, st);
                var (err, pad) = Compare(c, expected, m, n, ldc);
                Assert.True(err < 1e-13 && pad, $"ZGEMM {opA}·{opB}: error {err:e2}, padding kept {pad}");
                Assert.True(SameBytes(a, aBefore) && SameBytes(b, bBefore), $"ZGEMM {opA}·{opB} changed an input");

                // 単精度: 丸めた入力から倍精度の参照を作る
                var a32 = Array.ConvertAll(a, To32); var b32 = Array.ConvertAll(b, To32); var c32 = Array.ConvertAll(start, To32);
                var expected32 = Reference(opA, opB, m, n, k, To64(To32(alpha)), Array.ConvertAll(a32, To64), lda, Array.ConvertAll(b32, To64), ldb, To64(To32(beta)), Array.ConvertAll(c32, To64), ldc);
                var a32Before = (Complex32[])a32.Clone(); var b32Before = (Complex32[])b32.Clone();
                Assert.True(TryGemm32(opA, opB, m, n, k, To32(alpha), a32, lda, b32, ldb, To32(beta), c32, ldc, out st));
                Assert.Equal(NativeSolveStatus.Ok, st);
                (err, pad) = Compare(Array.ConvertAll(c32, To64), expected32, m, n, ldc);
                Assert.True(err < 1e-4 && pad, $"CGEMM {opA}·{opB}: error {err:e2}, padding kept {pad}");
                Assert.True(SameBytes(a32, a32Before) && SameBytes(b32, b32Before), $"CGEMM {opA}·{opB} changed an input");
            }
    }

    /// <summary>状態の契約: 非有限の入力 = 1 (有効な出力は NaN、余白は保つ)、引数・容量・重なり = 5 (出力は不変)、あふれ = 8 (有効な出力は NaN)</summary>
    [NativeNumericFact]
    public void Gemm_ReportsNonFiniteInputArgumentsAndOverflow()
    {
        Assert.True(ComplexGemmAvailable, "the loaded native library has no checked GEMM entry points");
        const int m = 5, n = 4, k = 6, lda = m + 1, ldb = k + 2, ldc = m + 2;
        var rng = new Random(9);
        var a = Padded(rng, m, k, lda); var b = Padded(rng, k, n, ldb); var start = Padded(rng, m, n, ldc, nanPadding: false);
        const GemmOperation N = GemmOperation.Normal;
        Complex one = Complex.One;

        // 非有限の入力 (A・B・C・α・β のどれでも)
        foreach (var which in new[] { "A", "B", "C", "alpha", "beta" })
        {
            var a1 = (Complex[])a.Clone(); var b1 = (Complex[])b.Clone(); var c1 = (Complex[])start.Clone(); Complex alpha = one, beta = one;
            if (which == "A") a1[2] = new Complex(double.PositiveInfinity, 0);
            else if (which == "B") b1[ldb + 1] = new Complex(0, double.NaN);
            else if (which == "C") c1[ldc * 2 + 3] = new Complex(double.NegativeInfinity, 0);
            else if (which == "alpha") alpha = new Complex(double.NaN, 0);
            else beta = new Complex(0, double.PositiveInfinity);
            Assert.True(TryGemm64(N, N, m, n, k, alpha, a1, lda, b1, ldb, beta, c1, ldc, out var st));
            Assert.True(st == NativeSolveStatus.NonFiniteInput && ActiveAllNaN(c1, m, n, ldc) && Compare(c1, start, m, n, ldc).PaddingKept, $"nonfinite {which}: status {st}");
        }

        // β = 0 なら元の C は読まない (NaN でもよい)。α = 0 や k = 0 なら A・B は読まない (null でもよい)
        var nanC = (Complex[])start.Clone(); nanC[1] = new Complex(double.NaN, double.NaN);
        Assert.True(TryGemm64(N, N, m, n, k, one, a, lda, b, ldb, Complex.Zero, nanC, ldc, out var status));
        Assert.Equal(NativeSolveStatus.Ok, status);
        Assert.True(Compare(nanC, Reference(N, N, m, n, k, one, a, lda, b, ldb, Complex.Zero, start, ldc), m, n, ldc) is (< 1e-13, true));
        var scaled = (Complex[])start.Clone();
        Assert.True(TryGemm64(N, N, m, n, k, Complex.Zero, null, lda, null, ldb, new Complex(0, 2), scaled, ldc, out status));
        Assert.Equal(NativeSolveStatus.Ok, status);
        Assert.True(Compare(scaled, Reference(N, N, m, n, 0, one, a, lda, b, ldb, new Complex(0, 2), start, ldc), m, n, ldc) is (< 1e-15, true));
        scaled = (Complex[])start.Clone();
        Assert.True(TryGemm64(N, N, m, n, 0, one, null, lda, null, ldb, new Complex(0, 2), scaled, ldc, out status));
        Assert.Equal(NativeSolveStatus.Ok, status);
        Assert.True(Compare(scaled, Reference(N, N, m, n, 0, one, a, lda, b, ldb, new Complex(0, 2), start, ldc), m, n, ldc) is (< 1e-15, true));

        // 寸法 0 は何もしないで Ok
        var untouched = (Complex[])start.Clone();
        Assert.True(TryGemm64(N, N, 0, n, k, one, a, lda, b, ldb, one, untouched, ldc, out status));
        Assert.Equal(NativeSolveStatus.Ok, status); Assert.Equal(start, untouched);
        Assert.True(TryGemm64(N, N, m, 0, k, one, a, lda, b, ldb, one, untouched, ldc, out status));
        Assert.Equal(NativeSolveStatus.Ok, status); Assert.Equal(start, untouched);

        // 引数の誤り: 出力は不変
        void ExpectArgs(string what, Func<Complex[], NativeSolveStatus> call)
        {
            var c = (Complex[])start.Clone();
            var st = call(c);
            Assert.True(st == NativeSolveStatus.Args && c.AsSpan().SequenceEqual(start), $"{what}: status {st}");
        }
        NativeSolveStatus Call(Complex[] c, GemmOperation opA = N, int m1 = m, int n1 = n, int k1 = k, Complex[] a1 = null, int lda1 = lda, Complex[] b1 = null, int ldb1 = ldb, int ldc1 = ldc)
        {
            Assert.True(TryGemm64(opA, N, m1, n1, k1, one, a1 ?? a, lda1, b1 ?? b, ldb1, one, c, ldc1, out var st));
            return st;
        }
        ExpectArgs("operation out of range", c => Call(c, opA: (GemmOperation)3));
        ExpectArgs("negative m", c => Call(c, m1: -1));
        ExpectArgs("lda < rows of A", c => Call(c, lda1: m - 1));
        ExpectArgs("ldb < rows of B", c => Call(c, ldb1: k - 1));
        ExpectArgs("ldc < m", c => Call(c, ldc1: m - 1));
        ExpectArgs("A one element short", c => Call(c, a1: a[..((k - 1) * lda + m - 1)]));
        ExpectArgs("B one element short", c => Call(c, b1: b[..((n - 1) * ldb + k - 1)]));
        // C が 1 要素短い: 必要な長さは (n−1)·ldc + m。ちょうどの長さは通る
        var exact = start[..((n - 1) * ldc + m)];
        Assert.True(TryGemm64(N, N, m, n, k, one, a, lda, b, ldb, one, exact, ldc, out status));
        Assert.Equal(NativeSolveStatus.Ok, status);
        Assert.True(Compare(exact, Reference(N, N, m, n, k, one, a, lda, b, ldb, one, start, ldc), m, n, ldc) is (< 1e-13, true)); // β = 1 (足し込みの枝) の値もここで照合する
        var shortC = start[..((n - 1) * ldc + m - 1)]; var shortBefore = (Complex[])shortC.Clone();
        Assert.True(TryGemm64(N, N, m, n, k, one, a, lda, b, ldb, one, shortC, ldc, out status));
        Assert.True(status == NativeSolveStatus.Args && shortC.AsSpan().SequenceEqual(shortBefore), $"short C: status {status}");
        // 入力と出力の重なり (同じ配列。長さは足りている): 5×5 の正方で A = C
        var square = Padded(rng, 5, 5, 5); var squareBefore = (Complex[])square.Clone(); var other = Padded(rng, 5, 5, 5);
        Assert.True(TryGemm64(N, N, 5, 5, 5, one, square, 5, other, 5, one, square, 5, out status));
        Assert.True(status == NativeSolveStatus.Args && square.AsSpan().SequenceEqual(squareBefore), $"A overlapping C: status {status}");
        Assert.True(TryGemm64(N, N, 5, 5, 5, one, other, 5, square, 5, one, square, 5, out status));
        Assert.True(status == NativeSolveStatus.Args && square.AsSpan().SequenceEqual(squareBefore), $"B overlapping C: status {status}");

        // あふれ: 有限の入力から非有限の出力 → NonFiniteOutput、有効な出力は NaN、余白は保つ
        var hugeA = Array.ConvertAll(a, z => double.IsNaN(z.Real) ? z : new Complex(1e200, 0)); var hugeB = Array.ConvertAll(b, z => double.IsNaN(z.Real) ? z : new Complex(1e200, 0));
        var over = (Complex[])start.Clone();
        Assert.True(TryGemm64(N, N, m, n, k, one, hugeA, lda, hugeB, ldb, one, over, ldc, out status));
        Assert.True(status == NativeSolveStatus.NonFiniteOutput && ActiveAllNaN(over, m, n, ldc) && Compare(over, start, m, n, ldc).PaddingKept, $"overflow: status {status}");
        var over32 = Array.ConvertAll(start, To32);
        Assert.True(TryGemm32(N, N, m, n, k, Complex32.One, Array.ConvertAll(a, z => double.IsNaN(z.Real) ? To32(z) : new Complex32(1e30f, 0)), lda,
            Array.ConvertAll(b, z => double.IsNaN(z.Real) ? To32(z) : new Complex32(1e30f, 0)), ldb, Complex32.One, over32, ldc, out status));
        // 余白の値 (7, −7) は単精度でも正確なので、倍精度の start とそのまま比べられる
        Assert.True(status == NativeSolveStatus.NonFiniteOutput && ActiveAllNaN(Array.ConvertAll(over32, To64), m, n, ldc) && Compare(Array.ConvertAll(over32, To64), start, m, n, ldc).PaddingKept, $"single-precision overflow: status {status}");
    }

    /// <summary>261203Cl 追加: HASWELL 16 MiB の R の前後。Q を超える積で列パネルの境界と余白を検査する。
    /// 261203Cl 変更 (査読 wf_3972cd13 の 2 件): 旧い形 (m = 17、k = Q+1、A の非零は後半の K パネルだけ) は、16 MiB の詰め領域の先頭の数 KB しか使わず、
    /// K の前半のパネルの寄与が恒等的に 0 で足し込みを確かめていなかった。いまは上流の level3.c で満杯のパネルになる形にする:
    /// m = 2P+1 (min_i = P)、k = 2Q+1 (ls = 0 の min_l = Q、残りは 2 枚に割れる)、n = R±1 (js = 0 の min_j = R)。
    /// HASWELL の C は P/Q/R = 256/256/7920、Z は 192/192/5248 (BUFFERSIZE 19 = 16 MiB。slot_config.h)。このとき詰め領域は 16,744,448 / 16,711,680 B まで使う。
    /// A の非零は各行 3 個で、K の 3 枚のパネルに 1 個ずつ置く (列 i mod 64、Q + i mod 64、k−1−(i mod 17))。期待値は整数の閉じた式で、単精度でも厳密。</summary>
    [NativeNumericFact]
    public void Gemm_PackingBoundariesPreserveValuesAndPadding()
    {
        // const int m = 17, ldc = m + 1; // 261203Cl 変更前
        foreach (bool single in new[] { true, false })
        {
            // int k = single ? 257 : 193; // 261203Cl 変更前
            int p = single ? 256 : 192, q = single ? 256 : 192; // 261203Cl 追加: HASWELL の GEMM_P・GEMM_Q (C・Z)
            int m = 2 * p + 1, ldc = m + 1, k = 2 * q + 1; // 261203Cl 変更: 満杯の P・Q のパネルを通す
            int panel = single ? 7920 : 5248;
            foreach (int n in new[] { panel - 1, panel + 1 })
            {
                var a = new Complex[m * k];
                var b = new Complex[k * n];
                var c = Enumerable.Repeat(new Complex(-7, 9), ldc * n).ToArray();
                // for (int i = 0; i < m; i++) a[i + m * (k - i - 1)] = new Complex(1, i % 3); // 261203Cl 変更前
                for (int i = 0; i < m; i++) // 261203Cl 変更: K の 3 枚のパネルに 1 個ずつ
                {
                    a[i + m * (i % 64)] = new Complex(1, 0);
                    a[i + m * (q + i % 64)] = new Complex(0, 1);
                    a[i + m * (k - 1 - i % 17)] = new Complex(1, i % 3);
                }
                for (int j = 0; j < n; j++)
                    for (int h = 0; h < k; h++) b[h + k * j] = new Complex(h % 5, j % 7);
                if (single)
                {
                    var cs = Array.ConvertAll(c, To32);
                    Assert.True(TryGemm32(GemmOperation.Normal, GemmOperation.Normal, m, n, k, Complex32.One,
                        Array.ConvertAll(a, To32), m, Array.ConvertAll(b, To32), k, Complex32.Zero, cs, ldc, out var status));
                    Assert.Equal(NativeSolveStatus.Ok, status);
                    c = Array.ConvertAll(cs, To64);
                }
                else
                {
                    Assert.True(TryGemm64(GemmOperation.Normal, GemmOperation.Normal, m, n, k, Complex.One,
                        a, m, b, k, Complex.Zero, c, ldc, out var status));
                    Assert.Equal(NativeSolveStatus.Ok, status);
                }
                // 261203Cl 変更: 全要素をループで比べ、Assert は最後に 1 回 (要素ごとの Assert は数百万回になる)
                // for (int j = 0; j < n; j++)
                // {
                //     for (int i = 0; i < m; i++)
                //         Assert.Equal(new Complex(1, i % 3) * new Complex((k - i - 1) % 5, j % 7), c[i + ldc * j]);
                //     Assert.Equal(new Complex(-7, 9), c[m + ldc * j]);
                // }
                Complex B(int h, int j) => new(h % 5, j % 7);
                int bad = 0; string first = null;
                for (int j = 0; j < n; j++)
                {
                    for (int i = 0; i < m; i++)
                    {
                        var expected = B(i % 64, j) + Complex.ImaginaryOne * B(q + i % 64, j) + new Complex(1, i % 3) * B(k - 1 - i % 17, j);
                        if (c[i + ldc * j] != expected && bad++ == 0) first = $"({i},{j}) = {c[i + ldc * j]}, expected {expected}";
                    }
                    if (c[m + ldc * j] != new Complex(-7, 9) && bad++ == 0) first = $"padding of column {j} = {c[m + ldc * j]}";
                }
                Assert.True(bad == 0, $"{(single ? "C" : "Z")}GEMM m={m} k={k} n={n}: {bad} wrong elements, first {first}");
            }
        }
    }

}
