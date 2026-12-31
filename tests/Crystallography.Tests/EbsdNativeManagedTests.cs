using System.Numerics;
using System.Reflection;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261231Cl 新規 (積み残し I233): EBSD の計算を、native・managed・独立な参照 (dψ/dz = 2πi A ψ の直接積分) で突き合わせる。
/// 参照は固有分解も深さ積分の式も使わないので、共役・添字の取り違えを両方の実装が共有していても分かる (道具 EbsdSolverCheck の要点を試験にしたもの)</summary>
[Collection("Bethe global settings")]
public class EbsdNativeManagedTests(ITestOutputHelper output)
{
    private static double[] Run(bool native, int? thread, out string label)
    {
        bool saved = BetheMethod.EigenEnabled;
        BetheMethod.EigenEnabled = native;
        try
        {
            var bethe = new BetheMethod(EbsdMemoOrderTests.RockSalt("MgO", 0.42, 12, 8, 0.004, 0.005));
            Vector3DBase[] dirs = [.. MasterPattern.CreateDirectionsSquare(9, MasterPattern.Hemisphere.PositiveZ), .. MasterPattern.CreateDirectionsSquare(9, MasterPattern.Hemisphere.NegativeZ)];
            using var done = new ManualResetEventSlim();
            Exception error = null; string text = null;
            bethe.EBSD_ProgressChanged += (_, e) => text = e.UserState as string ?? text;
            bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
            if (thread is { } count) bethe.RunEBSDNew(24, [20], Matrix3D.IdentityMatrix, [10.0, 20.0], dirs, BetheMethod.Solver.Auto, count, includeTDSBackground: true);
            else bethe.RunEBSDNew(24, [20], Matrix3D.IdentityMatrix, [10.0, 20.0], dirs, BetheMethod.Solver.Auto, includeTDSBackground: true);
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "EBSD did not finish");
            Assert.Null(error);
            label = text;
            return [.. bethe.Disks[0].SelectMany(d => d.Amplitudes.Take(dirs.Length)).Select(a => a.Real * a.Real + a.Imaginary * a.Imaginary)];
        }
        finally { BetheMethod.EigenEnabled = saved; }
    }

    /// <summary>並列の本数は、省略・0 なら論理プロセッサの数、正の数ならその数 (Auto でも)。native の無い環境でも走る</summary>
    [Theory]
    [InlineData(null)]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(3)]
    public void ThreadCount_IsKept(int? thread)
    {
        var x = Run(false, thread, out var label);
        Assert.All(x, v => Assert.True(double.IsFinite(v) && v > 0));
        Assert.Equal($"Eigen_Managed{(thread is null or 0 ? Environment.ProcessorCount : thread)}", label);
    }

    /// <summary>画面からの構築の条件も、並列の本数を省くと 0 (全部の論理プロセッサ) で、写しに引き継ぐ</summary>
    [Fact]
    public void BuildRequest_KeepsTheThreadCount()
    {
        var crystal = EbsdMemoOrderTests.RockSalt("MgO", 0.42, 12, 8, 0.004, 0.005);
        var omitted = new EBSD.MasterPatternBuildRequest(crystal, 24, [20], [10], 9);
        var given = new EBSD.MasterPatternBuildRequest(crystal, 24, [20], [10], 9, thread: 3);
        Assert.Equal((0, 0, 3, 3), (omitted.Thread, omitted.Clone().Thread, given.Thread, given.Clone().Thread));
    }

    [NativeStemFact]
    public void SmallEbsd_NativeAndManagedAgree_AndTheThreadCountIsKept()
    {
        var native = Run(true, 2, out var nativeLabel);
        var managed = Run(false, 3, out var managedLabel);
        Assert.Equal(native.Length, managed.Length);
        Assert.All(native.Concat(managed), x => Assert.True(double.IsFinite(x)));
        double worst = native.Zip(managed, (x, y) => Math.Abs(x - y)).Max() / native.Max();
        output.WriteLine($"{NativeWrapper.LoadedNativeLibrary}: native ({nativeLabel}) / managed ({managedLabel}) = {worst:e2}, range {native.Min():g4} - {native.Max():g4}");
        Assert.True(native.Min() > 0 && native.Max() / native.Min() > 1.05, "the pattern has no contrast");
        Assert.True(worst < 1e-9, $"native / managed = {worst:e2}");
        Assert.Equal("Eigen_Eigen2", nativeLabel); // Auto でも指定した並列の本数を守る
        Assert.Equal("Eigen_Managed3", managedLabel);
    }

    [NativeStemFact]
    public void DepthIntegrals_MatchDirectIntegrationOfTheWaveEquation()
    {
        const int n = 8, atoms = 3; const double tdsCoeff = 0.7;
        double[][] depthSets = [[2, 4, 6, 8], [0.5, 2, 5, 8], [1, 2, 4, 8]]; // 等間隔 / 不等間隔 / 先頭の 2 点だけ等間隔に見えるもの
        var rnd = new Random(1);
        Complex Z() => new(rnd.NextDouble() - 0.5, rnd.NextDouble() - 0.5);
        Complex[] Psd(double scale) // scale·G G† (column-major)
        {
            var g = Enumerable.Range(0, n * n).Select(_ => Z()).ToArray();
            return [.. Enumerable.Range(0, n * n).Select(i => scale * Enumerable.Range(0, n).Aggregate(Complex.Zero, (s, k) => s + g[k * n + i % n] * Complex.Conjugate(g[k * n + i / n])))];
        }
        // A = エルミート (弾性) + i × 半正定値 (吸収) + 小さい非エルミート
        var a = Psd(0.02).Select(k => Complex.ImaginaryOne * k + 0.02 * Z()).ToArray();
        for (int i = 0; i < n; i++)
        {
            a[i * n + i] += i == 0 ? 0 : 1.5 * (rnd.NextDouble() - 0.5);
            for (int j = i + 1; j < n; j++) { var v = 0.3 * Z(); a[j * n + i] += v; a[i * n + j] += Complex.Conjugate(v); }
        }
        var u = Psd(0.3);
        var phase = Enumerable.Range(0, n * atoms).Select(i => i < atoms ? Complex.One : Complex.FromPolarCoordinates(1, 2 * Math.PI * rnd.NextDouble())).ToArray(); // [g * atoms + a]
        double[] sigma = [0.6, 1.1, 1.8];

        // 参照: 4 次のルンゲ・クッタ法で波を進め、深さ方向は区分ごとのシンプソンの公式
        const double h = 0.001; int steps = (int)Math.Round(8 / h);
        Complex[] Mul(Complex[] m, Complex[] v)
        {
            var r = new Complex[n];
            for (int c = 0; c < n; c++) for (int row = 0; row < n; row++) r[row] += m[c * n + row] * v[c];
            return r;
        }
        double[] local = new double[steps + 1], nonLocal = new double[steps + 1];
        var psi = new Complex[n]; psi[0] = 1;
        for (int k = 0; ; k++)
        {
            for (int at = 0; at < atoms; at++)
            {
                var amp = Complex.Zero;
                for (int g = 0; g < n; g++) amp += phase[g * atoms + at] * psi[g];
                local[k] += sigma[at] * (amp.Real * amp.Real + amp.Imaginary * amp.Imaginary);
            }
            nonLocal[k] = tdsCoeff * Mul(u, psi).Zip(psi, (x, y) => (x * Complex.Conjugate(y)).Real).Sum();
            if (k == steps) break;
            Complex[] D(Complex[] d, double w) => [.. Mul(a, [.. psi.Zip(d, (p, q) => p + w * q)]).Select(x => 2 * Math.PI * Complex.ImaginaryOne * x)];
            var k1 = D(new Complex[n], 0); var k2 = D(k1, h / 2); var k3 = D(k2, h / 2); var k4 = D(k3, h);
            psi = [.. psi.Select((p, i) => p + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]))];
        }
        double Simpson(double[] f, double t)
        {
            int m = (int)Math.Round(t / h);
            double s = f[0] + f[m];
            for (int i = 1; i < m; i++) s += (i % 2 == 1 ? 4 : 2) * f[i];
            return s * h / 3;
        }

        var (values, vectors) = NativeWrapper.EigenSolver(n, a);
        var e0 = new Complex[n]; e0[0] = 1;
        var alpha = NativeWrapper.PartialPivLuSolve(n, vectors, e0);
        var tds = typeof(BetheMethod).GetMethod("ComputeTDSMatrixBackground", BindingFlags.NonPublic | BindingFlags.Static)!;
        var solver = typeof(BetheMethod).GetMethod("EBSDSolverManaged", BindingFlags.NonPublic | BindingFlags.Static)!;
        double worst = 0;
        foreach (var depths in depthSets)
        {
            var both = NativeWrapper.EBSDSolverWithTDS(n, values, vectors, alpha, phase, sigma, u, tdsCoeff, depths);
            void Compare(string name, double[] x, double[] f)
            {
                Assert.Equal(depths.Length, x.Length);
                Assert.All(x, v => Assert.True(double.IsFinite(v)));
                double e = x.Select((v, i) => Math.Abs(v / Simpson(f, depths[i]) - 1)).Max();
                worst = Math.Max(worst, e);
                Assert.True(e < 1e-8, $"{name} [{string.Join(", ", depths)}]: {e:e2}");
            }
            Compare("native local", NativeWrapper.EBSDSolver(n, values, vectors, alpha, phase, sigma, depths), local);
            Compare("native local (with TDS)", both.intensity, local);
            Compare("native non-local", both.tdsIntensity, nonLocal);
            Compare("managed local", (double[])solver.Invoke(null, [n, atoms, values, vectors, alpha, phase, sigma, depths]), local);
            Compare("managed non-local", (double[])tds.Invoke(null, [n, values, vectors, alpha, u, tdsCoeff, depths]), nonLocal);
        }
        output.WriteLine($"{NativeWrapper.LoadedNativeLibrary}: worst {worst:e2}");
    }
}
