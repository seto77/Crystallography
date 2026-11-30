using System;
using System.Drawing;
using System.Linq;
using System.Threading;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261130Cl 追加: IPAnalyzer の Brute Force に使う積分器 (RingProfiler) を Ring.GetProfile と照合し、探索器 (GridPatternSearch) を確かめる</summary>
[Collection("Ring static state")]
public class BruteForceSearchTests(ITestOutputHelper output)
{
    const double Rad = Math.PI / 180;

    static IntegralProperty Property(int width, int height, double cx, double cy, double fd, double tau, double phi, double ksi, double spherical, bool gandolfi) => new()
    {
        WaveLength = 0.07, FilmDistance = fd, GandolfiRadius = 90, Camera = gandolfi ? IntegralProperty.CameraEnum.Gandolfi : IntegralProperty.CameraEnum.FlatPanel,
        SrcWidth = width, SrcHeight = height, CenterX = cx, CenterY = cy, PixSizeX = 0.4, PixSizeY = 0.35, tau = tau * Rad, phi = phi * Rad, ksi = ksi * Rad, SpericalRadiusInverse = spherical,
        IsFull = true, IsRectangle = true, ConcentricMode = true, Mode = HorizontalAxis.Angle,
    };

    [Theory]
    [InlineData(100, 0, 0, 0, 0, false, 5, 30, 0.05)]
    [InlineData(100, 3, 40, 0.3, 0, false, 5, 30, 0.05)]
    [InlineData(100, -5, -70, 0, 0.001, false, 5, 30, 0.2)]
    [InlineData(30, 25, 10, 0, 0, false, 20, 75, 0.1)]
    [InlineData(20, 70, 90, 0, 0, false, 60, 140, 0.5)] // 背面 (2θ > 90°) を含む
    [InlineData(90, 0, 0, 0, 0, true, 5, 40, 0.05)]
    [InlineData(95, 3, -4, 0, 0, true, 10, 60, 0.1)]
    public void ProfilerMatchesTheRingProfile(double fd, double tau, double phi, double ksi, double spherical, bool gandolfi, double start, double end, double step)
    {
        const int w = 301, h = 251;
        var rnd = new Random(7);
        var ip = Property(w, h, 120.3, 130.7, fd, tau, phi, ksi, spherical, gandolfi);
        (ip.StartAngle, ip.EndAngle, ip.StepAngle) = (start * Rad, end * Rad, step * Rad);
        Ring.SrcImgSize = new Size(w, h);
        Ring.Intensity = [.. Enumerable.Range(0, w * h).Select(_ => rnd.NextDouble() * 1000)];
        Ring.IsValid = [.. Enumerable.Range(0, w * h).Select(_ => rnd.NextDouble() > 0.1)];
        Ring.IP = ip;
        var expected = Ring.GetProfile(ip).Pt.Select(p => p.Y).ToArray();

        var profiler = new RingProfiler(Ring.Intensity, w, Ring.IsValid, ip.StartAngle, ip.StepAngle, expected.Length);
        // Ring の静的な状態に依らないことを確かめるため、無関係な状態にしてから呼ぶ
        Ring.IP = Property(1, 1, 0, 0, 1, 50, 60, 0, 0, false);
        Ring.SetTiltParameter();
        foreach (var parallel in new[] { false, true })
        {
            var actual = profiler.Integrate(ip, parallel, gandolfi);
            double max = 0;
            for (int k = 0; k < expected.Length; k++)
                max = Math.Max(max, Math.Abs(actual[k] - expected[k]) / Math.Max(1, expected[k]));
            output.WriteLine($"parallel={parallel}: max relative difference {max:e2}, {expected.Count(v => v > 0)} bins");
            Assert.True(expected.Count(v => v > 0) > 20);
            Assert.True(max < (gandolfi ? 2e-3 : 1e-7), $"{max}");
        }

        // 必要なビンだけを指定したとき、そのビンの値は同じ
        var useful = Enumerable.Range(0, expected.Length).Select(k => k % 40 is >= 10 and < 18).ToArray();
        var full = profiler.Integrate(ip, false, gandolfi);
        var windowed = new RingProfiler(Ring.Intensity, w, Ring.IsValid, ip.StartAngle, ip.StepAngle, expected.Length, useful).Integrate(ip, false, gandolfi);
        for (int k = 0; k < expected.Length; k++)
            if (useful[k])
                Assert.Equal(full[k], windowed[k], 1e-9 * Math.Max(1, full[k]));
    }

    /// <summary>探索: 曲がった谷 (Rosenbrock)・刻み 0 の軸・評価できない領域があっても最小に着き、評価関数は並列に呼ばれて評価済みの点を繰り返さない</summary>
    [Fact]
    public void SearchFindsTheMinimum()
    {
        int calls = 0;
        double f(double[] p, bool _)
        {
            Interlocked.Increment(ref calls);
            if (p[0] > 3) return double.NaN;
            return 10 * Math.Pow(p[1] - p[0] * p[0], 2) + Math.Pow(1 - p[0], 2) + (p[2] - 5) * (p[2] - 5);
        }
        var search = new GridPatternSearch(f, [-1, 1.5, 5], [new(0.2, 1), new(0.2, 1), new(0, 1)]);
        Assert.Equal(9, search.GridSize);
        double before = double.PositiveInfinity;
        for (int n = 0; n < 10; n++)
        {
            search.Cycle();
            Assert.True(search.BestScore <= before);
            before = search.BestScore;
        }
        search.Polish(tolerance: 1e-5, maxIterations: 300);
        output.WriteLine($"{search.Best[0]:f6} {search.Best[1]:f6} {search.Best[2]} score {search.BestScore:e2}, {calls} calls");
        Assert.Equal(search.Evaluations, calls);
        Assert.Equal(1, search.Best[0], 0.01);
        Assert.Equal(1, search.Best[1], 0.02);
        Assert.Equal(5, search.Best[2]);
    }

    [Fact]
    public void SearchCanBeCancelled()
    {
        using var source = new CancellationTokenSource();
        int calls = 0;
        var search = new GridPatternSearch((p, _) => { if (Interlocked.Increment(ref calls) == 50) source.Cancel(); Thread.SpinWait(1000); return p.Sum(v => v * v); }, [1, 1, 1, 1, 1], [.. Enumerable.Range(0, 5).Select(_ => new GridPatternSearch.Axis(0.1, 2))]);
        Assert.ThrowsAny<OperationCanceledException>(() => search.Cycle(source.Token));
        Assert.True(calls < 3125);
    }
}
