using MathNet.Numerics.Integration;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261219Cl 新規: 節点の表を使い回す Gauss–Legendre 積分 (GaussLegendreCache) が、MathNet の GaussLegendreRule.Integrate とビット単位で同じ値を返すこと</summary>
public class GaussLegendreCacheTests
{
    [Fact]
    public void Integrate_IsIdenticalToMathNet()
    {
        Func<double, double>[] functions = [x => Math.Exp(-x * x) * Math.Cos(3 * x), x => 1 / (1 + x * x), x => x * x * x - 2 * x + 0.3];
        foreach (int n in new[] { 1, 2, 3, 5, 8, 12, 20, 25, 30, 48, 60, 64, 96, 100, 128 })
            foreach (var (a, b) in new[] { (0.0, 2 * Math.PI), (-1.0, 1.0), (Math.PI / 2, Math.PI), (0.3, 0.31) })
                foreach (var f in functions)
                    Assert.Equal(GaussLegendreRule.Integrate(f, a, b, n), GaussLegendreCache.Integrate(f, a, b, n));
    }
}
