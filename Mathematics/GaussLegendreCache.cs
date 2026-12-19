using MathNet.Numerics.Integration;
using System;
using System.Collections.Concurrent;

namespace Crystallography;

/// <summary>261219Cl 追加: Gauss–Legendre 積分の節点と重みを点数ごとに 1 度だけ作って使い回す。
/// MathNet の <see cref="GaussLegendreRule.Integrate(Func{double, double}, double, double, int)"/> は直前に使った 1 つの点数しか覚えないので、
/// 30 × 12 点のような入れ子の積分では呼ぶたびに表を作り直し、EBSD の後方散乱の源ではそれが計算時間の大半を占めていた。
/// 計算の式と順は MathNet と同じにしてある (値はビット単位で同じ。試験 GaussLegendreCacheTests)</summary>
internal static class GaussLegendreCache
{
    static readonly ConcurrentDictionary<int, (double[] X, double[] W)> halves = new();

    /// <summary>[-1, 1] の節点のうち 0 以上の側 (中央から外へ) と、その重み。点数が奇数なら先頭が 0</summary>
    static (double[] X, double[] W) Half(int order) => halves.GetOrAdd(order, static n =>
    {
        var rule = new GaussLegendreRule(-1, 1, n);
        int m = (n + 1) / 2;
        double[] x = new double[m], w = new double[m];
        for (int i = 0; i < m; i++) { x[i] = rule.GetAbscissa(n / 2 + i); w[i] = rule.GetWeight(n / 2 + i); }
        return (x, w);
    });

    /// <summary>f を [a, b] で order 点の Gauss–Legendre 則で積分する</summary>
    public static double Integrate(Func<double, double> f, double a, double b, int order)
    {
        var (x, w) = Half(order);
        double half = 0.5 * (b - a), mid = 0.5 * (b + a), sum = 0;
        int i = 0;
        if ((order & 1) != 0) { sum = w[0] * f(mid); i = 1; }
        for (; i < x.Length; i++)
        {
            double d = half * x[i];
            sum += w[i] * (f(mid + d) + f(mid - d));
        }
        return half * sum;
    }
}
