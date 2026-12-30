// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>
/// 261130Cl 追加: 微分の要らない最小化。格子による総当たり (候補を並列に評価) を巡ごとに繰り返し、最後に座標の向きの探索で微調整する。
/// <para>1 巡の手順: (1) 今の最良点のまわりの格子を全部評価する (評価済みの点は省く)。(2) 最良点が動いたら、動いた向きへ外挿して、良くなる間は進む。
/// (3) 軸ごとに、最良点が格子の端でなければ刻みを半分にする (端なら、まだ先に良い点がありうるので保つ)。</para>
/// <para>評価関数は、複数のスレッドから同時に呼ばれる。NaN と +∞ は「評価できない点」として扱い、最良にはしない</para>
/// </summary>
public sealed class GridPatternSearch
{
    /// <summary>探索する変数。Range は片側の段数 (0 なら動かさない)、Group が同じ変数どうしで格子 (直積) を作る</summary>
    public sealed record Axis(double Step, int Range, int Group = 0);

    private readonly Func<double[], bool, double> evaluate;
    private readonly Axis[] axes;
    private readonly double[] initialSteps;
    private readonly Dictionary<Key, double> cache = [];

    /// <summary>今の刻み</summary>
    public double[] Steps { get; }
    /// <summary>今の最良点</summary>
    public double[] Best { get; private set; }
    /// <summary>今の最良点の評価値</summary>
    public double BestScore { get; private set; } = double.PositiveInfinity;
    /// <summary>評価した回数 (省いた点は数えない)</summary>
    public int Evaluations => evaluations;
    private int evaluations;

    /// <param name="evaluate">評価関数 (点, 1 回の評価の中を並列にしてよいか)。小さいほど良い</param>
    public GridPatternSearch(Func<double[], bool, double> evaluate, double[] initial, Axis[] axes)
    {
        (this.evaluate, this.axes, Best) = (evaluate, axes, [.. initial]);
        // 刻みが 0 以下や非数の軸は動かさない
        this.axes = [.. axes.Select(a => double.IsFinite(a.Step) && a.Step > 0 ? a : a with { Step = 0, Range = 0 })];
        Steps = [.. this.axes.Select(a => a.Step)];
        initialSteps = [.. Steps];
    }

    /// <summary>1 巡で評価する格子点の数 (省く前)</summary>
    public long GridSize => axes.Select((a, i) => (a, i)).Where(t => t.a.Range > 0).GroupBy(t => t.a.Group).Aggregate(0L, (sum, g) => sum + g.Aggregate(1L, (n, t) => checked(n * (2 * t.a.Range + 1))));

    /// <summary>評価関数の中身 (使う画素など) が変わったときに呼ぶ。評価済みの値を捨て、最良点を評価し直す</summary>
    public void Invalidate()
    {
        cache.Clear();
        BestScore = score([Best])[0];
    }

    /// <summary>格子と外挿を 1 巡する。最良点が動いたら true</summary>
    /// <param name="progress">格子点を 1 つ評価するたびに呼ばれる (複数のスレッドから)</param>
    public bool Cycle(CancellationToken token = default, Action? progress = null)
    {
        if (double.IsPositiveInfinity(BestScore)) BestScore = score([Best], token)[0];
        var first = Best;
        // 組が複数あるときは、組ごとに最良点を更新してから次の組へ進む
        foreach (var group in axes.Select((a, i) => (Axis: a, Index: i)).Where(t => t.Axis.Range > 0).GroupBy(t => t.Axis.Group))
        {
            var origin = Best;
            var offset = new int[axes.Length];
            var members = group.ToArray();
            // 原点に近い順に並べる (同点のときは、原点に近い点を残す)
            var grid = new List<int[]>();
            var index = members.Select(t => -t.Axis.Range).ToArray();
            for (bool more = true; more;)
            {
                grid.Add([.. index]);
                more = false;
                for (int i = 0; i < index.Length && !more; i++)
                    if (index[i] < members[i].Axis.Range) { index[i]++; more = true; }
                    else index[i] = -members[i].Axis.Range;
            }
            grid.Sort((a, b) => a.Sum(v => v * v).CompareTo(b.Sum(v => v * v)));

            var points = grid.Select(g =>
            {
                double[] p = [.. origin];
                for (int i = 0; i < g.Length; i++) p[members[i].Index] += g[i] * Steps[members[i].Index];
                return p;
            }).ToArray();
            var values = score(points, token, progress);
            for (int k = 0; k < points.Length; k++)
                if (values[k] < BestScore)
                {
                    (Best, BestScore) = (points[k], values[k]);
                    Array.Clear(offset);
                    for (int i = 0; i < members.Length; i++) offset[members[i].Index] = grid[k][i];
                }
            if (!ReferenceEquals(Best, origin)) extrapolate(origin, token);
            foreach (var (axis, i) in members)
                if (Math.Abs(offset[i]) < axis.Range)
                    Steps[i] /= 2;
        }
        return !ReferenceEquals(Best, first);
    }

    /// <summary>from から Best への移動を 1, 2, 4, 8 倍先まで延ばし、良くなる間は続ける</summary>
    private void extrapolate(double[] from, CancellationToken token)
    {
        for (int n = 0; n < 8; n++)
        {
            var direction = Best.Zip(from, (b, f) => b - f).ToArray();
            var here = Best;
            var points = new[] { 1.0, 2, 4, 8 }.Select(k => here.Select((v, i) => v + k * direction[i]).ToArray()).ToArray();
            var values = score(points, token);
            int best = Array.IndexOf(values, values.Min());
            if (!(values[best] < BestScore)) return;
            from = here;
            (Best, BestScore) = (points[best], values[best]);
        }
    }

    /// <summary>
    /// 微調整する。各座標を ±1 段動かした点と、2 つの座標を同時に動かした点を一度に評価し、良くなった向きをまとめた点・座標ごとの放物線の頂点・
    /// 2 次モデルの最小点 (交差項を含むので、変数の相関が強い細長い谷でも進む。減衰を変えて何点か) を試して、最も良い点へ移る。良くならなければ刻みを半分にする
    /// </summary>
    /// <param name="toLocal">点を、微調整に使う座標に移す (相関の強い変数を、独立に動かせる組に替えるため)。null ならそのまま</param>
    /// <param name="fromLocal">toLocal の逆</param>
    /// <param name="localSteps">微調整の座標での最初の刻み (0 の座標は動かさない)</param>
    /// <param name="tolerance">刻みが、最初の刻みのこの割合より小さくなったら終える</param>
    public void Polish(Func<double[], double[]>? toLocal = null, Func<double[], double[]>? fromLocal = null, double[]? localSteps = null, double tolerance = 1e-3, int maxIterations = 60, CancellationToken token = default)
    {
        toLocal ??= p => p;
        fromLocal ??= p => p;
        if (double.IsPositiveInfinity(BestScore)) BestScore = score([Best], token)[0];
        double[] steps = [.. localSteps ?? initialSteps.Select((s, i) => axes[i].Range > 0 ? s : 0)];
        int[] active = [.. Enumerable.Range(0, steps.Length).Where(i => steps[i] > 0)];
        if (active.Length == 0) return;
        var limit = steps.Select(s => s * tolerance).ToArray();
        var current = toLocal(Best);
        for (int n = 0; n < maxIterations && active.Any(i => steps[i] > limit[i]); n++)
        {
            token.ThrowIfCancellationRequested();
            double baseScore = BestScore;
            // (1) 各座標を ±1 段
            var pairs = (from a in Enumerable.Range(0, active.Length) from b in Enumerable.Range(a + 1, active.Length - a - 1) select (a, b)).ToArray();
            var trial = active.SelectMany(i => new[] { (i, 1), (i, -1) }).Select(t => { double[] p = [.. current]; p[t.i] += t.Item2 * steps[t.i]; return p; })
                .Concat(pairs.Select(t => { double[] p = [.. current]; p[active[t.a]] += steps[active[t.a]]; p[active[t.b]] += steps[active[t.b]]; return p; })).ToArray();
            var values = score([.. trial.Select(fromLocal)], token);
            var combined = (double[])current.Clone();
            var parabola = (double[])current.Clone();
            var improvedAxis = new bool[steps.Length];
            for (int a = 0; a < active.Length; a++)
            {
                int i = active[a];
                double plus = values[2 * a], minus = values[2 * a + 1];
                if (Math.Min(plus, minus) < baseScore)
                {
                    improvedAxis[i] = true;
                    combined[i] += plus < minus ? steps[i] : -steps[i];
                }
                // 3 点を通る放物線の頂点 (±1 段まで)
                double curvature = plus - 2 * baseScore + minus;
                if (double.IsFinite(curvature) && curvature > 0)
                    parabola[i] += Math.Clamp((minus - plus) / (2 * curvature), -1, 1) * steps[i];
                else if (improvedAxis[i])
                    parabola[i] = combined[i];
            }
            // (2) 一度に動かした点・放物線の頂点・その先も試す
            double[] beyond = [.. combined.Select((v, i) => 2 * v - current[i])];
            double[] beyond2 = [.. parabola.Select((v, i) => 2 * v - current[i])];
            double[][] extra = [combined, parabola, beyond, beyond2, .. newton(values)];
            double[][] newton(double[] v)
            {
                int dim = active.Length;
                if (dim < 2 || v.Any(d => !double.IsFinite(d))) return [];
                var g = new MathNet.Numerics.LinearAlgebra.Double.DenseVector(dim);
                var h = new MathNet.Numerics.LinearAlgebra.Double.DenseMatrix(dim, dim);
                for (int a = 0; a < dim; a++)
                {
                    g[a] = (v[2 * a] - v[2 * a + 1]) / 2;
                    h[a, a] = v[2 * a] - 2 * baseScore + v[2 * a + 1];
                }
                for (int k = 0; k < pairs.Length; k++)
                {
                    var (a, b) = pairs[k];
                    h[a, b] = h[b, a] = v[2 * dim + k] - v[2 * a] - v[2 * b] + baseScore;
                }
                var scale = Enumerable.Range(0, dim).Max(a => Math.Abs(h[a, a]));
                if (!(scale > 0)) return [];
                var list = new List<double[]>();
                foreach (var damping in new[] { 0, 1e-3, 1e-2, 0.1, 1 })
                {
                    var m = h.Clone();
                    for (int a = 0; a < dim; a++) m[a, a] += damping * Math.Max(Math.Abs(h[a, a]), scale * 1e-6);
                    var d = m.Solve(-g);
                    if (d.Any(e => !double.IsFinite(e)) || !(d * g < 0)) continue; // 下り坂の向きだけ
                    var length = d.Max(e => Math.Abs(e)); // 一度に動くのは 20 段まで
                    double[] p = [.. current];
                    for (int a = 0; a < dim; a++) p[active[a]] += d[a] * Math.Min(1, 20 / length) * steps[active[a]];
                    list.Add(p);
                }
                return [.. list];
            }
            var extraValues = score([.. extra.Select(fromLocal)], token);
            var all = trial.Concat(extra).ToArray();
            var allValues = values.Concat(extraValues).ToArray();
            int best = Array.IndexOf(allValues, allValues.Min());
            if (allValues[best] < baseScore)
            {
                var move = all[best].Zip(current, (b, c) => b - c).ToArray();
                current = all[best];
                (Best, BestScore) = (fromLocal(current), allValues[best]);
                // 動きが 1 段より十分小さい座標だけ、刻みを縮める
                foreach (int i in active)
                    if (Math.Abs(move[i]) < steps[i] * 0.5)
                        steps[i] /= 2;
            }
            else
                foreach (int i in active)
                    steps[i] /= 2;
        }
    }

    /// <summary>点を評価する。点が多ければ点どうしを並列に、少なければ 1 点の評価の中を並列にする</summary>
    private double[] score(double[][] points, CancellationToken token = default, Action? progress = null)
    {
        var result = new double[points.Length];
        var todo = new List<(int Index, Key Key)>();
        for (int i = 0; i < points.Length; i++)
        {
            var key = new Key(points[i]);
            if (cache.TryGetValue(key, out result[i])) progress?.Invoke();
            else todo.Add((i, key));
        }
        void one(int k, bool inner)
        {
            int i = todo[k].Index;
            var value = evaluate(points[i], inner);
            result[i] = double.IsNaN(value) ? double.PositiveInfinity : value;
            Interlocked.Increment(ref evaluations);
            progress?.Invoke();
        }
        if (todo.Count * 2 <= Environment.ProcessorCount)
            for (int k = 0; k < todo.Count; k++)
            {
                token.ThrowIfCancellationRequested();
                one(k, true);
            }
        else
            Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, todo.Count, 1), new ParallelOptions { CancellationToken = token }, r => one(r.Item1, false));
        foreach (var (i, key) in todo)
            cache[key] = result[i];
        return result;
    }

    /// <summary>評価済みの点を引くための鍵 (座標を 1e-10 の刻みに丸めて比べる) (261230Cl 訂正)</summary>
    private readonly struct Key : IEquatable<Key>
    {
        private readonly long[] values;
        private readonly int hash;
        public Key(double[] point)
        {
            values = [.. point.Select(v => (long)Math.Round(v * 1e10))];
            var h = new HashCode();
            foreach (var v in values) h.Add(v);
            hash = h.ToHashCode();
        }
        public bool Equals(Key other) => values.AsSpan().SequenceEqual(other.values);
        public override bool Equals(object? obj) => obj is Key k && Equals(k);
        public override int GetHashCode() => hash;
    }
}
