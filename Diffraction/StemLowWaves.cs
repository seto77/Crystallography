using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261224Cl 新規: 検出器に入る弾性の波のうち、角の小さい部分 (波数 <see cref="Split"/> まで)。
/// <para>明視野や低角の環の縁は、強い回折波の円を横切る。粗い方向 (節点) の対の量の補間では、この縁が切る面積を正しく数えられない。そこで、節点で解いた出口の波の振幅を、方向ごとの伝播の位相を除いてから細かい方向の格子へ補間し、
/// 縁は細かい格子で (面積の割合で) 数える。角の大きい部分は節点の対のまま足し、2 つの部分は波数についてなめらかに分ける。</para></summary>
internal sealed unsafe class StemLowWaves
{
    /// <summary>分ける所の波数、移り変わりの幅、補間する波の範囲 (nm⁻¹)</summary>
    public readonly double Split, Slope, Band;
    readonly StemStack stack; readonly StemIncidentGrid nodes; readonly int n, h1, k1, wide; readonly int[] list, place; readonly Dictionary<int, (int Index, double Height, int Wraps)> level = []; readonly bool[] filled; readonly JincTable kernel;
    readonly double[][] re, im; /* [出口][G][節点] */ double[] even = []; double unity;

    /// <param name="nodes">節点の格子</param>
    /// <param name="reach">補間の核の半径 (nm)</param>
    /// <param name="exits">出口の位置 (通り抜けた層の数)</param>
    /// <param name="entry">入口の層 (261226Cl 追加)</param>
    /// <param name="copies">入口ごとに、いくつ作るか (メモリが足りるかの見積もりに使う。261226Cl 追加)</param>
    /// <param name="farthest">補間する方向の、収束の円の中心からの距離の上限 (nm⁻¹)</param>
    public StemLowWaves(StemStack stack, StemIncidentGrid nodes, double reach, double split, double slope, int[] exits, ParallelOptions options, double farthest = 0, int entry = 0, int copies = 1)
    {
        (this.stack, this.nodes, Split, Slope, n) = (stack, nodes, split, slope, nodes.Points.Length); double Length((double X, double Y) b) => Math.Sqrt(b.X * b.X + b.Y * b.Y); double most = split + slope / 2; Band = most + Length(stack.Center(most)) + 1e-6;
        double limit = Band + nodes.Aperture + Length(stack.Center(nodes.Aperture)) + nodes.Cell.Radius; h1 = (int)(limit * Length(stack.A1)) + 1; k1 = (int)(limit * Length(stack.A2)) + 1; wide = 2 * k1 + 1; place = new int[(2 * h1 + 1) * wide]; Array.Fill(place, -1); var found = new List<int>();
        for (int h = -h1; h <= h1; h++) for (int k = -k1; k <= k1; k++) if (Length((h * stack.B1.X + k * stack.B2.X, h * stack.B1.Y + k * stack.B2.Y)) <= limit) { int at = (h + h1) * wide + k + k1; place[at] = found.Count; found.Add(at); }
        list = [.. found]; filled = new bool[n]; int layers = stack.Layers.Length; foreach (int e in exits.Distinct().Order()) { double z = 0; for (int l = entry; l < e; l++) z += stack.Gap[l % layers]; level[e] = (level.Count, z, e / layers); }
        StemMultislice.Workers(1, 0, 16.0 * list.Length * n * level.Count * copies + 8.0 * n * n); re = [.. level.Select(_ => new double[(long)list.Length * n])]; im = [.. level.Select(_ => new double[(long)list.Length * n])]; double widest = nodes.Q.Max(q => Length((q.X - stack.Center(nodes.Aperture).X, q.Y - stack.Center(nodes.Aperture).Y))); kernel = new(reach, widest + Math.Max(widest, farthest) + 1e-6, options);
    }
    double Kernel(double x, double y) => kernel[Math.Sqrt(x * x + y * y)];
    /// <summary>波 q のうち、この部分に入れる割合 (残りは節点の対で足す)</summary>
    public double Part(double qx, double qy) { var (x, y) = stack.Transverse((qx, qy)); double u = Math.Clamp((Math.Sqrt(x * x + y * y) - Split) / Slope + 0.5, 0, 1); return 1 - u * u * (3 - 2 * u); }

    /// <summary>節点の組の出口の波を控える。lines = 出口の波の並び (h, k の始まり, 番号の始まり, 数)、offset = 節点ごとの、並びの原点からのずれ (261230Cl 訂正)</summary>
    public void Keep(int exit, int[] members, (int H, int K)[] offset, (int H, int K, int P, int Count)[] lines, float* psi, long size, int w)
    {
        int e = level[exit].Index;
        for (int a = 0; a < members.Length; a++)
        {
            float* x = psi + a / w * size + a % w; int at = members[a]; filled[at] = true;
            foreach (var (h, k, p, count) in lines) { int gh = h - offset[a].H + h1; if (gh < 0 || gh > 2 * h1) continue; for (int i = 0; i < count; i++) { int gk = k + i - offset[a].K + k1; if (gk < 0 || gk >= wide || place[gh * wide + gk] is var g && g < 0) continue; long to = (long)g * n + at; re[e][to] = x[2L * (p + i) * w]; im[e][to] = x[(2L * (p + i) + 1) * w]; } }
        }
    }
    /// <summary>261225Cl 追加: 補間の前に除く、自由に進む波の位相の割合。原子の列の間を自由に進む波の振幅は、この位相を全部 (1) 除くと方向に対してなめらかになるが、列に沿って進む (束縛された) 波は、除かない (0) ほうがなめらかで、
    /// 全部除くと、厚い試料では見かけの横のずれ λ·厚さ·(k + q)/2 が補間の核からはみ出す。半分にすると、どちらの波のずれも半分で済む (SrTiO3 200 kV 100 nm、収束 10 mrad・検出器 0–10 mrad の、画素の最大の差が 1.9 → 0.4 %)</summary>
    const double FreeShare = 0.5;
    double Phase(int e, double kx, double ky, double qx, double qy) { var (_, z, wraps) = level[e]; return 2 * Math.PI * (z * FreeShare * (stack.Rate(kx, ky) + stack.Rate(qx, qy)) / 2 + wraps * (kx * stack.Shift.X + ky * stack.Shift.Y)); }
    (double X, double Y) Wave(int g) { int h = list[g] / wide - h1, k = list[g] % wide - k1; return (h * stack.B1.X + k * stack.B2.X, h * stack.B1.Y + k * stack.B2.Y); }

    /// <summary>方向ごとの伝播の位相を除いてから、対称操作で移り合う節点の分を写し (A_{Sκ}(Sκ + SG) = A_κ(κ + G) e^{−2πi SG·t}。1 周期ごとの横のずれによる位相は、方向だけで決まる分なので、先に除いてある)、補間の連立方程式を解いておく</summary>
    public void Complete(StemStack.Operation[] symmetry, ParallelOptions options)
    {
        var index = new Dictionary<(int, int), int>(); for (int i = 0; i < n; i++) index[nodes.Points[i]] = i; bool[] solved = [.. filled];
        foreach (int exit in level.Keys)
        {
            int e = level[exit].Index;
            Parallel.For(0, list.Length, options, g =>
            {
                var (gx, gy) = Wave(g);
                for (int i = 0; i < n; i++) { long at = (long)g * n + i; double a = re[e][at], b = im[e][at]; if (a == 0 && b == 0) continue; var (kx, ky) = nodes.Q[i]; var (sin, cos) = Math.SinCos(-Phase(exit, kx, ky, kx + gx, ky + gy)); re[e][at] = a * cos - b * sin; im[e][at] = a * sin + b * cos; }
            });
        }
        foreach (var s in symmetry)
        {
            int[] to = [.. Enumerable.Range(0, n).Select(i => solved[i] && index.TryGetValue(s.Wave(nodes.Points[i].I, nodes.Points[i].J, nodes.M1, nodes.M2), out int j) && !filled[j] ? j : -1)]; if (to.All(j => j < 0)) continue;
            Parallel.For(0, list.Length, options, g =>
            {
                var (h, k) = s.Wave(list[g] / wide - h1, list[g] % wide - k1); if (Math.Abs(h) > h1 || Math.Abs(k) > k1 || place[(h + h1) * wide + k + k1] is var moved && moved < 0) return;
                var (x, y) = Wave(moved); var (sin, cos) = Math.SinCos(-2 * Math.PI * (x * s.X + y * s.Y));
                for (int e = 0; e < re.Length; e++) for (int i = 0; i < n; i++) if (to[i] >= 0) { long a = (long)g * n + i, b = (long)moved * n + to[i]; double u = re[e][a], v = im[e][a]; re[e][b] = u * cos - v * sin; im[e][b] = u * sin + v * cos; }
            });
            foreach (int j in to) if (j >= 0) filled[j] = true;
        }
        if (filled.Any(x => !x)) throw new InvalidOperationException("Some of the incident directions were not solved.");
        var matrix = new double[n * n]; for (int i = 0; i < n; i++) { for (int j = 0; j < i; j++) matrix[i * n + j] = Kernel(nodes.Q[i].X - nodes.Q[j].X, nodes.Q[i].Y - nodes.Q[j].Y); matrix[i * n + i] = 1 + 1e-7; } StemLensNodes.Factor(matrix, n); even = new double[n]; Array.Fill(even, 1); StemLensNodes.Solve(matrix, n, even); unity = even.Sum();
        Parallel.For(0, list.Length * re.Length, options, at => { int e = at / list.Length, from = at % list.Length * n; foreach (var part in new[] { re[e], im[e] }) StemLensNodes.Solve(matrix, n, part.AsSpan(from, n)); });
    }

    /// <summary>細かい格子の組の、出口の波を作る</summary>
    public void Fill(int exit, StemIncidentGrid grid, int[] members, (int H, int K)[] offset, (int H, int K, int P, int Count)[] lines, float* psi, long size, int w)
    {
        int e = level[exit].Index; var own = new double[n];
        for (int a = 0; a < members.Length; a++)
        {
            var (kx, ky) = grid.Q[members[a]]; for (int i = 0; i < n; i++) own[i] = Kernel(kx - nodes.Q[i].X, ky - nodes.Q[i].Y); double rest = (1 - StemLensNodes.Dot(own, even)) / unity; for (int i = 0; i < n; i++) own[i] += rest; /* 値が一定の量を正確に再現する */ float* x = psi + a / w * size + a % w;
            foreach (var (h, k, p, count) in lines) for (int i = 0; i < count; i++)
                {
                    int gh = h - offset[a].H, gk = k + i - offset[a].K; double u = 0, v = 0;
                    if (Math.Abs(gh) <= h1 && Math.Abs(gk) <= k1 && place[(gh + h1) * wide + gk + k1] is var g && g >= 0)
                    {
                        double s = StemLensNodes.Dot(own, new(re[e], g * n, n)), t = StemLensNodes.Dot(own, new(im[e], g * n, n)), qx = kx + gh * stack.B1.X + gk * stack.B2.X, qy = ky + gh * stack.B1.Y + gk * stack.B2.Y;
                        var (sin, cos) = Math.SinCos(Phase(exit, kx, ky, qx, qy)); (u, v) = (s * cos - t * sin, s * sin + t * cos);
                    }
                    (x[2L * (p + i) * w], x[(2L * (p + i) + 1) * w]) = ((float)u, (float)v);
                }
        }
    }
}
