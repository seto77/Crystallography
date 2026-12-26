using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;

namespace Crystallography;

/// <summary>261224Cl 新規: 散らされた電子の波 (<see cref="StemLadder"/>) を、入射の波と同じ「周期の揃った平面波の組 κ + G」のまま、平均の結晶の中を進める</summary>
internal sealed unsafe partial class StemMeanWaves
{
    /// <summary>面内の波数 κ の組 κ + h b₁ + k b₂ (帯域の中だけ) と、層の間の伝播の位相</summary>
    internal sealed class Coset
    {
        public (double X, double Y) Origin; public double[] Qx = [], Qy = []; public int Count => Qx.Length;
        internal (int H, int K, int P, int Count)[] Lines = []; internal int[] LineRow = []; internal float[][] Phase = []; internal (float Re, float Im)[] Row = [], Column = [];
    }

    internal Coset MakeCoset((double X, double Y) origin)
    {
        double band = Settings.WaveBand; var (b1, b2) = (Stack.B1, Stack.B2); var lines = new List<(int H, int K, int P, int Count)>(); var qx = new List<double>(); var qy = new List<double>(); int layers = Stack.Layers.Length;
        int m1 = (int)(band * Math.Sqrt(Stack.A1.X * Stack.A1.X + Stack.A1.Y * Stack.A1.Y) + Math.Abs(origin.X * Stack.A1.X + origin.Y * Stack.A1.Y)) + 1, m2 = (int)(band * Math.Sqrt(Stack.A2.X * Stack.A2.X + Stack.A2.Y * Stack.A2.Y) + Math.Abs(origin.X * Stack.A2.X + origin.Y * Stack.A2.Y)) + 1;
        for (int h = -m1; h <= m1; h++)
        {
            int start = 0, length = 0;
            for (int k = -m2; k <= m2; k++) { double x = origin.X + h * b1.X + k * b2.X, y = origin.Y + h * b1.Y + k * b2.Y; if (x * x + y * y > band * band || !Stack.Propagates(x, y)) continue; if (length++ == 0) start = k; qx.Add(x); qy.Add(y); }
            if (length > 0) lines.Add((h, start, qx.Count - length, length));
        }
        int np = qx.Count; float[][] step = [.. Enumerable.Range(0, layers).Select(l => { var f = new float[2 * np]; for (int p = 0; p < np; p++) { var (sin, cos) = Math.SinCos(2 * Math.PI * (Stack.Gap[l] * Stack.Rate(qx[p], qy[p]) + (l == layers - 1 ? qx[p] * Stack.Shift.X + qy[p] * Stack.Shift.Y : 0))); (f[p], f[np + p]) = ((float)cos, (float)sin); } return f; })];
        (float Re, float Im)[] Turn(double each, int from, int count) => [.. Enumerable.Range(-from, count).Select(i => { var (sin, cos) = Math.SinCos(2 * Math.PI * i * each); return ((float)cos, (float)sin); })];
        return new() { Origin = origin, Qx = [.. qx], Qy = [.. qy], Lines = [.. lines], LineRow = [.. lines.Select(l => ((l.H % N1) + N1) % N1)], Phase = step, Row = Turn((origin.X * Stack.A1.X + origin.Y * Stack.A1.Y) / N1, cells[0] * N1, ranges[0]), Column = Turn((origin.X * Stack.A2.X + origin.Y * Stack.A2.Y) / N2, cells[1] * N2, ranges[1]) };
    }

    /// <summary>r 本の波 psi [束][p][実部 w, 虚部 w] (層 from を出た直後) を steps 層だけ進める。1 層ごとに、その層に入る波の、席のまわりの成分 [席][波 · 基底] を local に渡す。
    /// needed(Δ) が真の深さでは、層を出た後の波が psi に入った状態で level を呼ぶ (Δ = 1 〜 steps)</summary>
    internal void Carry(Coset c, int from, int steps, int r, float* psi, Func<int, bool> needed, Action<int, int, Complex[][]> local, Action<int> level)
    {
        int w = Vector<float>.Count, batches = (r + w - 1) / w, np = c.Count, layers = Stack.Layers.Length; long size = 2L * np, row = 2L * Pitch, plane = row * N1; using var mixed = new NativeBuffer<float>(plane * w * batches); var grid = (Vector<float>*)mixed.P; var waves = (Vector<float>*)psi;
        int widest = patches.Max(p => p.Offset[^1]), longest = patches.Max(p => p.Strips.Select(s => s.Count).DefaultIfEmpty(0).Max()); using var work = new Work(Together, Math.Max(N1, N2), widest, longest); var y = (Vector<float>*)work.U2.P;
        fixed (float* phase = c.Phase[from]) for (int b = 0; b < batches; b++) for (int j = 0; j < c.Lines.Length; j++)
                {
                    var (_, k0, p0, count) = c.Lines[j]; var line = grid + b * plane + c.LineRow[j] * row; new Span<Vector<float>>(line, 2 * N2).Clear();
                    for (int i = 0; i < count; i++) { int k = (((k0 + i) % N2) + N2) % N2, p = p0 + i; Vector<float> re = waves[b * size + 2 * p], im = waves[b * size + 2 * p + 1], co = new(phase[p]), si = new(phase[np + p]); line[2 * k] = re * si + im * co; line[2 * k + 1] = re * co - im * si; }
                    var f = f2.Forward(line, y); if (f != line) new Span<Vector<float>>(f, 2 * N2).CopyTo(new Span<Vector<float>>(line, 2 * N2));
                }
        for (int s = 1; s <= steps; s++)
        {
            int l = (from + s) % layers; var here = Stack.Layers[l].Sites; bool keep = needed(s); var parts = here.Select(x => new Complex[(long)Tables[x.Type].Waves.Length * r]).ToArray();
            for (int b = 0; b < batches; b += Together)
            {
                int some = Math.Min(Together, batches - b); Step(grid + b * plane, keep ? waves + b * size : null, some, l, c.Phase[l], np, c.Lines, c.LineRow, patches[l], c.Row, c.Column, [], b * w, r, work);
                for (int j = 0; j < here.Length; j++) if (Tables[here[j].Type].Waves is { Length: > 0 } list) Collect((Vector<float>*)work.Coefficient.P, patches[l].Offset[j], patches[l].Offset[^1], list, readers[here[j].Type].Functions, parts[j].AsSpan(b * w * list.Length, Math.Min(some * w, r - b * w) * list.Length));
            }
            local(s, l, parts); if (keep) level(s);
        }
    }
}
