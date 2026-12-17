// 261217Cl 変更: null 許容の注釈
using System;
using System.Buffers;
using System.Collections.Generic;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>
/// 261130Cl 追加: 同心円積分 (2θ-強度) を、Ring の静的な状態に触れずに計算する積分器。幾何を変えて何度も積分する探索 (IPAnalyzer の Brute Force) のために作った。
/// <para>強度・有効画素・2θ のビンは構築時に固定し、幾何 (IntegralProperty) は Integrate の引数で渡すので、複数のスレッドから同時に呼べる。</para>
/// <para>計算の内容は Ring.GetProfileThreadWithTiltCorrectionNew (χ で分けないとき) と同じ。画素を接平面に投影した形は原点対称の平行四辺形なので、
/// 2θ 方向の密度は台形になり、ビンの境界までの累積は 2 次式で書ける。多角形の切断も画素ごとの逆三角関数も要らず、SIMD に乗る。
/// 円筒 (Gandolfi) は、画素の中では円筒を接平面とみなす (画素の大きさ/半径の 2 乗の程度の差)。光軸を含む画素と折り返しの画素の細分はしない。</para>
/// <para>261204Cl 追記: 扇形の積分領域では、valid に入っている画素 (扇形に少しでも重なる画素) を丸ごと数える。Ring の核は境界の画素を扇形で切るので、
/// 扇形の端が画素 1 列ほど違う (探索で合わせるピークの位置には、ほとんど影響しない)。</para>
/// </summary>
public sealed class RingProfiler
{
    private readonly double[] intensity;
    private readonly int width, count;
    private readonly double start, step;
    private readonly (int Row, int Begin, int End)[] segments; // 行ごとの、有効画素の連続区間
    private readonly int[] chunks; // 並列に計算するときの、segments の区切り
    private readonly double[] sin, cos, half; // ビン k の上側の境界 R2[k] の sin, cos, tan(R2/2)。後ろに番兵を置く
    private readonly int[] table, nextUseful;
    private readonly double tableScale;

    /// <summary>積分に使う画素の数</summary>
    public int PixelCount { get; }

    /// <param name="intensity">画素の強度 (書き換えない。探索の間に外から書き換えないこと)</param>
    /// <param name="width">画像の幅</param>
    /// <param name="valid">使う画素</param>
    /// <param name="start">ビン 0 の中心の 2θ (rad)</param>
    /// <param name="step">ビンの幅 (rad)</param>
    /// <param name="count">ビンの数</param>
    /// <param name="useful">値が必要なビン (null なら全部)。必要なビンに触れない画素は飛ばす (ほかのビンの値は正しくなくなる)</param>
    public RingProfiler(double[] intensity, int width, bool[] valid, double start, double step, int count, bool[]? useful = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(count, 1);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(step);
        (this.intensity, this.width, this.start, this.step, this.count) = (intensity, width, start, step, count);

        var list = new List<(int, int, int)>();
        for (int row = 0; row < valid.Length / width; row++)
        {
            var span = valid.AsSpan(row * width, width);
            for (int x = 0; x < width;)
            {
                int begin = span[x..].IndexOf(true);
                if (begin < 0) break;
                begin += x;
                int length = span[begin..].IndexOf(false);
                x = length < 0 ? width : begin + length;
                list.Add((row, begin, x));
                PixelCount += x - begin;
            }
        }
        segments = [.. list];
        const int chunkCount = 64;
        var bounds = new List<int> { 0 };
        long pixels = 0;
        for (int i = 0; i < segments.Length; i++)
        {
            pixels += segments[i].End - segments[i].Begin;
            if (pixels * chunkCount >= (long)PixelCount * bounds.Count && i + 1 < segments.Length)
                bounds.Add(i + 1);
        }
        bounds.Add(segments.Length);
        chunks = [.. bounds];

        const int pad = 8;
        (sin, cos, half) = (new double[count + pad], new double[count + pad], new double[count + pad]);
        for (int k = 0; k < count + pad; k++)
        {
            // 最後のビンより先 (番兵) は、最後の境界をそのまま並べる (累積が増えないので何も足されない)
            double boundary = start + (Math.Min(k, count - 1) + 0.5) * step;
            (sin[k], cos[k]) = Math.SinCos(boundary);
            half[k] = boundary < Math.PI ? Math.Tan(boundary / 2) : double.MaxValue;
        }
        // tan(2θ/2) から、その角度を含みうる最初のビンを引く表 (1 区画はビンの半分以下)
        int size = Math.Clamp(count * 4, 16, 1 << 20);
        tableScale = size / Math.Max(1e-12, Math.Min(half[count - 1], 1e6));
        table = new int[size + 2];
        for (int b = 0, k = 0; b < table.Length; b++)
        {
            while (k < count && half[k] <= b / tableScale) k++;
            table[b] = Math.Max(0, k - 1);
        }
        nextUseful = new int[count + 1];
        nextUseful[count] = int.MaxValue;
        for (int k = count - 1; k >= 0; k--)
            nextUseful[k] = useful == null || useful[k] ? k : nextUseful[k + 1];
    }

    /// <summary>ビン k の中心の 2θ (rad)</summary>
    public double TwoTheta(int k) => start + k * step;

    /// <summary>ビンの数</summary>
    public int Count => count;

    /// <summary>幾何 ip で積分し、ビンごとの強度を返す (分母が 0 のビンは 0)</summary>
    /// <param name="parallel">true なら、この 1 回の積分を画素の区間で並列に計算する。候補を並列に評価するときは false</param>
    /// <param name="clipLower">true のとき、ビン 0 の下端より低角の部分を捨てる。false なら平面の 1D と同じくビン 0 に含める</param>
    public double[] Integrate(IntegralProperty ip, bool parallel = false, bool clipLower = false)
    {
        var g = new Geometry(ip, width);
        try
        {
            double[] p, w;
            if (!parallel)
                (p, w) = accumulate(g, 0, segments.Length, clipLower);
            else
            {
                var part = new (double[] P, double[] W)[chunks.Length - 1];
                Parallel.For(0, part.Length, c => part[c] = accumulate(g, chunks[c], chunks[c + 1], clipLower));
                (p, w) = (new double[count], new double[count]);
                foreach (var (P, W) in part)
                    for (int k = 0; k < count; k++)
                    {
                        p[k] += P[k];
                        w[k] += W[k];
                    }
            }
            var result = new double[count];
            for (int k = 0; k < count; k++)
            {
                var value = p[k] / w[k];
                result[k] = double.IsFinite(value) ? value : 0;
            }
            return result;
        }
        finally { g.Return(); }
    }

    /// <summary>
    /// 1 つの幾何での、画素 → 実空間の写像。平面も円筒も、画素 (i, j) の中心は「列 i だけで決まるベクトル + 行 j だけで決まるベクトル」、
    /// 画素の半分の辺は「列 i だけで決まるベクトル (横)」と「一定のベクトル (縦)」で書ける
    /// </summary>
    private sealed class Geometry
    {
        public readonly double[] X, Y, Z, Ux, Uy, Uz; // 列ごとの位置と、横の半辺
        public readonly double Vx, Vy, Vz; // 縦の半辺
        public readonly bool Cylinder;
        public readonly double FilmDistance, PixelArea, Spherical, NormalX, NormalY, NormalZ;
        private readonly double rowX, rowY, rowZ, baseX, baseY, baseZ, centerY; // 行 j の寄与 = (j − centerY) * row + base

        public Geometry(IntegralProperty ip, int width)
        {
            var (sinTau, cosTau) = Math.SinCos(ip.tau);
            var (sinPhi, cosPhi) = Math.SinCos(ip.phi);
            double tanKsi = Math.Tan(ip.ksi), n1 = cosPhi * sinPhi - cosPhi * cosTau * sinPhi, n2 = cosPhi * cosPhi + cosTau * sinPhi * sinPhi,
                n3 = cosPhi * cosPhi * cosTau + sinPhi * sinPhi, d1 = cosPhi * sinTau, d2 = -sinPhi * sinTau;
            int size = width + Vector<double>.Count;
            X = ArrayPool<double>.Shared.Rent(size); Y = ArrayPool<double>.Shared.Rent(size); Z = ArrayPool<double>.Shared.Rent(size);
            Ux = ArrayPool<double>.Shared.Rent(size); Uy = ArrayPool<double>.Shared.Rent(size); Uz = ArrayPool<double>.Shared.Rent(size);
            Cylinder = ip.Camera == IntegralProperty.CameraEnum.Gandolfi;
            (FilmDistance, PixelArea, centerY) = (ip.FilmDistance, ip.PixSizeX * ip.PixSizeY, ip.CenterY);
            double px = ip.PixSizeX, py = ip.PixSizeY;
            if (!Cylinder)
            {
                for (int i = 0; i < size; i++)
                {
                    var t = (i - ip.CenterX) * px;
                    (X[i], Y[i], Z[i], Ux[i], Uy[i], Uz[i]) = (n2 * t, n1 * t, d2 * t, n2 * px / 2, n1 * px / 2, d2 * px / 2);
                }
                (rowX, rowY, rowZ) = ((n1 + n2 * tanKsi) * py, (n3 + n1 * tanKsi) * py, (d1 + d2 * tanKsi) * py);
                baseZ = FilmDistance;
                Spherical = ip.SpericalRadiusInverse;
                (NormalX, NormalY, NormalZ) = (d2, d1, -cosTau);
            }
            else
            {
                double r = ip.GandolfiRadius;
                for (int i = 0; i < size; i++)
                {
                    var (s, c) = Math.SinCos((i - ip.CenterX) * px / r);
                    double h = r * s, w = r * (c - 1), a = sinTau * h + cosTau * w, dh = c * px / 2, dw = -s * px / 2, da = sinTau * dh + cosTau * dw;
                    (X[i], Y[i], Z[i]) = (cosTau * h - sinTau * w, -sinPhi * a, FilmDistance + cosPhi * a);
                    (Ux[i], Uy[i], Uz[i]) = (cosTau * dh - sinTau * dw, -sinPhi * da, cosPhi * da);
                }
                (rowX, rowY, rowZ) = (0, cosPhi * py, sinPhi * py);
            }
            (Vx, Vy, Vz) = (rowX / 2, rowY / 2, rowZ / 2);
        }

        public (double X, double Y, double Z) Row(int row) => ((row - centerY) * rowX + baseX, (row - centerY) * rowY + baseY, (row - centerY) * rowZ + baseZ);

        public void Return()
        {
            foreach (var a in new[] { X, Y, Z, Ux, Uy, Uz })
                ArrayPool<double>.Shared.Return(a);
        }
    }

    private (double[] P, double[] W) accumulate(Geometry g, int first, int last, bool clipLower)
    {
        double[] p = new double[sin.Length], w = new double[sin.Length];
        int lanes = Vector<double>.Count;
        Span<double> bufQ = stackalloc double[lanes], bufZ = stackalloc double[lanes], bufL = stackalloc double[lanes], bufM = stackalloc double[lanes], bufN = stackalloc double[lanes], bufA = stackalloc double[lanes];
        Span<double> bx = stackalloc double[lanes], by = stackalloc double[lanes], bz = stackalloc double[lanes];
        Vector<double> vx = new(g.Vx), vy = new(g.Vy), vz = new(g.Vz);
        var areaScale = new Vector<double>(2 * g.FilmDistance * g.FilmDistance / g.PixelArea); // 接平面 (距離 fd) での面積 / 画素の面積
        ref double rSin = ref MemoryMarshal.GetArrayDataReference(sin), rCos = ref MemoryMarshal.GetArrayDataReference(cos);
        ref double rP = ref MemoryMarshal.GetArrayDataReference(p), rW = ref MemoryMarshal.GetArrayDataReference(w);
        var (sinLower, cosLower) = Math.SinCos(start - step / 2);

        for (int s = first; s < last; s++)
        {
            var (row, begin, end) = segments[s];
            var (rx, ry, rz) = g.Row(row);
            Vector<double> vrx = new(rx), vry = new(ry), vrz = new(rz);
            int rowIndex = row * width;
            for (int i = begin; i < end; i += lanes)
            {
                int n = Math.Min(lanes, end - i);
                var x = new Vector<double>(g.X, i) + vrx;
                var y = new Vector<double>(g.Y, i) + vry;
                var z = new Vector<double>(g.Z, i) + vrz;
                if (g.Spherical != 0) // 球面補正 (Ring.ConvertCoordinateFromDetectorToRealSpace と同じ)
                {
                    x.CopyTo(bx); y.CopyTo(by); z.CopyTo(bz);
                    for (int e = 0; e < lanes; e++)
                    {
                        double dz = bz[e] - g.FilmDistance, distance = Math.Sqrt(bx[e] * bx[e] + by[e] * by[e] + dz * dz);
                        if (distance == 0) continue;
                        var (sa, ca) = Math.SinCos(distance * g.Spherical);
                        double parallel = sa / distance / g.Spherical, normal = (1 - ca) / g.Spherical;
                        (bx[e], by[e], bz[e]) = (bx[e] * parallel + g.NormalX * normal, by[e] * parallel + g.NormalY * normal, dz * parallel + g.FilmDistance + g.NormalZ * normal);
                    }
                    (x, y, z) = (new Vector<double>(bx), new Vector<double>(by), new Vector<double>(bz));
                }
                Vector<double> ux = new(g.Ux, i), uy = new(g.Uy, i), uz = new(g.Uz, i);
                Vector<double> ax = ux + vx, ay = uy + vy, az = uz + vz, cx = ux - vx, cy = uy - vy, cz = uz - vz; // 中心から頂点への 2 本のベクトル (残りの 2 頂点は点対称)
                Vector<double> q2 = x * x + y * y, l2 = q2 + z * z, q = Vector.SquareRoot(q2), l = Vector.SquareRoot(l2), zq = z / q;
                // 頂点 v = 中心 + s を、中心の散乱方向に垂直な面へ投影した座標 / fd。X (2θ 方向) = (s·e2θ) l / (l² + s·中心)、Y (χ 方向) = (s·eχ) l / (l² + s·中心)
                Vector<double> pa = l2 + ax * x + ay * y + az * z, pc = l2 + cx * x + cy * y + cz * z;
                Vector<double> ua = ((ax * x + ay * y) * zq - az * q) / pa, uc = ((cx * x + cy * y) * zq - cz * q) / pc;
                Vector<double> wa = (ay * x - ax * y) / q * l / pa, wc = (cy * x - cx * y) / q * l / pc;
                (g.Cylinder ? new Vector<double>(g.PixelArea) : Vector.Abs(ua * wc - uc * wa) * areaScale).CopyTo(bufA); // 分母の重み: 平面は投影した面積 (立体角)、円筒は検出器の面積
                Vector.Max(Vector.Abs(ua), Vector.Abs(uc)).CopyTo(bufM);
                Vector.Min(Vector.Abs(ua), Vector.Abs(uc)).CopyTo(bufN);
                q.CopyTo(bufQ); z.CopyTo(bufZ); l.CopyTo(bufL);

                for (int e = 0; e < n; e++)
                {
                    double qq = bufQ[e], zz = bufZ[e], m = bufM[e], half1 = bufN[e];
                    if (!(qq > 0) || !(m > 0)) continue;
                    // 画素の 2θ の下端・上端の tan(角/2)
                    double norm = bufL[e] * Math.Sqrt(1 + m * m), low = qq - m * zz, high = qq + m * zz;
                    int k = 0;
                    if (low > 0)
                    {
                        double u = low / (norm + zz + m * qq) * tableScale;
                        k = u >= table.Length - 1 ? table[^1] : table[(int)u];
                    }
                    int useful = nextUseful[k];
                    if (useful >= count) continue;
                    if (useful > k && zz - m * qq > -norm && half[useful - 1] >= high / (norm + zz - m * qq)) continue; // 必要なビンに触れない画素

                    double value = intensity[rowIndex + i + e], area = bufA[e], h = 1 / (m + half1), h2 = m > half1 ? 0.5 * h / (m - half1) : 0;
                    // 境界までの累積 F(t): |t| ≤ n では 0.5 + h t、その外では端からの距離の 2 次式
                    double previous = 0;
                    if (clipLower && k == 0)
                    {
                        double den = cosLower * zz + sinLower * qq, t = den > 0 ? (sinLower * zz - cosLower * qq) / den : sinLower * zz > cosLower * qq ? m : -m;
                        if (t >= m) continue;
                        t = Math.Max(t, -m);
                        previous = t < -half1 ? h2 * (t + m) * (t + m) : t <= half1 ? 0.5 + h * t : 1 - h2 * (m - t) * (m - t);
                    }
                    Vector256<double> vZ = Vector256.Create(zz), vQ = Vector256.Create(qq), vM = Vector256.Create(m), vN = Vector256.Create(half1), vH = Vector256.Create(h), vH2 = Vector256.Create(h2),
                        vI = Vector256.Create(value), vA = Vector256.Create(area), vHalf = Vector256.Create(0.5), sign = Vector256.Create(-0.0);
                    var last4 = Vector256.Create(previous);
                    for (; k < count; k += 4)
                    {
                        Vector256<double> sk = Vector256.LoadUnsafe(ref rSin, (nuint)k), ck = Vector256.LoadUnsafe(ref rCos, (nuint)k);
                        Vector256<double> den = ck * vZ + sk * vQ, num = sk * vZ - ck * vQ; // l cos(R2 − 2θ), l sin(R2 − 2θ)
                        var t = Vector256.ConditionalSelect(Vector256.GreaterThan(den, Vector256<double>.Zero), num / den, Vector256.ConditionalSelect(Vector256.GreaterThan(num, Vector256<double>.Zero), vM, -vM));
                        var c = Vector256.Min(Vector256.Max(t, -vM), vM);
                        var a = Vector256.AndNot(c, sign);
                        var rest = vM - a;
                        var f = vHalf + (Vector256.ConditionalSelect(Vector256.LessThanOrEqual(a, vN), vH * a, vHalf - vH2 * rest * rest) | (c & sign));
                        var shifted = Vector256.Shuffle(f, Vector256.Create(0L, 0, 1, 2)).WithElement(0, last4.GetElement(3));
                        var delta = Vector256.Max(f - shifted, Vector256<double>.Zero);
                        last4 = f;
                        (Vector256.LoadUnsafe(ref rP, (nuint)k) + vI * delta).StoreUnsafe(ref rP, (nuint)k);
                        (Vector256.LoadUnsafe(ref rW, (nuint)k) + vA * delta).StoreUnsafe(ref rW, (nuint)k);
                        if (c.GetElement(3) >= m) break;
                    }
                }
            }
        }
        return (p, w);
    }
}
