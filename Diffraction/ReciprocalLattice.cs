namespace Crystallography;

/// <summary>261231Cl 追加: 逆格子点を、必要な所だけ直接調べる (スポットの同定用)。<see cref="Crystal.SetVectorOfG(double, WaveSource, int, double, bool)"/> と違い、
/// 全部の反射の表を作らないので、大きな単位胞でも速く、指数の範囲に上限が無い。長さの単位は nm⁻¹。作った後は読むだけなので、複数のスレッドから使ってよい</summary>
public sealed class ReciprocalLattice
{
    /// <summary>逆格子点の指数と、結晶に固定した座標での位置・長さ</summary>
    public readonly record struct Point(int H, int K, int L, double X, double Y, double Z, double Length);

    private readonly Symmetry symmetry;
    private readonly bool removeForbidden;
    private readonly double aX, aY, aZ, bX, bY, bZ, cX, cY, cZ; // 逆格子の軸
    private readonly double m11, m22, m33, m12, m13, m23; // 逆格子の軸の内積
    private readonly double uX, uY, uZ, vX, vY, vZ, wX, wY, wZ; // 実格子の軸 (逆格子の位置 G との内積が指数になる)
    private readonly double a, b, c, volume;

    /// <param name="removeForbidden">true なら消滅則で消える反射をすべて、false なら複合格子によるもの (多重回折でも現れない) だけを除く</param>
    public ReciprocalLattice(Crystal crystal, bool removeForbidden)
    {
        if (crystal.A_Star == null) crystal.SetAxis();
        (symmetry, this.removeForbidden) = (crystal.Symmetry, removeForbidden);
        (aX, aY, aZ) = (crystal.A_Star!.X, crystal.A_Star.Y, crystal.A_Star.Z);
        (bX, bY, bZ) = (crystal.B_Star!.X, crystal.B_Star.Y, crystal.B_Star.Z);
        (cX, cY, cZ) = (crystal.C_Star!.X, crystal.C_Star.Y, crystal.C_Star.Z);
        (m11, m22, m33) = (aX * aX + aY * aY + aZ * aZ, bX * bX + bY * bY + bZ * bZ, cX * cX + cY * cY + cZ * cZ);
        (m12, m13, m23) = (aX * bX + aY * bY + aZ * bZ, aX * cX + aY * cY + aZ * cZ, bX * cX + bY * cY + bZ * cZ);
        double determinant = aX * (bY * cZ - bZ * cY) + aY * (bZ * cX - bX * cZ) + aZ * (bX * cY - bY * cX);
        (uX, uY, uZ) = ((bY * cZ - bZ * cY) / determinant, (bZ * cX - bX * cZ) / determinant, (bX * cY - bY * cX) / determinant);
        (vX, vY, vZ) = ((cY * aZ - cZ * aY) / determinant, (cZ * aX - cX * aZ) / determinant, (cX * aY - cY * aX) / determinant);
        (wX, wY, wZ) = ((aY * bZ - aZ * bY) / determinant, (aZ * bX - aX * bZ) / determinant, (aX * bY - aY * bX) / determinant);
        (a, b, c) = (Math.Sqrt(uX * uX + uY * uY + uZ * uZ), Math.Sqrt(vX * vX + vY * vY + vZ * vZ), Math.Sqrt(wX * wX + wY * wY + wZ * wZ));
        volume = 1 / Math.Abs(determinant);
    }

    /// <summary>反射 (h k l) が現れうるか</summary>
    public bool IsAllowed(int h, int k, int l)
        => (h != 0 || k != 0 || l != 0) && (symmetry.GetFirstExtinctionRule(h, k, l) is not { } rule || !removeForbidden && rule is not ("I" or "F" or "A" or "B" or "C" or "R"));

    private Point At(int h, int k, int l)
    {
        double x = h * aX + k * bX + l * cX, y = h * aY + k * bY + l * cY, z = h * aZ + k * bZ + l * cZ;
        return new(h, k, l, x, y, z, Math.Sqrt(x * x + y * y + z * z));
    }

    /// <summary>長さがどれかの範囲 (両端を含まない) に入る反射を、短いほうから返す</summary>
    /// <param name="maxCount">反射の数の目安。これを超えそうなら、長いほうの反射を除き、<paramref name="limited"/> を true にする</param>
    public Point[] InShells(IEnumerable<(double Min, double Max)> ranges, int maxCount, out bool limited)
    {
        limited = false;
        var shells = new List<(double Min, double Max)>(); // 重なる範囲はまとめる
        foreach (var (min, max) in ranges.Where(r => r.Min >= 0 && r.Max > r.Min && double.IsFinite(r.Max)).OrderBy(r => r.Min))
            if (shells.Count > 0 && min < shells[^1].Max)
                shells[^1] = (shells[^1].Min, Math.Max(shells[^1].Max, max));
            else
                shells.Add((min, max));

        double rest = maxCount / (4 * Math.PI / 3 * volume); // 残りの数を、長さの 3 乗の差に直したもの
        for (int i = 0; i < shells.Count; i++)
        {
            var (min, max) = shells[i];
            double size = max * max * max - min * min * min;
            if (size > rest)
            {
                limited = true;
                shells[i] = (min, Math.Cbrt(min * min * min + rest));
                shells.RemoveRange(i + 1, shells.Count - i - 1);
            }
            rest -= size;
        }

        var points = new List<Point>();
        foreach (var (min, max) in shells)
        {
            int hMax = (int)Math.Ceiling(max * a), kMax = (int)Math.Ceiling(max * b);
            for (int h = -hMax; h <= hMax; h++)
                for (int k = -kMax; k <= kMax; k++)
                {
                    // |G|² = m33 l² + 2 q l + r。外側の球の中で、内側の球の外にある l だけを調べる (範囲は丸めに備えて広げ、長さで確かめる)
                    double q = m13 * h + m23 * k, r = m11 * h * h + 2 * m12 * h * k + m22 * k * k, center = -q / m33;
                    double outer = center * center - (r - max * max) / m33, inner = center * center - (r - min * min) / m33;
                    if (outer < -1E-9) continue;
                    outer = Math.Sqrt(Math.Max(0, outer));
                    inner = inner > 0 ? Math.Sqrt(inner) : -1;
                    int l1 = (int)Math.Floor(center - outer), l2 = (int)Math.Ceiling(center + outer);
                    int skip1 = inner < 0 ? int.MaxValue : (int)Math.Ceiling(center - inner) + 1, skip2 = inner < 0 ? int.MinValue : (int)Math.Floor(center + inner) - 1;
                    for (int l = l1; l <= l2; l++)
                    {
                        if (l >= skip1 && l < skip2) l = skip2;
                        var p = At(h, k, l);
                        if (p.Length > min && p.Length < max && IsAllowed(h, k, l)) points.Add(p);
                    }
                }
        }
        Point[] sorted = [.. points];
        Array.Sort(sorted, (p, q) =>
        {
            int c = p.Length.CompareTo(q.Length);
            return c != 0 ? c : (p.H, p.K, p.L).CompareTo((q.H, q.K, q.L));
        });
        return sorted;
    }

    /// <summary>原点を通る球面 (中心 center、エワルド球) から width 以内にあり、長さが maxLength 未満の反射を返す</summary>
    /// <param name="maxCount">反射の数の目安。これを超えそうなら、球面から遠いほうの反射を除く (width を狭める)</param>
    public List<Point> NearSphere(double centerX, double centerY, double centerZ, double width, double maxLength, int maxCount)
    {
        double radius = Math.Sqrt(centerX * centerX + centerY * centerY + centerZ * centerZ);
        width = Math.Min(width, maxCount / (2 * Math.PI * maxLength * maxLength * volume)); // 球面のうち原点から g までの部分の面積は πg²
        var points = new List<Point>();
        int hMax = (int)Math.Ceiling(maxLength * a), kMax = (int)Math.Ceiling(maxLength * b);
        double cc = centerX * cX + centerY * cY + centerZ * cZ;
        for (int h = -hMax; h <= hMax; h++)
            for (int k = -kMax; k <= kMax; k++)
            {
                double q = m13 * h + m23 * k, r = m11 * h * h + 2 * m12 * h * k + m22 * k * k, center = -q / m33;
                double range = center * center - (r - maxLength * maxLength) / m33;
                if (range < -1E-9) continue;
                range = Math.Sqrt(Math.Max(0, range));
                // |G - C|² = m33 l² + 2 (q - cc) l + r - 2 C·(h a* + k b*) + R²。半径 R + width の球の中で、R - width の球の外にある l
                double p = q - cc, s = r - 2 * (h * (centerX * aX + centerY * aY + centerZ * aZ) + k * (centerX * bX + centerY * bY + centerZ * bZ)), middle = -p / m33;
                double outer = middle * middle - (s - width * (2 * radius + width)) / m33, inner = middle * middle - (s + width * (2 * radius - width)) / m33;
                if (outer < -1E-9) continue;
                outer = Math.Sqrt(Math.Max(0, outer));
                inner = inner > 0 && width < radius ? Math.Sqrt(inner) : -1;
                int l1 = (int)Math.Floor(Math.Max(center - range, middle - outer)), l2 = (int)Math.Ceiling(Math.Min(center + range, middle + outer));
                int skip1 = inner < 0 ? int.MaxValue : (int)Math.Ceiling(middle - inner) + 1, skip2 = inner < 0 ? int.MinValue : (int)Math.Floor(middle + inner) - 1;
                for (int l = l1; l <= l2; l++)
                {
                    if (l >= skip1 && l < skip2) l = skip2;
                    if (l > l2) break;
                    var g = At(h, k, l);
                    double dx = g.X - centerX, dy = g.Y - centerY, dz = g.Z - centerZ;
                    if (g.Length < maxLength && Math.Abs(Math.Sqrt(dx * dx + dy * dy + dz * dz) - radius) <= width && IsAllowed(h, k, l)) points.Add(g);
                }
            }
        return points;
    }

    /// <summary>位置 (x, y, z) に最も近い反射を探す。長さが範囲 (両端を含まない) に入り、位置とのなす角が許容より小さく、excluded に無いものだけを数える</summary>
    /// <param name="cosTolerance">許容する角度 (90° 未満) の余弦</param>
    public bool TryFindNearest(double x, double y, double z, double minLength, double maxLength, double cosTolerance, HashSet<(int H, int K, int L)>? excluded, out Point nearest, out double distance2)
    {
        nearest = default;
        distance2 = double.PositiveInfinity;
        double length2 = x * x + y * y + z * z, length = Math.Sqrt(length2);
        // 条件に合う反射までの距離の最大値。長さについて下に凸なので、両端で比べればよい
        double reach = Math.Sqrt(Math.Max(0, length2 + Math.Max(minLength * (minLength - 2 * length * cosTolerance), maxLength * (maxLength - 2 * length * cosTolerance)))) * (1 + 1E-9);
        if (!double.IsFinite(reach)) return false;
        double h0 = x * uX + y * uY + z * uZ, k0 = x * vX + y * vY + z * vZ, l0 = x * wX + y * wY + z * wZ;
        // 近い所から範囲を広げ、見つかった反射がその範囲の中なら終わる
        for (double r = Math.Min(reach, 0.7 / Math.Cbrt(volume)); ; r = Math.Min(reach, r * 2))
        {
            int h2 = (int)Math.Floor(h0 + r * a), k1 = (int)Math.Ceiling(k0 - r * b), k2 = (int)Math.Floor(k0 + r * b), l1 = (int)Math.Ceiling(l0 - r * c), l2 = (int)Math.Floor(l0 + r * c);
            for (int h = (int)Math.Ceiling(h0 - r * a); h <= h2; h++)
                for (int k = k1; k <= k2; k++)
                    for (int l = l1; l <= l2; l++)
                    {
                        double gx = h * aX + k * bX + l * cX, gy = h * aY + k * bY + l * cY, gz = h * aZ + k * bZ + l * cZ;
                        double dx = gx - x, dy = gy - y, dz = gz - z, d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 >= distance2) continue;
                        double g = Math.Sqrt(gx * gx + gy * gy + gz * gz);
                        if (g > minLength && g < maxLength && gx * x + gy * y + gz * z > cosTolerance * g * length && excluded?.Contains((h, k, l)) != true && IsAllowed(h, k, l))
                            (nearest, distance2) = (new(h, k, l, gx, gy, gz, g), d2);
                    }
            if (distance2 <= r * r || r >= reach) return distance2 < double.PositiveInfinity;
        }
    }
}
