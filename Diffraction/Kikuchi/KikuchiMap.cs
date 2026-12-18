using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;

namespace Crystallography;

/// <summary>261218Cl 追加: 菊池図 (TEM の平らなスクリーンへの心射投影) の幾何。MCP の kikuchi_map が使う (描画は含まない。マクロへの公開は後で)。
/// 設計の査読: .project-guidance/reports/codex2_261218_mcp_stereo_traj/a4.md。
/// <para>座標: 回転 (結晶の直交座標系 → 画面。<see cref="CrystalOrientation.FromZoneAxis"/> と同じ) の後で、右 x・上 y・見る人の方 z。電子は −z へ進む。
/// スクリーンの点 (X, Y) (カメラ長 = 1) へ進む電子の向きは d̂ = (X, Y, −1)/√(1 + X² + Y²)。逆に向き d (d_z &lt; 0) は X = d_x/(−d_z)、Y = d_y/(−d_z)。
/// 晶帯軸 [uvw] (見る人の側 r_z &gt; 0 の向き) は、電子がその反対の向きに進む点 X = −r_x/r_z、Y = −r_y/r_z (SAED の図と同じ向き)。</para>
/// <para>面 (hkl) の単位法線 n (回転後) について、面の跡は n·d̂ = 0、菊池帯の両縁は n·d̂ = ±sin θ_B (sin θ_B = λ|g|/2、λ は nm、|g| は 1/nm で 2π なし)。
/// 「帯」は g と −g の組 (1 本)、「族」は Laue 群で等価な帯の集まり (選ぶ単位)、「面の跡」は指数を約した面 ((200) と (400) は同じ跡、幅は違う)。</para></summary>
public static class KikuchiMap
{
    /// <summary>帯を選ぶ重み。Kinematical: 運動学の |F|² の大きい族から (濃淡も |F|²)。Geometry: 格子と空間群の消滅則だけで、|g| の小さい族から (原子の位置を使わない)</summary>
    public enum Weighting { Kinematical, Geometry }

    /// <summary>計算の条件。FieldDeg = 図の半幅 (中心から辺の中央までの角度)、GMaxNmInv = 候補の |g| の上限、MaxFamilies = 選ぶ族の数 (0 = 範囲内の全部)、
    /// MaxBands = 返す帯の上限 (族の途中では切らない)、ZoneIndexMax = 自動で探す晶帯軸の指数の上限、MaxZones = 返す晶帯軸の上限、
    /// CenterZone = 中心の晶帯軸 (分かっていれば。共通の面を求める)、RequestedZones = 必ず返す晶帯軸、MaxStep = 線の点の間隔の上限 (tan の単位。null なら半幅の 1/200)、
    /// MaxEnumeration = 列挙する指数の箱の上限、MaxStructureFactorWork = 運動学で構造因子を求める族の数 × 単位胞の原子の数の上限 (codex2 a5 §1-2。その場で返す道具が止まらないように)</summary>
    public sealed record Options(double WavelengthNm, double FieldDeg = 10, double GMaxNmInv = 10, int MaxFamilies = 12, Weighting Weight = Weighting.Kinematical,
        int MaxBands = 200, int ZoneIndexMax = 6, int MaxZones = 24, (int U, int V, int W)? CenterZone = null, IReadOnlyList<(int U, int V, int W)>? RequestedZones = null,
        double? MaxStep = null, long MaxEnumeration = 4_000_000, long MaxStructureFactorWork = 50_000_000);

    /// <summary>帯 1 本。Index は g と −g のうち最初の 0 でない指数が正の方。Family は族の代表 (辞書式で最大)。Normal は回転後の単位法線 (Index の向き)。
    /// TraceDistanceDeg = 中心 (電子の向き) と面のなす角 = arcsin|n_z|。VisibleEdges = 図に入る縁の数 (0〜2)。F2・RelativeF2 は運動学のときだけ。
    /// PlusEdge・MinusEdge・Trace は図の中の線 (n·d̂ = +sin θ_B・−sin θ_B・0) の折れ線 (X, Y) の組</summary>
    public sealed record Band((int H, int K, int L) Index, (int H, int K, int L) Family, double DNm, double GNmInv, double BraggRad, Vector3DBase Normal,
        double TraceDistanceDeg, bool TraceInFrame, int VisibleEdges, double? F2, double? RelativeF2,
        IReadOnlyList<(double X, double Y)[]> PlusEdge, IReadOnlyList<(double X, double Y)[]> MinusEdge, IReadOnlyList<(double X, double Y)[]> Trace)
    {
        /// <summary>面の跡の指数 (約して最初の 0 でない指数を正に)。(200) と (400) は同じ</summary>
        public (int H, int K, int L) TraceIndex => Canonical(Reduce(Index));
    }

    /// <summary>晶帯軸。Index は見る人の側を向く符号。InFrame = 図の中か。Traces = この軸を通る選んだ帯の面の跡 (重複なし)、Bands = その帯の指数。
    /// CommonPlane = 中心の晶帯軸と両方を含む面 (中心が分かっていて、この軸が中心でないとき)、CommonBands = その面の跡を持つ選んだ帯。
    /// Kind: "center"・"requested"・"intersection" (面の跡が 2 本以上)・"along_center_trace" (中心と共通の跡 1 本だけ)。
    /// Requested = 利用者が指定した指数そのもの (指定でなければ null。中心と同じ軸を指定したときは中心の項に付く)。AntipodeUsed = 指定の向きが見る人の反対側なので、
    /// 反対の向き (Index = −Requested を約したもの) の点を描いた (極性のある結晶では向きが意味を持つ。codex2 a5 §1-2)。
    /// 画面と平行な軸を指定したときは X・Y が NaN・InFrame false・AngleFromCenterDeg 90 (黙って落とさない)</summary>
    public sealed record Zone((int U, int V, int W) Index, double X, double Y, double AngleFromCenterDeg, double? AzimuthDeg, bool InFrame,
        (int H, int K, int L)[] Traces, (int H, int K, int L)[] Bands, (int H, int K, int L)? CommonPlane, (int H, int K, int L)[] CommonBands, string Kind,
        (int U, int V, int W)? Requested = null, bool AntipodeUsed = false);

    /// <summary>結果。Tan = tan(FieldDeg) (図の半幅、X・Y の単位)。CandidateFamilies = 図に現れる族の数 (運動学では |F|² が 0 の族を除く)。
    /// BandsTruncated: MaxBands で族を落とした。ZonesTruncated: MaxZones で晶帯軸を落とした</summary>
    public sealed record Result(double Tan, Band[] Bands, Zone[] Zones, int CandidateFamilies, int SelectedFamilies, bool BandsTruncated, bool ZonesTruncated, double? MaxF2);

    /// <summary>菊池図を計算する。結晶の状態 (VectorOfG など) は書き換えない (軸が無ければ作る)。候補の数が MaxEnumeration を超えるときは <see cref="ArgumentException"/></summary>
    public static Result Compute(Crystal crystal, Matrix3D rotation, Options o, CancellationToken ct = default)
    {
        if (!(o.WavelengthNm > 0) || !(o.FieldDeg > 0 && o.FieldDeg < 89) || !(o.GMaxNmInv > 0)) throw new ArgumentException("Invalid wavelength, field or g_max.");
        if (crystal.A_Star == null) crystal.SetAxis();
        double T = Math.Tan(o.FieldDeg * Math.PI / 180), step = o.MaxStep ?? T / 200;

        // 1. 候補の反射 (|g| ≤ g_max、消滅則で許され、Bragg の条件を満たせるもの)。g と −g は 1 本の帯
        // 箱の大きさは double で見積もってから整数にする (格子定数が非常に大きいときの整数のあふれを防ぐ。codex2 a5 §1-2)
        double hd = Math.Ceiling(o.GMaxNmInv * crystal.A_Axis!.Length), kd = Math.Ceiling(o.GMaxNmInv * crystal.B_Axis!.Length), ld = Math.Ceiling(o.GMaxNmInv * crystal.C_Axis!.Length);
        double boxCount = (2 * hd + 1) * (2 * kd + 1) * (2 * ld + 1);
        if (!(boxCount <= o.MaxEnumeration))
            throw new ArgumentException($"Too many reflections to enumerate ({boxCount:G3}); lower g_max.");
        int hm = (int)hd, km = (int)kd, lm = (int)ld;
        var bands = new List<(int H, int K, int L)>();
        for (int h = -hm; h <= hm; h++)
        {
            ct.ThrowIfCancellationRequested();
            for (int k = -km; k <= km; k++)
                for (int l = -lm; l <= lm; l++)
                {
                    if (Canonical((h, k, l)) != (h, k, l) || (h, k, l) == (0, 0, 0)) continue; // 0 と −g の側を飛ばす
                    var len = CrystalGeometry.G(crystal, (h, k, l)).Length;
                    if (len > o.GMaxNmInv || o.WavelengthNm * len / 2 >= 1) continue;
                    if (CrystalGeometry.ExtinctionRule(crystal, (h, k, l)) != null) continue;
                    bands.Add((h, k, l));
                }
        }

        // 2. 族 (Laue 群で等価な帯) と図に現れるか (縁か跡が図に入る)
        var familyOf = new Dictionary<(int, int, int), (int, int, int)>();
        foreach (var b in bands)
        {
            ct.ThrowIfCancellationRequested();
            if (familyOf.ContainsKey(b)) continue;
            var eq = CrystalGeometry.EquivalentPlanes(crystal, b).Select(Canonical).Distinct().ToList();
            var rep = eq.Max(); // 指数の組の辞書式で最大 (以前は 1 つの数に詰めて比べていたが、成分が ±1000 を超えると別の面になった。codex2 a5 §1-2)
            foreach (var e in eq) familyOf[e] = rep;
            familyOf[b] = rep;
        }
        var geo = new List<((int H, int K, int L) Index, (int, int, int) Family, double G, double SinT, Vector3DBase N, bool Trace, int Edges)>();
        foreach (var b in bands)
        {
            ct.ThrowIfCancellationRequested();
            var g = CrystalGeometry.G(crystal, b);
            var n = Vector3DBase.Normarize(rotation * g);
            var s = o.WavelengthNm * g.Length / 2;
            bool trace = Intervals(n, 0, T).Count > 0;
            int edges = (Intervals(n, s, T).Count > 0 ? 1 : 0) + (Intervals(n, -s, T).Count > 0 ? 1 : 0);
            if (trace || edges > 0) geo.Add((b, familyOf[b], g.Length, s, n, trace, edges));
        }

        // 3. 族の重みと順序
        var families = geo.GroupBy(x => x.Family).Select(gr => (Family: gr.Key, G: gr.Min(x => x.G), Members: gr.ToList())).ToList();
        Dictionary<(int, int, int), double>? f2 = null;
        double? maxF2 = null;
        if (o.Weight == Weighting.Kinematical)
        {
            long atoms = crystal.Atoms.Sum(a => (long)a.Atom.Length);
            if ((double)families.Count * Math.Max(1, atoms) > o.MaxStructureFactorWork)
                throw new ArgumentException($"Too many band families ({families.Count}) × atoms in the unit cell ({atoms}) for the kinematical weighting; lower g_max or field, or use the geometry weighting.");
            f2 = [];
            foreach (var f in families)
            {
                ct.ThrowIfCancellationRequested();
                var F = CrystalGeometry.StructureFactor(crystal, f.Family, WaveSource.Electron);
                f2[f.Family] = F.Real * F.Real + F.Imaginary * F.Imaginary;
            }
            maxF2 = f2.Count > 0 ? f2.Values.Max() : 0;
            var floor = maxF2.Value * 1e-12;
            families = [.. families.Where(f => f2[f.Family] > floor).OrderByDescending(f => f2[f.Family]).ThenBy(f => f.G).ThenByDescending(f => f.Family)];
        }
        else
            families = [.. families.OrderBy(f => f.G).ThenByDescending(f => f.Family)];

        // 4. 選ぶ (族の途中では切らない)
        var chosen = new List<(int, int, int)>();
        int count = 0;
        bool truncated = false;
        foreach (var f in o.MaxFamilies > 0 ? families.Take(o.MaxFamilies) : families)
        {
            if (count + f.Members.Count > o.MaxBands) { truncated = true; break; } // 最初の族も上限を守る (codex2 a5 §1-2)
            chosen.Add(f.Family); count += f.Members.Count;
        }
        var chosenSet = chosen.ToHashSet();
        var outBands = new List<Band>();
        foreach (var x in geo.Where(x => chosenSet.Contains(x.Family)).OrderBy(x => chosen.IndexOf(x.Family)).ThenBy(x => x.G).ThenByDescending(x => x.Index))
        {
            ct.ThrowIfCancellationRequested();
            double? v = f2?[x.Family];
            outBands.Add(new Band(x.Index, x.Family, 1 / x.G, x.G, Math.Asin(x.SinT), x.N, Math.Asin(Math.Min(1, Math.Abs(x.N.Z))) * 180 / Math.PI, x.Trace, x.Edges,
                v, v is { } vv && maxF2 > 0 ? vv / maxF2 : null,
                Sample(x.N, x.SinT, T, step), Sample(x.N, -x.SinT, T, step), Sample(x.N, 0, T, step)));
        }

        // 5. 晶帯軸
        var zones = Zones(crystal, rotation, o, T, outBands, ct, out var zonesTruncated);
        return new Result(T, [.. outBands], zones, families.Count, chosen.Count, truncated, zonesTruncated, maxF2);
    }

    /// <summary>晶帯軸 (見る人の側を向く符号) の投影の点。r_z ≤ 10⁻¹²|r| (画面と平行か反対側) なら null</summary>
    public static (double X, double Y)? ProjectZone(Vector3DBase rotated) => rotated.Z > 1e-12 * rotated.Length ? (-rotated.X / rotated.Z, -rotated.Y / rotated.Z) : null;

    static Zone[] Zones(Crystal c, Matrix3D rot, Options o, double T, List<Band> bands, CancellationToken ct, out bool truncated)
    {
        var traces = bands.Select(b => (b.Index, b.TraceIndex)).ToList();
        var center = o.CenterZone is { } cz ? Reduce(cz) : ((int, int, int)?)null;
        var list = new Dictionary<(int, int, int), Zone>();
        // asked: 利用者が指定した指数 (指定でなければ null)。指定は画面と平行でも位置なしで返す
        Zone? make((int U, int V, int W) z, string kind, (int, int, int)? asked = null)
        {
            var r = rot * CrystalGeometry.R(c, z);
            bool flip = r.Z < 0;
            if (flip) { r = -r; z = (-z.U, -z.V, -z.W); }
            double X = double.NaN, Y = double.NaN, rho = 90;
            double? az = null;
            bool inFrame = false;
            if (ProjectZone(r) is { } xy)
            {
                (X, Y) = xy;
                rho = Math.Atan(Math.Sqrt(X * X + Y * Y)) * 180 / Math.PI;
                az = X * X + Y * Y > 1e-24 ? Math.Atan2(Y, X) * 180 / Math.PI : null;
                inFrame = Math.Abs(X) <= T * (1 + 1e-12) && Math.Abs(Y) <= T * (1 + 1e-12);
            }
            else if (asked == null) return null; // 画面と平行の向きは図に来ない (自動の探索では落とす)
            else if (flip) { flip = false; z = (-z.U, -z.V, -z.W); } // 平行なら向きの区別は無い (指定の向きのまま)
            var through = traces.Where(t => t.Index.H * z.U + t.Index.K * z.V + t.Index.L * z.W == 0).ToList();
            var tr = through.Select(t => t.TraceIndex).Distinct().ToArray();
            (int, int, int)? common = null;
            (int H, int K, int L)[] commonBands = [];
            if (center is { } cc && Reduce(z) != cc && Reduce((-z.U, -z.V, -z.W)) != cc)
            {
                var p = CrystalGeometry.Cross(cc, z);
                if (p != (0, 0, 0)) { common = Canonical(p); commonBands = [.. traces.Where(t => t.TraceIndex == common).Select(t => t.Index)]; }
            }
            return new Zone(z, X, Y, rho, az, inFrame, tr, [.. through.Select(t => t.Index)], common, commonBands, kind, asked, asked != null && flip);
        }
        if (center is { } c0 && make(c0, "center") is { } zc) list[Canonical(zc.Index)] = zc;
        foreach (var asked in o.RequestedZones ?? [])
        {
            if (asked == (0, 0, 0)) continue;
            var key = Canonical(Reduce(asked));
            if (list.TryGetValue(key, out var have))
            {
                // 中心 (または前の指定) と同じ軸: 指定を受けたことが分かるように、その項に指定の指数を付ける
                if (have.Requested == null && make(Reduce(asked), have.Kind, asked) is { } again) list[key] = again;
                continue;
            }
            if (make(Reduce(asked), "requested", asked) is { } zr) list[key] = zr;
        }

        var auto = new List<Zone>();
        int m = o.ZoneIndexMax;
        for (int u = -m; u <= m; u++)
        {
            ct.ThrowIfCancellationRequested();
            for (int v = -m; v <= m; v++)
                for (int w = -m; w <= m; w++)
                {
                    if ((u, v, w) == (0, 0, 0) || Reduce((u, v, w)) != (u, v, w) || Canonical((u, v, w)) != (u, v, w)) continue;
                    if (list.ContainsKey((u, v, w))) continue;
                    if (make((u, v, w), "intersection") is not { InFrame: true } z) continue;
                    if (z.Traces.Length >= 2) auto.Add(z);
                    else if (z.Traces.Length == 1 && z.CommonPlane is { } cp && z.Traces[0] == cp) auto.Add(z with { Kind = "along_center_trace" });
                }
        }
        var ranked = auto.OrderBy(z => z.Traces.Length >= 3 ? 0 : z.Traces.Length == 2 ? 1 : 2).ThenBy(z => z.AngleFromCenterDeg)
            .ThenBy(z => Math.Abs(z.Index.U) + Math.Abs(z.Index.V) + Math.Abs(z.Index.W)).ThenByDescending(z => z.Index).ToList();
        var room = Math.Max(0, o.MaxZones - list.Count);
        truncated = ranked.Count > room;
        return [.. list.Values, .. ranked.Take(room)];
    }

    #region 小円の切り取りと標本化
    /// <summary>小円 n·d = s (|d| = 1) のうち、画面に進む (d_z &lt; 0) かつ |X|, |Y| ≤ T の弧の、方位角の区間 (φ₀, φ₁) の一覧。
    /// d(φ) = s n + c (cos φ u + sin φ v)。各条件 a·d ≤ 0 は A cos φ + B sin φ + C の形なので、根で区切り、区間の中点で判定する。全周が入るときは (0, 2π) を 1 つ</summary>
    internal static List<(double A, double B)> Intervals(Vector3DBase n, double s, double T)
    {
        var (u, v) = Basis(n);
        var c = Math.Sqrt(Math.Max(0, 1 - s * s));
        Vector3DBase[] cons = [new(0, 0, 1), new(1, 0, T), new(-1, 0, T), new(0, 1, T), new(0, -1, T)]; // d_z < 0、d_x ≤ −T d_z など
        var roots = new List<double>();
        foreach (var a in cons)
        {
            double A = c * (a * u), B = c * (a * v), C = s * (a * n), R = Math.Sqrt(A * A + B * B);
            if (R < 1e-300 || R < Math.Abs(C)) continue;
            double p0 = Math.Atan2(B, A), dp = Math.Acos(Math.Clamp(-C / R, -1, 1));
            roots.Add(Wrap(p0 + dp)); roots.Add(Wrap(p0 - dp));
        }
        roots.Sort();
        bool inside(double phi)
        {
            var d = Point(n, u, v, s, c, phi);
            return d.Z < 0 && Math.Abs(d.X) <= -T * d.Z && Math.Abs(d.Y) <= -T * d.Z;
        }
        var res = new List<(double, double)>();
        if (roots.Count == 0) { if (inside(0)) res.Add((0, 2 * Math.PI)); return res; }
        for (int i = 0; i < roots.Count; i++)
        {
            double a = roots[i], b = i + 1 < roots.Count ? roots[i + 1] : roots[0] + 2 * Math.PI;
            if (b - a < 1e-12) continue;
            if (inside((a + b) / 2)) res.Add((a, b));
        }
        // 隣り合う区間 (重なった根で分かれただけ) をつなぐ
        var merged = new List<(double A, double B)>();
        foreach (var r in res)
            if (merged.Count > 0 && Math.Abs(merged[^1].B - r.Item1) < 1e-12) merged[^1] = (merged[^1].A, r.Item2); else merged.Add(r);
        return merged;
    }

    /// <summary>図の中の弧を折れ線に (点の間隔が step 以下になるまで等分)</summary>
    internal static List<(double X, double Y)[]> Sample(Vector3DBase n, double s, double T, double step)
    {
        var (u, v) = Basis(n);
        var c = Math.Sqrt(Math.Max(0, 1 - s * s));
        var lines = new List<(double, double)[]>();
        foreach (var (a, b) in Intervals(n, s, T))
        {
            (double, double) P(double phi) { var d = Point(n, u, v, s, c, phi); return (d.X / -d.Z, d.Y / -d.Z); }
            // 粗く測った長さから分割数を決める
            double len = 0; var prev = P(a);
            for (int i = 1; i <= 64; i++) { var q = P(a + (b - a) * i / 64); len += Math.Sqrt(Sq(q.Item1 - prev.Item1) + Sq(q.Item2 - prev.Item2)); prev = q; }
            int count = Math.Clamp((int)Math.Ceiling(len / step), 8, 4000);
            var pts = new (double, double)[count + 1];
            for (int i = 0; i <= count; i++) pts[i] = P(a + (b - a) * i / count);
            lines.Add(pts);
        }
        return lines;
    }

    static (Vector3DBase U, Vector3DBase V) Basis(Vector3DBase n)
    {
        var t = Math.Abs(n.Z) < 0.9 ? new Vector3DBase(0, 0, 1) : new Vector3DBase(1, 0, 0);
        var u = Vector3DBase.Normarize(n.Cross(t));
        return (u, n.Cross(u));
    }

    static Vector3DBase Point(Vector3DBase n, Vector3DBase u, Vector3DBase v, double s, double c, double phi)
    {
        var (sin, cos) = Math.SinCos(phi);
        return s * n + c * (cos * u + sin * v);
    }

    static double Wrap(double x) { x %= 2 * Math.PI; return x < 0 ? x + 2 * Math.PI : x; }
    static double Sq(double x) => x * x;
    #endregion

    #region 指数
    /// <summary>最大公約数で約す (符号は保つ)</summary>
    public static (int, int, int) Reduce((int X, int Y, int Z) p) => CrystalOrientation.Reduce(p.X, p.Y, p.Z);

    /// <summary>g と −g のうち、最初の 0 でない指数が正の方</summary>
    public static (int, int, int) Canonical((int X, int Y, int Z) p) =>
        p.X > 0 || (p.X == 0 && (p.Y > 0 || (p.Y == 0 && p.Z > 0))) ? p : (-p.X, -p.Y, -p.Z);
    #endregion
}
