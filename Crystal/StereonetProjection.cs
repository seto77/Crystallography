using System;
using System.Collections.Generic;
using System.Linq;

namespace Crystallography;

/// <summary>261218Cl 追加: 結晶のステレオ投影の計算 (描画は含まない)。MCP の stereonet と マクロ (Dir.StereonetPosition) で共有する。
/// 座標系: 右 (x)・上 (y)・中心 (z、見る人の方へ) の右手系。面は逆格子ベクトル g = h a* + k b* + l c* の向き (極)、方向は r = u a + v b + w c の向き。
/// 投影: Wulff (等角) は (x, y)/(1 + z)、Schmidt (等積) は (x, y)/√(1 + z) (<see cref="Stereonet"/> と同じ式)。
/// 下半球の点は、画面 (FormStereonet) と同じく z の符号だけを反転して上半球の側に重ねる</summary>
public static class StereonetProjection
{
    public enum Kind { Plane, Direction }

    /// <summary>投影の座標系。Right・Up・Center は結晶の直交座標系 (CrystalGeometry.G・R と同じ) の単位ベクトルで、右手系 (Right = Up × Center)</summary>
    public sealed record Frame(Vector3DBase Right, Vector3DBase Up, Vector3DBase Center)
    {
        /// <summary>結晶の直交座標系 → 画面 (右・上・見る人の方) の回転。行が Right・Up・Center</summary>
        public double[] RotationRowMajor => [Right.X, Right.Y, Right.Z, Up.X, Up.Y, Up.Z, Center.X, Center.Y, Center.Z];

        /// <summary>画面の座標 (右・上・中心の成分)</summary>
        public (double X, double Y, double Z) ToScreen(Vector3DBase v) => (Right * v, Up * v, Center * v);
    }

    /// <summary>投影した点。X・Y は単位円 (投影の外周) の座標で、右・上が正。AzimuthDeg は右から反時計回り (中心と反中心では null)。
    /// Upper: 上半球 (中心の側) か。下半球の点は z を反転した位置。AngleFromCenterDeg は真の中心角 (0〜180°)</summary>
    public readonly record struct Point(double X, double Y, double AngleFromCenterDeg, double? AzimuthDeg, bool Upper);

    /// <summary>赤道 (外周) 上とみなす中心角のずれ (度)。丸めの誤差で赤道上の点が上下に分かれないように</summary>
    public const double EquatorToleranceDeg = 1e-7;

    public static Vector3DBase Vector(Crystal c, Kind kind, (int X, int Y, int Z) index) =>
        kind == Kind.Plane ? CrystalGeometry.G(c, index) : CrystalGeometry.R(c, index);

    /// <summary>中心と上の参照から座標系を作る。up が null なら自動: c 軸 [001] を図の面に射影した向き、中心が c 軸と平行 (1° 以内) なら b 軸 [010]。
    /// 指定した up が中心と平行 (1° 以内) なら ArgumentException。戻り値の UpAuto は自動で選んだ参照 (指定したときは null)</summary>
    public static (Frame Frame, (int U, int V, int W)? UpAuto) MakeFrame(Crystal c, Vector3DBase center, Vector3DBase? up)
    {
        var z = Vector3DBase.Normarize(center);
        if (!(z.Length > 0.5)) throw new ArgumentException("The center direction has no length.");
        var minSin = Math.Sin(Math.PI / 180);
        Vector3DBase? perpendicular(Vector3DBase v)
        {
            var u = Vector3DBase.Normarize(v);
            var p = u - (u * z) * z;
            return p.Length > minSin ? Vector3DBase.Normarize(p) : null;
        }
        (int, int, int)? auto = null;
        Vector3DBase y;
        if (up != null)
            y = perpendicular(up) ?? throw new ArgumentException("The up direction is parallel to the center (within 1°); choose another one.");
        else
        {
            var fromC = perpendicular(CrystalGeometry.R(c, (0, 0, 1)));
            if (fromC != null) { y = fromC; auto = (0, 0, 1); }
            else { y = perpendicular(CrystalGeometry.R(c, (0, 1, 0)))!; auto = (0, 1, 0); }
        }
        var x = Vector3DBase.Normarize(Vector3DBase.VectorProduct(y, z));
        return (new Frame(x, y, z), auto);
    }

    /// <summary>1 つの向きを投影する (下半球は z を反転して重ねる)</summary>
    public static Point Project(Frame f, Vector3DBase v, bool schmidt)
    {
        var (x, y, z) = f.ToScreen(Vector3DBase.Normarize(v));
        var angle = Math.Acos(Math.Clamp(z, -1, 1)) * 180 / Math.PI;
        var upper = angle <= 90 + EquatorToleranceDeg;
        if (Math.Abs(angle - 90) <= EquatorToleranceDeg) z = 0;
        var az = Math.Abs(z) >= 1 - 1e-12 ? (double?)null : Math.Atan2(y, x) * 180 / Math.PI;
        var zz = Math.Abs(z);
        var d = schmidt ? Math.Sqrt(1 + zz) : 1 + zz;
        return new Point(x / d, y / d, angle, az, upper);
    }

    /// <summary>法線 normal に垂直な大円を投影した折れ線 (上半球の半分。lower なら下半球の半分を z を反転して)。中心と平行な法線なら外周 (1 周)</summary>
    public static (double X, double Y)[] GreatCircle(Frame f, Vector3DBase normal, bool schmidt, bool lower = false, int segments = 180)
    {
        var n = Vector3DBase.Normarize(normal);
        var (nx, ny, nz) = f.ToScreen(n);
        // 画面の座標で、大円の面の 2 つの直交な単位ベクトル e1 (赤道上)・e2 (z ≥ 0)
        double[] e1, e2;
        var h = Math.Sqrt(nx * nx + ny * ny);
        if (h < 1e-12) { e1 = [1, 0, 0]; e2 = [0, 1, 0]; } // 法線が中心の向き: 外周
        else
        {
            e1 = [-ny / h, nx / h, 0];
            e2 = [ny * e1[2] - nz * e1[1], nz * e1[0] - nx * e1[2], nx * e1[1] - ny * e1[0]];
            if (e2[2] < 0) e2 = [-e2[0], -e2[1], -e2[2]];
        }
        var full = h < 1e-12;
        var pts = new (double, double)[segments + 1];
        for (int i = 0; i <= segments; i++)
        {
            var t = (full ? 2 * Math.PI : Math.PI) * i / segments + (lower && !full ? Math.PI : 0);
            var (x, y, z) = (Math.Cos(t) * e1[0] + Math.Sin(t) * e2[0], Math.Cos(t) * e1[1] + Math.Sin(t) * e2[1], Math.Cos(t) * e1[2] + Math.Sin(t) * e2[2]);
            var zz = Math.Abs(z);
            var d = schmidt ? Math.Sqrt(1 + zz) : 1 + zz;
            pts[i] = (x / d, y / d);
        }
        return pts;
    }

    /// <summary>Wulff・Schmidt の網 (上が北の極)。経線 (北と南の極を通る大円) と緯線 (小円) を stepDeg ごとに。画面の座標の折れ線</summary>
    public static List<(double X, double Y)[]> Net(bool schmidt, double stepDeg = 10, int segments = 90)
    {
        (double, double) p(double latDeg, double lonDeg)
        {
            double la = latDeg * Math.PI / 180, lo = lonDeg * Math.PI / 180;
            var (x, y, z) = (Math.Cos(la) * Math.Sin(lo), Math.Sin(la), Math.Cos(la) * Math.Cos(lo));
            var d = schmidt ? Math.Sqrt(1 + z) : 1 + z;
            return (x / d, y / d);
        }
        var lines = new List<(double, double)[]>();
        for (var lon = -90 + stepDeg; lon < 90 - 1e-9; lon += stepDeg)
            lines.Add([.. Enumerable.Range(0, segments + 1).Select(i => p(-90 + 180.0 * i / segments, lon))]);
        for (var lat = -90 + stepDeg; lat < 90 - 1e-9; lat += stepDeg)
            lines.Add([.. Enumerable.Range(0, segments + 1).Select(i => p(lat, -90 + 180.0 * i / segments))]);
        return lines;
    }

    /// <summary>描く極 1 つ。Index は符号を保って既約にした指数、Requested は指定された元の指数 (範囲で足したものは空)</summary>
    public sealed record Pole(Kind Kind, (int X, int Y, int Z) Index, List<(int X, int Y, int Z)> Requested)
    {
        public bool Explicit => Requested.Count > 0;
    }

    /// <summary>描く極を集める。指定の極 (等価を含めるなら Laue 類と反転で展開) → 既約 → 同じ指数をまとめる。
    /// maxIndex > 0 なら、指数の絶対値が maxIndex 以下の既約な指数 (fillKind の種類) をすべて足す (指定と重なるものは指定の側に)</summary>
    public static List<Pole> Collect(Crystal c, IEnumerable<(Kind Kind, (int X, int Y, int Z) Index)> requested, bool includeEquivalent, int maxIndex, Kind fillKind)
    {
        var list = new List<Pole>();
        var map = new Dictionary<(Kind, (int, int, int)), Pole>();
        Pole get(Kind k, (int, int, int) idx)
        {
            var (u, v, w) = CrystalOrientation.Reduce(idx.Item1, idx.Item2, idx.Item3);
            if (!map.TryGetValue((k, (u, v, w)), out var p)) { p = new Pole(k, (u, v, w), []); map[(k, (u, v, w))] = p; list.Add(p); }
            return p;
        }
        foreach (var (k, idx) in requested)
        {
            if (idx == (0, 0, 0)) throw new ArgumentException("The index 0 0 0 has no direction.");
            var all = includeEquivalent
                ? (k == Kind.Plane ? CrystalGeometry.EquivalentPlanes(c, idx).Select(x => (x.H, x.K, x.L)) : CrystalGeometry.EquivalentAxes(c, idx).Select(x => (x.U, x.V, x.W)))
                : [idx];
            foreach (var e in all)
            {
                var p = get(k, e);
                if (!p.Requested.Contains(idx)) p.Requested.Add(idx);
            }
        }
        if (maxIndex > 0)
            for (int i = -maxIndex; i <= maxIndex; i++)
                for (int j = -maxIndex; j <= maxIndex; j++)
                    for (int l = -maxIndex; l <= maxIndex; l++)
                        if ((i, j, l) != (0, 0, 0) && CrystalOrientation.Reduce(i, j, l) == (i, j, l))
                            get(fillKind, (i, j, l));
        return list;
    }

    /// <summary>向き v が法線 normal の大円の上にあるか (垂直から 1e-6 rad 以内)</summary>
    public static bool OnGreatCircle(Vector3DBase v, Vector3DBase normal) => Math.Abs(Vector3DBase.Normarize(v) * Vector3DBase.Normarize(normal)) < 1e-6;
}
