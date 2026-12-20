// 261217Cl 変更: null 許容の注釈
using System;
using System.Linq;

namespace Crystallography;

/// <summary>261211Cl 追加: 晶帯軸と上向きの面から結晶の回転行列を作る (ReciPro の画面の「軸を立てる」と MCP サーバーが共有する)。</summary>
public static class CrystalOrientation
{
    /// <summary>261211Cl 追加: 六方晶の 4 指数の方向 [U V T W] (U+V+T=0) を 3 指数 [U−T, V−T, W] にし、最大公約数で約分する (符号は保つ)。
    /// U+V+T≠0 なら <see cref="ArgumentException"/></summary>
    public static (int U, int V, int W) FromFourIndex(int u, int v, int t, int w)
    {
        if (u + v + t != 0) throw new ArgumentException("A four-index direction needs U+V+T=0.");
        return Reduce(u - t, v - t, w);
    }

    /// <summary>261211Cl 追加: 3 つの整数を最大公約数で割る (0 は 0 のまま、符号は保つ)</summary>
    public static (int U, int V, int W) Reduce(int u, int v, int w)
    {
        static int gcd(int a, int b) { a = Math.Abs(a); b = Math.Abs(b); while (b != 0) (a, b) = (b, a % b); return a; }
        var g = gcd(gcd(u, v), w);
        return g <= 1 ? (u, v, w) : (u / g, v / g, w / g);
    }

    /// <summary>261211Cl 追加: 上向きの面の指定が無い・晶帯則 (hu+kv+lw=0) を満たさないときに画面が選ぶ面 (FormMain.buttonSetVector_Click と同じ則)。
    /// 例: [001] → (100)、[100] → (010)、[110] → (1 -1 0)</summary>
    public static (int H, int K, int L) AutoUpPlane(int u, int v, int w)
    {
        if (u == 0 && v != 0 && w != 0) return (1, 0, 0);
        else if (u != 0 && v == 0 && w != 0) return (0, 1, 0);
        else if (u != 0 && v != 0 && w == 0) return (0, 0, 1);
        else if (u == 0 && v == 0 && w != 0) return (1, 0, 0);
        else if (u != 0 && v == 0 && w == 0) return (0, 1, 0);
        else if (u == 0 && v != 0 && w == 0) return (0, 0, 1);
        else return (v, -u, 0);
    }

    /// <summary>261211Cl 追加: 実格子の方向 [uvw] を画面の +Z (電子の進む向きは −Z)、面 (hkl) の法線を +Y、Y×Z を +X とする回転行列を返す。
    /// up が (0,0,0) か晶帯則を満たさないときは <see cref="AutoUpPlane"/> の面を使う。実際に使った面も返す。
    /// [uvw] が零なら <see cref="ArgumentException"/></summary>
    public static (Matrix3D Rotation, (int H, int K, int L) Up) FromZoneAxis(Crystal crystal, (int U, int V, int W) axis, (int H, int K, int L) up = default)
    {
        var (u, v, w) = axis;
        if (u == 0 && v == 0 && w == 0) throw new ArgumentException("The zone axis must not be zero.");
        var (h, k, l) = up;
        if (u * h + v * k + w * l != 0 || (h == 0 && k == 0 && l == 0))
            (h, k, l) = AutoUpPlane(u, v, w);

        if (crystal.A_Axis == null) crystal.SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (Crystal.SetPlanes などと同じ。以前は NRE)
        Vector3DBase aAxis = crystal.A_Axis!, bAxis = crystal.B_Axis!, cAxis = crystal.C_Axis!;
        var inv = Matrix3D.Inverse(new Matrix3D(aAxis, bAxis, cAxis));
        var aStar = new Vector3D(inv.E11, inv.E12, inv.E13);
        var bStar = new Vector3D(inv.E21, inv.E22, inv.E23);
        var cStar = new Vector3D(inv.E31, inv.E32, inv.E33);

        var zVector = u * aAxis + v * bAxis + w * cAxis;
        zVector.NormarizeThis();
        var yVector = h * aStar + k * bStar + l * cStar;
        yVector.NormarizeThis();
        var xVector = Vector3D.VectorProduct(yVector, zVector);
        // xVector,yVector,zVector が (100),(010),(001) に一致すればよい (Matrix3D のコンストラクタは列の順なので、逆行列 = 行が x,y,z)
        return (Matrix3D.Inverse(new Matrix3D(xVector, yVector, zVector)), (h, k, l));
    }

    /// <summary>261220Cl 追加: 面 (hkl) の中 (hu+kv+lw=0) にある、整数の指数の最も短い方向 [uvw]。面の中の格子の基底を作り、2 次元の格子の簡約 (Gauss) をするので、指数の大きい面でも最短を逃さない。
    /// 長さが同じなら、指数の絶対値の和の小さいもの、並びの大きいもの ([100] を [010] や [-100] より先に)。複合格子の面心・体心の並進 (半整数の指数) は数えない。
    /// 面が零なら <see cref="ArgumentException"/></summary>
    public static (int U, int V, int W) ShortestInPlane(Crystal crystal, (int H, int K, int L) surface)
    {
        if (surface == (0, 0, 0)) throw new ArgumentException("The plane must not be zero.");
        if (crystal.A_Axis == null) crystal.SetAxis();
        var (h, k, l) = Reduce(surface.H, surface.K, surface.L);
        // 面の中の整数の格子の基底 p, q。h = k = 0 なら a, b。ほかは g = gcd(h, k) = h·x + k·y として p = (k, −h, 0)/g、q = (−l·x, −l·y, g) (gcd(g, l) = 1 なので、これで全部の格子点を張る)
        (long U, long V, long W) p = (1, 0, 0), q = (0, 1, 0);
        if (h != 0 || k != 0)
        {
            long g = h, r = k, x = 1, x1 = 0, y = 0, y1 = 1; // 拡張ユークリッド
            while (r != 0)
            {
                var n = g / r;
                (g, r, x, x1, y, y1) = (r, g - n * r, x1, x - n * x1, y1, y - n * y1);
            }
            (p, q) = ((k / g, -h / g, 0), (-l * x, -l * y, g));
        }
        Vector3DBase vector((long U, long V, long W) d) => d.U * crystal.A_Axis! + d.V * crystal.B_Axis! + d.W * crystal.C_Axis!;
        for (int i = 0; i < 100; i++) // 数回で終わる
        {
            if (vector(p).Length > vector(q).Length) (p, q) = (q, p);
            var n = (long)Math.Round(vector(p) * vector(q) / (vector(p) * vector(p)));
            if (n == 0) break;
            q = (q.U - n * p.U, q.V - n * p.V, q.W - n * p.W);
        }
        // 簡約した基底では、最も短いものは ±p, ±q, ±(p+q), ±(p−q) のどれか (長さが同じものもこの中)
        var ends = new[] { p, q, (p.U + q.U, p.V + q.V, p.W + q.W), (p.U - q.U, p.V - q.V, p.W - q.W) };
        var shortest = ends.Min(d => vector(d).Length) * (1 + 1E-9); // 丸めの誤差の内なら同じ長さとみなす
        return ends.Where(d => vector(d).Length <= shortest).SelectMany(d => new[] { d, (-d.Item1, -d.Item2, -d.Item3) })
            .Select(d => ((int U, int V, int W))(checked((int)d.Item1), checked((int)d.Item2), checked((int)d.Item3)))
            .OrderBy(d => Math.Abs(d.U) + Math.Abs(d.V) + Math.Abs(d.W)).ThenByDescending(d => d).First();
    }

    /// <summary>261220Cl 追加: 試料の表面に平行な面と、表面の中の方向から、結晶 → 試料の回転行列を返す (EBSD)。
    /// 面 (hkl) の外向きの法線を試料の +Z、方向 [uvw] を +Y とする (+X = Y × Z)。傾斜した試料 (画面の試料の傾斜が負) では +Y が斜面の下向き。
    /// 逆格子の (hkl) と実格子の [uvw] なので、直方晶より対称の低い結晶でも面の法線と方向を取り違えない。
    /// どちらかが零、または方向が面の中に無い (hu+kv+lw≠0) ときは <see cref="ArgumentException"/></summary>
    public static Matrix3D FromSurface(Crystal crystal, (int H, int K, int L) surface, (int U, int V, int W) inPlane)
    {
        var (h, k, l) = surface;
        var (u, v, w) = inPlane;
        if (surface == (0, 0, 0) || inPlane == (0, 0, 0)) throw new ArgumentException("The plane and the direction must not be zero.");
        if ((long)h * u + (long)k * v + (long)l * w != 0) throw new ArgumentException("The direction does not lie in the plane (hu+kv+lw must be 0).");
        if (crystal.A_Axis == null) crystal.SetAxis();
        Vector3DBase z = h * crystal.A_Star! + k * crystal.B_Star! + l * crystal.C_Star!, y = u * crystal.A_Axis! + v * crystal.B_Axis! + w * crystal.C_Axis!;
        z.NormarizeThis(); y.NormarizeThis();
        var x = Vector3DBase.VectorProduct(y, z);
        return new Matrix3D(x.X, y.X, z.X, x.Y, y.Y, z.Y, x.Z, y.Z, z.Z); // 引数は列の順 (e11, e21, e31, …)。行が x, y, z
    }
}
