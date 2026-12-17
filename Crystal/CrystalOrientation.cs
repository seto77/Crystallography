// 261217Cl 変更: null 許容の注釈
using System;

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
}
