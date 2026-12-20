// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;

namespace Crystallography;

/// <summary>261211Cl 追加: 異方性 ADP と席の対称性 (R β Rᵀ = β) の整合を調べ、直す道具。
/// 行列は格納の順の成分 (11, 22, 33, 12, 23, 31) から作る 3×3 の対称行列。β・U・B のどれでもよい:
/// 席の対称操作の回転部は長さの等しい軸どうしだけを混ぜるので、a*ᵢ a*ⱼ の因子は判定にも平均にも効かない。</summary>
public static class AdpSiteSymmetry
{
    static readonly ConcurrentDictionary<int, SymmetryOperation[]> operations = new();

    /// <summary>空間群 (通し番号) の全操作。六方の行列を正しく作るため通し番号を持たせる (WyckoffPosition.GeneratePositions と同じ)</summary>
    public static SymmetryOperation[] Operations(int sym)
        => sym <= 0 || sym >= SymmetryStatic.WyckoffPositions.Length ? [] : operations.GetOrAdd(sym, s =>
            SymmetryStatic.WyckoffPositions[s][0].PositionOperations is { } ops ? [.. ops.Select(o => new SymmetryOperation(o, s))] : []);

    /// <summary>成分 (11, 22, 33, 12, 23, 31) から対称行列</summary>
    public static double[,] Tensor(double a11, double a22, double a33, double a12, double a23, double a31)
        => new double[,] { { a11, a12, a31 }, { a12, a22, a23 }, { a31, a23, a33 } };

    /// <summary>対称行列から成分 (11, 22, 33, 12, 23, 31)</summary>
    public static double[] Components(double[,] m) => [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[1, 2], m[0, 2]];

    static double[,] Rotation(SymmetryOperation op)
    {
        var r = new double[3, 3];
        for (int j = 0; j < 3; j++)
        {
            var (x, y, z) = op.ApplyMatrix(j == 0 ? 1 : 0, j == 1 ? 1 : 0, j == 2 ? 1 : 0);
            (r[0, j], r[1, j], r[2, j]) = (x, y, z);
        }
        return r;
    }

    /* 261220Ch 変更前
    static double Frac(double d) => Math.Abs(d - Math.Round(d));

    /// <summary>位置 (x, y, z) を動かさない操作 (席の対称操作) の回転部。恒等も含む</summary>
    public static List<double[,]> SiteRotations(int sym, double x, double y, double z, double tolerance = 2e-3)
    {
        var list = new List<double[,]>();
        foreach (var op in Operations(sym))
        {
            var (px, py, pz) = op.ApplyMatrix(x, y, z);
            var t = op.SeitzTranslation;
            if (Frac(px + t.U - x) <= tolerance && Frac(py + t.V - y) <= tolerance && Frac(pz + t.W - z) <= tolerance)
                list.Add(Rotation(op));
        }
        return list;
    }

    */
    /// <summary>等価位置の生成で入力位置と同じ位置に分類した操作の回転部。恒等を含む。</summary>
    public static List<double[,]> SiteRotations(int sym, double x, double y, double z, double tolerance = WyckoffPosition.PositionTolerance) // 261220Ch
    {
        var ops = Operations(sym);
        var list = new List<double[,]>();
        if (ops.Length == 0) return list;
        Span<int> representative = stackalloc int[ops.Length];
        SymmetryStatic.WyckoffPositions[sym][0].ClassifyPositions(x, y, z, representative, tolerance);
        for (int i = 0; i < ops.Length; i++)
            if (representative[i] == 0) list.Add(Rotation(ops[i]));
        return list;
    }

    static double[,] Transform(double[,] r, double[,] m)
    {   // R m Rᵀ
        var v = new double[3, 3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                for (int k = 0; k < 3; k++)
                    for (int l = 0; l < 3; l++)
                        v[i, j] += r[i, k] * m[k, l] * r[j, l];
        return v;
    }

    /// <summary>席の対称性からのずれ ÷ 許容幅 の最大。許容幅 = max(relative × √|mᵢᵢ mⱼⱼ|, absolute)。1 以下なら整合とみなす</summary>
    public static double Residual(List<double[,]> siteR, double[,] m, double absolute, double relative = 0.05)
    {
        double worst = 0;
        foreach (var r in siteR)
        {
            var v = Transform(r, m);
            for (int i = 0; i < 3; i++)
                for (int j = i; j < 3; j++)
                    worst = Math.Max(worst, Math.Abs(v[i, j] - m[i, j]) / Math.Max(relative * Math.Sqrt(Math.Abs(m[i, i] * m[j, j])), absolute));
        }
        return worst;
    }

    /// <summary>席の対称操作で平均する (席の対称性を満たす最も近い行列への射影)。正定値の行列は正定値のまま</summary>
    public static double[,] Symmetrize(List<double[,]> siteR, double[,] m)
    {
        var s = new double[3, 3];
        foreach (var r in siteR)
        {
            var v = Transform(r, m);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    s[i, j] += v[i, j] / siteR.Count;
        }
        return s;
    }

    /// <summary>正定値か (首座小行列式による)</summary>
    public static bool PositiveDefinite(double[,] m)
        => m[0, 0] > 0 && m[0, 0] * m[1, 1] - m[0, 1] * m[0, 1] > 0
        && m[0, 0] * (m[1, 1] * m[2, 2] - m[1, 2] * m[1, 2]) - m[0, 1] * (m[0, 1] * m[2, 2] - m[1, 2] * m[0, 2]) + m[0, 2] * (m[0, 1] * m[1, 2] - m[1, 1] * m[0, 2]) > 0;

    /// <summary>0 と書かれた成分を、席の対称性の制約から埋める (従属する成分を書かずに 0 とした記録の直し)。
    /// 0 でない成分は固定し、0 の成分だけを動かして席の対称性を満たす行列を探す (交互の射影)。
    /// 満たせて正定値になるときだけ返し、それ以外は null</summary>
    public static double[,]? FillOmitted(List<double[,]> siteR, double[,] m, double absolute)
    {
        var known = Components(m).Select(v => v != 0).ToArray();
        if (known.All(k => k)) return null;
        var c = Components(m);
        for (int iteration = 0; iteration < 500; iteration++)
        {
            var p = Components(Symmetrize(siteR, Tensor(c[0], c[1], c[2], c[3], c[4], c[5])));
            double change = 0;
            for (int k = 0; k < 6; k++)
                if (!known[k]) { change = Math.Max(change, Math.Abs(p[k] - c[k])); c[k] = p[k]; }
            if (change < absolute * 1e-6) break;
        }
        var f = Tensor(c[0], c[1], c[2], c[3], c[4], c[5]);
        return PositiveDefinite(f) && Residual(siteR, f, absolute) <= 1 ? f : null;
    }

    /// <summary>同じ軌道の別の席 g·x の値が書かれている記録の直し: g·x の席の対称性を満たすなら、代表の席 x の値 R⁻¹ m R⁻ᵀ を返す。無ければ null</summary>
    public static double[,]? FromOrbitMember(int sym, double x, double y, double z, double[,] m, double absolute)
    {
        foreach (var op in Operations(sym))
        {
            var (px, py, pz) = op.ApplyMatrix(x, y, z);
            var t = op.SeitzTranslation;
            var siteR = SiteRotations(sym, px + t.U, py + t.V, pz + t.W);
            if (siteR.Count < 2 || Residual(siteR, m, absolute) > 1) continue;
            var r = Rotation(op);
            double det = r[0, 0] * (r[1, 1] * r[2, 2] - r[1, 2] * r[2, 1]) - r[0, 1] * (r[1, 0] * r[2, 2] - r[1, 2] * r[2, 0]) + r[0, 2] * (r[1, 0] * r[2, 1] - r[1, 1] * r[2, 0]);
            var inv = new double[3, 3];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                {   // 余因子 (転置) ÷ 行列式
                    int i1 = (j + 1) % 3, i2 = (j + 2) % 3, j1 = (i + 1) % 3, j2 = (i + 2) % 3;
                    inv[i, j] = (r[i1, j1] * r[i2, j2] - r[i1, j2] * r[i2, j1]) / det;
                }
            var back = Transform(inv, m);
            if (Residual(SiteRotations(sym, x, y, z), back, absolute) <= 1)
                return back;
        }
        return null;
    }
}
