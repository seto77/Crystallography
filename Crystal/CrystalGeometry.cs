using MathNet.Numerics.LinearAlgebra.Double;
using System;

namespace Crystallography;

/// <summary>結晶の幾何の計算。261218Cl 追記: ReciPro の CrystalGeometry (面間隔・角度・晶帯軸・等価な面と方向・消滅則・構造因子) をここへ移した (下の #region)</summary>
public static class CrystalGeometry
{
    public static double[] GetErrorTriclinic(Plane[] plane)
    {
        double a, b, c, alpha, beta, gamma, v;
        double a_err, b_err, c_err, alpha_err, beta_err, gamma_err, v_err;
        a = b = c = alpha = beta = gamma = v = 0;
        a_err = b_err = c_err = alpha_err = beta_err = gamma_err = v_err = -1;

        var mQ = new DenseMatrix(plane.Length, 6);
        var mA = new DenseMatrix(plane.Length, 1);
        //var mW = new DenseMatrix(plane.Length, plane.Length); // 261230Cl 変更前: 対角だけの重みに、反射の数の二乗の大きさの行列を確保していた
        var mQtW = new DenseMatrix(6, plane.Length); // 261230Cl 追加: Qᵀ·W (W は重みを対角に置いた行列)。重みを各列に直接掛けて作る
        for (int i = 0; i < plane.Length; i++)
        {
            mQ[i, 0] = plane[i].h * plane[i].h;
            mQ[i, 1] = plane[i].k * plane[i].k;
            mQ[i, 2] = plane[i].l * plane[i].l;
            mQ[i, 3] = plane[i].k * plane[i].l;
            mQ[i, 4] = plane[i].l * plane[i].h;
            mQ[i, 5] = plane[i].h * plane[i].k;
            mA[i, 0] = 1 / plane[i].dObs / plane[i].dObs;
            //mW[i, i] = plane[i].Weight; // 261230Cl 変更前
            for (int j = 0; j < 6; j++) // 261230Cl 変更
                mQtW[j, i] = mQ[i, j] * plane[i].Weight;
        }
        //var mC = (mQ.Transpose() * mW * mQ).Inverse() * mQ.Transpose() * mW * mA; // 261230Cl 変更前
        var mNInverse = (mQtW * mQ).Inverse(); // 261230Cl 追加: (Qᵀ·W·Q)⁻¹。下の誤差の計算でも使う
        var mC = mNInverse * mQtW * mA; // 261230Cl 変更
        //if (mC.E.GetLength(0) == 0 || double.IsNaN(mC.E[0, 0]))
        //    return new double[0];

        double A = mC[0, 0], B = mC[1, 0], C = mC[2, 0], U = mC[3, 0], V = mC[4, 0], W = mC[5, 0];

        double vStar = Math.Sqrt(4 * A * B * C - A * U * U - B * V * V - C * W * W + U * V * W) / 2;
        v = 1 / vStar;

        double h = 4 * B * C - U * U, k = 4 * C * A - V * V, l = 4 * A * B - W * W;
        double p = V * W - 2 * A * U, q = W * U - 2 * B * V, r = U * V - 2 * C * W;

        // 261230Cl 変更前 (2 行): 4 乗は、下のコメントアウトした旧式 (261105Cl より前) だけが使う
        //double h2 = h * h, h4 = h2 * h2, k2 = k * k, k4 = k2 * k2, l2 = l * l, l4 = l2 * l2;
        //double p2 = p * p, p4 = p2 * p2, q2 = q * q, q4 = q2 * q2, r2 = r * r, r4 = r2 * r2;
        double h2 = h * h, k2 = k * k, l2 = l * l, p2 = p * p, q2 = q * q, r2 = r * r; // 261230Cl 変更

        a = Math.Sqrt(h) / vStar / 2;
        b = Math.Sqrt(k) / vStar / 2;
        c = Math.Sqrt(l) / vStar / 2;
        double cosAlpha = p / Math.Sqrt(k * l);
        double cosBeta = q / Math.Sqrt(l * h);
        double cosGamma = r / Math.Sqrt(h * k);
        alpha = Math.Acos(cosAlpha);
        beta = Math.Acos(cosBeta);
        gamma = Math.Acos(cosGamma);

        if (plane.Length - 6 > 0)//以下は誤差を計算する部分
        {
            var Dev = mA - mQ * mC;//偏差を縦成分にとったベクトル Devの成分の２乗和が ピーク数 - パラメータ数になるはず
            double sum = 0;
            for (int i = 0; i < plane.Length; i++)
                sum += Dev[i, 0] * Dev[i, 0] * plane[i].Weight;
            //本当の重み行列は
            //for (int i = 0; i < plane.Length; i++) // 261230Cl 変更前 (3 行)
            //    mW[i, i] = plane[i].Weight * (plane.Length - 6) / sum;
            //var AlphaInverse = (mQ.Transpose() * mW * mQ).Inverse();//この行列の対角成分がパラメータCの誤差の２乗になる
            // 261230Cl 変更: 重みを (点数 − 6)/sum 倍した行列の逆行列は、上の逆行列の sum/(点数 − 6) 倍。残差の和が 0 でも 0 で割らず、誤差は 0 になる
            var AlphaInverse = mNInverse * (sum / (plane.Length - 6));//この行列の対角成分がパラメータCの誤差の２乗になる

            //double Av = AlphaInverse[0, 0], Bv = AlphaInverse[1, 1], Cv = AlphaInverse[2, 2], Uv = AlphaInverse[3, 3], Vv = AlphaInverse[4, 4], Wv = AlphaInverse[5, 5]; // 261230Cl: 下のコメントアウトした旧式だけが使う
            // 261105Cl 1 次の誤差伝播を C = (A, B, C, U, V, W) の分散共分散行列 AlphaInverse (非対角も含む) で行うように変更。旧式は対角成分だけを使っていた。
            //   S = 4ABC − AU² − BV² − CW² + UVW (= 4V*²), ∂S/∂(A, B, C, U, V, W) = (h, k, l, p, q, r)。
            //   1/a² = S/h, 1/b² = S/k, 1/c² = S/l, cosα = p/√(kl), cosβ = q/√(lh), cosγ = r/√(hk), v = 2/√S。
            //   また旧式は角度の誤差を σ(cos)/(1 − cos²) としていたが、d(acos x)/dx = −1/√(1 − x²) なので σ(cos)/sin が正しい。
            static double propagate(MathNet.Numerics.LinearAlgebra.Matrix<double> cov, params double[] g) // 261105Cl 追加: σ = √(gᵀ·cov·g)
            {
                var vec = DenseVector.OfArray(g);
                return Math.Sqrt(vec.DotProduct(cov * vec));
            }

            //double ValAinv2 = (Av * h4 + Cv * q4 + Bv * r4 + q2 * r2 * Uv + h2 * q2 * Vv + h2 * r2 * Wv) / h4;
            //double ValBinv2 = (Bv * k4 + Av * r4 + Cv * p4 + r2 * p2 * Vv + k2 * r2 * Wv + k2 * p2 * Uv) / k4;
            //double ValCinv2 = (Cv * l4 + Bv * p4 + Av * q4 + p2 * q2 * Wv + l2 * p2 * Uv + l2 * q2 * Vv) / l4;
            //a_err = Math.Sqrt(ValAinv2) * a * a * a / 2;
            //b_err = Math.Sqrt(ValBinv2) * b * b * b / 2;
            //c_err = Math.Sqrt(ValCinv2) * c * c * c / 2;

            //double ValCosAlpha = (Av * (l * r * V + k * q * W) * (l * r * V + k * q * W) + 4 * A * A * ((p2 * Bv + q2 * Wv) / l2 + (r2 * Vv + p2 * Cv) / k2 + Uv) * l2 * k2) / (k * k * k * l * l * l);
            //double ValCosBeta = (Bv * (h * p * W + l * r * U) * (h * p * W + l * r * U) + 4 * B * B * ((q2 * Cv + r2 * Uv) / h2 + (p2 * Wv + q2 * Av) / l2 + Vv) * h2 * l2) / (l * l * l * h * h * h);
            //double ValCosGamma = (Cv * (k * q * U + h * p * V) * (k * q * U + h * p * V) + 4 * C * C * ((r2 * Av + p2 * Vv) / k2 + (q2 * Uv + r2 * Bv) / h2 + Wv) * k2 * h2) / (h * h * h * k * k * k);
            //y = acos(x) => y'=1/(1-x^2)
            //alpha_err = Math.Sqrt(ValCosAlpha) / (1 - cosAlpha * cosAlpha);
            //beta_err = Math.Sqrt(ValCosBeta) / (1 - cosBeta * cosBeta);
            //gamma_err = Math.Sqrt(ValCosGamma) / (1 - cosGamma * cosGamma);

            //double ValVstar2 = (Av * h2 + Bv * k2 + Cv * l2 + p2 * Uv + q2 * Vv + r2 * Wv) / 16;
            //v_err = Math.Sqrt(ValVstar2) * v * v * v / 2;
            a_err = propagate(AlphaInverse, 1, r2 / h2, q2 / h2, q * r / h2, q / h, r / h) * a * a * a / 2; // 261105Cl ∂(S/h)/∂(A..W)
            b_err = propagate(AlphaInverse, r2 / k2, 1, p2 / k2, p / k, r * p / k2, r / k) * b * b * b / 2; // 261105Cl ∂(S/k)/∂(A..W)
            c_err = propagate(AlphaInverse, q2 / l2, p2 / l2, 1, p / l, q / l, p * q / l2) * c * c * c / 2; // 261105Cl ∂(S/l)/∂(A..W)
            double sqKL = Math.Sqrt(k * l), sqLH = Math.Sqrt(l * h), sqHK = Math.Sqrt(h * k); // 261105Cl 追加
            alpha_err = propagate(AlphaInverse, // 261105Cl ∂cosα/∂(A..W) / sinα
                -2 * U / sqKL - 2 * cosAlpha * (C / k + B / l), -2 * A * cosAlpha / l, -2 * A * cosAlpha / k,
                -2 * A / sqKL, W / sqKL + cosAlpha * V / k, V / sqKL + cosAlpha * W / l) / Math.Sin(alpha);
            beta_err = propagate(AlphaInverse, // 261105Cl ∂cosβ/∂(A..W) / sinβ
                -2 * B * cosBeta / l, -2 * V / sqLH - 2 * cosBeta * (A / l + C / h), -2 * B * cosBeta / h,
                W / sqLH + cosBeta * U / h, -2 * B / sqLH, U / sqLH + cosBeta * W / l) / Math.Sin(beta);
            gamma_err = propagate(AlphaInverse, // 261105Cl ∂cosγ/∂(A..W) / sinγ
                -2 * C * cosGamma / k, -2 * C * cosGamma / h, -2 * W / sqHK - 2 * cosGamma * (B / h + A / k),
                V / sqHK + cosGamma * U / h, U / sqHK + cosGamma * V / k, -2 * C / sqHK) / Math.Sin(gamma);
            v_err = propagate(AlphaInverse, h, k, l, p, q, r) * v * v * v / 8; // 261105Cl v = 2/√S → ∂v = −(v³/8)·∂S (旧式と同値で、共分散を含めた)
        }

        return [a, b, c, alpha, beta, gamma, v, a_err, b_err, c_err, alpha_err, beta_err, gamma_err, v_err];
    }

    #region 261218Cl 移動: ReciPro/Calculations/CrystalGeometry.cs から (本文は不変。public のまま、null 許容の注釈を付けた)
    // 元の説明:
    // 261211Cl 追加: 結晶の幾何の計算 (面間隔・角度・晶帯軸・等価な面と方向・消滅則・構造因子)。
    // MCP の道具 crystal_geometry とマクロの Crystal の関数が共に使う (計算は 1 か所。作者 12-11「マクロにも、MCPにも」)。
    // 角度は面の法線 (逆格子ベクトル g = h a* + k b* + l c*) と方向 (実格子ベクトル r = u a + v b + w c) のなす角で、平行は 0°・反平行は 180°
    // (核の GetAnglePlanes は反平行でも 0 を返すので使わない)</summary>

    /// <summary>面 (hkl) の逆格子ベクトル (1/nm、2π なし)。261218Cl 追記: 格子の軸が作られた結晶を渡す (引数なしの new Crystal() には軸が無い)。R・SpotIndexing も同じ</summary>
    public static Vector3DBase G(Crystal c, (int H, int K, int L) p) => p.H * c.A_Star! + p.K * c.B_Star! + p.L * c.C_Star!;

    /// <summary>方向 [uvw] の実格子ベクトル (nm)</summary>
    public static Vector3DBase R(Crystal c, (int U, int V, int W) d) => d.U * c.A_Axis! + d.V * c.B_Axis! + d.W * c.C_Axis!;

    /// <summary>2 つのベクトルのなす角 (度)。どちらかが 0 なら NaN</summary>
    public static double AngleDeg(Vector3DBase a, Vector3DBase b)
    {
        var n = a.Length * b.Length;
        // return n > 0 ? Math.Acos(Math.Clamp(a * b / n, -1, 1)) * 180 / Math.PI : double.NaN; // 261211Cl 変更前 (codex 査読: 反平行が 179.999999° になる)
        return n > 0 ? Math.Atan2(a.Cross(b).Length, a * b) * 180 / Math.PI : double.NaN; // 261211Cl 変更: 0° と 180° の近くでも丸めの誤差が小さい
    }

    /// <summary>外積を最小の整数に約したもの。2 面 → 晶帯軸 [uvw] = (h₁k₁l₁) × (h₂k₂l₂) (核の GetZoneAxis と同じ向き)、2 方向 → 両方を含む面 (hkl)。平行なら (0, 0, 0)</summary>
    public static (int X, int Y, int Z) Cross((int X, int Y, int Z) a, (int X, int Y, int Z) b)
    {
        long x = (long)a.Y * b.Z - (long)a.Z * b.Y, y = (long)a.Z * b.X - (long)a.X * b.Z, z = (long)a.X * b.Y - (long)a.Y * b.X;
        var g = Gcd(Gcd(Math.Abs(x), Math.Abs(y)), Math.Abs(z));
        // return g == 0 ? (0, 0, 0) : ((int)(x / g), (int)(y / g), (int)(z / g)); // 261211Cl 変更前 (codex 査読: 大きい指数で int が溢れて符号が化ける)
        return g == 0 ? (0, 0, 0) : (checked((int)(x / g)), checked((int)(y / g)), checked((int)(z / g))); // 261211Cl 変更: 溢れたら OverflowException
    }

    static long Gcd(long a, long b) { while (b != 0) (a, b) = (b, a % b); return a; }

    /// <summary>Laue 群 (点群 + 反転) で等価な面。Friedel の法則のもとで回折が同じになる組 (粉末の多重度はこの数)</summary>
    public static (int H, int K, int L)[] EquivalentPlanes(Crystal c, (int H, int K, int L) p) => SymmetryStatic.GenerateEquivalentPlanes(p, c.Symmetry, addInversionCenter: true);

    /// <summary>Laue 群 (点群 + 反転) で等価な方向</summary>
    public static (int U, int V, int W)[] EquivalentAxes(Crystal c, (int U, int V, int W) d) => SymmetryStatic.GenerateEquivalentAxes(d, c.Symmetry, addInversionCenter: true);

    /// <summary>空間群の消滅則で禁制なら、その則 (例 "h+k=2n")。許されれば null</summary>
    public static string? ExtinctionRule(Crystal c, (int H, int K, int L) p) => c.Symmetry.GetFirstExtinctionRule(p.H, p.K, p.L);

    /// <summary>運動学の構造因子 F (原子変位パラメータを含む)。electron: 電子の散乱因子 (中性原子は Kirkland、イオンは Peng) の和 (Å)。xray: X 線の散乱因子の和 (電子の数、異常分散なし)。
    /// 運動学の SAED (simulate_saed の kinematical) と同じ式。核の散乱因子は 0.1 倍の単位 (電子は nm、X 線は電子の数の 1/10) なので、ここで 10 倍する
    /// (Si (111) で電子 18.2 Å・X 線 58.9 電子。4√2 f の文献値と合う)</summary>
    public static System.Numerics.Complex StructureFactor(Crystal c, (int H, int K, int L) p, WaveSource source)
    {
        if (ExtinctionRule(c, p) != null) return System.Numerics.Complex.Zero; // 261211Cl 追加 (codex 査読): 空間群の消滅則で禁制なら厳密に 0 (原子の和の丸めの残りを返さない)
        var g = G(c, p);
        return 10 * Crystal.GetStructureFactor(source, c.Atoms, (p.H, p.K, p.L), g.Length2 / 4);
    }

    /// <summary>261211Cl 追加 (codex 査読): 散乱因子の当てはめの範囲 s = sinθ/λ ≤ 6 Å⁻¹ (Waasmaier–Kirfel・Kirkland・Peng とも) に入るか。外では構造因子を返さない</summary>
    public static bool InScatteringFactorRange(Crystal c, (int H, int K, int L) p) => G(c, p).Length / 20 <= MaxS;

    /// <summary>261211Cl 追加: 散乱因子の当てはめの上限 s = sinθ/λ (Å⁻¹)</summary>
    public const double MaxS = 6;

    /// <summary>261211Cl 追加 (codex 査読): 方向 [uvw] の周期 (nm) = その向きの最短の格子の並進の長さ。指数を約し、格子心 (A・B・C・I・F・六方設定の R) の並進も考える。
    /// 例: Si (F) の [110] は (a + b)/2 で a/√2</summary>
    public static double RepeatNm(Crystal c, (int U, int V, int W) d)
    {
        var (u, v, w) = CrystalOrientation.Reduce(d.U, d.V, d.W);
        var sym = c.Symmetry;
        (double X, double Y, double Z)[] t = sym.LatticeTypeStr switch
        {
            "A" => [(0, 0.5, 0.5)],
            "B" => [(0.5, 0, 0.5)],
            "C" => [(0.5, 0.5, 0)],
            "I" => [(0.5, 0.5, 0.5)],
            "F" => [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)],
            "R" when sym.SpaceGroupHMStr.Contains("Hex") => [(2 / 3.0, 1 / 3.0, 1 / 3.0), (1 / 3.0, 2 / 3.0, 2 / 3.0)], // 消滅則 (−h+k+l=3n) と同じ判定
            _ => [],
        };
        static bool integer(double x) => Math.Abs(x - Math.Round(x)) < 1e-9;
        var m = new[] { 3, 2 }.FirstOrDefault(m => t.Any(s => integer((double)u / m - s.X) && integer((double)v / m - s.Y) && integer((double)w / m - s.Z)));
        return R(c, (u, v, w)).Length / (m == 0 ? 1 : m);
    }

    /// <summary>261211Cl 追加 (codex 査読): 六方の軸か (a = b、α = β = 90°、γ = 120°)。4 指数を受けてよいか</summary>
    public static bool IsHexagonalAxes(Crystal c)
    {
        const double deg = 180 / Math.PI;
        return Math.Abs(c.A - c.B) <= 1e-6 * c.A && Math.Abs(c.Alpha * deg - 90) < 1e-6 && Math.Abs(c.Beta * deg - 90) < 1e-6 && Math.Abs(c.Gamma * deg - 120) < 1e-6;
    }

    /// <summary>六方の 4 指数の面 (h k i l) を 3 指数 (h k l) に。i = −(h + k) でなければ null</summary>
    public static (int H, int K, int L)? PlaneFrom4((int H, int K, int I, int L) p) => p.I == -(p.H + p.K) ? (p.H, p.K, p.L) : null;

    /// <summary>3 指数の面 (h k l) を 4 指数 (h k −(h+k) l) に</summary>
    public static (int H, int K, int I, int L) PlaneTo4((int H, int K, int L) p) => (p.H, p.K, -(p.H + p.K), p.L);

    /// <summary>六方の 4 指数の方向 [u v t w] を 3 指数 [U V W] = [u−t, v−t, w] に (最小の整数に約す)。u + v + t = 0 でなければ null</summary>
    public static (int U, int V, int W)? AxisFrom4((int U, int V, int T, int W) d)
    {
        if (d.U + d.V + d.T != 0) return null;
        var (x, y, z) = (d.U - d.T, d.V - d.T, d.W);
        var g = (int)Gcd(Gcd(Math.Abs(x), Math.Abs(y)), Math.Abs(z));
        return g <= 1 ? (x, y, z) : (x / g, y / g, z / g);
    }

    /// <summary>3 指数の方向 [U V W] を 4 指数 [u v t w] = [(2U−V)/3, (2V−U)/3, −(U+V)/3, W] に (整数になるように 3 倍してから最小の整数に約す)</summary>
    public static (int U, int V, int T, int W) AxisTo4((int U, int V, int W) d)
    {
        int[] v = [2 * d.U - d.V, 2 * d.V - d.U, -(d.U + d.V), 3 * d.W];
        var g = (int)v.Aggregate(0L, (a, x) => Gcd(a, Math.Abs(x)));
        return g <= 1 ? (v[0], v[1], v[2], v[3]) : (v[0] / g, v[1] / g, v[2] / g, v[3] / g);
    }
    #endregion
}
