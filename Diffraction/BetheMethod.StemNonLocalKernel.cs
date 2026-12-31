// 261217Cl 変更: null 許容の注釈
using MathNet.Numerics.Integration;
using System;
using System.Buffers;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace Crystallography;

/// <summary>261210Cl 新規 (作者の指示 2026-12-10「物理が良くなるなら将来は既定に。ただ速度があまりに遅くなるのは困る」、codex2 第 11 回 §1):
/// STEM の TDS の検出器の中点 (非局所) の核 U′q(i, j) を、検出器の節点についての実数の行列積 2 回で作る。
/// <para>従来 (fillUq の要素ごとの getU(…, cache: false)) は (q, i, j) ごとに θ×φ の 2 重積分 (約 1200 点) を解き直していた
/// (Si [001]・1417 本で非弾性の段 2330 s・累積の割り当て 4 TB。同じ基底の局所の核は 262 s)。</para>
/// <para>式 (等方の B = m、波数は nm⁻¹): a = g_i + q/2、b = g_j − q/2、d = |a − b|²/4、x_a(κ) = |κ − a|²/4、f は <see cref="AtomStatic.ES.ElasticFactorWithTail"/> (s² = x/100 Å⁻²)。
/// 2 ベクトル版の <see cref="AtomStatic.ES.FactorImaginaryAnnular(double, Vector3DBase, Vector3DBase, double, double, double, int, int, bool, AbsorptionElasticModel?)"/> と
/// getU の外側の e^{−m d} をまとめると、
/// e^{−m d}·imag(a, b) = (γ k0/2)·0.01·Σ_κ W_κ [e^{−m d} f_a f_b − (f_a e^{−m x_a})(f_b e^{−m x_b})] = (γ k0/2)·0.01·(e^{−m d} K1(i, j) − K2(i, j))、
/// K1 = A1·B1ᵀ (A1[i, κ] = W_κ f_a、B1[j, κ] = f_b)、K2 = A2·B2ᵀ (A2 = A1·e^{−m x_a}、B2 = B1·e^{−m x_b})。
/// 節点 κ と重み W は従来の積分と同じ (θ は <see cref="AtomStatic.ES.AnnularThetaKinks"/> の折れ目で区切った Gauss–Legendre、φ は [0, 2π] の Gauss–Legendre、W = wθ·wφ·sinθ)。
/// 値は従来の式と丸めの差で一致する (和の順だけが違う)。</para>
/// <para>入射方向別の中点の核は等方の原子だけ。異方性の原子 (UseIso = false) があれば計画を作らず (null)、呼び出し側は従来の要素ごとの式に戻る
/// (異方性の m は G の向きと等価な位置の操作に依るので、全部の対に同じ m を使う行列積は模型を変える。codex2 第 11 回 §1)。
/// 261222Cl: 結晶の向き (tensorRotation) を渡すと、異方性の原子も席ごとの変位テンソルの群に分けて入れる。行列共有の核 (StemExactKernel) と、局所の核 (StemLocalTensorKernel) が使う</para></summary>
public partial class BetheMethod
{
    /// <summary>261210Cl 追加 (試験専用、既定 false): true なら STEM の中点の核を従来の要素ごとの式で作る (行列積の経路と像を比べるため)</summary>
    internal static bool StemNonLocalKernelDirectForTest { get; set; }

    /// <summary>261210Cl 追加: 中点の核の行列積の準備 (走行ごとに 1 回。結晶・電圧・検出器の角・模型で決まる)</summary>
    internal sealed class StemNonLocalKernelPlan
    {
        /// <summary>散乱因子の表 1 つ (元素と電荷) ごとの検出器の節点</summary>
        internal sealed class Species
        {
            internal AtomStatic.ES Es = null!;
            internal int NodeCount;
            /// <summary>節点 κ (nm⁻¹、入射の向きが −z の系。κ_z = k0 cosθ − k0) と重み W = wθ·wφ·sinθ</summary>
            internal double[] Kx = null!, Ky = null!, Kz = null!, W = null!;
            /// <summary>この表を使う原子の群の m (= B_iso、nm²、正) の一覧 (重複なし)</summary>
            internal double[] M = [];
            /// <summary>261222Cl 追加: <see cref="M"/> と同じ並びの、異方性の位置の B テンソル (<see cref="StemDisplacementB"/>)。null は等方 (M の値を使う)。異方性のとき M は NaN</summary>
            internal double[]?[] Tensor = [];
        }

        /// <summary>原子の群 (Crystal.Atoms の 1 つ。異方性の原子は、さらに変位テンソルの同じ位置ごと) ごとの係数と等価な位置 (261230Cl 訂正)</summary>
        internal sealed class Group
        {
            internal int Species, MIndex;
            /// <summary>占有率 (研究用の元素ごとの倍率 <see cref="BackscatterSourceScaleForResearch"/> があれば掛けたもの)</summary>
            internal double Coef;
            /// <summary>等価な位置 (分率座標)</summary>
            internal double[] X = null!, Y = null!, Z = null!;
        }

        internal Species[] SpeciesList = null!;
        internal Group[] Groups = null!;
        internal AbsorptionElasticModel Model;
        /// <summary>γ/(π V)·(γ k0/2)·0.01 (getU の外側の係数と FactorImaginaryAnnular の係数の積)</summary>
        internal double Prefactor;
        /// <summary>261222Cl 追加: 単位胞の体積 (nm³)</summary>
        internal double Volume;
    }

    /// <summary>261210Cl 追加: 中点の核の行列積の準備を作る。tensorRotation を渡さないとき、異方性の原子があれば null (従来の式へ)。nTheta・nPhi は getU の既定と同じ
    /// (261210Cl 追加: nPhi &lt; 0 は |nPhi| 点の等しい重みの周期則。FactorImaginaryAnnular の IntegratePhi と同じ節点)</summary>
    // internal StemNonLocalKernelPlan? CreateStemNonLocalKernelPlan(double kV, double inner, double outer, int nTheta = 60, int nPhi = 20) // 261222Cl 変更前
    // 261222Cl 変更: tensorRotation (結晶の向き) を渡すと、異方性の原子を位置ごとの変位テンソルの群に分けて入れる (行列共有の核 StemExactKernel と局所の核 StemLocalTensorKernel が渡す。入射方向別の中点の核は渡さない = 異方性の原子があれば null で従来の式へ)
    // use (261222Cl 追加): 入れる原子を選ぶ (null = 全部)
    internal StemNonLocalKernelPlan? CreateStemNonLocalKernelPlan(double kV, double inner, double outer, int nTheta = 60, int nPhi = 20, Matrix3D? tensorRotation = null, Func<Atoms, bool>? use = null)
    {
        var uCtx = UContextOf(kV, inner, outer, nTheta, nPhi); // getU と同じ模型 (固定した設定があればそれ)
        var researchScale = BackscatterSourceScaleForResearch;
        double gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV);
        // var phiRule = new GaussLegendreRule(0, 2 * Math.PI, nPhi); // 261210Cl 変更前
        //261210Cl 変更 (試作、作者の判断 12-10「試作して測る」): nPhi < 0 は |nPhi| 点の等しい重みの周期則 (節点 2πj/|nPhi|、重み 2π/|nPhi|)
        double[] phiNodes, phiWeights;
        if (nPhi > 0) { var phiRule = new GaussLegendreRule(0, 2 * Math.PI, nPhi); (phiNodes, phiWeights) = (phiRule.Abscissas, phiRule.Weights); }
        else { phiNodes = [.. Enumerable.Range(0, -nPhi).Select(j => 2 * Math.PI * j / -nPhi)]; phiWeights = [.. Enumerable.Repeat(2 * Math.PI / -nPhi, -nPhi)]; }
        var species = new List<StemNonLocalKernelPlan.Species>();
        var groups = new List<StemNonLocalKernelPlan.Group>();
        foreach (var atoms in Crystal.Atoms)
        {
            var dsf = atoms.Dsf;
            if (dsf.IsZero) continue; // GetUCore: imag = 0
            if (use?.Invoke(atoms) == false) continue; // 261222Cl 追加
            if (atoms.Occ == 0) continue; // 261219Cl 追加 (codex2 a17): 占有率 0 の原子は寄与しない (異方性でも、ここで断らない)
            // if (!dsf.UseIso) return null; // 異方性: 従来の式 // 261222Cl 変更前
            if (!dsf.UseIso && tensorRotation == null) return null; // 異方性: 従来の式 // 261222Cl 変更
            double m = dsf.UseIso ? dsf.Biso : double.NaN; // 261222Cl 変更: 旧 dsf.Biso
            // if (!(m > 0)) continue; // 261222Cl 変更前
            if (dsf.UseIso && !(m > 0)) continue; // GetUCore と同じ: 0 以下・NaN は m = 0 = 寄与なし // 261222Cl 変更: 等方のときだけ
            // int sub = uCtx.Ion == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron; // 261225Cl 変更前 (2 行)
            // var es = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][sub];
            var es = AtomStatic.ElectronScatteringPeng[atoms.AtomicNumber][0]; // 261225Cl 変更: getU と同じく、熱散漫散乱はいつも中性原子の因子
            int si = species.FindIndex(s => ReferenceEquals(s.Es, es));
            if (si < 0)
            {
                var edges = new List<double> { inner };
                if (es.AnnularThetaKinks(k0, inner, outer) is { } cuts) edges.AddRange(cuts);
                edges.Add(outer);
                List<double> kx = [], ky = [], kz = [], w = [];
                for (int e = 0; e + 1 < edges.Count; e++)
                {
                    var thRule = new GaussLegendreRule(edges[e], edges[e + 1], nTheta);
                    for (int t = 0; t < thRule.Abscissas.Length; t++)
                    {
                        var (sinT, cosT) = Math.SinCos(thRule.Abscissas[t]);
                        double kSin = k0 * sinT, kCos = k0 * cosT - k0, wt = thRule.Weights[t] * sinT;
                        // for (int p = 0; p < phiRule.Abscissas.Length; p++) // 261210Cl 変更前
                        for (int p = 0; p < phiNodes.Length; p++) //261210Cl 変更 (周期則の試作)
                        {
                            // var (sinP, cosP) = Math.SinCos(phiRule.Abscissas[p]); // 261210Cl 変更前
                            var (sinP, cosP) = Math.SinCos(phiNodes[p]); //261210Cl 変更
                            // kx.Add(kSin * cosP); ky.Add(kSin * sinP); kz.Add(kCos); w.Add(wt * phiRule.Weights[p]); // 261210Cl 変更前
                            kx.Add(kSin * cosP); ky.Add(kSin * sinP); kz.Add(kCos); w.Add(wt * phiWeights[p]); //261210Cl 変更
                        }
                    }
                }
                species.Add(new() { Es = es, NodeCount = kx.Count, Kx = [.. kx], Ky = [.. ky], Kz = [.. kz], W = [.. w] });
                si = species.Count - 1;
            }
            var sp = species[si];
            // int mi = Array.IndexOf(sp.M, m); // 261222Cl 変更前 (以下、群は Atoms ごとに 1 つだった)
            // if (mi < 0) { sp.M = [.. sp.M, m]; mi = sp.M.Length - 1; }
            // 261222Cl 変更: 異方性の原子は、等価な位置のうち変位テンソルの同じものごとに群を分ける
            foreach (var (tensor, sites) in dsf.UseIso ? [(null, [.. atoms.Atom])] : StemDisplacementGroups(atoms, tensorRotation!))
            {
                int mi = Array.FindIndex(sp.M, 0, x => x == m);
                if (tensor != null) mi = Array.FindIndex(sp.Tensor, x => x != null && SameDisplacement(x, tensor));
                if (mi < 0) { sp.M = [.. sp.M, m]; sp.Tensor = [.. sp.Tensor, tensor]; mi = sp.M.Length - 1; }
                groups.Add(new()
                {
                    Species = si,
                    MIndex = mi,
                    Coef = atoms.Occ * (researchScale?.Invoke(atoms.AtomicNumber, kV) ?? 1),
                    X = [.. sites.Select(a => a.X)],
                    Y = [.. sites.Select(a => a.Y)],
                    Z = [.. sites.Select(a => a.Z)],
                });
            }
        }
        return new()
        {
            SpeciesList = [.. species],
            Groups = [.. groups],
            Model = uCtx.Absorption,
            Prefactor = gamma / Math.PI / Crystal.Volume * (gamma * k0 / 2) * 0.01,
            Volume = Crystal.Volume, // 261222Cl 追加
        };
    }

    /// <summary>261222Cl 追加: 異方性の原子変位を持つ位置の B テンソル 8π²U (nm²)。成分は (xx, yy, zz, xy, xz, yz)、座標は (実験室の x、実験室の y、電子の進む向き = 実験室の −z)。
    /// 行列共有の核 (<see cref="StemExactKernel"/>) の波数の座標と同じで、熱振動の減衰は exp(−qᵀBq/4)。実験室の z とは向きが逆なので、xz と yz の符号が変わる</summary>
    private double[] StemDisplacementB(DiffuseScatteringFactor dsf, Vector3D atom, Matrix3D rot)
    {
        var u = TensorAbsorption.CartesianU(Crystal, dsf, atom);
        double[,] r = { { rot.E11, rot.E12, rot.E13 }, { rot.E21, rot.E22, rot.E23 }, { -rot.E31, -rot.E32, -rot.E33 } }; // 3 行目 = 進む向き
        double b(int i, int j) { double s = 0; for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) s += r[i, k] * u[k, l] * r[j, l]; return 8 * Math.PI * Math.PI * s; }
        return [b(0, 0), b(1, 1), b(2, 2), b(0, 1), b(0, 2), b(1, 2)];
    }

    /// <summary>261222Cl 追加: 1 種類の原子の等価な位置を、変位テンソルの同じものごとに分ける (並進・反転で結ばれる位置は必ず同じ。テンソルを変えない回転・鏡映で結ばれる位置も同じ)</summary>
    private List<(double[]? B, List<Vector3D> Sites)> StemDisplacementGroups(Atoms atoms, Matrix3D rot)
    {
        var groups = new List<(double[]? B, List<Vector3D> Sites)>();
        foreach (var atom in atoms.Atom)
        {
            var b = StemDisplacementB(atoms.Dsf, atom, rot); int i = groups.FindIndex(g => SameDisplacement(g.B!, b));
            if (i < 0) groups.Add((b, [atom])); else groups[i].Sites.Add(atom);
        }
        return groups;
    }

    /// <summary>261222Cl 追加: 2 つの B テンソルが丸めの範囲で同じか</summary>
    private static bool SameDisplacement(double[] a, double[] b) { double tol = 1e-10 * (a[0] + a[1] + a[2]); for (int i = 0; i < 6; i++) if (!(Math.Abs(a[i] - b[i]) <= tol)) return false; return true; }

    /// <summary>261210Cl 追加: 1 つの q の中点の核 dest[destOffset + j·n + i] = conj(U′(q + g_i − g_j; a = g_i + q/2, b = g_j − q/2)) を行列積で作る
    /// (fillUq の従来の式 getU(…).Imag.Conjugate() と同じ並びと共役)。取り消しが来たら途中で返す (呼び出し側が e.Cancel を立てる)</summary>
    internal unsafe void FillStemNonLocalUq(StemNonLocalKernelPlan plan, Beam[] beams, (int H, int K, int L) q, Vector3DBase vq, Complex[] dest, int destOffset)
    {
        int n = beams.Length, nP = (n + 3) & ~3; // 行は 4 の倍数へ (余りは 0 の行)
        const int KC = 256; // 節点の塊 (4 の倍数)
        dest.AsSpan(destOffset, n * n).Clear();
        if (plan.Groups.Length == 0) return;

        var pool = ArrayPool<double>.Shared;
        double[] ab = pool.Rent(6 * n), A1 = pool.Rent(nP * KC), B1 = pool.Rent(nP * KC), A2 = pool.Rent(nP * KC), B2 = pool.Rent(nP * KC),
            XA = pool.Rent(nP * KC), XB = pool.Rent(nP * KC), K1 = pool.Rent(nP * nP);
        var K2 = new List<double[]>();
        try
        {
            double hx = vq.X / 2, hy = vq.Y / 2, hz = vq.Z / 2;
            for (int i = 0; i < n; i++)
            {
                var g = beams[i].Vec!;
                // 261231Cl 変更: 節点の z は入射の向き (実験室の −z) に測るので、z の符号を替える (以前は逆で、高次ラウエ帯の反射の核が誤っていた)
                ab[i] = g.X + hx; ab[n + i] = g.Y + hy; ab[2 * n + i] = -(g.Z + hz); // a_i = g_i + q/2
                ab[3 * n + i] = g.X - hx; ab[4 * n + i] = g.Y - hy; ab[5 * n + i] = -(g.Z - hz); // b_j = g_j − q/2
            }
            for (int si = 0; si < plan.SpeciesList.Length; si++)
            {
                var sp = plan.SpeciesList[si];
                if (!plan.Groups.Any(x => x.Species == si)) continue;
                int nm = sp.M.Length;
                while (K2.Count < nm) K2.Add(pool.Rent(nP * nP));
                Array.Clear(K1, 0, nP * nP);
                for (int mi = 0; mi < nm; mi++) Array.Clear(K2[mi], 0, nP * nP);
                for (int c0 = 0; c0 < sp.NodeCount; c0 += KC)
                {
                    if (bwSTEM.CancellationPending) return;
                    int kc = Math.Min(KC, sp.NodeCount - c0), kcP = (kc + 3) & ~3;
                    // 特徴量: A1[i, p] = W f(x_a)、B1[j, p] = f(x_b)。余りの行・列は 0
                    Array.Clear(A1, 0, nP * kcP); Array.Clear(B1, 0, nP * kcP);
                    for (int side = 0; side < 2; side++)
                    {
                        double[] F = side == 0 ? A1 : B1, X = side == 0 ? XA : XB;
                        int o = side == 0 ? 0 : 3 * n;
                        for (int i = 0; i < n; i++)
                        {
                            double px = ab[o + i], py = ab[o + n + i], pz = ab[o + 2 * n + i];
                            int row = i * kcP;
                            for (int p = 0; p < kc; p++)
                            {
                                int nd = c0 + p;
                                double dx = sp.Kx[nd] - px, dy = sp.Ky[nd] - py, dz = sp.Kz[nd] - pz;
                                double s2 = (dx * dx + dy * dy + dz * dz) / 400; // Å⁻² (FactorImaginaryAnnular の k_g と同じ)
                                double f = sp.Es.ElasticFactorWithTail(s2, true, plan.Model);
                                F[row + p] = side == 0 ? sp.W[nd] * f : f;
                                X[row + p] = s2 * 100; // x = |κ − a|²/4 (nm⁻²)
                            }
                        }
                    }
                    fixed (double* pA1 = A1, pB1 = B1, pK1 = K1)
                        GemmAccumulateABt(pA1, kcP, pB1, kcP, pK1, nP, nP, nP, kcP);
                    for (int mi = 0; mi < nm; mi++)
                    {
                        double m = sp.M[mi];
                        Array.Clear(A2, 0, nP * kcP); Array.Clear(B2, 0, nP * kcP);
                        for (int i = 0; i < n; i++)
                        {
                            int row = i * kcP;
                            for (int p = 0; p < kc; p++)
                            {
                                A2[row + p] = A1[row + p] * Math.Exp(-m * XA[row + p]);
                                B2[row + p] = B1[row + p] * Math.Exp(-m * XB[row + p]);
                            }
                        }
                        fixed (double* pA2 = A2, pB2 = B2, pK2 = K2[mi])
                            GemmAccumulateABt(pA2, kcP, pB2, kcP, pK2, nP, nP, nP, kcP);
                    }
                }
                // 群ごとに合わせる: U′(i, j) += Prefactor·Coef·P(i, j)·(e^{−m d} K1 − K2)、P(i, j) = Σ_原子 e^{2πi r·(q + g_i − g_j)}
                foreach (var grp in plan.Groups)
                {
                    if (grp.Species != si) continue;
                    if (bwSTEM.CancellationPending) return;
                    double m = sp.M[grp.MIndex], coef = plan.Prefactor * grp.Coef;
                    var k2 = K2[grp.MIndex];
                    int nat = grp.X.Length;
                    var ei = new Complex[nat * n]; // e^{2πi r·g_i}
                    var eqi = new Complex[nat * n]; // e^{2πi r·q}·e^{2πi r·g_i}
                    for (int at = 0; at < nat; at++)
                    {
                        double rx = grp.X[at], ry = grp.Y[at], rz = grp.Z[at];
                        var eq = Complex.Exp(new Complex(0, 2 * Math.PI * (rx * q.H + ry * q.K + rz * q.L)));
                        for (int i = 0; i < n; i++)
                        {
                            var (h, k, l) = beams[i].Index;
                            var e = Complex.Exp(new Complex(0, 2 * Math.PI * (rx * h + ry * k + rz * l)));
                            ei[at * n + i] = e;
                            eqi[at * n + i] = eq * e;
                        }
                    }
                    for (int j = 0; j < n; j++)
                    {
                        double bx = ab[3 * n + j], by = ab[4 * n + j], bz = ab[5 * n + j];
                        int dj = destOffset + j * n;
                        for (int i = 0; i < n; i++)
                        {
                            double pr = 0, pi = 0;
                            for (int at = 0; at < nat; at++)
                            {
                                Complex u = eqi[at * n + i], v = ei[at * n + j]; // u·conj(v)
                                pr += u.Real * v.Real + u.Imaginary * v.Imaginary;
                                pi += u.Imaginary * v.Real - u.Real * v.Imaginary;
                            }
                            double dx = ab[i] - bx, dy = ab[n + i] - by, dz = ab[2 * n + i] - bz;
                            double d = (dx * dx + dy * dy + dz * dz) / 4;
                            double kern = coef * (Math.Exp(-m * d) * K1[i * nP + j] - k2[i * nP + j]);
                            dest[dj + i] += new Complex(kern * pr, -kern * pi); // 共役 (fillUq の .Imag.Conjugate() と同じ)
                        }
                    }
                }
            }
        }
        finally
        {
            pool.Return(ab); pool.Return(A1); pool.Return(B1); pool.Return(A2); pool.Return(B2); pool.Return(XA); pool.Return(XB); pool.Return(K1);
            foreach (var x in K2) pool.Return(x);
        }
    }

    /// <summary>261210Cl 追加: C[i·ldc + j] += Σ_p A[i·lda + p]·B[j·ldb + p] (i &lt; m、j &lt; n、p &lt; k)。m と k は 4 の倍数、n は 2 の倍数。
    /// 両方の行列が p の向きに連続なので、4×2 の小さな区画ごとの内積で計算する (AVX2 の FMA)。B は L2 に収まる幅 (128 行) ずつ回す</summary>
    internal static unsafe void GemmAccumulateABt(double* A, int lda, double* B, int ldb, double* C, int ldc, int m, int n, int k)
    {
        if (!Vector256.IsHardwareAccelerated)
        {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++)
                {
                    double s = 0;
                    for (int p = 0; p < k; p++) s += A[i * lda + p] * B[j * ldb + p];
                    C[i * ldc + j] += s;
                }
            return;
        }
        const int JB = 128;
        for (int j0 = 0; j0 < n; j0 += JB)
        {
            int j1 = Math.Min(n, j0 + JB);
            for (int i = 0; i < m; i += 4)
            {
                double* a0 = A + (long)i * lda, a1 = a0 + lda, a2 = a1 + lda, a3 = a2 + lda;
                double* c0 = C + (long)i * ldc, c1 = c0 + ldc, c2 = c1 + ldc, c3 = c2 + ldc;
                for (int j = j0; j < j1; j += 2)
                {
                    double* b0 = B + (long)j * ldb, b1 = b0 + ldb;
                    Vector256<double> s00 = default, s01 = default, s10 = default, s11 = default, s20 = default, s21 = default, s30 = default, s31 = default;
                    for (int p = 0; p < k; p += 4)
                    {
                        var v0 = Vector256.Load(b0 + p);
                        var v1 = Vector256.Load(b1 + p);
                        var u = Vector256.Load(a0 + p);
                        s00 = Fmadd(u, v0, s00); s01 = Fmadd(u, v1, s01);
                        u = Vector256.Load(a1 + p);
                        s10 = Fmadd(u, v0, s10); s11 = Fmadd(u, v1, s11);
                        u = Vector256.Load(a2 + p);
                        s20 = Fmadd(u, v0, s20); s21 = Fmadd(u, v1, s21);
                        u = Vector256.Load(a3 + p);
                        s30 = Fmadd(u, v0, s30); s31 = Fmadd(u, v1, s31);
                    }
                    c0[j] += Vector256.Sum(s00); c0[j + 1] += Vector256.Sum(s01);
                    c1[j] += Vector256.Sum(s10); c1[j + 1] += Vector256.Sum(s11);
                    c2[j] += Vector256.Sum(s20); c2[j + 1] += Vector256.Sum(s21);
                    c3[j] += Vector256.Sum(s30); c3[j + 1] += Vector256.Sum(s31);
                }
            }
        }

        static Vector256<double> Fmadd(Vector256<double> a, Vector256<double> b, Vector256<double> c)
            => Fma.IsSupported ? Fma.MultiplyAdd(a, b, c) : a * b + c;
    }
}
