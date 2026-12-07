using MathNet.Numerics.Integration;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261208Cl 追加: STEM の環状検出器の TDS の核の形 (研究の枝の選択肢。既定は Local)</summary>
public enum StemTdsDetectorModel
{
    /// <summary>従来: 局所の核 F(G/2, −G/2) (入射の向きに依らない。Q・HKL の鍵で使い回す)</summary>
    Local = 0,
    /// <summary>研究用: 入射を重なりの平均 (K ≈ −Q/2) とみなす 2 ベクトルの核 (旧 RECIPRO_STEM_TDS_NONLOCAL=1 と同じ)</summary>
    ResearchMidpoint = 1,
    /// <summary>実験: 各 Q の実際の入射 K の範囲を最大 3×3 の節点で二次補間する方向別の核 (共通の終状態の Gram の形。等方の ADP の結晶だけ)</summary>
    DirectionQuadratic = 2,
}

/// <summary>261208Cl 追加: STEM の環状検出器の TDS の核を、入射の向き K ごとに作る研究の枝 (codex2 r60・r61 の仕様、設計書「B1 の後の別課題」§1)。
/// 従来の局所の核 F(G/2, −G/2) は、入射が重なりの平均の向きにあるとみなす近似で、Au の 40〜120 mrad では Gram (共通の終状態) の参照と 10〜38 % 違った。
/// ここでは Q ごとに、実際に重なる入射 K の矩形に最大 3×3 の節点を置き、節点では脚 (始状態 → 終状態の散乱因子の表) の積で核を正確に作り、
/// entry の重みは二次の補間の係数を四近傍の係数へ掛けて縮約に入れる (核そのものを entry ごとに補間した値と同じ)</summary>
public partial class BetheMethod
{
    /// <summary>261208Cl 追加: 環状検出器の TDS の核の形。RunSTEM の受理のときに 1 度読む (実行中の切替は効かない)。
    /// Local のとき、環境変数 RECIPRO_STEM_TDS_NONLOCAL=1 があれば ResearchMidpoint (従来の研究用の口と同じ)</summary>
    public StemTdsDetectorModel StemTdsDetector { get; set; }

    /// <summary>261208Cl 追加 (試験専用、既定 null): 設定すると、DirectionQuadratic の走行で Q = 0 の各入射 k について、
    /// 補間しない核 (direct = true) と実際に使った核 (direct = false) を N² 個 (列優先) で同期して渡す。結果には TDS の像のクリップ前の値も載る</summary>
    internal Action<int, bool, Complex[]> StemDetectorQ0Observer { get; set; }

    /// <summary>261208Cl 追加: 方向別の核の終状態の求積 (θ は環の中の Gauss–Legendre、φ は一様な中点)</summary>
    internal const int StemDetectorThetaNodes = 12, StemDetectorPhiNodes = 24;

    /// <summary>261208Cl 追加: DirectionQuadratic は全スライスの透過係数を物化する経路で縮約する。その量の上限 [byte]</summary>
    internal const long StemDetectorTcSliceByteLimit = 2L << 30;

    /// <summary>261208Cl 追加: 受理のときの核の形の解決 (Local で研究用の環境変数があれば ResearchMidpoint)</summary>
    private static StemTdsDetectorModel ResolveStemDetector(StemTdsDetectorModel requested)
        => requested == StemTdsDetectorModel.Local && Environment.GetEnvironmentVariable("RECIPRO_STEM_TDS_NONLOCAL") == "1" ? StemTdsDetectorModel.ResearchMidpoint : requested;

    /// <summary>261208Cl 追加: DirectionQuadratic を受け付けない理由 (受け付けるなら null)。伝播の前に、受理のときに確かめる</summary>
    private string StemDetectorUnsupportedReason()
    {
        const string head = "STEM DirectionQuadratic detector kernel: ";
        if (!EigenEnabled) return head + "requires the native helpers (Crystallography.Native)";
        if (BackscatterSourceScaleForResearch != null) return head + "cannot be combined with BackscatterSourceScaleForResearch";
        if (StemDepthResearchHook != null) return head + "cannot be combined with StemDepthResearchHook";
        foreach (var name in (string[])["RECIPRO_STEM_ALLSLICE", "RECIPRO_STEM_USTREAM", "RECIPRO_STEM_TDS_ZPHASE"])
            if (Environment.GetEnvironmentVariable(name) == "0") return head + $"cannot be combined with {name}=0";
        foreach (var atoms in Crystal.Atoms)
        {
            var dsf = atoms.Dsf;
            if (atoms.Occ == 0 || dsf.IsZero || dsf.UseIso) continue;
            foreach (var atom in atoms.Atom)
                if (double.IsNaN(StemDetectorIsotropicU(Crystal, dsf, atom)))
                    return head + $"supports isotropic displacement parameters only (atom {atoms.Label} is anisotropic)";
        }
        return null;
    }

    /// <summary>261208Cl 追加: 異方性の表記の原子の変位テンソルが、デカルトで等方ならその値 U [nm²]、等方でなければ NaN</summary>
    private static double StemDetectorIsotropicU(Crystal c, DiffuseScatteringFactor dsf, Vector3D atom)
    {
        var u = TensorAbsorption.CartesianU(c, dsf, atom);
        double iso = (u[0, 0] + u[1, 1] + u[2, 2]) / 3, dev = 0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                dev = Math.Max(dev, Math.Abs(u[i, j] - (i == j ? iso : 0)));
        return double.IsFinite(iso) && dev <= 1e-10 * Math.Abs(iso) ? iso : double.NaN;
    }

    /// <summary>261208Cl 追加: 一走行の方向別の核の基底 (終状態の節点と重み、元素ごとの散乱因子、席の組の位相の因数)。
    /// 座標は実験室 (入射は −z)、nm⁻¹。終状態と始状態は、真空の入射の先端を原点に +z へ kᵥ ずらした相対の座標で持つ (大きな数の引き算を避ける)</summary>
    private sealed class StemDetectorBasis
    {
        public readonly int N, L, LPad, GroupCount;
        public readonly double Kv;
        private readonly double coeff;
        private readonly double[] fx, fy, fz, sw; // 終状態 k_f + (0, 0, kᵥ) と √w (長さ LPad、L から先は 0)
        private readonly double[] gx, gy, gz; // ビームの実験室の成分
        private readonly (int H, int K, int L)[] hkl;
        private readonly Element[] elements;
        private readonly AbsorptionElasticModel model;
        public long Bytes { get; }

        private sealed class Element { public AtomStatic.ES Es; public Group[] Groups; }
        private sealed class Group { public double C; public Vector3D[] R; public double[] Occ; public Complex[] E; } // C = −2π²U、E[s·N + i] = exp(−2πi h_i·r_s)

        public StemDetectorBasis(Crystal crystal, ElasticIonModel ion, AbsorptionElasticModel model, double kV, Beam[] beams, double inner, double outer,
            int nTheta = StemDetectorThetaNodes, int nPhi = StemDetectorPhiNodes)
        {
            this.model = model;
            N = beams.Length;
            Kv = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV);
            var gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
            coeff = gamma * gamma * Kv * 0.005 / (Math.PI * crystal.Volume); // FactorImaginaryAnnular の γk₀/2·0.01 と getU の γ/(πV)

            L = nTheta * nPhi;
            int vc = Vector<double>.Count;
            LPad = (L + vc - 1) / vc * vc;
            (fx, fy, fz, sw) = (new double[LPad], new double[LPad], new double[LPad], new double[LPad]);
            var rule = new GaussLegendreRule(inner, outer, nTheta);
            for (int t = 0; t < nTheta; t++)
            {
                double θ = rule.Abscissas[t], half = Math.Sin(θ / 2);
                var (sinθ, _) = Math.SinCos(θ);
                for (int p = 0; p < nPhi; p++)
                {
                    var (sinφ, cosφ) = Math.SinCos(2 * Math.PI * (p + 0.5) / nPhi);
                    int l = t * nPhi + p;
                    (fx[l], fy[l], fz[l]) = (Kv * sinθ * cosφ, Kv * sinθ * sinφ, 2 * Kv * half * half); // kᵥ(1 − cosθ)
                    sw[l] = Math.Sqrt(rule.Weights[t] * sinθ * 2 * Math.PI / nPhi);
                }
            }
            (gx, gy, gz) = (new double[N], new double[N], new double[N]);
            hkl = new (int, int, int)[N];
            for (int i = 0; i < N; i++) (gx[i], gy[i], gz[i], hkl[i]) = (beams[i].Vec.X, beams[i].Vec.Y, beams[i].Vec.Z, beams[i].Index);

            // 席の組: 元素 (Z・イオンのエントリ) と U が同じ席をまとめる (U = 0・占有率 0 の席は吸収 0 なので入れない。getU と同じ規則)
            var map = new List<(int Z, int Sub, double U, List<(Vector3D R, double Occ)> Sites)>();
            foreach (var atoms in crystal.Atoms)
            {
                var dsf = atoms.Dsf;
                if (atoms.Occ == 0 || dsf.IsZero) continue;
                int sub = ion == ElasticIonModel.Neutral ? 0 : atoms.SubNumberElectron;
                foreach (var atom in atoms.Atom)
                {
                    double u = dsf.UseIso ? dsf.Biso / (8 * Math.PI * Math.PI) : StemDetectorIsotropicU(crystal, dsf, atom);
                    if (double.IsNaN(u)) throw new NotSupportedException("STEM DirectionQuadratic detector kernel: anisotropic displacement parameters are not supported");
                    if (!(u > 0)) continue;
                    var k = map.FindIndex(x => x.Z == atoms.AtomicNumber && x.Sub == sub && x.U == u);
                    if (k < 0) { map.Add((atoms.AtomicNumber, sub, u, [])); k = map.Count - 1; }
                    map[k].Sites.Add((atom, atoms.Occ));
                }
            }
            elements = [.. map.GroupBy(x => (x.Z, x.Sub)).Select(g => new Element
            {
                Es = AtomStatic.ElectronScatteringPeng[g.Key.Z][g.Key.Sub],
                Groups = [.. g.Select(x =>
                {
                    var e = new Complex[x.Sites.Count * N];
                    for (int s = 0; s < x.Sites.Count; s++)
                        for (int i = 0; i < N; i++)
                            e[s * N + i] = Complex.Exp(-2 * Math.PI * Complex.ImaginaryOne * (x.Sites[s].R * hkl[i]));
                    return new Group { C = -2 * Math.PI * Math.PI * x.U, R = [.. x.Sites.Select(s => s.R)], Occ = [.. x.Sites.Select(s => s.Occ)], E = e };
                })]
            })];
            GroupCount = elements.Sum(e => e.Groups.Length);
            Bytes = 8L * LPad * 4 + 8L * N * 3 + elements.Sum(e => e.Groups.Sum(g => 16L * g.E.Length + 32L * g.R.Length));
        }

        /// <summary>一つの Q・一つの worker の作業領域 (節点を 1 枚だけ持つ)</summary>
        public sealed class Scratch
        {
            public readonly Complex[] U, Phase;
            public readonly double[] A, B, A1, B0, AD1, BD0, RR1, RR0;
            public long Bytes { get; }
            public Scratch(StemDetectorBasis b)
            {
                long n2 = (long)b.N * b.N, nl = (long)b.N * b.LPad;
                U = new Complex[n2]; Phase = new Complex[n2 * b.GroupCount];
                (A, B) = (new double[n2], new double[n2]);
                (A1, B0, AD1, BD0, RR1, RR0) = (new double[nl], new double[nl], new double[nl], new double[nl], new double[nl], new double[nl]);
                Bytes = checked(16 * (n2 + n2 * b.GroupCount) + 8 * (2 * n2 + 6 * nl));
            }
        }

        /// <summary>Q の席の位相の因数 Σ_s occ_s exp[−2πi(q + h_i − h_j)·r_s] を組ごとに作る (列優先 i + j·N。符号は fillUq の共役の後と同じ最終の規約)</summary>
        public void PreparePhase((int H, int K, int L) q, Scratch s)
        {
            Array.Clear(s.Phase);
            int g0 = 0;
            foreach (var el in elements)
                foreach (var g in el.Groups)
                {
                    var phase = s.Phase.AsSpan(g0 * N * N, N * N);
                    for (int site = 0; site < g.R.Length; site++)
                    {
                        var w = g.Occ[site] * Complex.Exp(-2 * Math.PI * Complex.ImaginaryOne * (g.R[site] * q));
                        var e = g.E.AsSpan(site * N, N);
                        for (int j = 0; j < N; j++)
                        {
                            var cj = w * Complex.Conjugate(e[j]);
                            var col = phase.Slice(j * N, N);
                            for (int i = 0; i < N; i++) col[i] += e[i] * cj;
                        }
                    }
                    g0++;
                }
        }

        /// <summary>真空の入射 n(x, y) = (x, y, −√(kᵥ² − x² − y²)) の z を +kᵥ ずらした値 (= kᵥ − √…)。物理の範囲の外なら例外 (境の数 ulp の負だけ 0 へ)</summary>
        public double NzRel(double x, double y)
        {
            double r2 = x * x + y * y, s = Kv * Kv - r2;
            if (s < 0)
            {
                if (s < -1e-14 * Kv * Kv) throw new InvalidOperationException($"STEM DirectionQuadratic: incident ({x:g6}, {y:g6}) nm⁻¹ is outside the vacuum sphere");
                s = 0;
            }
            return r2 / (Kv + Math.Sqrt(s));
        }

        /// <summary>一つの K の節点で全部の (i, j) を上書きする: U[i + j·N] = coeff Σ_組 位相 × {χ(p₁ᵢ − p₀ⱼ)(T₁ᵀT₀)ᵢⱼ − [(χ(a)T₁)ᵀ(χ(b)T₀)]ᵢⱼ}。
        /// i は K+Q⊥ の側 (縮約で共役する側)、j は K の側。取り消されたら false</summary>
        public bool FillNode(double qx, double qy, double kx, double ky, Complex[] dest, Scratch s, Func<bool> cancelled)
        {
            Array.Clear(dest, 0, N * N);
            double x1 = kx + qx, y1 = ky + qy, z0 = NzRel(kx, ky), z1 = NzRel(x1, y1);
            double dnx = qx, dny = qy, dnz = z1 - z0; // n(K+Q⊥) − n(K)
            int g0 = 0;
            foreach (var el in elements)
            {
                if (cancelled()) return false;
                FillLeg(el.Es, x1, y1, z1, s.A1, s.RR1);
                FillLeg(el.Es, kx, ky, z0, s.B0, s.RR0);
                GemmTN(s.A1, s.B0, s.A);
                foreach (var g in el.Groups)
                {
                    if (cancelled()) return false;
                    Weight(s.A1, s.RR1, g.C, s.AD1);
                    Weight(s.B0, s.RR0, g.C, s.BD0);
                    GemmTN(s.AD1, s.BD0, s.B);
                    var phase = s.Phase.AsSpan(g0 * N * N, N * N);
                    for (int j = 0; j < N; j++)
                        for (int i = 0; i < N; i++)
                        {
                            double dx = dnx + gx[i] - gx[j], dy = dny + gy[i] - gy[j], dz = dnz + gz[i] - gz[j];
                            int ij = i + j * N;
                            dest[ij] += phase[ij] * (Math.Exp(g.C * (dx * dx + dy * dy + dz * dz)) * s.A[ij] - s.B[ij]);
                        }
                    g0++;
                }
            }
            for (int ij = 0; ij < N * N; ij++) dest[ij] *= coeff;
            return true;
        }

        /// <summary>脚: T[i, l] = √w_l f(|k_f − p_i|²/400) と |k_f − p_i|² (p_i = n(K) + g_i、相対の座標)。f は getU と同じ ElasticFactorWithTail (Å, s² は Å⁻²)</summary>
        private void FillLeg(AtomStatic.ES es, double px, double py, double pz, double[] leg, double[] rr)
        {
            for (int i = 0; i < N; i++)
            {
                double ax = px + gx[i], ay = py + gy[i], az = pz + gz[i];
                int o = i * LPad;
                for (int l = 0; l < L; l++)
                {
                    double dx = fx[l] - ax, dy = fy[l] - ay, dz = fz[l] - az, r = dx * dx + dy * dy + dz * dz;
                    rr[o + l] = r;
                    leg[o + l] = sw[l] * es.ElasticFactorWithTail(r / 400, true, model);
                }
                for (int l = L; l < LPad; l++) (rr[o + l], leg[o + l]) = (0, 0);
            }
        }

        private void Weight(double[] leg, double[] rr, double c, double[] dst)
        {
            for (int k = 0; k < leg.Length; k++) dst[k] = leg[k] * Math.Exp(c * rr[k]);
        }

        /// <summary>C[i + j·N] = Σ_l A[i, l] B[j, l] (A・B は行ごとに LPad の連続。2×2 の区画で SIMD)</summary>
        private void GemmTN(double[] a, double[] b, double[] c)
        {
            int vl = LPad / Vector<double>.Count;
            var va = MemoryMarshal.Cast<double, Vector<double>>(a.AsSpan());
            var vb = MemoryMarshal.Cast<double, Vector<double>>(b.AsSpan());
            int i = 0;
            for (; i + 1 < N; i += 2)
            {
                var a0 = va.Slice(i * vl, vl); var a1 = va.Slice((i + 1) * vl, vl);
                int j = 0;
                for (; j + 1 < N; j += 2)
                {
                    var b0 = vb.Slice(j * vl, vl); var b1 = vb.Slice((j + 1) * vl, vl);
                    Vector<double> s00 = default, s01 = default, s10 = default, s11 = default;
                    for (int k = 0; k < vl; k++)
                    {
                        s00 = Vector.FusedMultiplyAdd(a0[k], b0[k], s00); s01 = Vector.FusedMultiplyAdd(a0[k], b1[k], s01);
                        s10 = Vector.FusedMultiplyAdd(a1[k], b0[k], s10); s11 = Vector.FusedMultiplyAdd(a1[k], b1[k], s11);
                    }
                    c[i + j * N] = Vector.Sum(s00); c[i + (j + 1) * N] = Vector.Sum(s01);
                    c[i + 1 + j * N] = Vector.Sum(s10); c[i + 1 + (j + 1) * N] = Vector.Sum(s11);
                }
                for (; j < N; j++) { c[i + j * N] = Dot(a0, vb.Slice(j * vl, vl)); c[i + 1 + j * N] = Dot(a1, vb.Slice(j * vl, vl)); }
            }
            for (; i < N; i++)
                for (int j = 0; j < N; j++) c[i + j * N] = Dot(va.Slice(i * vl, vl), vb.Slice(j * vl, vl));
        }

        private static double Dot(ReadOnlySpan<Vector<double>> x, ReadOnlySpan<Vector<double>> y)
        {
            Vector<double> s = default;
            for (int k = 0; k < x.Length; k++) s = Vector.FusedMultiplyAdd(x[k], y[k], s);
            return Vector.Sum(s);
        }
    }

    /// <summary>261208Cl 追加 (試験専用): 方向別の核の一つの節点 (Q と入射の横成分 K [nm⁻¹]) を、全体の設定の模型で作る (列優先 i + j·N)</summary>
    internal Complex[] StemDetectorKernelForTests(double kV, Beam[] beams, Beam q, double kx, double ky, double inner, double outer,
        int nTheta = StemDetectorThetaNodes, int nPhi = StemDetectorPhiNodes)
    {
        var basis = new StemDetectorBasis(Crystal, _elasticIonModel, AbsorptionElasticModel, kV, beams, inner, outer, nTheta, nPhi);
        var s = new StemDetectorBasis.Scratch(basis);
        basis.PreparePhase(q.Index, s);
        var u = new Complex[beams.Length * beams.Length];
        basis.FillNode(q.Vec.X, q.Vec.Y, kx, ky, u, s, () => false);
        return u;
    }

    /// <summary>261208Cl 追加: 一つの Q の節点の計画。Nodes は節点の入射の横成分、W[n·E + e] は entry e の節点 n の重み (二次の補間、または直接のとき 0/1)</summary>
    private sealed record StemDetectorQPlan(bool Direct, (double X, double Y)[] Nodes, double[] W);

    /// <summary>261208Cl 追加: 二次の補間の一軸の重み (端・中点・端の 3 点)。幅が 10⁻¹² nm⁻¹ 未満なら中点 1 つ・重み 1</summary>
    internal static int StemDetectorAxis(double x, double a, double b, Span<double> nodes, Span<double> weights)
    {
        if (b - a < 1e-12) { nodes[0] = (a + b) / 2; weights[0] = 1; return 1; }
        double z = (2 * x - a - b) / (b - a);
        (nodes[0], nodes[1], nodes[2]) = (a, (a + b) / 2, b);
        (weights[0], weights[1], weights[2]) = (z * (z - 1) / 2, 1 - z * z, z * (z + 1) / 2);
        return 3;
    }

    /// <summary>261208Cl 追加: Q の節点の計画。実在する異なる K が節点の数以下、または矩形の節点 K・K+Q⊥ が真空の球の外に出るなら、実際の K で直接</summary>
    private static StemDetectorQPlan PlanStemDetectorQ(int[] entryK, PointD[] k_xy, double qx, double qy, StemDetectorBasis basis)
    {
        int E = entryK.Length;
        double loX = double.MaxValue, loY = double.MaxValue, hiX = double.MinValue, hiY = double.MinValue;
        var distinct = new List<(double X, double Y)>();
        var seen = new HashSet<(double, double)>();
        foreach (var k in entryK)
        {
            var p = k_xy[k];
            basis.NzRel(p.X, p.Y); basis.NzRel(p.X + qx, p.Y + qy); // 実際の K・K+Q⊥ が物理の範囲の外なら失敗
            (loX, hiX, loY, hiY) = (Math.Min(loX, p.X), Math.Max(hiX, p.X), Math.Min(loY, p.Y), Math.Max(hiY, p.Y));
            if (seen.Add((p.X, p.Y))) distinct.Add((p.X, p.Y));
        }
        Span<double> nx = stackalloc double[3], ny = stackalloc double[3], wx = stackalloc double[3], wy = stackalloc double[3];
        int cx = StemDetectorAxis(loX, loX, hiX, nx, wx), cy = StemDetectorAxis(loY, loY, hiY, ny, wy);
        bool direct = distinct.Count <= cx * cy;
        double kv2 = basis.Kv * basis.Kv;
        for (int a = 0; a < cx && !direct; a++)
            for (int b = 0; b < cy && !direct; b++)
                if (nx[a] * nx[a] + ny[b] * ny[b] >= kv2 || (nx[a] + qx) * (nx[a] + qx) + (ny[b] + qy) * (ny[b] + qy) >= kv2) direct = true;
        if (direct)
        {
            var w = new double[distinct.Count * E];
            var index = distinct.Select((p, i) => (p, i)).ToDictionary(x => x.p, x => x.i);
            for (int e = 0; e < E; e++) { var p = k_xy[entryK[e]]; w[index[(p.X, p.Y)] * E + e] = 1; }
            return new StemDetectorQPlan(true, [.. distinct], w);
        }
        else
        {
            var nodes = new (double, double)[cx * cy];
            var w = new double[cx * cy * E];
            for (int a = 0; a < cx; a++) for (int b = 0; b < cy; b++) nodes[a * cy + b] = (nx[a], ny[b]);
            for (int e = 0; e < E; e++)
            {
                var p = k_xy[entryK[e]];
                StemDetectorAxis(p.X, loX, hiX, nx, wx); StemDetectorAxis(p.Y, loY, hiY, ny, wy);
                for (int a = 0; a < cx; a++) for (int b = 0; b < cy; b++) w[(a * cy + b) * E + e] = wx[a] * wy[b];
            }
            return new StemDetectorQPlan(false, nodes, w);
        }
    }

    /// <summary>261208Cl 追加: 方向別の核の走行の記録</summary>
    private sealed class StemDetectorStats
    {
        public int InterpolatedQ, DirectQ, Nodes;
        public long WorkspaceBytes;
        public string Detail(int nTheta, int nPhi) => $"direction-quadratic detector kernel: θ GL{nTheta} × φ midpoint {nPhi}; {InterpolatedQ} Q interpolated (≤ 3×3 nodes), {DirectQ} Q evaluated directly, {Nodes} nodes; workspace {WorkspaceBytes / 1024.0:f0} KiB";
    }

    /// <summary>261208Cl 追加: DirectionQuadratic の TDS の q-major の縮約 (従来の AccumulateInelasticQ と同じ並び Q → (節点) → 厚さの区間 → スライス)。
    /// 節点ごとに重みゼロでない entry を詰め、四近傍の係数に節点の重みを掛けた TDS 専用の写しで既存の native の縮約を呼ぶ (元の qEntry の配列は EDX も読むので変えない)。
    /// 各節点のスライスの和に深さの重みを一度掛けて区間へ足し、全節点の後で 2π tStep/kᵥ を掛けて厚さの順に累積する</summary>
    private unsafe StemDetectorStats AccumulateStemDetectorDirectional(Beam[] beams, List<Beam> qList, PointD[] k_xy,
        int[][] qEntryK, int[][] qEntryN4, double[][] qEntryR4, Complex[][] qEntryLenz,
        Complex[][] tcSlice, int[] sliceOffset, double[][] thick, double[] tStep, double[] qN, Func<int, int, int, Complex> depthWeight,
        int dLen, double kvac, double inner, double outer, int maxParallel, Complex[,,] dst, Action<double> progress)
    {
        var pinned = pinnedRunSettings;
        var basis = new StemDetectorBasis(Crystal, pinned?.Ion ?? _elasticIonModel, pinned?.Absorption ?? AbsorptionElasticModel, AccVoltage, beams, inner, outer);
        int bLen = beams.Length, tLen = thick.Length;
        var stats = new StemDetectorStats();
        var observer = StemDetectorQ0Observer;
        var activeQ = qEntryK.Count(x => x is { Length: > 0 });
        int done = 0;
        Func<bool> cancelled = () => bwSTEM.CancellationPending;
        using var scratch = new ThreadLocal<StemDetectorBasis.Scratch>(() => new StemDetectorBasis.Scratch(basis), true);
        Parallel.For(0, qList.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxParallel) }, (q, state) =>
        {
            var entries = qEntryK[q];
            if (entries is not { Length: > 0 } || cancelled()) return;
            var s = scratch.Value;
            double qx = qList[q].Vec.X, qy = qList[q].Vec.Y;
            var plan = PlanStemDetectorQ(entries, k_xy, qx, qy, basis);
            basis.PreparePhase(qList[q].Index, s);
            int E = entries.Length;
            var seg = new Complex[tLen * dLen];
            var tmp = qN[q] != 0 ? new Complex[dLen] : null;
            var k = new int[E]; var n4 = new int[4 * E]; var r4 = new double[4 * E]; var lenz = new Complex[E * dLen];
            bool diag = observer != null && qList[q].Index == (0, 0, 0);
            var nodeCopies = diag && !plan.Direct ? new Complex[plan.Nodes.Length][] : null;
            for (int node = 0; node < plan.Nodes.Length; node++)
            {
                if (cancelled()) return;
                int cnt = 0;
                for (int e = 0; e < E; e++)
                {
                    var w = plan.W[node * E + e];
                    if (w == 0) continue;
                    k[cnt] = entries[e];
                    for (int m = 0; m < 4; m++) { n4[cnt * 4 + m] = qEntryN4[q][e * 4 + m]; r4[cnt * 4 + m] = qEntryR4[q][e * 4 + m] * w; }
                    Array.Copy(qEntryLenz[q], e * dLen, lenz, cnt * dLen, dLen);
                    cnt++;
                }
                if (cnt == 0) continue;
                var (kx, ky) = plan.Nodes[node];
                if (!basis.FillNode(qx, qy, kx, ky, s.U, s, cancelled)) return;
                Interlocked.Increment(ref stats.Nodes);
                if (nodeCopies != null) nodeCopies[node] = (Complex[])s.U.Clone();
                if (diag && plan.Direct) // 直接: 節点そのものが使った核 (この K の entry は 1 つ)
                    for (int c = 0; c < cnt; c++) { observer(k[c], true, s.U); observer(k[c], false, s.U); }
                for (int t = 0; t < tLen; t++)
                    for (int si = 0; si < thick[t].Length; si++)
                    {
                        if (tmp != null) Array.Clear(tmp);
                        fixed (Complex* _tc = tcSlice[sliceOffset[t] + si], _U = s.U, _seg = seg, _tmp = tmp, _lenz = lenz)
                        fixed (int* _k = k, _n4 = n4)
                        fixed (double* _r4 = r4)
                            NativeWrapper.STEM_InelasticQ(bLen, dLen, cnt, _U, _tc, _k, _n4, _r4, _lenz, tmp != null ? _tmp : _seg + t * dLen);
                        if (tmp != null)
                        {
                            var w = depthWeight(q, t, si);
                            for (int d = 0; d < dLen; d++) seg[t * dLen + d] += tmp[d] * w;
                        }
                    }
            }
            if (nodeCopies != null) // 補間: 診断の走行だけ、Q = 0 の各 k で補間しない核と補間した核を作り直して渡す
                for (int e = 0; e < E; e++)
                {
                    var p = k_xy[entries[e]];
                    var direct = new Complex[bLen * bLen];
                    if (!basis.FillNode(qx, qy, p.X, p.Y, direct, s, cancelled)) return;
                    observer(entries[e], true, direct);
                    var used = new Complex[bLen * bLen];
                    for (int node = 0; node < nodeCopies.Length; node++)
                    {
                        var w = plan.W[node * E + e];
                        if (w != 0 && nodeCopies[node] != null) for (int ij = 0; ij < used.Length; ij++) used[ij] += w * nodeCopies[node][ij];
                    }
                    observer(entries[e], false, used);
                }
            for (int t = 0; t < tLen; t++)
            {
                var c = 2 * Math.PI / kvac * tStep[t];
                for (int d = 0; d < dLen; d++)
                    dst[q, t, d] = seg[t * dLen + d] * c + (t > 0 ? dst[q, t - 1, d] : 0);
            }
            if (plan.Direct) Interlocked.Increment(ref stats.DirectQ); else Interlocked.Increment(ref stats.InterpolatedQ);
            if (Interlocked.Increment(ref done) % 4 == 0) progress((double)done / activeQ);
        });
        stats.WorkspaceBytes = basis.Bytes + scratch.Values.Sum(x => x.Bytes);
        return stats;
    }
}
