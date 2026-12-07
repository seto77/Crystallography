using MathNet.Numerics.Integration;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics; // 261208Cl 追加
using System.Runtime.Intrinsics.X86; // 261208Cl 追加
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
/// entry の重みは二次の補間の係数を四近傍の係数へ掛けて縮約に入れる (核そのものを entry ごとに補間した値と同じ)
/// 261208Cl 変更 (再設計): 節点の核を entry ごとに混ぜて一度だけ縮約し (縮約の回数は Local と同じ)、±Q の対で節点の核を共役転置で使い回し、
/// 脚の f(s) は表から引き、χ の指数は節点によらない表と節点の N・L 個の指数の積で作る。θ は GL8 (GL12 と同じ精度)</summary>
public partial class BetheMethod
{
    /// <summary>261208Cl 追加: 環状検出器の TDS の核の形。RunSTEM の受理のときに 1 度読む (実行中の切替は効かない)。
    /// Local のとき、環境変数 RECIPRO_STEM_TDS_NONLOCAL=1 があれば ResearchMidpoint (従来の研究用の口と同じ)</summary>
    public StemTdsDetectorModel StemTdsDetector { get; set; }

    /// <summary>261208Cl 追加 (試験専用、既定 null): 設定すると、DirectionQuadratic の走行で Q = 0 の各入射 k について、
    /// 補間しない核 (direct = true) と実際に使った核 (direct = false) を N² 個 (列優先) で同期して渡す。結果には TDS の像のクリップ前の値も載る</summary>
    internal Action<int, bool, Complex[]> StemDetectorQ0Observer { get; set; }

    /// <summary>261208Cl 追加: 方向別の核の終状態の求積 (θ は環の中の Gauss–Legendre、φ は一様な中点)</summary>
    // internal const int StemDetectorThetaNodes = 12, StemDetectorPhiNodes = 24; // 261208Cl 変更前
    // 261208Cl 変更: θ は GL8 で GL12 と同じ精度 (64×128 を参照に Si・Au、20/200 keV、40–120・64–200 mrad で 8×24 ≈ 12×24)。φ は 16 に減らすと約 3 倍悪くなるので 24 のまま
    internal const int StemDetectorThetaNodes = 8, StemDetectorPhiNodes = 24;

    /// <summary>261208Cl 追加: DirectionQuadratic は全スライスの透過係数を物化する経路で縮約する。その量の上限 [byte]</summary>
    internal const long StemDetectorTcSliceByteLimit = 2L << 30;

    /// <summary>261208Cl 追加 (試験専用): true なら脚の評価に AVX2 の道を使わずスカラーの道だけを使う</summary>
    internal static bool StemDetectorLegScalarForTests { get; set; }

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

        // private sealed class Element { public AtomStatic.ES Es; public Group[] Groups; } // 261208Cl 変更前
        private sealed class Element { public AtomStatic.ES Es; public FactorTable Table; public Group[] Groups; } // 261208Cl 変更: f(s) の表
        // private sealed class Group { public double C; public Vector3D[] R; public double[] Occ; public Complex[] E; } // C = −2π²U、E[s·N + i] = exp(−2πi h_i·r_s) // 261208Cl 変更前
        // 261208Cl 変更: 節点によらない指数の表を足す (Dg[i + j·N] = exp(C|g_i − g_j|²)、Ekg[i·LPad + l] = exp(C|k_f,l − g_i|²))。
        //  節点では exp(C|Δn + g_i − g_j|²)・exp(C|k_f − n − g_i|²) を、この表と節点の N 個・L 個の指数の積で作る (N²・N·L 個の指数を節点ごとに評価しない)
        private sealed class Group { public double C; public Vector3D[] R; public double[] Occ; public Complex[] E; public double[] Dg, Ekg; }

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

            // 261208Cl 追加: f(s) の表の範囲 [Å⁻¹] = (終状態の最大 + ビームの最大 + 入射の横成分の余裕 0.3 kᵥ)/20。外は直接評価
            double fMax = 0, gMax = 0;
            for (int l = 0; l < L; l++) fMax = Math.Max(fMax, Math.Sqrt(fx[l] * fx[l] + fy[l] * fy[l] + fz[l] * fz[l]));
            for (int i = 0; i < N; i++) gMax = Math.Max(gMax, Math.Sqrt(gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i]));
            double sMax = (fMax + gMax + 0.3 * Kv) / 20;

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
                Table = new FactorTable(AtomStatic.ElectronScatteringPeng[g.Key.Z][g.Key.Sub], model, sMax), // 261208Cl 追加
                Groups = [.. g.Select(x =>
                {
                    var e = new Complex[x.Sites.Count * N];
                    for (int s = 0; s < x.Sites.Count; s++)
                        for (int i = 0; i < N; i++)
                            e[s * N + i] = Complex.Exp(-2 * Math.PI * Complex.ImaginaryOne * (x.Sites[s].R * hkl[i]));
                    // return new Group { C = -2 * Math.PI * Math.PI * x.U, R = [.. x.Sites.Select(s => s.R)], Occ = [.. x.Sites.Select(s => s.Occ)], E = e }; // 261208Cl 変更前
                    double c = -2 * Math.PI * Math.PI * x.U;
                    var dg = new double[N * N];
                    for (int j = 0; j < N; j++)
                        for (int i = 0; i < N; i++)
                        {
                            double dx = gx[i] - gx[j], dy = gy[i] - gy[j], dz = gz[i] - gz[j];
                            dg[i + j * N] = Math.Exp(c * (dx * dx + dy * dy + dz * dz));
                        }
                    var ekg = new double[N * LPad];
                    for (int i = 0; i < N; i++)
                        for (int l = 0; l < L; l++)
                        {
                            double dx = fx[l] - gx[i], dy = fy[l] - gy[i], dz = fz[l] - gz[i];
                            ekg[i * LPad + l] = Math.Exp(c * (dx * dx + dy * dy + dz * dz));
                        }
                    return new Group { C = c, R = [.. x.Sites.Select(s => s.R)], Occ = [.. x.Sites.Select(s => s.Occ)], E = e, Dg = dg, Ekg = ekg };
                })]
            })];
            GroupCount = elements.Sum(e => e.Groups.Length);
            // Bytes = 8L * LPad * 4 + 8L * N * 3 + elements.Sum(e => e.Groups.Sum(g => 16L * g.E.Length + 32L * g.R.Length)); // 261208Cl 変更前
            Bytes = 8L * LPad * 4 + 8L * N * 3 + elements.Sum(e => e.Table.Bytes + e.Groups.Sum(g => 16L * g.E.Length + 32L * g.R.Length + 8L * (g.Dg.Length + g.Ekg.Length))); // 261208Cl 変更: 指数の表・f(s) の表
        }

        /// <summary>一つの Q・一つの worker の作業領域 (節点を 1 枚だけ持つ)</summary>
        public sealed class Scratch
        {
            public readonly Complex[] U, Phase;
            public readonly double[] A, B, A1, B0, AD1, BD0, RR1, RR0;
            // 261208Cl 追加: 節点の核 (補間の Q で最大 3×3 枚)・entry ごとに混ぜた核・指数の因数 (節点の N 個・L 個)
            public readonly Complex[][] NodeU;
            public readonly Complex[] UE;
            public readonly double[] Ei, Ej, El;
            public long Bytes { get; }
            public Scratch(StemDetectorBasis b)
            {
                long n2 = (long)b.N * b.N, nl = (long)b.N * b.LPad;
                U = new Complex[n2]; Phase = new Complex[n2 * b.GroupCount];
                (A, B) = (new double[n2], new double[n2]);
                (A1, B0, AD1, BD0, RR1, RR0) = (new double[nl], new double[nl], new double[nl], new double[nl], new double[nl], new double[nl]);
                // Bytes = checked(16 * (n2 + n2 * b.GroupCount) + 8 * (2 * n2 + 6 * nl)); // 261208Cl 変更前
                NodeU = new Complex[9][]; // 261208Cl 追加: 使う枚数だけ作る
                UE = new Complex[n2];
                (Ei, Ej, El) = (new double[b.N], new double[b.N], new double[b.LPad]);
                Bytes = checked(16 * (2 * n2 + n2 * b.GroupCount) + 8 * (2 * n2 + 6 * nl + 2 * b.N + b.LPad)); // 261208Cl 変更: 節点の核は使った枚数を AllocatedBytes で足す
            }

            /// <summary>261208Cl 追加: 節点の核の i 枚目 (無ければ作る)</summary>
            public Complex[] Node(int i) => NodeU[i] ??= new Complex[U.Length];

            /// <summary>261208Cl 追加: y 軸を畳んだ行の核 V_a (a = 0..2、無ければ作る)</summary>
            public Complex[] Row(int a) => RowU[a] ??= new Complex[U.Length];
            private readonly Complex[][] RowU = new Complex[3][];

            /// <summary>261208Cl 追加: 作った節点の核・行の核を含む全体の量 [byte]</summary>
            public long AllocatedBytes => Bytes + NodeU.Concat(RowU).Sum(x => x == null ? 0L : 16L * x.Length);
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
                // FillLeg(el.Es, x1, y1, z1, s.A1, s.RR1); // 261208Cl 変更前
                // FillLeg(el.Es, kx, ky, z0, s.B0, s.RR0);
                FillLeg(el.Table, x1, y1, z1, s.A1, s.RR1);
                FillLeg(el.Table, kx, ky, z0, s.B0, s.RR0);
                GemmTN(s.A1, s.B0, s.A);
                foreach (var g in el.Groups)
                {
                    if (cancelled()) return false;
                    // Weight(s.A1, s.RR1, g.C, s.AD1); // 261208Cl 変更前
                    // Weight(s.B0, s.RR0, g.C, s.BD0);
                    // 261208Cl 変更: exp(C|k_f − n − g_i|²) = Ekg[i, l]·exp(C|n|²)·exp(2C n·g_i)·exp(−2C n·k_f,l) (指数が大きすぎる節点は従来どおり直接)
                    if (!WeightFactored(s.A1, x1, y1, z1, g, s.AD1, s)) Weight(s.A1, s.RR1, g.C, s.AD1);
                    if (!WeightFactored(s.B0, kx, ky, z0, g, s.BD0, s)) Weight(s.B0, s.RR0, g.C, s.BD0);
                    GemmTN(s.AD1, s.BD0, s.B);
                    var phase = s.Phase.AsSpan(g0 * N * N, N * N);
                    // 261208Cl 変更: exp(C|Δn + g_i − g_j|²) = Dg[i, j]·exp(C|Δn|²)·exp(2C Δn·g_i)·exp(−2C Δn·g_j)
                    double c0 = g.C * (dnx * dnx + dny * dny + dnz * dnz), emax = 0;
                    for (int i = 0; i < N; i++)
                    {
                        double a = 2 * g.C * (dnx * gx[i] + dny * gy[i] + dnz * gz[i]);
                        emax = Math.Max(emax, Math.Abs(a));
                        (s.Ei[i], s.Ej[i]) = (a, -a);
                    }
                    if (2 * emax + Math.Abs(c0) < 600)
                    {
                        double e0 = Math.Exp(c0);
                        for (int i = 0; i < N; i++) (s.Ei[i], s.Ej[i]) = (e0 * Math.Exp(s.Ei[i]), Math.Exp(s.Ej[i]));
                        for (int j = 0; j < N; j++)
                        {
                            double ej = s.Ej[j];
                            int o = j * N;
                            for (int i = 0; i < N; i++)
                            {
                                int ij = o + i;
                                dest[ij] += phase[ij] * (g.Dg[ij] * s.Ei[i] * ej * s.A[ij] - s.B[ij]);
                            }
                        }
                    }
                    else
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
        // 261208Cl 変更: f は元素ごとの表 (FactorTable) から引く (旧: es.ElasticFactorWithTail(r / 400, true, model) を N·L 回)
        // private void FillLeg(AtomStatic.ES es, double px, double py, double pz, double[] leg, double[] rr)
        private void FillLeg(FactorTable table, double px, double py, double pz, double[] leg, double[] rr)
        {
            if (Avx2.IsSupported && !StemDetectorLegScalarForTests) { FillLegAvx2(table, px, py, pz, leg, rr); return; } // 261208Cl 追加
            ref double t0 = ref MemoryMarshal.GetArrayDataReference(table.Tab);
            double e1 = table.Edge1, i0 = table.Inv0;
            int n0 = table.Count0;
            for (int i = 0; i < N; i++)
            {
                double ax = px + gx[i], ay = py + gy[i], az = pz + gz[i];
                int o = i * LPad;
                for (int l = 0; l < L; l++)
                {
                    double dx = fx[l] - ax, dy = fy[l] - ay, dz = fz[l] - az, r = dx * dx + dy * dy + dz * dz;
                    rr[o + l] = r;
                    // leg[o + l] = sw[l] * es.ElasticFactorWithTail(r / 400, true, model); // 261208Cl 変更前
                    double sv = Math.Sqrt(r) * 0.05, f; // s = |k_f − p|/2 [nm⁻¹] → Å⁻¹
                    if (sv <= e1) // 表の最初の区画をここで引く (FactorTable.Eval と同じ式)
                    {
                        double x = sv * i0;
                        int k = (int)x;
                        if (k >= n0) k = n0 - 1;
                        double t = x - k, u = 1 - t;
                        ref double q = ref Unsafe.Add(ref t0, 2 * k);
                        f = (1 + 2 * t) * u * u * q + t * u * u * Unsafe.Add(ref q, 1) + t * t * (3 - 2 * t) * Unsafe.Add(ref q, 2) - t * t * u * Unsafe.Add(ref q, 3);
                    }
                    else f = table.Eval(sv);
                    leg[o + l] = sw[l] * f;
                }
                for (int l = L; l < LPad; l++) (rr[o + l], leg[o + l]) = (0, 0);
            }
        }

        /// <summary>261208Cl 追加: <see cref="FillLeg"/> の AVX2 の道。終状態 4 方向ずつ、区画は継ぎ目との比較で選び、Hermite の 4 つの値 (節点 k・k+1 の値と傾き) を gather で読む。
        /// 演算の順はスカラーの道と同じ (FMA にしない)。表の範囲の外 (s ≥ SMax) を含む 4 方向はスカラーの道で引く</summary>
        private unsafe void FillLegAvx2(FactorTable table, double px, double py, double pz, double[] leg, double[] rr)
        {
            int np = table.PieceCount, l4 = L & ~3;
            var half = Vector256.Create(0.05); var one = Vector256.Create(1.0); var two = Vector256.Create(2.0); var three = Vector256.Create(3.0);
            var e1 = Vector256.Create(table.Edge1); var sMax = Vector256.Create(table.SMax);
            fixed (double* tab = table.Tab, pfx = fx, pfy = fy, pfz = fz, psw = sw, pleg = leg, prr = rr)
                for (int i = 0; i < N; i++)
                {
                    double ax = px + gx[i], ay = py + gy[i], az = pz + gz[i];
                    var vax = Vector256.Create(ax); var vay = Vector256.Create(ay); var vaz = Vector256.Create(az);
                    int o = i * LPad, l = 0;
                    for (; l < l4; l += 4)
                    {
                        var dx = Avx.LoadVector256(pfx + l) - vax; var dy = Avx.LoadVector256(pfy + l) - vay; var dz = Avx.LoadVector256(pfz + l) - vaz;
                        var r = dx * dx + dy * dy + dz * dz;
                        Avx.Store(prr + o + l, r);
                        var sv = Avx.Sqrt(r) * half;
                        if (Avx.MoveMask(Avx.And(Avx.CompareGreaterThan(sv, e1), Avx.CompareGreaterThanOrEqual(sv, sMax))) != 0)
                        {
                            for (int j = l; j < l + 4; j++) prr[o + j] = LegScalar(table, ax, ay, az, j, out pleg[o + j]);
                            continue;
                        }
                        Vector256<double> start = Vector256<double>.Zero, inv = Vector256.Create(table.Inv[0]), off = Vector256.Create((double)table.Off[0]), last = Vector256.Create((double)(table.Count[0] - 1));
                        for (int p = 1; p < np; p++) // 継ぎ目を越えた方向は右の区画 (継ぎ目ちょうどは左。スカラーの道と同じ)
                        {
                            var m = Avx.CompareGreaterThan(sv, Vector256.Create(table.Edge[p]));
                            start = Avx.BlendVariable(start, Vector256.Create(table.Edge[p]), m);
                            inv = Avx.BlendVariable(inv, Vector256.Create(table.Inv[p]), m);
                            off = Avx.BlendVariable(off, Vector256.Create((double)table.Off[p]), m);
                            last = Avx.BlendVariable(last, Vector256.Create((double)(table.Count[p] - 1)), m);
                        }
                        var x = (sv - start) * inv;
                        var k = Avx.Min(Avx.RoundToZero(x), last);
                        var t = x - k; var u = one - t;
                        var idx = Avx.ConvertToVector128Int32WithTruncation((off + k) * two);
                        var q0 = Avx2.GatherVector256(tab, idx, 8); var q1 = Avx2.GatherVector256(tab + 1, idx, 8);
                        var q2 = Avx2.GatherVector256(tab + 2, idx, 8); var q3 = Avx2.GatherVector256(tab + 3, idx, 8);
                        var f = (one + two * t) * u * u * q0 + t * u * u * q1 + t * t * (three - two * t) * q2 - t * t * u * q3;
                        Avx.Store(pleg + o + l, Avx.LoadVector256(psw + l) * f);
                    }
                    for (; l < L; l++) prr[o + l] = LegScalar(table, ax, ay, az, l, out pleg[o + l]);
                    for (; l < LPad; l++) (prr[o + l], pleg[o + l]) = (0, 0);
                }
        }

        /// <summary>261208Cl 追加: 脚の一つの値 (<see cref="FillLeg"/> のスカラーの道と同じ式)。|k_f − p|² を返し、√w f を leg に</summary>
        private double LegScalar(FactorTable table, double ax, double ay, double az, int l, out double leg)
        {
            double dx = fx[l] - ax, dy = fy[l] - ay, dz = fz[l] - az, r = dx * dx + dy * dy + dz * dz;
            double sv = Math.Sqrt(r) * 0.05;
            leg = sw[l] * table.Eval(sv);
            return r;
        }

        /// <summary>261208Cl 追加: 弾性散乱因子 f(s) [Å] (s [Å⁻¹]、getU と同じ ElasticFactorWithTail) の表。継ぎ目 (テールの接続・TemariHybrid の切替・クランプ) で区画に分け、
        /// 区画ごとに等間隔の値と傾き (区画の内側の差分) で三次 Hermite 補間する。継ぎ目の s は左の区画 (getU の s² ≤ 境の判定と同じ側)。表の範囲の外は直接評価</summary>
        internal sealed class FactorTable
        {
            private readonly AtomStatic.ES es;
            private readonly AbsorptionElasticModel model;
            private readonly double[] edge, inv, step;
            public readonly double[] Tab; // 値と傾き×刻みを交互に (節点 k の値が Tab[2(off + k)])
            private readonly int[] off, count;
            public readonly double Edge1, Inv0; // 最初の区画 [0, Edge1] の速い道 (呼び手がインラインで引く)
            public readonly int Count0;
            public readonly double SMax;
            // 261208Cl 追加: AVX2 の道の読み口 (区画 p の左端・刻みの逆数・最初の節点・刻みの数)
            public int PieceCount => inv.Length;
            public double[] Edge => edge;
            public double[] Inv => inv;
            public int[] Off => off;
            public int[] Count => count;
            public long Bytes => 8L * (Tab.Length + 4 * edge.Length);

            public FactorTable(AtomStatic.ES es, AbsorptionElasticModel model, double sMax, double h = 1e-3)
            {
                (this.es, this.model, SMax) = (es, model, sMax);
                var e = new List<double> { 0 };
                e.AddRange(es.KinkPoints.Where(k => k > 0 && k < sMax));
                e.Add(sMax);
                edge = [.. e];
                int np = edge.Length - 1;
                (inv, step, off, count) = (new double[np], new double[np], new int[np], new int[np]);
                var v = new List<double>();
                for (int p = 0; p < np; p++)
                {
                    double a = edge[p], b = edge[p + 1];
                    int n = Math.Max(2, (int)Math.Ceiling((b - a) / h));
                    (step[p], inv[p], off[p], count[p]) = ((b - a) / n, n / (b - a), v.Count / 2, n);
                    double hh = step[p], lo = a + 1e-12 * Math.Max(1, a), hi = b, dl = 1e-3 * hh; // 左端は区画の内側の極限 (継ぎ目の跳びの右側)
                    for (int k = 0; k <= n; k++)
                    {
                        double s = Math.Clamp(a + k * hh, lo, hi);
                        double s0 = Math.Max(lo, s - dl), s1 = Math.Min(hi, s + dl);
                        v.Add(F(s));
                        v.Add((F(s1) - F(s0)) / (s1 - s0) * hh); // 傾き × 刻み (Hermite の基底の規格)
                    }
                }
                Tab = [.. v];
                (Edge1, Inv0, Count0) = (edge[1], inv[0], count[0]);
            }

            private double F(double s) => es.ElasticFactorWithTail(s * s, true, model);

            public double Eval(double s)
            {
                int p = 0;
                double x;
                if (s <= Edge1) x = s * Inv0; // 最初の区画 (前方の散乱。ほとんどがここ)
                else
                {
                    if (s >= SMax) return F(s);
                    while (p < inv.Length - 1 && s > edge[p + 1]) p++;
                    x = (s - edge[p]) * inv[p];
                }
                int k = (int)x, n = p == 0 ? Count0 : count[p];
                if (k >= n) k = n - 1;
                double t = x - k, u = 1 - t;
                int o = 2 * (off[p] + k);
                return (1 + 2 * t) * u * u * Tab[o] + t * u * u * Tab[o + 1] + t * t * (3 - 2 * t) * Tab[o + 2] - t * t * u * Tab[o + 3];
            }
        }

        private void Weight(double[] leg, double[] rr, double c, double[] dst)
        {
            for (int k = 0; k < leg.Length; k++) dst[k] = leg[k] * Math.Exp(c * rr[k]);
        }

        /// <summary>261208Cl 追加: dst[i, l] = leg[i, l]·exp(C|k_f,l − n − g_i|²) を節点によらない表 Ekg と節点の N 個・L 個の指数の積で作る。
        /// 指数の和が大きすぎて積の桁が崩れうる節点は false (呼び手が従来の直接の評価へ)</summary>
        private bool WeightFactored(double[] leg, double nx, double ny, double nz, Group g, double[] dst, Scratch s)
        {
            double c = g.C, c0 = c * (nx * nx + ny * ny + nz * nz), ei = 0, el = 0;
            for (int i = 0; i < N; i++) { s.Ei[i] = 2 * c * (nx * gx[i] + ny * gy[i] + nz * gz[i]); ei = Math.Max(ei, Math.Abs(s.Ei[i])); }
            for (int l = 0; l < L; l++) { s.El[l] = -2 * c * (nx * fx[l] + ny * fy[l] + nz * fz[l]); el = Math.Max(el, Math.Abs(s.El[l])); }
            if (ei + el + Math.Abs(c0) >= 600) return false;
            double e0 = Math.Exp(c0);
            for (int i = 0; i < N; i++) s.Ei[i] = e0 * Math.Exp(s.Ei[i]);
            for (int l = 0; l < L; l++) s.El[l] = Math.Exp(s.El[l]);
            for (int l = L; l < LPad; l++) s.El[l] = 0;
            var vel = MemoryMarshal.Cast<double, Vector<double>>(s.El.AsSpan());
            int vl = LPad / Vector<double>.Count;
            for (int i = 0; i < N; i++)
            {
                var vleg = MemoryMarshal.Cast<double, Vector<double>>(leg.AsSpan(i * LPad, LPad));
                var vek = MemoryMarshal.Cast<double, Vector<double>>(g.Ekg.AsSpan(i * LPad, LPad));
                var vdst = MemoryMarshal.Cast<double, Vector<double>>(dst.AsSpan(i * LPad, LPad));
                var a = new Vector<double>(s.Ei[i]);
                for (int k = 0; k < vl; k++) vdst[k] = vleg[k] * vek[k] * vel[k] * a;
            }
            return true;
        }

        /// <summary>C[i + j·N] = Σ_l A[i, l] B[j, l] (A・B は行ごとに LPad の連続。2×2 の区画で SIMD)</summary>
        private void GemmTN(double[] a, double[] b, double[] c)
        {
            int vl = LPad / Vector<double>.Count;
            var va = MemoryMarshal.Cast<double, Vector<double>>(a.AsSpan());
            var vb = MemoryMarshal.Cast<double, Vector<double>>(b.AsSpan());
            int i = 0;
            for (; i + 3 < N; i += 4) // 261208Cl 追加: 4×2 の区画 (8 本の累積、読み 6 本で積和 8 本)
            {
                var a0 = va.Slice(i * vl, vl); var a1 = va.Slice((i + 1) * vl, vl); var a2 = va.Slice((i + 2) * vl, vl); var a3 = va.Slice((i + 3) * vl, vl);
                int j = 0;
                for (; j + 1 < N; j += 2)
                {
                    var b0 = vb.Slice(j * vl, vl); var b1 = vb.Slice((j + 1) * vl, vl);
                    Vector<double> s00 = default, s01 = default, s10 = default, s11 = default, s20 = default, s21 = default, s30 = default, s31 = default;
                    for (int k = 0; k < vl; k++)
                    {
                        var x0 = b0[k]; var x1 = b1[k];
                        s00 = Vector.FusedMultiplyAdd(a0[k], x0, s00); s01 = Vector.FusedMultiplyAdd(a0[k], x1, s01);
                        s10 = Vector.FusedMultiplyAdd(a1[k], x0, s10); s11 = Vector.FusedMultiplyAdd(a1[k], x1, s11);
                        s20 = Vector.FusedMultiplyAdd(a2[k], x0, s20); s21 = Vector.FusedMultiplyAdd(a2[k], x1, s21);
                        s30 = Vector.FusedMultiplyAdd(a3[k], x0, s30); s31 = Vector.FusedMultiplyAdd(a3[k], x1, s31);
                    }
                    c[i + j * N] = Vector.Sum(s00); c[i + (j + 1) * N] = Vector.Sum(s01);
                    c[i + 1 + j * N] = Vector.Sum(s10); c[i + 1 + (j + 1) * N] = Vector.Sum(s11);
                    c[i + 2 + j * N] = Vector.Sum(s20); c[i + 2 + (j + 1) * N] = Vector.Sum(s21);
                    c[i + 3 + j * N] = Vector.Sum(s30); c[i + 3 + (j + 1) * N] = Vector.Sum(s31);
                }
                for (; j < N; j++)
                {
                    var bj = vb.Slice(j * vl, vl);
                    c[i + j * N] = Dot(a0, bj); c[i + 1 + j * N] = Dot(a1, bj); c[i + 2 + j * N] = Dot(a2, bj); c[i + 3 + j * N] = Dot(a3, bj);
                }
            }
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

    /// <summary>261208Cl 追加 (試験専用): f(s) の表と直接評価の差の最大 (|差| / f(0))。s は [0, sMax·1.05] を細かく (継ぎ目の両側も) 調べる</summary>
    internal static double StemDetectorFactorTableMaxError(int z, AbsorptionElasticModel model, double sMax)
    {
        var es = AtomStatic.ElectronScatteringPeng[z][0];
        var table = new StemDetectorBasis.FactorTable(es, model, sMax);
        double f0 = es.ElasticFactorWithTail(0, true, model), err = 0;
        var probes = Enumerable.Range(0, 200001).Select(i => sMax * 1.05 * i / 200000.0)
            .Concat(es.KinkPoints.SelectMany(k => new[] { k, k * (1 - 1e-9), k * (1 + 1e-9) }));
        foreach (var s in probes)
            err = Math.Max(err, Math.Abs(table.Eval(s) - es.ElasticFactorWithTail(s * s, true, model)) / f0);
        return err;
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

    // 261208Cl 変更前 (節点ごとに縮約した版。再設計で下の版へ置き換え):
    ///// <summary>261208Cl 追加: DirectionQuadratic の TDS の q-major の縮約 (従来の AccumulateInelasticQ と同じ並び Q → (節点) → 厚さの区間 → スライス)。
    ///// 節点ごとに重みゼロでない entry を詰め、四近傍の係数に節点の重みを掛けた TDS 専用の写しで既存の native の縮約を呼ぶ (元の qEntry の配列は EDX も読むので変えない)。
    ///// 各節点のスライスの和に深さの重みを一度掛けて区間へ足し、全節点の後で 2π tStep/kᵥ を掛けて厚さの順に累積する</summary>
    //private unsafe StemDetectorStats AccumulateStemDetectorDirectional(Beam[] beams, List<Beam> qList, PointD[] k_xy,
    //    int[][] qEntryK, int[][] qEntryN4, double[][] qEntryR4, Complex[][] qEntryLenz,
    //    Complex[][] tcSlice, int[] sliceOffset, double[][] thick, double[] tStep, double[] qN, Func<int, int, int, Complex> depthWeight,
    //    int dLen, double kvac, double inner, double outer, int maxParallel, Complex[,,] dst, Action<double> progress)
    //{
    //    var pinned = pinnedRunSettings;
    //    var basis = new StemDetectorBasis(Crystal, pinned?.Ion ?? _elasticIonModel, pinned?.Absorption ?? AbsorptionElasticModel, AccVoltage, beams, inner, outer);
    //    int bLen = beams.Length, tLen = thick.Length;
    //    var stats = new StemDetectorStats();
    //    var observer = StemDetectorQ0Observer;
    //    var activeQ = qEntryK.Count(x => x is { Length: > 0 });
    //    int done = 0;
    //    Func<bool> cancelled = () => bwSTEM.CancellationPending;
    //    using var scratch = new ThreadLocal<StemDetectorBasis.Scratch>(() => new StemDetectorBasis.Scratch(basis), true);
    //    Parallel.For(0, qList.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxParallel) }, (q, state) =>
    //    {
    //        var entries = qEntryK[q];
    //        if (entries is not { Length: > 0 } || cancelled()) return;
    //        var s = scratch.Value;
    //        double qx = qList[q].Vec.X, qy = qList[q].Vec.Y;
    //        var plan = PlanStemDetectorQ(entries, k_xy, qx, qy, basis);
    //        basis.PreparePhase(qList[q].Index, s);
    //        int E = entries.Length;
    //        var seg = new Complex[tLen * dLen];
    //        var tmp = qN[q] != 0 ? new Complex[dLen] : null;
    //        var k = new int[E]; var n4 = new int[4 * E]; var r4 = new double[4 * E]; var lenz = new Complex[E * dLen];
    //        bool diag = observer != null && qList[q].Index == (0, 0, 0);
    //        var nodeCopies = diag && !plan.Direct ? new Complex[plan.Nodes.Length][] : null;
    //        for (int node = 0; node < plan.Nodes.Length; node++)
    //        {
    //            if (cancelled()) return;
    //            int cnt = 0;
    //            for (int e = 0; e < E; e++)
    //            {
    //                var w = plan.W[node * E + e];
    //                if (w == 0) continue;
    //                k[cnt] = entries[e];
    //                for (int m = 0; m < 4; m++) { n4[cnt * 4 + m] = qEntryN4[q][e * 4 + m]; r4[cnt * 4 + m] = qEntryR4[q][e * 4 + m] * w; }
    //                Array.Copy(qEntryLenz[q], e * dLen, lenz, cnt * dLen, dLen);
    //                cnt++;
    //            }
    //            if (cnt == 0) continue;
    //            var (kx, ky) = plan.Nodes[node];
    //            if (!basis.FillNode(qx, qy, kx, ky, s.U, s, cancelled)) return;
    //            Interlocked.Increment(ref stats.Nodes);
    //            if (nodeCopies != null) nodeCopies[node] = (Complex[])s.U.Clone();
    //            if (diag && plan.Direct) // 直接: 節点そのものが使った核 (この K の entry は 1 つ)
    //                for (int c = 0; c < cnt; c++) { observer(k[c], true, s.U); observer(k[c], false, s.U); }
    //            for (int t = 0; t < tLen; t++)
    //                for (int si = 0; si < thick[t].Length; si++)
    //                {
    //                    if (tmp != null) Array.Clear(tmp);
    //                    fixed (Complex* _tc = tcSlice[sliceOffset[t] + si], _U = s.U, _seg = seg, _tmp = tmp, _lenz = lenz)
    //                    fixed (int* _k = k, _n4 = n4)
    //                    fixed (double* _r4 = r4)
    //                        NativeWrapper.STEM_InelasticQ(bLen, dLen, cnt, _U, _tc, _k, _n4, _r4, _lenz, tmp != null ? _tmp : _seg + t * dLen);
    //                    if (tmp != null)
    //                    {
    //                        var w = depthWeight(q, t, si);
    //                        for (int d = 0; d < dLen; d++) seg[t * dLen + d] += tmp[d] * w;
    //                    }
    //                }
    //        }
    //        if (nodeCopies != null) // 補間: 診断の走行だけ、Q = 0 の各 k で補間しない核と補間した核を作り直して渡す
    //            for (int e = 0; e < E; e++)
    //            {
    //                var p = k_xy[entries[e]];
    //                var direct = new Complex[bLen * bLen];
    //                if (!basis.FillNode(qx, qy, p.X, p.Y, direct, s, cancelled)) return;
    //                observer(entries[e], true, direct);
    //                var used = new Complex[bLen * bLen];
    //                for (int node = 0; node < nodeCopies.Length; node++)
    //                {
    //                    var w = plan.W[node * E + e];
    //                    if (w != 0 && nodeCopies[node] != null) for (int ij = 0; ij < used.Length; ij++) used[ij] += w * nodeCopies[node][ij];
    //                }
    //                observer(entries[e], false, used);
    //            }
    //        for (int t = 0; t < tLen; t++)
    //        {
    //            var c = 2 * Math.PI / kvac * tStep[t];
    //            for (int d = 0; d < dLen; d++)
    //                dst[q, t, d] = seg[t * dLen + d] * c + (t > 0 ? dst[q, t - 1, d] : 0);
    //        }
    //        if (plan.Direct) Interlocked.Increment(ref stats.DirectQ); else Interlocked.Increment(ref stats.InterpolatedQ);
    //        if (Interlocked.Increment(ref done) % 4 == 0) progress((double)done / activeQ);
    //    });
    //    stats.WorkspaceBytes = basis.Bytes + scratch.Values.Sum(x => x.Bytes);
    //    return stats;
    //}

    /// <summary>261208Cl 追加: 点の組 (Q の側の入射の横成分) の外接矩形に ≤ 3×3 の二次の節点を置く。異なる点の数が節点の数以下、
    /// または節点の K・K+Q⊥ が真空の球の外なら null (呼び手は直接へ)。節点 n = a·Cy + b の点 e の重みは WX[a·P + e]·WY[b·P + e]</summary>
    private static ((double X, double Y)[] Nodes, int Cx, int Cy, double[] WX, double[] WY)? PlanStemDetectorBox(IReadOnlyList<(double X, double Y)> pts, double qx, double qy, StemDetectorBasis basis)
    {
        int P = pts.Count;
        double loX = double.MaxValue, loY = double.MaxValue, hiX = double.MinValue, hiY = double.MinValue;
        var seen = new HashSet<(double, double)>();
        foreach (var (x, y) in pts)
        {
            basis.NzRel(x, y); basis.NzRel(x + qx, y + qy); // 実際の K・K+Q⊥ が物理の範囲の外なら失敗
            (loX, hiX, loY, hiY) = (Math.Min(loX, x), Math.Max(hiX, x), Math.Min(loY, y), Math.Max(hiY, y));
            seen.Add((x, y));
        }
        Span<double> nx = stackalloc double[3], ny = stackalloc double[3], wx = stackalloc double[3], wy = stackalloc double[3];
        int cx = StemDetectorAxis(loX, loX, hiX, nx, wx), cy = StemDetectorAxis(loY, loY, hiY, ny, wy);
        if (seen.Count <= cx * cy) return null;
        double kv2 = basis.Kv * basis.Kv;
        for (int a = 0; a < cx; a++)
            for (int b = 0; b < cy; b++)
                if (nx[a] * nx[a] + ny[b] * ny[b] >= kv2 || (nx[a] + qx) * (nx[a] + qx) + (ny[b] + qy) * (ny[b] + qy) >= kv2) return null;
        var nodes = new (double, double)[cx * cy];
        var WX = new double[cx * P]; var WY = new double[cy * P];
        for (int a = 0; a < cx; a++) for (int b = 0; b < cy; b++) nodes[a * cy + b] = (nx[a], ny[b]);
        for (int e = 0; e < P; e++)
        {
            StemDetectorAxis(pts[e].X, loX, hiX, nx, wx); StemDetectorAxis(pts[e].Y, loY, hiY, ny, wy);
            for (int a = 0; a < cx; a++) WX[a * P + e] = wx[a];
            for (int b = 0; b < cy; b++) WY[b * P + e] = wy[b];
        }
        return (nodes, cx, cy, WX, WY);
    }

    /// <summary>261208Cl 追加 (再設計): DirectionQuadratic の TDS の q-major の縮約。
    /// (1) 核は U について線形なので、節点の核を先に作り、entry ごとに重みで混ぜた核 U_e で一度だけ縮約する (縮約の回数は Local と同じ)。
    ///     native の縮約は、その entry の各スライスの透過係数を「偽の K」の列として並べて呼ぶ (GEMM の幅 = スライスの数、深さの複素の重みは lenz に畳む)。
    /// (2) Q と −Q は対で扱う: −Q の入射 K′ を K′ − Q として Q の側にそろえ、両方を合わせた矩形に節点を置き、−Q の節点の核は Q の核の共役転置
    ///     (U(−Q, K + Q)ᵢⱼ = conj U(Q, K)ⱼᵢ。位相の共役・χ の偶・脚の入れ替えから)。節点の核の組み立てが半分になる。
    /// 異なる入射が節点の数以下の Q (と Q = 0) は一つずつ、実際の K で直接作る。全部の後で 2π tStep/kᵥ を掛けて厚さの順に累積する</summary>
    private unsafe StemDetectorStats AccumulateStemDetectorDirectional(Beam[] beams, List<Beam> qList, PointD[] k_xy,
        int[][] qEntryK, int[][] qEntryN4, double[][] qEntryR4, Complex[][] qEntryLenz,
        Complex[][] tcSlice, int[] sliceOffset, double[][] thick, double[] tStep, double[] qN, Func<int, int, int, Complex> depthWeight,
        int dLen, double kvac, double inner, double outer, int maxParallel, Complex[,,] dst, Action<double> progress)
    {
        const int chunk = 64; // native の列のタイルと同じ幅
        var pinned = pinnedRunSettings;
        var basis = new StemDetectorBasis(Crystal, pinned?.Ion ?? _elasticIonModel, pinned?.Absorption ?? AbsorptionElasticModel, AccVoltage, beams, inner, outer);
        int bLen = beams.Length, tLen = thick.Length, bLen2 = bLen * bLen, sliceCount = sliceOffset[tLen - 1] + thick[tLen - 1].Length;
        var stats = new StemDetectorStats();
        var observer = StemDetectorQ0Observer;
        var activeQ = qEntryK.Count(x => x is { Length: > 0 });
        int done = 0;
        Func<bool> cancelled = () => bwSTEM.CancellationPending;

        // ±Q の対 (q < m)。相手が無い・entry が無い Q は一つずつ
        var indexOf = new Dictionary<(int, int, int), int>(qList.Count);
        for (int i = 0; i < qList.Count; i++) indexOf[qList[i].Index] = i;
        var work = new List<(int Q, int M)>();
        for (int q = 0; q < qList.Count; q++)
        {
            if (qEntryK[q] is not { Length: > 0 }) continue;
            var (h, k, l) = qList[q].Index;
            int m = indexOf.TryGetValue((-h, -k, -l), out var mm) && mm != q && qEntryK[mm] is { Length: > 0 } ? mm : -1;
            if (m < 0) work.Add((q, -1));
            else if (q < m) work.Add((q, m));
        }

        using var scratch = new ThreadLocal<StemDetectorBasis.Scratch>(() => new StemDetectorBasis.Scratch(basis), true);
        // 偽の K の列 (K の側 chunk 列 + 四近傍 4·chunk 列)、その添字・係数・lenz、Q の深さの重み (スライスの通し番号)、−Q の節点の核 (共役転置)
        using var pack = new ThreadLocal<(Complex[] Tc, int[] K, int[] N4, double[] R4, Complex[] Lenz, Complex[] Dw, Complex[][] NodeT)>(
            () => (new Complex[5 * chunk * bLen], new int[chunk], new int[4 * chunk], new double[4 * chunk], new Complex[chunk * dLen], new Complex[sliceCount], new Complex[9][]), true);
        Parallel.For(0, work.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxParallel) }, (w, state) =>
        {
            if (cancelled()) return;
            var s = scratch.Value;
            var p = pack.Value;

            // entry e (Q の添字 qq) を核 u で全部の厚さの区間・スライスにわたって縮約し、seg へ足す (深さの重みは p.Dw に用意済み)
            void Contract(int qq, int e, Complex[] u, Complex[] seg)
            {
                int k = qEntryK[qq][e];
                bool depth = qN[qq] != 0;
                for (int t = 0; t < tLen; t++)
                    for (int s0 = 0; s0 < thick[t].Length; s0 += chunk)
                    {
                        int c = Math.Min(chunk, thick[t].Length - s0);
                        for (int j = 0; j < c; j++)
                        {
                            int slice = sliceOffset[t] + s0 + j;
                            var tc = tcSlice[slice];
                            Array.Copy(tc, k * bLen, p.Tc, j * bLen, bLen);
                            for (int m = 0; m < 4; m++)
                            {
                                Array.Copy(tc, qEntryN4[qq][e * 4 + m] * bLen, p.Tc, (c + 4 * j + m) * bLen, bLen);
                                (p.N4[4 * j + m], p.R4[4 * j + m]) = (c + 4 * j + m, qEntryR4[qq][e * 4 + m]);
                            }
                            p.K[j] = j;
                            var wd = depth ? p.Dw[slice] : Complex.One;
                            for (int d = 0; d < dLen; d++) p.Lenz[j * dLen + d] = qEntryLenz[qq][e * dLen + d] * wd;
                        }
                        fixed (Complex* _tc = p.Tc, _U = u, _seg = seg, _lenz = p.Lenz)
                        fixed (int* _k = p.K, _n4 = p.N4)
                        fixed (double* _r4 = p.R4)
                            NativeWrapper.STEM_InelasticQ(bLen, dLen, c, _U, _tc, _k, _n4, _r4, _lenz, _seg + t * dLen);
                    }
            }
            void PrepareDepth(int qq)
            {
                if (qN[qq] == 0) return;
                for (int t = 0; t < tLen; t++)
                    for (int si = 0; si < thick[t].Length; si++) p.Dw[sliceOffset[t] + si] = depthWeight(qq, t, si);
            }
            // dst += w·src (複素の配列を実数の並びとして SIMD で)
            static void Axpy(Complex[] dst, Complex[] src, double w)
            {
                var d = MemoryMarshal.Cast<Complex, double>(dst.AsSpan()); var x = MemoryMarshal.Cast<Complex, double>(src.AsSpan());
                var vd = MemoryMarshal.Cast<double, Vector<double>>(d); var vx = MemoryMarshal.Cast<double, Vector<double>>(x);
                var vw = new Vector<double>(w);
                for (int k = 0; k < vd.Length; k++) vd[k] += vw * vx[k];
                for (int k = vd.Length * Vector<double>.Count; k < d.Length; k++) d[k] += w * x[k];
            }
            // 列 col0..col0+count−1 の entry (Q の添字 qq、entry の番号は列 − col0) を、同じ y の行ごとに y 軸を先に畳んで (V_a = Σ_b WY·U_ab) から
            // U_e = Σ_a WX·V_a で混ぜて縮約する (9N² → 行ごとの 9N² + entry ごとの 3N²)
            bool Side(Complex[][] nodeU, int cx, int cy, double[] WX, double[] WY, int P, int col0, int count, int qq, (double X, double Y)[] pts, Complex[] seg, Func<int, bool> observe)
            {
                var order = Enumerable.Range(col0, count).OrderBy(c => pts[c].Y).ToArray();
                for (int g = 0; g < order.Length;)
                {
                    if (cancelled()) return false;
                    int h = g;
                    while (h < order.Length && pts[order[h]].Y == pts[order[g]].Y) h++;
                    for (int a = 0; a < cx; a++)
                    {
                        var v = s.Row(a);
                        Array.Clear(v);
                        for (int bb = 0; bb < cy; bb++) { var wy = WY[bb * P + order[g]]; if (wy != 0) Axpy(v, nodeU[a * cy + bb], wy); }
                    }
                    for (int idx = g; idx < h; idx++)
                    {
                        int col = order[idx];
                        Array.Clear(s.UE);
                        for (int a = 0; a < cx; a++) { var wxa = WX[a * P + col]; if (wxa != 0) Axpy(s.UE, s.Row(a), wxa); }
                        if (observe != null && !observe(col - col0)) return false;
                        Contract(qq, col - col0, s.UE, seg);
                    }
                    g = h;
                }
                return true;
            }
            void Finish(int qq, Complex[] seg)
            {
                for (int t = 0; t < tLen; t++)
                {
                    var c = 2 * Math.PI / kvac * tStep[t];
                    for (int d = 0; d < dLen; d++)
                        dst[qq, t, d] = seg[t * dLen + d] * c + (t > 0 ? dst[qq, t - 1, d] : 0);
                }
                if (Interlocked.Increment(ref done) % 4 == 0) progress((double)done / activeQ);
            }
            // 一つの Q: 補間できれば節点、できなければ実際の K で直接
            bool Single(int qq)
            {
                var entries = qEntryK[qq];
                int E = entries.Length;
                double qx = qList[qq].Vec.X, qy = qList[qq].Vec.Y;
                var pts = entries.Select(k => (k_xy[k].X, k_xy[k].Y)).ToArray();
                var plan = PlanStemDetectorBox(pts, qx, qy, basis);
                basis.PreparePhase(qList[qq].Index, s);
                PrepareDepth(qq);
                var seg = new Complex[tLen * dLen];
                bool diag = observer != null && qList[qq].Index == (0, 0, 0);
                if (plan is not { } pl)
                {
                    var distinct = pts.Distinct().ToArray();
                    foreach (var (kx, ky) in distinct)
                    {
                        if (cancelled()) return false;
                        if (!basis.FillNode(qx, qy, kx, ky, s.U, s, cancelled)) return false;
                        Interlocked.Increment(ref stats.Nodes);
                        for (int e = 0; e < E; e++)
                            if (pts[e] == (kx, ky))
                            {
                                if (diag) { observer(entries[e], true, s.U); observer(entries[e], false, s.U); } // 直接: 節点そのものが使った核
                                Contract(qq, e, s.U, seg);
                            }
                    }
                    Interlocked.Increment(ref stats.DirectQ);
                }
                else
                {
                    int nodes = pl.Nodes.Length;
                    for (int node = 0; node < nodes; node++)
                    {
                        if (cancelled()) return false;
                        var (kx, ky) = pl.Nodes[node];
                        if (!basis.FillNode(qx, qy, kx, ky, s.Node(node), s, cancelled)) return false;
                        Interlocked.Increment(ref stats.Nodes);
                    }
                    Func<int, bool> observe = !diag ? null : e => // 補間: 診断の走行だけ、Q = 0 の各 k で補間しない核と実際に使った核を渡す
                    {
                        var direct = new Complex[bLen2];
                        if (!basis.FillNode(qx, qy, pts[e].X, pts[e].Y, direct, s, cancelled)) return false;
                        observer(entries[e], true, direct);
                        observer(entries[e], false, s.UE);
                        return true;
                    };
                    if (!Side(s.NodeU, pl.Cx, pl.Cy, pl.WX, pl.WY, E, 0, E, qq, pts, seg, observe)) return false;
                    Interlocked.Increment(ref stats.InterpolatedQ);
                }
                Finish(qq, seg);
                return true;
            }

            var (q, mq) = work[w];
            if (mq < 0) { Single(q); return; }
            // 対: −Q の入射を Q の側へそろえて (K′ − Q) 合わせた矩形に節点を置く
            double qxx = qList[q].Vec.X, qyy = qList[q].Vec.Y;
            int Eq = qEntryK[q].Length, Em = qEntryK[mq].Length;
            var all = new (double X, double Y)[Eq + Em];
            for (int e = 0; e < Eq; e++) all[e] = (k_xy[qEntryK[q][e]].X, k_xy[qEntryK[q][e]].Y);
            for (int e = 0; e < Em; e++) all[Eq + e] = (k_xy[qEntryK[mq][e]].X - qxx, k_xy[qEntryK[mq][e]].Y - qyy);
            var pair = PlanStemDetectorBox(all, qxx, qyy, basis);
            if (pair is not { } pp) { if (Single(q)) Single(mq); return; }
            int nn = pp.Nodes.Length, P = Eq + Em;
            basis.PreparePhase(qList[q].Index, s);
            for (int node = 0; node < nn; node++)
            {
                if (cancelled()) return;
                var (kx, ky) = pp.Nodes[node];
                if (!basis.FillNode(qxx, qyy, kx, ky, s.Node(node), s, cancelled)) return;
                Interlocked.Increment(ref stats.Nodes);
                var src = s.NodeU[node];
                var tr = p.NodeT[node] ??= new Complex[bLen2];
                for (int j = 0; j < bLen; j++)
                    for (int i = 0; i < bLen; i++) tr[i + j * bLen] = Complex.Conjugate(src[j + i * bLen]);
            }
            var segQ = new Complex[tLen * dLen];
            PrepareDepth(q);
            if (!Side(s.NodeU, pp.Cx, pp.Cy, pp.WX, pp.WY, P, 0, Eq, q, all, segQ, null)) return;
            Finish(q, segQ);
            var segM = new Complex[tLen * dLen];
            PrepareDepth(mq);
            if (!Side(p.NodeT, pp.Cx, pp.Cy, pp.WX, pp.WY, P, Eq, Em, mq, all, segM, null)) return;
            Finish(mq, segM);
            Interlocked.Add(ref stats.InterpolatedQ, 2);
        });
        stats.WorkspaceBytes = basis.Bytes + scratch.Values.Sum(x => x.AllocatedBytes)
            + pack.Values.Sum(x => 16L * (x.Tc.Length + x.Lenz.Length + x.Dw.Length + x.NodeT.Sum(t => t?.Length ?? 0)) + 4L * (x.K.Length + x.N4.Length) + 8L * x.R4.Length);
        return stats;
    }
}
