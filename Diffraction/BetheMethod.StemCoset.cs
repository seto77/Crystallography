using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using static System.Numerics.Complex;

namespace Crystallography;

/// <summary>261219Cl 新規 (研究、codex2 a13 の案 S): STEM の弾性を、逆格子にそろえた入射方向の格子 (<see cref="StemDirectionGrid"/>) の
/// 剰余類ごとの散乱行列で求める。
/// <para>従来の経路は入射方向 K ごとに、K のまわりの g の円で打ち切った基底を解き、K+q の振幅を正方の格子から補間していた。
/// そのため K と K+q で出射の横の波数 p = K⊥ + g⊥ の集合がずれ (打ち切りの不整合)、Σ_g T_g(K) T*_{g−q}(K+q) が δ にならず、
/// 静止格子の全角度の検出器でも像が 1 からずれた (ルチル [001] で −52 %)。</para>
/// <para>ここでは剰余類 κ ごとに基底を固定のラベルの集合にし、共通の分母 2k₀ の近軸の行列を 1 度だけ固有分解する。
/// ラベルは 3 次元の逆格子ベクトル g = n₁h₁ + n₂h₂ + l·h₃ (κ からの相対。h₁・h₂ は ZOLZ、h₃ は最初の許される層) で、
/// 出射の横の波数は p = κ + g⊥、対角は Q/P = −|p|²/(2k₀) − g_n − g_n²/(2k₀) (g_n = 面の法線 · g、κ の定数は落とす)。
/// 剰余類の入射方向 K_a はどれも p の集合の要素で、出射は T = C e^{2πiΓt} C⁻¹ B_in。同じ p の層は出口で位相 e^{2πi g_n t} をつけて
/// コヒーレントに足し (A_pa = Σ_l T_(p,l),a e^{2πi g_n t})、対の和 Σ_p D(p) A_pa A*_pb を従来と同じ q の表 (q = K_b − K_a) へ
/// レンズの因子つきで足し、従来と同じ合成 (Re Σ_q I_q e^{2πiq·r} / N₀、光源のぼかし) で像にする。</para>
/// <para>剰余類: HOLZ の層を入れて格子が整列していれば (<see cref="StemDirectionGrid.HolzAligned"/>) 3 次元の格子の投影を法とし、
/// そうでなければ ZOLZ の投影を法とする (このときは HOLZ の投影の差の q の項が無い)。入射方向が HOLZ の投影の位置にあると、
/// 入射のラベルの層は一意に決まらない (Si [001] で l = ±1)。|l| が最小の層に振幅を等分する (層を全部入れれば選び方に依らない)。</para>
/// <para>ZOLZ だけ (holzLayers = 0) で吸収が無ければ T は等長で、全角度の検出器の像は丸めの範囲で 1 になる。
/// HOLZ を入れたときのラベルの空間の等長は検出される流束を保証しないので、出口の p についての max |A^H A − I| を診断に出す。</para>
/// <para>研究用の範囲: 局所の吸収、TDS なし、対称の利用なし、入射の面は z に垂直。</para></summary>
public partial class BetheMethod
{
    /// <summary>261219Cl 追加 (研究): 剰余類の散乱行列による STEM の弾性の結果</summary>
    /// <param name="ImageEla">弾性の像 [厚さ][焦点][画素] (入射電子 1 個あたり)</param>
    /// <param name="MaxFluxError">出口の p についての max |Σ_p A*_pa A_pb − δ_ab| (剰余類・厚さの最大)</param>
    public sealed record StemCosetResearchResult(double[][][] ImageEla, int IncidentCount, int CosetCount, int BlockMin, int BlockMax, double BlockMean,
        int MembersMin, int MembersMax, int QCount, double MaxFluxError, double MaxImaginaryRatio, double EvdSeconds, double TotalSeconds, string Detail);

    /// <summary>261219Cl 追加 (研究、codex2 a13 の案 S): 剰余類ごとの散乱行列で STEM の弾性の像を求める。説明は部分クラスの冒頭</summary>
    /// <param name="grid">入射方向の格子 (この結晶・この回転で作ったもの)</param>
    /// <param name="pMax">ZOLZ のラベルの p の円の半径 (nm⁻¹)。収束の円の半径 sin α / λ 以上</param>
    /// <param name="holzLayers">HOLZ の層を |l| ≤ holzLayers まで入れる (0 = ZOLZ だけ)</param>
    /// <param name="pMaxHolz">HOLZ のラベルの p の円の半径 (nm⁻¹、NaN = pMax)</param>
    public StemCosetResearchResult StemCosetElasticResearch(StemDirectionGrid grid, double pMax, double voltage, double cs, double delta,
        Size imageSize, double resolution, double sourceSize, Matrix3D baseRotation, double[] thicknesses, double[] defocusses,
        double convergenceAngle, double detAngleInner, double detAngleOuter, int thread = 0, int holzLayers = 0, double pMaxHolz = double.NaN)
    {
        ArgumentNullException.ThrowIfNull(grid);
        if (thread <= 0) thread = Environment.ProcessorCount;
        if (!NativeWrapper.Enabled) throw new InvalidOperationException("StemCosetElasticResearch needs the native library.");
        if ((new Vector3DBase(Surface.X, Surface.Y, Surface.Z) - new Vector3DBase(0, 0, -1)).Length > 1e-12)
            throw new InvalidOperationException("StemCosetElasticResearch assumes the surface normal (0, 0, -1).");
        var swTotal = Stopwatch.StartNew();

        // 計算の写し (U のキャッシュ・電圧・回転を共有のインスタンスに書かない。RunSTEM と同じ考え方)
        var w = (BetheMethod)MemberwiseClone();
        w.uDictionary = new();
        w.Beams = null;
        w.AccVoltage = voltage;
        w.BaseRotation = new Matrix3D(baseRotation);
        w.Crystal = new Crystal(Crystal);
        double kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(voltage);
        double u0 = w.getU(voltage).Real.Real;
        double k0 = Math.Sqrt(kvac * kvac + u0);
        double lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(voltage), lambda2 = lambda * lambda;
        double conv = Math.Sin(convergenceAngle) / lambda;
        double pH = double.IsNaN(pMaxHolz) ? pMax : pMaxHolz;
        if (pMax < conv || (holzLayers > 0 && pH < conv)) throw new ArgumentOutOfRangeException(nameof(pMax), "pMax must not be smaller than the convergence radius.");
        double inner = Math.Sin(detAngleInner) / lambda, inner2 = inner * inner, outer = Math.Sin(detAngleOuter) / lambda, outer2 = outer * outer;
        var mat = baseRotation * w.Crystal.MatrixInverseTransposed;

        Complex Lenz(in PointD k, in PointD kq, double defocus) // StemDoWorkCore の Lenz と同じ式
        {
            double k2 = k.Length2, kq2 = kq.Length2;
            var tmp1 = -PiI * lambda * ((k2 - kq2) * defocus + cs * lambda2 * (k2 * k2 - kq2 * kq2) / 2);
            var tmp2 = Math.PI * lambda * delta * (kq2 - k2);
            tmp2 = -tmp2 * tmp2 / 2;
            return Exp(tmp1 + tmp2);
        }

        // 基底 (指数と投影)。b3 = c1 b1 + c2 b2
        var (h1, h2, h3) = (grid.H1, grid.H2, grid.H3);
        var b1 = (mat * h1).ToPointD; var b2 = (mat * h2).ToPointD; var b3 = (mat * h3).ToPointD;
        double detB = b1.X * b2.Y - b1.Y * b2.X;
        double f1 = Math.Sqrt(b2.X * b2.X + b2.Y * b2.Y) / Math.Abs(detB), f2 = Math.Sqrt(b1.X * b1.X + b1.Y * b1.Y) / Math.Abs(detB);
        int M1 = grid.M1, M2 = grid.M2;
        var e1 = new PointD(b1.X / M1, b1.Y / M1); var e2 = new PointD(b2.X / M2, b2.Y / M2);
        PointD KOf(int n) => new(grid.Points[n].I * e1.X + grid.Points[n].J * e2.X, grid.Points[n].I * e1.Y + grid.Points[n].J * e2.Y);
        static int FloorMod(int a, int m) => ((a % m) + m) % m;
        bool aligned = grid.HolzAligned, merged = holzLayers > 0 && aligned;
        // 層 l の格子の座標での移動 (l·m₁c₁, l·m₂c₂) (整列のときだけ整数)
        int mc1 = aligned ? M1 / grid.C1Rational!.Value.Den * grid.C1Rational.Value.Num : 0, mc2 = aligned ? M2 / grid.C2Rational!.Value.Den * grid.C2Rational.Value.Num : 0;
        int layerPeriod = aligned ? (int)(grid.C1Rational!.Value.Den / IntegerLattice.ExtGcd(grid.C1Rational.Value.Den, grid.C2Rational!.Value.Den).Gcd * grid.C2Rational.Value.Den) : 1;
        string incidentRule = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_INCIDENT") ?? "split"; // 研究: 入射の層の同点の扱い (split / plus / minus)

        // 剰余類 (入射の方向だけ): HOLZ を入れて整列していれば 3 次元の格子の投影、そうでなければ ZOLZ の投影を法とする
        var cosetMap = new Dictionary<(int, int), List<int>>();
        for (int n = 0; n < grid.Points.Length; n++)
        {
            if (!grid.Incident[n]) continue;
            var key = merged ? (grid.Coset[n], 0) : (FloorMod(grid.Points[n].I, M1), FloorMod(grid.Points[n].J, M2));
            if (!cosetMap.TryGetValue(key, out var l)) cosetMap[key] = l = [];
            l.Add(n);
        }
        var cosets = cosetMap.OrderBy(kv => kv.Key).Select(kv => kv.Value.ToArray()).ToArray();
        int incidentCount = cosets.Sum(c => c.Length);
        int tLen = thicknesses.Length, dLen = defocusses.Length, tdLen = tLen * dLen;

        bool dump = Environment.GetEnvironmentVariable("RECIPRO_STEM_COSET_DUMP") == "1"; // 研究の診断
        var diagSum = new double[tLen];
        var global = new Dictionary<(int DI, int DJ), Complex[]>();
        var globalLock = new object();
        int blockMin = int.MaxValue, blockMax = 0, membersMin = int.MaxValue, membersMax = 0, pMin = int.MaxValue, pMaxCount = 0; long blockSum = 0;
        double maxFlux = 0; long evdTicks = 0;

        Parallel.ForEach(cosets, new ParallelOptions { MaxDegreeOfParallelism = thread }, members =>
        {
            int r = members.Length;
            var (i0, j0) = grid.Points[members[0]];
            var kRef = KOf(members[0]);
            // ラベル (n1, n2, l): p = K_ref + n1 b1 + n2 b2 + l b3、|p| ≤ (l = 0 なら pMax、それ以外は pMaxHolz)。(|p|², l, n1, n2) の順に決定的に並べる
            var labels = new List<(int N1, int N2, int L, double P2)>();
            for (int l = -holzLayers; l <= holzLayers; l++)
            {
                double rad = l == 0 ? pMax : pH;
                var c = new PointD(kRef.X + l * b3.X, kRef.Y + l * b3.Y);
                double reach = rad + Math.Sqrt(c.Length2);
                int n1Max = (int)Math.Ceiling(reach * f1) + 1, n2Max = (int)Math.Ceiling(reach * f2) + 1;
                for (int n1 = -n1Max; n1 <= n1Max; n1++)
                    for (int n2 = -n2Max; n2 <= n2Max; n2++)
                    {
                        double px = c.X + n1 * b1.X + n2 * b2.X, py = c.Y + n1 * b1.Y + n2 * b2.Y, p2 = px * px + py * py;
                        if (p2 <= rad * rad * (1 + 1e-12)) labels.Add((n1, n2, l, p2));
                    }
            }
            labels.Sort((x, y) => x.P2 != y.P2 ? x.P2.CompareTo(y.P2) : x.L != y.L ? x.L.CompareTo(y.L) : x.N1 != y.N1 ? x.N1.CompareTo(y.N1) : x.N2.CompareTo(y.N2));
            int bLen = labels.Count;
            var at = new Dictionary<(int, int, int), int>(bLen);
            for (int g = 0; g < bLen; g++) at[(labels[g].N1, labels[g].N2, labels[g].L)] = g;
            // 出口の p (同じ p の層をまとめる): 整列なら格子の座標の移動、そうでなければラベルそのもの
            var pIndex = new int[bLen]; var pKey = new Dictionary<(int, int, int), int>(); var pP2 = new List<double>(); var pFirst = new List<int>();
            for (int g = 0; g < bLen; g++)
            {
                var (n1, n2, l, p2) = labels[g];
                var key = aligned ? (M1 * n1 + l * mc1, M2 * n2 + l * mc2, 0) : (n1, n2, l);
                if (!pKey.TryGetValue(key, out pIndex[g])) { pKey[key] = pIndex[g] = pP2.Count; pP2.Add(p2); pFirst.Add(g); }
            }
            int np = pP2.Count;
            // 入射のラベル: 方向 a の格子の座標の差 (Δi, Δj) = (M1 n1 + l mc1, M2 n2 + l mc2) を満たす |l| 最小の層 (同点は規則に従う)
            var inc = new List<(int Label, double Weight)>[r]; var dA = new (int DI, int DJ)[r]; var kA = new PointD[r];
            for (int a = 0; a < r; a++)
            {
                var (i, j) = grid.Points[members[a]];
                dA[a] = (i - i0, j - j0);
                kA[a] = KOf(members[a]);
                var cand = new List<int>();
                if (!merged) cand.Add(0);
                else
                {
                    for (int l = -layerPeriod; l <= layerPeriod; l++)
                        if ((dA[a].DI - l * mc1) % M1 == 0 && (dA[a].DJ - l * mc2) % M2 == 0) cand.Add(l);
                    int best = cand.Min(Math.Abs);
                    cand = cand.Where(l => Math.Abs(l) == best).ToList();
                    if (cand.Count > 1 && incidentRule != "split") cand = [incidentRule == "minus" ? cand.Min() : cand.Max()];
                }
                inc[a] = [];
                foreach (var l in cand)
                {
                    var key = ((dA[a].DI - l * mc1) / M1, (dA[a].DJ - l * mc2) / M2, l);
                    if (!at.TryGetValue(key, out var lab)) throw new InvalidOperationException("An incident direction is outside the basis.");
                    inc[a].Add((lab, 1.0 / cand.Count));
                }
            }
            // 近軸の行列 (P = 2k₀、Q = −|p|² − 2k₀ g_n − g_n²。getEigenMatrix は行を P で割り、対角へ Q/P を足す)
            var beams = new Beam[bLen]; var gn = new double[bLen];
            for (int g = 0; g < bLen; g++)
            {
                var (n1, n2, l, p2) = labels[g];
                var hkl = (n1 * h1.H + n2 * h2.H + l * h3.H, n1 * h1.K + n2 * h2.K + l * h3.K, n1 * h1.L + n2 * h2.L + l * h3.L);
                var vec = mat * hkl;
                gn[g] = -vec.Z; // 面の法線 (0, 0, −1) · g
                beams[g] = new Beam(hkl, vec, default, (-p2 - 2 * k0 * gn[g] - gn[g] * gn[g], 2 * k0));
            }
            var H = new Complex[bLen * bLen];
            w.getEigenMatrix(bLen, beams, ref H);
            var sw = Stopwatch.StartNew();
            var vals = new Complex[bLen]; var vecs = new Complex[bLen * bLen]; var inv = new Complex[bLen * bLen];
            var st = NativeWrapper.EigenSolverChecked(bLen, H, vals, vecs);
            if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"EVD failed ({st}) in a coset of {r} directions.");
            st = NativeWrapper.InverseChecked(bLen, vecs, inv);
            if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"Inverse failed ({st}) in a coset of {r} directions.");
            sw.Stop();
            H = null!; // 大きな基底で同時に持つ行列を減らす
            // X = C⁻¹ B_in (bLen × r、列優先)
            var X = new Complex[bLen * r];
            for (int a = 0; a < r; a++)
                foreach (var (lab, wgt) in inc[a])
                    for (int g = 0; g < bLen; g++) X[a * bLen + g] += wgt * inv[lab * bLen + g];
            inv = null!;
            var det = new bool[np];
            for (int p = 0; p < np; p++) det[p] = pP2[p] >= inner2 && pP2[p] < outer2;
            // レンズの因子 (対 a, b と焦点 d)
            var lenz = new Complex[r * r * dLen];
            for (int a = 0; a < r; a++)
                for (int b = 0; b < r; b++)
                    for (int d = 0; d < dLen; d++)
                        lenz[(a * r + b) * dLen + d] = Lenz(kA[a], kA[b], defocusses[d]);

            var local = new Dictionary<(int, int), Complex[]>();
            var Y = new Complex[bLen * r]; var T = new Complex[bLen * r]; var Ap = new Complex[np * r]; var DA = new Complex[np * r];
            var G = new Complex[r * r]; var U = new Complex[r * r]; var ph = new Complex[bLen];
            double localFlux = 0; var localDiag = new double[tLen];
            for (int t = 0; t < tLen; t++)
            {
                for (int j = 0; j < bLen; j++)
                {
                    var e = Exp(TwoPiI * vals[j] * thicknesses[t]);
                    for (int a = 0; a < r; a++) Y[a * bLen + j] = e * X[a * bLen + j];
                }
                Gemm(NativeWrapper.GemmOperation.Normal, bLen, r, bLen, vecs, Y, T); // T = C Y
                // 同じ p の層を出口の位相つきで足す
                for (int g = 0; g < bLen; g++) ph[g] = Exp(TwoPiI * gn[g] * thicknesses[t]);
                Array.Clear(Ap);
                for (int a = 0; a < r; a++)
                    for (int g = 0; g < bLen; g++) Ap[a * np + pIndex[g]] += T[a * bLen + g] * ph[g];
                for (int a = 0; a < r; a++)
                    for (int p = 0; p < np; p++) DA[a * np + p] = det[p] ? Ap[a * np + p] : Complex.Zero;
                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, DA, G); // G_ab = Σ_p D(p) A*_pa A_pb
                Gemm(NativeWrapper.GemmOperation.ConjugateTranspose, r, r, np, Ap, Ap, U); // 流束の検査
                for (int a = 0; a < r; a++)
                {
                    localDiag[t] += G[a * r + a].Real;
                    for (int b = 0; b < r; b++)
                        localFlux = Math.Max(localFlux, (U[b * r + a] - (a == b ? Complex.One : Complex.Zero)).Magnitude);
                }
                if (dump && Array.FindIndex(kA, k => k.Length2 < 1e-20) is var a0 && a0 >= 0) // 研究の診断: K = 0 の入射の強いビーム (出口の p)
                    Console.Error.WriteLine($"[COSET K0] t {thicknesses[t]:g6}: " + string.Join(" ", Enumerable.Range(0, np).OrderByDescending(p => Ap[a0 * np + p].Magnitude).Take(12)
                        .Select(p => $"{beams[pFirst[p]].H},{beams[pFirst[p]].K},{beams[pFirst[p]].L}:{Ap[a0 * np + p].Magnitude * Ap[a0 * np + p].Magnitude:f5}")) +
                        $" total {Enumerable.Range(0, np).Sum(p => Ap[a0 * np + p].Magnitude * Ap[a0 * np + p].Magnitude):f6}");
                // 対 (a → K, b → K+q): 従来の I_Elas[q] += Σ_p D T_p(K) T*_p(K+q) × Lenz(K, K+q) = conj(G_ab) × Lenz
                for (int a = 0; a < r; a++)
                    for (int b = 0; b < r; b++)
                    {
                        var q = (dA[b].DI - dA[a].DI, dA[b].DJ - dA[a].DJ);
                        if (!local.TryGetValue(q, out var acc)) local[q] = acc = new Complex[tdLen];
                        var v = Conjugate(G[b * r + a]);
                        for (int d = 0; d < dLen; d++) acc[t * dLen + d] += v * lenz[(a * r + b) * dLen + d];
                    }
            }
            lock (globalLock)
            {
                foreach (var (q, acc) in local)
                {
                    if (!global.TryGetValue(q, out var gacc)) global[q] = gacc = new Complex[tdLen];
                    for (int i = 0; i < tdLen; i++) gacc[i] += acc[i];
                }
                blockMin = Math.Min(blockMin, bLen); blockMax = Math.Max(blockMax, bLen); blockSum += bLen;
                pMin = Math.Min(pMin, np); pMaxCount = Math.Max(pMaxCount, np);
                membersMin = Math.Min(membersMin, r); membersMax = Math.Max(membersMax, r);
                maxFlux = Math.Max(maxFlux, localFlux);
                evdTicks += sw.ElapsedTicks;
                for (int t = 0; t < tLen; t++) diagSum[t] += localDiag[t];
            }
        });

        if (dump) // 研究の診断: U_g (nm⁻²) と像の平均 (= Σ_a G_aa / N₀)
        {
            foreach (var hkl in new[] { (2, 2, 0), (4, 0, 0), (4, 2, 0), (4, 4, 0), (6, 2, 0), (8, 0, 0), (16, 0, 0), (32, 0, 0) })
            {
                var u = w.getU(voltage, new Beam(hkl, mat * hkl));
                Console.Error.WriteLine(FormattableString.Invariant($"[COSET U] {hkl}: |g| {(mat * hkl).Length:f4} nm^-1, U {u.Real.Real:e6} {u.Real.Imaginary:e6}, U' {u.Imag.Real:e6} {u.Imag.Imaginary:e6}"));
            }
            Console.Error.WriteLine("[COSET MEAN] " + string.Join(" ", diagSum.Select((v, t) => $"t {thicknesses[t]:g6}: {v / incidentCount:f6}")));
        }

        // 像の合成 (StemDoWorkCore と同じ: r = (res (x − cX), −res (y − cY)) + shift、Re Σ_q I_q e^{2πi q·r} / N₀、光源のぼかし)
        var qKeys = global.Keys.OrderBy(q => q.DI).ThenBy(q => q.DJ).ToArray();
        var qVec = qKeys.Select(q => new PointD(q.DI * e1.X + q.DJ * e2.X, q.DI * e1.Y + q.DJ * e2.Y)).ToArray();
        var qVal = qKeys.Select(q => global[q]).ToArray();
        int width = imageSize.Width, height = imageSize.Height;
        double cX = width / 2.0, cY = height / 2.0;
        var shift = (w.Crystal.RotationMatrix * (w.Crystal.A_Axis! + w.Crystal.B_Axis! + w.Crystal.C_Axis!) / 2).ToPointD;
        var image = thicknesses.Select(_ => defocusses.Select(_ => new double[width * height]).ToArray()).ToArray();
        double maxIm = 0, maxRe = 0; var imLock = new object();
        Parallel.For(0, height, new ParallelOptions { MaxDegreeOfParallelism = thread }, y =>
        {
            var acc = new Complex[tdLen];
            double lIm = 0, lRe = 0;
            for (int x = 0; x < width; x++)
            {
                var rVec = new PointD(resolution * (x - cX), -resolution * (y - cY)) + shift;
                Array.Clear(acc);
                for (int q = 0; q < qKeys.Length; q++)
                {
                    var e = Exp(qVec[q] * rVec * TwoPiI);
                    for (int i = 0; i < tdLen; i++) acc[i] += qVal[q][i] * e;
                }
                for (int t = 0; t < tLen; t++)
                    for (int d = 0; d < dLen; d++)
                    {
                        var v = acc[t * dLen + d] / incidentCount;
                        image[t][d][x + y * width] = v.Real;
                        lIm = Math.Max(lIm, Math.Abs(v.Imaginary)); lRe = Math.Max(lRe, Math.Abs(v.Real));
                    }
            }
            lock (imLock) { maxIm = Math.Max(maxIm, lIm); maxRe = Math.Max(maxRe, lRe); }
        });
        if (sourceSize > 0)
            for (int t = 0; t < tLen; t++)
                for (int d = 0; d < dLen; d++)
                    ImageProcess.GaussianBlurFast(ref image[t][d], width, sourceSize / resolution / 2, thread);
        swTotal.Stop();

        double blockMean = (double)blockSum / cosets.Length, evdSec = (double)evdTicks / Stopwatch.Frequency;
        var detail = FormattableString.Invariant($"coset S-matrix ({(holzLayers > 0 ? $"HOLZ |l| <= {holzLayers}, p_max_holz {pH:g6}" : "ZOLZ")}, paraxial 2k0, incident {incidentRule}): {grid.Summary()}; ") +
            FormattableString.Invariant($"p_max {pMax:g6} nm^-1, {cosets.Length} {(merged ? "3D" : "ZOLZ")} cosets, labels {blockMin}-{blockMax} (mean {blockMean:f1}), exit p {pMin}-{pMaxCount}, members {membersMin}-{membersMax}, ") +
            FormattableString.Invariant($"{incidentCount} incident, {qKeys.Length} q, max |A^H A - I| {maxFlux:e2}, max |Im|/|Re| {(maxRe > 0 ? maxIm / maxRe : 0):e2}, EVD {evdSec:f2} s (summed over threads), total {swTotal.Elapsed.TotalSeconds:f2} s");
        return new StemCosetResearchResult(image, incidentCount, cosets.Length, blockMin, blockMax, blockMean, membersMin, membersMax, qKeys.Length,
            maxFlux, maxRe > 0 ? maxIm / maxRe : 0, evdSec, swTotal.Elapsed.TotalSeconds, detail);

        // C (m × n) = op(A) (m × k) · B (k × n)、列優先。native の積が無ければ素直な 3 重の和
        static void Gemm(NativeWrapper.GemmOperation opA, int m, int n, int k, Complex[] a, Complex[] b, Complex[] c)
        {
            if (NativeWrapper.TryGemm64(opA, NativeWrapper.GemmOperation.Normal, m, n, k, Complex.One, a, opA == NativeWrapper.GemmOperation.Normal ? m : k, b, k, Complex.Zero, c, m, out var st))
            {
                if (st != NativeWrapper.NativeSolveStatus.Ok) throw new InvalidOperationException($"GEMM failed ({st}).");
                return;
            }
            for (int col = 0; col < n; col++)
                for (int row = 0; row < m; row++)
                {
                    var s = Complex.Zero;
                    for (int i = 0; i < k; i++)
                        s += (opA == NativeWrapper.GemmOperation.Normal ? a[i * m + row] : Conjugate(a[row * k + i])) * b[col * k + i];
                    c[col * m + row] = s;
                }
        }
    }
}
