using System;
using System.Buffers;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using static System.Numerics.Complex;

namespace Crystallography;

/// <summary>261222Cl 新規 (作者の決定 2026-12-22): 異方性の原子変位を持つ結晶の、STEM の環状検出器の TDS の局所の核。入射方向別の方法 (<see cref="StemTdsKernel.Local"/>) と、行列共有の方法で局所の核を選んだときに使う。
/// <para>式 (Einstein 模型、q₁ = κ − G/2、q₂ = κ + G/2、B = 8π²U は席ごとの変位テンソル):
/// K(G) = ∫dΩ f(q₁) f(q₂) [e^{−GᵀBG/4} − e^{−GᵀBG/8 − κᵀBκ/2}]。検出器へ散乱される波数 κ の向きの揺れ κᵀBκ が、TDS の強さを決める。</para>
/// <para>以前は (今も公開の getU は) 反射 G の方向の値 GᵀBG/|G|² を κ にも使っていた。同じ原子の TDS なのに反射ごとに別の揺れを使うことになり、
/// 凍結フォノンの計算と比べると、異方性による像の変化の向きが逆だった (相関 −0.5〜−0.9。この式では +0.96〜+0.99)。</para>
/// <para>計算: A = GᵀBG/4 として K = e^{−A/2}·[expm1(−A/2)·Σ_κ W f₁f₂ + Σ_κ W f₁f₂·D(κ)]、D = −expm1(−κᵀBκ/2)。f₁f₂ は元素ごとに 1 度、D は変位テンソルごとに 1 度だけ作る。
/// 節点は <see cref="CreateStemNonLocalKernelPlan"/> と同じで、等方の B のテンソルを入れれば従来の値に丸めの範囲で一致する。</para></summary>
public partial class BetheMethod
{
    /// <summary>261222Cl 追加: 局所の核の計算器 (走行ごとに 1 つ。結晶・向き・電圧・検出器の角で決まる)。複数のスレッドから同時に呼べる</summary>
    internal sealed class StemLocalTensorKernel
    {
        private readonly StemNonLocalKernelPlan plan;
        private readonly double[][][] thermal; // [元素][変位テンソル][節点] = D(κ)
        private readonly (Atoms Atoms, AtomStatic.ES Es, double Coef)[] scalar; // 変位テンソルの成分が欠けた、または主値が負の原子 (従来の式)
        private readonly double kV, inner, outer;
        private readonly int nPhi;
        private readonly ConcurrentDictionary<(int H, int K, int L), Complex> cache = new();

        /// <summary>検出器の節点と、変位テンソルごとの原子の群</summary>
        internal StemNonLocalKernelPlan Plan => plan;
        /// <summary>変位テンソルが使えず、従来の式で計算する原子の種類の数</summary>
        internal int ScalarAtoms => scalar.Length;

        internal StemLocalTensorKernel(StemNonLocalKernelPlan plan, (Atoms Atoms, AtomStatic.ES Es, double Coef)[] scalar, double kV, double inner, double outer, int nPhi)
        {
            (this.plan, this.scalar, this.kV, this.inner, this.outer, this.nPhi) = (plan, scalar, kV, inner, outer, nPhi);
            thermal = [.. plan.SpeciesList.Select(s => Enumerable.Range(0, s.M.Length).Select(t =>
            {
                var b = s.Tensor[t] ?? [s.M[t], s.M[t], s.M[t], 0, 0, 0]; var d = new double[s.NodeCount];
                for (int k = 0; k < d.Length; k++) d[k] = -double.ExpM1(-Quadratic(b, s.Kx[k], s.Ky[k], s.Kz[k]) / 2);
                return d;
            }).ToArray())];
        }

        private static double Quadratic(double[] b, double x, double y, double z) => b[0] * x * x + b[1] * y * y + b[2] * z * z + 2 * (b[3] * x * y + b[4] * x * z + b[5] * y * z);

        /// <summary>反射 hkl (実験室の座標のベクトル g、nm⁻¹) の値。getU(…, inner, outer).Imag と同じ単位・位相の符号</summary>
        internal Complex Imag((int H, int K, int L) hkl, Vector3DBase g) => cache.TryGetValue(hkl, out var v) ? v : cache.GetOrAdd(hkl, Evaluate(hkl, g));

        /// <summary>同じ値を、ベクトルを 3 つに分けて渡す形 (g = vq + vi − vj)。表にあればベクトルを作らない</summary>
        internal Complex Imag((int H, int K, int L) hkl, Vector3DBase vq, Vector3DBase vi, Vector3DBase vj) => cache.TryGetValue(hkl, out var v) ? v : Imag(hkl, vq + vi - vj);

        private Complex Evaluate((int H, int K, int L) hkl, Vector3DBase g)
        {
            double gx = g.X, gy = g.Y, gz = -g.Z; // 進む向き = 実験室の −z (StemDisplacementB と節点の座標)
            Complex sum = 0;
            for (int si = 0; si < plan.SpeciesList.Length; si++)
            {
                var sp = plan.SpeciesList[si]; int n = sp.NodeCount;
                var ff = ArrayPool<double>.Shared.Rent(n); double total = 0;
                for (int k = 0; k < n; k++)
                {
                    double x = sp.Kx[k] - gx / 2, y = sp.Ky[k] - gy / 2, z = sp.Kz[k] - gz / 2, x2 = sp.Kx[k] + gx / 2, y2 = sp.Ky[k] + gy / 2, z2 = sp.Kz[k] + gz / 2;
                    total += ff[k] = sp.W[k] * sp.Es.ElasticFactorWithTail((x * x + y * y + z * z) / 400, true, plan.Model) * sp.Es.ElasticFactorWithTail((x2 * x2 + y2 * y2 + z2 * z2) / 400, true, plan.Model);
                }
                for (int t = 0; t < sp.M.Length; t++)
                {
                    var d = thermal[si][t]; double scattered = 0;
                    for (int k = 0; k < n; k++) scattered += ff[k] * d[k];
                    double m = sp.M[t], half = Quadratic(sp.Tensor[t] ?? [m, m, m, 0, 0, 0], gx, gy, gz) / 8; // A/2
                    double value = Math.Exp(-half) * (double.ExpM1(-half) * total + scattered);
                    foreach (var grp in plan.Groups)
                    {
                        if (grp.Species != si || grp.MIndex != t) continue;
                        Complex phase = 0; for (int a = 0; a < grp.X.Length; a++) phase += Exp(TwoPiI * (grp.X[a] * hkl.H + grp.Y[a] * hkl.K + grp.Z[a] * hkl.L));
                        sum += value * grp.Coef * phase;
                    }
                }
                ArrayPool<double>.Shared.Return(ff);
            }
            sum *= plan.Prefactor;
            // 変位テンソルの使えない原子: 従来どおり、反射の方向の B を κ にも使う (GetUCore と同じ規則)
            double s2 = g.Length2 / 4, gamma = 1 + UniversalConstants.e0 * kV * 1E3 / UniversalConstants.m0 / UniversalConstants.c2;
            foreach (var (atoms, es, coef) in scalar)
                foreach (var atom in atoms.Atom)
                {
                    double m = TensorAbsorption.LegacyB(atoms.Dsf, atom, hkl, s2);
                    if (m > 0) sum += gamma / Math.PI / plan.Volume * coef * es.FactorImaginaryAnnular(kV, g, m, inner, outer, 60, nPhi, model: plan.Model) * Exp(-m * s2 + TwoPiI * (atom * hkl));
                }
            return sum;
        }
    }

    /// <summary>261222Cl 追加: <see cref="StemLocalTensorKernel"/> を作る。使える変位テンソルを持つ異方性の原子が 1 つも無ければ null (従来の経路をそのまま使い、値も変わらない)</summary>
    /// <param name="rotation">結晶の向き (実験室の座標へ)</param>
    /// <param name="nPhi">方位の節点の数 (負は等しい重みの周期則)。入射方向別の方法の核と同じ約束</param>
    internal StemLocalTensorKernel? CreateStemLocalTensorKernel(double kV, double inner, double outer, Matrix3D rotation, int nPhi)
    {
        Atoms[] aniso = [.. Crystal.Atoms.Where(a => a.Occ != 0 && a.Atom.Length > 0 && a.Dsf is { UseIso: false, IsZero: false })];
        Atoms[] unusable = [.. aniso.Where(a => !TensorAbsorption.IsPhysical(TensorAbsorption.CartesianU(Crystal, a.Dsf, a.Atom[0])))]; // 主値は等価な位置で同じ
        if (aniso.Length == unusable.Length) return null;
        var plan = CreateStemNonLocalKernelPlan(kV, inner, outer, 60, nPhi, rotation, a => !unusable.Any(x => ReferenceEquals(x, a)))!;
        var scale = BackscatterSourceScaleForResearch;
        // return new(plan, [.. unusable.Select(a => (a, AtomStatic.ElectronScatteringPeng[a.AtomicNumber][UContextOf(kV, inner, outer, 60, nPhi).Ion == ElasticIonModel.Neutral ? 0 : a.SubNumberElectron], // 261225Cl 変更前
        return new(plan, [.. unusable.Select(a => (a, AtomStatic.ElectronScatteringPeng[a.AtomicNumber][0], // 261225Cl 変更: getU と同じく、熱散漫散乱はいつも中性原子の因子
            a.Occ * (scale?.Invoke(a.AtomicNumber, kV) ?? 1)))], kV, inner, outer, nPhi);
    }
}
