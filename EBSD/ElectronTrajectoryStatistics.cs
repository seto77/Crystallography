using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261218Cl 追加: 電子の軌跡 (モンテカルロ) の統計。MCP の electron_trajectory とマクロ (Crystal.ElectronTrajectoryStatistics) で共有する。
/// 軌跡は <see cref="MonteCarlo.GetTrajectories"/> (電子の軌跡の窓と同じ既定のモデル) で 1 本ずつ作り、集計だけを残す (全部の軌跡は持たない)。
/// 座標: 電子は −Z へ入射し、試料の表面は原点を通る。核へ渡す傾斜 t (ラジアン、窓と同じく負) で、深さ d = Y sin t − Z cos t、
/// 入射面の中で表面に沿った座標 s = Y cos t + Z sin t (正 = ビームが表面に沿って進む側、下り)、入射点からの距離 r = √(X² + s²)。
/// 非弾性の損失 ΔE は、その事象の点 (線分の終点) に置く (離散の損失モデルと整合。二次電子・X 線による運び出しは追わない局所付与の近似)。
/// 設計の査読: .project-guidance/reports/codex2_261218_mcp_stereo_traj/a1.md §2〜4</summary>
public static class ElectronTrajectoryStatistics
{
    public const double MinKev = 5, MaxKev = 30, MaxTiltDeg = 80, ThresholdKev = 2;
    public const int MinElectrons = 100, MaxElectrons = 20000;

    /// <summary>分位 (p50・p90・p95)</summary>
    public readonly record struct Quantiles(double P50, double P90, double P95);

    /// <summary>図に描く 1 本の軌跡 (入射面への投影)。S・D は nm、E は keV。脱出した軌跡の最後の点は表面との交点</summary>
    public sealed record Path(float[] S, float[] D, float[] E, bool Escaped);

    public sealed record Result(
        int Electrons, double Kev, double TiltDeg, double MeanZ, double MeanA, double DensityGPerCm3, double MeanIonizationEv,
        Quantiles PenetrationDepthNm, Quantiles EnergyLossDepthNm, Quantiles EnergyLossRadiusNm,
        double LossWeightedMeanDepthNm, double LossWeightedMeanShiftNm,
        int Backscattered, double BackscatterCoefficient, double BackscatterLow95, double BackscatterHigh95,
        double? BseMeanEnergyKev, double? BseEnergySdKev, double? BseEnergySeKev, Quantiles? BseMaxDepthNm,
        double TrackedLossFraction, double EscapedEnergyFraction, double CutoffResidualFraction,
        double KanayaOkayamaRangeNm, double CsdaRangeNm, double LossModelMeanRatio, double HistogramBinNm,
        Path[] Paths);

    /// <summary>Kanaya–Okayama の電子の到達範囲 [µm]: R = 0.0276 A E^1.67 / (Z^0.89 ρ) (A: g/mol、E: keV、ρ: g/cm³)。
    /// 垂直入射の目安。Crystallography.Controls の FormBeamInteraction の表と同じ式</summary>
    public static double KanayaOkayamaRangeMicron(double z, double a, double densityGPerCm3, double kev) =>
        0.0276 * a * Math.Pow(kev, 1.67) / (Math.Pow(z, 0.89) * densityGPerCm3);

    /// <summary>平均の組成と密度。組成が無効 (原子が無い・元素が範囲外) か密度が正でなければ ArgumentException</summary>
    public static (double Z, double A, double Nv, double JEv, double Density) Material(Crystal c)
    {
        c.GetFormulaAndDensity();
        var (z, a, nv, j) = MonteCarlo.GetMeanAtomicParameters(c.Atoms);
        if (!(z >= 1) || !(a > 0) || !double.IsFinite(j) || !(j > 0))
            throw new ArgumentException("The crystal has no valid atoms (elements Z = 1 to 99 with positive occupancy).");
        if (!double.IsFinite(c.Density) || !(c.Density > 0))
            throw new ArgumentException("The density of the crystal is not a positive number (check the cell and the atoms).");
        return (z, a, nv, j, c.Density);
    }

    /// <summary>電子を electrons 本追って集計する。tiltDeg は傾斜の大きさ (0〜80°、窓の負の傾斜と同じ向き)。paths 本までの軌跡を図用に残す。threads は並列の上限</summary>
    public static Result Run(Crystal c, double kev, double tiltDeg, int electrons, int paths = 150, int threads = 0, CancellationToken ct = default)
    {
        if (!(kev >= MinKev && kev <= MaxKev)) throw new ArgumentException($"The accelerating voltage is from {MinKev} to {MaxKev} kV.");
        if (!(tiltDeg >= 0 && tiltDeg <= MaxTiltDeg)) throw new ArgumentException($"The tilt is from 0 to {MaxTiltDeg} degrees.");
        if (electrons is < MinElectrons or > MaxElectrons) throw new ArgumentException($"The number of electrons is from {MinElectrons} to {MaxElectrons}.");
        var (z, a, nv, j, rho) = Material(c);
        var t = -tiltDeg * Math.PI / 180;
        var monte = new MonteCarlo(z, a, rho, kev, t, ThresholdKev,
            MonteCarlo.StoppingPowerModels.BetheRelativisticJoyLuo, MonteCarlo.ElasticScatteringModels.MottNistSampler2023, MonteCarlo.InelasticScatteringModels.DiscreteBulkDiimfpApproximation,
            valenceElectronCount: nv, atoms: c.Atoms, meanIonizationPotentialEv: j);
        double sinT = Math.Sin(t), cosT = Math.Cos(t);
        var ko = KanayaOkayamaRangeMicron(z, a, rho, kev) * 1000;
        var bin = ko / 4000; // 損失の重みつきの分布の刻み (到達範囲の目安の 1/4000)

        var maxDepth = new double[electrons];
        var escapedEnergy = new double[electrons]; // 脱出しなければ NaN
        var kept = new Path?[Math.Min(paths, electrons)];
        var acc = new Acc();
        var lockObj = new object();
        var options = new ParallelOptions { MaxDegreeOfParallelism = threads > 0 ? threads : -1, CancellationToken = ct };
        Parallel.For(0, electrons, options, () => new Acc(), (i, _, local) =>
        {
            var tr = monte.GetTrajectories();
            double dMax = 0, prevE = tr[0].e;
            for (int k = 1; k < tr.Count; k++)
            {
                var (p, e) = tr[k];
                var d = p.Y * sinT - p.Z * cosT;
                if (d > dMax) dMax = d;
                var loss = prevE - e;
                prevE = e;
                if (loss > 0 && d >= 0)
                {
                    var s = p.Y * cosT + p.Z * sinT;
                    local.Add(d, Math.Sqrt(p.X * p.X + s * s), s, loss, bin);
                }
            }
            maxDepth[i] = dMax;
            var last = tr[^1].p;
            var escaped = tr.Count > 1 && last.Y * sinT - last.Z * cosT < 0;
            escapedEnergy[i] = escaped ? tr[^1].e : double.NaN;
            if (escaped) local.Escaped += tr[^1].e; else local.Residual += tr[^1].e;
            if (i < kept.Length)
            {
                var n = tr.Count;
                float[] ss = new float[n], dd = new float[n], ee = new float[n];
                for (int k = 0; k < n; k++)
                {
                    var (p, e) = tr[k];
                    (ss[k], dd[k], ee[k]) = ((float)(p.Y * cosT + p.Z * sinT), (float)(p.Y * sinT - p.Z * cosT), (float)e);
                }
                if (escaped && n >= 2 && dd[n - 2] > dd[n - 1]) // 表面との交点まで戻す
                {
                    var f = dd[n - 2] / (dd[n - 2] - dd[n - 1]);
                    (ss[n - 1], dd[n - 1]) = (ss[n - 2] + f * (ss[n - 1] - ss[n - 2]), 0);
                }
                kept[i] = new Path(ss, dd, ee, escaped);
            }
            return local;
        }, local => { lock (lockObj) acc.Merge(local); });

        var bse = Enumerable.Range(0, electrons).Where(i => !double.IsNaN(escapedEnergy[i])).ToArray();
        int nb = bse.Length;
        double eta = (double)nb / electrons, zz = 1.959963984540054, n0 = electrons;
        var center = (eta + zz * zz / (2 * n0)) / (1 + zz * zz / n0);
        var half = zz * Math.Sqrt(eta * (1 - eta) / n0 + zz * zz / (4 * n0 * n0)) / (1 + zz * zz / n0);
        double? mean = null, sd = null, se = null;
        if (nb > 0)
        {
            mean = bse.Average(i => escapedEnergy[i]);
            if (nb > 1)
            {
                var m = mean.Value;
                sd = Math.Sqrt(bse.Sum(i => (escapedEnergy[i] - m) * (escapedEnergy[i] - m)) / (nb - 1));
                se = sd / Math.Sqrt(nb);
            }
        }
        var (target, pdf) = monte.GetBulkLossSamplerMoments(kev);
        var total = electrons * kev;
        return new Result(electrons, kev, tiltDeg, z, a, rho, j,
            Exact(maxDepth), acc.Depth.Quantiles(bin), acc.Radius.Quantiles(bin),
            acc.SumW > 0 ? acc.SumWD / acc.SumW : double.NaN, acc.SumW > 0 ? acc.SumWS / acc.SumW : double.NaN,
            nb, eta, Math.Max(0, center - half), Math.Min(1, center + half),
            mean, sd, se, nb > 0 ? Exact([.. bse.Select(i => maxDepth[i])]) : null,
            acc.SumW / total, acc.Escaped / total, acc.Residual / total,
            ko, monte.GetCsdaRangeMicron(kev) * 1000, target > 0 ? pdf / target : double.NaN, bin,
            [.. kept.Where(p => p != null).Select(p => p!)]);
    }

    /// <summary>標本の分位 (線形補間、type 7)</summary>
    static Quantiles Exact(double[] v)
    {
        var s = v.OrderBy(x => x).ToArray();
        double q(double p)
        {
            var h = (s.Length - 1) * p; var lo = (int)Math.Floor(h); var hi = Math.Min(lo + 1, s.Length - 1);
            return s[lo] + (h - lo) * (s[hi] - s[lo]);
        }
        return new Quantiles(q(0.5), q(0.9), q(0.95));
    }

    /// <summary>重みつきの分布 (刻み bin、必要に応じて伸ばす)</summary>
    sealed class Hist
    {
        public double[] W = new double[1024];
        public void Add(double x, double w, double bin)
        {
            var k = (int)Math.Min(x / bin, int.MaxValue - 1);
            if (k >= W.Length) Array.Resize(ref W, Math.Max(k + 1, W.Length * 2));
            W[k] += w;
        }
        public void Merge(Hist o)
        {
            if (o.W.Length > W.Length) Array.Resize(ref W, o.W.Length);
            for (int k = 0; k < o.W.Length; k++) W[k] += o.W[k];
        }
        /// <summary>累積が p に届く位置 (刻みの中は一様とみなして補間)</summary>
        public Quantiles Quantiles(double bin)
        {
            var total = W.Sum();
            if (!(total > 0)) return new Quantiles(double.NaN, double.NaN, double.NaN);
            double q(double p)
            {
                double cum = 0, goal = p * total;
                for (int k = 0; k < W.Length; k++)
                {
                    if (W[k] > 0 && cum + W[k] >= goal) return (k + (goal - cum) / W[k]) * bin;
                    cum += W[k];
                }
                return W.Length * bin;
            }
            return new Quantiles(q(0.5), q(0.9), q(0.95));
        }
    }

    sealed class Acc
    {
        public readonly Hist Depth = new(), Radius = new();
        public double SumW, SumWD, SumWS, Escaped, Residual;
        public void Add(double d, double r, double s, double w, double bin)
        {
            Depth.Add(d, w, bin); Radius.Add(r, w, bin);
            SumW += w; SumWD += w * d; SumWS += w * s;
        }
        public void Merge(Acc o)
        {
            Depth.Merge(o.Depth); Radius.Merge(o.Radius);
            SumW += o.SumW; SumWD += o.SumWD; SumWS += o.SumWS; Escaped += o.Escaped; Residual += o.Residual;
        }
    }
}
