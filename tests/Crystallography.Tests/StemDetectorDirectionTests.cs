using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261208Cl 新規: STEM の環状検出器の TDS の方向別の核 (StemTdsDetectorModel.DirectionQuadratic、研究の枝)。
/// 核は製品の 2 ベクトルの getU (cache:false) を実際の K で呼んだ値と合い、Local の結果・弾性・EDX は候補の走行の前後で変わらない</summary>
public class StemDetectorDirectionTests
{
    private const double KV = 200, Conv = 0.015, Inner = 0.040, Outer = 0.120;

    /// <summary>二次の補間の一軸の重み: 和が 1、x と x² を再生、端と中点で 0/1、幅 0 は中点 1 つ</summary>
    [Fact]
    public void Axis_WeightsReproduceQuadratics()
    {
        Span<double> n = stackalloc double[3], w = stackalloc double[3];
        foreach (var x in new[] { -1.0, -0.37, 0.25, 0.9, 2.0 })
        {
            Assert.Equal(3, BetheMethod.StemDetectorAxis(x, -1, 2, n, w));
            double s0 = 0, s1 = 0, s2 = 0;
            for (int i = 0; i < 3; i++) { s0 += w[i]; s1 += w[i] * n[i]; s2 += w[i] * n[i] * n[i]; }
            Assert.Equal(1, s0, 12); Assert.Equal(x, s1, 12); Assert.Equal(x * x, s2, 12);
        }
        BetheMethod.StemDetectorAxis(0.5, -1, 2, n, w);
        Assert.Equal(new[] { 0.0, 1.0, 0.0 }, w.ToArray());
        Assert.Equal(1, BetheMethod.StemDetectorAxis(0.3, 0.3, 0.3 + 1e-13, n, w));
        Assert.Equal(1, w[0]);
    }

    /// <summary>核の一つの節点 (Q ≠ 0、K ≠ 0) が、製品の 2 ベクトルの getU を同じ脚で呼んだ値と合う
    /// (getU は θ を折れ目で区切った GL60 × φ GL20、こちらは細かい求積 GL48 × 中点 96 で比べる。符号・共役・列優先・位相の照合)</summary>
    [Fact]
    public void Kernel_MatchesTwoVectorGetU()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var rot = Matrix3D.Rot(new Vector3DBase(1, -1, 0), 0.3) * Matrix3D.Rot(new Vector3DBase(0, 0, 1), 0.2);
        crystal.RotationMatrix = rot;
        var bethe = new BetheMethod(crystal);
        var mat = rot * crystal.MatrixInverseTransposed;
        (int, int, int)[] idx = [(0, 0, 0), (1, 1, 1), (-1, -1, 1), (2, 2, 0), (0, 0, 4), (-1, 1, 1), (3, 1, 1)];
        var beams = idx.Select(h => new BetheMethod.Beam(h, mat * h)).ToArray();
        var q = new BetheMethod.Beam((1, -1, 1), mat * (1, -1, 1));
        double kx = 0.8, ky = -0.5;
        var u = bethe.StemDetectorKernelForTests(KV, beams, q, kx, ky, Inner, Outer, 48, 96);

        double kv = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV);
        Vector3DBase Incident(double x, double y) => new(x, y, -Math.Sqrt(kv * kv - x * x - y * y));
        Vector3DBase DV(Vector3DBase p) => new(p.X, p.Y, -p.Z - kv); // getU の終状態の座標 (+z の入射、k_f − k_inc(0))
        var pk = Incident(kx, ky); var pkq = Incident(kx + q.Vec.X, ky + q.Vec.Y);
        int n = beams.Length;
        double diff = 0, scale = 0;
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
            {
                var a = new BetheMethod.Beam((q.H + beams[i].H, q.K + beams[i].K, q.L + beams[i].L), DV(pkq + beams[i].Vec));
                var b = new BetheMethod.Beam(beams[j].Index, DV(pk + beams[j].Vec));
                var refv = Complex.Conjugate(bethe.getU(KV, a, b, Inner, Outer, cache: false).Imag);
                diff = Math.Max(diff, (u[i + j * n] - refv).Magnitude);
                scale = Math.Max(scale, refv.Magnitude);
            }
        Assert.True(scale > 0);
        Assert.True(diff / scale < 2e-3, $"方向別の核と 2 ベクトルの getU の差 {diff / scale:e2}");
    }

    /// <summary>261208Cl 追加: −Q の核は Q の核の共役転置 (U(−Q, K + Q⊥)ᵢⱼ = conj U(Q, K)ⱼᵢ)。±Q の対で節点の核を使い回す根拠</summary>
    [Fact]
    public void Kernel_MinusQ_IsConjugateTranspose()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var rot = Matrix3D.Rot(new Vector3DBase(1, -1, 0), 0.3) * Matrix3D.Rot(new Vector3DBase(0, 0, 1), 0.2);
        crystal.RotationMatrix = rot;
        var bethe = new BetheMethod(crystal);
        var mat = rot * crystal.MatrixInverseTransposed;
        (int, int, int)[] idx = [(0, 0, 0), (1, 1, 1), (-1, -1, 1), (2, 2, 0), (0, 0, 4), (-1, 1, 1), (3, 1, 1)];
        var beams = idx.Select(h => new BetheMethod.Beam(h, mat * h)).ToArray();
        var q = new BetheMethod.Beam((1, -1, 1), mat * (1, -1, 1));
        var qm = new BetheMethod.Beam((-1, 1, -1), mat * (-1, 1, -1));
        double kx = 0.8, ky = -0.5;
        var u = bethe.StemDetectorKernelForTests(KV, beams, q, kx, ky, Inner, Outer);
        var um = bethe.StemDetectorKernelForTests(KV, beams, qm, kx + q.Vec.X, ky + q.Vec.Y, Inner, Outer);
        int n = beams.Length;
        double diff = 0, scale = u.Max(z => z.Magnitude);
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) diff = Math.Max(diff, (um[i + j * n] - Complex.Conjugate(u[j + i * n])).Magnitude);
        Assert.True(diff <= 1e-12 * scale, $"−Q の核と Q の核の共役転置の差 {diff / scale:e2}");
    }

    /// <summary>261208Cl 追加: 脚の f(s) の表が直接評価と合う (継ぎ目の両側・表の範囲の外も。両方の吸収の模型、軽い元素から重い元素まで)</summary>
    [Theory]
    [InlineData(8, AbsorptionElasticModel.PengTail)]
    [InlineData(14, AbsorptionElasticModel.PengTail)]
    [InlineData(79, AbsorptionElasticModel.PengTail)]
    [InlineData(8, AbsorptionElasticModel.TemariHybrid)]
    [InlineData(14, AbsorptionElasticModel.TemariHybrid)]
    [InlineData(82, AbsorptionElasticModel.TemariHybrid)]
    public void FactorTable_MatchesDirect(int z, AbsorptionElasticModel model)
    {
        var err = BetheMethod.StemDetectorFactorTableMaxError(z, model, 8.0);
        Assert.True(err < 1e-8, $"Z={z} {model}: 表と直接評価の差 {err:e2} (f(0) 比)");
    }

    /// <summary>261208Cl 追加: 脚の AVX2 の道とスカラーの道が丸めの範囲で合う (外角を 0.3 rad に広げて f(s) の継ぎ目の右の区画も通す)</summary>
    [Fact]
    public void Kernel_Avx2LegMatchesScalar()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var rot = Matrix3D.Rot(new Vector3DBase(1, -1, 0), 0.3) * Matrix3D.Rot(new Vector3DBase(0, 0, 1), 0.2);
        crystal.RotationMatrix = rot;
        var bethe = new BetheMethod(crystal);
        var mat = rot * crystal.MatrixInverseTransposed;
        (int, int, int)[] idx = [(0, 0, 0), (1, 1, 1), (-1, -1, 1), (2, 2, 0), (0, 0, 4), (-1, 1, 1), (3, 1, 1), (4, 4, 0), (-3, -3, 3)];
        var beams = idx.Select(h => new BetheMethod.Beam(h, mat * h)).ToArray();
        var q = new BetheMethod.Beam((1, -1, 1), mat * (1, -1, 1));
        Complex[] vec, scalar;
        try
        {
            BetheMethod.StemDetectorLegScalarForTests = false;
            vec = bethe.StemDetectorKernelForTests(KV, beams, q, 0.8, -0.5, Inner, 0.3, 7, 13); // L = 91 (4 の倍数でない残りも通す)
            BetheMethod.StemDetectorLegScalarForTests = true;
            scalar = bethe.StemDetectorKernelForTests(KV, beams, q, 0.8, -0.5, Inner, 0.3, 7, 13);
        }
        finally { BetheMethod.StemDetectorLegScalarForTests = false; }
        double diff = vec.Zip(scalar, (a, b) => (a - b).Magnitude).Max(), scale = scalar.Max(z => z.Magnitude);
        Assert.True(scale > 0);
        Assert.True(diff <= 1e-13 * scale, $"AVX2 とスカラーの脚の核の差 {diff / scale:e2}");
    }

    private sealed record Run(StemSimulationResult Result, Dictionary<(int, bool), Complex[]> Q0);

    private static Run RunStem(Crystal crystal, StemTdsDetectorModel model, bool edx = false, bool observe = false, BetheMethod bethe = null, double[] defocus = null, double tilt = 2e-3)
    {
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), tilt);
        crystal.RotationMatrix = rot;
        bethe ??= new BetheMethod(crystal);
        bethe.StemTdsDetector = model;
        var q0 = new Dictionary<(int, bool), Complex[]>();
        bethe.StemDetectorQ0Observer = observe ? (k, direct, m) => { lock (q0) q0.Add((k, direct), (Complex[])m.Clone()); } : null;
        const int div = 16;
        var sin = Math.Sin(Conv * 1.05);
        var directions = new Vector3DBase[div * div];
        for (int h = 0; h < div; h++)
            for (int w = 0; w < div; w++)
            {
                double x = (w - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin, y = -(h - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin;
                directions[h * div + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
            }
        using var done = new ManualResetEventSlim();
        Exception error = null;
        void Completed(object s, System.ComponentModel.RunWorkerCompletedEventArgs e) { error = e.Error; done.Set(); }
        bethe.StemCompleted += Completed;
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(40, KV, 0, 0, 1.0, new System.Drawing.Size(6, 6), 0.05, 0, rot, [10.0, 20.0], defocus ?? [0.0], directions, Conv, Inner, Outer,
                BetheMethod.Solver.Eigen_Eigen, 2, edx ? [new StemIonizationRequest(new IonizationChannelSpec(14, IonizationShell.K))] : null);
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM が終わらない");
        bethe.StemCompleted -= Completed;
        Assert.True(error == null, error?.ToString());
        return new Run(bethe.ResultStem, q0);
    }

    private static double MaxRel(StemImageStack a, StemImageStack b)
    {
        double d = 0, s = 0;
        for (int t = 0; t < a.Planes.Length; t++)
            for (int f = 0; f < a.Planes[t].Length; f++)
                for (int i = 0; i < a.Planes[t][f].Length; i++)
                {
                    d = Math.Max(d, Math.Abs(a.Planes[t][f][i] - b.Planes[t][f][i]));
                    s = Math.Max(s, Math.Max(Math.Abs(a.Planes[t][f][i]), Math.Abs(b.Planes[t][f][i])));
                }
        return s == 0 ? d : d / s;
    }

    /// <summary>Local → DirectionQuadratic → Local: Local の結果は前後で同じ (候補の走行の状態を持ち越さない)。弾性の像・EDX は核の形に依らない。
    /// 候補の TDS は Local と別の値 (同じ桁)。Both = 弾性 + TDS。記録の欄が実際の形を返す</summary>
    [Fact]
    public void LocalDirectionLocal_ReturnsAndSharedOutputsUnchanged()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var bethe = new BetheMethod(crystal);
        var first = RunStem(crystal, StemTdsDetectorModel.Local, edx: true, bethe: bethe, tilt: 0).Result;
        var cand = RunStem(crystal, StemTdsDetectorModel.DirectionQuadratic, edx: true, bethe: bethe, tilt: 0).Result;
        var last = RunStem(crystal, StemTdsDetectorModel.Local, edx: true, bethe: bethe, tilt: 0).Result;

        Assert.Equal(StemTdsDetectorModel.Local, first.StemTdsDetectorUsed);
        Assert.Equal(StemTdsDetectorModel.DirectionQuadratic, cand.StemTdsDetectorUsed);
        Assert.Equal(StemTdsDetectorModel.Local, last.StemTdsDetectorUsed);
        Assert.Equal(0, first.StemDetectorWorkspaceBytes);
        Assert.True(cand.StemDetectorWorkspaceBytes > 0);
        Assert.Null(cand.StemDetectorRawTds); // 診断の走行でなければ複製しない
        Assert.Contains("direction-quadratic", cand.StemDetectorDetail);

        Assert.True(MaxRel(first.ImageTDS, last.ImageTDS) < 1e-12, "Local の TDS が候補の走行の前後で変わった");
        Assert.True(MaxRel(first.ImageEla, cand.ImageEla) < 1e-12, "弾性の像が核の形で変わった");
        Assert.True(MaxRel(first.EdxSignals[0].Image, cand.EdxSignals[0].Image) < 1e-12, "EDX が核の形で変わった");
        var rel = MaxRel(first.ImageTDS, cand.ImageTDS);
        Assert.True(rel > 1e-6 && rel < 0.5, $"候補と Local の TDS の差 {rel:e2}");
        for (int t = 0; t < cand.ImageBoth.Planes.Length; t++)
            for (int f = 0; f < cand.ImageBoth.Planes[t].Length; f++)
                for (int i = 0; i < cand.ImageBoth.Planes[t][f].Length; i++)
                    Assert.Equal(cand.ImageEla.Planes[t][f][i] + cand.ImageTDS.Planes[t][f][i], cand.ImageBoth.Planes[t][f][i], 12);
    }

    /// <summary>診断の走行: Q = 0 の各 k で補間しない核と使った核を 1 回ずつ通知し、どちらも Hermite。生の TDS の像は厚さの数だけ</summary>
    [Fact]
    public void Q0Observer_ReportsHermitianDirectAndUsed()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var run = RunStem(crystal, StemTdsDetectorModel.DirectionQuadratic, observe: true, defocus: [0.0, 5.0]);
        Assert.NotNull(run.Result.StemDetectorRawTds);
        Assert.Equal(2, run.Result.StemDetectorRawTds.Length);
        var ks = run.Q0.Keys.Select(x => x.Item1).Distinct().ToArray();
        Assert.NotEmpty(ks);
        foreach (var k in ks) { Assert.True(run.Q0.ContainsKey((k, true))); Assert.True(run.Q0.ContainsKey((k, false))); }
        int n = (int)Math.Round(Math.Sqrt(run.Q0.First().Value.Length));
        foreach (var m in run.Q0.Values)
        {
            double r = 0, s = 0;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) { r = Math.Max(r, (m[i + j * n] - Complex.Conjugate(m[j + i * n])).Magnitude); s = Math.Max(s, m[i + j * n].Magnitude); }
            Assert.True(r <= 1e-10 * s, $"Hermite の残差 {r / s:e2}");
        }
    }

    /// <summary>異方性の ADP の結晶は、受理のときに理由を付けて拒否する (worker を起動しない)</summary>
    [Fact]
    public void Anisotropic_RejectedAtAcceptance()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var dsf = crystal.Atoms[0].Dsf;
        dsf.UseIso = false;
        (dsf.Aniso11, dsf.Aniso22, dsf.Aniso33, dsf.Aniso12, dsf.Aniso23, dsf.Aniso31) = (0.002, 0.002, 0.004, 0, 0, 0);
        var bethe = new BetheMethod(crystal) { StemTdsDetector = StemTdsDetectorModel.DirectionQuadratic };
        var ex = Assert.Throws<NotSupportedException>(() => bethe.RunSTEM(20, KV, 0, 0, 1, new System.Drawing.Size(4, 4), 0.05, 0, new Matrix3D(), [5.0], [0.0],
            [new Vector3DBase(0, 0, -1)], Conv, Inner, Outer));
        Assert.Contains("isotropic", ex.Message);
    }
}
