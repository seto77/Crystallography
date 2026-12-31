using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261118Cl 新規 (codex2 第 5 回「符号の公開回帰は今入れる価値がある」): 非局所の吸収の積分 (<see cref="AtomStatic.ES.FactorImaginaryAnnular(double, Vector3DBase, Vector3DBase, double, double, double, int, int, bool, AbsorptionElasticModel?)"/>)
/// の座標の約束。積分器は入射を K₀ = +k₀ẑ と決め打ちし、ビーム K₀ + g から終状態への散乱を組む。殻の上のビーム (|K₀ + g| = k₀) では、
/// 平面波 K₀ + g の全散乱断面積は向きに依らないので、全球の対角 U′(g,g) は U′(0,0) に等しい。これが成り立つのは g の z 成分を
/// 入射の向き (+z) で測ったときだけで、z の符号を逆にすると外れる。EBSD のマスターパターン (結晶の座標系を固定し、方向ごとに入射を変える) で
/// 非局所の吸収を直すときは、この約束に合わせて −Rg, −Rh (= 入射 K̂₀ を +ẑ へ送る変換) を渡す (ワークフロー wf_axis_261118 の結論)</summary>
[Collection("Bethe global settings")]
public class NonLocalAbsorptionAxisTests
{
    /// <summary>261231Cl 追加: EBSD の非局所の吸収は、どの入射方向でも局所の吸収とほぼ同じ (全立体角の積分なので、差は励起誤差の分だけ)。
    /// 入射の向きを取り違えると前方の値の数十 % ずれる。行列積の経路と対ごとの積分 (異方性の原子で使う) も一致する</summary>
    [Fact]
    public void EbsdAbsorption_FollowsTheIncidentDirection()
    {
        const double kV = 20;
        var b = new BetheMethod(EbsdBackSourceAxisTests.GaAs(0.5)); // 対称心が無いので、共役の取り違えも分かる
        typeof(BetheMethod).GetProperty("AccVoltage", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic).SetValue(b, kV);
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV);
        foreach (var d in new Vector3DBase[] { new(0, 0, -1), new(0, 0, 1), new(0.3, 0.5, -0.8), new(0.9, 0.1, 0.2) })
        {
            var k = Vector3DBase.Normarize(d);
            var beams = b.Find_gVectors(Matrix3D.IdentityMatrix, k0 * k, k, 24);
            int n = beams.Length;
            Complex[] product = new Complex[n * n], pairs = new Complex[n * n];
            b.AddNonLocalAbsorption(beams, k0 * k, b.CreateStemNonLocalKernelPlan(kV, 0, Math.PI, 60, -64), product);
            b.AddNonLocalAbsorption(beams, k0 * k, null, pairs);
            double forward = product[0].Magnitude, local = 0, path = 0;
            for (int col = 0; col < n; col++)
                for (int row = 0; row < n; row++)
                {
                    local = Math.Max(local, (product[row + col * n] - Complex.ImaginaryOne * b.getU(kV, beams[col] - beams[row]).Imag).Magnitude / forward);
                    path = Math.Max(path, (product[row + col * n] - pairs[row + col * n]).Magnitude / forward);
                }
            Assert.True(n > 15 && local is > 0 and < 0.01, $"({d.X}, {d.Y}, {d.Z}) {n} beams: |non-local - local| / U'(0) = {local:e2}");
            Assert.True(path < 1e-10, $"({d.X}, {d.Y}, {d.Z}): |product - pairs| / U'(0) = {path:e2}");
        }
    }

    /// <summary>261231Cl 追加: マスターパターンの計算を通しても、非局所の吸収と局所の吸収の強度の差は小さい (入射の向きを取り違えていたときは 18 % に達した)</summary>
    [Fact]
    public void EbsdMasterPattern_NonLocalAbsorptionIsCloseToLocal()
    {
        double[] Run(bool nonLocal, int block = 1)
        {
            var bethe = new BetheMethod(EbsdMemoOrderTests.RockSalt("Au2", 0.55, 79, 79, 0.005, 0.005)) { EbsdRepresentativeDirectionBlockSize = block };
            Vector3DBase[] dirs = [.. MasterPattern.CreateDirectionsSquare(11, MasterPattern.Hemisphere.PositiveZ), .. MasterPattern.CreateDirectionsSquare(11, MasterPattern.Hemisphere.NegativeZ)];
            using var done = new ManualResetEventSlim();
            Exception error = null;
            bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
            bethe.RunEBSDNew(32, [20], Matrix3D.IdentityMatrix, [10.0, 50.0], dirs, BetheMethod.Solver.Auto, 4, useNonLocalAbsorption: nonLocal);
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "EBSD did not finish");
            Assert.Null(error);
            double[] result = [.. bethe.Disks[0].SelectMany(x => x.Amplitudes.Take(dirs.Length)).Select(a => a.Real * a.Real + a.Imaginary * a.Imaginary)];
            Assert.Equal(2 * dirs.Length, result.Length);
            Assert.All(result, x => Assert.True(double.IsFinite(x) && x > 0));
            return result;
        }
        double[] local = Run(false), nonLocal = Run(true);
        double worst = local.Zip(nonLocal, (x, y) => Math.Abs(y / x - 1)).Max();
        Assert.True(worst is > 0 and < 0.005, $"non-local / local - 1 = {worst:e2}");
        // 近くの画素でポテンシャル行列を共有する設定でも、入射方向ごとに積分する (局所の吸収では、共有で値が変わる)
        Assert.True(nonLocal.Zip(Run(true, 3), (x, y) => Math.Abs(y / x - 1)).Max() < 1e-10);
        Assert.True(local.Zip(Run(false, 3), (x, y) => Math.Abs(y / x - 1)).Max() > 1e-6);
    }

    [Theory]
    [InlineData(20.0, 10.0)]
    [InlineData(20.0, 20.0)]
    [InlineData(10.0, 15.0)]
    public void OnShellDiagonal_EqualsForwardValue_OnlyWhenZIsTheIncidentDirection(double kV, double gt)
    {
        var es = AtomStatic.ElectronScatteringPeng[14][0];
        const double m = 0.005; // nm² (B 0.5 Å²)
        var model = AbsorptionElasticModel.TemariHybrid;
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV);
        double gz = Math.Sqrt(k0 * k0 - gt * gt) - k0; // |k₀ẑ + g| = k₀ (殻の上)
        var onShell = new Vector3DBase(gt * Math.Cos(0.3), gt * Math.Sin(0.3), gz);
        var mirrored = new Vector3DBase(onShell.X, onShell.Y, -gz); // z の符号を逆にした (入射と逆向きの軸で測った) ベクトル
        var zero = new Vector3DBase(0, 0, 0);
        // 山 (K_f = K₀ + g) が球の上に乗るので、製品の (60, 20) では φ の求積の誤差が 1e-3 を超える (反証の担当の測定)。細かい点数で比べる
        const int nTheta = 256, nPhi = 128;
        double u00 = es.FactorImaginaryAnnular(kV, zero, zero, m, 0, Math.PI, nTheta, nPhi, model: model);
        double ugg = es.FactorImaginaryAnnular(kV, onShell, onShell, m, 0, Math.PI, nTheta, nPhi, model: model);
        double umm = es.FactorImaginaryAnnular(kV, mirrored, mirrored, m, 0, Math.PI, nTheta, nPhi, model: model);
        double relOn = ugg / u00 - 1, relMirror = umm / u00 - 1;
        Assert.True(Math.Abs(relOn) < 1e-5, $"{kV} kV |g_t| {gt}: on-shell U'(g,g)/U'(0,0) − 1 = {relOn:e2}");
        Assert.True(Math.Abs(relMirror) > 1e-3, $"{kV} kV |g_t| {gt}: mirrored U'(g,g)/U'(0,0) − 1 = {relMirror:e2} (z の符号で区別できない)");
    }

    /// <summary>261231Cl 追加: 製品の 2 つの入口 (getU の 2 ビームの形と、STEM の中点の核の行列積) は、実験室の座標 (電子は −z へ進む) のビームを受け取る。
    /// 殻の上のビームの全球の対角 U′(g,g) が U′(0,0) に等しいこと (z の符号を取り違えると 1e-3 より大きく外れる)</summary>
    [Fact]
    public void LaboratoryBeams_OnShellDiagonal_EqualsForwardValue()
    {
        const double kV = 20, gt = 20;
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        double k0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(kV), gz = k0 - Math.Sqrt(k0 * k0 - gt * gt); // |(0, 0, −k₀) + g| = k₀
        BetheMethod.Beam[] beams = [new((0, 0, 0), new Vector3DBase(0, 0, 0)), new((1, 2, 3), new Vector3DBase(gt * Math.Cos(0.3), gt * Math.Sin(0.3), gz))]; // 対角では指数 (位相) は効かない
        var b = new BetheMethod(c);
        double[] u = [.. beams.Select(x => b.getU(kV, x, x, 0, Math.PI, 256, 128, cache: false).Imag.Magnitude)];
        Assert.True(Math.Abs(u[1] / u[0] - 1) < 1e-5, $"getU: U'(g,g)/U'(0,0) − 1 = {u[1] / u[0] - 1:e2}");
        var dest = new System.Numerics.Complex[4];
        b.FillStemNonLocalUq(b.CreateStemNonLocalKernelPlan(kV, 0, Math.PI, 256, 128)!, beams, (0, 0, 0), new Vector3DBase(0, 0, 0), dest, 0);
        Assert.True(Math.Abs(dest[3].Magnitude / dest[0].Magnitude - 1) < 1e-5, $"GEMM: U'(g,g)/U'(0,0) − 1 = {dest[3].Magnitude / dest[0].Magnitude - 1:e2}");
        Assert.True(Math.Abs(dest[0].Magnitude / u[0] - 1) < 1e-10);
    }
}
