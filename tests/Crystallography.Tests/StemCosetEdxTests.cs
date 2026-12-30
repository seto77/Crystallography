using System.ComponentModel;
using System.Numerics;
using FourierOptions = MathNet.Numerics.IntegralTransforms.FourierOptions;
using FourierTransform = MathNet.Numerics.IntegralTransforms.Fourier; // Crystallography にも Fourier がある
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261220Cl 新規: 行列共有の方法の STEM-EDX (出口の波から、電離の核で深さを積分する)。式を別に書いた直接の伝播との照合、極薄の極限の像の解析解、対称・解き方・原点・検出器に依らないこと、正で厚さとともに増えること、RunSTEM の経路</summary>
[Collection("Bethe global settings")]
public class StemCosetEdxTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.015;
    private static readonly double K0 = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV), Lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(KV);

    private const string SrTiO3 = """
data_SrTiO3
_cell_length_a 3.905
_cell_length_b 3.905
_cell_length_c 3.905
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Sr1 Sr 0 0 0 1
Ti1 Ti 0.5 0.5 0.5 1
O1 O 0.5 0.5 0 1
""";

    /// <summary>原点を (x, y, z) だけ移して P 1 で書いた SrTiO₃。1/8 では、鏡映の並進の位相が ±i になる反射がある</summary>
    private static string Shifted(double x, double y, double z)
    {
        string Site(string element, int n, double a, double b, double c) => FormattableString.Invariant($"{element}{n} {element} {(a + x) % 1} {(b + y) % 1} {(c + z) % 1} 1");
        return SrTiO3[..SrTiO3.IndexOf("Sr1")].Replace("P m -3 m", "P 1") + string.Join("\n", Site("Sr", 1, 0, 0, 0), Site("Ti", 1, 0.5, 0.5, 0.5), Site("O", 1, 0.5, 0.5, 0), Site("O", 2, 0.5, 0, 0.5), Site("O", 3, 0, 0.5, 0.5));
    }

    private static Crystal Load(string cif, double biso)
    {
        var c = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, biso / 100, 0, new double[6], new double[6], c.CellValue);
        c.RotationMatrix = new Matrix3D();
        return c;
    }

    private static IonizationData Ion(int z, IonizationShell shell) => IonizationDataProvider.Resolve(new(z, shell), KV);

    /// <summary>X 線の線の系列 (光子の数) のチャネルは xraylib があるときだけ解決できる (試験の出力フォルダには無いことがある)。無ければ殻のチャネルで代える</summary>
    private static IonizationShell Series(IonizationShell series, IonizationShell shell) => Xraylib.Enabled && Xraylib.CosterKronigEnabled ? series : shell;

    private static BetheMethod.StemCosetResult Solve(Crystal crystal, IonizationData[] ions, double pMax, double[] thicknesses, int layers = 0, bool tds = false, double step = 0.004, int size = 3, double resolution = 0.07,
        Matrix3D rotation = null, double cs = 5e5, double delta = 0, double[] defocus = null, double source = 0, (double, double)? detector = null, bool lens = false) // 261222Cl 変更: lens (レンズの重み) を追加
    {
        rotation ??= crystal.RotationMatrix;
        var grid = StemDirectionGrid.Create(crystal, rotation, KV, Conv, step, maxGrowth: 4, lensWeights: lens);
        return new BetheMethod(crystal).StemCosetElasticResearch(grid, pMax, KV, cs, delta, new System.Drawing.Size(size, size), resolution, source, rotation, thicknesses, defocus ?? [-20.0], Conv, detector?.Item1 ?? 0.01, detector?.Item2 ?? 0.03,
            thread: 8, holzLayers: layers, potentialLayers: layers, tds: tds, ions: ions);
    }

    private static double MaxDiff(double[][][][] a, double[][][][] b) => a.Zip(b, (x, y) => x.SelectMany(t => t).Zip(y.SelectMany(t => t), (p, q) => p.Zip(q, (u, v) => Math.Abs(u - v)).Max() / q.Max()).Max()).Max();

    /// <summary>2 次元の Σ_g v_g e^{±2πi g·x/n} (規格化の係数なし)</summary>
    private static void Transform(Complex[] v, int n, int sign)
    {
        var line = new Complex[n];
        for (int pass = 0; pass < 2; pass++)
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++) line[j] = pass == 0 ? v[i * n + j] : v[j * n + i];
                if (sign > 0) FourierTransform.Inverse(line, FourierOptions.NoScaling); else FourierTransform.Forward(line, FourierOptions.NoScaling);
                for (int j = 0; j < n; j++) if (pass == 0) v[i * n + j] = line[j]; else v[j * n + i] = line[j];
            }
    }

    /// <summary>独立の参照: プローブの位置ごとに波を実空間の格子の上で伝播し (行列も入射方向の組も使わない)、深さごとの ∫|ψ(r)|² V_ion(r) dr を足す。像の位置・符号・規格化・収差の向きがすべて効く。
    /// 静止格子と、吸収のある格子の両方</summary>
    [NativeStemFact]
    public void MatchesDirectPropagationForEachProbePosition()
    {
        const double pMax = 18; double[] thicknesses = [2.5, 7.0]; const double cs = 5e5, defocus = -20;
        using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_SYMMETRY", null), ("RECIPRO_STEM_COSET_PROP", null), ("RECIPRO_STEM_COSET_TDSKERNEL", null));
        foreach (double biso in new[] { 0, 0.6 })
        {
            var crystal = Load(SrTiO3, biso);
            IonizationData[] ions = [Ion(38, IonizationShell.LTotal), Ion(22, IonizationShell.K), Ion(8, IonizationShell.K)];
            var result = Solve(crystal, ions, pMax, thicknesses, cs: cs, defocus: [defocus], size: 2, resolution: 0.083);
            var grid = StemDirectionGrid.Create(crystal, crystal.RotationMatrix, KV, Conv, 0.004, maxGrowth: 4);
            var (bethe, mat) = (new BetheMethod(crystal), crystal.RotationMatrix * crystal.MatrixInverseTransposed);
            int m1 = grid.M1, m2 = grid.M2, n = 64; while (n < 5 * pMax / (grid.B1.X / m1 * 1) && n < 1024) n *= 2; // 4 pMax 以上 (2 つの p の差と、その和)
            var (e1, e2) = (new PointD(grid.B1.X / m1, grid.B1.Y / m1), new PointD(grid.B2.X / m2, grid.B2.Y / m2));
            double k2 = K0 * K0 + bethe.getU(KV, (0, 0, 0), new Vector3DBase(0, 0, 0)).Real.Real, kIn = Math.Sqrt(k2);
            static int Signed(int i, int n) => i < n / 2 ? i : i - n;
            PointD P(int at) => new(Signed(at / n, n) * e1.X + Signed(at % n, n) * e2.X, Signed(at / n, n) * e1.Y + Signed(at % n, n) * e2.Y);
            Complex[] Real(Func<(int, int, int), Complex> coefficient) // Σ_G c_G e^{2πiG·r}
            {
                var v = new Complex[n * n]; int r1 = n / 2 / m1, r2 = n / 2 / m2;
                for (int i = -r1 + 1; i < r1; i++) for (int j = -r2 + 1; j < r2; j++)
                    {
                        double gx = i * grid.B1.X + j * grid.B2.X, gy = i * grid.B1.Y + j * grid.B2.Y; if (gx * gx + gy * gy > 4 * pMax * pMax * (1 + 1e-9)) continue;
                        v[((i * m1 + n) % n) * n + (j * m2 + n) % n] = coefficient((i * grid.H1.H + j * grid.H2.H, i * grid.H1.K + j * grid.H2.K, i * grid.H1.L + j * grid.H2.L));
                    }
                Transform(v, n, 1); return v;
            }
            // ポテンシャルは ReciPro の U の共役 (弾性・吸収とも)。電離は負の位相の係数をそのまま使う
            var potential = Real(hkl => { if (hkl == (0, 0, 0)) return Complex.ImaginaryOne * Complex.Conjugate(bethe.getU(KV, hkl, mat * hkl).Imag) / (2 * kIn); var (re, im) = bethe.getU(KV, hkl, mat * hkl); return (Complex.Conjugate(re) + Complex.ImaginaryOne * Complex.Conjugate(im)) / (2 * kIn); });
            var sources = ions.Select(ion => Real(hkl => 2 * Math.PI / K0 * bethe.ComputeIonizationU(hkl, mat, ion, K0))).ToArray();
            var kinetic = new double[n * n]; var inside = new bool[n * n];
            for (int at = 0; at < n * n; at++) { double p2 = P(at).Length2; inside[at] = p2 <= pMax * pMax * (1 + 1e-12); if (inside[at]) kinetic[at] = Math.Sqrt(k2 - p2) - kIn; }

            var shift = (crystal.RotationMatrix * (crystal.A_Axis + crystal.B_Axis + crystal.C_Axis) / 2).ToPointD;
            var image = new double[ions.Length, thicknesses.Length, 4];
            Parallel.For(0, 4, pixel =>
            {
                var probe = new PointD(0.083 * (pixel % 2 - 1.0), -0.083 * (pixel / 2 - 1.0)) + shift;
                var psi = new Complex[n * n]; int count = 0;
                for (int q = 0; q < grid.Points.Length; q++)
                {
                    if (!grid.Incident[q]) continue;
                    var (i, j) = grid.Points[q]; var kk = new PointD(i * e1.X + j * e2.X, i * e1.Y + j * e2.Y); double q2 = kk.Length2;
                    psi[((i + n) % n) * n + (j + n) % n] = Complex.Exp(new Complex(0, -2 * Math.PI * (kk * probe) - Math.PI * Lambda * (q2 * defocus + cs * Lambda * Lambda * q2 * q2 / 2))); count++;
                }
                for (int at = 0; at < psi.Length; at++) psi[at] /= Math.Sqrt(count);
                var rule = new MathNet.Numerics.Integration.GaussLegendreRule(0, 1, 5); double z = 0; var sum = new double[ions.Length]; const int Order = 24;
                for (int t = 0; t < thicknesses.Length; t++)
                {
                    int steps = (int)Math.Ceiling((thicknesses[t] - z) / 0.25); double h = (thicknesses[t] - z) / steps; z = thicknesses[t];
                    for (int s = 0; s < steps; s++)
                    {
                        var terms = new Complex[Order][]; terms[0] = psi; // (2πi h H)^m ψ / m! (H = 基底の中へ切った 運動エネルギー + ポテンシャル)
                        for (int m = 1; m < Order; m++)
                        {
                            var w = (Complex[])terms[m - 1].Clone(); Transform(w, n, 1); for (int at = 0; at < w.Length; at++) w[at] *= potential[at] / (n * n); Transform(w, n, -1);
                            for (int at = 0; at < w.Length; at++) w[at] = inside[at] ? (w[at] + kinetic[at] * terms[m - 1][at]) * new Complex(0, 2 * Math.PI * h / m) : Complex.Zero;
                            terms[m] = w;
                        }
                        Complex[] At(double x) { var w = new Complex[n * n]; double c = 1; foreach (var term in terms) { for (int at = 0; at < w.Length; at++) w[at] += c * term[at]; c *= x; } return w; }
                        for (int g = 0; g < rule.Order; g++)
                        {
                            var w = At(rule.GetAbscissa(g)); Transform(w, n, 1); // ψ(r)
                            for (int c = 0; c < ions.Length; c++) { double v = 0; for (int at = 0; at < w.Length; at++) v += (w[at].Real * w[at].Real + w[at].Imaginary * w[at].Imaginary) * sources[c][at].Real; sum[c] += rule.GetWeight(g) * h * v / (n * n); } // 実空間の格子の平均 = Σ_pp′ ψ_p* W_{p−p′} ψ_p′
                        }
                        psi = At(1);
                    }
                    for (int c = 0; c < ions.Length; c++) image[c, t, pixel] = sum[c];
                }
            });
            for (int c = 0; c < ions.Length; c++) for (int t = 0; t < thicknesses.Length; t++)
                {
                    double[] direct = [.. Enumerable.Range(0, 4).Select(x => image[c, t, x])], shared = result.ImageIonByChannel[c][t][0];
                    double diff = direct.Zip(shared, (x, y) => Math.Abs(x - y)).Max() / direct.Max();
                    output.WriteLine($"B {biso} {ions[c].Target.ShortLabel} {thicknesses[t]} nm ({n} x {n}): direct {string.Join(" ", direct.Select(v => v.ToString("e6")))}; shared {string.Join(" ", shared.Select(v => v.ToString("e6")))}; {diff:e1}");
                    Assert.True(direct.Max() > 1.05 * direct.Min(), "位置による差が小さすぎて、向きの検査にならない");
                    Assert.True(diff < 1e-7, $"{ions[c].Target.ShortLabel}: {diff:e2}");
                }
        }
    }

    /// <summary>極薄の極限では、像の 1 周期の平均 = σ Σ占有率 × 厚さ / 単位胞の体積。静止格子でも 0 にならない</summary>
    [NativeStemFact]
    public void ThinLimit_IsTheNumberOfAtomsTimesTheCrossSection()
    {
        foreach (double biso in new[] { 0, 0.5 })
        {
            var crystal = Load(SrTiO3, biso); crystal.Atoms[1].Occ = 0.7;
            IonizationData[] ions = [Ion(22, IonizationShell.K), Ion(8, IonizationShell.K), Ion(38, IonizationShell.LTotal), Ion(22, Series(IonizationShell.KAlpha, IonizationShell.L3))];
            double[] atoms = [0.7, 3, 1, 0.7]; const double t = 0.001;
            var r = Solve(crystal, ions, 15, [t, 2 * t]);
            for (int c = 0; c < ions.Length; c++)
                for (int i = 0; i < 2; i++)
                {
                    double expected = ions[c].TotalCrossSectionNm2 * atoms[c] * t * (i + 1) / crystal.Volume;
                    Assert.Equal(1, r.IonMean[c][i][0] / expected, 2e-4);
                }
            Assert.All(r.IonHermitian, v => Assert.True(v < 1e-12)); Assert.All(r.IonQ0Imag, v => Assert.True(v < 1e-12));
        }
    }

    /// <summary>極薄の極限の像を、行列も ReciPro の電離の係数 (ComputeIonizationU) も使わずに書いた解析解と比べる。収差なし・点光源・投影の核では、像の Fourier 係数は
    /// t × (差が q になる入射方向の対の割合) × σ/V · F(|q|/2) · Σ 占有率·exp(−B q²/4)·e^{−2πiq·r} (q = 対称の無い結晶の逆格子)。原子の位置の向き・複素の位相・規格化が効く。
    /// 261222Cl 変更: レンズの重みを使うと、対の割合は、刻みに依らず (2 つの円の重なりの面積) / (円の面積) そのものになる (粗い刻み 4 mrad でも、方向を無限に細かくした値)</summary>
    [NativeStemFact]
    public void ThinLimit_ImageOfAsymmetricCell()
    {
        foreach (bool lens in new[] { false, true }) ThinLimitImage(lens); // 261222Cl 変更: 中身を ThinLimitImage へ移した
    }

    private void ThinLimitImage(bool lens)
    {
        // x・y に中心も鏡映も無い P 1 の単位胞 (Ti が 3 個)
        string cif = SrTiO3[..SrTiO3.IndexOf("Sr1")].Replace("P m -3 m", "P 1") + "Ti1 Ti 0.11 0.23 0.4 1\nTi2 Ti 0.52 0.36 0.1 0.6\nTi3 Ti 0.30 0.81 0.7 0.8\nO1 O 0.7 0.6 0.2 1";
        (double X, double Y, double Occ)[] atoms = [(0.11, 0.23, 1), (0.52, 0.36, 0.6), (0.30, 0.81, 0.8)];
        var crystal = Load(cif, 0.5); var ion = Ion(22, IonizationShell.K); const int size = 4; double a = crystal.A, resolution = a / size;
        double[] t = [0.0005, 0.001]; var r = Solve(crystal, [ion], 22, t, size: size, resolution: resolution, cs: 0, defocus: [0.0], lens: lens);
        var grid = StemDirectionGrid.Create(crystal, crystal.RotationMatrix, KV, Conv, 0.004, maxGrowth: 4);
        Assert.Equal((1.0, 0.0), (Math.Round(grid.B1.X * a, 9), Math.Round(grid.B1.Y * a, 9))); // b₁ = a*、b₂ = ±b*
        double sign = Math.Round(grid.B2.Y * a, 9); Assert.Equal(1, Math.Abs(sign));
        var incident = grid.Points.Where((_, n) => grid.Incident[n]).Select(p => (p.I, p.J)).ToHashSet();
        double worst = 0, peak = 0; var expected = new double[size * size];
        for (int y = 0; y < size; y++) for (int x = 0; x < size; x++)
            {
                double px = resolution * (x - size / 2.0) + a / 2, py = -resolution * (y - size / 2.0) + a / 2; Complex sum = 0; // 像の中心は単位胞の中心
                for (int i = -8; i <= 8; i++) for (int j = -8; j <= 8; j++)
                    {
                        // int pairs = incident.Count(p => incident.Contains((p.I + i * grid.M1, p.J + j * grid.M2))); if (pairs == 0) continue; // 261222Cl 変更前
                        double gx = i / a, gy = j * sign / a, radius = Math.Sin(Conv) / Lambda, x0 = Math.Min(1, Math.Sqrt(gx * gx + gy * gy) / (2 * radius));
                        double share = lens ? 2 / Math.PI * (Math.Acos(x0) - x0 * Math.Sqrt(1 - x0 * x0)) : (double)incident.Count(p => incident.Contains((p.I + i * grid.M1, p.J + j * grid.M2))) / incident.Count; // 261222Cl 変更: 重みありは解析解
                        if (share <= 0) continue;
                        double s = Math.Sqrt(gx * gx + gy * gy) / 2; var f = new double[1]; ion.Shape.Evaluate([s], f);
                        sum += share * f[0] * Math.Exp(-0.005 * s * s) * atoms.Aggregate(Complex.Zero, (v, p) => v + p.Occ * Complex.Exp(new Complex(0, 2 * Math.PI * (gx * (px - p.X * a) + gy * (py - p.Y * a)))));
                    }
                expected[y * size + x] = ion.TotalCrossSectionNm2 / crystal.Volume * sum.Real;
            }
        for (int i = 0; i < size * size; i++) // 2 つの厚さから、厚さ 0 での像 / 厚さを外挿する
        {
            double got = 2 * r.ImageIonByChannel[0][0][0][i] / t[0] - r.ImageIonByChannel[0][1][0][i] / t[1];
            worst = Math.Max(worst, Math.Abs(got - expected[i])); peak = Math.Max(peak, expected[i]);
        }
        output.WriteLine($"{(lens ? "overlap weights" : "counted pairs")}: {worst / peak:e2}; {string.Join(" ", expected.Select(v => v.ToString("e3")))}");
        Assert.True(expected.Min() < 0.5 * peak); Assert.True(worst / peak < 1e-5, $"{worst / peak:e2}");
    }

    /// <summary>電離の数は、どの位置でも正で、厚さとともに増える (周期の途中の厚さ、HOLZ の層を入れた波、熱振動の有無)。核を深さ方向に 1 周期で平均しているので成り立つ。
    /// 深さの Fourier 級数を途中で切った核 (|d| ≤ 1、研究用) では、入口の Sr-O の面に無い Ti の電離が負になる</summary>
    [NativeStemFact]
    public void PositiveAndIncreasingWithThickness()
    {
        double[] t = [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.3905, 0.5, 1, 3, 10];
        foreach (double biso in new[] { 0, 0.5 })
        {
            BetheMethod.StemCosetResult Get(string layers) { using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_IONLAYERS", layers)); return Solve(Load(SrTiO3, biso), [Ion(22, IonizationShell.K), Ion(38, IonizationShell.LTotal)], 16, t, layers: 1, tds: biso > 0, size: 4, resolution: 0.39 / 4); }
            var r = Get(null);
            foreach (var image in r.ImageIonByChannel)
            {
                Assert.All(image[0][0], v => Assert.Equal(0, v, 1e-15));
                for (int i = 1; i < t.Length; i++) Assert.True(image[i][0].Zip(image[i - 1][0], (now, before) => now - before).Min() > 0, $"B {biso}, {t[i]} nm");
            }
            double negative = Get("1").ImageIonByChannel[0][2][0].Min() / r.ImageIonByChannel[0][2][0].Max();
            output.WriteLine($"B {biso}: smallest Ti-K at 0.1 nm {r.ImageIonByChannel[0][2][0].Min():e2}, with |d| <= 1 {negative:f3} of the peak"); Assert.True(negative < -0.01);
        }
    }

    /// <summary>検出器の角を変えても EDX の像は変わらず、レンズの条件・光源の大きさを変えても 1 周期の平均は変わらない。L 殻の合計は、L₁・L₂・L₃ を別々に求めた像の和</summary>
    [NativeStemFact]
    public void IndependentOfTheDetectorAndLens_AndAdditive()
    {
        var crystal = Load(SrTiO3, 0.5); IonizationData[] ions = [Ion(38, IonizationShell.LTotal), Ion(38, IonizationShell.L1), Ion(38, IonizationShell.L2), Ion(38, IonizationShell.L3)];
        var r = Solve(crystal, ions, 16, [3.0, 8.0], tds: true, defocus: [0.0, -30.0]);
        Assert.True(MaxDiff(Solve(crystal, ions, 16, [3.0, 8.0], tds: true, defocus: [0.0, -30.0], detector: (0.05, 0.2)).ImageIonByChannel, r.ImageIonByChannel) < 1e-12);
        var lens = Solve(crystal, ions, 16, [3.0, 8.0], tds: true, defocus: [40.0, -60.0], cs: 1e6, delta: 6, source: 0.08);
        Assert.True(MaxDiff(lens.ImageIonByChannel, r.ImageIonByChannel) > 0.05);
        for (int c = 0; c < ions.Length; c++) for (int t = 0; t < 2; t++) for (int d = 0; d < 2; d++) Assert.Equal(1, lens.IonMean[c][t][d] / r.IonMean[c][0 + t][0], 1e-10);
        for (int t = 0; t < 2; t++) for (int d = 0; d < 2; d++) for (int i = 0; i < 9; i++)
                    Assert.Equal(1, Enumerable.Range(1, 3).Sum(c => r.ImageIonByChannel[c][t][d][i]) / r.ImageIonByChannel[0][t][d][i], 1e-10);
    }

    /// <summary>解き方 (FFT の伝播 / 固有分解)、対称を使うか、EDX を一緒に求めるかで、像は変わらない。HOLZ の層と、並進が深さの成分を持つ対称 (Si のダイヤモンド映進) を含む</summary>
    [NativeStemFact]
    public void IndependentOfTheSolverSymmetryAndOtherSignals()
    {
        foreach (var (name, cif, ion, layers) in new[] { ("Si [001]", StemDepthPhaseTests.SiCifText, Ion(14, IonizationShell.K), 1), ("SrTiO3 [001]", SrTiO3, Ion(8, IonizationShell.K), 0), ("rutile [001]", StemDirectionGridTests.RutileCifText, Ion(22, IonizationShell.K), 1),
            ("SrTiO3 [001], origin at (1/8, 1/8, 1/8)", Shifted(0.125, 0.125, 0.125), Ion(22, IonizationShell.K), 1) })
        {
            var crystal = Load(cif, 0.5);
            BetheMethod.StemCosetResult Get(string solver, string symmetry, bool edx = true, bool tds = true)
            {
                using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_PROP", solver), ("RECIPRO_STEM_COSET_SYMMETRY", symmetry), ("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_TDSKERNEL", null));
                return Solve(crystal, edx ? [ion] : null, 14, [4.0, 15.0], layers, tds, delta: 3, source: 0.05);
            }
            var full = Get(null, null);
            Assert.True(full.SymmetryOrder > 1);
            var eigen = Get("evd", null); var noSymmetry = Get(null, "0"); var alone = Get(null, null, tds: false); var without = Get(null, null, edx: false);
            double a = MaxDiff(eigen.ImageIonByChannel, full.ImageIonByChannel), b = MaxDiff(noSymmetry.ImageIonByChannel, full.ImageIonByChannel), c = MaxDiff(alone.ImageIonByChannel, full.ImageIonByChannel);
            double d = MaxDiff(without.ImageElaByDetector, full.ImageElaByDetector), e = MaxDiff(without.ImageTdsByDetector, full.ImageTdsByDetector);
            output.WriteLine($"{name}: eigen {a:e1}, no symmetry {b:e1}, EDX alone {c:e1}; elastic {d:e1}, TDS {e:e1}; {full.ImageIonByChannel[0][1][0].Min():e3}-{full.ImageIonByChannel[0][1][0].Max():e3}");
            Assert.Equal(without.SymmetryOrder, full.SymmetryOrder); // 電離の係数の照合で、正しい対称 (並進の位相が ±i のものも) を捨てていない
            Assert.True(a < 1e-6 && b < 1e-8 && c < 1e-6, $"{name}: {a:e2} {b:e2} {c:e2}"); // c: 一緒に求めるかで深さの求積の点の数が変わる
            Assert.True(d < 1e-12 && e < 1e-12, $"{name}: {d:e2} {e:e2}");
            Assert.Null(without.ImageIonByChannel); Assert.Null(alone.ImageTdsByDetector);
        }
    }

    /// <summary>同じ位置の原子を占有率で 2 つに分けても像は同じ。原点を移すと、その分だけ像が動く</summary>
    [NativeStemFact]
    public void SplitSitesAndOriginShift()
    {
        var crystal = Load(SrTiO3, 0.5); IonizationData[] ions = [Ion(38, IonizationShell.LTotal)];
        var whole = Solve(crystal, ions, 14, [6.0]);
        var split = Load(SrTiO3.Replace("Sr1 Sr 0 0 0 1", "Sr1 Sr 0 0 0 0.35\nSr2 Sr 0 0 0 0.65"), 0.5);
        Assert.True(MaxDiff(Solve(split, ions, 14, [6.0]).ImageIonByChannel, whole.ImageIonByChannel) < 1e-10);

        // 4 × 4 画素、刻み a/4。原点を +a/4 だけ x へ移した P 1 の結晶の像は、1 画素だけ右へ動く (261230Cl 訂正)
        double a = crystal.A; var before = Solve(crystal, ions, 14, [6.0], size: 4, resolution: a / 4).ImageIonByChannel[0][0][0];
        var after = Solve(Load(Shifted(0.25, 0, 0), 0.5), ions, 14, [6.0], size: 4, resolution: a / 4).ImageIonByChannel[0][0][0];
        for (int y = 0; y < 4; y++) for (int x = 0; x < 4; x++) Assert.Equal(1, after[y * 4 + (x + 1) % 4] / before[y * 4 + x], 1e-8);
        Assert.True(before.Max() > 1.3 * before.Min());
    }

    private static StemIonizationRequest[] Requests() => [new(new(22, IonizationShell.K)), new(new(8, IonizationShell.K)), new(new(38, Series(IonizationShell.LAlpha, IonizationShell.L3)))];

    /// <summary>RunSTEM を終わりまで待つ</summary>
    /// <param name="cancelAfter">始めてから取り消すまでの時間 (ms)。負なら取り消さない</param>
    /// <param name="bethe">前の結果が残っている計算機 (null なら新しく作る)</param>
    private static (StemSimulationResult, RunWorkerCompletedEventArgs) Run(Crystal crystal, StemIonizationRequest[] requests, StemCalculationOptions options, double[] thicknesses, int beams = 60, int div = 9, double slice = 2, double cs = 5e5, int cancelAfter = -1,
        BetheMethod bethe = null, Func<(long, long)> memory = null, double kv = KV, double conv = Conv)
    {
        bethe ??= new BetheMethod(crystal) { StemPhysicalMemoryForTest = memory }; using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null;
        void Completed(object s, RunWorkerCompletedEventArgs e) { args = e; done.Set(); }
        bethe.StemCompleted += Completed;
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(beams, kv, cs, 3, slice, new System.Drawing.Size(10, 10), crystal.A / 10, 0, crystal.RotationMatrix, thicknesses, [-5.0], DynamicalRuns.Grid(div, Math.Sin(conv * 1.05)), conv, 0.04, 0.1, thread: 4, ionizations: requests, options: options);
            if (cancelAfter >= 0) { done.Wait(cancelAfter); bethe.CancelSTEM(); }
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM が終わらない"); bethe.StemCompleted -= Completed; Assert.True(args.Error is null, args.Error?.ToString());
        return (bethe.ResultStem, args);
    }

    /// <summary>空きメモリが減ると、EDX のための基底の半径を 10 nm⁻¹ ずつ狭め、それでも足りなければ入射方向別にする。広さと理由は予測・結果の要約・計算条件の記録で一致する (codex2 a50 ②)</summary>
    [NativeStemFact]
    public void Memory_NarrowsTheEdxBasisStepByStep()
    {
        const long total = 68L << 30; var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.005 }; var requests = Requests();
        foreach (var (biso, radii) in new[] { (0.5, new[] { 40, 30 }), (0.2, [50, 40, 30]) })
        {
            var crystal = Load(SrTiO3, biso);
            StemMethodForecast Forecast(double free) => new BetheMethod(crystal) { StemPhysicalMemoryForTest = () => (total, (long)free) }.ForecastStemMethod(options, KV, crystal.RotationMatrix, Conv, 1, 100, thread: 4, edxChannels: requests.Length);
            int Radius(double free) => Forecast(free) is { Method: StemMethod.Coset } f ? (int)Math.Round(Math.Sin(f.ElasticMaxAngle) / Lambda) : 0;
            var steps = new List<(int Radius, double Free)>(); // 半径ごとの、使える最大の空き
            for (double free = 8e9; free > 1e6; free *= 0.97) if (Radius(free) is var now && (steps.Count == 0 || steps[^1].Radius != now)) steps.Add((now, free));
            output.WriteLine($"B {biso}: {string.Join(", ", steps.Select(s => $"{s.Radius} nm^-1 from {s.Free / 1e6:f0} MB"))}");
            Assert.Equal([.. radii, 0], steps.Select(s => s.Radius)); Assert.Equal(StemCosetObstacle.Memory, Forecast(steps[^1].Free).Obstacle);
            foreach (var (radius, free) in steps.Take(radii.Length))
            {
                var (r, _) = Run(crystal, requests, options, [2.0], memory: () => (total, (long)free));
                Assert.Equal((StemMethod.Coset, (double)radius), (r.Method, Math.Round(r.Coset.PMax, 9))); Assert.Equal(radii[0], r.Coset.EdxRadius, 1e-9);
                bool reduced = radius != radii[0]; string text = $"basis radius for EDX reduced from {radii[0]} to {radius} nm^-1 (memory)";
                Assert.Equal((reduced ? StemCosetObstacle.Memory : StemCosetObstacle.None, reduced ? text : ""), (r.Coset.EdxObstacle, r.Coset.EdxBasisNotDefault));
                Assert.Equal(reduced, r.Run.AsciiText.Contains(text)); Assert.Equal(reduced, r.Coset.EdxBasisReduced); Assert.Equal(reduced, r.Coset.Notes.Any(n => n.Contains($"reduced from {radii[0]} to {radius}") && n.Contains("not enough memory")));
            }
            // どの半径でも足りなければ、入射方向別で計算し、理由が結果に残る
            var (last, _) = Run(crystal, requests, options, [2.0], beams: 40, div: 49, cs: 0, memory: () => (total, (long)steps[^1].Free)); // 入射方向別の EDX は、分割が粗いと断られる
            Assert.Equal(StemMethod.Conventional, last.Method); Assert.Null(last.Coset); Assert.Contains("not enough memory", last.MethodReason); Assert.Equal(requests.Length, last.EdxSignals.Length);
        }
    }

    /// <summary>261222Cl 追加: 必要なメモリの見積もりは、その前に試した基底の数によらない (一時、一様な寄与を求める仮のチャネルを、候補を試すたびに 1 つずつ多く数えた)。
    /// 自動で最も狭い半径まで下げたときに断られる空きの量と、同じ半径を初めから指定したときの量を比べる</summary>
    [NativeStemFact]
    public void MemoryEstimate_DoesNotDependOnTheBasesTriedBefore()
    {
        const long total = 68L << 30;
        foreach (double biso in new[] { 0.5, 0.2 })
        {
            var crystal = Load(SrTiO3, biso);
            double Limit(double pMax) // 行列共有を使える最小の空き
            {
                double lo = 1e6, hi = 8e9;
                while (hi / lo > 1 + 1e-6)
                {
                    double free = Math.Sqrt(lo * hi);
                    var f = new BetheMethod(crystal) { StemPhysicalMemoryForTest = () => (total, (long)free) }.ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.005, HolzLayers = 0, PMax = pMax }, KV, crystal.RotationMatrix, Conv, 1, 100, thread: 4, edxChannels: 1);
                    if (f.Method == StemMethod.Coset) hi = free; else lo = free;
                }
                return hi;
            }
            double narrowed = Limit(double.NaN), given = Limit(30); output.WriteLine($"B {biso}: narrowed to 30 nm^-1 {narrowed / 1e6:f3} MB, given {given / 1e6:f3} MB");
            Assert.Equal(1, narrowed / given, 1e-5);
        }
    }

    /// <summary>加速電圧が低く、EDX の既定の半径が半波数を超えるとき、狭めた半径 (予測と同じ) で計算し、理由が結果の要約・注意・計算条件の記録に残る (一時、理由が空で「指定した半径」と書かれた。codex2 a51 A-1)</summary>
    [NativeStemFact]
    public void LowVoltage_ReducesTheEdxBasisWithTheReason()
    {
        const double kv = 30, conv = 0.16; // EDX の断面積は 30 kV 以上。その電圧で半波数 (71.6 nm⁻¹) に届くのは、B = 0 で、収束半角がこれほど大きいとき (収束の円の半径 22.8 + 20 + EDX のための 30)
        var crystal = Load(SrTiO3, 0); var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.02 }; StemIonizationRequest[] one = [new(new(8, IonizationShell.K))];
        double radius = Math.Sin(new BetheMethod(crystal).ForecastStemMethod(options, kv, crystal.RotationMatrix, conv, 1, 100, thread: 4, edxChannels: 1).ElasticMaxAngle) / UniversalConstants.Convert.EnergyToElectronWaveLength(kv);
        var result = Run(crystal, one, options, [1.0], kv: kv, conv: conv).Item1; var s = result.Coset; string text = "basis radius for EDX reduced from 72.83 to 62.83 nm^-1 (low voltage)";
        output.WriteLine($"{s.PMax} nm^-1, {s.HolzLayers} layer(s): {string.Join(" / ", s.Notes)}");
        Assert.Equal((62.83, 62.83, 72.83), (Math.Round(radius, 2), Math.Round(s.PMax, 2), Math.Round(s.EdxRadius, 2))); Assert.True(s.HolzLayers >= 1);
        Assert.Equal((StemCosetObstacle.LowVoltage, text, true, false), (s.EdxObstacle, s.EdxBasisNotDefault, s.EdxBasisReduced, s.RadiusGiven)); Assert.Contains(text, result.Run.AsciiText);
        Assert.Contains(s.Notes, n => n.Contains("reduced from 72.83 to 62.83 nm^-1: at 72.83 nm^-1, the basis radius must be smaller than half the electron wave number") && n.Contains("71.64 nm^-1")); Assert.DoesNotContain(s.Notes, n => n.Contains("specified"));
    }

    /// <summary>負の画素を 0 にした診断: EDX は、最大の画素の 5 % より深いか、平均が 1 % より増えたときに知らせる。信号の大きさの単位にはよらない (弾性・TDS には −1e-8 の絶対値の条件もある)</summary>
    [Fact]
    public void NegativePixels_AreReportedRelativeToTheSignal()
    {
        foreach (double scale in new[] { 1, 1e-12 })
            foreach (var (pixels, reported) in new (double[], bool)[] { ([1, 1, 1, 0.5], false), ([1, 1, 1, -0.02], false), ([1, 1, 1, -0.06], true),
                ([.. Enumerable.Repeat(1.0, 8), -0.049], false), ([.. Enumerable.Repeat(1.0, 8), -0.051], true), ([1, .. Enumerable.Repeat(0.0, 98), -0.009], false), ([1, .. Enumerable.Repeat(0.0, 98), -0.011], true) }) // 2 行目の初めの 2 つは 5 % だけ、残りは 1 % だけの条件 (平均の増分は 0.6 % と、深さ 1 % 前後)
            {
                double[] plane = [.. pixels.Select(x => x * scale)]; var stats = BetheMethod.ClampStemPlane(plane, 2, 1, false);
                Assert.True(plane.All(x => x >= 0)); Assert.Equal(pixels.Min() * scale, stats.MinBeforeClamp); Assert.Equal((2, 1), (stats.ThicknessIndex, stats.DefocusIndex));
                Assert.Equal(reported, new StemSignalMap { ClampStats = [stats] }.WorstNegative != null); Assert.Equal(reported && scale == 1, stats.Significant);
            }
        Assert.Throws<NotFiniteNumberException>(() => BetheMethod.ClampStemPlane([1, double.NaN], 0, 0, false));
    }

    /// <summary>熱振動の強さと EDX の基底の半径、結果に付く注意 (熱振動の無い原子・長い周期・指定した半径)</summary>
    [NativeStemFact]
    public void EdxBasisFollowsTheThermalVibration()
    {
        double Radius(Crystal c, int edx) => Math.Sin(new BetheMethod(c).ForecastStemMethod(new() { StructureMatrix = true, AngularStep = 0.005, HolzLayers = 0 }, KV, c.RotationMatrix, Conv, 1, 100, thread: 4, edxChannels: edx).ElasticMaxAngle) / Lambda;
        foreach (var (biso, expected) in new[] { (0.5, 40), (0.3, 40), (0.29, 50), (0.01, 50), (0, 60) })
        {
            var c = Load(SrTiO3, biso); Assert.Equal(expected, Radius(c, 1), 1e-9); Assert.Equal(30, Radius(c, 0), 1e-9);
        }
        var mixed = Load(SrTiO3, 0.5); mixed.Atoms[2].Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.001, 0, new double[6], new double[6], mixed.CellValue);
        Assert.Equal(50, Radius(mixed, 1), 1e-9); mixed.Atoms[2].Occ = 0; Assert.Equal(40, Radius(mixed, 1), 1e-9); // 占有率 0 の原子は数えない

        var narrow = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.005, PMax = 20, HolzLayers = 0 }; StemIonizationRequest[] one = [new(new(22, IonizationShell.K))];
        string[] Notes(Crystal c) => Run(c, one, narrow, [1.0]).Item1.Coset.Notes;
        static bool Has(string[] notes, string text) => notes.Any(n => n.Contains(text));
        var still = Notes(Load(SrTiO3, 0)); Assert.True(Has(still, "no thermal vibration") && Has(still, "The specified basis radius (20 nm^-1)") && Has(still, "(60 nm^-1)")); Assert.False(Has(still, "repeats every"));
        // 周期 1.17 nm に Sr が 1 つだけの人工の結晶。3 層のうち 1 層だけに 1 % の Pb がある結晶でも出す (弾性散乱では周期が 1/3 に見えるので、像に効く最初のラウエ帯からは分からない。codex2 a51 A-3。そのため、同じ単位胞をくり返しただけの結晶でも出る)
        static string Long(string sites) => SrTiO3[..SrTiO3.IndexOf("Sr1")].Replace("P m -3 m", "P 1").Replace("length_c 3.905", "length_c 11.715") + sites;
        var layered = Notes(Load(Long("Sr1 Sr 0 0 0 1\nTi1 Ti 0.5 0.5 0.1667 1\nTi2 Ti 0.5 0.5 0.5 1\nTi3 Ti 0.5 0.5 0.8333 1"), 0.5)); Assert.True(Has(layered, "repeats every 1.17 nm")); Assert.False(Has(layered, "no thermal vibration"));
        Assert.True(Has(Notes(Load(Long(string.Join("\n", Enumerable.Range(0, 3).Select(n => FormattableString.Invariant($"Sr{n + 1} Sr 0 0 {n / 3.0} {(n == 0 ? 0.99 : 1)}\nTi{n + 1} Ti 0.5 0.5 {(n + 0.5) / 3} 1"))) + "\nPb1 Pb 0 0 0 0.01"), 0.5)), "repeats every 1.17 nm"));
    }

    /// <summary>HOLZ の層を入れた製品と同じ組み合わせ (運動量を区別した TDS の核は層の差 1 まで、電離の核は 0 だけ、チャネルは 3 つ)。EDX を一緒に求めても弾性・TDS の像は変わらず、EDX は固有分解・局所の TDS の核のときと同じ</summary>
    [NativeStemFact]
    public void LayeredMomentumKernelWithSeveralChannels()
    {
        foreach (var (name, cif, z) in new[] { ("rutile", StemDirectionGridTests.RutileCifText, new[] { 22, 8, 22 }), ("SrTiO3, shifted origin", Shifted(0.125, 0.25, 0.3), [22, 8, 38]) })
        {
            var crystal = Load(cif, 0.4); IonizationData[] ions = [Ion(z[0], IonizationShell.K), Ion(z[1], IonizationShell.K), Ion(z[2], z[2] == 38 ? IonizationShell.LTotal : IonizationShell.L3)];
            BetheMethod.StemCosetResult Get(bool edx, string kernel = "exact", string solver = null, string symmetry = null)
            {
                using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_TDSKERNEL", kernel), ("RECIPRO_STEM_COSET_PROP", solver), ("RECIPRO_STEM_COSET_PRUNE", "0"), ("RECIPRO_STEM_COSET_SYMMETRY", symmetry), ("RECIPRO_STEM_COSET_NTHETA", "16"), ("RECIPRO_STEM_COSET_NPHI", "12"));
                return Solve(crystal, edx ? ions : null, 13, [2.0, 9.0], 1, true, delta: 3);
            }
            var full = Get(true); var without = Get(false); var eigen = Get(true, solver: "evd"); var local = Get(true, "local"); var plain = Get(true, symmetry: "0");
            double a = MaxDiff(without.ImageElaByDetector, full.ImageElaByDetector), b = MaxDiff(without.ImageTdsByDetector, full.ImageTdsByDetector), c = MaxDiff(eigen.ImageIonByChannel, full.ImageIonByChannel);
            double d = MaxDiff(local.ImageIonByChannel, full.ImageIonByChannel), e = MaxDiff(local.ImageTdsByDetector, full.ImageTdsByDetector), f = MaxDiff(eigen.ImageTdsByDetector, full.ImageTdsByDetector), g = MaxDiff(plain.ImageIonByChannel, full.ImageIonByChannel);
            output.WriteLine($"{name}: elastic {a:e1}, TDS {b:e1} without EDX; eigen: EDX {c:e1}, TDS {f:e1}; local TDS kernel: EDX {d:e1}, TDS {e:e1}; no symmetry (of {full.SymmetryOrder}) {g:e1}");
            Assert.True(a < 1e-12 && b < 1e-12 && d < 1e-12, $"{name}: {a:e2} {b:e2} {d:e2}"); Assert.True(c < 1e-6 && f < 1e-6 && g < 1e-8, $"{name}: {c:e2} {f:e2} {g:e2}"); Assert.True(e > 1e-3); // 核の違いは TDS にだけ出る
        }
    }

    /// <summary>電離の核の層の差 M を波の層 L より多く入れたとき (研究用の照合の参照) も、対称を使うかで像は変わらない。対称の照合は、使う層の差の全部を見る (codex2 a50 ③)</summary>
    [NativeStemFact]
    public void SymmetryCoversTheLayersOfTheIonizationKernel()
    {
        foreach (var (name, cif, z) in new[] { ("rutile", StemDirectionGridTests.RutileCifText, 22), ("SrTiO3, shifted origin", Shifted(0.125, 0.25, 0.3), 22), ("Si", StemDepthPhaseTests.SiCifText, 14) })
        {
            var crystal = Load(cif, 0.3);
            BetheMethod.StemCosetResult Get(string symmetry) { using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_SYMMETRY", symmetry), ("RECIPRO_STEM_COSET_IONLAYERS", "2")); return Solve(crystal, [Ion(z, IonizationShell.K)], 13, [0.13, 5.0], 1); }
            var (full, plain) = (Get(null), Get("0")); double d = MaxDiff(plain.ImageIonByChannel, full.ImageIonByChannel);
            output.WriteLine($"{name}: {full.SymmetryOrder} operations, {d:e1}"); Assert.True(full.SymmetryOrder > 1 && d < 1e-8, $"{name}: {d:e2}");
        }
    }

    /// <summary>層の差 2 の電離の核でだけ破れる鏡映を除く。鏡映で入れ替わる 2 本の Ti の列の高さが 0, 1/2 と 1/4, 3/4 で、鏡面の上に Sr があると、Ti の係数は層の差 0 で同じ、1 でどちらも 0、2 で符号が逆になる</summary>
    [NativeStemFact]
    public void SymmetryBrokenOnlyByTheSecondLayerDifferenceIsExcluded()
    {
        var crystal = Load(SrTiO3[..SrTiO3.IndexOf("Sr1")].Replace("P m -3 m", "P 1") + "Ti1 Ti 0.25 0 0 1\nTi2 Ti 0.25 0 0.5 1\nTi3 Ti 0.75 0 0.25 1\nTi4 Ti 0.75 0 0.75 1\nSr1 Sr 0 0 0 1", 0.1);
        BetheMethod.StemCosetResult Get(string symmetry, string layers) { using var env = new StemCosetTests.EnvironmentScope(("RECIPRO_STEM_COSET_SYMMETRY", symmetry), ("RECIPRO_STEM_COSET_IONLAYERS", layers)); return Solve(crystal, [Ion(22, IonizationShell.K)], 18, [0.17, 3.0], 1); }
        var (average, full, plain) = (Get(null, "0"), Get(null, "2"), Get("0", "2")); double d = MaxDiff(plain.ImageIonByChannel, full.ImageIonByChannel), m = MaxDiff(average.ImageIonByChannel, plain.ImageIonByChannel);
        output.WriteLine($"{average.SymmetryOrder} operations with the averaged kernel, {full.SymmetryOrder} with layer differences up to 2 ({d:e1}); effect of the layers {m:e1}");
        Assert.Equal((4, 2), (average.SymmetryOrder, full.SymmetryOrder)); Assert.True(d < 1e-8 && m > 1e-4, $"{d:e2} {m:e2}");
    }

    /// <summary>前の結果があるときに途中で取り消しても、前の結果がそのまま残り、例外にならない (表を作っている間、伝播している間など)</summary>
    [NativeStemFact]
    public void CancellingKeepsThePreviousResult()
    {
        var crystal = Load(SrTiO3, 0.5); var bethe = new BetheMethod(crystal); var requests = Requests();
        var (first, _) = Run(crystal, requests, new() { StructureMatrix = true, AngularStep = 0.005 }, [2.0], bethe: bethe); int cancelled = 0;
        foreach (int delay in new[] { 0, 10, 40, 100, 200, 400, 800 })
        {
            var (kept, args) = Run(crystal, requests, new() { StructureMatrix = true, AngularStep = 0.0015, HolzLayers = 1 }, [20.0, 60.0], bethe: bethe, cancelAfter: delay);
            if (!args.Cancelled) break; // 計算のほうが先に終わった
            cancelled++; Assert.Same(first, kept); Assert.Equal(3, kept.EdxSignals.Length);
        }
        output.WriteLine($"{cancelled} cancelled"); Assert.True(cancelled >= 3);
    }

    /// <summary>RunSTEM の経路: EDX を指定しても行列共有の方法で計算し、弾性・TDS の像は変わらない。チャネルは指定の順、量の種類と計算条件の記録、静止格子、取り消し</summary>
    [NativeStemFact]
    public void RunSTEM_CalculatesEdxWithTheSharedMatrices()
    {
        var options = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.004, PMax = 30 }; // EDX の有無で同じ基底にする
        var requests = Requests();
        var sto = Load(SrTiO3, 0.5);
        var (with, _) = Run(sto, requests, options, [5.0, 0.4]);
        var (without, _) = Run(sto, null, options, [5.0, 0.4]);
        Assert.Equal((StemMethod.Coset, ""), (with.Method, with.MethodReason));
        Assert.Equal(requests.Select(r => r.Channel), with.EdxSignals.Select(s => s.Channel));
        Assert.Equal([SignalQuantity.IonizationVacanciesGenerated, SignalQuantity.IonizationVacanciesGenerated, requests[2].Channel.Shell == IonizationShell.LAlpha ? SignalQuantity.XrayPhotonsGenerated : SignalQuantity.IonizationVacanciesGenerated], with.EdxSignals.Select(s => s.Quantity));
        Assert.Contains("EDX: 3 channel(s)", with.Coset.DetailText); Assert.DoesNotContain("EDX", without.Coset.DetailText); Assert.Contains("EDX Z=22 K", with.Run.DetailText); Assert.Contains("EDX: 3 channel(s), local ionization kernel", with.Run.DetailText);
        foreach (var (x, y) in new[] { (with.ImageEla, without.ImageEla), (with.ImageTDS, without.ImageTDS) })
            Assert.True(MaxDiff([x.Planes], [y.Planes]) < 1e-12);
        // 基底の半径の自動は、EDX を求めるときだけ広い (40 nm⁻¹ = 100 mrad 以上)。それより狭ければ注意が付く
        Assert.Contains(with.Coset.Notes, n => n.Contains("smaller than the default for EDX")); Assert.DoesNotContain(without.Coset.Notes, n => n.Contains("EDX"));
        // 1 単位胞を 10 × 10 画素 (像の細かさに足りる) で撮った像の平均は 1 周期の平均。0.4 nm では σN t/V に近い
        foreach (var s in with.EdxSignals)
        {
            double atoms = s.Channel.Z == 8 ? 3 : 1, mean = s.Image.Planes[1][0].Average() / (s.Data.TotalCrossSectionNm2 * atoms * 0.4 / sto.Volume);
            output.WriteLine($"{s.Channel.ShortLabel}: 0.4 nm {mean:f4} x sigma N t / V, residual {s.HermitianResidualMax:e1}, min before clamp {s.MinPixelBeforeClamp:e2}");
            Assert.InRange(mean, 0.95, 1.1); Assert.True(s.HermitianResidualMax < 1e-12 && s.MinPixelBeforeClamp > 0);
        }
        // 入射方向別の方法とは、どちらも十分に細かい角の刻み (行列共有は 1.5 mrad 以下、入射方向別は約 0.66 mrad) で比べる。薄い試料では近く、5 nm では入射方向別がビームの打ち切りで少なめに出る (80 → 160 本で差が縮む)
        var fine = new StemCalculationOptions { StructureMatrix = true, AngularStep = 0.0015 }; var (shared, _) = Run(sto, requests, fine, [0.4, 5.0], cs: 0);
        Assert.Equal(StemMethod.Coset, shared.Method); Assert.Equal(40, shared.Coset.PMax, 1e-9); Assert.DoesNotContain(shared.Coset.Notes, n => n.Contains("EDX"));
        StemSimulationResult[] old = [.. new[] { 80, 160 }.Select(n => Run(sto, requests, fine with { Method = StemMethod.Conventional }, [0.4, 5.0], beams: n, div: 49, slice: 0.2, cs: 0).Item1)];
        Assert.All(old, r => Assert.Equal(StemMethod.Conventional, r.Method));
        for (int c = 0; c < requests.Length; c++)
        {
            double Mean(StemSimulationResult r, int t) => r.EdxSignals[c].Image.Planes[t][0].Average() / shared.EdxSignals[c].Image.Planes[t][0].Average() - 1;
            double[] thin = [.. old.Select(r => Mean(r, 0))], thick = [.. old.Select(r => Mean(r, 1))]; double shape = MaxDiff([[old[1].EdxSignals[c].Image.Planes[0]]], [[shared.EdxSignals[c].Image.Planes[0]]]);
            output.WriteLine($"{requests[c].Channel.ShortLabel}: per direction (80, 160 beams) / shared - 1: 0.4 nm {thin[0]:f4} {thin[1]:f4} (largest difference / peak {shape:f4}), 5 nm {thick[0]:f4} {thick[1]:f4}");
            Assert.True(Math.Abs(thin[1]) < 0.03 && shape < 0.06, $"{thin[1]:f4} {shape:f4}"); Assert.True(Math.Abs(thick[1]) < Math.Abs(thick[0]) && Math.Abs(thick[1]) < 0.16, $"{thick[0]:f4} {thick[1]:f4}");
        }
        // q ごとの係数を残す指定は入射方向別の方法だけ。自動は入射方向別を選び、行列共有を指定すると断る
        StemIonizationRequest[] raw = [requests[0] with { CaptureRawIq = true }];
        var (kept, _) = Run(sto, raw, options, [1.0], beams: 30, div: 49); Assert.Equal(StemMethod.Conventional, kept.Method); Assert.Contains("CaptureRawIq", kept.MethodReason); Assert.NotNull(kept.EdxSignals[0].IqBeforeSymmetrization);
        Assert.Contains("CaptureRawIq", Assert.Throws<InvalidOperationException>(() => Run(sto, raw, options with { Method = StemMethod.Coset }, [1.0])).Message);
        var (none, cancelled) = Run(sto, requests, fine, [20.0, 60.0], cancelAfter: 0); Assert.True(cancelled.Cancelled); Assert.Null(none);
        var (still, _) = Run(Load(SrTiO3, 0), requests, options, [5.0]);
        Assert.Equal(StemMethod.Coset, still.Method);
        Assert.All(still.EdxSignals, s => Assert.True(s.Image.Planes[0][0].Min() > 0));
        Assert.All(still.ImageTDS.Planes[0][0], v => Assert.Equal(0, v));
    }
}
