using System.ComponentModel;
using System.Globalization;
using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261223Cl 新規: 凍結フォノンのマルチスライスによる STEM (<see cref="StemMultislice"/>)。
/// 期待する値は、別に作った前向きの凍結フォノンの計算 (GPU)、保存則 (電子の数)、幾何 (投影した原子の位置、焦点の合う深さ) から決める</summary>
[Collection("Bethe global settings")]
public unsafe class StemMultisliceTests(ITestOutputHelper output)
{
    private static readonly CultureInfo IC = CultureInfo.InvariantCulture;
    internal const string STO = "Sr 0 0 0 1 0.5|Ti 0.5 0.5 0.5 1 0.5|O 0.5 0.5 0 1 0.5";

    /// <param name="cell">a b c (Å)、α β γ (°)</param>
    /// <param name="atoms">"元素 x y z 占有率 B (Å²)" を | で区切ったもの</param>
    /// <param name="aniso">異方性の U (Å²、U11 U22 U33 U12 U13 U23) を | で区切ったもの (原子の順)</param>
    internal static Crystal Make(string spaceGroup, double[] cell, string atoms, string aniso = null)
    {
        string[] keys = ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"];
        return ConvertCrystalData.ConvertFromCifText("data_x\n" + string.Concat(keys.Select((k, i) => $"_cell_{k} {(i < cell.Length ? cell[i] : 90).ToString("r", IC)}\n"))
            + $"_symmetry_space_group_name_H-M '{spaceGroup}'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_B_iso_or_equiv\n"
            + string.Concat(atoms.Split('|').Select((a, i) => $"{a.Split(' ')[0]}{i + 1} {a}\n"))
            + (aniso == null ? "" : "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_12\n_atom_site_aniso_U_13\n_atom_site_aniso_U_23\n" + string.Concat(aniso.Split('|').Select((u, i) => $"{atoms.Split('|')[i].Split(' ')[0]}{i + 1} {u}\n")))).ToCrystal();
    }
    internal static Crystal Cubic(string spaceGroup, double a, string atoms) => Make(spaceGroup, [a, a, a], atoms);
    internal static Matrix3D Zone(Crystal c, (int U, int V, int W) z, double tilt = 0, double azimuth = 0.35) => Matrix3D.Rot(new Vector3DBase(Math.Cos(azimuth), Math.Sin(azimuth), 0), tilt) * StemDirectionGridTests.ZoneRotation(c, z.U, z.V, z.W);
    internal static double Lambda(double kv) => UniversalConstants.Convert.EnergyToElectronWaveLength(kv);

    /// <param name="alpha">収束半角、rings = 検出器の環 (どちらも mrad)</param>
    /// <param name="exits">出口の位置 (層の数)。null なら thickness (nm) から決める</param>
    /// <param name="width">入射の方向の刻みを決める幅 (nm、プローブの繰り返しの周期)</param>
    internal static StemMultislice Solve(Crystal c, Matrix3D rot, double kv, double alpha, (double In, double Out)[] rings, double[] thickness, double width, int[] exits = null, int runs = 0, int seed = 1, IonizationData[] channels = null, bool symmetric = true, bool amplitude = false, int threads = 8, double defocus = 0, StemMultisliceOptions how = null, StemStack stack = null) // 261225Cl stack を追加
    {
        how ??= StemMultisliceOptions.Reference with { AverageColumns = false }; // 261225Cl 変更: 計算法そのものの試験は、表面を 1 枚の面に決めたままにする
        double lambda = Lambda(kv); double K(double mrad) => Math.Sin(mrad * 1e-3) / lambda;
        stack ??= how.Stack(c, rot, kv); var symmetry = stack.Symmetry(); if (!symmetric) symmetry = symmetry[..1];
        var step = StemIncidentGrid.ForStep(stack, K(alpha), lambda / width, symmetry); var grid = new StemIncidentGrid(stack, K(alpha), step.M1, step.M2) { AmplitudeWeights = amplitude };
        return new(stack, kv, StemSiteSettings.For(stack, kv, rings.Max(r => K(r.Out)), K(alpha), exits == null ? thickness.Max() : stack.Thickness(exits.Max())), grid, symmetry, [.. rings.Select(r => (K(r.In), K(r.Out)))],
            exits == null ? [.. thickness.Select(t => stack.Exits(t))] : [.. exits.Select(n => new[] { (n, 1.0) })], [defocus], (p, q, f) => Complex.FromPolarCoordinates(1, -Math.PI * lambda * (p.X * p.X + p.Y * p.Y - q.X * q.X - q.Y * q.Y) * f), runs, seed, threads, channels: channels, how: how);
    }
    internal static double Total(StemMultislice s, int signal, int thickness) => s.Mean(s.Elastic[signal][thickness][0]) + s.Mean(s.Diffuse[signal][thickness][0]);

    #region 保存則
    /// <summary>厚さ 0 では、入射した方向がそのまま出る: 収束の円と同じ検出器で 1、内側の円では面積の比、暗視野では 0。傾いていてもよい</summary>
    [Theory] [InlineData(0)] [InlineData(0.05)] [InlineData(0.3)]
    public void Vacuum_IsExact(double tilt)
    {
        var c = Cubic("P m -3 m", 3.905, STO); double inner = Math.Pow(Math.Sin(5e-3) / Math.Sin(10e-3), 2);
        foreach (double width in new[] { 0.3, 0.7, 1.6 })
        {
            var s = Solve(c, Zone(c, (0, 0, 1), tilt), 200, 10, [(0, 10), (0, 5), (5, 20), (10, 20), (80, 250)], [0], width);
            foreach (var (signal, expected) in new[] { (0, 1.0), (1, inner), (2, 1 - inner), (3, 0.0), (4, 0.0) }) { Assert.Equal(expected, Total(s, signal, 0), 1e-9); Assert.Equal(0, s.Mean(s.Diffuse[signal][0][0])); }
            Assert.Equal(1, s.Transmitted[0], 1e-12); Assert.All(s.Values(s.Elastic[0][0][0], [(0, 0), (0.1, 0.07), (-0.2, 0.13)]), v => Assert.Equal(1, v, 1e-9));
        }
    }

    /// <summary>散らされた電子も含めて数えると、検出器をどこまでも広げれば 1 になる。弾性の波から失われた分は、熱散漫散乱として現れる</summary>
    [Fact] public void Diffuse_FillsTheMissingIntensity()
    {
        var c = Cubic("F m -3 m", 3.615, "Cu 0 0 0 1 0.6"); var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(0, 300)], [2, 6], 0.8);
        for (int t = 0; t < 2; t++) { output.WriteLine($"elastic {s.Mean(s.Elastic[0][t][0]):f4} + diffuse {s.Mean(s.Diffuse[0][t][0]):f4} = {Total(s, 0, t):f4} (error {s.Error[0][t]:e1})"); Assert.InRange(Total(s, 0, t), 0.99, 1.003); Assert.Equal(s.Transmitted[t], s.Mean(s.Elastic[0][t][0]), 2e-3); }
        Assert.InRange(s.Mean(s.Diffuse[0][1][0]), 0.1, 0.5);
    }

    /// <summary>どこでも同じ確率で電離するなら、電離の数は、電子の通った層の数に比例する。平均の波による分は (入る波の強度) × 確率の和、散らされた電子による分は残り</summary>
    [Fact] public void UniformIonization_CountsTheLayersPassed()
    {
        var c = Cubic("F m -3 m", 3.615, "Cu 0 0 0 1 0.6"); const int layers = 24; var data = CoherentPathShape.Data with { Target = new(29, IonizationShell.K) };
        var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(80, 200)], null, 0.8, exits: [.. Enumerable.Range(0, layers + 1)], channels: [data]); double each = 1 / s.Stack.Area; // 層 1 枚の確率 = 断面積 1 nm² ÷ 面積
        for (int n = 1; n <= layers; n++)
        {
            double coherent = each * s.Transmitted[..n].Sum(), lost = each * s.Transmitted[..n].Sum(x => 1 - x); Assert.Equal(coherent, s.Mean(s.Elastic[1][n][0]), 1e-4 * coherent);
            if (n == layers) { output.WriteLine($"diffuse {s.Mean(s.Diffuse[1][n][0]) / lost:f4} of the lost electrons (error {s.Error[1][n] / lost:f4})"); Assert.InRange(s.Mean(s.Diffuse[1][n][0]) / lost, 0.94, 1.03); } // 残りは、計算の帯域より高い角へ散らされて失われた電子
        }
    }

    /// <summary>熱振動も無秩序も無い結晶では、熱散漫散乱は 0 で、出口側の計算もしない。弾性の波は電子を失わない (帯域の外へ出るわずかな分を除く)</summary>
    [Fact] public void StaticCrystal_HasNoDiffusePart()
    {
        var c = Cubic("P m -3 m", 3.905, "Sr 0 0 0 1 0|Ti 0.5 0.5 0.5 1 0|O 0.5 0.5 0 1 0"); var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(0, 250), (80, 250)], [4], 0.8, channels: [IonizationDataProvider.Resolve(new(22, IonizationShell.K), 200)]);
        Assert.Null(s.Exit); Assert.False(s.Scatters); Assert.All(s.Diffuse.SelectMany(x => x).SelectMany(x => x).SelectMany(x => x), v => Assert.Equal(Complex.Zero, v)); Assert.All(s.Error.SelectMany(x => x), v => Assert.Equal(0, v));
        Assert.InRange(s.Transmitted[0], 0.985, 1 + 1e-9); Assert.True(s.Mean(s.Elastic[1][0][0]) > 0 && s.Mean(s.Elastic[2][0][0]) > 0);
    }

    /// <summary>電子の数は、混じった席と空席のある結晶 (熱振動があってもなくても)、広い収束角、低い加速電圧でも保たれる。無秩序だけでも散漫散乱は起きる</summary>
    [Fact] public void AllElectronsAreCounted()
    {
        static Crystal Mixed(double b) => Cubic("P m -3 m", 3.95, $"Sr 0 0 0 0.5 {b}|Ba 0 0 0 0.5 {b}|Ti 0.5 0.5 0.5 0.8 {b}|O 0.5 0.5 0 1 {b}"); var copper = Cubic("F m -3 m", 3.615, "Cu 0 0 0 1 0.6");
        foreach (var (name, c, kv, alpha, outer, t, least) in new[] { ("mixed, B = 0.5", Mixed(0.5), 200.0, 10.0, 300.0, 3.95, 0.03), ("mixed, B = 0", Mixed(0), 200, 10, 300, 3.95, 0.01), ("60 mrad", copper, 200, 60, 300, 1.8, 0.01), ("30 kV", copper, 30, 20, 1500, 0.9, 0.01) })
        {
            var s = Solve(c, Zone(c, (0, 0, 1)), kv, alpha, [(0, outer)], [0, t], 0.8, runs: 48); output.WriteLine($"{name}: elastic {s.Mean(s.Elastic[0][1][0]):f4} + diffuse {s.Mean(s.Diffuse[0][1][0]):f4} = {Total(s, 0, 1):f4} (error {s.Error[0][1]:e1})");
            Assert.Equal(1, Total(s, 0, 0), 1e-9); Assert.InRange(Total(s, 0, 1), 0.985, 1.005); Assert.True(s.Mean(s.Diffuse[0][1][0]) > least);
        }
    }

    /// <summary>隣り合う 2 つの環の弾性の像の和は、つなげた 1 つの環の像と同じ。環の縁が強い透過波の円を横切っても、入射の方向の刻みを細かくしたときの像と 0.3 % 以内で合う (縁の点は、検出器に入る面積の割合で数える)</summary>
    [Fact] public void DetectorEdges_ShareTheCells()
    {
        var c = Cubic("P m -3 m", 3.905, STO); (double, double)[] at = [(0.02, 0.05), (0.13, 0.19), (0.2, 0.01), (0, 0)], rings = [(0, 5), (5, 12), (0, 12), (12, 40)]; var (coarse, fine) = (Solve(c, Zone(c, (0, 0, 1)), 200, 10, rings, null, 1.55, exits: [16], runs: 4), Solve(c, Zone(c, (0, 0, 1)), 200, 10, rings, null, 3.1, exits: [16], runs: 4));
        double[][] v = [.. coarse.Elastic.Select(x => coarse.Values(x[0][0], at))], w = [.. fine.Elastic.Select(x => fine.Values(x[0][0], at))]; for (int i = 0; i < at.Length; i++) Assert.Equal(v[2][i], v[0][i] + v[1][i], 1e-6);
        for (int d = 0; d < rings.Length; d++) { output.WriteLine($"{rings[d]} mrad: " + string.Join(" ", v[d].Zip(w[d], (a, b) => (a / b - 1).ToString("e1", IC)))); Assert.All(v[d].Zip(w[d]), x => Assert.InRange(x.First / x.Second, 0.997, 1.003)); }
    }
    #endregion

    #region 別の計算の値
    /// <summary>SrTiO₃ [001]・200 kV・収束 10 mrad・4.686 nm。前向きの凍結フォノン (48 配置、4 × 4 の超格子、GPU。統計誤差は 0.1〜0.6 %) の、3 × 3 の照射位置のうち等価でない 3 種類 (O・Sr の列の間、Sr の列の近く、Ti・O の列) の強度。
    /// 同じ大きさの超格子の 1 つのプローブと比べるので、入射の縁の点は振幅を √面積 とする</summary>
    [Fact] public void MatchesTheFrozenPhononReference() => CompareWithForward(StemMultisliceOptions.Reference with { FineStep = false }, output);
    internal static void CompareWithForward(StemMultisliceOptions how, ITestOutputHelper output) // 261225Cl 変更: 2 つの方法 (StemLadderTests) で使う
    {
        var c = Cubic("P m -3 m", 3.905, STO); var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(20, 50), (80, 250)], [12 * 0.3905], 1.55, channels: [.. new[] { 22, 38 }.Select(z => IonizationDataProvider.Resolve(new(z, IonizationShell.K), 200))], amplitude: true, how: how); // 参照と同じ超格子の刻みのまま比べる
        (double X, double Y)[] at = [.. from i in Enumerable.Range(0, 3) from j in Enumerable.Range(0, 3) select ((i + 0.5) / 3 * 0.3905, (j + 0.5) / 3 * 0.3905)];
        double[][] reference = [[8.8049e-2, 5.4416e-2, 2.8160e-1], [1.6573e-2, 4.0687e-3, 3.4066e-2], [1.7671e-6, 3.8318e-6, 1.0792e-4], [5.1794e-6, 6.4682e-7, 7.0297e-8]]; // 角の 4 点・辺の 4 点の平均と、中心
        for (int d = 0; d < 4; d++)
        {
            var v = s.Values(s.Elastic[d][0][0], at).Zip(s.Values(s.Diffuse[d][0][0], at), (a, b) => a + b).ToArray(); double[] mean = [(v[0] + v[2] + v[6] + v[8]) / 4, (v[1] + v[3] + v[5] + v[7]) / 4, v[4]];
            output.WriteLine($"signal {d}: " + string.Join(" ", mean.Select((x, i) => (x / reference[d][i]).ToString("f4", IC))) + $" (error of the mean {s.Error[d][0] / Total(s, d, 0):f4})"); for (int i = 0; i < 3; i++) Assert.InRange(mean[i] / reference[d][i], 0.97, 1.03);
        }
    }

    internal static StemStack.Occupant Atom(int z, double fraction, double b, double x = 0) => new(z, 0, fraction, x, 0, b / (800 * Math.PI * Math.PI), b / (800 * Math.PI * Math.PI), 0);
    /// <summary>1 つの席の散漫散乱の厳密な式 Σ_a f_a |τ_a(q)|² − |Σ_a f_a τ_a(q) e^{−2π²u_a²q²}|² (τ_a = 動かない原子の芯の散乱の振幅、nm²)</summary>
    internal static Func<double, double, double> Exact(StemSiteTable table, double kv, StemSiteSettings set)
    {
        var o = table.Occupants; var options = new ParallelOptions(); var still = o.Select(x => { StemStack.Occupant[] one = [new(x.Z, 0, 1, 0, 0, 0, 0, 0)]; return new StemSiteTable(one, kv, set, StemSiteTable.Bessel(set, [one], options), options); }).ToArray();
        return (x, y) => { double sum = 0; for (int a = 0; a < o.Length; a++) { var t = still[a].MeanTau(x, y); sum += o[a].Fraction * (t.Real * t.Real + t.Imaginary * t.Imaginary); } var m = table.MeanTau(x, y); return sum - m.Real * m.Real - m.Imaginary * m.Imaginary; };
    }

    /// <summary>原子のまわりの点と、変位の点の集まりから求めた 1 つの席の散漫散乱は、検出器の縁まで厳密な式と合う。大きく振動する原子、分かれた席、混じった席、空席も</summary>
    [Fact] public void LocalPoints_GiveTheScatteringOfTheSite()
    {
        var set = new StemSiteSettings { Band = 114, WaveBand = 60, Aperture = 4, Draws = 0 }; var options = new ParallelOptions();
        foreach (var (name, type) in new (string, StemStack.Occupant[])[] { ("Au, B = 0.5", [Atom(79, 1, 0.5)]), ("Au, B = 5", [Atom(79, 1, 5)]), ("split Pb, B = 2", [Atom(82, 0.5, 2, 0.04), Atom(82, 0.5, 2, -0.04)]), ("Au-Cu, B = 0", [Atom(79, 0.5, 0), Atom(29, 0.5, 0)]), ("Pt and vacancy, B = 1", [Atom(78, 0.6, 1)]), ("Au, B = 0, and Cu, B = 0.5", [Atom(79, 0.5, 0), Atom(29, 0.5, 0.5)]) })
        {
            var t = new StemSiteTable(type, 200, set, StemSiteTable.Bessel(set, [type], options), options); var exact = Exact(t, 200, set); var ring = new int[t.Nodes]; for (int i = 0; i < t.R.Length; i++) for (int n = t.RingStart[i]; n < t.RingStart[i + 1]; n++) ring[n] = i;
            var ratio = new List<double>();
            foreach (double q in new[] { 15.0, 30, 45, 60, 75, 90, 93, 96, 99 }) // 帯域は検出器の縁の 1.15 倍以上なので、99 nm⁻¹ が検出器の縁に当たる
            {
                double found = 0, expected = 0; const int turns = 6;
                for (int j = 0; j < turns; j++)
                {
                    var (sin, cos) = Math.SinCos(Math.PI * (j + 0.3) / turns); double x = q * cos, y = q * sin; Complex[] wave = [.. Enumerable.Range(0, t.Nodes).Select(n => Complex.FromPolarCoordinates(t.Size[ring[n]] / t.RingSize[ring[n]], -2 * Math.PI * (x * t.X[n] + y * t.Y[n])))]; expected += exact(x, y);
                    found += ParallelEnumerable.Range(0, t.Count).Sum(k => { Complex sum = 0; for (int n = 0, at = 2 * k * t.Nodes; n < t.Nodes; n++, at += 2) sum += new Complex(t.Field[at], t.Field[at + 1]) * wave[n]; return sum.Real * sum.Real + sum.Imaginary * sum.Imaginary; });
                }
                ratio.Add(found / expected);
            }
            output.WriteLine($"{name}: {t.Nodes} points, {t.Count} displacements: " + string.Join(" ", ratio.Select(x => x.ToString("f4", IC)))); Assert.All(ratio, x => Assert.InRange(x, 0.985, 1.015));
        }
    }

    /// <summary>原子の層 1 枚の散漫散乱の、走査で平均した強度は、席 1 つの厳密な式を検出器の環と収束の円で積分して面積で割ったものと合う (出口側の波の伝わり方・読み取り・縁の重み・規格化をまとめて確かめる)</summary>
    [Fact] public void OneLayer_ScattersLikeSeparateSites()
    {
        double lambda = Lambda(200); double K(double mrad) => Math.Sin(mrad * 1e-3) / lambda; (double In, double Out)[] rings = [(40, 80), (80, 140), (140, 250)];
        foreach (string atoms in new[] { "Au 0 0 0 1 0.5", "Au 0 0 0 1 5", "Au 0 0 0 0.5 0|Cu 0 0 0 0.5 0" })
        {
            var c = Cubic("F m -3 m", 4.078, atoms); var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, rings, null, 1.7, exits: [1], runs: 256); var set = StemSiteSettings.For(s.Stack, 200, K(250), K(10), 0.2039); var exact = Exact(s.Tables[0], 200, set);
            double[] table = [.. Enumerable.Range(0, 260).Select(i => exact(i * 0.5, 0))]; double At(double q) { double x = q * 2; int i = (int)x; return table[i] + (x - i) * (table[i + 1] - table[i]); }
            for (int d = 0; d < rings.Length; d++)
            {
                double sum = 0; const int nq = 60, nf = 36, np = 6; var (q0, q1) = (K(rings[d].In), K(rings[d].Out)); // 収束の円の中の 6 × 36 点で平均
                for (int i = 0; i < nq; i++) for (int j = 0; j < np; j++) for (int f = 0; f < nf; f++) { double q = q0 + (i + 0.5) * (q1 - q0) / nq, p = K(10) * Math.Sqrt((j + 0.5) / np); sum += 2 * Math.PI * q * (q1 - q0) / nq / np / nf * At(Math.Sqrt(q * q + p * p - 2 * q * p * Math.Cos(2 * Math.PI * (f + 0.5) / nf))); }
                double expected = sum / s.Stack.Area, found = s.Mean(s.Diffuse[d][0][0]), error = s.Error[d][0] / found; output.WriteLine($"{atoms}, {rings[d]} mrad: {found:e4} / {expected:e4} = {found / expected:f4} (error {error:f4})"); Assert.InRange(found / expected, 1 - 4 * error - 2e-3, 1 + 4 * error + 2e-3); Assert.InRange(error, 1e-4, 0.03);
            }
        }
    }

    /// <summary>誤差の目安は、乱数の種を変えて繰り返したときのばらつきと合う。計算に使う出口の方向の間隔 (約 3 mrad) よりずっと狭い検出器でも、偏らない</summary>
    [Fact] public void EstimatedError_MatchesTheSpreadOverSeeds()
    {
        var c = Cubic("P m -3 m", 3.905, STO); var all = Enumerable.Range(1, 16).Select(seed => Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(20, 50), (80, 150), (0, 1), (0, 0.2)], [0.8, 2.4], 0.8, runs: 16, seed: seed)).ToArray();
        for (int d = 0; d < 4; d++) for (int t = 0; t < 2; t++)
            {
                double[] v = [.. all.Select(s => s.Mean(s.Diffuse[d][t][0]))]; double mean = v.Average(), spread = Math.Sqrt(v.Sum(x => (x - mean) * (x - mean)) / 15), estimate = Math.Sqrt(all.Average(s => s.Error[d][t] * s.Error[d][t]));
                output.WriteLine($"signal {d}, thickness {t}: mean {mean:e3}, spread {spread / mean:p2}, estimate {estimate / mean:p2}"); Assert.InRange(spread / estimate, 0.6, 1.5); if (d < 3) continue;
                double ratio = mean / all.Average(s => s.Mean(s.Diffuse[2][t][0])) * Math.Pow(Math.Sin(1e-3) / Math.Sin(2e-4), 2); output.WriteLine($"  per area, relative to 0-1 mrad: {ratio:f3}"); Assert.InRange(ratio, 1 - 1.5 * spread / mean, 1 + 1.5 * spread / mean); // 散漫散乱は、これくらい低い角では角に依らない
            }
    }
    #endregion

    #region 層・対称・傾き
    /// <summary>層に並べた原子から組み直した 3 次元の構造因子が、もとの結晶と同じ (原子の位置・数・占有率、層の高さ、周期が正しい)。心出し、六方晶、三斜晶、指数の高い軸を含む</summary>
    [Fact] public void Layers_ReproduceTheStructureFactors()
    {
        const string low = "Au 0.03 0.11 0.02 1 0.5|Ti 0.45 0.37 0.41 0.7 0.5|O 0.21 0.72 0.66 1 0.5";
        var cases = new (string Name, Crystal C, (int, int, int)[] Zones)[] { ("P1", Make("P 1", [4.2, 4.7, 5.1, 81, 97, 106], low), [(0, 0, 1), (1, 1, 0), (1, 2, 3), (-1, 0, 2)]), ("diamond", Cubic("F d -3 m", 5.431, "Si 0 0 0 1 0.5"), [(0, 0, 1), (1, 1, 0), (1, 1, 1), (1, 1, 2)]),
            ("bcc", Cubic("I m -3 m", 3.165, "W 0 0 0 1 0.3"), [(0, 0, 1), (1, 1, 0), (1, 1, 1)]), ("quartz", Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0 1 0.5|O 0.4133 0.2672 0.1188 1 1"), [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1)]),
            ("corundum", Make("R -3 c", [4.7602, 4.7602, 12.9933, 90, 90, 120], "Al 0 0 0.3522 1 0.3|O 0.3063 0 0.25 1 0.4"), [(0, 0, 1), (1, 0, 0), (2, 2, 1)]), ("C centred", Make("C 2/m", [5.0, 6.1, 4.3, 90, 104, 90], "Ti 0.1 0 0.3 1 0.5|O 0.35 0.2 0.8 1 0.5"), [(0, 0, 1), (1, 1, 0), (0, 1, 0)]) };
        foreach (var (name, c, zones) in cases) foreach (var zone in zones)
            {
                var (allowed, _) = BetheMethod.CenteringExtinctionRule(c, includeHidden: false);
                var rot = Zone(c, zone, 0.02, 0.7); var s = StemStack.Create(c, rot, 200, mergeTolerance: 1e-5); var (real, inverse) = (rot * c.MatrixReal, rot * c.MatrixInverseTransposed); var n = inverse * s.Plane; double length = Math.Sqrt(n.X * n.X + n.Y * n.Y + n.Z * n.Z), all = c.Atoms.Sum(a => a.AtomicNumber * a.Atom.Length);
                double cells = s.Area * s.Thickness(s.Layers.Length) / c.Volume; Assert.Equal(cells * c.Atoms.Sum(a => a.Atom.Length), s.Layers.Sum(l => l.Sites.Sum(x => s.Types[x.Type].Length)), 1e-6); Assert.Equal(s.Period, s.Gap.Sum(), 1e-9); Assert.Equal(s.Period * Math.Cos(s.Tilt), s.Period * s.Period * s.Area / (s.Area * s.Thickness(s.Layers.Length)), 1e-9);
                for (int h = -3; h <= 3; h++) for (int k = -3; k <= 3; k++) for (int l = -3; l <= 3; l++)
                        {
                            if (!allowed(h, k, l)) continue; // 心出しで消える指数は、基本単位胞 1 つの和では 0 にならない
                            var g = inverse * (h, k, l); Complex stack = 0, crystal = 0;
                            foreach (var layer in s.Layers) foreach (var site in layer.Sites) foreach (var o in s.Types[site.Type]) // 高さは法線に沿うので、ビームに沿った座標 z は n·r = −高さ から決まる
                                    { double x = site.X + o.X, y = site.Y + o.Y, z = (layer.Height * length - n.X * x - n.Y * y) / n.Z; stack += o.Fraction * o.Z * Complex.FromPolarCoordinates(1, -2 * Math.PI * (g.X * x + g.Y * y + g.Z * z)); }
                            foreach (var a in c.Atoms) foreach (var p in a.Atom) crystal += a.Occ * a.AtomicNumber * Complex.FromPolarCoordinates(1, -2 * Math.PI * (h * p.X + k * p.Y + l * p.Z));
                            Assert.True((stack - crystal * cells).Magnitude < 1e-3 * all, $"{name} {zone} ({h} {k} {l}): {stack} {crystal * cells}");
                        }
            }
    }

    /// <summary>ビームの向きも、どの層も変えない対称操作の数。らせん・映進のように別の層へ移すものは、決まった層から始まる試料の対称ではないので数えない。ビームを傾けると、傾きの向きを変えない鏡映だけが残る。原点の選び方や、空間群を P 1 と書くことには左右されない</summary>
    [Fact] public void Symmetry_FindsTheOperationsThatKeepTheLayers()
    {
        var sto = Cubic("P m -3 m", 3.905, STO); var gaas = Cubic("F -4 3 m", 5.6533, "Ga 0 0 0 1 0.6|As 0.25 0.25 0.25 1 0.6"); var si = Cubic("F d -3 m", 5.431, "Si 0 0 0 1 0.5"); var rutile = Make("P 42/m n m", [4.594, 4.594, 2.959], "Ti 0 0 0 1 0.4|O 0.305 0.305 0 1 0.5"); var wc = Make("P -6 m 2", [2.906, 2.906, 2.837, 90, 90, 120], "W 0 0 0 1 0.3|C 0.3333333333 0.6666666667 0.5 1 0.4");
        var quartz = Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0 1 0.5|O 0.4133 0.2672 0.1188 1 1"); var forsterite = Make("P b n m", [4.7535, 10.1943, 5.9807], "Mg 0 0 0 1 0.4|Mg 0.9915 0.2774 0.25 1 0.4|Si 0.4262 0.094 0.25 1 0.3|O 0.7657 0.0913 0.25 1 0.4|O 0.2215 0.4474 0.25 1 0.4|O 0.2777 0.1628 0.0331 1 0.4"); var garnet = Cubic("I a -3 d", 11.459, "Mg 0.125 0 0.25 1 0.7|Al 0 0 0 1 0.4|Si 0.375 0 0.25 1 0.3|O 0.0329 0.0502 0.6534 1 0.4");
        var plain = Cubic("P 1", 5.431, string.Join("|", from f in new[] { (0.0, 0.0, 0.0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0) } from d in new[] { 0.1, 0.35 } select string.Create(IC, $"Si {(f.Item1 + d) % 1} {(f.Item2 + d + 0.07) % 1} {(f.Item3 + d + 0.02) % 1} 1 0.5"))); // ケイ素の 8 原子を、原点をずらして P 1 で書いたもの
        foreach (var (c, zone, tilt, azimuth, expected) in new[] { (sto, (0, 0, 1), 0.0, 0.0, 8), (sto, (1, 1, 0), 0, 0, 4), (sto, (1, 1, 1), 0, 0, 6), (sto, (0, 0, 1), 0.01, 0, 2), (sto, (0, 0, 1), 0.01, 0.2, 1), (Shifted, (0, 0, 1), 0, 0, 8), (gaas, (0, 0, 1), 0, 0, 4), (gaas, (1, 1, 0), 0, 0, 2), (si, (0, 0, 1), 0, 0, 4), (plain, (0, 0, 1), 0, 0, 4), (rutile, (0, 0, 1), 0, 0, 4), (wc, (0, 0, 1), 0, 0, 6), (quartz, (0, 0, 1), 0, 0, 1), (forsterite, (0, 0, 1), 0, 0, 2), (garnet, (0, 0, 1), 0, 0, 4) })
        {
            var s = StemStack.Create(c, Zone(c, zone, tilt, azimuth), 200); var ops = s.Symmetry(); output.WriteLine($"{c.Symmetry.SpaceGroupHMStr} {zone} tilt {tilt}/{azimuth}: {ops.Length} operations"); Assert.Equal(expected, ops.Length);
            Assert.All(ops, g => Assert.All(ops, h => Assert.Contains(ops, k => g.Follows(h, k)))); // 群になっている
            foreach (var g in ops) // 層ごとの構造因子で確かめる: 操作で移した層の原子は、もとの層と同じ
            {
                double[] m = [(g.A * s.A1.X + g.C * s.A2.X) * s.B1.X + (g.B * s.A1.X + g.D * s.A2.X) * s.B2.X, (g.A * s.A1.X + g.C * s.A2.X) * s.B1.Y + (g.B * s.A1.X + g.D * s.A2.X) * s.B2.Y, (g.A * s.A1.Y + g.C * s.A2.Y) * s.B1.X + (g.B * s.A1.Y + g.D * s.A2.Y) * s.B2.X, (g.A * s.A1.Y + g.C * s.A2.Y) * s.B1.Y + (g.B * s.A1.Y + g.D * s.A2.Y) * s.B2.Y];
                foreach (var layer in s.Layers) foreach (var (h, k) in new[] { (1, 0), (0, 1), (2, 1), (1, 3), (-2, 2) })
                    {
                        double qx = h * s.B1.X + k * s.B2.X, qy = h * s.B1.Y + k * s.B2.Y, all = 0; Complex moved = 0, original = 0;
                        foreach (var x in layer.Sites) { double z = s.Types[x.Type].Sum(o => o.Fraction * o.Z); all += z; original += z * Complex.FromPolarCoordinates(1, 2 * Math.PI * (qx * x.X + qy * x.Y)); moved += z * Complex.FromPolarCoordinates(1, 2 * Math.PI * (qx * (m[0] * x.X + m[1] * x.Y + g.X) + qy * (m[2] * x.X + m[3] * x.Y + g.Y))); }
                        Assert.True((moved - original).Magnitude < 1e-3 * all, $"{c.Symmetry.SpaceGroupHMStr} {zone}: ({h} {k}) {original} {moved}");
                    }
            }
        }
    }

    /// <summary>SrTiO₃ の原点を (0.13, 0.21, 0) だけずらして、空間群を P 1 と書いたもの</summary>
    private static Crystal Shifted => Cubic("P 1", 3.905, "Sr 0.13 0.21 0 1 0.5|Ti 0.63 0.71 0.5 1 0.5|O 0.63 0.71 0 1 0.5|O 0.63 0.21 0.5 1 0.5|O 0.13 0.71 0.5 1 0.5");

    /// <summary>261226Cl 追加: らせん・映進 (層を 1 周期の n 分の 1 ずつずらして重ねる操作)。操作で移した層の原子は、移った先の層の原子と重なる。どの層にも別の種類の層がある結晶と、わずかに対称を崩した結晶には無い。表面の高さの平均は、その 1 つ分の範囲だけから、重みの和が 1 になるように選ぶ</summary>
    [Fact] public void Turns_MoveTheLayersAlongTheBeam()
    {
        var quartz = Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0 1 0.5|O 0.4133 0.2672 0.1188 1 1"); var rutile = Make("P 42/m n m", [4.594, 4.594, 2.959], "Ti 0 0 0 1 0.4|O 0.305 0.305 0 1 0.5"); var forsterite = Make("P b n m", [4.7535, 10.1943, 5.9807], "Mg 0 0 0 1 0.4|Mg 0.9915 0.2774 0.25 1 0.4|Si 0.4262 0.094 0.25 1 0.3|O 0.7657 0.0913 0.25 1 0.4|O 0.2215 0.4474 0.25 1 0.4|O 0.2777 0.1628 0.0331 1 0.4");
        foreach (var (c, zone, tilt, expected) in new[] { (quartz, (0, 0, 1), 0.0, 3), (quartz, (0, 0, 1), 0.02, 1), (rutile, (0, 0, 1), 0, 2), (Cubic("F d -3 m", 5.431, "Si 0 0 0 1 0.5"), (0, 0, 1), 0, 2), (forsterite, (0, 0, 1), 0, 2), (Cubic("P m -3 m", 3.905, STO), (0, 0, 1), 0, 1), (Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (0, 0, 1), 0, 1) })
        {
            var s = StemStack.Create(c, Zone(c, zone, tilt), 200); var turns = s.Turns; int m = s.Layers.Length, up = m / turns.Length; output.WriteLine($"{c.Symmetry.SpaceGroupHMStr} {zone} tilt {tilt}: {m} layers, {turns.Length} turns"); Assert.Equal(expected, turns.Length); Assert.Equal((1, 0, 0, 1, 0.0, 0.0), (turns[0].A, turns[0].B, turns[0].C, turns[0].D, turns[0].X, turns[0].Y));
            for (int i = 0; i < turns.Length; i++) for (int l = 0; l < m; l++) foreach (var (h, k) in new[] { (1, 0), (0, 1), (2, 1), (1, 3), (-2, 2) }) // 層ごとの構造因子で確かめる
                    {
                        Complex F(int l, (int H, int K) g, (double X, double Y) from) { double qx = g.H * s.B1.X + g.K * s.B2.X, qy = g.H * s.B1.Y + g.K * s.B2.Y; return s.Layers[l % m].Sites.Aggregate(Complex.Zero, (sum, x) => sum + s.Types[x.Type].Sum(o => o.Fraction * o.Z) * Complex.FromPolarCoordinates(1, -2 * Math.PI * (qx * (x.X + l / m * s.Shift.X - from.X) + qy * (x.Y + l / m * s.Shift.Y - from.Y)))); }
                        var g = turns[i]; var moved = g.Wave(h, k); Assert.True((F(l, (h, k), (0, 0)) - F(l + i * up, moved, (g.X, g.Y))).Magnitude < 1e-2 * s.Layers[l].Sites.Sum(x => s.Types[x.Type].Sum(o => o.Fraction * o.Z)), $"turn {i}, layer {l}, ({h} {k})"); // F(h) = F'(S h) (原点を操作の並進 t へ移した値)
                    }
            foreach (double spacing in new[] { 1e-3, 0.1, 0.25, 10 }) { var e = s.Entries(spacing); Assert.Equal(1, e.Sum(x => x.Weight), 1e-12); Assert.Equal(0, e[0].Layer); Assert.All(e, x => Assert.InRange(x.Layer, 0, up - 1)); Assert.Equal(e.Length, e.DistinctBy(x => x.Layer).Count()); if (spacing < 0.01) Assert.Equal(up, e.Length); if (spacing > 1) Assert.Single(e); }
        }
    }

    /// <summary>対称操作で組の数を減らしても、弾性の像は変わらず、熱散漫の像は統計誤差の範囲で同じ。原点が対称の中心に無い結晶 (並進の位相が効く)、4 回軸だけの結晶 (回す向きが効く)、らせん軸と映進面のある結晶 (試料の対称ではないので使わない) も</summary>
    [Fact] public void Symmetry_DoesNotChangeTheImage()
    {
        (double, double)[] at = [(0.02, 0.05), (0.13, 0.19), (0.2, 0.01)]; var p4 = Make("P 4", [4.4, 4.4, 3.6], "Zr 0.17 0.06 0 1 0.6|O 0.38 0.29 0.5 1 0.8");
        foreach (var (c, operations) in new[] { (Cubic("P m -3 m", 3.905, STO), 8), (Shifted, 8), (p4, 4), (Make("P 42/m n m", [4.594, 4.594, 2.959], "Ti 0 0 0 1 0.4|O 0.305 0.305 0 1 0.5"), 4) })
        {
            StemMultislice Run(bool symmetric) => Solve(c, Zone(c, (0, 0, 1)), 200, 15, [(0, 15), (60, 150)], [2.4], 0.8, symmetric: symmetric); var (with, without) = (Run(true), Run(false)); Assert.Equal(operations, with.Symmetry.Length); Assert.True(with.Solved < without.Solved);
            for (int d = 0; d < 2; d++)
            {
                double mean = with.Mean(with.Elastic[d][0][0]); Assert.All(with.Values(with.Elastic[d][0][0], at).Zip(without.Values(without.Elastic[d][0][0], at)), v => Assert.Equal(v.Second, v.First, 1e-4 * mean));
                Assert.All(with.Values(with.Diffuse[d][0][0], at).Zip(without.Values(without.Diffuse[d][0][0], at)), v => Assert.InRange(v.First / v.Second, 0.93, 1.07));
            }
        }
    }

    /// <summary>結晶の書き方を変えても、像は同じ: 原点をずらしたもの (像も同じだけずれる)、体心の結晶を、B がわずかに違う 2 原子の単純格子で書いたもの (心出しが使われず、1 周期の層が 2 枚になる。層のずれの位相の符号が効くように傾ける)</summary>
    [Fact] public void Image_DoesNotDependOnTheDescription()
    {
        var (bcc, simple) = (Cubic("I m -3 m", 3.165, "W 0 0 0 1 0.3"), Cubic("P 1", 3.165, "W 0 0 0 1 0.3|W 0.5 0.5 0.5 1 0.3001")); (double X, double Y)[] at = [(0.02, 0.05), (0.13, 0.19), (0.2, 0.01), (0.07, 0.11)];
        foreach (var (a, b, tilt, shift) in new[] { (Cubic("P m -3 m", 3.905, STO), Shifted, 0.0, (0.13, 0.21)), (bcc, simple, 0.02, (0, 0)) })
        {
            StemMultislice Run(Crystal c) => Solve(c, Zone(c, (0, 0, 1), tilt, 0.5), 200, 12, [(10, 40), (60, 200)], [3.905], 0.9); var (x, y) = (Run(a), Run(b)); var real = Zone(a, (0, 0, 1), tilt, 0.5) * a.MatrixReal * new Vector3DBase(shift.Item1, shift.Item2, 0); (double, double)[] moved = [.. at.Select(p => (p.X + real.X, p.Y + real.Y))];
            Assert.Equal(x.Stack.Thickness(x.Stack.Layers.Length) * (tilt > 0 ? 2 : 1), y.Stack.Thickness(y.Stack.Layers.Length), 1e-9);
            for (int d = 0; d < 2; d++)
            {
                double[] p = x.Values(x.Elastic[d][0][0], at), q = y.Values(y.Elastic[d][0][0], moved), r = x.Values(x.Diffuse[d][0][0], at), t = y.Values(y.Diffuse[d][0][0], moved); output.WriteLine($"signal {d}: elastic " + string.Join(" ", p.Zip(q, (u, v) => (v / u - 1).ToString("e1", IC))) + "; diffuse " + string.Join(" ", r.Zip(t, (u, v) => (v / u - 1).ToString("p1", IC))));
                Assert.All(p.Zip(q), v => Assert.Equal(v.First, v.Second, 8e-3 * x.Mean(x.Elastic[d][0][0]))); /* 261226Cl 4e-3 → 8e-3: 入射側の帯域の下限を 60 → 40 nm⁻¹ にしたので、帯域の端の近くの弱い弾性散乱が、格子の折り返しの分だけ余計に変わる (この環の弾性の分は、散漫散乱の分よりずっと小さい) */ Assert.All(r.Zip(t), v => Assert.InRange(v.Second / v.First, 0.92, 1.08));
            }
        }
    }

    /// <summary>261225Cl 追加: 並進で重なる列を平均した像 (<see cref="StemMultisliceOptions.AverageColumns"/>) は、層に平行な面の選び方によらない。平均しなければ、列の明るさは面によって変わる (この試験に意味があることの確認)</summary>
    [Fact] public void AveragedColumns_DoNotDependOnThePlane()
    {
        var c = Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"); var rot = Zone(c, (1, 2, 5)); var how = new StemMultisliceOptions { NodeSpacing = 0, FineStep = false, EntrySpacing = 0 }; (double Mean, double[] Image)[] Run((int, int, int)? plane, bool average)
        {
            var stack = StemStack.Create(c, rot, 200, how.MergeSpan, plane, average: average); output.WriteLine($"{stack.Plane} tilt {stack.Tilt * 1e3:f0} mrad, column {stack.Column}"); Assert.Equal(average, stack.Column.N > 1);
            var s = Solve(c, rot, 200, 15, [(0, 12), (60, 200)], [4], 0.8, how: how, stack: stack); var at = from i in Enumerable.Range(0, 12) from j in Enumerable.Range(0, 12) select (0.05 * i, 0.05 * j); // 0.6 nm 四方 (列 3 本ぶんより広い)
            return [.. Enumerable.Range(0, 2).Select(d => (Total(s, d, 0), s.Values([.. s.Elastic[d][0][0].Zip(s.Diffuse[d][0][0], (p, q) => p + q)], [.. at])))];
        }
        var (a, b, x, y) = (Run((-1, -1, -3), true), Run((-1, -3, -5), true), Run((-1, -1, -3), false), Run((-1, -3, -5), false));
        for (int d = 0; d < 2; d++)
        {
            double Most((double Mean, double[] Image)[] p, (double Mean, double[] Image)[] q) => p[d].Image.Zip(q[d].Image, (u, v) => Math.Abs(u - v)).Max() / q[d].Image.Max();
            output.WriteLine($"signal {d}: mean {a[d].Mean / b[d].Mean - 1:p2}, largest difference {Most(a, b):p2} averaged, {Most(x, y):p2} not averaged; averaging changes the mean by {a[d].Mean / x[d].Mean - 1:e1}");
            Assert.Equal(1, a[d].Mean / x[d].Mean, 1e-6); Assert.True(Most(a, b) < 0.01); Assert.True(Most(x, y) > 0.05);
        }
    }

    /// <summary>261225Cl 追加: 列の向きは、晶帯軸ではその軸の最短の並進になり、軸から 2° 傾けても変わらない</summary>
    [Fact] public void Column_FollowsTheZoneAxis()
    {
        foreach (var (c, zone, layers) in new[] { (Cubic("P m -3 m", 3.905, STO), (0, 0, 1), 1), (Cubic("I m -3 m", 3.165, "W 0 0 0 1 0.3"), (0, 0, 1), 2), (Cubic("F m -3 m", 4.078, "Au 0 0 0 1 0.6"), (1, 1, 0), 2), (Cubic("P m -3 m", 3.905, STO), (1, 3, 7), 17) })
            foreach (double tilt in new[] { 0, 0.001, 0.035 })
            {
                var s = StemStack.Create(c, Zone(c, zone, tilt), 200, average: true); output.WriteLine($"{zone} tilt {tilt}: plane {s.Plane}, column {s.Column}"); if (tilt == 0 || zone != (1, 3, 7)) Assert.Equal(layers, s.Column.N);
                // 261230Cl 変更前
                //for (int h = -4; h <= 4; h++) for (int k = -4; k <= 4; k++) { var ((u, v, n), x, y) = (s.Column, h * s.B1.X + k * s.B2.X, h * s.B1.Y + k * s.B2.Y); double turns = x * s.Shift.X + y * s.Shift.Y; if (tilt == 0) Assert.Equal(s.Common(h, k), Math.Abs(turns - Math.Round(turns)) < 1e-6); }
                for (int h = -4; h <= 4; h++) for (int k = -4; k <= 4; k++) { double x = h * s.B1.X + k * s.B2.X, y = h * s.B1.Y + k * s.B2.Y, turns = x * s.Shift.X + y * s.Shift.Y; if (tilt == 0) Assert.Equal(s.Common(h, k), Math.Abs(turns - Math.Round(turns)) < 1e-6); } // 261230Cl 変更: 使っていない u・v・n (s.Column の分解) を除いた
            }
    }

    /// <summary>試料の入口の層は、結晶の原点の選び方 (ビームに沿ったずれ) に左右されない</summary>
    [Fact] public void Entrance_DoesNotDependOnTheOrigin()
    {
        foreach (var (group, cell, atoms) in new[] { ("P 1", new[] { 4.2, 4.7, 5.1, 81, 97, 106 }, "Au 0.03 0.11 0.02 1 0.5|Ti 0.45 0.37 0.41 0.7 0.5|O 0.21 0.72 0.66 1 0.5"), ("P 1", [3.905, 3.905, 3.905], "Sr 0 0 0 1 0.5|Ti 0.5 0.5 0.5 1 0.5|O 0.5 0.5 0 1 0.5|O 0.5 0 0.5 1 0.5|O 0 0.5 0.5 1 0.5"), ("P 1", [4, 4, 4], "Au 0 0 0 1 0.5|Cu 0.5 0.5 0.25 1 0.5|Au 0 0 0.5 1 0.5|Ni 0.5 0.5 0.75 1 0.5") })
        {
            string[] Describe(double move) // 層の中身と間隔
            {
                var c = Make(group, cell, string.Join("|", atoms.Split('|').Select(a => { var x = a.Split(' '); x[3] = ((double.Parse(x[3], IC) + move) % 1).ToString("r", IC); return string.Join(" ", x); }))); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200);
                return [.. s.Layers.Select((l, i) => string.Create(IC, $"{string.Join("+", l.Sites.Select(x => s.Types[x.Type][0].Z).Order())} {s.Gap[i]:f5}"))];
            }
            var first = Describe(0); output.WriteLine(string.Join(", ", first)); foreach (double move in new[] { 0.13, 0.31, 0.5, 0.77, 0.98 }) Assert.Equal(first, Describe(move));
        }
    }

    /// <summary>混じった席の占有率の和が丸めで 1 をわずかに超えても、同じ割合の 1 つの席として扱う。0.1 nm 以内の分かれた席も、同時には占められない 1 つの席。水素は、結合した相手の席と分ける</summary>
    [Fact] public void SharedSites_AreOneSite()
    {
        StemStack Of(string atoms) { var c = Cubic("P 1", 4, atoms); return StemStack.Create(c, Zone(c, (0, 0, 1)), 200); }
        var over = Assert.Single(Of("Al 0 0 0 0.5 0.5|Si 0 0 0 0.51 0.5").Types); Assert.Equal([14, 13], over.Select(o => o.Z)); Assert.Equal(0.51 / 1.01, over[0].Fraction, 1e-12); Assert.Equal(1, over.Sum(o => o.Fraction), 1e-12);
        var near = Of("Fe 0.1 0 0 0.5 0.5|Fe 0.9 0 0 0.5 0.5"); var pair = Assert.Single(near.Types); Assert.Single(Assert.Single(near.Layers).Sites); Assert.Equal(2, pair.Length); Assert.Equal(0.08, Math.Sqrt(Math.Pow(pair[0].X - pair[1].X, 2) + Math.Pow(pair[0].Y - pair[1].Y, 2)), 1e-9); Assert.Equal(0, pair[0].X + pair[1].X, 1e-9); Assert.Equal(0, pair[0].Y + pair[1].Y, 1e-9); // 0.08 nm 離れた 2 つの位置を、その真ん中に置いた 1 つの席の、2 つの状態とみなす
        var far = Of("Fe 0.2 0 0 0.5 0.5|Fe 0.8 0 0 0.5 0.5"); Assert.Equal(2, Assert.Single(far.Layers).Sites.Length); Assert.All(far.Types, t => Assert.Equal(0.5, Assert.Single(t).Fraction)); // 0.16 nm 離れていれば、別々に占められる 2 つの席
        var hydroxyl = Of("O 0 0 0 0.5 0.5|H 0.2 0 0 0.5 0.5"); Assert.Equal(2, Assert.Single(hydroxyl.Layers).Sites.Length); Assert.All(hydroxyl.Types, t => Assert.Equal(0.5, Assert.Single(t).Fraction));
    }

    /// <summary>分かれた席のまとめ方は、単位胞の原点に左右されない。ほとんど同じ位置に 2 つの原子が書かれていても、原子を 1 対 1 に重ねない並進は使わない</summary>
    [Fact] public void SplitSites_DoNotDependOnTheOrigin()
    {
        foreach (double share in new[] { 1 / 3.0, 0.6 }) foreach (double move in new[] { 0, 0.1, 0.33, 0.7, 0.9 }) // 0.09 nm おきの 3 つの位置
            {
                var c = Make("P 1", [5, 4, 4], string.Join("|", new[] { 0, 0.18, 0.36 }.Select(x => string.Create(IC, $"Fe {(x + move) % 1} 0 0 {share} 0.5")))); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); var sites = Assert.Single(s.Layers).Sites;
                if (share > 0.5) Assert.Equal(3, sites.Length); else Assert.Equal([0, 0.09, 0.09], s.Types[Assert.Single(sites).Type].Select(o => Math.Round(Math.Sqrt(o.X * o.X + o.Y * o.Y), 6)).Order());
            }
        foreach (var (atoms, area) in new[] { ("Fe 0 0 0 1 0.5|Fe 0.5 0 0 1 0.5", 0.2), ("Fe 0 0 0 1 0.5|Fe 0.00005 0 0 1 0.5|Fe 0.5 0 0 1 0.5", 0.4) }) { var c = Make("P 1", [10, 4, 4], atoms); Assert.Equal(area, StemStack.Create(c, Zone(c, (0, 0, 1)), 200).Area, 1e-9); }
    }

    /// <summary>対称操作で移り合う席の大きさが、許容の範囲でわずかに違うと、点の数の決まる境目をまたぐことがある。それでも同じ点と基底を使い、像も正しい</summary>
    [Fact] public void AlmostSymmetricSites_ShareThePoints()
    {
        string b = (8 * Math.PI * Math.PI * 0.08 * 0.08).ToString("r", IC); var c = Make("P 1", [4, 4, 4], $"Au 0.1 0 0 0.5 {b}|Au 0.9 0 0 0.5 {b}|Au 0.5 0.600125 0 0.5 {b}|Au 0.5 0.399875 0 0.5 {b}"); // x に ±0.04000 nm、y に ±0.04005 nm
        var stack = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); Assert.Equal(2, stack.Types.Length); Assert.Contains(stack.Symmetry(), g => g.Types[0] == 1); var options = new ParallelOptions(); var set = new StemSiteSettings { Band = 113.67, WaveBand = 60, Aperture = 4 }; var bessel = StemSiteTable.Bessel(set, stack.Types, options);
        var (first, second, shared) = (new StemSiteTable(stack.Types[0], 200, set, bessel, options), new StemSiteTable(stack.Types[1], 200, set, bessel, options), default(StemSiteTable)); Assert.NotEqual(first.R.Length, second.R.Length); shared = new(stack.Types[1], 200, set, bessel, options, first); Assert.Equal(first.R, shared.R); Assert.Equal(first.RingSize, shared.RingSize);
        StemMultislice Run(bool symmetric) => Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(30, 80), (80, 248)], [1.2], 0.8, symmetric: symmetric, runs: 64); var (x, y) = (Run(true), Run(false)); for (int d = 0; d < 2; d++) Assert.InRange(x.Mean(x.Diffuse[d][0][0]) / y.Mean(y.Diffuse[d][0][0]), 0.97, 1.03);
    }

    /// <summary>等方の B と、同じ大きさの変位テンソルは、同じ射影の分散になる。どこかの向きの分散が 0 のテンソルでも、変位の係数は、x と y の分散を正しく再現する</summary>
    [Fact] public void ProjectedVibration_IsConsistent()
    {
        double u = 0.5 / (8 * Math.PI * Math.PI); string iso = string.Join(" ", new[] { u, u, u, 0, 0, 0 }.Select(v => v.ToString("r", IC))); var c = Cubic("P m -3 m", 3.905, "Sr 0 0 0 1 0"); var t = Make("P m -3 m", [3.905, 3.905, 3.905], "Sr 0 0 0 1 0", iso);
        foreach (var zone in new[] { (0, 0, 1), (1, 1, 1), (2, 1, 3) }) { var o = StemStack.Create(t, Zone(t, zone), 200).Types[0][0]; Assert.Equal(u / 100, o.Uxx, 1e-6 * u); Assert.Equal(u / 100, o.Uyy, 1e-6 * u); Assert.Equal(0, o.Uxy, 1e-6 * u); }
        var negative = Make("P m m m", [3.9, 3.9, 4.1], "Pb 0 0 0 1 0", "-0.0001 0.005 0.005 0 0 0"); var n = StemStack.Create(negative, Zone(negative, (0, 0, 1)), 200).Types[0][0]; Assert.True(n.Uxx >= 0 && n.Uyy >= 0); var (a, b, d) = n.Amplitude; Assert.True(double.IsFinite(a + b + d)); // 正でないテンソル (データベースにときどきある)
        var random = new Random(5);
        for (int i = 0; i < 2000; i++)
        {
            double angle = i < 200 ? Math.PI / 2 * (i % 5) + (i % 40 - 20) * 1e-10 : 2 * Math.PI * random.NextDouble(), big = 1e-4 * random.NextDouble(), small = i % 2 == 0 ? 0 : big * random.NextDouble(); var (s1, c1) = Math.SinCos(angle);
            var o = new StemStack.Occupant(1, 0, 1, 0, 0, big * c1 * c1 + small * s1 * s1, big * s1 * s1 + small * c1 * c1, (big - small) * s1 * c1); var (xx, yx, yy) = o.Amplitude; Assert.Equal(o.Uxx, xx * xx, 1e-18); Assert.Equal(o.Uyy, yx * yx + yy * yy, 1e-18); Assert.Equal(o.Uxy, xx * yx, 1e-11);
        }
    }

    /// <summary>261226Cl 追加: ビームが晶帯軸から傾いても、入射の波の帯域の縁が、高次ラウエ帯の環 (半径 √(2Kn/c + off²)、中心のずれ off = K sin 傾き) の途中に来ない。途中で切ると、10 mrad 傾けた MgO の 80–250 mrad が 3.6 % ずれた</summary>
    [Fact] public void WaveBand_DoesNotCutTheLaueRings()
    {
        foreach (var c in new[] { Cubic("F m -3 m", 4.212, "Mg 0 0 0 1 0.3|O 0.5 0.5 0.5 1 0.3"), Cubic("P m -3 m", 3.905, STO) })
            foreach (var tilt in new[] { 0, 0.002, 0.005, 0.01, 0.015 })
            {
                var s = StemStack.Create(c, Zone(c, (0, 0, 1), tilt), 200, average: true); double wave = StemSiteSettings.For(s, 200, s.K * Math.Sin(0.25), s.K * Math.Sin(0.02), 20, s.K * Math.Sin(0.08)).WaveBand, off = s.K * Math.Sin(tilt);
                double[] apart = [.. Enumerable.Range(1, 9).Select(n => Math.Abs(Math.Sqrt(2 * s.K * n / c.C + off * off) - wave))]; output.WriteLine($"{c.Symmetry.SpaceGroupHMStr} tilt {tilt * 1e3} mrad: {wave:f1} nm⁻¹, {apart.Min():f1} from the nearest ring (width ±{off:f1})");
                Assert.InRange(wave, 40, 75); Assert.True(apart.Min() > off, $"{tilt}: {wave} {apart.Min()} {off}");
            }
    }
    /// <summary>晶帯軸からごくわずかに傾けても、結果は跳ばない (方法も格子面も切り替わらない)</summary>
    [Fact] public void SmallTilt_IsContinuous()
    {
        var c = Cubic("P m -3 m", 3.905, STO); StemMultislice Run(double tilt) => Solve(c, Zone(c, (0, 0, 1), tilt), 200, 10, [(0, 10), (30, 150)], [4], 0.8); var zero = Run(0);
        foreach (var (tilt, limit) in new[] { (1e-8, 1e-6), (1e-5, 1e-3) })
        {
            var s = Run(tilt); Assert.Equal(zero.Stack.Plane, s.Stack.Plane);
            for (int d = 0; d < 2; d++) { double a = zero.Mean(zero.Elastic[d][0][0]), b = s.Mean(s.Elastic[d][0][0]); Assert.True(Math.Abs(b / a - 1) < limit, $"{tilt} {d}: {b / a - 1:e2}"); Assert.InRange(s.Mean(s.Diffuse[d][0][0]) / zero.Mean(zero.Diffuse[d][0][0]), 0.96, 1.04); }
        }
    }

    /// <summary>傾いた面の上の波数 q と、ビームに垂直な波数 p の変換は、互いに逆。角 θ の円錐の中心のずれとも合う。方向の刻みは、傾いた面の上の間隔</summary>
    [Fact] public void TransverseWaveNumber_IsTheInverseOfTheInclinedOne()
    {
        var c = Cubic("P m -3 m", 3.905, STO); var random = new Random(3);
        foreach (double tilt in new[] { 0, 0.02, 0.2, 0.4 }) foreach (double kv in new[] { 60, 300 })
            {
                var s = StemStack.Create(c, Zone(c, (0, 0, 1), tilt), kv, plane: (0, 0, -1)); Assert.Equal(tilt, s.Tilt, 1e-9);
                for (int i = 0; i < 50; i++) { double r = 100 * random.NextDouble(), f = 2 * Math.PI * random.NextDouble(), x = r * Math.Cos(f), y = r * Math.Sin(f); var o = s.Center(r); var (px, py) = s.Transverse((x + o.X, y + o.Y)); Assert.Equal(x, px, 1e-9); Assert.Equal(y, py, 1e-9); }
                var g = StemIncidentGrid.ForStep(s, 4, 2e-3, s.Symmetry()); var at = g.Points.Zip(g.Q).ToDictionary(x => x.First, x => x.Second); double Longest(int i, int j) => at.Max(x => at.TryGetValue((x.Key.I + i, x.Key.J + j), out var next) ? Math.Sqrt(Math.Pow(next.X - x.Value.X, 2) + Math.Pow(next.Y - x.Value.Y, 2)) : 0);
                Assert.Equal(Math.Max(Longest(1, 0), Longest(0, 1)), s.K * Math.Sin(g.Step), 1e-9); // 方向の刻みは、隣り合う方向の間隔の、広いほう
            }
    }

    /// <summary>異方性の熱振動: 投影した変位テンソルの与える温度因子は、結晶学の定義 (U_ij と指数) の値と同じ。結晶を面内で回すと、像も一緒に回る</summary>
    [Fact] public void AnisotropicVibration_FollowsTheCrystal()
    {
        double[][] u = [[0.012, 0.006, 0.019, 0.003, 0.002, -0.001], [0.009, 0.016, 0.008, -0.002, 0.001, 0.003]]; var c = Make("P 1", [4.6, 5.3, 4.1, 84, 97, 98], "Pb 0.21 0.34 0.3 1 0|O 0.7 0.75 0.6 1 0", string.Join("|", u.Select(x => string.Join(" ", x.Select(v => v.ToString(IC))))));
        Assert.All(c.Atoms, a => Assert.False(a.Dsf.UseIso)); (double, double)[] at = [(0.02, 0.05), (0.13, 0.19), (0.2, 0.01), (0.31, -0.12)]; double[][][] images = [[], [], []]; int next = 0;
        foreach (double turn in new[] { 0, 0.9, 2.5 })
        {
            var rot = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn) * Zone(c, (0, 0, 1)); var s = Solve(c, rot, 200, 12, [(15, 40), (60, 150)], [2.1], 0.9); var inverse = rot * c.MatrixInverseTransposed; double[] star = [.. new[] { (1, 0, 0), (0, 1, 0), (0, 0, 1) }.Select(g => { var v = inverse * g; return Math.Sqrt(v.X * v.X + v.Y * v.Y + v.Z * v.Z) / 10; })]; // Å⁻¹
            for (int a = 0; a < 2; a++) foreach (var (h, k) in new[] { (1, 0), (0, 1), (1, 1), (1, -2), (3, 1) }) // [001] に垂直な指数
                {
                    var g = inverse * (h, k, 0); var o = s.Stack.Types.Single(t => t[0].Z == (a == 0 ? 82 : 8))[0]; double expected = u[a][0] * h * h * star[0] * star[0] + u[a][1] * k * k * star[1] * star[1] + 2 * u[a][3] * h * k * star[0] * star[1];
                    Assert.Equal(0, g.Z, 1e-9); Assert.Equal(expected, o.Uxx * g.X * g.X + o.Uyy * g.Y * g.Y + 2 * o.Uxy * g.X * g.Y, 1e-6 * Math.Abs(expected) + 1e-9);
                }
            var (sin, cos) = Math.SinCos(turn); (double, double)[] turned = [.. at.Select(p => (cos * p.Item1 - sin * p.Item2, sin * p.Item1 + cos * p.Item2))]; images[next++] = [s.Values(s.Elastic[0][0][0], turned), s.Values(s.Elastic[1][0][0], turned), s.Values(s.Diffuse[0][0][0], turned), s.Values(s.Diffuse[1][0][0], turned)];
        }
        for (int i = 1; i < 3; i++) for (int d = 0; d < 4; d++) { double mean = images[0][d].Average(); output.WriteLine($"turn {i}, image {d}: " + string.Join(" ", images[i][d].Zip(images[0][d], (a, b) => ((a - b) / mean).ToString("e1", IC)))); Assert.All(images[i][d].Zip(images[0][d]), v => Assert.Equal(v.Second, v.First, (d < 2 ? 1e-3 : 0.07) * mean)); }
    }

    /// <summary>厚さは、隣り合う 2 つの出口の重みつきの平均で表す。出口は、どの元素の数も厚さに比例する所 (1 周期ごと。らせん・映進があればその途中も) だけ。その間が 3 nm を超えるときは、約 2 nm ごとの層も使う (261230Cl 訂正)</summary>
    [Fact] public void Exits_KeepTheThicknessAndTheComposition()
    {
        var sto = Cubic("P m -3 m", 3.905, STO); var rutile = Make("P 42/m n m", [4.594, 4.594, 2.959], "Ti 0 0 0 1 0.4|O 0.305 0.305 0 1 0.5"); var enstatite = Make("P b c a", [18.2, 8.8, 5.2], "Mg 0.376 0.654 0.866 1 0.5|Si 0.272 0.342 0.05 1 0.4|O 0.183 0.34 0.035 1 0.5"); var layered = Make("P 1", [4, 4, 31], "Pb 0 0 0.05 1 0.5|O 0.5 0.5 0.15 1 0.5|Ti 0 0.5 0.3 1 0.5|O 0.5 0 0.5 1 0.5|O 0 0 0.62 1 0.5|Ti 0.5 0.5 0.74 1 0.5|O 0.5 0 0.88 1 0.5");
        var nearly = Make("P 1", [4, 4, 12], string.Join("|", Enumerable.Range(0, 10).SelectMany(i => new[] { ("Sr", i == 0 ? 0.545 : 0.495), ("Ba", i == 0 ? 0.455 : 0.505) }.Select(x => string.Create(IC, $"{x.Item1} {i % 2 * 0.5} 0 {(9.5 - i) / 10} {x.Item2} 0.5"))))); // 10 層のうち 1 層だけ組成が違う (その 1 層と残りの境で切ると、組成が 9 % ずれる)
        foreach (var (c, zone, parts) in new[] { (sto, (0, 0, 1), 1), (sto, (1, 1, 0), 1), (rutile, (0, 0, 1), 2), (enstatite, (0, 0, 1), 4), (nearly, (0, 0, 1), 1), (layered, (0, 0, 1), 0) }) // parts = 1 周期の中の、組成の揃う切れ目の数 (0 なら、長い周期の途中の層も使う)
        {
            var s = StemStack.Create(c, Zone(c, zone), 200); Assert.Equal([(0, 1.0)], s.Exits(0)); int m = s.Layers.Length; double period = s.Thickness(m), widest = 0; var used = new HashSet<int>(); double Count(int z, int n) => Enumerable.Range(0, n).Sum(i => s.Layers[i % m].Sites.Sum(x => s.Types[x.Type].Sum(o => o.Z == z ? o.Fraction : 0)));
            for (double t = 0.05; t < 7; t += 0.17)
            {
                var e = s.Exits(t); Assert.InRange(e.Length, 1, 2); Assert.Equal(1, e.Sum(x => x.Weight), 1e-12); Assert.Equal(t, e.Sum(x => x.Weight * s.Thickness(x.Layers)), 1e-9); foreach (int entry in Enumerable.Range(1, m - 1)) { var f = s.Exits(t, entry); Assert.Equal(1, f.Sum(x => x.Weight), 1e-12); Assert.Equal(t, f.Sum(x => x.Weight * (s.Thickness(x.Layers) - s.Thickness(entry))), 1e-9); if (parts > 0) foreach (int z in c.Atoms.Select(a => a.AtomicNumber).Distinct()) Assert.All(f, x => Assert.Equal((s.Thickness(x.Layers) - s.Thickness(entry)) / period, (Count(z, x.Layers) - Count(z, entry)) / Count(z, m), 0.01 * (s.Thickness(x.Layers) - s.Thickness(entry)) / period + 1e-12)); } /* 261226Cl 追加: 途中の層を入口にしても同じ */ if (e.Length == 2) widest = Math.Max(widest, s.Thickness(e[1].Layers) - s.Thickness(e[0].Layers));
                foreach (var x in e) { used.Add(x.Layers % m); if (parts > 0) foreach (int z in c.Atoms.Select(a => a.AtomicNumber).Distinct()) Assert.Equal(s.Thickness(x.Layers) / period, Count(z, x.Layers) / Count(z, m), 0.01 * s.Thickness(x.Layers) / period + 1e-12); }
            }
            output.WriteLine($"{c.Symmetry.SpaceGroupHMStr} {zone}: period {period:f3} nm, {m} layers, cuts after {string.Join(" ", used.Order())}, widest {widest:f3} nm"); if (parts > 0) { Assert.Equal(parts, used.Count); Assert.Equal(period / parts, widest, 0.02); } else Assert.InRange(widest, 0.7, 2.2);
        }
    }

    /// <summary>261226Cl 追加: 1 つの元素の一部だけが分かれた席にいる結晶でも、席を 2 つに分けた積み重ね (<see cref="StemStack.Separate"/>) の出口は、分ける前と同じ (分けた席の原子を二重に数えない)。
    /// 層をまとめる (<see cref="StemStack.Merge"/>) ときは、途中の層を入口とする試料の出口も、まとめた層の境目になる</summary>
    [Fact] public void Exits_AreKeptBySeparatedSitesAndMergedLayers()
    {
        var c = Make("P 1", [4, 4, 6], "Pb 0.02 0 0.05 0.5 0.5|Pb -0.02 0 0.05 0.5 0.5|O 0.5 0.5 0.21 1 0.5|Ti 0 0.5 0.36 1 0.5|Pb 0.5 0 0.52 1 0.5|O 0.5 0.5 0.7 1 0.5|Ti 0.5 0 0.85 1 0.5"); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); var apart = s.Separate(); int m = s.Layers.Length; Assert.Contains(apart.Layers, l => l.Sites.Any(x => x.Parent >= 0));
        for (int entry = 0; entry < m; entry++) for (double t = 0.05; t < 2; t += 0.13) Assert.Equal(s.Exits(t, entry), apart.Exits(t, entry));
        int[] exits = [2, m + 4]; foreach (var (how, separated) in new[] { (exits, true), (null, false) }) { var (merged, place) = apart.Merge(10, how); Assert.Equal(separated ? 3 : 1, merged.Layers.Length); if (separated) Assert.All(exits, n => Assert.NotEqual(place[n % m - 1].Layer, place[n % m].Layer)); Assert.Equal(apart.Layers.Sum(l => l.Sites.Length), merged.Layers.Sum(l => l.Sites.Length)); }
    }

    /// <summary>2 つの出口を混ぜた厚さの結果は、それぞれの出口の結果の重みつきの和。浅いほうの出口にも、深いほうの分と合わせて同じ回数が当たる</summary>
    [Fact] public void MixedExits_AreTheWeightedSum()
    {
        var c = Cubic("P m -3 m", 3.905, STO); double each = 0.3905; var channels = new[] { IonizationDataProvider.Resolve(new(22, IonizationShell.K), 200) }; var s = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(60, 150)], [6 * each, 6.5 * each, 7 * each], 0.8, runs: 16, channels: channels);
        for (int d = 0; d < 2; d++) foreach (var f in new[] { s.Elastic, s.Diffuse }) for (int i = 0; i < s.Q.Length; i++) Assert.True((f[d][1][0][i] - (f[d][0][0][i] + f[d][2][0][i]) / 2).Magnitude < 1e-5 * s.Mean(f[d][1][0]));
        var alone = Solve(c, Zone(c, (0, 0, 1)), 200, 10, [(60, 150)], [6.5 * each], 0.8, runs: 16); var x = alone.Exit.Surfaces.Single(y => y != null); Assert.Equal([(12, 16), (14, 8)], x.Exits.Order()); Assert.Equal(16, x.Runs); Assert.All(x.Count[..12], n => Assert.Equal(16, n)); Assert.All(x.Count[12..], n => Assert.Equal(8, n));
    }
    #endregion

    #region 部品
    /// <summary>何本も同時に解く FFT が、定義どおりの和と一致する</summary>
    [Fact] public void LaneFft_MatchesTheDefinition()
    {
        var random = new Random(1);
        foreach (int n in Enumerable.Range(1, 130).Select(m => LaneFft<double>.GoodSize(m)).Distinct())
        {
            int w = Vector<double>.Count; using var x = new NativeBuffer<double>(2L * n * w); using var y = new NativeBuffer<double>(2L * n * w); var f = new Complex[w][];
            for (int e = 0; e < w; e++) { f[e] = new Complex[n]; for (int i = 0; i < n; i++) { f[e][i] = new(random.NextDouble() - 0.5, random.NextDouble() - 0.5); x.P[2 * i * w + e] = f[e][i].Real; x.P[(2 * i + 1) * w + e] = f[e][i].Imaginary; } }
            var r = (double*)new LaneFft<double>(n).Forward((Vector<double>*)x.P, (Vector<double>*)y.P);
            for (int e = 0; e < w; e++) for (int k = 0; k < n; k++) { Complex sum = 0; for (int i = 0; i < n; i++) sum += f[e][i] * Complex.FromPolarCoordinates(1, -2 * Math.PI * ((long)i * k % n) / n); Assert.True((sum - new Complex(r[2 * k * w + e], r[(2 * k + 1) * w + e])).Magnitude < 1e-12 * n, $"n = {n}, k = {k}"); }
        }
    }

    /// <summary>Bessel 関数の表を、積分表示 J_m(x) = (1/2π) ∫ cos(mθ − x sin θ) dθ と比べる (周期関数の等間隔の和なので、点が足りれば正確)</summary>
    [Fact] public void BesselTable_MatchesTheIntegral()
    {
        var table = new BesselTable(64, 150, new()); var random = new Random(2);
        foreach (int m in new[] { 0, 1, 2, 7, 20, 41, 64 }) for (int i = 0; i < 40; i++) { double x = 149 * random.NextDouble(), sum = 0; const int n = 512; for (int k = 0; k < n; k++) { double t = 2 * Math.PI * k / n; sum += Math.Cos(m * t - x * Math.Sin(t)); } Assert.Equal(sum / n, table[m, x], 1e-8); Assert.Equal((m & 1) == 0 ? sum / n : -sum / n, table[-m, x], 1e-8); }
    }

    /// <summary>変位の点の集まりは、平均 0・分散 1 で、特性関数が正規分布と合う。1 回に使う点を選んでも、選び方について平均すれば、全部の点を使った和と同じ。少しだけ混じった重い原子も取りこぼさない</summary>
    [Fact] public void Displacements_RepresentTheNormalDistribution()
    {
        foreach (double step in new[] { 0.4, 0.8 })
        {
            var p = StemSiteTable.Hexagonal(step, 4); Assert.Equal(1, p.Sum(t => t.W), 1e-12); Assert.Equal(0, p.Sum(t => t.W * t.X), 1e-12); Assert.Equal(1, p.Sum(t => t.W * t.X * t.X), 1e-3); Assert.Equal(1, p.Sum(t => t.W * t.Y * t.Y), 1e-3); Assert.Equal(0, p.Sum(t => t.W * t.X * t.Y), 1e-12);
            for (double k = 0; k < 7.255 / step - 3; k += 0.3) for (double f = 0; f < 3; f += 0.4) Assert.Equal(Math.Exp(-k * k / 2), p.Sum(t => t.W * Math.Cos(k * (t.X * Math.Cos(f) + t.Y * Math.Sin(f)))), 0.012);
        }
        foreach (string atoms in new[] { "Au 0 0 0 1 0.6", "Au 0 0 0 0.01 0.5|Si 0 0 0 0.99 0.5" })
        {
            var c = Cubic("F m -3 m", 4.078, atoms); var type = Assert.Single(StemStack.Create(c, Zone(c, (0, 0, 1)), 200).Types); var settings = new StemSiteSettings { Band = 70 }; var bessel = StemSiteTable.Bessel(settings, [type], new()); StemSiteTable some = new(type, 200, settings, bessel, new()), all = new(type, 200, settings with { Draws = 0 }, bessel, new());
            Assert.Equal(StemSiteTable.Hexagonal(0.8, 4).Length * type.Length, some.Count); Assert.Equal((some.Count, some.Count), (all.Count, all.Draws)); const int trials = 4000; var hits = new double[some.Count]; var pick = new int[some.Draws]; for (int i = 0; i < trials; i++) { some.Pick((i + 0.5) / trials, pick); foreach (int k in pick) hits[k] += 1.0 / trials; }
            foreach (int n in new[] { 0, some.Nodes / 50, some.Nodes / 9, some.Nodes / 4 }) { double Sum(StemSiteTable t, Func<int, double> times) => Enumerable.Range(0, t.Count).Sum(k => { int at = 2 * (k * t.Nodes + n); return times(k) * (t.Field[at] * t.Field[at] + t.Field[at + 1] * t.Field[at + 1]); }); double expected = Sum(all, _ => 1); Assert.Equal(expected, Sum(some, k => hits[k]), 2e-3 * expected); }
            if (type.Length == 2) { double heavy = hits[..(some.Count / 2)].Sum(); output.WriteLine($"{atoms}: {heavy:f2} of {some.Draws} points are Au"); Assert.InRange(heavy, 1, 11); }
        }
    }

    /// <summary>入射の波を原子のまわりの関数へ移すのに使う、格子の点の上の関数: その Fourier 変換は、波の帯域の中ではもとの関数 (基底 × δτ の大きさ) と同じで、格子の折り返しで混ざる波数では 0 に近い</summary>
    [Fact] public void GridFunctions_KeepTheBand_AndRejectTheAliases()
    {
        var c = Cubic("P m -3 m", 3.905, STO); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); var options = new ParallelOptions(); var set = new StemSiteSettings { Band = 90, WaveBand = 60 }; var bessel = StemSiteTable.Bessel(set, s.Types, options);
        double band = set.WaveBand, period = set.Oversampling * band; const double h = StemSiteTable.LocalStep; var wide = new BesselTable(40, 2 * Math.PI * (period + band) * 0.42 + 1, options); double[] inside = [.. Enumerable.Range(0, 31).Select(i => band * i / 30)], outside = [.. Enumerable.Range(0, 41).Select(i => period + band * (i - 20) / 20)];
        foreach (var type in s.Types)
        {
            var t = new StemSiteTable(type, 200, set, bessel, options); double error = 0, alias = 0; Assert.InRange(t.LocalRadius, 0.05, 0.41);
            foreach (int f in Enumerable.Range(0, t.Waves.Length).Where(f => t.Waves[f].M >= 0)) // m < 0 の動径の関数は、m > 0 と同じ
            {
                var (m, b) = (t.Waves[f].M, t.Waves[f].B); double Original(double q) => t.R.Select((r, i) => t.WR[i] * t.Size[i] * b[i] * wide[m, 2 * Math.PI * q * r]).Sum(); double Used(double q) => t.Local[f].Select((v, i) => v * 2 * Math.PI * i * h * h * wide[m, 2 * Math.PI * q * i * h]).Sum();
                double[] original = [.. inside.Select(Original)]; double top = original.Max(Math.Abs); error = Math.Max(error, inside.Select((q, i) => Math.Abs(Used(q) - original[i])).Max() / top); alias = Math.Max(alias, outside.Max(q => Math.Abs(Used(q))) / top);
            }
            output.WriteLine($"Z = {type[0].Z}: {t.Waves.Length} functions, radius {t.LocalRadius:f3} nm, error {error:e1}, alias {alias:e1}"); Assert.InRange(error, 0, 1e-3); Assert.InRange(alias, 0, 1e-3);
        }
    }

    /// <summary>イオンの分の位相 (イオンと中性の原子の散乱因子の差) を面内で Fourier 変換すると、結晶の構造因子の差と同じ。波数 20〜30 nm⁻¹ の間で 0 へ下げ、中性の原子の芯だけを残す</summary>
    [Fact] public void IonPart_MatchesTheStructureFactors()
    {
        var c = Cubic("P m -3 m", 3.905, STO); foreach (var a in c.Atoms) a.SubNumberElectron = a.AtomicNumber switch { 38 => 1, 22 => 3, _ => 2 }; // Sr²⁺・Ti⁴⁺・O²⁻
        var rot = Zone(c, (0, 0, 1)); const double kv = 200; const int n = 64; var (table, ion) = (BetheMethod.ElasticFactorTable, BetheMethod.ElasticIonModel); var none = StemStack.Create(c, rot, kv);
        try
        {
            BetheMethod.ElasticFactorTable = ElasticFactorTable.Peng; // 差は、どちらも Peng の表で取る
            foreach (var model in new[] { ElasticIonModel.IonScreened, ElasticIonModel.IonFull })
            {
                var s = StemStack.Create(c, rot, kv, ions: model); var set = new StemSiteSettings { Band = 70 }; var bessel = StemSiteTable.Bessel(set, s.Types, new()); StemSiteTable[] tables = [.. s.Types.Select(t => new StemSiteTable(t, kv, set, bessel, new()))]; var phase = new double[n, n]; var bethe = new BetheMethod(c);
                for (int l = 0; l < s.Layers.Length; l++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double u = (double)i / n, v = (double)j / n, x = u * s.A1.X + v * s.A2.X, y = u * s.A1.Y + v * s.A2.Y; phase[i, j] += s.FarSum(tables, l, x, y) - none.FarSum(tables, l, x, y); }
                foreach (var (h, k) in new[] { (1, 0), (1, 1), (2, 1), (4, 4), (7, 0), (10, 0), (12, 0), (9, 9) })
                {
                    Complex sum = 0; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) sum += phase[i, j] / (n * n) * Complex.FromPolarCoordinates(1, -2 * Math.PI * (h * i + k * j) / n);
                    double gx = h * s.B1.X + k * s.B2.X, gy = h * s.B1.Y + k * s.B2.Y, g = Math.Sqrt(gx * gx + gy * gy); var back = c.MatrixReal.Transpose() * rot.Transpose() * new Vector3DBase(gx, gy, 0); (int, int, int) index = ((int)Math.Round(back.X), (int)Math.Round(back.Y), (int)Math.Round(back.Z));
                    Complex U(ElasticIonModel m) { BetheMethod.ElasticIonModel = m; return bethe.getU(kv, new BetheMethod.Beam(index, rot * (c.MatrixInverseTransposed * index)), cache: false).Real; } var expected = Math.PI * Lambda(kv) * s.Period * (U(model) - U(ElasticIonModel.Neutral)); double ratio = (sum / expected).Real;
                    output.WriteLine($"{model} ({h} {k}), {g:f1} /nm: {ratio:f5}"); Assert.True((sum - ratio * expected).Magnitude < 1e-6 * expected.Magnitude + 1e-12); if (g < 20) Assert.Equal(1, ratio, 1e-4); else if (g > 30) Assert.Equal(0, ratio, 1e-6); else Assert.InRange(ratio, 0.01, 0.999);
                }
            }
        }
        finally { (BetheMethod.ElasticFactorTable, BetheMethod.ElasticIonModel) = (table, ion); }
        double[] Salt(double share) // 占有率の和が 1 をわずかに超える席も、直した後の電荷で中性なら、中性の結晶と同じ
        {
            var x = Cubic("F m -3 m", 5.64, string.Create(IC, $"Na 0 0 0 {share} 0.5|K 0 0 0 {share} 0.5|Cl 0.5 0.5 0.5 1 0.5")); foreach (var a in x.Atoms) a.SubNumberElectron = 1; var s = StemStack.Create(x, Zone(x, (0, 0, 1)), kv, ions: ElasticIonModel.IonFull); var set = new StemSiteSettings { Band = 70 }; var bessel = StemSiteTable.Bessel(set, s.Types, new());
            StemSiteTable[] tables = [.. s.Types.Select(t => new StemSiteTable(t, kv, set, bessel, new()))]; return [.. Enumerable.Range(0, 20).Select(i => s.FarSum(tables, 0, 0.013 * i, 0.009 * i))];
        }
        Assert.All(Salt(0.5).Zip(Salt(0.51)), v => Assert.Equal(v.First, v.Second, 1e-6));
    }

    /// <summary>層の電離の確率を面積で積分すると、占有率 × 断面積の和。波数の成分は、形状因子 × 熱振動の因子。振動しない尖った分布では負の所もできるが、和は変わらない。対象の元素が無い層では null</summary>
    [Fact] public void Ionization_IntegratesToTheCrossSection()
    {
        foreach (double b in new[] { 0, 0.5 })
        {
            var c = Cubic("P m -3 m", 3.905, $"Sr 0 0 0 1 {b}|Ti 0.5 0.5 0.5 0.8 {b}|O 0.5 0.5 0 1 {b}"); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); var data = IonizationDataProvider.Resolve(new(22, IonizationShell.K), 200); int with = Enumerable.Range(0, 2).Single(l => s.Layers[l].Sites.Any(x => s.Types[x.Type][0].Z == 22));
            Assert.Null(s.Ionization(1 - with, data, 96, 96, 100, new())); foreach (double flat in new[] { 1, 0.7 }) { var p = s.Ionization(with, data, 96, 96, 100, new(), flat); Assert.Equal(0.8 * data.TotalCrossSectionNm2, p.Average() * s.Area, 1e-9 * data.TotalCrossSectionNm2);
                if (flat == 1) foreach (var (h, k) in new[] { (1, 0), (3, -2), (10, 7), (-24, 5), (38, 0), (30, 30) })
                    {
                        Complex sum = 0; for (int i = 0; i < 96; i++) for (int j = 0; j < 96; j++) sum += p[i * 96 + j] / (96 * 96) * Complex.FromPolarCoordinates(1, -2 * Math.PI * ((h * i + k * j) % 96) / 96); var at = Assert.Single(s.Layers[with].Sites, x => s.Types[x.Type][0].Z == 22);
                        double x = h * s.B1.X + k * s.B2.X, y = h * s.B1.Y + k * s.B2.Y, q = Math.Sqrt(x * x + y * y); var shape = new double[1]; data.Shape.Evaluate([q / 2], shape); var expected = q > 100 ? Complex.Zero : 0.8 * data.TotalCrossSectionNm2 / s.Area * shape[0] * Math.Exp(-b * q * q / 400) * Complex.FromPolarCoordinates(1, -2 * Math.PI * (x * at.X + y * at.Y));
                        Assert.True((sum - expected).Magnitude < 1e-9 * data.TotalCrossSectionNm2 / s.Area, $"({h} {k}): {sum} {expected}");
                    }
            }
        }
    }

    /// <summary>メモリに入らない計算は、始める前に断る</summary>
    [Fact] public void TooLargeCalculation_IsRefused()
    {
        Assert.Equal(6, StemMultislice.Workers(6, 0, 1)); Assert.Throws<InsufficientMemoryException>(() => StemMultislice.Workers(6, 0, 1e18)); Assert.Throws<InsufficientMemoryException>(() => StemMultislice.Workers(6, 1e18, 1));
        var c = Cubic("P m -3 m", 3.905, STO); var s = StemStack.Create(c, Zone(c, (0, 0, 1)), 200); var set = new StemSiteSettings { Band = 70 }; var options = new ParallelOptions(); var bessel = StemSiteTable.Bessel(set, s.Types, options);
        var mean = new StemMeanWaves(s, [.. s.Types.Select(t => new StemSiteTable(t, 200, set, bessel, options))], set, options); Assert.True(mean.Bytes(100, 1, 1, 1).Group > 0); Assert.Throws<InvalidOperationException>(() => mean.Bytes(1_000_000, 1, 1, 1)); // 行列の積の要素の数が 2³⁰ を超える
        var huge = new StemSiteSettings { Band = 400, WaveBand = 100, Aperture = 60 }; StemStack.Occupant[] loose = [Atom(82, 1, 10)]; Assert.Throws<InvalidOperationException>(() => new StemSiteTable(loose, 1000, huge, StemSiteTable.Bessel(huge, [loose], options), options)); // 変位の点 × 節点の表が、配列に収まらない
        Assert.Throws<InvalidOperationException>(() => Solve(c, Zone(c, (0, 0, 1), 0.05), 30, 10, [(100, 1500)], [0.8], 0.8)); // 層に平行に近い方向まで届く検出器
    }
    #endregion

    #region RunSTEM
    internal static BetheMethod Run(Crystal c, double alpha, double inner, double outer, double[] thickness, double[] defocus, int pixels, double pixel, double step, StemIonizationRequest[] channels = null, Action<BetheMethod> started = null, double cs = 0, double source = 0, StemTdsKernel? kernel = null, int threads = 8, double delta = 0, StemCalculationOptions options = null, Action<BetheMethod> prepare = null, double kv = 200) // cs は nm。options を省けば、答え合わせ用の凍結フォノン
    {
        options = (options ?? new() { How = StemMultisliceOptions.Reference }) with { Method = StemMethod.Coset, AngularStep = step }; var bethe = new BetheMethod(c); prepare?.Invoke(bethe); using var done = new ManualResetEventSlim(); RunWorkerCompletedEventArgs args = null; bethe.StemCompleted += (s, e) => { args = e; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunSTEM(options.StructureMatrix ? 400 : 0, kv, cs, delta, options.StructureMatrix ? 1 : 0, new System.Drawing.Size(pixels, pixels), pixel, source, c.RotationMatrix, thickness, defocus, DynamicalRuns.Grid(2, 1e-3), alpha, inner, outer, thread: threads, ionizations: channels, tdsKernel: kernel, options: options);
            started?.Invoke(bethe); Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(args.Error is null, args.Error?.ToString()); if (args.Cancelled) Assert.Null(bethe.ResultStem); return bethe;
    }

    /// <summary>像の明るい所は、投影した重い原子の位置 (画面の上が +y、像の中心が単位胞の中心)。結晶を面内で回すと、像も一緒に回る</summary>
    [Fact] public void Image_ShowsTheAtomWhereItIs()
    {
        foreach (double turn in new[] { 0, 0.6 })
        {
            var c = Make("P 1", [4.6, 5.3, 4.1, 90, 90, 98], "Pb 0.21 0.34 0.3 1 0.6|O 0.7 0.75 0.6 1 0.8"); c.RotationMatrix = Matrix3D.Rot(new Vector3DBase(0, 0, 1), turn) * Zone(c, (0, 0, 1)); const int n = 40; const double pixel = 0.0125;
            var r = Run(c, 0.025, 0.06, 0.15, [1.2], [0], n, pixel, 0.004).ResultStem; var image = r.ImageBoth.Planes[0][0]; int top = Array.IndexOf(image, image.Max()); double x = (top % n - n / 2.0) * pixel, y = -(top / n - n / 2.0) * pixel;
            var real = c.RotationMatrix * c.MatrixReal; var atom = real * new Vector3DBase(0.21 - 0.5, 0.34 - 0.5, 0.3 - 0.5); double best = double.MaxValue; for (int i = -2; i <= 2; i++) for (int j = -2; j <= 2; j++) { var t = real * new Vector3DBase(i, j, 0); best = Math.Min(best, Math.Sqrt(Math.Pow(atom.X + t.X - x, 2) + Math.Pow(atom.Y + t.Y - y, 2))); }
            output.WriteLine($"turn {turn}: brightest ({x:f4}, {y:f4}) nm, {best:f4} nm from the atom"); Assert.True(best < pixel); Assert.Equal(StemMethod.Coset, r.Method); Assert.NotEmpty(r.StatisticalError); Assert.InRange(r.StatisticalError[0], 1e-4, 0.05);
        }
    }

    /// <summary>不足焦点 (負の値) は、プローブを試料の奥に合わせる。入口に軽い原子、1.6 nm 奥に重い原子の層がある結晶 (いちばん広い隙間は、重い原子の後) では、−1.6 nm のとき重い原子の列がいちばん明るい</summary>
    [Fact] public void Underfocus_FocusesInsideTheSpecimen()
    {
        var c = Make("P 1", [4, 4, 40, 90, 90, 90], "C 0.5 0.5 0.98 1 0.5|Pt 0.5 0.5 0.58 1 0.5"); c.RotationMatrix = Zone(c, (0, 0, 1)); double[] f = [-4.8, -1.6, 1.6]; // ビームは −z へ進む: z = 0.98 の C が先、Pt はその 16 Å 奥、次の周期の C まで 24 Å
        var r = Run(c, 0.03, 0.08, 0.2, [4], f, 1, 0.01, 0.006).ResultStem; double[] peak = [.. f.Select((_, i) => r.ImageBoth.Planes[0][i][0])]; output.WriteLine(string.Join(" ", peak.Select(v => v.ToString("e4", IC)))); Assert.True(peak[1] > 1.15 * peak[0] && peak[1] > 1.15 * peak[2]); Assert.Equal(peak[0], peak[2], 0.05 * peak[1]);
    }

    /// <summary>レンズの効果 (球面収差、焦点外れ、焦点のばらつき) と光源の広がりは、Bloch 波の「行列共有」の方法と同じ式。軽い結晶 (ケイ素 [110]、2.7 nm) の明視野・環状明視野の像が、画素ごとに合う</summary>
    [NativeStemFact] public void Lens_MatchesTheSharedMatrixMethod()
    {
        var c = Cubic("F d -3 m", 5.431, "Si 0 0 0 1 0.45"); c.RotationMatrix = Zone(c, (1, 1, 0)); const int n = 12;
        foreach (var (inner, outer) in new[] { (0.0, 0.006), (0.007, 0.015) })
        {
            // 球面収差 0.2 mm。プローブの裾 (0.7 nm) が隣の像と重ならないように、方向の刻みを細かくする (像は 1.7 nm おきに繰り返す)
            double[][] Images(StemCalculationOptions options) => Run(c, 0.015, inner, outer, [7 * 0.38403], [-45, 0, 20], n, 0.06, 0.0015, cs: 2e5, delta: 6, source: 0.05, options: options).ResultStem.ImageBoth.Planes[0]; var (a, b) = (Images(null), Images(new() { StructureMatrix = true }));
            for (int f = 0; f < 3; f++) { double mean = b[f].Average(), contrast = b[f].Max() - b[f].Min(), most = a[f].Zip(b[f], (x, y) => Math.Abs(x - y)).Max(); output.WriteLine($"{inner * 1e3}-{outer * 1e3} mrad, defocus {f}: mean {mean:f4}, contrast {contrast / mean:p1}, largest difference {most / mean:p2}"); Assert.True(most < 0.02 * mean); if (f == 1) Assert.True(contrast > 0.08 * mean); }
        }
    }

    /// <summary>公表されている定量的な STEM 像の計算と合う (LeBeau ほか 2009、Phys. Rev. B 80, 174106。同じ論文の実験とも、その誤差の範囲で合う)。SrTiO₃ [001]、300 kV、収束 9.4 mrad、Cs 1.2 mm。
    /// 明視野 (0–2.8 mrad、25 nm、焦点 −100 nm) は本文の数値 (平均 0.061、標準偏差 0.0267)、HAADF (65 mrad から) の走査の平均は図 3 から読み取った値 (どちらも凍結フォノンの計算)。HAADF の外側の角と B は書かれていないので、240 mrad と室温の文献値 (Abramov ほか 1995) を使う</summary>
    [Fact] public void MatchesThePublishedQuantitativeImages()
    {
        var c = Cubic("P m -3 m", 3.905, "Sr 0 0 0 1 0.6214|Ti 0.5 0.5 0.5 1 0.4398|O 0.5 0.5 0 1 0.7323"); c.RotationMatrix = Zone(c, (0, 0, 1)); const int n = 16;
        var bright = Run(c, 9.4e-3, 0, 2.8e-3, [25], [-100], n, 0.3905 / n, 0.4e-3, cs: 1.2e6, kv: 300).ResultStem.ImageBoth.Planes[0][0]; double mean = bright.Average(), deviation = Math.Sqrt(bright.Average(v => (v - mean) * (v - mean)));
        output.WriteLine($"bright field: mean {mean:f4} (published 0.061), standard deviation {deviation:f4} (0.0267)"); Assert.InRange(mean / 0.061, 0.94, 1.04); Assert.InRange(deviation / 0.0267, 0.97, 1.04);
        double[] thickness = [8, 12, 20], published = [0.0171, 0.0228, 0.0385]; var dark = Run(c, 9.4e-3, 65e-3, 240e-3, thickness, [0], 8, 0.3905 / 8, 0.8e-3, kv: 300).ResultStem.ImageBoth.Planes;
        for (int t = 0; t < 3; t++) { double v = dark[t][0].Average(); output.WriteLine($"HAADF {thickness[t]} nm: {v:f4} (published {published[t]:f4})"); Assert.InRange(v / published[t], 0.97, 1.03); }
    }

    /// <summary>EDX は検出器の角に依らず、弾性・熱散漫の 2 つの和。厚さは指定の順のまま、0 も重なりもよい。光源の広がりは平均を変えない</summary>
    [Fact] public void Edx_DoesNotDependOnTheDetector_AndThicknessesKeepTheirOrder()
    {
        var c = Cubic("P m -3 m", 3.905, STO); c.RotationMatrix = Zone(c, (0, 0, 1)); StemIonizationRequest[] ask = [new(new(38, IonizationShell.LTotal)), new(new(22, IonizationShell.K))]; double[] t = [2.4, 0, 1.2, 2.4];
        var a = Run(c, 0.012, 0, 0.012, t, [0, -5], 6, 0.3905 / 6, 0.004, ask).ResultStem; var b = Run(c, 0.012, 0.03, 0.06, t, [0, -5], 6, 0.3905 / 6, 0.004, ask, source: 0.08).ResultStem; var wide = Run(c, 0.012, 0.08, 0.3, t, [0, -5], 6, 0.3905 / 6, 0.004, ask).ResultStem; // wide は、計算の波数の範囲が 2 倍ほど広い
        for (int e = 0; e < 2; e++) for (int i = 0; i < t.Length; i++) for (int d = 0; d < 2; d++)
                {
                    var (x, y) = (a.EdxSignals[e], b.EdxSignals[e]); double mean = x.Image.Planes[i][d].Average(); Assert.Equal(mean, y.Image.Planes[i][d].Average(), 1e-5 * mean + 1e-30); Assert.Equal(mean, wide.EdxSignals[e].Image.Planes[i][d].Average(), 0.01 * mean); if (t[i] == 0) { Assert.All(x.Image.Planes[i][d], v => Assert.Equal(0, v)); continue; }
                    Assert.InRange(x.DiffusePart.Planes[i][d].Average() / mean, 1e-3, 0.3); Assert.All(x.Image.Planes[0][d].Zip(x.Image.Planes[3][d]), p => Assert.Equal(p.First, p.Second, 1e-12 * mean + 1e-30)); Assert.True(y.Image.Planes[i][d].Max() < x.Image.Planes[i][d].Max()); Assert.InRange(x.StatisticalError[i], 1e-6, 0.05);
                }
        Assert.Equal(1, a.VacuumFraction, 1e-9); Assert.Equal(0, b.VacuumFraction); Assert.All(a.ImageBoth.Planes[1][0], v => Assert.Equal(1, v, 1e-9)); // 厚さ 0 の明視野
        Assert.Contains("frozen-phonon multislice", a.Run.Basis); Assert.Contains("requested angular step 4 mrad", a.Run.Conditions.Parameters); Assert.DoesNotContain(a.Run.Conditions.Models, m => m.Contains("absorption"));
    }

    /// <summary>計算を途中で止めると、結果は公開されない</summary>
    [Fact] public void Cancel_StopsTheCalculation()
    {
        var c = Make("P 32 2 1", [4.9134, 4.9134, 5.4052, 90, 90, 120], "Si 0.4697 0 0 1 0.5|O 0.4133 0.2672 0.1188 1 1"); c.RotationMatrix = Zone(c, (0, 0, 1)); var clock = System.Diagnostics.Stopwatch.StartNew();
        Assert.Null(Run(c, 0.02, 0.08, 0.25, [60], [0], 64, 0.01, 0.0005, started: b => { Thread.Sleep(300); b.CancelSTEM(); }).ResultStem); output.WriteLine($"{clock.Elapsed.TotalSeconds:f1} s"); Assert.True(clock.Elapsed.TotalSeconds < 20);
    }

    /// <summary>入射方向別の方法だけの設定は、黙って無視しない。行列共有の指定では断り、自動では、理由を付けて入射方向別にする</summary>
    [Fact] public void PerDirectionSettings_AreRefused()
    {
        var c = Cubic("P m -3 m", 3.905, STO); c.RotationMatrix = Zone(c, (0, 0, 1)); void Refused(string reason, StemTdsKernel? kernel = null, StemIonizationRequest[] channels = null, Action<BetheMethod> prepare = null) => Assert.Contains(reason, Assert.Throws<InvalidOperationException>(() => Run(c, 0.01, 0.08, 0.2, [2], [0], 2, 0.1, 0.004, channels, kernel: kernel, prepare: prepare)).Message);
        Refused("TDS kernel", StemTdsKernel.Midpoint); Refused("CaptureRawIq", channels: [new(new(22, IonizationShell.K)) { CaptureRawIq = true }]); Refused("surfaces", prepare: b => b.Surface = new Vector3D(0, 0.1, -1));
        foreach (double step in new[] { -0.001, 0.02, 1e-7, double.PositiveInfinity }) Assert.ThrowsAny<ArgumentException>(() => Run(c, 0.01, 0.08, 0.2, [2], [0], 2, 0.1, step));
        StemMethodForecast Forecast(StemMethod method, double step, StemTdsKernel? kernel = null) => new BetheMethod(c).ForecastStemMethod(new() { Method = method, AngularStep = step }, 200, c.RotationMatrix, 0.01, 1, 4, tdsKernel: kernel);
        foreach (var method in new[] { StemMethod.Auto, StemMethod.Coset }) { var f = Forecast(method, 0.004, StemTdsKernel.Local); Assert.Equal((StemMethod.Conventional, StemCosetObstacle.ConventionalSettings), (f.Method, f.Obstacle)); Assert.Null(f.Layers); Assert.NotEqual("", f.Reason); }
        var given = Forecast(StemMethod.Auto, 0.004); Assert.Equal((StemMethod.Coset, StemCosetObstacle.None, true), (given.Method, given.Obstacle, given.LatticeAligned)); Assert.InRange(given.IncidentCount, 10, 1000); Assert.InRange(given.AngularStep, 1e-3, 0.004);
        var free = Forecast(StemMethod.Auto, 0); Assert.Equal((StemMethod.Coset, 0, (0, 0, 1)), (free.Method, free.IncidentCount, free.Layers.Plane)); Assert.Equal(0, free.Layers.Tilt, 1e-9); Assert.Equal(0.3905, free.Layers.Period, 1e-9); Assert.Equal("", free.Layers.Limited);
    }
    #endregion
}
