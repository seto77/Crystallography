using System.Threading;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261111Cl 追加: CBED の晶帯軸の対称の利用 (BetheMethod.CbedLegacyUseSymmetry) で、代表の方向から写した振幅が、全方向を解いた振幅と丸めの範囲で一致することを確かめる。</summary>
[Collection("Bethe global settings")]
// 261221Ch 変更前
// public class CbedSymmetryTests
public partial class CbedSymmetryTests // 261221Ch 変更: 方向ごとの出力の試験でも同じ方向格子・参照計算を使う。
{
    // private const string GaAsCif = """ //261210Cl 変更前
    //261210Cl 変更: internal (STEM の試験 StemSymmetryTests の TDS の軌道でも使う)
    internal const string GaAsCif = """
data_GaAs
_chemical_name_common GaAs
_cell_length_a 5.6533
_cell_length_b 5.6533
_cell_length_c 5.6533
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F -4 3 m'
_symmetry_Int_Tables_number 216
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
Ga1 Ga 0 0 0 0.6
As1 As 0.25 0.25 0.25 0.5
""";

    /// <summary>Si (Fd−3m の原点の選択 1、原子が 0,0,0)。[110] の操作の並進の位相が ±i になり、写しの位相の符号の誤りが振幅に出る (原点の選択 2 では ±1 で見えない)</summary>
    private const string SiOrigin1Cif = """
data_Si
_chemical_name_common Si
_cell_length_a 5.4309
_cell_length_b 5.4309
_cell_length_c 5.4309
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F d -3 m :1'
_symmetry_Int_Tables_number 227
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
Si1 Si 0 0 0 0.46
""";

    /// <summary>晶帯軸 [uvw] を実験室の +z へ向ける回転 (CBED の入射は −z)</summary>
    private static Matrix3D ZoneToZ(Crystal crystal, int u, int v, int w)
    {
        var axis = u * crystal.A_Axis + v * crystal.B_Axis + w * crystal.C_Axis; axis /= axis.Length;
        var z = new Vector3DBase(0, 0, 1);
        var rot = Vector3DBase.VectorProduct(axis, z);
        double th = Math.Acos(Math.Clamp(axis * z, -1, 1));
        var r1 = Matrix3D.Rot(rot / rot.Length, th);
        return ((r1 * axis) - z).Length < 1e-9 ? r1 : Matrix3D.Rot(rot / rot.Length, -th);
    }

    /// <summary>画面と同じ方向の正方格子 (一辺 division、半角 alpha [rad])</summary>
    private static Vector3DBase[] Grid(int division, double alpha)
    {
        var dirs = new Vector3DBase[division * division];
        double radius = division / 2.0, sin = Math.Sin(alpha);
        for (int h = 0; h < division; h++)
            for (int w = 0; w < division; w++)
            {
                double x = (w - radius + 0.5) / (radius - 0.5) * sin, y = -(h - radius + 0.5) / (radius - 0.5) * sin;
                dirs[h * division + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
            }
        return dirs;
    }

    // 261118Cl: CBED の出射のビームは ResultCbed.Beams (RunCBED は所有元の Beams を書かなくなった。codex2 の単位 5)
    private static BetheMethod RunLegacy(Crystal crystal, Matrix3D rot, Vector3DBase[] dirs, double[] thick, bool symmetry, int n)
    {
        var bethe = new BetheMethod(crystal) { CbedLegacyUseSymmetry = symmetry };
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.CBED_Completed += (s, e) => { error = e.Error; done.Set(); };
        bethe.RunCBED(n, 200, rot, thick, dirs, false, BetheMethod.Solver.Auto, 4);
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "CBED did not finish");
        Assert.Null(error);
        return bethe;
    }

    // 261221Ch 追加: 厚さ 0 の行列指数では 000 だけが 1。重なりの片側だけが物理的なゼロになる。
    [NativeNumericFact]
    public void Overlap_ZeroFirstThicknessDoesNotMaskEitherDiskOrChangeLaterThicknesses()
    {
        var crystal = BetheEigenReuseTests.TiltedSi().Crystal;
        var dirs = Grid(10, 0.012);
        var series = RunLegacy(crystal, new Matrix3D(), dirs, [0, 20, 40], false, 16).ResultCbed;
        var reversed = RunLegacy(crystal, new Matrix3D(), dirs, [40, 20], false, 16).ResultCbed;
        Assert.Equal("native-matexp", series.NumericStats.IntegratorBackend);
        var zero = series.Disks[0];
        var direct = Array.FindIndex(zero, d => (d.H, d.K, d.L) == (0, 0, 0));
        Assert.True(direct >= 0);
        Assert.Contains(zero, d => d != zero[direct] && d.RawAmplitudes.All(a => a == 0) && d.Amplitudes.Any(a => a.Magnitude > 0.99));
        Assert.Contains(Enumerable.Range(0, dirs.Length), i => series.Disks[1][direct].Amplitudes[i].Magnitude > series.Disks[1][direct].RawAmplitudes[i].Magnitude + 1e-6);

        foreach (int t in new[] { 1, 2 })
        {
            var single = RunLegacy(crystal, new Matrix3D(), dirs, [20.0 * t], false, 16).ResultCbed;
            foreach (var other in new[] { single.Disks[0], reversed.Disks[2 - t] })
                for (int g = 0; g < other.Length; g++)
                {
                    var disk = series.Disks[t][g];
                    Assert.Equal((disk.H, disk.K, disk.L), (other[g].H, other[g].K, other[g].L));
                    for (int i = 0; i < dirs.Length; i++)
                    {
                        Assert.InRange((disk.RawAmplitudes[i] - other[g].RawAmplitudes[i]).Magnitude, 0, 1e-11);
                        Assert.InRange((disk.Amplitudes[i] - other[g].Amplitudes[i]).Magnitude, 0, 1e-11);
                    }
                }
        }
    }

    // 261221Ch 追加: 正の厚さで旧条件の強度和を独立に計算。相手の最外周は採らず、自分の円内の端は残す。
    [Theory]
    [InlineData(9)]
    [InlineData(10)]
    public void Overlap_PositiveThicknessMatchesLegacySumAndKeepsRimRule(int width)
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var dirs = Grid(width, 0.012);
        var disks = RunLegacy(crystal, rot, dirs, [20, 40], false, 16).ResultCbed.Disks;
        double k = UniversalConstants.Convert.EnergyToElectronWaveNumber(200);
        var positions = disks[0].Select(d => dirs.Select(dir => k * dir + d.G).Select(v => (X: v.X / v.Z, Y: v.Y / v.Z)).ToArray()).ToArray();
        int overlaps = 0, excluded = 0, edge = 0;
        for (int g = 0; g < positions.Length; g++)
            for (int r = 0; r < dirs.Length; r++)
            {
                int x = 2 * (r % width) + 1 - width, y = 2 * (r / width) + 1 - width;
                if (x * x + y * y > width * width)
                {
                    foreach (var row in disks)
                    {
                        Assert.True(row[g].RawAmplitudes[r] == 0);
                        Assert.True(row[g].Amplitudes[r] == 0);
                    }
                    continue;
                }
                Assert.True(disks[0][g].RawAmplitudes[r] != 0);
                var expected = disks.Select(row => row[g].RawAmplitudes[r].Magnitude * row[g].RawAmplitudes[r].Magnitude).ToArray();
                var p = positions[g][r];
                for (int h = 0; h < positions.Length; h++)
                {
                    if (h == g) continue;
                    var points = positions[h];
                    if (p.X < points.Min(v => v.X) || p.X > points.Max(v => v.X) || p.Y < points.Min(v => v.Y) || p.Y > points.Max(v => v.Y)) continue;
                    int j = Enumerable.Range(0, points.Length).MinBy(i => Math.Pow(points[i].X - p.X, 2) + Math.Pow(points[i].Y - p.Y, 2));
                    if (disks[0][h].RawAmplitudes[j] == 0) continue;
                    if (j / width == 0 || j / width == width - 1 || j % width == 0 || j % width == width - 1) { excluded++; continue; }
                    overlaps++;
                    if (Math.Abs(x) == width - 1 || Math.Abs(y) == width - 1) edge++;
                    for (int t = 0; t < disks.Length; t++) expected[t] += disks[t][h].RawAmplitudes[j].Magnitude * disks[t][h].RawAmplitudes[j].Magnitude;
                }
                for (int t = 0; t < disks.Length; t++)
                    Assert.InRange(Math.Abs(expected[t] - disks[t][g].Amplitudes[r].Magnitude * disks[t][g].Amplitudes[r].Magnitude), 0, 1e-13);
            }
        Assert.True(overlaps > 0 && excluded > 0 && edge > 0);
    }

    /// <summary>Si [110] 200 kV (2mm、鏡映は画面の斜め): 対称を使うと 4 分の 1 近くの方向だけを解き、振幅 (位相込み) は全方向を解いた値と 1e−10 で一致する。
    /// N200 は FOLZ のビーム (|g| ≈ 44 nm⁻¹) を含み、並進のビーム軸方向の成分による HOLZ の層の位相を確かめる (照合の組がビームの組の ZOLZ だけだった頃は e^{−i 105°} ずれた) (261230Cl 訂正)</summary>
    [Theory]
    [InlineData(32, 10, false)]
    [InlineData(200, 6, false)]
    [InlineData(32, 10, true)] // 原点の選択 1: 並進の位相が ±i で、写しの位相の符号の誤りが見える
    public void LegacyCbed_WithSymmetry_MatchesFullSolve(int n, int division, bool origin1)
    {
        var crystal = origin1 ? ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal() : BetheEigenReuseTests.TiltedSi().Crystal; // 結晶だけ使う (向きは下の rot を RunCBED に渡す)
        var rot = ZoneToZ(crystal, 1, 1, 0);
        var dirs = Grid(division, 1e-3);
        double[] thick = [30, 60];
        var full = RunLegacy(crystal, rot, dirs, thick, false, n);
        var sym = RunLegacy(crystal, rot, dirs, thick, true, n);
        if (n >= 200) Assert.Contains(full.ResultCbed.Beams, b => Math.Abs(b.Vec.Z) > 1); // HOLZ のビームが組にある
        Assert.Equal("", full.CbedSymmetryDetail);
        Assert.StartsWith("symmetry 2 ", sym.CbedSymmetryDetail);
        Assert.Equal(full.ResultCbed.Beams.Select(b => b.Index), sym.ResultCbed.Beams.Select(b => b.Index));
        for (int t = 0; t < thick.Length; t++)
            for (int g = 0; g < full.ResultCbed.Beams.Length; g++)
            {
                var a = full.Disks[t][g].RawAmplitudes; var b = sym.Disks[t][g].RawAmplitudes;
                for (int r = 0; r < a.Length; r++)
                    Assert.True((a[r] - b[r]).Magnitude <= 1e-10, $"beam {full.ResultCbed.Beams[g].Index}, pixel {r}, t {thick[t]}: {a[r]} vs {b[r]}");
            }
    }

    /// <summary>対称心のない GaAs [110] (−43m): ビーム軸まわりの 2 回回転は ZOLZ の |U| が Friedel で等しくても対称ではないので使わず、鏡映 (1−10) だけを使う。写した振幅は全方向を解いた値と一致する</summary>
    [Fact]
    public void LegacyCbed_GaAs110_UsesOnlyTheMirror()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(GaAsCif).ToCrystal();
        var rot = ZoneToZ(crystal, 1, 1, 0);
        var dirs = Grid(8, 1e-3);
        double[] thick = [40];
        var full = RunLegacy(crystal, rot, dirs, thick, false, 32);
        var sym = RunLegacy(crystal, rot, dirs, thick, true, 32);
        Assert.StartsWith("symmetry m(", sym.CbedSymmetryDetail);
        Assert.DoesNotContain("symmetry 2", sym.CbedSymmetryDetail);
        Assert.DoesNotContain(" 2 ", sym.CbedSymmetryDetail);
        for (int g = 0; g < full.ResultCbed.Beams.Length; g++)
        {
            var a = full.Disks[0][g].RawAmplitudes; var b = sym.Disks[0][g].RawAmplitudes;
            for (int r = 0; r < a.Length; r++) Assert.True((a[r] - b[r]).Magnitude <= 1e-10, $"beam {full.ResultCbed.Beams[g].Index}, pixel {r}");
        }
    }

    /// <summary>晶帯軸から外れた向き (Si、[001] から 0.5° 傾けた) では対称を使わない</summary>
    [Fact]
    public void LegacyCbed_OffZone_DoesNotUseSymmetry()
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var sym = RunLegacy(crystal, rot, Grid(6, 1e-3), [30], true, 32);
        Assert.Equal("", sym.CbedSymmetryDetail);
    }

    // 261220Ch 追加: 予約分を除いた空きが表と 1 区画に足りない場合は、計算前に従来の方式へ戻して理由を残す。
    [Fact]
    public void DressedTailCbed_ReportsMemoryFallback()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal();
        var bethe = new BetheMethod(crystal)
        {
            CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail,
            CbedDressedTail = BetheMethod.CbedDressedTailDefaults with { N = 60, PoolRadiusNm = 20, CoreRadiusNm = double.NaN, NeighborRadiusNm = double.NaN, PatchRadiusMrad = 1e-6 },
            DressedTailMemoryForTest = (8L << 30, (2L << 30) + (96L << 20)),
        };
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.CBED_Completed += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunCBED(64, 200, ZoneToZ(crystal, 1, 1, 0), [40, 80], Grid(6, 0.3e-3), false, BetheMethod.Solver.Auto, 4);
        Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "CBED did not finish");
        Assert.Null(error);
        Assert.Equal(BetheMethod.CbedBeamSelectionMethod.Legacy, bethe.CbedBeamSelectionUsed);
        Assert.Contains("exceeds the budget", bethe.CbedBeamSelectionFallbackReason);
    }

    /// <summary>新方式 (着衣の裾) の対称の写し: 各方向を自分の区画で解く設定 (区画 1e−6 mrad) なら、写した振幅は全方向を解いた振幅と単精度の裾の積の丸め (1e−6) の範囲で一致する。
    /// 軽い設定 (N60・候補の半径 20 nm⁻¹・裾は全部) で、Si [110] 200 kV は 2 回回転と 2 つの鏡映を使う</summary>
    [Fact]
    public void DressedTailCbed_WithSymmetry_MatchesFullSolve()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal();
        Assert.Equal(8, crystal.Atoms.Sum(a => a.Atom.Count())); // 単位胞の 8 原子 (原点の選択 1 が読めている)
        var rot = ZoneToZ(crystal, 1, 1, 0);
        var dirs = Grid(6, 0.3e-3);
        double[] thick = [40, 80];
        BetheMethod Run(bool sym)
        {
            // var bethe = new BetheMethod(crystal) { CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail };
            // 261220Ch: 表・区画・出力の予算判定を通したまま、試験中の空きメモリの変動を除く。
            var bethe = new BetheMethod(crystal)
            {
                CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail,
                DressedTailMemoryForTest = (64L << 30, 32L << 30),
            };
            bethe.CbedDressedTail = BetheMethod.CbedDressedTailDefaults with { N = 60, PoolRadiusNm = 20, CoreRadiusNm = double.NaN, NeighborRadiusNm = double.NaN, PatchRadiusMrad = 1e-6, UseSymmetry = sym };
            using var done = new ManualResetEventSlim();
            Exception error = null;
            bethe.CBED_Completed += (s, e) => { error = e.Error; done.Set(); };
            bethe.RunCBED(64, 200, rot, thick, dirs, false, BetheMethod.Solver.Auto, 4);
            Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "CBED did not finish");
            Assert.Null(error);
            Assert.Null(bethe.CbedBeamSelectionFallbackReason); // 261220Ch
            Assert.Equal(BetheMethod.CbedBeamSelectionMethod.DressedTail, bethe.CbedBeamSelectionUsed);
            return bethe;
        }
        var full = Run(false);
        var sym = Run(true);
        Assert.Equal("", full.CbedSymmetryDetail);
        Assert.StartsWith("symmetry 2 ", sym.CbedSymmetryDetail);
        var idx = sym.ResultCbed.Beams.Select((b, i) => (b.Index, i)).ToDictionary(x => x.Index, x => x.i);
        for (int t = 0; t < thick.Length; t++)
            for (int g = 0; g < full.ResultCbed.Beams.Length; g++)
            {
                Assert.True(idx.TryGetValue(full.ResultCbed.Beams[g].Index, out var g1), $"beam {full.ResultCbed.Beams[g].Index} missing");
                var a = full.Disks[t][g].RawAmplitudes; var b = sym.Disks[t][g1].RawAmplitudes;
                for (int r = 0; r < a.Length; r++)
                    Assert.True((a[r] - b[r]).Magnitude <= 1e-5, $"beam {full.ResultCbed.Beams[g].Index}, pixel {r}, t {thick[t]}: {a[r]} vs {b[r]}");
            }
    }

    /// <summary>261203Cl 追加: 「Native を無効化」(EigenEnabled = false) では、新方式 (着衣の裾) の積・EVD・逆行列・ペンシル・伝播も MathNet の managed で解く
    /// (第 8 回の査読: 裾の native の条件が EigenEnabled を見ていなかった)。native の入口がある環境では、native の結果と単精度の裾の積の丸め (1e−5) の範囲で一致する。
    /// native が無い CI では managed の経路だけを確かめる</summary>
    [Fact]
    public void DressedTailCbed_NativeDisabled_UsesManagedAndMatchesNative()
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal();
        var rot = ZoneToZ(crystal, 1, 1, 0);
        var dirs = Grid(6, 0.3e-3);
        double[] thick = [40, 80];
        BetheMethod Run(bool eigen)
        {
            BetheMethod.EigenEnabled = eigen;
            // var bethe = new BetheMethod(crystal) { CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail };
            // 261220Ch: 表・区画・出力の予算判定を通したまま、試験中の空きメモリの変動を除く。
            var bethe = new BetheMethod(crystal)
            {
                CbedBeamSelection = BetheMethod.CbedBeamSelectionMethod.DressedTail,
                DressedTailMemoryForTest = (64L << 30, 32L << 30),
            };
            bethe.CbedDressedTail = BetheMethod.CbedDressedTailDefaults with { N = 60, PoolRadiusNm = 20, CoreRadiusNm = double.NaN, NeighborRadiusNm = double.NaN, PatchRadiusMrad = 1e-6, UseSymmetry = false };
            using var done = new ManualResetEventSlim();
            Exception error = null;
            bethe.CBED_Completed += (s, e) => { error = e.Error; done.Set(); };
            bethe.RunCBED(64, 200, rot, thick, dirs, false, BetheMethod.Solver.Auto, 4);
            Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "CBED did not finish");
            Assert.Null(error);
            Assert.Null(bethe.CbedBeamSelectionFallbackReason); // 261220Ch
            Assert.Equal(BetheMethod.CbedBeamSelectionMethod.DressedTail, bethe.CbedBeamSelectionUsed);
            return bethe;
        }
        bool saved = BetheMethod.EigenEnabled;
        try
        {
            var managed = Run(false);
            Assert.Contains("propagation MathNet eigen", managed.CbedBeamSelectionDetail);
            Assert.Contains("dense products MathNet managed", managed.CbedBeamSelectionDetail);
            if (!NativeWrapper.Enabled || !NativeWrapper.ComplexGemmAvailable || !NativeWrapper.NumericChecksAvailable) return;
            var native = Run(true);
            Assert.Contains("dense products native checked C/Z GEMM", native.CbedBeamSelectionDetail);
            var idx = native.ResultCbed.Beams.Select((b, i) => (b.Index, i)).ToDictionary(x => x.Index, x => x.i);
            for (int t = 0; t < thick.Length; t++)
                for (int g = 0; g < managed.ResultCbed.Beams.Length; g++)
                {
                    Assert.True(idx.TryGetValue(managed.ResultCbed.Beams[g].Index, out var g1), $"beam {managed.ResultCbed.Beams[g].Index} missing");
                    var a = managed.Disks[t][g].RawAmplitudes; var b = native.Disks[t][g1].RawAmplitudes;
                    for (int r = 0; r < a.Length; r++)
                        Assert.True((a[r] - b[r]).Magnitude <= 1e-5, $"beam {managed.ResultCbed.Beams[g].Index}, pixel {r}, t {thick[t]}: {a[r]} vs {b[r]}");
                }
        }
        finally { BetheMethod.EigenEnabled = saved; }
    }
}
