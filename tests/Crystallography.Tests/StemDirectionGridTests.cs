using System;
using System.Linq;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261219Cl 追加: 逆格子にそろえた STEM の入射方向の格子 (<see cref="StemDirectionGrid"/>) の幾何の試験 (計算はしない)</summary>
public class StemDirectionGridTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.025;

    internal const string RutileCifText = """
data_TiO2
_cell_length_a 4.5937
_cell_length_b 4.5937
_cell_length_c 2.9581
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 42/m n m'
_symmetry_Int_Tables_number 136
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Ti1 Ti 0 0 0
O1 O 0.3053 0.3053 0
""";

    /// <summary>a ≠ b の単純な直方晶 (P m m m)。[110] の HOLZ の層の投影のずれ c は a/b に依る無理数</summary>
    internal const string OrthoCifText = """
data_ortho
_cell_length_a 4.0
_cell_length_b 5.1234567
_cell_length_c 3.3
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P m m m'
_symmetry_Int_Tables_number 47
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe 0 0 0
""";

    private static Crystal Load(string cif) => ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();

    /// <summary>[uvw] を +z へ回す (BetheBench の --stem-zone と同じ作り方)</summary>
    internal static Matrix3D ZoneRotation(Crystal c, int u, int v, int w)
    {
        var d = (c.MatrixReal * new Vector3DBase(u, v, w)).Normarize();
        var axis = Vector3DBase.VectorProduct(d, new Vector3DBase(0, 0, 1));
        return axis.Length > 1e-12 ? Matrix3D.Rot(axis, Math.Acos(Math.Clamp(d.Z, -1, 1))) : new Matrix3D();
    }

    /// <summary>格子の一般の性質: 方向は単位ベクトルで面内 = λK、入射の判定、番号、許される g の移動が格子点に乗ること、同じ剰余類</summary>
    private void CheckGrid(Crystal crystal, Matrix3D rot, StemDirectionGrid grid)
    {
        output.WriteLine(grid.Summary());
        double lam = grid.Wavelength, kc = Math.Sin(Conv) / lam;
        var (e1, e2) = (grid.E1, grid.E2);
        for (int n = 0; n < grid.Points.Length; n++)
        {
            var (i, j) = grid.Points[n];
            var d = grid.Directions[n];
            Assert.Equal(1.0, d.Length, 12);
            Assert.True(d.Z < 0);
            double kx = i * e1.X + j * e2.X, ky = i * e1.Y + j * e2.Y;
            Assert.Equal(kx, d.X / lam, 9);
            Assert.Equal(ky, d.Y / lam, 9);
            Assert.Equal(Math.Sqrt(kx * kx + ky * ky) <= kc * (1 + 1e-12), grid.Incident[n]);
            Assert.Equal(n, grid.IndexOf(i, j));
        }
        // 方向の数 ≈ 円の面積 / 格子の胞の面積
        double cell = Math.Abs(e1.X * e2.Y - e1.Y * e2.X), expected = Math.PI * kc * kc / cell;
        Assert.InRange(grid.IncidentCount, expected * 0.9 - 10, expected * 1.1 + 10);
        // 許される g の投影は格子の移動 (ZOLZ は常に、HOLZ は HolzAligned のとき整数)
        var mat = rot * crystal.MatrixInverseTransposed;
        var (allowed, _) = BetheMethod.CenteringExtinctionRule(crystal, false);
        int checkedOn = 0;
        for (int h = -3; h <= 3; h++) for (int k = -3; k <= 3; k++) for (int l = -3; l <= 3; l++)
                {
                    var s = grid.Shift((h, k, l));
                    if (!allowed(h, k, l)) { Assert.Null(s); continue; }
                    var (si, sj, on, u, v) = Assert.IsType<(int, int, bool, double, double)>(s!.Value);
                    double gx = mat.E11 * h + mat.E12 * k + mat.E13 * l, gy = mat.E21 * h + mat.E22 * k + mat.E23 * l, gz = mat.E31 * h + mat.E32 * k + mat.E33 * l;
                    Assert.Equal(gx, u * e1.X + v * e2.X, 9); // 移動は投影そのもの
                    Assert.Equal(gy, u * e1.Y + v * e2.Y, 9);
                    bool zolz = Math.Abs(gz) < 1e-9;
                    if (zolz || grid.HolzAligned) Assert.True(on, $"({h} {k} {l}) が格子点に乗らない");
                    if (!on) continue;
                    checkedOn++;
                    // 入射の方向 K と K + g⊥ が両方あれば同じ剰余類
                    for (int n = 0; n < grid.Points.Length; n += 37)
                    {
                        int m = grid.IndexOf(grid.Points[n].I + si, grid.Points[n].J + sj);
                        if (m >= 0) Assert.Equal(grid.Coset[n], grid.Coset[m]);
                    }
                }
        Assert.True(checkedOn > 10);
    }

    [Fact]
    public void Silicon001_FCenteredZolzBasisAndHalfLayerShift()
    {
        var si = Load(StemDepthPhaseTests.SiCifText);
        var rot = ZoneRotation(si, 0, 0, 1);
        var grid = Assert.IsType<StemDirectionGrid>(StemDirectionGrid.Create(si, rot, KV, Conv, 0.0004));
        Assert.Equal("F", grid.Centering);
        Assert.Equal(1, grid.LayerUnit); // 111 が許される最初の層
        Assert.Equal(1, Math.Abs(grid.Zone.W)); Assert.Equal(0, grid.Zone.U); Assert.Equal(0, grid.Zone.V);
        double a = 0.54309; // ZOLZ の許される格子は 2/a の正方 (200・020)
        Assert.Equal(2 / a, Math.Sqrt(grid.B1.X * grid.B1.X + grid.B1.Y * grid.B1.Y), 6);
        Assert.Equal(2 / a, Math.Sqrt(grid.B2.X * grid.B2.X + grid.B2.Y * grid.B2.Y), 6);
        Assert.Equal((1, 2), grid.C1Rational!.Value with { Num = Math.Abs(grid.C1Rational.Value.Num) }); // 111 の投影は胞の中心 (c = ±1/2)
        Assert.Equal((1, 2), grid.C2Rational!.Value with { Num = Math.Abs(grid.C2Rational.Value.Num) });
        Assert.True(grid.HolzAligned);
        Assert.Equal(0, grid.M1 % 2); Assert.Equal(0, grid.M2 % 2);
        Assert.True(grid.EffectiveStep <= 0.0004 * (1 + 1e-9));
        Assert.Equal(grid.M1 * grid.M2 / 2, grid.CosetCount); // 結合の格子の指数 2
        CheckGrid(si, rot, grid);
    }

    [Fact]
    public void Silicon110_LayerUnitTwoAndAligned()
    {
        var si = Load(StemDepthPhaseTests.SiCifText);
        var rot = ZoneRotation(si, 1, 1, 0);
        var grid = Assert.IsType<StemDirectionGrid>(StemDirectionGrid.Create(si, rot, KV, Conv, 0.0004));
        Assert.Equal(2, grid.LayerUnit); // F 格子で h + k は偶数
        Assert.True(grid.HolzAligned);
        CheckGrid(si, rot, grid);
    }

    [Fact]
    public void Silicon111_ThirdLayerShift()
    {
        var si = Load(StemDepthPhaseTests.SiCifText);
        var rot = ZoneRotation(si, 1, 1, 1);
        var grid = Assert.IsType<StemDirectionGrid>(StemDirectionGrid.Create(si, rot, KV, Conv, 0.0004));
        Assert.Equal(1, grid.LayerUnit);
        Assert.Equal(3, grid.C1Rational!.Value.Den);
        Assert.Equal(3, grid.C2Rational!.Value.Den);
        Assert.True(grid.HolzAligned);
        Assert.Equal(0, grid.M1 % 3); Assert.Equal(0, grid.M2 % 3);
        CheckGrid(si, rot, grid);
    }

    [Fact]
    public void Rutile001_PrimitiveSquare()
    {
        var ru = Load(RutileCifText);
        var rot = ZoneRotation(ru, 0, 0, 1);
        var grid = Assert.IsType<StemDirectionGrid>(StemDirectionGrid.Create(ru, rot, KV, Conv, 0.001));
        Assert.Equal("P", grid.Centering);
        Assert.Equal((0, 1), grid.C1Rational); Assert.Equal((0, 1), grid.C2Rational);
        Assert.Equal(grid.M1 * grid.M2, grid.CosetCount);
        CheckGrid(ru, rot, grid);
    }

    /// <summary>直方晶 [110] は HOLZ の層のずれ c が無理数: ZOLZ だけが格子に乗る (部分的な整列)</summary>
    [Fact]
    public void Orthorhombic110_PartiallyAligned()
    {
        var c = Load(OrthoCifText);
        var rot = ZoneRotation(c, 1, 1, 0);
        var grid = Assert.IsType<StemDirectionGrid>(StemDirectionGrid.Create(c, rot, KV, Conv, 0.001));
        Assert.False(grid.HolzAligned);
        Assert.True(grid.C1Rational is null || grid.C2Rational is null); // 片方 (a* の向き) は 0 でもよい
        Assert.Equal(grid.M1Requested, grid.M1);
        Assert.False(grid.Shift((1, 0, 0))!.Value.OnGrid); // 層 1
        Assert.True(grid.Shift((1, -1, 0))!.Value.OnGrid); // ZOLZ
        CheckGrid(c, rot, grid);
    }

    /// <summary>晶帯軸から傾けた結晶は格子を作らない (呼び出し側は従来の格子)。与えた軸が平行でなければ例外</summary>
    [Fact]
    public void Tilted_ReturnsNullAndWrongZoneThrows()
    {
        var si = Load(StemDepthPhaseTests.SiCifText);
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.005) * ZoneRotation(si, 0, 0, 1);
        Assert.Null(StemDirectionGrid.Create(si, rot, KV, Conv, 0.0004));
        Assert.Throws<ArgumentException>(() => StemDirectionGrid.Create(si, ZoneRotation(si, 0, 0, 1), KV, Conv, 0.0004, zone: (1, 1, 0)));
        var given = StemDirectionGrid.Create(si, ZoneRotation(si, 0, 0, 1), KV, Conv, 0.0004, zone: (0, 0, 2)); // 約分して受ける
        Assert.Equal(1, Math.Abs(given!.Zone.W));
    }
}
