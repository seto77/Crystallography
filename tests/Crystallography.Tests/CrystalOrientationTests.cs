using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261211Cl 追加: 晶帯軸から回転行列を作る核の関数 (ReciPro の画面の「軸を立てる」と MCP サーバーが共有する)</summary>
public class CrystalOrientationTests
{
    // 261230Cl 変更前
    //static int Series(int spaceGroupNumber)
    //{
    //    for (var i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
    //        if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == spaceGroupNumber) return i;
    //    throw new InvalidOperationException();
    //}
    static int Series(int spaceGroupNumber) => Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == spaceGroupNumber); // 261230Cl 変更
    static Crystal Hexagonal() => new((0.49137, 0.49137, 0.54047, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3), null, Series(154), "hex", System.Drawing.Color.Gray);
    static Crystal Monoclinic() => new((0.97, 0.89, 0.52, Math.PI / 2, 106 * Math.PI / 180, Math.PI / 2), null, Series(15), "mono", System.Drawing.Color.Gray);

    [Theory]
    [InlineData(0, 0, 0, 1, 0, 0, 1)]
    [InlineData(2, -1, -1, 0, 1, 0, 0)]
    [InlineData(1, 1, -2, 0, 1, 1, 0)]
    [InlineData(1, 0, -1, 0, 2, 1, 0)]
    [InlineData(-2, 1, 1, 3, -1, 0, 1)]
    public void FourIndexToThreeIndex(int u, int v, int t, int w, int eu, int ev, int ew) =>
        Assert.Equal((eu, ev, ew), CrystalOrientation.FromFourIndex(u, v, t, w));

    [Fact]
    public void FourIndexNeedsZeroSum() => Assert.Throws<ArgumentException>(() => CrystalOrientation.FromFourIndex(1, 0, 0, 0));

    [Fact]
    public void ReduceKeepsSignAndZero()
    {
        Assert.Equal((1, -2, 0), CrystalOrientation.Reduce(3, -6, 0));
        Assert.Equal((0, 0, 1), CrystalOrientation.Reduce(0, 0, 5));
        Assert.Equal((2, 3, 5), CrystalOrientation.Reduce(2, 3, 5));
    }

    [Theory]
    [InlineData(0, 0, 1, 1, 0, 0)]
    [InlineData(1, 0, 0, 0, 1, 0)]
    [InlineData(0, 1, 0, 0, 0, 1)]
    [InlineData(1, 1, 0, 0, 0, 1)]
    [InlineData(1, 2, 3, 2, -1, 0)]
    public void AutoUpPlaneSatisfiesZoneLaw(int u, int v, int w, int h, int k, int l)
    {
        var up = CrystalOrientation.AutoUpPlane(u, v, w);
        Assert.Equal((h, k, l), up);
        Assert.Equal(0, up.H * u + up.K * v + up.L * w);
    }

    [Fact]
    public void ZoneAxisIsPlusZAndUpPlaneIsPlusY()
    {
        foreach (var c in new[] { Hexagonal(), Monoclinic() })
            foreach (var axis in new[] { (0, 0, 1), (1, 1, 0), (1, 2, 3), (-1, 0, 2) })
            {
                var (r, up) = CrystalOrientation.FromZoneAxis(c, axis);
                // 回転は直交行列
                var rt = r * Matrix3D.Transpose(r);
                Assert.True(Math.Abs(rt.E11 - 1) < 1e-12 && Math.Abs(rt.E22 - 1) < 1e-12 && Math.Abs(rt.E33 - 1) < 1e-12 && Math.Abs(rt.E12) < 1e-12 && Math.Abs(rt.E13) < 1e-12 && Math.Abs(rt.E23) < 1e-12);
                Assert.True(Math.Abs(r.Determinant() - 1) < 1e-12);
                // 晶帯軸 → +Z
                Vector3DBase z = axis.Item1 * c.A_Axis + axis.Item2 * c.B_Axis + axis.Item3 * c.C_Axis;
                var zr = r * z; var zl = zr.Length;
                Assert.True(Math.Abs(zr.Z / zl - 1) < 1e-12, $"{axis}");
                // 上向きの面の法線 → +Y
                Vector3DBase y = up.H * c.A_Star + up.K * c.B_Star + up.L * c.C_Star;
                var yr = r * y; var yl = yr.Length;
                Assert.True(Math.Abs(yr.Y / yl - 1) < 1e-12, $"{axis} {up}");
            }
    }

    [Fact]
    public void InvalidUpPlaneFallsBackToAuto()
    {
        var c = Hexagonal();
        var (_, up) = CrystalOrientation.FromZoneAxis(c, (0, 0, 1), (0, 0, 1)); // (001) は [001] を含まない
        Assert.Equal((1, 0, 0), up);
        var (_, up2) = CrystalOrientation.FromZoneAxis(c, (0, 0, 1), (1, 1, 0));
        Assert.Equal((1, 1, 0), up2);
    }

    [Fact]
    public void ZeroAxisThrows() => Assert.Throws<ArgumentException>(() => CrystalOrientation.FromZoneAxis(Hexagonal(), (0, 0, 0)));
}
