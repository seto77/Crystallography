using System.Drawing;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261231Cl 追加: <see cref="ReciprocalLattice"/> (逆格子点を直接調べる) が、全部の反射を並べた表 (Crystal.SetVectorOfG) からの総当たりと同じ答えを返すこと。
/// 斜交・複合格子・長い軸・すべり面とらせん軸の消滅則を含む</summary>
public class ReciprocalLatticeTests
{
    public static TheoryData<int, double, double, double, double, double, double, double> Cases => new()
    {
        { 1, 0.7, 0.9, 1.3, 75, 100, 110, 9 },    // 三斜
        { 1, 1, 1, 0.5, 90, 90, 30, 12 },         // 強い斜交
        { 14, 0.9, 0.8, 1.6, 90, 115, 90, 8 },    // 単斜 P (すべり面・らせん軸)
        { 15, 1.8, 0.9, 0.5, 90, 105, 90, 8 },    // 単斜 C
        { 62, 0.3, 0.5, 6, 90, 90, 90, 8 },       // 長い軸
        { 167, 0.5, 0.5, 1.7, 90, 90, 120, 18 },  // R
        { 227, 0.54, 0.54, 0.54, 90, 90, 90, 20 },// F
        { 230, 1.2, 1.2, 1.2, 90, 90, 90, 8 },    // I
    };

    private static (Crystal Crystal, ReciprocalLattice Lattice, Vector3D[] Table) Make(int spaceGroup, double a, double b, double c, double alpha, double beta, double gamma, double gMax, bool removeForbidden)
    {
        const double d2r = Math.PI / 180;
        int series = Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == spaceGroup);
        var crystal = new Crystal((a, b, c, alpha * d2r, beta * d2r, gamma * d2r), series, "ReciprocalLatticeTests", Color.Gray);
        crystal.SetVectorOfG(1 / gMax, WaveSource.None, 10_000_000);
        Vector3D[] table = [.. crystal.VectorOfG.Where(g => g.ExtinctionRule is null || !removeForbidden && g.ExtinctionRule is not ("I" or "F" or "A" or "B" or "C" or "R"))];
        Assert.True(table.Length > 500, $"{table.Length} reflections");
        return (crystal, new ReciprocalLattice(crystal, removeForbidden), table);
    }

    private static Vector3DBase RandomDirection(Random random)
    {
        double z = random.NextDouble() * 2 - 1, phi = random.NextDouble() * 2 * Math.PI, r = Math.Sqrt(1 - z * z);
        return new(r * Math.Cos(phi), r * Math.Sin(phi), z);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesTheTableOfAllReflections(int spaceGroup, double a, double b, double c, double alpha, double beta, double gamma, double gMax)
    {
        foreach (bool removeForbidden in (bool[])[false, true])
        {
            var (crystal, lattice, table) = Make(spaceGroup, a, b, c, alpha, beta, gamma, gMax, removeForbidden);
            var random = new Random(1);

            // 長さの範囲
            (double Min, double Max)[] ranges = [(gMax * 0.31, gMax * 0.35), (gMax * 0.34, gMax * 0.41), (gMax * 0.7, gMax * 0.72), (double.NaN, double.NaN)];
            var shells = lattice.InShells(ranges, int.MaxValue, out bool limited);
            Assert.False(limited);
            Assert.Equal(table.Where(g => ranges.Any(r => g.Length > r.Min && g.Length < r.Max)).Select(g => g.Index).Order(), shells.Select(p => (p.H, p.K, p.L)).Order());
            Assert.Equal(shells.Select(p => p.Length).Order(), shells.Select(p => p.Length));
            var byIndex = table.ToDictionary(g => g.Index);
            foreach (var p in shells)
                Assert.True((byIndex[(p.H, p.K, p.L)] - new Vector3DBase(p.X, p.Y, p.Z)).Length < 1E-10 * gMax && Math.Abs(p.Length - byIndex[(p.H, p.K, p.L)].Length) < 1E-10 * gMax);

            // 数の上限: 短いほうから残し、知らせる
            double all = 4 * Math.PI / 3 * gMax * gMax * gMax * (Math.Pow(0.41, 3) - Math.Pow(0.31, 3) + Math.Pow(0.72, 3) - Math.Pow(0.7, 3)) * crystal.Volume; // 消滅する点も含めた数
            var part = lattice.InShells(ranges, (int)(all * 0.7), out limited);
            Assert.True(limited);
            Assert.InRange(part.Length, 1, shells.Length - 1);
            Assert.Equal(shells.Take(part.Length), part);

            // エワルド球の近く
            for (int n = 0; n < 5; n++)
            {
                double radius = gMax * (n == 0 ? 0.6 : 5 * n), width = gMax * 0.02;
                var center = RandomDirection(random) * radius;
                Assert.Equal(table.Where(g => g.Length < gMax * 0.8 && Math.Abs((g - center).Length - radius) <= width).Select(g => g.Index).Order(),
                    lattice.NearSphere(center.X, center.Y, center.Z, width, gMax * 0.8, int.MaxValue).Select(p => (p.H, p.K, p.L)).Order());
                // 数の上限: 球面から遠いほうを除き、長さの範囲は狭めない
                double limit = Math.PI * Math.Pow(gMax * 0.8, 2) * width * crystal.Volume; // 幅が半分になる数
                Assert.Equal(table.Where(g => g.Length < gMax * 0.8 && Math.Abs((g - center).Length - radius) <= (int)limit / limit * width / 2).Select(g => g.Index).Order(),
                    lattice.NearSphere(center.X, center.Y, center.Z, width, gMax * 0.8, (int)limit).Select(p => (p.H, p.K, p.L)).Order());
            }

            // 最も近い反射。長さ・角度・使用済みの条件に外れた反射は飛ばして、その次に近いものを返す
            int found = 0;
            for (int n = 0; n < 300; n++)
            {
                double length = gMax * (0.2 + 0.6 * random.NextDouble()), toleranceLength = n % 2 == 0 ? 0.02 : 0.1, cos = Math.Cos(n % 3 == 0 ? 0.02 : 0.15);
                var o = RandomDirection(random) * length;
                double min = length / (1 + toleranceLength), max = length / (1 - toleranceLength);
                var excluded = new HashSet<(int H, int K, int L)>();
                for (int repeat = 0; repeat < 3; repeat++)
                {
                    var expected = table.Where(g => g.Length > min && g.Length < max && (g * o) > cos * g.Length * length && !excluded.Contains(g.Index))
                        .Select(g => (g.Index, Distance2: (g - o).Length2)).DefaultIfEmpty(((0, 0, 0), double.PositiveInfinity)).MinBy(g => g.Item2);
                    bool exists = lattice.TryFindNearest(o.X, o.Y, o.Z, min, max, cos, excluded, out var nearest, out double distance2);
                    Assert.Equal(!double.IsInfinity(expected.Item2), exists);
                    if (!exists) break;
                    Assert.True(Math.Abs(distance2 - expected.Item2) < 1E-10 * gMax * gMax, $"{(nearest.H, nearest.K, nearest.L)} {distance2} / {expected}");
                    excluded.Add((nearest.H, nearest.K, nearest.L));
                    found++;
                }
            }
            Assert.True(found > 50, $"only {found} reflections were found");
        }
    }

    /// <summary>最も近い反射が角度の条件に外れるときは、条件に合う次の反射を返す (以前の Spot ID v2 は、近いほうを選んでから捨てていた)</summary>
    [Fact]
    public void NearestReflectionOutsideTheAngleIsSkipped()
    {
        var crystal = new Crystal((1, 1, 1, Math.PI / 2, Math.PI / 2, Math.PI / 2), 1, "cube", Color.Gray);
        var o = new Vector3DBase(16.90, 12.46, 0);
        Assert.True(new ReciprocalLattice(crystal, false).TryFindNearest(o.X, o.Y, o.Z, o.Length / 1.02, o.Length / 0.98, Math.Cos(0.02), null, out var p, out _));
        Assert.Equal((17, 13, 0), (p.H, p.K, p.L));
    }

    /// <summary>範囲の境界ちょうどの反射は含まない。球の半径より広い幅では、球の中の反射も落とさない</summary>
    [Fact]
    public void BoundariesAndWideShells()
    {
        var lattice = new ReciprocalLattice(new Crystal((1, 1, 1, Math.PI / 2, Math.PI / 2, Math.PI / 2), 1, "cube", Color.Gray), false);
        double one = lattice.InShells([(0.9, 1.1)], 1000, out _).Max(p => p.Length); // 1 nm⁻¹ (丸めを含む)
        Assert.Equal(6, lattice.InShells([(0.5, one * 1.1)], 1000, out _).Length);
        Assert.DoesNotContain(lattice.InShells([(0.5, one), (one, one * 1.1)], 1000, out _), p => p.Length == one);
        var all = lattice.InShells([(0, 6)], 100_000, out _);
        Assert.Equal(all.Count(p => Math.Abs(Math.Sqrt(p.X * p.X + p.Y * p.Y + (p.Z - 1) * (p.Z - 1)) - 1) <= 4), lattice.NearSphere(0, 0, 1, 4, 6, 100_000).Count);
    }
}
