using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261218Cl 追加: ReciPro から核へ移した検索の判定 (CrystalSearch) と結晶の幾何 (CrystalGeometry) の単体試験。AMCSD に依らない人工の格子で確かめる
/// (AMCSD を使う試験は ReciPro.Tests/SearchCrystalsTests.cs)</summary>
public class CrystalSearchTests
{
    static readonly int[][] Orders = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];

    static CrystalSearch.CellQuery Query(double?[] l, double?[] g, bool anyOrder) =>
        new(l[0], l[1], l[2], g[0], g[1], g[2], null, 0.002, 0.2, anyOrder);

    [Fact]
    public void CellMatchesAcceptsEverySignedPermutationOfATriclinicCell()
    {
        var cell = (A: 5.0, B: 6.0, C: 7.0, Alpha: 80.0, Beta: 85.0, Gamma: 95.0);
        double[] l = [cell.A, cell.B, cell.C], g = [cell.Alpha, cell.Beta, cell.Gamma];
        // 軸を 1 本反転すると、その軸を挟む 2 つの角が 180° − θ になる (反転なし・a・b・c の 4 通り。2 本・3 本の反転はこのどれかと同じ)
        bool[][] flips = [[false, false, false], [false, true, true], [true, false, true], [true, true, false]];
        foreach (var o in Orders)
            foreach (var f in flips)
            {
                double?[] ql = [l[o[0]], l[o[1]], l[o[2]]];
                double?[] qg = [.. Enumerable.Range(0, 3).Select(i => (double?)(f[i] ? 180 - g[o[i]] : g[o[i]]))];
                Assert.True(CrystalSearch.CellMatches(Query(ql, qg, true), cell), $"order {string.Join("", o)} flips {string.Join("", f)}");
                var identity = o[0] == 0 && o[1] == 1 && o[2] == 2 && !f[0] && !f[1] && !f[2];
                Assert.Equal(identity, CrystalSearch.CellMatches(Query(ql, qg, false), cell));
            }
    }

    [Theory]
    [InlineData(110, 80, 95)] // α だけの補角 (反転の組にない)
    [InlineData(110, 95, 80)] // α だけの補角と β・γ の入れ替え
    [InlineData(110, 100, 85)] // 3 つとも 180° − θ (軸を 3 本反転しても角は変わらない)
    public void CellMatchesRejectsSupplementsThatNoAxisReversalGives(double alpha, double beta, double gamma)
    {
        // 角どうしが補角にならない格子 (85° と 95° のような組があると、別の反転で当たってしまう)
        var cell = (A: 5.0, B: 6.0, C: 7.0, Alpha: 70.0, Beta: 80.0, Gamma: 95.0);
        Assert.False(CrystalSearch.CellMatches(Query([null, null, null], [alpha, beta, gamma], true), cell));
    }

    [Fact]
    public void CellMatchesFindsTheMonoclinicObtuseAndAcuteBeta()
    {
        var cell = (A: 9.7, B: 8.9, C: 5.2, Alpha: 90.0, Beta: 106.0, Gamma: 90.0);
        Assert.True(CrystalSearch.CellMatches(Query([9.7, 8.9, 5.2], [90, 74, 90], true), cell)); // a か c を反転すると β → 74°
        Assert.False(CrystalSearch.CellMatches(Query([9.7, 8.9, 5.2], [90, 74, 90], false), cell));
        Assert.True(CrystalSearch.CellMatches(Query([5.2, 8.9, 9.7], [90, 106, 90], true), cell)); // a と c の入れ替え
        Assert.False(CrystalSearch.CellMatches(Query([9.7, 8.9, 5.3], [90, 106, 90], true), cell)); // 長さ 2 % の違い (許容 0.2 %)
        Assert.False(CrystalSearch.CellMatches(Query([null, null, null], [90, 106.5, 90], true), cell)); // 角 0.5° の違い (許容 0.2°)
    }

    [Fact]
    public void CellMatchesComparesTheVolumeWithThreeTimesTheLengthTolerance()
    {
        var cell = (A: 5.0, B: 5.0, C: 5.0, Alpha: 90.0, Beta: 90.0, Gamma: 90.0);
        Assert.Equal(125, CrystalSearch.Volume(cell), 9);
        Assert.True(CrystalSearch.CellMatches(new(null, null, null, null, null, null, 125 * 1.0059, 0.002, 0.2, false), cell));
        Assert.False(CrystalSearch.CellMatches(new(null, null, null, null, null, null, 125 * 1.0061, 0.002, 0.2, false), cell));
    }

    [Fact]
    public void FormulaElementsReadsSetsAndRejectsUnknownSymbols()
    {
        static UInt128 set(params int[] z) => z.Aggregate(UInt128.Zero, (s, x) => s | CrystalSearch.Bit(x));
        Assert.Equal(set(20, 12, 6, 8), CrystalSearch.FormulaElements("Ca Mg C2 O6"));
        Assert.Equal(set(12, 26, 14, 8), CrystalSearch.FormulaElements("Mg7.2 Fe0.8 Si4 O16"));
        Assert.Equal(set(8), CrystalSearch.FormulaElements("Si0 O2")); // 係数 0 の元素は含めない
        Assert.Equal(set(20, 6, 8), CrystalSearch.FormulaElements("Ca C O3*9/3")); // 末尾の *9/3 は無視
        Assert.Null(CrystalSearch.FormulaElements("Xx2 O"));
        Assert.Null(CrystalSearch.FormulaElements("ca CO3"));
        Assert.Null(CrystalSearch.FormulaElements(" "));
        Assert.Equal(1, CrystalSearch.ElementNumber("D"));
        Assert.Equal(0, CrystalSearch.ElementNumber("Qq"));
    }

    [Fact]
    public void MatchLinesNeedsEveryQueryLine()
    {
        double[] lines = [4.26, 3.34, 2.46, 2.28, 1.82];
        var m = CrystalSearch.MatchLines([3.35, 1.817], lines, 0.005);
        Assert.NotNull(m);
        Assert.Equal(new[] { 3.34, 1.82 }, m.Value.Lines);
        Assert.Equal((0.01 / 3.35 + 0.003 / 1.817) / 2, m.Value.MeanDeviation, 12);
        Assert.Null(CrystalSearch.MatchLines([3.35, 2.0], lines, 0.005));
        Assert.Null(CrystalSearch.MatchLines([3.35], [], 0.005));
    }

    [Theory]
    [InlineData(1, "triclinic")]
    [InlineData(15, "monoclinic")]
    [InlineData(16, "orthorhombic")]
    [InlineData(167, "trigonal")]
    [InlineData(194, "hexagonal")]
    [InlineData(230, "cubic")]
    [InlineData(0, "unknown")]
    [InlineData(231, "unknown")]
    public void CrystalSystemFollowsTheSpaceGroupNumber(int number, string system) => Assert.Equal(system, CrystalSearch.CrystalSystem(number));

    [Fact]
    public void FourIndexConversionsRoundTrip()
    {
        Assert.Equal((2, -1, -1, 0), CrystalGeometry.AxisTo4((1, 0, 0)));
        Assert.Equal((1, 1, -2, 0), CrystalGeometry.AxisTo4((1, 1, 0)));
        Assert.Equal((0, 0, 0, 1), CrystalGeometry.AxisTo4((0, 0, 1)));
        foreach (var d in new[] { (1, 0, 0), (1, 1, 0), (2, 1, 3), (-1, 2, 0) })
        {
            var (u, v, t, w) = CrystalGeometry.AxisTo4(d);
            Assert.Equal(d, CrystalGeometry.AxisFrom4((u, v, t, w)).Value);
        }
        Assert.Null(CrystalGeometry.AxisFrom4((1, 0, 0, 0)));
        Assert.Equal((1, 0, -1, 1), CrystalGeometry.PlaneTo4((1, 0, 1)));
        Assert.Null(CrystalGeometry.PlaneFrom4((1, 0, 0, 1)));
        Assert.Equal((1, 0, 1), CrystalGeometry.PlaneFrom4((1, 0, -1, 1)).Value);
    }

    [Fact]
    public void CrossReducesToTheSmallestIntegers()
    {
        Assert.Equal((0, 0, 1), CrystalGeometry.Cross((1, 0, 0), (0, 1, 0)));
        Assert.Equal((0, 0, 1), CrystalGeometry.Cross((2, 0, 0), (0, 3, 0)));
        Assert.Equal((1, -1, 1), CrystalGeometry.Cross((1, 1, 0), (0, 1, 1)));
        Assert.Equal((0, 0, 0), CrystalGeometry.Cross((1, 1, 1), (2, 2, 2)));
    }
}
