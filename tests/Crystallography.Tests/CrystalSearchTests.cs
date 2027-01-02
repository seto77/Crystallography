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

    #region 261218Cl 追加 (codex2 a4 §1.3・§1.5): 核の公開の関数として保証する性質

    // 261230Cl 変更前: 呼び出しが 1 か所だけなので、Carbonate に展開した
    //static int Series(int spaceGroupNumber)
    //{
    //    for (var i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
    //        if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == spaceGroupNumber) return i;
    //    throw new InvalidOperationException();
    //}

    /// <summary>a = 5 Å の立方の P1 に C を 1 つ、C–O 1.28 Å・120° の O を 3 つ。2 つの O は負の座標 (周期の境界の向こう側) に置き、単位胞の中へ寄せた座標で渡す</summary>
    static Crystal Carbonate(double carbonOccupancy = 1, string carbonLabel = "C1")
    {
        const double a = 0.5, d = 1.28 / 5; // nm、分率の長さ
        var cell = (a, a, a, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        //var sym = Series(1); // 261230Cl 変更前
        var sym = Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupNumber == 1); // 261230Cl 変更
        var dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell);
        Atoms atom(string label, int z, double x, double y, double occ) =>
            new(label, z, 0, 0, null, sym, new Vector3DBase(x - Math.Floor(x), y - Math.Floor(y), 0), new Vector3DBase(0, 0, 0), occ, 0, dsf);
        var atoms = new[]
        {
            atom(carbonLabel, 6, 0, 0, carbonOccupancy),
            atom("O1", 8, d, 0, 1),
            atom("O2", 8, -d / 2, d * Math.Sqrt(3) / 2, 1),
            atom("O3", 8, -d / 2, -d * Math.Sqrt(3) / 2, 1),
        };
        return new Crystal(cell, null, sym, "CO3 test", System.Drawing.Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    [Fact]
    public void GroupSearchFindsACarbonateAcrossThePeriodicBoundary()
    {
        var co3 = CrystalGroupSearch.FindNamed("co3");
        Assert.NotNull(co3);
        var (assessed, m) = CrystalGroupSearch.Evaluate(Carbonate(), co3);
        Assert.True(assessed);
        Assert.NotNull(m);
        Assert.Equal(1, m.Value.Sites);
        Assert.Equal(["C1"], m.Value.Labels);
        Assert.Equal(1.28, m.Value.MinDistance, 9);
        Assert.Equal(1.28, m.Value.MaxDistance, 9);
        Assert.Equal(0, m.Value.PartialSites);

        var (a2, linked) = CrystalGroupSearch.Evaluate(Carbonate(), co3, connect: true);
        Assert.True(a2);
        Assert.Equal([0], linked.Value.Bridges); // 孤立した CO3
        Assert.Equal(1, linked.Value.IsolatedSites);

        Assert.Null(CrystalGroupSearch.Evaluate(Carbonate(), CrystalGroupSearch.FindNamed("NO3")).Match); // N が無い
        Assert.Null(CrystalGroupSearch.Evaluate(Carbonate(), co3 with { Max = 1.20, NextMin = 1.20 }).Match); // 距離の上限より遠い
    }

    [Fact]
    public void GroupSearchSkipsZeroOccupancyAndKeepsNullLabels()
    {
        var co3 = CrystalGroupSearch.FindNamed("CO3");
        var (assessed, m) = CrystalGroupSearch.Evaluate(Carbonate(carbonOccupancy: 0), co3);
        Assert.True(assessed);
        Assert.Null(m);
        var (_, partial) = CrystalGroupSearch.Evaluate(Carbonate(carbonOccupancy: 0.5), co3);
        Assert.Equal(1, partial.Value.PartialSites);
        Assert.True(partial.Value.PartialOnly);
        var (_, unlabeled) = CrystalGroupSearch.Evaluate(Carbonate(carbonLabel: null), co3);
        Assert.Equal(1, unlabeled.Value.Sites);
        Assert.Equal(new string[] { null }, unlabeled.Value.Labels);
        Assert.Equal((false, (GroupMatch?)null), CrystalGroupSearch.Evaluate(null, co3));
    }

    [Fact]
    public void PublicEntryPointsRejectMeaninglessInput()
    {
        Assert.Throws<NotSupportedException>(() => ((IList<GroupRule>)CrystalGroupSearch.Named)[0] = CrystalGroupSearch.TetrahedralAl);
        Assert.Throws<ArgumentOutOfRangeException>(() => CrystalGroupSearch.Evaluate(Carbonate(), new GroupRule("X", 6, 8, 0, 1, 2)));
        Assert.Throws<ArgumentException>(() => CrystalSearch.MatchLines([], [1.0], 0.01));
        Assert.Throws<ArgumentException>(() => CrystalSearch.MatchLines([0.0], [1.0], 0.01));
        Assert.Throws<ArgumentException>(() => CrystalSearch.MatchLines([double.NaN], [1.0], 0.01));
        Assert.Null(CrystalSearch.MatchLines([1.0], null, 0.01));
        Assert.Null(CrystalSearch.FormulaElements(null));
        Assert.Equal(0, CrystalSearch.ElementNumber(null));
    }

    [Fact]
    public void PowderPatternAndSpotIndexingLeaveTheCrystalUnchanged()
    {
        var c = Carbonate();
        c.SetPlanes(1.0, 0.2, true, true, false, false, HorizontalAxis.d, 0, 0.1, 100);
        var before = c.Plane.Select(p => (p.h, p.k, p.l, p.d)).ToArray();
        Assert.NotEmpty(before);

        var r = PowderPattern.Compute(c, WaveSource.Xray, PowderPattern.CuKa1Nm, 0.1);
        Assert.NotEmpty(r.Peaks);
        Assert.Equal(before, c.Plane.Select(p => (p.h, p.k, p.l, p.d)).ToArray());

        var g1 = CrystalGeometry.G(c, (1, 0, 0)); // d = 5 Å の 2 つの斑点 (100)・(010)、角 90°
        var s = SpotIndexing.Search(c, 5, 5, 90, 0.01, 1);
        Assert.Contains(s, x => x.Zone == (0, 0, 1) || x.Zone == (0, 0, -1));
        Assert.Equal(before, c.Plane.Select(p => (p.h, p.k, p.l, p.d)).ToArray());
        Assert.Equal(5, 10 / g1.Length, 9); // d(100) = 10 / |g| [1/nm] = 5 Å
    }

    [Fact]
    public void ZoneAxisSearchLeavesThePlanesUnchanged() // 270102Cl 追加
    {
        var c = Carbonate();
        c.SetPlanes(1.0, 0.2, true, true, false, false, HorizontalAxis.d, 0, 0.1, 100);
        var before = c.Plane;
        // (100)・(010) は d = 0.5 nm、角 90°: 波長 0.0025 nm、カメラ長 1000 mm で 5 mm
        var photo = new PhotoInformation(5, 5, 0, Math.PI / 2, 0.03, 0.03, 0.03, 0.05, 0, 0, 0, 0, false, 0.0025, 1000);
        var found = FindZoneAxis.GetZoneAxis(c, photo, true);
        Assert.NotEmpty(found);
        Assert.All(found, z => Assert.Same(c, z.Phase));
        Assert.Same(before, c.Plane);
    }

    [Fact]
    public void ZoneAxisSearchMakesTheAxes() // 270102Cl 追加: 軸 (SetAxis) の無い結晶でも候補が出る
    {
        var c = new Crystal { A = 0.5, B = 0.5, C = 0.5, Alpha = Math.PI / 2, Beta = Math.PI / 2, Gamma = Math.PI / 2 };
        Assert.Null(c.A_Star);
        var found = FindZoneAxis.GetZoneAxis(c, new PhotoInformation(5, 5, 0, Math.PI / 2, 0.03, 0.03, 0.03, 0.05, 0, 0, 0, 0, false, 0.0025, 1000), true);
        Assert.NotEmpty(found);
        Assert.All(found, z => Assert.Equal(Math.PI / 2, z.Theta, 9));
    }

    [Fact]
    public void AngleAndRepeatFollowTheLattice()
    {
        var c = Carbonate();
        Assert.Equal(180, CrystalGeometry.AngleDeg(CrystalGeometry.G(c, (1, 0, 0)), CrystalGeometry.G(c, (-1, 0, 0))), 9);
        Assert.Equal(90, CrystalGeometry.AngleDeg(CrystalGeometry.G(c, (1, 0, 0)), CrystalGeometry.G(c, (0, 1, 0))), 9);
        Assert.True(double.IsNaN(CrystalGeometry.AngleDeg(CrystalGeometry.G(c, (0, 0, 0)), CrystalGeometry.G(c, (1, 0, 0)))));
        Assert.Equal(0.5 * Math.Sqrt(2), CrystalGeometry.RepeatNm(c, (2, 2, 0)), 9); // P: 約してから a√2
        Assert.Null(CrystalGeometry.ExtinctionRule(c, (1, 0, 0))); // P1 に消滅則は無い
    }
    #endregion
}
