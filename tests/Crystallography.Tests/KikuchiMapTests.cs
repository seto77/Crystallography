using System;
using System.Linq;
using Crystallography;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261218Cl 追加: 菊池図の幾何 (KikuchiMap) の試験。設計の査読 = .project-guidance/reports/codex2_261218_mcp_stereo_traj/a4.md §7。
/// 線の判定には、標本化に使った式 (小円の媒介変数) とは別の内積の式 n·d̂ を使う</summary>
public class KikuchiMapTests(ITestOutputHelper output)
{
    static readonly double Lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(200);

    static Crystal Si() => ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();

    static Matrix3D Rot(Crystal c, (int, int, int) zone, (int, int, int) up) => CrystalOrientation.FromZoneAxis(c, zone, up).Rotation;

    /// <summary>スクリーンの点 (X, Y) へ進む電子の単位の向き</summary>
    static Vector3DBase Dir((double X, double Y) p) => Vector3DBase.Normarize(new Vector3DBase(p.X, p.Y, -1));

    /// <summary>codex2 a4 §2.2 の符号の例: 立方晶 [001]・上 (100) で [016] は右 (X = 1/6)、[106] は下、[0 −1 6] は左。(0 6 −1) の跡は X = 1/6 の直線</summary>
    [Fact]
    public void ZoneProjection_SignMatchesTheSaedPicture()
    {
        var c = Si();
        var rot = Rot(c, (0, 0, 1), (1, 0, 0));
        (double X, double Y) P((int, int, int) z) => KikuchiMap.ProjectZone(rot * CrystalGeometry.R(c, z))!.Value;
        var p016 = P((0, 1, 6)); var p106 = P((1, 0, 6)); var p0m16 = P((0, -1, 6)); var p001 = P((0, 0, 1));
        output.WriteLine($"[001] {p001}, [016] {p016}, [106] {p106}, [0-16] {p0m16}");
        Assert.Equal(0, p001.X, 12); Assert.Equal(0, p001.Y, 12);
        Assert.Equal(1.0 / 6, p016.X, 12); Assert.Equal(0, p016.Y, 12);
        Assert.Equal(0, p106.X, 12); Assert.Equal(-1.0 / 6, p106.Y, 12);
        Assert.Equal(-1.0 / 6, p0m16.X, 12); Assert.Equal(0, p0m16.Y, 12);
        // (0 6 −1) の跡: n_x X + n_y Y − n_z = 0 は X = 1/6 の直線
        var n = Vector3DBase.Normarize(rot * CrystalGeometry.G(c, (0, 6, -1)));
        foreach (var y in new[] { -0.1, 0, 0.13 })
            Assert.Equal(0, n.X * (1.0 / 6) + n.Y * y - n.Z, 12);
    }

    /// <summary>跡の点は n·d̂ = 0、縁の点は n·d̂ = ±sin θ_B (球面上で幅 2θ_B)。晶帯軸の点を、そこを通るとした帯の跡が通る。g と −g は 1 本。
    /// 図の中の点だけ。晶帯軸でない向き (任意の回転) でも</summary>
    [Theory]
    [InlineData(0, 0, 1, 1, 0, 0, 10, 0)]
    [InlineData(1, 1, 0, 0, 0, 1, 15, 0)]
    [InlineData(0, 0, 1, 1, 0, 0, 30, 1)] // 任意の回転を足す
    public void LinesSatisfyTheirEquations(int u, int v, int w, int h, int k, int l, double field, int extraRotation)
    {
        var c = Si();
        var rot = Rot(c, (u, v, w), (h, k, l));
        if (extraRotation == 1) rot = Matrix3D.Rot(new Vector3DBase(0.3, -0.5, 0.8).Normarize(), 0.21) * rot;
        var r = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, field, MaxFamilies: 0));
        Assert.NotEmpty(r.Bands);
        Assert.Equal(r.Bands.Length, r.Bands.Select(b => b.Index).Distinct().Count());
        Assert.DoesNotContain(r.Bands, b => r.Bands.Any(o => o.Index == (-b.Index.H, -b.Index.K, -b.Index.L)));
        double worstTrace = 0, worstEdge = 0;
        foreach (var b in r.Bands)
        {
            var s = Math.Sin(b.BraggRad);
            Assert.Equal(Lambda * b.GNmInv / 2, s, 12);
            foreach (var pts in b.Trace) foreach (var p in pts) worstTrace = Math.Max(worstTrace, Math.Abs(b.Normal * Dir(p)));
            foreach (var pts in b.PlusEdge) foreach (var p in pts) worstEdge = Math.Max(worstEdge, Math.Abs(b.Normal * Dir(p) - s));
            foreach (var pts in b.MinusEdge) foreach (var p in pts) worstEdge = Math.Max(worstEdge, Math.Abs(b.Normal * Dir(p) + s));
            foreach (var p in b.Trace.Concat(b.PlusEdge).Concat(b.MinusEdge).SelectMany(x => x))
                Assert.True(Math.Abs(p.X) <= r.Tan * (1 + 1e-9) && Math.Abs(p.Y) <= r.Tan * (1 + 1e-9), $"図の外の点 {p}");
            Assert.Equal(b.VisibleEdges, (b.PlusEdge.Count > 0 ? 1 : 0) + (b.MinusEdge.Count > 0 ? 1 : 0));
        }
        output.WriteLine($"bands {r.Bands.Length}, zones {r.Zones.Length}; max|n·d| on traces {worstTrace:e2}, max edge error {worstEdge:e2}");
        Assert.True(worstTrace < 1e-12 && worstEdge < 1e-12);
        foreach (var z in r.Zones)
            foreach (var hkl in z.Bands)
            {
                var b = r.Bands.Single(x => x.Index == hkl);
                Assert.Equal(0, hkl.H * z.Index.U + hkl.K * z.Index.V + hkl.L * z.Index.W);
                Assert.True(Math.Abs(b.Normal * Dir((z.X, z.Y))) < 1e-12, $"{hkl} の跡が [{z.Index}] を通らない");
            }
    }

    /// <summary>Si (Fd-3m): (200) は消滅則で禁制なので帯に無く、(400) は残る。(400) と (800) は同じ跡で幅が違う。跡の数は晶帯軸で 1 本と数える</summary>
    [Fact]
    public void HigherOrdersShareTheTraceButNotTheWidth()
    {
        var c = Si();
        var r = KikuchiMap.Compute(c, Rot(c, (0, 0, 1), (1, 0, 0)), new KikuchiMap.Options(Lambda, 10, GMaxNmInv: 16, MaxFamilies: 0, Weight: KikuchiMap.Weighting.Geometry, MaxBands: 2000, CenterZone: (0, 0, 1)));
        Assert.DoesNotContain(r.Bands, b => b.Index == (2, 0, 0));
        var b400 = r.Bands.Single(b => b.Index == (4, 0, 0));
        var b800 = r.Bands.Single(b => b.Index == (8, 0, 0));
        Assert.Equal(b400.TraceIndex, b800.TraceIndex);
        Assert.Equal((1, 0, 0), b400.TraceIndex);
        Assert.Equal(2, b800.BraggRad / b400.BraggRad, 2);
        var center = r.Zones.Single(z => z.Kind == "center");
        Assert.Equal(center.Traces.Length, center.Traces.Distinct().Count());
        Assert.True(center.Bands.Length > center.Traces.Length, "高次の帯が跡を共有していない");
        output.WriteLine($"[001] traces {center.Traces.Length}, bands {center.Bands.Length}");
    }

    /// <summary>運動学: |F|² の大きい族から並び、相対値の最大は 1。幾何: |F|² を持たず |g| の小さい族から。どちらも結晶の VectorOfG を書き換えない</summary>
    [Fact]
    public void Weighting_OrdersFamiliesAndLeavesTheCrystalAlone()
    {
        var c = Si();
        c.SetVectorOfG(0.05, 10, WaveSource.Electron);
        var before = c.VectorOfG;
        var rot = Rot(c, (1, 1, 0), (0, 0, 1));
        var kin = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 15, MaxFamilies: 6));
        var geo = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 15, MaxFamilies: 6, Weight: KikuchiMap.Weighting.Geometry));
        Assert.Same(before, c.VectorOfG);
        var famKin = kin.Bands.Select(b => (b.Family, b.F2!.Value)).Distinct().ToList();
        Assert.Equal(6, famKin.Count);
        for (int i = 1; i < famKin.Count; i++) Assert.True(famKin[i - 1].Value >= famKin[i].Value);
        Assert.Equal(1.0, kin.Bands.Max(b => b.RelativeF2!.Value), 12);
        Assert.All(geo.Bands, b => Assert.Null(b.F2));
        var famGeo = geo.Bands.GroupBy(b => b.Family).Select(g => g.Min(b => b.GNmInv)).ToList();
        for (int i = 1; i < famGeo.Count; i++) Assert.True(famGeo[i - 1] <= famGeo[i] + 1e-12);
        output.WriteLine("kinematical: " + string.Join(", ", famKin.Select(f => $"{f.Family}:{f.Value:0.#}")));
        output.WriteLine("geometry: " + string.Join(", ", geo.Bands.Select(b => b.Family).Distinct()));
    }

    /// <summary>幾何の重みは原子の位置を使わない: 原子を抜いた結晶でも同じ帯・同じ晶帯軸 (by_origin で原子の情報が漏れない)</summary>
    [Fact]
    public void GeometryWeighting_DoesNotDependOnAtoms()
    {
        var c = Si();
        var rot = Rot(c, (1, 1, 2), (1, 1, -1));
        var o = new KikuchiMap.Options(Lambda, 20, MaxFamilies: 10, Weight: KikuchiMap.Weighting.Geometry, CenterZone: (1, 1, 2));
        var a = KikuchiMap.Compute(c, rot, o);
        var empty = Si();
        empty.Atoms = [];
        var b = KikuchiMap.Compute(empty, rot, o);
        Assert.Equal(a.Bands.Select(x => x.Index), b.Bands.Select(x => x.Index));
        Assert.Equal(a.Zones.Select(x => (x.Index, x.Kind)), b.Zones.Select(x => (x.Index, x.Kind)));
    }

    /// <summary>中心と共通の面: [001] の図で、近くの晶帯軸と中心の両方を含む面と、その跡を持つ帯</summary>
    [Fact]
    public void CommonPlaneWithTheCenter()
    {
        var c = Si();
        var r = KikuchiMap.Compute(c, Rot(c, (0, 0, 1), (1, 0, 0)), new KikuchiMap.Options(Lambda, 20, MaxFamilies: 8, CenterZone: (0, 0, 1), RequestedZones: [(0, 1, 6), (1, 1, 6)]));
        var z016 = r.Zones.Single(z => z.Index == (0, 1, 6));
        Assert.Equal("requested", z016.Kind);
        Assert.Equal((1, 0, 0), z016.CommonPlane);
        Assert.All(z016.CommonBands, b => Assert.Equal((1, 0, 0), KikuchiMap.Canonical(KikuchiMap.Reduce(b))));
        Assert.Equal(Math.Atan(1.0 / 6) * 180 / Math.PI, z016.AngleFromCenterDeg, 9);
        Assert.Equal(0, z016.AzimuthDeg!.Value, 9);
        var z116 = r.Zones.Single(z => z.Index == (1, 1, 6));
        Assert.Equal((1, -1, 0), z116.CommonPlane);
        foreach (var z in r.Zones.Where(z => z.Kind is "intersection")) Assert.True(z.Traces.Length >= 2);
        foreach (var z in r.Zones.Where(z => z.Kind is "along_center_trace")) Assert.Equal(z.CommonPlane, z.Traces.Single());
        output.WriteLine(string.Join("\n", r.Zones.Select(z => $"{z.Kind} [{z.Index}] {z.AngleFromCenterDeg:0.##}° az {z.AzimuthDeg:0.#} traces {z.Traces.Length} common {z.CommonPlane}")));
    }

    /// <summary>codex2 a5 §1-2: 指定の晶帯軸は黙って落とさず、向きも取り違えない。[001] の図で、[1 0 0] は画面と平行 (座標なし・90°)、
    /// [0 0 −1] は中心の項に付き (反対の向き)、[0 1 −6] は反対の [0 −1 6] (X = −1/6) を描いて、指定の指数と反対を描いた印を残す</summary>
    [Fact]
    public void RequestedZones_AreNeverDroppedOrSilentlyReversed()
    {
        var c = Si();
        var r = KikuchiMap.Compute(c, Rot(c, (0, 0, 1), (1, 0, 0)), new KikuchiMap.Options(Lambda, 10, CenterZone: (0, 0, 1), RequestedZones: [(1, 0, 0), (0, 0, -1), (0, 1, -6), (0, 2, 12)]));
        var z100 = r.Zones.Single(z => z.Requested == (1, 0, 0));
        Assert.True(double.IsNaN(z100.X) && double.IsNaN(z100.Y));
        Assert.False(z100.InFrame); Assert.False(z100.AntipodeUsed);
        Assert.Equal(90, z100.AngleFromCenterDeg, 12);
        Assert.Equal((1, 0, 0), z100.Index);
        var center = r.Zones.Single(z => z.Kind == "center");
        Assert.Equal((0, 0, -1), center.Requested); Assert.True(center.AntipodeUsed); Assert.Equal((0, 0, 1), center.Index);
        var zr = r.Zones.Single(z => z.Requested == (0, 1, -6));
        Assert.Equal((0, -1, 6), zr.Index); Assert.True(zr.AntipodeUsed);
        Assert.Equal(-1.0 / 6, zr.X, 12);
        // [0 2 12] は [0 1 6] と同じ軸: 一つの項 (先に来た指定の指数は変えない)。向きは同じなので反対の印は無い
        var z016 = r.Zones.Single(z => z.Index == (0, 1, 6));
        Assert.Equal((0, 2, 12), z016.Requested); Assert.False(z016.AntipodeUsed);
        Assert.Equal(r.Zones.Length, r.Zones.Select(z => KikuchiMap.Canonical(z.Index)).Distinct().Count());
    }

    /// <summary>codex2 a5 §1-2: MaxBands は最初の族にも効く (族の途中では切らない)</summary>
    [Fact]
    public void MaxBands_AppliesToTheFirstFamilyToo()
    {
        var c = Si();
        var rot = Rot(c, (1, 1, 0), (0, 0, 1));
        var all = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 20, MaxFamilies: 0));
        var sizes = all.Bands.GroupBy(b => b.Family).Select(g => g.Count()).ToList();
        Assert.True(sizes.Count >= 2 && sizes[0] >= 2);
        var none = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 20, MaxFamilies: 0, MaxBands: sizes[0] - 1));
        Assert.Empty(none.Bands); Assert.True(none.BandsTruncated); Assert.Equal(0, none.SelectedFamilies);
        var one = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 20, MaxFamilies: 0, MaxBands: sizes[0] + sizes[1] - 1));
        Assert.Equal(sizes[0], one.Bands.Length); Assert.True(one.BandsTruncated); Assert.Equal(1, one.SelectedFamilies);
    }

    /// <summary>可視の弧の取りこぼしが無い: 小円 n·d = s を、Intervals とは別の媒介変数 (別の基底・密な等分) で走査し、図に入る点があるか・入る弧の長さの割合を比べる。
    /// 四隅だけに届く小円・片側の縁だけ入る小円も含めるため、向きはばらばらに多数取る。Si [001] ±10° に届く族が {220}{400}{331}{511} (四隅だけの {331} を含む) であることも</summary>
    [Fact]
    public void VisibleArcs_MatchAnIndependentDenseScan()
    {
        var rnd = new Random(261218);
        const int M = 20000;
        int checkedCircles = 0, partial = 0;
        foreach (var T in new[] { Math.Tan(10 * Math.PI / 180), Math.Tan(30 * Math.PI / 180) })
            for (int trial = 0; trial < 1500; trial++)
            {
                var n = Vector3DBase.Normarize(new Vector3DBase(rnd.NextDouble() * 2 - 1, rnd.NextDouble() * 2 - 1, rnd.NextDouble() * 2 - 1));
                double s = trial % 3 == 0 ? 0 : (rnd.NextDouble() * 2 - 1) * 0.05;
                // 別の基底: n に直交する任意の 2 つ (Intervals の Basis とは違う種のベクトルから)
                var t = Math.Abs(n.X) < 0.6 ? new Vector3DBase(1, 0, 0) : new Vector3DBase(0, 1, 0);
                var e1 = Vector3DBase.Normarize(t - (t * n) * n); var e2 = n.Cross(e1);
                double cc = Math.Sqrt(1 - s * s); int inside = 0;
                for (int i = 0; i < M; i++)
                {
                    var (sn, cs) = Math.SinCos(2 * Math.PI * (i + 0.5) / M);
                    var d = s * n + cc * (cs * e1 + sn * e2);
                    if (d.Z < 0 && Math.Abs(d.X) <= -T * d.Z && Math.Abs(d.Y) <= -T * d.Z) inside++;
                }
                var iv = KikuchiMap.Intervals(n, s, T);
                double frac = iv.Sum(x => x.B - x.A) / (2 * Math.PI);
                Assert.True(Math.Abs(frac - (double)inside / M) <= 2.0 / M + 1e-9, $"n {n}, s {s}: 弧の割合 {frac} と走査 {(double)inside / M}");
                if (inside > 0) { checkedCircles++; if (inside < M / 50) partial++; }
            }
        output.WriteLine($"図に入る小円 {checkedCircles} 個 (うち短い弧 {partial} 個)");
        Assert.True(checkedCircles > 100 && partial > 5);

        var c = Si();
        var r = KikuchiMap.Compute(c, Rot(c, (0, 0, 1), (1, 0, 0)), new KikuchiMap.Options(Lambda, 10));
        Assert.Equal(new[] { (2, 2, 0), (3, 3, 1), (4, 0, 0), (5, 1, 1) }, r.Bands.Select(b => b.Family).Distinct().OrderBy(f => f));
        // {331} は四隅だけ: その線の点はどれも |X|・|Y| とも 0.5 T を超える
        Assert.All(r.Bands.Where(b => b.Family == (3, 3, 1)).SelectMany(b => b.Trace.Concat(b.PlusEdge).Concat(b.MinusEdge)).SelectMany(x => x),
            p => Assert.True(Math.Abs(p.X) > 0.5 * r.Tan && Math.Abs(p.Y) > 0.5 * r.Tan, $"{p}"));
    }

    /// <summary>三斜晶 (非直交・P1): 晶帯則 (整数) で晶帯軸に属するとした帯の跡は、投影した晶帯軸の点を通る</summary>
    [Fact]
    public void Triclinic_ZoneLawAgreesWithTheProjection()
    {
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1);
        var cell = (0.42, 0.53, 0.61, 80 * Math.PI / 180, 97 * Math.PI / 180, 108 * Math.PI / 180);
        var c = new Crystal(cell, null, sym, "P1", System.Drawing.Color.Gray, new Matrix3D(), [], ("", "", "", ""), []);
        var rot = Matrix3D.Rot(new Vector3DBase(0.2, 0.7, -0.4).Normarize(), 0.37) * Rot(c, (1, 2, 3), (1, 0, 0));
        var r = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 25, GMaxNmInv: 6, MaxFamilies: 0, Weight: KikuchiMap.Weighting.Geometry, MaxBands: 5000, CenterZone: (1, 2, 3)));
        Assert.NotEmpty(r.Bands);
        int pairs = 0;
        foreach (var z in r.Zones.Where(z => !double.IsNaN(z.X)))
            foreach (var hkl in z.Bands)
            {
                var b = r.Bands.Single(x => x.Index == hkl);
                Assert.True(Math.Abs(b.Normal * Dir((z.X, z.Y))) < 1e-12, $"{hkl} の跡が [{z.Index}] を通らない");
                pairs++;
            }
        output.WriteLine($"bands {r.Bands.Length}, zones {r.Zones.Length}, 晶帯軸と帯の組 {pairs}");
        Assert.True(pairs > 10);
    }

    /// <summary>候補が 0 件 (g_max が最小の |g| より小さい) と、運動学で構造因子が全部 0 (原子なし) のとき: 例外にならず帯は空、中心の晶帯軸は返る</summary>
    [Fact]
    public void NoCandidates_AndAllStructureFactorsZero()
    {
        var c = Si();
        var rot = Rot(c, (0, 0, 1), (1, 0, 0));
        var tiny = KikuchiMap.Compute(c, rot, new KikuchiMap.Options(Lambda, 10, GMaxNmInv: 1, CenterZone: (0, 0, 1)));
        Assert.Empty(tiny.Bands); Assert.Equal(0, tiny.CandidateFamilies);
        Assert.Single(tiny.Zones, z => z.Kind == "center");
        var empty = Si(); empty.Atoms = [];
        var zero = KikuchiMap.Compute(empty, rot, new KikuchiMap.Options(Lambda, 10, CenterZone: (0, 0, 1)));
        Assert.Empty(zero.Bands); Assert.Equal(0, zero.CandidateFamilies); Assert.Equal(0, zero.MaxF2);
        Assert.Single(zero.Zones, z => z.Kind == "center");
    }
}
