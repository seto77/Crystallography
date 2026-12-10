using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261210Cl 新規 (作者の判断 (1)〜(3)、12-10): STEM の基底の要約 (<see cref="StemBasisSummary"/>)、HOLZ を両側に入れる基底 (Friedel の閉包)、
/// TDS の検出器の核の選択 (局所 / 中点)。研究の経緯は .project-guidance の results_261209.md §4 (l)〜(t)</summary>
[Collection("Bethe global settings")]
public class StemBasisTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.010;

    /// <summary>BetheBench と同じ形の入射方向 (収束角の 1.05 倍の正方格子)</summary>
    private static Vector3DBase[] Directions(int div)
    {
        var sin = Math.Sin(Conv * 1.05);
        var dirs = new Vector3DBase[div * div];
        for (int h = 0; h < div; h++)
            for (int w = 0; w < div; w++)
            {
                double x = (w - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin, y = -(h - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin;
                dirs[h * div + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
            }
        return dirs;
    }

    /// <summary>4H-SiC (P6₃mc、a = 3.073 Å、c = 10.053 Å)。[0001] の層の間隔 1/c ≈ 1.0 nm⁻¹ がエワルドの殻の窓より狭い (同じ (h,k) の列の層が窓に 2 つ以上入る)</summary>
    private const string SiC4HCifText = """
data_SiC_4H
_chemical_name_common 'SiC 4H'
_cell_length_a 3.0730
_cell_length_b 3.0730
_cell_length_c 10.053
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_symmetry_space_group_name_H-M 'P 63 m c'
_symmetry_Int_Tables_number 186
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
Si1 Si 0 0 0 0.5
Si2 Si 0.333333 0.666667 0.25 0.5
C1 C 0 0 0.1875 0.5
C2 C 0.333333 0.666667 0.4375 0.5
""";

    /// <summary>Si (既定) または <paramref name="cif"/> の結晶、200 kV、2×2 画素の STEM。結果と、計算に使ったビーム (<see cref="BetheMethod.StemBeams"/>) を返す</summary>
    // 261210Cl 旧シグネチャ: Run(int n, double[] thicknesses, double inner, double outer, Matrix3D rot = null, int div = 3, bool? holzBothSides = false, StemTdsKernel? tdsKernel = StemTdsKernel.Local)
    // 261210Cl 旧シグネチャ: Run(int n, double[] thicknesses, double inner, double outer, Matrix3D rot = null, int div = 3, bool? holzBothSides = false, StemTdsKernel? tdsKernel = StemTdsKernel.Local, string cif = null)
    //  261210Cl 変更: holzTotal = 両側の本数の規則 (StemHolzTotalForTest。既定 false = 公称の N 本を閉じる旧の両側。環境変数に左右されないよう明示する)
    private static (StemSimulationResult Result, BetheMethod.Beam[] Beams) Run(int n, double[] thicknesses, double inner, double outer,
        Matrix3D rot = null, int div = 3, bool? holzBothSides = false, StemTdsKernel? tdsKernel = StemTdsKernel.Local, string cif = null, bool? holzTotal = false)
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(cif ?? StemDepthPhaseTests.SiCifText).ToCrystal();
        rot ??= new Matrix3D();
        crystal.RotationMatrix = rot;
        var bethe = new BetheMethod(crystal) { StemHolzTotalForTest = holzTotal }; // 261210Cl 変更: 本数の規則
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (s, e) => { error = e.Error; done.Set(); };
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null); // 完了通知をスレッドプールへ
        try
        {
            bethe.RunSTEM(n, KV, 5e5, 3, 2.0, new System.Drawing.Size(2, 2), 0.1, 0, rot, thicknesses, [0.0], Directions(div), Conv, inner, outer,
                holzBothSides: holzBothSides, tdsKernel: tdsKernel);
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "STEM が終わらない");
        Assert.True(error is null, error?.ToString());
        return (bethe.ResultStem, bethe.StemBeams);
    }

    private static double MaxRelDiff(double[] a, double[] b)
    {
        double diff = 0, scale = 0;
        for (int i = 0; i < a.Length; i++)
        {
            diff = Math.Max(diff, Math.Abs(a[i] - b[i]));
            scale = Math.Max(scale, Math.Max(Math.Abs(a[i]), Math.Abs(b[i])));
        }
        return scale > 0 ? diff / scale : diff;
    }

    /// <summary>Si [001] の既定の N80 (ZOLZ だけ): 要約は晶帯軸 [0 0 1]・l=0 の 1 層・本数は使ったビームの数・環の本数はビームから数え直した数と同じ</summary>
    [Fact]
    public void DefaultBasis_OnZoneAxis_IsSummarizedFromTheBeamsUsed()
    {
        double inner = 0.085, outer = 0.120;
        var (r, beams) = Run(80, [0.0], inner, outer);
        var s = r.Basis;
        Assert.NotNull(s);
        output.WriteLine(s.DetailText);
        Assert.Equal(80, s.RequestedBeams);
        Assert.Equal(beams.Length, s.BeamCount);
        Assert.Equal<(int, int, int)?>((0, 0, 1), s.ZoneAxis);
        Assert.False(s.HolzBothSides);
        Assert.Equal(StemTdsKernel.Local, s.TdsKernel);
        var layer = Assert.Single(s.Layers);
        Assert.Equal(0, layer.L);
        Assert.Equal(s.BeamCount, layer.Count);
        Assert.Equal(0.0, layer.MinInPlane, 9); // 直進のビーム
        // 環の本数: 面内の |g| が [sin(inner)/λ, sin(outer)/λ) にあるビーム (正入射なので面内 = xy)
        double lam = UniversalConstants.Convert.EnergyToElectronWaveLength(KV), gIn = Math.Sin(inner) / lam, gOut = Math.Sin(outer) / lam;
        int ring = beams.Count(b => Math.Sqrt(b.Vec.X * b.Vec.X + b.Vec.Y * b.Vec.Y) is var g && g >= gIn && g < gOut);
        Assert.Equal(ring, s.RingBeams);
        Assert.Equal(0, s.RingHolzBeams);
        // Assert.Equal($"Beams: {s.BeamCount} (l=0: {s.BeamCount})", s.ShortText); // 261211Cl 変更前
        Assert.Equal($"Beams: {s.BeamCount} (l=0: {s.BeamCount}), HOLZ one side", s.ShortText); // 261211Cl 変更: 既定が両側になり、片側 (この試験は明示) に句が付く
    }

    /// <summary>261211Cl 追加 (作者の判断 12-11): RunSTEM の既定 (holzBothSides = null) は規則つき両側。要約の短い句には既定の基底の句を足さない</summary>
    [Fact]
    public void DefaultBasis_IsBothSidesWithTheTotalRule()
    {
        if (Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_BOTHSIDES") is not null || Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_TOTAL") is not null)
            return; // 研究用の環境変数があるときは既定を確かめられない
        var (r, beams) = Run(300, [0.0], 0.085, 0.120, holzBothSides: null, holzTotal: null);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.True(s.HolzBothSides && s.HolzTotalRule);
        var have = beams.Select(b => b.Index).ToHashSet();
        Assert.All(beams, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), have)); // 閉じている
        Assert.DoesNotContain("HOLZ", s.ShortText);
    }

    /// <summary>晶帯軸から約 2.9° 傾けると (許容 (≤ 1°) の中に指数 5 までの軸が無い) 層の内訳は出さない</summary>
    [Fact]
    public void Basis_OffZoneAxis_HasNoLayers()
    {
        var (r, beams) = Run(50, [0.0], 0.040, 0.150, Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.05));
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.Null(s.ZoneAxis);
        Assert.Empty(s.Layers);
        Assert.Equal(-1, s.RingHolzBeams);
        Assert.Equal(beams.Length, s.BeamCount);
        // Assert.Equal($"Beams: {s.BeamCount} (off zone axis)", s.ShortText); // 261211Cl 変更前
        Assert.Equal($"Beams: {s.BeamCount} (off zone axis), HOLZ one side", s.ShortText); // 261211Cl 変更: 既定が両側になり、片側 (この試験は明示) に句が付く
    }

    /// <summary>261210Cl 追加 (査読 12-10): [001] から 4〜15° 傾けた「軸から外した」向きを、高指数の軸 (旧は 4° で [0 1 12]、5° で [0 1 10]) と取り違えない。
    /// 晶帯軸のすぐ近く (0.29°) では [0 0 1] とそのずれの角を出す</summary>
    [Theory]
    [InlineData(4.0)]
    [InlineData(5.0)]
    [InlineData(10.0)]
    [InlineData(15.0)]
    public void Basis_TiltedOffTheAxis_IsNotTakenForAHighIndexAxis(double degrees)
    {
        var (r, _) = Run(80, [0.0], 0.085, 0.120, Matrix3D.Rot(new Vector3DBase(1, 0, 0), degrees * Math.PI / 180));
        output.WriteLine(r.Basis.DetailText);
        Assert.Null(r.Basis.ZoneAxis);
        Assert.Empty(r.Basis.Layers);
    }

    [Fact]
    public void Basis_NearTheAxis_ReportsTheDeviation()
    {
        var (r, _) = Run(80, [0.0], 0.085, 0.120, Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.005));
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.Equal<(int, int, int)?>((0, 0, 1), s.ZoneAxis);
        Assert.Equal(0.005, s.ZoneAxisDeviation, 6);
        Assert.Contains("zone axis [0 0 1] (0.29 deg off)", s.DetailText);
    }

    /// <summary>261210Cl 追加 (文書の裏づけ): 層の間隔が狭い晶帯軸 (Si [111]: 層の間隔 1/(a√3) ≈ 1.06 nm⁻¹ は殻の窓 ±1.6 nm⁻¹ の内) では、
    /// 既定の N80 でも HOLZ (l ≠ 0) のビームが入る ([001] の N80 は ZOLZ だけ)</summary>
    [Fact]
    public void Basis_OnCloselyLayeredAxis_TakesHolzWithFewBeams()
    {
        // [111] を入射の向きへ: 軸 (1,−1,0) のまわりに arccos(1/√3) 回す
        var (r, beams) = Run(80, [0.0], 0.085, 0.120, Matrix3D.Rot(new Vector3DBase(1, -1, 0), Math.Acos(1 / Math.Sqrt(3))));
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.True(s.ZoneAxis is (var u, var v, var w) && Math.Abs(u) == 1 && Math.Abs(v) == 1 && Math.Abs(w) == 1, $"zone {s.ZoneAxis}");
        Assert.Contains(s.Layers, x => x.L != 0 && x.Count > 0);
        Assert.Equal(beams.Length, s.BeamCount);
    }

    /// <summary>261210Cl 追加 (査読 12-10): 環の本数を、環にビームが入る条件で確かめる (85–120 mrad の N80 は環に 1 本も無く、0 = 0 で自明だった)。
    /// N80 の 20–40 mrad は ZOLZ だけ、N300 の 40–70 mrad は HOLZ (l ≠ 0) も入る。どちらもビームから数え直した数と同じ</summary>
    [Theory]
    [InlineData(80, 0.020, 0.040, false)]
    [InlineData(300, 0.040, 0.070, true)]
    public void Basis_RingCounts_MatchTheBeamsInTheRing(int n, double inner, double outer, bool expectHolz)
    {
        var (r, beams) = Run(n, [0.0], inner, outer);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        double lam = UniversalConstants.Convert.EnergyToElectronWaveLength(KV), gIn = Math.Sin(inner) / lam, gOut = Math.Sin(outer) / lam;
        var inRing = beams.Where(b => Math.Sqrt(b.Vec.X * b.Vec.X + b.Vec.Y * b.Vec.Y) is var g && g >= gIn && g < gOut).ToArray();
        int holz = inRing.Count(b => b.Index.L != 0); // [001] の層の番号 = l
        Assert.True(inRing.Length > 0, "環にビームが無い (試験が自明になる)");
        Assert.Equal(expectHolz, holz > 0);
        Assert.Equal(inRing.Length, s.RingBeams);
        Assert.Equal(holz, s.RingHolzBeams);
    }

    /// <summary>Si [001] の N300 (FOLZ のビームが入る): 既定の基底は HOLZ がエワルド球の側 (l &gt; 0) だけ。
    /// HolzBothSides では選んだ集合を g → −g で閉じるので、どのビームも −g が基底にあり、層の本数と面内の範囲は ±l で同じ</summary>
    [Fact]
    public void HolzBothSides_ClosesTheBasisUnderFriedel()
    {
        var (rDef, beamsDef) = Run(300, [0.0], 0.085, 0.120);
        var (rBoth, beamsBoth) = Run(300, [0.0], 0.085, 0.120, holzBothSides: true);
        output.WriteLine("既定:\n" + rDef.Basis.DetailText + "\n両側:\n" + rBoth.Basis.DetailText);

        // 既定は片側 (この試験が自明にならないことの確認)
        Assert.Contains(rDef.Basis.Layers, x => x.L > 0);
        Assert.DoesNotContain(rDef.Basis.Layers, x => x.L < 0);
        var setDef = beamsDef.Select(b => b.Index).ToHashSet();
        Assert.Contains(beamsDef, b => !setDef.Contains((-b.Index.H, -b.Index.K, -b.Index.L)));

        // 両側は Friedel の対で閉じている
        Assert.True(rBoth.Basis.HolzBothSides);
        Assert.Equal(beamsBoth.Length, rBoth.Basis.BeamCount);
        Assert.True(beamsBoth.Length > beamsDef.Length);
        var setBoth = beamsBoth.Select(b => b.Index).ToHashSet();
        Assert.Equal(beamsBoth.Length, setBoth.Count); // 重複が無い
        Assert.All(beamsBoth, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), setBoth));
        Assert.True(setDef.IsSubsetOf(setBoth), "既定で選ばれたビームが両側の基底から落ちた"); // 閉じるのは既定の選びそのもの (261210Cl)
        foreach (var layer in rBoth.Basis.Layers)
        {
            var mirror = Assert.Single(rBoth.Basis.Layers, x => x.L == -layer.L);
            Assert.Equal(layer.Count, mirror.Count);
            Assert.Equal(layer.MinInPlane, mirror.MinInPlane, 9);
            Assert.Equal(layer.MaxInPlane, mirror.MaxInPlane, 9);
        }
        Assert.Contains(", HOLZ both sides", rBoth.Basis.ShortText);
        // 直進のビームが先頭 (入射の波は Beams[0] に置く)
        Assert.Equal((0, 0, 0), beamsBoth[0].Index);
    }

    /// <summary>261210Cl 追加 (査読 12-10): 層の間隔が窓より狭い結晶 (4H-SiC [0001]) でも、両側の基底は既定の基底の上位集合 (既定の選びを g → −g で閉じる)。
    /// 旧 (投影の重複除去を外した版) は同じ (h,k) の列の層が枠を食い合い、N300 で既定のビームの約 180 本を落として面内の範囲が約 85 → 52 mrad に縮んだ。
    /// 既定の基底で同じ投影のビームが 1 本だけであること (= 窓に同じ列の層が 2 つ以上入る条件で、重複除去が効いていること) も確かめる</summary>
    [Fact]
    public void HolzBothSides_OnDenselyLayeredCrystal_IsASupersetOfTheDefault()
    {
        var (rDef, beamsDef) = Run(300, [0.0], 0.085, 0.120, cif: SiC4HCifText);
        var (rBoth, beamsBoth) = Run(300, [0.0], 0.085, 0.120, holzBothSides: true, cif: SiC4HCifText);
        output.WriteLine("既定:\n" + rDef.Basis.DetailText + "\n両側:\n" + rBoth.Basis.DetailText);
        Assert.Equal<(int, int, int)?>((0, 0, 1), rDef.Basis.ZoneAxis);
        Assert.Equal(beamsDef.Length, beamsDef.Select(b => (b.Index.H, b.Index.K)).Distinct().Count()); // 既定は (h,k) の列ごとに 1 本
        var setDef = beamsDef.Select(b => b.Index).ToHashSet();
        var setBoth = beamsBoth.Select(b => b.Index).ToHashSet();
        Assert.True(setDef.IsSubsetOf(setBoth), $"既定で選ばれたビームが両側の基底から落ちた ({setDef.Except(setBoth).Count()} 本)");
        Assert.All(beamsBoth, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), setBoth));
        Assert.Equal(rDef.Basis.Layers.Max(x => x.MaxInPlane), rBoth.Basis.Layers.Max(x => x.MaxInPlane), 9); // 面内の範囲は縮まない (−g は同じ |g_xy|)
    }

    /// <summary>261210Cl 追加 (研究 results_261209.md (an)、codex2 第 19 回 (a)): 両側の本数の規則 (閉じた後の総数を N+1 本に)。
    /// Si [001] N300 で、基底は g → −g で閉じ、000 が先頭、N+1 本を超えるのは境の殻 (同じ |g|) を丸ごと採った分だけ。
    /// 候補は同じ N の既定の選びと同じなので、公称の N 本を閉じた旧の両側の部分集合 (総数が少ない = 切る殻が内側)。層は ±l で対称。
    /// 境の規則を DropGroup にすると N+1 本以下で、やはり閉じている</summary>
    [Fact]
    public void HolzBothSides_TotalRule_KeepsTheRequestedCountAndStaysClosed()
    {
        const int n = 300;
        var (rOld, beamsOld) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: false);
        var (rTot, beamsTot) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true);
        output.WriteLine("旧の両側:\n" + rOld.Basis.DetailText + "\n本数の規則:\n" + rTot.Basis.DetailText);
        void AssertClosed(BetheMethod.Beam[] beams)
        {
            var set = beams.Select(b => b.Index).ToHashSet();
            Assert.Equal(beams.Length, set.Count); // 重複が無い
            Assert.All(beams, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), set));
            Assert.Equal((0, 0, 0), beams[0].Index); // 直進のビームが先頭
        }
        AssertClosed(beamsTot);
        Assert.True(rTot.Basis.HolzBothSides && rTot.Basis.HolzTotalRule && !rOld.Basis.HolzTotalRule);
        Assert.Contains("up to the requested count", rTot.Basis.DetailText);
        Assert.Equal(n, rTot.Basis.RequestedBeams);
        Assert.Equal(beamsTot.Length, rTot.Basis.BeamCount);
        Assert.Contains(rTot.Basis.Layers, x => x.L < 0); // 規則でも HOLZ は両側に入る (この試験が自明にならないことの確認)
        foreach (var layer in rTot.Basis.Layers)
            Assert.Equal(layer.Count, Assert.Single(rTot.Basis.Layers, x => x.L == -layer.L).Count);
        // N+1 本を超える分は境の殻だけ (IncludeGroup)
        Assert.True(beamsTot.Length >= n + 1);
        double edge = beamsTot[n].Vec.Length2;
        Assert.All(beamsTot.Skip(n), b => Assert.True(Math.Abs(b.Vec.Length2 - edge) <= 1e-9 * edge, "境の殻より外のビームが入った"));
        Assert.True(beamsTot[n - 1].Vec.Length2 <= edge * (1 + 1e-9));
        // 旧の両側 (公称の N 本を閉じる) の部分集合で、本数は少ない
        Assert.True(beamsTot.Length < beamsOld.Length, $"本数の規則 {beamsTot.Length} が旧の両側 {beamsOld.Length} より少なくない");
        Assert.True(beamsTot.Select(b => b.Index).ToHashSet().IsSubsetOf(beamsOld.Select(b => b.Index).ToHashSet()), "旧の両側に無いビームが入った");
        // 負の側の U は採った後に計算する: 同じ指数のビームの U は旧の両側 (閉じるときに計算) と同じ
        var uOld = beamsOld.ToDictionary(b => b.Index, b => (b.Ureal, b.Uimag));
        double uScale = beamsOld.Max(b => Math.Max(b.Ureal.Magnitude, b.Uimag.Magnitude));
        Assert.All(beamsTot, b => Assert.True((b.Ureal - uOld[b.Index].Ureal).Magnitude <= 1e-12 * uScale && (b.Uimag - uOld[b.Index].Uimag).Magnitude <= 1e-12 * uScale, $"U が違う {b.Index}"));
        // 境の殻を丸ごと捨てる規則でも閉じていて、N+1 本以下
        var tie = BetheMethod.BeamBoundaryTieMode;
        try
        {
            BetheMethod.BeamBoundaryTieMode = BeamBoundaryTieMode.DropGroup;
            var (rDrop, beamsDrop) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true);
            output.WriteLine($"DropGroup: {beamsDrop.Length} 本 ({rDrop.Basis.LayerText})、IncludeGroup: {beamsTot.Length} 本 ({rTot.Basis.LayerText})、旧の両側: {beamsOld.Length} 本");
            AssertClosed(beamsDrop);
            Assert.True(beamsDrop.Length <= n + 1, $"DropGroup で {beamsDrop.Length} 本");
        }
        finally { BetheMethod.BeamBoundaryTieMode = tie; }
    }

    /// <summary>TDS の核を中点 (非局所) にしても、ビームの選び方と弾性の像は変わらず、TDS の像だけが変わる</summary>
    [Fact]
    public void TdsKernel_Midpoint_ChangesOnlyTheTds()
    {
        double[] t = [10.0];
        var (local, beamsLocal) = Run(50, t, 0.040, 0.150, tdsKernel: StemTdsKernel.Local);
        var (mid, beamsMid) = Run(50, t, 0.040, 0.150, tdsKernel: StemTdsKernel.Midpoint);
        Assert.Equal(beamsLocal.Select(b => b.Index), beamsMid.Select(b => b.Index));
        Assert.Equal(StemTdsKernel.Local, local.Basis.TdsKernel);
        Assert.Equal(StemTdsKernel.Midpoint, mid.Basis.TdsKernel);
        Assert.Contains(", TDS kernel: midpoint", mid.Basis.ShortText);
        Assert.DoesNotContain("TDS kernel", local.Basis.ShortText);
        double[] Plane(StemImageStack s) => s.Planes[0][0];
        double relEla = MaxRelDiff(Plane(local.ImageEla), Plane(mid.ImageEla)), relTds = MaxRelDiff(Plane(local.ImageTDS), Plane(mid.ImageTDS));
        output.WriteLine($"弾性の差 {relEla:e2}、TDS の差 {relTds:e2} (平均: 局所 {Plane(local.ImageTDS).Average():e4}、中点 {Plane(mid.ImageTDS).Average():e4})");
        Assert.True(relEla <= 1e-12, $"核を変えると弾性の像が動く ({relEla:e2})");
        Assert.True(relTds > 1e-4, $"核を変えても TDS の像が変わらない ({relTds:e2}) — 中点の核が使われていない");
        Assert.True(Plane(mid.ImageTDS).Min() > 0, "中点の核の TDS が正でない");
    }
}
