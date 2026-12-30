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
    internal const string SiC4HCifText = """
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
    // 261211Cl 旧シグネチャ: Run(..., string cif = null, bool? holzTotal = false)
    //  261211Cl 追加: holzImportance = 規則つき両側を同じ物差しで選ぶか (RunSTEM の holzImportance。既定 false = |g| の順。環境変数に左右されないよう明示する)
    private static (StemSimulationResult Result, BetheMethod.Beam[] Beams) Run(int n, double[] thicknesses, double inner, double outer,
        Matrix3D rot = null, int div = 3, bool? holzBothSides = false, StemTdsKernel? tdsKernel = StemTdsKernel.Local, string cif = null, bool? holzTotal = false,
        bool? holzImportance = false)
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
                holzBothSides: holzBothSides, tdsKernel: tdsKernel, holzImportance: holzImportance); // 261211Cl 変更: holzImportance を渡す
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
        // Assert.Equal($"Beams: {s.BeamCount} (l=0: {s.BeamCount}), HOLZ one side", s.ShortText); // 261211Cl 変更: 既定が両側になり、片側 (この試験は明示) に句が付く // 261211Cl 変更前 (HOLZ の環の句を足す前)
        Assert.True(s.HolzRingUndercovered); // 261211Cl 追加: 85–120 mrad には FOLZ の環 (96 mrad) があり、N80 (ZOLZ だけ) は帯を 1 本も含まない
        Assert.Equal($"Beams: {s.BeamCount} (l=0: {s.BeamCount}), HOLZ one side, {s.HolzRingText}", s.ShortText); // 261211Cl 変更
    }

    /// <summary>261211Cl 追加 (作者の判断 12-11): RunSTEM の既定 (holzBothSides = null) は規則つき両側。要約の短い句には既定の基底の句を足さない</summary>
    [Fact]
    public void DefaultBasis_IsBothSidesWithTheTotalRule()
    {
        // if (Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_BOTHSIDES") is not null || Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_TOTAL") is not null) // 261211Cl 変更前
        if (Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_BOTHSIDES") is not null || Environment.GetEnvironmentVariable("RECIPRO_STEM_HOLZ_TOTAL") is not null
            || Environment.GetEnvironmentVariable("RECIPRO_STEM_BASIS") is not null) // 261211Cl 変更: 同じ物差しの基底の環境変数も
            return; // 研究用の環境変数があるときは既定を確かめられない
        // var (r, beams) = Run(300, [0.0], 0.085, 0.120, holzBothSides: null, holzTotal: null); // 261211Cl 変更前
        var (r, beams) = Run(300, [0.0], 0.085, 0.120, holzBothSides: null, holzTotal: null, holzImportance: null); // 261211Cl 変更: 既定は同じ物差しの基底 (作者の判断 12-11)
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.True(s.HolzBothSides && s.HolzTotalRule);
        Assert.True(s.ImportanceRule); // 261211Cl 追加
        Assert.Contains("Selection: importance", s.DetailText); // 261211Cl 追加
        var have = beams.Select(b => b.Index).ToHashSet();
        Assert.All(beams, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), have)); // 閉じている
        // Assert.DoesNotContain("HOLZ", s.ShortText); // 261211Cl 変更前
        Assert.Equal($"Beams: {s.BeamCount} ({s.LayerText})" + (s.HolzRingUndercovered ? ", " + s.HolzRingText : ""), s.ShortText); // 261211Cl 変更: 基底の句は無く、HOLZ の環の句だけが付きうる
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
        Assert.Null(s.HolzRing); // 261211Cl 追加: 晶帯軸が無ければ HOLZ の環は調べない
        Assert.True(double.IsNaN(s.Convergence));
        Assert.DoesNotContain("HOLZ ring", s.DetailText);
    }

    /// <summary>261211Cl 追加: Si の l=1 の層 (面心で h, k が奇数。ダイヤモンドでも消えない) の帯を数え直す。g = rot·(h, k, 1)/a、入射は k0 = (0, 0, −k) (真空の k)、
    /// 帯は |Q| ≤ 2|g_xy| k sin α (Q = k² − |k0 + g|²)。真空の k で数えるので、境の近くは幅の 0.1 % の余裕で挟む (戻り値は下限と上限)</summary>
    private static (int Low, int High) CountSiLayer1Band(double a, Matrix3D rot)
    {
        double k = 1 / UniversalConstants.Convert.EnergyToElectronWaveLength(KV);
        int Count(double scale)
        {
            int n = 0;
            for (int h = -61; h <= 61; h += 2)
                for (int kk = -61; kk <= 61; kk += 2)
                {
                    var g = rot * new Vector3DBase(h / a, kk / a, 1 / a);
                    double gxy = Math.Sqrt(g.X * g.X + g.Y * g.Y), q = k * k - (g.X * g.X + g.Y * g.Y + (g.Z - k) * (g.Z - k));
                    if (Math.Abs(q) <= scale * 2 * gxy * k * Math.Sin(Conv)) n++;
                }
            return n;
        }
        return (Count(1 - 1e-3), Count(1 + 1e-3));
    }

    /// <summary>261211Cl 追加 (作者の判断 12-11「開示を先に」): Si [001]・200 kV・85–120 mrad の検出器に届く FOLZ の環 (l=1)。
    /// 環の角は円錐の中心で √(2kH − H²)、端で √(2kH − H² + (k sin α)²) (H = 1/a)。帯の数は数え直した数、基底に入る数は使ったビームから数え直した数と同じ。
    /// N80 は 0 本 (ZOLZ だけ)、N600 は帯の一部が入る</summary>
    [Theory]
    [InlineData(80)]
    [InlineData(600)]
    public void HolzRing_InTheDetector_CountsTheBandAndTheBeamsInTheBasis(int n)
    {
        double inner = 0.085, outer = 0.120;
        var (r, beams) = Run(n, [0.0], inner, outer);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        var ring = Assert.IsType<StemHolzRing>(s.HolzRing);
        Assert.Equal(Conv, s.Convergence);
        Assert.Equal(1, ring.L);
        Assert.False(ring.Estimated);
        double lam = UniversalConstants.Convert.EnergyToElectronWaveLength(KV), k = 1 / lam, a = Math.Sqrt(8) / beams.Single(b => b.Index == (2, 2, 0)).Vec.Length; // 格子定数 (220 から)
        double hgt = 1 / a, rad = Math.Sqrt(2 * k * hgt - hgt * hgt);
        Assert.Equal(Math.Asin(rad * lam), ring.Angle, 3); // 屈折 (U0) の分だけ違う (1e-5 の桁)
        Assert.Equal(Math.Asin(Math.Sqrt(rad * rad + Math.Pow(k * Math.Sin(Conv), 2)) * lam), ring.AngleMax, 3);
        Assert.InRange(ring.Angle, 0.094, 0.098);
        var (low, high) = CountSiLayer1Band(a, new Matrix3D());
        Assert.InRange(ring.BandBeams, low, high);
        Assert.True(ring.BandBeams > 50, $"帯が小さすぎる ({ring.BandBeams})");
        // 基底に入る数: 使ったビームのうち l=1 で帯の条件を満たすもの (ビームの Q は製品と同じ式)
        int inBasis = beams.Count(b => b.Index.L == 1 && Math.Abs(b.Q) <= 2 * Math.Sqrt(b.Vec.X * b.Vec.X + b.Vec.Y * b.Vec.Y) * k * Math.Sin(Conv) * (1 + 1e-6)
            && b.Ureal.Magnitude > 0);
        Assert.Equal(inBasis, ring.InBasis);
        if (n == 80) Assert.Equal(0, ring.InBasis);
        else Assert.InRange(ring.InBasis, 1, ring.BandBeams - 1);
        Assert.Contains(FormattableString.Invariant($"HOLZ ring reaching the detector: l=1 at {s.HolzRingAngleText} (on the zone axis, center to edge of the probe cone), {ring.InBasis} of its {ring.BandBeams} band beams"), s.DetailText);
        Assert.Equal(ring.InBasis < StemBasisSummary.HolzRingCoveredFraction * ring.BandBeams, s.HolzRingUndercovered);
        Assert.Equal(s.HolzRingUndercovered, s.ShortText.Contains(s.HolzRingText));
    }

    /// <summary>261211Cl 追加 (codex2 の査読 12-11 の 1・7): 晶帯軸から 0.9° 傾けると、エワルド球の環の中心が k sin δ ≈ 6 nm⁻¹ ずれ、帯の格子点の |g| が正対より大きくなる
    /// (旧の上界 r + k sin α + H + 2 では h = ±27 などを取りこぼした)。軸のずれを含む上界で、数え直した数と同じになる</summary>
    [Fact]
    public void HolzRing_NearTheAxis_CountsTheWholeBand()
    {
        var rot = Matrix3D.Rot(new Vector3DBase(0, 1, 0), 0.9 * Math.PI / 180);
        var (r, beams) = Run(80, [0.0], 0.085, 0.120, rot);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.Equal<(int, int, int)?>((0, 0, 1), s.ZoneAxis);
        var ring = Assert.IsType<StemHolzRing>(s.HolzRing);
        Assert.Equal(1, ring.L);
        double a = Math.Sqrt(8) / (Matrix3D.Transpose(rot) * beams.Single(b => b.Index == (2, 2, 0)).Vec).Length;
        var b220 = beams.Single(b => b.Index == (2, 2, 0)).Vec; // 試験の座標の取り方 (g = rot·hkl/a) がビームと同じか
        var g220 = rot * new Vector3DBase(2 / a, 2 / a, 0);
        Assert.True((b220 - g220).Length < 1e-9 * g220.Length, $"ビームの g {b220} と試験の g {g220} が違う");
        var (low, high) = CountSiLayer1Band(a, rot);
        Assert.InRange(ring.BandBeams, low, high);
    }

    /// <summary>261211Cl 追加 (codex2 の査読 12-11 の 2): 公称の角 (円錐の中心、約 96.1 mrad) が検出器の内角の外でも、円錐の端の入射で共鳴したビーム (約 96.6 mrad、10 mrad の収束) が
    /// 検出器に入るなら環を出す (旧は "none")</summary>
    [Fact]
    public void HolzRing_AtTheInnerEdge_IsReportedWhenTheConeEdgeReachesTheDetector()
    {
        var (r, _) = Run(80, [0.0], 0.0963, 0.100);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        var ring = Assert.IsType<StemHolzRing>(s.HolzRing);
        Assert.Equal(1, ring.L);
        Assert.True(ring.Angle < 0.0963 && ring.AngleMax >= 0.0963, $"{ring.Angle * 1e3:f2}–{ring.AngleMax * 1e3:f2} mrad");
    }

    /// <summary>261211Cl 追加 (codex2 の査読 12-11 の 7): 閾は帯の半分。49/100 は不足、50/100 は足りる。短い句は不足のときだけ、見積もりの帯は「~」を付ける</summary>
    [Fact]
    public void HolzRing_Threshold_IsHalfOfTheBand()
    {
        StemBasisSummary Make(int inBasis, bool estimated = false) => new(80, 81, (0, 0, 1), [new StemBasisLayer(0, 81, 0, 20)], 0.085, 0.120, 0, 0, true, StemTdsKernel.Local,
            UniversalConstants.Convert.EnergyToElectronWaveLength(KV), 0, true, Conv, new StemHolzRing(1, 0.0961, 0.0966, 100, inBasis, estimated));
        Assert.True(Make(49).HolzRingUndercovered);
        Assert.False(Make(50).HolzRingUndercovered);
        Assert.Equal("HOLZ ring 96-97 mrad: 49/100 band beams", Make(49).HolzRingText);
        Assert.EndsWith(", HOLZ ring 96-97 mrad: 49/100 band beams", Make(49).ShortText);
        Assert.DoesNotContain("HOLZ ring", Make(50).ShortText);
        Assert.Equal("HOLZ ring 96-97 mrad: 49/~100 band beams", Make(49, true).HolzRingText);
        Assert.Contains("49 of its about 100 band beams", Make(49, true).DetailText);
    }

    /// <summary>261211Cl 追加: Si [111]・80–200 mrad。l=1 の環 (約 73〜74 mrad) は検出器に届かず、l=2 の環 (約 103 mrad) はダイヤモンド構造で構造因子がすべて 0
    /// (h + k + l = 2 は面心で全偶数、4n + 2 なので F = 0)。開示する環は次の l=3 (約 126 mrad)</summary>
    [Fact]
    public void HolzRing_SkipsALayerThatVanishes()
    {
        var (r, _) = Run(80, [0.0], 0.080, 0.200, Matrix3D.Rot(new Vector3DBase(1, -1, 0), Math.Acos(1 / Math.Sqrt(3))));
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        var ring = Assert.IsType<StemHolzRing>(s.HolzRing);
        Assert.Equal(3, ring.L);
        Assert.InRange(ring.Angle, 0.122, 0.130);
        Assert.True(ring.BandBeams > 0);
    }

    /// <summary>261211Cl 追加: 環が検出器に届かない (Si [001]・20–40 mrad。FOLZ の環は約 96〜97 mrad) なら、調べた上で "none" と書き、短い句は足さない</summary>
    [Fact]
    public void HolzRing_OutsideTheDetector_IsReportedAsNone()
    {
        var (r, _) = Run(80, [0.0], 0.020, 0.040);
        var s = r.Basis;
        output.WriteLine(s.DetailText);
        Assert.Null(s.HolzRing);
        Assert.Equal(Conv, s.Convergence);
        Assert.Contains("HOLZ ring reaching the detector: none", s.DetailText);
        Assert.False(s.HolzRingUndercovered);
        Assert.DoesNotContain("HOLZ ring", s.ShortText);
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

    /// <summary>Si [001] の N300 (FOLZ のビームが入る): 片側の基底 (この試験の Run の既定。RunSTEM の既定は 261211Cl から両側) は HOLZ がエワルド球の側 (l &gt; 0) だけ。
    /// HolzBothSides では選んだ集合を g → −g で閉じるので、どのビームも −g が基底にあり、層の本数と面内の範囲は ±l で同じ (261230Cl 訂正)</summary>
    [Fact]
    public void HolzBothSides_ClosesTheBasisUnderFriedel()
    {
        var (rDef, beamsDef) = Run(300, [0.0], 0.085, 0.120);
        var (rBoth, beamsBoth) = Run(300, [0.0], 0.085, 0.120, holzBothSides: true);
        output.WriteLine("既定:\n" + rDef.Basis.DetailText + "\n両側:\n" + rBoth.Basis.DetailText);

        // Run の既定 (holzBothSides = false) は片側 (この試験が自明にならないことの確認) (261230Cl 訂正)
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

    /// <summary>261210Cl 追加 (査読 12-10): 層の間隔が窓より狭い結晶 (4H-SiC [0001]) でも、両側の基底は片側の基底 (当時の既定。RunSTEM の既定は 261211Cl から両側) の上位集合 (片側の選びを g → −g で閉じる)。
    /// 旧 (投影の重複除去を外した版) は同じ (h,k) の列の層が枠を食い合い、N300 で既定のビームの約 180 本を落として面内の範囲が約 85 → 52 mrad に縮んだ。
    /// 片側の基底で同じ投影のビームが 1 本だけであること (= 窓に同じ列の層が 2 つ以上入る条件で、重複除去が効いていること) も確かめる (261230Cl 訂正)</summary>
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
        // var (rTot, beamsTot) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true); // 261211Cl 変更前
        var (rTot, beamsTot) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true, holzImportance: false); // 261211Cl 変更: この試験は |g| の順の規則 (既定は同じ物差しの基底になった)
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
            // var (rDrop, beamsDrop) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true); // 261211Cl 変更前
            var (rDrop, beamsDrop) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true, holzImportance: false); // 261211Cl 変更: |g| の順の規則
            output.WriteLine($"DropGroup: {beamsDrop.Length} 本 ({rDrop.Basis.LayerText})、IncludeGroup: {beamsTot.Length} 本 ({rTot.Basis.LayerText})、旧の両側: {beamsOld.Length} 本");
            AssertClosed(beamsDrop);
            Assert.True(beamsDrop.Length <= n + 1, $"DropGroup で {beamsDrop.Length} 本");
        }
        finally { BetheMethod.BeamBoundaryTieMode = tie; }
    }

    /// <summary>261211Cl 追加 (作者の判断 12-11、decision_holz_ring_261211.md §7): 同じ物差しの基底 (規則つき両側の N+1 本を、収束の円で平均した一次の振幅の大きい順に組で採る)。
    /// Si [001]・200 kV・85–120 mrad (FOLZ の環 l=1 が検出器に届く) の N300 で、閉じていて重複が無く、総数は N+1 本から同点の軌道の分だけ多い。
    /// |g| の順 (N300 では環の帯がほとんど入らない) より、環の帯のビームを多く基底に入れる。要約の文と短い句で選び方を区別する</summary>
    [Fact]
    public void ImportanceBasis_TakesTheRingBandAndStaysClosed()
    {
        const int n = 300;
        var (rLen, beamsLen) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true, holzImportance: false);
        var (rImp, beamsImp) = Run(n, [0.0], 0.085, 0.120, holzBothSides: true, holzTotal: true, holzImportance: true);
        output.WriteLine("|g| の順:\n" + rLen.Basis.DetailText + "\n同じ物差し:\n" + rImp.Basis.DetailText);
        var set = beamsImp.Select(b => b.Index).ToHashSet();
        Assert.Equal(beamsImp.Length, set.Count); // 重複が無い
        Assert.All(beamsImp, b => Assert.Contains((-b.Index.H, -b.Index.K, -b.Index.L), set)); // 閉じている
        Assert.Equal((0, 0, 0), beamsImp[0].Index); // 直進のビームが先頭 (|g| の順に並べ直す)
        Assert.InRange(beamsImp.Length, n + 1, n + 1 + 48); // 同点の軌道 (m3m の一般の軌道は 48 本) の分だけ多い
        Assert.True(rImp.Basis.ImportanceRule && !rLen.Basis.ImportanceRule);
        Assert.Contains("Selection: importance", rImp.Basis.DetailText);
        Assert.DoesNotContain("|g| order", rImp.Basis.ShortText);
        Assert.Contains(", |g| order", rLen.Basis.ShortText);
        var ringImp = Assert.IsType<StemHolzRing>(rImp.Basis.HolzRing);
        var ringLen = Assert.IsType<StemHolzRing>(rLen.Basis.HolzRing);
        Assert.True(ringImp.InBasis > ringLen.InBasis, $"環の帯のビームが増えない ({ringImp.InBasis} 対 {ringLen.InBasis})");
        // U は採った後に計算する: 両方に入るビームの U は同じ
        var uLen = beamsLen.ToDictionary(b => b.Index, b => b.Ureal);
        double uScale = beamsLen.Max(b => b.Ureal.Magnitude);
        Assert.All(beamsImp.Where(b => uLen.ContainsKey(b.Index)), b => Assert.True((b.Ureal - uLen[b.Index]).Magnitude <= 1e-12 * uScale, $"U が違う {b.Index}"));
        Assert.All(beamsImp.Where(b => b.Index != (0, 0, 0)), b => Assert.False(double.IsNaN(b.Ureal.Real)));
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

    /// <summary>261219Cl 追加: 整数の部分格子の判定。生成元の整数の和と差で作る点だけが入る (Si [110] の ZOLZ で 1-11 と 1-1-1 から 002、
    /// Si [001] の ZOLZ で 220・2-20・400 から 200 は作れない、ルチル [001] で 110 と 210 から 100)</summary>
    [Fact]
    public void IntegerSpanMembership_TakesOnlyIntegerCombinations()
    {
        var si110 = BetheMethod.IntegerSpanMembership([(1, -1, 1), (1, -1, -1), (2, -2, 0), (0, 0, 4)]);
        Assert.True(si110((0, 0, 2)));
        Assert.True(si110((2, -2, 2)));
        Assert.True(si110((0, 0, 0)));
        Assert.False(si110((1, -1, 0))); // FCC で禁制 (偶奇の混ざり)
        Assert.False(si110((1, 0, 0))); // ZOLZ の外
        var si001 = BetheMethod.IntegerSpanMembership([(2, 2, 0), (2, -2, 0), (4, 0, 0), (-4, 0, 0), (4, 4, 0)]);
        Assert.False(si001((2, 0, 0)));
        Assert.False(si001((4, 2, 0)));
        Assert.True(si001((6, 2, 0)));
        Assert.True(si001((0, 4, 0)));
        var rut001 = BetheMethod.IntegerSpanMembership([(1, 1, 0), (2, 1, 0)]);
        Assert.True(rut001((1, 0, 0)));
        Assert.True(rut001((0, 1, 0)));
        Assert.True(rut001((3, -5, 0)));
        Assert.False(rut001((0, 0, 1)));
        var none = BetheMethod.IntegerSpanMembership([]);
        Assert.True(none((0, 0, 0)));
        Assert.False(none((1, 0, 0)));
        var big = BetheMethod.IntegerSpanMembership(Enumerable.Range(1, 400).Select(i => (i * 7 % 31 - 15, i * 11 % 29 - 14, 0))); // 係数が膨らまない
        Assert.True(big((1, 0, 0)) && big((0, 1, 0)) && !big((0, 0, 1)));
    }

    /// <summary>261219Cl 追加: 同じ物差しの基底の ZOLZ の詰め直しは、U = 0 の反射のうち ZOLZ の二重回折で励起されるもの (Si [110] の 002 型) を入れ、
    /// ZOLZ の中で切り離された剰余類 (Si [001] の 200 型) は入れない。002 を落とすと、入射の方向 K と K+q で基底の並びが食い違い、
    /// 全角度の流束が画素ごとに 1 からずれていた (静止格子・N80・40 nm で +17 %/−12 %)</summary>
    [Fact]
    public void ImportanceBasis_KeepsForbiddenReflectionsExcitedByDoubleDiffraction()
    {
        var rot110 = Matrix3D.Rot(new Vector3DBase(1, -1, 0) / Math.Sqrt(2), Math.PI / 2); // [110] を z へ
        Assert.True(Math.Abs((rot110 * new Vector3DBase(1, 1, 0)).Normarize().Z) > 1 - 1e-12);
        var (_, b110) = Run(80, [0.0], 0, 0.1, rot110, holzBothSides: true, holzTotal: true, holzImportance: true);
        var set110 = b110.Select(b => b.Index).ToHashSet();
        output.WriteLine($"Si [110]: {b110.Length} 本、002 {set110.Contains((0, 0, 2))}、2-22 {set110.Contains((2, -2, 2))}");
        Assert.Contains((0, 0, 2), set110);
        Assert.Contains((0, 0, -2), set110);
        Assert.Contains((2, -2, 2), set110);
        Assert.Contains((-2, 2, -2), set110);
        var (_, b001) = Run(80, [0.0], 0, 0.1, holzBothSides: true, holzTotal: true, holzImportance: true);
        var set001 = b001.Select(b => b.Index).ToHashSet();
        Assert.DoesNotContain((2, 0, 0), set001);
        Assert.DoesNotContain((4, 2, 0), set001);
        Assert.Contains((2, 2, 0), set001);
    }
}
