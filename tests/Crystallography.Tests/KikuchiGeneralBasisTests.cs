using Xunit;

namespace Crystallography.Tests;

/// <summary>261208Cl 新規: 菊池の輪郭の研究用の一般の基底 (系統列 + 列の外の反射、Options.ExtraBeams)。
/// 既定の経路は変えず、一般の基底は系統列の経路と丸めの範囲で合い、足した反射の実験室のベクトルは族のベクトルと同じ規約であること</summary>
public class KikuchiGeneralBasisTests
{
    private static (KikuchiPotentialSnapshot Snap, Crystal Crystal, Matrix3D Rot) Setup()
    {
        var crystal = EbsdBackSourceAxisTests.GaAs(0.6);
        var snap = new KikuchiPotentialSnapshot(crystal, 20);
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.35) * Matrix3D.Rot(new Vector3DBase(0, 1, 0), 0.22);
        return (snap, crystal, rot);
    }

    private static double RelDiff(double[] a, double[] b)
    {
        double d = 0, s = 0;
        for (int i = 0; i < a.Length; i++) { d = Math.Max(d, Math.Abs(a[i] - b[i])); s = Math.Max(s, Math.Abs(b[i])); }
        return s == 0 ? d : d / s;
    }

    /// <summary>足す反射が無い一般の基底は、系統列の経路と丸めの範囲で合う</summary>
    [Fact]
    public void GeneralWithoutExtra_MatchesRow()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var row = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 3 });
        var gen = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 3, ForceGeneralBasis = true });
        Assert.True(row.Valid && gen.Valid);
        Assert.Equal("managed-general", gen.NumericStats.IntegratorBackend);
        Assert.True(RelDiff(gen.C, row.C) < 1e-9, $"一般の基底と系統列の差 {RelDiff(gen.C, row.C):e2}");
    }

    /// <summary>(N+1)·g を足した N 次の一般の基底は、N+1 次の系統列と合う (足した反射のベクトルの規約の確かめ。基底の並びは結果を変えない)</summary>
    [Fact]
    public void ExtraOnRow_MatchesHigherRowOrder()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var row = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 3 });
        var gen = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 2, ExtraBeams = [(6, 6, 0), (-6, -6, 0)] });
        Assert.True(RelDiff(gen.C, row.C) < 1e-9, $"(N+1)g を足した基底と N+1 次の系統列の差 {RelDiff(gen.C, row.C):e2}");
    }

    /// <summary>結合を切ると、列の外の反射を足しても直進チャネルだけが残り c = 0</summary>
    [Fact]
    public void ExtraWithoutCoupling_IsFlat()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var p = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 2, ExtraBeams = [(1, 1, 1), (-1, -1, -1)], DisableBraggCoupling = true });
        Assert.True(p.Valid);
        Assert.True(p.C.Max(Math.Abs) < 1e-10, $"結合ゼロの c の最大 {p.C.Max(Math.Abs):e2}");
    }

    /// <summary>列の外の反射を足すと輪郭が変わる (経路が実際に使われている) が、有限</summary>
    [Fact]
    public void ExtraOffRow_ChangesProfile()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var row = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 2 });
        var gen = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, new() { RowOrder = 2, ExtraBeams = [(1, 1, 1), (-1, -1, -1)] });
        Assert.True(gen.C.All(double.IsFinite));
        Assert.True(RelDiff(gen.C, row.C) > 1e-6);
    }

    /// <summary>ExtraBeams は帯ごとの指定なので、まとめての計算には渡せない</summary>
    [Fact]
    public void ComputeProfiles_RejectsExtraBeams()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        Assert.Throws<ArgumentException>(() => KikuchiProfileCalculator.ComputeProfiles(snap, [f], rot, 30, 1, new() { ExtraBeams = [(1, 1, 1)] }));
    }
}
