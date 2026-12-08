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

    // 261208Cl 追加 (r6 の 2 次元の図の確かめ): 帯の幾何は private なので、輪郭の点の方向は反射で取る
    private static Vector3DBase BandDirection(KikuchiPotentialSnapshot snap, KikuchiBandFamily f, Matrix3D rot, double x)
    {
        var gt = typeof(KikuchiProfileCalculator).GetNestedType("BandGeometry", System.Reflection.BindingFlags.NonPublic)!;
        var geo = Activator.CreateInstance(gt, [snap, f, rot])!;
        return (Vector3DBase)gt.GetMethod("Direction")!.Invoke(geo, [x, new KikuchiProfileCalculator.Options().SampleAngle])!;
    }

    private static double[] ContrastFrom(double[] i, double[] iRef, int refCount)
    {
        var floor = 1e-3 * iRef.Max();
        return [.. i.Select((v, k) => (v - refCount * iRef[k]) / Math.Max(iRef[k], floor))];
    }

    /// <summary>261208Cl 追加: 方向を直接受ける 1 点の計算は、帯の輪郭の一般の基底 (同じビームの組) と丸めの範囲で合う</summary>
    [Fact]
    public void GeneralDirection_MatchesProfileGeneral()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var opt = new KikuchiProfileCalculator.Options { RowOrder = 2, ForceGeneralBasis = true, SampleCount = 33 };
        var prof = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, opt);
        var gen = new KikuchiProfileCalculator.GeneralPotential(snap, rot, [.. Enumerable.Range(-2, 5).Select(m => (2 * m, 2 * m, 0))]);
        var r = prof.X.Select(x => KikuchiProfileCalculator.ComputeGeneralDirection(snap, gen, BandDirection(snap, f, rot, x), [30.0], opt)).ToArray();
        Assert.DoesNotContain(r, q => q.Guarded);
        var c = ContrastFrom([.. r.Select(q => q.I[0])], [.. r.Select(q => q.IRef[0])], 1);
        Assert.True(RelDiff(c, prof.C) < 1e-9, $"方向の 1 点と帯の輪郭の差 {RelDiff(c, prof.C):e2}");
    }

    /// <summary>261208Cl 追加: {0, +g} と {0, −g} の二波を方向の 1 点で解いた和は、製品の二波の輪郭 (閉じた式) と丸めの範囲で合う</summary>
    [Fact]
    public void GeneralDirection_TwoBeamMatchesProduct()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var opt = new KikuchiProfileCalculator.Options { SampleCount = 33 };
        var prof = KikuchiProfileCalculator.ComputeProfile(snap, f, rot, 30, opt);
        var gp = new KikuchiProfileCalculator.GeneralPotential(snap, rot, [(0, 0, 0), (2, 2, 0)]);
        var gm = new KikuchiProfileCalculator.GeneralPotential(snap, rot, [(0, 0, 0), (-2, -2, 0)]);
        var i = new double[prof.X.Length]; var iRef = new double[prof.X.Length];
        for (int k = 0; k < prof.X.Length; k++)
        {
            var d = BandDirection(snap, f, rot, prof.X[k]);
            var p = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gp, d, [30.0], opt);
            var m = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gm, d, [30.0], opt);
            Assert.False(p.Guarded || m.Guarded);
            i[k] = p.I[0] + m.I[0]; iRef[k] = p.IRef[0];
        }
        var c = ContrastFrom(i, iRef, 2);
        Assert.True(RelDiff(c, prof.C) < 1e-9, $"二波の和と製品の二波の差 {RelDiff(c, prof.C):e2}");
    }

    /// <summary>261208Cl 追加: 厚さをまとめて解いた値は 1 厚さずつの値と同じ</summary>
    [Fact]
    public void GeneralDirection_BatchThicknessesMatchSingle()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var gen = new KikuchiProfileCalculator.GeneralPotential(snap, rot, [(0, 0, 0), (2, 2, 0), (-2, -2, 0), (1, 1, 1), (-1, -1, -1)]);
        var d = BandDirection(snap, f, rot, 0.7);
        double[] ts = [10, 30, 50];
        var all = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gen, d, ts);
        for (int k = 0; k < ts.Length; k++)
        {
            var one = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gen, d, [ts[k]]);
            Assert.True(Math.Abs(all.I[k] - one.I[0]) <= 1e-12 * Math.Abs(one.I[0]) && Math.Abs(all.IRef[k] - one.IRef[0]) <= 1e-12 * Math.Abs(one.IRef[0]));
        }
    }

    /// <summary>261208Cl 追加: 大きい基底 (nb ≥ 32) の W を行列積で作る道は、managed のループの道と丸めの範囲で合う</summary>
    [Fact]
    public void GeneralDirection_GemmMatchesManagedLoop()
    {
        var (snap, crystal, rot) = Setup();
        var f = KikuchiRawStatsTests.Family(crystal, 2, 2, 0);
        var beams = new List<(int, int, int)>();
        for (int h = -3; h <= 3; h++) for (int k = -3; k <= 3; k++) for (int l = -1; l <= 1; l++) beams.Add((h, k, l));
        var gen = new KikuchiProfileCalculator.GeneralPotential(snap, rot, beams);
        Assert.True(gen.BeamCount >= 32);
        if (!NativeWrapper.ComplexGemmAvailable)
            return; // 入口が無い環境 (試験の古いネイティブ) では両方とも managed の道になるので確かめにならない。研究の道具 (r6) の check で確かめる
        var d = BandDirection(snap, f, rot, 0.4);
        double[] ts = [10, 30, 50];
        var viaGemm = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gen, d, ts);
        try
        {
            KikuchiProfileCalculator.GeneralDirectionManagedForTests = true;
            var managed = KikuchiProfileCalculator.ComputeGeneralDirection(snap, gen, d, ts);
            Assert.False(viaGemm.Guarded || managed.Guarded);
            Assert.True(RelDiff(viaGemm.RawI, managed.RawI) < 1e-10, $"行列積と managed の差 {RelDiff(viaGemm.RawI, managed.RawI):e2}");
            Assert.True(RelDiff(viaGemm.RawIRef, managed.RawIRef) < 1e-12);
        }
        finally { KikuchiProfileCalculator.GeneralDirectionManagedForTests = false; }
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
