using System.Drawing;
using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261129Cl 新規 (codex2 第 13 回の A、方針 §3・§10): 環状 (検出器の角度範囲) の getU は、同じ合成 HKL でも実際のベクトル (検出器の軸に対する向き) で値が変わる。
/// 以前のキャッシュの鍵は HKL と条件だけで、公開の入口 (三ベクトル版・Beam 版) を同じインスタンスで A→B と呼ぶと、B に A の値が返った (tools/AnnularGetUCheck、誤差 0.0162·S)。
/// 判定 (値の前に書いた): 各陽性対照は直接値 (cache:false) の差が 1e-8·S を超えることを先に確かめ、キャッシュを通した値と直接値の差 ≤ 1e-10·S。
/// S = |U′₀₀₀,環状|。Si (B 0.5 Å²)・200 kV・40〜120 mrad。</summary>
public class AnnularGetUKeyTests
{
    private const double KV = 200, Inner = 0.040, Outer = 0.120, A = 0.54309;

    private static Crystal MakeSi()
    {
        var cell = (A, A, A, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupHMStr == "Fd-3m(1)");
        var dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell);
        var atoms = new[] { new Atoms("Si1", 14, 0, 0, null, sym, new Vector3DBase(0, 0, 0), new Vector3DBase(0, 0, 0), 1.0, 0, dsf) };
        return new Crystal(cell, null, sym, "Si", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    private static readonly (int, int, int) Idx = (2, 2, 0);
    private static readonly double GLen = Math.Sqrt(8) / A;
    private static readonly Vector3DBase VA = new(0, 0, GLen), VB = new(GLen, 0, 0), Zero = new(0, 0, 0);

    private static (Complex Real, Complex Imag) Direct(BetheMethod b, Vector3DBase g, Vector3DBase h = null, (int, int, int)? hIdx = null)
        => b.getU(KV, new BetheMethod.Beam(Idx, g), h is null ? null : new BetheMethod.Beam(hIdx.Value, h), Inner, Outer, cache: false);

    private static double S(BetheMethod b) => b.getU(KV, new BetheMethod.Beam((0, 0, 0), Zero), null, Inner, Outer, cache: false).Imag.Magnitude;

    private static void AssertClose((Complex Real, Complex Imag) got, (Complex Real, Complex Imag) direct, double s, string where)
    {
        double e = Math.Max((got.Imag - direct.Imag).Magnitude, (got.Real - direct.Real).Magnitude) / s;
        Assert.True(e <= 1e-10, $"{where}: キャッシュを通した値と直接値の差 {e:g3}·S (線 1e-10)");
    }

    [Fact]
    public void PositiveControl_DirectValuesDifferByDirection()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        Assert.True(s > 0);
        Assert.True((Direct(b, VA).Imag - Direct(b, VB).Imag).Magnitude > 1e-8 * s, "検出器の軸に平行/垂直で直接値が区別できない (陽性対照が鈍い)");
    }

    /// <summary>三ベクトル版 (公開) を Clear なしで A→B→A、逆順も</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ThreeVector_SameInstance_FollowsTheVector(bool reverse)
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var seq = reverse ? new[] { VB, VA, VB } : new[] { VA, VB, VA };
        foreach (var v in seq)
            AssertClose(b.getU(KV, Idx, v, Zero, Zero, Inner, Outer), Direct(new BetheMethod(MakeSi()), v), s, $"三ベクトル版 {(v == VA ? "A" : "B")}");
    }

    /// <summary>Beam 版 (公開、局所の環状) を Clear なしで A→B→A</summary>
    [Fact]
    public void BeamOverload_SameInstance_FollowsTheVector()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        foreach (var v in new[] { VA, VB, VA })
            AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, v), null, Inner, Outer), Direct(new BetheMethod(MakeSi()), v), s, "Beam 版");
    }

    /// <summary>2 つの入口を交互に (Beam 版で A → 三ベクトル版で B → Beam 版で B → 三ベクトル版で A)</summary>
    [Fact]
    public void AlternatingEntries_FollowTheVector()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, Outer), Direct(b, VA), s, "Beam A");
        AssertClose(b.getU(KV, Idx, VB, Zero, Zero, Inner, Outer), Direct(b, VB), s, "三ベクトル B");
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, VB), null, Inner, Outer), Direct(b, VB), s, "Beam B");
        AssertClose(b.getU(KV, Idx, VA, Zero, Zero, Inner, Outer), Direct(b, VA), s, "三ベクトル A");
    }

    /// <summary>非整数の vq (三ベクトル版は q + g_i − g_j を合成する。vq だけが非整数でも、合成したベクトルで評価する)</summary>
    [Fact]
    public void ThreeVector_NonIntegerQ_FollowsTheVector()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var q1 = new Vector3DBase(0.3, 0.1, GLen); var q2 = new Vector3DBase(GLen * 0.7, 0.2, 0.5);
        var d1 = Direct(new BetheMethod(MakeSi()), q1); var d2 = Direct(new BetheMethod(MakeSi()), q2);
        Assert.True((d1.Imag - d2.Imag).Magnitude > 1e-8 * s);
        AssertClose(b.getU(KV, Idx, q1, Zero, Zero, Inner, Outer), d1, s, "非整数 q1");
        AssertClose(b.getU(KV, Idx, q2, Zero, Zero, Inner, Outer), d2, s, "非整数 q2");
    }

    /// <summary>非局所 (h ≠ null) の対: 同じ指数の対・同じ g − h のまま両方のベクトルを平行移動しても、値は 2 本のベクトルで決まる</summary>
    [Fact]
    public void NonLocalPair_TranslatedVectors_FollowTheVectors()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var hIdx = (0, 0, 0);
        var shift = new Vector3DBase(0.4 * GLen, 0.2 * GLen, 0);
        var (g1, h1) = (VA, Zero);
        var (g2, h2) = (VA + shift, Zero + shift);
        var d1 = Direct(new BetheMethod(MakeSi()), g1, h1, hIdx); var d2 = Direct(new BetheMethod(MakeSi()), g2, h2, hIdx);
        Assert.True((d1.Imag - d2.Imag).Magnitude > 1e-8 * s, "非局所の対で平行移動しても直接値が区別できない (陽性対照が鈍い)");
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, g1), new BetheMethod.Beam(hIdx, h1), Inner, Outer), d1, s, "非局所 1");
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, g2), new BetheMethod.Beam(hIdx, h2), Inner, Outer), d2, s, "非局所 2");
    }

    /// <summary>261129Cl 追加 (codex2 第 14 回の査読): 公開の三ベクトル版は旧の 9 引数の署名のまま (引数を足すと、旧版にコンパイルした呼び出し元が
    /// DLL の差し替えで MissingMethodException になりうる)。STEM の HKL の高速経路は公開しない</summary>
    [Fact]
    public void ThreeVectorOverload_KeepsTheOldPublicSignature()
    {
        var m = typeof(BetheMethod).GetMethod("getU", [typeof(double).MakeByRefType(), typeof((int, int, int)).MakeByRefType(),
            typeof(Vector3DBase).MakeByRefType(), typeof(Vector3DBase).MakeByRefType(), typeof(Vector3DBase).MakeByRefType(), typeof(double), typeof(double), typeof(int), typeof(int)]);
        Assert.NotNull(m);
        Assert.True(m.IsPublic);
        Assert.DoesNotContain(typeof(BetheMethod).GetMethods(), x => x.IsPublic && x.Name == "getU" && x.GetParameters().Length == 10);
    }

    /// <summary>261129Cl 追加 (codex2 第 14 回の査読): 3 本とも非零のベクトルで、(vq + vi) − vj の直接値と合う</summary>
    [Fact]
    public void ThreeVector_AllNonZero_MatchesTheCombinedVector()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var vq = new Vector3DBase(0.3, -0.2, 0.5); var vi = new Vector3DBase(GLen, 0.1, 0.4); var vj = new Vector3DBase(-0.2, 0.3, -GLen);
        var combined = new Vector3DBase(vq.X + vi.X - vj.X, vq.Y + vi.Y - vj.Y, vq.Z + vi.Z - vj.Z);
        AssertClose(b.getU(KV, Idx, vq, vi, vj, Inner, Outer), Direct(new BetheMethod(MakeSi()), combined), s, "3 本とも非零");
    }

    /// <summary>261129Cl 追加 (codex2 第 14 回の査読): Clear の前に取った入れ物の VecMap へ後から格納しても、今の世代からは見えない</summary>
    [Fact]
    public void VecMap_LateStoreIntoOldGeneration_IsNotVisibleAfterClear()
    {
        var cache = new BetheMethod.UCache();
        var ctx = new BetheMethod.UContext(KV, Inner, Outer, 60, 20, ElasticIonModel.Neutral, AbsorptionElasticModel.TemariHybrid);
        var oldBucket = cache.Get(ctx);
        cache.Clear();
        var newBucket = cache.Get(ctx);
        var key = new BetheMethod.UVecKey(1, -1, 0, 0, GLen, 0, 0, 0);
        oldBucket.VecMap.TryAdd(key, (1, 1));
        Assert.NotSame(oldBucket, newBucket);
        Assert.False(newBucket.VecMap.ContainsKey(key));
        Assert.False(cache.Get(ctx).VecMap.ContainsKey(key));
    }

    /// <summary>h が null の局所と、ゼロのベクトルの h の非局所は別の値 (鍵で区別する)</summary>
    [Fact]
    public void NullH_And_ZeroH_AreDistinct()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var local = Direct(new BetheMethod(MakeSi()), VA); var nonLocal = Direct(new BetheMethod(MakeSi()), VA, Zero, (0, 0, 0));
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, Outer), local, s, "h = null");
        AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, VA), new BetheMethod.Beam((0, 0, 0), Zero), Inner, Outer), nonLocal, s, "h = 0");
    }
}
