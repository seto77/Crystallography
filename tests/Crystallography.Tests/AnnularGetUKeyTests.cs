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
        //var key = new BetheMethod.UVecKey(1, -1, 0, 0, GLen, 0, 0, 0); // 261130Cl 変更前 (5 行。VecMap 1 つだった)
        //oldBucket.VecMap.TryAdd(key, (1, 1));
        //Assert.NotSame(oldBucket, newBucket);
        //Assert.False(newBucket.VecMap.ContainsKey(key));
        //Assert.False(cache.Get(ctx).VecMap.ContainsKey(key));
        var local = new BetheMethod.ULocalVecKey(1, 0, 0, GLen); // 261130Cl 変更 (codex2 第 24 回): 局所と非局所は別の表
        var pair = new BetheMethod.UVecKey(1, 1, 0, 0, GLen, 0, 0, 0);
        oldBucket.LocalVecMap.TryAdd(local, (1, 1));
        oldBucket.PairVecMap.TryAdd(pair, (1, 1));
        Assert.NotSame(oldBucket, newBucket);
        Assert.False(newBucket.LocalVecMap.ContainsKey(local) || newBucket.PairVecMap.ContainsKey(pair));
        Assert.False(cache.Get(ctx).LocalVecMap.ContainsKey(local) || cache.Get(ctx).PairVecMap.ContainsKey(pair));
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

    /// <summary>261130Cl 追加 (変異の確認で足した): 非局所の対で、g は同じまま h のベクトルだけを変えても、値は h のベクトルで決まる
    /// (上の平行移動の試験は g も一緒に動くので、鍵から h のベクトルを落としても落ちなかった)</summary>
    [Fact]
    public void NonLocalPair_OnlyHVectorDiffers_FollowsTheVector()
    {
        var b = new BetheMethod(MakeSi());
        double s = S(b);
        var hIdx = (0, 0, 0);
        var h1 = Zero; var h2 = new Vector3DBase(0.4 * GLen, 0.2 * GLen, 0);
        var d1 = Direct(new BetheMethod(MakeSi()), VA, h1, hIdx); var d2 = Direct(new BetheMethod(MakeSi()), VA, h2, hIdx);
        Assert.True((d1.Imag - d2.Imag).Magnitude > 1e-8 * s, "h のベクトルだけを変えても直接値が区別できない (陽性対照が鈍い)");
        foreach (var (h, d) in new[] { (h1, d1), (h2, d2), (h1, d1) })
            AssertClose(b.getU(KV, new BetheMethod.Beam(Idx, VA), new BetheMethod.Beam(hIdx, h), Inner, Outer), d, s, "h だけ違う対");
    }

    /// <summary>261130Cl 追加 (変異の確認で足した): cache:false は、毎回評価し、キャッシュの値を読まず、書きもしない (環状・全立体角、局所・非局所)</summary>
    [Theory]
    [InlineData(true, false)]
    [InlineData(true, true)]
    [InlineData(false, false)]
    [InlineData(false, true)]
    public void CacheFalse_AlwaysEvaluates_AndLeavesNoTrace(bool annular, bool nonLocal)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        var h = nonLocal ? new BetheMethod.Beam((0, 0, 0), Zero) : null;
        (Complex Real, Complex Imag) Call(bool cache) => annular
            ? b.getU(KV, new BetheMethod.Beam(Idx, VA), h, Inner, Outer, cache: cache)
            : b.getU(KV, new BetheMethod.Beam(Idx, VA), h, cache: cache);
        var d = Call(false); Assert.Equal(1, n);
        Assert.Equal(d, Call(false)); Assert.Equal(2, n);
        Assert.Equal(d, Call(true)); Assert.Equal(3, n); // cache:false は書いていないので、最初の cache:true は評価する
        Assert.Equal(d, Call(true)); Assert.Equal(3, n);
        Assert.Equal(d, Call(false)); Assert.Equal(4, n); // 記憶があっても読まない
    }

    /// <summary>261130Cl 追加 (codex2 第 25 回): cache:false は鍵の範囲 (±2²⁰) の外の HKL でも評価できる (鍵を作らない)。cache:true は範囲外で例外</summary>
    [Fact]
    public void CacheFalse_AcceptsAnIndexOutsideTheKeyRange()
    {
        var b = new BetheMethod(MakeSi());
        var far = new BetheMethod.Beam((1 << 20, 0, 0), VA);
        var u = b.getU(KV, far, null, Inner, Outer, cache: false);
        Assert.True(double.IsFinite(u.Imag.Real));
        Assert.Throws<ArgumentOutOfRangeException>(() => b.getU(KV, far, null, Inner, Outer));
    }

    /// <summary>261130Cl 追加 (codex2 第 25 回): kV ≤ 0 は検索・評価はするが、キャッシュには格納しない (どの入口でも 2 回とも評価する)</summary>
    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    public void NonPositiveKv_IsNotStored(double kv)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        for (int i = 1; i <= 2; i++)
        {
            b.getU(kv, new BetheMethod.Beam(Idx, VA)); Assert.Equal(i, n);
        }
        n = 0;
        for (int i = 1; i <= 2; i++)
        {
            b.getU(kv, Idx, VA, Zero, Zero, double.NaN, double.NaN); Assert.Equal(i, n);
        }
    }

    /// <summary>261130Cl 追加 (codex2 第 25 回): inner・outer の片方だけ NaN なら全立体角 (両順序とも同じ値を再利用する)</summary>
    [Fact]
    public void OneSidedNaN_IsTheFullSolidAngle()
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        var full = b.getU(KV, new BetheMethod.Beam(Idx, VA)); Assert.Equal(1, n);
        Assert.Equal(full, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, double.NaN));
        Assert.Equal(full, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, double.NaN, Outer));
        Assert.Equal(full, b.getU(KV, Idx, VA, Zero, Zero, Inner, double.NaN));
        Assert.Equal(full, b.getU(KV, Idx, VA, Zero, Zero, double.NaN, Outer));
        Assert.Equal(1, n);
    }

    /// <summary>261130Cl 追加 (codex2 第 25 回): 公開の in 引数を評価の途中で呼び元が書き換えても、入口で読んだ値で格納し、同じ値で引ける</summary>
    [Fact]
    public void InArguments_AreReadOnce()
    {
        var b = new BetheMethod(MakeSi());
        double kv = KV; var g = new BetheMethod.Beam(Idx, VA); var idx = Idx;
        int n = 0;
        b.EvaluateUHookForTest = () => { if (++n == 1) { kv = 0; g = new BetheMethod.Beam((9, 9, 9), VB); } };
        var u = b.getU(in kv, in g, null, Inner, Outer);
        Assert.Equal(1, n);
        Assert.Equal(u, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, Outer)); // 書き換える前の条件・指数で格納されている
        Assert.Equal(1, n);
        kv = KV; n = 0;
        b.EvaluateUHookForTest = () => { if (++n == 1) { kv = 0; idx = (9, 9, 9); } };
        var w = new Vector3DBase(0.3, 0.1, GLen);
        u = b.getU(in kv, in idx, w, Zero, Zero, Inner, Outer);
        Assert.Equal(u, b.getU(KV, Idx, w, Zero, Zero, Inner, Outer));
        Assert.Equal(1, n);
    }

    /// <summary>261130Cl 追加 (変異の確認で足した): 表の遅延の生成が重なっても、全スレッドが同じ 1 つの表を得る (別の表に書かれた値が捨てられない)</summary>
    [Fact]
    public void VecMaps_ConcurrentFirstGet_ReturnsOneTable()
    {
        var ctx = new BetheMethod.UContext(KV, Inner, Outer, 60, 20, ElasticIonModel.Neutral, AbsorptionElasticModel.TemariHybrid);
        const int threads = 4, rounds = 20000;
        var buckets = Enumerable.Range(0, rounds).Select(_ => new BetheMethod.UCache.Bucket(ctx)).ToArray();
        var got = new object[threads][];
        using var gate = new Barrier(threads);
        var tasks = Enumerable.Range(0, threads).Select(t => Task.Factory.StartNew(() =>
        {
            got[t] = new object[rounds * 2];
            for (int i = 0; i < rounds; i++)
            {
                gate.SignalAndWait(); // 1 個ずつ全スレッドをそろえてから、同じ入れ物の表を初めて取る
                got[t][2 * i] = buckets[i].LocalVecMap;
                got[t][2 * i + 1] = buckets[i].PairVecMap;
            }
        }, TaskCreationOptions.LongRunning)).ToArray();
        Task.WaitAll(tasks);
        for (int i = 0; i < 2 * rounds; i++)
            for (int t = 1; t < threads; t++)
                Assert.Same(got[0][i], got[t][i]);
    }

    /// <summary>261130Cl 追加 (codex2 第 24 回): 鍵の等値と hash。±0・内容の違う NaN は等しく同じ hash、隣り合う有限値・HKL の違いは別の鍵</summary>
    [Fact]
    public void VectorKeys_EqualityAndHash()
    {
        double nan2 = BitConverter.Int64BitsToDouble(BitConverter.DoubleToInt64Bits(double.NaN) ^ 1);
        Assert.True(double.IsNaN(nan2));
        void Same<T>(T a, T b) where T : IEquatable<T> { Assert.True(a.Equals(b) && b.Equals(a) && a.Equals((object)b)); Assert.Equal(a.GetHashCode(), b.GetHashCode()); }
        void Differ<T>(T a, T b) where T : IEquatable<T> => Assert.False(a.Equals(b) || b.Equals(a) || a.Equals((object)b));
        var v = new double[6] { 0.3, -1.2, 4.5, 7.1, -0.2, 2.4 };
        BetheMethod.ULocalVecKey L(long k, double[] x) => new(k, x[0], x[1], x[2]);
        BetheMethod.UVecKey P(long k1, long k2, double[] x) => new(k1, k2, x[0], x[1], x[2], x[3], x[4], x[5]);
        for (int i = 0; i < 6; i++)
        {
            double[] With(double d) { var x = (double[])v.Clone(); x[i] = d; return x; }
            Same(P(1, 2, With(0.0)), P(1, 2, With(-0.0)));
            Same(P(1, 2, With(double.NaN)), P(1, 2, With(nan2)));
            Differ(P(1, 2, v), P(1, 2, With(Math.BitIncrement(v[i]))));
            Differ(P(1, 2, With(0.0)), P(1, 2, With(double.Epsilon)));
            if (i >= 3) continue;
            Same(L(1, With(0.0)), L(1, With(-0.0)));
            Same(L(1, With(double.NaN)), L(1, With(nan2)));
            Differ(L(1, v), L(1, With(Math.BitIncrement(v[i]))));
            Differ(L(1, With(0.0)), L(1, With(double.Epsilon)));
        }
        Differ(L(1, v), L(2, v));
        Differ(P(1, 2, v), P(2, 2, v));
        Differ(P(1, 2, v), P(1, 3, v));
        Differ(P(1, 2, v), P(2, 1, v));
    }

    /// <summary>261130Cl 追加 (codex2 第 24 回): hash の偏り。1 つの向きの整数の HKL (M·hkl) と、その回転・微小な傾きの鍵で、hash の種類が鍵の数の 99.9 % 以上</summary>
    [Fact]
    public void LocalVecKey_HashesAreSpread()
    {
        const int n = 25;
        var hashes = new HashSet<int>();
        int count = 0;
        for (int t = 0; t < 8; t++)
        {
            var rot = Matrix3D.RotX(t * 0.01) * Matrix3D.RotZ(t * 0.37);
            for (int h = -n; h <= n; h += 2)
                for (int k = -n; k <= n; k += 2)
                    for (int l = -n; l <= n; l += 2)
                    {
                        var g = rot * new Vector3DBase(h / A, k / A, l / A);
                        hashes.Add(new BetheMethod.ULocalVecKey(((long)(h + 1000) << 42) | ((long)(k + 1000) << 21) | (long)(l + 1000), g.X, g.Y, g.Z).GetHashCode());
                        count++;
                    }
        }
        Assert.True(hashes.Count >= 0.999 * count, $"{hashes.Count} / {count}");
    }

    private static IEnumerable<(string Name, Func<BetheMethod, (Complex Real, Complex Imag)> Call)> CachedEntries()
    {
        yield return ("Beam 版・全立体角", b => b.getU(KV, new BetheMethod.Beam(Idx, VA)));
        yield return ("Beam 版・全立体角・非局所", b => b.getU(KV, new BetheMethod.Beam(Idx, VA), new BetheMethod.Beam((0, 0, 0), Zero)));
        yield return ("Beam 版・環状・局所", b => b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, Outer));
        yield return ("Beam 版・環状・非局所", b => b.getU(KV, new BetheMethod.Beam(Idx, VA), new BetheMethod.Beam((0, 0, 0), Zero), Inner, Outer));
        yield return ("三ベクトル版・環状", b => b.getU(KV, Idx, VA, Zero, Zero, Inner, Outer));
        yield return ("三ベクトル版・全立体角", b => b.getU(KV, Idx, VA, Zero, Zero, double.NaN, double.NaN));
        yield return ("index, vec 版", b => b.getU(KV, Idx, VA));
        var stem = typeof(BetheMethod).GetMethod("GetUStemIndexKey", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic);
        yield return ("STEM の高速経路", b => ((Complex, Complex))stem.Invoke(b, [KV, Idx, VA, Zero, Zero, Inner, Outer, 60, 20]));
    }

    public static IEnumerable<object[]> EntryNames => CachedEntries().Select(e => new object[] { e.Name });

    /// <summary>261130Cl 追加 (codex2 第 24 回): 1 回目は評価し、2 回目は評価せずに同じ値を返す (どの入口でも、外れた値が引く鍵に入る)</summary>
    [Theory]
    [MemberData(nameof(EntryNames))]
    public void Entry_StoresTheValueItLooksUp(string name)
    {
        var call = CachedEntries().First(e => e.Name == name).Call;
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        var u1 = call(b);
        Assert.Equal(1, n);
        var u2 = call(b);
        Assert.Equal(1, n);
        Assert.Equal(u1, u2);
    }

    /// <summary>261130Cl 追加 (codex2 第 24 回): 評価の途中で Clear された値は、今の世代に入らない (次の呼び出しは評価し直す)。
    /// 入口が外れた後に入れ物を取り直すと、Clear の前の条件で計算した値が新しい世代へ入って評価が 1 回になる</summary>
    [Theory]
    [MemberData(nameof(EntryNames))]
    public void Entry_ClearDuringEvaluation_DoesNotPolluteTheNewGeneration(string name)
    {
        var call = CachedEntries().First(e => e.Name == name).Call;
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => { if (++n == 1) b.ClearUCache(); };
        var u1 = call(b);
        var u2 = call(b);
        Assert.Equal(2, n);
        Assert.Equal(u1, u2);
        call(b);
        Assert.Equal(2, n);
    }

    /// <summary>261130Cl 追加 (codex2 第 24 回): 多数のスレッドが同じ値を同時に初めて取る。全員が直接値を得る (表の遅延の生成が重なっても、捨てられた表に書かれた値を読まない)</summary>
    [Theory]
    [MemberData(nameof(EntryNames))]
    public void Entry_ConcurrentFirstCalls_AllMatch(string name)
    {
        var call = CachedEntries().First(e => e.Name == name).Call;
        var direct = call(new BetheMethod(MakeSi()));
        for (int rep = 0; rep < 20; rep++)
        {
            var b = new BetheMethod(MakeSi());
            using var gate = new Barrier(8);
            var tasks = Enumerable.Range(0, 8).Select(_ => Task.Factory.StartNew(() => { gate.SignalAndWait(); return call(b); }, TaskCreationOptions.LongRunning)).ToArray();
            Task.WaitAll(tasks);
            Assert.All(tasks, t => Assert.Equal(direct, t.Result));
            int n = 0;
            b.EvaluateUHookForTest = () => n++;
            Assert.Equal(direct, call(b));
            Assert.Equal(0, n); // 同時の初回の後は、残った表に値がある
        }
    }
}

/// <summary>261130Cl 追加 (codex2 第 24 回): 研究用の倍率 (プロセス全体の静的な設定) を使う試験</summary>
[Collection("Bethe global settings")]
public class AnnularGetUResearchScaleTests
{
    /// <summary>暖機済みの環状の値がある個体で研究用の倍率を切り替えると、記憶の値ではなく直接の評価を返し、倍率を戻すと元の値に戻る (倍率つきの値は残さない)</summary>
    [Theory]
    [InlineData(false, false)]
    [InlineData(true, false)]
    [InlineData(false, true)]
    public void ResearchScale_BypassesTheWarmCache(bool nonLocal, bool threeVector)
    {
        var (crystal, _) = BetheEigenReuseTests.TiltedSi();
        var b = new BetheMethod(crystal);
        var g = new Vector3DBase(0, 0, 5.2); var zero = new Vector3DBase(0, 0, 0);
        (Complex Real, Complex Imag) Call(BetheMethod m, bool cache = true) => threeVector ? m.getU(200, (2, 2, 0), g, zero, zero, 0.04, 0.12)
            : m.getU(200, new BetheMethod.Beam((2, 2, 0), g), nonLocal ? new BetheMethod.Beam((0, 0, 0), zero) : null, 0.04, 0.12, cache: cache);
        var saved = BetheMethod.BackscatterSourceScaleForResearch;
        try
        {
            BetheMethod.BackscatterSourceScaleForResearch = null;
            var plain = Call(b);
            Assert.True(plain.Imag.Magnitude > 0);
            BetheMethod.BackscatterSourceScaleForResearch = (_, _) => 2.0;
            var scaled = Call(b);
            Assert.True((scaled.Imag - 2 * plain.Imag).Magnitude <= 1e-12 * plain.Imag.Magnitude, $"{scaled.Imag} / {plain.Imag}");
            BetheMethod.BackscatterSourceScaleForResearch = null;
            Assert.Equal(plain, Call(b));
        }
        finally { BetheMethod.BackscatterSourceScaleForResearch = saved; }
    }
}
