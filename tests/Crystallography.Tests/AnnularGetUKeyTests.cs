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

    // ---- 261201Cl 追加・変更 (作者の決定「根っこの形にする」): 公開の環状は記憶しない。向きが固定の内部の入口 (private) だけが HKL の鍵で記憶する。
    //  実際のベクトルを鍵に入れた途中の版 (14f0988) の試験 (鍵の等値・hash・表の遅延生成) は、対象の型を消したので削った (git の履歴に残る) ----

    private static object Private(BetheMethod b, string name, params object[] args)
    {
        var m = typeof(BetheMethod).GetMethods(System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic)
            .Single(x => x.Name == name && x.GetParameters().Length == args.Length && x.GetParameters().Zip(args).All(p => p.Second == null || (p.First.ParameterType.IsByRef ? p.First.ParameterType.GetElementType() : p.First.ParameterType).IsInstanceOfType(p.Second)));
        return m.Invoke(b, args);
    }

    private static (Complex Real, Complex Imag) Core(BetheMethod b, double kv, Vector3DBase g, Vector3DBase h, double inner, double outer, (int, int, int)? hIdx = null)
        => ((Complex, Complex))Private(b, "GetUCore", kv, new BetheMethod.Beam(Idx, g), h is null ? null : new BetheMethod.Beam(hIdx ?? (0, 0, 0), h), inner, outer, 60, 20, true, true, false); // 261201Cl: 末尾に elasticOnly (false)

    public static IEnumerable<object[]> PublicAnnularNames => [["Beam 版・局所"], ["Beam 版・非局所"], ["三ベクトル版"]];
    private static (Complex Real, Complex Imag) PublicAnnular(string name, BetheMethod b, Vector3DBase g) => name switch
    {
        "Beam 版・局所" => b.getU(KV, new BetheMethod.Beam(Idx, g), null, Inner, Outer),
        "Beam 版・非局所" => b.getU(KV, new BetheMethod.Beam(Idx, g), new BetheMethod.Beam((0, 0, 0), Zero), Inner, Outer),
        _ => b.getU(KV, Idx, g, Zero, Zero, Inner, Outer)
    };

    /// <summary>公開の環状は、どの入口でも毎回評価し (同じ引数でも)、キャッシュを読み書きしない (内部の固定の向きの値を温めた個体でも、温まる前の個体でも同じ)</summary>
    [Theory]
    [MemberData(nameof(PublicAnnularNames))]
    public void PublicAnnular_IsNeverCached(string name)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        var direct = PublicAnnular(name, b, VA);
        b.EvaluateUHookForTest = () => n++;
        for (int i = 1; i <= 3; i++) { Assert.Equal(direct, PublicAnnular(name, b, VA)); Assert.Equal(i, n); }
        // 内部の固定の向きの入口が同じ HKL を別の向き (VB) で温めても、公開の VA は影響されず、評価する
        var other = new BetheMethod(MakeSi());
        Core(other, KV, VB, name.Contains("非局所") ? Zero : null, Inner, Outer);
        int k = 0; other.EvaluateUHookForTest = () => k++;
        Assert.Equal(direct, PublicAnnular(name, other, VA));
        Assert.Equal(1, k);
        Core(other, KV, VB, name.Contains("非局所") ? Zero : null, Inner, Outer); // 公開の評価は内部の入口の記憶を変えない
        Assert.Equal(1, k);
    }

    /// <summary>公開の環状は、範囲 (±2²⁰) の外の HKL でも評価できる (鍵を作らない)。全立体角の cache:true は範囲外で例外</summary>
    [Fact]
    public void PublicAnnular_AcceptsAnIndexOutsideTheKeyRange()
    {
        var b = new BetheMethod(MakeSi());
        var far = new BetheMethod.Beam((1 << 20, 0, 0), VA);
        Assert.True(double.IsFinite(b.getU(KV, far, null, Inner, Outer).Imag.Real));
        Assert.Throws<ArgumentOutOfRangeException>(() => b.getU(KV, far));
        Assert.True(double.IsFinite(b.getU(KV, far, cache: false).Real.Real));
    }

    /// <summary>cache:false は、毎回評価し、キャッシュの値を読まず、書きもしない (全立体角、局所・非局所)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void CacheFalse_AlwaysEvaluates_AndLeavesNoTrace(bool nonLocal)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        var h = nonLocal ? new BetheMethod.Beam((0, 0, 0), Zero) : null;
        (Complex Real, Complex Imag) Call(bool cache) => b.getU(KV, new BetheMethod.Beam(Idx, VA), h, cache: cache);
        var d = Call(false); Assert.Equal(1, n);
        Assert.Equal(d, Call(false)); Assert.Equal(2, n);
        Assert.Equal(d, Call(true)); Assert.Equal(3, n); // cache:false は書いていない
        Assert.Equal(d, Call(true)); Assert.Equal(3, n);
        Assert.Equal(d, Call(false)); Assert.Equal(4, n); // 記憶があっても読まない
    }

    /// <summary>kV ≤ 0 は評価はするが格納しない。片方だけ NaN の角度は全立体角 (両順序で同じ値を再利用)</summary>
    [Fact]
    public void NonPositiveKv_And_OneSidedNaN()
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        b.getU(0, new BetheMethod.Beam(Idx, VA)); b.getU(0, new BetheMethod.Beam(Idx, VA));
        Assert.Equal(2, n);
        n = 0;
        var full = b.getU(KV, new BetheMethod.Beam(Idx, VA)); Assert.Equal(1, n);
        Assert.Equal(full, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, Inner, double.NaN));
        Assert.Equal(full, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, double.NaN, Outer));
        Assert.Equal(full, b.getU(KV, Idx, VA, Zero, Zero, Inner, double.NaN));
        Assert.Equal(1, n);
    }

    public static IEnumerable<object[]> FixedNames => [["局所"], ["非局所"], ["STEM の高速経路"], ["全立体角 (三ベクトル)"], ["全立体角 (Beam)"], ["index, vec 版"]];
    private static (Complex Real, Complex Imag) Fixed(string name, BetheMethod b) => name switch
    {
        "局所" => Core(b, KV, VA, null, Inner, Outer),
        "非局所" => Core(b, KV, VA, Zero, Inner, Outer),
        "STEM の高速経路" => ((Complex, Complex))Private(b, "GetUStemIndexKey", KV, Idx, VA, Zero, Zero, Inner, Outer, 60, 20),
        "全立体角 (三ベクトル)" => b.getU(KV, Idx, VA, Zero, Zero, double.NaN, double.NaN),
        "全立体角 (Beam)" => b.getU(KV, new BetheMethod.Beam(Idx, VA)),
        _ => b.getU(KV, Idx, VA)
    };

    /// <summary>記憶する入口 (向きが固定の内部の入口と、向きに依らない全立体角) は、1 回目だけ評価し、値は直接評価と合う</summary>
    [Theory]
    [MemberData(nameof(FixedNames))]
    public void CachedEntry_StoresTheValueItLooksUp(string name)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        var u1 = Fixed(name, b);
        Assert.Equal(1, n);
        var u2 = Fixed(name, b);
        Assert.Equal(1, n);
        Assert.Equal(u1, u2);
    }

    /// <summary>評価の途中で Clear された値は、新しい世代に入らない (次の呼び出しは評価し直す)</summary>
    [Theory]
    [MemberData(nameof(FixedNames))]
    public void CachedEntry_ClearDuringEvaluation_DoesNotPolluteTheNewGeneration(string name)
    {
        var b = new BetheMethod(MakeSi());
        int n = 0;
        b.EvaluateUHookForTest = () => { if (++n == 1) b.ClearUCache(); };
        var u1 = Fixed(name, b);
        Assert.Equal(u1, Fixed(name, b));
        Assert.Equal(2, n);
        Fixed(name, b);
        Assert.Equal(2, n);
    }

    /// <summary>EBSD の従来の軸の後方源 (CreateMasterPatternMuBack): 2 つの方向のビームの組 (並びを変える) で、同じ Δhkl を再び評価しない (14f0988 は丸めの差で外れて約 3 倍の評価をした)。
    /// 値は cache:false の直接評価と合う (非直交・非中心対称の結晶でも)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void LegacyBackSource_ReusesTheSameDeltaHkl_AndMatchesDirect(bool triclinic)
    {
        var crystal = triclinic ? MakeTriclinic() : MakeSi();
        var mat = crystal.MatrixInverseTransposed;
        var b = new BetheMethod(crystal);
        BetheMethod.Beam[] Beams(int seed)
        {
            var rnd = new Random(seed); var l = new List<BetheMethod.Beam>();
            for (int h = -2; h <= 2; h++) for (int k = -2; k <= 2; k++) for (int m = -1; m <= 1; m++) l.Add(new BetheMethod.Beam((h, k, m), mat * (h, k, m)));
            return [.. l.OrderBy(_ => rnd.Next()).Take(20)];
        }
        int n = 0;
        b.EvaluateUHookForTest = () => n++;
        // 直接評価の基準 (cache:false は数えるので別の個体)
        var direct = new BetheMethod(crystal);
        var b1 = Beams(1);
        var u1 = (Complex[])Private(b, "CreateMasterPatternMuBack", 20.0, b1, null, null);
        int n1 = n;
        // 同じ Δhkl の再利用: ビームの並びを変えると引き算の組が変わるが、Δhkl が同じなら新しい評価は要らない
        var b2 = b1.Reverse().ToArray();
        n = 0;
        var u2 = (Complex[])Private(b, "CreateMasterPatternMuBack", 20.0, b2, null, null);
        Assert.Equal(0, n);
        Assert.True(n1 > 20);
        var o0 = direct.getU(20.0, new BetheMethod.Beam((0, 0, 0), Zero), null, Math.PI / 2, Math.PI, 30, 12, cache: false).Imag.Magnitude;
        for (int c = 0; c < b1.Length; c++)
            for (int r = 0; r < b1.Length; r++)
            {
                var d = Complex.Conjugate(direct.getU(20.0, b1[r] - b1[c], null, Math.PI / 2, Math.PI, 30, 12, cache: false).Imag);
                Assert.True((u1[c * b1.Length + r] - d).Magnitude <= 1e-10 * o0, $"({b1[r].Index}) − ({b1[c].Index})");
            }
    }

    /// <summary>三斜晶 (非直交)・非中心対称 (P1、2 種の原子) の結晶</summary>
    private static Crystal MakeTriclinic()
    {
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1);
        var cell = (0.42, 0.53, 0.61, 80 * Math.PI / 180, 97 * Math.PI / 180, 108 * Math.PI / 180);
        Atoms Make(string n, int z, double x, double y, double w) => new(n, z, 0, 0, null, sym, new Vector3DBase(x, y, w), new Vector3DBase(0, 0, 0), 1.0, 0,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.006, 0, new double[6], new double[6], cell));
        Atoms[] atoms = [Make("O1", 8, 0.1, 0.2, 0.3), Make("Fe1", 26, 0.35, 0.7, 0.15)];
        return new Crystal(cell, null, sym, "P1 (AnnularGetUKeyTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    // 261231Cl 変更前: EBSD の非局所吸収の行列を HKL の対の鍵で使い回す試験。入射方向ごとに計算し直すようにした (NonLocalAbsorptionAxisTests.EbsdAbsorption_FollowsTheIncidentDirection)
    // [Fact]
    // public void NonLocalPotential_ReusesTheSamePair_AndMatchesDirect()
    // {
    //     var crystal = MakeTriclinic();
    //     var mat = crystal.MatrixInverseTransposed;
    //     var b = new BetheMethod(crystal);
    //     var beams = new[] { (0, 0, 0), (1, 1, 1), (2, 0, 1), (-1, 1, 0) }.Select(i => new BetheMethod.Beam(i, mat * i)).ToArray();
    //     typeof(BetheMethod).GetProperty("AccVoltage", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic).SetValue(b, 20.0);
    //     int n = 0;
    //     b.EvaluateUHookForTest = () => n++;
    //     var u1 = (Complex[])Private(b, "getPotentialMatrix", beams, 0.0, Math.PI);
    //     int first = n; n = 0;
    //     var u2 = (Complex[])Private(b, "getPotentialMatrix", beams, 0.0, Math.PI);
    //     Assert.True(first >= 12);
    //     Assert.Equal(0, n);
    //     Assert.Equal(u1, u2);
    //     var d = new BetheMethod(crystal);
    //     int dim = beams.Length; bool swapped = false;
    //     double scale = u1.Max(x => x.Magnitude);
    //     for (int col = 0; col < dim; col++)
    //         for (int row = 0; row < dim; row++)
    //         {
    //             Complex Expect(int c, int r) { var (re, im) = d.getU(20.0, beams[c], beams[r], 0, Math.PI, cache: false); return r == c ? Complex.ImaginaryOne * im : re + Complex.ImaginaryOne * im; }
    //             Assert.True((u1[row + col * dim] - Expect(col, row)).Magnitude <= 1e-10 * scale, $"({row}, {col})");
    //             swapped |= row != col && (Expect(col, row) - Expect(row, col)).Magnitude > 1e-6 * scale;
    //         }
    //     Assert.True(swapped, "行と列を入れ替えた値が区別できない (試験が鈍い)");
    // }

    /// <summary>全立体角の三ベクトル版は、当たれば割り当て 0 (旧版のまま。環状の分岐を入れた後も、STEM の外の呼び出しの当たりを遅くしない)</summary>
    [Fact]
    public void FullSolidAngleThreeVectorHit_DoesNotAllocate()
    {
        var b = new BetheMethod(MakeSi());
        for (int i = 0; i < 1000; i++) b.getU(KV, Idx, VA, Zero, Zero, double.NaN, double.NaN);
        long a0 = GC.GetAllocatedBytesForCurrentThread();
        for (int i = 0; i < 1000; i++) b.getU(KV, Idx, VA, Zero, Zero, double.NaN, double.NaN);
        Assert.Equal(0, GC.GetAllocatedBytesForCurrentThread() - a0);
    }

    /// <summary>261201Cl 追加 (codex2 第 29 回 ①): 評価の途中で呼び元の電圧・Beam の変数を差し替えても、入口で受けた値で評価・格納する (鍵と値の条件が食い違わない)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ArgumentsChangedDuringEvaluation_DoNotMixConditions(bool annular)
    {
        var b = new BetheMethod(MakeSi());
        double kv = KV; var g = new BetheMethod.Beam(Idx, VA); BetheMethod.Beam h = null;
        int n = 0;
        b.EvaluateUHookForTest = () => { if (++n == 1) { kv = 60; g = new BetheMethod.Beam((4, 0, 0), VB); h = new BetheMethod.Beam((1, 1, 1), VB); } };
        double inner = annular ? Inner : double.NaN, outer = annular ? Outer : double.NaN;
        var u = b.getU(in kv, in g, in h, inner, outer);
        var fresh = new BetheMethod(MakeSi());
        Assert.Equal(fresh.getU(KV, new BetheMethod.Beam(Idx, VA), null, inner, outer, cache: false), u);
        Assert.Equal(1, n);
        // その後の当たり (全立体角は記憶、環状は再評価) も、最初の条件の値
        Assert.Equal(u, b.getU(KV, new BetheMethod.Beam(Idx, VA), null, inner, outer));
        Assert.Equal(annular ? 2 : 1, n);
        // 差し替えた後の条件の値も、その条件の直接評価と合う
        Assert.Equal(fresh.getU(60, new BetheMethod.Beam((4, 0, 0), VB), null, inner, outer, cache: false), b.getU(60, new BetheMethod.Beam((4, 0, 0), VB), null, inner, outer));
    }

    /// <summary>261201Cl 追加 (codex2 第 29 回 ②): 向きが固定の内部の経路 (後方源・非局所の行列・STEM の高速経路) を暖めてから、ClearUCache を手で呼ばずに B を編集して通知すると、
    /// 次の行列は編集済みの結晶から新しく作った行列と一致する (⑧ B の世代の差し替えが、HKL の鍵の経路にも効く)</summary>
    [Theory]
    [InlineData("後方源")]
    // [InlineData("非局所")] // 261231Cl 変更前 (HKL の鍵の経路ではなくなった)
    [InlineData("STEM")]
    public void StructureEdit_InvalidatesTheFixedOrientationPaths(string path)
    {
        static Complex[] Make(BetheMethod b, Crystal crystal, string path)
        {
            var mat = crystal.MatrixInverseTransposed;
            var beams = new[] { (0, 0, 0), (1, 1, 1), (2, 0, 1), (-1, 1, 0) }.Select(i => new BetheMethod.Beam(i, mat * i)).ToArray();
            typeof(BetheMethod).GetProperty("AccVoltage", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic).SetValue(b, 20.0);
            return path switch
            {
                "後方源" => ((Complex[])Private(b, "CreateMasterPatternMuBack", 20.0, beams, null, null)).Take(beams.Length * beams.Length).ToArray(),
                // "非局所" => ((Complex[])Private(b, "getPotentialMatrix", beams, 0.0, Math.PI)).Take(beams.Length * beams.Length).ToArray(),
                _ => [.. beams.Select(x => (((Complex, Complex))Private(b, "GetUStemIndexKey", 20.0, x.Index, x.Vec, Zero, Zero, Inner, Outer, 60, 20)).Item2)]
            };
        }
        var crystal = MakeTriclinic();
        var b = new BetheMethod(crystal);
        var before = Make(b, crystal, path);
        var cell = (crystal.A, crystal.B, crystal.C, crystal.Alpha, crystal.Beta, crystal.Gamma);
        foreach (var a in crystal.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.012, 0, new double[6], new double[6], cell);
        crystal.NotifyStructureChanged();
        var after = Make(b, crystal, path);
        var fresh = Make(new BetheMethod(crystal), crystal, path);
        double scale = fresh.Max(x => x.Magnitude);
        Assert.True(before.Zip(fresh).Max(p => (p.First - p.Second).Magnitude) > 1e-4 * scale, "編集の効果が区別できない (試験が鈍い)");
        Assert.True(after.Zip(fresh).Max(p => (p.First - p.Second).Magnitude) <= 1e-12 * scale, "通知の後に古い値が残った");
    }

    /// <summary>8 スレッドの同時の初回でも、全員が同じ値を得て、その後は評価し直さない</summary>
    [Theory]
    [MemberData(nameof(FixedNames))]
    public void CachedEntry_ConcurrentFirstCalls_AllMatch(string name)
    {
        var direct = Fixed(name, new BetheMethod(MakeSi()));
        for (int rep = 0; rep < 20; rep++)
        {
            var b = new BetheMethod(MakeSi());
            using var gate = new Barrier(8);
            var tasks = Enumerable.Range(0, 8).Select(_ => Task.Factory.StartNew(() => { gate.SignalAndWait(); return Fixed(name, b); }, TaskCreationOptions.LongRunning)).ToArray();
            Task.WaitAll(tasks);
            Assert.All(tasks, t => Assert.Equal(direct, t.Result));
            int n = 0;
            b.EvaluateUHookForTest = () => n++;
            Assert.Equal(direct, Fixed(name, b));
            Assert.Equal(0, n);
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
            // 261201Cl 追加: 向きが固定の内部の入口も、倍率があるときは記憶を読み書きしない
            (Complex Real, Complex Imag) Fixed()
            {
                var m = typeof(BetheMethod).GetMethod("GetUCore", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic);
                return ((Complex, Complex))m.Invoke(b, [200.0, new BetheMethod.Beam((2, 2, 0), g), nonLocal ? new BetheMethod.Beam((0, 0, 0), zero) : null, 0.04, 0.12, 60, 20, true, true, false]); // 261201Cl: 末尾に elasticOnly (false)
            }
            int n = 0;
            b.EvaluateUHookForTest = () => n++;
            var warm = Fixed(); Assert.Equal(1, n);
            Assert.Equal(warm, Fixed()); Assert.Equal(1, n);
            BetheMethod.BackscatterSourceScaleForResearch = (_, _) => 2.0;
            var twice = Fixed(); Assert.Equal(2, n);
            Assert.True((twice.Imag - 2 * warm.Imag).Magnitude <= 1e-12 * warm.Imag.Magnitude);
            BetheMethod.BackscatterSourceScaleForResearch = null;
            Assert.Equal(warm, Fixed()); Assert.Equal(2, n); // 倍率つきの値は残っていない
        }
        finally { BetheMethod.BackscatterSourceScaleForResearch = saved; }
    }
}
