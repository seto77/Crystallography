using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 追加 (PDIndexer の便り r2 §2 の指摘): 縦軸の変換 (CPS・対数) の順と逆。順は「露出時間で割る → 対数」なので、逆は「10^y → 露出時間を掛ける」。
/// 以前の逆変換 (単点版・配列版) は「露出時間を掛ける → 10^y」で、CPS かつ対数のとき、露出時間が 1 でないと元の強度に戻らなかった (T = 2 で 20 → 100)。
/// 背景の点の追加・ドラッグ・自動の背景がこの逆変換を使う</summary>
public class ProfileDestToSrcTests
{
    private static DiffractionProfile2 Make(bool cps, bool log, double t) => new()
    {
        IsCPS = cps, IsLogIntensity = log, ExposureTime = t,
        SrcProperty = new HorizontalAxisProperty(), DstProperty = new HorizontalAxisProperty() // 同じ軸 (X は素通し)
    };

    private static readonly double[] Counts = [1, 20, 333.25, 1e6];
    private static readonly double[] Times = [0.5, 1, 2, 60];

    public static IEnumerable<object[]> Cases() =>
        from cps in new[] { false, true } from log in new[] { false, true } from t in Times select new object[] { cps, log, t };

    private static void AssertClose(double expected, double actual, string where)
        => Assert.True(Math.Abs(actual - expected) <= 1e-12 * Math.Abs(expected), $"{where}: {actual:r} (期待 {expected:r})");

    /// <summary>配列版: 順変換 → 逆変換で、元の強度に戻る (すべての表示の組み合わせと露出時間)</summary>
    [Theory]
    [MemberData(nameof(Cases))]
    public void Array_RoundTrips(bool cps, bool log, double t)
    {
        var dp = Make(cps, log, t);
        PointD[] src = [.. Counts.Select((c, i) => new PointD(i, c))];
        var back = dp.ConvertDestToSrc(dp.ConvertSrcToDest(src));
        Assert.Equal(src.Length, back.Length);
        for (int i = 0; i < src.Length; i++)
        {
            AssertClose(src[i].X + 1, back[i].X + 1, $"cps={cps} log={log} T={t} X[{i}]");
            AssertClose(src[i].Y, back[i].Y, $"cps={cps} log={log} T={t} Y[{i}]");
        }
    }

    /// <summary>単点版: 配列版と同じ値になり、元の強度に戻る</summary>
    [Theory]
    [MemberData(nameof(Cases))]
    public void Single_MatchesArray_And_RoundTrips(bool cps, bool log, double t)
    {
        var dp = Make(cps, log, t);
        foreach (var c in Counts)
        {
            var dest = dp.ConvertSrcToDest([new PointD(3.5, c)])[0];
            var one = dp.ConvertDestToSrc(dest);
            var arr = dp.ConvertDestToSrc([dest])[0];
            AssertClose(c, one.Y, $"単点 cps={cps} log={log} T={t} c={c}");
            Assert.Equal(arr.X, one.X);
            Assert.Equal(arr.Y, one.Y);
        }
    }

    /// <summary>便りの実例: CPS かつ対数で T = 2、20 カウントの往復 (以前は 100)、T = 0.5 (以前は約 6.32)</summary>
    [Fact]
    public void ExampleFromTheLetter()
    {
        AssertClose(20, Make(true, true, 2).ConvertDestToSrc(new PointD(0, Math.Log10(20 / 2.0))).Y, "T = 2");
        AssertClose(20, Make(true, true, 0.5).ConvertDestToSrc(new PointD(0, Math.Log10(20 / 0.5))).Y, "T = 0.5");
    }

    /// <summary>露出時間が 0・負・NaN のとき、順変換は割らないので、逆変換も掛けない (条件をそろえる)</summary>
    [Theory]
    [InlineData(0.0)]
    [InlineData(-2.0)]
    [InlineData(double.NaN)]
    public void NonPositiveExposure_IsIgnoredBothWays(double t)
    {
        foreach (var log in new[] { false, true })
        {
            var dp = Make(true, log, t);
            var back = dp.ConvertDestToSrc(dp.ConvertSrcToDest([new PointD(1, 20)]));
            AssertClose(20, back.Single().Y, $"log={log} T={t}");
            AssertClose(20, dp.ConvertDestToSrc(dp.ConvertSrcToDest([new PointD(1, 20)])[0]).Y, $"単点 log={log} T={t}");
        }
    }

    /// <summary>利用者の操作に当たる入口: 対数・CPS の表示で置いた背景の点が、元の強度の点として記憶される</summary>
    [Theory]
    [InlineData(2.0)]
    [InlineData(0.5)]
    public void AddBgPoints_StoresTheSourceIntensity(double t)
    {
        var dp = Make(true, true, t);
        dp.AddBgPoints(new PointD(10, Math.Log10(300 / t))); // 表示: 300 カウントの点
        AssertClose(300, dp.BgPoints.Single().Y, $"T = {t}");
        Assert.Equal(10, dp.BgPoints.Single().X, 9);
    }

    /// <summary>非有限の点の扱い (以前からの規則): 配列版は X・Y が非有限の点を除き、残りの順序を保つ。単点版は計算した値をそのまま返す</summary>
    [Fact]
    public void NonFinitePoints_ArrayDropsThem_SingleReturnsThem()
    {
        var dp = Make(true, true, 2);
        PointD[] dest = [new(1, 1), new(2, double.NaN), new(3, 400), new(4, 2), new(double.NaN, 1), new(5, double.NegativeInfinity)];
        var src = dp.ConvertDestToSrc(dest);
        Assert.Equal([1.0, 4.0, 5.0], src.Select(q => q.X)); // y = 400 は 10^400 (あふれ) で除く。−∞ は 0 カウント (有限) なので残る
        AssertClose(20, src[0].Y, "y = 1");
        AssertClose(200, src[1].Y, "y = 2");
        Assert.Equal(0, src[2].Y);
        Assert.True(double.IsNaN(dp.ConvertDestToSrc(dest[1]).Y));
        Assert.True(double.IsPositiveInfinity(dp.ConvertDestToSrc(dest[2]).Y));
    }

    /// <summary>背景の点を表示の曲線の上に置いて、スプラインで背景を引くところまで: CPS かつ対数・T = 2 でも、差し引いた後が 0 になる (以前は点が別の高さに記憶され、ずれた背景を引いた)</summary>
    [Theory]
    [InlineData(1.0)]
    [InlineData(2.0)]
    [InlineData(0.5)]
    public void BackgroundThroughSpline_IsZeroOnTheCurve(double t)
    {
        var dp = Make(true, true, t);
        for (int x = 0; x <= 100; x++) dp.SourceProfile.Pt.Add(new PointD(x, 1000)); // 一定の 1000 カウント
        dp.SetConvertedProfile(dp.SrcProperty);
        foreach (var x in new[] { 0.0, 25, 50, 75, 100 })
            dp.AddBgPoints(new PointD(x, Math.Log10(1000 / t))); // 表示の曲線の上
        dp.SubtractBackground = true;
        dp.SetConvertedProfile(dp.SrcProperty);
        Assert.Equal(101, dp.Profile.Pt.Count);
        Assert.All(dp.Profile.Pt, q => Assert.True(Math.Abs(q.Y) <= 1e-9, $"T = {t}, x = {q.X}: 差し引いた後 {q.Y:r}"));
    }

    /// <summary>強度と σ の組 (convertPairedSrcToDest) も、露出時間 ≠ 1 で、CPS は両方を割り、対数は σ/(I ln10) のまま</summary>
    [Theory]
    [InlineData(2.0)]
    [InlineData(0.5)]
    public void PairedErrors_UseTheSameExposureRule(double t)
    {
        foreach (var log in new[] { false, true })
        {
            var dp = Make(true, log, t);
            dp.SourceProfile.Pt.AddRange([new PointD(1, 100), new PointD(2, 400)]);
            dp.SourceProfile.Err.AddRange([new PointD(1, 10), new PointD(2, 20)]);
            dp.SetConvertedProfile(dp.SrcProperty);
            for (int i = 0; i < 2; i++)
            {
                double I = dp.SourceProfile.Pt[i].Y, s = dp.SourceProfile.Err[i].Y;
                AssertClose(log ? Math.Log10(I / t) : I / t, dp.ConvertedProfile.Pt[i].Y, $"log={log} T={t} I[{i}]");
                AssertClose(log ? s / (I * Math.Log(10)) : s / t, dp.ConvertedProfile.Err[i].Y, $"log={log} T={t} σ[{i}]");
            }
        }
    }
}
