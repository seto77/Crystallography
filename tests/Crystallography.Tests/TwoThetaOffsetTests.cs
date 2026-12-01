using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 新規 (PDIndexer の便り r3): 2θ の補正は、測定点の元の軸 (測定した波長の 2θ) に掛けてから表示の軸に換算する。どの表示の軸・波長・単位でも同じ補正になる。
/// 横軸のシフトは表示の軸での加算 (補正の後)。制御点 BgPoints の往復は変わらない</summary>
public class TwoThetaOffsetTests
{
    private static HorizontalAxisProperty P(HorizontalAxis mode, AngleUnitEnum unit = AngleUnitEnum.Degree, double wl = 0.04) => new() { AxisMode = mode, TwoThetaUnit = unit, WaveLength = wl, DspacingUnit = LengthUnitEnum.NanoMeter, WaveNumberUnit = LengthUnitEnum.NanoMeterInverse };
    private static readonly double[] U = [10, 15, 20];
    private static double Unit(AngleUnitEnum u) => u switch { AngleUnitEnum.Degree => 1, AngleUnitEnum.CentiDegree => 100, AngleUnitEnum.MilliRadian => Math.PI / 0.18, _ => Math.PI / 180 };
    private static DiffractionProfile2 Make(double[] degrees, AngleUnitEnum unit, double c0, double c1 = 0, double c2 = 0, bool err = false)
    {
        var d = new DiffractionProfile2 { SrcProperty = P(HorizontalAxis.Angle, unit), DoesTwoThetaOffset = true, TwoThetaOffsetCoeff0 = c0, TwoThetaOffsetCoeff1 = c1, TwoThetaOffsetCoeff2 = c2 };
        d.SourceProfile = new Profile([.. degrees.Select((x, i) => new PointD(x * Unit(unit), 5 + i))]);
        if (err) d.SourceProfile.Err = [.. degrees.Select((x, i) => new PointD(x * Unit(unit), 0.5 + 0.1 * i))];
        return d;
    }
    private static void Near(double[] expect, IEnumerable<double> actual, double tol = 1e-9) { var a = actual.ToArray(); Assert.Equal(expect.Length, a.Length); for (int i = 0; i < a.Length; i++) Assert.True(Math.Abs(a[i] - expect[i]) <= tol * Math.Max(1, Math.Abs(expect[i])), $"{i}: {a[i]:r} {expect[i]:r}"); }

    /// <summary>便り r3 の表の正しい値。元の単位 4 通り × 表示 6 通り。表示の X は昇順、強度は同じ測定行のまま</summary>
    [Theory]
    [InlineData(AngleUnitEnum.Degree)]
    [InlineData(AngleUnitEnum.Radian)]
    [InlineData(AngleUnitEnum.CentiDegree)]
    [InlineData(AngleUnitEnum.MilliRadian)]
    public void CorrectionIsTheSameOnEveryAxis(AngleUnitEnum unit)
    {
        double[] v = [11, 16, 21], d = [.. v.Select(x => 0.04 / 2 / Math.Sin(x * Math.PI / 360))];
        foreach (var (dst, expect) in new (HorizontalAxisProperty, double[])[]
        {
            (P(HorizontalAxis.Angle), v), (P(HorizontalAxis.Angle, AngleUnitEnum.Radian), [.. v.Select(x => x * Math.PI / 180)]), (P(HorizontalAxis.Angle, AngleUnitEnum.CentiDegree), [.. v.Select(x => x * 100)]), (P(HorizontalAxis.Angle, AngleUnitEnum.MilliRadian), [.. v.Select(x => x * Math.PI / 0.18)]),
            (P(HorizontalAxis.Angle, wl: 0.08), [.. d.Select(x => 2 * Math.Asin(0.08 / 2 / x) * 180 / Math.PI)]), (P(HorizontalAxis.d), d), (P(HorizontalAxis.WaveNumber), [.. d.Select(x => 2 * Math.PI / x)])
        })
            foreach (bool err in new[] { false, true })
            {
                var p = Make(U, unit, 1, err: err); p.SetConvertedProfile(dst);
                bool reversed = dst.AxisMode == HorizontalAxis.d; Near(reversed ? [.. expect.Reverse()] : expect, p.ConvertedProfile.Pt.Select(q => q.X)); Near(reversed ? [7, 6, 5] : [5, 6, 7], p.ConvertedProfile.Pt.Select(q => q.Y));
                if (err) { Near([.. p.ConvertedProfile.Pt.Select(q => q.X)], p.ConvertedProfile.Err.Select(q => q.X)); Near(reversed ? [0.7, 0.6, 0.5] : [0.5, 0.6, 0.7], p.ConvertedProfile.Err.Select(q => q.Y)); }
                Near(expect, p.ConvertSourceX([.. U.Select(x => x * Unit(unit))]));
            }
    }

    /// <summary>シフトは補正の後に表示の軸で足す。tan の項は元の角度で計算する</summary>
    [Fact]
    public void ShiftIsAddedAfterTheCorrection()
    {
        var p = Make([60], AngleUnitEnum.Degree, 0, 1); p.IsShiftX = true; p.ShiftX = 10; p.SetConvertedProfile(P(HorizontalAxis.Angle));
        Near([70 + Math.Tan(Math.PI / 6)], p.ConvertedProfile.Pt.Select(q => q.X)); Near([70 + Math.Tan(Math.PI / 6)], p.ConvertSourceX([60]));
        p = Make([60], AngleUnitEnum.Degree, 0.3, -0.2, 0.05); p.SetConvertedProfile(P(HorizontalAxis.Angle)); double t = Math.Tan(Math.PI / 6); Near([60 + 0.3 - 0.2 * t + 0.05 * t * t], p.ConvertedProfile.Pt.Select(q => q.X));
    }

    /// <summary>測定した波長の度の表示・シフト 0 では、以前と同じ値 (ビット単位)</summary>
    [Fact]
    public void MeasuredDegreeAxis_IsUnchanged()
    {
        double[] x = [.. Enumerable.Range(0, 200).Select(i => 2 + 0.37 * i)]; var p = Make(x, AngleUnitEnum.Degree, 0.013, -0.021, 0.0047); p.SetConvertedProfile(P(HorizontalAxis.Angle));
        double[] expect = [.. x.Select(u => { var tan = Math.Tan(u / 360.0 * Math.PI); return u + 0.013 + -0.021 * tan + 0.0047 * tan * tan; })];
        Assert.Equal(expect, p.ConvertedProfile.Pt.Select(q => q.X));
    }

    /// <summary>制御点の往復は変わらない (補正・シフトを通さない)。測定した波長の度で曲線の上に置いた点は、表示の軸を替えても曲線の上に出る</summary>
    [Fact]
    public void BgPoints_KeepTheirMeaning()
    {
        var p = Make(U, AngleUnitEnum.Degree, 1); p.SetConvertedProfile(P(HorizontalAxis.Angle));
        Near([11], [p.ConvertDestToSrc(new PointD(11, 5)).X]); Near([11, 16], p.ConvertSrcToDest([new PointD(11, 5), new PointD(16, 6)]).Select(q => q.X)); Near([11, 16], p.ConvertDestToSrc([new PointD(11, 5), new PointD(16, 6)]).Select(q => q.X));
        p.AddBgPoints(new PointD(11, 5)); Near([11], p.BgPoints.Select(q => q.X)); // 曲線の上 (生の 10°) に置く
        foreach (var dst in new[] { P(HorizontalAxis.d), P(HorizontalAxis.WaveNumber), P(HorizontalAxis.Angle, wl: 0.08), P(HorizontalAxis.Angle, AngleUnitEnum.Radian) })
        {
            p.SetConvertedProfile(dst); Near(p.ConvertSourceX([10]), p.ConvertSrcToDest(p.BgPoints).Select(q => q.X), 1e-9);
        }
        // シフトがあっても、置いた表示の位置に戻る
        p.IsShiftX = true; p.ShiftX = 0.5; p.SetConvertedProfile(P(HorizontalAxis.Angle)); p.BgPoints = []; p.AddBgPoints(new PointD(11.5, 5)); Near([11.5], p.ConvertSrcToDest(p.BgPoints).Select(q => q.X));
    }

    /// <summary>適用の外: 元の軸が 2θ でない測定、Radial では補正が効かない (シフトだけが効く)。補正がオフなら何もしない</summary>
    [Fact]
    public void OutOfScope_IsNotCorrected()
    {
        var p = Make(U, AngleUnitEnum.Degree, 1); p.Mode = DiffractionProfileMode.Radial; p.SetConvertedProfile(P(HorizontalAxis.Angle)); Near(U, p.ConvertedProfile.Pt.Select(q => q.X));
        p = Make(U, AngleUnitEnum.Degree, 1); p.DoesTwoThetaOffset = false; p.SetConvertedProfile(P(HorizontalAxis.Angle, AngleUnitEnum.Radian)); Near([.. U.Select(x => x * Math.PI / 180)], p.ConvertedProfile.Pt.Select(q => q.X));
        var e = new DiffractionProfile2 { SrcProperty = P(HorizontalAxis.d), DoesTwoThetaOffset = true, TwoThetaOffsetCoeff0 = 1, IsShiftX = true, ShiftX = 0.25 }; e.SourceProfile = new Profile([new PointD(0.2, 5)]); e.SetConvertedProfile(P(HorizontalAxis.Angle));
        Near([2 * Math.Asin(0.04 / 2 / 0.2) * 180 / Math.PI + 0.25], e.ConvertedProfile.Pt.Select(q => q.X));
    }

    /// <summary>tan の項は |2θ| < 180° だけ。外の点と、別の波長で反射角の無い点は、強度と誤差の組のまま除く</summary>
    [Fact]
    public void PolesAndUnreachableAngles_AreDroppedInPairs()
    {
        var p = Make([150, 180, 200], AngleUnitEnum.Degree, 0, 0.01, err: true); p.SetConvertedProfile(P(HorizontalAxis.Angle));
        Assert.Single(p.ConvertedProfile.Pt); Assert.Single(p.ConvertedProfile.Err); Assert.Equal(p.ConvertedProfile.Pt[0].X, p.ConvertedProfile.Err[0].X); Assert.True(double.IsNaN(p.ConvertSourceX([180])[0]));
        p = Make([10, 80], AngleUnitEnum.Degree, 1, err: true); p.SetConvertedProfile(P(HorizontalAxis.Angle, wl: 0.08)); // 80 + 1° は 0.08 nm では sin > 1
        Assert.Single(p.ConvertedProfile.Pt); Assert.Single(p.ConvertedProfile.Err);
        p = Make([179.5, 200], AngleUnitEnum.Degree, 1); p.SetConvertedProfile(P(HorizontalAxis.Angle)); Near([180.5, 201], p.ConvertedProfile.Pt.Select(q => q.X)); // c₀ だけなら加算だけ (極は関係ない)
    }

    /// <summary>誤差の行数が測定点と違う (対でない) ときも、強度と誤差の両方の X を補正する</summary>
    [Fact]
    public void UnpairedErrors_AreCorrectedToo()
    {
        var p = Make(U, AngleUnitEnum.Degree, 1, err: true); p.SourceProfile.Err.RemoveAt(2); p.SetConvertedProfile(P(HorizontalAxis.Angle, AngleUnitEnum.Radian));
        Near([.. new double[] { 11, 16, 21 }.Select(x => x * Math.PI / 180)], p.ConvertedProfile.Pt.Select(q => q.X)); Near([.. new double[] { 11, 16 }.Select(x => x * Math.PI / 180)], p.ConvertedProfile.Err.Select(q => q.X));
    }

    /// <summary>誤差は、CPS・対数でも、補正した同じ X の組のまま</summary>
    [Fact]
    public void ErrorsFollowThePoints()
    {
        var p = Make(U, AngleUnitEnum.Radian, 1, 0.1, err: true); p.IsCPS = true; p.ExposureTime = 2; p.IsLogIntensity = true; p.SetConvertedProfile(P(HorizontalAxis.d));
        Assert.Equal(3, p.ConvertedProfile.Pt.Count); Assert.Equal(p.ConvertedProfile.Pt.Select(q => q.X), p.ConvertedProfile.Err.Select(q => q.X));
        Near([0.7 / 7 / Math.Log(10), 0.6 / 6 / Math.Log(10), 0.5 / 5 / Math.Log(10)], p.ConvertedProfile.Err.Select(q => q.Y)); Near([Math.Log10(3.5), Math.Log10(3), Math.Log10(2.5)], p.ConvertedProfile.Pt.Select(q => q.Y));
    }
}
