using Xunit;

namespace Crystallography.Tests;

/// <summary>261202Cl 新規 (作者の決定 2026-12-02、PDIndexer の便り r6 ①③): Radial のプロファイルの X (方位角 χ) は換算しない。TOF の ms を含む換算</summary>
public class HorizontalAxisFixTests
{
    private static readonly HorizontalAxisProperty Src = new(WaveSource.Xray, 0.154, AngleUnitEnum.Degree);
    private static readonly double[] Chi = [30, 90, 180];

    private static DiffractionProfile2 Make(DiffractionProfileMode mode, double[] xs)
    {
        var dp = new DiffractionProfile2 { Mode = mode, SrcProperty = Src };
        dp.SourceProfile = new Profile(xs.Select(x => new PointD(x, 1 + x)).ToList());
        return dp;
    }

    public static TheoryData<string> Axes => ["same", "d", "lambda", "radian", "None"];
    private static HorizontalAxisProperty Dst(string which) => which switch
    {
        "d" => Src with { AxisMode = HorizontalAxis.d, DspacingUnit = LengthUnitEnum.Angstrom },
        "lambda" => Src with { WaveLength = 0.04 },
        "radian" => Src with { TwoThetaUnit = AngleUnitEnum.Radian },
        "None" => Src with { AxisMode = HorizontalAxis.None },
        _ => Src,
    };

    /// <summary>Radial: どの表示の軸でも、曲線・測定点の位置・制御点の往復で X は方位角のまま (旧は 2θ とみなして換算した)</summary>
    [Theory, MemberData(nameof(Axes))]
    public void Radial_KeepsAzimuth(string which)
    {
        var dst = Dst(which); var dp = Make(DiffractionProfileMode.Radial, Chi); dp.SetConvertedProfile(dst);
        Assert.Equal(Chi, dp.ConvertSourceX(Chi));
        Assert.Equal(Chi, dp.Profile.Pt.Select(p => p.X).OrderBy(x => x));
        Assert.Equal(Chi, dp.ConvertSrcToDest(Chi.Select(x => new PointD(x, 2)).ToArray()).Select(p => p.X));
        Assert.Equal(Chi, dp.ConvertDestToSrc(Chi.Select(x => new PointD(x, 2)).ToArray()).Select(p => p.X));
        Assert.Equal(90, dp.ConvertDestToSrc(new PointD(90, 2)).X);
    }

    /// <summary>同心円 (Concentric) は従来どおり換算する (試験が鈍くない)</summary>
    [Fact]
    public void Concentric_StillConverts()
    {
        var dp = Make(DiffractionProfileMode.Concentric, Chi); dp.SetConvertedProfile(Dst("d"));
        var d = dp.ConvertSourceX([30.0]); Assert.Equal(0.154 / 2 / Math.Sin(15 * Math.PI / 180) * 10, d[0], 10);
    }

    /// <summary>TOF の時間の単位: ms・µs・ns のどの組でも、同じ角・距離なら倍率だけ、距離が違えば d を経て比例する</summary>
    [Theory]
    [InlineData(TimeUnitEnum.MicroSecond, TimeUnitEnum.MilliSecond, 1000.0, 1.0)]
    [InlineData(TimeUnitEnum.MilliSecond, TimeUnitEnum.MicroSecond, 1.0, 1000.0)]
    [InlineData(TimeUnitEnum.MilliSecond, TimeUnitEnum.NanoSecond, 1.0, 1e6)]
    [InlineData(TimeUnitEnum.NanoSecond, TimeUnitEnum.MilliSecond, 1e6, 1.0)]
    [InlineData(TimeUnitEnum.MicroSecond, TimeUnitEnum.NanoSecond, 1000.0, 1e6)]
    [InlineData(TimeUnitEnum.MilliSecond, TimeUnitEnum.MilliSecond, 2.5, 2.5)]
    [InlineData(TimeUnitEnum.Seccond, TimeUnitEnum.MicroSecond, 0.001, 1000.0)]
    [InlineData(TimeUnitEnum.MicroSecond, TimeUnitEnum.Seccond, 1000.0, 0.001)]
    public void Tof_TimeUnits(TimeUnitEnum from, TimeUnitEnum to, double x, double expected)
    {
        var a = new HorizontalAxisProperty(Math.PI / 2, 25, from); var b = a with { TofTimeUnit = to };
        Assert.Equal(expected, HorizontalAxisConverter.Convert([x], a, b)[0], 9);
        var far = HorizontalAxisConverter.Convert([x], a, b with { TofLength = 30 }); Assert.Equal(expected * 1.2, far[0], 6); // TOF は距離に比例
        var d1 = HorizontalAxisConverter.Convert([x], a, a with { AxisMode = HorizontalAxis.d, DspacingUnit = LengthUnitEnum.Angstrom });
        var d2 = HorizontalAxisConverter.Convert([expected], b, b with { AxisMode = HorizontalAxis.d, DspacingUnit = LengthUnitEnum.Angstrom });
        Assert.Single(d1); Assert.Equal(d1[0], d2[0], 9); // 同じ時刻は同じ d
    }
}
