using System;
using System.Drawing;
using System.Globalization;
using System.IO;
using System.Linq;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261231Cl 追加: 多結晶の方位の Channel Text File (.ctf) への書き出し。書いた文字列だけから方位と格子を組み直して、元の結晶子の結晶軸の向きと比べる</summary>
public class ChannelTextFileTests
{
    private static int Series(int number, Func<Symmetry, bool> pick = null) =>
        Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number && (pick == null || pick(SymmetryStatic.Symmetries[i])));

    /// <summary>格子定数は nm と度。結晶子は粗い分割で作り、only の結晶子だけに濃度を持たせる (null は全部 1)</summary>
    private static (Crystal Crystal, string[] Lines) Write(int series, (double, double, double, double, double, double) cell, int? only = null, int count = 20, Action<Crystal> set = null)
    {
        double r = Math.PI / 180;
        var c = new Crystal((cell.Item1, cell.Item2, cell.Item3, cell.Item4 * r, cell.Item5 * r, cell.Item6 * r), series, "My\tphase", Color.Black) { AngleResolution = 30, SubDivision = 1 };
        c.Crystallites = new Crystallite(c);
        if (only != null) c.Crystallites.Density = [.. Enumerable.Range(0, c.Crystallites.TotalCrystalline).Select(i => i == only ? 1.0 : 0)];
        set?.Invoke(c);
        using var sw = new StringWriter();
        c.Crystallites.WriteChannelTextFile(sw, c, count);
        return (c, sw.ToString().Split(["\r\n", "\n"], StringSplitOptions.RemoveEmptyEntries));
    }

    private static double[] Numbers(string s, char separator = ';') => [.. s.Split(separator).Select(t => double.Parse(t, NumberStyles.Float, CultureInfo.InvariantCulture))];

    /// <summary>番号は CHANNEL5 の実物の .cpr (Pbnm の Forsterite = 3、石英 = 7、Si = 11 など) と、.ctf を読む MTEX の表で確かめたもの</summary>
    [Theory]
    [InlineData(2, 1)] [InlineData(14, 2)] [InlineData(62, 3)] [InlineData(88, 4)] [InlineData(141, 5)] [InlineData(148, 6)]
    [InlineData(152, 7)] [InlineData(167, 7)] [InlineData(176, 8)] [InlineData(194, 9)] [InlineData(205, 10)] [InlineData(227, 11)]
    public void PhaseLineHasTheLaueGroupAndTheSpaceGroup(int spaceGroup, int laue)
    {
        var (_, lines) = Write(Series(spaceGroup), (0.5, 0.6, 0.7, 90, 90, 90));
        Assert.Equal("Channel Text File", lines[0]);
        Assert.Equal("Phases\t1", lines[9]);
        var phase = lines[10].Split('\t');
        Assert.Equal(8, phase.Length); // 名前の中のタブで列がずれない
        Assert.Equal("My phase", phase[2]);
        Assert.Equal("Unknown", Write(Series(spaceGroup), (0.5, 0.6, 0.7, 90, 90, 90), set: c => c.Name = "").Lines[10].Split('\t')[2]); // 空の欄を作らない
        Assert.Equal(laue.ToString(), phase[3]);
        Assert.Equal(spaceGroup.ToString(), phase[4]);
        Assert.Equal(20, lines.Length - 12);
        Assert.Equal("NoMeas\t20", lines[4]);
        Assert.All(lines[12..], l => Assert.Equal(11, l.Split('\t').Length));
    }

    /// <summary>小数点は地域の設定によらず "."。角度は 0° 以上 360° 未満 (以前は 0° を 360° と書いた)</summary>
    [Fact]
    public void NumbersDoNotDependOnTheCulture()
    {
        var before = CultureInfo.CurrentCulture;
        try
        {
            CultureInfo.CurrentCulture = new CultureInfo("de-DE");
            var (c, lines) = Write(Series(154), (0.49134, 0.49134, 0.54052, 90, 90, 120), count: 3000);
            Assert.StartsWith("4.9134;4.9134;5.4052\t90;90;120\t", lines[10]);
            foreach (var l in lines[12..])
            {
                Assert.DoesNotContain(',', l);
                var e = l.Split('\t')[5..8].Select(t => double.Parse(t, CultureInfo.InvariantCulture)).ToArray();
                Assert.All(e, v => Assert.InRange(v, 0, 359.995));
                Assert.InRange(e[1], 0, 180);
            }
            Assert.Equal(c.Crystallites.TotalCrystalline, lines[12..].Distinct().Count()); // どの結晶子も現れる
        }
        finally { CultureInfo.CurrentCulture = before; }
    }

    /// <summary>書いた角度 (Bunge) と格子定数から結晶軸を組み直すと、画面の極点図と同じ向き (GetOrientation) になる。
    /// 菱面体の軸の三方晶は六方の軸に、主軸が a・c の単斜晶は b が主軸の格子に取り直す</summary>
    [Theory]
    [InlineData("triclinic")] [InlineData("monoclinic b")] [InlineData("monoclinic c")] [InlineData("monoclinic a")]
    [InlineData("hexagonal axes")] [InlineData("rhombohedral axes")] [InlineData("cubic")]
    public void AxesRebuiltFromTheFileMatchTheOrientationOfTheCrystallite(string kind)
    {
        static bool rho(Symmetry s) => s.SpaceGroupHMStr.Contains("Rho");
        var (series, cell) = kind switch
        {
            "triclinic" => (Series(2), (0.81553, 1.28206, 0.71397, 93.95, 116.47, 89.62)),
            "monoclinic b" => (Series(14, s => s.MainAxis == "b"), (0.856, 1.3, 0.717, 90.0, 116.0, 90.0)),
            "monoclinic c" => (Series(14, s => s.MainAxis == "c"), (0.717, 0.856, 1.3, 90.0, 90.0, 116.0)),
            "monoclinic a" => (Series(14, s => s.MainAxis == "a"), (1.3, 0.717, 0.856, 116.0, 90.0, 90.0)),
            "hexagonal axes" => (Series(167, s => !rho(s)), (0.499, 0.499, 1.7064, 90.0, 90.0, 120.0)),
            "rhombohedral axes" => (Series(167, rho), (0.6375, 0.6375, 0.6375, 46.08, 46.08, 46.08)),
            _ => (Series(227), (0.5431, 0.5431, 0.5431, 90.0, 90.0, 90.0)),
        };
        foreach (int n in new[] { 0, 5, 77, 150, 333 })
        {
            var (c, lines) = Write(series, cell, n);
            var line = Assert.Single(lines[12..].Distinct());
            var e = line.Split('\t')[5..8].Select(t => double.Parse(t, CultureInfo.InvariantCulture) * Math.PI / 180).ToArray();
            var phase = lines[10].Split('\t');
            var (len, ang) = (Numbers(phase[0]), Numbers(phase[1]).Select(v => v * Math.PI / 180).ToArray());

            // 書いた格子を x∥a*・z∥c に置く (試験の側で独立に組む)
            double cosA = Math.Cos(ang[0]), sinA = Math.Sin(ang[0]), cosB = Math.Cos(ang[1]), cosG = Math.Cos(ang[2]);
            double ay = (cosG - cosA * cosB) / sinA;
            double[][] axes = [[len[0] * Math.Sqrt(1 - cosB * cosB - ay * ay), len[0] * ay, len[0] * cosB], [0, len[1] * sinA, len[1] * cosA], [0, 0, len[2]]];
            // Bunge: 結晶 → 試料 = Rz(φ1) Rx(Φ) Rz(φ2)
            static double[] rz(double[] v, double t) => [Math.Cos(t) * v[0] - Math.Sin(t) * v[1], Math.Sin(t) * v[0] + Math.Cos(t) * v[1], v[2]];
            static double[] rx(double[] v, double t) => [v[0], Math.Cos(t) * v[1] - Math.Sin(t) * v[2], Math.Sin(t) * v[1] + Math.Cos(t) * v[2]];
            var actual = axes.Select(v => rz(rx(rz(v, e[2]), e[1]), e[0])).ToArray();

            var (a, b, cc) = (c.A_Axis, c.B_Axis, c.C_Axis);
            Vector3DBase[] expected = kind switch
            {
                "monoclinic c" => [b, cc, a],
                "monoclinic a" => [cc, a, b],
                "rhombohedral axes" => [a - b, b - cc, a + b + cc],
                _ => [a, b, cc],
            };
            if (kind.StartsWith("monoclinic")) { Assert.Equal(116, Numbers(phase[1])[1], 3); Assert.Equal(13, len[1], 3); } // b が主軸
            if (kind == "rhombohedral axes") { Assert.Equal(120, Numbers(phase[1])[2], 3); Assert.InRange(len[0], 4.98, 5.0); Assert.InRange(len[2], 17.05, 17.08); } // 方解石の六方の格子
            for (int i = 0; i < 3; i++)
            {
                var v = c.Crystallites.Rotations[n] * (Crystallite.TiltMatrix * expected[i]); // 極点図・回折の計算と同じ向き
                foreach (var (e0, e1) in new[] { (v.X, actual[i][0]), (v.Y, actual[i][1]), (v.Z, actual[i][2]) })
                    Assert.InRange(e1 - e0 * 10, -0.004, 0.004); // Å。角度を 5 桁で書くので、長さ 17 Å の軸の先で 0.0015 ほどずれる
            }
        }
    }

    /// <summary>行数は濃度に比例する</summary>
    [Fact]
    public void RowsAreInProportionToTheDensity()
    {
        var (_, lines) = Write(Series(227), (0.5431, 0.5431, 0.5431, 90, 90, 90), count: 4000, set: c =>
        {
            var x = c.Crystallites;
            x.Density = [.. Enumerable.Range(0, x.TotalCrystalline).Select(i => i == 10 ? 1 / x.SolidAngle[10] : i == 200 ? 3 / x.SolidAngle[200] : 0)];
        });
        var groups = lines[12..].GroupBy(l => l).Select(g => g.Count()).ToArray();
        Assert.Equal([1000, 3000], groups);
    }
}
