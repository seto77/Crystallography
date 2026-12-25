using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261225Cl 追加: 特殊位置からわずかに外れて書かれた座標が、同じ原子を 2 回以上数えない (WyckoffPosition.SnapToSpecialPosition)。値は AMCSD の記録から</summary>
public class SpecialPositionSnapTests
{
    static readonly string[] R3m = ["10.921", "10.921", "13.885", "90", "90", "120"], Fencooperite = ["10.7409", "10.7409", "7.0955", "90", "90", "120"],
        Pseudorutile = ["14.375", "14.375", "4.615", "90", "90", "120"], Brucite = ["3.0464", "3.0464", "4.3553", "90", "90", "120"],
        Ellestadite = ["9.5224", "9.5268", "6.9087", "90", "90", "119.9483"], Er2Fe14B = ["8.825", "8.825", "12.069", "90", "90", "90"], Ilmenite = ["5.148", "5.148", "13.649", "90", "90", "120"];

    static Crystal2 Record(int sym, string[] cell, params (byte Z, string X, string Y, string Z3, string? Occ)[] atoms) => new()
    {
        sym = (short)sym, CellTexts = cell,
        atoms = [.. atoms.Select(a => new Atoms2 { AtomNo = a.Z, PositionTexts = [a.X, a.Y, a.Z3], OccText = a.Occ, IsIso = true, IsoText = ".5" })],
    };

    static Atoms Only(Crystal2 record) => Assert.Single(record.ToCrystal().Atoms);

    [Fact]
    public void CoordinatesWithinTheWrittenDigitsReturnToTheSpecialPosition()
    {
        var a = Only(Record(450, R3m, (8, ".098", ".5491", ".238", null))); // (x, -x の半分, z)。.5490 の最後の桁の丸め
        Assert.Equal((9, 0.098, 0.549, 0.238), (a.Multiplicity, Math.Round(a.X, 9), Math.Round(a.Y, 9), a.Z));

        a = Only(Record(446, Fencooperite, (8, ".167", ".334", ".505", null))); // 1/6 だけが分数に直され、(x, 2x, z) から外れていた
        Assert.Equal((3, 0.167, 0.334, 0.505), (a.Multiplicity, Math.Round(a.X, 9), Math.Round(a.Y, 9), a.Z));

        a = Only(Record(476, Pseudorutile, (8, ".667", ".3330", ".25", null))); // 桁の違う 2/3 と 1/3
        Assert.Equal((2, 2.0 / 3, 1.0 / 3, 0.25), (a.Multiplicity, a.X, a.Y, a.Z));
    }

    [Theory]
    [InlineData(null, 2)]  // 占有率 1 で 2 個が 0.055 Å に重なることはない
    [InlineData(".76", 2)]
    [InlineData(".5", 4)]  // 占有率の和が 1 以下なら、分かれた席
    public void OverfilledPairWithinAFewHundredthsOfAnAngstromIsOneAtom(string? occ, int multiplicity)
    {
        var a = Only(Record(60, Ellestadite, (20, ".0068", ".2471", ".25", occ)));
        Assert.Equal((multiplicity, multiplicity == 2 ? 0.25 : 0.2471), (a.Multiplicity, a.Y));
    }

    [Theory]
    [InlineData(456, 6, ".3371", ".6742", ".4474", "1/3")] // Brucite の分かれた H の席。もとの席にも鏡面があるので、対称操作の数で数えると 1/3 × 6 = 2 になってしまう
    [InlineData(419, 8, ".498", ".498", ".421", ".5")]
    public void SplitSitesStay(int sym, int multiplicity, string x, string y, string z, string occ)
    {
        var a = Only(Record(sym, sym == 456 ? Brucite : Er2Fe14B, (1, x, y, z, occ)));
        Assert.Equal((multiplicity, double.Parse(x), double.Parse(y), double.Parse(z)), (a.Multiplicity, a.X, a.Y, a.Z));
    }

    [Fact]
    public void ElementsSharingASiteMoveTogether()
    {
        // 1 つの元素では 0.4 × 2 < 1 だが、席としては 0.8 × 2 > 1
        var atoms = Record(60, Ellestadite, (20, ".0068", ".2471", ".25", ".4"), (38, ".0068", ".2471", ".25", ".4")).ToCrystal().Atoms;
        Assert.All(atoms, a => Assert.Equal((2, 0.25), (a.Multiplicity, a.Y)));
        // 水の H は O と同じ座標に書かれるので、席の占有率には数えない (0.4 の O が 2 つに分かれた席)
        atoms = Record(60, Ellestadite, (1, ".0068", ".2471", ".25", ".4"), (1, ".0068", ".2471", ".25", ".4"), (8, ".0068", ".2471", ".25", ".4")).ToCrystal().Atoms;
        Assert.All(atoms, a => Assert.Equal((4, 0.2471), (a.Multiplicity, a.Y)));
    }

    [Fact]
    public void ReturnedCoordinatesHaveNoRoundingNoise()
    {
        var a = Only(Record(436, Ilmenite, (22, "0", "0", ".0012", null)));
        Assert.Equal((3, 0.0, 0.0, 0.0), (a.Multiplicity, a.X, a.Y, a.Z));
    }

    [Theory]
    [InlineData(0.098, 0.5491, 0.238, 18)] // 利用者がこのとおりに入力した座標は動かさない。書き出して読み直しても同じ
    [InlineData(0.098, 0.549, 0.238, 9)]
    [InlineData(0.0981, 0.5492, 0.238, 18)]
    public void EnteredCoordinatesSurviveARoundTrip(double x, double y, double z, int multiplicity)
    {
        var dsf = Only(Record(450, R3m, (8, ".2", ".1", ".3", null))).Dsf;
        var crystal = new Crystal((1.0921, 1.0921, 1.3885, Math.PI / 2, Math.PI / 2, Math.PI * 2 / 3), null, 450, "entered", System.Drawing.Color.Black, new Matrix3D(),
            [new Atoms("O", 8, 0, 0, null, 450, new Vector3DBase(x, y, z), new Vector3DBase(0, 0, 0), 1, 0, dsf)], ("", "", "", ""), []);
        Assert.Equal((multiplicity, x, y, z), (crystal.Atoms[0].Multiplicity, crystal.Atoms[0].X, crystal.Atoms[0].Y, crystal.Atoms[0].Z));
        var copy = Crystal2.Deserialize(crystal.ToCrystal2().Serialize()).ToCrystal().Atoms[0];
        Assert.Equal((multiplicity, x, y, z), (copy.Multiplicity, Math.Round(copy.X, 9), Math.Round(copy.Y, 9), Math.Round(copy.Z, 9)));
    }
}
