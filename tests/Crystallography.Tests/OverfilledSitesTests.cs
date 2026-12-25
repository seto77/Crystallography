using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261225Cl 追加 (作者の決定 12-25): 原子が重なって占有率の和が 1 を超える席の一覧 (Crystal.GetOverfilledSites)</summary>
public class OverfilledSitesTests
{
    static Crystal Make(int sym, string[] cell, params (string Label, byte Z, string X, string Y, string Z3, string Occ)[] atoms) => new Crystal2
    {
        sym = (short)sym, CellTexts = cell,
        atoms = [.. atoms.Select(a => new Atoms2 { Label = a.Label, AtomNo = a.Z, PositionTexts = [a.X, a.Y, a.Z3], OccText = a.Occ, IsIso = true, IsoText = ".5" })],
    }.ToCrystal();

    static readonly string[] Cubic = ["5", "5", "5", "90", "90", "90"], Hexagonal = ["5", "5", "13", "90", "90", "120"];

    [Fact]
    public void TwoFullElementsOnOnePlaceAreListedOnce()
    {
        var c = Make(1, Cubic, ("Zr1", 40, "0", "0", "0", "1"), ("Si1", 14, "0", "0", "0", "1"), ("O1", 8, ".5", ".5", ".5", "1"));
        Assert.Equal("Zr1 (Zr 1) + Si1 (Si 1)", Assert.Single(c.GetOverfilledSites()));
        // 単位胞の境をまたぐ近い組も、斜めの格子でも見つける (0 と .99 の差は 0.05 Å)
        c = Make(1, Hexagonal, ("A", 40, ".001", ".999", "0", "1"), ("B", 14, ".999", ".001", ".999", "1"));
        Assert.Single(c.GetOverfilledSites());
    }

    [Fact]
    public void EquivalentAtomsTooCloseToEachOtherAreListed()
    {
        var c = Make(2, Cubic, ("O4", 8, ".02", "0", "0", "1")); // P-1: (x,0,0) と (-x,0,0) が 0.2 Å
        Assert.Equal("O4 (O 1) × 2", Assert.Single(c.GetOverfilledSites()));
        Assert.Empty(Make(2, Cubic, ("O4", 8, ".02", "0", "0", ".5")).GetOverfilledSites()); // 分かれた席
        Assert.Empty(Make(2, Cubic, ("O4", 8, ".06", "0", "0", "1")).GetOverfilledSites()); // 0.6 Å は対象の外
    }

    [Fact]
    public void SolidSolutionsRoundingAndWaterAreNotListed()
    {
        Assert.Empty(Make(1, Cubic, ("M1", 12, "0", "0", "0", ".62"), ("M1", 26, "0", "0", "0", ".38")).GetOverfilledSites());
        Assert.Empty(Make(1, Cubic, ("M1", 12, "0", "0", "0", ".7"), ("M1", 26, "0", "0", "0", ".35")).GetOverfilledSites()); // 分析値の端数 (和 1.05)
        Assert.Single(Make(1, Cubic, ("M1", 12, "0", "0", "0", ".7"), ("M1", 26, "0", "0", "0", ".45")).GetOverfilledSites());
        Assert.Empty(Make(1, Cubic, ("Wat", 1, "0", "0", "0", "1"), ("Wat", 1, "0", "0", "0", "1"), ("Wat", 8, "0", "0", "0", "1")).GetOverfilledSites()); // 水の H は O と同じ座標に書かれる
    }

    [Fact]
    public void RunConditionsCarryTheWarning()
    {
        static string Run(Crystal c)
        {
            var b = new BetheMethod(c);
            b.GetHRTEMImage(50, 200, new Matrix3D(), (0.02, 0, 0), new System.Drawing.Size(4, 4), 0.05, 1e6, 0.0001, 3, [10.0], [-40.0]);
            return b.HrtemRunInfo!.AsciiText;
        }
        Assert.Contains("Zr1 (Zr 1) + Si1 (Si 1)", Run(Make(1, Cubic, ("Zr1", 40, "0", "0", "0", "1"), ("Si1", 14, "0", "0", "0", "1"))));
        Assert.DoesNotContain("WARNING", Run(Make(1, Cubic, ("Zr1", 40, "0", "0", "0", "1"))));
    }
}
