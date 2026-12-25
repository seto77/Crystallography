using System;
using Xunit;

namespace Crystallography.Tests;

// 261220Ch 追加
public class AdpSiteTests
{
    // 261220Ch 追加
    [Theory]
    [InlineData(0.0005, 2)]
    [InlineData(0.9995, 2)]
    [InlineData(0.0001, 2)]
    [InlineData(0.9999, 2)]
    [InlineData(0.0, 1)]
    [InlineData(1.0, 1)]
    public void MirrorUsesTheOrbitForAdp(double y, int multiplicity)
    {
        const int pm = 18; // P 1 m 1
        var a = new Atoms { X = 0.23, Y = y, Z = 0.37, Occ = 0.5, AtomicNumber = 14 };
        a.Dsf = new() { UseIso = false, Aniso11 = 0.010, Aniso22 = 0.010, Aniso33 = 0.010, Aniso12 = 0.003, Aniso12_err = 0.001 };
        a.ResetSymmetry(pm);
        Assert.Equal(multiplicity, a.Multiplicity);
        Assert.Equal(multiplicity, a.Atom.Length);
        Assert.Equal(multiplicity == 2 ? 0.003 : 0, a.Dsf.Aniso12, 14);
        Assert.Equal(multiplicity == 2 ? 0.001 : double.NaN, a.Dsf.Aniso12_err);
        Assert.Equal(multiplicity == 1, a.AdpSymmetrized);
    }

    // 261220Ch 追加
    [Fact]
    public void FourfoldDropsOnlyChangedUncertainties()
    {
        var a = new Atoms { AtomicNumber = 14, Z = 0.312 };
        a.Dsf = new() { UseIso = false, Aniso11 = 0.010, Aniso22 = 0.020, Aniso33 = 0.025,
            Aniso11_err = 0.001, Aniso22_err = 0.002, Aniso33_err = 0.003 };
        a.ResetSymmetry(Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupHMStr == "P4"));
        Assert.Equal(0.015, a.Dsf.Aniso11, 14);
        Assert.Equal(0.015, a.Dsf.Aniso22, 14);
        Assert.True(double.IsNaN(a.Dsf.Aniso11_err) && double.IsNaN(a.Dsf.Aniso22_err));
        Assert.Equal(0.003, a.Dsf.Aniso33_err);
    }

    // 261220Ch 追加
    [Fact]
    public void OrbitAndStabilizerAgreeAcrossSettings()
    {
        var sites = new[] { (0.23, 0.0005, 0.37), (0.333, 0.667, 0.17), (1.0/3, 2.0/3, 0.17),
            (0.0, 0.0, 0.0), (0.5, 0.25, 0.5), (0.00008, 0.00014, 0.25), (0.99999, 0.00012, 0.0) };
        for (int sym = 1; sym <= 530; sym++)
        {
            var general = SymmetryStatic.WyckoffPositions[sym][0];
            foreach (var (x, y, z) in sites)
            {
                var orbit = general.GeneratePositions(x, y, z);
                var rotations = AdpSiteSymmetry.SiteRotations(sym, x, y, z);
                Assert.True(orbit.Length * rotations.Count == general.Multiplicity,
                    $"setting {sym} at {x},{y},{z}: {orbit.Length} x {rotations.Count} != {general.Multiplicity}");
                if (SymmetryStatic.Symmetries[sym].SpaceGroupHMStr == "P3" && x == 0.333)
                    Assert.Equal(3, orbit.Length);
            }
        }
    }

    [Fact] // 261220Ch 追加
    public void HexagonalAxisChoiceDoesNotChangeTheSite()
    {
        const int sym = 447; // P31m
        foreach (var (x, y) in new[] { (0.2100, 0.2101), (0.7899, 0.9999) })
        {
            var a = new Atoms { X = x, Y = y, Z = 0.17, AtomicNumber = 14 };
            a.Dsf = new() { UseIso = false, Aniso11 = 0.01, Aniso22 = 0.02, Aniso33 = 0.03 };
            a.ResetSymmetry(sym);
            Assert.Equal(6, a.Multiplicity);
            Assert.Single(AdpSiteSymmetry.SiteRotations(sym, x, y, 0.17));
            Assert.Equal(0.01, a.Dsf.Aniso11);
        }
    }

    [Fact] // 261220Ch 追加
    public void MultiplicityIsInvariantUnderEveryOperation()
    {
        var sites = new[] { (0.2100, 0.2101, 0.17), (0.21, 0.210075, 0.17), (0.333, 0.667, 0.17),
            (1.0/3, 2.0/3, 0.17), (0.00008, 0.00014, 0.25), (0.99999, 0.00012, 0.0), (0.5, 0.25, 0.5) };
        for (int sym = 1; sym <= 530; sym++)
        {
            var general = SymmetryStatic.WyckoffPositions[sym][0];
            foreach (var (x, y, z) in sites)
            {
                int n = general.GeneratePositions(x, y, z).Length;
                foreach (var op in general.PositionGenerator)
                {
                    var (u, v, w) = op.Apply(x, y, z);
                    var m = general.GeneratePositions(u, v, w).Length;
                    Assert.True(n == m, $"setting {sym}: {x},{y},{z} -> {u},{v},{w}: {n} != {m}");
                }
            }
        }
    }

    [Theory] // 261220Ch 追加
    [InlineData(".333", ".667", 1)]
    [InlineData(".3339", ".6679", 3)]
    [InlineData(".3330", ".6670", 3)]
    [InlineData(".333(10)", ".667(10)", 1)] // 261220Ch: 不確かさ付きの 2/3 を切り捨てて .666 にしない
    [InlineData(".333(1)", ".667(1)", 1)]
    [InlineData(".3330(1)", ".6670(1)", 3)]
    [InlineData(".3339(1)", ".6679(1)", 3)]
    public void StoredPrecisionDeterminesWhetherThirdsAreRestored(string x, string y, int n)
    {
        var stored = new Crystal2 { sym = 430, CellTexts = ["4","4","6","90","90","120"],
            //atoms = [new() { AtomNo = 14, PositionTexts = [x, y, ".17"], IsIso = false, IsU = false, // 261225Cl 変更前: 占有率 1 (省略) では、近くに重なる 3 個は 1 個の原子に戻る (SpecialPositionSnapTests)
            atoms = [new() { AtomNo = 14, PositionTexts = [x, y, ".17"], OccText = ".3", IsIso = false, IsU = false, // 261225Cl 変更: 分かれた席として成り立つ占有率にする
                AnisoTexts = [".01",".01",".02",".005","0",".003(1)"] }] };
        var crystal = Crystal2.Deserialize(stored.Serialize()).ToCrystal();
        var a = Assert.Single(crystal.Atoms);
        Assert.Equal(n, a.Multiplicity);
        Assert.Equal(n == 1 ? 0 : 0.003, a.Dsf.Aniso31, 12);
        Assert.Equal(n == 1, double.IsNaN(a.Dsf.Aniso31_err));
        var copy = Crystal2.Deserialize(crystal.ToCrystal2().Serialize()).ToCrystal();
        Assert.Equal(n, copy.Atoms[0].Multiplicity);
        Assert.Equal(a.X, copy.Atoms[0].X, 12);
        Assert.Equal(a.Y, copy.Atoms[0].Y, 12);
        Assert.Equal(a.X_err, copy.Atoms[0].X_err, 12);
        Assert.Equal(a.Y_err, copy.Atoms[0].Y_err, 12);
        Assert.Equal(a.Dsf.Aniso31, copy.Atoms[0].Dsf.Aniso31, 12);
        Assert.Equal(a.Dsf.Aniso31_err, copy.Atoms[0].Dsf.Aniso31_err);
    }

    [Theory] // 261220Ch 追加
    [InlineData(".9999", false)]
    [InlineData(".0005", true)]
    [InlineData("0", true)]
    public void EarlierMasterCannotReuseChangedEquivalentPositions(string y, bool valid)
    {
        var crystal = new Crystal2 { sym = 18, CellTexts = ["4","5","6","90","92","90"],
            atoms = [new() { AtomNo = 14, PositionTexts = [".23", y, ".37"], OccText = ".5", IsIso = true, IsoText = ".5" }] }.ToCrystal();
        var fp = MasterPatternFile.CrystalFingerprint(crystal);
        var older = new MasterPatternFileInfo { PhysicsVersion = "261201", BeamEnergyKeV = 20,
            CrystalFingerprint = System.Text.RegularExpressions.Regex.Replace(fp, @",m\d+", "") };
        Assert.Equal(valid, MasterPatternFile.CheckCompatibility(older, crystal, 20) == null);
        Assert.Contains(",m" + crystal.Atoms[0].Multiplicity, fp);
        var current = new MasterPatternFileInfo { PhysicsVersion = MasterPatternFile.PhysicsVersion, BeamEnergyKeV = 20, CrystalFingerprint = fp };
        Assert.Null(MasterPatternFile.CheckCompatibility(current, crystal, 20));
        current.CrystalFingerprint = fp.Replace(",m" + crystal.Atoms[0].Multiplicity, ",m99");
        Assert.NotNull(MasterPatternFile.CheckCompatibility(current, crystal, 20));
    }
}
