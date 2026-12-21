using MathNet.Numerics;
using Xunit;

namespace Crystallography.Tests;

public partial class CbedSymmetryTests
{
    // 261221Ch 追加: Au [001] と並進の位相がある Si (原点 1) の重なったディスクまで比べる。
    private const string GoldCif = """
        data_Au
        _cell_length_a 4.078
        _cell_length_b 4.078
        _cell_length_c 4.078
        _cell_angle_alpha 90
        _cell_angle_beta 90
        _cell_angle_gamma 90
        _symmetry_space_group_name_H-M 'F m -3 m'
        loop_
        _atom_site_label
        _atom_site_type_symbol
        _atom_site_fract_x
        _atom_site_fract_y
        _atom_site_fract_z
        Au1 Au 0 0 0
        """;

    [Theory] // 261221Ch 追加
    [InlineData(false, false)]
    [InlineData(false, true)]
    [InlineData(true, false)]
    [InlineData(true, true)]
    public void AutomaticSymmetry_MatchesAllDirectionsIncludingOverlaps(bool gold, bool axis110)
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(gold ? GoldCif : SiOrigin1Cif).ToCrystal();
        var rot = axis110 ? ZoneToZ(crystal, 1, 1, 0) : new Matrix3D();
        var dirs = Grid(9, .012);
        double[] z = [20, 40];
        var full = RunLegacy(crystal, rot, dirs, z, false, 32).ResultCbed;
        Assert.Equal(BetheMethod.CbedSymmetrySkipReason.Disabled, full.SymmetrySkipReason);
        Assert.Contains(full.Disks[0], d => !d.RawAmplitudes.SequenceEqual(d.Amplitudes));
        foreach (bool lacbed in new[] { false, true })
        {
            var owner = new BetheMethod(crystal);
            var done = RunOutput(owner, () => owner.RunCBED(32, 200, rot, z, dirs, lacbed));
            Assert.Null(done.Error);
            var result = Assert.IsType<BetheMethod.CbedSimulationResult>(done.Result);
            Assert.Equal(BetheMethod.CbedSymmetrySkipReason.None, result.SymmetrySkipReason);
            Assert.StartsWith("symmetry ", result.SymmetryDetail);
            Assert.InRange(result.NumericStats.Directions, 1, result.ValidDirectionCount - 1);
            for (int t = 0; t < z.Length; t++)
                for (int g = 0; g < result.Disks[t].Length; g++)
                {
                    var a = full.Disks[t][g];
                    var b = result.Disks[t][g];
                    for (int r = 0; r < dirs.Length; r++)
                    {
                        Assert.InRange((a.RawAmplitudes[r] - b.RawAmplitudes[r]).Magnitude, 0, 1e-10);
                        var expected = lacbed ? a.RawAmplitudes[r] : a.Amplitudes[r];
                        Assert.InRange((expected - b.Amplitudes[r]).Magnitude, 0, 1e-10);
                        Assert.InRange(Math.Abs(expected.MagnitudeSquared() - b.Amplitudes[r].MagnitudeSquared()), 0, 1e-10);
                    }
                }
        }
    }

    [Theory] // 261221Ch 追加: 同じ所有元で成功→不成立。前回の対称の表示を引き継がない。
    [InlineData(BetheMethod.CbedSymmetrySkipReason.NoVerifiedMapping)]
    [InlineData(BetheMethod.CbedSymmetrySkipReason.NonLocalAbsorption)]
    [InlineData(BetheMethod.CbedSymmetrySkipReason.TensorAbsorption)]
    public void AutomaticSymmetry_FallsBackAndReportsReason(BetheMethod.CbedSymmetrySkipReason reason)
    {
        var c = ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal();
        var owner = new BetheMethod(c);
        var rot = new Matrix3D();
        var dirs = Grid(6, .002);
        Action run = () => owner.RunCBED(16, 200, rot, [20], dirs, false);
        Assert.Null(RunOutput(owner, run).Error);
        Assert.NotEmpty(owner.CbedSymmetryDetail);
        if (reason == BetheMethod.CbedSymmetrySkipReason.TensorAbsorption)
            foreach (var a in c.Atoms)
                a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0,
                    [.003, .005, .007, 0, 0, 0], new double[6], (c.A, c.B, c.C, c.Alpha, c.Beta, c.Gamma));
        else if (reason == BetheMethod.CbedSymmetrySkipReason.NonLocalAbsorption)
            owner.UseNonLocalAbsorption = true;
        else
            rot = BetheEigenReuseTests.TiltedSi().Rotation;
        var done = RunOutput(owner, run);
        Assert.Null(done.Error);
        var result = Assert.IsType<BetheMethod.CbedSimulationResult>(done.Result);
        Assert.Empty(owner.CbedSymmetryDetail);
        Assert.Equal(reason, result.SymmetrySkipReason);
        Assert.Equal(result.ValidDirectionCount, result.NumericStats.Directions);
        owner.CbedLegacyUseSymmetry = false;
        Assert.Null(RunOutput(owner, run).Error);
        for (int g = 0; g < result.Disks[0].Length; g++)
            for (int r = 0; r < dirs.Length; r++)
                Assert.InRange((result.Disks[0][g].RawAmplitudes[r] - owner.Disks[0][g].RawAmplitudes[r]).Magnitude, 0, 1e-11);
    }
}
