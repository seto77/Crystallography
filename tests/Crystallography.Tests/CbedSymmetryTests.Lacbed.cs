using Xunit;

namespace Crystallography.Tests;

public partial class CbedSymmetryTests
{
    [Theory] // 261221Ch 追加: 端、中心、円外も含む。厚さの順と着衣の選択も通常 CBED と同じにする。
    [InlineData(false, false, false, 7)]
    [InlineData(false, true, true, 8)]
    [InlineData(true, true, false, 6)]
    [InlineData(true, false, true, 5)]
    public void Lacbed_RetainsOnlyRawDirectBeam(bool dressed, bool symmetry, bool uneven, int width)
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(SiOrigin1Cif).ToCrystal();
        var rot = ZoneToZ(crystal, 1, 1, 0);
        var dirs = Grid(width, dressed ? .0003 : .012);
        double[] thick = uneven ? [10, 30, 35] : [0, 20, 40];
        var owner = new BetheMethod(crystal)
        {
            CbedLegacyUseSymmetry = symmetry,
            CbedBeamSelection = dressed ? BetheMethod.CbedBeamSelectionMethod.DressedTail : BetheMethod.CbedBeamSelectionMethod.Legacy,
            CbedDressedTail = BetheMethod.CbedDressedTailDefaults with
            {
                N = 60, PoolRadiusNm = 20, CoreRadiusNm = double.NaN, NeighborRadiusNm = double.NaN,
                PatchRadiusMrad = 1e-6, UseSymmetry = symmetry
            },
            DressedTailMemoryForTest = (64L << 30, 32L << 30)
        };
        var full = RunOutput(owner, () => owner.RunCBED(32, 200, rot, thick, dirs, false));
        Assert.Null(full.Error);
        var reference = Assert.IsType<BetheMethod.CbedSimulationResult>(full.Result);
        Assert.Equal(owner.CbedBeamSelection, reference.Used);
        Action run = () => owner.RunCBED(32, 200, rot, thick, dirs, true);
        owner.CbedCompiledDisksHookForTest = _ => owner.CancelCBED();
        Assert.True(RunOutput(owner, run).Cancelled);
        Assert.Same(reference, owner.ResultCbed);
        owner.CbedCompiledDisksHookForTest = null;
        var retry = RunOutput(owner, run);
        Assert.Null(retry.Error);
        var result = Assert.IsType<BetheMethod.CbedSimulationResult>(retry.Result);
        Assert.True(result.LACBED);
        Assert.Equal(reference.Used, result.Used);
        Assert.Equal(symmetry, result.SymmetryDetail.Length > 0);
        for (int t = 0; t < thick.Length; t++)
        {
            var disk = Assert.Single(result.Disks[t]);
            Assert.Equal((0, 0, 0), (disk.H, disk.K, disk.L));
            Assert.Same(disk.RawAmplitudes, disk.Amplitudes);
            var direct = Assert.Single(reference.Disks[t], d => (d.H, d.K, d.L) == (0, 0, 0));
            for (int r = 0; r < dirs.Length; r++)
                Assert.InRange((direct.RawAmplitudes[r] - disk.RawAmplitudes[r]).Magnitude, 0, 1e-11);
        }
    }
}
