using System.IO;
using Xunit;
using Dist = Crystallography.EbsdMonteCarloDistribution;

namespace Crystallography.Tests;

// 261221Ch 追加: 輸送とその後の再集計を分けて検査する。固有分解には依存しない。
[Collection("Bethe global settings")]
public class EbsdElectronSampleTests
{
    // 261221Ch 追加
    [Fact]
    public void TransportUsesValuesIncludingEffectiveBAndNumberDensities()
    {
        var a = EbsdMemoOrderTests.RockSalt("same", 0.42, 12, 8, 0.005, 0.005);
        var b = EbsdMemoOrderTests.RockSalt("other", 0.42, 12, 8, 0.005, 0.005);
        double t = EbsdSimulationConditions.DefaultDetector().SampleTilt;
        var key = EbsdTransportKey.Capture(a, 20, t, 2);
        Assert.Equal(key, EbsdTransportKey.Capture(b, 20, t, 2));
        var copy = new Crystal(a);
        copy.RotationMatrix = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.3);
        Assert.Equal(key, EbsdTransportKey.Capture(copy, 20, t, 2));
        var changedCell = EbsdMemoOrderTests.RockSalt("same", 0.420000001, 12, 8, 0.005, 0.005);
        Assert.Equal(MasterPatternFile.CrystalFingerprint(a), MasterPatternFile.CrystalFingerprint(changedCell));
        Assert.NotEqual(MasterPatternFile.CrystalFingerprint(a, fullPrecision: true), MasterPatternFile.CrystalFingerprint(changedCell, fullPrecision: true));
        Assert.NotEqual(key.Density, EbsdTransportKey.Capture(changedCell, 20, t, 2).Density);
        var changedSpecies = EbsdMemoOrderTests.RockSalt("same", 0.42, 13, 8, 0.005, 0.005);
        Assert.NotEqual(key.Composition, EbsdTransportKey.Capture(changedSpecies, 20, t, 2).Composition);
        var changedB = EbsdMemoOrderTests.RockSalt("same", 0.42, 12, 8, 0.005, 0.005000001);
        Assert.NotEqual(key.MeanBNm2, EbsdTransportKey.Capture(changedB, 20, t, 2).MeanBNm2);
        b.Atoms[0].Occ = Math.BitDecrement(b.Atoms[0].Occ);
        Assert.NotEqual(key.Composition, EbsdTransportKey.Capture(b, 20, t, 2).Composition);
        a.Atoms[0].Multiplicity++;
        Assert.NotEqual(key.Composition, EbsdTransportKey.Capture(a, 20, t, 2).Composition);
        Assert.Equal(key, EbsdTransportKey.Capture(copy, 20, t, 2));
        Assert.NotEqual(key, EbsdTransportKey.Capture(copy, Math.BitIncrement(20.0), t, 2));
        Assert.NotEqual(key, EbsdTransportKey.Capture(copy, 20, Math.BitIncrement(t), 2));
        Assert.NotEqual(key, EbsdTransportKey.Capture(copy, 20, t, Math.BitIncrement(2.0)));
    }

    // 261221Ch 追加
    [Fact]
    public void OnlySuccessfulTransportIsReusableAndExplicitRunDrawsAgain()
    {
        var crystal = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        double t = EbsdSimulationConditions.DefaultDetector().SampleTilt;
        const int n = 4096;
        var first = EbsdElectronSample.Obtain(crystal, 20, t, 2, n, maxParallelism: 2);
        Assert.NotEmpty(first.Electrons);
        Assert.Equal(n, first.Completed);
        var hit = EbsdElectronSample.Obtain(new Crystal(crystal), 20, t, 2, n, first, (_, _) => Assert.Fail("Unexpected transport"));
        Assert.Same(first, hit);
        using var cts = new CancellationTokenSource();
        EbsdElectronSample current = first;
        Assert.ThrowsAny<OperationCanceledException>(() =>
            current = EbsdElectronSample.Obtain(crystal, 20, t, 2, n, null, (_, _) => cts.Cancel(), cts.Token, 1));
        Assert.Same(first, current);
        Assert.ThrowsAny<OperationCanceledException>(() =>
            EbsdElectronSample.Obtain(crystal, 20, t, 2, n, first, cancellationToken: cts.Token));
        current = EbsdElectronSample.Obtain(crystal, 20, t, 2, n, maxParallelism: 2);
        Assert.NotSame(first.Electrons, current.Electrons);
        Assert.Same(current, EbsdElectronSample.Obtain(crystal, 20, t, 2, n, current));
        Assert.NotSame(current, EbsdElectronSample.Obtain(crystal, 20, t, 2, n - 1, current, maxParallelism: 2));
        Assert.NotSame(current, EbsdElectronSample.Obtain(crystal, 20, t, 3, n, current, maxParallelism: 2));
    }

    // 261221Ch 追加
    [Fact]
    public void FileRequiresProofOfTransportRecordingAndCompletion()
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        var k = EbsdTransportKey.Capture(c, 20, -1, 2);
        var info = new MasterPatternFileInfo { BeamEnergyKeV = 20, McSampleTiltRad = -1, McEnergyThresholdKeV = 2,
            McIncidentCount = 100, BackscatteredElectronCount = 1, McTransport = k };
        EbsdBackscatteredElectron[] electrons = [default];
        Assert.NotNull(EbsdElectronSample.FromFile(info, electrons, k, 100));
        foreach (var other in new[] { k with { Composition = "1:2" }, k with { Density = k.Density + 1 },
            k with { Z = k.Z + 1 }, k with { A = k.A + 1 }, k with { Valence = 3.5 }, k with { MeanJEv = 50 },
            k with { MeanBNm2 = 0.02 }, k with { EnergyKeV = 15 }, k with { TiltRad = -0.9 },
            k with { CutoffKeV = 3 }, k with { AcceptanceKeV = 3 }, k with { BandGapEv = 2 },
            k with { Elastic = k.Elastic + 1 }, k with { Inelastic = k.Inelastic + 1 }, k with { Stopping = k.Stopping + 1 },
            k with { TransportVersion = "old" }, k with { Recording = "exit" } })
            Assert.Null(EbsdElectronSample.FromFile(info, electrons, other, 100));
        Assert.Null(EbsdElectronSample.FromFile(info, [], k, 100));
        Assert.Null(EbsdElectronSample.FromFile(info, [default, default], k, 100));
        Assert.Null(EbsdElectronSample.FromFile(info, electrons, k, 101));
        info.McIncidentCount--;
        Assert.Null(EbsdElectronSample.FromFile(info, electrons, k, 100));
        info.McIncidentCount++;
        info.McTransport = null;
        Assert.Null(EbsdElectronSample.FromFile(info, electrons, k, 100));
    }

    // 261221Ch 追加: 同じ float32 読込列を一括処理に直接渡した結果と比較。手動軸・検出器・マスターの変更は輸送を呼ばない。
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void RoundTripAndRebuildMatchDirectBinningAndProjection(bool manual)
    {
        var c = EbsdMemoOrderTests.RockSalt("A", 0.42, 12, 8, 0.005, 0.005);
        var d = EbsdSimulationConditions.DefaultDetector();
        var shifted = d.WithOffset(5, 0, 8);
        int n = 32000;
        var first = EbsdElectronSample.Obtain(c, 20, d.SampleTilt, 2, n, maxParallelism: 2);
        var path = Path.Combine(Path.GetTempPath(), Guid.NewGuid() + ".rpmp");
        try
        {
            var actual = EbsdElectronSample.Obtain(c, 20, shifted.SampleTilt, 2, n, first, (_, _) => Assert.Fail("Detector triggered transport"));
            Assert.Same(first.Electrons, actual.Electrons);
            var raw = actual.Electrons.Select(e => (e.HasLastInelasticEvent ? e.LastInelasticDepth : e.Depth, e.Vec, e.Energy)).ToArray();
            var (loss, _) = Dist.ComputeRangesFromMC(raw, 20);
            var upper = Dist.ComputePathLengthUpperBound(raw, d.SampleTilt, shifted);
            var grid = Dist.ComputeGridFromRanges(20, loss, upper);
            double[] energies = manual ? [20, 17, 14, 11] : grid.energies;
            double[] depths = manual ? [1, 4, 10, 20] : grid.depths;
            const int size = 8;
            var planes = (from energy in energies from depth in depths select
                Enumerable.Range(0, size * size).Select(i => (float)(depth * (energy + i))).ToArray()).ToArray();
            var mp = new MasterPattern(size, energies, depths, planes, planes);
            var info = new MasterPatternFileInfo { BeamEnergyKeV = 20, McSampleTiltRad = d.SampleTilt, McEnergyThresholdKeV = 2, McIncidentCount = n,
                McTransport = actual.Key, MaxNumOfBloch = 40 };
            MasterPatternFile.Save(mp, path, info, actual.Electrons);
            var (saved, header, electrons) = MasterPatternFile.Load(path);
            var restored = EbsdElectronSample.FromFile(header, electrons, first.Key, n);
            Assert.NotNull(restored);
            Assert.Same(electrons, restored.Electrons);
            var hit = EbsdElectronSample.Obtain(c, 20, shifted.SampleTilt, 2, n, restored, (_, _) => Assert.Fail("Unexpected transport"));
            Assert.Same(restored, hit);
            var direct = EbsdSimulation.Load(path, new EbsdSimulationConditions { Detector = shifted });
            var source = hit.Electrons.Select(e => (e.HasLastInelasticEvent ? e.LastInelasticDepth : e.Depth, e.Vec, e.Energy)).ToArray();
            var dist = new Dist(source, 20, shifted.SampleTilt, energies, depths, energyWeightDeadKeV: 2);
            Assert.True(dist.MatchesGridOf(saved));
            Assert.Equal(direct.Distribution.Energies, dist.Energies);
            Assert.Equal(direct.Distribution.Depths, dist.Depths);
            for (int i = 0; i < dist.BinCount; i++)
                for (int j = 0; j < dist.BinCount; j++)
                {
                    Assert.Equal(direct.Distribution.BinFraction[i, j], dist.BinFraction[i, j], 12);
                    Assert.Equal(direct.Distribution.BinWeights[i, j], dist.BinWeights[i, j]);
                    Assert.Equal(direct.Distribution.BinAbsoluteSliceWeights[i, j], dist.BinAbsoluteSliceWeights[i, j]);
                }
            var view = new EbsdRasterView(shifted.PixelSize / 2, shifted.PixelSize / 2, 0, 0,
                shifted.WidthPx * shifted.PixelSize / 2, shifted.HeightPx * shifted.PixelSize / 2, shifted.XMirror, shifted.DetX);
            var composer = new EbsdPatternComposer { BeamEnergyKeV = 20, CoherenceLossDecayKeV = 0.8 };
            composer.UpdateTiltCoefficients(shifted.DetTilt, shifted.SampleTilt, shifted.DetY, shifted.DetZ);
            var image = new double[shifted.WidthPx * shifted.HeightPx];
            composer.BuildLookupTable(saved, Matrix3D.IdentityMatrix, shifted.WidthPx, shifted.HeightPx, view);
            composer.ApplyWeightedModel2(image, shifted.WidthPx, shifted.HeightPx, saved, dist, view);
            Assert.Contains(image, v => v > 0);
            var reference = direct.Pattern(Matrix3D.IdentityMatrix);
            Assert.InRange(image.Zip(reference, (a, b) => Math.Abs(a - b)).Max(), 0, 1e-12);
            info.McTransport = null;
            MasterPatternFile.Save(mp, path, info, electrons);
            var legacy = MasterPatternFile.Load(path);
            Assert.Null(EbsdElectronSample.FromFile(legacy.Info, legacy.BackscatteredElectrons, first.Key, n));
        }
        finally { File.Delete(path); }
    }
}
