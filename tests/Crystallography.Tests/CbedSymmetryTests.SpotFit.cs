using MathNet.Numerics;
using System.ComponentModel;
using Xunit;

namespace Crystallography.Tests;

public partial class CbedSymmetryTests
{
    // 261221Ch 追加: 取消・失敗も同じ完了通知から確認する。
    private static RunWorkerCompletedEventArgs RunOutput(BetheMethod owner, Action start)
    {
        using var done = new ManualResetEventSlim();
        RunWorkerCompletedEventArgs completed = null;
        void Complete(object sender, RunWorkerCompletedEventArgs e) // 261221Ch 追加
        {
            completed = e;
            done.Set();
        }
        owner.CBED_Completed += Complete;
        try
        {
            start();
            Assert.True(done.Wait(TimeSpan.FromMinutes(3)));
            return completed;
        }
        finally { owner.CBED_Completed -= Complete; }
    }

    [Fact] // 261221Ch 追加
    public void SpotFit_AllScalesAndResidualsMatchRawDisks()
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var dirs = Grid(9, .012);
        double[] z = [10, 20, 30];
        var full = RunLegacy(crystal, rot, dirs, z, false, 16).ResultCbed;
        var obs = full.Disks[0].Take(8).Select((d, i) => (d.H, d.K, d.L, A: 1.0 / (i + 1))).ToList();
        obs.Add((1111, 1111, 1111, .7));
        obs.Add((obs[1].H, obs[1].K, obs[1].L, .35));
        var scores = new (double Scale, double Residual)?[z.Length, dirs.Length];
        var owner = new BetheMethod(crystal)
        {
            CbedLegacyUseSymmetry = true,
            CbedSpotScoreHookForTest = (t, r, a, res) => scores[t, r] = (a, res),
            CbedCompiledDisksHookForTest = _ => throw new Exception("unexpected disk assembly")
        };
        var input = obs.ToArray();
        var done = RunOutput(owner, () =>
        {
            owner.RunCBED(16, 200, rot, z, dirs, false, spots: input);
            Array.Clear(input);
        });
        Assert.Null(done.Error);
        Assert.Null(owner.ResultCbed);
        var best = Assert.IsType<BetheMethod.CbedSpotFit>(done.Result);

        // 261221Ch 追加: 旧版と同じ厚さ・画素・観測の順に、全ディスクの生の波で独立に採点する。
        var pairs = (from s in obs
                     let found = Enumerable.Range(0, full.Beams.Length).Where(i => full.Beams[i].Index == (s.H, s.K, s.L)).ToArray()
                     where found.Length == 1
                     select (Index: found[0], s.A)).ToArray();
        double min = double.PositiveInfinity, scale = 0;
        int bt = -1, br = -1;
        for (int t = 0; t < z.Length; t++)
            for (int r = 0; r < dirs.Length; r++)
            {
                double numer = pairs.Sum(c => c.A * full.Disks[t][c.Index].RawAmplitudes[r].MagnitudeSquared());
                double denom = pairs.Sum(c => Math.Pow(full.Disks[t][c.Index].RawAmplitudes[r].MagnitudeSquared(), 2));
                if (denom == 0) { Assert.Null(scores[t, r]); continue; }
                double a = numer / denom;
                double residual = pairs.Sum(c => Math.Pow(c.A - a * full.Disks[t][c.Index].RawAmplitudes[r].MagnitudeSquared(), 2));
                Assert.True(scores[t, r].HasValue);
                Assert.Equal(a, scores[t, r].Value.Scale, 12);
                Assert.Equal(residual, scores[t, r].Value.Residual, 12);
                if (min > residual) (bt, br, scale, min) = (t, r, a, residual);
            }
        Assert.Equal((bt, br), (best.ThicknessIndex, best.Pixel));
        Assert.Equal(z[bt], best.Thickness);
        Assert.Equal(0, (dirs[br] - best.Direction).Length);
        Assert.Equal(scale, best.Scale, 12);
        Assert.Equal(min, best.Residual, 12);
    }

    [Fact] // 261221Ch 追加
    public void SpotFit_TiesMissingDuplicatesCancellationAndRetry()
    {
        Assert.Equal(new[] { (1, .2), (1, .5) }, BetheMethod.MatchCbedSpots(
            [(1, 2, 3), (0, 0, 0), (1, 2, 3)], [(1, 2, 3, .1), (0, 0, 0, .2), (9, 9, 9, .4), (0, 0, 0, .5)]));
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var owner = new BetheMethod(crystal);
        var dirs = Grid(5, .002);
        double[] z = [30, 20, 10];
        var none = RunOutput(owner, () => owner.RunCBED(12, 200, rot, z, dirs, false, spots: [(555, 555, 555, .5)]));
        Assert.True(double.IsPositiveInfinity(Assert.IsType<BetheMethod.CbedSpotFit>(none.Result).Residual));
        owner.CbedSpotScoreHookForTest = (_, _, _, _) => owner.CancelCBED();
        Action fit = () => owner.RunCBED(12, 200, rot, z, dirs, false, spots: [(0, 0, 0, 0.0)]);
        Assert.True(RunOutput(owner, fit).Cancelled);
        Assert.Null(owner.ResultCbed);
        owner.CbedSpotScoreHookForTest = null;
        var best = Assert.IsType<BetheMethod.CbedSpotFit>(RunOutput(owner, fit).Result);
        Assert.Equal((0, 1, 0.0, 0.0), (best.ThicknessIndex, best.Pixel, best.Scale, best.Residual));
    }

    [NativeNumericFact] // 261221Ch 追加
    public void SpotFit_NumericFailureDoesNotPublish()
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var owner = new BetheMethod(crystal) { CbedCheckFlagsForTest = NativeWrapper.NumericCheckFlags.TestForceNoConvergence };
        var done = RunOutput(owner, () => owner.RunCBED(12, 200, rot, [20], Grid(5, .002), false,
            BetheMethod.Solver.Eigen_Eigen, 2, spots: [(0, 0, 0, 1.0)]));
        Assert.IsType<NumericFailureException>(done.Error);
        Assert.Null(owner.ResultCbed);
    }
}
