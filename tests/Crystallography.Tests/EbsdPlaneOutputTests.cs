using System.Collections.Concurrent;
using System.Drawing;
using System.Reflection;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261223Cl 新規: マスターパターンの強度を float の平面へ直接書く経路 (BetheMethod.EbsdPlaneOutput) と、構築の終わり方 (完了・中断・失敗)</summary>
[Collection("Bethe global settings")]
public class EbsdPlaneOutputTests
{
    private static readonly double[] Energies = [15.0, 20.0], Depths = [5.0, 10.0, 20.0];

    private static Crystal Silicon()
    {
        var c = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        foreach (var a in c.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], c.CellValue);
        c.NotifyStructureChanged();
        return c;
    }

    /// <summary>六方の格子 (方向の無いセルがある) を使う結晶</summary>
    private static Crystal Hexagonal()
    {
        var series = Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 143);
        var cell = (0.32094, 0.32094, 0.52108, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3);
        Atoms[] atoms = [new("Mg1", 12, 0, 0, null, series, new Vector3DBase(0.1, 0.2, 0.3), 1,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell))];
        return new Crystal(cell, null, series, "P3 (EbsdPlaneOutputTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    /// <summary>計算し、平面 (直接) か、Disks の振幅の 2 乗 (従来の口) を同じ並びで返す</summary>
    private static (float[][] Planes, int[] Progress, bool DisksUsed) Run(Crystal crystal, bool direct, bool tds, bool dressedTail)
    {
        const int gs = 16;
        var hex = MasterPattern.ShouldUseHexGrid(crystal.Symmetry);
        Vector3DBase[] Half(MasterPattern.Hemisphere h) => hex ? MasterPattern.CreateDirectionsHex(gs, h) : MasterPattern.CreateDirectionsSquare(gs, h);
        var bethe = new BetheMethod(crystal) { UseLocalSurfacePerBeamDirection = false };
        if (dressedTail) bethe.EbsdDressedTailResearch = new BetheMethod.EbsdDressedTailOptions { PoolRadiusNm = 12, TailRadiusNm = 8, N = 20, MaxParallelBlocks = 1 };
        int count = Energies.Length * Depths.Length;
        if (direct) bethe.EbsdPlaneOutput = (new float[count][], new float[count][]);
        var progress = new ConcurrentBag<int>();
        bethe.EBSD_ProgressChanged += (_, e) => progress.Add(e.ProgressPercentage);
        using var done = new ManualResetEventSlim(); Exception error = null;
        bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try
        {
            bethe.RunEBSDNew(16, Energies, Matrix3D.IdentityMatrix, Depths, [.. Half(MasterPattern.Hemisphere.PositiveZ), .. Half(MasterPattern.Hemisphere.NegativeZ)],
                BetheMethod.Solver.Auto, 4, false, tds, false);
            Assert.True(done.Wait(TimeSpan.FromMinutes(5)));
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Null(error);
        // 進捗の通知はスレッドプールで後から届きうる
        int last = direct ? BetheMethod.EbsdPlaneProgressScale : 2 * gs * gs * Energies.Length;
        Assert.True(SpinWait.SpinUntil(() => progress.Contains(last), TimeSpan.FromSeconds(5)), $"last progress {last} not reported (max {progress.DefaultIfEmpty().Max()})");
        if (direct) return ([.. bethe.EbsdPlaneOutput.Value.Positive, .. bethe.EbsdPlaneOutput.Value.Negative], [.. progress], bethe.Disks != null);
        var amplitudes = bethe.Disks.SelectMany(d => d).Select(d => Array.ConvertAll(d.Amplitudes, a => (float)(a.Real * a.Real))).ToArray();
        return ([.. amplitudes.Select(a => a[..(gs * gs)]), .. amplitudes.Select(a => a[(gs * gs)..])], [.. progress], true);
    }

    private static void CheckSame(Crystal crystal, bool tds, bool dressedTail)
    {
        var expected = Run(crystal, false, tds, dressedTail);
        var actual = Run(crystal, true, tds, dressedTail);
        Assert.False(actual.DisksUsed); // 直接書くときは、大きな Complex の配列を持たない
        Assert.Equal(BetheMethod.EbsdPlaneProgressScale, actual.Progress.Max());
        Assert.InRange(actual.Progress.Length, 1, 1100); // 0.1 % 刻みに間引く (並列の追い越しの分だけ増えうる)
        Assert.Equal(expected.Planes.Length, actual.Planes.Length);
        Assert.Contains(actual.Planes[0], v => v > 0);
        for (int p = 0; p < expected.Planes.Length; p++)
        {
            Assert.Equal(expected.Planes[p].Length, actual.Planes[p].Length);
            for (int i = 0; i < expected.Planes[p].Length; i++)
                Assert.True(Math.Abs(expected.Planes[p][i] - actual.Planes[p][i]) <= 1E-6 * expected.Planes[p][i], $"plane {p}, cell {i}: {expected.Planes[p][i]:g9} / {actual.Planes[p][i]:g9}");
        }
    }

    [Theory]
    [InlineData(false, false)]
    [InlineData(false, true)]
    [InlineData(true, false)]
    [InlineData(true, true)]
    public void DirectPlanesMatchTheDiskPath(bool hexagonal, bool tds) => CheckSame(hexagonal ? Hexagonal() : Silicon(), tds, false);

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void DirectPlanesMatchTheDiskPathWithDressedTail(bool hexagonal) => CheckSame(hexagonal ? Hexagonal() : Silicon(), false, true);

    /// <summary>知らせをためておく文脈。計算が終わってから、完了の知らせを処理するまでの間を作る (画面のスレッドが忙しいときと同じ)</summary>
    private sealed class QueuedContext : SynchronizationContext, IDisposable
    {
        private readonly ConcurrentQueue<(SendOrPostCallback D, object State)> queue = new();
        private readonly ManualResetEventSlim finished = new();
        public override void Post(SendOrPostCallback d, object state) => queue.Enqueue((d, state));
        public override SynchronizationContext CreateCopy() => this;
        public override void OperationCompleted() => finished.Set(); // BackgroundWorker は完了の知らせを積んだ後にこれを呼ぶ
        public void WaitForWorker() => Assert.True(finished.Wait(TimeSpan.FromMinutes(5)));
        public void Pump() { while (queue.TryDequeue(out var item)) item.D(item.State); }
        public void Dispose() => finished.Dispose();
    }

    /// <summary>構築し、計算が終わった後・完了の知らせの前に <paramref name="beforeCompletion"/> を行う</summary>
    private static (EBSD Ebsd, EBSD.MasterPatternCompletedEventArgs Result, List<int> Progress) Build(Action<EBSD> beforeCompletion)
    {
        var ebsd = new EBSD(); EBSD.MasterPatternCompletedEventArgs result = null; var progress = new List<int>();
        ebsd.MasterPatternCompleted += (_, e) => { Assert.Null(result); result = e; };
        ebsd.MasterPatternProgressChanged += (_, e) => progress.Add(e.ProgressPercentage);
        using var queued = new QueuedContext();
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(queued);
        try
        {
            Assert.True(ebsd.RunMasterPatternBuild(new(Silicon(), 16, Energies, Depths, 16, thread: 4)));
            Assert.True(ebsd.IsBuilding);
            queued.WaitForWorker();
            beforeCompletion?.Invoke(ebsd);
            queued.Pump();
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.NotNull(result); Assert.False(ebsd.IsBuilding);
        Assert.Same(result.MasterPattern, ebsd.MasterPattern);
        return (ebsd, result, progress);
    }

    [Fact]
    public void BuildReturnsAllPlanesAndReaches100Percent()
    {
        var (_, result, progress) = Build(null);
        Assert.Null(result.Error); Assert.False(result.Cancelled);
        Assert.All(result.MasterPattern.PositivePlanes.Concat(result.MasterPattern.NegativePlanes), p => Assert.Equal(256, p.Length));
        Assert.Equal(Energies.Length * Depths.Length, result.MasterPattern.PositivePlanes.Length);
        Assert.Contains(100, progress); Assert.All(progress, p => Assert.InRange(p, 0, 100));
    }

    [Fact] // 計算が終わった直後の中断の要求 (worker には届かない)
    public void CancelAfterTheCalculationStillDiscardsTheResult()
    {
        var (ebsd, result, _) = Build(e => e.CancelMasterPatternBuild());
        Assert.True(result.Cancelled); Assert.Null(result.Error); Assert.Null(result.MasterPattern);

        // 次の構築に、前の中断の要求を持ち越さない
        using var done = new ManualResetEventSlim(); EBSD.MasterPatternCompletedEventArgs next = null;
        ebsd = new EBSD(); ebsd.CancelMasterPatternBuild();
        ebsd.MasterPatternCompleted += (_, e) => { next = e; done.Set(); };
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        try { Assert.True(ebsd.RunMasterPatternBuild(new(Silicon(), 16, [20.0], [10.0], 16, thread: 4))); Assert.True(done.Wait(TimeSpan.FromMinutes(5))); }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.False(next.Cancelled); Assert.NotNull(next.MasterPattern);
    }

    // 261231Cl 追加: 前のマスターパターンは、新しいものができたときだけ置き換わる。構築の間に捨てたもの (結晶の変更) は戻らず、空きメモリが足りなければ開始時に手放す
    [Theory]
    [InlineData("success", 32 << 10, false)]
    [InlineData("cancel", 32 << 10, true)]
    [InlineData("failure", 32 << 10, true)]
    [InlineData("clear", 32 << 10, false)]
    [InlineData("cancel", 0, false)]
    public void PreviousMasterPatternSurvivesAnUnfinishedBuild(string end, int freeMiB, bool kept)
    {
        var ebsd = new EBSD { DressedTailMemoryForTest = (64L << 30, (long)freeMiB << 20) };
        var previous = new MasterPattern(16, [20.0], [10.0], [new float[256]], [new float[256]], MasterPattern.Types.Square);
        Assert.True(ebsd.SetMasterPattern(previous));
        EBSD.MasterPatternCompletedEventArgs result = null; ebsd.MasterPatternCompleted += (_, e) => result = e;
        using var queued = new QueuedContext();
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(queued);
        try
        {
            Assert.True(ebsd.RunMasterPatternBuild(new(Silicon(), 16, [20.0], [10.0], 16, thread: 4)));
            Assert.Same(freeMiB > 0 ? previous : null, ebsd.MasterPattern); // 構築の間
            queued.WaitForWorker();
            if (end == "cancel") ebsd.CancelMasterPatternBuild();
            if (end == "clear") { ebsd.CancelMasterPatternBuild(); ebsd.ClearMasterPattern(); }
            if (end == "failure") ((BetheMethod)typeof(EBSD).GetField("masterPatternBethe", BindingFlags.Instance | BindingFlags.NonPublic)!.GetValue(ebsd)).EbsdPlaneOutput.Value.Negative[0] = null;
            queued.Pump();
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Equal(end == "failure", result.Error != null); Assert.Equal(end is "cancel" or "clear", result.Cancelled);
        Assert.Equal(end == "success", result.MasterPattern != null); // 終わらなかった構築の知らせに、前のものを入れない
        Assert.Same(kept ? previous : result.MasterPattern, ebsd.MasterPattern);
    }

    [Theory] // 平面が欠けた・大きさが違うのに「成功」にしない
    [InlineData(true)]
    [InlineData(false)]
    public void IncompletePlanesAreAFailure(bool missing)
    {
        var (_, result, _) = Build(e =>
        {
            var bethe = (BetheMethod)typeof(EBSD).GetField("masterPatternBethe", BindingFlags.Instance | BindingFlags.NonPublic)!.GetValue(e);
            Assert.Null(bethe.Disks);
            bethe.EbsdPlaneOutput.Value.Negative[1] = missing ? null : new float[10];
        });
        Assert.IsType<InvalidOperationException>(result.Error); Assert.Contains("1 of 12 planes", result.Error.Message);
        Assert.False(result.Cancelled); Assert.Null(result.MasterPattern);
    }

    /// <summary>メモリの見積もり = 平面と作業領域 (1 点 4·E·D + 16·D + 256 バイト、両半球) + 代表方向の前計算 (上限つき)</summary>
    [Fact]
    public void MemoryEstimateCountsThePlanesAndTheRepresentativeDirections()
    {
        const long planes = 2 * 64 * 64 * (4 * 16 * 40 + 16 * 40 + 256);
        // Si (原子 8 個、m-3m): 代表は 32·33/2 方向、32 本で 1 方向 3·(2·32²·16 + 32·8·16 + 32·512) バイト
        Assert.Equal(planes + 528 * 159_744, EBSD.EstimateBuildMemory(Silicon(), 32, 64, 16, 40, true));
        Assert.Equal(planes + 528 * (159_744 - 3 * 32 * 32 * 16), EBSD.EstimateBuildMemory(Silicon(), 32, 64, 16, 40, false));
        // 対称の低い結晶・多いビームでは、前計算は塊の予算で頭打ち
        long budget = new BetheMethod(Hexagonal()).EbsdRepresentativeChunkBudgetBytes, large = EBSD.EstimateBuildMemory(Hexagonal(), 128, 64, 16, 40, true) - planes;
        Assert.InRange(budget, 1L << 27, 2L << 30); // 使えるメモリの 1/8、最大 2 GiB
        Assert.InRange(large, budget * 98 / 100, budget);
    }

    [Fact]
    public void EmptyAxesAreRejected()
    {
        var ebsd = new EBSD();
        Assert.Throws<ArgumentException>(() => ebsd.RunMasterPatternBuild(new(Silicon(), 16, [], Depths, 16)));
        Assert.Throws<ArgumentException>(() => ebsd.RunMasterPatternBuild(new(Silicon(), 16, Energies, [], 16)));
        Assert.False(ebsd.IsBuilding);
    }
}
