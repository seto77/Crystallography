using System.Collections.Concurrent;
using System.Drawing;
using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: null 許容の作業で見つけた不具合の疑いのうち、優先度 中の組 C (研究用の口・ALCHEMI・EBSD の対称を使わないとき) の直しを確かめる
/// (.project-guidance/reports/nullable_261217/bug_suspects.md)。N1-18・N1-24・N1-42 (着衣の裾の研究用の口)、N1-43 (EBSD)、N1-20 (ALCHEMI)。
/// 研究用の static (DressedCountOnly) を触るので、全体の設定を触る試験と同じ Collection で並列に走らせない</summary>
[Collection("Bethe global settings")]
public class NullSuspectFixMediumCTests
{
    private const double KV = 200;

    private static Crystal SrTiO3()
    {
        const double a = 0.3905;
        var cell = (a, a, a, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        // 261230Cl 変更前
        //int series = 0;
        //for (var i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
        //    if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1) { series = i; break; }
        int series = Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).FirstOrDefault(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 1); // 261230Cl 変更
        Atoms Make(string name, int z, double biso, double x, double y, double zz) => new(name, z, 0, 0, null, series, new Vector3DBase(x, y, zz), 1,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, biso, 0, new double[6], new double[6], cell));
        Atoms[] atoms = [Make("Sr", 38, 0.008, 0, 0, 0), Make("Ti", 22, 0.006, 0.5, 0.5, 0.5), Make("O1", 8, 0.010, 0.5, 0.5, 0), Make("O2", 8, 0.010, 0.5, 0, 0.5), Make("O3", 8, 0.010, 0, 0.5, 0.5)];
        return new Crystal(cell, null, series, "SrTiO3 (NullSuspectFixMediumCTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    /// <summary>着衣の裾の研究用の材料: BetheMethod・プール・表 (源の表は sourceEta を渡したときだけ)・[001] の入射</summary>
    private static (BetheMethod bm, BetheMethod.DressedTailTable table, Vector3DBase k0, Vector3DBase n) Dressed(double sourceEta = double.NaN)
    {
        var bm = new BetheMethod(SrTiO3());
        bm.GetDifractedBeamAmpriltudes(5, KV, new Matrix3D(), 1);
        var kvac = UniversalConstants.Convert.EnergyToElectronWaveNumber(KV);
        var u0 = bm.getU(KV).Real.Real;
        var pool = bm.CreateBeamSelectionPool(12, buildE0: false);
        var table = bm.CreateDressedTailTable(pool, 0.05, sourceEta);
        var n = new Vector3DBase(0, 0, -1);
        return (bm, table, bm.getVecK0(kvac, u0, n, n), n);
    }

    #region N1-42・N1-18・N1-24: 着衣の裾の研究用の口
    /// <summary>N1-42: 研究用の static DressedCountOnly のまま解く口を呼ぶと InvalidOperationException (以前は H の無い結果を受けて NRE)。
    /// 数えだけの口 (BuildDressedTailBlocksResearch) は今までどおり H を作らずに返す</summary>
    [Fact]
    public void DressedCountOnly_OnlyTheCountingEntryAcceptsIt()
    {
        var (bm, table, k0, n) = Dressed();
        var original = BetheMethod.DressedCountOnly;
        try
        {
            BetheMethod.DressedCountOnly = true;
            Assert.Throws<InvalidOperationException>(() => bm.SolveDressedTailResearch(table, k0, n, 20));
            var blocks = bm.BuildDressedTailBlocksResearch(table, k0, n, 20, 0.1);
            Assert.NotEmpty(blocks.SArr);
            Assert.Null(blocks.HSS);
        }
        finally { BetheMethod.DressedCountOnly = original; }
        Assert.NotEmpty(bm.SolveDressedTailResearch(table, k0, n, 20).Gamma); // 戻せば解ける
    }

    /// <summary>N2-101: 拡張した基底の口は研究用の static DressedBlockUnionE1 を一時的に立てる。DressedCountOnly の例外 (N1-42) でも元に戻す</summary>
    [Fact]
    public void AugmentedBasis_RestoresTheStaticsOnException()
    {
        var (bm, table, k0, n) = Dressed(0);
        var (countOnly, unionE1) = (BetheMethod.DressedCountOnly, BetheMethod.DressedBlockUnionE1);
        try
        {
            BetheMethod.DressedCountOnly = true; BetheMethod.DressedBlockUnionE1 = false;
            Assert.Throws<InvalidOperationException>(() => bm.SolveDressedTailAugmentedResearch(table, k0, n, [(k0, n)], 20, 0.1, 45, [(0, 0, 0)], [(1, 0.01)], 2, [1]));
            Assert.False(BetheMethod.DressedBlockUnionE1);
        }
        finally { (BetheMethod.DressedCountOnly, BetheMethod.DressedBlockUnionE1) = (countOnly, unionE1); }
    }

    /// <summary>N1-18: 後方の源の表 (sourceEta) の無い表で源のブロックを求めると ArgumentException (以前は NRE)。表があれば作れる</summary>
    [Fact]
    public void SourceBlocks_TableWithoutSource_Throws()
    {
        var (bm, table, k0, n) = Dressed();
        var blocks = bm.BuildDressedTailBlocksResearch(table, k0, n, 20, 0.1);
        Assert.Throws<ArgumentException>(() => BetheMethod.DressedTailSourceBlocksResearch(table, blocks));

        var (bm2, table2, _, _) = Dressed(0);
        var (fss, _) = BetheMethod.DressedTailSourceBlocksResearch(table2, bm2.BuildDressedTailBlocksResearch(table2, k0, n, 20, 0.1));
        Assert.True(fss.RowCount > 0);
    }

    /// <summary>N1-18: 拡張した基底の研究用の口も、源の表の無い表では ArgumentException (以前は GalerkinBasisResearch で NRE)</summary>
    [Fact]
    public void AugmentedBasis_TableWithoutSource_Throws()
    {
        var (bm, table, k0, n) = Dressed();
        Assert.Throws<ArgumentException>(() => bm.SolveDressedTailAugmentedResearch(table, k0, n, [(k0, n)], 20, 0.1, 45, [(0, 0, 0)], [(1, 0.01)], 2, [1]));
    }

    /// <summary>N1-24: 振幅 (Amp・AtomAmp) の無い解で点源の強度を求めると ArgumentException (以前は NRE)</summary>
    [Fact]
    public void PointSource_SolutionWithoutAmplitudes_Throws()
    {
        var (bm, table, k0, n) = Dressed();
        var sol = bm.SolveDressedTailResearch(table, k0, n, 20);
        Assert.True(double.IsFinite(bm.PointSourceIntensityResearch(sol, [(0, 0, 0, 1)])));
        sol.Amp = null;
        Assert.Throws<ArgumentException>(() => bm.PointSourceIntensityResearch(sol, [(0, 0, 0, 1)]));

        // 原子位置の振幅だけを持つ解: 原子の数までは計算でき、多いと ArgumentException (以前は範囲外)
        var atomOnly = new BetheMethod.DressedTailSolution { Pool = table.Pool, PoolIndices = [0], Gamma = [Complex.Zero], AtomAmp = [Complex.One], AtomCount = 1 };
        Assert.True(double.IsFinite(bm.PointSourceIntensityResearch(atomOnly, [(0, 0, 0, 1)])));
        Assert.Throws<ArgumentException>(() => bm.PointSourceIntensityResearch(atomOnly, [(0, 0, 0, 1), (0.5, 0.5, 0.5, 1)]));
    }
    #endregion

    #region N1-43: EBSD で対称を使わないとき
    /// <summary>N1-43: 対称を使わない (恒等の写像) ときも、六方格子の六角形の外のセル (方向 null) は解かない (対称を使うときと同じ)。
    /// 以前は従来の経路では基準の向きで解いた値を入れ、着衣の裾の経路 (研究用の口) では NRE だった。
    /// N2-102: 解かないセルも進捗に数え、最後の通知 (全セル数) が出る (以前は出なかった)</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void HexGridWithoutSymmetry_SkipsCellsWithoutDirection(bool dressedTail)
    {
        // 261230Cl 変更前
        //int series = 0;
        //for (var i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
        //    if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == 143) { series = i; break; }
        int series = Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).FirstOrDefault(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 143); // 261230Cl 変更
        var cell = (0.32094, 0.32094, 0.52108, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3);
        Atoms[] atoms = [new("Mg1", 12, 0, 0, null, series, new Vector3DBase(0.1, 0.2, 0.3), 1,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell))];
        var crystal = new Crystal(cell, null, series, "P3 (NullSuspectFixMediumCTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
        Assert.True(MasterPattern.ShouldUseHexGrid(crystal.Symmetry));
        const int gs = 3; // 両半球で 18 セル (うち方向の無いもの 4)。50 件刻みの通知に重ならず、電圧ごとの最後の通知 (18・36) だけを見られる (codex2 N2-108)
        var dirs = MasterPattern.CreateDirectionsHex(gs, MasterPattern.Hemisphere.PositiveZ)
            .Concat(MasterPattern.CreateDirectionsHex(gs, MasterPattern.Hemisphere.NegativeZ)).ToArray();
        var nullCells = Enumerable.Range(0, dirs.Length).Where(i => dirs[i] == null).ToArray();
        Assert.NotEmpty(nullCells);

        var bethe = new BetheMethod(crystal) { UseLocalSurfacePerBeamDirection = false, EbsdUseMasterPatternSymmetry = false };
        if (dressedTail)
            bethe.EbsdDressedTailResearch = new BetheMethod.EbsdDressedTailOptions { PoolRadiusNm = 12, TailRadiusNm = 8, N = 20, MaxParallelBlocks = 1 };
        var reported = new ConcurrentBag<int>();
        bethe.EBSD_ProgressChanged += (_, e) => reported.Add(e.ProgressPercentage);
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunEBSDNew(16, [20.0, 25.0], Matrix3D.IdentityMatrix, [10.0], dirs, BetheMethod.Solver.Eigen_Eigen, 4, false, !dressedTail, false);
        Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "EBSD did not finish");
        Assert.Null(error);
        Assert.Equal(dressedTail ? BetheMethod.EbsdBeamSelectionMethod.DressedTail : BetheMethod.EbsdBeamSelectionMethod.Legacy, bethe.EbsdBeamSelectionUsed);
        var amplitudes = bethe.Disks[0][0].Amplitudes;
        Assert.All(nullCells, i => Assert.Equal(Complex.Zero, amplitudes[i]));
        Assert.All(Enumerable.Range(0, dirs.Length).Except(nullCells), i => Assert.True(amplitudes[i].Real > 0, $"direction #{i}: {amplitudes[i]}"));
        // 進捗の通知は (同期の文脈が無いので) スレッドプールで後から届きうる
        Assert.True(SpinWait.SpinUntil(() => reported.Contains(dirs.Length) && reported.Contains(2 * dirs.Length), TimeSpan.FromSeconds(5)),
            $"progress reported: {string.Join(", ", reported.OrderBy(v => v))} (expected {dirs.Length} and {2 * dirs.Length})");
        Assert.True(reported.Max() <= 2 * dirs.Length);
    }
    #endregion

    #region N1-20: ALCHEMI の入力
    private static AlchemiRequest Request() => new(KV, new Matrix3D(),
        AlchemiScan.Rocking1D(new Vector3DBase(0, 0, -1), new Vector3DBase(1, 0, 0), -8e-3, 8e-3, 3), [0, 20],
        [new AlchemiSiteBasis("Sr", [0]), new AlchemiSiteBasis("Ti", [1])],
        [new IonizationChannelSpec(22, IonizationShell.K)])
    { MaxNumOfBloch = 20 };

    /// <summary>N1-20: 方位・ビームの向き・表面・席・原子の添字・チャネルの null は、確定 (PrepareAlchemi) の検査で ArgumentException。
    /// 以前は計算の途中で NRE (ビームの向きの null だけは getVecK0 が正入射として扱っていた。宣言は非 null なので、今は明示的に弾く)</summary>
    [Theory]
    [InlineData("orientation")]
    [InlineData("beam direction")]
    [InlineData("surface")]
    [InlineData("site")]
    [InlineData("atom indices")]
    [InlineData("channel")]
    public void AlchemiRequest_WithNullElement_IsRejected(string what)
    {
        var r = Request();
        r = what switch
        {
            "orientation" => r with { Orientations = [r.Orientations[0], null, r.Orientations[2]] },
            "beam direction" => r with { Orientations = [r.Orientations[0], r.Orientations[1] with { BeamDirection = null }, r.Orientations[2]] },
            "surface" => r with { Surface = null },
            "site" => r with { Sites = [r.Sites[0], null] },
            "atom indices" => r with { Sites = [r.Sites[0], r.Sites[1] with { AtomsIndices = null }] },
            _ => r with { Channels = [r.Channels[0], null] },
        };
        var bm = new BetheMethod(SrTiO3());
        Assert.Throws<ArgumentException>(() => bm.PrepareAlchemi(r));
    }
    #endregion
}
