using System.Drawing;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261218Cl 新規 (研究週報 2026-12-18 §6 の kikuchipy 0.14.0 の修正がきっかけ): 中心対称の点群 (-1・-3・-3m) のマスターパターンで、
/// 南の半球を北の半球の単純な写し (σ_h) にすると誤り (正しくは反転 i = Z 軸 180 度回転 + 半球反転)。
/// ReciPro は写しの代表 (EbsdUseMasterPatternSymmetry) で点群の操作を格子の番号の置換として使うので、写しを切って全画素を解いた結果が、
/// 点群の各操作で写した画素と一致することを確かめる (操作の一覧・番号の変換・南北の半球の規約の誤りを捕まえる)</summary>
[Collection("Bethe global settings")]
public class EbsdMasterPatternSymmetryTests(ITestOutputHelper output)
{
    /// <summary>空間群 <paramref name="sgNumber"/> の最初の設定で、Mg を一般の位置に置いた仮の結晶 (点群の操作のほかに偶然の対称を持たせない。(0.1, 0.2, 0.3) は y = 2x の特殊な位置で、P-31m では σ_h の対称が偶然生じた)</summary>
    private static Crystal Make(int sgNumber, (double a, double b, double c, double alpha, double beta, double gamma) cell)
    {
        // 261230Cl 変更前
        //int series = 0;
        //for (var i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
        //    if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == sgNumber) { series = i; break; }
        int series = Enumerable.Range(1, SymmetryStatic.TotalSpaceGroupNumber - 1).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == sgNumber); // 261230Cl 変更
        Atoms[] atoms = [new("Mg1", 12, 0, 0, null, series, new Vector3DBase(0.13, 0.27, 0.31), 1,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell))];
        return new Crystal(cell, null, series, $"SG{sgNumber} (EbsdMasterPatternSymmetryTests)", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    private const double Deg = Math.PI / 180;

    public static TheoryData<int, string> Cases => new()
    {
        { 2, "P-1 (正方の格子、反転だけ)" },
        { 147, "P-3 (六方の格子)" },
        { 164, "P-3m1 (六方の格子、σ_d ⊥ a)" },
        { 162, "P-31m (六方の格子、σ_d ∥ a)" },
    };

    [Theory]
    [MemberData(nameof(Cases))]
    public void FullSolve_IsInvariantUnderTheOperationsUsedForSharing(int sgNumber, string label)
    {
        var crystal = sgNumber == 2
            ? Make(2, (0.51, 0.62, 0.73, 81 * Deg, 86 * Deg, 97 * Deg))
            : Make(sgNumber, (0.32094, 0.32094, 0.52108, Math.PI / 2, Math.PI / 2, 2 * Math.PI / 3));
        var isHex = MasterPattern.ShouldUseHexGrid(crystal.Symmetry);
        Assert.Equal(sgNumber != 2, isHex);

        const int gs = 9;
        var dirs = isHex
            ? MasterPattern.CreateDirectionsHex(gs, MasterPattern.Hemisphere.PositiveZ).Concat(MasterPattern.CreateDirectionsHex(gs, MasterPattern.Hemisphere.NegativeZ)).ToArray()
            : MasterPattern.CreateDirectionsSquare(gs, MasterPattern.Hemisphere.PositiveZ).Concat(MasterPattern.CreateDirectionsSquare(gs, MasterPattern.Hemisphere.NegativeZ)).ToArray();
        int half = gs * gs;

        // 写しを切って全部の画素を解く (製品のマスターパターンと同じ RunEBSDNew・結晶を回す経路)。
        //   ビームは 120 本: 16 本・48 本では、同値な方向の間で打ち切りの境目のビームの組が変わって 1e-3〜5e-2 ずれた (操作の誤りではない。120 本で全操作 1e-13 以下)
        var bethe = new BetheMethod(crystal) { EbsdRepresentativeDirectionBlockSize = 1, UseLocalSurfacePerBeamDirection = false, EbsdUseMasterPatternSymmetry = false };
        using var done = new ManualResetEventSlim();
        Exception? error = null;
        bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunEBSDNew(120, [20.0], Matrix3D.IdentityMatrix, [10.0], dirs, BetheMethod.Solver.Eigen_Eigen, 4, false, true, false);
        Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "EBSD did not finish");
        Assert.Null(error);
        var I = bethe.Disks[0][0].Amplitudes.Take(dirs.Length).Select(a => a.Real * a.Real + a.Imaginary * a.Imaginary).ToArray();

        // 写しに使う操作 (恒等を除く) と、格子の番号の変換
        var ops = isHex
            ? MasterPattern.GetMasterPatternHexSymmetryOperations(crystal.Symmetry).Skip(1)
                .Select(op => (Name: op.ToString(), Map: (Func<int, int>)(i => MasterPattern.TransformMasterPatternHexIndex(i, half, gs, op)))).ToArray()
            : MasterPattern.GetMasterPatternSquareSymmetryOperations(crystal.Symmetry).Skip(1)
                .Select(op => (Name: op.ToString(), Map: (Func<int, int>)(i => MasterPattern.TransformMasterPatternSquareIndex(i, half, gs, op)))).ToArray();
        Assert.NotEmpty(ops);
        Assert.Contains(ops, o => o.Name == "Inversion"); // 中心対称の点群は反転を必ず含む

        var valid = Enumerable.Range(0, dirs.Length).Where(i => dirs[i] != null).ToArray();
        Assert.All(valid, i => Assert.True(double.IsFinite(I[i]) && I[i] > 0, $"direction #{i}: {I[i]}"));
        var worstByOp = ops.Select(o => (o.Name, Worst: valid.Max(i => Math.Abs(I[o.Map(i)] / I[i] - 1)))).ToArray();
        foreach (var (name, worst) in worstByOp)
            output.WriteLine($"{label}: {name,-16} worst relative difference = {worst:g3}");
        // 誤った操作 (例: 反転の代わりに σ_h) なら、一般の位置の Mg で強度は 1e-2 以上ずれる。番号の置換が正しければ丸めの差だけ
        Assert.All(worstByOp, o => Assert.True(o.Worst < 1e-9, $"{label}: {o.Name} maps pixels to unequal intensities (worst relative difference {o.Worst:g3})"));

        // 陰性の対照: kikuchipy 0.14.0 より前の誤り (南の半球を北の単純な写し = σ_h とみなす) なら、この試験が捕まえる。
        //   -1・-3・-3m は σ_h を持たないので、σ_h で写した画素の強度ははっきりずれなければならない
        Func<int, int> mirrorZ = isHex
            ? i => MasterPattern.TransformMasterPatternHexIndex(i, half, gs, MasterPattern.HexSymmOper.MirrorZ)
            : i => MasterPattern.TransformMasterPatternSquareIndex(i, half, gs, MasterPattern.SymmOper.MirrorZ);
        var wrongWorst = valid.Max(i => Math.Abs(I[mirrorZ(i)] / I[i] - 1));
        output.WriteLine($"{label}: MirrorZ (wrong)  worst relative difference = {wrongWorst:g3}");
        Assert.True(wrongWorst > 1e-3, $"{label}: σ_h should not be a symmetry, but the worst relative difference is only {wrongWorst:g3}");
    }
}
