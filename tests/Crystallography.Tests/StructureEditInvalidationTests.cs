using System.Numerics;
using System.Reflection;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261129Cl 新規 (コード 8、codex2 第 13 回の B、作者の決定「既知の編集の入口の完了時に解を失効させる」)。
/// 同じ結晶に 2 つの BetheMethod (遅延生成の <see cref="Crystal.Bethe"/> と、公開の new BetheMethod(crystal)) を作って温め、
/// 既知の編集を 1 件だけ完了したあと (試験の側から ClearUCache を呼ばずに)、どちらの振幅も編集後の構造から新しく作った解と一致すること。
/// 判定 (値の前に書いた): HKL の集合が完全一致、各反射で |Δψ| ≤ 1e-10·max(1, |ψ新規|)。陽性例は、編集の前後の新しい解が判定の線の 100 倍以上動く入力。
/// 陰性例: 複製した結晶の編集は元の結晶の解を失効させない。</summary>
public class StructureEditInvalidationTests
{
    private const int N = 50;
    private const double KV = 200, Thickness = 30;

    public enum Edit { AddAtom, DeleteAtom, RevertCell, Randomize }

    private static Dictionary<(int H, int K, int L), Complex> Amp(BetheMethod b, Matrix3D rot)
        => BetheEigenReuseTests.Amplitudes(b.GetDifractedBeamAmpriltudes(N, KV, rot, Thickness));

    private static double MaxDiff(Dictionary<(int H, int K, int L), Complex> a, Dictionary<(int H, int K, int L), Complex> b)
        => a.Keys.Intersect(b.Keys).Max(k => (a[k] - b[k]).Magnitude);

    private static void Apply(Crystal c, Edit e)
    {
        switch (e)
        {
            case Edit.AddAtom:
                c.AddAtoms("O1", 8, 0, 0, null, 0.31, 0.07, 0.19, 0.2, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], c.CellValue));
                break;
            case Edit.DeleteAtom:
                c.DeleteAtoms(c.Atoms[^1]);
                break;
            case Edit.RevertCell:
                c.RevertInitialCellConstants();
                break;
            case Edit.Randomize:
                c.RandomizeAllAtomicPositionKeepingWykoff(new Random(26112909));
                break;
        }
    }

    [Theory]
    [InlineData(Edit.AddAtom)]
    [InlineData(Edit.DeleteAtom)]
    [InlineData(Edit.RevertCell)]
    [InlineData(Edit.Randomize)]
    public void TwoSolvers_AfterKnownEdit_MatchFreshSolution(Edit edit)
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        // 編集の準備 (温める前に済ませる)
        if (edit == Edit.DeleteAtom) Apply(crystal, Edit.AddAtom); // 消す原子を先に足す
        if (edit == Edit.RevertCell) { crystal.SaveInitialCellConstants(); crystal.A *= 1.01; crystal.B *= 1.01; crystal.C *= 1.01; crystal.SetAxis(); } // 戻す先 (保存した格子) と違う格子にしておく
        // if (edit == Edit.Randomize) // 一般の位置の原子 (ワイコフを保ったまま動ける) を足す // 261230Cl 変更前 (2 行)
        //     crystal.AddAtoms("O1", 8, 0, 0, null, 0.31, 0.07, 0.19, 0.2, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], crystal.CellValue));
        if (edit == Edit.Randomize) Apply(crystal, Edit.AddAtom); // 一般の位置の原子 (ワイコフを保ったまま動ける) を足す // 261230Cl 変更

        var lazy = crystal.Bethe;
        var shared = new BetheMethod(crystal);
        var before = Amp(lazy, rot);
        Amp(shared, rot);

        Apply(crystal, edit);

        var fresh = Amp(new BetheMethod(crystal), rot);
        Assert.True(MaxDiff(before, fresh) > 100 * 1e-10, $"{edit}: 編集の前後で新しい解がほとんど動かない (陽性例にならない)");
        BetheEigenReuseTests.AssertSameAmplitudes(fresh, Amp(lazy, rot), $"{edit} の後の Crystal.Bethe");
        BetheEigenReuseTests.AssertSameAmplitudes(fresh, Amp(shared, rot), $"{edit} の後の new BetheMethod(crystal)");
    }

    /// <summary>261130Cl 追加 (codex2 第 15 回の高): 同じ解で「編集前の構造でポテンシャル行列を作る → B を直接書き換えて通知 → その計算が完了 → 同じ条件で次の計算」。
    /// 完了した旧い計算が固有解の再利用の条件を書き戻しても、次の計算は編集後の構造から新しく作った解と一致する (判定は上と同じ)。SAED と PED</summary>
    [Theory]
    [InlineData("SAED")]
    [InlineData("PED")]
    public void EditDuringRun_CompletedOldRun_DoesNotLeaveAReusableSolution(string kind)
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        Func<BetheMethod, Dictionary<(int H, int K, int L), Complex>> run = kind == "SAED"
            ? x => Amp(x, rot)
            : x => BetheEigenReuseTests.Amplitudes(x.GetPrecessionElectronDiffraction(32, KV, rot, 35, 0.015, 4));
        var before = run(new BetheMethod(crystal));

        var b = new BetheMethod(crystal);
        int edits = 0;
        b.AfterPotentialMatrixHookForTest = stage =>
        {
            if (stage != kind || Interlocked.Exchange(ref edits, 1) != 0) return;
            crystal.Atoms[0].Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.02, 0, new double[6], new double[6], crystal.CellValue); // B = 2 Å²
            crystal.NotifyStructureChanged();
        };
        run(b); // 旧い計算 (行列は編集前、完了は通知の後)
        Assert.Equal(1, edits);
        b.AfterPotentialMatrixHookForTest = null;

        var fresh = run(new BetheMethod(crystal));
        Assert.True(MaxDiff(before, fresh) > 100 * 1e-10, $"{kind}: B の編集の前後で新しい解がほとんど動かない (陽性例にならない)");
        BetheEigenReuseTests.AssertSameAmplitudes(fresh, run(b), $"{kind}: 計算の途中で編集・通知した後の次の計算");
    }

    /// <summary>陰性例: 複製の編集は元の結晶の解 (固有解の再利用の条件) を消さない</summary>
    [Fact]
    public void EditingAClone_KeepsTheOriginalsSolution()
    {
        var (crystal, rot) = BetheEigenReuseTests.TiltedSi();
        var b = new BetheMethod(crystal);
        Amp(b, rot);
        var field = typeof(BetheMethod).GetField("eigenSettings", BindingFlags.Instance | BindingFlags.NonPublic);
        Assert.NotNull(field.GetValue(b));
        var clone = (Crystal)crystal.Clone();
        Apply(clone, Edit.AddAtom);
        Assert.NotNull(field.GetValue(b));
    }
}
