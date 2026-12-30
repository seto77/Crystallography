using System.Collections;
using System.Drawing;
using System.Reflection;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261219Cl 新規 (codex2 a25): EBSD の計算値の使い回し (散乱因子・後方散乱源の因子・求積の節点。プロセスで共有) が、ほかの結晶・電圧・温度因子の値を拾わないこと。
/// 記憶を空にしてから条件を並べて解き、もう一度空にして逆の順で解く。鍵に足りない量があれば、先に解いた条件の値が後の条件に入り、順番で結果が変わる</summary>
[Collection("Bethe global settings")]
public class EbsdMemoOrderTests
{
    /// <summary>a と元素だけを変えた塩化ナトリウム型 (2 元素で、温度因子も別々)</summary>
    internal static Crystal RockSalt(string name, double a, int z1, int z2, double b1, double b2)
    {
        var cell = (a, a, a, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 225);
        Atoms atom(int z, double x, double b) => new($"Z{z}", z, 0, 0, null, sym, new Vector3DBase(x, x, x), 1,
            new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], cell));
        return new Crystal(cell, null, sym, name, Color.Gray, new Matrix3D(), [atom(z1, 0, b1), atom(z2, 0.5, b2)], ("", "", "", ""), []);
    }

    private static double[] Run(Crystal crystal, double kV)
    {
        Vector3DBase[] dirs = [.. MasterPattern.CreateDirectionsSquare(7, MasterPattern.Hemisphere.PositiveZ), .. MasterPattern.CreateDirectionsSquare(7, MasterPattern.Hemisphere.NegativeZ)];
        var bethe = new BetheMethod(crystal);
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.EBSD_Completed += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunEBSDNew(24, [kV], Matrix3D.IdentityMatrix, [10.0, 20.0], dirs, BetheMethod.Solver.Eigen_Eigen, 4, includeTDSBackground: true);
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "EBSD did not finish");
        Assert.Null(error);
        return [.. bethe.Disks[0].SelectMany(d => d.Amplitudes.Take(dirs.Length)).Select(a => a.Real * a.Real + a.Imaginary * a.Imaginary)];
    }

    // 261230Cl 変更前: 呼び出しが 1 か所だけなので、ResultsDoNotDependOnWhatWasSolvedBefore に展開
    ///// <summary>BetheMethod の静的な記憶 (名前が Memo で終わる辞書)</summary>
    //private static IDictionary[] Memos() => [.. typeof(BetheMethod).GetFields(BindingFlags.Static | BindingFlags.NonPublic | BindingFlags.Public)
    //        .Where(f => f.Name.EndsWith("Memo", StringComparison.Ordinal)).Select(f => f.GetValue(null)).OfType<IDictionary>()];

    [NativeStemFact]
    public void ResultsDoNotDependOnWhatWasSolvedBefore()
    {
        (Func<Crystal> Crystal, double KV)[] conditions =
        [
            (() => RockSalt("A", 0.42, 12, 8, 0.005, 0.005), 20),
            (() => RockSalt("A", 0.42, 12, 8, 0.005, 0.005), 15),  // 電圧だけ違う
            (() => RockSalt("B", 0.42, 12, 8, 0.0002, 0.007), 20), // 温度因子だけ違う (後方散乱の因子は、ふつうの大きさの温度因子では飽和して値が変わらないので、片方をごく小さくする)
            (() => RockSalt("C", 0.42, 20, 8, 0.005, 0.005), 20),  // 元素だけ違う
            (() => RockSalt("D", 0.48, 12, 8, 0.005, 0.005), 20),  // 格子定数だけ違う
        ];
        //var memos = Memos(); // 261230Cl 変更前
        // BetheMethod の静的な記憶 (名前が Memo で終わる辞書)
        IDictionary[] memos = [.. typeof(BetheMethod).GetFields(BindingFlags.Static | BindingFlags.NonPublic | BindingFlags.Public)
            .Where(f => f.Name.EndsWith("Memo", StringComparison.Ordinal)).Select(f => f.GetValue(null)).OfType<IDictionary>()]; // 261230Cl 変更
        Assert.True(memos.Length >= 2, "the memo fields were renamed");
        foreach (var memo in memos) memo.Clear();
        var forward = conditions.Select(c => Run(c.Crystal(), c.KV)).ToArray();
        Assert.All(memos, m => Assert.NotEmpty(m)); // この計算がどの記憶も使っていること
        foreach (var memo in memos) memo.Clear();
        var backward = conditions.Reverse().Select(c => Run(c.Crystal(), c.KV)).Reverse().ToArray();
        for (int i = 0; i < conditions.Length; i++)
        {
            double max = forward[i].Max(), worst = forward[i].Zip(backward[i], (x, y) => Math.Abs(x - y)).Max() / max;
            Assert.True(worst < 1e-10, $"condition #{i}: {worst:g3}");
            for (int j = 0; j < i; j++) // 対照: 条件が違えば値も違う (どれかの鍵が効いていなければ同じになる)
                Assert.True(forward[i].Zip(forward[j], (x, y) => Math.Abs(x - y)).Max() / max > 1e-4, $"conditions #{i} and #{j} give the same values");
        }
    }
}
