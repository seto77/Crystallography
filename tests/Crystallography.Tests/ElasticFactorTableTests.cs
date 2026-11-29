using System.Drawing;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261129Cl 新規 (codex2 第 10・12 回、配布検査の盲点を埋める): 中性原子の電子線の弾性散乱因子の既定が、運動学と動力学の両方の入口で
/// 実際に Kirkland を選ぶこと (物理の版 261128)。配布の数値検査 3 例は同じ候補の 2 経路の比較なので、両方が同じ誤った表を選んでも一致してしまう。
/// 表の設定 (<see cref="BetheMethod.ElasticFactorTable"/>) はプロセス全体の static なので、並列化を止めた集まりに入れ、最後に元へ戻す。</summary>
[Collection("Bethe global settings")]
public class ElasticFactorTableTests
{
    private const double A = 0.54309; // Si [nm]

    private static Crystal MakeSi()
    {
        var cell = (A, A, A, Math.PI / 2, Math.PI / 2, Math.PI / 2);
        int sym = Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupHMStr == "Fd-3m(1)");
        var dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], cell);
        var atoms = new[] { new Atoms("Si1", 14, 0, 0, null, sym, new Vector3DBase(0, 0, 0), new Vector3DBase(0, 0, 0), 1.0, 0, dsf) };
        return new Crystal(cell, null, sym, "Si", Color.Gray, new Matrix3D(), atoms, ("", "", "", ""), []);
    }

    [Fact]
    public void Default_IsKirkland() => Assert.Equal(ElasticFactorTable.Kirkland, BetheMethod.ElasticFactorTable);

    /// <summary>運動学の入口 (<see cref="Atoms.GetAtomicScatteringFactorForElectron"/>): 中性 Si の s = 3 Å⁻¹ (s² = 900 nm⁻²) で Kirkland の表と一致し、Peng と区別できる</summary>
    [Fact]
    public void Kinematic_NeutralSi_UsesKirkland()
    {
        var original = BetheMethod.ElasticFactorTable;
        try
        {
            BetheMethod.ElasticFactorTable = ElasticFactorTable.Kirkland;
            var si = MakeSi().Atoms[0];
            const double s2 = 900;
            double f = si.GetAtomicScatteringFactorForElectron(s2), fK = AtomStatic.ElectronScatteringKirkland[14].Factor(s2), fP = AtomStatic.ElectronScatteringPeng[14][0].Factor(s2);
            Assert.Equal(fK, f, 15);
            Assert.True(Math.Abs(fK - fP) > 1e-3 * Math.Abs(fK), $"Kirkland {fK} と Peng {fP} が区別できない");
        }
        finally { BetheMethod.ElasticFactorTable = original; }
    }

    /// <summary>動力学の入口 (<see cref="BetheMethod.getU(in double, in BetheMethod.Beam, in BetheMethod.Beam, double, double, int, int, bool)"/>):
    /// 中性 Si の (880) の弾性の実部が、既定のとき Kirkland を明示したときと同じで、Peng のときと違う (キャッシュは使わない)</summary>
    [Fact]
    public void Dynamical_NeutralSi_UsesKirklandByDefault()
    {
        var original = BetheMethod.ElasticFactorTable;
        var originalIon = BetheMethod.ElasticIonModel;
        try
        {
            BetheMethod.ElasticIonModel = ElasticIonModel.Neutral;
            var bethe = new BetheMethod(MakeSi());
            var beam = new BetheMethod.Beam((8, 8, 0), new Vector3DBase(8 / A, 8 / A, 0));
            System.Numerics.Complex U() => bethe.getU(200, beam, cache: false).Real;
            BetheMethod.ElasticFactorTable = original; // 既定 (Default_IsKirkland が Kirkland であることを別に確かめる)
            var uDefault = U();
            BetheMethod.ElasticFactorTable = ElasticFactorTable.Kirkland;
            var uK = U();
            BetheMethod.ElasticFactorTable = ElasticFactorTable.Peng;
            var uP = U();
            Assert.Equal(uK, uDefault);
            Assert.True((uK - uP).Magnitude > 1e-3 * uK.Magnitude, $"Kirkland {uK} と Peng {uP} が区別できない");
        }
        finally { BetheMethod.ElasticFactorTable = original; BetheMethod.ElasticIonModel = originalIon; }
    }
}
