using Xunit;

namespace Crystallography.Tests;

/// <summary>261211Cl 新規 (codex 査読): X 線の散乱因子の表 (Waasmaier–Kirfel) の不変条件。s = 0 では散乱因子は電子の数 (原子番号 − 価数) に等しい。
/// Pd⁴⁺ の行は 9 個の係数の符号が反転していて、s = 0 で −126 電子・s = 0.1 Å⁻¹ で −246 電子 (DABAX の係数では 40.37 電子) だった</summary>
public class XrayFactorTableTests
{
    /// <summary>全ての行で f(s = 0) = Z − 価数 (表の 5 Gaussian + c は Z を 0.04 電子以内で再現する。重い元素ほど外れる)</summary>
    [Fact]
    public void AllEntries_ElectronCountAtZeroAngle()
    {
        var bad = new List<string>();
        for (int z = 1; z < AtomStatic.XrayScatteringWK.Length; z++)
            foreach (var es in AtomStatic.XrayScatteringWK[z])
            {
                var f0 = es.Factor(0) * 10; // 表は 0.1 倍の単位
                if (Math.Abs(f0 - (z - es.Valence)) > 0.1) bad.Add($"{es.Method}: f(0) = {f0:0.###} (expected {z - es.Valence})");
            }
        Assert.True(bad.Count == 0, string.Join("\n", bad));
    }

    /// <summary>Pd⁴⁺ の s = 0.1 Å⁻¹ (s² = 1 nm⁻²) の値は DABAX f0_WaasKirf.dat の係数から 40.37 電子</summary>
    [Fact]
    public void Pd4Plus_MatchesDabax()
    {
        var pd4 = AtomStatic.XrayScatteringWK[46].Single(e => e.Valence == 4);
        Assert.Equal(40.37, pd4.Factor(1) * 10, 2);
    }

    /// <summary>Ions at s = 6 Å⁻¹ (s² = 3600 nm⁻²), values from the coefficients in DABAX f0_WaasKirf.dat. b5 is small here and needs all its digits</summary>
    [Theory]
    [InlineData(17, -1, 0.361)]
    [InlineData(42, 5, 1.382)]
    [InlineData(64, 3, 3.124)]
    public void Ions_MatchDabaxAtHighAngle(int z, int valence, double expected)
    {
        var ion = AtomStatic.XrayScatteringWK[z].Single(e => e.Valence == valence);
        Assert.Equal(expected, ion.Factor(3600) * 10, 2);
    }

    /// <summary>Peng (1998) lists I⁻ and Y³⁺</summary>
    [Theory]
    [InlineData(39, 3)]
    [InlineData(53, -1)]
    public void PengIons_HaveTheirValence(int z, int valence)
        => Assert.Contains(AtomStatic.ElectronScatteringPeng[z], e => e.Valence == valence);
}
