using System;
using System.Linq;
using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261227Cl 追加: 電離の形状因子 F の表を、行の上限 (s_cert) ちょうどの s で読む試験 (Temari r15 の指摘)。
/// s は nm⁻¹ で渡し、中で 0.1 を掛けて Å⁻¹ にする。その丸めで上限をわずかに超えると、表の値ではなく 0 が返っていた。</summary>
public class IonizationShapeUpperLimitTests
{
    private static (double F, bool Truncated) Read(IonizationTableShape shape, double sPerNm)
    {
        var f = new double[1]; shape.Evaluate([sPerNm], f); return (f[0], shape.TruncatedBeyondSMax);
    }

    /// <summary>スズの K 殻、E0 = 31.3731225 keV の行 (上限 14.35 Å⁻¹)。上限ちょうどは表の値、わずかに外は従来どおり 0</summary>
    [Fact]
    public void SnK_AtTheLimit_ReturnsTheTableValue_AndJustBeyondReturnsZero()
    {
        var e0 = IonizationFsTable.Default.GetChannel(IonizationFsTable.ShellCodeK, 50).E0KeV.Single(e => Math.Abs(e - 31.3731225) < 1e-6);
        IonizationTableShape Shape() => (IonizationTableShape)IonizationDataProvider.Resolve(new IonizationChannelSpec(50, IonizationShell.K), e0).Shape;

        var at = Read(Shape(), 143.5);
        Assert.Equal(-0.269608, at.F, 6); Assert.False(at.Truncated);

        var beyond = Read(Shape(), 143.5 + 1e-7);
        Assert.Equal(0.0, beyond.F); Assert.True(beyond.Truncated);
    }

    /// <summary>「nm⁻¹ にして 0.1 を掛けて戻す」と上限を超える行 (dataset F 7.0.0 では 14,796 行のうち 765 行) の全部で、上限ちょうどが表の最後の節点の値、わずかに外が 0</summary>
    [Fact]
    public void RowsRoundedBeyondTheLimit_ReturnTheLastNode()
    {
        var table = IonizationFsTable.Default; int rows = 0;
        for (int shell = IonizationFsTable.ShellCodeK; shell <= IonizationFsTable.ShellCodeM5; shell++)
            for (int z = 1; z <= 99; z++)
            {
                if (!table.Contains(shell, z)) continue;
                var ch = table.GetChannel(shell, z);
                foreach (var e0 in ch.E0KeV)
                {
                    Assert.True(ch.TryGetTailModel(e0, out _, out var sCert)); if (sCert * 10 * 0.1 <= sCert) continue;
                    rows++; var shape = ch.BuildShape(e0);
                    var at = Read(shape, sCert * 10); Assert.Equal(ch.GridAt(e0)[(int)Math.Round(sCert / table.SStep)], at.F, 1e-9); Assert.False(at.Truncated);
                    var beyond = Read(shape, sCert * 10 + 1e-7); Assert.Equal(0.0, beyond.F); Assert.True(beyond.Truncated);
                }
            }
        Assert.True(rows > 0); // 該当の行が無くなったら、この試験は何も調べていない
    }
}
