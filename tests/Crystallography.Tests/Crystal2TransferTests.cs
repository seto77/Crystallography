using System.Drawing;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261202Cl 新規 (作者の決定 2026-12-02): クリップボードで受け渡す結晶の先頭の印 (Crystal2.ID) を、cdb4 で型を替えたのに合わせて 0 から 3 に替えた。
/// 公開済みの版 (ReciPro v.4.954・PDIndexer v.4.465 まで) は、先頭が 0 のときだけ結晶として読み、読めないと今の結晶を空にしていた。新しい印なら無視する</summary>
public class Crystal2TransferTests
{
    private static int Sg(int number) => Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number);
    private static Crystal NaCl() => new((0.564, 0.564, 0.564, Math.PI / 2, Math.PI / 2, Math.PI / 2), null, Sg(225), "NaCl", Color.Gray, new Matrix3D(),
        [new("Na", 11, 0, 0, null, Sg(225), new Vector3DBase(0, 0, 0), new Vector3DBase(0, 0, 0), 1, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.005, 0, new double[6], new double[6], (0.564, 0.564, 0.564, Math.PI / 2, Math.PI / 2, Math.PI / 2))),
         new("Cl", 17, 0, 0, null, Sg(225), new Vector3DBase(0.5, 0.5, 0.5), new Vector3DBase(0, 0, 0), 1, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0.006, 0, new double[6], new double[6], (0.564, 0.564, 0.564, Math.PI / 2, Math.PI / 2, Math.PI / 2)))], ("", "", "", ""), []);

    /// <summary>印は公開済みの版の結晶 (0) ともプロファイル (2) とも違う。送る形 (印 + Brotli の MemoryPack) を受ける側と同じ手順で読み戻せる</summary>
    [Fact]
    public void MarkDiffersFromPublishedVersions_AndRoundTrips()
    {
        Assert.Equal(3, Crystal2.ID); Assert.NotEqual(DiffractionProfile2.ID, Crystal2.ID); Assert.Equal(2, DiffractionProfile2.ID);
        var bytes = MemoryPackEx.Serialize(Crystal2.ID, Crystal2.FromCrystal(NaCl()));
        Assert.Equal(3, bytes[0]);
        Assert.False(bytes[0] == 0, "公開済みの版の判定 (bytes[0] == 0) は、新しい結晶を結晶として読まない");
        var back = Crystal2.GetCrystal(Crystal2.Deserialize(bytes[1..]));
        Assert.NotNull(back); Assert.Equal("NaCl", back.Name); Assert.Equal(2, back.Atoms.Length); Assert.Equal(0.564, back.A, 12);
    }
}
