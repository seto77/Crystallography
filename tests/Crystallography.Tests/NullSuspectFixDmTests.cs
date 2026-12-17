using System.Drawing;
using System.IO;
using System.Text;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 追加 (N2-112): DM の画素データが空のとき・読めないときに、ImageIO.ReadImage が false を返し、読む前の状態 (付帯情報も) が残ること。
/// 試験の中で最小の DM3 ファイル (ImageList/1/ImageData と ImageTags) を作る。Ring は static の状態を持つので、Ring の試験と同じ Collection</summary>
[Collection("Ring static state")]
public class NullSuspectFixDmTests
{
    /// <summary>画素データが空の DM3 は読めない (以前は true を返し、2×2 の大きさで中身の空の画像が確定した)。前の画像と付帯情報は残る</summary>
    [Fact]
    public void EmptyPixelData_IsRejectedAndKeepsState() => AssertRejected(w => WriteArray(w, "Data", DigitalMicrograph.TagDataTypes.FLOAT, []));

    /// <summary>未対応の型の画素データ (BOOL) で false を返すとき、先に書き換えた付帯情報 (DigitalMicrographProperty) も戻る (以前は新しい付帯情報が残った)</summary>
    [Fact]
    public void UnsupportedPixelData_KeepsProperty() => AssertRejected(w => WriteArray(w, "Data", DigitalMicrograph.TagDataTypes.BOOL, [1, 0, 1, 0]));

    /// <summary>対照: 2×2 の float の画素データは読める</summary>
    [Fact]
    public void FloatPixelData_IsRead()
    {
        var path = WriteDm3(w => WriteArray(w, "Data", DigitalMicrograph.TagDataTypes.FLOAT,
            [.. new float[] { 1, 2, 3, 4 }.SelectMany(BitConverter.GetBytes)]));
        var saved = Save();
        try
        {
            Assert.True(ImageIO.ReadImage(path));
            Assert.Equal(new double[] { 1, 2, 3, 4 }, Ring.Intensity);
            Assert.Equal(new Size(2, 2), Ring.SrcImgSize);
            Assert.Equal(0.5, Ring.DigitalMicrographProperty.PixelScale, 6);
        }
        finally { Restore(saved); File.Delete(path); }
    }

    private static void AssertRejected(Action<BinaryWriter> writeData)
    {
        var path = WriteDm3(writeData);
        var saved = Save();
        try
        {
            double[] img = [1, 2, 3], original = [7, 8, 9];
            var property = new DigitalMicrograph.Property(300000, 14, 0.01, LengthUnitEnum.NanoMeter);
            (Ring.Intensity, Ring.SrcImgSize, Ring.DigitalMicrographProperty) = (img, new Size(3, 1), property);
            (Ring.IntensityOriginal, Ring.SrcImgSizeOriginal) = (original, new Size(3, 1));

            Assert.False(ImageIO.ReadImage(path));

            Assert.Same(img, Ring.Intensity);
            Assert.Equal(new Size(3, 1), Ring.SrcImgSize);
            Assert.Same(property, Ring.DigitalMicrographProperty);
            Assert.Same(original, Ring.IntensityOriginal); // 以前 (空の画素データ) は空の配列が原画像に確定した
            Assert.Equal(new Size(3, 1), Ring.SrcImgSizeOriginal);
        }
        finally { Restore(saved); File.Delete(path); }
    }

    // 読み込みの成功は連番データ (4 つ) も null にするので、それも退避して戻す (N2-136)
    private static object[] Save()
        => [Ring.Intensity, Ring.SrcImgSize, Ring.DigitalMicrographProperty, Ring.IntensityOriginal, Ring.SrcImgSizeOriginal, Ring.Comments, Ring.ImageType,
            Ring.SequentialImageIntensities, Ring.SequentialImageNames, Ring.SequentialImageEnergy, Ring.SequentialImagePulsePower];

    private static void Restore(object[] s)
    {
        (Ring.Intensity, Ring.SrcImgSize, Ring.DigitalMicrographProperty) = ((double[])s[0], (Size)s[1], (DigitalMicrograph.Property)s[2]);
        (Ring.IntensityOriginal, Ring.SrcImgSizeOriginal, Ring.Comments, Ring.ImageType) = ((double[])s[3], (Size)s[4], (string)s[5], (Ring.ImageTypeEnum)s[6]);
        Ring.SequentialImageIntensities = (List<double[]>)s[7];
        Ring.SequentialImageNames = (List<string>)s[8];
        Ring.SequentialImageEnergy = (List<double>)s[9];
        Ring.SequentialImagePulsePower = (List<double>)s[10];
    }

    #region 最小の DM3 の書き出し (見出しと情報は big endian、値は little endian)
    private static string WriteDm3(Action<BinaryWriter> writeData)
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_dm_{Guid.NewGuid():N}.dm3");
        using (var w = new BinaryWriter(File.Create(path)))
        {
            BeInt(w, 3); BeInt(w, 0); BeInt(w, 1); // 版 3・根の大きさ (使わない)・little endian
            w.Write((byte)1); w.Write((byte)0); BeInt(w, 1); // 根: 1 個
            Dir(w, "ImageList", 1, () =>
                Dir(w, "1", 2, () =>
                {
                    Dir(w, "ImageData", 3, () =>
                    {
                        Dir(w, "Calibrations", 1, () =>
                            Dir(w, "Dimension", 1, () =>
                                Dir(w, "0", 2, () =>
                                {
                                    Single(w, "Scale", DigitalMicrograph.TagDataTypes.FLOAT, BitConverter.GetBytes(0.5f));
                                    WriteArray(w, "Units", DigitalMicrograph.TagDataTypes.USHORT, [.. "nm".SelectMany(c => BitConverter.GetBytes((ushort)c))]);
                                })));
                        Dir(w, "Dimensions", 2, () =>
                        {
                            Single(w, "0", DigitalMicrograph.TagDataTypes.ULONG, BitConverter.GetBytes(2u));
                            Single(w, "1", DigitalMicrograph.TagDataTypes.ULONG, BitConverter.GetBytes(2u));
                        });
                        writeData(w);
                    });
                    Dir(w, "ImageTags", 0, () => { });
                }));
        }
        return path;
    }

    private static void BeInt(BinaryWriter w, int v) => w.Write(BitConverter.GetBytes(v).Reverse().ToArray());

    private static void Name(BinaryWriter w, byte header, string name)
    {
        w.Write(header);
        w.Write(BitConverter.GetBytes((short)name.Length).Reverse().ToArray());
        w.Write(Encoding.ASCII.GetBytes(name));
    }

    private static void Dir(BinaryWriter w, string name, int count, Action children)
    {
        Name(w, 20, name); w.Write((byte)1); w.Write((byte)0); BeInt(w, count);
        children();
    }

    private static void Single(BinaryWriter w, string name, DigitalMicrograph.TagDataTypes type, byte[] value)
    {
        Name(w, 21, name); w.Write(Encoding.ASCII.GetBytes("%%%%")); BeInt(w, 1); BeInt(w, (int)type);
        w.Write(value);
    }

    private static void WriteArray(BinaryWriter w, string name, DigitalMicrograph.TagDataTypes type, byte[] values)
    {
        int size = type switch { DigitalMicrograph.TagDataTypes.FLOAT => 4, DigitalMicrograph.TagDataTypes.USHORT => 2, _ => 1 };
        Name(w, 21, name); w.Write(Encoding.ASCII.GetBytes("%%%%")); BeInt(w, 3);
        BeInt(w, (int)DigitalMicrograph.TagDataTypes.ArrayOfDataOrGroups); BeInt(w, (int)type); BeInt(w, values.Length / size);
        w.Write(values);
    }
    #endregion
}
