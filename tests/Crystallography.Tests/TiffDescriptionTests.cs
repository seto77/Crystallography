using System;
using System.Collections.Generic;
using System.IO;
using System.Text;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261212Cl 追加 (束 S1.2): TIFF の ImageDescription (タグ 270) の書き込み</summary>
public class TiffDescriptionTests
{
    private static (List<int> Tags, string Description) ReadTags(byte[] b)
    {
        var tags = new List<int>();
        string description = null;
        int ifd = (int)BitConverter.ToUInt32(b, 4), n = BitConverter.ToUInt16(b, ifd);
        for (int i = 0; i < n; i++)
        {
            int p = ifd + 2 + 12 * i;
            tags.Add(BitConverter.ToUInt16(b, p));
            if (tags[^1] != 270) continue;
            Assert.Equal(2, BitConverter.ToUInt16(b, p + 2)); // ASCII
            int count = (int)BitConverter.ToUInt32(b, p + 4), offset = (int)BitConverter.ToUInt32(b, p + 8);
            Assert.Equal(0, b[offset + count - 1]); // 終端
            description = Encoding.ASCII.GetString(b, offset, count - 1);
        }
        Assert.Equal(0u, BitConverter.ToUInt32(b, ifd + 2 + 12 * n)); // 次の IFD は無い
        return (tags, description);
    }

    [Fact]
    public void DescriptionIsWrittenInTagOrderAndPixelsAreUnchanged()
    {
        double[] pixels = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6];
        const string text = "ReciPro: STEM TDS, fraction of the incident electrons";
        string plain = Path.GetTempFileName(), described = Path.GetTempFileName();
        try
        {
            Tiff.Writer(plain, pixels, 3, 3);
            Tiff.Writer(described, pixels, 3, 3, [new Tiff.IFD(270, typeof(string), [text])]);
            var (tags0, description0) = ReadTags(File.ReadAllBytes(plain));
            var (tags, description) = ReadTags(File.ReadAllBytes(described));

            Assert.Null(description0);
            Assert.Equal(text, description);
            Assert.Equal(tags0.Count + 1, tags.Count);
            for (int i = 1; i < tags.Count; i++)
                Assert.True(tags[i - 1] < tags[i], $"tags {tags[i - 1]} and {tags[i]} are not in ascending order");

            var image = new Tiff.Loader(described).Images[0];
            Assert.Equal((3, 2), (image.ImageWidth, image.ImageLength));
            for (int i = 0; i < pixels.Length; i++)
                Assert.Equal((float)pixels[i], (float)image.Value[i]);
        }
        finally { File.Delete(plain); File.Delete(described); }
    }

    [Fact]
    public void EmptyDescriptionIsOmitted()
    {
        var path = Path.GetTempFileName();
        try
        {
            Tiff.Writer(path, [1.5, 2.5], 3, 2, [new Tiff.IFD(270, typeof(string), [""])]);
            Assert.DoesNotContain(270, ReadTags(File.ReadAllBytes(path)).Tags);
        }
        finally { File.Delete(path); }
    }

    /// <summary>TIFF 6.0: 値の置き場所 (オフセット) は偶数。文字列の長さが偶数でも奇数でも、後ろの XResolution などがずれないこと</summary>
    [Theory]
    [InlineData(270, "four")]
    [InlineData(270, "fives")]
    [InlineData(60001, "four")]
    [InlineData(60001, "fives")]
    public void ValueOffsetsAreEven(int tag, string text)
    {
        var path = Path.GetTempFileName();
        try
        {
            // 2 フレーム: 文字列の後ろに次のフレームの画素が続く場合も見る
            Tiff.IFD[] name = [new(tag, typeof(string), [text]), new(tag, typeof(string), [text])];
            Tiff.Writer(path, [[1.5, 2.5], [3.5, 4.5]], 3, 2, [name]);
            var b = File.ReadAllBytes(path);
            int frames = 0;
            for (int ifd = (int)BitConverter.ToUInt32(b, 4); ifd != 0; frames++)
            {
                Assert.True(ifd % 2 == 0, $"IFD {frames} starts at {ifd}");
                int n = BitConverter.ToUInt16(b, ifd);
                for (int i = 0; i < n; i++)
                {
                    int p = ifd + 2 + 12 * i, id = BitConverter.ToUInt16(b, p), type = BitConverter.ToUInt16(b, p + 2), count = (int)BitConverter.ToUInt32(b, p + 4);
                    int offset = (int)BitConverter.ToUInt32(b, p + 8);
                    if (type is 5 or 12 || (type == 2 && count > 4) || id == 273)
                        Assert.True(offset % 2 == 0, $"tag {id} of frame {frames} points to {offset}");
                    if (id == tag)
                        Assert.Equal((text.Length + 1, text), (count, Encoding.ASCII.GetString(b, offset, count - 1))); // 詰め物は数えない
                }
                int next = ifd + 2 + 12 * n;
                ifd = next + 4 <= b.Length ? (int)BitConverter.ToUInt32(b, next) : 0;
            }
            Assert.Equal(2, frames);
            var images = new Tiff.Loader(path).Images;
            Assert.Equal((1.5, 4.5), (images[0].Value[0], images[1].Value[1]));
        }
        finally { File.Delete(path); }
    }
}
