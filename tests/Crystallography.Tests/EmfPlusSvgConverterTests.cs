// 261219Cl 追加 (新規ファイル)
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Imaging;
using System.Globalization;
using System.Xml.Linq;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261219Cl 追加: EmfPlusSvgConverter (EMF+ → SVG)。GDI+ で記録した図を変換し、要素の座標・色・切り抜き・画像を確かめる。
/// GDI+ が要るので Windows でだけ走らせる (他の OS では何もせず通る)。</summary>
public class EmfPlusSvgConverterTests
{
    private static readonly XNamespace S = "http://www.w3.org/2000/svg", XLink = "http://www.w3.org/1999/xlink";

    /// <summary>ClipboardMetafileHelper と同じ手順で EMF+ (Dual) に記録する。参照デバイスは 96 dpi のビットマップ。</summary>
    private static byte[] Record(Action<Graphics> draw)
    {
        using var bmp = new Bitmap(1, 1);
        using var refG = Graphics.FromImage(bmp);
        var hdc = refG.GetHdc();
        using var ms = new MemoryStream();
        Metafile mf;
        try { mf = new Metafile(ms, hdc, EmfType.EmfPlusDual); }
        finally { refG.ReleaseHdc(hdc); }
        using (mf)
        using (var g = Graphics.FromImage(mf))
            draw(g);
        return ms.ToArray();
    }

    private static double D(XElement e, string name) => double.Parse(e.Attribute(name)!.Value, CultureInfo.InvariantCulture);

    private static Bitmap DecodeImage(XElement image)
    {
        var href = image.Attribute(XLink + "href")!.Value;
        Assert.StartsWith("data:image/png;base64,", href);
        return new Bitmap(new MemoryStream(Convert.FromBase64String(href["data:image/png;base64,".Length..])));
    }

    [Fact]
    public void ShapesTextTransformAndClip()
    {
        if (!OperatingSystem.IsWindows()) return;
        var svg = EmfPlusSvgConverter.ToSvg(Record(g =>
        {
            g.Clear(Color.White);
            using var dash = new Pen(Color.Blue, 2f) { DashStyle = DashStyle.Dash };
            g.DrawLine(dash, 10, 10, 110, 10);
            g.FillEllipse(Brushes.Red, 20, 30, 40, 20);
            using var font = new Font("Arial", 12f);
            g.DrawString("Ag 220", font, Brushes.Black, 10, 60);
            using var sf = new StringFormat { Alignment = StringAlignment.Center, LineAlignment = StringAlignment.Center };
            g.DrawString("center", font, Brushes.Black, new RectangleF(100, 60, 80, 20), sf);
            var state = g.Save();
            g.TranslateTransform(150, 30);
            g.RotateTransform(90);
            g.DrawRectangle(Pens.Green, 0, 0, 20, 10);
            g.Restore(state);
            g.SetClip(new Rectangle(0, 80, 50, 50));
            g.FillRectangle(Brushes.Gray, 0, 80, 100, 100);
            g.ResetClip();
        }));
        var doc = XDocument.Parse(svg);
        Assert.DoesNotContain("Not converted", svg);

        var line = doc.Descendants(S + "line").Single();
        Assert.Equal([10, 10, 110, 10], new[] { "x1", "y1", "x2", "y2" }.Select(a => D(line, a)));
        Assert.Equal("#0000ff", line.Attribute("stroke")!.Value);
        Assert.Equal(2, D(line, "stroke-width"));
        Assert.Equal("6 2", line.Attribute("stroke-dasharray")!.Value); // Dash は太さの 3 倍と 1 倍

        var ellipse = doc.Descendants(S + "ellipse").Single();
        Assert.Equal([40, 40, 20, 10], new[] { "cx", "cy", "rx", "ry" }.Select(a => D(ellipse, a)));
        Assert.Equal("#ff0000", ellipse.Attribute("fill")!.Value);

        var texts = doc.Descendants(S + "text").ToList();
        Assert.Equal(["Ag 220", "center"], texts.Select(t => t.Value));
        Assert.StartsWith("'Arial'", texts[0].Attribute("font-family")!.Value); // GDI+ は ARIAL と書くので戻す
        Assert.Equal(16, D(texts[0], "font-size"), 3); // 12 pt = 16 px (96 dpi)
        Assert.Equal(10 + 16 / 6.0, D(texts[0], "x"), 3); // 書式なしは左に 1/6 em の余白
        Assert.Equal("middle", texts[1].Attribute("text-anchor")!.Value);
        Assert.Equal(140, D(texts[1], "x"), 3);

        var rotated = doc.Descendants(S + "rect").Single(r => r.Attribute("stroke")?.Value == "#008000");
        Assert.Equal("matrix(0 1 -1 0 150 30)", rotated.Parent!.Attribute("transform")!.Value);

        var clipped = doc.Descendants(S + "rect").Single(r => r.Attribute("fill")?.Value == "#808080");
        var clipRef = clipped.Ancestors(S + "g").Select(a => a.Attribute("clip-path")?.Value).Single(v => v != null)!;
        var clipPath = doc.Descendants(S + "clipPath").Single(c => $"url(#{c.Attribute("id")!.Value})" == clipRef);
        Assert.Equal("M 0 80 L 50 80 L 50 130 L 0 130 Z", clipPath.Element(S + "path")!.Attribute("d")!.Value);
        var white = doc.Descendants(S + "rect").Single(r => r.Attribute("fill")?.Value == "#ffffff"); // Clear は切り抜きの外
        Assert.DoesNotContain(white.Ancestors(S + "g"), a => a.Attribute("clip-path") != null);
    }

    [Fact]
    public void LargeImageIsReassembledAndCroppedImageIsExact()
    {
        if (!OperatingSystem.IsWindows()) return;
        var rnd = new Random(1);
        using var noise = new Bitmap(400, 300, PixelFormat.Format24bppRgb); // PNG で 64 KB を超え、オブジェクトが分割される
        for (int y = 0; y < noise.Height; y++)
            for (int x = 0; x < noise.Width; x++)
                noise.SetPixel(x, y, Color.FromArgb(rnd.Next(256), rnd.Next(256), rnd.Next(256)));
        var svg = EmfPlusSvgConverter.ToSvg(Record(g =>
        {
            g.InterpolationMode = InterpolationMode.NearestNeighbor;
            g.PixelOffsetMode = PixelOffsetMode.Half; // 元の矩形が 0.5 画素ずれて記録される
            g.DrawImage(noise, new Rectangle(10, 20, 200, 150));
            g.DrawImage(noise, new Rectangle(220, 20, 40, 30), new Rectangle(100, 50, 40, 30), GraphicsUnit.Pixel);
        }));
        var images = XDocument.Parse(svg).Descendants(S + "image").ToList();
        Assert.Equal(2, images.Count);
        Assert.Equal([10, 20, 200, 150], new[] { "x", "y", "width", "height" }.Select(a => D(images[0], a)));
        Assert.All(images, i => Assert.Contains("pixelated", i.Attribute("style")!.Value));

        using var whole = DecodeImage(images[0]);
        using var part = DecodeImage(images[1]);
        Assert.Equal(new Size(400, 300), whole.Size);
        Assert.Equal(new Size(40, 30), part.Size);
        for (int y = 0; y < 300; y += 7)
            for (int x = 0; x < 400; x += 7)
                Assert.Equal(noise.GetPixel(x, y).ToArgb(), whole.GetPixel(x, y).ToArgb());
        for (int y = 0; y < 30; y++)
            for (int x = 0; x < 40; x++)
                Assert.Equal(noise.GetPixel(100 + x, 50 + y).ToArgb(), part.GetPixel(x, y).ToArgb());
    }
}
