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

    /// <summary>261219Cl 追加: GDI+ は 1 デバイス画素より細いペン (太さ 0 を含む) を 1 画素の太さで描く。拡大した座標系 (EBSD の mm の座標) の細いペンも
    /// 0 に丸めず 1 画素の太さにする (EBSD の菊池線は 0.01 画素ほどのペンで描かれ、SVG では消えていた)。太いペンはそのまま。</summary>
    [Fact]
    public void ThinPensAreOneDevicePixelWide()
    {
        if (!OperatingSystem.IsWindows()) return;
        var svg = EmfPlusSvgConverter.ToSvg(Record(g =>
        {
            g.ScaleTransform(10, 10); // 1 単位 = 10 画素
            using var thin = new Pen(Color.Orange, 0.0005f); // 0.005 画素
            g.DrawLine(thin, 1, 1, 9, 1);
            using var zero = new Pen(Color.Blue, 0f);
            g.DrawLine(zero, 1, 3, 9, 3);
            using var wide = new Pen(Color.Red, 0.25f); // 2.5 画素
            g.DrawLine(wide, 1, 5, 9, 5);
        }));
        // 画素で見た太さ = stroke-width × 祖先のグループの拡大 (matrix(a b c d e f) の √|ad − bc|)
        static double PixelWidth(XElement e)
        {
            double scale = 1;
            foreach (var g in e.Ancestors(S + "g"))
                if (g.Attribute("transform")?.Value is string t && t.StartsWith("matrix("))
                {
                    var v = t[7..^1].Split(' ').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                    scale *= Math.Sqrt(Math.Abs(v[0] * v[3] - v[1] * v[2]));
                }
            return D(e, "stroke-width") * scale;
        }
        var lines = XDocument.Parse(svg).Descendants(S + "line").ToDictionary(l => l.Attribute("stroke")!.Value);
        Assert.Equal(1, PixelWidth(lines["#ffa500"]), 3);
        Assert.Equal(1, PixelWidth(lines["#0000ff"]), 3);
        Assert.Equal(2.5, PixelWidth(lines["#ff0000"]), 3);
    }

    /// <summary>261219Cl 追加: PDF のオブジェクト (番号 → 辞書と、ストリームなら展開した中身)。xref の位置がそれぞれのオブジェクトの始まりを指すことも確かめる。</summary>
    private static Dictionary<int, (string Dict, byte[] Data)> PdfObjects(byte[] pdf)
    {
        var s = System.Text.Encoding.Latin1.GetString(pdf); // 1 バイト = 1 文字
        Assert.StartsWith("%PDF-1.7\n", s);
        int startxref = int.Parse(System.Text.RegularExpressions.Regex.Match(s, @"startxref\n(\d+)\n%%EOF\n$").Groups[1].Value);
        var xref = System.Text.RegularExpressions.Regex.Match(s[startxref..], @"^xref\n0 (\d+)\n");
        int count = int.Parse(xref.Groups[1].Value);
        var objects = new Dictionary<int, (string, byte[])>();
        for (int i = 1; i < count; i++)
        {
            var entry = s.Substring(startxref + xref.Length + 20 * i, 20);
            Assert.Matches(@"^\d{10} 00000 n \n$", entry);
            int off = int.Parse(entry[..10]), body = off + $"{i} 0 obj\n".Length;
            Assert.Equal($"{i} 0 obj\n", s[off..body]);
            int streamAt = s.IndexOf(">>\nstream\n", body, StringComparison.Ordinal), endAt = s.IndexOf("\nendobj\n", body, StringComparison.Ordinal);
            if (streamAt < 0 || streamAt > endAt) { objects[i] = (s[body..endAt], null); continue; }
            var dict = s[body..(streamAt + 2)];
            int length = int.Parse(System.Text.RegularExpressions.Regex.Match(dict, @"/Length (\d+)").Groups[1].Value), data = streamAt + ">>\nstream\n".Length;
            Assert.Equal("\nendstream", s.Substring(data + length, "\nendstream".Length));
            var raw = pdf.AsSpan(data, length).ToArray();
            if (dict.Contains("/FlateDecode"))
            {
                using var z = new System.IO.Compression.ZLibStream(new MemoryStream(raw), System.IO.Compression.CompressionMode.Decompress);
                using var ms = new MemoryStream();
                z.CopyTo(ms);
                raw = ms.ToArray();
            }
            objects[i] = (dict, raw);
        }
        return objects;
    }

    /// <summary>261219Cl 追加: PDF の形 (xref・頁の大きさ・切り抜き・不透明度・画像) と、文字が文字のまま埋め込まれること。
    /// Arial の空白と NBSP は同じグリフなので、CID を分けて ToUnicode でそれぞれの文字に戻せること (CID = GID だと区別できない) を確かめる。</summary>
    [Fact]
    public void PdfIsWellFormedAndKeepsTextAsText()
    {
        if (!OperatingSystem.IsWindows()) return;
        using var tile = new Bitmap(4, 4, PixelFormat.Format32bppArgb);
        tile.SetPixel(1, 1, Color.Red);
        var pdf = EmfPlusSvgConverter.ToPdf(Record(g =>
        {
            g.Clear(Color.White);
            g.DrawLine(Pens.Blue, 10, 10, 110, 10);
            using var semi = new SolidBrush(Color.FromArgb(128, 255, 0, 0));
            g.FillEllipse(semi, 20, 30, 40, 20);
            using var font = new Font("Arial", 12f);
            g.DrawString("a b c", font, Brushes.Black, 10, 60);
            g.SetClip(new Rectangle(0, 80, 50, 50));
            g.DrawImage(tile, new Rectangle(0, 80, 40, 40));
            g.ResetClip();
        }));
        var head = System.Text.Encoding.Latin1.GetString(pdf, 0, 200);
        Assert.DoesNotContain("Not converted", head);
        var objs = PdfObjects(pdf);

        var page = objs.Values.Single(o => o.Dict.Contains("/Type /Page "));
        int contentsObj = int.Parse(System.Text.RegularExpressions.Regex.Match(page.Dict, @"/Contents (\d+) 0 R").Groups[1].Value);
        var content = System.Text.Encoding.ASCII.GetString(objs[contentsObj].Data!);
        Assert.StartsWith("0.75 0 0 -0.75 ", content); // 96 dpi の画素 → pt、y は下向き
        Assert.Contains("q\n0 80 m\n50 80 l\n50 130 l\n0 130 l\nh\nW n\n", content); // 矩形の切り抜き
        Assert.Contains("/GS0 gs", content); // 半透明の塗り
        Assert.Contains("/Im0 Do", content);
        Assert.Contains(" Tj", content);
        Assert.Contains("/ExtGState << /GS0 << /Type /ExtGState /CA 0.502 /ca 0.502 >> >>", page.Dict);

        // 文字: Type0 (Identity-H) + CIDFontType2 + 埋め込んだ TrueType。空白と NBSP は別の CID で、同じグリフを指す
        Assert.Contains(objs.Values, o => o.Dict.Contains("/Subtype /Type0") && o.Dict.Contains("/Encoding /Identity-H") && o.Dict.Contains("+ArialMT"));
        var toUnicode = System.Text.Encoding.ASCII.GetString(objs.Values.Single(o => o.Data != null && System.Text.Encoding.ASCII.GetString(o.Data).Contains("begincmap")).Data!);
        var map = System.Text.RegularExpressions.Regex.Matches(toUnicode, @"<([0-9A-F]{4})> <([0-9A-F]+)>").ToDictionary(m => m.Groups[2].Value, m => Convert.ToInt32(m.Groups[1].Value, 16));
        Assert.True(map.ContainsKey("0020") && map.ContainsKey("00A0"));
        var cidFont = objs.Values.Single(o => o.Dict.Contains("/Subtype /CIDFontType2"));
        int mapObj = int.Parse(System.Text.RegularExpressions.Regex.Match(cidFont.Dict, @"/CIDToGIDMap (\d+) 0 R").Groups[1].Value);
        var cidToGid = objs[mapObj].Data!;
        int Gid(int cid) => cidToGid[2 * cid] << 8 | cidToGid[2 * cid + 1];
        Assert.NotEqual(map["0020"], map["00A0"]);
        Assert.Equal(Gid(map["0020"]), Gid(map["00A0"]));

        // 埋め込んだ TrueType: 全体の checksum が 0xB1B0AFBA (head の checkSumAdjustment が正しい)
        var ttf = objs.Values.Single(o => o.Dict.Contains("/Length1")).Data!;
        uint sum = 0;
        for (int i = 0; i < ttf.Length; i += 4) sum += (uint)(ttf[i] << 24 | ttf[i + 1] << 16 | ttf[i + 2] << 8 | ttf[i + 3]);
        Assert.Equal(0xB1B0AFBA, sum);
    }
}
