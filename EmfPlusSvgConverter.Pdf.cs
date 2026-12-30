// 261219Cl 追加 (新規ファイル)
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Imaging;
using System.Drawing.Text;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Numerics;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;

namespace Crystallography
{
    public static partial class EmfPlusSvgConverter
    {
        /// <summary>
        /// 261219Cl 追加: PDF (1.7、1 頁) の書き手。外部の部品は使わない。
        /// <para>頁の大きさは SVG と同じく EMF の枠 (rclBounds) と LogicalDpi から決め、最初の cm で参照デバイスの画素 (y は下向き) を基準にする。
        /// 要素は 1 つずつ q … Q で囲み、既定から違う様式 (色・不透明度・線の太さなど) だけを書く。</para>
        /// <para>文字は、フォントの TrueType の部分集合を CIDFontType2 (Identity-H) として埋め込み、ToUnicode で文字を取り出せるようにする。
        /// CID は (グリフ, 文字) の組に使った順に振り、CIDToGIDMap でグリフへ写す (同じグリフに別の文字が当たるフォントがあるため)。
        /// 埋め込めないフォント (TrueType の輪郭が無い・可変フォント・埋め込みを許さない) や、フォントに無い文字・結合文字を含む行は、
        /// GDI+ の文字の輪郭 (GraphicsPath.AddString) を塗って描き、ActualText で文字を残す。</para>
        /// </summary>
        private sealed class PdfWriter : Writer
        {
            /// <summary>頁の内容 (ASCII だけ)。</summary>
            private readonly StringBuilder c = new();
            private readonly Dictionary<byte, string> alphaStates = [];
            private readonly Dictionary<(ImageData Img, bool Interpolate), string> imageNames = [];
            private readonly List<(string Name, byte[] Data, bool Gray, byte[]? Alpha, int Width, int Height, bool Interpolate)> images = [];
            private readonly Dictionary<(string Family, int Style), PdfFont?> fonts = [];
            public byte[] Result { get; private set; } = [];

            #region 群と図形
            public override void BeginClip(ClipShape cl)
            {
                c.Append("q\n");
                if (cl.Parts.Count == 0) c.Append("0 0 0 0 re W n\n"); // 空の領域 (何も描かない)
                else if (cl.Parts.Count == 1)
                {
                    var (path, m, eo) = cl.Parts[0];
                    if (!AppendPath(path, m)) c.Append("0 0 0 0 re\n");
                    c.Append(eo ? "W* n\n" : "W n\n");
                }
                else
                {
                    // 和集合: 部分ごとに向きをそろえて (符号つきの面積を正に) 一つのパスにし、非零規則で切り抜く。
                    //  向きのそろった部分の重なりは巻数が足し合わされるので和集合になる。偶奇規則の部分は近似になる
                    if (cl.Parts.Any(p => p.EvenOdd)) Note("Clip (union with even-odd parts, approximated)");
                    bool any = false;
                    foreach (var (path, m, _) in cl.Parts)
                        any |= AppendPath(Area(path, m) < 0 ? Reverse(path) : path, m);
                    if (!any) c.Append("0 0 0 0 re\n");
                    c.Append("W n\n");
                }
            }

            //public override void BeginTransform(Matrix3x2 m) => c.Append($"q\n{Mx(m)} cm\n"); // 261230Cl 変更前
            public override void BeginTransform(Matrix3x2 m) => c.Append($"q\n{M(m.M11)} {M(m.M12)} {M(m.M21)} {M(m.M22)} {M(m.M31)} {M(m.M32)} cm\n"); // 261230Cl 変更: Mx を展開

            public override void EndGroup() => c.Append("Q\n");

            public override void Shape(Shape s, Style style)
            {
                int mark = c.Length;
                c.Append("q\n");
                bool stroke = style is StrokeStyle;
                switch (style)
                {
                    case FillStyle f:
                        c.Append(Rgb(f.Color)).Append(" rg\n");
                        Alpha(f.Color);
                        break;
                    case StrokeStyle k:
                        c.Append(Rgb(k.Color)).Append(" RG\n");
                        Alpha(k.Color);
                        c.Append(NW(k.Width)).Append(" w\n");
                        if (k.Cap is 1 or 0x11) c.Append("2 J\n"); // 四角
                        else if (k.Cap is 2 or 0x12) c.Append("1 J\n"); // 丸
                        if (k.Join == 1) c.Append("2 j\n"); // 面取り
                        else if (k.Join == 2) c.Append("1 j\n"); // 丸
                        if (!float.IsNaN(k.MiterLimit) && k.MiterLimit != 10) c.Append(N(Math.Max(1, k.MiterLimit))).Append(" M\n");
                        if (k.Dash is { } dash && dash.Any(v => v > 0) && dash.All(v => v >= 0 && float.IsFinite(v)))
                        {
                            double period = dash.Length % 2 == 0 ? dash.Sum(v => (double)v) : 2 * dash.Sum(v => (double)v);
                            double phase = k.DashOffset % period;
                            if (phase < 0) phase += period;
                            c.Append('[').Append(string.Join(" ", dash.Select(v => NW(v)))).Append("] ").Append(NW(phase)).Append(" d\n");
                        }
                        break;
                }
                bool drawn = s switch
                {
                    RectShape { R: var r } => Append($"{N(r.X)} {N(r.Y)} {N(r.Width)} {N(r.Height)} re\n"),
                    EllipseShape { R: var r } => AppendEllipse(r),
                    PolyShape p => AppendPoly(p.Points, p.Closed),
                    ArcShape a => AppendArc(a.R, a.Start, a.Sweep, a.Pie),
                    PathShape p => AppendPath(p.Path, Matrix3x2.Identity),
                    _ => false,
                };
                if (!drawn) { c.Length = mark; return; } // 描くパスが無い (点が 0 個など)
                c.Append(stroke ? "S\n" : style is FillStyle { EvenOdd: true } ? "f*\n" : "f\n").Append("Q\n");
            }

            private bool Append(string s)
            {
                c.Append(s);
                return true;
            }

            private bool AppendPoly(PointF[] pts, bool closed)
            {
                if (pts.Length == 0) return false;
                for (int i = 0; i < pts.Length; i++) c.Append($"{N(pts[i].X)} {N(pts[i].Y)} {(i == 0 ? 'm' : 'l')}\n");
                if (closed) c.Append("h\n");
                return true;
            }

            /// <summary>GDI+ のパス (点の種類 0 始点・1 直線・3 Bézier、0x80 で閉じる) を、点を m で写して書く。SVG の PathD と同じ読み方。</summary>
            private bool AppendPath(PathData path, Matrix3x2 m)
            {
                var (pts, types) = (path.Points, path.Types);
                bool started = false;
                for (int i = 0; i < pts.Length; i++)
                {
                    int t = types[i] & 7;
                    if (t == 3 && i + 2 < pts.Length && started)
                    {
                        c.Append($"{P(pts[i], m)} {P(pts[i + 1], m)} {P(pts[i + 2], m)} c\n");
                        i += 2;
                    }
                    else c.Append(P(pts[i], m)).Append(t == 0 || !started ? " m\n" : " l\n");
                    started = true;
                    if ((types[i] & 0x80) != 0) c.Append("h\n");
                }
                return started;
            }

            private bool AppendEllipse(RectangleF r)
            {
                const double K = 0.5522847498307936; // 4 (√2 − 1) / 3
                double rx = Math.Abs(r.Width) / 2.0, ry = Math.Abs(r.Height) / 2.0, cx = r.X + r.Width / 2.0, cy = r.Y + r.Height / 2.0;
                c.Append($"{N(cx + rx)} {N(cy)} m\n");
                c.Append($"{N(cx + rx)} {N(cy + K * ry)} {N(cx + K * rx)} {N(cy + ry)} {N(cx)} {N(cy + ry)} c\n");
                c.Append($"{N(cx - K * rx)} {N(cy + ry)} {N(cx - rx)} {N(cy + K * ry)} {N(cx - rx)} {N(cy)} c\n");
                c.Append($"{N(cx - rx)} {N(cy - K * ry)} {N(cx - K * rx)} {N(cy - ry)} {N(cx)} {N(cy - ry)} c\n");
                c.Append($"{N(cx + K * rx)} {N(cy - ry)} {N(cx + rx)} {N(cy - K * ry)} {N(cx + rx)} {N(cy)} c\nh\n");
                return true;
            }

            /// <summary>円弧・扇形を 90° 以下の Bézier に分けて書く。GDI+ の角度 (楕円上の点への向き θ) は媒介変数 t = atan2(rx sinθ, ry cosθ) に直す。
            /// 一周以上なら (SVG と同じく) 扇形でも楕円全体を書く。</summary>
            private bool AppendArc(RectangleF r, float start, float sweep, bool pie)
            {
                double rx = Math.Abs(r.Width) / 2.0, ry = Math.Abs(r.Height) / 2.0, cx = r.X + r.Width / 2.0, cy = r.Y + r.Height / 2.0;
                double Param(double deg) => Math.Atan2(rx * Math.Sin(deg * Math.PI / 180), ry * Math.Cos(deg * Math.PI / 180));
                bool full = Math.Abs(sweep) >= 360;
                double t0 = Param(start), dt;
                if (full) dt = Math.Sign(sweep) * 2 * Math.PI;
                else
                {
                    dt = Param(start + sweep) - t0;
                    dt -= 2 * Math.PI * Math.Floor(dt / (2 * Math.PI)); // [0, 2π)
                    if (sweep < 0) dt -= 2 * Math.PI;
                    if (dt == 0) dt = Math.Sign(sweep) * 2 * Math.PI;
                }
                (double X, double Y) E(double t) => (cx + rx * Math.Cos(t), cy + ry * Math.Sin(t));
                var p0 = E(t0);
                if (pie && !full) c.Append($"{N(cx)} {N(cy)} m\n{N(p0.X)} {N(p0.Y)} l\n");
                else c.Append($"{N(p0.X)} {N(p0.Y)} m\n");
                int n = Math.Max(1, (int)Math.Ceiling(Math.Abs(dt) / (Math.PI / 2) - 1e-9));
                for (int i = 0; i < n; i++)
                {
                    double a0 = t0 + dt * i / n, a1 = t0 + dt * (i + 1) / n, k = 4.0 / 3 * Math.Tan((a1 - a0) / 4);
                    var (x0, y0) = E(a0);
                    var (x3, y3) = E(a1);
                    c.Append($"{N(x0 - k * rx * Math.Sin(a0))} {N(y0 + k * ry * Math.Cos(a0))} {N(x3 + k * rx * Math.Sin(a1))} {N(y3 - k * ry * Math.Cos(a1))} {N(x3)} {N(y3)} c\n");
                }
                if (pie || full) c.Append("h\n");
                return true;
            }

            /// <summary>パスの点 (制御点を含む) を m で写した多角形の符号つきの面積。向きを決めるだけに使う。</summary>
            private static double Area(PathData path, Matrix3x2 m)
            {
                double a = 0;
                var pts = path.Points.Select(q => Vector2.Transform(new(q.X, q.Y), m)).ToArray();
                for (int i = 0; i < pts.Length; i++)
                {
                    var (p, q) = (pts[i], pts[(i + 1) % pts.Length]);
                    a += (double)p.X * q.Y - (double)q.X * p.Y;
                }
                return a;
            }

            /// <summary>パスの向きを逆にする (閉じた・開いた部分パスごとに、点の順と区間の種類を逆に並べる)。</summary>
            private static PathData Reverse(PathData path)
            {
                var (pts, types) = (path.Points, path.Types);
                var rp = new List<PointF>(pts.Length);
                var rt = new List<byte>(pts.Length);
                for (int s = 0; s < pts.Length;)
                {
                    int e = s + 1;
                    while (e < pts.Length && (types[e] & 7) != 0 && (types[e - 1] & 0x80) == 0) e++; // [s, e) が一つの部分パス
                    bool closed = (types[e - 1] & 0x80) != 0;
                    for (int j = e - 1; j >= s; j--)
                    {
                        rp.Add(pts[j]);
                        rt.Add(j == e - 1 ? (byte)0 : (byte)(types[j + 1] & 7)); // 区間 j → j+1 の種類を、逆向きの区間 j+1 → j に付ける
                    }
                    if (closed) rt[^1] |= 0x80;
                    s = e;
                }
                return new([.. rp], [.. rt], path.Winding);
            }
            #endregion

            #region 画像
            public override void Image(ImageData img, PointF ul, PointF ur, PointF ll, float srcW, float srcH, bool pixelated)
            {
                if (!imageNames.TryGetValue((img, !pixelated), out var name))
                {
                    try
                    {
                        using var bmp = new Bitmap(new MemoryStream(img.Bytes));
                        int w = bmp.Width, h = bmp.Height;
                        var bd = bmp.LockBits(new Rectangle(0, 0, w, h), ImageLockMode.ReadOnly, PixelFormat.Format32bppArgb); // 乗算前の値 (PArgb ではない)
                        var row = new byte[w * 4];
                        var rgb = new byte[w * h * 3];
                        var alpha = new byte[w * h];
                        bool gray = true, opaque = true;
                        for (int y = 0; y < h; y++)
                        {
                            Marshal.Copy(bd.Scan0 + y * bd.Stride, row, 0, row.Length);
                            for (int x = 0; x < w; x++)
                            {
                                byte b = row[4 * x], g = row[4 * x + 1], r = row[4 * x + 2], a = row[4 * x + 3];
                                int k = y * w + x;
                                (rgb[3 * k], rgb[3 * k + 1], rgb[3 * k + 2], alpha[k]) = (r, g, b, a);
                                gray &= r == g && g == b;
                                opaque &= a == 255;
                            }
                        }
                        bmp.UnlockBits(bd);
                        var data = gray ? [.. Enumerable.Range(0, w * h).Select(k => rgb[3 * k])] : rgb; // 灰色だけなら DeviceGray
                        images.Add((name = $"Im{images.Count}", Deflate(data), gray, opaque ? null : Deflate(alpha), w, h, !pixelated));
                        imageNames[(img, !pixelated)] = name;
                    }
                    catch (Exception e) when (e is ArgumentException or ExternalException)
                    {
                        Note("DrawImage (image not converted)");
                        return;
                    }
                }
                // 画像は単位正方形に描かれ、(0, 1) が左上の画素。単位正方形の (0, 0)・(1, 0)・(0, 1) を左下・右下・左上へ写す
                c.Append($"q\n{M(ur.X - ul.X)} {M(ur.Y - ul.Y)} {M(ul.X - ll.X)} {M(ul.Y - ll.Y)} {M(ll.X)} {M(ll.Y)} cm\n/{name} Do\nQ\n");
            }
            #endregion

            #region 文字
            public override void Text(string line, float x, float y, FontData f, float em, int anchor, uint color)
            {
                line = new string([.. line.Replace('\t', ' ').Where(ch => ch >= ' ')]); // SVG と同じく制御文字は落とす
                if (line.Length == 0 || !(em > 0) || !float.IsFinite(em)) return;
                var key = (f.Family, f.Style & 3);
                if (!fonts.TryGetValue(key, out var font)) fonts[key] = font = PdfFont.Load(f.Family, f.Style & 3, Note, fonts.Count);
                if (font == null || !font.TryMap(line, out var gids))
                {
                    if (font != null) Note("Text (characters not in the font or combining, as outlines)");
                    OutlineText(line, x, y, f, em, anchor, color);
                    return;
                }
                // 揃えの幅は送り幅の和 (GDI+ と同じく、行末の空白は数えない)
                int visible = line.TrimEnd().Length;
                float width = gids.Take(visible).Sum(g => (float)font.Advance(g)) * em / font.UnitsPerEm;
                float x0 = anchor switch { 1 => x - width / 2, 2 => x - width, _ => x };
                c.Append("q\n").Append(Rgb(color)).Append(" rg\n");
                Alpha(color);
                var hex = new StringBuilder();
                for (int i = 0; i < line.Length; i++) hex.Append(font.Cid(gids[i], line[i].ToString()).ToString("X4"));
                c.Append($"BT\n/{font.Resource} {NW(em)} Tf\n");
                if (font.SimBold) c.Append(Rgb(color)).Append($" RG\n1 j\n{NW(em * 0.025)} w\n2 Tr\n"); // 合成の太字: 輪郭を塗りと同じ色の細い線でなぞる
                c.Append($"1 0 {(font.SimItalic ? "0.2" : "0")} -1 {N(x0)} {N(y)} Tm\n<{hex}> Tj\nET\n"); // 文字の空間は y が上向きなので -1 で戻す。合成の斜体は傾き 0.2
                if ((f.Style & 4) != 0) c.Append($"{N(x0)} {N(y - font.UnderlinePos * em)} {N(width)} {NW(font.UnderlineThick * em)} re f\n");
                if ((f.Style & 8) != 0) c.Append($"{N(x0)} {N(y - font.StrikePos * em)} {N(width)} {NW(font.StrikeThick * em)} re f\n");
                c.Append("Q\n");
            }

            /// <summary>文字を GDI+ の輪郭 (GraphicsPath.AddString) で塗る。大きな文字で輪郭を作って縮める。GDI+ は、フォントに無い文字を代わりのフォントで描く。
        /// 文字を選ぶ・探す・取り出すために、その書体を埋め込めるなら透明な文字 (描画モード 3) を重ね、どちらも ActualText で囲む。</summary>
            private void OutlineText(string line, float x, float y, FontData f, float em, int anchor, uint color)
            {
                const float Big = 1000;
                FontFamily family;
                try { family = new FontFamily(f.Family); }
                catch (ArgumentException) { family = new FontFamily(GenericFontFamilies.SansSerif); }
                using (family)
                {
                    var fs = (FontStyle)(f.Style & 15);
                    if (!family.IsStyleAvailable(fs & (FontStyle.Bold | FontStyle.Italic))) fs &= ~(FontStyle.Bold | FontStyle.Italic);
                    using var gp = new GraphicsPath(FillMode.Winding);
                    gp.AddString(line, family, (int)fs, Big, PointF.Empty, StringFormat.GenericTypographic);
                    float width;
                    using (var bmp = new Bitmap(1, 1))
                    using (var g = Graphics.FromImage(bmp))
                    using (var font = new Font(family, Big, fs, GraphicsUnit.Pixel))
                        width = g.MeasureString(line, font, PointF.Empty, StringFormat.GenericTypographic).Width;
                    float k = em / Big, x0 = anchor switch { 1 => x - width * k / 2, 2 => x - width * k, _ => x };
                    if (gp.PointCount == 0) return;
                    var utf16 = string.Concat(Encoding.BigEndianUnicode.GetBytes(line).Select(b => b.ToString("X2")));
                    c.Append($"/Span <</ActualText <FEFF{utf16}>>> BDC\nq\n").Append(Rgb(color)).Append(" rg\n");
                    Alpha(color);
                    // AddString は行の上端を原点に置き、基線は上端から em × Ascent 下
                    c.Append($"q\n{M(k)} 0 0 {M(k)} {N(x0)} {N(y - em * f.Ascent)} cm\n");
                    AppendPath(new PathData(gp.PathPoints, gp.PathTypes, true), Matrix3x2.Identity);
                    c.Append("f\nQ\n");
                    if (fonts.GetValueOrDefault((f.Family, f.Style & 3)) is { } pf)
                    {
                        // 透明な文字。グリフの無い文字は .notdef (GID 0) に当て、ToUnicode で本来の文字を返す。サロゲートの対は 1 つの CID にする。
                        //  幅は Tz で輪郭の行の幅にそろえる (選んだときの範囲が輪郭と重なる)
                        var hex = new StringBuilder();
                        float natural = 0;
                        for (int i = 0; i < line.Length; i++)
                        {
                            bool pair = char.IsHighSurrogate(line[i]) && i + 1 < line.Length && char.IsLowSurrogate(line[i + 1]);
                            int gid = pair ? 0 : pf.GlyphOrZero(line[i]);
                            hex.Append(pf.Cid(gid, line.Substring(i, pair ? 2 : 1)).ToString("X4"));
                            natural += pf.Advance(gid) * em / pf.UnitsPerEm;
                            if (pair) i++;
                        }
                        float tz = natural > 0 ? 100 * width * k / natural : 100;
                        c.Append($"BT\n/{pf.Resource} {NW(em)} Tf\n3 Tr\n{N(tz)} Tz\n1 0 0 -1 {N(x0)} {N(y)} Tm\n<{hex}> Tj\nET\n");
                    }
                    c.Append("Q\nEMC\n");
                }
            }
            #endregion

            #region 様式
            private static string Rgb(uint argb) => $"{C((argb >> 16) & 0xFF)} {C((argb >> 8) & 0xFF)} {C(argb & 0xFF)}";

            private static string C(uint v) => (v / 255.0).ToString("0.####", Inv);

            /// <summary>不透明でなければ、その不透明度 (線 CA・塗り ca の両方) の ExtGState を使う。</summary>
            private void Alpha(uint argb)
            {
                byte a = (byte)(argb >> 24);
                if (a == 255) return;
                if (!alphaStates.TryGetValue(a, out var name)) alphaStates[a] = name = $"GS{alphaStates.Count}";
                c.Append('/').Append(name).Append(" gs\n");
            }

            //private static string Mx(Matrix3x2 m) => $"{M(m.M11)} {M(m.M12)} {M(m.M21)} {M(m.M22)} {M(m.M31)} {M(m.M32)}"; // 261230Cl 変更前 (BeginTransform へ展開)

            private static string P(PointF q, Matrix3x2 m)
            {
                var v = Vector2.Transform(new(q.X, q.Y), m);
                return $"{N(v.X)} {N(v.Y)}";
            }
            #endregion

            #region 組み立て
            public override void Finish(Frame fr)
            {
                double sx = 72.0 / fr.DpiX, sy = 72.0 / fr.DpiY;
                var objs = new List<byte[]>();
                int Reserve()
                {
                    objs.Add([]);
                    return objs.Count;
                }
                void Set(int id, string body) => objs[id - 1] = Encoding.ASCII.GetBytes(body);
                void SetStream(int id, string dict, byte[] data) => objs[id - 1] = [.. Encoding.ASCII.GetBytes($"<<{dict} /Length {data.Length}>>\nstream\n"), .. data, .. "\nendstream"u8];
                int catalog = Reserve(), pages = Reserve(), page = Reserve(), contents = Reserve(), info = Reserve();

                // 頁の内容: 参照デバイスの画素 (y は下向き) → pt (y は上向き)
                var content = $"{M(sx)} 0 0 {M(-sy)} {M(-fr.Left * sx)} {M((fr.Top + fr.Height) * sy)} cm\n{c}";
                SetStream(contents, " /Filter /FlateDecode", Deflate(Encoding.ASCII.GetBytes(content)));

                var res = new StringBuilder();
                if (alphaStates.Count > 0)
                    res.Append(" /ExtGState <<").Append(string.Concat(alphaStates.Select(s => $" /{s.Value} << /Type /ExtGState /CA {C(s.Key)} /ca {C(s.Key)} >>"))).Append(" >>");
                if (images.Count > 0)
                {
                    res.Append(" /XObject <<");
                    foreach (var im in images)
                    {
                        int id = Reserve(), mask = im.Alpha == null ? 0 : Reserve();
                        string Dict(bool gray, bool smask) => $" /Type /XObject /Subtype /Image /Width {im.Width} /Height {im.Height} /ColorSpace /{(gray ? "DeviceGray" : "DeviceRGB")} /BitsPerComponent 8 /Interpolate {(im.Interpolate ? "true" : "false")}{(smask ? $" /SMask {mask} 0 R" : "")} /Filter /FlateDecode";
                        SetStream(id, Dict(im.Gray, mask != 0), im.Data);
                        if (mask != 0) SetStream(mask, Dict(true, false), im.Alpha!);
                        res.Append($" /{im.Name} {id} 0 R");
                    }
                    res.Append(" >>");
                }
                var used = fonts.Values.Where(fo => fo != null && fo.CidCount > 0).Select(fo => fo!).ToList();
                if (used.Count > 0)
                {
                    res.Append(" /Font <<");
                    foreach (var fo in used) res.Append($" /{fo.Resource} {fo.Write(Reserve, Set, SetStream)} 0 R");
                    res.Append(" >>");
                }

                Set(catalog, $"<< /Type /Catalog /Pages {pages} 0 R >>");
                Set(pages, $"<< /Type /Pages /Kids [{page} 0 R] /Count 1 >>");
                Set(page, $"<< /Type /Page /Parent {pages} 0 R /MediaBox [0 0 {N(fr.Width * sx)} {N(fr.Height * sy)}] /Resources <<{res} >> /Contents {contents} 0 R >>");
                var app = (Assembly.GetEntryAssembly()?.GetName().Name ?? "Crystallography").Replace("\\", "").Replace("(", "").Replace(")", "");
                Set(info, $"<< /Producer ({app} \\(EMF+ to PDF\\)) >>");

                using var ms = new MemoryStream();
                void W(string s) => ms.Write(Encoding.ASCII.GetBytes(s));
                W("%PDF-1.7\n");
                ms.Write([(byte)'%', 0xE2, 0xE3, 0xCF, 0xD3, (byte)'\n']); // バイナリを含むことを示す行
                W($"% Created with {app} (EMF+ to PDF)\n");
                if (Notes.Count > 0) W("% Not converted or approximated: " + string.Join(", ", Notes.Select(n => $"{n.Key} x{n.Value}")) + "\n");
                var offsets = new long[objs.Count];
                for (int i = 0; i < objs.Count; i++)
                {
                    offsets[i] = ms.Position;
                    W($"{i + 1} 0 obj\n");
                    ms.Write(objs[i]);
                    W("\nendobj\n");
                }
                long xref = ms.Position;
                W($"xref\n0 {objs.Count + 1}\n0000000000 65535 f \n");
                foreach (var o in offsets) W($"{o:D10} 00000 n \n"); // 各行 20 バイト
                W($"trailer\n<< /Size {objs.Count + 1} /Root {catalog} 0 R /Info {info} 0 R >>\nstartxref\n{xref}\n%%EOF\n");
                Result = ms.ToArray();
            }

            private static byte[] Deflate(byte[] data)
            {
                using var ms = new MemoryStream();
                using (var z = new ZLibStream(ms, CompressionLevel.SmallestSize)) z.Write(data);
                return ms.ToArray();
            }
            #endregion

            /// <summary>
            /// 埋め込む TrueType フォント (1 つの書体とスタイル)。テーブルは GDI の GetFontData で 1 つずつ取る (TTC の中の書体でもよい)。
            /// </summary>
            private sealed class PdfFont
            {
                public string Resource = "";
                private string psName = "";
                private Dictionary<string, byte[]> t = [];
                public int UnitsPerEm = 1000;
                private int numGlyphs, numHMetrics, cmapOffset = -1, cmapFormat;
                private bool symbol, keepAll, fixedPitch, serif, italic;
                public bool SimBold, SimItalic;
                /// <summary>下線・取り消し線の位置 (基線から上向き) と太さ。em を 1 とする。</summary>
                public float UnderlinePos = -0.1f, UnderlineThick = 0.05f, StrikePos = 0.26f, StrikeThick = 0.05f;
                private readonly Dictionary<(int Gid, string Text), int> cids = [];
                private readonly List<(int Gid, string Text)> cidList = [(0, "")]; // CID 0 は .notdef
                public int CidCount => cidList.Count - 1;

                /// <summary>書体を読む。埋め込めなければ理由を注記して null (その書体の文字は輪郭で描く)。</summary>
                public static PdfFont? Load(string family, int style, Action<string> note, int index)
                {
                    bool bold = (style & 1) != 0, ital = (style & 2) != 0;
                    var t = Tables(family, bold, ital, ["head", "hhea", "maxp", "hmtx", "loca", "glyf", "cvt ", "fpgm", "prep", "cmap", "OS/2", "post", "name", "fvar"]);
                    if (t == null || !new[] { "head", "hhea", "maxp", "hmtx", "loca", "glyf", "cmap" }.All(t.ContainsKey))
                    {
                        note("Text (font without TrueType outlines, as outlines)");
                        return null;
                    }
                    if (t.ContainsKey("fvar"))
                    {
                        note("Text (variable font, as outlines)");
                        return null;
                    }
                    var f = new PdfFont { t = t, Resource = $"F{index}" };
                    int fsType = t.TryGetValue("OS/2", out var os2) && os2.Length >= 10 ? U16(os2, 8) : 0;
                    if ((fsType & 0x000E) == 0x0002 || (fsType & 0x0200) != 0) // 制限付き (埋め込み不可)・ビットマップだけ
                    {
                        note("Text (font does not allow embedding, as outlines)");
                        return null;
                    }
                    if ((fsType & 0x0100) != 0) // 部分集合を許さない: 小さければ丸ごと埋め込む
                    {
                        if (t["glyf"].Length > 8 << 20)
                        {
                            note("Text (font does not allow subsetting, as outlines)");
                            return null;
                        }
                        f.keepAll = true;
                    }
                    try { f.Read(); }
                    catch (Exception e) when (e is IndexOutOfRangeException or ArgumentException or InvalidDataException)
                    {
                        note("Text (unreadable font, as outlines)");
                        return null;
                    }
                    // 合成の太字・斜体: 太字 (斜体) を求めて選ばれた書体が、太字 (斜体) を求めない書体と同じなら、GDI は書体を合成している
                    static byte[]? HeadOf(string family, bool b, bool i) => Tables(family, b, i, ["head"])?.GetValueOrDefault("head");
                    f.SimBold = bold && HeadOf(family, false, ital) is { } h1 && h1.AsSpan().SequenceEqual(t["head"]);
                    f.SimItalic = ital && HeadOf(family, bold, false) is { } h2 && h2.AsSpan().SequenceEqual(t["head"]);
                    if (f.SimItalic) f.italic = true;
                    return f;
                }

                private void Read()
                {
                    byte[] head = t["head"], hhea = t["hhea"];
                    UnitsPerEm = U16(head, 18);
                    if (UnitsPerEm is < 16 or > 16384) throw new InvalidDataException();
                    numGlyphs = U16(t["maxp"], 4);
                    numHMetrics = Math.Clamp(U16(hhea, 34), 1, Math.Max(1, t["hmtx"].Length / 4));
                    italic = (U16(head, 44) & 2) != 0;
                    if (t.TryGetValue("post", out var post) && post.Length >= 16)
                    {
                        italic |= I32(post, 4) != 0;
                        UnderlinePos = I16(post, 8) / (float)UnitsPerEm;
                        UnderlineThick = Math.Max(1, (int)I16(post, 10)) / (float)UnitsPerEm;
                        fixedPitch = I32(post, 12) != 0;
                    }
                    if (t.TryGetValue("OS/2", out var os2) && os2.Length >= 30)
                    {
                        StrikeThick = Math.Max(1, (int)I16(os2, 26)) / (float)UnitsPerEm;
                        StrikePos = I16(os2, 28) / (float)UnitsPerEm;
                        if (os2.Length >= 34) serif = os2[32] == 2 && os2[33] is >= 2 and <= 10; // PANOSE: 欧文の本文用で、セリフあり
                    }
                    // cmap: (3,10) の形式 12、(3,1)・(0,*) の形式 4、記号の (3,0) の順に探す
                    var cmap = t["cmap"];
                    int best = -1, bestRank = 99;
                    for (int i = 0, n = U16(cmap, 2); i < n; i++)
                    {
                        int pid = U16(cmap, 4 + 8 * i), eid = U16(cmap, 6 + 8 * i), off = (int)U32(cmap, 8 + 8 * i);
                        if (off + 4 > cmap.Length) continue;
                        int fmt = U16(cmap, off);
                        int rank = (pid, eid, fmt) switch { (3, 10, 12) => 0, (0, _, 12) => 1, (3, 1, 4) => 2, (0, _, 4) => 3, (3, 0, 4) => 4, _ => 99 };
                        if (rank < bestRank) (best, bestRank) = (off, rank);
                    }
                    if (best < 0) throw new InvalidDataException();
                    (cmapOffset, cmapFormat, symbol) = (best, U16(cmap, best), bestRank == 4);
                    psName = PostScriptName() ?? "Font";
                }

                /// <summary>name の ID 6 (PostScript の名前)。PDF の名前に使える文字だけを残す。</summary>
                private string? PostScriptName()
                {
                    if (!t.TryGetValue("name", out var nm) || nm.Length < 6) return null;
                    int count = U16(nm, 2), strings = U16(nm, 4);
                    for (int i = 0; i < count && 6 + 12 * i + 12 <= nm.Length; i++)
                    {
                        int r = 6 + 12 * i, pid = U16(nm, r), id = U16(nm, r + 6), len = U16(nm, r + 8), off = strings + U16(nm, r + 10);
                        if (id != 6 || off + len > nm.Length || pid is not (1 or 3)) continue;
                        var s = pid == 3 ? Encoding.BigEndianUnicode.GetString(nm, off, len) : Encoding.ASCII.GetString(nm, off, len);
                        s = new string([.. s.Where(ch => ch is (>= 'A' and <= 'Z') or (>= 'a' and <= 'z') or (>= '0' and <= '9') or '-' or '_' or '.')]);
                        if (s.Length > 0) return s;
                    }
                    return null;
                }

                /// <summary>文字のグリフ番号。無ければ 0。</summary>
                private int Glyph(int ch)
                {
                    var b = t["cmap"];
                    int o = cmapOffset;
                    if (symbol && ch < 0x100) ch |= 0xF000; // 記号のフォントは F000〜F0FF に置く
                    if (cmapFormat == 12)
                    {
                        for (long i = 0, n = U32(b, o + 12); i < n; i++)
                        {
                            int g = o + 16 + (int)i * 12;
                            if (ch >= U32(b, g) && ch <= U32(b, g + 4)) return (int)(U32(b, g + 8) + (ch - U32(b, g)));
                        }
                        return 0;
                    }
                    int segs = U16(b, o + 6) / 2;
                    for (int i = 0; i < segs; i++)
                    {
                        int end = U16(b, o + 14 + 2 * i);
                        if (ch > end) continue;
                        int start = U16(b, o + 16 + 2 * segs + 2 * i), delta = I16(b, o + 16 + 4 * segs + 2 * i);
                        int roPos = o + 16 + 6 * segs + 2 * i, ro = U16(b, roPos);
                        if (ch < start) return 0;
                        if (ro == 0) return (ch + delta) & 0xFFFF;
                        int gp = roPos + ro + 2 * (ch - start);
                        int gl = gp + 2 <= b.Length ? U16(b, gp) : 0;
                        return gl == 0 ? 0 : (gl + delta) & 0xFFFF;
                    }
                    return 0;
                }

                private (int Start, int End) GlyphRange(int g)
                {
                    bool longLoca = I16(t["head"], 50) != 0;
                    var loca = t["loca"];
                    int Off(int i) => longLoca ? (int)U32(loca, 4 * i) : U16(loca, 2 * i) * 2;
                    int s = Off(g), e = Off(g + 1);
                    return s < 0 || e < s || e > t["glyf"].Length ? (0, 0) : (s, e);
                }

                /// <summary>行の文字をグリフ番号にする。フォントに無い文字・サロゲート・結合文字・中身の無いグリフがあれば false (行を輪郭で描く)。</summary>
                public bool TryMap(string s, out int[] gids)
                {
                    gids = new int[s.Length];
                    for (int i = 0; i < s.Length; i++)
                    {
                        char ch = s[i];
                        if (char.IsSurrogate(ch) || char.GetUnicodeCategory(ch) is UnicodeCategory.NonSpacingMark or UnicodeCategory.SpacingCombiningMark
                            or UnicodeCategory.EnclosingMark or UnicodeCategory.Format) return false;
                        int g = Glyph(ch);
                        if (g <= 0 || g >= numGlyphs) return false;
                        var (st, en) = GlyphRange(g);
                        if (en == st && !char.IsWhiteSpace(ch)) return false; // 輪郭の無いグリフ (ビットマップだけのフォントなど)
                        gids[i] = g;
                    }
                    return true;
                }

                public int Advance(int g) => U16(t["hmtx"], 4 * Math.Min(g, numHMetrics - 1));

                /// <summary>(グリフ, 文字) の CID。初めてなら使った順に振る。文字はふつう 1 文字 (サロゲートの対なら 2)。</summary>
                public int Cid(int gid, string text)
                {
                    if (!cids.TryGetValue((gid, text), out int cid))
                    {
                        cids[(gid, text)] = cid = cidList.Count;
                        cidList.Add((gid, text));
                    }
                    return cid;
                }

                /// <summary>文字のグリフ番号。フォントに無ければ 0 (.notdef)。</summary>
                public int GlyphOrZero(char ch)
                {
                    int g = Glyph(ch);
                    return g > 0 && g < numGlyphs ? g : 0;
                }

                /// <summary>フォントの PDF のオブジェクト (Type0・CIDFontType2・FontDescriptor・FontFile2・CIDToGIDMap・ToUnicode) を書き、Type0 の番号を返す。</summary>
                public int Write(Func<int> reserve, Action<int, string> set, Action<int, string, byte[]> setStream)
                {
                    var gids = cidList.Skip(1).Select(x => x.Gid).Distinct().OrderBy(g => g).ToList();
                    var ttf = Subset(gids);
                    // 部分集合の名前の接頭辞 (大文字 6 文字)。名前と使ったグリフから決める (同じ名前で中身の違う部分集合を作らない)
                    ulong hash = 14695981039346656037;
                    foreach (var v in psName.Select(ch => (int)ch).Concat(gids)) hash = (hash ^ (uint)v) * 1099511628211;
                    var tag = new string([.. Enumerable.Range(0, 6).Select(i => (char)('A' + (int)(hash >> (5 * i) & 31) % 26))]);
                    string name = $"{tag}+{psName}";
                    float k = 1000f / UnitsPerEm;
                    byte[] head = t["head"], hhea = t["hhea"];
                    int ascent = (int)Math.Round(I16(hhea, 4) * k), descent = (int)Math.Round(I16(hhea, 6) * k);
                    int capHeight = t.TryGetValue("OS/2", out var os2) && os2.Length >= 90 && U16(os2, 0) >= 2 ? (int)Math.Round(I16(os2, 88) * k) : (int)Math.Round(ascent * 0.7);
                    int weight = os2 != null && os2.Length >= 6 ? U16(os2, 4) : 400;
                    float italicAngle = t.TryGetValue("post", out var post) && post.Length >= 8 ? I32(post, 4) / 65536f : 0;
                    if (SimItalic && italicAngle == 0) italicAngle = -11.3f; // 傾き 0.2
                    int flags = 32 | (fixedPitch ? 1 : 0) | (serif ? 2 : 0) | (italic ? 64 : 0);

                    int type0 = reserve(), cidFont = reserve(), desc = reserve(), file = reserve(), map = reserve(), toUni = reserve();
                    setStream(file, $" /Length1 {ttf.Length} /Filter /FlateDecode", Deflate(ttf));
                    set(desc, $"<< /Type /FontDescriptor /FontName /{name} /Flags {flags} /FontBBox [{(int)Math.Floor(I16(head, 36) * k)} {(int)Math.Floor(I16(head, 38) * k)} {(int)Math.Ceiling(I16(head, 40) * k)} {(int)Math.Ceiling(I16(head, 42) * k)}]"
                        + $" /ItalicAngle {N(italicAngle)} /Ascent {ascent} /Descent {descent} /CapHeight {capHeight} /StemV {(SimBold ? 140 : 10 + 220 * Math.Max(0, weight - 50) / 900)} /FontFile2 {file} 0 R >>");
                    var cidToGid = new byte[2 * cidList.Count];
                    for (int i = 0; i < cidList.Count; i++) (cidToGid[2 * i], cidToGid[2 * i + 1]) = ((byte)(cidList[i].Gid >> 8), (byte)cidList[i].Gid);
                    setStream(map, " /Filter /FlateDecode", Deflate(cidToGid));
                    var widths = string.Join(" ", cidList.Skip(1).Select(x => ((int)Math.Round(Advance(x.Gid) * k)).ToString(Inv)));
                    set(cidFont, $"<< /Type /Font /Subtype /CIDFontType2 /BaseFont /{name} /CIDSystemInfo << /Registry (Adobe) /Ordering (Identity) /Supplement 0 >>"
                        + $" /FontDescriptor {desc} 0 R /DW 1000 /W [1 [{widths}]] /CIDToGIDMap {map} 0 R >>");
                    var cmap = new StringBuilder("/CIDInit /ProcSet findresource begin\n12 dict begin\nbegincmap\n/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def\n"
                        + "/CMapName /Adobe-Identity-UCS def\n/CMapType 2 def\n1 begincodespacerange\n<0000> <FFFF>\nendcodespacerange\n");
                    for (int s = 1; s < cidList.Count; s += 100) // bfchar は 100 件ずつ
                    {
                        int n = Math.Min(100, cidList.Count - s);
                        cmap.Append($"{n} beginbfchar\n");
                        for (int i = s; i < s + n; i++) cmap.Append($"<{i:X4}> <{System.Convert.ToHexString(Encoding.BigEndianUnicode.GetBytes(cidList[i].Text))}>\n");
                        cmap.Append("endbfchar\n");
                    }
                    cmap.Append("endcmap\nCMapName currentdict /CMap defineresource pop\nend\nend\n");
                    setStream(toUni, " /Filter /FlateDecode", Deflate(Encoding.ASCII.GetBytes(cmap.ToString())));
                    set(type0, $"<< /Type /Font /Subtype /Type0 /BaseFont /{name} /Encoding /Identity-H /DescendantFonts [{cidFont} 0 R] /ToUnicode {toUni} 0 R >>");
                    return type0;
                }

                /// <summary>
                /// TrueType の部分集合。使ったグリフ (と複合グリフの部品、GID 0) の glyf だけを残し、ほかは長さ 0 にする。GID は変えない。
                /// 表は PDF が CIDFontType2 に求めるもの (head hhea loca maxp cvt prep glyf hmtx fpgm) だけにする (cmap は入れない)。
                /// </summary>
                private byte[] Subset(List<int> used)
                {
                    byte[] glyf = t["glyf"];
                    var keep = new bool[numGlyphs];
                    var stack = new Stack<int>(used.Append(0));
                    while (stack.Count > 0)
                    {
                        int g = stack.Pop();
                        if (g < 0 || g >= numGlyphs || keep[g]) continue;
                        keep[g] = true;
                        var (s, e) = GlyphRange(g);
                        if (e - s < 10 || I16(glyf, s) >= 0) continue;
                        for (int q = s + 10; q + 4 <= e;) // 複合グリフの部品
                        {
                            int fl = U16(glyf, q);
                            stack.Push(U16(glyf, q + 2));
                            q += 4 + ((fl & 1) != 0 ? 4 : 2) + ((fl & 8) != 0 ? 2 : (fl & 0x40) != 0 ? 4 : (fl & 0x80) != 0 ? 8 : 0);
                            if ((fl & 0x20) == 0) break;
                        }
                    }
                    var newGlyf = new MemoryStream();
                    var loca = new byte[4 * (numGlyphs + 1)];
                    for (int g = 0; g <= numGlyphs; g++)
                    {
                        PutU32(loca, 4 * g, (uint)newGlyf.Length);
                        if (g == numGlyphs || !(keep[g] || keepAll)) continue;
                        var (s, e) = GlyphRange(g);
                        newGlyf.Write(glyf, s, e - s);
                        while (newGlyf.Length % 4 != 0) newGlyf.WriteByte(0);
                    }
                    var head = (byte[])t["head"].Clone();
                    PutU32(head, 8, 0); // checkSumAdjustment は最後に入れる
                    (head[50], head[51]) = (0, 1); // indexToLocFormat = 1 (long)
                    var tables = new SortedDictionary<string, byte[]>(StringComparer.Ordinal) { ["glyf"] = newGlyf.ToArray(), ["head"] = head, ["loca"] = loca };
                    foreach (var tag in new[] { "cvt ", "fpgm", "hhea", "hmtx", "maxp", "prep" })
                        if (t.TryGetValue(tag, out var v)) tables[tag] = v;
                    int count = tables.Count, entry = 1 << (int)Math.Floor(Math.Log2(count));
                    using var ms = new MemoryStream();
                    var dir = new byte[12 + 16 * count];
                    PutU32(dir, 0, 0x00010000);
                    (dir[4], dir[5], dir[6], dir[7]) = ((byte)(count >> 8), (byte)count, (byte)(entry * 16 >> 8), (byte)(entry * 16));
                    (dir[8], dir[9], dir[10], dir[11]) = (0, (byte)Math.Log2(entry), (byte)((count - entry) * 16 >> 8), (byte)((count - entry) * 16));
                    ms.Write(dir);
                    int i = 0, headOffset = 0;
                    foreach (var (tag, data) in tables)
                    {
                        int r = 12 + 16 * i++;
                        for (int k = 0; k < 4; k++) dir[r + k] = (byte)tag[k];
                        PutU32(dir, r + 4, CheckSum(data));
                        PutU32(dir, r + 8, (uint)ms.Length);
                        PutU32(dir, r + 12, (uint)data.Length);
                        if (tag == "head") headOffset = (int)ms.Length;
                        ms.Write(data);
                        while (ms.Length % 4 != 0) ms.WriteByte(0);
                    }
                    ms.Position = 0;
                    ms.Write(dir);
                    var font = ms.ToArray();
                    PutU32(font, headOffset + 8, 0xB1B0AFBA - CheckSum(font));
                    return font;
                }

                private static uint CheckSum(byte[] b)
                {
                    uint sum = 0;
                    for (int i = 0; i < b.Length; i += 4)
                        sum += (uint)(b[i] << 24 | (i + 1 < b.Length ? b[i + 1] << 16 : 0) | (i + 2 < b.Length ? b[i + 2] << 8 : 0) | (i + 3 < b.Length ? b[i + 3] : 0));
                    return sum;
                }

                /// <summary>書体を GDI で選び、表を 1 つずつ取る。取れない表は入れない。</summary>
                private static Dictionary<string, byte[]>? Tables(string family, bool bold, bool italic, string[] tags)
                {
                    IntPtr dc = CreateCompatibleDC(IntPtr.Zero);
                    if (dc == IntPtr.Zero) return null;
                    // OUT_TT_ONLY_PRECIS (7): TrueType (OpenType を含む) だけから選ぶ。GDI+ も TrueType だけを使う
                    IntPtr hf = CreateFontW(-2048, 0, 0, 0, bold ? 700 : 400, italic ? 1u : 0, 0, 0, 1, 7, 0, 0, 0, family);
                    try
                    {
                        if (hf == IntPtr.Zero) return null;
                        IntPtr old = SelectObject(dc, hf);
                        var result = new Dictionary<string, byte[]>();
                        foreach (var tag in tags)
                        {
                            uint key = (uint)(tag[0] | tag[1] << 8 | tag[2] << 16 | tag[3] << 24);
                            uint n = GetFontData(dc, key, 0, null, 0);
                            if (n == 0 || n == uint.MaxValue) continue;
                            var buf = new byte[n];
                            if (GetFontData(dc, key, 0, buf, n) == n) result[tag] = buf;
                        }
                        SelectObject(dc, old);
                        return result;
                    }
                    finally
                    {
                        if (hf != IntPtr.Zero) DeleteObject(hf);
                        DeleteDC(dc);
                    }
                }

                // TrueType の値は大きい桁が先
                private static int U16(byte[] b, int o) => b[o] << 8 | b[o + 1];
                private static short I16(byte[] b, int o) => (short)(b[o] << 8 | b[o + 1]);
                private static uint U32(byte[] b, int o) => (uint)(b[o] << 24 | b[o + 1] << 16 | b[o + 2] << 8 | b[o + 3]);
                private static int I32(byte[] b, int o) => (int)U32(b, o);
                private static void PutU32(byte[] b, int o, uint v) => (b[o], b[o + 1], b[o + 2], b[o + 3]) = ((byte)(v >> 24), (byte)(v >> 16), (byte)(v >> 8), (byte)v);

                [DllImport("gdi32.dll")] private static extern IntPtr CreateCompatibleDC(IntPtr hdc);
                [DllImport("gdi32.dll")] private static extern bool DeleteDC(IntPtr hdc);
                [DllImport("gdi32.dll")] private static extern IntPtr SelectObject(IntPtr hdc, IntPtr h);
                [DllImport("gdi32.dll")] private static extern bool DeleteObject(IntPtr h);
                [DllImport("gdi32.dll")] private static extern uint GetFontData(IntPtr hdc, uint table, uint offset, byte[]? buffer, uint length);
                [DllImport("gdi32.dll", CharSet = CharSet.Unicode)]
                private static extern IntPtr CreateFontW(int height, int width, int escapement, int orientation, int weight, uint italic, uint underline, uint strikeOut,
                    uint charSet, uint outPrecision, uint clipPrecision, uint quality, uint pitchAndFamily, string faceName);
            }
        }
    }
}
