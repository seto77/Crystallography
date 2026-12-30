// 261219Cl 追加 (新規ファイル)
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Drawing.Imaging;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;

namespace Crystallography
{
    /// <summary>
    /// 261219Cl 追加: GDI+ が記録した EMF+ (EmfPlusDual・EmfPlusOnly) を SVG (と PDF) に変換する。
    /// <para>ReciPro などのベクター出力は、描画処理を EMF+ に記録する一つの経路 (<see cref="ClipboardMetafileHelper"/>) を通る。
    /// その記録を読み替えるので、描画コードに手を入れずに SVG を出せる。読むのは EMF+ のレコードだけで、GDI の代替レコードは読まない。</para>
    /// <para>SVG の座標は記録したときの参照デバイスの画素で、幅と高さは EMF+ ヘッダーの LogicalDpi から mm で書く
    /// (12 pt の文字は 12 pt の大きさになる)。変換しなかったレコードや近似したものは、SVG の冒頭のコメントに種類と数を残す。</para>
    /// <para>レコードの形は [MS-EMFPLUS] による。GDI+ が実際に書く形 (ペンの任意項目の順、パスの Winding が 0x2000、
    /// 64 KB を超える画像の分割、PixelOffsetMode が Half のとき元の矩形が 0.5 画素ずれること、書式なしの文字の左右の余白 1/6 em など) は、
    /// 記録を読んで確かめた。</para>
    /// <para>261219Cl 追記: 読む部分 (Converter) と書く部分 (Writer) を分けた。SVG (<see cref="SvgWriter"/>) と PDF (PdfWriter) は、
    /// 同じ読み取りの結果を書くので、どちらも同じ図になる。</para>
    /// </summary>
    //public static class EmfPlusSvgConverter // 261219Cl 変更前
    public static partial class EmfPlusSvgConverter // 261219Cl 変更: PDF の書き手を別のファイルに置く
    {
        /// <summary>EMF のバイト列 (EMF+ を含むもの) を SVG の文字列に変換する。</summary>
        //public static string ToSvg(byte[] emf) => new Converter(emf).Run(); // 261219Cl 変更前
        public static string ToSvg(byte[] emf) // 261219Cl 変更: 読む部分と書く部分を分けた
        {
            var writer = new SvgWriter();
            new Converter(emf, writer).Run();
            return writer.Result;
        }

        /// <summary>261219Cl 追加: EMF のバイト列 (EMF+ を含むもの) を 1 頁の PDF に変換する。読み方は SVG と同じで、書く部分だけが違う。</summary>
        public static byte[] ToPdf(byte[] emf)
        {
            var writer = new PdfWriter();
            new Converter(emf, writer).Run();
            return writer.Result;
        }

        private sealed record BrushData(uint Color);
        private sealed record PenData(float Width, int Unit, int Cap, int Join, float MiterLimit, int Style, int DashCap, float DashOffset, float[]? Dash, BrushData Brush);
        private sealed record PathData(PointF[] Points, byte[] Types, bool Winding);
        private sealed record RegionNode(uint Type, RectangleF Rect, PathData? Path, RegionNode? Left, RegionNode? Right);
        private sealed record ImageData(byte[] Bytes, string Mime, int Width, int Height);
        private sealed record FontData(float EmSize, int Unit, int Style, string Family, float Ascent, float LineSpacing);
        private sealed record FormatData(int Flags, int Align, int LineAlign, float Lead, float Trail);

        // 261219Cl 追加: Converter が Writer へ渡す図形と様式。座標は記録の単位 (world) のままで、world → 画素の変換は Writer の群が掛ける
        private abstract record Shape;
        private sealed record RectShape(RectangleF R) : Shape;
        private sealed record EllipseShape(RectangleF R) : Shape;
        private sealed record PolyShape(PointF[] Points, bool Closed) : Shape;
        /// <summary>円弧・扇形。角度は GDI+ と同じく、x 軸から時計回りに測った楕円上の点への向き (媒介変数の角度ではない)。</summary>
        private sealed record ArcShape(RectangleF R, float Start, float Sweep, bool Pie) : Shape;
        private sealed record PathShape(PathData Path) : Shape;
        private abstract record Style;
        private sealed record FillStyle(uint Color, bool EvenOdd = false) : Style;
        /// <summary>線の様式。太さ・破線・破線のずれは world の単位 (ペンの太さを掛けた後)。Cap は GDI+ の LineCap (破線なら DashCap)、Join は LineJoin。</summary>
        private sealed record StrokeStyle(uint Color, float Width, float[]? Dash, float DashOffset, int Cap, int Join, float MiterLimit) : Style;
        /// <summary>図の枠 (参照デバイスの画素) と、その解像度。</summary>
        private sealed record Frame(int Left, int Top, int Width, int Height, float DpiX, float DpiY);

        /// <summary>切り抜きの図形。Parts の和集合で切り抜く。座標は参照デバイスの画素。</summary>
        //private sealed class ClipShape(List<(string D, bool EvenOdd)> parts) // 261219Cl 変更前 (4 行)
        //{
        //    public readonly List<(string D, bool EvenOdd)> Parts = parts;
        //    public int Id = -1;
        //}
        private sealed class ClipShape(List<(PathData Path, Matrix3x2 M, bool EvenOdd)> parts) // 261219Cl 変更: SVG の文字列でなくパスと変換を持つ (番号は SvgWriter が振る)
        {
            /// <summary>各部分のパスを M で参照デバイスの画素に写したものの和集合。</summary>
            public readonly List<(PathData Path, Matrix3x2 M, bool EvenOdd)> Parts = parts;
        }

        private readonly record struct State(Matrix3x2 World, Matrix3x2 Container, int PageUnit, float PageScale, List<ClipShape> Clip, int Interpolation, int PixelOffset);

        /// <summary>
        /// 261219Cl 追加: 書く側。切り抜きと座標変換の群の入れ子は Converter が決め、Writer は群を開く・閉じると、要素を書くだけを受け持つ。
        /// 切り抜きの群はいつも座標変換の群の外側に開く (座標変換の群の中で切り抜きの群は開かない)。
        /// </summary>
        private abstract class Writer
        {
            /// <summary>変換しなかったもの・近似したものの種類と数。</summary>
            public readonly SortedDictionary<string, int> Notes = new(StringComparer.Ordinal);
            public void Note(string what) => Notes[what] = Notes.GetValueOrDefault(what) + 1;
            public abstract void BeginClip(ClipShape c);
            /// <summary>world → 参照デバイスの画素の変換の群を開く。</summary>
            public abstract void BeginTransform(Matrix3x2 m);
            public abstract void EndGroup();
            public abstract void Shape(Shape s, Style style);
            /// <summary>画像の元の矩形 (幅 srcW・高さ srcH) を平行四辺形 ul・ur・ll に写して描く。</summary>
            public abstract void Image(ImageData img, PointF ul, PointF ur, PointF ll, float srcW, float srcH, bool pixelated);
            /// <summary>1 行の文字。x は揃えの基準 (anchor が 0 なら左端・1 なら中央・2 なら右端)、y は基線。em は文字の大きさ (world の単位)。</summary>
            public abstract void Text(string line, float x, float y, FontData f, float em, int anchor, uint color);
            public abstract void Finish(Frame frame);
        }

        //private sealed class Converter(byte[] d) // 261219Cl 変更前
        private sealed class Converter(byte[] d, Writer output) // 261219Cl 変更: 書く部分を Writer に分けた
        {
            //private static readonly CultureInfo Inv = CultureInfo.InvariantCulture; // 261219Cl 移動: 外側のクラスへ (SvgWriter・PdfWriter も使う)
            /// <summary>書式を渡さない DrawString の既定 (StringFormat.GenericDefault と同じ左右の余白 1/6 em)。</summary>
            private static readonly FormatData DefaultFormat = new(0, 0, 0, 1 / 6f, 1 / 6f);

            //private readonly StringBuilder body = new(); // 261219Cl 移動: SvgWriter へ
            private readonly Dictionary<int, object?> objects = [];
            private readonly Dictionary<int, MemoryStream> pending = [];
            //private readonly SortedDictionary<string, int> notes = new(StringComparer.Ordinal); // 261219Cl 移動: Writer.Notes へ
            private readonly List<(uint Index, State Saved)> stack = [];

            private int left, top, width = 1, height = 1;
            private float dpiX = 96, dpiY = 96;
            private bool video = true;
            private Matrix3x2 world = Matrix3x2.Identity, container = Matrix3x2.Identity;
            private int pageUnit = 1; // メタファイルの Graphics の既定は Display
            private float pageScale = 1;
            private int interpolation, pixelOffset;
            private List<ClipShape> clip = [];

            private List<ClipShape> openClip = [];
            private Matrix3x2? openTransform;
            //private int nextClipId; // 261219Cl 移動: SvgWriter へ

            //public string Run() // 261219Cl 変更前
            public void Run() // 261219Cl 変更: 結果は Writer が持つ
            {
                bool header = false;
                for (int off = 0; off + 8 <= d.Length;)
                {
                    uint type = U32(d, off);
                    int size = I32(d, off + 4);
                    if (size < 8 || off + size > d.Length) break;
                    if (type == 1 && size >= 24) // EMR_HEADER。rclBounds は画素で、右下の画素を含む
                    {
                        header = true;
                        left = I32(d, off + 8);
                        top = I32(d, off + 12);
                        width = Math.Max(1, I32(d, off + 16) - left + 1);
                        height = Math.Max(1, I32(d, off + 20) - top + 1);
                    }
                    else if (type == 70 && size >= 16 && U32(d, off + 12) == 0x2B464D45) // EMR_COMMENT のうち "EMF+"
                    {
                        int end = Math.Min(off + 12 + I32(d, off + 8), off + size);
                        for (int p = off + 16; p + 12 <= end;)
                        {
                            int sz = I32(d, p + 4);
                            if (sz < 12 || p + sz > end) break;
                            Record(U16(d, p), U16(d, p + 2), p + 12, Math.Min(I32(d, p + 8), sz - 12));
                            p += sz;
                        }
                    }
                    else if (type == 14) break; // EMR_EOF
                    off += size;
                }
                if (!header) throw new InvalidDataException("The data is not an enhanced metafile (EMF).");
                //return Build(); // 261219Cl 変更前 (Build の本体は SvgWriter.Finish へ移動)
                CloseGroups(0);
                output.Finish(new(left, top, width, height, dpiX, dpiY));
            }

            //private void Note(string what) => notes[what] = notes.GetValueOrDefault(what) + 1; // 261219Cl 変更前
            private void Note(string what) => output.Note(what); // 261219Cl 変更: 注記は Writer が持つ (PDF の書き手も注記を足す)

            #region レコード
            private void Record(int type, int flags, int o, int size)
            {
                switch (type)
                {
                    case 0x4001: // Header
                        video = (U32(d, o + 4) & 1) != 0;
                        dpiX = U32(d, o + 8);
                        dpiY = U32(d, o + 12);
                        break;
                    case 0x4004: Note("GetDC (GDI drawing)"); break;
                    case 0x4008: ReadObject(flags, o, size); break;
                    case 0x4009: // Clear (切り抜きの内側だけ塗る)
                        //Emit($"<rect x=\"{left}\" y=\"{top}\" width=\"{width}\" height=\"{height}\"{Paint("fill", U32(d, o))}/>", Matrix3x2.Identity); // 261219Cl 変更前
                        Emit(new RectShape(new(left, top, width, height)), new FillStyle(U32(d, o)), Matrix3x2.Identity); // 261219Cl 変更: 図形と様式を Writer へ渡す (以下同じ)
                        break;
                    case 0x400A: // FillRects
                        if (BrushAt(flags, o) is { } fillRects)
                            //foreach (var r in Rects(o + 8, I32(d, o + 4), flags)) Emit(RectElement(r, Fill(fillRects)), Device); // 261219Cl 変更前
                            foreach (var r in Rects(o + 8, I32(d, o + 4), flags)) Emit(AsRect(r), Fill(fillRects), Device);
                        break;
                    case 0x400B: // DrawRects
                        if (Get<PenData>(flags & 0xFF) is { } drawRects)
                            //foreach (var r in Rects(o + 4, I32(d, o), flags)) Emit(RectElement(r, Stroke(drawRects)), Device); // 261219Cl 変更前
                            foreach (var r in Rects(o + 4, I32(d, o), flags)) Emit(AsRect(r), Stroke(drawRects), Device);
                        break;
                    case 0x400C: // FillPolygon (GDI+ の既定の Alternate で記録される)
                        if (BrushAt(flags, o) is { } fillPolygon)
                        {
                            int q = o + 8;
                            //Emit($"<polygon points=\"{Pts(ReadPoints(d, ref q, I32(d, o + 4), flags))}\"{Fill(fillPolygon, true)}/>", Device); // 261219Cl 変更前
                            Emit(new PolyShape(ReadPoints(d, ref q, I32(d, o + 4), flags), true), Fill(fillPolygon, true), Device);
                        }
                        break;
                    case 0x400D: // DrawLines (0x2000 は閉じる)
                        if (Get<PenData>(flags & 0xFF) is { } drawLines)
                        {
                            int q = o + 4;
                            var pts = ReadPoints(d, ref q, I32(d, o), flags);
                            //Emit(pts.Length == 2 && (flags & 0x2000) == 0 // 261219Cl 変更前 (3 行。line・polyline・polygon の選び分けは SvgWriter へ)
                            //    ? $"<line x1=\"{N(pts[0].X)}\" y1=\"{N(pts[0].Y)}\" x2=\"{N(pts[1].X)}\" y2=\"{N(pts[1].Y)}\"{Stroke(drawLines)}/>"
                            //    : $"<{((flags & 0x2000) != 0 ? "polygon" : "polyline")} points=\"{Pts(pts)}\"{Stroke(drawLines)}/>", Device);
                            Emit(new PolyShape(pts, (flags & 0x2000) != 0), Stroke(drawLines), Device);
                        }
                        break;
                    case 0x400E: // FillEllipse
                        //if (BrushAt(flags, o) is { } fillEllipse) Emit(EllipseElement(RectAt(o + 4, flags), Fill(fillEllipse)), Device); // 261219Cl 変更前
                        if (BrushAt(flags, o) is { } fillEllipse) Emit(AsEllipse(RectAt(o + 4, flags)), Fill(fillEllipse), Device);
                        break;
                    case 0x400F: // DrawEllipse
                        //if (Get<PenData>(flags & 0xFF) is { } drawEllipse) Emit(EllipseElement(RectAt(o, flags), Stroke(drawEllipse)), Device); // 261219Cl 変更前
                        if (Get<PenData>(flags & 0xFF) is { } drawEllipse) Emit(AsEllipse(RectAt(o, flags)), Stroke(drawEllipse), Device);
                        break;
                    case 0x4010: // FillPie
                        //if (BrushAt(flags, o) is { } fillPie) Emit(PathElement(ArcD(RectAt(o + 12, flags), F32(d, o + 4), F32(d, o + 8), true), Fill(fillPie)), Device); // 261219Cl 変更前
                        if (BrushAt(flags, o) is { } fillPie) Emit(AsArc(RectAt(o + 12, flags), F32(d, o + 4), F32(d, o + 8), true), Fill(fillPie), Device);
                        break;
                    case 0x4011: // DrawPie
                    case 0x4012: // DrawArc
                        //if (Get<PenData>(flags & 0xFF) is { } arcPen) Emit(PathElement(ArcD(RectAt(o + 8, flags), F32(d, o), F32(d, o + 4), type == 0x4011), Stroke(arcPen)), Device); // 261219Cl 変更前
                        if (Get<PenData>(flags & 0xFF) is { } arcPen) Emit(AsArc(RectAt(o + 8, flags), F32(d, o), F32(d, o + 4), type == 0x4011), Stroke(arcPen), Device);
                        break;
                    case 0x4013: // FillRegion
                        if (BrushAt(flags, o) is { } fillRegion && Get<RegionNode>(flags & 0xFF) is { } region)
                        {
                            var shape = RegionShape(region, Matrix3x2.Identity, out bool ok);
                            if (!ok || shape == null) Note("FillRegion (complex or infinite region)");
                            //else foreach (var (pd, eo) in shape.Parts) Emit(PathElement(pd, Fill(fillRegion, eo)), Device); // 261219Cl 変更前
                            else foreach (var (path, _, eo) in shape.Parts) Emit(AsPath(path), Fill(fillRegion, eo), Device); // 部分の変換は単位行列
                        }
                        break;
                    case 0x4014: // FillPath
                        if (BrushAt(flags, o) is { } fillPath && Get<PathData>(flags & 0xFF) is { } path1)
                            //Emit(PathElement(PathD(path1, Matrix3x2.Identity), Fill(fillPath, !path1.Winding)), Device); // 261219Cl 変更前
                            Emit(AsPath(path1), Fill(fillPath, !path1.Winding), Device);
                        break;
                    case 0x4015: // DrawPath
                        if (Get<PenData>((int)U32(d, o)) is { } drawPath && Get<PathData>(flags & 0xFF) is { } path2)
                            //Emit(PathElement(PathD(path2, Matrix3x2.Identity), Stroke(drawPath)), Device); // 261219Cl 変更前
                            Emit(AsPath(path2), Stroke(drawPath), Device);
                        break;
                    case 0x4019: // DrawBeziers
                        if (Get<PenData>(flags & 0xFF) is { } drawBeziers)
                        {
                            int q = o + 4;
                            var pts = ReadPoints(d, ref q, I32(d, o), flags);
                            var types = Enumerable.Range(0, pts.Length).Select(i => (byte)(i == 0 ? 0 : 3)).ToArray();
                            //Emit(PathElement(PathD(new PathData(pts, types, true), Matrix3x2.Identity), Stroke(drawBeziers)), Device); // 261219Cl 変更前
                            Emit(AsPath(new PathData(pts, types, true)), Stroke(drawBeziers), Device);
                        }
                        break;
                    case 0x401A: // DrawImage
                        {
                            var r = RectAt(o + 24, flags);
                            DrawImage(flags, o, new(r.X, r.Y), new(r.Right, r.Y), new(r.X, r.Bottom));
                        }
                        break;
                    case 0x401B: // DrawImagePoints (左上・右上・左下)
                        {
                            int q = o + 28;
                            var p = ReadPoints(d, ref q, 3, flags);
                            DrawImage(flags, o, p[0], p[1], p[2]);
                        }
                        break;
                    case 0x401C: DrawString(flags, o); break;
                    case 0x4021: interpolation = flags & 0xFF; break;
                    case 0x4022: pixelOffset = flags & 0xFF; break;
                    case 0x4025: stack.Add((U32(d, o), Current)); break; // Save
                    case 0x4026: // Restore
                    case 0x4029: // EndContainer
                        Pop(U32(d, o));
                        break;
                    case 0x4027: // BeginContainer (元の矩形を先の矩形へ写す。単位は画素とみなす)
                        {
                            stack.Add((U32(d, o + 32), Current));
                            RectangleF dst = RectF(d, o), src = RectF(d, o + 16);
                            if ((flags & 0xFF) is not (1 or 2)) Note("BeginContainer (unit)");
                            var map = Matrix3x2.CreateTranslation(-src.X, -src.Y) * Matrix3x2.CreateScale(dst.Width / src.Width, dst.Height / src.Height) * Matrix3x2.CreateTranslation(dst.X, dst.Y);
                            container = map * world * container;
                            world = Matrix3x2.Identity;
                        }
                        break;
                    case 0x4028: // BeginContainerNoParams
                        stack.Add((U32(d, o), Current));
                        container = world * container;
                        world = Matrix3x2.Identity;
                        break;
                    case 0x402A: world = Mat(o); break; // SetWorldTransform
                    case 0x402B: world = Matrix3x2.Identity; break; // ResetWorldTransform
                    case 0x402C: Apply(flags, Mat(o)); break; // MultiplyWorldTransform
                    case 0x402D: Apply(flags, Matrix3x2.CreateTranslation(F32(d, o), F32(d, o + 4))); break;
                    case 0x402E: Apply(flags, Matrix3x2.CreateScale(F32(d, o), F32(d, o + 4))); break;
                    case 0x402F: Apply(flags, Matrix3x2.CreateRotation(F32(d, o) * MathF.PI / 180)); break;
                    case 0x4030: // SetPageTransform
                        pageUnit = flags & 0xFF;
                        pageScale = F32(d, o);
                        break;
                    case 0x4031: clip = []; break; // ResetClip
                    case 0x4032: // SetClipRect (結合の方法は flags の 8〜11 ビット)
                        //SetClip((flags >> 8) & 0xF, new ClipShape([(RectD(RectF(d, o), Device), false)])); // 261219Cl 変更前
                        SetClip((flags >> 8) & 0xF, new ClipShape([(RectPath(RectF(d, o)), Device, false)])); // 261219Cl 変更: パスと変換で持つ
                        break;
                    case 0x4033: // SetClipPath
                        //if (Get<PathData>(flags & 0xFF) is { } clipPath) SetClip((flags >> 8) & 0xF, new ClipShape([(PathD(clipPath, Device), !clipPath.Winding)])); // 261219Cl 変更前
                        if (Get<PathData>(flags & 0xFF) is { } clipPath) SetClip((flags >> 8) & 0xF, new ClipShape([(clipPath, Device, !clipPath.Winding)]));
                        break;
                    case 0x4034: // SetClipRegion
                        if (Get<RegionNode>(flags & 0xFF) is { } clipRegion) SetClipRegion((flags >> 8) & 0xF, clipRegion);
                        break;
                    case 0x4002 or 0x4003 or (>= 0x401D and <= 0x4024) or 0x4039 or 0x403A: break; // 終わり・注釈・描画の品質の指定
                    default: Note(((EmfPlusRecordType)type).ToString()); break;
                }
            }

            private State Current => new(world, container, pageUnit, pageScale, clip, interpolation, pixelOffset);

            private void Pop(uint index)
            {
                int i = stack.FindLastIndex(s => s.Index == index);
                if (i < 0) return;
                (world, container, pageUnit, pageScale, clip, interpolation, pixelOffset) = stack[i].Saved;
                stack.RemoveRange(i, stack.Count - i);
            }

            /// <summary>フラグの 0x2000 が立っていれば後から掛ける (MatrixOrder.Append)。</summary>
            private void Apply(int flags, Matrix3x2 m) => world = (flags & 0x2000) != 0 ? world * m : m * world;

            /// <summary>world → page → 参照デバイスの画素。</summary>
            private Matrix3x2 Device
            {
                get
                {
                    float sx = UnitToPixels(pageUnit, dpiX) * pageScale, sy = UnitToPixels(pageUnit, dpiY) * pageScale;
                    return world * container * Matrix3x2.CreateScale(sx, sy);
                }
            }

            /// <summary>GraphicsUnit の 1 単位が参照デバイスの何画素か。</summary>
            private float UnitToPixels(int unit, float dpi) => unit switch
            {
                1 => video ? 1 : dpi / 100, // Display
                3 => dpi / 72, // Point
                4 => dpi, // Inch
                5 => dpi / 300, // Document
                6 => dpi / 25.4f, // Millimeter
                _ => 1, // Pixel (World はここに来ない)
            };
            #endregion

            #region 切り抜き
            private void SetClip(int mode, ClipShape? shape) // shape が null なら制限なし (無限)
            {
                switch (mode)
                {
                    case 0: clip = shape == null ? [] : [shape]; break; // Replace
                    case 1: if (shape != null) clip = [.. clip, shape]; break; // Intersect
                    case 2 when shape == null: clip = []; break; // Union (無限と)
                    case 2 when clip.Count == 0: break; // 無限との Union は無限のまま
                    case 2 when clip.Count == 1: clip = [new ClipShape([.. clip[0].Parts, .. shape!.Parts])]; break;
                    default: Note($"SetClip (combine mode {mode})"); break;
                }
            }

            private void SetClipRegion(int mode, RegionNode n)
            {
                if (n.Type == 1 && mode <= 1) // 二つの領域の共通部分
                {
                    SetClipRegion(mode, n.Left!);
                    SetClipRegion(1, n.Right!);
                    return;
                }
                var shape = RegionShape(n, Device, out bool ok);
                if (ok) SetClip(mode, shape);
                else Note("SetClipRegion (complex region)");
            }

            /// <summary>領域を切り抜きの図形にする。無限なら null。矩形・パス・空・無限と、それらの和集合だけを扱う。</summary>
            private static ClipShape? RegionShape(RegionNode n, Matrix3x2 m, out bool ok)
            {
                ok = true;
                switch (n.Type)
                {
                    //case 0x10000000: return new([(RectD(n.Rect, m), false)]); // 261219Cl 変更前 (2 行)
                    //case 0x10000001: return new([(PathD(n.Path!, m), !n.Path!.Winding)]);
                    case 0x10000000: return new([(RectPath(n.Rect), m, false)]); // 261219Cl 変更: パスと変換で持つ
                    case 0x10000001: return new([(n.Path!, m, !n.Path!.Winding)]);
                    case 0x10000002: return new([]);
                    case 0x10000003: return null;
                    case 2:
                        var a = RegionShape(n.Left!, m, out bool okA);
                        var b = RegionShape(n.Right!, m, out bool okB);
                        ok = okA && okB;
                        return a == null || b == null ? null : new([.. a.Parts, .. b.Parts]);
                    default:
                        ok = false;
                        return null;
                }
            }
            #endregion

            #region 出力
            ///// <summary>要素を、いまの切り抜きと座標変換のグループの中に書く。グループは変わったときだけ開き直す。</summary>
            //private void Emit(string? element, Matrix3x2 m) // 261219Cl 変更前 (群の入れ子は Enter へ、群と要素の書き方は Writer へ移動)
            /// <summary>261219Cl 変更: 図形を、いまの切り抜きと座標変換の群の中に書く。図形が null (大きさ 0 など) なら何もしない (群も開かない)。</summary>
            private void Emit(Shape? shape, Style style, Matrix3x2 m)
            {
                if (shape == null) return;
                Enter(m);
                output.Shape(shape, style);
            }

            /// <summary>261219Cl 追加 (旧 Emit の前半): いまの切り抜きと座標変換 m の群に入る。群は変わったときだけ開き直す。</summary>
            private void Enter(Matrix3x2 m)
            {
                if (!ReferenceEquals(openClip, clip))
                {
                    int common = 0;
                    while (common < openClip.Count && common < clip.Count && ReferenceEquals(openClip[common], clip[common])) common++;
                    CloseGroups(common);
                    foreach (var c in clip.Skip(common)) output.BeginClip(c);
                    openClip = clip;
                }
                Matrix3x2? want = m.IsIdentity ? null : m;
                if (want != openTransform)
                {
                    if (openTransform != null) output.EndGroup();
                    if (want is { } t) output.BeginTransform(t);
                    openTransform = want;
                }
            }

            private void CloseGroups(int keepClip)
            {
                //if (openTransform != null) body.Append("</g>\n"); // 261219Cl 変更前
                if (openTransform != null) output.EndGroup(); // 261219Cl 変更: 群の閉じ方は Writer が書く
                openTransform = null;
                //for (int i = openClip.Count; i > keepClip; i--) body.Append("</g>\n"); // 261219Cl 変更前
                for (int i = openClip.Count; i > keepClip; i--) output.EndGroup();
                openClip = [.. openClip.Take(keepClip)];
            }

            // 261219Cl 変更: 要素の文字列 (RectElement・EllipseElement・PathElement) の代わりに図形を作る。大きさ 0 などで描くものが無ければ null
            private static Shape? AsRect(RectangleF r) => r.Width > 0 && r.Height > 0 ? new RectShape(r) : null;
            private static Shape? AsEllipse(RectangleF r) => r.Width == 0 || r.Height == 0 ? null : new EllipseShape(r);
            private static Shape? AsArc(RectangleF r, float start, float sweep, bool pie) => r.Width == 0 || r.Height == 0 || sweep == 0 ? null : new ArcShape(r, start, sweep, pie);
            private static Shape? AsPath(PathData path) => path.Points.Length == 0 ? null : new PathShape(path);

            //private static string Fill(BrushData b, bool evenOdd = false) => Paint("fill", b.Color) + (evenOdd ? " fill-rule=\"evenodd\"" : ""); // 261219Cl 変更前
            private static FillStyle Fill(BrushData b, bool evenOdd = false) => new(b.Color, evenOdd); // 261219Cl 変更: 様式の記録を返す (属性の文字列は SvgWriter へ)

            //private string Stroke(PenData p) // 261219Cl 変更前
            private StrokeStyle Stroke(PenData p) // 261219Cl 変更: 様式の記録を返す (属性の文字列は SvgWriter.StrokeAttrs へ移動)
            {
                var m = Device;
                float scale = MathF.Sqrt(MathF.Abs(m.GetDeterminant())); // world の 1 単位がおよそ何画素か
                if (!(scale > 0)) scale = 1;
                float w = p.Unit == 0 ? p.Width : p.Width * UnitToPixels(p.Unit, dpiY) / scale;
                //if (w <= 0) w = 1 / scale; // 太さ 0 のペンは GDI+ では 1 デバイス画素 // 261219Cl 変更前
                if (!(w * scale >= 1)) w = 1 / scale; // 261219Cl 変更: GDI+ は 1 デバイス画素より細いペン (太さ 0 を含む) を 1 画素の太さで描く。
                                                      //  EBSD の菊池線は 0.01 画素ほどのペンで描かれていて、太さが 0 に丸められて SVG では見えなかった
                var dash = p.Dash ?? p.Style switch { 1 => [3f, 1], 2 => [1f, 1], 3 => [3f, 1, 1, 1], 4 => [3f, 1, 1, 1, 1, 1], _ => null }; // 単位はペンの太さ
                return dash == null
                    ? new(p.Brush.Color, w, null, 0, p.Cap, p.Join, p.MiterLimit)
                    : new(p.Brush.Color, w, [.. dash.Select(v => v * w)], p.DashOffset * w, p.DashCap, p.Join, p.MiterLimit);
            }

            private void DrawImage(int flags, int o, PointF ul, PointF ur, PointF ll)
            {
                if (Get<ImageData>(flags & 0xFF) is not { } img) { Note("DrawImage (image not converted)"); return; }
                if (I32(d, o + 4) != 2) Note("DrawImage (source unit other than pixel)");
                var s = RectF(d, o + 8);
                float shift = pixelOffset is 2 or 4 ? 0.5f : 0; // HighQuality・Half では、GDI+ は元の矩形を 0.5 画素ずらして記録する
                var crop = Rectangle.Round(new RectangleF(s.X + shift, s.Y + shift, s.Width, s.Height));
                crop.Intersect(new Rectangle(0, 0, img.Width, img.Height));
                if (crop.Width <= 0 || crop.Height <= 0 || s.Width == 0 || s.Height == 0) return;
                //var (bytes, mime) = (img.Bytes, img.Mime); // 261219Cl 変更前
                var used = img; // 261219Cl 変更: 切り出した画像も ImageData のまま Writer へ渡す
                if (crop != new Rectangle(0, 0, img.Width, img.Height)) // 一部だけ使うときは切り出す
                {
                    using var full = new Bitmap(new MemoryStream(img.Bytes));
                    using var part = full.Clone(crop, PixelFormat.Format32bppArgb);
                    //(bytes, mime, _, _) = Png(part); // 261219Cl 変更前
                    used = Png(part);
                }
                // 261219Cl 移動: 元の矩形を平行四辺形へ写す要素の書き方は SvgWriter.Image へ
                // 最近傍の補間で描いた画像 (拡大した回折像など) は、表示する側でもぼかさない
                Enter(Device);
                output.Image(used, ul, ur, ll, s.Width, s.Height, interpolation == 5);
            }

            private void DrawString(int flags, int o)
            {
                if (Get<FontData>(flags & 0xFF) is not { } f || BrushAt(flags, o) is not { } brush) return;
                uint formatId = U32(d, o + 4);
                var fmt = formatId == 0xFFFFFFFF ? DefaultFormat : Get<FormatData>((int)formatId) ?? DefaultFormat;
                if ((fmt.Flags & 0x2) != 0) Note("DrawString (vertical)");
                var r = RectF(d, o + 12);
                var lines = Encoding.Unicode.GetString(d, o + 28, I32(d, o + 8) * 2).Replace("\r\n", "\n").Split('\n', '\r');
                // 文字の大きさ (world の単位)。World 以外の単位はページ変換までで換算し、world の変換は外側のグループが掛ける
                float em = f.Unit == 0 ? f.EmSize : f.EmSize * UnitToPixels(f.Unit, dpiY) / (UnitToPixels(pageUnit, dpiY) * pageScale);
                float step = em * f.LineSpacing, block = step * lines.Length;
                // 縦の揃え。点で指定したとき (高さ 0) は、その点の下・中央・上にそろう
                float baseline = fmt.LineAlign switch { 1 => r.Y + (r.Height - block) / 2, 2 => r.Y + r.Height - block, _ => r.Y } + em * f.Ascent;
                //var (anchor, x) = fmt.Align switch // 261219Cl 変更前 (5 行)
                //{
                //    1 => ("middle", r.X + r.Width / 2),
                //    2 => ("end", r.X + r.Width - fmt.Trail * em),
                //    _ => ("start", r.X + fmt.Lead * em),
                //};
                var (anchor, x) = fmt.Align switch // 261219Cl 変更: 揃えは番号で Writer へ (0 左・1 中央・2 右)
                {
                    1 => (1, r.X + r.Width / 2),
                    2 => (2, r.X + r.Width - fmt.Trail * em),
                    _ => (0, r.X + fmt.Lead * em),
                };
                // 261219Cl 移動: 文字の属性の書き方は SvgWriter.Text へ
                var m = Device;
                for (int i = 0; i < lines.Length; i++)
                    if (lines[i].Length > 0)
                    {
                        //Emit($"<text x=\"{N(x)}\" y=\"{N(baseline + i * step)}\"{attrs} xml:space=\"preserve\">{Esc(lines[i])}</text>", m); // 261219Cl 変更前
                        Enter(m);
                        output.Text(lines[i], x, baseline + i * step, f, em, anchor, brush.Color);
                    }
            }
            #endregion

            #region オブジェクト
            private T? Get<T>(int id) where T : class => objects.GetValueOrDefault(id) as T;

            /// <summary>フラグの 0x8000 が立っていれば ARGB の色、なければブラシのオブジェクトの番号。</summary>
            private BrushData? BrushAt(int flags, int o) => (flags & 0x8000) != 0 ? new BrushData(U32(d, o)) : Get<BrushData>((int)U32(d, o));

            private void ReadObject(int flags, int o, int size)
            {
                int id = flags & 0xFF, kind = (flags >> 8) & 0x7F;
                byte[] b = d;
                int p = o, len = size;
                if ((flags & 0x8000) != 0) // 続きがある (大きな画像など)。各断片の先頭 4 バイトは全体の大きさ
                {
                    if (!pending.TryGetValue(id, out var ms)) pending[id] = ms = new MemoryStream();
                    ms.Write(d, o + 4, size - 4);
                    if (ms.Length < I32(d, o)) return;
                    pending.Remove(id);
                    (b, p, len) = (ms.ToArray(), 0, (int)ms.Length);
                }
                try
                {
                    objects[id] = kind switch
                    {
                        1 => ReadBrush(b, p),
                        2 => ReadPen(b, p),
                        3 => ReadPath(b, p),
                        4 => ReadRegion(b, p),
                        5 => ReadImage(b, p, len),
                        6 => ReadFont(b, p),
                        7 => ReadFormat(b, p),
                        _ => null, // ImageAttributes・CustomLineCap
                    };
                }
                catch (Exception e) when (e is ArgumentException or ExternalException or IndexOutOfRangeException or OutOfMemoryException)
                {
                    objects[id] = null;
                    Note($"Object (type {kind}, unreadable)");
                }
            }

            private BrushData ReadBrush(byte[] b, int p)
            {
                switch (I32(b, p + 4))
                {
                    case 0: return new(U32(b, p + 8)); // 単色
                    case 1: Note("Brush (hatch, as a tint)"); return new(Mix(U32(b, p + 12), U32(b, p + 16), 0.3f)); // 模様・前景・背景
                    case 3: Note("Brush (path gradient, as the centre colour)"); return new(U32(b, p + 16));
                    case 4: Note("Brush (linear gradient, as the mean colour)"); return new(Mix(U32(b, p + 32), U32(b, p + 36), 0.5f));
                    default: Note("Brush (texture, as grey)"); return new(0xFF808080);
                }
            }

            private static uint Mix(uint fore, uint back, float t)
            {
                uint c = 0;
                for (int s = 0; s < 32; s += 8)
                    c |= (uint)Math.Round(((back >> s) & 0xFF) + ((int)((fore >> s) & 0xFF) - (int)((back >> s) & 0xFF)) * t) << s;
                return c;
            }

            private PenData ReadPen(byte[] b, int p)
            {
                int fl = I32(b, p + 8), unit = I32(b, p + 12), q = p + 20, startCap = 0, endCap = 0, join = 0, style = 0, dashCap = 0;
                float width = F32(b, p + 16), miter = float.NaN, dashOffset = 0;
                float[]? dash = null;
                // 任意の項目はフラグのビットの順に並ぶ
                if ((fl & 0x0001) != 0) { q += 24; Note("Pen (transform)"); }
                if ((fl & 0x0002) != 0) { startCap = I32(b, q); q += 4; }
                if ((fl & 0x0004) != 0) { endCap = I32(b, q); q += 4; }
                if ((fl & 0x0008) != 0) { join = I32(b, q); q += 4; }
                if ((fl & 0x0010) != 0) { miter = F32(b, q); q += 4; }
                if ((fl & 0x0020) != 0) { style = I32(b, q); q += 4; }
                if ((fl & 0x0040) != 0) { dashCap = I32(b, q); q += 4; }
                if ((fl & 0x0080) != 0) { dashOffset = F32(b, q); q += 4; }
                if ((fl & 0x0100) != 0)
                {
                    dash = new float[I32(b, q)];
                    for (int i = 0; i < dash.Length; i++) dash[i] = F32(b, q + 4 + 4 * i);
                    q += 4 + 4 * dash.Length;
                }
                if ((fl & 0x0200) != 0) q += 4; // PenAlignment
                if ((fl & 0x0400) != 0) { q += 4 + 4 * I32(b, q); Note("Pen (compound line)"); }
                if ((fl & 0x0800) != 0) { q += 4 + I32(b, q); Note("Pen (custom start cap)"); }
                if ((fl & 0x1000) != 0) { q += 4 + I32(b, q); Note("Pen (custom end cap)"); }
                if (startCap >= 0x10 || endCap >= 0x10) Note("Pen (anchor cap)");
                else if (startCap != endCap) Note("Pen (different start and end caps)");
                return new(width, unit, startCap, join, miter, style, dashCap, dashOffset, dash, ReadBrush(b, q));
            }

            private PathData ReadPath(byte[] b, int p)
            {
                int n = I32(b, p + 4), fl = I32(b, p + 8), q = p + 12;
                var pts = ReadPoints(b, ref q, n, fl);
                var types = new byte[n];
                if ((fl & 0x1000) != 0) // 点の種類が連長圧縮
                {
                    Note("Path (run-length point types)");
                    for (int i = 0; i < n; q += 2)
                    {
                        int run = b[q] & 0x3F;
                        byte t = (b[q] & 0x80) != 0 ? (byte)((b[q + 1] & ~7) | 3) : b[q + 1];
                        for (int k = 0; k < run && i < n; k++) types[i++] = t;
                    }
                }
                else Array.Copy(b, q, types, 0, n);
                return new(pts, types, (fl & 0x2000) != 0);
            }

            private RegionNode ReadRegion(byte[] b, int p)
            {
                int q = p + 8; // Version・ノードの数
                return ReadNode(b, ref q);
            }

            private RegionNode ReadNode(byte[] b, ref int q)
            {
                uint t = U32(b, q);
                q += 4;
                switch (t)
                {
                    case >= 1 and <= 5: // And・Or・Xor・Exclude・Complement
                        var l = ReadNode(b, ref q);
                        var r = ReadNode(b, ref q);
                        return new(t, default, null, l, r);
                    case 0x10000000:
                        var rect = RectF(b, q);
                        q += 16;
                        return new(t, rect, null, null, null);
                    case 0x10000001:
                        int len = I32(b, q);
                        var path = ReadPath(b, q + 4);
                        q += 4 + len;
                        return new(t, default, path, null, null);
                    default: return new(t, default, null, null, null); // 空・無限
                }
            }

            private ImageData? ReadImage(byte[] b, int p, int len)
            {
                if (I32(b, p + 4) != 1) { Note("Image (metafile)"); return null; }
                int w = I32(b, p + 8), h = I32(b, p + 12), stride = I32(b, p + 16), format = I32(b, p + 20), q = p + 28;
                if (I32(b, p + 24) == 1) // 圧縮 (GDI+ は PNG で書く)
                {
                    var bytes = b.AsSpan(q, p + len - q).ToArray();
                    if (bytes.Length > 24 && bytes[0] == 0x89 && bytes[1] == 'P' && bytes[2] == 'N' && bytes[3] == 'G')
                    {
                        int pos = 8; // 末尾の詰め物を落とす (IEND まで)
                        while (pos + 12 <= bytes.Length)
                        {
                            bool end = bytes[pos + 4] == 'I' && bytes[pos + 5] == 'E' && bytes[pos + 6] == 'N' && bytes[pos + 7] == 'D';
                            pos += BE32(bytes, pos) + 12;
                            if (end) break;
                        }
                        return new(bytes[..Math.Min(pos, bytes.Length)], "image/png", BE32(bytes, 16), BE32(bytes, 20));
                    }
                    using var other = new Bitmap(new MemoryStream(bytes));
                    return Png(other);
                }
                if ((format & 0x10000) != 0) { Note("Image (indexed pixels)"); return null; } // PixelFormat.Indexed (パレットが前に付く)
                var handle = GCHandle.Alloc(b, GCHandleType.Pinned);
                try
                {
                    using var raw = new Bitmap(w, h, stride, (PixelFormat)format, handle.AddrOfPinnedObject() + q);
                    return Png(raw);
                }
                finally { handle.Free(); }
            }

            private static ImageData Png(Image img)
            {
                using var ms = new MemoryStream();
                img.Save(ms, ImageFormat.Png);
                return new(ms.ToArray(), "image/png", img.Width, img.Height);
            }

            private static FontData ReadFont(byte[] b, int p)
            {
                float em = F32(b, p + 4);
                int unit = I32(b, p + 8), style = I32(b, p + 12), length = I32(b, p + 20);
                var name = Encoding.Unicode.GetString(b, p + 24, length * 2); // GDI+ は大文字で書く (SEGOE UI)
                float ascent = 0.9f, lineSpacing = 1.15f;
                try
                {
                    using var family = new FontFamily(name);
                    var fs = (FontStyle)(style & 3);
                    if (!family.IsStyleAvailable(fs)) fs = FontStyle.Regular;
                    float emHeight = family.GetEmHeight(fs);
                    ascent = family.GetCellAscent(fs) / emHeight;
                    lineSpacing = family.GetLineSpacing(fs) / emHeight;
                    name = family.Name; // 本来の大文字・小文字に戻す
                }
                catch (ArgumentException) { } // この PC に無いフォント
                return new(em, unit, style, name, ascent, lineSpacing);
            }

            /// <summary>StringFormat。Flags・Language・Alignment・LineAlign・DigitSubstitution・DigitLanguage・FirstTabOffset・HotkeyPrefix・LeadingMargin・TrailingMargin の順。</summary>
            private static FormatData ReadFormat(byte[] b, int p) => new(I32(b, p + 4), I32(b, p + 12), I32(b, p + 16), F32(b, p + 36), F32(b, p + 40));
            #endregion

            #region 幾何
            /// <summary>点の列。flags の 0x0800 は相対座標 (EmfPlusPointR)、0x4000 は 16 ビット整数、どちらもなければ float。</summary>
            private static PointF[] ReadPoints(byte[] b, ref int q, int n, int flags)
            {
                var pts = new PointF[n];
                if ((flags & 0x0800) != 0)
                {
                    float x = 0, y = 0;
                    for (int i = 0; i < n; i++)
                    {
                        x += ReadPointR(b, ref q);
                        y += ReadPointR(b, ref q);
                        pts[i] = new(x, y);
                    }
                }
                else if ((flags & 0x4000) != 0)
                    for (int i = 0; i < n; i++, q += 4) pts[i] = new(I16(b, q), I16(b, q + 2));
                else
                    for (int i = 0; i < n; i++, q += 8) pts[i] = new(F32(b, q), F32(b, q + 4));
                return pts;
            }

            /// <summary>EmfPlusInteger7 (1 バイト) か EmfPlusInteger15 (2 バイト、先頭ビットが 1)。</summary>
            private static int ReadPointR(byte[] b, ref int q)
            {
                int v = b[q];
                if ((v & 0x80) == 0)
                {
                    q += 1;
                    return (v & 0x40) != 0 ? v - 0x80 : v;
                }
                int w = ((v & 0x7F) << 8) | b[q + 1];
                q += 2;
                return (w & 0x4000) != 0 ? w - 0x8000 : w;
            }

            private IEnumerable<RectangleF> Rects(int o, int n, int flags)
            {
                for (int i = 0; i < n; i++) yield return RectAt(o + i * ((flags & 0x4000) != 0 ? 8 : 16), flags);
            }

            private RectangleF RectAt(int o, int flags) => (flags & 0x4000) != 0 ? new(I16(d, o), I16(d, o + 2), I16(d, o + 4), I16(d, o + 6)) : RectF(d, o);

            private static RectangleF RectF(byte[] b, int o) => new(F32(b, o), F32(b, o + 4), F32(b, o + 8), F32(b, o + 12));

            private Matrix3x2 Mat(int o) => new(F32(d, o), F32(d, o + 4), F32(d, o + 8), F32(d, o + 12), F32(d, o + 16), F32(d, o + 20));

            //private static string RectD(RectangleF r, Matrix3x2 m) // 261219Cl 変更前 (2 行。矩形はパスにして PathD で書く。文字列は同じ)
            //    => $"M {P(new(r.X, r.Y), m)} L {P(new(r.Right, r.Y), m)} L {P(new(r.Right, r.Bottom), m)} L {P(new(r.X, r.Bottom), m)} Z";
            /// <summary>261219Cl 追加: 矩形の閉じたパス (左上・右上・右下・左下)。</summary>
            private static PathData RectPath(RectangleF r) => new([new(r.X, r.Y), new(r.Right, r.Y), new(r.Right, r.Bottom), new(r.X, r.Bottom)], [0, 1, 1, 0x81], true);
            #endregion

            // 261219Cl 移動: PathD・ArcD・P・Pts・Esc は SvgWriter へ、N・NW・M は外側のクラスへ (SvgWriter・PdfWriter も使う) (261230Cl 訂正)

            #region 低水準
            private static int I32(byte[] b, int o) => BitConverter.ToInt32(b, o);
            private static uint U32(byte[] b, int o) => BitConverter.ToUInt32(b, o);
            private static int U16(byte[] b, int o) => BitConverter.ToUInt16(b, o);
            private static short I16(byte[] b, int o) => BitConverter.ToInt16(b, o);
            private static float F32(byte[] b, int o) => BitConverter.ToSingle(b, o);
            private static int BE32(byte[] b, int o) => (b[o] << 24) | (b[o + 1] << 16) | (b[o + 2] << 8) | b[o + 3];
            #endregion
        }

        /// <summary>261219Cl 追加 (書き方は Converter から移した): SVG の書き手。座標は参照デバイスの画素で、群は &lt;g&gt; で書く。</summary>
        private sealed class SvgWriter : Writer
        {
            private readonly StringBuilder body = new();
            private readonly Dictionary<ClipShape, int> clipIds = [];
            public string Result { get; private set; } = "";

            public override void BeginClip(ClipShape c)
            {
                if (!clipIds.TryGetValue(c, out int id))
                {
                    clipIds[c] = id = clipIds.Count;
                    body.Append($"<clipPath id=\"clip{id}\" clipPathUnits=\"userSpaceOnUse\">");
                    foreach (var (path, m, eo) in c.Parts)
                        body.Append($"<path d=\"{PathD(path, m)}\"{(eo ? " clip-rule=\"evenodd\"" : "")}/>");
                    body.Append("</clipPath>\n");
                }
                body.Append($"<g clip-path=\"url(#clip{id})\">\n");
            }

            public override void BeginTransform(Matrix3x2 w)
                => body.Append($"<g transform=\"matrix({M(w.M11)} {M(w.M12)} {M(w.M21)} {M(w.M22)} {N(w.M31)} {N(w.M32)})\">\n");

            public override void EndGroup() => body.Append("</g>\n");

            public override void Shape(Shape s, Style style)
            {
                var st = style switch
                {
                    FillStyle f => Paint("fill", f.Color) + (f.EvenOdd ? " fill-rule=\"evenodd\"" : ""),
                    StrokeStyle k => StrokeAttrs(k),
                    _ => "",
                };
                body.Append(s switch
                {
                    RectShape { R: var r } => $"<rect x=\"{N(r.X)}\" y=\"{N(r.Y)}\" width=\"{N(r.Width)}\" height=\"{N(r.Height)}\"{st}/>",
                    EllipseShape { R: var r } => $"<ellipse cx=\"{N(r.X + r.Width / 2)}\" cy=\"{N(r.Y + r.Height / 2)}\" rx=\"{N(Math.Abs(r.Width) / 2)}\" ry=\"{N(Math.Abs(r.Height) / 2)}\"{st}/>",
                    PolyShape { Points: var p, Closed: false } when p.Length == 2 => $"<line x1=\"{N(p[0].X)}\" y1=\"{N(p[0].Y)}\" x2=\"{N(p[1].X)}\" y2=\"{N(p[1].Y)}\"{st}/>",
                    PolyShape p => $"<{(p.Closed ? "polygon" : "polyline")} points=\"{Pts(p.Points)}\"{st}/>",
                    ArcShape a => $"<path d=\"{ArcD(a.R, a.Start, a.Sweep, a.Pie)}\"{st}/>",
                    PathShape p => $"<path d=\"{PathD(p.Path, Matrix3x2.Identity)}\"{st}/>",
                    _ => "",
                }).Append('\n');
            }

            private static string StrokeAttrs(StrokeStyle s)
            {
                var sb = new StringBuilder(" fill=\"none\"");
                sb.Append(Paint("stroke", s.Color)).Append($" stroke-width=\"{NW(s.Width)}\"");
                if (s.Dash != null)
                {
                    sb.Append(" stroke-dasharray=\"").Append(string.Join(" ", s.Dash.Select(v => NW(v)))).Append('"');
                    if (s.DashOffset != 0) sb.Append($" stroke-dashoffset=\"{NW(s.DashOffset)}\"");
                }
                if (s.Cap is 1 or 0x11) sb.Append(" stroke-linecap=\"square\"");
                else if (s.Cap is 2 or 0x12) sb.Append(" stroke-linecap=\"round\"");
                if (s.Join == 1) sb.Append(" stroke-linejoin=\"bevel\"");
                else if (s.Join == 2) sb.Append(" stroke-linejoin=\"round\"");
                if (!float.IsNaN(s.MiterLimit)) sb.Append($" stroke-miterlimit=\"{N(s.MiterLimit)}\"");
                return sb.ToString();
            }

            public override void Image(ImageData img, PointF ul, PointF ur, PointF ll, float srcW, float srcH, bool pixelated)
            {
                // 元の矩形 (幅 srcW・高さ srcH) を平行四辺形 ul・ur・ll に写す
                var L = new Matrix3x2((ur.X - ul.X) / srcW, (ur.Y - ul.Y) / srcW, (ll.X - ul.X) / srcH, (ll.Y - ul.Y) / srcH, ul.X, ul.Y);
                var geometry = L.M12 == 0 && L.M21 == 0 && L.M11 > 0 && L.M22 > 0
                    ? $"x=\"{N(ul.X)}\" y=\"{N(ul.Y)}\" width=\"{N(ur.X - ul.X)}\" height=\"{N(ll.Y - ul.Y)}\""
                    : $"width=\"{N(srcW)}\" height=\"{N(srcH)}\" transform=\"matrix({M(L.M11)} {M(L.M12)} {M(L.M21)} {M(L.M22)} {N(L.M31)} {N(L.M32)})\"";
                var pixel = pixelated ? " image-rendering=\"optimizeSpeed\" style=\"image-rendering:pixelated\"" : "";
                body.Append($"<image {geometry} preserveAspectRatio=\"none\"{pixel} xlink:href=\"data:{img.Mime};base64,{System.Convert.ToBase64String(img.Bytes)}\"/>").Append('\n');
            }

            public override void Text(string line, float x, float y, FontData f, float em, int anchor, uint color)
            {
                var attrs = new StringBuilder($" font-family=\"{FamilyAttr(f.Family)}\" font-size=\"{N(em)}\"");
                if ((f.Style & 1) != 0) attrs.Append(" font-weight=\"bold\"");
                if ((f.Style & 2) != 0) attrs.Append(" font-style=\"italic\"");
                var decoration = (((f.Style & 4) != 0 ? "underline " : "") + ((f.Style & 8) != 0 ? "line-through" : "")).Trim();
                if (decoration.Length > 0) attrs.Append($" text-decoration=\"{decoration}\"");
                if (anchor != 0) attrs.Append($" text-anchor=\"{(anchor == 1 ? "middle" : "end")}\"");
                attrs.Append(Paint("fill", color));
                body.Append($"<text x=\"{N(x)}\" y=\"{N(y)}\"{attrs} xml:space=\"preserve\">{Esc(line)}</text>").Append('\n');
            }

            /// <summary>フォント名に、無いときの代わりの総称 (serif など) を添える。</summary>
            private static string FamilyAttr(string name)
            {
                string[] serif = ["Times", "Georgia", "Cambria", "Century", "Garamond", "Palatino", "Book Antiqua", "Mincho", "明朝"];
                string[] mono = ["Courier", "Consolas", "Mono", "Lucida Console"];
                var generic = mono.Any(k => name.Contains(k, StringComparison.OrdinalIgnoreCase)) ? "monospace"
                    : serif.Any(k => name.Contains(k, StringComparison.OrdinalIgnoreCase)) ? "serif" : "sans-serif";
                return $"'{Esc(name).Replace("'", "")}', {generic}";
            }

            private static string Paint(string attr, uint argb)
            {
                uint a = argb >> 24;
                var s = $" {attr}=\"#{argb & 0xFFFFFF:x6}\"";
                return a == 255 ? s : s + $" {attr}-opacity=\"{N(a / 255.0)}\"";
            }

            public override void Finish(Frame fr)
            {
                var sb = new StringBuilder();
                sb.Append("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\"?>\n");
                var app = (Assembly.GetEntryAssembly()?.GetName().Name ?? "Crystallography").Replace("--", "");
                sb.Append($"<!-- Created with {app} (EMF+ to SVG) -->\n");
                if (Notes.Count > 0)
                    sb.Append("<!-- Not converted or approximated: ").Append(string.Join(", ", Notes.Select(n => $"{n.Key} x{n.Value}"))).Append(" -->\n");
                sb.Append($"<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" version=\"1.1\" ");
                // viewBox の原点は 0 にし、図の左上 (left, top) へのずらしは外側の g の translate に持たせる。
                //  PowerPoint の「図形に変換」は viewBox の原点を無視するので、原点が 0 でないと変換した図形が左上へずれる (261219Cl に確かめた)
                sb.Append($"width=\"{N(fr.Width * 25.4 / fr.DpiX)}mm\" height=\"{N(fr.Height * 25.4 / fr.DpiY)}mm\" viewBox=\"0 0 {fr.Width} {fr.Height}\">\n");
                var shift = fr.Left == 0 && fr.Top == 0 ? "" : $" transform=\"translate({-fr.Left} {-fr.Top})\"";
                sb.Append($"<g{shift} stroke-miterlimit=\"10\">\n").Append(body).Append("</g>\n</svg>\n"); // GDI+ の既定の留め継ぎの限度は 10 (SVG の既定は 4)
                Result = sb.ToString();
            }

            /// <summary>円弧・扇形の SVG のパス。GDI+ の角度は x 軸から時計回りに測った、楕円上の点への向き (媒介変数の角度ではない)。</summary>
            private static string? ArcD(RectangleF r, float start, float sweep, bool pie)
            {
                double rx = Math.Abs(r.Width) / 2.0, ry = Math.Abs(r.Height) / 2.0, cx = r.X + r.Width / 2.0, cy = r.Y + r.Height / 2.0;
                if (rx == 0 || ry == 0 || sweep == 0) return null;
                string At(double deg)
                {
                    double a = deg * Math.PI / 180, c = Math.Cos(a), s = Math.Sin(a), k = rx * ry / Math.Sqrt(ry * ry * c * c + rx * rx * s * s);
                    return $"{N(cx + k * c)} {N(cy + k * s)}";
                }
                string Arc(double to, bool large) => $" A {N(rx)} {N(ry)} 0 {(large ? 1 : 0)} {(sweep > 0 ? 1 : 0)} {At(to)}";
                if (Math.Abs(sweep) >= 360) // 一周 (二つの半円に分ける)
                    return $"M {At(start)}{Arc(start + Math.Sign(sweep) * 180, false)}{Arc(start + Math.Sign(sweep) * 360, false)} Z";
                return (pie ? $"M {N(cx)} {N(cy)} L {At(start)}" : $"M {At(start)}") + Arc(start + sweep, Math.Abs(sweep) > 180) + (pie ? " Z" : "");
            }

            private static string Pts(PointF[] pts) => string.Join(" ", pts.Select(q => $"{N(q.X)},{N(q.Y)}"));

            private static string PathD(PathData path, Matrix3x2 m)
            {
                var sb = new StringBuilder();
                var (pts, types) = (path.Points, path.Types);
                for (int i = 0; i < pts.Length; i++)
                {
                    int t = types[i] & 7;
                    if (sb.Length > 0) sb.Append(' ');
                    if (t == 3 && i + 2 < pts.Length && sb.Length > 0)
                    {
                        sb.Append($"C {P(pts[i], m)} {P(pts[i + 1], m)} {P(pts[i + 2], m)}");
                        i += 2;
                    }
                    else sb.Append(t == 0 || sb.Length == 0 ? "M " : "L ").Append(P(pts[i], m));
                    if ((types[i] & 0x80) != 0) sb.Append(" Z");
                }
                return sb.ToString();
            }

            private static string P(PointF q, Matrix3x2 m)
            {
                var v = Vector2.Transform(new(q.X, q.Y), m);
                return $"{N(v.X)} {N(v.Y)}";
            }

            private static string Esc(string s)
            {
                var sb = new StringBuilder(s.Length);
                foreach (char c in s)
                    sb.Append(c switch
                    {
                        '&' => "&amp;",
                        '<' => "&lt;",
                        '>' => "&gt;",
                        '"' => "&quot;",
                        '\t' => " ",
                        < ' ' => "",
                        _ => c.ToString(),
                    });
                return sb.ToString();
            }
        }

        #region 数の書式 (261219Cl 移動: Converter から。SvgWriter・PdfWriter が使う)
        private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

        private static string N(double v)
        {
            var r = Math.Round(v, 3);
            return r == 0 ? "0" : r.ToString("0.###", Inv);
        }

        /// <summary>261219Cl 追加: 線の太さ・破線の長さ。座標系の拡大が大きいと値が小さくなるので、小数 3 桁で切らず有効数字を 4 桁ほど残す。</summary>
        private static string NW(double v)
        {
            if (v == 0 || !double.IsFinite(v)) return "0";
            int digits = Math.Clamp(3 - (int)Math.Floor(Math.Log10(Math.Abs(v))), 3, 12);
            return Math.Round(v, digits).ToString("0." + new string('#', digits), Inv);
        }

        private static string M(double v)
        {
            var r = Math.Round(v, 6);
            return r == 0 ? "0" : r.ToString("0.######", Inv);
        }
        #endregion
    }
}
