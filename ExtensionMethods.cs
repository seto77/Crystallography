// 261217Cl 変更: null 許容の注釈
#region using

using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MemoryPack;
using MemoryPack.Compression;
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Linq;
using System.Numerics;
using System.Windows.Forms;
using System.Windows.Forms.VisualStyles;
using DMat = MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix;
using MC = Crystallography.MathematicalConstants;

#endregion

namespace Crystallography;

#region MathNet の拡張
public static class MathnetEx
{
    /// <summary>拡張メソッド. 逆行列に変換する。逆行列の計算に失敗した場合は、nullを返す。</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    public static Matrix<double>? TryInverse(this Matrix<double> mat)
    {
        //if (mat.Determinant() == 0)
        //    return null;
        //try
        //{
        //    return mat.Inverse();
        //}
        //catch
        //{
        //    return null;
        //}
        // 261111Cl 変更: Determinant() と Inverse() がそれぞれ LU 分解していた (MathNet ではどちらも LU() 経由) ので、LU を 1 回だけ計算して使い回す。非正方行列は旧と同じく ArgumentException
        var lu = mat.LU();
        if (lu.Determinant == 0)
            return null;
        try
        {
            return lu.Inverse();
        }
        catch
        {
            return null;
        }
    }

    /// <summary>拡張メソッド. 逆行列に変換する。逆行列の計算に失敗した場合は、nullを返す。</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    public static Matrix? TryInverse(this Matrix mat)
    {
        //if (mat.Determinant() == 0)
        //    return null;
        //try
        //{
        //    return (Matrix)mat.Inverse();
        //}
        //catch
        //{
        //    return null;
        //}
        // 261111Cl 変更: LU を 1 回だけ計算して使い回す (上の Matrix<double> 版と同じ)
        var lu = mat.LU();
        if (lu.Determinant == 0)
            return null;
        try
        {
            return (Matrix)lu.Inverse();
        }
        catch
        {
            return null;
        }
    }

    /// <summary>拡張メソッド. 逆行列に変換する。成功した場合はtrueを返す。</summary>
    /// <param name="mat"></param>
    /// <param name="matInv"></param>
    /// <returns></returns>
    public static bool TryInverse(this Matrix<double> mat, [System.Diagnostics.CodeAnalysis.NotNullWhen(true)] out Matrix<double>? matInv)
    {
        matInv = mat.TryInverse();
        return matInv != null;
    }

    /// <summary>拡張メソッド. 逆行列に変換する。成功した場合はtrueを返す。</summary>
    /// <param name="mat"></param>
    /// <param name="matInv"></param>
    /// <returns></returns>
    public static bool TryInverse(this Matrix<double> mat, [System.Diagnostics.CodeAnalysis.NotNullWhen(true)] out Matrix? matInv)
    {
        matInv = (Matrix?)mat.TryInverse();
        //return mat != null;
        return matInv != null; // 260718Cl: mat はレシーバで常に非 null のため、失敗時 (matInv=null) も true を返すバグだった。他 2 オーバーロードと同じ matInv 判定に修正
    }

    /// <summary>拡張メソッド. 逆行列に変換する。成功した場合はtrueを返す。</summary>
    /// <param name="mat"></param>
    /// <param name="matInv"></param>
    /// <returns></returns>
    public static bool TryInverse(this Matrix mat, [System.Diagnostics.CodeAnalysis.NotNullWhen(true)] out Matrix? matInv)
    {
        matInv = mat.TryInverse();
        return matInv != null;
    }


    public static Matrix<Complex> Exponential(this Matrix<Complex> m)
    {
        if (m.RowCount != m.ColumnCount)
            throw new ArgumentException("Matrix should be square");

        int k = 0;
        double mNorm = m.L1Norm();
        // 261111Cl 追加: mNorm=+∞ のとき、.NET 9 以降は (int)Math.Ceiling(Math.Log2(∞)) が int.MaxValue に飽和し、下の二乗ループが 2^31 回回ってハングする。
        // 旧 (.NET 8 まで) は int.MinValue になり、m.Divide(ScaleB(1, int.MinValue) = 0) で MathNet が DivideByZeroException を投げていた (比較ハーネスで旧算法を再現して確認)。
        // それに合わせて同じ例外を投げる (mNorm=NaN は従来どおり k=0 の経路)
        if (double.IsInfinity(mNorm))
            throw new DivideByZeroException();
        if (mNorm > 0.5)
        {
            k = (int)Math.Ceiling(Math.Log2(mNorm));
            m = m.Divide(Math.ScaleB(1.0, k));
        }

        // Padé 法の出典: M. Arioli, B. Codenotti, C. Fassino, "The Padé method for computing the matrix exponential", Linear Algebra and its Applications 240 (1996) 111-130.
        // https://www.sciencedirect.com/science/article/pii/0024379594001901
        int p = m.L1Norm() switch  // order of Padé
        {
            < 1.495585217958292e-002 => 3,
            < 2.539398330063230e-001 => 5,
            < 9.504178996162932e-001 => 7,
            < 2.097847961257068e+000 => 9,
            _ => 13
        };

        Matrix<Complex> N = DMat.CreateIdentity(m.RowCount), D = N;
        Matrix<Complex> m_pow_j = m;

        for (int j = 1; j <= p; j++)
        {
            if (j > 1)
                m_pow_j = m_pow_j.Multiply(m);

            var coeff = MC.Factorial[2 * p - j] * MC.Factorial[p] / MC.Factorial[2 * p] / MC.Factorial[j] / MC.Factorial[p - j];
            var temp = m_pow_j.Multiply(coeff);
            N = N.Add(temp);
            D = j % 2 == 0 ? D.Add(temp) : D.Subtract(temp);
        }

        // calculate inv(D) * N with LU decomposition
        var exp_m = D.LU().Solve(N);

        // denormalize if need
        if (k > 0)
            for (int i = 0; i < k; i++)
                exp_m = exp_m.Multiply(exp_m);

        return exp_m;
    }

}
#endregion

#region タプル型の拡張
public static class HKL
{
    public static (int H, int K, int L) Plus(ref this (int H, int K, int L) x, (int H, int K, int L) y) => (x.H + y.H, x.K + y.K, x.L + y.L);
    public static (int H, int K, int L) Minus(ref this (int H, int K, int L) x, (int H, int K, int L) y) => (x.H - y.H, x.K - y.K, x.L - y.L);
    public static int Multiply(ref this (int H, int K, int L) x, (int H, int K, int L) y) => x.H * y.H + x.K * y.K + x.L * y.L;

    public static (int H, int K, int L) Cross(ref this (int H, int K, int L) x, (int H, int K, int L) y)
        => (x.K * y.L - x.L * y.K, x.L * y.H - x.H * y.L, x.H * y.K - x.K * y.H);

    public static Vector3DBase ToVector3DBase(ref this (double X, double Y, double Z) v) => new Vector3DBase(v.X, v.Y, v.Z);
    public static double Length2(ref this (double X, double Y, double Z) v) => v.X * v.X + v.Y * v.Y + v.Z * v.Z;
    public static double Length(ref this (double X, double Y, double Z) v) => Math.Sqrt(v.Length2());


}
#endregion

#region Stringの拡張
public static class StringEx
{
    public static System.Globalization.CultureInfo InvCul = System.Globalization.CultureInfo.InvariantCulture;

    /// <summary>拡張メソッド.  指定したseparatorで文字を区切り、文字の配列を返す.</summary>
    /// <param name="c"></param>
    /// <returns></returns>
    public static string[] Split(this string s, string separator, bool removeEmptyEntries = true)
        => s.Split([separator], removeEmptyEntries ? StringSplitOptions.RemoveEmptyEntries : StringSplitOptions.None);

    /// <summary>拡張メソッド.  指定したseparatorで文字を区切り、文字の配列を返す.</summary>
    /// <param name="s"></param>
    /// <param name="separator"></param>
    /// <param name="removeEmptyEntries"></param>
    /// <returns></returns>
    public static string[] Split(this string s, char separator, bool removeEmptyEntries = true)
         => s.Split([separator], removeEmptyEntries ? StringSplitOptions.RemoveEmptyEntries : StringSplitOptions.None);


    /// <summary>拡張メソッド.  スペースかカンマで文字を区切り、文字の配列を返す.</summary>
    /// <returns></returns>
    public static string[] Split(this string s, bool removeEmptyEntries = true)
        => s.Split([" ", ","], removeEmptyEntries ? StringSplitOptions.RemoveEmptyEntries : StringSplitOptions.None);


    /// <summary>拡張メソッド. ConvertToDoubleを拡張メソッドとして呼び出す. 実数と、分数に対応. 変換できない場合はNaNを返す</summary>
    /// <param name="s"></param>
    /// <returns></returns>
    public static double ToDouble(this string s)
    {

        if(s.Contains('/'))
        {
            var index = s.LastIndexOf('/');
            return s[0..index].ToDouble() / s[(index+1)..].ToDouble();
        }
        else
        {
            s = s.Replace(',', '.');
            if (double.TryParse(s, InvCul, out var result))
                return result;
            else
                return double.NaN;
        }
    }

    /// <summary>拡張メソッド.  ConvertToInt32を拡張メソッドとして呼び出す. 変換できない場合は例外発生</summary>
    /// <param name="s"></param>
    /// <returns></returns>
    public static int ToInt(this string s) => Convert.ToInt32(s);


}
#endregion

#region doubleの拡張
public static class DoubleEx
{
    const double rad = 0.01745329251994329576923690768489;
    const double deg = 57.295779513082320876798154814105;

    /// <summary>拡張メソッド. 数値をRadianに変換.</summary>
    /// <param name="c"></param>
    /// <returns></returns>
    public static double ToRadians(in this double d) => d * rad;

    /// <summary>拡張メソッド. 数値をRadianに変換.</summary>
    /// <param name="c"></param>
    /// <returns></returns>
    public static double ToDegrees(in this double d) => d * deg;

    // 261111Cl: SimdLinq を外したので内側の e.Max() は標準 LINQ (NaN を無視し、全部 NaN のときだけ NaN)。Max は書き換え不要
    public static double Max(this double[][] d) => d.Max(e => e.Max());
    // public static double Min(this double[][] d) => d.Min(e => e.Min()); // 261111Cl 変更前 (内側は SimdLinq。NaN の扱いが位置で変わっていた)
    public static double Min(this double[][] d) => d.Select(e => e.MinMaxIgnoreNaN().Min).ToArray().MinMaxIgnoreNaN().Min; // 261111Cl 変更: NaN を除いた最小 (標準の Min は NaN を返すため)
    public static double Max(this double[][][] d) => d.Max(e => e.Max());
    // public static double Min(this double[][][] d) => d.Min(e => e.Min()); // 261111Cl 変更前
    public static double Min(this double[][][] d) => d.Select(e => e.Min()).ToArray().MinMaxIgnoreNaN().Min; // 261111Cl 変更: NaN を除いた最小

    /// <summary>261111Cl 追加: NaN を除いた最小値と最大値を 1 回の走査で求める (画素・強度・プロファイルなど NaN を含みうる配列の表示範囲用)。
    /// <para>全部 NaN なら (NaN, NaN)、空なら InvalidOperationException (旧の SimdLinq MinMax / Enumerable.Min と同じ)。±∞ は値として扱う。
    /// 等しい値 (+0 と -0) は先に現れた方を返す (Enumerable.Min/Max と同じ)。NaN が無い配列では Enumerable.Min/Max とビット一致。</para>
    /// <para>旧の SimdLinq の Min/Max/MinMax は、NaN の位置によって NaN を返したり、NaN と同じ SIMD レーンの正しい値まで捨てたりしていた (位置依存)。</para></summary>
    public static (double Min, double Max) MinMaxIgnoreNaN(this ReadOnlySpan<double> source)
    {
        if (source.IsEmpty) throw new InvalidOperationException("Sequence contains no elements");
        double min = double.PositiveInfinity, max = double.NegativeInfinity;
        foreach (var v in source)
        {
            // NaN は比較が常に偽なので、どちらの更新にも入らない
            if (v < min) min = v;
            if (v > max) max = v;
        }
        // NaN 以外の値が 1 つでもあれば min ≦ max。初期値のままなら全部 NaN
        return min > max ? (double.NaN, double.NaN) : (min, max);
    }

    /// <summary>261111Cl 追加: <see cref="MinMaxIgnoreNaN(ReadOnlySpan{double})"/> の配列版 (null は ArgumentNullException。旧の SimdLinq と同じ)</summary>
    public static (double Min, double Max) MinMaxIgnoreNaN(this double[] source)
    {
        ArgumentNullException.ThrowIfNull(source);
        return MinMaxIgnoreNaN(new ReadOnlySpan<double>(source));
    }
}
#endregion


public static class MemoryPackEx
{

    /// <summary>静的メソッド　MemoryPackでシリアライズしてbyte[]配列を返す</summary>
    /// <param name="val"></param>
    /// <returns></returns>
    public static byte[] Serialize<T>(T val, System.IO.Compression.CompressionLevel level= System.IO.Compression.CompressionLevel.Optimal, int window =22 )
    {
        using var compressor = new BrotliCompressor(level, window);
        MemoryPackSerializer.Serialize(compressor, val);
        return compressor.ToArray();
    }

    /// <summary>静的メソッド　MemoryPackでシリアライズしてbyte[]配列を返す  先頭に1バイトのヘッダーを付加する</summary>
    /// <param name="val"></param>
    /// <returns></returns>
    public static byte[] Serialize<T>(byte header, T val, System.IO.Compression.CompressionLevel level = System.IO.Compression.CompressionLevel.Optimal, int window = 22)
    {
        using var compressor = new BrotliCompressor(level, window);
        MemoryPackSerializer.Serialize(compressor, val);

        //先頭の1バイトはheaderを格納
        var data = compressor.ToArray();
        var buffer = new byte[data.Length + 1];
        buffer[0] = header;
        Buffer.BlockCopy(data, 0, buffer, 1, data.Length);
        return buffer;
    }

    /// <summary>MemoryPackでシリアライズされた byte[] 配列からTを返す. 不適切な入力値だった場合は default(T)) 返し。</summary>
    /// <param name="bytes"></param>
    /// <returns></returns>
    public static T? Deserialize<T>(byte[] bytes)
    {
        try
        {
            using var decompressor = new BrotliDecompressor();// Decompression(require using)
            return MemoryPackSerializer.Deserialize<T>(decompressor.Decompress(bytes));
        }
        catch { return default; }
    }

}

#region Graphicsクラス
/// <summary>Graphics クラスの描画関数にdoubleを受けられるにようにした拡張メソッド</summary>
public static class GraphicsAlpha
{
    #region 座標変換
    public static void TranslateTransform(this Graphics g, double x, double y)        => g.TranslateTransform((float)x, (float)y);

    public static void RotateTransform(this Graphics g, double angle_radians)     => g.RotateTransform((float)(angle_radians / Math.PI * 180));
    #endregion

    public static void DrawArc(this Graphics g, Pen pen, double x, double y, double width, double height, double startAngle, double sweepAngle)
        => g.DrawArc(pen, (float)x, (float)y, (float)width, (float)height, (float)startAngle, (float)sweepAngle);

    public static void DrawLines(this Graphics g, Pen pen, PointD[] points)
        => g.DrawLines(pen, points.Select(p => p.ToPointF()).ToArray());

    public static void DrawLine(this Graphics g, Pen pen, double x1, double y1, double x2, double y2)
        => g.DrawLine(pen, (float)x1, (float)y1, (float)x2, (float)y2);

    #region ペケ (×) 印を描画
    public static void DrawCross(this Graphics g, Pen pen, double x, double y, double size)
    {
        g.DrawLine(pen, x - size / 2, y - size / 2, x + size / 2, y + size / 2);
        g.DrawLine(pen, x + size / 2, y - size / 2, x - size / 2, y + size / 2);
    }
    public static void DrawCross(this Graphics g, Pen pen, PointD p, double size) => g.DrawCross(pen, p.X, p.Y, size);
    #endregion
    public static void DrawEllipse(this Graphics g, Pen pen, double x, double y, double width, double height)
        => g.DrawEllipse(pen, (float)x, (float)y, (float)width, (float)height);
    public static void DrawEllipse(this Graphics g, Pen pen, RectangleD rect)
       => g.DrawEllipse(pen, rect.ToRectangleF());
    public static void FillEllipse(this Graphics g, Brush brush, double x, double y, double width, double height)
        => g.FillEllipse(brush, (float)x, (float)y, (float)width, (float)height);
    public static void FillEllipse(this Graphics g, Brush brush, RectangleD rect)
       => g.FillEllipse(brush, rect.ToRectangleF());

    public static void FillPolygon(this Graphics g, Brush brush, PointD[] points, System.Drawing.Drawing2D.FillMode fillMode)
        => g.FillPolygon(brush, points.Select(p => p.ToPointF()).ToArray(), fillMode);

    public static void FillRectangle(this Graphics g, Brush brush, double x, double y, double width, double height)
        => g.FillRectangle(brush, (float)x, (float)y, (float)width, (float)height);

    public static void FillPie(this Graphics g, Brush brush, double x, double y, double width, double height, double startAngle, double sweepAngle)
        => g.FillPie(brush, (float)x, (float)y, (float)width, (float)height, (float)startAngle, (float)sweepAngle);

    public static void DrawString(this Graphics g, string s, Font font, Brush brush, double x, double y)
        => g.DrawString(s, font, brush, (float)x, (float)y);

    static Dictionary<(int Alpha, Color Color), SolidBrush> solidBrushDic = [];

    #region 円の輪郭、あるいは円の塗りつぶし
    public static void FillCircle(this Graphics graphics, in Color c, in PointD pt, in double radius, in int alpha)
    {
        if (Math.Abs(pt.X) < 1E6 && Math.Abs(pt.Y) < 1E6)
        {
            if (!solidBrushDic.TryGetValue((alpha, c), out var brush))
                solidBrushDic.Add((alpha, c), brush = new SolidBrush(Color.FromArgb(alpha, c)));
            graphics.FillEllipse(brush, (float)(pt.X - radius), (float)(pt.Y - radius), (float)(2 * radius), (float)(2 * radius));
        }
    }
    public static void DrawCircle(this Graphics graphics, in Color c, in PointD pt, in double radius)
    {
        if (Math.Abs(pt.X) < 1E6 && Math.Abs(pt.Y) < 1E6)
        {
            //graphics.DrawEllipse(new Pen(c, 0.0001f), (float)(pt.X - radius), (float)(pt.Y - radius), (float)(2 * radius), (float)(2 * radius));// (260715Ch) 旧: 描画ごとに GDI Pen を解放しない
            using var pen = new Pen(c, 0.0001f);// (260715Ch)
            graphics.DrawEllipse(pen, (float)(pt.X - radius), (float)(pt.Y - radius), (float)(2 * radius), (float)(2 * radius));
        }
    }

    /// <summary>拡張メソッド</summary>
    /// <param name="graphics"></param>
    /// <param name="s"></param>
    /// <param name="font"></param>
    /// <param name="color"></param>
    /// <param name="x"></param>
    /// <param name="y"></param>
    /// <param name="resetTransform"></param>
    public static void DrawString(this Graphics graphics, string s, Font font, Color color, double x, double y, bool resetTransform = false)
    {
        //var transform = graphics.Transform;// (260715Ch) 旧: getter が返す Matrix の所有権を解放しない
        using var transform = graphics.Transform;// (260715Ch)
        if (resetTransform)
        {
            //graphics.Transform = new System.Drawing.Drawing2D.Matrix(1, 0, 0, 1, 1, 1);// (260715Ch) 旧: setter 後も一時 Matrix を解放しない
            using var resetMatrix = new System.Drawing.Drawing2D.Matrix(1, 0, 0, 1, 1, 1);// (260715Ch)
            graphics.Transform = resetMatrix;
        }

        //graphics.DrawString(s, font, new SolidBrush(color), (float)x, (float)y);// (260715Ch) 旧: 描画ごとに GDI Brush を解放しない
        using var brush = new SolidBrush(color);// (260715Ch)
        graphics.DrawString(s, font, brush, (float)x, (float)y);

        if (resetTransform)
            graphics.Transform = transform;
    }

    public static void DrawString(this Graphics graphics, string s, Font font, Color color, PointD pt, bool resetTransform = false)
        => DrawString(graphics, s, font, color, pt.X, pt.Y, resetTransform);

    /// <summary></summary>
    /// <param name="graphics"></param>
    /// <param name="text">描画する文字列</param>
    /// <param name="font">描画に使用するフォント</param>
    /// <param name="color">描画色</param>
    /// <param name="pt">描画位置</param>
    /// <param name="maximumSize">これ以上大きいことはないというサイズ。できるだけ小さくすること。</param>
    /// <param name="horizontal">水平方向のアラインメント</param>
    /// <param name="vertical">垂直方向のアラインメント</param>

    public static void DrawStringWithAlignment
        (this Graphics graphics, string text, Font font, Color color, PointD pt, Size maximumSize, HorizontalAlignment horizontal, VerticalAlignment vertical)
    {

        //var rect = MeasureStringPrecisely(graphics, text, font, maximumSize, new StringFormat());// (260715Ch) 旧: 一時 StringFormat を解放しない
        using var stringFormat = new StringFormat();// (260715Ch)
        var rect = MeasureStringPrecisely(graphics, text, font, maximumSize, stringFormat);

        float x= (float)pt.X, y = (float)pt.Y ;
        if (horizontal == HorizontalAlignment.Right)
            x -= rect.Width;
        else if(horizontal == HorizontalAlignment.Center)
            x -= rect.Width/2f;
        if(vertical == VerticalAlignment.Center)
            y -= rect.Height/2f;
        else if (vertical == VerticalAlignment.Bottom)
            y -= rect.Height;
        
        //graphics.DrawString(text, font, new SolidBrush(color), x, y);// (260715Ch) 旧: 描画ごとに GDI Brush を解放しない
        using var brush = new SolidBrush(color);// (260715Ch)
        graphics.DrawString(text, font, brush, x, y);
    }

    /// <summary>Graphics.DrawStringで文字列を描画した時の大きさと位置を正確に計測する</summary>
    /// <param name="g">文字列を描画するGraphics</param>
    /// <param name="text">描画する文字列</param>
    /// <param name="font">描画に使用するフォント</param>
    /// <param name="proposedSize">これ以上大きいことはないというサイズ。
    /// できるだけ小さくすること。</param>
    /// <param name="stringFormat">描画に使用するStringFormat</param>
    /// <returns>文字列が描画される範囲。
    /// 見つからなかった時は、Rectangle.Empty。</returns>
    public static Rectangle MeasureStringPrecisely(Graphics g,
        string text, Font font, Size proposedSize, StringFormat stringFormat)
    {
        #region 261111Cl 変更前
        ////解像度を引き継いで、Bitmapを作成する
        //Bitmap bmp = new(proposedSize.Width, proposedSize.Height, g);
        ////BitmapのGraphicsを作成する
        //Graphics bmpGraphics = Graphics.FromImage(bmp);
        ////Graphicsのプロパティを引き継ぐ
        //bmpGraphics.TextRenderingHint = g.TextRenderingHint;
        //bmpGraphics.TextContrast = g.TextContrast;
        //bmpGraphics.PixelOffsetMode = g.PixelOffsetMode;
        //bmpGraphics.Transform = g.Transform;
        ////文字列の描かれていない部分の色を取得する
        //Color backColor = bmp.GetPixel(0, 0);
        ////実際にBitmapに文字列を描画する
        //bmpGraphics.DrawString(text, font, Brushes.Black,
        //    new RectangleF(0f, 0f, proposedSize.Width, proposedSize.Height),
        //    stringFormat);
        //bmpGraphics.Dispose();
        ////文字列が描画されている範囲を計測する
        //Rectangle resultRect = MeasureForegroundArea(bmp, backColor);
        //bmp.Dispose();

        //return resultRect;
        #endregion 261111Cl 変更前
        // 261111Cl 変更: Bitmap・Graphics・g.Transform の複製を using で確実に解放する (例外時も漏らさない)。処理の順序は旧と同じ
        //解像度を引き継いで、Bitmapを作成する
        using Bitmap bmp = new(proposedSize.Width, proposedSize.Height, g);
        Color backColor;
        //BitmapのGraphicsを作成する
        using (Graphics bmpGraphics = Graphics.FromImage(bmp))
        {
            //Graphicsのプロパティを引き継ぐ
            bmpGraphics.TextRenderingHint = g.TextRenderingHint;
            bmpGraphics.TextContrast = g.TextContrast;
            bmpGraphics.PixelOffsetMode = g.PixelOffsetMode;
            using var transform = g.Transform;
            bmpGraphics.Transform = transform;
            //文字列の描かれていない部分の色を取得する
            backColor = bmp.GetPixel(0, 0);
            //実際にBitmapに文字列を描画する
            bmpGraphics.DrawString(text, font, Brushes.Black,
                new RectangleF(0f, 0f, proposedSize.Width, proposedSize.Height),
                stringFormat);
        }
        //文字列が描画されている範囲を計測する
        return MeasureForegroundArea(bmp, backColor);
    }

    /// <summary>指定されたBitmapで、backColor以外の色が使われている範囲を計測する</summary>
    private static Rectangle MeasureForegroundArea(Bitmap bmp, Color backColor)
    {
        int backColorArgb = backColor.ToArgb();
        int maxWidth = bmp.Width;
        int maxHeight = bmp.Height;

        // 261111Cl 追加: 1 画素ごとに GDI+ を呼ぶ GetPixel の代わりに、LockBits で全画素を一度に読み出す。
        // Format32bppArgb で読むので、各要素は GetPixel(x, y).ToArgb() と同じ値 (0xAARRGGBB)
        var px = new int[maxWidth * maxHeight];
        var bmpData = bmp.LockBits(new Rectangle(0, 0, maxWidth, maxHeight), System.Drawing.Imaging.ImageLockMode.ReadOnly, System.Drawing.Imaging.PixelFormat.Format32bppArgb);
        try
        {
            for (int y = 0; y < maxHeight; y++)
                System.Runtime.InteropServices.Marshal.Copy(bmpData.Scan0 + y * bmpData.Stride, px, y * maxWidth, maxWidth);
        }
        finally { bmp.UnlockBits(bmpData); }

        //左側の空白部分を計測する
        int leftPosition = -1;
        for (int x = 0; x < maxWidth; x++)
        {
            for (int y = 0; y < maxHeight; y++)
            {
                //違う色を見つけたときは、位置を決定する
                //if (bmp.GetPixel(x, y).ToArgb() != backColorArgb)
                if (px[y * maxWidth + x] != backColorArgb) // 261111Cl 変更 (LockBits で読んだ画素)
                {
                    leftPosition = x;
                    break;
                }
            }
            if (0 <= leftPosition)
            {
                break;
            }
        }
        //違う色が見つからなかった時
        if (leftPosition < 0)
        {
            return Rectangle.Empty;
        }

        //右側の空白部分を計測する
        int rightPosition = -1;
        for (int x = maxWidth - 1; leftPosition < x; x--)
        {
            for (int y = 0; y < maxHeight; y++)
            {
                //if (bmp.GetPixel(x, y).ToArgb() != backColorArgb)
                if (px[y * maxWidth + x] != backColorArgb) // 261111Cl 変更 (LockBits で読んだ画素)
                {
                    rightPosition = x;
                    break;
                }
            }
            if (0 <= rightPosition)
            {
                break;
            }
        }
        if (rightPosition < 0)
        {
            rightPosition = leftPosition;
        }

        //上の空白部分を計測する
        int topPosition = -1;
        for (int y = 0; y < maxHeight; y++)
        {
            for (int x = leftPosition; x <= rightPosition; x++)
            {
                //if (bmp.GetPixel(x, y).ToArgb() != backColorArgb)
                if (px[y * maxWidth + x] != backColorArgb) // 261111Cl 変更 (LockBits で読んだ画素)
                {
                    topPosition = y;
                    break;
                }
            }
            if (0 <= topPosition)
            {
                break;
            }
        }
        if (topPosition < 0)
        {
            return Rectangle.Empty;
        }

        //下の空白部分を計測する
        int bottomPosition = -1;
        for (int y = maxHeight - 1; topPosition < y; y--)
        {
            for (int x = leftPosition; x <= rightPosition; x++)
            {
                //if (bmp.GetPixel(x, y).ToArgb() != backColorArgb)
                if (px[y * maxWidth + x] != backColorArgb) // 261111Cl 変更 (LockBits で読んだ画素)
                {
                    bottomPosition = y;
                    break;
                }
            }
            if (0 <= bottomPosition)
            {
                break;
            }
        }
        if (bottomPosition < 0)
        {
            bottomPosition = topPosition;
        }

        //結果を返す
        return new Rectangle(leftPosition, topPosition,
            rightPosition - leftPosition, bottomPosition - topPosition);
    }


    #endregion

    public static void DrawImage(this Graphics g, Image img, RectangleD rect)
        => g.DrawImage(img, rect.ToRectangleF());

}
#endregion

#region LINQのDistinct関数の引数にラムダ式を使えるようにする拡張メソッド https://baba-s.hatenablog.com/entry/2016/10/17/100000
// 261210Cl 削除: 中の Distinct (旧い口) を消したので、補助の CommonSelector ごとクラスをコメントにする (名前の参照は 4 アプリに無い)
//public static class IEnumerableExtensions
//{
    //private sealed class CommonSelector<T, TKey> : IEqualityComparer<T>
    //{
        //private readonly Func<T, TKey> m_selector;
        //public CommonSelector(Func<T, TKey> selector) => m_selector = selector;
        //public bool Equals(T x, T y) => m_selector(x).Equals(m_selector(y));
        //public int GetHashCode(T obj) => m_selector(obj).GetHashCode();
    //}

    // 261210Cl 削除 (作者の判断 12-10「未使用の旧い口を片付ける」): 11-11 に Obsolete にし、4 アプリ・tools で未使用のまま v.4.955・v.4.956 を経たので消す
    //[Obsolete("261111Cl: 4 アプリで未使用 (標準の DistinctBy で代わりになる)。将来削除予定")] // 261111Cl 追加
    //public static IEnumerable<T> Distinct<T, TKey>(this IEnumerable<T> source, Func<T, TKey> selector)
        //=> source.Distinct(new CommonSelector<T, TKey>(selector));
//}
#endregion
