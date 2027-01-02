#region using
using MathNet.Numerics.LinearAlgebra;
using System;
using System.Linq; // 270101Cl 追加
using System.Numerics.Tensors;
using System.Threading.Tasks;
#endregion

namespace Crystallography;

/// <summary>
/// 270101Cl 追加: 実測の EBSD 像 y と計算した像 s の、生の画素での残差。
/// <para>y ≈ a·P·s + Q。P と Q は画素の位置の滑らかな関数 (低次の多項式と、計算した背景の形 × 低次の多項式の和) で、P は像に含まれる滑らかな背景 (y だけに当てはめて固定)、Q は s ごとに決め直す。a は 0 以上 (明暗の反転した方位を選ばない)。</para>
/// <para>実測の像は割り算もぼかしもしない。カメラの像の滑らかな背景 (電子の角度分布・蛍光体・レンズの周辺減光) は菊池の変調の何倍も大きく、計算では再現しきれないので、
/// 定数の背景だけで合わせると、背景の明暗に引かれて違う方位の残差の方が小さくなる (合成像で確認)。</para>
/// 背景の項は縦と横の多項式の積なので、画像の大きさの配列を項の数だけ持たずに、行ごとの内積だけで射影を求める
/// </summary>
public sealed class EbsdPatternResidual
{
    readonly double[] measured, perpendicular, use;
    readonly double perpendicularNorm2;
    readonly bool subtracted;
    readonly double[]? shape;
    readonly int degree, polynomials, terms;
    /// <summary>横・縦の画素の位置でのルジャンドル多項式 [次数][画素]</summary>
    readonly double[][] px, py;
    /// <summary>有効な画素の上で正規直交になる、背景の項の組み合わせ (1 列が 1 つ)</summary>
    readonly Matrix<double> basis;
    /// <summary>計算した像に掛ける背景 P (scale は全部の画素、weight は無効な画素を 0 にしたもの)</summary>
    readonly double[] scale, weight;

    public int Width { get; }
    public int Height { get; }
    /// <summary>残差に使う画素か</summary>
    public bool[] Used => Array.ConvertAll(weight, w => w != 0);
    /// <summary>残差に使う画素の数</summary>
    public int PixelCount { get; }
    /// <summary>滑らかな背景だけで合わせたときの RMSE (菊池の変調を何も説明しないときの値)</summary>
    public double BackgroundRmse => Math.Sqrt(perpendicularNorm2 / PixelCount);
    /// <summary>実測の像に当てはめた滑らかな背景。無効な画素の値も入っている</summary>
    public double[] Background { get; }

    /// <summary>計算した像との残差。<paramref name="Correlation"/> は、滑らかな背景を除いた残りどうしの相関係数。RMSE = <see cref="BackgroundRmse"/>·√(1 − max(Correlation, 0)²)</summary>
    public readonly record struct Value(double Rmse, double Gain, double Correlation);

    /// <param name="valid">使う画素 (null = 全部)。非有限の画素はいつも除く</param>
    /// <param name="shape">計算した滑らかな背景の形 (<see cref="EbsdSimulation.Pattern"/> の background)。渡すと、背景は「多項式 + この形 × 多項式」になる。
    /// 補正していないカメラの像の、中央が明るい山形の背景は、低次の多項式だけでは表せない</param>
    /// <param name="degree">背景の多項式の次数 (x と y を合わせて)。局所的な平均で割った像の、縁だけが暗い形を表すには 6 次が要る (合成像で確認)</param>
    /// <exception cref="ArgumentException">使える画素が少なすぎる、または背景を除くと何も残らない (一様な像)</exception>
    public EbsdPatternResidual(double[] measured, int width, int height, bool[]? valid = null, double[]? shape = null, int degree = 6)
    {
        ArgumentNullException.ThrowIfNull(measured);
        if (width <= 0 || height <= 0 || measured.Length != checked(width * height)) throw new ArgumentException("measured.Length must equal width * height.", nameof(measured));
        if (shape != null && shape.Length != measured.Length) throw new ArgumentException("shape must have the size of the pattern.", nameof(shape));
        if (valid != null && valid.Length != measured.Length) throw new ArgumentException("valid must have the size of the pattern.", nameof(valid));
        ArgumentOutOfRangeException.ThrowIfNegative(degree);
        (this.measured, this.shape, this.degree, Width, Height) = (measured, shape, degree, width, height);
        polynomials = (degree + 1) * (degree + 2) / 2;
        terms = shape == null ? polynomials : 2 * polynomials;
        var n = measured.Length;
        use = new double[n];
        int left = width, right = -1, top = height, bottom = -1;
        for (int i = 0; i < n; i++)
            if ((valid == null || valid[i]) && double.IsFinite(measured[i]))
            {
                use[i] = 1;
                PixelCount++;
                (left, right, top, bottom) = (Math.Min(left, i % width), Math.Max(right, i % width), Math.Min(top, i / width), Math.Max(bottom, i / width));
            }
        if (PixelCount < 4 * terms) throw new ArgumentException("Too few valid pixels.", nameof(valid));
        // 多項式の変数は、有効な画素の範囲が -1〜1。像の一部だけを使うときに、項どうしの区別が付かなくなるのを防ぐ
        (px, py) = (Legendre(width, left, right, degree), Legendre(height, top, bottom, degree));

        // 項どうしの内積の固有値分解から、正規直交の組を作る。ほかの項とほとんど区別の付かない組み合わせ (固有値が小さい) は外す。丸めの残りを消すため 2 回通す
        basis = Matrix<double>.Build.DenseIdentity(terms);
        for (int pass = 0; pass < 2; pass++)
        {
            var moments = Matrix<double>.Build.Dense(terms, basis.ColumnCount);
            for (int t = 0; t < basis.ColumnCount; t++)
            {
                var image = new double[n];
                AddSmooth([.. basis.Column(t)], 1, image, true);
                moments.SetColumn(t, Moments(image));
            }
            var gram = basis.TransposeThisAndMultiply(moments);
            var size = gram.Diagonal().Map(x => x > 0 ? 1 / Math.Sqrt(x) : 0); // 項の大きさをそろえる
            var evd = gram.MapIndexed((r, c, x) => x * size[r] * size[c]).Evd(Symmetricity.Symmetric);
            int count = gram.RowCount, first = evd.EigenValues.Find(x => x.Real > 1E-12 * evd.EigenValues[count - 1].Real).Item1; // 固有値は小さい順
            basis *= Matrix<double>.Build.Dense(count, count - first, (r, c) => size[r] * evd.EigenVectors[r, first + c] / Math.Sqrt(evd.EigenValues[first + c].Real));
        }

        // 実測の像の、背景とその残り。丸めの残りを消すため 2 回通す
        perpendicular = new double[n];
        for (int i = 0; i < n; i++) perpendicular[i] = use[i] == 0 ? 0 : measured[i];
        var norm2 = TensorPrimitives.SumOfSquares<double>(perpendicular);
        Background = new double[n];
        for (int pass = 0; pass < 2; pass++) AddSmooth(RemoveSmooth(perpendicular), 1, Background, false);
        perpendicularNorm2 = TensorPrimitives.SumOfSquares<double>(perpendicular);
        if (!(perpendicularNorm2 > 1E-20 * norm2)) throw new ArgumentException("The pattern has no contrast.", nameof(measured));
        // 菊池の変調は、背景の明るいところほど大きい。すでに背景を差し引いてある像 (平均がほぼ 0) では、変調の大きさは場所によらないとみなす
        scale = (double[])Background.Clone();
        var mean = TensorPrimitives.Dot<double>(Background, use) / PixelCount;
        subtracted = !(mean > BackgroundRmse);
        if (subtracted) Array.Fill(scale, 1); else TensorPrimitives.Max(scale, 0.02 * mean, scale);
        weight = new double[n];
        TensorPrimitives.Multiply(scale, use, weight);
    }

    /// <summary>n 点での、0〜degree 次のルジャンドル多項式。first〜last の点が -1〜1 に並ぶ</summary>
    static double[][] Legendre(int n, int first, int last, int degree)
    {
        var p = new double[degree + 1][];
        for (int k = 0; k <= degree; k++)
        {
            p[k] = new double[n];
            for (int i = 0; i < n; i++)
            {
                double x = (2.0 * (i - first) + 1) / (last - first + 1) - 1;
                p[k][i] = k == 0 ? 1 : k == 1 ? x : ((2 * k - 1) * x * p[k - 1][i] - (k - 1) * p[k - 2][i]) / k;
            }
        }
        return p;
    }

    /// <summary>画像 v (無効な画素は 0) と背景の項それぞれの内積。項の順は [形の有無][横の次数 a][縦の次数 b] (a + b ≤ degree)</summary>
    double[] Moments(double[] v)
    {
        int orders = degree + 1, kinds = shape == null ? 1 : 2;
        var rows = new double[Height * kinds * orders];
        Parallel.For(0, Height, () => new double[Width], (y, _, buffer) =>
        {
            var row = v.AsSpan(y * Width, Width);
            for (int a = 0; a < orders; a++) rows[y * kinds * orders + a] = TensorPrimitives.Dot(row, px[a]);
            if (shape != null)
            {
                TensorPrimitives.Multiply(row, shape.AsSpan(y * Width, Width), buffer);
                for (int a = 0; a < orders; a++) rows[(y * kinds + 1) * orders + a] = TensorPrimitives.Dot<double>(buffer, px[a]);
            }
            return buffer;
        }, _ => { });
        var m = new double[terms];
        int t = 0;
        for (int kind = 0; kind < kinds; kind++)
            for (int a = 0; a <= degree; a++)
                for (int b = 0; a + b <= degree; b++, t++)
                    for (int y = 0; y < Height; y++) m[t] += rows[(y * kinds + kind) * orders + a] * py[b][y];
        return m;
    }

    /// <summary>画像 v (無効な画素は 0) から、背景の項で表せる部分を引き、その係数を返す</summary>
    double[] RemoveSmooth(double[] v)
    {
        double[] c = [.. basis * basis.TransposeThisAndMultiply(Vector<double>.Build.Dense(Moments(v)))];
        AddSmooth(c, -1, v, true);
        return c;
    }

    /// <summary>係数 c の背景の factor 倍を target に足す</summary>
    /// <param name="usedOnly">使う画素だけに足すか</param>
    void AddSmooth(double[] c, double factor, double[] target, bool usedOnly) => Parallel.For(0, Height, () => new double[Width], (y, _, buffer) =>
    {
        var row = buffer.AsSpan();
        row.Clear();
        for (int kind = shape == null ? 0 : 1; kind >= 0; kind--) // 形 × 多項式が先 (行に形を掛けてから、多項式だけの項を足す)
        {
            int t = kind * polynomials;
            for (int a = 0; a <= degree; a++)
            {
                double s = 0;
                for (int b = 0; a + b <= degree; b++, t++) s += c[t] * py[b][y];
                TensorPrimitives.MultiplyAdd(px[a], s * factor, row, row);
            }
            if (kind == 1) TensorPrimitives.Multiply(row, shape.AsSpan(y * Width, Width), row);
        }
        if (usedOnly) TensorPrimitives.Multiply(row, use.AsSpan(y * Width, Width), row);
        var to = target.AsSpan(y * Width, Width);
        TensorPrimitives.Add(to, row, to);
        return buffer;
    }, _ => { });

    /// <summary>計算した像 <paramref name="simulated"/> との残差。計算した像の強さの単位は問わない</summary>
    /// <param name="work">作業用の配列 (長さ = 画素数)</param>
    public Value Evaluate(double[] simulated, double[] work) => Evaluate(simulated, work, out _);

    Value Evaluate(double[] simulated, double[] work, out double[] smooth)
    {
        TensorPrimitives.Multiply(simulated, weight, work);
        var norm2 = TensorPrimitives.SumOfSquares<double>(work);
        smooth = RemoveSmooth(work);
        double rest = TensorPrimitives.SumOfSquares<double>(work), product = TensorPrimitives.Dot<double>(work, perpendicular);
        if (!double.IsFinite(rest) || !double.IsFinite(product)) return new(double.NaN, double.NaN, double.NaN); // 投影できない画素がある方位
        if (!(rest > 1E-16 * norm2)) return new(BackgroundRmse, 0, 0); // 計算した像に滑らかな背景しか無い
        var r = Math.Clamp(product / Math.Sqrt(rest * perpendicularNorm2), -1, 1);
        return r > 0 ? new(Math.Sqrt(perpendicularNorm2 / PixelCount * (1 - r * r)), product / rest, r) : new(BackgroundRmse, 0, r);
    }

    /// <summary>長い辺を <paramref name="longSide"/> 画素以下に縮小した像の残差 (候補を粗く合わせるため)。すでに小さければ自分を返す</summary>
    public EbsdPatternResidual Reduced(int longSide)
    {
        if (Math.Max(Width, Height) <= longSide) return this;
        var (filled, use) = (new double[measured.Length], new double[measured.Length]);
        for (int i = 0; i < filled.Length; i++) (filled[i], use[i]) = weight[i] != 0 ? (measured[i], 1) : (Background[i], 0); // 無効な画素は背景で埋めてから平均する
        var (data, w, h) = EbsdPatternScorer.Downsample(filled, Width, Height, longSide);
        var share = EbsdPatternScorer.Downsample(use, Width, Height, longSide).Data;
        return new(data, w, h, Array.ConvertAll(share, x => x > 0.5), shape == null ? null : EbsdPatternScorer.Downsample(shape, Width, Height, longSide).Data, degree);
    }

    /// <summary>270101Cl 追加: 画面の方位の探索と検出器の位置の較正に渡す、滑らかな背景で割った像 (平均は約 1)。
    /// 丸いスクリーンの外とその縁 (全面に写った像では、一番暗い所に近い隅や端)、非有限の画素は、背景を決めるのに使わず、1 にする</summary>
    /// <param name="shape">計算した滑らかな背景の形 (<see cref="EbsdPatternComposer.SmoothBackground"/>)。null なら多項式だけで割る。0 の画素 (計算では電子の届かない所) も、
    /// 像に写っていれば使う: 探索を始めるときの検出器の位置は正しいとは限らない</param>
    public static double[] Flatten(double[] image, int width, int height, double[]? shape = null)
    {
        ArgumentNullException.ThrowIfNull(image);
        // スクリーンの外は、1 画素ずつでなく区画 (長い辺の約 1/64) の平均で決める。まわりには端の画素を延ばした区画を足す: 像の端に細く残った外側も、そこでは全部暗い
        int size = Math.Max(4, Math.Max(width, height) / 64), nx = Math.Max(1, width / size), ny = Math.Max(1, height / size), w = nx + 2, h = ny + 2;
        int Block(int x, int y) => (y < 0 ? 0 : 1 + y * ny / height) * w + (x < 0 ? 0 : 1 + x * nx / width);
        double[] mean = new double[w * h], count = new double[w * h];
        for (int y = -1; y <= height; y++)
            for (int x = -1; x <= width; x++)
                if (image[Math.Clamp(y, 0, height - 1) * width + Math.Clamp(x, 0, width - 1)] is var v && double.IsFinite(v)) { mean[Block(x, y)] += v; count[Block(x, y)]++; }
        TensorPrimitives.Divide(mean, count, mean); // 有限の画素の無い区画は NaN (暗いとみなす)
        var lowest = image.Where(double.IsFinite).DefaultIfEmpty().Min(); // 全部の画素が最小値の区画は、0 で埋めた余白。広いと、その外の黒レベルを「明るい」と取り違えるので、基準に使わない
        double[] sorted = [.. mean.Where((m, b) => double.IsFinite(m) && m > lowest && b % w > 0 && b % w < w - 1 && b / w > 0 && b / w < h - 1).Order()]; // 足した区画は画素が少なく (隅は 1 つ)、死んだ画素や雑音で外れるので、基準には使わない
        var dark = sorted.Length == 0 ? 0 : 0.92 * sorted[sorted.Length / 100] + 0.08 * sorted[sorted.Length * 9 / 10]; // 暗い所 (下から 1 %。カメラの黒レベル) から明るい所 (上から 10 %) までの 8 %。一番暗い区画は、隅の余白や雑音で外れるので使わない
        // 行か列で明るい区画に挟まれた所はスクリーンの中 (帯の間の暗い所を除かない)。縁はぼけているので、隣が外の区画も使わない
        bool[] inside = new bool[w * h];
        for (int b = 0; b < inside.Length; b++)
        {
            bool left = false, right = false, up = false, down = false;
            for (int x = 0; x < w; x++) if (mean[b / w * w + x] > dark) (left, right) = (left || x <= b % w, right || x >= b % w);
            for (int y = 0; y < h; y++) if (mean[y * w + b % w] > dark) (up, down) = (up || y <= b / w, down || y >= b / w);
            inside[b] = left && right || up && down;
        }
        bool[] valid = [.. image.Select((_, i) => Block(i % width, i / width) is var b && inside.AsSpan(b - w - 1, 3).IndexOf(false) < 0 && inside.AsSpan(b - 1, 3).IndexOf(false) < 0 && inside.AsSpan(b + w - 1, 3).IndexOf(false) < 0)];
        return new EbsdPatternResidual(image, width, height, valid, shape).Flattened();
    }

    /// <summary>滑らかな背景で割った像 (平均は約 1)。無効な画素は 1。方位の探索 (線の検出) に渡す: 背景の明暗が残っていると、像の縁を帯と取り違える</summary>
    /// <param name="image">実測の像の代わりに割るもの (<see cref="Fitted"/> の像)。null なら実測の像</param>
    public double[] Flattened(double[]? image = null)
    {
        image ??= measured;
        var flat = new double[measured.Length];
        for (int i = 0; i < flat.Length; i++) flat[i] = weight[i] == 0 ? 1 : 1 + (image[i] - Background[i]) / (scale[i] * (subtracted ? 10 * BackgroundRmse : 1));
        return flat;
    }

    /// <summary>当てはめた像 a·P·s + Q (実測の像と同じ単位、全部の画素)</summary>
    public double[] Fitted(double[] simulated)
    {
        var work = new double[measured.Length];
        var v = Evaluate(simulated, work, out var smooth);
        TensorPrimitives.Multiply(simulated, scale, work);
        AddSmooth(smooth, -1, work, false); // P·s から滑らかな部分を引いたもの
        TensorPrimitives.MultiplyAdd(work, v.Gain, Background, work);
        return work;
    }
}
