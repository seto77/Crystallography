// 261217Cl 変更: null 許容の注釈
using System;
using System.Buffers;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;// 261111Cl 追加 (GaussianBlurFast の Vector<double>)
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;// 261111Cl 追加
using System.Threading;
using System.Threading.Tasks;
// using ZLinq; // 261111Cl 削除: ZLinq を外したため

namespace Crystallography;
public static class ImageProcess
{
    #region Gaussian Blur
    // 261210Cl 削除 (作者の判断 12-10「未使用の旧い口を片付ける」): 11-11 に Obsolete にし、4 アプリ・tools で未使用のまま v.4.955・v.4.956 を経たので消す
    ///// <summary>GaussianBlurを施す。</summary>
    ///// <param name="pixels">画像データの一次元配列</param>
    ///// <param name="width">画像の幅</param>
    ///// <param name="radius">ピクセル単位でのフィルムにじみ半値幅</param>
    ///// <returns></returns>
    //[Obsolete("261111Cl: 4 アプリで未使用 (GaussianBlurFast を使う)。将来削除予定")] // 261111Cl 追加
    //unsafe static public double[] GaussianBlur(double[] pixels, int width, double radius)
    //{
        ///*  var src = Cv.Mat<double>(width, pixels.Length / width, MatrixType.F64C1, pixels);
          //var dst = src.Clone();
          //src.Smooth(dst, SmoothType.Gaussian, (int)(radius * 3) * 2 + 1, 0, radius, radius);
          //double[] results = new double[pixels.Length];
          //Marshal.Copy(dst.DataArrayDouble.Ptr, results, 0, pixels.Length);

          //return results;
          //*/
        //int limit = (int)(radius * 2) * 2 + 1;
        //int center = limit / 2;
        //int height = pixels.Length / width;
        //if (limit == 1 || width * height != pixels.Length)
            //return pixels.ToArray();

        //Dictionary<int, double> tempDic = new Dictionary<int, double>();

        //for (int h = 0; h < limit; h++)
            //for (int w = 0; w < limit; w++)
                //if ((h - center) * (h - center) + (w - center) * (w - center) <= center * center)
                    //tempDic.Add((h - center) * width + w - center, Math.Exp(-((h - center) * (h - center) + (w - center) * (w - center)) / radius / radius * Math.Log(2)));
        //double sum = tempDic.Values.Sum();
        //var pair = tempDic.OrderBy(d => d.Value).ToArray();
        //pair = pair.Select(d => new KeyValuePair<int, double>(d.Key, d.Value / sum)).ToArray();

        //double[] blurredPixels = new double[pixels.Length];

        //int thread = Environment.ProcessorCount;

        //ParallelOptions p = new ParallelOptions { MaxDegreeOfParallelism = thread };

        //double[][] blurTemp = new double[thread][];
        //Parallel.For(0, thread, p, i =>
        //{
            //blurTemp[i] = new double[pixels.Length];
            //for (int j = pair.Length / thread * i; j < Math.Min(pair.Length / thread * (i + 1), pair.Length); j++)
            //{
                //double b = pair[j].Value;
                //int shift = pair[j].Key;
                //int start = Math.Max(-shift, 0);
                //int end = Math.Min(pixels.Length - shift, pixels.Length);
                //fixed (double* s = &pixels[start], d = &blurTemp[i][start + shift])
                //{
                    //for (int k = 0; k < end - start; k++)
                        //*(d + k) += b * (*(s + k));
                //}
            //}
        //}
        //);
        //for (int i = 1; i < thread; i++)
            //for (int j = 0; j < pixels.Length; j++)
                //blurTemp[0][j] += blurTemp[i][j];

        //return blurTemp[0];
    //}

    /// <summary>GaussianBlurを施す。横方向と縦方向を分離するため、高速。</summary>
    /// <param name="pixels">画像データの一次元配列</param>
    /// <param name="width">画像の幅</param>
    /// <param name="hwhm">ピクセル単位でのフィルムにじみ半値半幅</param>
    /// <param name="thread">261210Cl 追加: 並列の本数の上限。0 以下 (既定) は全 CPU</param>
    /// <returns></returns>
    //static public double[] GaussianBlurFast(double[] pixels, int width, double hwhm) // 261210Cl 旧シグネチャ
    static public double[] GaussianBlurFast(double[] pixels, int width, double hwhm, int thread = 0)
    {
        var results = GC.AllocateUninitializedArray<double>(pixels.Length);
        //GaussianBlurFast(pixels, width, hwhm, results); // 261210Cl 変更前
        GaussianBlurFast(pixels, width, hwhm, results, thread);
        return results;
    }

    /// <summary>GaussianBlurを施す。横方向と縦方向を分離するため、高速。pixelsが直接書き換えられる。</summary>
    /// <param name="pixels">画像データの一次元配列</param>
    /// <param name="width">画像の幅</param>
    /// <param name="hwhm">ピクセル単位でのフィルムにじみ半値半幅</param>
    /// <param name="thread">261210Cl 追加: 並列の本数の上限。0 以下 (既定) は全 CPU</param>
    //static public void GaussianBlurFast(ref double[] pixels, int width, double hwhm) // 261210Cl 旧シグネチャ
    static public void GaussianBlurFast(ref double[] pixels, int width, double hwhm, int thread = 0)
    {
        //GaussianBlurFast(pixels, width, hwhm, pixels); // 261210Cl 変更前
        GaussianBlurFast(pixels, width, hwhm, pixels, thread);
    }

    /// <summary>GaussianBlurを施す。横方向と縦方向を分離するため、高速。</summary>
    /// <param name="pixels">画像データの一次元配列</param>
    /// <param name="width">画像の幅</param>
    /// <param name="radius">ピクセル単位でのフィルムにじみ半値半幅　</param>
    /// <param name="thread">261210Cl 追加: 並列の本数の上限。0 以下 (既定) は全 CPU (STEM は RunSTEM の thread を渡す)</param>
    /// <returns></returns>
    //static private void GaussianBlurFast(double[] pixels, int width, double hwhm, double[] results) // 261210Cl 旧シグネチャ
    static private void GaussianBlurFast(double[] pixels, int width, double hwhm, double[] results, int thread = 0)
    {
        int height = pixels.Length / width;
        var parallel = new ParallelOptions { MaxDegreeOfParallelism = thread > 0 ? thread : -1 }; // 261210Cl 追加: 下の 4 つの Parallel.For の本数の上限

        int limit = (int)(hwhm * 3) * 2 + 1;
        int center = limit / 2;

        if (limit == 1)
        {
            if (pixels != results)
                Array.Copy(pixels, results, pixels.Length);
            return;
        }

        double[] tmpPixels = ArrayPool<double>.Shared.Rent(width * height);
        double[] blurSumH = GC.AllocateUninitializedArray<double>(height), blurSumW = GC.AllocateUninitializedArray<double>(width);
        try
        {
            var blur = new double[limit];
            for (int h = 0; h < limit; h++)
                blur[h] = Math.Exp(-(h - center) * (h - center) / hwhm / hwhm * Math.Log(2));
            blur = Statistics.Normarize(blur);

            //260921Cl 変更 (Codex 指摘): カーネルが上下両端を同時にはみ出す (画像の高さ < カーネル幅) と、旧式は片側しか切らず分母が大きすぎた
            //  (FWHM が画像に比べて大きいと、一様な画像でも中央が暗くなる)。分母は下の畳み込みと同じ範囲 lo..hi の和にする。
            //  はみ出さない画素は従来どおり 1 (内部の値はビット単位で不変)
            //旧: if (h < center) blurSumH[h] = blur[(center - h)..].Sum(); else if (h >= height - center) blurSumH[h] = blur[..(height - h + center)].Sum(); else blurSumH[h] = 1;
            //Parallel.For(0, height, h => // 261210Cl 変更前
            Parallel.For(0, height, parallel, h =>
            {
                int lo = Math.Max(0, center - h), hi = Math.Min(limit, height - h + center);
                blurSumH[h] = lo == 0 && hi == limit ? 1 : blur[lo..hi].Sum();
            });
            #region 261111Cl 変更前: 縦方向のパス (列ごとの飛び飛びのアクセス・タップごとの割り算)
            //Parallel.For(0, width, w =>
            //{
            //    for (int h = 0; h < height; h++)
            //    {
            //        tmpPixels[h * width + w] = 0;
            //        for (int n = Math.Max(0, center - h); n < Math.Min(blur.Length, height - h + center); n++)
            //            tmpPixels[h * width + w] += blur[n] / blurSumH[h] * pixels[(h - center + n) * width + w];
            //    }
            //});
            #endregion
            //261111Cl 変更: 出力の行ごとに、係数 c = blur[n] / blurSumH[h] を n の昇順に作り、入力の行全体へ dst += c * src を掛ける (行は連続アクセス・Vector<double>)。
            //  各画素で見ると 0 から始めて n の昇順に (c × 画素) を足す、という旧式と同じ演算・同じ順序 (FMA なし) なので結果はビット一致する。
            //Parallel.For(0, height, h => // 261210Cl 変更前
            Parallel.For(0, height, parallel, h =>
            {
                var dst = tmpPixels.AsSpan(h * width, width);
                dst.Clear();
                for (int n = Math.Max(0, center - h); n < Math.Min(blur.Length, height - h + center); n++)
                    AddScaled(dst, pixels.AsSpan((h - center + n) * width, width), blur[n] / blurSumH[h]);
            });

            //260921Cl 変更: 上の blurSumH と同じ理由で、分母は畳み込みと同じ範囲の和にする
            //旧: if (w < center) blurSumW[w] = blur[(center - w)..].Sum(); else if (w >= width - center) blurSumW[w] = blur[..(width - w + center)].Sum(); else blurSumW[w] = 1;
            //Parallel.For(0, width, w => // 261210Cl 変更前
            Parallel.For(0, width, parallel, w =>
            {
                int lo = Math.Max(0, center - w), hi = Math.Min(limit, width - w + center);
                blurSumW[w] = lo == 0 && hi == limit ? 1 : blur[lo..hi].Sum();
            });
            #region 261111Cl 変更前: 横方向のパス (出力配列へ直接累積・タップごとの割り算)
            //Parallel.For(0, height, h =>
            //{
            //    for (int w = 0; w < width; w++)
            //    {
            //        results[h * width + w] = 0;
            //        for (int n = Math.Max(0, center - w); n < Math.Min(blur.Length, width - w + center); n++)
            //            results[h * width + w] += blur[n] / blurSumW[w] * tmpPixels[h * width + w - center + n];
            //    }
            //});
            #endregion
            //261111Cl 変更: 端の列はローカル変数に累積する。カーネルがはみ出さない内側の列 [center, width - center) は blurSumW = 1 で
            //  係数 blur[n] / 1 = blur[n] (割り算 x / 1 は厳密に x) なので、縦方向と同じく n の昇順に行全体へ dst += blur[n] * src を掛ける。
            //  どちらも各画素で 0 から n の昇順に足す旧式と同じ演算・順序で、結果はビット一致する。
            //  results が pixels と同じ配列でも、ここで読むのは tmpPixels だけなので問題ない。
            int inBeg = Math.Min(center, width), inEnd = Math.Max(inBeg, width - center);
            //Parallel.For(0, height, h => // 261210Cl 変更前
            Parallel.For(0, height, parallel, h =>
            {
                var src = tmpPixels.AsSpan(h * width, width);
                var dst = results.AsSpan(h * width, width);
                for (int w = 0; w < width; w++)
                {
                    if (w == inBeg) w = inEnd;//内側の列は下でまとめて計算する
                    if (w >= width) break;
                    double sum = 0;
                    for (int n = Math.Max(0, center - w); n < Math.Min(blur.Length, width - w + center); n++)
                        sum += blur[n] / blurSumW[w] * src[w - center + n];
                    dst[w] = sum;
                }
                if (inEnd > inBeg)
                {
                    var dstIn = dst[inBeg..inEnd];
                    dstIn.Clear();
                    for (int n = 0; n < limit; n++)
                        AddScaled(dstIn, src.Slice(inBeg - center + n, inEnd - inBeg), blur[n]);
                }
            });
        }
        finally { ArrayPool<double>.Shared.Return(tmpPixels); }
    }

    /// <summary>dst[i] += c * src[i] (乗算→加算、FMA なし。Vector&lt;double&gt; の各要素の演算は スカラーと同じ IEEE の乗算・加算なのでビット一致)。261111Cl 追加</summary>
    private static void AddScaled(Span<double> dst, ReadOnlySpan<double> src, double c)
    {
        int i = 0;
        if (Vector.IsHardwareAccelerated && dst.Length >= Vector<double>.Count)
        {
            var vc = new Vector<double>(c);
            var vd = MemoryMarshal.Cast<double, Vector<double>>(dst);
            var vs = MemoryMarshal.Cast<double, Vector<double>>(src[..dst.Length]);
            for (int k = 0; k < vd.Length; k++)
                vd[k] += vc * vs[k];
            i = vd.Length * Vector<double>.Count;
        }
        for (; i < dst.Length; i++)
            dst[i] += c * src[i];
    }

    /// <summary>260920Cl 追加: 画像から、その Gaussian ぼかし (半値全幅 fwhm [px]) を差し引き、緩やかに変わる明るさ分布を取り除く (ハイパスフィルタ)。
    /// ぼかしは <see cref="GaussianBlurFast(double[], int, double, int)"/> (可分・端は有効画素の重みで正規化するので縁が暗くならない)。
    /// 元画像は書き換えない。results を渡すと再利用する (pixels と同じ配列でもよい)。fwhm が 1 px 未満なら ぼかし = 原画像 なので全て 0。</summary>
    /// <param name="pixels">画像データの一次元配列</param>
    /// <param name="width">画像の幅</param>
    /// <param name="fwhm">ピクセル単位の Gaussian の半値全幅</param>
    /// <param name="results">出力バッファ (省略時は新規確保)</param>
    static public double[] SubtractGaussianBackground(double[] pixels, int width, double fwhm, double[]? results = null)
    {
        if (results == null || results.Length != pixels.Length) results = GC.AllocateUninitializedArray<double>(pixels.Length);
        if (!(fwhm >= 1)) { Array.Fill(results, 0.0); return results; }
        if (ReferenceEquals(results, pixels))
        {   // その場書き換え: ぼかしを一時配列に取ってから差し引く
            var blurred = ArrayPool<double>.Shared.Rent(pixels.Length);
            try
            {
                GaussianBlurFast(pixels, width, fwhm / 2, blurred);
                Parallel.For(0, pixels.Length / width, h => { for (int i = h * width, e = i + width; i < e; i++) results[i] = pixels[i] - blurred[i]; });
            }
            finally { ArrayPool<double>.Shared.Return(blurred); }
        }
        else
        {
            GaussianBlurFast(pixels, width, fwhm / 2, results);
            Parallel.For(0, pixels.Length / width, h => { for (int i = h * width, e = i + width; i < e; i++) results[i] = pixels[i] - results[i]; });
        }
        return results;
    }

    #endregion

    /// <summary>周囲のピクセルと比べて、標準偏差 × threshold以上外れたピクセルは、周囲のピクセルの平均強度にする。</summary>
    /// <param name="pixels"></param>
    /// <param name="width"></param>
    /// <param name="threshold"></param>
    /// <returns></returns>
    unsafe static public double[] DustAndScratches(double[] pixels, int width, double radius, double threshold)
    {
        var results = new double[pixels.Length];
        Array.Copy(pixels, results, pixels.Length);

        int height = pixels.Length / width;

        var radiusPlusOne = (int)(radius + 1);

        //var index = new List<int>();
        var indexList = new List<int>();// 261111Cl 変更: 下で int[] にする
        for (int h = -radiusPlusOne; h < radiusPlusOne; h++)
            for (int w = -radiusPlusOne; w < radiusPlusOne; w++)
                if (h * h + w * w <= radius * radius && h * h + w * w != 0)
                    indexList.Add(h * width + w);//index.Add(h * width + w);
        int[] index = [.. indexList];// 261111Cl 変更: 内側のループで引く添字は List<int> でなく配列にする

        //if (index.Count == 0)
        if (index.Length == 0)// 261111Cl
            return results;

        #region 261111Cl 変更前: list1 (ThreadLocal + ArrayPool) は書くだけで、どこからも読まれていなかった
        //var neighborCount = index.Count; // (260403Ch) ThreadLocal 配列の使用長を固定値として扱う
        //var threadLocalNeighbors = new ThreadLocal<double[]>(() => null, true); // (260403Ch) 行ごとの近傍バッファをスレッドごとに再利用する
        //try
        //{
        //    Parallel.For(radiusPlusOne, height - radiusPlusOne, y =>
        //    {
        //        var list1 = threadLocalNeighbors.Value ??= ArrayPool<double>.Shared.Rent(neighborCount); // (260403Ch) neighborCount はこの呼び出し中で固定
        //        int pos = y * width;
        //        fixed (double* s = &pixels[pos + radiusPlusOne], d = &results[pos + radiusPlusOne])
        //        {
        //            double* src = s, dst = d;
        //            for (int x = radiusPlusOne; x < width - radiusPlusOne; x++, src++, dst++)
        //            {
        //                double sum = 0, sumSq = 0; // (260403Ch) ArrayPool の prefix だけを使うので LINQ 集計を外す
        //                for (int i = 0; i < neighborCount; i++)
        //                {
        //                    var value = *(src + index[i]);
        //                    list1[i] = value; // (260403Ch) 旧 list1 の役割を保ちつつ再利用する
        //                    sum += value; // (260403Ch)
        //                    sumSq += value * value; // (260403Ch)
        //                }
        //                // double average = list1.Average();
        //                // double valiance = list1.Average(e => e * e) - average * average; // (260403Ch) 変更前
        //                double average = sum / neighborCount; // (260403Ch)
        //                double valiance = sumSq / neighborCount - average * average; // (260403Ch)
        //
        //                if ((*src - average) * (*src - average) > valiance * threshold * threshold)
        //                    *dst = average;
        //            }
        //        }
        //    });
        //}
        //finally
        //{
        //    foreach (var list1 in threadLocalNeighbors.Values.OfType<double[]>()) // (260403Ch)
        //        ArrayPool<double>.Shared.Return(list1);
        //    threadLocalNeighbors.Dispose(); // (260403Ch)
        //}
        #endregion
        //261111Cl 変更: 書くだけだった list1 と、その ThreadLocal・ArrayPool を外した。和の取り方 (i の昇順) は同じなので結果はビット一致
        var neighborCount = index.Length;
        Parallel.For(radiusPlusOne, height - radiusPlusOne, y =>
        {
            var idx = index;// ループ内で配列の長さを使えるようローカルに取る
            int pos = y * width;
            fixed (double* s = &pixels[pos + radiusPlusOne], d = &results[pos + radiusPlusOne])
            {
                double* src = s, dst = d;
                for (int x = radiusPlusOne; x < width - radiusPlusOne; x++, src++, dst++)
                {
                    double sum = 0, sumSq = 0;
                    for (int i = 0; i < idx.Length; i++)
                    {
                        var value = *(src + idx[i]);
                        sum += value;
                        sumSq += value * value;
                    }
                    double average = sum / neighborCount;
                    double valiance = sumSq / neighborCount - average * average;

                    if ((*src - average) * (*src - average) > valiance * threshold * threshold)
                        *dst = average;
                }
            }
        });
        return results;
    }

    private static readonly Lock lockObj = new Lock();

    /// <summary>画像中から、スポットを検出する。戻り値はList<Vector3DBase>. X, Y: スポットのピクセル上の位置,  Int: 強度</summary>
    /// <param name="pixels"></param>
    /// <param name="width"></param>
    /// <param name="distanceOfNearestSpots"></param>
    /// <param name="candidateNum"></param>
    /// <returns></returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    [return: System.Diagnostics.CodeAnalysis.NotNullIfNotNull(nameof(pixels))]
    static public List<(double X, double Y, double Int)>? FindSpots(double[]? pixels, int width, double distanceOfNearestSpots = 5, int candidateNum = 500, IEnumerable<(double X, double Y)>? activeSpots = null)
    {
        if (pixels == null) return null;
        var height = pixels.Length / width;
        var d = Deviate(pixels, width);

        //隣り合っているピクセルより小さな値を持つ場合はtrue
        var mList = new List<(int x, int y, double dev)>();
        #region 261111Cl 変更前: 候補ごとに lock して共有リストへ追加
        //Parallel.For(1, height - 1, y =>
        // {
        //     for (int x = 1; x < width - 1; x++)
        //     {
        //         var i = y * width + x;
        //         var v = d[i];
        //         if (v < 0 && v < d[i + 1] && v < d[i - 1] && v < d[i + width] && v < d[i - width] && v < d[i + 1 + width] && v < d[i - 1 + width] && v < d[i + 1 - width] && v < d[i - 1 - width])
        //             lock (lockObj)
        //                 mList.Add((x, y, v));
        //     }
        // });
        #endregion
        //261111Cl 変更: スレッドごとのリストに集め、最後にまとめて連結する (lock はスレッドごとに 1 回)。
        //  連結の順序はスレッドの実行順で変わるが、下のソートが (dev, y, x) の全順序なので、ソート後の mList と結果は同一
        Parallel.For(1, height - 1, () => new List<(int x, int y, double dev)>(), (y, _, local) =>
        {
            for (int x = 1; x < width - 1; x++)
            {
                var i = y * width + x;
                var v = d[i];
                if (v < 0 && v < d[i + 1] && v < d[i - 1] && v < d[i + width] && v < d[i - width] && v < d[i + 1 + width] && v < d[i - 1 + width] && v < d[i + 1 - width] && v < d[i - 1 - width])
                    local.Add((x, y, v));
            }
            return local;
        }, local => { lock (lockObj) mList.AddRange(local); });
        // 260801Cl 変更: dev が等しいときに 0 を返す比較子だったため、並列追加 (上の lock) でばらついた mList の順序が
        // そのまま残り (List.Sort は不安定ソート)、下の貪欲選出 (最近接距離で間引き) の結果が実行ごとに変わっていた。
        // 同値の極小点は合成パターンや量子化された画像では珍しくなく、Spot ID の検出スポットが再現しない原因になる。
        // (y, x) を最終タイブレークにして全順序にし、スレッドの実行順によらず同じ結果を返すようにする。
        //旧: mList.Sort((a, b) => (a.dev - b.dev > 0) ? 1 : (a.dev - b.dev < 0) ? -1 : 0);
        mList.Sort((a, b) => a.dev != b.dev ? a.dev.CompareTo(b.dev) : a.y != b.y ? a.y.CompareTo(b.y) : a.x.CompareTo(b.x));

        //minimumListの中から候補ピクセルを選出
        var list = new List<(int x, int y)>();
        var d2 = distanceOfNearestSpots * distanceOfNearestSpots;
        for (int i = 0; i < mList.Count && list.Count < candidateNum; i++)
            if (list.All(l => (mList[i].x - l.x) * (mList[i].x - l.x) + (mList[i].y - l.y) * (mList[i].y - l.y) > d2) &&
               (activeSpots == null || !activeSpots.Any() ||
               activeSpots.All(s => (mList[i].x - s.X) * (mList[i].x - s.X) + (mList[i].y - s.Y) * (mList[i].y - s.Y) > d2)))
                list.Add((mList[i].x, mList[i].y));

        //最後に自身を含めて周囲9ピクセルの平均強度を格納
        var vec = new List<(double X, double Y, double Int)>();
        for (int i = 0; i < list.Count; i++)
        {
            var intensity = 0.0;
            for (int xx = list[i].x - 1; xx < list[i].x + 2; xx++)
                for (int yy = list[i].y - 1; yy < list[i].y + 2; yy++)
                    intensity += pixels[xx + yy * width] / 9.0;
            vec.Add((list[i].x, list[i].y, intensity));
        }
        return vec;
    }

    /// <summary>画像を微分する</summary>
    /// <param name="pixels"></param>
    /// <param name="width"></param>
    /// <returns></returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static public double[] Deviate(double[] pixels, int width)
    {
        //画像を上下左右方向に微分する
        var height = pixels.Length / width;
        var pixelsH1 = ArrayPool<double>.Shared.Rent(pixels.Length);
        var pixelsV1 = ArrayPool<double>.Shared.Rent(pixels.Length);
        // 260718Cl: ArrayPool.Rent は前回使用時の内容が残るため、下の 2 ループが書き込まない領域 (pixelsH1 の列 0・pixelsV1 の行 0) を
        //           2 周目で読むとゴミが混入する。旧実装の new double[] (ゼロ初期化) と等価にするため Clear する
        Array.Clear(pixelsH1, 0, pixels.Length);
        Array.Clear(pixelsV1, 0, pixels.Length);
        try
        {
            Parallel.For(0, height - 1, y =>
            {
                for (int x = 0; x < width - 1; x++)
                {
                    int index = y * width + x;
                    pixelsH1[index + 1] = pixels[index + 1] - pixels[index];
                    pixelsV1[index + width] = pixels[index + width] - pixels[index];
                }
            });

            var pixelsResults = new double[pixels.Length];
            Parallel.For(0, height - 1, y =>
              {
                  for (int x = 0; x < width - 1; x++)
                  {
                      int index = y * width + x;
                      pixelsResults[index] = pixelsH1[index + 1] - pixelsH1[index] + pixelsV1[index + width] - pixelsV1[index];
                  }
              });
            return pixelsResults;
        }
        finally
        {
            ArrayPool<double>.Shared.Return(pixelsH1);
            ArrayPool<double>.Shared.Return(pixelsV1);
        }
    }

    /// <summary>画像中からラインプロファイルを取得する</summary>
    /// <param name="pixels">なるべくParallelQuery<(double X, double Y, double Z)>の方がよい</param>
    /// <param name="imageWidth"></param>
    /// <param name="start"></param>
    /// <param name="end"></param>
    /// <param name="width"></param>
    /// <param name="resolution"></param>
    /// <returns></returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static public PointD[] GetLineProfile(IEnumerable<(double X, double Y, double Z)> pixels, PointD start, PointD end, double width, double resolution)
    {
        //基本直線の式 a x + b y = c
        (double a, double b, double c) line = (end.Y - start.Y, start.X - end.X, (end.Y - start.Y) * start.X + (start.X - end.X) * start.Y);

        //候補となるピクセルは、以下の4本の直線(ax+by=c)の内部に存在するはず。
        (double a, double b, double c) parallel1 = (-line.a, -line.b, -line.c - width * Math.Sqrt(line.a * line.a + line.b * line.b));
        (double a, double b, double c) parallel2 = (line.a, line.b, line.c - width * Math.Sqrt(line.a * line.a + line.b * line.b));

        //(double a, double b, double c) normal1 = (-line.b, line.a, -line.b * start.X + line.a * start.Y);
        //(double a, double b, double c) normal2 = (line.b, -line.a, line.b * end.X - line.a * end.Y);

        var pixelsP = pixels is ParallelQuery<(double X, double Y, double Z)> query ? query : pixels.AsParallel();
        var targetPixels = pixelsP.Where(pix =>
        {
            (double X, double Y, double Z) = pix;
            var pts = new (double X, double Y)[] { (X - .5, Y - .5), (X + .5, Y - .5), (X + .5, Y + .5), (X - .5, Y + .5) };
            return pts.Any(p => p.X * parallel1.a + p.Y * parallel1.b >= parallel1.c) && pts.Any(p => p.X * parallel2.a + p.Y * parallel2.b >= parallel2.c);
        }).ToArray();

        var profile = new List<PointD>();
        var profileLength = (end - start).Length;
        var vec = (end - start) / profileLength;
        var center = (start + end) / 2;

        var startX = -(int)(profileLength / 2.0 / resolution + 0.5);
        //260317Cl 変更: Enumerable.Range → ValueEnumerable.Range、不要なToList()を除去
        //return Enumerable.Range(startX, -startX * 2 + 1).ToList().AsParallel().Select(n =>
        // return ValueEnumerable.Range(startX, -startX * 2 + 1).ToArray().AsParallel().Select(n => // 261111Cl 変更前
        return Enumerable.Range(startX, -startX * 2 + 1).ToArray().AsParallel().Select(n => // 261111Cl 変更: ZLinq を外したので標準 LINQ
        {
            var s = center + resolution * (n - 0.5) * vec;
            var e = s + resolution * vec;
            (double a, double b, double c) normal1 = (-line.b, line.a, -line.b * s.X + line.a * s.Y);
            (double a, double b, double c) normal2 = (line.b, -line.a, line.b * e.X - line.a * e.Y);

            double intensity = 0, area = 0;
            foreach ((double x, double y, double z) in targetPixels)
            {
                var pts = new[] { (x - .5, y - .5), (x + .5, y - .5), (x + .5, y + .5), (x - .5, y + .5) };
                pts = Geometry.GetPolygonDividedByLine(pts, normal1.a, normal1.b, normal1.c);
                pts = Geometry.GetPolygonDividedByLine(pts, normal2.a, normal2.b, normal2.c);
                pts = Geometry.GetPolygonDividedByLine(pts, parallel1.a, parallel1.b, parallel1.c);
                pts = Geometry.GetPolygonDividedByLine(pts, parallel2.a, parallel2.b, parallel2.c);
                if (pts.Length > 2)
                {
                    var a = Geometry.GetPolygonalArea(pts);
                    area += a;
                    intensity += z * a;
                }
            }
            return new PointD(n * resolution, area > 0 ? intensity / area : 0);
        }).ToArray();
    }
}
