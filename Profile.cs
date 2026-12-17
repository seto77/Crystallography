// 261217Cl 変更: null 許容の注釈
#region using
using MathNet.Numerics.LinearAlgebra.Double;
using MemoryPack;
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Linq;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Xml.Serialization;
#endregion

namespace Crystallography;

[Serializable]
[MemoryPackable]
public partial class Profile : ICloneable
{
    #region プロパティ、フィールド
    public string? text;

    public List<PointD> Pt=[];
    public List<PointD> Err=[];

    [MemoryPackIgnore]
    public Color Color = Color.Blue;

    public float LineWidth = 1f;

    [MemoryPackIgnore]
    public RectangleD Range
    {
        get
        {
            var (minX, maxX, minY, maxY) = getBounds();
            return new RectangleD(new PointD(minX, minY), new PointD(maxX, maxY));
        }
    }
    [MemoryPackIgnore]
    public double MaxX => getBounds().MaxX;
    [MemoryPackIgnore]
    public double MinX => getBounds().MinX;
    [MemoryPackIgnore]
    public double MaxY => getBounds().MaxY;
    [MemoryPackIgnore]
    public double MinY => getBounds().MinY;

    #endregion

    #region コンストラクタ
    [MemoryPackConstructor]
    public Profile()
    {
        Pt = [];
        Err = [];
    }

    public Profile(IEnumerable<PointD> pt) : this()
    {
        Pt.AddRange(pt);
    }

    public Profile(Color color) : this()
    {
        Color = color;
    }

    public Profile(IEnumerable<PointD> pt, Color color) : this()
    {
        Pt.AddRange(pt);
        Color = color;
    }
    #endregion

    private (double MinX, double MaxX, double MinY, double MaxY) getBounds()
    {
        var points = CollectionsMarshal.AsSpan(Pt); // (260319Ch) LINQ の Min/Max 連打をやめて 1 回走査で求める
        if (points.Length == 0)
            throw new InvalidOperationException("Profile does not contain any points.");

        double minX = points[0].X, maxX = points[0].X, minY = points[0].Y, maxY = points[0].Y;
        for (int i = 1; i < points.Length; i++)
        {
            var pt = points[i];
            if (pt.X < minX) minX = pt.X;
            if (pt.X > maxX) maxX = pt.X;
            if (pt.Y < minY) minY = pt.Y;
            if (pt.Y > maxY) maxY = pt.Y;
        }
        return (minX, maxX, minY, maxY);
    }

    #region クリア、ソート、コピー
    public void Clear()
    {
        // Pt = [];
        // Err = [];
        Pt.Clear(); // (260319Ch) List を再利用して GC を抑える
        Err.Clear(); // (260319Ch) List を再利用して GC を抑える
    }

    public void Sort()
    {
        Pt.Sort();
        Err.Sort();
    }
    public object Clone()
    {
        Profile p = (Profile)this.MemberwiseClone();
        p.Pt = [.. Pt]; // (260319Ch) 点列を複製
        p.Err = [.. Err]; // (260319Ch) 誤差列も複製して共有を避ける
        return p;
    }
    public Profile CopyTo()
    {
        return new Profile
        {
            Pt = [.. Pt], // (260319Ch) 手動ループの代わりにまとめて複製
            Err = [.. Err], // (260319Ch) 手動ループの代わりにまとめて複製
            text = text,
            Color = Color,
            LineWidth = LineWidth
        };
    }
    #endregion

    #region 各種メソッド

    public override string ToString() => text == null ? "" : text.ToString();

    #region GetErr 指定されたxの値に対するerrを返す
    /// <summary>指定されたxの値に対するerrを返す</summary>
    /// <param name="x"></param>
    /// <param name="pointNum"></param>
    /// <param name="order"></param>
    /// <returns></returns>
    public double GetErr(double x)
    {
        //if (Err.Count != Pt.Count)
        if (Err.Count != Pt.Count || Err.Count == 0) // 260718Cl: 空プロファイル (両方 0) がガードを素通りして Err[0] で例外になっていたため空チェック追加 (非空時の挙動は不変)
            return 0;

        //まず点の位置を探す
        if (Err[0].X > x)
            return Err[0].Y;
        else if (Err[^1].X < x)
            return Err[^1].Y;
        else
        {
            for (int i = 0; i < Err.Count - 1; i++)
                if (Err[i].X == x)
                    return Err[i].Y;
                else if (Err[i + 1].X == x)// 261112Cl 追加: x が 2 点目以降の X にちょうど一致したときもその点の値を返す (旧は (i, i+1) の平均を返していた)
                    return Err[i + 1].Y;
                else if (Err[i].X <= x && x <= Err[i + 1].X)
                    return (Err[i].Y + Err[i + 1].Y) / 2;
        }
        return 0;
    }
    #endregion

    #region  GetValue 指定されたxの値に対してorder次関数で補間した値を返す
    /// <summary>指定されたxの値に対してorder次関数で補間した値を返す</summary>
    /// <param name="x"></param>
    /// <param name="pointNum"></param>
    /// <param name="order"></param>
    /// <returns></returns>
    public double GetValue(double x, int pointNum, int order, bool eachside = false)
    {
        if (pointNum == 2 && order == 1)//探索する点数が2, オーダーが1の時は、高速化のため以下のルーチンで
        {
            if (double.IsNaN(x)) return double.NaN;// 261112Cl 追加: NaN は比較がすべて偽になり、下のループを抜けた後に Pt[Count] を読んで例外になっていた
            int pos = 0;//この値と、この値+1の間のindexにxが存在する
            if (x > Pt[Pt.Count * 3 / 4].X)
                pos = Pt.Count * 3 / 4;
            else if (x > Pt[Pt.Count / 2].X)
                pos = Pt.Count / 2;
            else if (x > Pt[Pt.Count / 4].X)
                pos = Pt.Count / 4;

            if (x <= Pt[0].X)
                return (Pt[0].Y - Pt[1].Y) / (Pt[0].X - Pt[1].X) * (x - Pt[1].X) + Pt[1].Y;
            else if (Pt[^1].X < x)
                return (Pt[^2].Y - Pt[^1].Y) / (Pt[^2].X - Pt[^1].X) * (x - Pt[^1].X) + Pt[^1].Y;
            else
                for (; pos < Pt.Count - 1; pos++)
                {
                    if (Pt[pos].X < x && x < Pt[pos + 1].X)
                        return (Pt[pos].Y - Pt[pos + 1].Y) / (Pt[pos].X - Pt[pos + 1].X) * (x - Pt[pos + 1].X) + Pt[pos + 1].Y;
                    else if (Pt[pos + 1].X == x)
                        return Pt[pos + 1].Y;
                }
            return (Pt[pos].Y - Pt[pos + 1].Y) / (Pt[pos].X - Pt[pos + 1].X) * (x - Pt[pos + 1].X) + Pt[pos + 1].Y;
        }

        return GetValues([x], pointNum, order, eachside, false)[0];
    }

    /// <summary>261124Cl 追加 (PDIndexer の査読 C-24): 複数の X について GetValue(x, 2, 1) と GetErr(x) の値を返す。
    /// Pt・Err の X がそれぞれ狭義単調増加なら二分探索 (O(log N))、そうでなければ従来の探索を使う (値の規則は同じ)。
    /// 昇順の確認はそれぞれ 1 回だけ。PDIndexer の複数プロファイルの平均 (各点で 2 回の線形探索で O(PN²)) から呼ぶための入口</summary>
    public (double[] Values, double[] Errors) GetValuesAndErrors(double[] xs)
    {
        bool sortedPt = isStrictlyAscendingX(Pt), sortedErr = isStrictlyAscendingX(Err);
        var values = new double[xs.Length];
        var errors = new double[xs.Length];
        // 261124Cl (codex2 の査読): 0 点は NaN、1 点は定数 (GetValues と同じ)。誤差も 1 点ならその σ、無ければ NaN (旧 GetValue は範囲外参照、GetErr は 0 を返した)
        if (Pt.Count <= 1 || Err.Count <= 1)
        {
            Array.Fill(values, Pt.Count == 0 ? double.NaN : Pt.Count == 1 ? Pt[0].Y : double.NaN);
            if (Pt.Count > 1) for (int i = 0; i < xs.Length; i++) values[i] = sortedPt ? getValue21Sorted(xs[i]) : GetValue(xs[i], 2, 1);
            Array.Fill(errors, Err.Count == 1 ? Err[0].Y : double.NaN);
            if (Err.Count > 1) for (int i = 0; i < xs.Length; i++) errors[i] = sortedErr ? getErrSorted(xs[i]) : GetErr(xs[i]);
            return (values, errors);
        }
        for (int i = 0; i < xs.Length; i++)
        {
            values[i] = sortedPt ? getValue21Sorted(xs[i]) : GetValue(xs[i], 2, 1);
            errors[i] = sortedErr ? getErrSorted(xs[i]) : GetErr(xs[i]);
        }
        return (values, errors);
    }

    /// <summary>261111Cl 追加: list の X が狭義単調増加 (NaN を含まない) なら true。getValue21Sorted / getErrSorted を使ってよいかの判定</summary>
    internal static bool isStrictlyAscendingX(List<PointD> list)
    {
        var s = CollectionsMarshal.AsSpan(list);
        for (int i = 1; i < s.Length; i++)
            if (!(s[i - 1].X < s[i].X))
                return false;
        return true;
    }

    /// <summary>261111Cl 追加: GetValue(x, 2, 1) と同じ値を二分探索で返す。Pt の X が狭義単調増加 (isStrictlyAscendingX) のときだけ呼ぶこと。
    /// 狭義単調増加なら、旧の線形探索が止まる位置は「X ≥ x となる最初の点の 1 つ手前」と一致する (== 一致なら Pt[pos+1].Y を返すのも同じ)。
    /// x が NaN、または点が 2 つ未満のときは旧の GetValue に回す (旧と同じ例外・値)</summary>
    internal double getValue21Sorted(double x)
    {
        if (double.IsNaN(x) || Pt.Count < 2)
            return GetValue(x, 2, 1);
        var p = CollectionsMarshal.AsSpan(Pt);
        if (x <= p[0].X)
            return (p[0].Y - p[1].Y) / (p[0].X - p[1].X) * (x - p[1].X) + p[1].Y;
        else if (p[^1].X < x)
            return (p[^2].Y - p[^1].Y) / (p[^2].X - p[^1].X) * (x - p[^1].X) + p[^1].Y;
        // ここでは p[0].X < x <= p[^1].X。X ≥ x となる最初の添字 lo (1 ≤ lo ≤ Count-1) を探す
        int lo = 1, hi = p.Length - 1;
        while (lo < hi)
        {
            int mid = (lo + hi) >>> 1;
            if (p[mid].X < x) lo = mid + 1;
            else hi = mid;
        }
        int pos = lo - 1;
        if (x < p[pos + 1].X)
            return (p[pos].Y - p[pos + 1].Y) / (p[pos].X - p[pos + 1].X) * (x - p[pos + 1].X) + p[pos + 1].Y;
        else // p[pos + 1].X == x
            return p[pos + 1].Y;
    }

    /// <summary>261111Cl 追加: GetErr(x) と同じ値を二分探索で返す。Err の X が狭義単調増加 (isStrictlyAscendingX) のときだけ呼ぶこと。
    /// (261112Cl 変更: 旧の線形探索は x が Err[k].X (k ≥ 1) に一致しても (k-1, k) の平均を返していたが、GetErr とともに、その点の値を返すように直した)
    /// x が NaN、点が 2 つ未満、または Err と Pt の点数が違うときは旧の GetErr に回す</summary>
    internal double getErrSorted(double x)
    {
        if (double.IsNaN(x) || Err.Count < 2 || Err.Count != Pt.Count)
            return GetErr(x);
        var e = CollectionsMarshal.AsSpan(Err);
        if (e[0].X > x)
            return e[0].Y;
        else if (e[^1].X < x)
            return e[^1].Y;
        if (e[0].X == x)
            return e[0].Y;
        // ここでは e[0].X < x <= e[^1].X。X ≥ x となる最初の添字 lo (1 ≤ lo ≤ Count-1) を探す
        int lo = 1, hi = e.Length - 1;
        while (lo < hi)
        {
            int mid = (lo + hi) >>> 1;
            if (e[mid].X < x) lo = mid + 1;
            else hi = mid;
        }
        if (e[lo].X == x) return e[lo].Y;// 261112Cl 追加: GetErr の修正に合わせ、X にちょうど一致したらその点の値
        return (e[lo - 1].Y + e[lo].Y) / 2;
    }
    #endregion

    #region GetValues　指定されたxの値に対してorder次関数で補間した値を返す
    /// <summary>指定されたxの値に対してorder次関数で補間した値を返す</summary>
    /// <param name="x"></param>
    /// <param name="pointNum">探索する点数</param>
    /// <param name="order">フィッティングする次数</param>
    /// <param name="eachside">両サイドでなるべく均等な点数を採用</param>
    /// <param name="shareSameFunction"></param>
    /// <returns></returns>
    public double[] GetValues(double[] x, int pointNum, int order, bool eachside = false, bool shareSameFunction = false)
    {
        if (pointNum < 2) pointNum = 2;
        if (order > pointNum - 1) order = pointNum - 1;
        double[] value = new double[x.Length];
        // 261124Cl 追加 (PDIndexer の査読 C-14): 点が 0 なら補間できない (下の Pt[0] で例外になっていた)。1 点なら定数
        if (Pt.Count == 0) { Array.Fill(value, double.NaN); return value; }
        if (Pt.Count == 1) { Array.Fill(value, Pt[0].Y); return value; }

        /*   var srcPts = new List<List<PointD>>(); //Xに同じ値が含まれている場合(吸収端のような不連続なプロファイル)を考慮して、分離しておく
           for (int i=0; i< Pt.Count; i++)
           {
               var temp = new List<PointD>();
               for (int j = i; j < Pt.Count; j++)
                   if (j == 0 || Pt[j - 1].X != Pt[j].X)
                       temp.Add(Pt[j]);
                   else
                       break;
           }
           */

        samples: // (261106Ch) 一致したサンプルは外側の次の反復へ進む。
        for (int n = 0; n < x.Length; n++)
        {
            // bool flag = true; // (261106Ch) 旧: 補間の要否をフラグで伝播。
            //まず点の位置を探す
            int position = 0;//この値と この値+1の間のindexにxが存在する
            if (Pt[0].X > x[n])
                position = -1;
            else if (Pt[^1].X < x[n])
                position = Pt.Count - 1;
            else
                for (int i = 0; i < Pt.Count - 1; i++)
                    if (Pt[i + 1].X == x[n])
                    {
                        value[n] = Pt[i + 1].Y;
                        // flag = false; // (261106Ch) 旧コード
                        // break;
                        continue samples; // (261106Ch) 補間を省き、次のサンプルへ。
                    }
                    else if (Pt[i].X <= x[n] && x[n] <= Pt[i + 1].X)
                    {
                        position = i;
                        break;
                    }
            // if (flag) // (261106Ch) 旧: 以下の補間処理を一段囲んでいた。
            // {
            //次に、この点から前後にPointNumだけ近い点を探す
            var pt = new List<PointD>();

            if (eachside)//両側でなるべく均等な点数がほしいとき
            {
                int i = 1;
                //while (pt.Count < pointNum) // 261124Cl 変更前: 点が足りないと左右とも範囲外になっても終わらなかった (C-14)
                while (pt.Count < pointNum && (position - i + 1 >= 0 || position + i < Pt.Count)) // 261124Cl 変更: 両側を使い切ったら止める
                {
                    if (position - i + 1 >= 0)
                        pt.Add(Pt[position - i + 1]);
                    if (position + i < Pt.Count)
                        pt.Add(Pt[position + i]);
                    i++;
                }
            }
            else//とにかく近い点を見つけるとき
            {
                for (int i = Math.Max(position - pointNum, 0); i < Math.Min(position + pointNum + 1, Pt.Count); i++)
                    pt.Add(Pt[i]);
                while (pt.Count > pointNum)
                    pt.RemoveAt(Math.Abs(pt[0].X - x[n]) > Math.Abs(pt[^1].X - x[n]) ? 0 : pt.Count - 1);
            }

            if (pt.Count < pointNum)
            {
                pointNum = pt.Count;
                if (order > pointNum - 1)
                    order = pointNum - 1;
            }
            if (pt.Count == 1) { value[n] = pt[0].Y; continue; } // 261124Cl 追加: 1 点しか集まらなければ定数 (下の座標の正規化が 1/0 になる)

            //計算精度のため、xの範囲を1から+2に変換する 式は X = c1 x + c2;
            double c1 = 1.0 / (pt[^1].X - pt[0].X);
            double c2 = 1 - pt[0].X * c1;

            var m = new DenseMatrix(pointNum, order + 1);
            var y = new DenseMatrix(pointNum, 1);
            for (int j = 0; j < pointNum; j++)
            {
                y[j, 0] = pt[j].Y;
                for (int i = 0; i < order + 1; i++)
                    m[j, i] = Math.Pow(c1 * pt[j].X + c2, i);
            }

            var a = (m.TransposeThisAndMultiply(m)).Inverse() * m.TransposeThisAndMultiply(y);
            if (a == null || a.ColumnCount == 0)
                value[n] = pt[position >= 0 ? position : 0].Y;
            else
            {
                if (shareSameFunction)
                {
                    for (int i = 0; i < value.Length; i++)
                        for (int j = 0; j < order + 1; j++)
                            value[i] += a[j, 0] * Math.Pow(c1 * x[i] + c2, j);
                    return value;
                }
                value[n] = 0;
                for (int j = 0; j < order + 1; j++)
                    value[n] += a[j, 0] * Math.Pow(c1 * x[n] + c2, j);
            }
            // } // (261106Ch) 旧 if (flag) の終端
        }
        return value;
    }
    #endregion

    #region SmoothingSavitzkyGolay():  Savitzky and Golay Smoothingの結果を返す
    /// <summary>Savitzky and Golay Smoothingの結果を返す</summary>
    /// <param name="m"></param>
    /// <param name="n"></param>
    /// <returns></returns>
    public Profile SmoothingSavitzkyGolay(int m, int n)
    {
        Profile p = Smoothing.SavitzkyGolay(this, m, n);
        p.Color = this.Color;
        p.text = this.text;
        return p;
    }
    #endregion

    #region Differential: n階微分の結果をかえす
    /// <summary>n階微分の結果をかえす</summary>
    /// <param name="n"></param>
    /// <returns></returns>
    public Profile Differential(int n)
    {
        Profile p = new Profile();
        p.Color = this.Color;
        p.text = this.text;
        if (n < 1)
            return p;
        else
        {
            for (int i = 0; i < Pt.Count - 1; i++)
            {
                if (double.IsInfinity((Pt[i + 1].Y - Pt[i].Y) / (Pt[i + 1].X - Pt[i].X)) || double.IsNaN((Pt[i + 1].Y - Pt[i].Y) / (Pt[i + 1].X - Pt[i].X)))
                    p.Pt.Add(new PointD((Pt[i].X + Pt[i + 1].X) / 2.0, 0));
                else
                    p.Pt.Add(new PointD((Pt[i].X + Pt[i + 1].X) / 2.0, (Pt[i + 1].Y - Pt[i].Y) / (Pt[i + 1].X - Pt[i].X)));
            }
            if (n == 1)
                return p;
            else
                return p.Differential(n - 1);
        }
    }
    #endregion

    public PointD[][] GetPointsWithinRectangle(RectangleD rect) => Geometry.GetPointsWithinRectangle(this.Pt, rect);

    #region ToGSAS: GSAS形式に変換する
    /// <summary>GSAS形式に変換</summary>
    /// <param name="name"></param>
    /// <param name="profile"></param>
    /// <param name="axis"></param>
    /// <returns></returns>
    public static string[] ToGSAS(string name, Profile profile, HorizontalAxis axis)
    {
        var sb = new List<string>();
        double div = axis == HorizontalAxis.NeutronTOF ? 1 : 100;

        //一行目
        sb.Add(name);

        // 261124Cl 変更前 (PDIndexer の査読 C-11): 2 点未満で Pt[1] の例外、現在のカルチャで書いていた、g12 を先頭 11 文字で切って指数を失っていた
        ////二行目
        //var ptCount = profile.Pt.Count;
        //var startAngle = profile.Pt[0].X * div;
        //var stepAngle = (profile.Pt[1].X - profile.Pt[0].X) * div;
        //sb.Add($"BANK 1 {ptCount} {ptCount} CONST {startAngle:f2} {stepAngle:f2} 0 0 FXYE");

        ////errが有効なデータかどうかを判定
        //bool validErr = true;
        //if (profile.Err != null && profile.Err.Count == profile.Pt.Count)
        //{
        //    for (int i = 0; i < ptCount; i++)
        //        if (profile.Err[i].IsNaN)
        //            validErr = false;
        //}
        //else
        //    validErr = false;

        //for (int i = 0; i < ptCount; i++)
        //{
        //    var value = new string[3];
        //    value[0] = (profile.Pt[i].X * div).ToString("g12");
        //    value[1] = profile.Pt[i].Y.ToString("g12");
        //    if (validErr)
        //        value[2] = profile.Err[i].Y.ToString("g12");
        //    else
        //        value[2] = Math.Sqrt(profile.Pt[i].Y).ToString("g12");

        //    var y = profile.Pt[i].Y.ToString("g7");

        //    for (int j = 0; j < value.Length; j++)
        //    {
        //        if (value[j].Length > 11)
        //            value[j] = value[j][..11];
        //        if (value[j].EndsWith("."))
        //            value[j] = " " + y[..10];
        //        while (value[j].Length < 11)
        //            value[j] = " " + value[j];
        //    }
        //    sb.Add($" {value[0]} {value[1]} {value[2]}");
        //}
        // 261124Cl 変更: PDIndexer の専用ライター (FormMain の GSAS 保存) と同じ書式。角度は度で受けて ×100 (センチ度)、TOF は ×1 のまま
        if (profile.Pt.Count < 2) throw new ArgumentException("GSAS output needs at least two points.", nameof(profile));
        var inv = System.Globalization.CultureInfo.InvariantCulture;
        var ptCount = profile.Pt.Count;
        var startAngle = profile.Pt[0].X * div;
        var stepAngle = (profile.Pt[1].X - profile.Pt[0].X) * div;
        sb.Add(string.Create(inv, $"BANK 1 {ptCount} {ptCount} CONST {startAngle:f2} {stepAngle:f2} 0 0 FXYE"));
        //bool validErr = profile.Err != null && profile.Err.Count == ptCount && !profile.Err.Any(e => e.IsNaN); // 261124Cl 変更前: 1 点でも NaN なら全点を √I にしていた
        // 261124Cl 変更 (作者の決定 2026-11-24): σ が欠けた (NaN・有限でない) 行だけ √I で補い、測った σ は残す
        bool validErr = profile.Err != null && profile.Err.Count == ptCount;
        // 11 文字に収まるまで有効桁を下げる (指数と符号は保つ)
        string field(double v)
        {
            for (int digits = 15; digits > 1; digits--)
            {
                var t = v.ToString("G" + digits, inv);
                if (t.Length <= 11) return t.PadLeft(11);
            }
            return v.ToString("0E+0", inv).PadLeft(11);
        }
        for (int i = 0; i < ptCount; i++)
        {
            var err = validErr && double.IsFinite(profile.Err![i].Y) ? profile.Err[i].Y : Math.Sqrt(profile.Pt[i].Y); // 261124Cl: 行ごとに判定
            sb.Add($" {field(profile.Pt[i].X * div)} {field(profile.Pt[i].Y)} {field(err)}");
        }

        return [.. sb];
    }
    #endregion

    #endregion
}

#region 各種列挙
/// <summary>横軸の種類 (Angle, d, WaveNumber, Length, EnergyXray, EnergyElectron, EnergyNeutron, NeutronTOF, none)</summary>
[Serializable]
public enum HorizontalAxis { Angle, d, WaveNumber, Length, EnergyXray, EnergyElectron, EnergyNeutron, NeutronTOF, None }

/// <summary>波の種類 (Xray, Electron, Neutron, None)</summary>
[Serializable]
public enum WaveSource { Xray, Electron, Neutron, None }

/// <summary>波の色 (Monochrome, FlatWhite, CustomWhite, None)</summary>
[Serializable]
public enum WaveColor { Monochrome, FlatWhite, CustomWhite, None }

/// <summary>プロファイルモード (Concentric, Radial)</summary>
[Serializable]
public enum DiffractionProfileMode { Concentric, Radial }

/// <summary>バックグランドモード (BSplineCurve, ReferrenceProfile)</summary>
[Serializable]
public enum BackgroundMode { BSplineCurve, ReferrenceProfile }

#endregion

//[Serializable]
[MemoryPackable]
public partial class DiffractionProfile2 : ICloneable
{
    public static byte ID => 2;

    #region マスク関連ここから
    [Serializable]
    [MemoryPackable]
    public partial class MaskingRange
    {
        public double[] X = new double[2];

        [MemoryPackConstructor]
        public MaskingRange() => X[0] = X[1] = 0;

        public MaskingRange(double x1, double x2)
        {
            X[0] = x1;
            X[1] = x2;
        }
        
        [MemoryPackIgnore]
        public double Maximum => Math.Max(X[0], X[1]);
        
        [MemoryPackIgnore]
        public double Minimum => Math.Min(X[0], X[1]);
        
        public override string ToString()
            => X[0] < X[1] ? $"{X[0]:g8} - {X[1]:g8}" : $"{X[1]:g8} - {X[0]:g8}";

    }

    public List<MaskingRange> maskingRanges = [];

    public bool SortMaskRanges()
    {
        bool flag = false;
        for (int i = 0; i < maskingRanges.Count - 1; i++)
            if (Math.Max(maskingRanges[i].X[0], maskingRanges[i].X[1]) > Math.Min(maskingRanges[i + 1].X[0], maskingRanges[i + 1].X[1]))
                flag = true;

        if (flag)
        {
            List<double> temp = [];
            for (int i = 0; i < maskingRanges.Count; i++)
            {
                temp.Add(maskingRanges[i].X[0]);
                temp.Add(maskingRanges[i].X[1]);
            }
            temp.Sort();
            for (int i = 0; i < maskingRanges.Count; i++)
            {
                if (maskingRanges[i].X[0] != temp[i * 2]) maskingRanges[i].X[0] = temp[i * 2];
                if (maskingRanges[i].X[1] != temp[i * 2 + 1]) maskingRanges[i].X[1] = temp[i * 2 + 1];
            }
        }
        return flag;
    }

    public void SetMaskRange(int[] index, double x)
    {
        if (index != null && index.Length == 2 && index[0] >= 0 && index[0] < maskingRanges.Count && index[1] >= 0 && index[1] < 2)
            maskingRanges[index[0]].X[index[1]] = x;
    }

    public void DeleteMaskRange(int index)
    {
        // if (maskingRanges.Count < index)
        if (0 <= index && index < maskingRanges.Count) // (260319Ch) 範囲内のときだけ削除する
            maskingRanges.RemoveAt(index);
    }

    private int interpolationOrder = 2;

    public int InterpolationOrder
    {
        set
        {
            if (value > 0)
            {
                interpolationOrder = value;
            }
        }
        get => interpolationOrder;
    }

    private int interpolationPoints = 20;

    public int InterpolationPoints
    {
        set
        {
            if (value > 0)
            {
                interpolationPoints = value;
            }
        }
        get => interpolationPoints;
    }

    public bool DoesMaskAndInterpolate = false;
    #endregion

    public object Clone()
    {
        var dp = (DiffractionProfile2)MemberwiseClone();
        dp.SourceProfile = (Profile)SourceProfile.Clone();
        dp.Profile = (Profile)Profile.Clone();
        dp.InterpolatedProfile = (Profile)InterpolatedProfile.Clone();
        dp.SmoothedProfile = (Profile)SmoothedProfile.Clone();
        dp.Kalpha2RemovedProfile = (Profile)Kalpha2RemovedProfile.Clone();
        dp.ConvertedProfile = (Profile)ConvertedProfile.Clone();
        dp.BackgroundProfile = (Profile)BackgroundProfile.Clone();
        return dp;
    }

    #region プロパティ

    #region プロファイル

    /// <summary>ソースプロファイル ()</summary>
    public Profile SourceProfile;

    public PointD[] BgPoints = [];

    /// <summary>軸変換後のプロファイル. SetConvertedProfile()を呼び出すことで生成される.</summary>
    [XmlIgnore]
    public Profile ConvertedProfile;

    /// <summary>補完されたプロファイル. ConvertedProfileの後に生成される。</summary>
    [XmlIgnore]
    public Profile InterpolatedProfile;

    /// <summary>スムージングされたプロファイル. InterpolatedProfileの後に生成される.</summary>
    [XmlIgnore]
    public Profile SmoothedProfile;

    /// <summary>Kalpha2除去がされたプロファイル. SmoothedProfileの後に生成される.</summary>
    [XmlIgnore]
    public Profile Kalpha2RemovedProfile;

    /// <summary>バックグランドプロファイル. Kalpha2RemovedProfileの後に生成される.</summary>
    [XmlIgnore]
    public Profile BackgroundProfile;

    /// <summary>最終プロファイル. Kalpha2RemovedProfileの後に生成される.</summary>
    [XmlIgnore]
    public Profile Profile;
    #endregion

    /// <summary>プロファイルモード</summary>
    public DiffractionProfileMode Mode = DiffractionProfileMode.Concentric;

    /// <summary>ソースプロファイルに関するプロパティ</summary>
    public HorizontalAxisProperty SrcProperty;

    /// <summary>最終プロファイルのプロパティ</summary>
    public HorizontalAxisProperty DstProperty;

    #region ノーマライズ関連
    /// <summary>強度のノーマライズをするかどうか</summary>
    public bool DoesNormarizeIntensity = false;

    /// <summary>縦軸にかける係数</summary>
    public double NormarizeRangeStart = 0;

    public double NormarizeRangeEnd = 180;
    public bool NormarizeAsAverage = true;
    public double NormarizeIntensity = 1000;
    #endregion

    #region スムージング関連
    public bool DoesSmoothing = false;

    public int SazitkyGorayM = 3, SazitkyGorayN = 3;
    #endregion

    #region 2θシフト
    public bool DoesTwoThetaOffset = false;

    public double TwoThetaOffsetCoeff0 = 0, TwoThetaOffsetCoeff1 = 0, TwoThetaOffsetCoeff2 = 0;
    #endregion

    #region Kalpha2除去
    //Kalpha2除去ここから
    public bool DoesRemoveKalpha2 = false;
    /// <summary>261124Cl 追加: Kα2 の除去を求められたが、表示軸が測定波長の 2θ (度) でないため除去しなかったとき true (アプリが「この軸では除去できない」と示すため)</summary>
    [System.Xml.Serialization.XmlIgnore]
    [MemoryPackIgnore] // 261124Cl (codex2 の査読): 転送の並びに入れない (IPAnalyzer と PDIndexer の片方だけ更新すると転送が壊れるため)
    public bool Kalpha2RemovalSkipped { get; private set; }

    public double Kalpha1 = 0, Kalpha2 = 0;
    #endregion

    #region シフト
    //shift関連
    public bool IsShiftX = false;

    public double ShiftX = 0;
    #endregion

    #region FFT
    //FFT関連
    public bool DoesBandpassFilter = false;

    public bool DoesLowPath = false, DoesHighPath = false;
    public double LowPathLimit = double.NaN, HighPathLimit = double.NaN;
    #endregion

    /// <summary>count per second モードかどうか</summary>
    public bool IsCPS = true;

    /// <summary>露出時間</summary>
    public double ExposureTime = 1;

    /// <summary>縦軸をログスケールにするかどうか</summary>
    public bool IsLogIntensity = false;

    //描画線の設定
    public float LineWidth = 1f;

    public int? ColorARGB;

    #region /バックグランド設定関連
    public int BgPointsNumber = 15;

    public bool SubtractBackground = false;
    public BackgroundMode BgMode = BackgroundMode.BSplineCurve;
    public Profile? BackgroundReferrenceProfile = null;
    public double BackgroundReferrenceScale = 1;
    #endregion

    public string? Name;

    public string? Comment { get; set; }

    public bool IsLPOmain = false;
    public bool IsLPOchild = false;

    #region イメージ関連
    public double[]? ImageArray = null;
    public double ImageScale = 0;
    public int ImageWidth = 0, ImageHeight = 0;
    #endregion

    public override string? ToString() => Name;

    #endregion

    #region コンストラクタ
    public DiffractionProfile2()
    {
        BgPoints = [];

        SourceProfile = new Profile();
        ConvertedProfile = new Profile();
        SmoothedProfile = new Profile();
        Kalpha2RemovedProfile = new Profile();
        InterpolatedProfile = new Profile();
        Profile = new Profile();
        BackgroundProfile = new Profile();
        SrcProperty.AxisMode = HorizontalAxis.Angle;

        SrcProperty.WaveSource = WaveSource.Xray;

        SrcProperty.XrayElementNumber = 0;
        SrcProperty.XrayLine = XrayLine.Ka1;

        SrcProperty.ElectronAccVolatage = 200;

        ColorARGB = null;
    }
    #endregion

    public void CopyParameter(DiffractionProfile2 defaultDP)
    {
        DoesSmoothing = defaultDP.DoesSmoothing;
        SazitkyGorayM = defaultDP.SazitkyGorayM;
        SazitkyGorayN = defaultDP.SazitkyGorayN;
        SubtractBackground = defaultDP.SubtractBackground;
    }

    #region バックグラウンド制御点の追加/削除
    /// <summary>クライアント座標のptを受取り、オリジナル座標に変換して追加する</summary>
    /// <param name="pt"></param>
    public void AddBgPoints(PointD pt)
    {
        var profile = new Profile(BgPoints);

        PointD newPt = ConvertDestToSrc(pt);
        if (!double.IsNaN(newPt.X) && !double.IsInfinity(newPt.X))
            profile.Pt.Add(newPt);
        profile.Sort();
        BgPoints = [.. profile.Pt];
    }

    public void DeleteBgPoints(int index)
    {
        var profile = new Profile(BgPoints);
        profile.Pt.RemoveAt(index);
        BgPoints = [.. profile.Pt];
    }
    #endregion

    /// <summary>横軸条件はそのままで、縦軸ノーマライズを施しOriginalProfileからConvertedProfileを生成する。</summary>
    public void SetConvertedProfile()
    {
        SetConvertedProfile(DstProperty);
    }

    #region 一連の変換 SourceProfile => MaskingProfile => SmoothingProfile =>  Kalpha2RemovedProfile => BackgroundProfile & Profile

    /// <summary>横軸変換および縦軸ノーマライズを施しOriginalProfileからConvertedProfileを生成する。最後にSetMaskingProfile()を実行する.</summary>
    public void SetConvertedProfile(HorizontalAxisProperty property)
    {
        if (SourceProfile == null)
            return;

        DstProperty = property;

        ConvertedProfile.Clear();

        //PointD[] pt = ConvertSrcToDest([.. SourceProfile.Pt]); // 261124Cl 変更前: 強度と誤差を別々に変換・除外・並べ替えしていた (PDIndexer の査読 C-21)。
        //PointD[] err = ConvertSrcToDest([.. SourceProfile.Err]); //  対数では σ にも log10 が掛かり、片方だけ除かれた点で対応がずれた
        // 261124Cl 変更: 強度と誤差が同じ X で対になっているときは一組として変換する。そうでなければ従来どおり別々に
        bool paired = SourceProfile.Err.Count > 0 && SourceProfile.Err.Count == SourceProfile.Pt.Count; // X が違う行は convertPairedSrcToDest で σ を NaN にする (codex2 の査読)
        PointD[] pt, err;
        if (paired)
            (pt, err) = convertPairedSrcToDest();
        else
        {
            // pt = ConvertSrcToDest([.. SourceProfile.Pt]); // 261201Cl 変更前
            // err = ConvertSrcToDest([.. SourceProfile.Err]);
            pt = toDest([.. SourceProfile.Pt], convertMeasuredX([.. SourceProfile.Pt.Select(q => q.X)])); // 261201Cl 変更: 2θ の補正は、換算の前に元の軸で。X の換算は対の経路・ConvertSourceX と共用
            err = toDest([.. SourceProfile.Err], convertMeasuredX([.. SourceProfile.Err.Select(q => q.X)]));
        }

        // 261201Cl 変更前 (7 行): IsShiftX のとき、ここで pt・err の X に ShiftX を足していた。今は convertMeasuredX の最後で足し、有限でなくなった点は強度と誤差の組で除く
        // 261201Cl 変更前 (13 行): DoesTwoThetaOffset かつ表示の軸が 2θ のとき、換算とシフトの後の表示の数値に、単位も波長も見ずに補正の式 (測定した波長の度の式) を足していた。
        //  ラジアンでは +1 rad、センチ度では +0.01°、別の波長では換算した後の角度に +1°、d・q では補正が効かなかった (PDIndexer の便り r3)。今は correctTwoTheta で換算の前に補正する

        //ここまで

        //ConvertedProfile.Pt.AddRange(pt); // 261124Cl 変更前: 強度と誤差を別々に並べ替えていた
        //ConvertedProfile.Err.AddRange(err);
        //
        //ConvertedProfile.Sort();//ここまでプロファイルソートを完了
        if (paired) // 261124Cl 変更: 対のときは X の順に組のまま並べる
        {
            var order = Enumerable.Range(0, pt.Length).OrderBy(i => pt[i].X).ToArray();
            ConvertedProfile.Pt.AddRange(order.Select(i => pt[i]));
            ConvertedProfile.Err.AddRange(order.Select(i => err[i]));
        }
        else
        {
            ConvertedProfile.Pt.AddRange(pt);
            ConvertedProfile.Err.AddRange(err);
            ConvertedProfile.Sort();//ここまでプロファイルソートを完了
        }

        SetMaskingProfile();
    }

    /// <summary>Maskされた領域を補完し、ConvertedProfileからInterpolatedProfileを作成する. 最後にSetSmoothingProfile()を実行する。</summary>
    public void SetMaskingProfile()
    {
        InterpolatedProfile.Clear();
        //for (int i = 0; i < ConvertedProfile.Pt.Count; i++)
        //    InterpolatedProfile.Pt.Add(ConvertedProfile.Pt[i]);
        //for (int i = 0; i < ConvertedProfile.Err.Count; i++)
        //    InterpolatedProfile.Err.Add(ConvertedProfile.Err[i]);
        InterpolatedProfile.Pt.AddRange(ConvertedProfile.Pt); // 261111Cl 変更: 1 要素ずつの Add → AddRange
        InterpolatedProfile.Err.AddRange(ConvertedProfile.Err); // 261111Cl 変更

        if (DoesMaskAndInterpolate && maskingRanges.Count > 0)
        {
            var x = new List<List<double>>();
            for (int i = 0; i < maskingRanges.Count; i++)
            {
                x.Add([]);
                //for (int j = 0; j < InterpolatedProfile.Pt.Count && InterpolatedProfile.Pt[j].X < maskingRanges[i].Maximum; j++)
                //    if (InterpolatedProfile.Pt[j].X > maskingRanges[i].Minimum)
                //    {
                //        x[i].Add(InterpolatedProfile.Pt[j].X);
                //        InterpolatedProfile.Pt.RemoveAt(j);
                //        j--;
                //    }
                // 261111Cl 変更: RemoveAt(j--) の O(N²) をやめ、1 回の走査で詰め直す。旧と同じく、先頭から X < Maximum が続く範囲 [0, stop) だけを見て、
                // その中で X > Minimum の点を (順序を保って) 取り除き X を記録する
                var pts = InterpolatedProfile.Pt;
                double max = maskingRanges[i].Maximum, min = maskingRanges[i].Minimum;
                int stop = 0;
                while (stop < pts.Count && pts[stop].X < max)
                    stop++;
                int w = 0;
                for (int r = 0; r < stop; r++)
                {
                    var p = pts[r];
                    if (p.X > min)
                        x[i].Add(p.X);
                    else
                        pts[w++] = p;
                }
                pts.RemoveRange(w, stop - w);
            }
            // 261124Cl 追加 (C-14): マスクが全点を覆って補間に使える点が残らないときは、補間せずマスクを掛けない (元の点のまま)
            if (InterpolatedProfile.Pt.Count == 0)
                InterpolatedProfile.Pt.AddRange(ConvertedProfile.Pt);
            else
            {
            var y = new List<List<double>>();
            for (int i = 0; i < x.Count; i++)
            {
                y.Add([]);
                y[i].AddRange(InterpolatedProfile.GetValues([.. x[i]], InterpolationPoints * 2, InterpolationOrder, true, true));
            }
            for (int i = 0; i < x.Count; i++)
                for (int j = 0; j < x[i].Count; j++)
                    InterpolatedProfile.Pt.Add(new PointD(x[i][j], y[i][j]));
            } // 261124Cl
            //InterpolatedProfile.Sort(); // 261124Cl 変更前 (codex2 の査読): 強度と誤差を別々に X・Y の順で並べるので、同じ X の (I, σ) の組が入れ替わった
            InterpolatedProfile.Pt = [.. InterpolatedProfile.Pt.OrderBy(q => q.X)]; // 261124Cl 変更: X だけで安定に並べ、対を保つ
            InterpolatedProfile.Err = [.. InterpolatedProfile.Err.OrderBy(q => q.X)];
        }
        SetSmoothingProfile();
    }

    /// <summary>スムージングとFFTを施しInterpolatedProfileからSmoothedProfileを作成する。最後にSetKalpha2RemovedProfile()を実行する。</summary>
    public void SetSmoothingProfile()
    {
        SmoothedProfile.Clear();
        //スムージング処理
        if (DoesSmoothing)
            SmoothedProfile = Smoothing.SavitzkyGolay(InterpolatedProfile, SazitkyGorayM, SazitkyGorayN);
        else
            //for (int i = 0; i < InterpolatedProfile.Pt.Count; i++)
            //    SmoothedProfile.Pt.Add(InterpolatedProfile.Pt[i]);
            SmoothedProfile.Pt.AddRange(InterpolatedProfile.Pt); // 261111Cl 変更: 1 要素ずつの Add → AddRange

        //for (int i = 0; i < InterpolatedProfile.Err.Count; i++)
        //    SmoothedProfile.Err.Add(InterpolatedProfile.Err[i]);
        SmoothedProfile.Err.Clear(); // 261124Cl 追加 (codex2 の査読): 点が少ないと SavitzkyGolay が誤差込みの複製を返すので、下で二重に入っていた
        SmoothedProfile.Err.AddRange(InterpolatedProfile.Err); // 261111Cl 変更

        if (DoesBandpassFilter && SmoothedProfile.Pt.Count > 2)
        {
            Complex[] src = new Complex[SmoothedProfile.Pt.Count];
            for (int i = 0; i < src.Length; i++)
                src[i] = new Complex(SmoothedProfile.Pt[i].Y, 0);

            Complex[] fft = Fourier.FFT(src, FourierDirectionEnum.Forward);
            double center = fft.Length / 2.0;
            double unit = SmoothedProfile.Pt[1].X - SmoothedProfile.Pt[0].X;

            if (DoesHighPath && HighPathLimit > 0)//特定の周波数以下をカットする
            {
                double length = HighPathLimit * src.Length * unit;
                for (int i = 1; i < center; i++)
                    if (i < length / 2)
                        fft[i] *= 0;
                    else if (i < length)
                        fft[i] *= (i - length / 2) / (length / 2);
            }

            if (DoesLowPath && LowPathLimit > 0)//特定の周波数以上をカットする
            {
                double length = LowPathLimit * src.Length * unit;
                for (int i = 0; i < center; i++)
                    if (i > length * 2)
                        fft[i] *= 0;
                    else if (i > length)
                        fft[i] *= 1 - (i - length) / length;
            }

            for (int i = (int)(center + 1); i < src.Length; i++)
            {
                fft[i] = Complex.Conjugate(fft[src.Length - i]);
            }
            src = Fourier.FFT(fft, FourierDirectionEnum.Inverse);

            for (int i = 1; i < src.Length; i++)
            {
                // SmoothedProfile.Pt[i].Y = src[i].Magnitude;
                SmoothedProfile.Pt[i] = new PointD(SmoothedProfile.Pt[i].X, src[i].Magnitude);
            }
        }
        SetKalpha2RemovedProfile();
    }

    /// <summary>Kalpha2を除去する。最後にSetBackGroundProfile()を実行する。</summary>
    public void SetKalpha2RemovedProfile()
    {
        Kalpha2RemovedProfile.Clear();

        //for (int i = 0; i < SmoothedProfile.Pt.Count; i++)
        //    Kalpha2RemovedProfile.Pt.Add(SmoothedProfile.Pt[i]);
        //for (int i = 0; i < SmoothedProfile.Err.Count; i++)
        //    Kalpha2RemovedProfile.Err.Add(SmoothedProfile.Err[i]);
        Kalpha2RemovedProfile.Pt.AddRange(SmoothedProfile.Pt); // 261111Cl 変更: 1 要素ずつの Add → AddRange
        Kalpha2RemovedProfile.Err.AddRange(SmoothedProfile.Err); // 261111Cl 変更

        // 261124Cl 追加 (PDIndexer の査読 C-15): 下の式は X を「測定波長の 2θ (度)」として扱う。表示軸が d・rad・別の波長などのときは
        //  参照する Kα1 の位置がずれ (d では向きまで逆)、誤った量を引いていた。その条件に限って除去し、それ以外は除去せず印を立てる
        //  (全表示軸への対応は作者の判断待ち: 測定の 2θ に対応づけて角度の昇順に引き、表示の順に戻す必要がある)
        Kalpha2RemovalSkipped = false;
        bool kalpha2Requested = DoesRemoveKalpha2 && SrcProperty.WaveSource == WaveSource.Xray && SrcProperty.XrayElementNumber != 0 && SrcProperty.XrayLine == XrayLine.Ka1;
        bool measuredTwoThetaDegree = DstProperty.AxisMode == HorizontalAxis.Angle && DstProperty.TwoThetaUnit == AngleUnitEnum.Degree
            && DstProperty.WaveSource == SrcProperty.WaveSource && DstProperty.WaveLength == SrcProperty.WaveLength
            && Mode == DiffractionProfileMode.Concentric && !IsLogIntensity && Kalpha2RemovedProfile.Pt.Count > 0; // 261124Cl (codex2 の査読): Radial (X が χ)、対数強度 (対数値から引いてしまう)、点が無いときも除去しない
        if (kalpha2Requested && !measuredTwoThetaDegree)
            Kalpha2RemovalSkipped = true;
        //if (DoesRemoveKalpha2 && SrcProperty.WaveSource == WaveSource.Xray && SrcProperty.XrayElementNumber != 0 && SrcProperty.XrayLine == XrayLine.Ka1) // 261124Cl 変更前
        if (kalpha2Requested && measuredTwoThetaDegree) // 261124Cl
        {
            double alpha1 = AtomStatic.CharacteristicXrayWavelength(SrcProperty.XrayElementNumber, XrayLine.Ka1);
            double alpha2 = AtomStatic.CharacteristicXrayWavelength(SrcProperty.XrayElementNumber, XrayLine.Ka2);
            double startY = Kalpha2RemovedProfile.Pt[0].Y * 2 / 3;

            var theta = new List<double>();
            for (int i = 0; i < Kalpha2RemovedProfile.Pt.Count; i++)
            {
                var d = alpha2 * 0.5 / Math.Sin(Kalpha2RemovedProfile.Pt[i].X / 360 * Math.PI);
                theta.Add(Math.Asin(alpha1 * 0.5 / d) * 360 / Math.PI);
            }
            // 261111Cl 追加: X が狭義単調増加なら (ループ中は Y しか変わらない)、GetValue(x, 2, 1) の線形探索の代わりに同じ値を返す二分探索版を使う (全体 O(N²) → O(N log N))
            var sorted = Crystallography.Profile.isStrictlyAscendingX(Kalpha2RemovedProfile.Pt);
            for (int i = 0; i < Kalpha2RemovedProfile.Pt.Count; i++)
            {
                if (theta[i] < Kalpha2RemovedProfile.Pt[0].X)
                    //Kalpha2RemovedProfile.Pt[i].Y -= startY * 0.5;
                    Kalpha2RemovedProfile.Pt[i] = new PointD(Kalpha2RemovedProfile.Pt[i].X, Kalpha2RemovedProfile.Pt[i].Y - startY * 0.5);
                else
                    //    Kalpha2RemovedProfile.Pt[i].Y -= Kalpha2RemovedProfile.GetValue(theta[i], 2, 1) * 0.5;
                    //Kalpha2RemovedProfile.Pt[i] = new PointD(Kalpha2RemovedProfile.Pt[i].X, Kalpha2RemovedProfile.Pt[i].Y - Kalpha2RemovedProfile.GetValue(theta[i], 2, 1) * 0.5);
                    Kalpha2RemovedProfile.Pt[i] = new PointD(Kalpha2RemovedProfile.Pt[i].X, Kalpha2RemovedProfile.Pt[i].Y - (sorted ? Kalpha2RemovedProfile.getValue21Sorted(theta[i]) : Kalpha2RemovedProfile.GetValue(theta[i], 2, 1)) * 0.5); // 261111Cl 変更
            }
        }

        SetBackGroundProfile();
    }

    /// <summary>バックグラウンド処理を施しSmoothedProfileからBackGroundProfileおよびProfileを作成する。</summary>
    public void SetBackGroundProfile()
    {
        Profile.Clear();
        //for (int i = 0; i < Kalpha2RemovedProfile.Pt.Count; i++)
        //    Profile.Pt.Add(Kalpha2RemovedProfile.Pt[i]);
        //for (int i = 0; i < Kalpha2RemovedProfile.Err.Count; i++)
        //    Profile.Err.Add(Kalpha2RemovedProfile.Err[i]);
        Profile.Pt.AddRange(Kalpha2RemovedProfile.Pt); // 261111Cl 変更: 1 要素ずつの Add → AddRange
        Profile.Err.AddRange(Kalpha2RemovedProfile.Err); // 261111Cl 変更

        //必要であれば、ノーマライズ処理
        Normarize();

        //バックグラウンド処理
        if (BackgroundProfile.Pt == null || BackgroundProfile.Pt.Count != Profile.Pt.Count)
        {
            BackgroundProfile.Pt = [];
            for (int i = 0; i < Profile.Pt.Count; i++)
                BackgroundProfile.Pt.Add(new PointD(Profile.Pt[i].X, 0));
        }
        if (SubtractBackground)
        {
            if (BgMode == BackgroundMode.BSplineCurve && BgPoints != null)
            {
                BackgroundProfile = Spline.GetSpline(ConvertSrcToDest(BgPoints), ConvertedProfile);
                for (int i = 0; i < Profile.Pt.Count; i++)
                    Profile.Pt[i] = new PointD(Profile.Pt[i].X, Profile.Pt[i].Y - BackgroundProfile.Pt[i].Y);
            }
            else if (BgMode == BackgroundMode.ReferrenceProfile && BackgroundReferrenceProfile != null)
            {
                for (int i = 0; i < Profile.Pt.Count; i++)
                {
                    double x = Profile.Pt[i].X;
                    double y = BackgroundReferrenceProfile.GetValue(x, 1, 0) * BackgroundReferrenceScale;
                    BackgroundProfile.Pt[i] = new PointD(x, y);
                    Profile.Pt[i] = new PointD(x, Profile.Pt[i].Y - y);
                }
            }
        }
        //バックグラウンド処理ここまで
    }
    #endregion

    #region ノーマライズ
    private void Normarize()
    {
        if (DoesNormarizeIntensity)
        {
            double temp = NormarizeAsAverage ? 0 : double.NegativeInfinity;
            int count = 0;
            for (int i = 0; i < Profile.Pt.Count && Profile.Pt[i].X < NormarizeRangeEnd; i++)
            {
                if (Profile.Pt[i].X > NormarizeRangeStart)
                {
                    if (NormarizeAsAverage)
                        temp += Profile.Pt[i].Y;
                    else if (temp < Profile.Pt[i].Y)
                        temp = Profile.Pt[i].Y;
                    count++;
                }
            }
            if (double.IsNegativeInfinity(temp) || count == 0) return;

            double factor = NormarizeAsAverage ? NormarizeIntensity / (temp / count) : NormarizeIntensity / temp;

            for (int i = 0; i < Profile.Pt.Count; i++)
                //Profile.Pt[i].Y *= factor;
                Profile.Pt[i] = new PointD(Profile.Pt[i].X, Profile.Pt[i].Y * factor);
            for (int i = 0; i < Profile.Err.Count; i++)
                //Profile.Err[i].Y *= factor;
                Profile.Err[i] = new PointD(Profile.Err[i].X, Profile.Err[i].Y * factor);
        }
    }
    #endregion

    #region バックグランド制御点の検索
    /// <summary>SmoothProfileを対象にBgPointsを自動で探す</summary>
    public void getBgPointsAuto()
    {
        int i;
        Profile p0 = Smoothing.SavitzkyGolay(SmoothedProfile, 3, 3);

        //一階微分
        Profile p1 = new Profile();
        for (i = 0; i < p0.Pt.Count - 1; i++)
            p1.Pt.Add(new PointD((p0.Pt[i].X + p0.Pt[i + 1].X) / 2, (p0.Pt[i + 1].Y - p0.Pt[i].Y) / (p0.Pt[i + 1].X - p0.Pt[i].X)));
        p1 = Smoothing.SavitzkyGolay(p1, 3, 3);

        //二階微分
        Profile p2 = new Profile();
        List<double> y = [];
        for (i = 0; i < p1.Pt.Count - 1; i++)
            p2.Pt.Add(new PointD((p1.Pt[i].X + p1.Pt[i + 1].X) / 2, (p1.Pt[i + 1].Y - p1.Pt[i].Y) / (p1.Pt[i + 1].X - p1.Pt[i].X)));
        p2 = Smoothing.SavitzkyGolay(p2, 3, 3);

        for (i = 0; i < p2.Pt.Count; i++)
            y.Add(p2.Pt[i].Y);

        //p2のY値を規格化
        double d = Statistics.Deviation([.. y]);
        for (i = 0; i < p2.Pt.Count; i++)
            y[i] /= d;

        //30ポイント以上小さな値が続いて、かつ前後100ポイント以上はなれているポイントをさがす、
        double temp = 1;
        double tempMax = double.PositiveInfinity;
        int tempXindex = 0;
        List<double> X = [];
        List<int> Xindex = [];
        bool flag = true;
        int range = (int)(p1.Pt.Count / 3.0 / BgPointsNumber);
        do
        {
            tempMax = double.PositiveInfinity;
            for (i = 0; i < p2.Pt.Count - 30; i++)
            {
                temp = 0;
                flag = true;
                //もしrangeの範囲に既にXindexがあったらスキップする
                foreach (int xindex in Xindex)
                    if (Math.Abs(i - xindex) < range)
                    {
                        i = xindex + range;
                        flag = false;
                        break;
                    }
                if (flag)
                {
                    for (int j = 0; j < 30; j++)
                        temp += Math.Abs(y[i + j]);
                    if (temp < tempMax && temp < 2)
                    {
                        tempMax = temp;
                        tempXindex = i + 15;
                    }
                }
            }
            if (tempMax < 10)
            {
                X.Add(p2.Pt[tempXindex].X);
                Xindex.Add(tempXindex);
            }
        } while (X.Count < BgPointsNumber && tempMax < 10);

        if (X.Count < 3)
            return;
        else//３点以上見つけられたら
        {
            List<PointD> bgPoints = [];
            X.Sort();
            double tempY;
            for (i = 0; i < X.Count; i++)
            {
                tempMax = double.PositiveInfinity;
                temp = 0;
                //まずその点に最も近いp0中の点をさがす
                int k = 0;
                for (int j = 0; j < p0.Pt.Count; j++)
                {
                    temp = Math.Abs(p0.Pt[j].X - X[i]);
                    if (temp < tempMax)
                    {
                        tempMax = temp;
                        k = j;
                    }
                }
                if (k != 0)//見つけた点の周り5ポイントの平均をバックグラウンドとする
                {
                    tempY = 0;
                    for (int l = k - 5; l <= k + 5 && l < p0.Pt.Count; l++)
                        tempY += p0.Pt[l].Y / 11.0;
                    bgPoints.Add(new PointD(p0.Pt[k].X, tempY));
                }
            }

            double minimum = double.PositiveInfinity;
            for (i = 0; i < bgPoints.Count; i++)
                if (minimum > bgPoints[i].Y)
                    minimum = bgPoints[i].Y;

            BgPoints = ConvertDestToSrc([.. bgPoints]);
        }
    }
    #endregion

    #region Kalpha2除去
    /// <summary>Ka2を除去する静的メソッド。</summary>
    /// <param name="profile"></param>
    /// <param name="alpha1"></param>
    /// <param name="alpha2"></param>
    /// <param name="ratio"></param>
    /// <returns></returns>
    public static Profile RemoveKalpha2(Profile profile, double alpha1, double alpha2, double ratio)
    {
        var targetProfile = new Profile();
        for (int i = 0; i < profile.Pt.Count; i++)
            targetProfile.Pt.Add(new PointD(profile.Pt[i].X, profile.Pt[i].Y));
        // 261105Cl 追加: 誤差 Err も写す (旧は捨てていたので、Kα2 除去後のプロファイルは誤差を持たず、IPAnalyzer の CSV が誤差列を書けなかった)
        var hasErr = profile.Err.Count == profile.Pt.Count && profile.Err.Count > 0; // 261105Cl
        if (hasErr)
            targetProfile.Err = [.. profile.Err]; // 261105Cl

        double startY = profile.Pt[0].Y * 2 / 3;

        // 261111Cl 追加: X が狭義単調増加なら、GetValue(x, 2, 1) / GetErr(x) の線形探索の代わりに同じ値を返す二分探索版を使う (ループ中は Y しか変わらない)
        var sortedPt = Crystallography.Profile.isStrictlyAscendingX(targetProfile.Pt);
        var sortedErr = hasErr && Crystallography.Profile.isStrictlyAscendingX(profile.Err);

        for (int i = 0; i < profile.Pt.Count; i++)
        {
            double d = alpha2 / 2 / Math.Sin(profile.Pt[i].X / 360 * Math.PI);
            double theta = Math.Asin(alpha1 / 2 / d) * 360 / Math.PI;

            if (theta < profile.Pt[0].X)
                //targetProfile.Pt[i].Y -= startY * ratio;
                targetProfile.Pt[i] -= new PointD(0, startY * ratio);

            if (theta > targetProfile.Pt[0].X)
            { // 261105Cl 波括弧を追加 (誤差の更新を同じ条件に入れるため)
                //targetProfile.Pt[i].Y -= targetProfile.GetValue(theta, 2, 1) * ratio;
                //targetProfile.Pt[i] -= new PointD(0, targetProfile.GetValue(theta, 2, 1) * ratio);
                targetProfile.Pt[i] -= new PointD(0, (sortedPt ? targetProfile.getValue21Sorted(theta) : targetProfile.GetValue(theta, 2, 1)) * ratio); // 261111Cl 変更
                // 261105Cl 追加: 引いた量 (θ' での値 × ratio) の誤差を二乗和で加える
                if (hasErr)
                {
                    //var e = profile.GetErr(theta) * ratio; // 261105Cl
                    var e = (sortedErr ? profile.getErrSorted(theta) : profile.GetErr(theta)) * ratio; // 261111Cl 変更
                    targetProfile.Err[i] = new PointD(targetProfile.Err[i].X, Math.Sqrt(targetProfile.Err[i].Y * targetProfile.Err[i].Y + e * e)); // 261105Cl
                }
            } // 261105Cl
        }
        return targetProfile;
    }
    #endregion


    #region 横軸を変換するメソッド群

    #region X軸の変換 Src => Dest
    /// <summary>261201Cl 追加 (PDIndexer の便り r3): 測定点の 2θ の補正。測定器の 2θ (測定した波長) の式 2θ + c₀ + c₁ tan(2θ/2) + c₂ tan²(2θ/2) (度) なので、表示の軸に換算する前に、元の軸の値に掛ける。
    /// 同心円積分で、元の軸が 2θ のときだけ (Radial の X は方位角、エネルギー・d などから換算した 2θ には測定器の補正の根拠が無い)。tan の項は |2θ| &lt; 180° の範囲だけ (外は NaN = 除く)。
    /// 曲線 (測定点・誤差) だけに使う。制御点 BgPoints は「表示の位置を軸の換算だけで元の単位に直した値」で保存されているので、その往復 (ConvertSrcToDest・ConvertDestToSrc) には使わない</summary>
    private double[] correctTwoTheta(double[] xs)
    {
        var (c0, c1, c2) = (TwoThetaOffsetCoeff0, TwoThetaOffsetCoeff1, TwoThetaOffsetCoeff2);
        if (!DoesTwoThetaOffset || Mode != DiffractionProfileMode.Concentric || SrcProperty.AxisMode != HorizontalAxis.Angle || c0 == 0 && c1 == 0 && c2 == 0)
            return xs;
        // 元の単位の 1 が何度か、元の単位での 180°
        var (degree, half) = SrcProperty.TwoThetaUnit switch { AngleUnitEnum.Degree => (1.0, 180.0), AngleUnitEnum.CentiDegree => (0.01, 18000.0), AngleUnitEnum.MilliRadian => (0.18 / Math.PI, 1000 * Math.PI), _ => (180 / Math.PI, Math.PI) };
        var ux = new double[xs.Length];
        for (int i = 0; i < xs.Length; i++)
        {
            double u = xs[i] * degree;
            if (c1 == 0 && c2 == 0)
            {
                ux[i] = (u + c0) / degree;
                continue;
            }
            var tan = Math.Tan(u / 360.0 * Math.PI);
            var v = u + c0 + c1 * tan + c2 * tan * tan;
            ux[i] = Math.Abs(xs[i]) < half && Math.Abs(v) < 180 ? v / degree : double.NaN; // tan の極の外と、補正した後の角が 2θ の範囲を外れた点は除く
        }
        return ux;
    }

    /// <summary>261202Cl 追加 (作者の決定、PDIndexer の便り r6 ①): 横軸の換算。Radial の X は方位角 χ (SrcProperty の軸は積分半径の種類) なので換算しない。
    /// 旧は χ を 2θ とみなして d・別の波長・ラジアンなどへ換算していた (表示の軸が 2θ・同じ波長のときだけ正しかった)</summary>
    private double[] convertX(double[] x, HorizontalAxisProperty from, HorizontalAxisProperty to) => Mode == DiffractionProfileMode.Radial ? x : HorizontalAxisConverter.Convert(x, from, to);

    /// <summary>261201Cl 追加: 測定点の X (元の軸) を、補正 → 換算 → 横軸のシフトで表示の X にする。曲線の強度・誤差と <see cref="ConvertSourceX"/> が共用する。表示できない点は NaN (曲線では、強度と誤差の組で除く)。
    /// 軸の換算ができない (空配列が返る) ときは、元と表示が同じ、換算の要らない軸 (None・Length) なら X を素通しし、ほかは NaN (単位の違う値をそのまま出さない。旧は、対の経路は同じ軸なら素通し、対でない経路は X を 0 にしていた)</summary>
    private double[] convertMeasuredX(double[] xs)
    {
        var ux = correctTwoTheta(xs);
        // var cx = xs.Length == 0 ? ux : HorizontalAxisConverter.Convert(ux, SrcProperty, DstProperty); // 261202Cl 変更前
        var cx = xs.Length == 0 ? ux : convertX(ux, SrcProperty, DstProperty); // 261202Cl 変更 (作者の決定、PDIndexer の便り r6 ①)
        if (cx.Length != xs.Length)
            cx = SrcProperty.AxisMode == DstProperty.AxisMode && SrcProperty.AxisMode is HorizontalAxis.None or HorizontalAxis.Length ? ux : Array.ConvertAll(ux, _ => double.NaN);
        return Array.ConvertAll(cx, x => (IsShiftX ? x + ShiftX : x) is var shown && double.IsFinite(shown) ? shown : double.NaN);
    }

    /// <summary>261201Cl 追加: 測定点の X (元の軸) が、曲線のどこ (表示の横軸) に出るか (補正 → 換算 → 横軸のシフト。<see cref="SetConvertedProfile()"/> と同じ経路)。換算できない点は NaN。入力の順のまま。
    /// 制御点 BgPoints の表示には使わない (<see cref="ConvertSrcToDest"/> を使う)</summary>
    public double[] ConvertSourceX(double[] xs) => convertMeasuredX(xs);

    /// <summary>Srcの横軸をDestの横軸に変換する</summary>
    /// <param name="pt"></param>
    /// <returns></returns>
    private PointD convertSrcToDest(PointD pt)
    {
        // var pts = HorizontalAxisConverter.Convert([pt.X], SrcProperty, DstProperty); // 261202Cl 変更前
        var pts = convertX([pt.X], SrcProperty, DstProperty); // 261202Cl 変更 (作者の決定、PDIndexer の便り r6 ①)
        if (pts.Length == 0)
            return new PointD(0, 0);
        var x = pts[0];
        var y = pt.Y;
        if (IsCPS && ExposureTime > 0)
            y /= ExposureTime;
        if (IsLogIntensity)
            y = Math.Log10(y);

        return new PointD(x, y);
    }

    /// <summary>261124Cl 追加 (C-21): 強度 I と標準不確かさ σ を一組として横軸・縦軸を変換する。CPS は両方を露出時間で割り、
    /// 対数は I を log10 にして σ を σ/(I ln10) とする (一次の誤差の伝播)。対数で I ≤ 0 の行と、X か I が有限でない行は、強度と誤差の両方から除く。
    /// σ が有限でない点は強度を残し、誤差を NaN にする</summary>
    private (PointD[] pt, PointD[] err) convertPairedSrcToDest()
    {
        int n = SourceProfile.Pt.Count;
        var xs = new double[n];
        for (int i = 0; i < n; i++) xs[i] = SourceProfile.Pt[i].X;
        // var cx = HorizontalAxisConverter.Convert(xs, SrcProperty, DstProperty); // 261201Cl 変更前
        var cx = convertMeasuredX(xs); // 261201Cl 変更: 2θ の補正は、換算の前に元の軸で。X の換算は対でない経路・ConvertSourceX と共用
        var pts = new List<PointD>(n);
        var errs = new List<PointD>(n);
        for (int i = 0; i < n; i++)
        {
            // 261124Cl (codex2 の査読): 軸の変換ができない (空配列が返る) ときは、同じ軸なら X を素通しし、違う軸なら除く (旧の 1 点ずつの変換は X を 0 にしていた)
            // double x = cx.Length == n ? cx[i] : SrcProperty.AxisMode == DstProperty.AxisMode ? xs[i] : double.NaN; // 261201Cl 変更前 (convertMeasuredX の中へ)
            double x = cx[i];
            double y = SourceProfile.Pt[i].Y, s = SourceProfile.Err[i].X == xs[i] ? SourceProfile.Err[i].Y : double.NaN; // X が対応しない行の誤差は使わない
            if (IsCPS && ExposureTime > 0) { y /= ExposureTime; s /= ExposureTime; }
            if (IsLogIntensity)
            {
                if (!(y > 0)) continue;
                s /= y * Math.Log(10);
                y = Math.Log10(y);
            }
            if (!double.IsFinite(x) || !double.IsFinite(y)) continue;
            pts.Add(new PointD(x, y));
            errs.Add(new PointD(x, double.IsFinite(s) ? s : double.NaN));
        }
        return ([.. pts], [.. errs]);
    }

    public PointD[] ConvertSrcToDest(PointD[] pt)
    {
        //var dest = new List<PointD>();
        //for (int i = 0; i < pt.Length; i++)
        //{
        //    var p = convertSrcToDest(pt[i]);
        //    if (!double.IsNaN(p.X) && !double.IsInfinity(p.X) && !double.IsNaN(p.Y) && !double.IsInfinity(p.Y))
        //        dest.Add(p);
        //}
        // 261111Cl 変更: 1 点ずつ Convert を呼ぶ (毎回配列と LINQ を作る) のをやめ、全点の X をまとめて 1 回で変換する。
        // Convert は要素ごとの写像なので値は同じ。長さが合わない (単位が不明で空配列が返る) ときは旧と同じ 1 点ずつの処理に戻す
        var xs = new double[pt.Length];
        for (int i = 0; i < pt.Length; i++)
            xs[i] = pt[i].X;
        // return toDest(pt, pt.Length == 0 ? xs : HorizontalAxisConverter.Convert(xs, SrcProperty, DstProperty)); // 261201Cl 変更: 縦軸の変換と除外は toDest へ (曲線と共用) // 261202Cl 変更前
        return toDest(pt, pt.Length == 0 ? xs : convertX(xs, SrcProperty, DstProperty)); // 261202Cl 変更 (作者の決定、PDIndexer の便り r6 ①)
    }

    /// <summary>261201Cl 追加 (ConvertSrcToDest から切り出し): 換算した X (cx) と縦軸の変換で表示の点にし、有限でない点を除く。cx の長さが合わないときは旧と同じ 1 点ずつの換算</summary>
    private PointD[] toDest(PointD[] pt, double[] cx)
    {
        var dest = new List<PointD>(pt.Length);
        for (int i = 0; i < pt.Length; i++)
        {
            PointD p;
            if (cx.Length == pt.Length)
            {
                var y = pt[i].Y; // 以下 convertSrcToDest と同じ式
                if (IsCPS && ExposureTime > 0)
                    y /= ExposureTime;
                if (IsLogIntensity)
                    y = Math.Log10(y);
                p = new PointD(cx[i], y);
            }
            else
                p = convertSrcToDest(pt[i]);
            if (!double.IsNaN(p.X) && !double.IsInfinity(p.X) && !double.IsNaN(p.Y) && !double.IsInfinity(p.Y))
                dest.Add(p);
        }
        #region お蔵?
        //強度のノーマライズ　stepが一定値でなくなった時の対応
        /*
        if (dest.Count> 0)
        {
            List<double> steps = new List<double>();
            for (int i = 0; i < dest.Count - 1; i++)
                steps.Add(Math.Abs(dest[i].X - dest[i + 1].X));
            steps.Add(steps[steps.Count - 1]);
            double average = steps.Average();
            for (int i = 0; i < dest.Count; i++)
                dest[i].Y *= average / steps[i];
        }
        */
        #endregion
        return [.. dest];
    }
    #endregion

    #region X軸の変換 Dest=>Src
    /// <summary>Destの横軸をSrcの横軸に変換する</summary>
    /// <param name="pt"></param>
    /// <returns></returns>
    public PointD ConvertDestToSrc(PointD pt)
    {
        // var x = HorizontalAxisConverter.Convert([pt.X], DstProperty, SrcProperty)[0]; // 261202Cl 変更前
        var x = convertX([pt.X], DstProperty, SrcProperty)[0]; // 261202Cl 変更 (作者の決定、PDIndexer の便り r6 ①)
        var y = pt.Y;
        // if (IsCPS && ExposureTime != 0) // 261201Cl 変更前 (4 行。順変換 (÷露出時間 → log10) の逆になっておらず、CPS かつ対数で露出時間 ≠ 1 のとき、背景の点が誤った強度になった。PDIndexer の便り r2)
        //     y *= ExposureTime;
        // if (IsLogIntensity)
        //     y = Math.Pow(10, y);
        if (IsLogIntensity) // 261201Cl 変更: 順変換の逆の順 (10^ → 露出時間を掛ける)。露出時間の条件も順変換と同じ (> 0)
            y = Math.Pow(10, y);
        if (IsCPS && ExposureTime > 0)
            y *= ExposureTime;
        return new PointD(x, y);
    }

    /// <summary>Destの横軸をSrcの横軸に変換する</summary>
    /// <param name="pt"></param>
    /// <returns></returns>
    public PointD[] ConvertDestToSrc(PointD[] pt)
    {
        //var dest = new List<PointD>();
        //for (int i = 0; i < pt.Length; i++)
        //{
        //    var p = ConvertDestToSrc(pt[i]);
        //    if (!double.IsNaN(p.X) && !double.IsInfinity(p.X) && !double.IsNaN(p.Y) && !double.IsInfinity(p.Y))
        //        dest.Add(p);
        //}
        // 261111Cl 変更: ConvertSrcToDest(PointD[]) と同じく X をまとめて 1 回で変換する。長さが合わないときは旧と同じ 1 点ずつの処理 (旧と同じ例外) に戻す
        var xs = new double[pt.Length];
        for (int i = 0; i < pt.Length; i++)
            xs[i] = pt[i].X;
        // var cx = pt.Length == 0 ? xs : HorizontalAxisConverter.Convert(xs, DstProperty, SrcProperty); // 261202Cl 変更前
        var cx = pt.Length == 0 ? xs : convertX(xs, DstProperty, SrcProperty); // 261202Cl 変更 (作者の決定、PDIndexer の便り r6 ①)
        var dest = new List<PointD>(pt.Length);
        for (int i = 0; i < pt.Length; i++)
        {
            PointD p;
            if (cx.Length == pt.Length)
            {
                var y = pt[i].Y; // 以下 ConvertDestToSrc(PointD) と同じ式
                // if (IsCPS && ExposureTime != 0) // 261201Cl 変更前 (4 行。単点版と同じ理由)
                //     y *= ExposureTime;
                // if (IsLogIntensity)
                //     y = Math.Pow(10, y);
                if (IsLogIntensity) // 261201Cl 変更: 単点版と同じ
                    y = Math.Pow(10, y);
                if (IsCPS && ExposureTime > 0)
                    y *= ExposureTime;
                p = new PointD(cx[i], y);
            }
            else
                p = ConvertDestToSrc(pt[i]);
            if (!double.IsNaN(p.X) && !double.IsInfinity(p.X) && !double.IsNaN(p.Y) && !double.IsInfinity(p.Y))
                dest.Add(p);
        }
        return [.. dest];
    }
    #endregion

    #endregion
}

#region HorizontalAxisProperty プロファイルの性質を表す構造体

[Serializable]
[MemoryPackable]
public partial record struct HorizontalAxisProperty
{
    #region プロパティ
    /// <summary>横軸の種類</summary>
    public HorizontalAxis AxisMode { get; set; } = HorizontalAxis.Angle;
    /// <summary>入射波の種類</summary>
    public WaveSource WaveSource { get; set; } = WaveSource.Xray;
    /// <summary>入射波の色</summary>
    public WaveColor WaveColor { get; set; } = WaveColor.Monochrome;
    /// <summary>入射波がモノクロの時の入射波の波長 (nm単位)</summary>
    public double WaveLength { get; set; } = 0.4;

    /// <summary>入射波が特性X線の時のターゲット原子番号 (0はカスタム)</summary>
    public int XrayElementNumber { get; set; } = 29;
    /// <summary>入射線が特性X線の時のライン</summary>
    public XrayLine XrayLine { get; set; } = XrayLine.Ka1;


    /// <summary>入射波が電子線の場合の加速電圧</summary>
    public double ElectronAccVolatage { get; set; } = 200;


    /// <summary>入射波が白色の時の Takeoff angle (radian)</summary>
    public double EnergyTakeoffAngle { get; set; } = 5.0 / 180.0 * Math.PI;

    /// <summary>ソースプロファイルが白色TOF時の角度</summary>
    public double TofAngle { get; set; } = Math.PI / 4;
    /// <summary>白色TOF時の検出器距離(m)</summary>
    public double TofLength { get; set; } = 25;


    /// <summary>横軸が角度の時の2θの時の単位</summary>
    public AngleUnitEnum TwoThetaUnit { get; set; } = AngleUnitEnum.Radian;
    public readonly string TwoThetaUnitText => TwoThetaUnit switch
    {
        AngleUnitEnum.Radian => "rad",
        AngleUnitEnum.Degree => "°",
        AngleUnitEnum.MilliRadian => "mrad",
        AngleUnitEnum.CentiDegree => "c°",
        _ => "",
    };

    /// <summary>横軸がD値の時の単位</summary>
    public LengthUnitEnum DspacingUnit { get; set; } = LengthUnitEnum.Angstrom;
    public string DspacingUnitText => DspacingUnit switch
    {
        LengthUnitEnum.Angstrom => "Å",
        LengthUnitEnum.NanoMeter => "nm",
        _ => "",
    };

    /// <summary>横軸が波数(2π/d) の時の単位</summary>
    public LengthUnitEnum WaveNumberUnit { get; set; } = LengthUnitEnum.NanoMeterInverse;
    public readonly string WaveNumberUnitText => WaveNumberUnit switch
    {
        LengthUnitEnum.NanoMeterInverse => "nm⁻¹",
        LengthUnitEnum.AngstromInverse => "Å⁻¹",
        _ => "",
    };

    /// <summary>入射波が白色の時のエネルギーの単位</summary>
    public EnergyUnitEnum EnergyUnit { get; set; } = EnergyUnitEnum.eV;

    public readonly string EnegyUnitText => EnergyUnit switch
    {
        EnergyUnitEnum.eV => "eV",
        EnergyUnitEnum.KeV => "KeV",
        EnergyUnitEnum.MeV => "MeV",
        _ => "",
    };


    /// <summary>白色TOF時の 時間単位</summary>
    public TimeUnitEnum TofTimeUnit { get; set; } = TimeUnitEnum.MicroSecond;
    public readonly string TofTimeUnitText => TofTimeUnit switch
    {
        TimeUnitEnum.NanoSecond => "ns",
        TimeUnitEnum.MicroSecond => "µs",
        TimeUnitEnum.MilliSecond => "ms",
        TimeUnitEnum.Seccond => "s", // 261202Cl 追加 (codex2 第 6 回の低)
        _ => "",
    };



    #endregion

    /// <summary>基本コンストラクタ</summary>
    /// <param name="axisMode"></param>
    /// <param name="waveSource"></param>
    /// <param name="waveColor"></param>
    /// <param name="waveLength"></param>
    /// <param name="xrayElementNumber"></param>
    /// <param name="xrayLine"></param>
    /// <param name="electronAccVolatage"></param>
    /// <param name="energyTakeoffAngle"></param>
    /// <param name="tofAngle"></param>
    /// <param name="tofLength"></param>
    /// <param name="twoThetaUnit"></param>
    /// <param name="dspacingUnit"></param>
    /// <param name="waveNumberUnit"></param>
    /// <param name="energyUnit"></param>
    /// <param name="tofTimeUnit"></param>
    public HorizontalAxisProperty(HorizontalAxis axisMode, WaveSource waveSource, WaveColor waveColor, double waveLength, int xrayElementNumber, XrayLine xrayLine, double electronAccVolatage,
        double energyTakeoffAngle, double tofAngle, double tofLength, AngleUnitEnum twoThetaUnit, LengthUnitEnum dspacingUnit, LengthUnitEnum waveNumberUnit, EnergyUnitEnum energyUnit, TimeUnitEnum tofTimeUnit)
    {
        AxisMode = axisMode;
        WaveSource = waveSource;
        WaveColor = waveColor;
        WaveLength = waveLength;
        XrayElementNumber = xrayElementNumber;
        XrayLine = xrayLine;
        ElectronAccVolatage = electronAccVolatage;
        EnergyTakeoffAngle = energyTakeoffAngle;
        TofAngle = tofAngle;
        TofLength = tofLength;
        TwoThetaUnit = twoThetaUnit;
        DspacingUnit = dspacingUnit;
        WaveNumberUnit = waveNumberUnit;
        EnergyUnit = energyUnit;
        TofTimeUnit = tofTimeUnit;
    }

    /// <summary>特性X専用コンストラクタ</summary>
    /// <param name="xrayElementNumber"></param>
    /// <param name="xrayLine"></param>
    /// <param name="twoThetaUnit"></param>
    public HorizontalAxisProperty(int xrayElementNumber, XrayLine xrayLine, AngleUnitEnum twoThetaUnit)
    {
        AxisMode = HorizontalAxis.Angle;
        WaveSource = WaveSource.Xray;
        WaveColor = WaveColor.Monochrome;
        XrayElementNumber = xrayElementNumber;
        XrayLine = xrayLine;
        TwoThetaUnit = twoThetaUnit;
    }

    /// <summary>任意の波長の単色線 + 角度分散のコンストラクタ</summary>
    /// <param name="waveSource"></param>
    /// <param name="waveLength"></param>
    /// <param name="twoThetaUnit"></param>
    public HorizontalAxisProperty(WaveSource waveSource, double waveLength, AngleUnitEnum twoThetaUnit)
    {
        WaveSource = waveSource;
        if (waveSource == WaveSource.Xray)
            XrayElementNumber = 0;
        WaveColor = WaveColor.Monochrome;
        AxisMode = HorizontalAxis.Angle;

        WaveLength = waveLength;
        TwoThetaUnit = twoThetaUnit;
    }


    /// <summary>白色専用コンストラクタ</summary>
    /// <param name="xrayElementNumber"></param>
    /// <param name="xrayLine"></param>
    /// <param name="twoThetaUnit"></param>
    public HorizontalAxisProperty(WaveSource waveSource, double energyTakeoffAngle, EnergyUnitEnum energyUnit)

    {
        WaveSource = waveSource;
        if (waveSource == WaveSource.Electron)
            AxisMode = HorizontalAxis.EnergyElectron;
        else if (waveSource == WaveSource.Xray)
            AxisMode = HorizontalAxis.EnergyXray;
        else
            AxisMode = HorizontalAxis.EnergyNeutron;

        WaveColor = WaveColor.FlatWhite;
        EnergyTakeoffAngle = energyTakeoffAngle;
        EnergyUnit = energyUnit;
    }


    public HorizontalAxisProperty(double tofAngle, double tofLength, TimeUnitEnum tofTimeUnit)
    {
        AxisMode = HorizontalAxis.NeutronTOF;
        WaveSource = WaveSource.Neutron;
        WaveColor = WaveColor.FlatWhite;
        TofAngle = tofAngle;
        TofLength = tofLength;
        TofTimeUnit = tofTimeUnit;
    }

}
#endregion

#region HorizontalAxisConverter 横軸を変換するクラス

/// <summary>横軸を変換するクラス</summary>
public static class HorizontalAxisConverter
{
    /// <summary>261202Cl 追加: TOF の時間の単位の 1 が何 µs か (ms・µs・ns 以外は 0)</summary>
    private static double tofMicroSeconds(TimeUnitEnum u) => u switch { TimeUnitEnum.Seccond => 1_000_000, TimeUnitEnum.MilliSecond => 1000, TimeUnitEnum.MicroSecond => 1, TimeUnitEnum.NanoSecond => 0.001, _ => 0 }; // 秒も (codex2 第 5 回の低 2)

    public static double[] Convert(double[] x, HorizontalAxisProperty src, HorizontalAxisProperty dst)
    {
        #region はじめにSrcとDstのAxisモードが等しいときをチェック

        if (src.AxisMode == dst.AxisMode)
        {
            //横軸が散乱角で入射X線の波長が等しいとき
            if (src.AxisMode == HorizontalAxis.Angle && src.WaveLength == dst.WaveLength)
            {
                if (src.TwoThetaUnit == dst.TwoThetaUnit)
                    return x;
                else if (src.TwoThetaUnit == AngleUnitEnum.Degree)//Srcが度の時
                    return dst.TwoThetaUnit switch
                    {
                        AngleUnitEnum.CentiDegree => [.. x.Select(x => x * 100)],//度 -> センチ度
                        AngleUnitEnum.Radian => [.. x.Select(x => x / 180 * Math.PI)], //度 -> ラジアン
                        AngleUnitEnum.MilliRadian => [.. x.Select(x => x / 180 * Math.PI * 1000.0)],//度 -> ミリラジアン 
                        _ => x,
                    };
                else if (src.TwoThetaUnit == AngleUnitEnum.Radian)//Srcがラジアンの時
                    return dst.TwoThetaUnit switch
                    {
                        AngleUnitEnum.Degree => [.. x.Select(x => x / Math.PI * 180)],//ラジアン -> 度
                        AngleUnitEnum.CentiDegree => [.. x.Select(x => x / Math.PI * 180 * 100)],//ラジアン -> センチ度
                        AngleUnitEnum.MilliRadian => [.. x.Select(x => x * 1000.0)],//ラジアン -> ミリラジアン
                        _ => x,
                    };
                else if (src.TwoThetaUnit == AngleUnitEnum.MilliRadian)
                    return dst.TwoThetaUnit switch
                    {
                        AngleUnitEnum.Degree => [.. x.Select(x => x / 1000.0 * 180 / Math.PI)],//ミリラジアン -> 度
                        AngleUnitEnum.CentiDegree => [.. x.Select(x => x / 1000.0 * 180 / Math.PI *100)],//ミリラジアン -> センチ度
                        AngleUnitEnum.Radian => [.. x.Select(x => x /1000.0)],//ミリラジアン -> ラジアン
                        _ => x,
                    };
                else if (src.TwoThetaUnit == AngleUnitEnum.CentiDegree) // 261201Cl 追加: 元がセンチ度のときも倍率だけで (旧は下の d を経る換算に落ち、180° を超えると折り返した)
                    return dst.TwoThetaUnit switch
                    {
                        AngleUnitEnum.Degree => [.. x.Select(x => x / 100)],//センチ度 -> 度
                        AngleUnitEnum.Radian => [.. x.Select(x => x / 100 / 180 * Math.PI)],//センチ度 -> ラジアン
                        AngleUnitEnum.MilliRadian => [.. x.Select(x => x / 100 / 180 * Math.PI * 1000.0)],//センチ度 -> ミリラジアン
                        _ => x,
                    };
            }

            //横軸がd値の時
            if (src.AxisMode == HorizontalAxis.d)
            {
                if (src.DspacingUnit == dst.DspacingUnit)
                    return x;
                else if (src.DspacingUnit == LengthUnitEnum.Angstrom && dst.DspacingUnit == LengthUnitEnum.NanoMeter)
                    return [.. x.Select(x => x * 0.1)];
                else if (src.DspacingUnit == LengthUnitEnum.NanoMeter && dst.DspacingUnit == LengthUnitEnum.Angstrom)
                    return [.. x.Select(x => x * 10)];
            }

            //横軸がエネルギーでTakeoffAngleも等しいとき
            if ((src.AxisMode == HorizontalAxis.EnergyXray || src.AxisMode == HorizontalAxis.EnergyElectron || src.AxisMode == HorizontalAxis.EnergyNeutron) && dst.EnergyTakeoffAngle == src.EnergyTakeoffAngle)
            {
                if (src.EnergyUnit == dst.EnergyUnit)
                    return x;
                else if (src.EnergyUnit == EnergyUnitEnum.eV)
                    return dst.EnergyUnit == EnergyUnitEnum.KeV ? [.. x.Select(x => x / 1_000)] : [.. x.Select(x => x / 1_000_000)];
                else if (src.EnergyUnit == EnergyUnitEnum.KeV)
                    return dst.EnergyUnit == EnergyUnitEnum.eV ? [.. x.Select(x => x * 1_000)] : [.. x.Select(x => x / 1_000)];
                else if (src.EnergyUnit == EnergyUnitEnum.MeV)
                    return dst.EnergyUnit == EnergyUnitEnum.eV ? [.. x.Select(x => x * 1_000_000)] : [.. x.Select(x => x * 1_000)];
            }

            //横軸がNeutron TOFで、TOF角度もTOF距離も等しいとき
            if (src.AxisMode == HorizontalAxis.NeutronTOF && src.TofAngle == dst.TofAngle && src.TofLength == dst.TofLength)
            {
                if (src.TofTimeUnit == dst.TofTimeUnit)
                    return x;
                else if (src.TofTimeUnit == TimeUnitEnum.MicroSecond && dst.TofTimeUnit == TimeUnitEnum.NanoSecond)
                    return [.. x.Select(x => x * 1_000)];
                else if (src.TofTimeUnit == TimeUnitEnum.NanoSecond && dst.TofTimeUnit == TimeUnitEnum.MicroSecond)
                    return [.. x.Select(x => x / 1_000)];
                else if (tofMicroSeconds(src.TofTimeUnit) is var f1 && tofMicroSeconds(dst.TofTimeUnit) is var f2 && f1 > 0 && f2 > 0) // 261202Cl 追加 (作者の決定、PDIndexer の便り r6 ③): ms を含む組 (旧は値をそのまま返すか、点を除いていた)
                    return [.. x.Select(x => x * f1 / f2)];
            }

            //横軸が波数の時
            if (src.AxisMode == HorizontalAxis.WaveNumber)
            {
                if (src.WaveNumberUnit == dst.WaveNumberUnit)
                    return x;
                else if (src.WaveNumberUnit == LengthUnitEnum.AngstromInverse && dst.WaveNumberUnit == LengthUnitEnum.NanoMeterInverse)
                    return [.. x.Select(x => x * 10)];
                else if (src.WaveNumberUnit == LengthUnitEnum.NanoMeterInverse && dst.WaveNumberUnit == LengthUnitEnum.AngstromInverse)
                    return [.. x.Select(x => x * 0.1)];
            }
        }
        #endregion

        var d = ConvertToD(x, src);

        return ConvertFromD(d, dst);
    }


    /// <summary>全てのxを srcに基づいてd値(nm)に変換</summary>
    /// <param name="x"></param>
    /// <param name="src"></param>
    /// <returns></returns>
    public static double[] ConvertToD(double[] x, HorizontalAxisProperty src)
    {
        var d = Array.Empty<double>();
        if (src.AxisMode == HorizontalAxis.d)
        {
            if (src.DspacingUnit == LengthUnitEnum.Angstrom)
                d = x.Select(d => d * 0.1).ToArray();
            else if (src.DspacingUnit == LengthUnitEnum.NanoMeter)
                d = x;
        }

        else if (src.AxisMode == HorizontalAxis.Angle)
        {
            d = src.TwoThetaUnit switch
            {
                AngleUnitEnum.Degree => TwoThetaInDegreeToD(x, src.WaveLength),
                AngleUnitEnum.Radian => TwoThetaInRadianToD(x, src.WaveLength),
                AngleUnitEnum.CentiDegree => TwoThetaInCentiDegreeToD(x, src.WaveLength),
                AngleUnitEnum.MilliRadian => TwoThetaInMilliRadianToD(x, src.WaveLength),
                _ => TwoThetaInDegreeToD(x, src.WaveLength),
            };
        }
        else if (src.AxisMode == HorizontalAxis.EnergyXray || src.AxisMode == HorizontalAxis.EnergyElectron || src.AxisMode == HorizontalAxis.EnergyNeutron)
        {
            var energy = Array.Empty<double>();
            if (src.EnergyUnit == EnergyUnitEnum.eV)
                energy = x;
            else if (src.EnergyUnit == EnergyUnitEnum.KeV)
                energy = [.. x.Select(x => x * 1_000)];
            else if (src.EnergyUnit == EnergyUnitEnum.MeV)
                energy = [.. x.Select(x => x * 1_000_000)];

            if (src.AxisMode == HorizontalAxis.EnergyXray)
                d = XrayEnergyToD(energy, src.EnergyTakeoffAngle);
            else if (src.AxisMode == HorizontalAxis.EnergyElectron)
                d = ElectronEnergyToD(energy, src.EnergyTakeoffAngle);
            else if (src.AxisMode == HorizontalAxis.EnergyNeutron)
                d = NeutronEnergyToD(energy, src.EnergyTakeoffAngle);
        }
        else if (src.AxisMode == HorizontalAxis.NeutronTOF)
        {
            var tof = Array.Empty<double>();
            if (src.TofTimeUnit == TimeUnitEnum.MicroSecond)
                tof = x;
            else if (src.TofTimeUnit == TimeUnitEnum.NanoSecond)
                tof = x.Select(x => x / 1000).ToArray();
            else if (src.TofTimeUnit == TimeUnitEnum.MilliSecond) // 261202Cl 追加 (作者の決定、PDIndexer の便り r6 ③)
                tof = x.Select(x => x * 1000).ToArray();
            else if (src.TofTimeUnit == TimeUnitEnum.Seccond) // 261202Cl 追加 (codex2 第 5 回の低 2)
                tof = x.Select(x => x * 1_000_000).ToArray();

            d = NeutronTofToD(tof, src.TofAngle, src.TofLength);
        }
        else if (src.AxisMode == HorizontalAxis.WaveNumber)
        {
            if (src.WaveNumberUnit == LengthUnitEnum.NanoMeterInverse)
                d = WaveNumberToD(x);
            else if (src.WaveNumberUnit == LengthUnitEnum.AngstromInverse)
                d = WaveNumberToD(x.Select(x => x * 10));
        }
        return d;
    }
    /// <summary>xを srcに基づいてd値(nm)に変換</summary>
    /// <param name="x"></param>
    /// <param name="src"></param>
    /// <returns></returns>
    public static double ConvertToD(double x, HorizontalAxisProperty src) => ConvertToD([x], src)[0];

    /// <summary>全てのd値(nm)をdstに基づいて変換</summary>
    /// <param name="d"></param>
    /// <param name="dst"></param>
    /// <returns></returns>
    public static double[] ConvertFromD(double[] d, HorizontalAxisProperty dst)
    {
        #region 最後にd値(nm単位)を目的の軸に変換
        if (dst.AxisMode == HorizontalAxis.Angle)
        {
            return dst.TwoThetaUnit switch
            {
                AngleUnitEnum.Degree => DToTwoThetaInDegree(d, dst.WaveLength),
                AngleUnitEnum.Radian => DToTwoThetaInRadian(d, dst.WaveLength),
                AngleUnitEnum.CentiDegree => DToTwoThetaInCentiDegree(d, dst.WaveLength),
                AngleUnitEnum.MilliRadian => DToTwoThetaInMilliRadian(d, dst.WaveLength),
                _ => DToTwoThetaInDegree(d, dst.WaveLength),
            };
        }
        else if (dst.AxisMode == HorizontalAxis.d)
            return dst.DspacingUnit == LengthUnitEnum.NanoMeter ? d : d.Select(d => d * 10).ToArray();
        else if (dst.AxisMode == HorizontalAxis.EnergyXray || dst.AxisMode == HorizontalAxis.EnergyElectron || dst.AxisMode == HorizontalAxis.EnergyNeutron)
        {
            double[] energy = [];
            if (dst.AxisMode == HorizontalAxis.EnergyXray)
                energy = DToXrayEnergy(d, dst.EnergyTakeoffAngle);
            else if (dst.AxisMode == HorizontalAxis.EnergyElectron)
                energy = DToElectronEnergy(d, dst.EnergyTakeoffAngle);
            else if (dst.AxisMode == HorizontalAxis.EnergyNeutron)
                energy = DToNeutronEnergy(d, dst.EnergyTakeoffAngle);

            if (dst.EnergyUnit == EnergyUnitEnum.eV)
                return energy;
            else if (dst.EnergyUnit == EnergyUnitEnum.KeV)
                return [.. energy.Select(e => e / 1_000)];
            else if (dst.EnergyUnit == EnergyUnitEnum.MeV)
                return [.. energy.Select(e => e / 1_000_000)];
        }
        else if (dst.AxisMode == HorizontalAxis.NeutronTOF)
        {
            d = DToTOF(d, dst.TofAngle, dst.TofLength);
            if (dst.TofTimeUnit == TimeUnitEnum.MicroSecond)
                return d;
            else if (dst.TofTimeUnit == TimeUnitEnum.NanoSecond)
                return [.. d.Select(d => d * 1_000)];
            else if (dst.TofTimeUnit == TimeUnitEnum.MilliSecond) // 261202Cl 追加 (作者の決定、PDIndexer の便り r6 ③。旧は µs の値をそのまま返した)
                return [.. d.Select(d => d / 1_000)];
            else if (dst.TofTimeUnit == TimeUnitEnum.Seccond) // 261202Cl 追加 (codex2 第 5 回の低 2)
                return [.. d.Select(d => d / 1_000_000)];
        }
        else if (dst.AxisMode == HorizontalAxis.WaveNumber)
        {
            d = DToWaveNumber(d);
            if (dst.WaveNumberUnit == LengthUnitEnum.NanoMeterInverse)
                return d;
            else if (dst.WaveNumberUnit == LengthUnitEnum.AngstromInverse)
                return d.Select(d => d / 10).ToArray();
        }
        #endregion

        return d;
    }

    /// <summary>d値(nm)をdstに基づいて変換</summary>
    /// <param name="d"></param>
    /// <param name="dst"></param>
    /// <returns></returns>
    public static double ConvertFromD(double d, HorizontalAxisProperty dst) => ConvertFromD([d], dst)[0];

    #region 横軸を変換するメソッド群

    /// <summary>d -> Wavenumber  d値(nm)を与えると、波数(2π/nm)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double DToWaveNumber(double d) => Math.PI * 2 / d;
    /// <summary>d -> Wavenumber  d値(nm)を与えると、波数(2π/nm)を返す</summary>
    /// <param name="d"></param>
    /// <returns></returns>
    public static double[] DToWaveNumber(IEnumerable<double> d) => d.Select(e => Math.PI * 2 / e).ToArray();


    /// <summary>Wavenumber -> d   波数(2π/nm)を与えると、仮想的なd値(nm)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double WaveNumberToD(double wavenumber) => Math.PI * 2 / wavenumber;
    /// <summary>Wavenumber -> d   波数(2π/nm)を与えると、仮想的なd値(nm)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] WaveNumberToD(IEnumerable<double> wavenumber) => wavenumber.Select(e => Math.PI * 2 / e).ToArray();


    /// <summary>TOF -> d   TOF(μs)と取り出し角(radian)、距離(m)を与えると、ブラッグ条件を満たすd値(nm)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double NeutronTofToD(double TOF, double angle, double length) => UniversalConstants.Convert.NeutronVelocityToWavelength(length / TOF) / Math.Sin(angle / 2) / 2.0;
    /// <summary>TOF -> d   TOF(μs)と取り出し角(radian)、距離(m)を与えると、ブラッグ条件を満たすd値(nm)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] NeutronTofToD(IEnumerable<double> TOF, double angle, double length) => TOF.Select(e => UniversalConstants.Convert.NeutronVelocityToWavelength(length / e) / Math.Sin(angle / 2) / 2.0).ToArray();


    /// <summary>d -> TOF   d値(nm)と仮想的な取り出し角(radian)、距離(m)を与えると、ブラッグ条件を満たす仮想的なTOF(μs)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double DToTOF(double d, double angle, double length) => length / UniversalConstants.Convert.WavelengthToNeutronVelocity(2.0 * d * Math.Sin(angle / 2));
    /// <summary>d -> TOF   d値(nm)と仮想的な取り出し角(radian)、距離(m)を与えると、ブラッグ条件を満たす仮想的なTOF(μs)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] DToTOF(IEnumerable<double> d, double angle, double length) => d.Select(e => length / UniversalConstants.Convert.WavelengthToNeutronVelocity(2.0 * e * Math.Sin(angle / 2))).ToArray();


    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な電磁波のエネルギー(eV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double DToXrayEnergy(double d, double takeoffAngle) => UniversalConstants.Convert.WavelengthToXrayEnergy(2.0 * d * Math.Sin(takeoffAngle / 2.0));
    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な電磁波のエネルギー(eV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] DToXrayEnergy(IEnumerable<double> d, double takeoffAngle) => d.Select(e => UniversalConstants.Convert.WavelengthToXrayEnergy(2.0 * e * Math.Sin(takeoffAngle / 2.0))).ToArray();


    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な電子のエネルギー(keV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double DToElectronEnergy(double d, double takeoffAngle) => UniversalConstants.Convert.WaveLengthToElectronEnergy(2.0 * d * Math.Sin(takeoffAngle / 2.0)) * 1000;
    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な電子のエネルギー(keV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] DToElectronEnergy(IEnumerable<double> d, double takeoffAngle) => d.Select(e => UniversalConstants.Convert.WaveLengthToElectronEnergy(2.0 * e * Math.Sin(takeoffAngle / 2.0)) * 1000).ToArray();


    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な中性子のエネルギー(eV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double DToNeutronEnergy(double d, double takeoffAngle) => UniversalConstants.Convert.WaveLengthToNeutronEnergy(2.0 * d * Math.Sin(takeoffAngle / 2.0));
    /// <summary>d -> E   面間隔d(nm)と仮想的な取り出し角(2Θ)を与えるとブラッグ条件を満たす仮想的な中性子のエネルギー(eV)を返す</summary>
    /// <param name="d"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] DToNeutronEnergy(IEnumerable<double> d, double takeoffAngle) => d.Select(e => UniversalConstants.Convert.WaveLengthToNeutronEnergy(2.0 * e * Math.Sin(takeoffAngle / 2.0))).ToArray();


    /// <summary>E -> d  電磁波のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double XrayEnergyToD(double energy, double takeoffAngle) => UniversalConstants.Convert.EnergyToXrayWaveLength(energy) / 2.0 / Math.Sin(takeoffAngle / 2.0);
    /// <summary>E -> d  電磁波のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] XrayEnergyToD(IEnumerable<double> energy, double takeoffAngle) => energy.Select(e => UniversalConstants.Convert.EnergyToXrayWaveLength(e) / 2.0 / Math.Sin(takeoffAngle / 2.0)).ToArray();


    /// <summary>E -> d  電子のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double ElectronEnergyToD(double energy, double takeoffAngle) => UniversalConstants.Convert.EnergyToElectronWaveLength(energy / 1000) / 2.0 / Math.Sin(takeoffAngle / 2.0);
    /// <summary>E -> d  電子のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] ElectronEnergyToD(IEnumerable<double> energy, double takeoffAngle) => energy.Select(e => UniversalConstants.Convert.EnergyToElectronWaveLength(e / 1000) / 2.0 / Math.Sin(takeoffAngle / 2.0)).ToArray();


    /// <summary>E -> d  中性子のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double NeutronEnergyToD(double energy, double takeoffAngle) => UniversalConstants.Convert.EnergyToNeutronWaveLength(energy) / 2.0 / Math.Sin(takeoffAngle / 2.0);
    /// <summary>E -> d  中性子のエネルギー(eV)と取り出し角を与えるとブラッグ条件を満たす面間隔d(nm)の値を返す</summary>
    /// <param name="energy"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] NeutronEnergyToD(IEnumerable<double> energy, double takeoffAngle) => energy.Select(e => UniversalConstants.Convert.EnergyToNeutronWaveLength(e) / 2.0 / Math.Sin(takeoffAngle / 2.0)).ToArray();





    /// <summary>E -> 2θ  電磁波のエネルギー(eV)、取り出し角(takeoffAngle)、仮想的な入射線の波長(nm)を与えると仮想的な回折角を返す</summary>
    /// <param name="energy"></param>
    /// <param name="waveLength"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double XrayEnergyToTwoTheta(double energy, double takeoffAngle, double waveLength) => 2 * Math.Asin(waveLength / 2.0 / XrayEnergyToD(energy, takeoffAngle));
    /// <summary>E -> 2θ  電磁波のエネルギー(eV)、取り出し角(takeoffAngle)、仮想的な入射線の波長(nm)を与えると仮想的な回折角を返す</summary>
    /// <param name="energy"></param>
    /// <param name="waveLength"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] XrayEnergyToTwoTheta(IEnumerable<double> energy, double takeoffAngle, double waveLength) => energy.Select(e => 2 * Math.Asin(waveLength / 2.0 / XrayEnergyToD(e, takeoffAngle))).ToArray();


    /// <summary>2θ -> E  ブラッグ角と、入射線波長(nm)、仮想的なEDX取り出し角(takeoffAngle)からブラッグ条件を満たす仮想的な電磁波波長(nm)をかえす</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double TwoThetaToXrayEnergy(double twoTheta, double waveLength, double takeoffAngle) => DToXrayEnergy(waveLength / 2.0 / Math.Sin(twoTheta / 2.0), takeoffAngle);
    /// <summary>2θ -> E  ブラッグ角と、入射線波長(nm)、仮想的なEDX取り出し角(takeoffAngle)からブラッグ条件を満たす仮想的な電磁波波長(nm)をかえす</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <param name="takeoffAngle"></param>
    /// <returns></returns>
    public static double[] TwoThetaToXrayEnergy(IEnumerable<double> twoTheta, double waveLength, double takeoffAngle) => twoTheta.Select(e => DToXrayEnergy(waveLength / 2.0 / Math.Sin(e / 2.0), takeoffAngle)).ToArray();

    /// <summary>2θ(rad) -> d(nm)   ブラッグ角(radian)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double TwoThetaInRadianToD(double twoTheta, double waveLength) => waveLength / Math.Sin(twoTheta / 2.0) / 2.0;
    
    /// <summary>2θ(rad) -> d(nm)   ブラッグ角(radian)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double[] TwoThetaInRadianToD(IEnumerable<double> twoTheta, double waveLength) => [.. twoTheta.Select(e => waveLength / Math.Sin(e / 2.0) / 2.0)];

    /// <summary>2θ(rad) -> d(nm)   ブラッグ角(radian)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double[] TwoThetaInMilliRadianToD(IEnumerable<double> twoTheta, double waveLength) => [.. twoTheta.Select(e => waveLength / Math.Sin(e / 1000 / 2.0) / 2.0)];

    /// <summary>2θ(deg) -> d(nm)   ブラッグ角(degree)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double TwoThetaInDegreeToD(double twoTheta, double waveLength) => waveLength / Math.Sin(twoTheta / 180.0 * Math.PI / 2.0) / 2.0;
    
    /// <summary>2θ(deg) -> d(nm)   ブラッグ角(degree)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double[] TwoThetaInDegreeToD(IEnumerable<double> twoTheta, double waveLength) => [.. twoTheta.Select(e => waveLength / Math.Sin(e / 180.0 * Math.PI / 2.0) / 2.0)];


    /// <summary>2θ(deg) -> d(nm)   ブラッグ角(centi-degree)と入射線波長からブラッグ条件を満たす面間隔d(nm)を返す</summary>
    /// <param name="twoTheta"></param>
    /// <param name="waveLength"></param>
    /// <returns></returns>
    public static double[] TwoThetaInCentiDegreeToD(IEnumerable<double> twoTheta, double waveLength) => [.. twoTheta.Select(e => waveLength / Math.Sin(e / 100.0 / 180.0 * Math.PI / 2.0) / 2.0)];


    /// <summary>d(nm) -> 2θ(rad) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double DToTwoThetaInRadian(double d, double wavelength) => 2 * Math.Asin(wavelength / 2.0 / d);

    /// <summary>d(nm) -> 2θ(rad) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double[] DToTwoThetaInRadian(IEnumerable<double> d, double wavelength) => [.. d.Select(e => 2 * Math.Asin(wavelength / 2.0 / e))];

    /// <summary>d(nm) -> 2θ(mrad) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double[] DToTwoThetaInMilliRadian(IEnumerable<double> d, double wavelength) => [.. d.Select(e => 2 * Math.Asin(wavelength / 2.0 / e) * 1000.0)];

    /// <summary>d(nm) -> 2θ(deg) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double DToTwoThetaInDegree(double d, double wavelength) => 2 * Math.Asin(wavelength / 2.0 / d) / Math.PI * 180;
    
    /// <summary>d(nm) -> 2θ(deg) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double[] DToTwoThetaInDegree(IEnumerable<double> d, double wavelength) => [.. d.Select(e => 2 * Math.Asin(wavelength / 2.0 / e) / Math.PI * 180)];

    /// <summary>d(nm) -> 2θ(centi-deg) 面間隔d(nm)と仮想的な入射線の波長(nm)を与えるとブラッグ条件を満たす仮想的な回折角(2θ)を返す</summary>
    /// <param name="wavelength"></param>
    /// <returns></returns>
    public static double[] DToTwoThetaInCentiDegree(IEnumerable<double> d, double wavelength) => [.. d.Select(e => 2 * Math.Asin(wavelength / 2.0 / e) / Math.PI * 180 * 100.0)];



    #endregion 横軸を変換するメソッド群
}
#endregion

#region 古いDiffractionProfileクラス 後方互換性のために維持
[Serializable]
public class DiffractionProfile : ICloneable
{
    public object Clone()
    {
        DiffractionProfile dp = (DiffractionProfile)this.MemberwiseClone();
        dp.OriginalProfile = (Profile)this.OriginalProfile.Clone();
        dp.Profile = (Profile)this.Profile.Clone();
        dp.InterpolatedProfile = (Profile)this.InterpolatedProfile.Clone();
        dp.SmoothedProfile = (Profile)this.SmoothedProfile.Clone();
        dp.Kalpha2RemovedProfile = (Profile)this.Kalpha2RemovedProfile.Clone();
        dp.ConvertedProfile = (Profile)this.ConvertedProfile.Clone();
        dp.BackgroundProfile = (Profile)this.BackgroundProfile.Clone();
        return dp;
    }

    //Masking関連ここから
    [Serializable]
    public class MaskingRange
    {
        public double[] X = new double[2];
        public override string ToString()
            => X[0] < X[1] ? $"{X[0]:g8} - {X[1]:g8}" : $"{X[1]:g8} - {X[0]:g8}";
    }

    public List<MaskingRange> maskingRanges = [];
    private int interpolationOrder = 2;
    public int InterpolationOrder
    {
        set
        {
            if (value > 0)
            {
                interpolationOrder = value;
            }
        }
        get => interpolationOrder;
    }

    private int interpolationPoints = 20;

    public int InterpolationPoints
    {
        set
        {
            if (value > 0)
            {
                interpolationPoints = value;
            }
        }
        get => interpolationPoints;
    }

    public bool DoesMaskAndInterpolate = false;
    //Masking関連ここまで
    public Profile OriginalProfile;//ソースのプロファイル

    public PointD[] BgPoints;

    [XmlIgnore]
    public Profile ConvertedProfile;//軸変換後のプロファイル

    [XmlIgnore]
    public Profile InterpolatedProfile;//

    [XmlIgnore]
    public Profile SmoothedProfile;//

    [XmlIgnore]
    public Profile Kalpha2RemovedProfile;//

    [XmlIgnore]
    public Profile BackgroundProfile;

    [XmlIgnore]
    public Profile Profile;

    public HorizontalAxis SrcAxisMode;
    public double SrcWaveLength;
    public double SrcTakeoffAngle;

    public double SrcTofAngle;
    public double SrcTofLength;

    /// <summary>プロファイルモード</summary>
    public DiffractionProfileMode Mode = DiffractionProfileMode.Concentric;

    public HorizontalAxis DestAxisMode;
    public double DestWaveLength;
    public double DestTakeoffAngle;
    public double DestTofAngle;
    public double DestTofLength;

    //ノーマライズ関連ここから
    /// <summary>強度のノーマライズをするかどうか</summary>
    public bool DoesNormarizeIntensity = false;

    /// <summary>縦軸にかける係数</summary>
    public double NormarizeRangeStart = 0;

    public double NormarizeRangeEnd = 180;
    public bool NormarizeAsAverage = true;
    public double NormarizeIntensity = 1000;

    //スムージング関連ここから
    public bool DoesSmoothing = false;

    public int SazitkyGorayM = 3, SazitkyGorayN = 3;

    //2θシフトここから
    public bool DoesTwoThetaOffset = false;

    public double TwoThetaOffsetCoeff0 = 0, TwoThetaOffsetCoeff1 = 0, TwoThetaOffsetCoeff2 = 0;

    //Kalpha2除去ここから
    public bool DoesRemoveKalpha2 = false;

    public double Kalpha1 = 0, Kalpha2 = 0;

    //shift関連
    public bool IsShiftX = false;

    public double ShiftX = 0;

    //FFT関連
    public bool DoesBandpassFilter = false;

    public bool DoesLowPath = false, DoesHighPath = false;
    public double LowPathLimit = double.NaN, HighPathLimit = double.NaN;

    /// <summary>count per second モードかどうか</summary>
    public bool IsCPS = true;

    /// <summary>露出時間</summary>
    public double ExposureTime = 1;

    /// <summary>縦軸をログスケールにするかどうか</summary>
    public bool IsLogIntensity = false;

    //描画線の設定
    public float LineWidth = 1f;

    public int? ColorARGB;

    //生データの波の種類、波長など
    public WaveSource WaveSource;

    public WaveColor WaveColor;
    public int XrayElementNumber;
    public XrayLine XrayLine;
    public double ElectronAccVolatage;

    //バックグランド設定関連
    public int BgPointsNumber = 15;

    public bool SubtractBackground = false;
    public BackgroundMode BgMode = BackgroundMode.BSplineCurve;
    public Profile? BackgroundReferrenceProfile = null;
    public double BackgroundReferrenceScale = 1;

    public string? Name;

    public string? Comment { get; set; }

    public bool IsLPOmain = false;
    public bool IsLPOchild = false;

    public double[]? ImageArray = null;
    public double ImageScale = 0;
    public int ImageWidth = 0;
    public int ImageHeight = 0;


    public DiffractionProfile2 ConvertToDiffractionProfile2()
    {
        return new DiffractionProfile2()
        {
            BackgroundProfile = BackgroundProfile,
            BackgroundReferrenceProfile = BackgroundReferrenceProfile,
            BackgroundReferrenceScale = BackgroundReferrenceScale,
            BgMode = BgMode,
            BgPoints = BgPoints,
            BgPointsNumber = BgPointsNumber,
            ColorARGB = ColorARGB,
            Comment = Comment,
            IsLPOmain = IsLPOmain,
            IsLPOchild = IsLPOchild,
            ConvertedProfile = ConvertedProfile,
            DoesBandpassFilter = DoesBandpassFilter,
            DoesHighPath = DoesHighPath,
            DoesLowPath = DoesLowPath,
            DoesMaskAndInterpolate = DoesMaskAndInterpolate,
            DoesNormarizeIntensity = DoesNormarizeIntensity,
            DoesRemoveKalpha2 = DoesRemoveKalpha2,
            DoesSmoothing = DoesSmoothing,
            DoesTwoThetaOffset = DoesTwoThetaOffset,
            DstProperty = new HorizontalAxisProperty(DestAxisMode, WaveSource, WaveColor,
      DestWaveLength, XrayElementNumber, XrayLine, ElectronAccVolatage, DestTakeoffAngle, DestTofAngle, DestTofLength,
      AngleUnitEnum.Degree, LengthUnitEnum.Angstrom, LengthUnitEnum.NanoMeterInverse, EnergyUnitEnum.eV, TimeUnitEnum.MicroSecond),
            ExposureTime = ExposureTime,
            HighPathLimit = HighPathLimit,
            ImageArray = ImageArray,
            ImageHeight = ImageHeight,
            ImageScale = ImageScale,
            ImageWidth = ImageWidth,
            InterpolatedProfile = InterpolatedProfile,
            InterpolationOrder = InterpolationOrder,
            InterpolationPoints = InterpolationPoints,
            IsCPS = IsCPS,
            IsLogIntensity = IsLogIntensity,
            IsShiftX = IsShiftX,
            Kalpha1 = Kalpha1,
            Kalpha2 = Kalpha2,
            Kalpha2RemovedProfile = Kalpha2RemovedProfile,
            LineWidth = LineWidth,
            LowPathLimit = LowPathLimit,
            maskingRanges = [],
            Mode = Mode,
            Name = Name,
            NormarizeAsAverage = NormarizeAsAverage,
            NormarizeIntensity = NormarizeIntensity,
            NormarizeRangeEnd = NormarizeRangeEnd,
            NormarizeRangeStart = NormarizeRangeStart,
            Profile = Profile,
            SazitkyGorayM = SazitkyGorayM,
            SazitkyGorayN = SazitkyGorayN,
            ShiftX = ShiftX,
            SmoothedProfile = SmoothedProfile,
            SourceProfile = OriginalProfile,
            SrcProperty = new HorizontalAxisProperty(SrcAxisMode, WaveSource, WaveColor,
      SrcWaveLength, 0, XrayLine, ElectronAccVolatage, SrcTakeoffAngle, SrcTofAngle, SrcTofLength,
      AngleUnitEnum.Degree, LengthUnitEnum.Angstrom, LengthUnitEnum.NanoMeterInverse, EnergyUnitEnum.eV, TimeUnitEnum.MicroSecond),
            SubtractBackground = SubtractBackground,
            TwoThetaOffsetCoeff0 = TwoThetaOffsetCoeff0,
            TwoThetaOffsetCoeff1 = TwoThetaOffsetCoeff1,
            TwoThetaOffsetCoeff2 = TwoThetaOffsetCoeff2,
        };

    }


    public DiffractionProfile()
    {
        BgPoints = [];

        OriginalProfile = new Profile();
        ConvertedProfile = new Profile();
        SmoothedProfile = new Profile();
        Kalpha2RemovedProfile = new Profile();
        InterpolatedProfile = new Profile();
        Profile = new Profile();
        BackgroundProfile = new Profile();
        SrcAxisMode = HorizontalAxis.Angle;

        WaveSource = WaveSource.Xray;

        XrayElementNumber = 0;
        XrayLine = XrayLine.Ka1;

        ElectronAccVolatage = 200;

        ColorARGB = Color.Blue.ToArgb();
    }


}

#endregion
