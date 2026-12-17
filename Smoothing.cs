// 261217Cl 変更: null 許容の注釈
using MathNet.Numerics.LinearAlgebra.Double;
using System;
using System.Collections.Generic;

namespace Crystallography;

public class Smoothing
{
    public static Profile SavitzkyGolay(Profile profile, int pointNum, int order)
    {
        //if (pointNum < 2) return Deep.Copy<Profile>(profile);
        //if (pointNum < order + 1) order = pointNum - 1;
        //if (order <= 0) return Deep.Copy<Profile>(profile);
        //if (profile.Pt.Count < 3) return Deep.Copy<Profile>(profile);
        // 261111Cl 変更: 縮退した引数のときの複製を、XML の往復 (Deep.Copy) から Profile.CopyTo() の直接コピーに変える。
        // 点列・誤差・text・LineWidth は同じ値。XML では落ちていた Color (と PointD.Tag) も保たれるようになる
        if (pointNum < 2) return profile.CopyTo();
        if (pointNum < order + 1) order = pointNum - 1;
        if (order <= 0) return profile.CopyTo();
        // if (profile.Pt.Count < 3) return profile.CopyTo(); // 261201Cl 変更前
        if (profile.Pt.Count < Math.Max(3, pointNum)) return profile.CopyTo(); // 261201Cl 変更: 点が窓より少ないときは平滑化しない (別の波長で表示できない点が除かれると、SavitzkyGolayAccuracy が窓の数の点があるものとして読み、例外になった)

        if (Math.Abs((profile.Pt[^1].X - profile.Pt[^2].X) / (profile.Pt[1].X - profile.Pt[0].X) - 1) < 0.000000001)
            return new Profile(SavitzkyGolaySimple([.. profile.Pt], pointNum, order));
        else
            return new Profile(SavitzkyGolayAccuracy([.. profile.Pt], pointNum, order));
    }

    /// <summary>サビツキーゴレイのスムージング</summary>
    /// <param name="profile">フィッティングするプロファイル</param>
    /// <param name="pointNum">ポイント数</param>
    /// <param name="order">次数</param>
    /// <returns></returns>
    public static PointD[] SavitzkyGolaySimple(PointD[] pt, int pointNum, int order)
    {
        PointD[] smoothPt = new PointD[pt.Length];
        for (int i = 0; i < pt.Length; i++)
            smoothPt[i] = new PointD(pt[i].X, pt[i].Y);

        var m1 = new DenseMatrix(pointNum, order + 1);
        for (int j = 0; j < pointNum; j++)
            for (int i = 0; i < order + 1; i++)
                m1[j, i] = Math.Pow(j - pointNum / 2, i);

        if (!m1.TransposeThisAndMultiply(m1).TryInverse(out Matrix? inv))
            return pt;

        var m2 = inv * m1.Transpose();

        double[] a = new double[pointNum];
        for (int i = 0; i < pointNum; i++)
            a[i] = m2[0, i];

        PointD[] tempPt = new PointD[pointNum];
        for (int n = pointNum / 2; n < pt.Length - pointNum / 2; n++)
        {
            Array.Copy(pt, n - pointNum / 2, tempPt, 0, pointNum);
            double y = 0;
            for (int j = 0; j < pointNum; j++)
                y += a[j] * tempPt[j].Y;
            smoothPt[n] = new PointD(smoothPt[n].X, y);
        }
        return smoothPt;
    }

    /// <summary>サビツキーゴレイのスムージング</summary>
    /// <param name="profile">フィッティングするプロファイル</param>
    /// <param name="pointNum">ポイント数</param>
    /// <param name="order">次数</param>
    /// <returns></returns>
    public static PointD[] SavitzkyGolayAccuracy(PointD[] pt, int pointNum, int order)
    {
        PointD[] smoothPt = new PointD[pt.Length];
        for (int i = 0; i < pt.Length; i++)
            smoothPt[i] = new PointD(pt[i].X, pt[i].Y);

        for (int n = 0; n < pt.Length; n++)
        {
            var tempPt = new List<PointD>();
            //まず、この点から前後にPointNumだけ近い点を探す
            for (int j = Math.Max(n - pointNum, 0); j < Math.Min(n + pointNum + 1, pt.Length); j++)
                tempPt.Add(pt[j]);
            while (tempPt.Count > pointNum)
                tempPt.RemoveAt(Math.Abs(tempPt[0].X - pt[n].X) > Math.Abs(tempPt[^1].X - pt[n].X) ? 0 : tempPt.Count - 1);

            //計算精度のため、xの範囲を1から+2に変換する 式は X = c1 x + c2;
            double c1 = 1.0 / (tempPt[^1].X - tempPt[0].X);
            double c2 = 1 - tempPt[0].X * c1;

            var m = new DenseMatrix(pointNum, order + 1);
            var y = new DenseMatrix(pointNum, 1);
            for (int j = 0; j < pointNum; j++)
            {
                y[j, 0] = tempPt[j].Y;
                for (int i = 0; i < order + 1; i++)
                    m[j, i] = Math.Pow(c1 * tempPt[j].X + c2, i);
            }
            //if (!(m.TransposeThisAndMultiply(m)).TryInverse(out Matrix inv))
            if ((m.TransposeThisAndMultiply(m)).TryInverse(out Matrix? inv)) // 260718Cl: 条件が反転しており、逆行列が求まると本体をスキップ (=平滑化が no-op)・失敗時に null の inv を使う状態だった。TryInverse(out Matrix) が常に true を返すバグ (ExtensionMethods.cs) と相殺して例外だけは出ていなかった。成功時にフィット・失敗時は当該点を元の Y のまま残す本来の意図に修正
            {
                var a = inv * m.TransposeThisAndMultiply(y);

                smoothPt[n] = new PointD(smoothPt[n].X, 0);
                for (int j = 0; j < order + 1; j++)
                    smoothPt[n] += new PointD(0, a[j, 0] * Math.Pow(c1 * pt[n].X + c2, j));
            }
        }
        return smoothPt;
    }
}