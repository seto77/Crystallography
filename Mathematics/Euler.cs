// 261217Cl 変更: null 許容の注釈
using MathNet.Numerics;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra;
using OpenTK.Mathematics;
using System;
using System.Collections.Generic;
using System.Linq;
//using Windows.Networking.BackgroundTransfer; //260405Cl 未使用のWinRT参照を削除
using DVec = MathNet.Numerics.LinearAlgebra.Double.DenseVector;

namespace Crystallography;

public class Euler
{
    public Euler()
    {
    }

    // 261111Cl 追加: SerchEulerAngleFromZoneAxes (晶帯軸 1〜3 本の 3 つ) の共通部分。
    // 旧は最内ループ (初回は約 39 万回) で毎回 Matrix3D と Vector3D を割り当て、外側の角度の SinCos も毎回計算していた。
    // ここではスカラーで計算し、SinCos と外側の角度だけで決まる積・成分をループの外へ出す。式と加算の順序は旧と同じ
    // (Matrix3D の行列×ベクトル = Dot3 = FMA(a1, b1, FMA(a2, b2, a3 * b3))、Vector3DBase の減算と Length2、偏差の和は軸の順に左から) なので、結果はビット単位で一致する。
    // ⚠ Matrix3D の * 演算子 (Dot3) の式を変えたら、ここも合わせること
    private static Matrix3D serchEulerAngle(ReadOnlySpan<(double X, double Y, double Z)> v, ReadOnlySpan<(double X, double Y, double Z)> V, int iteration, double window)
    {
        double Phi, phi1, phi2, PhiStart, PhiEnd, phi1Start, phi1End, phi2Start, phi2End, step, PhiBest, phi1Best, phi2Best;
        double dev, devTemp;
        PhiStart = phi1Start = phi2Start = -Math.PI;
        PhiEnd = phi1End = phi2End = Math.PI * 1.001;
        step = Math.PI / 36.0;
        dev = double.PositiveInfinity;
        PhiBest = double.PositiveInfinity;
        phi1Best = double.PositiveInfinity;
        phi2Best = double.PositiveInfinity;

        double cosP, sinP, cosP1, sinP1, cosP2, sinP2;
        Span<double> mvZ = stackalloc double[v.Length]; // 回転後の Z 成分 (Phi と phi1 だけで決まる)

        for (int n = 0; n < iteration; n++)
        {
            for (Phi = PhiStart; Phi <= PhiEnd; Phi += step)
            {
                (sinP, cosP) = Math.SinCos(Phi);
                for (phi1 = phi1Start; phi1 <= phi1End; phi1 += step)
                {
                    (sinP1, cosP1) = Math.SinCos(phi1);
                    // 旧の m = new Matrix3D(e11, e21, e31, e12, e22, e32, e13, e23, e33) の成分 (引数は列の順)。式の左結合は旧のまま
                    double cosP_sinP1 = cosP * sinP1, cosP_cosP1 = cosP * cosP1;
                    double E31 = sinP * sinP1, E32 = -sinP * cosP1, E33 = cosP;
                    for (int k = 0; k < v.Length; k++) // (m * v[k]).Z = Dot3(E31, x, E32, y, E33, z)
                        mvZ[k] = Math.FusedMultiplyAdd(E31, v[k].X, Math.FusedMultiplyAdd(E32, v[k].Y, E33 * v[k].Z));
                    for (phi2 = phi2Start; phi2 <= phi2End; phi2 += step)
                    {
                        (sinP2, cosP2) = Math.SinCos(phi2);
                        double E11 = cosP2 * cosP1 - cosP_sinP1 * sinP2, E21 = -sinP2 * cosP1 - cosP_sinP1 * cosP2;
                        double E12 = cosP2 * sinP1 + cosP_cosP1 * sinP2, E22 = -sinP2 * sinP1 + cosP_cosP1 * cosP2;
                        double E13 = sinP2 * sinP, E23 = cosP2 * sinP;
                        devTemp = 0;
                        for (int k = 0; k < v.Length; k++)
                        {
                            // (m * v[k] - V[k]).Length2。(m * v).X = Dot3(E11, x, E12, y, E13, z)、.Y = Dot3(E21, x, E22, y, E23, z)
                            double dx = Math.FusedMultiplyAdd(E11, v[k].X, Math.FusedMultiplyAdd(E12, v[k].Y, E13 * v[k].Z)) - V[k].X;
                            double dy = Math.FusedMultiplyAdd(E21, v[k].X, Math.FusedMultiplyAdd(E22, v[k].Y, E23 * v[k].Z)) - V[k].Y;
                            double dz = mvZ[k] - V[k].Z;
                            double l2 = dx * dx + dy * dy + dz * dz;
                            devTemp = k == 0 ? l2 : devTemp + l2;
                        }
                        if (dev > devTemp)
                        {
                            dev = devTemp;
                            PhiBest = Phi;
                            phi1Best = phi1;
                            phi2Best = phi2;
                        }
                    }
                }
            }
            if (double.IsInfinity(PhiBest)) break;
            PhiStart = PhiBest - window * step;
            PhiEnd = PhiBest + window * step;
            phi1Start = phi1Best - window * step;
            phi1End = phi1Best + window * step;
            phi2Start = phi2Best - window * step;
            phi2End = phi2Best + window * step;
            step *= 0.4;
        }

        if (phi1Best < -Math.PI) phi1Best += 2 * Math.PI;
        if (phi1Best > Math.PI) phi1Best -= 2 * Math.PI;

        if (phi2Best < -Math.PI) phi2Best += 2 * Math.PI;
        if (phi2Best > Math.PI) phi2Best -= 2 * Math.PI;

        if (PhiBest < -Math.PI) PhiBest += 2 * Math.PI;
        if (PhiBest > Math.PI) PhiBest -= 2 * Math.PI;

        if (PhiBest < 0)
        {
            PhiBest = -PhiBest;

            if (phi1Best < 0) phi1Best += Math.PI;
            else phi1Best -= Math.PI;

            if (phi2Best < 0) phi2Best += Math.PI;
            else phi2Best -= Math.PI;
        }

        (sinP, cosP) = Math.SinCos(PhiBest);
        (sinP1, cosP1) = Math.SinCos(phi1Best);
        (sinP2, cosP2) = Math.SinCos(phi2Best);
        return new Matrix3D(
                            cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            sinP2 * sinP, cosP2 * sinP, cosP
                            );
    }

    //zaがtilt,azimuthに一致するようなオイラー角を返す
    public static Matrix3D SerchEulerAngleFromZoneAxes(ZoneAxis za, Crystal cry)
    {
        double tilt1 = za.tilt1;
        double tilt2 = za.tilt2;
        // 261105Cl: ZoneAxis の [uvw] を教科書の向き g₁×g₂ に変えた (FindZoneAxis.cs) ので、ここ (と下の 2 つの関数) では旧の向き −(g₁×g₂) に
        //   戻してビームの向きに合わせる。表示の約束だけを変え、求まる方位は旧と同じ (符号の反転は浮動小数点でも厳密なので結果はビット単位で一致)
        //var v = Vector3D.Normarize(za.u * cry.A_Axis + za.v * cry.B_Axis + za.w * cry.C_Axis); // 261105Cl 変更前
        if (cry.A_Axis == null) cry.SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (Crystal.SetPlanes などと同じ。以前は NRE)
        var v = Vector3D.Normarize((-za.u) * cry.A_Axis! + (-za.v) * cry.B_Axis! + (-za.w) * cry.C_Axis!); // 261105Cl 変更

        var (sinTilt1, cosTilt1) = Math.SinCos(tilt1);
        var (sinTilt2, cosTilt2) = Math.SinCos(tilt2);
        //Vector3D V = new(-sinTilt1, -cosTilt1 * sinTilt2, cosTilt1 * cosTilt1);
        Vector3D V = new(-sinTilt1, -cosTilt1 * sinTilt2, cosTilt1 * cosTilt2); // 260718Cl: Z 成分が cosTilt1*cosTilt1 で |V|≠1 になるコピペバグを修正。2軸版/3軸版 (下方) は全て cosTilt*cosAzimuth の形で、単一軸版では tilt2 が azimuth の役を担う

        return serchEulerAngle([(v.X, v.Y, v.Z)], [(V.X, V.Y, V.Z)], 15, 1.5); // 261111Cl 変更: 共通関数へ (結果はビット一致)

        #region 261111Cl 変更前 (探索本体。serchEulerAngle へまとめた)

        //double Phi, phi1, phi2, PhiStart, PhiEnd, phi1Start, phi1End, phi2Start, phi2End, step, PhiBest, phi1Best, phi2Best;
        //double dev, devTemp;
        //PhiStart = phi1Start = phi2Start = -Math.PI;
        //PhiEnd = phi1End = phi2End = Math.PI * 1.001;
        //Matrix3D m;
        //step = Math.PI / 36.0;
        //dev = double.PositiveInfinity;
        //PhiBest = double.PositiveInfinity;
        //phi1Best = double.PositiveInfinity;
        //phi2Best = double.PositiveInfinity;

        //double cosP, sinP, cosP1, sinP1, cosP2, sinP2;

        //for (int n = 0; n < 15; n++)
        //{
            //for (Phi = PhiStart; Phi <= PhiEnd; Phi += step)
                //for (phi1 = phi1Start; phi1 <= phi1End; phi1 += step)
                    //for (phi2 = phi2Start; phi2 <= phi2End; phi2 += step)
                    //{
                        //(sinP, cosP) = Math.SinCos(Phi);
                        //(sinP1, cosP1) = Math.SinCos(phi1);
                        //(sinP2, cosP2) = Math.SinCos(phi2);
                        //m = new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
                        //devTemp = (m * v - V).Length2;
                        //if (dev > devTemp)
                        //{
                            //dev = devTemp;
                            //PhiBest = Phi;
                            //phi1Best = phi1;
                            //phi2Best = phi2;
                        //}
                    //}
            //if (double.IsInfinity(PhiBest)) break;
            //PhiStart = PhiBest - 1.5 * step;
            //PhiEnd = PhiBest + 1.5 * step;
            //phi1Start = phi1Best - 1.5 * step;
            //phi1End = phi1Best + 1.5 * step;
            //phi2Start = phi2Best - 1.5 * step;
            //phi2End = phi2Best + 1.5 * step;
            //step *= 0.4;
        //}

        //if (phi1Best < -Math.PI) phi1Best += 2 * Math.PI;
        //if (phi1Best > Math.PI) phi1Best -= 2 * Math.PI;

        //if (phi2Best < -Math.PI) phi2Best += 2 * Math.PI;
        //if (phi2Best > Math.PI) phi2Best -= 2 * Math.PI;

        //if (PhiBest < -Math.PI) PhiBest += 2 * Math.PI;
        //if (PhiBest > Math.PI) PhiBest -= 2 * Math.PI;

        //if (PhiBest < 0)
        //{
            //PhiBest = -PhiBest;

            //if (phi1Best < 0) phi1Best += Math.PI;
            //else phi1Best -= Math.PI;

            //if (phi2Best < 0) phi2Best += Math.PI;
            //else phi2Best -= Math.PI;
        //}

        //(sinP,cosP)  = Math.SinCos(PhiBest);
        //(sinP1,cosP1) = Math.SinCos(phi1Best);
        //(sinP2, cosP2) = Math.SinCos(phi2Best);
        //return new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
        #endregion 261111Cl 変更前
    }

    //za1がtilt1,azimuth1に、za2がtilt2,azimuth2になるべく一致するようなオイラー角を返す
    public static Matrix3D SerchEulerAngleFromZoneAxes(ZoneAxis za1, ZoneAxis za2, Crystal cry)
    {
        double tilt1 = za1.tilt1;
        double azimuth1 = za1.tilt2;
        double tilt2 = za2.tilt1;
        double azimuth2 = za2.tilt2;

        if (cry.A_Axis == null) cry.SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (Crystal.SetPlanes などと同じ。以前は NRE)
        //var v1 = Vector3DBase.Normarize(za1.u * cry.A_Axis + za1.v * cry.B_Axis + za1.w * cry.C_Axis); // 261105Cl 変更前
        var v1 = Vector3DBase.Normarize((-za1.u) * cry.A_Axis! + (-za1.v) * cry.B_Axis! + (-za1.w) * cry.C_Axis!); // 261105Cl 変更
        //var v2 = Vector3DBase.Normarize(za2.u * cry.A_Axis + za2.v * cry.B_Axis + za2.w * cry.C_Axis); // 261105Cl 変更前
        var v2 = Vector3DBase.Normarize((-za2.u) * cry.A_Axis! + (-za2.v) * cry.B_Axis! + (-za2.w) * cry.C_Axis!); // 261105Cl 変更

        var (sinTilt1, cosTilt1) = Math.SinCos(tilt1);
        var (sinAzimuth1, cosAzimuth1) = Math.SinCos(azimuth1);
        var V1 = new Vector3D(-sinTilt1, -cosTilt1 * sinAzimuth1, cosTilt1 * cosAzimuth1);


        var (sinTilt2, cosTilt2) = Math.SinCos(tilt2);
        var (sinAzimuth2, cosAzimuth2) = Math.SinCos(azimuth2);
        var V2 = new Vector3D(-sinTilt2, -cosTilt2 * sinAzimuth2, cosTilt2 * cosAzimuth2);

        return serchEulerAngle([(v1.X, v1.Y, v1.Z), (v2.X, v2.Y, v2.Z)], [(V1.X, V1.Y, V1.Z), (V2.X, V2.Y, V2.Z)], 15, 1.5); // 261111Cl 変更: 共通関数へ (結果はビット一致)

        #region 261111Cl 変更前 (探索本体。serchEulerAngle へまとめた)

        //double Phi, phi1, phi2, PhiStart, PhiEnd, phi1Start, phi1End, phi2Start, phi2End, step, PhiBest, phi1Best, phi2Best;
        //double dev, devTemp;
        //PhiStart = phi1Start = phi2Start = -Math.PI;
        //PhiEnd = phi1End = phi2End = Math.PI * 1.001;
        //Matrix3D m;
        //step = Math.PI / 36.0;
        //dev = double.PositiveInfinity;
        //PhiBest = double.PositiveInfinity;
        //phi1Best = double.PositiveInfinity;
        //phi2Best = double.PositiveInfinity;

        //double cosP, sinP, cosP1, sinP1, cosP2, sinP2;

        //for (int n = 0; n < 15; n++)
        //{
            //for (Phi = PhiStart; Phi <= PhiEnd; Phi += step)
                //for (phi1 = phi1Start; phi1 <= phi1End; phi1 += step)
                    //for (phi2 = phi2Start; phi2 <= phi2End; phi2 += step)
                    //{
                        //(sinP, cosP) = Math.SinCos(Phi);
                        //(sinP1, cosP1) = Math.SinCos(phi1);
                        //(sinP2, cosP2) = Math.SinCos(phi2);
                        //m = new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
                        //devTemp = (m * v1 - V1).Length2 + (m * v2 - V2).Length2;
                        //if (dev > devTemp)
                        //{
                            //dev = devTemp;
                            //PhiBest = Phi;
                            //phi1Best = phi1;
                            //phi2Best = phi2;
                        //}
                    //}
            //if (double.IsInfinity(PhiBest)) break;
            //PhiStart = PhiBest - 1.5 * step;
            //PhiEnd = PhiBest + 1.5 * step;
            //phi1Start = phi1Best - 1.5 * step;
            //phi1End = phi1Best + 1.5 * step;
            //phi2Start = phi2Best - 1.5 * step;
            //phi2End = phi2Best + 1.5 * step;
            //step *= 0.4;
        //}

        //if (phi1Best < -Math.PI) phi1Best += 2 * Math.PI;
        //if (phi1Best > Math.PI) phi1Best -= 2 * Math.PI;

        //if (phi2Best < -Math.PI) phi2Best += 2 * Math.PI;
        //if (phi2Best > Math.PI) phi2Best -= 2 * Math.PI;

        //if (PhiBest < -Math.PI) PhiBest += 2 * Math.PI;
        //if (PhiBest > Math.PI) PhiBest -= 2 * Math.PI;

        //if (PhiBest < 0)
        //{
            //PhiBest = -PhiBest;

            //if (phi1Best < 0) phi1Best += Math.PI;
            //else phi1Best -= Math.PI;

            //if (phi2Best < 0) phi2Best += Math.PI;
            //else phi2Best -= Math.PI;
        //}

         //(sinP, cosP) = Math.SinCos(PhiBest);
         //(sinP1, cosP1) = Math.SinCos(phi1Best);
         //(sinP2, cosP2) = Math.SinCos(phi2Best);
        //return new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
        #endregion 261111Cl 変更前
    }

    //za1がtilt1,azimuth1に、za2がtilt2,azimuth2に、za3がなるべくtilt3,azimuth3に一致するようなオイラー角を返す
    public static Matrix3D SerchEulerAngleFromZoneAxes(ZoneAxis za1, ZoneAxis za2, ZoneAxis za3, Crystal cry)
    {
        double tilt1 = za1.tilt1;
        double azimuth1 = za1.tilt2;
        double tilt2 = za2.tilt1;
        double azimuth2 = za2.tilt2;
        double tilt3 = za3.tilt1;
        double azimuth3 = za3.tilt2;

        if (cry.A_Axis == null) cry.SetAxis(); // 261217Cl 追加 (N2-42): 軸 (SetAxis で作る) の無い結晶では作る (Crystal.SetPlanes などと同じ。以前は NRE)
        //var v1 = Vector3DBase.Normarize(za1.u * cry.A_Axis + za1.v * cry.B_Axis + za1.w * cry.C_Axis); // 261105Cl 変更前
        var v1 = Vector3DBase.Normarize((-za1.u) * cry.A_Axis! + (-za1.v) * cry.B_Axis! + (-za1.w) * cry.C_Axis!); // 261105Cl 変更
        //var v2 = Vector3DBase.Normarize(za2.u * cry.A_Axis + za2.v * cry.B_Axis + za2.w * cry.C_Axis); // 261105Cl 変更前
        var v2 = Vector3DBase.Normarize((-za2.u) * cry.A_Axis! + (-za2.v) * cry.B_Axis! + (-za2.w) * cry.C_Axis!); // 261105Cl 変更
        //var v3 = Vector3DBase.Normarize(za3.u * cry.A_Axis + za3.v * cry.B_Axis + za3.w * cry.C_Axis); // 261105Cl 変更前
        var v3 = Vector3DBase.Normarize((-za3.u) * cry.A_Axis! + (-za3.v) * cry.B_Axis! + (-za3.w) * cry.C_Axis!); // 261105Cl 変更

        var (sinTilt1, cosTilt1) = Math.SinCos(tilt1);
        var (sinAzimuth1, cosAzimuth1) = Math.SinCos(azimuth1);
        Vector3D V1 = new(-sinTilt1, -cosTilt1 * sinAzimuth1, cosTilt1 * cosAzimuth1);

        var (sinTilt2, cosTilt2) = Math.SinCos(tilt2);
        var (sinAzimuth2, cosAzimuth2) = Math.SinCos(azimuth2);
        Vector3D V2 = new(-sinTilt2, -cosTilt2 * sinAzimuth2, cosTilt2 * cosAzimuth2);

        var (sinTilt3, cosTilt3) = Math.SinCos(tilt3);
        var (sinAzimuth3, cosAzimuth3) = Math.SinCos(azimuth3);
        Vector3D V3 = new(-sinTilt3, -cosTilt3 * sinAzimuth3, cosTilt3 * cosAzimuth3);

        return serchEulerAngle([(v1.X, v1.Y, v1.Z), (v2.X, v2.Y, v2.Z), (v3.X, v3.Y, v3.Z)], [(V1.X, V1.Y, V1.Z), (V2.X, V2.Y, V2.Z), (V3.X, V3.Y, V3.Z)], 25, 2.5); // 261111Cl 変更: 共通関数へ (結果はビット一致)

        #region 261111Cl 変更前 (探索本体。serchEulerAngle へまとめた)

        //double Phi, phi1, phi2, PhiStart, PhiEnd, phi1Start, phi1End, phi2Start, phi2End, step, PhiBest, phi1Best, phi2Best;
        //double dev, devTemp;
        //PhiStart = phi1Start = phi2Start = -Math.PI;
        //PhiEnd = phi1End = phi2End = Math.PI * 1.001;
        //Matrix3D m;
        //step = Math.PI / 36.0;
        //dev = double.PositiveInfinity;
        //PhiBest = double.PositiveInfinity;
        //phi1Best = double.PositiveInfinity;
        //phi2Best = double.PositiveInfinity;

        //double cosP, sinP, cosP1, sinP1, cosP2, sinP2;

        //for (int n = 0; n < 25; n++)
        //{
            //for (Phi = PhiStart; Phi <= PhiEnd; Phi += step)
                //for (phi1 = phi1Start; phi1 <= phi1End; phi1 += step)
                    //for (phi2 = phi2Start; phi2 <= phi2End; phi2 += step)
                    //{
                        //(sinP, cosP) = Math.SinCos(Phi);
                        //(sinP1,cosP1) = Math.SinCos(phi1);
                        //(sinP2,cosP2) = Math.SinCos(phi2);
                        //m = new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
                        //devTemp = (m * v1 - V1).Length2 + (m * v2 - V2).Length2 + (m * v3 - V3).Length2;
                        //if (dev > devTemp)
                        //{
                            //dev = devTemp;
                            //PhiBest = Phi;
                            //phi1Best = phi1;
                            //phi2Best = phi2;
                        //}
                    //}
            //if (double.IsInfinity(PhiBest)) break;
            //PhiStart = PhiBest - 2.5 * step;
            //PhiEnd = PhiBest + 2.5 * step;
            //phi1Start = phi1Best - 2.5 * step;
            //phi1End = phi1Best + 2.5 * step;
            //phi2Start = phi2Best - 2.5 * step;
            //phi2End = phi2Best + 2.5 * step;
            //step *= 0.4;
        //}

        //if (phi1Best < -Math.PI) phi1Best += 2 * Math.PI;
        //if (phi1Best > Math.PI) phi1Best -= 2 * Math.PI;

        //if (phi2Best < -Math.PI) phi2Best += 2 * Math.PI;
        //if (phi2Best > Math.PI) phi2Best -= 2 * Math.PI;

        //if (PhiBest < -Math.PI) PhiBest += 2 * Math.PI;
        //if (PhiBest > Math.PI) PhiBest -= 2 * Math.PI;

        //if (PhiBest < 0)
        //{
            //PhiBest = -PhiBest;

            //if (phi1Best < 0) phi1Best += Math.PI;
            //else phi1Best -= Math.PI;

            //if (phi2Best < 0) phi2Best += Math.PI;
            //else phi2Best -= Math.PI;
        //}

        //(sinP,cosP) = Math.SinCos(PhiBest);
        //(sinP1,cosP1) = Math.SinCos(phi1Best);
        //(sinP2,cosP2) = Math.SinCos(phi2Best);
        //return new Matrix3D(
                            //cosP2 * cosP1 - cosP * sinP1 * sinP2, -sinP2 * cosP1 - cosP * sinP1 * cosP2, sinP * sinP1,
                            //cosP2 * sinP1 + cosP * cosP1 * sinP2, -sinP2 * sinP1 + cosP * cosP1 * cosP2, -sinP * cosP1,
                            //sinP2 * sinP, cosP2 * sinP, cosP
                            //);
        #endregion 261111Cl 変更前
    }

    /// <summary>回転行列をEuler角(Z-X-Zセッティング)に変換</summary>
    public static (double Phi, double Theta, double Psi) FromMatrix(Matrix3D EulerMatrix)
    {
        if (EulerMatrix.E11 > 1) EulerMatrix.E11 = 1; if (EulerMatrix.E11 < -1) EulerMatrix.E11 = -1;
        if (EulerMatrix.E23 > 1) EulerMatrix.E23 = 1; if (EulerMatrix.E23 < -1) EulerMatrix.E23 = -1;
        if (EulerMatrix.E32 > 1) EulerMatrix.E32 = 1; if (EulerMatrix.E32 < -1) EulerMatrix.E32 = -1;
        if (EulerMatrix.E33 > 1) EulerMatrix.E33 = 1; if (EulerMatrix.E33 < -1) EulerMatrix.E33 = -1;

        double phi, theta = Math.Acos(EulerMatrix.E33), psi;
        double SinTheta = Math.Sqrt(1 - EulerMatrix.E33 * EulerMatrix.E33);
        if (SinTheta == 0)
        {
            psi = 0;
            //261105Cl 変更 (監査 #8): Θ=0 (c∥ビーム) では E11=cos(Φ+Ψ), E12=−sin(Φ+Ψ)、Θ=π では E11=cos(Φ−Ψ), E12=sin(Φ−Ψ)。
            //  Ψ=0 とおいて Φ を符号つきで求める。旧コードは Acos(E11) (常に 0〜π) と E12 の符号の取り違えで Φ の符号が逆になり、
            //  その後に角度を入れると結晶が飛んでいた
            //if (EulerMatrix.E11 == 0 && EulerMatrix.E12 > 0)
            //    phi = Math.PI / 2.0;
            //else if (EulerMatrix.E11 == 0 && EulerMatrix.E12 < 0)
            //    phi = -Math.PI / 2.0;
            //else if (EulerMatrix.E11 == 1)
            //    phi = 0;
            //else if (EulerMatrix.E11 == -1)
            //    phi = Math.PI;
            //else
            //    phi = Math.Acos(EulerMatrix.E11);
            phi = EulerMatrix.E33 > 0 ? Math.Atan2(-EulerMatrix.E12, EulerMatrix.E11) : Math.Atan2(EulerMatrix.E12, EulerMatrix.E11); // 261105Cl
            return (phi, theta, psi);
        }

        // 261230Cl 変更前
        //double CosPhi = -EulerMatrix.E23 / SinTheta;
        //double CosPsi = EulerMatrix.E32 / SinTheta;

        //if (CosPhi > 1) CosPhi = 1; if (CosPhi < -1) CosPhi = -1;
        //if (CosPsi > 1) CosPsi = 1; if (CosPsi < -1) CosPsi = -1;
        double CosPhi = Math.Clamp(-EulerMatrix.E23 / SinTheta, -1, 1); // 261230Cl 変更
        double CosPsi = Math.Clamp(EulerMatrix.E32 / SinTheta, -1, 1); // 261230Cl 変更
        phi = EulerMatrix.E13 > 0 ? Math.Acos(CosPhi) : -Math.Acos(CosPhi);
        psi = EulerMatrix.E31 > 0 ? Math.Acos(CosPsi) : -Math.Acos(CosPsi);

        return (phi, theta, psi);
    }

    /// <summary>Euler角(Z-X-Zセッティング)を回転行列に変換</summary>
    public static Matrix3D ToMatrix(double phi, double theta, double psi)
    {
        var (sinPhi,cosPhi) = Math.SinCos(phi);
        var (sinTheta, cosTheta) = Math.SinCos(theta);
        var (sinPsi, cosPsi) = Math.SinCos(psi);

        return new Matrix3D(
            cosPhi * cosPsi - cosTheta * sinPhi * sinPsi,
            sinPhi * cosPsi + cosTheta * cosPhi * sinPsi,
            sinPsi * sinTheta,

            -cosPhi * sinPsi - cosTheta * sinPhi * cosPsi,
            -sinPhi * sinPsi + cosTheta * cosPhi * cosPsi,
            cosPsi * sinTheta,

            sinTheta * sinPhi,
            -sinTheta * cosPhi,
            cosTheta
            );
    }

    /// <summary>rotに最も近い、任意のセッティングのオイラー角に分解する.</summary>
    /// <param name="settings">settings配列の長さは最大で3. V: 回転軸、Angle: 初期(あるいは固定)角度、Variable: Trueで変数、Falseで固定</param>
    public static double[] DecomposeMatrix2(Matrix3D targetRotation, params (Vector3d Vec, double Angle, bool Variable)[] settings)
    {
        if (!settings.Any(s => s.Variable))
            return settings.Select(s => s.Angle).ToArray();

        // 261230Cl 変更前
        //var rotations = new List<object>();
        //var initialAngles = new List<double>();
        //foreach (var (Vec, Angle, Variable) in settings)
        //{
        //    if (Variable)
        //    {
        //        rotations.Add(new Func<double, Matrix3D>(angle => Matrix3D.Rot(Vec, angle)));
        //        initialAngles.Add(Angle);
        //    }
        //    else
        //        rotations.Add(Matrix3D.Rot(Vec, Angle));
        //}
        double[] initialAngles = [.. settings.Where(s => s.Variable).Select(s => s.Angle)]; // 261230Cl 変更
        var fixedRotations = settings.Select(s => s.Variable ? null : Matrix3D.Rot(s.Vec, s.Angle)).ToArray(); // 261230Cl 変更: 固定の軸の回転行列は先に作っておく。変数の軸は null

        var rotInv = targetRotation.Inverse();

        var func = new Func<Vector<double>, double>(angles =>
        {
            var mat = new Matrix3D();
            var n = 0;
            // 261230Cl 変更前
            //foreach (var o in rotations)
            //    if (o is Matrix3D fixedRot)
            //        mat *= fixedRot;
            //    else if (o is Func<double, Matrix3D> functionalRot)
            //        mat *= functionalRot(angles[n++]);
            for (int i = 0; i < settings.Length; i++)
                mat *= fixedRotations[i] ?? Matrix3D.Rot(settings[i].Vec, angles[n++]); // 261230Cl 変更

            return -(mat * rotInv).SumOfDiagonalCompenent();
        });

        //var temp = func(new DVec([.. initialAngles])); // 261230Cl 変更前: 値を使っていない
        try
        {
            var result = FindMinimum.OfFunction(func, new DVec([.. initialAngles]), 1e-12, 100000).ToList();
            for (int i = 0; i < settings.Length; i++)
                if (!settings[i].Variable)
                    result.Insert(i, settings[i].Angle);
            return [.. result];
        }
        catch
        {
            //return [.. initialAngles]; // 261105Cl 変更前: 可変の角度だけを返していたので、固定の角度があると並びがずれ (要素数も settings より少ない)、呼び出し側で別の軸に代入されていた
            return [.. settings.Select(s => s.Angle)]; // 261105Cl 変更 (監査 G-20): 最小化に失敗したら全軸の初期 (固定) 角度を settings の順で返す
        }
    }

}
