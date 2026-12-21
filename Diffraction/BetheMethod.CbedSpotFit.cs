using MathNet.Numerics;
using System;
using System.Collections.Generic;
using System.Numerics;

namespace Crystallography;

public partial class BetheMethod
{
    // 261221Ch 追加: Spot ID v2 の完了通知だけに返す。ディスクの結果 (ResultCbed) と混ぜない。
    public sealed record CbedSpotFit(long RunId, Matrix3D BaseRotation, int ThicknessIndex, int Pixel,
        double Thickness, Vector3DBase Direction, double Scale, double Residual);

    // 261221Ch 追加: 所有元から計算専用の worker に写す。観測強度は全スポットの最大値で規格化済み。
    private (int H, int K, int L, double Intensity)[]? cbedSpots;
    internal Action<int, int, double, double>? CbedSpotScoreHookForTest { get; set; } // 261221Ch 追加

    // 261221Ch 追加: 計算側の欠測・重複は除外。観測側の重複は元の順でそれぞれ加算する。
    internal static (int Beam, double Intensity)[] MatchCbedSpots((int, int, int)[] indices,
        (int H, int K, int L, double Intensity)[] spots)
    {
        var lookup = new Dictionary<(int, int, int), int>();
        for (int i = 0; i < indices.Length; i++)
            if (!lookup.TryAdd(indices[i], i)) lookup[indices[i]] = -1;
        var matches = new List<(int, double)>();
        foreach (var (h, k, l, intensity) in spots)
            if (lookup.TryGetValue((h, k, l), out int i) && i >= 0)
                matches.Add((i, intensity));
        return [.. matches];
    }

    // 261221Ch 追加: 位相を戻した生の波を、方向の解を手放す前に採点。方向ごとに最良の厚さだけを残す。
    private (int Thickness, double Scale, double Residual) ScoreCbedDirection(Complex[] wave, int beams,
        int pixel, (int Beam, double Intensity)[] matches)
    {
        int best = -1;
        double scale = 0, residual = double.PositiveInfinity;
        var calculated = new double[matches.Length];
        for (int t = 0; t < Thicknesses!.Length; t++)
        {
            double numer = 0, denom = 0;
            for (int i = 0; i < matches.Length; i++)
            {
                double c = calculated[i] = wave[t * beams + matches[i].Beam].MagnitudeSquared();
                numer += matches[i].Intensity * c;
                denom += Math.Pow(c, 2);
            }
            if (denom == 0) continue;
            double a = numer / denom, r = 0;
            for (int i = 0; i < matches.Length; i++)
                r += Math.Pow(matches[i].Intensity - a * calculated[i], 2);
            CbedSpotScoreHookForTest?.Invoke(t, pixel, a, r);
            if (r < residual) (best, scale, residual) = (t, a, r);
        }
        return (best, scale, residual);
    }
}
