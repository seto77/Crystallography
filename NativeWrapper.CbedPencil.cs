using System;
using System.Numerics;
using System.Runtime.InteropServices;
namespace Crystallography;
public static partial class NativeWrapper
{
    // 261203Cl 追加: 選択済みの親で、正定値計量の着衣の一般化固有問題を解く。
    private static readonly Lazy<bool> cbedPencil = new(() => Enabled && LoadedNativeHandle != IntPtr.Zero &&
        NativeLibrary.TryGetExport(LoadedNativeHandle,"_CbedTailPencilChecked",out _));

    // 261203Cl 追加
    [LibraryImport(NativeLibraryFileName)]
    private static unsafe partial int _CbedTailPencilChecked(int n, Complex* metric, Complex* moment, double* mu, Complex* vectors);

    // 261203Cl 追加: 入力と出力は別の配列。false は旧い親、true は状態を確認してから使う。
    internal static unsafe bool TryCbedTailPencil(int n, Complex[] metric, Complex[] moment, double[] mu,
        Complex[] vectors, out NativeSolveStatus status)
    {
        status = NativeSolveStatus.Unchecked;
        if (!cbedPencil.Value) return false;
        status = NativeSolveStatus.Args;
        long size=(long)n*n;
        if (n < 1 || metric == null || moment == null || mu == null || vectors == null ||
            metric.LongLength < size || moment.LongLength < size || mu.Length < n || vectors.LongLength < size ||
            ReferenceEquals(metric,vectors) || ReferenceEquals(moment,vectors)) return true;
        fixed (Complex* g=metric,h=moment,v=vectors)
        fixed (double* w=mu) status=(NativeSolveStatus)_CbedTailPencilChecked(n,g,h,w,v);
        return true;
    }
}
