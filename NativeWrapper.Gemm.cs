#nullable enable
using System;
using System.Numerics;
using System.Runtime.InteropServices;
using MathNet.Numerics;

namespace Crystallography;

public static partial class NativeWrapper
{
    /// <summary>261203Cl 追加: 列優先の積に渡す演算。ConjugateTranspose は共役転置。</summary>
    public enum GemmOperation { Normal = 0, Transpose = 1, ConjugateTranspose = 2 }

    // 261203Cl 追加: 旧 DLL と Complex32 の配置も調べる。新しい親をここで追加ロードしない。
    private static readonly Lazy<bool> gemmProbe = new(() =>
    {
        unsafe
        {
            var sample = new Complex32(1f, 2f);
            float* pair = (float*)&sample;
            return Enabled && LoadedNativeHandle != IntPtr.Zero && sizeof(Complex32) == 8 &&
                pair[0] == 1f && pair[1] == 2f &&
                NativeLibrary.TryGetExport(LoadedNativeHandle, "_CGemmChecked", out _) &&
                NativeLibrary.TryGetExport(LoadedNativeHandle, "_ZGemmChecked", out _);
        }
    });
    /// <summary>261203Cl 追加: 選択済みの親で単・倍両方の検査つき GEMM を呼べる。</summary>
    public static bool ComplexGemmAvailable => gemmProbe.Value;

    // 261203Cl 追加: count は複素要素数。呼び出し終了まで managed 配列を固定する。
    [LibraryImport(NativeLibraryFileName)]
    private static unsafe partial int _CGemmChecked(int opA, int opB, int m, int n, int k,
        float ar, float ai, Complex32* a, int lda, long aCount, Complex32* b, int ldb, long bCount,
        float br, float bi, Complex32* c, int ldc, long cCount);

    /// <summary>261203Cl 追加: C = α op(A) op(B) + β C。false は入口なし (Unchecked、出力保持)。
    /// true のときは status を判定する。Args は出力保持、数値・確保失敗は有効行を NaN にする。</summary>
    public static unsafe bool TryGemm32(GemmOperation opA, GemmOperation opB, int m, int n, int k,
        Complex32 alpha, Complex32[]? a, int lda, Complex32[]? b, int ldb, Complex32 beta,
        Complex32[]? c, int ldc, out NativeSolveStatus status)
    {
        status = NativeSolveStatus.Unchecked;
        if (!ComplexGemmAvailable) return false;
        fixed (Complex32* pa = a, pb = b, pc = c)
            status = (NativeSolveStatus)_CGemmChecked((int)opA, (int)opB, m, n, k, alpha.Real, alpha.Imaginary,
                pa, lda, a?.LongLength ?? 0, pb, ldb, b?.LongLength ?? 0, beta.Real, beta.Imaginary,
                pc, ldc, c?.LongLength ?? 0);
        return true;
    }

    // 261203Cl 追加: count は複素要素数。呼び出し終了まで managed 配列を固定する。
    [LibraryImport(NativeLibraryFileName)]
    private static unsafe partial int _ZGemmChecked(int opA, int opB, int m, int n, int k,
        double ar, double ai, Complex* a, int lda, long aCount, Complex* b, int ldb, long bCount,
        double br, double bi, Complex* c, int ldc, long cCount);

    /// <summary>261203Cl 追加: C = α op(A) op(B) + β C。false は入口なし (Unchecked、出力保持)。
    /// true のときは status を判定する。Args は出力保持、数値・確保失敗は有効行を NaN にする。</summary>
    public static unsafe bool TryGemm64(GemmOperation opA, GemmOperation opB, int m, int n, int k,
        // Complex alpha, Complex[]? a, int lda, Complex[]? b, int ldb, Complex beta, // 261219Cl 変更前
        // Complex[]? c, int ldc, out NativeSolveStatus status)
        Complex alpha, ReadOnlySpan<Complex> a, int lda, ReadOnlySpan<Complex> b, int ldb, Complex beta, // 261219Cl 変更: 大きな配列の一部 (区画) も渡せるように Span にした (配列はそのまま渡せる。null は空)
        Span<Complex> c, int ldc, out NativeSolveStatus status)
    {
        status = NativeSolveStatus.Unchecked;
        if (!ComplexGemmAvailable) return false;
        fixed (Complex* pa = a, pb = b, pc = c)
            status = (NativeSolveStatus)_ZGemmChecked((int)opA, (int)opB, m, n, k, alpha.Real, alpha.Imaginary,
                pa, lda, a.Length, pb, ldb, b.Length, beta.Real, beta.Imaginary,
                pc, ldc, c.Length);
        return true;
    }
}
