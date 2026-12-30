#nullable enable //260317Cl 追加
#region using, namespace
using MathNet.Numerics.LinearAlgebra.Complex;
using System;
using System.Buffers;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.InteropServices;
namespace Crystallography;

using System.IO;
using System.Reflection;
using System.Runtime.Intrinsics.X86;
#endregion

public static partial class NativeWrapper
{
    private const string NativeLibraryFileName = "Crystallography.Native.dll";
    //private static readonly string[] NativeLibraryCandidates = GetNativeLibraryCandidates(); // 260611Cl 変更前
    private static readonly string[] NativeLibraryCandidates; // 260611Cl 変更: flavor 強制の検証エラーを扱うため静的コンストラクタで初期化

    #region LibraryImport


    public enum Library { None, Eigen, Cuda }

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _PartialPivLuSolve(int dim, double* mat, double* vec, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _Blend(int dim, double* c0, double* c1, double* c2, double* c3, double r0, double r1, double r2, double r3, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _BlendAndConjugate(int dim, double* c0, double* c1, double* c2, double* c3, double r0, double r1, double r2, double r3, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _AdJointMul_Mul_Mul(int dim, double* mat1, double* mat2, double* mat3, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _BlendAdJointMul_Mul_Mul(int dim, double* c0, double* c1, double* c2, double* c3, double r0, double r1, double r2, double r3, double* mat2, double* mat3, double* result);


    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _PointwiseMultiply(int dim, double* mat1, double* mat2, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _AdjointAndMultiply(int dim, double* mat1, double* mat2, double* result);
    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MultiplyMM(int dim, double* mat1, double* mat2, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MultiplyMMM(int dim, double* mat1, double* mat2, double* mat3, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MultiplyMV(int dim, double* mat, double* vec, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MultiplyVV(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MultiplySV(int dim, double real, double imag, double* vec, double* result);


    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _DivideVV(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _AddVV(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _SubtractVV(int dim, double* vec1, double* vec2, double* result);

    #region 260602Cl 追加: O(dim) leaf 関数の [SuppressGCTransition] 版 (同 EntryPoint・引数同一)
    // SuppressGCTransition は managed↔native の GC transition を省き、極小・短命・leaf 呼び出しを高速化する。
    // EigenFuncs.cpp 確認済: これら7関数は noalias 直接評価でヒープ確保なし・EIGEN_DONT_PARALLELIZE で内部スレッド無し
    // ＝真の leaf。ただし属性は dim 非依存で常時効くため、巨大配列に付けると GC 抑止でレイテンシ悪化する。
    // よって wrapper 側で「native が走査する raw 要素数 <= SuppressGCTransitionMaxElements」のときだけこちらを呼ぶ
    // (threshold dispatch)。現状この層の leaf を実呼びするのは STEM の BlendAndConjugate のみ (dim=bLen は常に小)。
    // O(dim²) の _PointwiseMultiply/_RowVec_SqMat_ColVec 等や、ヒープ確保ありの _GenerateTC1/2 は対象外。
    // native 関数が走査する反復回数 (iteration count) の上限。各 wrapper はこの単位で渡す引数 (complex 数の関数は dim、
    // raw double で渡す _Blend/_AddVV/_SubtractVV の Complex overload は dim*2) と比較して suppressed 経路を選ぶ。
    private const int SuppressGCTransitionMaxElements = 4096;

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_Blend")]
    [SuppressGCTransition]
    private static unsafe partial void _Blend_NoGC(int dim, double* c0, double* c1, double* c2, double* c3, double r0, double r1, double r2, double r3, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_BlendAndConjugate")]
    [SuppressGCTransition]
    private static unsafe partial void _BlendAndConjugate_NoGC(int dim, double* c0, double* c1, double* c2, double* c3, double r0, double r1, double r2, double r3, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_AddVV")]
    [SuppressGCTransition]
    private static unsafe partial void _AddVV_NoGC(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_SubtractVV")]
    [SuppressGCTransition]
    private static unsafe partial void _SubtractVV_NoGC(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_DivideVV")]
    [SuppressGCTransition]
    private static unsafe partial void _DivideVV_NoGC(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_MultiplyVV")]
    [SuppressGCTransition]
    private static unsafe partial void _MultiplyVV_NoGC(int dim, double* vec1, double* vec2, double* result);

    [LibraryImport("Crystallography.Native.dll", EntryPoint = "_MultiplySV")]
    [SuppressGCTransition]
    private static unsafe partial void _MultiplySV_NoGC(int dim, double real, double imag, double* vec, double* result);
    #endregion


    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _Inverse(int dim, double* mat, double* matInv);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _Inverse_Real(int dim, double* mat, double* matInv);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _EigenSolver(int dim, double* mat, double* eigenValues, double* eigenVectors);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _MatrixExponential(int dim, double* mat, double* results);

    [LibraryImport("Crystallography.Cuda.dll")]
    private static unsafe partial void MatrixExponential_Cuda(int dim, double[] mat, double[] results);
    [LibraryImport("Crystallography.Cuda.dll")]
    private static unsafe partial void _CBEDSolver_MtxExp_Cuda(int gDim, double[] potential, double[] phi0, int tDim, double tStart, double tStep, double[] result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _CBEDSolver_Eigen(int gDim, double* potential, double* phi0, int tDim, double[] thickness, double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _CBEDSolver_Eigen2(int gDim,
                                        double* potential,
                                        double* phi0,
                                        int tDim,
                                        double[] thickness,
                                        double* values,
                                        double* vectors,
                                        double* alphas,
                                        double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _CBEDSolver_MtxExp(int gDim,
                                  double* potential,
                                  double* phi0,
                                  int tDim,
                                  double tStart,
                                  double tStep,
                                  double* result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _HRTEMSolverQuasi(int gDim,
                                            int lDim,
                                            int rDim,
                                            double[] gPsi,
                                            double[] gVec,
                                            double[] gLenz,
                                            double[] rVec,
                                            double[] results);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _HRTEMSolverTcc(
                                            int gDim,
                                            int lDim,
                                            int rDim,
                                            double[] gPsi,
                                            double[] gVec,
                                            double[] gLenz,
                                            double[] rVec,
                                            double[] results);

    // 260610Cl 追加 (Phase2 候補B-native): 等間隔グリッド前提の grid 版 (行方向の位相回転再帰で sincos を行頭のみに削減)
    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _HRTEMSolverQuasiGrid(int gDim, int lDim, int width, int rowCount,
                                            double startX, double startY, double stepX, double stepY,
                                            double[] gPsi, double[] gVec, double[] gLenz, double[] results);

    // 260610Cl 追加 (Phase2 候補B-native)
    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _HRTEMSolverTccGrid(int gDim, int lDim, int width, int rowCount,
                                            double startX, double startY, double stepX, double stepY,
                                            double[] gPsi, double[] gVec, double[] gLenz, double[] results);


    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _Histogram(
                                            int width, int height,
                                            double centerX, double centerY,
                                            double pixSizeX, double pixSizeY,
                                            double fd,
                                            double ksi, double tau, double phi,
                                            double SpericalRadiusInverse,
                                            double[] Intensity, byte[] IsValid,
                                            int yMin, int yMax,
                                            double startAngle, double stepAngle,
                                            double[] r2, int r2len,
                                            double[] profile, double[] pixels
    );

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _GenerateTC1(int dim, double thickness, double* _kg_z, double* _val, double* _vec, double* _tc_k);

    // 260610Cl 追加 (Phase2 候補M): _GenerateTC1 の改良版 (thread_local workspace 再利用 + a⊙(M·b) 評価順で一時行列なし)
    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _GenerateTC1B(int dim, double thickness, double* _kg_z, double* _val, double* _vec, double* _tc_k);

    // 260610Cl 追加 (Phase2 候補A): STEM 非弾性を q 単位で一括計算 (W_q=U_q×TC_sub の列タイル GEMM → 4 dot → sumD 累積)
    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _STEM_InelasticQ(int dim, int lDim, int entryCount, double* Uq, double* tcAll, int* kIndices, int* n4, double* r4, double* lenzAll, double* sumD);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _GenerateTC2(int dim, double thickness, double* _kg_z, double* _val, double* _vec, double* _tc_k, double* _tc_kq);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _RowVec_SqMat_ColVec(int dim, double* _rowVec, double* _sqMat, double* _colVec, double* _result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _SqMat_ColVec(int dim, double* _sqMat, double* _colVec, double* _result);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _STEM_INEL1(int dim, double* rowVec, int* n, double* r, double* sqMat, double* colVec, double* _result);


    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _EBSDSolver(
    int bLen, int nAtoms, int tLen,
    double* eigenValues,
    double* eigenVectors,
    double* alpha,
    double* phaseNG,
    double* sigma,
    double[] thicknesses,
    double* intensity);

    [LibraryImport("Crystallography.Native.dll")]
    private static unsafe partial void _EBSDSolverWithTDS(
    int bLen, int nAtoms, int tLen,
    double* eigenValues,
    double* eigenVectors,
    double* alpha,
    double* phaseNG,
    double* sigma,
    double* muBack,
    double tdsCoeff,
    double[] thicknesses,
    double* intensity,
    double* tdsIntensity);

    #endregion

    #region Nativeライブラリが有効かどうか

    /// <summary>Native ライブラリが有効かどうか</summary>
    public static bool Enabled { get; }
    public static string? LastLoadError { get; private set; }

    /// <summary>261211Cl 追加: CRYSTALLOGRAPHY_NATIVE_FLAVOR=none で native を切ったとき true (読み込みの失敗と区別する)</summary>
    public static bool DisabledByRequest { get; private set; }
    private const string NativeDisabledByRequestMessage = "The native library is disabled by CRYSTALLOGRAPHY_NATIVE_FLAVOR=none.";

    /// <summary>260611Cl 追加: 実際にロードされた native DLL のファイル名 (generic/avx2/avx512 のどの flavor が選ばれたかの確認用)。未ロードなら null</summary>
    public static string? LoadedNativeLibrary { get; private set; }
    /// <summary>261110Cl 追加: ロードした native DLL の手綱 (未ロードなら 0)。入口の有無の確認 (<see cref="NativeLibrary.TryGetExport"/>) に使う</summary>
    internal static IntPtr LoadedNativeHandle { get; private set; }

    // 260602Cl 追加: この P/Invoke 層は全て Complex[] を (double*) として {real, imag} 連続 16 byte と仮定して再解釈する。
    // この ABI 前提が崩れると全 native 呼び出しがメモリ破壊になるため、起動時に検証する。
    private static unsafe bool VerifyComplexLayout()
    {
        if (sizeof(Complex) != 16)
            return false;
        var c = new Complex(1.0, 2.0);
        double* p = (double*)&c;
        return p[0] == 1.0 && p[1] == 2.0; // real が先頭、imag が次
    }

    static NativeWrapper()
    {
        // 260611Cl 追加: 候補決定 (環境変数による flavor 強制を含む)。不正値・CPU 非対応 flavor は
        // 黙ってロードすると illegal instruction でプロセスごと落ちるため、ここで Enabled=false に倒す。
        string? flavorError;
        (NativeLibraryCandidates, flavorError) = GetNativeLibraryCandidates();
        if (flavorError != null)
        {
            DisabledByRequest = ReferenceEquals(flavorError, NativeDisabledByRequestMessage); // 261211Cl 追加
            LastLoadError = flavorError;
            Enabled = false;
            return;
        }

        // 260602Cl: Complex の ABI レイアウトが前提どおりか検証。崩れていれば native 呼び出しを一切有効化しない。
        if (!VerifyComplexLayout())
        {
            LastLoadError = "System.Numerics.Complex memory layout is not {real, imag} 16-byte as assumed by the native interop.";
            Enabled = false;
            return;
        }

        //var appPath = System.Reflection.Assembly.GetExecutingAssembly().Location.Replace(".dll", ".Native.dll");
        //if (!System.IO.File.Exists(appPath))
        NativeLibrary.SetDllImportResolver(typeof(NativeWrapper).Assembly, ResolveNativeLibrary);

        var appPath = GetExistingNativeLibraryPath();
        if (appPath == null)
        {
            LastLoadError = $"Native library not found in base directory: {AppContext.BaseDirectory}";
            Enabled = false;
            return;
        }

        try
        {
            var result = Inverse(2, [new Complex(1, 0), new Complex(0, 0), new Complex(0, 0), new Complex(1, 0)]);
            Enabled = result[0].Real + result[3].Real > 1;
            if (!Enabled)
                LastLoadError = "Native self-test returned unexpected result.";
        }
        catch (Exception ex)
        {
            LastLoadError = ex.Message;
            Enabled = false;
        }
    }

    private static IntPtr ResolveNativeLibrary(string libraryName, Assembly assembly, DllImportSearchPath? searchPath)
    {
        if (!string.Equals(libraryName, NativeLibraryFileName, StringComparison.OrdinalIgnoreCase))
            return IntPtr.Zero;

        // 261203Cl 変更: 一度選んだ親を使い続ける (固定核の作業プールは親ごとに持つので、この NativeWrapper からは 1 本だけにする)。
        //   同じ日に入れた「プロセスに 1 本」の仕掛けは外した。標準の配布 (同じ flavor・同じ BaseDirectory) では、別の AssemblyLoadContext の
        //   NativeWrapper も同じ絶対パスを読むので、Windows は同じモジュールを返す (プールは 1 個のまま)。別の親が読まれうるのは、
        //   CRYSTALLOGRAPHY_NATIVE_FLAVOR を変えてから別の ALC を作る診断のホストと、親を直接ロードする道具だけ
        //   (codex2 見直し第 2・3 回: 製品には筋が無い)。2 本読んだときの害はコミットの増加だけで、守りの側が硬い失敗 (DllNotFoundException) を足していた。
        // const string parentKey = "Crystallography.NativeWrapper.CpuParent.v1"; // 261203Cl 変更前 (以下の全体を lock (string.Intern(parentKey)) で包み、
        // if (AppContext.GetData(parentKey) is Tuple<string, IntPtr> selected) { …候補に無い親なら throw…; return selected.Item2; } //  成功した所で AppContext.SetData(parentKey, …))
        if (LoadedNativeHandle != IntPtr.Zero) return LoadedNativeHandle;
        foreach (var candidate in NativeLibraryCandidates)
        {
            var absolutePath = Path.Combine(AppContext.BaseDirectory, candidate);
            if (NativeLibrary.TryLoad(absolutePath, out var handle))
            {
                LoadedNativeLibrary = candidate; // 260611Cl 追加
                LoadedNativeHandle = handle; // 261110Cl 追加: 新しい入口 (着衣つきの裾) の有無を TryGetExport で確かめるため
                return handle;
            }

            if (NativeLibrary.TryLoad(candidate, assembly, searchPath, out handle))
            {
                LoadedNativeLibrary = candidate; // 260611Cl 追加
                LoadedNativeHandle = handle; // 261110Cl 追加
                return handle;
            }
        }

        LastLoadError = $"Failed to resolve native library. BaseDir={AppContext.BaseDirectory}, Candidates={string.Join(",", NativeLibraryCandidates)}";
        // return IntPtr.Zero; // 261203Cl 変更前: CLR の既定検索で未記録の親がロードされ得る
        throw new DllNotFoundException(LastLoadError);
    }

    //private static string[] GetNativeLibraryCandidates() // 260611Cl 変更前シグネチャ
    /// <summary>260611Cl 変更: 環境変数 CRYSTALLOGRAPHY_NATIVE_FLAVOR (=generic|avx2|avx512、診断専用) で候補を 1 つに強制できる
    /// (BetheBench の flavor 間スプレッド実測用)。CPU 非対応 flavor や不正値はロードせず Error を返す (silent ignore しない)</summary>
    private static (string[] Candidates, string? Error) GetNativeLibraryCandidates()
    {
        // 261203Cl 追加: HASWELL 固定核の命令に合わせる。強制指定にも同じ条件を使う。
        bool haswell = Avx2.IsSupported && Fma.IsSupported && Popcnt.IsSupported && Bmi1.X64.IsSupported && Bmi2.X64.IsSupported;
        bool avx512Parent = haswell && Avx512F.IsSupported && Avx512F.VL.IsSupported && Avx512BW.IsSupported && Avx512DQ.IsSupported; // 261203Cl 追加: 親の命令を含む
        var flavor = Environment.GetEnvironmentVariable("CRYSTALLOGRAPHY_NATIVE_FLAVOR");
        if (!string.IsNullOrEmpty(flavor))
            return flavor.ToLowerInvariant() switch
            {
                "generic" => ([NativeLibraryFileName], null),
                "avx2" when haswell => (["Crystallography.Native.avx2.dll"], null),
                "avx512" when avx512Parent => (["Crystallography.Native.avx512.dll"], null),
                "none" => ([], NativeDisabledByRequestMessage), // 261211Cl 追加: native を切る正式な値 (試験・診断・MCP の manifest が managed を記録する)。以前は「不正値」の分岐で同じく切れていた
                _ => ([], $"CRYSTALLOGRAPHY_NATIVE_FLAVOR='{flavor}' is invalid or not supported by this CPU."),
            };

        if (avx512Parent)
            return (["Crystallography.Native.avx512.dll", "Crystallography.Native.avx2.dll", NativeLibraryFileName], null);
        if (haswell)
            return (["Crystallography.Native.avx2.dll", NativeLibraryFileName], null);
        return ([NativeLibraryFileName], null);
    }

    private static string? GetExistingNativeLibraryPath()
    {
        foreach (var candidate in NativeLibraryCandidates)
        {
            var path = Path.Combine(AppContext.BaseDirectory, candidate);
            if (File.Exists(path))
                return path;
        }

        return null;
    }

    #endregion

    #region 変換関数
    unsafe readonly static int sizeOfComplex = sizeof(Complex);

    //unsafe public static void toDoubleArray(int dim, Complex[,] mat, ref double[] dest)
    //{
    //    //fixed (Complex* pSrc = mat)
    //    //fixed (double* pDest = dest)
    //    //    Memcpy((IntPtr)pDest, (IntPtr)pSrc, (UIntPtr)(dim * dim * sizeOfComplex));

    //    //　[,]の配列については、格納順の問題から、全体に対するMemcpyは使えない
    //    int n = 0;
    //    for (int j = 0; j < dim; j++)
    //        for (int i = 0; i < dim; i++)
    //        {
    //            dest[n++] = mat[i, j].Real;
    //            dest[n++] = mat[i, j].Imaginary;
    //        }
    //}

    //unsafe public static double[] toDoubleArray(int dim, Complex[,] mat)
    //{
    //    double[] dest = new double[dim * dim * 2];
    //    int n = 0;
    //    for (int j = 0; j < dim; j++)
    //        for (int i = 0; i < dim; i++)
    //        {
    //            dest[n++] = mat[i, j].Real;
    //            dest[n++] = mat[i, j].Imaginary;
    //        }
    //    return dest;
    //}

    //unsafe public static void toDoubleArray(int dim, Complex[] vec, ref double[] dest)
    //{
    //    fixed (Complex* pSrc = vec)
    //    fixed (double* pDest = dest)
    //        Memcpy((IntPtr)pDest, (IntPtr)pSrc, (UIntPtr)(dim * sizeOfComplex));
    //}

    //unsafe public static double[] toDoubleArray(int dim, Complex[] vec)
    //{
    //    double[] dest = new double[dim * 2];
    //    toDoubleArray(dim, vec, ref dest);
    //    return dest;
    //}

    //unsafe private static DenseMatrix toDenseMatrix(int dim, in double[] src)
    //{
    //    var dest = new Complex[dim * dim];
    //    fixed (double* pSrc = src)
    //    fixed (Complex* pDest = dest)
    //        Memcpy((IntPtr)pDest, (IntPtr)pSrc, (UIntPtr)(dim * dim * sizeOfComplex));

    //    return new DenseMatrix(dim, dim, dest);
    //}


    //unsafe public static DenseVector toDenseVector(int dim, in double[] src)
    //{
    //    var dest = new Complex[dim];
    //    fixed (double* pSrc = src)
    //    fixed (Complex* pDest = dest)
    //        Memcpy((IntPtr)pDest, (IntPtr)pSrc, (UIntPtr)(dim * sizeOfComplex));

    //    return new DenseVector(dest);
    //}

    //unsafe public static Complex[] toComplexArray(int dim, in double[] src)
    //{
    //    var dest = new Complex[dim];
    //    fixed (double* pSrc = src)
    //    fixed (Complex* pDest = dest)
    //        Memcpy((IntPtr)pDest, (IntPtr)pSrc, (UIntPtr)(dim * sizeOfComplex));

    //    return dest;
    //}
    #endregion

    #region 単純な四則演算

    #region 行列×行列
    /// <summary>Eigenライブラリーを利用して、非対称複素行列の乗算を求める</summary>
    /// <param name="dim"></param>
    /// <param name="matrix1"></param>
    /// <param name="matrix2"></param>
    /// <param name="result"></param>
    unsafe static public void MultiplyMxM(int dim, Complex[] matrix1, Complex[] matrix2, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix1)
        fixed (Complex* mtx2 = matrix2)
        fixed (Complex* res = result)
            _MultiplyMM(dim, (double*)mtx1, (double*)mtx2, (double*)res);
    }
    unsafe static public Complex[] MultiplyMxM(int dim, Complex[] matrix1, Complex[] matrix2)
    {
        var result = GC.AllocateUninitializedArray<Complex>(dim * dim);
        MultiplyMxM(dim, matrix1, matrix2, ref result);
        return result;
    }

    unsafe static public void MultiplyMxMxM(int dim, Complex[] matrix1, Complex[] matrix2, Complex[] matrix3, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix1)
        fixed (Complex* mtx2 = matrix2)
        fixed (Complex* mtx3 = matrix3)
        fixed (Complex* res = result)
            _MultiplyMMM(dim, (double*)mtx1, (double*)mtx2, (double*)mtx3, (double*)res);
    }
    #endregion

    #region 行列×ベクトル
    unsafe static public void MultiplyMxV(int dim, Complex[] matrix, Complex[] vector, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix)
        fixed (Complex* mtx2 = vector)
        fixed (Complex* res = result)
            _MultiplyMV(dim, (double*)mtx1, (double*)mtx2, (double*)res);
    }

    unsafe static public Complex[] MultiplyMxV(int dim, Complex[] matrix, Complex[] vector)
    {
        var result = GC.AllocateUninitializedArray<Complex>(dim);
        MultiplyMxV(dim, matrix, vector, ref result);
        return result;
    }
    #endregion

    #region ベクトル×ベクトル
    unsafe static public void MultiplyVxV(int dim, Complex[] vector1, Complex[] vector2, ref Complex result)
    {
        fixed (Complex* vec1 = vector1)
        fixed (Complex* vec2 = vector2)
        fixed (Complex* res = &result)
            if (dim <= SuppressGCTransitionMaxElements) // 260602Cl
                _MultiplyVV_NoGC(dim, (double*)vec1, (double*)vec2, (double*)res);
            else
                _MultiplyVV(dim, (double*)vec1, (double*)vec2, (double*)res);
    }

    unsafe static public Complex MultiplyVxV(int dim, Complex* vec1, Complex* vec2)
    {
        var result = new Complex();
        if (dim <= SuppressGCTransitionMaxElements) // 260602Cl
            _MultiplyVV_NoGC(dim, (double*)vec1, (double*)vec2, (double*)&result);
        else
            _MultiplyVV(dim, (double*)vec1, (double*)vec2, (double*)&result);
        return result;
    }

    unsafe static public Complex MultiplyVxV(int dim, Complex[] vector1, Complex[] vector2)
    {
        var result = new Complex();
        MultiplyVxV(dim, vector1, vector2, ref result);
        return result;
    }


    #endregion

    #region 数値×行列
    unsafe static public void MultiplySxV(int dim, in Complex s, in Complex[] v, ref Complex[] result)
    {
        fixed (Complex* p = v)
        fixed (Complex* res = result)
            if (dim <= SuppressGCTransitionMaxElements) // 260602Cl
                _MultiplySV_NoGC(dim, s.Real, s.Imaginary, (double*)p, (double*)res);
            else
                _MultiplySV(dim, s.Real, s.Imaginary, (double*)p, (double*)res);
    }

    unsafe static public Complex[] MultiplySxV(int dim, in Complex s, in Complex[] v)
    {
        var result = GC.AllocateUninitializedArray<Complex>(dim);
        MultiplySxV(dim, s, v, ref result);
        return result;
    }

    #endregion

    unsafe static public void Add(int dim, in Complex[] v1, in Complex[] v2, ref Complex[] result)
    {
        fixed (Complex* p1 = v1)
        fixed (Complex* p2 = v2)
        fixed (Complex* res = result)
            if (dim * 2 <= SuppressGCTransitionMaxElements) // 260602Cl: 小 dim は SuppressGCTransition 版
                _AddVV_NoGC(dim * 2, (double*)p1, (double*)p2, (double*)res);
            else
                _AddVV(dim * 2, (double*)p1, (double*)p2, (double*)res);
    }
    unsafe static public void Add(int dim, in double[] v1, in double[] v2, ref double[] result)
    {
        fixed (double* p1 = v1)
        fixed (double* p2 = v2)
        fixed (double* res = result)
            if (dim <= SuppressGCTransitionMaxElements) // 260602Cl
                _AddVV_NoGC(dim, p1, p2, res);
            else
                _AddVV(dim, p1, p2, res);
    }

    unsafe static public void Subtract(int dim, in Complex[] v1, in Complex[] v2, ref Complex[] result)
    {
        fixed (Complex* p1 = v1)
        fixed (Complex* p2 = v2)
        fixed (Complex* res = result)
            if (dim * 2 <= SuppressGCTransitionMaxElements) // 260602Cl
                _SubtractVV_NoGC(dim * 2, (double*)p1, (double*)p2, (double*)res);
            else
                _SubtractVV(dim * 2, (double*)p1, (double*)p2, (double*)res);
    }

    unsafe static public void Subtract(int dim, in double[] v1, in double[] v2, ref double[] result)
    {
        fixed (double* p1 = v1)
        fixed (double* p2 = v2)
        fixed (double* res = result)
            if (dim <= SuppressGCTransitionMaxElements) // 260602Cl
                _SubtractVV_NoGC(dim, p1, p2, res);
            else
                _SubtractVV(dim, p1, p2, res);
    }
    unsafe static public void Divide(int dim, in Complex[] v1, in Complex[] v2, ref Complex[] result)
    {
        fixed (Complex* p1 = v1)
        fixed (Complex* p2 = v2)
        fixed (Complex* res = result)
            if (dim <= SuppressGCTransitionMaxElements) // 260602Cl: _DivideVV の native dim は complex 数
                _DivideVV_NoGC(dim, (double*)p1, (double*)p2, (double*)res);
            else
                _DivideVV(dim, (double*)p1, (double*)p2, (double*)res);
    }

    #endregion

    #region Blend関数
    unsafe static public void Blend(in int dim, in Complex[] c0, in Complex[] c1, in Complex[] c2, in Complex[] c3, in double r0, in double r1, in double r2, in double r3, ref Complex[] result)
    {
        fixed (Complex* p0 = c0, p1 = c1, p2 = c2, p3 = c3, res = result)
            // 260602Cl: 小 dim は SuppressGCTransition 版 (native dim = dim*2 = raw double 数)
            if (dim * 2 <= SuppressGCTransitionMaxElements)
                _Blend_NoGC(dim * 2, (double*)p0, (double*)p1, (double*)p2, (double*)p3, r0, r1, r2, r3, (double*)res);
            else
                _Blend(dim * 2, (double*)p0, (double*)p1, (double*)p2, (double*)p3, r0, r1, r2, r3, (double*)res);
    }

    unsafe static public void Blend(in int dim, Complex* c0, Complex* c1, Complex* c2, Complex* c3, in double r0, in double r1, in double r2, in double r3, Complex* res)
    {
        // 260602Cl: 小 dim は SuppressGCTransition 版 (native dim = dim*2 = raw double 数)
        if (dim * 2 <= SuppressGCTransitionMaxElements)
            _Blend_NoGC(dim * 2, (double*)c0, (double*)c1, (double*)c2, (double*)c3, r0, r1, r2, r3, (double*)res);
        else
            _Blend(dim * 2, (double*)c0, (double*)c1, (double*)c2, (double*)c3, r0, r1, r2, r3, (double*)res);
    }

    unsafe static public void Blend(in int dim, in double[] c0, in double[] c1, in double[] c2, in double[] c3, in double r0, in double r1, in double r2, in double r3, ref double[] result)
    {
        fixed (double* p0 = c0, p1 = c1, p2 = c2, p3 = c3, res = result)
            // 260602Cl: 小 dim は SuppressGCTransition 版 (native dim = dim = raw double 数)
            if (dim <= SuppressGCTransitionMaxElements)
                _Blend_NoGC(dim, p0, p1, p2, p3, r0, r1, r2, r3, res);
            else
                _Blend(dim, p0, p1, p2, p3, r0, r1, r2, r3, res);
    }

    unsafe static public void BlendAndConjugate(in int dim, in Complex[] c0, in Complex[] c1, in Complex[] c2, in Complex[] c3, in double r0, in double r1, in double r2, in double r3, ref Complex[] result)
    {
        System.Diagnostics.Debug.Assert(result.Length >= dim && c0.Length >= dim && c1.Length >= dim && c2.Length >= dim && c3.Length >= dim, "BlendAndConjugate: buffer shorter than dim"); // 260602Cl
        fixed (Complex* p0 = c0, p1 = c1, p2 = c2, p3 = c3, res = result)
            // 260602Cl: 小 dim は SuppressGCTransition 版で GC transition を省く (threshold dispatch)
            if (dim <= SuppressGCTransitionMaxElements)
                _BlendAndConjugate_NoGC(dim, (double*)p0, (double*)p1, (double*)p2, (double*)p3, r0, r1, r2, r3, (double*)res);
            else
                _BlendAndConjugate(dim, (double*)p0, (double*)p1, (double*)p2, (double*)p3, r0, r1, r2, r3, (double*)res);
    }

    unsafe static public void BlendAndConjugate(in int dim, Complex* c0, in Complex* c1, in Complex* c2, in Complex* c3, in double r0, in double r1, in double r2, in double r3, Complex* res)
    {
        // 260602Cl: 小 dim は SuppressGCTransition 版で GC transition を省く (threshold dispatch)。STEM 内側の最頻出経路。
        if (dim <= SuppressGCTransitionMaxElements)
            _BlendAndConjugate_NoGC(dim, (double*)c0, (double*)c1, (double*)c2, (double*)c3, r0, r1, r2, r3, (double*)res);
        else
            _BlendAndConjugate(dim, (double*)c0, (double*)c1, (double*)c2, (double*)c3, r0, r1, r2, r3, (double*)res);
    }
    #endregion 

    #region Eigenライブラリーを利用して、PartialPivLuSolveを求める
    unsafe static public void PartialPivLuSolve(in int dim, Complex[] mat, Complex[] vec, ref Complex[] result)
    {
        fixed (Complex* m = mat)
        fixed (Complex* v = vec)
        fixed (Complex* res = result)
            _PartialPivLuSolve(dim, (double*)m, (double*)v, (double*)res);
    }
    unsafe static public Complex[] PartialPivLuSolve(in int dim, Complex[] mat, Complex[] vec)
    {
        var result = GC.AllocateUninitializedArray<Complex>(dim);// new Complex[dim];
        PartialPivLuSolve(dim, mat, vec, ref result);
        return result;
    }
    #endregion

    #region Eigenライブラリーを利用して、非対称複素行列の要素ごとの掛算(アダマール積)を求める
    /// <summary>Eigenライブラリーを利用して、非対称複素行列の乗算を求める.</summary>
    /// <param name="dim"></param>
    /// <param name="matrix1"></param>
    /// <param name="matrix2"></param>
    /// <param name="result"></param>
    unsafe static public void PointwiseMultiply(int dim, Complex[] matrix1, Complex[] matrix2, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix1)
        fixed (Complex* mtx2 = matrix2)
        fixed (Complex* res = result)
            _PointwiseMultiply(dim, (double*)mtx1, (double*)mtx2, (double*)res);
    }
    #endregion

    #region Eigenライブラリーを利用して、非対称複素行列の乗算を求める
    /// <summary>Eigenライブラリーを利用して、非対称複素行列の乗算を求める. matrix1の形状は崩れるかもしれない</summary>
    /// <param name="dim"></param>
    /// <param name="matrix1"></param>
    /// <param name="matrix2"></param>
    /// <param name="result"></param>
    unsafe static public void AdjointAndMultiply(int dim, Complex[] matrix1, Complex[] matrix2, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix1)
        fixed (Complex* mtx2 = matrix2)
        fixed (Complex* res = result)
            _AdjointAndMultiply(dim, (double*)mtx1, (double*)mtx2, (double*)res);
    }
    #endregion

    #region 複素共役、転置

    unsafe static public void Adjoint(int dim, Complex[] matrix1, Complex[] matrix2, ref Complex[] result)
    {
        fixed (Complex* mtx1 = matrix1)
        fixed (Complex* mtx2 = matrix2)
        fixed (Complex* res = result)
            _AdjointAndMultiply(dim, (double*)mtx1, (double*)mtx2, (double*)res);
    }


    #endregion

    #region 逆行列
    /// <summary>Eigenライブラリーを利用して、非対称複素行列の逆行列を求める</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    static unsafe public Complex[] Inverse(int dim, Complex[] mat)
    {
        var values = GC.AllocateUninitializedArray<Complex>(dim * dim);//new Complex[dim* dim];
        fixed (Complex* _values = values)
        fixed (Complex* _mat = mat)
            _Inverse(dim, (double*)_mat, (double*)_values);
        return values;
    }

    /// <summary>Eigenライブラリーを利用して、非対称複素行列の逆行列を求める</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    static unsafe public Complex[]? Inverse(Complex[] mat) //260317Cl 戻り値をnullable化
    {
        var dim = (int)Math.Sqrt(mat.Length);
        return dim * dim == mat.Length ? Inverse(dim, mat) : null;
    }

    /// <summary>Eigenライブラリーを利用して、実数行列の逆行列を求める</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    static unsafe public double[] Inverse(int dim, double[] mat)
    {
        var values = GC.AllocateUninitializedArray<double>(dim * dim);//new Complex[dim* dim];
        fixed (double* _values = values)
        fixed (double* _mat = mat)
            _Inverse_Real(dim, (double*)_mat, (double*)_values);
        return values;
    }

    /// <summary>Eigenライブラリーを利用して、実数行列の逆行列を求める</summary>
    /// <param name="mat"></param>
    /// <returns></returns>
    static unsafe public double[]? Inverse(double[] mat) //260317Cl 戻り値をnullable化
    {
        var dim = (int)Math.Sqrt(mat.Length);
        return dim * dim == mat.Length ? Inverse(dim, mat) : null;
    }

    #endregion 逆行列

    #region 固有値
    static unsafe public (Complex[] eigenvalues, Complex[] eigenvectors) EigenSolver(int dim, Complex[] mat)
    {
        var values = GC.AllocateUninitializedArray<Complex>(dim);//new Complex[dim];
        var vectors = GC.AllocateUninitializedArray<Complex>(dim * dim);//new Complex[dim * dim];
        fixed (Complex* _values = values)
        fixed (Complex* _vectors = vectors)
        fixed (Complex* _mat = mat)
            _EigenSolver(dim, (double*)_mat, (double*)_values, (double*)_vectors);
        return (values, vectors);
    }

    /// <summary>既存バッファーへ固有値・固有ベクトルを書き込む overload。 (260321Ch)</summary>
    static unsafe public void EigenSolver(int dim, Complex[] mat, ref Complex[] eigenvalues, ref Complex[] eigenvectors)
    {
        if (eigenvalues is null || eigenvalues.Length < dim)
            eigenvalues = GC.AllocateUninitializedArray<Complex>(dim); // (260321Ch)
        if (eigenvectors is null || eigenvectors.Length < dim * dim)
            eigenvectors = GC.AllocateUninitializedArray<Complex>(dim * dim); // (260321Ch)
        fixed (Complex* _values = eigenvalues)
        fixed (Complex* _vectors = eigenvectors)
        fixed (Complex* _mat = mat)
            _EigenSolver(dim, (double*)_mat, (double*)_values, (double*)_vectors);
    }

    #endregion 固有値

    #region 行列指数関数
    static public DenseMatrix MatrixExponential(DenseMatrix mat)
    //    => new(mat.ColumnCount, mat.ColumnCount, MatrixExponential(mat.ColumnCount, mat.Values)); // 261230Cl 変更前
    {
        // 261230Cl 追加: 正方でない行列は断る (列の数だけを native へ渡していたので、行が少ないと配列の外を読んだ)
        if (mat.RowCount != mat.ColumnCount) throw new ArgumentException($"mat must be square (is {mat.RowCount} x {mat.ColumnCount})", nameof(mat));
        return new(mat.ColumnCount, mat.ColumnCount, MatrixExponential(mat.ColumnCount, mat.Values));
    }

    static unsafe public Complex[] MatrixExponential(in int dim, Complex[] mat)
    {
        var result = GC.AllocateUninitializedArray<Complex>(dim * dim);//new Complex[dim];
        MatrixExponential(dim, mat, ref result);
        return result;
    }

    static unsafe public void MatrixExponential(in int dim, Complex[] mat, ref Complex[] result)
    {
        RequireLength(mat, (long)dim * dim, nameof(mat)); RequireLength(result, (long)dim * dim, nameof(result)); // 261230Cl 追加: native は長さを確かめずに dim² 個を読み書きする
        fixed (Complex* _result = result, _mat = mat)
            _MatrixExponential(dim, (double*)_mat, (double*)_result);
    }

    #endregion

    #region STEMの非弾性散乱電子強度の計算用の特殊関数
    unsafe static public void AdjointMul_Mul_Mul(in int dim, in Complex[] mat1, in Complex[] mat2, in Complex[] mat3, ref Complex[] result)
    {
        fixed (Complex* _mat1 = mat1, _mat2 = mat2, _mat3 = mat3, res = result)
            _AdJointMul_Mul_Mul(dim, (double*)_mat1, (double*)_mat2, (double*)_mat3, (double*)res);
    }

    unsafe static public void BlendAdjointMul_Mul_Mul(in int dim, in Complex[] c0, in Complex[] c1, in Complex[] c2, in Complex[] c3, double r0, double r1, double r2, double r3,
        in Complex[] mat2, in Complex[] mat3, ref Complex[] result)
    {
        fixed (Complex* p0 = c0, p1 = c1, p2 = c2, p3 = c3, _mat2 = mat2, _mat3 = mat3, res = result)
            _BlendAdJointMul_Mul_Mul(dim, (double*)p0, (double*)p1, (double*)p2, (double*)p3, r0, r1, r2, r3, (double*)_mat2, (double*)_mat3, (double*)res);
    }

    unsafe static public void TDS(in int dim, in Complex[] mat1, in Complex[] mat2, in Complex[] mat3, ref Complex[] result)
    {
        fixed (Complex* _mat1 = mat1, _mat2 = mat2, _mat3 = mat3, res = result)
            _AdJointMul_Mul_Mul(dim, (double*)_mat1, (double*)_mat2, (double*)_mat3, (double*)res);
    }

    /// <summary>STEM用の特殊関数。透過係数を求める。</summary>
    /// <param name="dim"></param>
    /// <param name="thickness"></param>
    /// <param name="kg_z"></param>
    /// <param name="val"></param>
    /// <param name="vec"></param>
    /// <param name="result"></param>
    unsafe static public void GenerateTC1(in int dim, in double thickness, double* _kg_z, Complex* _val, Complex* _vec, Complex* _tc_k)
    {
        if (Enabled)
            _GenerateTC1(dim, thickness, _kg_z, (double*)_val, (double*)_vec, (double*)_tc_k);
    }

    /// <summary>260610Cl 追加 (Phase2 候補M): _GenerateTC1 の改良版。thread_local workspace 再利用 + a⊙(M·b) 評価順 (数学的に同一・丸めのみ僅差)</summary>
    unsafe static public void GenerateTC1B(in int dim, in double thickness, double* _kg_z, Complex* _val, Complex* _vec, Complex* _tc_k)
    {
        if (Enabled)
            _GenerateTC1B(dim, thickness, _kg_z, (double*)_val, (double*)_vec, (double*)_tc_k);
    }

    /// <summary>
    /// 260610Cl 追加 (Phase2 候補A): STEM 非弾性を q 単位で一括計算。
    /// W_q = Uq(dim×dim) × TC_sub(dim×entryCount) を列タイル GEMM で計算し、エントリ e ごとに
    /// tmp = Σ_m r4[4e+m]·dot(conj(tcAll列 n4[4e+m]), W_q列e) を取り、sumD[d] += tmp·lenzAll[e·lDim+d] まで native 内で完結する。
    /// 旧経路 (BlendAndConjugate + RowVec_SqMat_ColVec ×エントリ数) と総和順序の入れ替えのみで数学的に等価。
    /// sumD は呼び出し側でゼロ初期化した q 専有スライスを渡すこと (slice 間の累積は sumD 側に残る)。
    /// </summary>
    unsafe static public void STEM_InelasticQ(in int dim, in int lDim, in int entryCount, Complex* Uq, Complex* tcAll, int* kIndices, int* n4, double* r4, Complex* lenzAll, Complex* sumD)
    {
        if (Enabled)
            _STEM_InelasticQ(dim, lDim, entryCount, (double*)Uq, (double*)tcAll, kIndices, n4, r4, (double*)lenzAll, (double*)sumD);
    }

    unsafe static public void GenerateTC2(in int dim, in double thickness, double* _kg_z, Complex* _val, Complex* _vec, Complex* _tc_k, Complex* _tc_kq)
    {
        if (Enabled)
            _GenerateTC2(dim, thickness, _kg_z, (double*)_val, (double*)_vec, (double*)_tc_k, (double*)_tc_kq);
    }

    /// <summary>横ベクトル×正方行列×縦ベクトルの掛算. STEMの非弾性散乱を求めるときに使用</summary>
    /// <param name="dim"></param>
    /// <param name="rowVec"></param>
    /// <param name="sqMtx"></param>
    /// <param name="colVec"></param>
    /// <returns></returns>
    unsafe static public Complex RowVec_SqMat_ColVec(in int dim, Complex[] rowVec, Complex[] sqMtx, Complex[] colVec)
    {
        var result = new Complex();
        fixed (Complex* _rowVec = rowVec, _sqMtx = sqMtx, _colVec = colVec)
            _RowVec_SqMat_ColVec(dim, (double*)_rowVec, (double*)_sqMtx, (double*)_colVec, (double*)&result);

        return result;
    }
    /// <summary>横ベクトル×正方行列×縦ベクトルの掛算. STEMの非弾性散乱を求めるときに使用</summary>
    /// <param name="dim"></param>
    /// <param name="rowVec"></param>
    /// <param name="sqMtx"></param>
    /// <param name="colVec"></param>
    /// <returns></returns>
    unsafe static public Complex RowVec_SqMat_ColVec(in int dim, Complex* _rowVec, Complex* _sqMtx, Complex* _colVec)
    {
        var result = new Complex();
        _RowVec_SqMat_ColVec(dim, (double*)_rowVec, (double*)_sqMtx, (double*)_colVec, (double*)&result);
        return result;
    }

    unsafe static public void SqMat_ColVec(in int dim, Complex* _sqMtx, Complex* _colVec, Complex* result)
    {
        _SqMat_ColVec(dim, (double*)_sqMtx, (double*)_colVec, (double*)result);
    }

    unsafe static public Complex STEM_INEL1(in int dim, Complex* _rowVec, int[] n, double[] r, Complex* _sqMtx, Complex* _colVec)
    {
        var result = new Complex();
        fixed (int* _n = n)
        fixed (double* _r = r)
            _STEM_INEL1(dim, (double*)_rowVec, _n, _r, (double*)_sqMtx, (double*)_colVec, (double*)&result);
        return result;
    }

    #endregion

    #region CBED
    /// <summary>Eigenライブラリーを利用して固有値解を求めて、CBEDの解を求める</summary>
    /// <param name="potential"></param>
    /// <param name="psi0"></param>
    /// <param name="thickness"></param>
    /// <param name="coeff"></param>
    /// <returns></returns>
    unsafe static public Complex[] CBEDSolver_Eigen(Complex[] potential, Complex[] psi0, double[] thickness)
    => CBEDSolver(potential, psi0, thickness, true);

    /// <summary>Eigenライブラリーを利用してMatrix exponentialを解いて、CBEDの解を求める.</summary>
    /// <param name="potential"></param>
    /// <param name="psi0"></param>
    /// <param name="thickness"></param>
    /// <param name="coeff"></param>
    /// <returns></returns>
    unsafe static public Complex[] CBEDSolver_MatExp(Complex[] potential, Complex[] psi0, double[] thickness)
        => CBEDSolver(potential, psi0, thickness, false);

    /// <summary>
    /// 260711Cl 追加: 厚み配列が MtxExp 経路 (tStart=thickness[0] + 等間隔 tStep) で正しく表現できるかを判定する。
    /// 不等間隔・ゼロ間隔 (native _CBEDSolver_MtxExp は tStep==0 のとき第1列しか書かない)・非有限値は false。
    /// 許容誤差は T[0]+i·step との比較で相対 1e-12 (GUI 生成の等間隔列の丸め揺らぎは吸収し、実際の不等間隔入力は検出する)。
    /// </summary>
    public static bool IsUniformThickness(double[] thickness)
    {
        if (thickness == null || thickness.Length == 0 || !double.IsFinite(thickness[0])) return false;
        if (thickness.Length == 1) return true;
        var step = thickness[1] - thickness[0];
        if (step == 0 || !double.IsFinite(step)) return false;
        for (int i = 2; i < thickness.Length; i++)
        {
            var expected = thickness[0] + step * i;
            var tol = 1E-12 * Math.Max(1, Math.Max(Math.Abs(expected), Math.Abs(thickness[i])));
            if (!double.IsFinite(thickness[i]) || Math.Abs(thickness[i] - expected) > tol)
                return false;
        }
        return true;
    }

    unsafe static private Complex[] CBEDSolver(Complex[] potential, Complex[] psi0, double[] thickness, in bool eigen)
    {
        var dim = psi0.Length;

        //260711Cl 追加 (防御ガード): MtxExp 経路は native に tStart と等間隔 tStep しか渡せないため、
        //不等間隔配列は従来 guard なしで誤った厚みのまま静かに計算されていた (ゼロ間隔は第1列以降が未書き込みのゼロになる)。
        //等間隔で表現できない場合は、任意の厚み配列を受ける厳密な Eigen 経路へフォールバックする。
        //呼び出し側 (cbed_DoWork) でも事前に振り替えるが、他の呼び出し元のためここでも防御する。
        var useEigen = eigen || !IsUniformThickness(thickness);

        //var result = new Complex[dim * thickness.Length];//GC.AllocateUninitializedArray<Complex>(dim * thickness.Length); //260711Cl 変更前
        //260711Cl 変更: Eigen 経路は native が全列を書き込むためゼロ初期化不要 (STEM 全-slice 物化で方向ごとに大配列を確保するため LOH churn を軽減。codex 指摘)。
        //MtxExp 経路は従来通りゼロ初期化 (防御)
        var result = useEigen ? GC.AllocateUninitializedArray<Complex>(dim * thickness.Length) : new Complex[dim * thickness.Length];
        fixed (Complex* _potential = potential, _psi0 = psi0, _result = result)
        {
            //if (eigen) //260711Cl 変更前
            if (useEigen)
                _CBEDSolver_Eigen(dim, (double*)_potential, (double*)_psi0, thickness.Length, thickness, (double*)_result);
            else
            {
                var tStep = thickness.Length > 1 ? thickness[1] - thickness[0] : 0.0;
                _CBEDSolver_MtxExp(dim, (double*)_potential, (double*)_psi0, thickness.Length, thickness[0], tStep, (double*)_result);
            }
        }
        return result;
    }

    /// <summary>STEM用ソルバー</summary>
    /// <param name="potential"></param>
    /// <param name="psi0"></param>
    /// <param name="thickness"></param>
    /// <param name="coeff"></param>
    /// <param name="eigen"></param>
    /// <returns></returns>
    unsafe static public (Complex[] Values, Complex[] Vectors, Complex[] Alphas, Complex[] Tg)
        CBEDSolver2(Complex[] potential, Complex[] psi0, double[] thickness)
    {
        var dim = psi0.Length;
        var Values = GC.AllocateUninitializedArray<Complex>(dim);
        var Vectors = GC.AllocateUninitializedArray<Complex>(dim * dim);
        var Alphas = GC.AllocateUninitializedArray<Complex>(dim);
        var Tg = GC.AllocateUninitializedArray<Complex>(dim * thickness.Length);

        fixed (Complex* _potential = potential, _psi0 = psi0, _Tg = Tg, _Values = Values, _Vectors = Vectors, _Alphas = Alphas)
            _CBEDSolver_Eigen2(dim, (double*)_potential, (double*)_psi0, thickness.Length, thickness, (double*)_Values, (double*)_Vectors, (double*)_Alphas, (double*)_Tg);

        return (Values, Vectors, Alphas, Tg);
    }

    #endregion

    #region HRTEM simulation
    static public double[] HRTEM_Solver(double[] gPsi, double[] gVec, double[] gLenz, double[] rVec, bool quasiMode, int rVecLength = -1)
    {
        var gDim = gPsi.Length / 2;
        var lDim = gLenz.Length / gPsi.Length;
        var validRVecLength = rVecLength < 0 ? rVec.Length : Math.Min(rVecLength, rVec.Length); // (260403Ch) ArrayPool バッファの前半だけを solver に渡せるようにする
        if ((validRVecLength & 1) != 0)
            throw new ArgumentException("rVecLength must be even.", nameof(rVecLength)); // (260403Ch)
        // var rDim = rVec.Length / 2; // (260403Ch) 変更前
        var rDim = validRVecLength / 2; // (260403Ch)

        var results = new double[lDim * rDim];

        if (quasiMode)
            _HRTEMSolverQuasi(gDim, lDim, rDim, gPsi, gVec, gLenz, rVec, results);
        else
            _HRTEMSolverTcc(gDim, lDim, rDim, gPsi, gVec, gLenz, rVec, results);

        return results;
    }

    /// <summary>
    /// 260610Cl 追加 (Phase2 候補B-native): 等間隔グリッド版 HRTEM solver。
    /// 画素 (x, row) の座標は (startX + x·stepX, startY + row·stepY)。native 側は行方向の位相回転再帰
    /// (256 画素ごとに再アンカー) で sincos を行頭のみに削減し、画素ごとの heap 確保も行わない。
    /// 戻り値レイアウトは results[l·rowCount·width + row·width + x] (旧 HRTEM_Solver と同じ l-major)。
    /// </summary>
    static public double[] HRTEM_SolverGrid(double[] gPsi, double[] gVec, double[] gLenz, int width, int rowCount,
        double startX, double startY, double stepX, double stepY, bool quasiMode)
    {
        var gDim = gPsi.Length / 2;
        var lDim = gLenz.Length / gPsi.Length;
        // 261230Cl 追加: native は長さを確かめずに gVec を gPsi と同じ数、gLenz を gPsi の lDim 倍だけ読む
        RequireLength(gVec, gPsi.Length, nameof(gVec));
        if (gLenz.Length % gPsi.Length != 0) throw new ArgumentException($"gLenz must be a multiple of {gPsi.Length} elements (has {gLenz.Length})", nameof(gLenz));
        var results = new double[(long)lDim * width * rowCount];

        if (quasiMode)
            _HRTEMSolverQuasiGrid(gDim, lDim, width, rowCount, startX, startY, stepX, stepY, gPsi, gVec, gLenz, results);
        else
            _HRTEMSolverTccGrid(gDim, lDim, width, rowCount, startX, startY, stepX, stepY, gPsi, gVec, gLenz, results);

        return results;
    }

    static public (double[] gPsi, double[] gVec, double[] gLenz) HRTEM_Helper(IEnumerable<(Complex Psi, PointD Vec, Complex[] Lenz)> g)
    {
        // 260420Cl 変更: 旧実装は AsParallel + SelectMany × 3 + 入れ子 new double[] で、
        // g の要素数 × Lenz.Length の tiny array アロケーションを大量発生させていた。
        // 並列化のうまみは無視できる一方、GC 圧力だけが大きかったため、
        // 一度 IList<T> に具体化して for ループで埋める素朴な実装に戻す。
        var list = g as IList<(Complex Psi, PointD Vec, Complex[] Lenz)> ?? g.ToArray();
        var gLen = list.Count;
        if (gLen == 0)
            return ([], [], []);
        var lDim = list[0].Lenz.Length;
        var gPsi = new double[gLen * 2];
        var gVec = new double[gLen * 2];
        var gLenz = new double[gLen * lDim * 2];
        for (int i = 0; i < gLen; i++)
        {
            var (psi, vec, lenz) = list[i];
            gPsi[2 * i] = psi.Real;
            gPsi[2 * i + 1] = psi.Imaginary;
            gVec[2 * i] = vec.X;
            gVec[2 * i + 1] = vec.Y;
            var dst = i * lDim * 2;
            for (int k = 0; k < lDim; k++)
            {
                var l = lenz[k];
                gLenz[dst + 2 * k] = l.Real;
                gLenz[dst + 2 * k + 1] = l.Imaginary;
            }
        }
        return (gPsi, gVec, gLenz);
        // 260420Cl 旧実装 (SelectMany チェーン + AsParallel):
        // var gP = g.AsParallel();
        // return (
        //     gP.SelectMany(e => new[] { e.Psi.Real, e.Psi.Imaginary }).ToArray(),
        //     gP.SelectMany(e => new[] { e.Vec.X, e.Vec.Y }).ToArray(),
        //     gP.SelectMany(e => e.Lenz.SelectMany(l => new[] { l.Real, l.Imaginary }).ToArray()).ToArray()
        //     );
    }
    #endregion


    #region EBSD
    /// <summary>EBSD強度を計算する。原子位置でのブロッホ波場に基づく。</summary>
    /// <param name="eigenValues">固有値 γ_j (bLen個)</param>
    /// <param name="eigenVectors">固有ベクトル C (bLen×bLen, column-major)</param>
    /// <param name="alpha">励起振幅 α_j (bLen個)</param>
    /// <param name="phaseNG">位相因子 P[n,g] (nAtoms×bLen, フィルタ済み)</param>
    /// <param name="sigma">後方散乱断面積 σ_n (nAtoms個)</param>
    /// <param name="thicknesses">厚さ配列 (tLen個)</param>
    /// <returns>各厚さでのEBSD強度 (tLen個)</returns>
    public static unsafe double[] EBSDSolver(
        Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, double[] thicknesses)
    {
        int bLen = eigenValues.Length;
        int nAtoms = sigma.Length;
        int tLen = thicknesses.Length;
        var intensity = new double[tLen];

        fixed (Complex* _vals = eigenValues, _vecs = eigenVectors, _alpha = alpha, _phase = phaseNG)
        fixed (double* _sigma = sigma, _intensity = intensity)
        {
            _EBSDSolver(bLen, nAtoms, tLen,
                (double*)_vals, (double*)_vecs, (double*)_alpha,
                (double*)_phase, _sigma, thicknesses, _intensity);
        }
        return intensity;
    }

    /// <summary>bLen を明示し、大きめの作業配列を再利用できるようにした overload。 (260321Ch)</summary>
    public static unsafe double[] EBSDSolver(
        int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, double[] thicknesses)
    {
        int nAtoms = sigma.Length;
        int tLen = thicknesses.Length;
        var intensity = new double[tLen];

        fixed (Complex* _vals = eigenValues, _vecs = eigenVectors, _alpha = alpha, _phase = phaseNG)
        fixed (double* _sigma = sigma, _intensity = intensity)
        {
            _EBSDSolver(bLen, nAtoms, tLen,
                (double*)_vals, (double*)_vecs, (double*)_alpha,
                (double*)_phase, _sigma, thicknesses, _intensity);
        }
        return intensity;
    }

    /// <summary>
    /// EBSD強度とTDSバックグラウンドを一括計算する。 (260316Cl 追加)
    /// 弾性信号 (S行列) と TDS (M行列) で同じ F_{jj'}(t) を共有し、
    /// exp(λt) の重複計算を排除する。C†×U×C は Eigen BLAS で高速に実行。
    /// 261106Ch: sigma が空なら局所源は原子0個として intensity に厚さ数分の0を返す。
    /// TDS は muBack から独立に計算するので、この場合 phaseNG も空でよい。
    /// </summary>
    public static unsafe (double[] intensity, double[] tdsIntensity) EBSDSolverWithTDS(
        Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, Complex[] muBack, double tdsCoeff, double[] thicknesses)
    {
        int bLen = eigenValues.Length;
        int nAtoms = sigma.Length;
        int tLen = thicknesses.Length;
        var intensity = new double[tLen];
        var tdsIntensity = new double[tLen];

        fixed (Complex* _vals = eigenValues, _vecs = eigenVectors, _alpha = alpha, _phase = phaseNG, _muBack = muBack)
        fixed (double* _sigma = sigma, _intensity = intensity, _tds = tdsIntensity)
        {
            _EBSDSolverWithTDS(bLen, nAtoms, tLen,
                (double*)_vals, (double*)_vecs, (double*)_alpha,
                (double*)_phase, _sigma, (double*)_muBack, tdsCoeff,
                thicknesses, _intensity, _tds);
        }
        return (intensity, tdsIntensity);
    }

    /// <summary>bLen を明示し、大きめの作業配列を再利用できるようにした overload。 (260321Ch)
    /// 261106Ch: sigma が空なら局所源は0。TDSはmuBackから独立に計算し、両出力の厚さ数は維持する。
    /// </summary>
    public static unsafe (double[] intensity, double[] tdsIntensity) EBSDSolverWithTDS(
        int bLen, Complex[] eigenValues, Complex[] eigenVectors, Complex[] alpha,
        Complex[] phaseNG, double[] sigma, Complex[] muBack, double tdsCoeff, double[] thicknesses)
    {
        int nAtoms = sigma.Length;
        int tLen = thicknesses.Length;
        var intensity = new double[tLen];
        var tdsIntensity = new double[tLen];

        fixed (Complex* _vals = eigenValues, _vecs = eigenVectors, _alpha = alpha, _phase = phaseNG, _muBack = muBack)
        fixed (double* _sigma = sigma, _intensity = intensity, _tds = tdsIntensity)
        {
            _EBSDSolverWithTDS(bLen, nAtoms, tLen,
                (double*)_vals, (double*)_vecs, (double*)_alpha,
                (double*)_phase, _sigma, (double*)_muBack, tdsCoeff,
                thicknesses, _intensity, _tds);
        }
        return (intensity, tdsIntensity);
    }

    #endregion


    #region Histogram
    static public (double[] profile, double[] pixels) Histogram(
        int width, int height,
        double centerX, double centerY,
        double pixSizeX, double pixSizeY,
        double fd,
        double ksi, double tau, double phi,
        double SpericalRadiusInverse,
        double[] Intensity, byte[] IsValid,
        int yMin, int yMax,
        double startAngle, double stepAngle,
        double[] r2
        )
    {
        var profile = new double[r2.Length];
        var pixels = new double[r2.Length];
        _Histogram(
            width, height,
            centerX, centerY,
            pixSizeX, pixSizeY,
            fd,
            ksi, tau, phi,
            SpericalRadiusInverse,
            Intensity, IsValid,
            yMin, yMax,
            startAngle, stepAngle,
            r2, r2.Length,
            profile, pixels);

        return (profile, pixels);
    }
    #endregion

}
