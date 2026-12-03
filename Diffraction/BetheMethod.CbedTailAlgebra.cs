using System;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using CDense = MathNet.Numerics.LinearAlgebra.Complex.DenseMatrix;
using FDense = MathNet.Numerics.LinearAlgebra.Complex32.DenseMatrix;
using F = MathNet.Numerics.Complex32;
using Op = Crystallography.NativeWrapper.GemmOperation;
namespace Crystallography;
public partial class BetheMethod
{
    // 261203Cl 追加: 裾の native の経路の条件はここだけで決める。「Native を無効化」(EigenEnabled = false) では従来どおり MathNet の managed。
    //   積は GEMM の入口、EVD・逆行列・ペンシル・探りの伝播は検査つきの入口があるとき。EigenEnabled は起動時にだけ設定される
    private static bool CbedNativeGemm => EigenEnabled && NativeWrapper.ComplexGemmAvailable;
    private static bool CbedNativeChecks => EigenEnabled && NativeWrapper.NumericChecksAvailable;

    // 261203Cl 追加: 再試行は入口がないときだけ。計算中の失敗を正しい振幅として使わない。
    private static void CheckCbedAlgebra(NativeWrapper.NativeSolveStatus status, string operation)
    {
        if (status == NativeWrapper.NativeSolveStatus.OutOfMemory) throw new OutOfMemoryException(operation);
        if (status != NativeWrapper.NativeSolveStatus.Ok) throw new ArithmeticException($"CBED {operation}: {status}");
    }

    // 261203Cl 追加: 物理基底の列優先の積。共役転置はコピーせず演算指定で渡す。
    private static Matrix<Complex> CbedProduct(Matrix<Complex> a, Matrix<Complex> b, bool adjoint = false)
    {
        int m = adjoint ? a.ColumnCount : a.RowCount, k = adjoint ? a.RowCount : a.ColumnCount;
        if (k != b.RowCount) throw new ArgumentException("CBED GEMM dimensions");
        if (a is CDense ad && b is CDense bd && CbedNativeGemm) {
            var c = new CDense(m,b.ColumnCount);
            if (NativeWrapper.TryGemm64(adjoint ? Op.ConjugateTranspose : Op.Normal,Op.Normal,m,b.ColumnCount,k,
                Complex.One,ad.Values,Math.Max(1,ad.RowCount),bd.Values,Math.Max(1,bd.RowCount),Complex.Zero,c.Values,Math.Max(1,m),out var status)) {
                CheckCbedAlgebra(status,"ZGEMM");
                return c;
            }
        }
        return adjoint ? a.ConjugateTransposeThisAndMultiply(b) : a * b;
    }

    // 261203Cl 追加: 裾だけを単精度で積み、既存の順序で倍精度に戻す。
    private static Matrix<F> CbedProduct32(FDense a, FDense b, bool adjoint = false)
    {
        int m = adjoint ? a.ColumnCount : a.RowCount, k = adjoint ? a.RowCount : a.ColumnCount;
        if (k != b.RowCount) throw new ArgumentException("CBED CGEMM dimensions");
        if (CbedNativeGemm) {
            var c = new FDense(m,b.ColumnCount);
            if (NativeWrapper.TryGemm32(adjoint ? Op.ConjugateTranspose : Op.Normal,Op.Normal,m,b.ColumnCount,k,
                F.One,a.Values,Math.Max(1,a.RowCount),b.Values,Math.Max(1,b.RowCount),F.Zero,c.Values,Math.Max(1,m),out var status)) {
                CheckCbedAlgebra(status,"CGEMM");
                return c;
            }
        }
        return adjoint ? a.ConjugateTransposeThisAndMultiply(b) : a * b;
    }

    // 261203Cl 追加: 固有値と右基底は一組で移す。後段が同じ基底から左基底を作る。
    private static (MathNet.Numerics.LinearAlgebra.Vector<Complex> EigenValues, Matrix<Complex> EigenVectors) CbedEigenbasis(Matrix<Complex> a)
    {
        if (CbedNativeChecks && a is CDense dense) {
            int n = a.RowCount;var v = new CDense(n,n);var w = new Complex[n];
            CheckCbedAlgebra(NativeWrapper.EigenSolverChecked(n,dense.Values,w,v.Values),"EVD");
            return (MathNet.Numerics.LinearAlgebra.Complex.DenseVector.OfArray(w),v);
        }
        var evd=a.Evd(Symmetricity.Asymmetric);
        return (evd.EigenValues,evd.EigenVectors);
    }

    // 261203Cl 追加: 左基底を対応する右基底から求め、既存の残差検査を通す。
    private static Matrix<Complex> CbedInverse(Matrix<Complex> a)
    {
        if (CbedNativeChecks && a is CDense dense) {
            var inverse = new CDense(a.RowCount,a.ColumnCount);
            CheckCbedAlgebra(NativeWrapper.InverseChecked(a.RowCount,dense.Values,inverse.Values),"inverse");
            return inverse;
        }
        return a.Inverse();
    }
}
