using System.Numerics;
using System.Reflection;
using MathNet.Numerics.LinearAlgebra.Complex;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261203Cl 追加: 境界の単一右辺・再利用・欠けたキャッシュの再構築。</summary>
[Collection("Bethe global settings")]
public class DiffractionBoundaryAlphaTests
{
    /// <summary>261203Cl 追加: 行交換と複素数を含む V で独立の逆行列の第一列と残差を検査。特異と表現限界は Boundary に返す。</summary>
    [Fact]
    public void BoundarySolvesOneIncidentWaveAndReportsFailures()
    {
        // 261204Cl 追加 (査読 wf_1ce256a1 の指摘): native を要求した実行 (CRYSTALLOGRAPHY_REQUIRE_NUMERIC_CHECKS=1) では、検査の入口が無い DLL で native の脚を黙って落とさない
        if (Environment.GetEnvironmentVariable("CRYSTALLOGRAPHY_REQUIRE_NUMERIC_CHECKS") == "1")
            Assert.True(NativeWrapper.NumericChecksAvailable, NativeWrapper.NumericChecksUnavailableReason);
        var (si, _) = BetheEigenReuseTests.TiltedSi();
        var bethe = new BetheMethod(si);
        foreach (bool useNative in NativeWrapper.NumericChecksAvailable ? new[] { false, true } : new[] { false })
        {
            Complex[] v = [0, new(1, 1), 1, new(-1, 2), 1, 0, 1, 0, new(2, -1)];
            var saved = (Complex[])v.Clone();
            var matrix = new DenseMatrix(3, 3, saved);
            var inverseColumn = matrix.Inverse().Column(0);
            var alpha = bethe.SolveDiffractionBoundary(useNative, 3, v, "PED", 200, 50, 7);
            Assert.Equal(saved, v); Assert.Equal(3, alpha.Length);
            var residual = matrix * new DenseVector(alpha) - new DenseVector(new Complex[] { 1, 0, 0 });
            Assert.True(residual.L2Norm() < 2e-14);
            for (int i = 0; i < 3; i++) Assert.True(Complex.Abs(alpha[i] - inverseColumn[i]) < 2e-14);

            // e₀ だけでは見えにくい、互いに平行またはほぼ平行な2列。正規の固有ベクトルと同程度のノルム。
            foreach (double separation in new[] { 0.0, 1e-310 })
            {
                var ex = Assert.Throws<NumericFailureException>(() =>
                    bethe.SolveDiffractionBoundary(useNative, 2, [1, 0, 1, separation], "PED", 200, 50, 7));
                Assert.Equal(NumericStage.Boundary, ex.Failure.Stage); Assert.Equal(7, ex.Failure.Direction);
                Assert.True(ex.Failure.Status is NativeWrapper.NativeSolveStatus.Singular or NativeWrapper.NativeSolveStatus.NonFiniteSolve);
            }
            var finite = bethe.SolveDiffractionBoundary(useNative, 2, [1, 0, 1, 1e-14], "SAED", 200, 50, -1);
            Assert.Equal(new Complex[] { 1, 0 }, finite);
        }
    }

    /// <summary>261203Cl 追加: V の尺度だけ変えて厚さを更新。境界を再度解くと打ち消される2倍が、全方位の波に残る。</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ThicknessReusesBoundaryAndMissingCacheRebuilds(bool ped)
    {
        // 261204Cl 追加 (査読 wf_1ce256a1 の指摘): native を要求した実行では、検査の入口が無い DLL で managed だけの合格にしない
        if (Environment.GetEnvironmentVariable("CRYSTALLOGRAPHY_REQUIRE_NUMERIC_CHECKS") == "1")
            Assert.True(NativeWrapper.NumericChecksAvailable, NativeWrapper.NumericChecksUnavailableReason);
        var (si, rot) = BetheEigenReuseTests.TiltedSi();
        bool previous = BetheMethod.EigenEnabled;
        try
        {
            // CI では native の使用を要求しても検査 ABI がない。この場合にも両方の公開入口が managed で完走する。
            foreach (bool useNative in new[] { false, true })
            {
                BetheMethod.EigenEnabled = useNative;
                var b = new BetheMethod(si); var fresh = new BetheMethod(si);
                // 261203Cl 追加: 2つの公開入口を同じ厚さ・結晶・方位で比べる。
                BetheMethod.Beam[] Calculate(BetheMethod instance, double t)
                {
                    if (ped) return instance.GetPrecessionElectronDiffraction(32, 200, rot, t, .015, 4);
                    return instance.GetDifractedBeamAmpriltudes(32, 200, rot, t);
                }
                Calculate(b, 30);
                var expected = Calculate(fresh, 60).ToDictionary(x => x.Index, x => x.Psi);
                var cache = typeof(BetheMethod).GetField(ped ? "pedBoundaryAlpha" : "saedBoundaryAlpha", BindingFlags.Instance | BindingFlags.NonPublic);
                Assert.NotNull(cache);
                var first = cache.GetValue(b);
                if (ped)
                {
                    var coefficients = Assert.IsType<Complex[][]>(first);
                    Assert.Equal(b.BeamsPED.Select(x => x.Length), coefficients.Select(x => x.Length));
                    foreach (var basis in b.EigenVectorsPED) for (int i = 0; i < basis.Values.Length; i++) basis.Values[i] *= 2;
                }
                else
                {
                    Assert.Equal(b.Beams.Length, Assert.IsType<Complex[]>(first).Length);
                    for (int i = 0; i < b.EigenVectors.Length; i++) b.EigenVectors[i] *= 2;
                }
                b.AfterPotentialMatrixHookForTest = _ => throw new InvalidOperationException("unexpected EVD");
                foreach (var beam in Calculate(b, 60))
                    Assert.True(Complex.Abs(beam.Psi - 2 * expected[beam.Index]) < 5e-12);
                if (ped)
                    for (int k = 0; k < b.BeamsPED.Length; k++)
                        for (int i = 0; i < b.BeamsPED[k].Length; i++)
                            Assert.True(Complex.Abs(b.BeamsPED[k][i].Psi - 2 * fresh.BeamsPED[k][i].Psi) < 5e-12);
                Assert.Same(first, cache.GetValue(b));

                // 261204Cl 追加 (査読 wf_1ce256a1 の指摘): α だけが欠けた場合 (Beams・固有解・条件は有効) も、α の長さの条件だけで作り直す。
                //   下の読み戻しの模擬は Beams も消すので、Beams の条件だけで作り直しになり、α の条件を確かめていなかった
                cache.SetValue(b, null);
                int alphaOnlyRebuilds = 0;
                b.AfterPotentialMatrixHookForTest = _ => Interlocked.Increment(ref alphaOnlyRebuilds);
                foreach (var beam in Calculate(b, 60))
                    Assert.True(Complex.Abs(beam.Psi - expected[beam.Index]) < 5e-12);
                Assert.Equal(1, alphaOnlyRebuilds); Assert.NotNull(cache.GetValue(b));

                // 非直列化の α が欠けた読み戻しを模す。古い V は使わず、物理的な基底を再構築する。
                cache.SetValue(b, null);
                if (ped) b.BeamsPED = null; else b.Beams = null; // これらの配列も NonSerialized
                int rebuilds = 0;
                b.AfterPotentialMatrixHookForTest = _ => Interlocked.Increment(ref rebuilds);
                foreach (var beam in Calculate(b, 60))
                    Assert.True(Complex.Abs(beam.Psi - expected[beam.Index]) < 5e-12);
                Assert.Equal(1, rebuilds); Assert.NotSame(first, cache.GetValue(b));
            }
        }
        finally { BetheMethod.EigenEnabled = previous; }
    }

    // 261210Cl 削除: 旧名の getter (EigenVectorsInverse・EigenVectorsInversePED) を消したので、この試験は下の BoundaryAlphaSolvesTheEigenvectorSystem に置き換え
//    /// <summary>261203Cl 追加 (作者の回答 12-03 23:4x「旧名を 1 版残す」): 互換の getter EigenVectorsInverse・EigenVectorsInversePED は V⁻¹ を返し
//    /// (V·V⁻¹ = I)、その第一列は計算が使った境界解 α と一致する。読むたびに作り直すので、計算の後で読んでも振幅は変わらない。</summary>
//    [Theory]
//    [InlineData(false)]
//    [InlineData(true)]
//    public void ObsoleteInverseGettersRebuildTheInverse(bool ped)
//    {
//        var (si, rot) = BetheEigenReuseTests.TiltedSi();
//        var b = new BetheMethod(si);
//        var cache = typeof(BetheMethod).GetField(ped ? "pedBoundaryAlpha" : "saedBoundaryAlpha", BindingFlags.Instance | BindingFlags.NonPublic);
//        Assert.NotNull(cache);
//        static void Check(DenseMatrix v, DenseMatrix inverse, Complex[] alpha, string where)
//        {
//            double residual = (v * inverse - DenseMatrix.CreateIdentity(v.RowCount)).InfinityNorm();
//            Assert.True(residual < 1e-10, $"{where}: |V·V⁻¹ − I|∞ = {residual:e3}");
//            double scale = 1 + alpha.Max(Complex.Abs);
//            for (int i = 0; i < alpha.Length; i++)
//                Assert.True(Complex.Abs(inverse[i, 0] - alpha[i]) < 1e-10 * scale, $"{where}: row {i} of the first column = {inverse[i, 0]}, alpha = {alpha[i]}");
//        }
//#pragma warning disable CS0618 // 261203Cl: 1 版だけ残す旧名を試す
//        if (ped)
//        {
//            var before = b.GetPrecessionElectronDiffraction(32, 200, rot, 30, .015, 4).ToDictionary(x => x.Index, x => x.Psi);
//            var alpha = Assert.IsType<Complex[][]>(cache.GetValue(b));
//            var inverse = b.EigenVectorsInversePED;
//            Assert.Equal(b.EigenVectorsPED.Length, inverse.Length);
//            for (int k = 0; k < inverse.Length; k++)
//            {
//                if (b.EigenVectorsPED[k] == null) { Assert.Null(inverse[k]); continue; }
//                Check(b.EigenVectorsPED[k], inverse[k], alpha[k], $"PED direction {k}");
//            }
//            Assert.NotSame(inverse[0], b.EigenVectorsInversePED[0]);
//            foreach (var beam in b.GetPrecessionElectronDiffraction(32, 200, rot, 30, .015, 4))
//                Assert.True(Complex.Abs(beam.Psi - before[beam.Index]) < 1e-12, $"{beam.Index}: {beam.Psi} vs {before[beam.Index]}");
//        }
//        else
//        {
//            Assert.Null(b.EigenVectorsInverse);
//            var before = b.GetDifractedBeamAmpriltudes(32, 200, rot, 30).ToDictionary(x => x.Index, x => x.Psi);
//            int n = b.EigenValues.Length;
//            var inverse = b.EigenVectorsInverse;
//            Assert.Equal(n * n, inverse.Length);
//            Check(new DenseMatrix(n, n, b.EigenVectors), new DenseMatrix(n, n, inverse), Assert.IsType<Complex[]>(cache.GetValue(b)), "SAED");
//            Assert.NotSame(inverse, b.EigenVectorsInverse);
//            foreach (var beam in b.GetDifractedBeamAmpriltudes(32, 200, rot, 30))
//                Assert.True(Complex.Abs(beam.Psi - before[beam.Index]) < 1e-12, $"{beam.Index}: {beam.Psi} vs {before[beam.Index]}");
//        }
//#pragma warning restore CS0618
//    }

    /// <summary>261210Cl 追加 (旧名の getter を消したので、上の試験のうち getter に依らない部分を残す): SAED・PED の計算が実際に使った境界解 α は
    /// V·α = e₀ (入射波だけが 1) を満たす。V は計算が残した固有ベクトル (EigenVectors・EigenVectorsPED)。</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void BoundaryAlphaSolvesTheEigenvectorSystem(bool ped)
    {
        var (si, rot) = BetheEigenReuseTests.TiltedSi();
        var b = new BetheMethod(si);
        var cache = typeof(BetheMethod).GetField(ped ? "pedBoundaryAlpha" : "saedBoundaryAlpha", BindingFlags.Instance | BindingFlags.NonPublic);
        Assert.NotNull(cache);
        static void Check(DenseMatrix v, Complex[] alpha, string where)
        {
            Assert.Equal(v.RowCount, alpha.Length);
            var e0 = v * new DenseVector(alpha);
            double scale = 1 + alpha.Max(Complex.Abs);
            for (int i = 0; i < e0.Count; i++)
                Assert.True(Complex.Abs(e0[i] - (i == 0 ? 1 : 0)) < 1e-10 * scale, $"{where}: row {i} of V·alpha = {e0[i]}");
        }
        if (ped)
        {
            b.GetPrecessionElectronDiffraction(32, 200, rot, 30, .015, 4);
            var alpha = Assert.IsType<Complex[][]>(cache.GetValue(b));
            int checkedDirections = 0;
            for (int k = 0; k < b.EigenVectorsPED.Length; k++)
            {
                if (b.EigenVectorsPED[k] == null) continue;
                Check(b.EigenVectorsPED[k], alpha[k], $"PED direction {k}");
                checkedDirections++;
            }
            Assert.True(checkedDirections > 0);
        }
        else
        {
            b.GetDifractedBeamAmpriltudes(32, 200, rot, 30);
            int n = b.EigenValues.Length;
            Check(new DenseMatrix(n, n, b.EigenVectors), Assert.IsType<Complex[]>(cache.GetValue(b)), "SAED");
        }
    }
}
