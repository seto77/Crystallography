// 261118Cl 新規 (codex2 第 15 回 §4 の 1「配布物の native の数値検査」): 読み込んだ native DLL そのもので、検査つき・生値の入口が
//   正しく働くかを確かめる自己検査。配布物の起動の検査 (ReciPro.exe --smoke) が呼び、CI の smoke (ARM64・x64 の各 flavor) が結果を要求する。
//   内容は公開の試験 (tests/NativeNumericChecksTests) の要点を小さくしたもの: 入口と ABI、正常な EVD (残差・旧の入口との一致)、
//   生値の EBSD の局所の積分 (閉じた式)、CBED の伝播 (旧の入口との一致)、非有限の入力・強制の未収束・特異・出力のあふれを状態で返すこと
//   (clang-cl の /fp:fast が有限性の判定を畳むと、NaN の入力やあふれを Ok と返す。ARM64 の配布物ではここでしか確かめられない)
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;

namespace Crystallography;

public static partial class NativeWrapper
{
    /// <summary>261118Cl 追加: 読み込んだ native DLL の数値の自己検査。Ok = 全部の項目が合格。Detail は合格なら要約、不合格なら失敗した項目</summary>
    public static (bool Ok, string Detail) NumericSelfTest()
    {
        if (!Enabled) return (false, "native library is not loaded: " + LastLoadError);
        if (!NumericChecksAvailable) return (false, "numeric-check entry points are not available: " + NumericChecksUnavailableReason);
        var failures = new List<string>();
        void Check(bool ok, string what) { if (!ok) failures.Add(what); }
        static bool AllNaN(Complex[] a, int n) { for (int i = 0; i < n; i++) if (!double.IsNaN(a[i].Real) || !double.IsNaN(a[i].Imaginary)) return false; return true; }
        double evdResidual = double.NaN, ebsdRel = double.NaN, cbedRel = double.NaN, matExpRel = 0; // 261231Cl 変更: matExpRel を追加
        double evdBigResidual = double.NaN, gemmErr64 = double.NaN, gemmErr32 = double.NaN; string evdBigBackend = "?"; // 261203Cl 追加: 項目 8・9
        try
        {
            // 1. 正常な EVD: エルミートに吸収 (対角の正の虚部) を足した 6×6 (深さで減衰する固有値)
            const int b = 6, nAtoms = 3;
            var a = new Complex[b * b];
            for (int i = 0; i < b; i++)
                for (int j = 0; j < b; j++)
                    a[j * b + i] = i == j ? new Complex(0.05 * i, 0.004 * (1 + i)) : new Complex(0.01 / (1 + i + j), 0);
            var values = new Complex[b]; var vectors = new Complex[b * b]; var diag = new double[NumericDiagLength];
            var st = EigenSolverChecked(b, a, values, vectors, NumericCheckFlags.VerifyResidual, diag);
            Check(st == NativeSolveStatus.Ok, $"EVD status {st}");
            evdResidual = diag[2];
            Check(evdResidual < 1e-12, $"EVD residual {evdResidual:e2}");
            var (legacyValues, _) = EigenSolver(b, a);
            var s1 = legacyValues.OrderBy(z => z.Real).ThenBy(z => z.Imaginary).ToArray();
            var s2 = values.OrderBy(z => z.Real).ThenBy(z => z.Imaginary).ToArray();
            Check(Enumerable.Range(0, b).All(i => (s1[i] - s2[i]).Magnitude < 1e-12), "EVD eigenvalues differ from the legacy entry point");

            // 2. 生値の EBSD の局所の源: I(t) = Σ_n σ_n ∫₀ᵗ |Σ_j B_nj e^{2πiγ_j z}|² dz (B = P·C·diag(α)) の閉じた式
            //    ∫₀ᵗ e^{2πi(γ_j − γ_k*) z} dz = (e^{2πi d t} − 1) / (2πi d)、d = γ_j − γ_k*
            var psi0 = new Complex[b]; psi0[0] = 1; var alpha = new Complex[b];
            st = PartialPivLuSolveChecked(b, vectors, psi0, alpha);
            Check(st == NativeSolveStatus.Ok, $"LU status {st}");
            var phase = new Complex[nAtoms * b];
            // for (int i = 0; i < phase.Length; i++) phase[i] = Complex.FromPolarCoordinates(1, 0.7 * i); // 261118Cl 変更前 (codex2 第 16 回: 原子と反射に分離でき、原子の位相は強度で消えた)
            for (int g = 0; g < b; g++) for (int n = 0; n < nAtoms; n++) phase[g * nAtoms + n] = Complex.FromPolarCoordinates(1, 0.7 * g * (n + 1) + 0.3 * n); // 原子ごとに反射に依る位相 (原子の添字の誤りにも感度)
            double[] sigma = [0.4, 0.25, 0.1], thick = [3.0, 8.0];
            var raw = new double[thick.Length];
            st = EBSDSolverRaw(b, values, vectors, alpha, phase, sigma, thick, raw);
            Check(st == NativeSolveStatus.Ok, $"EBSD raw status {st}");
            var B = new Complex[nAtoms, b];
            for (int n = 0; n < nAtoms; n++)
                for (int j = 0; j < b; j++)
                {
                    Complex s = 0;
                    for (int g = 0; g < b; g++) s += phase[g * nAtoms + n] * vectors[j * b + g];
                    B[n, j] = s * alpha[j];
                }
            ebsdRel = 0;
            for (int ti = 0; ti < thick.Length; ti++)
            {
                Complex sum = 0;
                for (int n = 0; n < nAtoms; n++)
                    for (int j = 0; j < b; j++)
                        for (int k = 0; k < b; k++)
                        {
                            var d = values[j] - Complex.Conjugate(values[k]);
                            var f = d.Magnitude < 1e-14 ? thick[ti] : (Complex.Exp(new Complex(0, 2 * Math.PI) * d * thick[ti]) - 1) / (new Complex(0, 2 * Math.PI) * d);
                            sum += sigma[n] * B[n, j] * Complex.Conjugate(B[n, k]) * f;
                        }
                ebsdRel = Math.Max(ebsdRel, Math.Abs(raw[ti] - sum.Real) / Math.Abs(sum.Real));
            }
            Check(ebsdRel < 1e-9, $"EBSD local source differs from the closed form (rel {ebsdRel:e2})");

            // 2b. 旧の EBSD の丸め (NbLegacyClamp): 負・NaN の σ で生値は負・NaN、旧の入口はビットで +0 (fast-math で比較が畳まれると負や NaN が漏れる)
            foreach (var badSigma in new[] { new[] { -0.4, -0.25, -0.1 }, new[] { double.NaN, 0.25, 0.1 } })
            {
                var r = new double[thick.Length];
                st = EBSDSolverRaw(b, values, vectors, alpha, phase, badSigma, thick, r);
                // Check(st == NativeSolveStatus.Ok && r.All(x => double.IsNaN(x) || x < 0), ...); // 261118Cl 変更前 (codex2 第 17 回: 負と NaN を取り違えても、−∞ でも合格した)
                bool rawOk = double.IsNaN(badSigma[0]) ? r.All(double.IsNaN) : r.All(x => double.IsFinite(x) && x < 0); // 負の σ = 全部が有限の負、NaN の σ = 全部が NaN
                Check(st == NativeSolveStatus.Ok && rawOk, $"EBSD raw with σ {badSigma[0]}: status {st}, values {string.Join(", ", r)}");
                var legacyEbsd = EBSDSolver(b, values, vectors, alpha, phase, badSigma, thick);
                Check(legacyEbsd.All(x => BitConverter.DoubleToInt64Bits(x) == 0), $"legacy EBSD clamp with σ {badSigma[0]}: {string.Join(", ", legacyEbsd)} (expected +0)");
            }

            // 3. CBED の伝播: 検査つきの入口が旧の入口と同じ値
            double[] t = [5, 12.5, 40];
            var legacy = CBEDSolver_Eigen(a, psi0, t);
            var result = new Complex[b * t.Length];
            st = CBEDSolver_EigenChecked(b, a, psi0, t, result);
            Check(st == NativeSolveStatus.Ok, $"CBED status {st}");
            Check(legacy.All(z => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary)) && result.All(z => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary)), "CBED values are not finite"); // 261118Cl 追加 (codex2 第 16 回)
            double max = legacy.Max(z => z.Magnitude);
            cbedRel = Enumerable.Range(0, result.Length).Max(i => (legacy[i] - result[i]).Magnitude) / max;
            Check(cbedRel < 1e-11, $"CBED differs from the legacy entry point (rel {cbedRel:e2})");

            // 3b. 261231Cl 追加: 行列指数 (CBED の既定の解き方) が、等間隔の厚さで固有値解と同じ値。刻みの小さい例から、2 乗を繰り返す大きい例まで
            foreach (var (scale, step) in new[] { (1.0, 0.05), (1.0, 12.5), (20.0, 40.0) })
            {
                var m = Array.ConvertAll(a, z => scale * z); double[] tExp = [step, 2 * step, 3 * step];
                var byEvd = CBEDSolver_Eigen(m, psi0, tExp); var byExp = CBEDSolver_MatExp(m, psi0, tExp);
                for (int i = 0; i < byEvd.Length; i++)
                {
                    double d = (byEvd[i] - byExp[i]).Magnitude / byEvd.AsSpan(i / b * b, b).ToArray().Max(z => z.Magnitude); // 厚さごとの最大で割る
                    matExpRel = double.IsNaN(d) ? double.PositiveInfinity : Math.Max(matExpRel, d);
                }
            }
            Check(matExpRel < 1e-9, $"CBED by the matrix exponential differs from the eigenvalue solution (rel {matExpRel:e2})");

            // 4. 非有限の入力: 状態 NonFiniteInput、出力は NaN
            var bad = (Complex[])a.Clone(); bad[7] = new Complex(double.NaN, 0);
            st = EigenSolverChecked(b, bad, values, vectors);
            Check(st == NativeSolveStatus.NonFiniteInput && AllNaN(values, b) && AllNaN(vectors, b * b), $"NaN input: status {st}");

            // 5. 強制の未収束 (三角でない 2×2): 状態 EvdNoConvergence
            var v2 = new Complex[2]; var w2 = new Complex[4];
            st = EigenSolverChecked(2, [1, 2, 3, 4], v2, w2, NumericCheckFlags.TestForceNoConvergence);
            Check(st == NativeSolveStatus.EvdNoConvergence && AllNaN(v2, 2), $"forced no-convergence: status {st}");

            // 6. 特異な行列: 状態 Singular
            st = InverseChecked(2, [1, 1, 1, 1], new Complex[4]);
            Check(st == NativeSolveStatus.Singular, $"singular inverse: status {st}");

            // 7. 出力のあふれ: exp(2πiλt) が +∞ → NonFiniteOutput
            st = CBEDSolver_EigenChecked(2, [new(1, -50), 0, 0, 2], [1, 0], [1000.0], new Complex[2]);
            Check(st == NativeSolveStatus.NonFiniteOutput, $"overflow: status {st}");

            // 8. 261203Cl 追加: 同梱の固定核 (ZGEEV) を通る大きさの EVD。実効 N ≥ 320 (261203Cl 変更: 旧 384) は AVX2・AVX512 の親で ZGEEV、generic・ARM64 は Eigen
            //    (native の EfZgeevMinDim)。上の 1〜7 は 6×6 以下で、固定核を一度も通らなかった (codex2 見直し第 1・2 回、査読のワークフロー)。
            //    行列は三重対角 (vendor/zgeev/recipe/smoke.c と同じ) なので、残差と trace を managed で独立に O(N²) で確かめられる。
            //    native の残差は分母が 0 だと 0 を返すので、各列のノルムが 0 でないことも見る。diag[4] = この呼び出しが使った実装 (0 = Eigen、1 = ZGEEV)
            // const int nBig = 384; // native の EfZgeevMinDim と同じ値。境目を動かすときはここも動かす (上げたままだと AVX2・AVX512 の親で「eigen で走った」と落ちる) (261203Cl 変更前)
            const int nBig = 320; // 261203Cl 変更: 境目 384 → 320 に合わせた。native の EfZgeevMinDim と同じ値。境目を動かすときはここも動かす (上げたままだと AVX2・AVX512 の親で「eigen で走った」と落ちる)
            var big = new Complex[nBig * nBig];
            for (int i = 0; i < nBig; i++)
            {
                big[i + nBig * i] = new Complex(0.01 * i, 0.0001 * (i % 7));
                if (i > 0) { big[i + nBig * (i - 1)] = new Complex(0.003, 0.0006); big[i - 1 + nBig * i] = new Complex(0.002, -0.0006); }
            }
            var bigValues = new Complex[nBig]; var bigVectors = new Complex[nBig * nBig]; var bigDiag = new double[5];
            st = EigenSolverChecked(nBig, big, bigValues, bigVectors, NumericCheckFlags.VerifyResidual, bigDiag);
            Check(st == NativeSolveStatus.Ok && bigDiag[2] >= 0 && bigDiag[2] < 1e-10, $"EVD N={nBig}: status {st}, native residual {bigDiag[2]:e2}");
            double rr = 0, vv = 0; bool columnsOk = true; Complex trace = 0, lambdaSum = 0;
            for (int j = 0; j < nBig; j++)
            {
                double col = 0;
                for (int i = 0; i < nBig; i++)
                {
                    var y = bigVectors[i + nBig * j];
                    var r = -bigValues[j] * y;
                    for (int k = Math.Max(0, i - 1); k <= Math.Min(nBig - 1, i + 1); k++) r += big[i + nBig * k] * bigVectors[k + nBig * j];
                    rr += r.Real * r.Real + r.Imaginary * r.Imaginary;
                    col += y.Real * y.Real + y.Imaginary * y.Imaginary;
                }
                columnsOk &= double.IsFinite(col) && col > 0;
                vv += col; trace += big[j + nBig * j]; lambdaSum += bigValues[j];
            }
            evdBigResidual = Math.Sqrt(rr / vv);
            Check(columnsOk && evdBigResidual < 1e-10, $"EVD N={nBig}: independent residual {evdBigResidual:e2}, all columns nonzero {columnsOk}");
            Check((lambdaSum - trace).Magnitude <= 1e-10 * Math.Max(1, trace.Magnitude), $"EVD N={nBig}: sum of eigenvalues differs from the trace by {(lambdaSum - trace).Magnitude:e2}");
            // 固定核は Release|x64 の AVX2・AVX512 の親だけに入る (Crystallography.Native.vcxproj)。その親が黙って Eigen に戻ると大きな N が遅くなるだけで数値は合うので (実測は native の EfZgeevMinDim の注記)、実装も確かめる
            evdBigBackend = bigDiag[4] == 1 ? "zgeev" : bigDiag[4] == 0 ? "eigen" : "unknown";
            var expectedBackend = LoadedNativeLibrary is { } loaded && (loaded.Contains(".avx2.", StringComparison.OrdinalIgnoreCase) || loaded.Contains(".avx512.", StringComparison.OrdinalIgnoreCase)) ? "zgeev" : "eigen";
            Check(evdBigBackend == expectedBackend, $"EVD N={nBig} ran on {evdBigBackend}, but {LoadedNativeLibrary} must use {expectedBackend}");

            // 9. 261203Cl 追加: 検査つきの複素 GEMM (単精度・倍精度)。C = α AᴴB + β C を、列優先・余白つき (ld > 行数) で managed の三重ループと比べる。
            //    A の余白には NaN を置く (有効な行だけを読むこと)。C の余白が保たれること、非有限の入力は NonFiniteInput で有効な出力が全部 NaN、
            //    容量が 1 要素足りない C は Args で不変 (有限性の判定が /fp:fast で畳まれていないこと・境界の検査を、配布する親ごとに確かめる)
            const int gm = 37, gn = 29, gk = 41, lda = gk + 2, ldb = gk + 1, ldc = gm + 3;
            var rng = new Random(261203);
            Complex Rnd() => new(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
            var ga = new Complex[gm * lda]; var gb = new Complex[gn * ldb]; var gc0 = new Complex[gn * ldc];
            for (int i = 0; i < ga.Length; i++) ga[i] = i % lda < gk ? Rnd() : new Complex(double.NaN, double.NaN);
            for (int i = 0; i < gb.Length; i++) gb[i] = Rnd();
            for (int i = 0; i < gc0.Length; i++) gc0[i] = Rnd();
            Complex gAlpha = new(0.7, -0.4), gBeta = new(-0.3, 0.2);
            // 参照 (managed の三重ループ、余白は start のまま)。native を呼ぶ前に作る: native が入力を書き換える退行で、期待値まで同じ向きにずれないように (codex2 見直し第 3 回)
            Complex[] GemmExpected(Complex[] left, Complex[] right, Complex alpha, Complex beta, Complex[] start)
            {
                var expected = (Complex[])start.Clone();
                for (int j = 0; j < gn; j++)
                    for (int i = 0; i < gm; i++)
                    {
                        Complex s = 0;
                        for (int l = 0; l < gk; l++) s += Complex.Conjugate(left[l + lda * i]) * right[l + ldb * j];
                        expected[i + ldc * j] = alpha * s + beta * start[i + ldc * j];
                    }
                return expected;
            }
            // 有効な要素の最大の差 (参照の大きさは 1 の桁) と、余白が元のままか
            (double Err, bool PadKept) GemmCompare(Complex[] got, Complex[] expected)
            {
                double err = 0; bool pad = true;
                for (int j = 0; j < gn; j++)
                    for (int i = 0; i < ldc; i++)
                    {
                        if (i >= gm) { pad &= got[i + ldc * j] == expected[i + ldc * j]; continue; }
                        var d = (got[i + ldc * j] - expected[i + ldc * j]).Magnitude;
                        err = double.IsNaN(d) ? double.NaN : Math.Max(err, d);
                    }
                return (err, pad);
            }
            static bool ActiveAllNaN(Complex[] c, int m, int n, int ld) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) if (!double.IsNaN(c[i + ld * j].Real) || !double.IsNaN(c[i + ld * j].Imaginary)) return false; return true; }

            var expected64 = GemmExpected(ga, gb, gAlpha, gBeta, gc0);
            var c64 = (Complex[])gc0.Clone();
            bool has64 = TryGemm64(GemmOperation.ConjugateTranspose, GemmOperation.Normal, gm, gn, gk, gAlpha, ga, lda, gb, ldb, gBeta, c64, ldc, out st);
            (gemmErr64, bool pad64) = GemmCompare(c64, expected64);
            Check(has64 && st == NativeSolveStatus.Ok && gemmErr64 < 1e-13 && pad64, $"ZGEMM: entry {has64}, status {st}, error {gemmErr64:e2}, padding kept {pad64}");

            static MathNet.Numerics.Complex32 To32(Complex z) => new((float)z.Real, (float)z.Imaginary);
            static Complex To64(MathNet.Numerics.Complex32 z) => new(z.Real, z.Imaginary);
            var a32 = Array.ConvertAll(ga, To32); var b32 = Array.ConvertAll(gb, To32); var c32 = Array.ConvertAll(gc0, To32);
            var expected32 = GemmExpected(Array.ConvertAll(a32, To64), Array.ConvertAll(b32, To64), To64(To32(gAlpha)), To64(To32(gBeta)), Array.ConvertAll(c32, To64)); // 単精度に丸めた入力と係数から
            bool has32 = TryGemm32(GemmOperation.ConjugateTranspose, GemmOperation.Normal, gm, gn, gk, To32(gAlpha), a32, lda, b32, ldb, To32(gBeta), c32, ldc, out st);
            (gemmErr32, bool pad32) = GemmCompare(Array.ConvertAll(c32, To64), expected32);
            Check(has32 && st == NativeSolveStatus.Ok && gemmErr32 < 1e-4 && pad32, $"CGEMM: entry {has32}, status {st}, error {gemmErr32:e2}, padding kept {pad32}");

            var badB = (Complex[])gb.Clone(); badB[3] = new Complex(0, double.PositiveInfinity);
            c64 = (Complex[])gc0.Clone();
            TryGemm64(GemmOperation.ConjugateTranspose, GemmOperation.Normal, gm, gn, gk, gAlpha, ga, lda, badB, ldb, gBeta, c64, ldc, out st);
            Check(st == NativeSolveStatus.NonFiniteInput && ActiveAllNaN(c64, gm, gn, ldc) && GemmCompare(c64, expected64).PadKept, $"ZGEMM with a nonfinite input: status {st}");
            var bad32 = (MathNet.Numerics.Complex32[])b32.Clone(); bad32[3] = new MathNet.Numerics.Complex32(float.NaN, 0);
            c32 = Array.ConvertAll(gc0, To32);
            TryGemm32(GemmOperation.ConjugateTranspose, GemmOperation.Normal, gm, gn, gk, To32(gAlpha), a32, lda, bad32, ldb, To32(gBeta), c32, ldc, out st);
            Check(st == NativeSolveStatus.NonFiniteInput && ActiveAllNaN(Array.ConvertAll(c32, To64), gm, gn, ldc) && GemmCompare(Array.ConvertAll(c32, To64), expected32).PadKept, $"CGEMM with a nonfinite input: status {st}");

            var shortC = gc0[..((gn - 1) * ldc + gm - 1)]; var shortBefore = (Complex[])shortC.Clone(); // 必要な長さ (gn−1)·ldc + gm より 1 要素短い
            TryGemm64(GemmOperation.ConjugateTranspose, GemmOperation.Normal, gm, gn, gk, gAlpha, ga, lda, gb, ldb, gBeta, shortC, ldc, out st);
            Check(st == NativeSolveStatus.Args && shortC.AsSpan().SequenceEqual(shortBefore), $"ZGEMM with a short output: status {st}");
        }
        catch (Exception ex) { failures.Add($"{ex.GetType().Name}: {ex.Message}"); }
        return failures.Count == 0
            // ? (true, $"ok (EVD residual {evdResidual:e1}, EBSD rel {ebsdRel:e1}, CBED rel {cbedRel:e1})") // 261203Cl 変更前
            // ? (true, $"ok (EVD residual {evdResidual:e1}, EBSD rel {ebsdRel:e1}, CBED rel {cbedRel:e1}, EVD384 {evdBigBackend} residual {evdBigResidual:e1}, GEMM err {gemmErr64:e1}/{gemmErr32:e1})") // 261203Cl 変更: 項目 8・9
            ? (true, $"ok (EVD residual {evdResidual:e1}, EBSD rel {ebsdRel:e1}, CBED rel {cbedRel:e1}, matrix exponential rel {matExpRel:e1}, EVD320 {evdBigBackend} residual {evdBigResidual:e1}, GEMM err {gemmErr64:e1}/{gemmErr32:e1})") // 261203Cl 変更: 項目 8・9。境目 384 → 320 で表示も EVD320
            : (false, string.Join("; ", failures));
    }
}
