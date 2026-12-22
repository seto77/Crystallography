using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261209Cl 追加: native (Crystallography.Native) が読めないと走らない STEM の試験 (EDX の伝播・managed と native の比較)。
/// CI は native を組まずに managed で試験するので、読めなければ明示的に Skip する。CRYSTALLOGRAPHY_REQUIRE_NUMERIC_CHECKS=1 なら走らせて落とす (ほかの native の試験と同じ)</summary>
public sealed class NativeStemFactAttribute : FactAttribute
{
    public NativeStemFactAttribute()
    {
        if (!NativeWrapper.Enabled && Environment.GetEnvironmentVariable("CRYSTALLOGRAPHY_REQUIRE_NUMERIC_CHECKS") != "1")
            Skip = "Crystallography.Native is required (STEM-EDX and the managed/native comparison): " + NativeWrapper.LastLoadError;
    }
}

/// <summary>261209Cl 新規 (Q2、作者回答 §8): STEM の ADF 像 (弾性・TDS・合成) の規格化と検出器の環。
/// 像は N₀ (q=(0,0,0) の有効なエントリの数 = 4 近傍の補間がそろう絞り内の入射方向の数、EDX の像の除数と同じ量) で割る = 入射電子 1 個あたりの検出確率。
/// 以前は方向格子に内接する円の半径² ((div/2)² &lt; N₀) で割っており、値は div ごとに N₀/(div/2)² 倍だけ大きかった
/// (旧版の TIFF とは一律の倍率では比べられない)。検出器の環は半開区間 [inner, outer) (隣り合う環を足すと 1 本の環と同じ)。</summary>
[Collection("Bethe global settings")]
public class StemAdfNormalizationTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.010;

    /// <summary>BetheBench と同じ形の入射方向 (収束角の 1.05 倍の正方格子)</summary>
    private static Vector3DBase[] Directions(int div)
    {
        var sin = Math.Sin(Conv * 1.05);
        var dirs = new Vector3DBase[div * div];
        for (int h = 0; h < div; h++)
            for (int w = 0; w < div; w++)
            {
                double x = (w - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin, y = -(h - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin;
                dirs[h * div + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
            }
        return dirs;
    }

    /// <summary>Si [001]、200 kV、4×4 画素の STEM (スライス 2 nm、デフォーカス 0)</summary>
    // private static StemSimulationResult Run(int div, double inner, double outer, double[] thicknesses, int n = 50, StemIonizationRequest[] edx = null) // 261218Cl 変更前
    // private static StemSimulationResult Run(int div, double inner, double outer, double[] thicknesses, int n = 50, StemIonizationRequest[] edx = null, double sourceSize = 0, double defocus = 0) // 261218Cl 変更: 光源の大きさ (nm) とデフォーカス (nm) // 261218Cl 変更前 (2)
    // private static StemSimulationResult Run(int div, double inner, double outer, double[] thicknesses, int n = 50, StemIonizationRequest[] edx = null, double sourceSize = 0, double defocus = 0, double[] defocuses = null) // 261222Cl 変更前
    private static StemSimulationResult Run(int div, double inner, double outer, double[] thicknesses, int n = 50, StemIonizationRequest[] edx = null, double sourceSize = 0, double defocus = 0, double[] defocuses = null, bool? lattice = null) // 261222Cl 変更: lattice = BetheMethod.StemLatticeGridForTest (null = 自動、晶帯軸では逆格子にそろえた格子とレンズの重み) // 261218Cl 変更: 光源の大きさ (nm)・デフォーカス (nm)・デフォーカスの系列 (与えれば defocus より優先)
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(StemDepthPhaseTests.SiCifText).ToCrystal();
        var rot = new Matrix3D();
        crystal.RotationMatrix = rot;
        // var bethe = new BetheMethod(crystal); // 261222Cl 変更前
        var bethe = new BetheMethod(crystal) { StemLatticeGridForTest = lattice }; // 261222Cl 変更
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (s, e) => { error = e.Error; done.Set(); };
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null); // 完了通知をスレッドプールへ
        // try { bethe.RunSTEM(n, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.1, 0, rot, thicknesses, [0.0], Directions(div), Conv, inner, outer, ionizations: edx); } // 261218Cl 変更前
        // try { bethe.RunSTEM(n, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.1, sourceSize, rot, thicknesses, [defocus], Directions(div), Conv, inner, outer, ionizations: edx); } // 261218Cl 変更前 (2)
        try { bethe.RunSTEM(n, KV, 5e5, 3, 2.0, new System.Drawing.Size(4, 4), 0.1, sourceSize, rot, thicknesses, defocuses ?? [defocus], Directions(div), Conv, inner, outer, ionizations: edx); } // 261218Cl 変更
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM が終わらない");
        Assert.True(error is null, error?.ToString());
        return bethe.ResultStem;
    }

    private static double[] Plane(StemImageStack s, int t) => s.Planes[t][0];

    /// <summary>max|a−b| / max(|a|, |b|)</summary>
    private static double MaxRelDiff(double[] a, double[] b)
    {
        double diff = 0, scale = 0;
        for (int i = 0; i < a.Length; i++)
        {
            diff = Math.Max(diff, Math.Abs(a[i] - b[i]));
            scale = Math.Max(scale, Math.Max(Math.Abs(a[i]), Math.Abs(b[i])));
        }
        return scale > 0 ? diff / scale : diff;
    }

    /// <summary>全面の検出器 (0〜1 rad) と厚さ 0 では、入射電子はすべて検出されるので弾性の像はどの画素でも 1、TDS は 0。
    /// div が違っても 1 (旧の除数では N₀/(div/2)² になり、div とともに動いた)</summary>
    [Theory]
    [InlineData(6)]
    [InlineData(9)]
    public void FullDetector_AtZeroThickness_IsOnePerIncidentElectron(int div)
    {
        var r = Run(div, 0, 1.0, [0.0]);
        Assert.True(r.IncidentDirectionCount > 0);
        double maxDevEla = Plane(r.ImageEla, 0).Max(v => Math.Abs(v - 1)), maxTds = Plane(r.ImageTDS, 0).Max(Math.Abs);
        output.WriteLine($"div {div}: N₀ = {r.IncidentDirectionCount}, 旧の除数 (div/2)² = {div * div / 4.0} (旧の値 = {r.IncidentDirectionCount / (div * div / 4.0):f4}), max|ela−1| = {maxDevEla:e2}, max|tds| = {maxTds:e2}");
        Assert.True(maxDevEla < 1e-9, $"全面の検出器・厚さ 0 の弾性 {maxDevEla:e2} が 1 からずれる");
        Assert.True(maxTds < 1e-12, $"厚さ 0 の TDS {maxTds:e2} が 0 でない");
    }

    /// <summary>261218Cl 追加: VacuumFraction (真空で検出器に入る入射電子の割合) は、厚さ 0 の弾性の像 (どの画素も同じ値) と同じ離散化の数。
    /// 円盤の中の検出器 (0〜4 mrad、収束 10 mrad) では 0 と 1 の間、全面では 1、円盤の外の環では 0 (収差・焦点ぶれ・光源のぼかし・デフォーカスがあっても q=0 の項だけなので同じ)。
    /// 261222Cl 追記: 正方の格子 (lattice = false) では方向の数の比。晶帯軸の既定 (逆格子にそろえた格子とレンズの重み) では q=0 の組の重みの比で、数の比とは違う</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(null)]
    public void VacuumFraction_EqualsElasticImageAtZeroThickness(bool? lattice)
    {
        foreach (var (inner, outer, source, defocus) in new[] { (0.0, 0.004, 0.0, 0.0), (0.004, 0.008, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.040, 0.150, 0.0, 0.0), (0.0, 0.004, 0.2, -30.0) }) // 261218Cl (codex2 a3 §A): 光源のぼかしとデフォーカスも
        {
            // var r = Run(9, inner, outer, [0.0], sourceSize: source, defocus: defocus); // 261222Cl 変更前
            var r = Run(9, inner, outer, [0.0], sourceSize: source, defocus: defocus, lattice: lattice); // 261222Cl 変更
            Assert.Contains(lattice == false ? "square grid" : "aperture overlap weighted", r.Run.Basis); // 261222Cl 追加: 既定は晶帯軸でそろえた格子
            Assert.Equal(2, r.ClampStats.Length); // 厚さ 1 × 焦点 1 × 弾性・TDS
            Assert.True(r.ClampStats.All(c => c.NegativeFraction == 0 && c.MeanIncrement == 0), "厚さ 0 で負の画素がある");
            // Assert.Equal(r.VacuumFraction, (double)r.VacuumDirectionCount / r.IncidentDirectionCount, 15); // 261222Cl 変更前
            if (lattice == false) Assert.Equal(r.VacuumFraction, (double)r.VacuumDirectionCount / r.IncidentDirectionCount, 15); // 261222Cl 変更: 数の比は正方の格子だけ
            var ela = Plane(r.ImageEla, 0);
            double dev = ela.Max(v => Math.Abs(v - r.VacuumFraction));
            output.WriteLine($"[{inner * 1000}, {outer * 1000}) mrad: VacuumFraction {r.VacuumFraction:f6} (N₀ {r.IncidentDirectionCount}), max|ela − vac| = {dev:e2}");
            Assert.True(dev < 1e-9, $"[{inner}, {outer}): 厚さ 0 の弾性 と VacuumFraction {r.VacuumFraction} の差 {dev:e2}");
            if (outer <= Conv) Assert.True(r.VacuumFraction > 0 && r.VacuumFraction < 1, $"円盤の中の検出器の VacuumFraction {r.VacuumFraction}");
            if (outer >= 1.0) Assert.Equal(1.0, r.VacuumFraction, 12);
            if (inner > Conv * 1.05) Assert.Equal(0.0, r.VacuumFraction);
        }
    }

    /// <summary>環状の検出器 (40〜150 mrad) で厚さ 0 なら、弾性 (直進のビームは絞りの中) も TDS も 0。厚さ 20 nm では TDS が出る (陽性対照)</summary>
    [Fact]
    public void AnnularDetector_AtZeroThickness_IsZero()
    {
        var r = Run(6, 0.040, 0.150, [0.0, 20.0]);
        double ela0 = Plane(r.ImageEla, 0).Max(Math.Abs), tds0 = Plane(r.ImageTDS, 0).Max(Math.Abs), tds20 = Plane(r.ImageTDS, 1).Average();
        output.WriteLine($"厚さ 0: max|ela| = {ela0:e2}, max|tds| = {tds0:e2}; 厚さ 20 nm: mean tds = {tds20:e4}");
        Assert.True(ela0 < 1e-12 && tds0 < 1e-12, $"厚さ 0 で信号がある (ela {ela0:e2}, tds {tds0:e2})");
        Assert.True(tds20 > 1e-4, $"厚さ 20 nm の TDS {tds20:e2} が出ない (陽性対照)");
    }

    /// <summary>15〜30 mrad と 30〜80 mrad の像の和は 15〜80 mrad の像と同じ (環の境界で重複も欠けも無い)。N100 のビームは 30 mrad の両側にある。
    /// 弾性はビームの和なので丸め誤差まで、TDS は検出器の角度の積分なので積分の精度まで</summary>
    [Fact]
    public void Rings_AddUp_WithoutOverlapOrGap()
    {
        double[] t = [20.0];
        var a = Run(6, 0.015, 0.030, t, 100);
        var b = Run(6, 0.030, 0.080, t, 100);
        var c = Run(6, 0.015, 0.080, t, 100);
        double[] Sum(double[] x, double[] y) => [.. x.Zip(y, (p, q) => p + q)];
        double relEla = MaxRelDiff(Sum(Plane(a.ImageEla, 0), Plane(b.ImageEla, 0)), Plane(c.ImageEla, 0));
        double relTds = MaxRelDiff(Sum(Plane(a.ImageTDS, 0), Plane(b.ImageTDS, 0)), Plane(c.ImageTDS, 0));
        output.WriteLine($"ela: 15-30 {Plane(a.ImageEla, 0).Average():e4} + 30-80 {Plane(b.ImageEla, 0).Average():e4} vs 15-80 {Plane(c.ImageEla, 0).Average():e4}, rel {relEla:e2}");
        output.WriteLine($"tds: 15-30 {Plane(a.ImageTDS, 0).Average():e4} + 30-80 {Plane(b.ImageTDS, 0).Average():e4} vs 15-80 {Plane(c.ImageTDS, 0).Average():e4}, rel {relTds:e2}");
        Assert.True(Plane(a.ImageEla, 0).Average() > 0 && Plane(b.ImageEla, 0).Average() > 0, "どちらかの環に弾性のビームが無い (和の試験が自明になる)");
        Assert.True(relEla < 1e-10, $"弾性の環の和 {relEla:e2}");
        Assert.True(relTds < 1e-6, $"TDS の環の和 {relTds:e2}");
    }

    /// <summary>環の端の規約 [inner, outer) を、強度のある境界で確かめる (codex2 A 第 4 回の案)。div 9・正入射・厚さ 0 では、
    /// 中心の入射方向の直進波だけが |k|² = 0 ちょうどにある (隣の方向は約 2.6 mrad 離れている)。
    /// 検出器 [0, 0) は空 (外角を含まない) → 弾性 0。[0, 0.1 mrad) は中心の波だけを含む (内角を含む) → 弾性 = 1/N₀。
    /// 旧の閉区間 [0, 0] では前者にも中心の波が入り 1/N₀ になる。
    /// 261222Cl 追記: 晶帯軸の既定 (逆格子にそろえた格子とレンズの重み) では像を q=0 の組の重みの和で割るので、中心の波 (セルが円の中で重み 1) は 1/N₀ ではなく
    /// VacuumFraction で、検出器の縁も面積で数えるので円の面積の比になる。検出器に入る方向は中心の 1 つだけ</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(null)]
    public void RingEdges_AreHalfOpen_AtAnIntenseBoundary(bool? lattice)
    {
        // var empty = Run(9, 0, 0, [0.0]); // 261220Cl 変更前
        // var empty = Run(9, 0, 1e-200, [0.0]); // 261220Cl 変更: 幅 0 の検出器は入口で断るようにした。1e-200 は二乗すると 0 になるので、判定は [0, 0) と同じ // 261222Cl 変更前
        // var center = Run(9, 0, 1e-4, [0.0]); // 261222Cl 変更前
        // double emptyMax = Plane(empty.ImageEla, 0).Max(Math.Abs), expected = 1.0 / center.IncidentDirectionCount; // 261222Cl 変更前
        var empty = Run(9, 0, 1e-200, [0.0], lattice: lattice); // 261222Cl 変更
        var center = Run(9, 0, 1e-4, [0.0], lattice: lattice);
        Assert.Equal(1, center.VacuumDirectionCount);
        double emptyMax = Plane(empty.ImageEla, 0).Max(Math.Abs), expected = lattice == false ? 1.0 / center.IncidentDirectionCount : center.VacuumFraction;
        if (lattice != false)
        {
            // そろえた格子は検出器の縁も面積で数えるので、割合は円の面積の比 (sin 外角 / sin 収束角)² そのもの (刻みによらない)。
            // 強度のある境界 (0.1 mrad) で分けた 2 つの環を足すと絞り全体の 1 になる (重複も欠けも無い)
            double area = Math.Pow(Math.Sin(1e-4) / Math.Sin(Conv), 2);
            var rest = Run(9, 1e-4, Conv, [0.0], lattice: lattice);
            output.WriteLine($"[0, 0.1 mrad): {center.VacuumFraction:e6} (面積の比 {area:e6}), [0.1, {Conv * 1000}): {rest.VacuumFraction:f12}");
            Assert.Equal(1.0, center.VacuumFraction / area, 9);
            Assert.Equal(1.0, center.VacuumFraction + rest.VacuumFraction, 12);
            Assert.True(Plane(rest.ImageEla, 0).Max(v => Math.Abs(v - rest.VacuumFraction)) < 1e-9, "残りの環の弾性が VacuumFraction と違う");
        }
        double centerDev = Plane(center.ImageEla, 0).Max(v => Math.Abs(v - expected)) / expected;
        output.WriteLine($"[0, 0): max|ela| = {emptyMax:e2}; [0, 0.1 mrad): 1/N₀ = {expected:e4} (N₀ {center.IncidentDirectionCount}), 相対のずれ {centerDev:e2}");
        Assert.True(emptyMax < 1e-15, $"[0, 0) の検出器に直進波が入った ({emptyMax:e2}) — 外角が閉じている");
        Assert.True(centerDev < 1e-9, $"[0, 0.1 mrad) の弾性が 1/N₀ でない (相対 {centerDev:e2}) — 内角が開いているか、中心の波が数えられていない");
    }

    /// <summary>ADF の除数は EDX の像の除数 (q=0 のエントリ数) と同じ数で、EDX を同時に取っても ADF の像は変わらない</summary>
    //[Fact] // 261209Cl 変更前: CI (native 無し) で STEM-EDX が NotSupportedException になった
    [NativeStemFact] // 261209Cl 変更
    public void Normalization_EqualsEdxNormalization_AndEdxLeavesAdfUnchanged()
    {
        double[] t = [10.0];
        // EDX は非 Hermitian の残差が許容値 (上限 0.01) を超えると走行を止めるので、方向は 32 分割 (残差 ≈ 0.009)
        var off = Run(32, 0.040, 0.150, t);
        var on = Run(32, 0.040, 0.150, t, edx: [new StemIonizationRequest(new IonizationChannelSpec(14, IonizationShell.K))]);
        int q0 = Array.IndexOf(on.QIndices, (0, 0, 0));
        Assert.True(q0 >= 0);
        output.WriteLine($"N₀: EDX off {off.IncidentDirectionCount}, EDX on {on.IncidentDirectionCount}, EDX の q=0 のエントリ数 {on.QEntryCounts[q0]}");
        Assert.Equal(on.QEntryCounts[q0], on.IncidentDirectionCount);
        Assert.Equal(off.IncidentDirectionCount, on.IncidentDirectionCount);
        foreach (var (x, y, name) in new[] { (off.ImageEla, on.ImageEla, "ela"), (off.ImageTDS, on.ImageTDS, "tds"), (off.ImageBoth, on.ImageBoth, "both") })
        {
            var rel = MaxRelDiff(Plane(x, 0), Plane(y, 0));
            output.WriteLine($"{name}: EDX on/off の差 {rel:e2}");
            Assert.True(rel <= 1e-12, $"{name}: EDX を同時に取ると ADF の像が動く ({rel:e2})");
        }
    }

    /// <summary>native の補助 (EigenEnabled) を切っても入れても、同じ N₀ で割った同じ像になる (N₀ は native の経路でしか作らない qEntryK でなく list から数える)</summary>
    //[Fact] // 261209Cl 変更前: CI (native 無し) で EigenEnabled = true の側が DllNotFoundException になった
    [NativeStemFact] // 261209Cl 変更
    public void ManagedAndNative_ShareTheNormalization()
    {
        bool saved = BetheMethod.EigenEnabled;
        try
        {
            BetheMethod.EigenEnabled = false;
            var managed = Run(6, 0.040, 0.150, [20.0]);
            BetheMethod.EigenEnabled = true;
            var native = Run(6, 0.040, 0.150, [20.0]);
            output.WriteLine($"NativeWrapper.Enabled = {NativeWrapper.Enabled}; N₀ managed {managed.IncidentDirectionCount}, native {native.IncidentDirectionCount}");
            Assert.Equal(managed.IncidentDirectionCount, native.IncidentDirectionCount);
            foreach (var (x, y, name) in new[] { (managed.ImageEla, native.ImageEla, "ela"), (managed.ImageTDS, native.ImageTDS, "tds") })
            {
                var rel = MaxRelDiff(Plane(x, 0), Plane(y, 0));
                output.WriteLine($"{name}: managed/native の差 {rel:e2}");
                Assert.True(rel < 1e-8, $"{name}: managed と native の像が違う ({rel:e2})");
            }
        }
        finally { BetheMethod.EigenEnabled = saved; }
    }

    /// <summary>方向の分割を変えても (div 6 と 12) 像の平均は離散化の誤差の範囲で合う。旧の除数では N₀/(div/2)² の比だけずれた</summary>
    [Fact]
    public void ProbeDivision_DoesNotRescaleTheImage()
    {
        double[] t = [20.0];
        var coarse = Run(6, 0.040, 0.150, t);
        var fine = Run(12, 0.040, 0.150, t);
        double Mean(StemSimulationResult r) => Plane(r.ImageBoth, 0).Average();
        double ratioNew = Mean(coarse) / Mean(fine);
        double ratioOld = ratioNew * (coarse.IncidentDirectionCount / 9.0) / (fine.IncidentDirectionCount / 36.0); // 旧の像 = 新の像 × N₀/(div/2)²
        output.WriteLine($"N₀: div6 {coarse.IncidentDirectionCount}, div12 {fine.IncidentDirectionCount}; 平均の比 (div6/div12): 新 {ratioNew:f4}, 旧の除数なら {ratioOld:f4}");
        Assert.True(Math.Abs(ratioNew - 1) < Math.Abs(ratioOld - 1), $"新の比 {ratioNew:f4} が旧の比 {ratioOld:f4} より 1 から遠い");
        Assert.True(Math.Abs(ratioNew - 1) < 0.1, $"div 6 と 12 の平均の比 {ratioNew:f4}");
    }

    /// <summary>261218Cl 追加 (codex2 a3 の宿題): デフォーカスの系列を 1 回で計算した像は、各デフォーカスを 1 点ずつ計算した像と丸め誤差の範囲で同じ
    /// (弾性・TDS・両方、負値の記録、真空の割合とも)。BF (0〜4 mrad、TDS の負値が出うる) と ADF (40〜150 mrad)、光源のぼかしあり、厚さ 2 点</summary>
    [Fact]
    public void DefocusSeries_EqualsSingleDefocusRuns()
    {
        double[] t = [10.0, 20.0], df = [-8.0, 0.0, 8.0];
        foreach (var (inner, outer) in new[] { (0.0, 0.004), (0.040, 0.150) })
        {
            var series = Run(6, inner, outer, t, sourceSize: 0.1, defocuses: df);
            Assert.Equal(t.Length * df.Length * 2, series.ClampStats.Length);
            double worst = 0;
            for (int d = 0; d < df.Length; d++)
            {
                var single = Run(6, inner, outer, t, sourceSize: 0.1, defocus: df[d]);
                Assert.Equal(series.VacuumDirectionCount, single.VacuumDirectionCount);
                Assert.Equal(series.IncidentDirectionCount, single.IncidentDirectionCount);
                for (int i = 0; i < t.Length; i++)
                {
                    foreach (var (name, a, b) in new[] { ("ela", series.ImageEla, single.ImageEla), ("tds", series.ImageTDS, single.ImageTDS), ("both", series.ImageBoth, single.ImageBoth) })
                    {
                        double rel = MaxRelDiff(a.Planes[i][d], b.Planes[i][0]);
                        worst = Math.Max(worst, rel);
                        Assert.True(rel < 1e-9, $"[{inner * 1000}, {outer * 1000}) mrad, t {t[i]} nm, Δf {df[d]} nm, {name}: 系列と単独の差 {rel:e2}");
                    }
                    foreach (var tds in new[] { false, true })
                    {
                        var cs = series.ClampStats.Single(c => c.ThicknessIndex == i && c.DefocusIndex == d && c.Tds == tds);
                        var c1 = single.ClampStats.Single(c => c.ThicknessIndex == i && c.DefocusIndex == 0 && c.Tds == tds);
                        double scale = Math.Max(Math.Abs(cs.MaxBeforeClamp), Math.Abs(cs.MinBeforeClamp)) + 1e-300;
                        Assert.True(Math.Abs(cs.MinBeforeClamp - c1.MinBeforeClamp) <= 1e-9 * scale && Math.Abs(cs.MaxBeforeClamp - c1.MaxBeforeClamp) <= 1e-9 * scale,
                            $"t {t[i]}, Δf {df[d]}, tds {tds}: 切り上げ前の最小・最大が系列と単独で違う ({cs.MinBeforeClamp:e3}/{c1.MinBeforeClamp:e3}, {cs.MaxBeforeClamp:e3}/{c1.MaxBeforeClamp:e3})");
                        Assert.Equal(cs.NegativeFraction, c1.NegativeFraction, 12);
                    }
                }
            }
            output.WriteLine($"[{inner * 1000}, {outer * 1000}) mrad: 系列と単独の最大の相対差 {worst:e2}");
        }
    }
}
