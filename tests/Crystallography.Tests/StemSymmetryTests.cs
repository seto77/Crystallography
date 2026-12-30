using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261210Cl 新規 (作者の指示「高速化の道を」12-10、codex2 第 11 回 §2): STEM のプローブの伝播で晶帯軸の対称を使う (<see cref="BetheMethod.StemUseSymmetry"/>)。
/// 代表の方向だけ固有値の問題を解き、残りは振幅を位相込みで写すので、像は対称を使わない計算と丸めの範囲で同じになる。
/// 下流が 2 通り (全スライスの振幅を作る経路 / 固有ベクトルを持ってスライスを作り直す経路) あるので両方を、HOLZ の層 (並進の l の成分) と中点の核も確かめる。
/// TDS の層のまとめ (面内の成分が同じ q を 1 回の行列積に、同じ 12-10) と、TDS の単位を晶帯軸の対称で写すこと (q の軌道) もここで確かめる</summary>
[Collection("Bethe global settings")]
public class StemSymmetryTests(ITestOutputHelper output)
{
    private const double KV = 200, Conv = 0.010;

    // /// <summary>BetheBench と同じ形の入射方向 (収束角の 1.05 倍の正方格子)</summary> // 261230Cl 変更前 (DynamicalRuns.Grid と同じ計算)
    // private static Vector3DBase[] Directions(int div)
    // {
    //     var sin = Math.Sin(Conv * 1.05);
    //     var dirs = new Vector3DBase[div * div];
    //     for (int h = 0; h < div; h++)
    //         for (int w = 0; w < div; w++)
    //         {
    //             double x = (w - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin, y = -(h - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin;
    //             dirs[h * div + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
    //         }
    //     return dirs;
    // }

    /// <summary>Si、200 kV、4×4 画素の STEM (4 スレッド)。useSymmetry で <see cref="BetheMethod.StemUseSymmetry"/> を切り替える。
    /// edx は EDX のチャネル、depthPhase は深さの位相をこの走行だけで固定 (null = 既定)、resolution は画素の幅 (nm)、mergeLayers は TDS の層のまとめ、
    /// orbits は TDS の単位を晶帯軸の対称で写すこと、allSlice は全スライスの振幅を作る経路の固定 (false = スライスを作り直す slice-major の経路、null = 自動)、
    /// defocus は焦点の列 (既定 [0])、cif は結晶 (既定 Si)、thread は並列の本数 (既定 4。261210Cl から RunSTEM が守る)</summary>
    private static StemSimulationResult Run(bool useSymmetry, int n, double[] thicknesses, double slice, int div, double inner, double outer,
        Matrix3D rot = null, bool holzBothSides = false, StemTdsKernel tdsKernel = StemTdsKernel.Local,
        StemIonizationRequest[] edx = null, bool? depthPhase = null, double resolution = 0.068, bool mergeLayers = true, bool orbits = true,
        // bool? allSlice = null, double[] defocus = null, string cif = null, int thread = 4, int? tdsPhi = null) //261210Cl thread と tdsPhi (TDS の核の φ の求積、負は周期則) を追加 // 261210Cl 変更前
        // bool? allSlice = null, double[] defocus = null, string cif = null, int thread = 4, int? tdsPhi = null, bool fold = true) //261210Cl fold (TDS の単位の中のエントリの畳み) を追加 // 261210Cl 変更前
        // bool? allSlice = null, double[] defocus = null, string cif = null, int thread = 4, int? tdsPhi = null, bool fold = true, bool skipUnused = true, bool extinct = true) //261210Cl skipUnused (使わない方向の固有値を省く) と extinct (TDS の層の対称消滅) を追加 // 261222Cl 変更前
        bool? allSlice = null, double[] defocus = null, string cif = null, int thread = 4, int? tdsPhi = null, bool fold = true, bool skipUnused = true, bool extinct = true,
        bool? lattice = false) //261222Cl lattice を追加: 晶帯軸でそろえた方向の格子 (null = 既定 = 使えれば使う)。この試験の数 (円の中 52 方向など) は正方格子のものなので、既定は false
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(cif ?? StemDepthPhaseTests.SiCifText).ToCrystal();
        rot ??= new Matrix3D();
        crystal.RotationMatrix = rot;
        // var bethe = new BetheMethod(crystal) { StemUseSymmetry = useSymmetry, StemDepthPhaseForTest = depthPhase, StemMergeTdsLayersForTest = mergeLayers, StemTdsOrbitsForTest = orbits, StemAllSliceForTest = allSlice, StemTdsPhiPointsForTest = tdsPhi }; //261210Cl tdsPhi を追加 // 261210Cl 変更前
        // var bethe = new BetheMethod(crystal) { StemUseSymmetry = useSymmetry, StemDepthPhaseForTest = depthPhase, StemMergeTdsLayersForTest = mergeLayers, StemTdsOrbitsForTest = orbits, StemAllSliceForTest = allSlice, StemTdsPhiPointsForTest = tdsPhi, StemTdsFoldForTest = fold }; //261210Cl fold を追加 // 261210Cl 変更前
        var bethe = new BetheMethod(crystal) { StemUseSymmetry = useSymmetry, StemDepthPhaseForTest = depthPhase, StemMergeTdsLayersForTest = mergeLayers, StemTdsOrbitsForTest = orbits, StemAllSliceForTest = allSlice, StemTdsPhiPointsForTest = tdsPhi, StemTdsFoldForTest = fold, StemSkipUnusedDirectionsForTest = skipUnused, StemTdsLayerExtinctionForTest = extinct }; //261210Cl skipUnused と extinct を追加
        bethe.StemLatticeGridForTest = lattice; //261222Cl 追加
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (s, e) => { error = e.Error; done.Set(); };
        var context = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(null); // 完了通知をスレッドプールへ
        try
        {
            // bethe.RunSTEM(n, KV, 5e5, 3, slice, new System.Drawing.Size(4, 4), resolution, 0, rot, thicknesses, defocus ?? [0.0], Directions(div), Conv, inner, outer, // 261230Cl 変更前
            bethe.RunSTEM(n, KV, 5e5, 3, slice, new System.Drawing.Size(4, 4), resolution, 0, rot, thicknesses, defocus ?? [0.0], DynamicalRuns.Grid(div, Math.Sin(Conv * 1.05)), Conv, inner, outer, // 261230Cl 変更: 収束角の 1.05 倍の正方格子
                thread: thread, ionizations: edx, holzBothSides: holzBothSides, tdsKernel: tdsKernel); //261210Cl 変更 (旧 thread: 4)
        }
        finally { SynchronizationContext.SetSynchronizationContext(context); }
        Assert.True(done.Wait(TimeSpan.FromMinutes(10)), "STEM が終わらない");
        Assert.True(error is null, error?.ToString());
        return bethe.ResultStem;
    }

    /// <summary>弾性・TDS・両方の像の全厚さ・全焦点で、最大の差を全体の最大値で割った値の最大</summary>
    private static double MaxRelDiff(StemSimulationResult a, StemSimulationResult b)
    {
        double worst = 0;
        foreach (var (x, y) in new[] { (a.ImageEla, b.ImageEla), (a.ImageTDS, b.ImageTDS), (a.ImageBoth, b.ImageBoth) })
            for (int t = 0; t < x.Planes.Length; t++)
                for (int d = 0; d < x.Planes[t].Length; d++)
                {
                    double diff = 0, scale = 0;
                    var (p, q) = (x.Planes[t][d], y.Planes[t][d]);
                    for (int i = 0; i < p.Length; i++)
                    {
                        diff = Math.Max(diff, Math.Abs(p[i] - q[i]));
                        scale = Math.Max(scale, Math.Max(Math.Abs(p[i]), Math.Abs(q[i])));
                    }
                    worst = Math.Max(worst, scale > 0 ? diff / scale : diff);
                }
        return worst;
    }

    /// <summary>Si [001] の 4mm で、解く方向は軌道の代表だけ (8×8 の格子の円の中 52 方向 → 8 方向、6×6 の 32 方向 → 5 方向)。記述は "symmetry … : 8 of 52 directions solved"</summary>
    private void AssertUsed(StemSimulationResult r, int inside)
    {
        output.WriteLine(r.SymmetryDetail);
        Assert.StartsWith("symmetry ", r.SymmetryDetail);
        foreach (var op in new[] { "2", "4", "4^3", "m(x)", "m(y)", "m(x=y)", "m(x=-y)" })
            Assert.Contains($" {op}", r.SymmetryDetail.Split(':')[0]);
        var m = System.Text.RegularExpressions.Regex.Match(r.SymmetryDetail, @": (\d+) of (\d+) directions solved$");
        Assert.True(m.Success, r.SymmetryDetail);
        Assert.Equal(inside, int.Parse(m.Groups[2].Value));
        Assert.True(int.Parse(m.Groups[1].Value) * 6 <= inside, "代表の方向が多すぎる (4mm なら約 1/8)");
    }

    /// <summary>全スライスの振幅を作る経路 (スライス 6 枚 × 64 方向 ≤ 円の中 52 方向 × N): 写した振幅の像は、全方向を解いた像と丸めの範囲で同じ</summary>
    [Fact]
    public void ZoneAxis_AllSlicePath_MatchesSolvingEveryDirection()
    {
        double[] t = [1.0, 3.0];
        var direct = Run(false, 60, t, 0.5, 8, 0.040, 0.150);
        var sym = Run(true, 60, t, 0.5, 8, 0.040, 0.150);
        Assert.Equal("", direct.SymmetryDetail);
        AssertUsed(sym, 52);
        var rel = MaxRelDiff(direct, sym);
        output.WriteLine($"最大の相対差 {rel:e2} (TDS の平均 {direct.ImageTDS.Planes[1][0].Average():e4})");
        Assert.True(rel <= 1e-11, $"対称で写した像がずれる ({rel:e2})");
    }

    /// <summary>固有ベクトルを持ってスライスを作り直す経路 (厚さ 10 nm・スライス 0.068 nm = 147 枚 × 64 方向 &gt; 52 × N): 固有ベクトル・搬送波の写しも同じ</summary>
    [Fact]
    public void ZoneAxis_EigenvectorPath_MatchesSolvingEveryDirection()
    {
        double[] t = [10.0];
        var direct = Run(false, 60, t, 0.068, 8, 0.040, 0.150);
        var sym = Run(true, 60, t, 0.068, 8, 0.040, 0.150);
        AssertUsed(sym, 52);
        var rel = MaxRelDiff(direct, sym);
        output.WriteLine($"最大の相対差 {rel:e2} (TDS の平均 {direct.ImageTDS.Planes[0][0].Average():e4})");
        Assert.True(rel <= 1e-11, $"対称で写した像がずれる ({rel:e2})");
    }

    /// <summary>HOLZ を両側に入れる基底 (N200 を閉じる、l = ±1 の層) と中点の核: 並進の位相の l の成分 (Si [001] の 4 回のらせん) まで正しく写す</summary>
    [Fact]
    public void ZoneAxis_HolzBothSidesAndMidpointKernel_MatchSolvingEveryDirection()
    {
        double[] t = [2.0];
        var direct = Run(false, 200, t, 0.5, 6, 0.085, 0.120, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint);
        var sym = Run(true, 200, t, 0.5, 6, 0.085, 0.120, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint);
        Assert.Contains(sym.Basis.Layers, x => x.L == 1);
        Assert.Contains(sym.Basis.Layers, x => x.L == -1);
        output.WriteLine(sym.Basis.DetailText);
        output.WriteLine(sym.SymmetryDetail);
        Assert.StartsWith("symmetry ", sym.SymmetryDetail);
        Assert.EndsWith(" of 32 directions solved", sym.SymmetryDetail);
        var rel = MaxRelDiff(direct, sym);
        output.WriteLine($"最大の相対差 {rel:e2}");
        Assert.True(rel <= 1e-11, $"対称で写した像がずれる ({rel:e2})");
    }

    /// <summary>x 軸まわりに 0.05 rad 傾けると晶帯軸の 4mm は壊れるが、x 軸に垂直な Si の (100) 鏡映 m(x) は残る (傾けの軸がその面の中にある)。
    /// 判定はそれだけを見つけ、6×6 の 32 方向のうち x ≥ 0 の半分を解く。像は全方向を解いた計算と丸めの範囲で同じ</summary>
    [Fact]
    public void TiltedAboutX_KeepsOnlyTheMirror()
    {
        var rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.05);
        double[] t = [2.0];
        var sym = Run(true, 50, t, 0.5, 6, 0.040, 0.150, rot);
        var direct = Run(false, 50, t, 0.5, 6, 0.040, 0.150, rot);
        output.WriteLine(sym.SymmetryDetail);
        Assert.Equal("symmetry m(x): 16 of 32 directions solved", sym.SymmetryDetail);
        var rel = MaxRelDiff(direct, sym);
        output.WriteLine($"最大の相対差 {rel:e2}");
        Assert.True(rel <= 1e-11, $"鏡映で写した像がずれる ({rel:e2})");
    }

    /// <summary>どの鏡映の面にも入らない軸のまわりに傾けると対称は見つからず、全方向を解く (像は対称を切ったときと同じ)</summary>
    [Fact]
    public void GeneralTilt_DoesNotUseSymmetry()
    {
        var rot = Matrix3D.Rot(Vector3DBase.Normarize(new Vector3DBase(1, 0.37, 0.2)), 0.05);
        double[] t = [2.0];
        var off = Run(true, 50, t, 0.5, 6, 0.040, 0.150, rot);
        var direct = Run(false, 50, t, 0.5, 6, 0.040, 0.150, rot);
        Assert.Equal("", off.SymmetryDetail);
        var rel = MaxRelDiff(direct, off);
        Assert.True(rel <= 1e-14, $"対称を使わないはずの計算が変わった ({rel:e2})");
    }

    /// <summary>261210Cl 追加 (codex2 第 12 回の勧め): EDX の ±q の対称化の前の複素 I(q) (CaptureRawIq) も、全方向を解いた計算と丸めの範囲で同じ。
    /// 対称化の後の像だけでは位相の符号・共役の誤りが隠れるので、対称化の前の値を全 q・全厚さで比べる。
    /// 条件は StemAdfNormalizationTests の EDX の試験と同じ (Si の K 殻、方向 32 分割 = 非 Hermitian の残差が許容値 0.01 の内、画素 0.1 nm)</summary>
    [NativeStemFact]
    public void ZoneAxis_EdxRawIq_MatchesSolvingEveryDirection()
    {
        double[] t = [10.0];
        StemIonizationRequest[] edx = [new(new IonizationChannelSpec(14, IonizationShell.K), CaptureRawIq: true)];
        var direct = Run(false, 50, t, 2.0, 32, 0.040, 0.150, edx: edx, resolution: 0.1);
        var sym = Run(true, 50, t, 2.0, 32, 0.040, 0.150, edx: edx, resolution: 0.1);
        output.WriteLine(sym.SymmetryDetail);
        Assert.StartsWith("symmetry ", sym.SymmetryDetail);
        var (a, b) = (direct.EdxSignals[0].IqBeforeSymmetrization, sym.EdxSignals[0].IqBeforeSymmetrization);
        Assert.NotNull(a);
        Assert.NotNull(b);
        double diff = 0, scale = 0;
        for (int q = 0; q < a.GetLength(0); q++)
            for (int i = 0; i < a.GetLength(1); i++)
                for (int d = 0; d < a.GetLength(2); d++)
                {
                    diff = Math.Max(diff, (a[q, i, d] - b[q, i, d]).Magnitude);
                    scale = Math.Max(scale, Math.Max(a[q, i, d].Magnitude, b[q, i, d].Magnitude));
                }
        var (imgA, imgB) = (direct.EdxSignals[0].Image.Planes[0][0], sym.EdxSignals[0].Image.Planes[0][0]);
        double imgDiff = imgA.Zip(imgB, (x, y) => Math.Abs(x - y)).Max(), imgScale = imgA.Concat(imgB).Max(Math.Abs);
        output.WriteLine($"I(q) ({a.GetLength(0)} 個の q) の最大の相対差 {diff / scale:e2}、EDX の像 {imgDiff / imgScale:e2}、ADF {MaxRelDiff(direct, sym):e2}、残差 {sym.EdxSignals[0].HermitianResidualMax:e2}");
        Assert.True(scale > 0, "I(q) が 0");
        Assert.True(diff / scale <= 1e-11, $"対称で写した EDX の I(q) がずれる ({diff / scale:e2})");
        Assert.True(imgDiff / imgScale <= 1e-11, $"対称で写した EDX の像がずれる ({imgDiff / imgScale:e2})");
        Assert.True(MaxRelDiff(direct, sym) <= 1e-11);
    }

    /// <summary>261210Cl 追加 (codex2 第 12 回の勧め): 深さの位相を切った旧式 (環境変数 RECIPRO_STEM_TDS_ZPHASE=0 と同じ、比べ用) でも、
    /// 全スライスの振幅を作る経路と固有ベクトルを持ってスライスを作り直す経路の両方で、写した像は全方向を解いた像と同じ
    /// (作り直す経路では写した方向の搬送波 kgzSlice = 各ビームの kg_z を BeamMap で並べ替えたものを使う)。旧式が本当に効いていることも確かめる</summary>
    [Fact]
    public void ZoneAxis_WithoutDepthPhase_BothPathsMatchSolvingEveryDirection()
    {
        foreach (var (t, slice, path) in new[] { (new[] { 1.0, 3.0 }, 0.5, "全スライス"), (new[] { 10.0 }, 0.068, "作り直し") })
        {
            var direct = Run(false, 60, t, slice, 8, 0.040, 0.150, depthPhase: false);
            var sym = Run(true, 60, t, slice, 8, 0.040, 0.150, depthPhase: false);
            var withPhase = Run(true, 60, t, slice, 8, 0.040, 0.150);
            AssertUsed(sym, 52);
            var rel = MaxRelDiff(direct, sym);
            var changed = MaxRelDiff(sym, withPhase);
            output.WriteLine($"{path}: 最大の相対差 {rel:e2} (深さの位相の有無の差 {changed:e2})");
            Assert.True(changed > 1e-6, $"{path}: 深さの位相を切っても像が変わらない ({changed:e2}) — 試験の口が効いていない");
            Assert.True(rel <= 1e-11, $"{path}: 対称で写した像がずれる ({rel:e2})");
        }
    }

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10): TDS の層のまとめ (面内の成分が同じ q を、スライスごとの U_eff = Σ_l w_l U_l で 1 回の行列積に)。
    /// HOLZ を両側に入れた N200 (ビームの層 l = −1/0/1 → q の層 l = −2〜2) で、まとめた像は q ごとに計算した像と丸めの範囲で同じ。
    /// 行列積の単位は q の数より少ない。深さの位相あり (中点の核) となし (局所の核) の両方。
    /// 261210Cl 追加 (codex2 第 14 回の勧め): スライスを作り直す slice-major の経路 (画面の既定の N80 の経路)、刻みの違う 2 つの厚さ、0 でない焦点も。
    /// ±q の残差 (面内の成分 F(q_xy) で測る) もまとめの有無で同じ</summary>
    // [Fact] // 261210Cl 変更前
    [NativeStemFact] //261210Cl 変更 (CI の managed で落ちた): 層のまとめと軌道の写しは native の経路にだけある (managed では TdsLayerGroups が空で、使われたことを確かめられない)
    public void TdsLayerMerge_MatchesSeparateQ()
    {
        foreach (var (depthPhase, kernel, allSlice, t, defocus) in new (bool?, StemTdsKernel, bool?, double[], double[])[]
        {
            (null, StemTdsKernel.Midpoint, null, [2.0], [0.0]),
            (false, StemTdsKernel.Local, null, [2.0], [0.0]),
            (null, StemTdsKernel.Local, false, [1.0, 2.2], [0.0, -4.0]),
            (null, StemTdsKernel.Midpoint, null, [1.0, 2.2], [0.0, -4.0]),
        })
        {
            var merged = Run(true, 200, t, 0.5, 6, 0.085, 0.120, holzBothSides: true, tdsKernel: kernel, depthPhase: depthPhase, orbits: false, allSlice: allSlice, defocus: defocus);
            var separate = Run(true, 200, t, 0.5, 6, 0.085, 0.120, holzBothSides: true, tdsKernel: kernel, depthPhase: depthPhase, mergeLayers: false, orbits: false, allSlice: allSlice, defocus: defocus);
            // var (qc, gc) = merged.TdsLayerGroups; //261210Cl 変更前 (組が 3 つになった)
            var (qc, gc, _) = merged.TdsLayerGroups;
            var rel = MaxRelDiff(merged, separate);
            var (hm, hs) = (merged.ReferenceQuality.TdsHermitianMax, separate.ReferenceQuality.TdsHermitianMax);
            var (zm, zs) = (merged.ReferenceQuality.TdsQZeroImagMax, separate.ReferenceQuality.TdsQZeroImagMax);
            var label = $"深さの位相 {depthPhase ?? true}・{kernel}・{(allSlice == false ? "slice-major" : "自動")}・厚さ {string.Join("/", t)}・焦点 {string.Join("/", defocus)}";
            output.WriteLine($"{label}: q {qc} → 行列積の単位 {gc} (まとめない時 {separate.TdsLayerGroups.GroupCount})、像の最大の相対差 {rel:e2}、" +
                $"TDS の ±q の残差 {hm:e2} (q ごと {hs:e2})、q_xy = 0 の虚部 {zm:e2} ({zs:e2})");
            Assert.Contains(merged.Basis.Layers, x => x.L == -1);
            Assert.True(gc < qc, $"{label}: まとめていない ({gc} of {qc})");
            Assert.Equal(qc, separate.TdsLayerGroups.GroupCount);
            Assert.True(rel <= 1e-11, $"{label}: まとめた像がずれる ({rel:e2})");
            Assert.True(Math.Abs(hm - hs) <= 1e-11 && Math.Abs(zm - zs) <= 1e-11, $"{label}: 面内の成分の残差がまとめの有無で違う ({hm:e2} / {hs:e2}、{zm:e2} / {zs:e2})");
        }
    }

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10): TDS の行列積の単位 (層をまとめた群、または q) を晶帯軸の対称の操作で写す (I(Tq) = c·I(q)、写す組ごとに U とエントリを照合)。
    /// 写した像は全部を計算した像と丸めの範囲で同じ。HOLZ の無い N60 (q は l = 0 だけ) では写す単位があること、HOLZ を両側に入れた N200 (中点の核) でも像が同じことを確かめる
    /// (まとめた群は全員の位相がそろう操作でだけ写す。Si [001] の y 鏡映は z に 1/4 の映進なので、l が 2 違う層で位相が逆)。
    /// 261210Cl 追加 (codex2 第 14 回): HOLZ の無い局所の核では x・y 鏡映と 180° 回転が正確 (90° 回転と対角の鏡映は方位角の求積で正確でない) なので、
    /// それらで写す (円の縁で格子の線の上に乗るエントリの採否が写しで変わる組は写さない)。slice-major の経路 (作った U をそのまま照合する) と、0 でない焦点・刻みの違う厚さも</summary>
    // [Fact] // 261210Cl 変更前
    [NativeStemFact] //261210Cl 変更 (CI の managed で落ちた): 層のまとめと軌道の写しは native の経路にだけある (managed では TdsLayerGroups が空で、使われたことを確かめられない)
    public void TdsOrbits_MatchComputingEveryUnit()
    {
        // expectSolved: N60 [001] の 9 個の q (0、±220 型 4 つ、±200、±020) は、使える操作 2・m(x)・m(y) で 4 軌道のはずだが、±020 の 2 つはエントリの採否が
        //  円の縁で割れる (格子の線の上の点で Floor の側が丸めで変わり、比率 0 の近傍が円の外で落ちる) ので写さず、計算は 5 (codex2 第 15 回で確かめた。4 に強制すると値が変わる)
        foreach (var (n, t, slice, div, inner, outer, both, kernel, allSlice, defocus, mustUse, expectSolved) in new (int, double[], double, int, double, double, bool, StemTdsKernel, bool?, double[], bool, int)[]
        {
            (60, [1.0, 3.0], 0.5, 8, 0.040, 0.150, false, StemTdsKernel.Local, null, [0.0], true, 5),
            (60, [1.0, 2.2], 0.5, 8, 0.040, 0.150, false, StemTdsKernel.Local, false, [0.0, -4.0], true, 5),
            (200, [2.0], 0.5, 6, 0.085, 0.120, true, StemTdsKernel.Midpoint, null, [0.0], false, -1),
            (200, [1.0, 2.2], 0.5, 6, 0.085, 0.120, true, StemTdsKernel.Midpoint, false, [0.0, -4.0], false, -1),
        })
        {
            // var mapped = Run(true, n, t, slice, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus); // 261210Cl 変更前
            var mapped = Run(true, n, t, slice, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus, tdsPhi: 20); //261210Cl 変更: 既定が 48 点の周期則になったので、GL20 の選別 (正確でない操作を照合で落とす) を確かめるこの試験は GL20 に固定
            // var full = Run(true, n, t, slice, div, inner, outer, holzBothSides: both, tdsKernel: kernel, orbits: false, allSlice: allSlice, defocus: defocus); // 261210Cl 変更前
            var full = Run(true, n, t, slice, div, inner, outer, holzBothSides: both, tdsKernel: kernel, orbits: false, allSlice: allSlice, defocus: defocus, tdsPhi: 20); //261210Cl 変更: 既定が 48 点の周期則になったので、GL20 の選別 (正確でない操作を照合で落とす) を確かめるこの試験は GL20 に固定
            var (qc, gc, sc) = mapped.TdsLayerGroups;
            var rel = MaxRelDiff(mapped, full);
            var (hm, hf) = (mapped.ReferenceQuality.TdsHermitianMax, full.ReferenceQuality.TdsHermitianMax);
            var label = $"N{n}{(both ? " 両側" : "")} {kernel}・{(allSlice == false ? "slice-major" : "自動")}・厚さ {string.Join("/", t)}・焦点 {string.Join("/", defocus)}";
            output.WriteLine($"{label}: q {qc} → まとめ {gc} → 計算 {sc} (写さない時 {full.TdsLayerGroups.SolvedCount})、像の最大の相対差 {rel:e2}、" +
                $"TDS の ±q の残差 {hm:e2} (写さない時 {hf:e2})、操作 {mapped.TdsOrbitDetail}");
            Assert.Equal(full.TdsLayerGroups.GroupCount, full.TdsLayerGroups.SolvedCount);
            Assert.Equal(gc, full.TdsLayerGroups.GroupCount);
            if (mustUse) Assert.True(sc < gc, $"{label}: 写していない ({sc} of {gc})");
            if (expectSolved >= 0)
            {
                Assert.Equal(expectSolved, sc);
                Assert.StartsWith("2 m(x) m(y);", mapped.TdsOrbitDetail); // 局所の核の GL20 で正確なのは 180° 回転と軸の鏡映だけ (90° 回転と対角の鏡映は選別で落ちる)
            }
            Assert.True(rel <= 1e-11, $"{label}: 写した像がずれる ({rel:e2})");
            Assert.True(Math.Abs(hm - hf) <= 1e-11, $"{label}: 面内の成分の残差が写しの有無で違う ({hm:e2} / {hf:e2})");
        }
    }

    /// <summary>261210Cl 追加 (codex2 第 15 回 (d) の 1): 中点の核で、層をまとめた群を実際に写す陽性の例。GaAs (F−43m、どの操作にも並進が無いので c = 1) を
    /// z のまわりに 45° 回すと、[001] の対角の鏡映が実験室の y 鏡映になる (中点の核の方位角の GL20 で正確なのは y 鏡映)。HOLZ を両側に入れた N200 で、
    /// まとめた群 (l が 2 違う層を含む) を写し、像と面内の残差は全部を計算したときと丸めの範囲で同じ。刻みの違う厚さ・0 でない焦点・slice-major も</summary>
    // [Fact] // 261210Cl 変更前
    [NativeStemFact] //261210Cl 変更 (CI の managed で落ちた): 層のまとめと軌道の写しは native の経路にだけある (managed では TdsLayerGroups が空で、使われたことを確かめられない)
    public void TdsOrbits_MidpointKernelMapsMergedGroups()
    {
        var rot = Matrix3D.Rot(new Vector3DBase(0, 0, 1), Math.PI / 4);
        foreach (var allSlice in new bool?[] { null, false })
        {
            double[] t = [1.0, 2.2], defocus = [0.0, -4.0];
            // var mapped = Run(true, 200, t, 0.5, 6, 0.085, 0.120, rot, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint, allSlice: allSlice, defocus: defocus, cif: CbedSymmetryTests.GaAsCif); // 261210Cl 変更前
            var mapped = Run(true, 200, t, 0.5, 6, 0.085, 0.120, rot, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint, allSlice: allSlice, defocus: defocus, cif: CbedSymmetryTests.GaAsCif, tdsPhi: 20); //261210Cl 変更: 既定が 48 点の周期則になったので、GL20 の選別 (正確でない操作を照合で落とす) を確かめるこの試験は GL20 に固定
            // var full = Run(true, 200, t, 0.5, 6, 0.085, 0.120, rot, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint, orbits: false, allSlice: allSlice, defocus: defocus, cif: CbedSymmetryTests.GaAsCif); // 261210Cl 変更前
            var full = Run(true, 200, t, 0.5, 6, 0.085, 0.120, rot, holzBothSides: true, tdsKernel: StemTdsKernel.Midpoint, orbits: false, allSlice: allSlice, defocus: defocus, cif: CbedSymmetryTests.GaAsCif, tdsPhi: 20); //261210Cl 変更: 既定が 48 点の周期則になったので、GL20 の選別 (正確でない操作を照合で落とす) を確かめるこの試験は GL20 に固定
            var (qc, gc, sc) = mapped.TdsLayerGroups;
            var rel = MaxRelDiff(mapped, full);
            var (hm, hf) = (mapped.ReferenceQuality.TdsHermitianMax, full.ReferenceQuality.TdsHermitianMax);
            var label = $"GaAs 45° N200 両側 中点・{(allSlice == false ? "slice-major" : "自動")}";
            output.WriteLine($"{label}: {mapped.SymmetryDetail}");
            output.WriteLine($"{label}: q {qc} → まとめ {gc} → 計算 {sc}、像の最大の相対差 {rel:e2}、TDS の ±q の残差 {hm:e2} (写さない時 {hf:e2})、操作 {mapped.TdsOrbitDetail}");
            Assert.Contains(mapped.Basis.Layers, x => x.L == -1);
            Assert.True(gc < qc, $"{label}: まとめていない ({gc} of {qc})");
            Assert.True(sc < gc, $"{label}: まとめた群を写していない ({sc} of {gc})");
            Assert.Equal(gc, full.TdsLayerGroups.SolvedCount);
            Assert.True(rel <= 1e-11, $"{label}: 写した像がずれる ({rel:e2})");
            Assert.True(Math.Abs(hm - hf) <= 1e-11, $"{label}: 面内の成分の残差が写しの有無で違う ({hm:e2} / {hf:e2})");
        }
    }

    /// <summary>261210Cl 追加 (codex2 第 15 回 (d) の 3): slice-major の経路で EDX を TDS のループから分けた (q ごとの別のループ) ので、
    /// 対称化の前の複素 I(q) を、全スライスの振幅を作る経路 (q-major) と全 q・全厚さで比べる (2 つの厚さ、深さの位相あり。条件は上の EDX の試験と同じ)</summary>
    [NativeStemFact]
    public void EdxRawIq_SliceMajorMatchesAllSlicePath()
    {
        double[] t = [6.0, 10.0];
        StemIonizationRequest[] edx = [new(new IonizationChannelSpec(14, IonizationShell.K), CaptureRawIq: true)];
        var allSlice = Run(true, 50, t, 2.0, 32, 0.040, 0.150, edx: edx, resolution: 0.1, allSlice: true);
        var sliceMajor = Run(true, 50, t, 2.0, 32, 0.040, 0.150, edx: edx, resolution: 0.1, allSlice: false);
        var (a, b) = (allSlice.EdxSignals[0].IqBeforeSymmetrization, sliceMajor.EdxSignals[0].IqBeforeSymmetrization);
        Assert.NotNull(a);
        Assert.NotNull(b);
        double diff = 0, scale = 0;
        for (int q = 0; q < a.GetLength(0); q++)
            for (int i = 0; i < a.GetLength(1); i++)
                for (int d = 0; d < a.GetLength(2); d++)
                {
                    diff = Math.Max(diff, (a[q, i, d] - b[q, i, d]).Magnitude);
                    scale = Math.Max(scale, Math.Max(a[q, i, d].Magnitude, b[q, i, d].Magnitude));
                }
        output.WriteLine($"I(q) ({a.GetLength(0)} 個の q・{a.GetLength(1)} 厚さ) の最大の相対差 {diff / scale:e2}、ADF {MaxRelDiff(allSlice, sliceMajor):e2}");
        Assert.True(scale > 0, "I(q) が 0");
        Assert.True(diff / scale <= 1e-11, $"slice-major の EDX の I(q) がずれる ({diff / scale:e2})");
        Assert.True(MaxRelDiff(allSlice, sliceMajor) <= 1e-11);
    }

    /// <summary>261210Cl 追加 (作者の判断 12-10「指定を守る」): RunSTEM の thread が正なら、solver が Auto でも並列をその本数までにする。
    /// 1 本と 4 本で、全スライスの経路と slice-major の両方 (層のまとめ・軌道・作り直しの対称を通る) の像が丸めの範囲で同じ</summary>
    [Fact]
    public void ExplicitThreadCount_DoesNotChangeTheImage()
    {
        double[] t = [1.0, 2.2];
        foreach (var allSlice in new bool?[] { true, false })
        {
            var one = Run(true, 60, t, 0.5, 8, 0.040, 0.150, allSlice: allSlice, thread: 1);
            var four = Run(true, 60, t, 0.5, 8, 0.040, 0.150, allSlice: allSlice);
            var rel = MaxRelDiff(one, four);
            output.WriteLine($"allSlice {allSlice}: 1 本と 4 本の最大の相対差 {rel:e2} ({one.TdsOrbitDetail})");
            Assert.True(rel <= 1e-12, $"並列の本数で像が変わる (allSlice {allSlice}、{rel:e2})");
        }
    }

    /// <summary>261210Cl 追加 (作者の判断 12-10「予算内なら速い方」): 経路の選択の記録 (<see cref="StemSimulationResult.PathDetail"/>)。試験で固定すれば "fixed by test"、
    /// 自動なら見積もりと予算を書く (小さい N60 の全スライスの透過係数は 1 MB に満たないので予算に収まり、q-major を選ぶ)。native が無ければ slice-major (managed solver)</summary>
    [Fact]
    public void PathDetail_RecordsTheChoice()
    {
        double[] t = [1.0, 2.2];
        var auto = Run(true, 60, t, 0.5, 8, 0.040, 0.150);
        var sliceMajor = Run(true, 60, t, 0.5, 8, 0.040, 0.150, allSlice: false);
        output.WriteLine($"自動: {auto.PathDetail}");
        output.WriteLine($"固定: {sliceMajor.PathDetail}");
        if (!NativeWrapper.Enabled)
        {
            Assert.Equal("slice-major: managed solver", auto.PathDetail);
            return;
        }
        Assert.Equal("slice-major: fixed by test", sliceMajor.PathDetail);
        Assert.StartsWith("all-slice (q-major): estimate ", auto.PathDetail);
        Assert.True(MaxRelDiff(auto, sliceMajor) <= 1e-11, "経路で像が変わる");
    }

    /// <summary>261222Cl 追加 (作者の決定 12-22「③ + レンズの重み」): 晶帯軸で入射方向を投影した逆格子にそろえる既定 (lattice = null) でも、方向の対称 (代表の方向だけ解いて写す) と
    /// TDS の単位の写し (q の軌道) は、全部を計算した像と丸めの範囲で同じ。レンズの重み (K のセルのうち K′ と K′+q がともに絞りに入る割合) は e1・e2 の両向きの掃引の平均なので、
    /// 正方のセルでは 4mm の操作で変わらず、HOLZ の無い局所の核で 90° 回転と対角の鏡映も U とエントリの照合に通る (片向きの掃引では 2 m(x) m(y) だけだった。12-22 の観察)</summary>
    [NativeStemFact]
    public void LatticeGrid_DirectionSymmetryAndTdsOrbitsMatchComputingEverything()
    {
        double[] t = [1.0, 2.2];
        var direct = Run(false, 60, t, 0.5, 8, 0.040, 0.150, lattice: null);
        var sym = Run(true, 60, t, 0.5, 8, 0.040, 0.150, lattice: null);
        var full = Run(true, 60, t, 0.5, 8, 0.040, 0.150, orbits: false, lattice: null);
        var (relDir, relTds) = (MaxRelDiff(sym, direct), MaxRelDiff(sym, full));
        var (qc, gc, sc) = sym.TdsLayerGroups;
        output.WriteLine($"{sym.Run.Basis}");
        output.WriteLine($"{sym.SymmetryDetail}; TDS: q {qc} → まとめ {gc} → 計算 {sc}、操作 {sym.TdsOrbitDetail}; 方向を写した差 {relDir:e2}、TDS を写した差 {relTds:e2}");
        Assert.Contains("aperture overlap weighted", sym.Run.Basis);
        Assert.StartsWith("symmetry 2 4 4^3 m(x) m(y) m(x=y) m(x=-y)", sym.SymmetryDetail);
        var m = System.Text.RegularExpressions.Regex.Match(sym.SymmetryDetail, @": (\d+) of (\d+) directions solved$");
        Assert.True(m.Success && int.Parse(m.Groups[1].Value) * 4 <= int.Parse(m.Groups[2].Value), sym.SymmetryDetail);
        Assert.True(relDir <= 1e-11, $"方向を写した像がずれる ({relDir:e2})");
        Assert.True(sc < gc, $"TDS の単位を写していない ({sc} of {gc})");
        Assert.StartsWith("2 4 4^3 m(x) m(y) m(x=y) m(x=-y);", sym.TdsOrbitDetail);
        Assert.True(relTds <= 1e-11, $"TDS の単位を写した像がずれる ({relTds:e2})");
    }

    /// <summary>261210Cl 追加 (試作、作者の判断 12-10「試作して測る」): TDS の検出器の核の φ を等しい重みの周期則 (点の数が 4 の倍数) にすると、
    /// 節点が 90° 回転と対角の鏡映で閉じるので、HOLZ の無い局所の核では晶帯軸の 4mm の操作がすべて U の照合に通り (GL20 では 180° 回転と軸の鏡映だけ)、
    /// 写した像は全部を計算した像と丸めの範囲で同じ。HOLZ を両側に入れた中点の核でも写しは正確。周期則と GL20 の像の差 (求積の誤差の目安) は記録だけ。
    /// 既定 (作者の判断 12-10「周期則 48 点を既定に」) が 48 点の周期則であることも確かめる</summary>
    [NativeStemFact]
    public void PeriodicPhi_MapsTdsUnitsWithTheWholeSquareGroup()
    {
        // expectSolved・expectOps: N60 [001] の 9 個の q は 4mm で 0・±220 型・{±200, ±020} の 3 軌道だが、±020 はエントリの採否が円の縁で割れるので 4 (GL20 は 5)。
        //  N200 の両側 (q の層 l = −2〜2 をまとめた 26 群) は、y 鏡映 (z に 1/4 の d 映進) を除く操作で 13 (GL20 は写せる操作が無く 26)。12-10 の観察
        foreach (var (n, t, div, inner, outer, both, kernel, phi, expectSolved, expectOps) in new (int, double[], int, double, double, bool, StemTdsKernel, int?, int, string)[]
        {
            (60, [1.0, 2.2], 8, 0.040, 0.150, false, StemTdsKernel.Local, -24, 4, "2 4 4^3 m(x) m(y) m(x=y) m(x=-y);"),
            (60, [1.0, 2.2], 8, 0.040, 0.150, false, StemTdsKernel.Local, null, 4, "2 4 4^3 m(x) m(y) m(x=y) m(x=-y);"), // 既定 (48 点の周期則)
            (200, [1.0, 2.2], 6, 0.085, 0.120, true, StemTdsKernel.Midpoint, -64, 13, "2 4 4^3 m(x) m(x=y) m(x=-y);"),
        })
        {
            var mapped = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, tdsPhi: phi);
            var full = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, orbits: false, tdsPhi: phi);
            var gl20 = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, tdsPhi: 20);
            var (qc, gc, sc) = mapped.TdsLayerGroups;
            var rel = MaxRelDiff(mapped, full);
            var label = $"N{n}{(both ? " 両側" : "")} {kernel}・{(phi is { } m ? $"周期則 {-m} 点" : "既定")}";
            output.WriteLine($"{label}: q {qc} → まとめ {gc} → 計算 {sc} (GL20 は {gl20.TdsLayerGroups.SolvedCount})、操作 {mapped.TdsOrbitDetail} (GL20 は {gl20.TdsOrbitDetail})、" +
                $"写しの差 {rel:e2}、GL20 との差 {MaxRelDiff(mapped, gl20):e2}");
            Assert.Equal(gc, full.TdsLayerGroups.SolvedCount);
            Assert.Equal(expectSolved, sc);
            Assert.StartsWith(expectOps, mapped.TdsOrbitDetail);
            Assert.True(rel <= 1e-11, $"{label}: 写した像がずれる ({rel:e2})");
            if (phi is null)
            {
                var p48 = MaxRelDiff(mapped, Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, tdsPhi: -48));
                Assert.True(p48 <= 1e-14, $"{label}: 既定が 48 点の周期則と違う ({p48:e2})");
            }
        }
    }

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10、codex2 第 17 回 (a)): TDS の単位を自分自身へ写す晶帯軸の対称の操作で、単位の中のエントリ (入射の方向 k) を軌道に畳む
    /// (代表の k だけを行列積に渡し、レンズ関数に軌道の位相の和を掛ける)。畳んだ像は畳まない像と丸めの範囲で同じ。片側の局所の核 (既定の 48 点の周期則と GL20)、
    /// 両側の中点の核 (まとめた群は z に 1/4 の映進を持つ操作では c が層で違うので、残りの操作だけ)、全スライスの経路と slice-major、刻みの違う厚さ・0 でない焦点で</summary>
    [NativeStemFact]
    public void TdsFold_MatchesUnfoldedUnits()
    {
        foreach (var (n, t, div, inner, outer, both, kernel, allSlice, defocus, phi) in new (int, double[], int, double, double, bool, StemTdsKernel, bool?, double[], int?)[]
        {
            (60, [1.0, 2.2], 8, 0.040, 0.150, false, StemTdsKernel.Local, null, [0.0, -4.0], null),
            (60, [1.0, 2.2], 8, 0.040, 0.150, false, StemTdsKernel.Local, false, [0.0, -4.0], null),
            (60, [1.0, 2.2], 8, 0.040, 0.150, false, StemTdsKernel.Local, null, [0.0], 20),
            (200, [1.0, 2.2], 6, 0.085, 0.120, true, StemTdsKernel.Midpoint, null, [0.0, -4.0], null),
            (200, [1.0, 2.2], 6, 0.085, 0.120, true, StemTdsKernel.Midpoint, false, [0.0], null),
        })
        {
            var folded = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus, tdsPhi: phi);
            var plain = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus, tdsPhi: phi, fold: false);
            var (fu, before, after) = folded.TdsFold;
            var rel = MaxRelDiff(folded, plain);
            var (hm, hp) = (folded.ReferenceQuality.TdsHermitianMax, plain.ReferenceQuality.TdsHermitianMax);
            var label = $"N{n}{(both ? " 両側" : "")} {kernel}・{(allSlice == false ? "slice-major" : "自動")}・φ {(phi is { } p ? p.ToString() : "既定")}・焦点 {string.Join("/", defocus)}";
            output.WriteLine($"{label}: 畳んだ単位 {fu} of {folded.TdsLayerGroups.SolvedCount}、列 {before} → {after}、像の最大の相対差 {rel:e2}、TDS の ±q の残差 {hm:e2} (畳まない時 {hp:e2})、操作 {folded.TdsOrbitDetail}");
            Assert.Equal((0, 0L, 0L), plain.TdsFold);
            Assert.Equal(plain.TdsLayerGroups, folded.TdsLayerGroups);
            Assert.True(fu > 0 && after < before, $"{label}: 畳んでいない ({fu}、{before} → {after})");
            Assert.True(rel <= 1e-11, $"{label}: 畳んだ像がずれる ({rel:e2})");
            Assert.True(Math.Abs(hm - hp) <= 1e-11, $"{label}: 面内の成分の残差が畳みの有無で違う ({hm:e2} / {hp:e2})");
        }
    }

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10、丸めの範囲で同じ手 ②): 像に使わない入射の方向 (絞りの外の縁で、どの K+q の 4 近傍にもならない方向) の
    /// 固有値の問題を解かない。省いた像は円の中を全部解いた像と丸めの範囲で同じ (弾性・TDS・両方、全厚さ・全焦点)。対称の有無、全スライスの経路と slice-major、
    /// 晶帯軸から傾けた鏡映だけの場合、両側の中点の核で。方向の格子は細かめ (縁の帯が 1 画素より広いと、使わない方向が出る)。
    /// HOLZ の層の q は面内の成分がずれた位置にあるので、K+q がどの縁の方向の近くにも来て省ける方向が無い (N200 の両側は 0、像が変わらないことだけを見る)</summary>
    [Fact]
    public void SkipUnusedDirections_MatchesSolvingAll()
    {
        var tilt = Matrix3D.Rot(new Vector3DBase(1, 0, 0), 0.05);
        foreach (var (sym, n, div, both, kernel, allSlice, rot) in new (bool, int, int, bool, StemTdsKernel, bool?, Matrix3D)[]
        {
            (false, 60, 32, false, StemTdsKernel.Local, null, null),
            (true, 60, 32, false, StemTdsKernel.Local, null, null),
            (true, 60, 32, false, StemTdsKernel.Local, false, null),
            (true, 60, 32, false, StemTdsKernel.Local, null, tilt),
            (true, 200, 32, true, StemTdsKernel.Midpoint, null, null),
        })
        {
            double[] t = [1.0, 2.2], defocus = [0.0, -4.0];
            var skip = Run(sym, n, t, 0.5, div, 0.040, 0.150, rot, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus);
            var all = Run(sym, n, t, 0.5, div, 0.040, 0.150, rot, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus, skipUnused: false);
            var rel = MaxRelDiff(skip, all);
            var label = $"N{n}{(both ? " 両側" : "")} div{div} {(sym ? "対称" : "対称なし")}{(rot != null ? "・傾け" : "")}・{(allSlice == false ? "slice-major" : "自動")}";
            output.WriteLine($"{label}: 省いた方向 {skip.SkippedDirections} ({skip.SymmetryDetail})、像の最大の相対差 {rel:e2}、N₀ {skip.IncidentDirectionCount}/{all.IncidentDirectionCount}");
            Assert.Equal(0, all.SkippedDirections);
            if (!both) Assert.True(skip.SkippedDirections > 0, $"{label}: 省いていない");
            Assert.Equal(all.IncidentDirectionCount, skip.IncidentDirectionCount);
            Assert.Equal(all.SymmetryDetail, skip.SymmetryDetail);
            Assert.True(rel <= 1e-12, $"{label}: 省いた像がずれる ({rel:e2})");
        }
    }

    /// <summary>261210Cl 追加 (作者の指示「高速化の道を」12-10、丸めの範囲で同じ手 ①、codex2 第 17 回 (a) の 2): TDS の単位の層 q_l のうち、q_l を自分自身へ写し c_l ≠ 1 の
    /// 操作 (Si [001] の 4_1 らせん・d 映進は w_z = 1/4) でエントリの全部が移り U_l も照合に通る層は、エントリの和が 0 なので単位の和から外す。外した像は外さない像と
    /// 丸めの範囲で同じ。HOLZ を両側に入れた中点の核 (q_xy = 0 の l = ±2 などが消える)、全スライスの経路と slice-major、刻みの違う厚さ・0 でない焦点、
    /// 片側の局所の核 (ZOLZ だけの N60。面内の並進で c ≠ 1 の q が消えうる) で。畳み・軌道は両方で既定どおり使う</summary>
    [NativeStemFact]
    public void TdsLayerExtinction_MatchesKeepingEveryLayer()
    {
        foreach (var (n, div, inner, outer, both, kernel, allSlice, mustExtinct) in new (int, int, double, double, bool, StemTdsKernel, bool?, bool)[]
        {
            (200, 32, 0.085, 0.120, true, StemTdsKernel.Midpoint, null, true),
            (200, 32, 0.085, 0.120, true, StemTdsKernel.Midpoint, false, true),
            (60, 32, 0.040, 0.150, false, StemTdsKernel.Local, null, false),
        })
        {
            double[] t = [1.0, 2.2], defocus = [0.0, -4.0];
            var ext = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus);
            var keep = Run(true, n, t, 0.5, div, inner, outer, holzBothSides: both, tdsKernel: kernel, allSlice: allSlice, defocus: defocus, extinct: false);
            var rel = MaxRelDiff(ext, keep);
            var (hm, hk) = (ext.ReferenceQuality.TdsHermitianMax, keep.ReferenceQuality.TdsHermitianMax);
            var label = $"N{n}{(both ? " 両側" : "")} {kernel}・{(allSlice == false ? "slice-major" : "自動")}";
            output.WriteLine($"{label}: 外した層 {ext.TdsExtinct.Layers} (計算しない単位 {ext.TdsExtinct.Units})、計算した単位 {ext.TdsLayerGroups.SolvedCount} (外さない時 {keep.TdsLayerGroups.SolvedCount})、" +
                $"畳みの列 {ext.TdsFold.Before} → {ext.TdsFold.After} (外さない時 {keep.TdsFold.Before} → {keep.TdsFold.After})、像の最大の相対差 {rel:e2}、TDS の ±q の残差 {hm:e2} (外さない時 {hk:e2})、操作 {ext.TdsOrbitDetail}");
            Assert.Equal((0, 0), keep.TdsExtinct);
            if (mustExtinct) Assert.True(ext.TdsExtinct.Layers > 0, $"{label}: 層を外していない");
            Assert.True(rel <= 1e-11, $"{label}: 層を外した像がずれる ({rel:e2})");
            Assert.True(Math.Abs(hm - hk) <= 1e-11, $"{label}: 面内の成分の残差が外す前後で違う ({hm:e2} / {hk:e2})");
        }
    }
}
