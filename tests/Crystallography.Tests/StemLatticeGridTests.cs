using System.Numerics;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261222Cl 新規 (改修計画 261221 §4 段階 3 の ③、codex2 a08 §7): 入射方向別の STEM が、晶帯軸の入射では投影した逆格子にそろえた方向の格子で解き、
/// K+q を補間せずに格子点そのものから読むこと。q と −q の組が同じ 2 つの方向を指すので、I(−q) = I(q)* が対称化の前から丸めの範囲で成り立つ
/// (正方の格子と 4 点の補間では、Au [001]・0.4 mrad の L 殻の EDX が残差 0.0138 で止まった。<see cref="StemEdxResidualTests"/>)。</summary>
[Collection("Bethe global settings")]
public class StemLatticeGridTests(ITestOutputHelper output)
{
    private const double KV = 200;

    private const string Au = """
        data_Au
        _cell_length_a 4.07825
        _cell_length_b 4.07825
        _cell_length_c 4.07825
        _cell_angle_alpha 90
        _cell_angle_beta 90
        _cell_angle_gamma 90
        _symmetry_space_group_name_H-M 'F m -3 m'
        loop_
        _atom_site_label
        _atom_site_type_symbol
        _atom_site_fract_x
        _atom_site_fract_y
        _atom_site_fract_z
        _atom_site_occupancy
        Au1 Au 0 0 0 1
        """;

    private const string SrTiO3 = """
        data_SrTiO3
        _cell_length_a 3.905
        _cell_length_b 3.905
        _cell_length_c 3.905
        _cell_angle_alpha 90
        _cell_angle_beta 90
        _cell_angle_gamma 90
        _symmetry_space_group_name_H-M 'P m -3 m'
        loop_
        _atom_site_label
        _atom_site_type_symbol
        _atom_site_fract_x
        _atom_site_fract_y
        _atom_site_fract_z
        _atom_site_occupancy
        Sr1 Sr 0 0 0 1
        Ti1 Ti 0.5 0.5 0.5 1
        O1 O 0.5 0.5 0 1
        """;

    /// <summary>結晶を読み、全原子に等方の B (Å²) を与え、晶帯軸 zone をビームに沿わせる (tiltDeg だけ x 軸の周りに傾けることもできる)</summary>
    private static (Crystal Crystal, Matrix3D Rotation) Load(string cif, (int, int, int) zone, double biso = 0, double tiltDeg = 0)
    {
        var crystal = ConvertCrystalData.ConvertFromCifText(cif).ToCrystal();
        if (biso > 0)
            foreach (var a in crystal.Atoms) a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, biso / 100, 0, new double[6], new double[6], crystal.CellValue);
        var rot = CrystalOrientation.FromZoneAxis(crystal, zone).Rotation;
        if (tiltDeg != 0) rot = Matrix3D.Rot(new Vector3DBase(1, 0, 0), tiltDeg * Math.PI / 180) * rot;
        crystal.RotationMatrix = rot;
        return (crystal, rot);
    }

    /// <summary>画面と同じ形の正方の方向の格子 (幅は偶数、中央の 2 点が ±刻み/2)。刻み = 2 sin(1.05 α) / (幅 − 1)</summary>
    private static (Vector3DBase[] Directions, double Pitch) Square(int width, double conv)
    {
        double pitch = 2 * Math.Sin(conv * 1.05) / (width - 1), c = (width - 1) / 2.0;
        var dirs = new Vector3DBase[width * width];
        for (int i = 0; i < dirs.Length; i++)
        {
            double x = (i % width - c) * pitch, y = (c - i / width) * pitch;
            dirs[i] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
        }
        return (dirs, pitch);
    }

    /// <summary>入射方向別の STEM を同期で走らせる。lattice = <see cref="BetheMethod.StemLatticeGridForTest"/></summary>
    private static (StemSimulationResult Result, Exception Error) Run(Crystal crystal, Matrix3D rot, bool? lattice, double conv, int width, double thickness, (double Inner, double Outer) detector,
        StemIonizationRequest[] ions = null, int image = 4, double resolution = 0.002, int beams = 24, double cs = 1e6, double defocus = -57.8)
    {
        var bethe = new BetheMethod(crystal) { StemLatticeGridForTest = lattice };
        var (dirs, _) = Square(width, conv);
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunSTEM(beams, KV, cs, 2.38, 1, new System.Drawing.Size(image, image), resolution, 0.020, rot, [thickness], [defocus],
            dirs, conv, detector.Inner, detector.Outer, thread: 2, ionizations: ions,
            options: new StemCalculationOptions { Method = StemMethod.Conventional, AngularStep = 2 * conv * 1.05 / width });
        Assert.True(done.Wait(TimeSpan.FromMinutes(5)), "STEM did not finish in 5 minutes");
        return (bethe.ResultStem, error);
    }

    /// <summary>対称化の前の I(q, t, d) について max |I(q) − I(−q)*| / max |I| (q と −q は指数で引く。−q が無ければ失敗)</summary>
    private static double RawHermitianResidual(StemSignalMap map, (int H, int K, int L)[] qIndices)
    {
        var raw = map.IqBeforeSymmetrization ?? throw new InvalidOperationException("CaptureRawIq was not set");
        var index = qIndices.Select((q, i) => (q, i)).ToDictionary(x => x.q, x => x.i);
        double scale = 0, worst = 0;
        foreach (var z in raw) scale = Math.Max(scale, z.Magnitude);
        for (int q = 0; q < qIndices.Length; q++)
        {
            var (h, k, l) = qIndices[q];
            Assert.True(index.TryGetValue((-h, -k, -l), out var m), $"−q of {qIndices[q]} is missing");
            for (int t = 0; t < raw.GetLength(1); t++)
                for (int d = 0; d < raw.GetLength(2); d++)
                    worst = Math.Max(worst, (raw[q, t, d] - Complex.Conjugate(raw[m, t, d])).Magnitude);
        }
        Assert.True(scale > 0, "the EDX signal is zero");
        return worst / scale;
    }

    /// <summary>Au [001] の小さい正方の格子 (16 × 16、収束 25 mrad、刻み 3.5 mrad) で L と M の EDX を同時に求める。旧の正方の格子と補間では L の残差で止まる条件 (<see cref="StemEdxResidualTests"/>)。
    /// そろえた格子では完走し、対称化の前の ±q の残差・q=0 の虚部・弾性の残差が丸めの範囲 (10⁻¹²) に収まり、規格化の N₀ と刻みが格子の値と一致する</summary>
    [NativeStemFact]
    public void AuZoneAxis_EdxPairsAreHermitianBeforeSymmetrization()
    {
        var (crystal, rot) = Load(Au, (0, 0, 1));
        const double conv = 0.025; const int width = 16;
        var (result, error) = Run(crystal, rot, null, conv, width, 20, (0, 0.020),
            [new(new(79, IonizationShell.LTotal), CaptureRawIq: true), new(new(79, IonizationShell.MTotal), CaptureRawIq: true)]);
        Assert.Null(error);
        Assert.NotNull(result);
        var grid = StemDirectionGrid.Create(crystal, rot, KV, conv, 2 * conv * 1.05 / width)!; // 261222Cl 変更: 刻みは指定の値 (StemCalculationOptions.AngularStep。旧は渡した正方の格子の間隔)
        output.WriteLine(grid.Summary());
        output.WriteLine(result.Run.Basis);
        Assert.Contains("projected reciprocal lattice", result.Run.Basis);
        Assert.InRange(result.IncidentDirectionCount, grid.IncidentCount, 2 * grid.IncidentCount); // レンズの重み (既定) では、円の縁をまたぐセルの方向も重み付きで入る
        Assert.Equal(grid.EffectiveStep, result.AngularStep, 15);
        Assert.True(grid.HolzAligned);
        foreach (var s in result.EdxSignals)
        {
            double raw = RawHermitianResidual(s, result.QIndices);
            output.WriteLine($"{s.Channel.ShortLabel}: Hermitian {s.HermitianResidualMax:g3}, q=0 imag {s.QZeroImagMax:g3}, raw {raw:g3}");
            Assert.True(s.HermitianResidualMax <= 1e-12, $"{s.Channel.ShortLabel}: Hermitian residual {s.HermitianResidualMax:g3}");
            Assert.True(s.QZeroImagMax <= 1e-12, $"{s.Channel.ShortLabel}: q=0 imaginary part {s.QZeroImagMax:g3}");
            Assert.True(raw <= 1e-12, $"{s.Channel.ShortLabel}: raw ±q residual {raw:g3}");
        }
        var quality = result.ReferenceQuality;
        output.WriteLine($"elastic {quality.ElasticHermitianMax:g3} / {quality.ElasticQZeroImagMax:g3}, TDS {quality.TdsHermitianMax:g3} / {quality.TdsQZeroImagMax:g3}");
        Assert.True(quality.ElasticHermitianMax <= 1e-12 && quality.ElasticQZeroImagMax <= 1e-12);
        // 261222Cl 追加: Cs 1 mm・Scherzer・25 mrad のプローブ (半径 ≈ 14 nm) に対し、刻み 3.3 mrad の周期は 0.76 nm → 折り返しの注意が出る (±q の対称は保たれていても)
        output.WriteLine(result.ProbeAliasingNote());
        Assert.True(result.ProbeAliasing);
        Assert.InRange(result.ProbeRadius, 14.67, 14.69); // |Cs α³ + (f + 20) α| = |15.625 − 0.945| = 14.68
        Assert.Contains("radius of about 14.7 nm", result.ProbeAliasingNote());
        // 261222Cl 追加 (作者の指摘 12-22): 直し方は計算の刻み (λ/(2R) = 0.085 mrad) と、実験で変えられる収束半角 (最も細いのは約 10 mrad)。Cs を下げる案は出さない
        Assert.Contains("only a calculation setting: 0.085 mrad or finer", result.ProbeAliasingNote());
        Assert.Contains("finest at about 10 mrad", result.ProbeAliasingNote());
        Assert.DoesNotContain("smaller Cs", result.ProbeAliasingNote());
    }

    /// <summary>斜めの格子 (SrTiO₃ [111] の投影は 60° の六方の格子。HOLZ の層のずれは格子の 1/3) と、TDS (B = 0.5 Å²) と Ti-K の EDX で、
    /// 弾性・TDS・EDX の ±q の残差が丸めの範囲に収まる</summary>
    [NativeStemFact]
    public void ObliqueLattice_SrTiO3_111_AllSignalsAreHermitian()
    {
        var (crystal, rot) = Load(SrTiO3, (1, 1, 1), biso: 0.5);
        const double conv = 0.025; const int width = 16;
        var grid = StemDirectionGrid.Create(crystal, rot, KV, conv, 2 * conv * 1.05 / width)!; // 261222Cl 変更: 刻みは指定の値 (StemCalculationOptions.AngularStep。旧は渡した正方の格子の間隔)
        output.WriteLine(grid.Summary());
        Assert.True(Math.Abs(grid.B1.X * grid.B2.X + grid.B1.Y * grid.B2.Y) > 0.1 * Math.Sqrt((grid.B1.X * grid.B1.X + grid.B1.Y * grid.B1.Y) * (grid.B2.X * grid.B2.X + grid.B2.Y * grid.B2.Y)),
            "the projected basis should be oblique");
        var (result, error) = Run(crystal, rot, null, conv, width, 10, (0.050, 0.150), [new(new(22, IonizationShell.K), CaptureRawIq: true)]);
        Assert.Null(error);
        Assert.NotNull(result);
        output.WriteLine(result.Run.Basis);
        Assert.Contains("projected reciprocal lattice", result.Run.Basis);
        Assert.InRange(result.IncidentDirectionCount, grid.IncidentCount, 2 * grid.IncidentCount); // レンズの重み (既定) では、円の縁をまたぐセルの方向も重み付きで入る
        var s = Assert.Single(result.EdxSignals);
        double raw = RawHermitianResidual(s, result.QIndices);
        var quality = result.ReferenceQuality;
        output.WriteLine($"Ti-K raw {raw:g3}; elastic {quality.ElasticHermitianMax:g3} / {quality.ElasticQZeroImagMax:g3}, TDS {quality.TdsHermitianMax:g3} / {quality.TdsQZeroImagMax:g3}");
        Assert.True(raw <= 1e-12 && s.QZeroImagMax <= 1e-12, $"Ti-K raw {raw:g3}, q=0 {s.QZeroImagMax:g3}");
        Assert.True(quality.ElasticHermitianMax <= 1e-12 && quality.ElasticQZeroImagMax <= 1e-12, "elastic");
        Assert.True(quality.TdsHermitianMax <= 1e-12 && quality.TdsQZeroImagMax <= 1e-12, "TDS");
        Assert.True(result.ImageTDS.Planes[0][0].Max() > 0, "the TDS image should not be empty");
    }

    /// <summary>傾いた入射 (晶帯軸から 0.5°) では格子をそろえられないので、渡された正方の格子と K+q の補間のまま (記録の文で分かる)。
    /// 試験用の切り替えで格子を強いると、実行は理由を付けて失敗する</summary>
    [NativeStemFact]
    public void TiltedIncidence_KeepsSquareGrid()
    {
        var (crystal, rot) = Load(Au, (0, 0, 1), tiltDeg: 0.5);
        var (result, error) = Run(crystal, rot, null, 0.020, 12, 5, (0, 0.020), image: 2);
        Assert.Null(error);
        Assert.NotNull(result);
        output.WriteLine(result.Run.Basis);
        Assert.Contains("square grid (K+q interpolated)", result.Run.Basis);
        var (forced, forcedError) = Run(crystal, rot, true, 0.020, 12, 5, (0, 0.020), image: 2);
        Assert.Null(forced);
        Assert.Contains("lattice-aligned direction grid cannot be used", Assert.IsType<InvalidOperationException>(forcedError).Message);
    }

    /// <summary>261222Cl 変更: 折り返しの無いプローブ (Cs 0・焦点 0) で、Au [001]・環状の検出器 30–100 mrad (収束の円盤の外なので、縁の数え方は効かない)・
    /// 収束 20 mrad・厚さ 10 nm の弾性の像を、同じ要求の刻み (幅 24) の旧 (正方の格子と補間) と新 (そろえた格子とレンズの重み) で求め、
    /// 幅 96 の旧と新の平均を参照に比べる。新は平均もコントラストも旧より参照に近い (検証の記録 段階3_③の検証_261222.md §3.3)。単位胞の 1 周期を 8 × 8 で走査する。
    /// 最初の版は Cs 1 mm・Scherzer で比べていて、方向の刻みによるプローブの折り返し (§3.2) のために旧と新が 11 % 食い違った。
    /// 円盤の中の BF (0–12 mrad) では、検出器の縁の数え方が主な誤差で、幅 48 の旧を参照にすると新も旧も 3〜5 % ずれた。
    /// 261222Cl 追記: 検出器の縁も面積で数えるようにしたら、新の誤差は旧より 1 桁近く小さくなり、幅 96 の旧の平均のずれ (−0.36 %) が参照に残るようになったので、参照を幅 144 にした
    /// (幅 16〜144 の表は study_au_grids.txt。旧の平均は刻みで ±1 % 振れ、新は 0.5 → 0.02 → −0.006 % と 0 へ向かう)</summary>
    [NativeStemFact]
    public void AuZoneAxis_LatticeGridIsCloserToFineReferenceThanInterpolatedGrid()
    {
        var (crystal, rot) = Load(Au, (0, 0, 1));
        const double conv = 0.020;
        double resolution = 0.407825 / 8;
        double[] Image(bool? lattice, int width)
        {
            var (r, e) = Run(crystal, rot, lattice, conv, width, 10, (0.030, 0.100), image: 8, resolution: resolution, cs: 0, defocus: 0);
            Assert.Null(e);
            output.WriteLine($"{(lattice == false ? "square" : "lattice")} width {width}: N0 {r!.IncidentDirectionCount}, step {r.AngularStep * 1e3:g4} mrad; {r.Run.Basis}");
            Assert.False(r.ProbeAliasing, r.ProbeAliasingNote());
            Assert.Contains(lattice == false ? "square grid" : "aperture overlap weighted", r.Run.Basis);
            return r.ImageEla.Planes[0][0];
        }
        // var refPlane = Image(false, 96).Zip(Image(null, 96), (x, y) => (x + y) / 2).ToArray(); // 261222Cl 変更前
        var refPlane = Image(false, 144).Zip(Image(null, 144), (x, y) => (x + y) / 2).ToArray(); // 261222Cl 変更
        double refMean = refPlane.Average(), refContrast = Math.Sqrt(refPlane.Average(x => (x - refMean) * (x - refMean)));
        (double Mean, double Contrast) Error(double[] a)
        {
            double m = a.Average();
            return (Math.Abs(m - refMean) / refMean, Math.Sqrt(a.Zip(refPlane, (x, y) => (x - m - (y - refMean)) * (x - m - (y - refMean))).Average()) / refContrast);
        }
        var (es, el) = (Error(Image(false, 24)), Error(Image(null, 24)));
        output.WriteLine($"reference mean {refMean:g6}, contrast {refContrast:g4}; square: mean {es.Mean:g3}, contrast {es.Contrast:g3}; lattice: mean {el.Mean:g3}, contrast {el.Contrast:g3}");
        // 初回 (12-22): 旧 平均 0.39 %・コントラスト 8.5 %、新 平均 0.38 %・コントラスト 2.6 %。平均はどちらも参照の差の程度なので上限だけを見る
        // 検出器の縁も面積で数えた後 (12-22): 旧 0.14 %・8.8 %、新 0.53 %・1.1 % (参照は幅 144)
        Assert.True(el.Mean <= 0.01, $"lattice mean error {el.Mean:g3}");
        Assert.True(el.Contrast < 0.25 * es.Contrast, $"lattice contrast error {el.Contrast:g3} should be less than a quarter of square {es.Contrast:g3}");
    }

    /// <summary>261222Cl 追加: プローブの半径の見積もり (幾何光学) の値。θ = α の端・不足焦点の極値 θ*・厚さの中の焦点の移動・複数のデフォーカスの最大</summary>
    [Fact]
    public void ProbeRadius_AberrationDefocusAndThickness()
    {
        Assert.Equal(15.625 - 1.445, StemSimulationResult.EstimateProbeRadius(1e6, 0.025, [-57.8], 0), 9); // 端 θ = α
        Assert.Equal(0.4, StemSimulationResult.EstimateProbeRadius(0, 0.020, [0], 20), 12); // Cs 0 では厚さだけ: t α
        double ts = Math.Sqrt(57.8 / 3e6); // 端より極値 θ* の方が大きい (α = 6 mrad)
        Assert.Equal(Math.Abs(1e6 * ts * ts * ts - 57.8 * ts), StemSimulationResult.EstimateProbeRadius(1e6, 0.006, [-57.8], 0), 12);
        Assert.Equal(15.625 + 0.0, StemSimulationResult.EstimateProbeRadius(1e6, 0.025, [-57.8, 0], 0), 9); // 焦点が複数なら最大
        Assert.Equal(15.625 - 37.8 * 0.025, StemSimulationResult.EstimateProbeRadius(1e6, 0.025, [-57.8], 20), 9); // 深さ 20 nm で焦点が f + z
        // 261222Cl 変更 (作者の指摘 12-22): 収束角の二分法 (EstimateAliasFreeConvergence) をやめ、この Cs で最も細いプローブの収束半角・デフォーカスを示すようにした。
        //  200 kV (λ 2.508 pm)・Cs 1 mm で α = (4λ/Cs)^(1/4) ≈ 10.0 mrad、Δf = −√(1.5 Cs λ) ≈ −61.3 nm (Kirkland)。Cs 0 では角の上限なし
        Assert.Equal(Math.Pow(4 * 2.508e-3 / 1e6, 0.25), StemSimulationResult.OptimumProbeConvergence(1e6, 2.508e-3), 15);
        Assert.InRange(StemSimulationResult.OptimumProbeConvergence(1e6, 2.508e-3), 0.0100, 0.0101);
        Assert.InRange(StemSimulationResult.OptimumProbeDefocus(1e6, 2.508e-3), -61.4, -61.2);
        Assert.Equal(-StemSimulationResult.OptimumProbeDefocus(1e6, 2.508e-3), StemSimulationResult.OptimumProbeDefocus(-1e6, 2.508e-3), 12); // 負の Cs では過焦点
        Assert.True(double.IsPositiveInfinity(StemSimulationResult.OptimumProbeConvergence(0, 2.508e-3)));
    }
}
