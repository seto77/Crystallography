using System.Numerics;
using System.Reflection;
using System.Text;
using Xunit;
using Xunit.Abstractions;

namespace Crystallography.Tests;

/// <summary>261231Cl 追加: 全コードの点検 (2026-12-30〜31) で見つかった不具合のうち、計算・記号・CIF・画像の修正の試験</summary>
public class BugFixes261231Tests(ITestOutputHelper output)
{
    const string Atoms = "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nSi 0.11 0.23 0.37\n";

    static string Cell(string hm, double a, double b, double c, string alpha, string beta, string gamma)
        => $"data_test\n_symmetry_space_group_name_H-M '{hm}'\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n_cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n";

    #region CIF
    /// <summary>空白なしの短い H-M 記号 (番号・Hall 記号・対称操作なし) が、その記号の群になる</summary>
    [Theory]
    [InlineData("P422", 89)] [InlineData("P4212", 90)] [InlineData("P4222", 93)] [InlineData("P42", 77)] [InlineData("P42212", 94)]
    [InlineData("P622", 177)] [InlineData("P6222", 180)] [InlineData("P62", 171)] [InlineData("P63", 173)] [InlineData("P6322", 182)]
    [InlineData("P31", 144)] [InlineData("P32", 145)] [InlineData("P312", 149)] [InlineData("P321", 150)] [InlineData("P3121", 152)] [InlineData("P31m", 157)]
    public void CompactHermannMauguinSymbols(string hm, int number)
    {
        bool hexagonal = number >= 143;
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cell(hm, 5, 5, 7, "90", "90", hexagonal ? "120" : "90") + Atoms);
        Assert.NotNull(crystal);
        Assert.Equal(number, crystal.Symmetry.SpaceGroupNumber);
    }

    /// <summary>正方晶〜立方晶の群の短い記号が、空白なし ("P4122") でも、格子の記号の後だけの空白 ("P 4122") でも、その群になる</summary>
    [Fact]
    public void AllCompactSymbolsFromTetragonalToCubic()
    {
        var bad = new List<string>();
        for (int n = 75; n <= 230; n++)
        {
            var hm = SymmetryStatic.Symmetries.First(s => s.SpaceGroupNumber == n).SpaceGroupHMStr.Replace("sub", "").Replace("Hex", "").Replace("(1)", "");
            foreach (var text in new[] { hm, hm[..1] + " " + hm[1..] })
            {
                var found = ConvertCrystalData.ConvertToCrystalFromCifText(Cell(text, 5, 5, n >= 195 ? 5 : 7, "90", "90", n is >= 143 and < 195 ? "120" : "90") + Atoms)?.Symmetry.SpaceGroupNumber;
                if (found != n) bad.Add($"{n} '{text}' -> {found}");
            }
        }
        Assert.True(bad.Count == 0, string.Join("\n", bad));
    }

    /// <summary>単斜晶の短い記号の軸の設定は、90° の書き方 (桁数・不確かさ) によらない</summary>
    [Theory]
    [InlineData("90")] [InlineData("90.")] [InlineData("90.0000")] [InlineData("90.000000")] [InlineData("90.0(1)")] [InlineData("90.00000(0)")]
    public void RightAnglesAreReadAsNumbers(string right)
    {
        var expected = ConvertCrystalData.ConvertToCrystalFromCifText(Cell("P 21/n", 5, 6, 7, "90", "95.3", "90") + Atoms);
        var actual = ConvertCrystalData.ConvertToCrystalFromCifText(Cell("P 21/n", 5, 6, 7, right, "95.3", right) + Atoms);
        Assert.Equal("b", expected.Symmetry.MainAxis);
        Assert.Equal(expected.SymmetrySeriesNumber, actual.SymmetrySeriesNumber);
    }

    /// <summary>末尾の ":S1"・":S2" も原点の選択として外す</summary>
    [Theory]
    [InlineData("F d -3 m :S1", "F d -3 m :1")]
    [InlineData("F d -3 m :S2", "F d -3 m :2")]
    [InlineData("F d -3 m S2", "F d -3 m :2")]
    public void OriginSuffixes(string hm, string same)
    {
        var expected = ConvertCrystalData.ConvertToCrystalFromCifText(Cell(same, 5, 5, 5, "90", "90", "90") + Atoms);
        var actual = ConvertCrystalData.ConvertToCrystalFromCifText(Cell(hm, 5, 5, 5, "90", "90", "90") + Atoms);
        Assert.Equal(227, expected.Symmetry.SpaceGroupNumber);
        Assert.Equal(expected.SymmetrySeriesNumber, actual.SymmetrySeriesNumber);
    }

    /// <summary>530 設定のどれを書き出しても、一般位置の数だけ対称操作があり、読み直すと同じ設定になる。雑誌の情報も戻る</summary>
    [Fact]
    public void ExportedCifHasAllOperationsAndTheJournal()
    {
        var bad = new List<string>();
        for (int series = 1; series < SymmetryStatic.TotalSpaceGroupNumber; series++)
        {
            var sym = SymmetryStatic.Symmetries[series];
            double deg = Math.PI / 180;
            var (a, b, c, al, be, ga) = sym.CrystalSystemNumber switch
            {
                1 => (0.5, 0.6, 0.7, 80.0, 85.0, 95.0),
                2 => (0.5, 0.6, 0.7, sym.MainAxis == "a" ? 95.0 : 90, sym.MainAxis == "b" ? 95.0 : 90, sym.MainAxis == "c" ? 95.0 : 90),
                3 => (0.5, 0.6, 0.7, 90, 90, 90),
                4 => (0.5, 0.5, 0.7, 90, 90, 90),
                7 => (0.5, 0.5, 0.5, 90, 90, 90),
                _ when sym.SpaceGroupHMsubStr == "R" => (0.5, 0.5, 0.5, 80, 80, 80),
                _ => (0.5, 0.5, 0.7, 90, 90, 120),
            };
            var crystal = new Crystal((a, b, c, al * deg, be * deg, ga * deg), series, "test", System.Drawing.Color.Blue) { Journal = "Acta Cryst. (2026), 1, 1-2" };
            var cif = ConvertCrystalData.ConvertToCIF(crystal);
            var lines = cif.Split('\n').Select(l => l.Trim()).ToArray();
            int start = Array.IndexOf(lines, "_symmetry_equiv_pos_as_xyz"), n = lines.Skip(start + 1).TakeWhile(l => l.StartsWith('\'')).Distinct().Count();
            int expected = SymmetryStatic.WyckoffPositions[series][0].Multiplicity;
            if (n != expected) bad.Add($"{series} {sym.SpaceGroupHMStr}: {n} operations, expected {expected}");
            if (!lines.Contains("_journal_name_full 'Acta Cryst. (2026), 1, 1-2'")) bad.Add($"{series}: no journal");
        }
        output.WriteLine(string.Join("\n", bad));
        Assert.Empty(bad);
    }

    /// <summary>先頭の '+' は値を変えない</summary>
    [Theory]
    [InlineData("0.25")] [InlineData("1.5(2)")] [InlineData(".5")] [InlineData("1/3")]
    public void PlusSignIsDropped(string s) => Assert.Equal(CrystalMinimumBytes(s), CrystalMinimumBytes("+" + s));
    [Fact]
    public void PlusSignOfTheExponentIsDropped() => Assert.Equal(CrystalMinimumBytes(".05E1"), CrystalMinimumBytes("+.05e+1"));
    static byte[] CrystalMinimumBytes(string s) => Crystal2.ToBytes(s);
    #endregion

    #region 対称性
    /// <summary>らせん軸の添字は、逆回りの操作でも軸のもの (4₁ 軸の 4⁻ の並進 3/4 を 4₃ と書かない)</summary>
    [Theory]
    [InlineData(76, "4₁")] [InlineData(77, "4₂")] [InlineData(78, "4₃")] [InlineData(144, "3₁")] [InlineData(145, "3₂")]
    [InlineData(169, "6₁")] [InlineData(170, "6₅")] [InlineData(171, "6₂")] [InlineData(172, "6₄")] [InlineData(173, "6₃")]
    public void ScrewLabelsBelongToTheAxis(int number, string label)
    {
        int series = Enumerable.Range(1, 530).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number);
        int n = label[0] - '0';
        var types = TSubgroupFinder.GetExpandedOps(series).Where(op => op.Order == n).Select(op => SeitzNotation.GeometricType(op)).ToArray();
        Assert.Equal(2, types.Length); // n⁺ と n⁻
        Assert.All(types, t => Assert.StartsWith(label + " screw axis", t));
    }

    /// <summary>6₃ 軸の主軸の一覧に、同じ直線の 3 回軸・2₁ 軸が残らない</summary>
    [Theory]
    [InlineData(173)] [InlineData(176)] [InlineData(182)] [InlineData(186)] [InlineData(194)]
    public void SixThreeAxisContainsTheThreefoldAxis(int number)
    {
        int series = Enumerable.Range(1, 530).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number);
        var axes = SymmetryElementsTable.Get(series).PrincipalSymmetryAxes;
        var six = axes.Where(a => a.Order == 6).ToArray();
        Assert.NotEmpty(six);
        foreach (var a in six)
            Assert.DoesNotContain(axes, b => b.Order is 2 or 3 && b.Direction == a.Direction && (b.X, b.Y, b.Z) == (a.X, a.Y, a.Z));
    }

    /// <summary>Ia-3d の映進面の消滅則 (0kl: k, l = 2n など) が 3 方向とも出て、許される反射は消えない</summary>
    [Fact]
    public void Ia3dGlideConditionsAreComplete()
    {
        int series = Enumerable.Range(1, 530).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == 230);
        var sym = SymmetryStatic.Symmetries[series];
        output.WriteLine(string.Join("\n", sym.ExtinctionRuleStr));
        Assert.Equal(sym.ExtinctionRuleStr.Length, sym.ExtinctionRuleStr.Distinct().Count());
        foreach (var rule in new[] { "0kl: l=2n", "0kl: k=2n", "h0l: h=2n", "h0l: l=2n", "hk0: h=2n", "hk0: k=2n" })
            Assert.Contains(sym.ExtinctionRuleStr, s => s.StartsWith(rule));
        foreach (var (h, k, l) in new[] { (2, 1, 1), (2, 2, 0), (3, 2, 1), (4, 0, 0), (4, 2, 0), (3, 3, 2) })
            Assert.All(sym.CheckExtinctionFunc, f => Assert.Null(f(h, k, l)));
    }

    /// <summary>反平行の面の角度は、どの格子でも 180°</summary>
    [Fact]
    public void AntiparallelPlanesAreAt180Degrees()
    {
        var random = new Random(261231);
        for (int i = 0; i < 500; i++)
        {
            double angle() => (80 + 20 * random.NextDouble()) / 180 * Math.PI;
            var crystal = new Crystal((0.3 + random.NextDouble(), 0.3 + random.NextDouble(), 0.3 + random.NextDouble(), angle(), angle(), angle()), 1, "test", System.Drawing.Color.Blue);
            Assert.Equal(Math.PI, crystal.GetAnglePlanes(1, 1, 1, -1, -1, -1), 6);
            Assert.Equal(0, crystal.GetAnglePlanes(1, 1, 1, 2, 2, 2), 6);
        }
    }
    #endregion

    #region 数値の計算
    /// <summary>指数表記の数は、前後の演算子によらず 1 つの数として扱う</summary>
    [Theory]
    [InlineData("1/1e3", 0.001)] [InlineData("12.398/2e1", 0.6199)] [InlineData("2^1e1", 1024)] [InlineData("1e3^2", 1e6)] [InlineData("1e-3", 0.001)] [InlineData("2*3e2", 600)]
    [InlineData("1.5E+2-1e1", 140)] [InlineData("-2e2", -200)] [InlineData("3-1e-1", 2.9)] [InlineData("sqrt(1e4)", 100)] [InlineData("exp(0)", 1)] [InlineData("e3", 1000)] [InlineData(".5e1*2", 10)]
    [InlineData("cos(60)*2", 1)] [InlineData("(1+2)*3", 9)] [InlineData("1/2/5", 0.1)]
    public void ExponentialNumbers(string formula, double expected)
        => Assert.Equal(expected, NumericalFormula.GetNumetricValue([formula]), 1e-12 * Math.Max(1, Math.Abs(expected)));

    /// <summary>小数点がコンマの地域でも同じ</summary>
    [Fact]
    public void ExponentialNumbersWithDecimalCommas()
    {
        var culture = System.Globalization.CultureInfo.CurrentCulture;
        try
        {
            System.Globalization.CultureInfo.CurrentCulture = new System.Globalization.CultureInfo("de-DE");
            Assert.Equal(150, NumericalFormula.GetNumetricValue(["1,5e2"]), 1e-9);
            Assert.Equal(0.01, NumericalFormula.GetNumetricValue(["1,5/1,5e2"]), 1e-12);
        }
        finally { System.Globalization.CultureInfo.CurrentCulture = culture; }
    }

    /// <summary>縦に並んだ点の回帰直線は縦 (θ = 90°、A = x)。横・斜めは今までどおり</summary>
    [Fact]
    public void LineFittingOfVerticalPoints()
    {
        double theta = 0, a = 0;
        Statistics.LineFitting([new PointD(3, 1), new PointD(3, 2), new PointD(3, 5)], ref theta, ref a);
        Assert.Equal(Math.PI / 2, theta, 12); Assert.Equal(3, a, 12);
        Statistics.LineFitting([new PointD(1, 3), new PointD(2, 3), new PointD(5, 3)], ref theta, ref a);
        Assert.Equal(0, Math.Sin(theta), 12); Assert.Equal(3, Math.Abs(a), 12);
        Statistics.LineFitting([new PointD(0, 1), new PointD(1, 2), new PointD(2, 3)], ref theta, ref a);
        Assert.Equal(Math.PI / 4, theta, 12); Assert.Equal(-1 / Math.Sqrt(2), a, 12);
    }

    /// <summary>傾いた検出器の上の円錐の切り口 (楕円) の 2 つの半径が、定義から直接求めた最大・最小と一致する</summary>
    [Theory]
    [InlineData(45, 5)] [InlineData(45, 20)] [InlineData(30, 40)] [InlineData(-60, 25)] [InlineData(0, 30)] [InlineData(90, 30)] [InlineData(120, 35)]
    public void EllipseRadiiOnATiltedDetector(double phiDeg, double tauDeg)
    {
        double r = 100, fd = 200, phi = phiDeg / 180 * Math.PI, tau = tauDeg / 180 * Math.PI;
        var (offset, width, height, _, _) = Geometry.GetEllipseRectangleAndRot(r, fd, phi, tau);
        double max = 0, min = double.PositiveInfinity;
        for (int i = 0; i < 3600; i++)
        {
            var (sin, cos) = Math.SinCos(i * Math.PI / 1800);
            // 円錐: 光軸からの距離 / 光軸の向きの距離 = r / fd。検出器の点 (x, y) は、軸 (cosφ, sinφ) のまわりに τ 傾いた面の上
            double outside(double rho)
            {
                double x = offset.X + rho * cos, y = offset.Y + rho * sin, p = x * Math.Cos(phi) + y * Math.Sin(phi), w = -x * Math.Sin(phi) + y * Math.Cos(phi);
                double z = fd + w * Math.Sin(tau), q = w * Math.Cos(tau);
                return Math.Sqrt(p * p + q * q) / Math.Abs(z) - r / fd;
            }
            double lo = 0, hi = 1;
            while (outside(hi) < 0) hi *= 1.1;
            for (int j = 0; j < 60; j++) { double mid = (lo + hi) / 2; if (outside(mid) < 0) lo = mid; else hi = mid; }
            max = Math.Max(max, lo); min = Math.Min(min, lo);
        }
        output.WriteLine($"{width} {height} / {max} {min}");
        Assert.Equal(max, Math.Max(width, height), 1e-4 * max);
        Assert.Equal(min, Math.Min(width, height), 1e-4 * min);
    }

    /// <summary>Debye の積分 ∫₀ˣ z³/(eᶻ−1) dz の中点則</summary>
    [Theory]
    [InlineData(0.5)] [InlineData(1)] [InlineData(5)] [InlineData(20)]
    public void DebyeIntegral(double x)
    {
        var integ = typeof(EOS).GetMethod("integ", BindingFlags.NonPublic | BindingFlags.Static);
        double f(double z) => z == 0 ? 0 : z * z * z / Math.Exp(z) / (1 - Math.Exp(-z));
        const int n = 20000; // シンプソン則
        double h = x / n, sum = f(0) + f(x);
        for (int i = 1; i < n; i++) sum += (i % 2 == 0 ? 2 : 4) * f(i * h);
        double expected = sum * h / 3, actual = (double)integ.Invoke(null, [x]);
        Assert.Equal(1, actual / expected, 1e-8);
    }

    [Fact]
    public void PolygammaOfNaNEnds()
    {
        Assert.True(double.IsNaN(GammaFunction.polygamma(0, double.NaN)));
        Assert.True(double.IsNaN(GammaFunction.polygamma(5, double.NaN)));
        Assert.Equal(-GammaFunction.EulerGamma, GammaFunction.polygamma(0, 1), 12);
        Assert.Equal(Math.PI * Math.PI / 6, GammaFunction.polygamma(1, 1), 12);
    }

    [Fact]
    public void QuaternionInverseAndLog()
    {
        var q = new Quaternion(0.3, -0.5, 1.2, 0.7); // 正規化していない
        var one = q * q.Invert();
        Assert.Equal(1, one.W, 12); Assert.Equal(0, one.X, 12); Assert.Equal(0, one.Y, 12); Assert.Equal(0, one.Z, 12);
        var ratio = q / q;
        Assert.Equal(1, ratio.W, 12); Assert.Equal(0, ratio.X, 12);
        var identity = Quaternion.FromLogQuaternion(new Vector3DBase(0, 0, 0));
        Assert.Equal((1.0, 0.0, 0.0, 0.0), (identity.W, identity.X, identity.Y, identity.Z));
    }

    /// <summary>中性子のエネルギーは eV: 25.3 meV ↔ 0.1798 nm。横軸の換算も往復で戻る</summary>
    [Fact]
    public void NeutronEnergyIsInElectronVolts()
    {
        Assert.Equal(0.1798, new WaveProperty(WaveSource.Neutron, 0.0253, true).WaveLength, 4);
        Assert.Equal(0.0253, new WaveProperty(WaveSource.Neutron, 0.17982, false).Energy, 5);
        double e = HorizontalAxisConverter.DToNeutronEnergy(0.2, Math.PI / 3);
        Assert.Equal(0.081804 / 4, e, 6); // 0.1 nm で 81.804 meV。λ = 2 × 0.2 × sin 30° = 0.2 nm
        Assert.Equal(0.2, HorizontalAxisConverter.NeutronEnergyToD(e, Math.PI / 3), 12);
        Assert.Equal(0.2, HorizontalAxisConverter.NeutronEnergyToD(HorizontalAxisConverter.DToNeutronEnergy([0.2, 0.3], Math.PI / 3), Math.PI / 3)[0], 12);
    }

    /// <summary>写真の 2 点の回転: 長さと挟む角を変えず、向きだけが angle 変わる</summary>
    [Theory]
    [InlineData(0.4)] [InlineData(-1.1)] [InlineData(2.5)]
    public void PhotoRotationIsARotation(double angle)
    {
        var photo = new PhotoInformation(10, 7, 0, 70 / 180.0 * Math.PI, 0.01, 0.01, 0.01, 0.01, 0, 0, 0, 0, false, 0.0025, 1000);
        var (p1, p2) = (photo.P1, photo.P2);
        photo.Rot(angle);
        foreach (var (before, after) in new[] { (p1, photo.P1), (p2, photo.P2) })
        {
            var ratio = new Complex(after.X, after.Y) / new Complex(before.X, before.Y);
            Assert.Equal(1, ratio.Magnitude, 5); Assert.Equal(angle, ratio.Phase, 5);
        }
    }

    /// <summary>帯域のフィルター: 最初の点も書き戻し、低域通過はナイキスト周波数 (1 点おきの振動) も除く</summary>
    [Fact]
    public void LowPassFilterTreatsTheFirstPointAndTheNyquistFrequency()
    {
        var dp = new DiffractionProfile2 { DoesBandpassFilter = true, DoesLowPath = true, LowPathLimit = 0.05 };
        dp.InterpolatedProfile = new Profile();
        for (int i = 0; i < 64; i++) dp.InterpolatedProfile.Pt.Add(new PointD(i, 100 + (i % 2 == 0 ? 10 : -10)));
        dp.SmoothedProfile = new Profile();
        dp.SetSmoothingProfile();
        Assert.All(dp.SmoothedProfile.Pt, p => Assert.Equal(100, p.Y, 6));
    }
    #endregion

    #region TIFF
    static double[][] RoundTrip(params double[][] frames)
    {
        var path = Path.GetTempFileName();
        try { Tiff.Writer(path, frames, 0, 3); return [.. new Tiff.Loader(path).Images.Select(i => i.Value)]; }
        finally { File.Delete(path); }
    }

    /// <summary>形式の自動判定: 負の整数や、2 枚目だけの小数も失わない。符号なし整数で表せるものは整数のまま</summary>
    [Fact]
    public void AutomaticTiffFormatKeepsTheValues()
    {
        double[] zeros = [0, 0, 0, 0, 0, 0], decimals = [0.25, 0.5, 1.75, 3, 4, 5], negative = [-5, 3, 0, 7, -32768, 2], integers = [0, 255, 256, 65535, 65536, uint.MaxValue], empty = [double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN];
        Assert.Equal(new[] { negative }, RoundTrip(negative));
        Assert.Equal(new[] { zeros, decimals }, RoundTrip(zeros, decimals));
        Assert.Equal(new[] { integers }, RoundTrip(integers));
        Assert.Equal(new[] { decimals, zeros }, RoundTrip(decimals, empty)); // 値の無いフレームがあっても、ほかのフレームは書く
        Assert.Equal(new[] { zeros, decimals }, RoundTrip(empty, decimals));
        Assert.Equal(new[] { zeros, integers }, RoundTrip(zeros, integers)); // ビット数は全フレームで共通
    }

    static byte[] RgbTiff(int planar)
    {
        byte[] pixels = [1, 2, 3, 4, 5, 6]; // 2 × 1 画素
        (ushort Tag, ushort Type, uint Count, uint Value)[] tags = [(256, 3, 1, 2), (257, 3, 1, 1), (258, 3, 3, 0), (259, 3, 1, 1), (262, 3, 1, 2), (273, 4, 1, 8), (277, 3, 1, 3), (278, 3, 1, 1), (279, 4, 1, 6), (284, 3, 1, (uint)planar), (296, 3, 1, 3)];
        using var ms = new MemoryStream(); using var bw = new BinaryWriter(ms);
        bw.Write("II*\0"u8); bw.Write(20u); bw.Write(pixels); bw.Write(new byte[6]);
        bw.Write((ushort)tags.Length);
        uint bits = (uint)(20 + 2 + 12 * tags.Length + 4);
        foreach (var (tag, type, count, value) in tags) { bw.Write(tag); bw.Write(type); bw.Write(count); bw.Write(tag == 258 ? bits : value); }
        bw.Write(0u); bw.Write((ushort)8); bw.Write((ushort)8); bw.Write((ushort)8);
        return ms.ToArray();
    }

    /// <summary>タグ 284 は色の並び、296 は解像度の単位。色ごとに別の面の RGB は、違う絵にせず断る</summary>
    [Fact]
    public void PlanarConfigurationIsNotTheResolutionUnit()
    {
        var path = Path.GetTempFileName();
        try
        {
            File.WriteAllBytes(path, RgbTiff(1));
            var image = new Tiff.Loader(path).Images[0];
            Assert.Equal((1, 3), (image.PlanarConfiguration, image.ResolutionUnit));
            Assert.Equal(new uint[] { 1, 4 }, image.ValueRed);
            File.WriteAllBytes(path, RgbTiff(2));
            Assert.Throws<NotSupportedException>(() => new Tiff.Loader(path));
        }
        finally { File.Delete(path); }
    }
    #endregion
}
