using System.Drawing;
using System.Numerics;
using System.Text;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261231Cl 追加: 全コードの点検で見つかり、作者の判断 (2026-12-31) で直した不具合のうち、計算・記号・CIF の試験</summary>
[Collection("Bethe global settings")]
public class AuthorDecisions261231Tests
{
    static string Cif(string hm, string cell, string atoms) => $"data_test\n_symmetry_space_group_name_H-M '{hm}'\n"
        + string.Concat(cell.Split(' ').Zip(["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"], (v, n) => $"_cell_{n} {v}\n"))
        + "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n" + atoms;

    #region ポテンシャル像
    /// <summary>原子 1 個の結晶のポテンシャル像と HRTEM 像で、原子が同じ (期待どおりの) 画素に出る (以前はポテンシャル像だけ 1 画素上)</summary>
    [Theory]
    [InlineData(41, 31, 0.5, 0.5)] [InlineData(40, 30, 0.5, 0.5)] [InlineData(41, 31, 0.55, 0.54)] [InlineData(40, 30, 0.55, 0.54)]
    public void PotentialImageHasTheAtomAtItsPosition(int width, int height, double x, double y)
    {
        const double res = 0.005; // nm/画素
        var c = ConvertCrystalData.ConvertToCrystalFromCifText(Cif("P 1", "4 5 6 90 90 90", FormattableString.Invariant($"Au Au {x} {y} 0.5 1 0.005\n")));
        var bethe = new BetheMethod(c);
        var beams = bethe.GetDifractedBeamAmpriltudes(400, 200, Matrix3D.IdentityMatrix, 1);
        bethe.GetHRTEMImage(400, 200, Matrix3D.IdentityMatrix, (double.PositiveInfinity, 0, 0), new Size(width, height), res, 0, 0, 0, [1.0], [0.0], true, native: false);
        // 結晶の (x, y) の画素: 像の中心 (width/2, height/2) が胞の中心。x は右、y は上
        double expectedX = width / 2.0 + (x - 0.5) * 0.4 / res, expectedY = height / 2.0 - (y - 0.5) * 0.5 / res;
        foreach (var (name, image) in new[] { ("potential", bethe.GetPotentialImage(beams, new Size(width, height), res, false)[0]), ("HRTEM", bethe.ResultHRTEM.Image[0][0]) })
        {
            // 山の重心 (この条件では、HRTEM 像でも原子は明るい)
            double min = image.Min(), max = image.Max(), sx = 0, sy = 0, sum = 0;
            for (int n = 0; n < image.Length; n++)
            {
                double w = (image[n] - min) / (max - min) - 0.5;
                if (w > 0) { sx += w * (n % width); sy += w * (n / width); sum += w; }
            }
            Assert.True(Math.Abs(sx / sum - expectedX) < 0.1 && Math.Abs(sy / sum - expectedY) < 0.1, $"{name}: ({sx / sum:f2}, {sy / sum:f2}), expected ({expectedX}, {expectedY})");
        }
    }
    #endregion

    #region 帯域フィルター
    /// <summary>通す周波数だけの波は、負の部分もそのまま残る (以前は絶対値になった)</summary>
    [Theory]
    [InlineData(200)] [InlineData(201)]
    public void BandpassFilterKeepsNegativeValues(int n)
    {
        var dp = new DiffractionProfile2 { DoesBandpassFilter = true, DoesHighPath = true, HighPathLimit = 0.02 };
        for (int i = 0; i < n; i++)
            dp.InterpolatedProfile.Pt.Add(new PointD(i, 1 + 10 * Math.Cos(2 * Math.PI * 8 * i / n)));
        dp.SetSmoothingProfile();
        for (int i = 0; i < n; i++)
            Assert.Equal(dp.InterpolatedProfile.Pt[i].Y, dp.SmoothedProfile.Pt[i].Y, 9);
    }
    #endregion

    #region CIF
    static Crystal CrystalOf(int series)
    {
        var s = SymmetryStatic.Symmetries[series];
        var (a, b, c, al, be, ga) = (0.7, 0.8, 0.9, 90.0, 90.0, 90.0);
        switch (s.CrystalSystemStr)
        {
            case "triclinic": (al, be, ga) = (80, 95, 100); break;
            case "monoclinic": if (s.MainAxis == "a") al = 100; else if (s.MainAxis == "c") ga = 100; else be = 100; break;
            case "tetragonal": b = a; break;
            case "trigonal" or "hexagonal": if (s.SpaceGroupHMStr.EndsWith("Rho")) (b, c, al, be, ga) = (a, a, 80, 80, 80); else (b, ga) = (a, 120); break;
            case "cubic": b = c = a; break;
        }
        var crystal = ConvertCrystalData.ConvertToCrystalFromCifText(Cif("P 1", "7 8 9 90 90 90", "Au Au 0.111 0.222 0.373 1 0.005\n"));
        crystal.CellValue = (a, b, c, al * Math.PI / 180, be * Math.PI / 180, ga * Math.PI / 180);
        (crystal.SymmetrySeriesNumber, crystal.Symmetry) = (series, s);
        crystal.SetAxis();
        foreach (var atom in crystal.Atoms) atom.ResetSymmetry(series);
        crystal.GetFormulaAndDensity();
        return crystal;
    }

    static string CifValue(string cif, string item) => cif.Split('\n').First(l => l.StartsWith(item + " ")).TrimEnd('\r')[(item.Length + 1)..].Trim('\'');

    /// <summary>H-M 記号は、要素の間を空白で区切った完全な記号と、原点・軸の選び方 (:1・:2・:H・:R) で書く</summary>
    [Theory]
    [InlineData("P-1", "P -1")] [InlineData("P2sub1/c=P12sub1/c1", "P 1 21/c 1")] [InlineData("C2=B112=B2", "B 1 1 2")] [InlineData("C2/m=I12/m1", "I 1 2/m 1")]
    [InlineData("P2sub12sub12sub1", "P 21 21 21")] [InlineData("Pnnn(1)", "P n n n:1")] [InlineData("I4sub1/amd(2)", "I 41/a m d:2")] [InlineData("P-42sub1m", "P -4 21 m")]
    [InlineData("R-3mHex", "R -3 m:H")] [InlineData("R3cRho", "R 3 c:R")] [InlineData("P6sub3/mmc", "P 63/m m c")] [InlineData("Fd-3m(2)", "F d -3 m:2")] [InlineData("Ia-3d", "I a -3 d")]
    public void CifHasTheStandardSymbol(string symbol, string expected)
        => Assert.Equal(expected, CifValue(ConvertCrystalData.ConvertToCIF(CrystalOf(Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupHMStr == symbol))), "_symmetry_space_group_name_H-M"));

    /// <summary>書いた CIF は、H-M 記号だけ (Hall 記号・対称操作・番号なし) にしても、同じ空間群として読める</summary>
    [Fact]
    public void EverySettingIsReadBackFromTheHMSymbol()
    {
        var bad = new List<string>();
        for (int i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
        {
            var lines = ConvertCrystalData.ConvertToCIF(CrystalOf(i)).Split('\n').ToList();
            int start = lines.FindIndex(l => l.StartsWith("_symmetry_equiv_pos_as_xyz")) - 1;
            int end = lines.FindIndex(start + 2, l => l.StartsWith("loop_") || l.StartsWith('_'));
            lines.RemoveRange(start, end - start);
            lines.RemoveAll(l => l.StartsWith("_symmetry_space_group_name_Hall") || l.StartsWith("_space_group_IT_number") || l.StartsWith("_symmetry_Int_Tables_number"));
            var read = ConvertCrystalData.ConvertToCrystalFromCifText(string.Join("\n", lines));
            if (read?.Symmetry.SpaceGroupNumber != SymmetryStatic.Symmetries[i].SpaceGroupNumber)
                bad.Add($"{i} {SymmetryStatic.Symmetries[i].SpaceGroupHMStr} -> {read?.Symmetry.SpaceGroupHMStr}");
        }
        Assert.True(bad.Count == 0, string.Join("\n", bad));
    }
    #endregion

    #region 組成式
    /// <summary>1/3 の端数がある組成 (マグヘマイト) は整数の比と *x/3 で書き、CIF には単位胞の中の数で書く</summary>
    [Fact]
    public void FormulaWithThirds()
    {
        var c = ConvertCrystalData.ConvertToCrystalFromCifText(Cif("F d -3 m:2", "8.35 8.35 8.35 90 90 90", "Fe1 Fe 0.125 0.125 0.125 1 0.005\nFe2 Fe 0.5 0.5 0.5 0.833333333333 0.005\nO1 O 0.255 0.255 0.255 1 0.005\n"));
        Assert.Equal("Fe2 O3  *32/3", c.ChemicalFormulaSum);
        Assert.Equal("Fe21.333333 O32", CifValue(ConvertCrystalData.ConvertToCIF(c), "_chemical_formula_sum"));
        Assert.Equal("Fe2 O3  *32/3", ConvertCrystalData.ConvertToCrystalFromCifText(ConvertCrystalData.ConvertToCIF(c)).ChemicalFormulaSum); // 占有率は小数点以下 6 桁に丸まる
    }

    /// <summary>ほかの組成は今までどおり (整数の比。1/3 でない端数は小数のまま)</summary>
    [Theory]
    [InlineData("F m -3 m", "Na Na 0 0 0 1 0.005\nCl Cl 0.5 0.5 0.5 1 0.005\n", "Na Cl")]
    [InlineData("P 1", "Si Si 0 0 0 1 0.005\nO O 0.5 0.5 0.5 0.5 0.005\n", "Si O0.5")]
    [InlineData("P 1", "Si Si 0 0 0 1 0.005\nO O 0.5 0.5 0.5 0.333 0.005\n", "Si O0.333")]
    [InlineData("P 1", "Si Si 0 0 0 1 0.005\nO O 0.5 0.5 0.5 0.99999 0.005\n", "Si O0.99999")]
    [InlineData("P 1", "Si Si 0 0 0 0.6666666667 0.005\nO O 0.5 0.5 0.5 0.3333333333 0.005\n", "Si2 O  *1/3")]
    public void OtherFormulas(string hm, string atoms, string expected)
        => Assert.Equal(expected, ConvertCrystalData.ConvertToCrystalFromCifText(Cif(hm, "5 5 5 90 90 90", atoms)).ChemicalFormulaSum);
    #endregion

    #region 映進面
    /// <summary>映進面の記号は、面内の並進で決まる (中心化の並進を足した操作でも)</summary>
    [Theory]
    [InlineData("C2/m=C12/m1", "x, -y, z", "Mirror plane m")] [InlineData("C2/m=C12/m1", "x+1/2, -y+1/2, z", "a-glide plane")]
    [InlineData("C2/c=C12/c1", "x, -y, z+1/2", "c-glide plane")] [InlineData("C2/c=C12/c1", "x+1/2, -y+1/2, z+1/2", "n-glide plane")]
    [InlineData("P2sub1/c=P12sub1/n1", "x+1/2, -y+1/2, z+1/2", "n-glide plane")]
    [InlineData("Cmmm", "x+1/2, y+1/2, -z", "n-glide plane")] [InlineData("Cmmm", "-x+1/2, y+1/2, z", "b-glide plane")]
    [InlineData("Fdd2", "-x+1/4, y+1/4, z+1/4", "d-glide plane")]
    [InlineData("P4/mnc", "-y+1/2, -x+1/2, z+1/2", "c-glide plane")] [InlineData("P4/mnc", "y+1/2, x+1/2, z+1/2", "n-glide plane")]
    [InlineData("R3mHex", "-y, -x, z", "Mirror plane m")] [InlineData("R3mHex", "-y+2/3, -x+1/3, z+1/3", "g-glide plane")]
    [InlineData("R3cHex", "-y, -x, z+1/2", "c-glide plane")]
    public void GlidePlaneLetters(string symbol, string triplet, string expected)
    {
        int series = Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupHMStr == symbol);
        var op = TSubgroupFinder.GetExpandedOps(series).Single(o => SeitzNotation.Triplet(o) == triplet);
        Assert.StartsWith(expected + " ⊥", SeitzNotation.GeometricType(op));
    }
    #endregion

    #region 着衣の裾の native
    /// <summary>出力が NaN・∞ になる入力では、結果を返さずに NonFinite で止まる (以前は /fp:fast で判定が畳まれ、NaN をそのまま返した)。ふつうの入力では有限の結果を返す</summary>
    [DressedTailTheory]
    [InlineData(1.0, false)] [InlineData(double.NaN, true)] [InlineData(double.PositiveInfinity, true)]
    public void DressedTailRejectsNonFiniteResults(double siteWeight, bool fails)
    {
        // 陽に解く波 2 本 (000, 100)、裾 1 本 (200)、原子 1 個
        var u = new Complex[5]; var f = new Complex[5];
        (u[0], u[1], u[2], u[3], u[4]) = (0.005, 0.02, 0, 0.02, 0.005);
        (f[0], f[1], f[2], f[3], f[4]) = (0.001, 0.004, 0.01, 0.004, 0.001);
        using var tables = NativeWrapper.DressedTailCreateTables(u, f, 2, 0, 0, [0, 0, 0], [0f], [0f], 2, 0, 0, [Complex.One], 1, [siteWeight]);
        using var workspace = NativeWrapper.DressedTailCreateWorkspace();
        var settings = new NativeWrapper.DressedTailNativeSettings { AbiVersion = 1, RegDepthNm = 100, EdeltaThreshold = 1e-3 };
        (Complex[] Gamma, Complex[] Source) solve() => NativeWrapper.DressedTailSolve(tables, workspace, settings, [0, 0, 0, 1, 0, 0], [2, 0, 0], [1, 1], [1],
            [new(0, 0.001), 0.02, 0.02, new(0.05, 0.001)], [new(3, 0.001)], [0], 1);
        if (fails)
            Assert.Contains("NonFinite", Assert.Throws<InvalidOperationException>(() => solve()).Message);
        else
        {
            var (gamma, source) = solve();
            Assert.All(gamma.Concat(source), z => Assert.True(Complex.IsFinite(z)));
            Assert.Contains(source, z => z.Magnitude > 1e-3);
        }
    }
    #endregion
}

/// <summary>261231Cl 追加: 作者の判断 (2026-12-31) で直した不具合のうち、二次元の画像 (Ring の静的な状態を使うもの) の試験</summary>
[Collection("Ring static state")]
public class AuthorDecisions261231ImageTests : IDisposable
{
    public AuthorDecisions261231ImageTests() => (Ring.RegionSector, Ring.RegionGeometry) = (default, null);
    public void Dispose() => (Ring.RegionSector, Ring.RegionGeometry) = (default, null);

    #region 円筒の検出器の、χ の向きのプロファイル
    /// <summary>円筒 (Gandolfi) のラディアルモード: 指定した 2θ (または d) の帯の強度を、画素を細かく分けた数え上げと比べる。
    /// 以前は、同心円モードの範囲で画素を除き、画素の位置も平面の式で決めていた</summary>
    [Theory]
    [InlineData(40, 2, false, 0, 0)] [InlineData(110, 3, false, 0, 0)] [InlineData(88, 5, false, 0, 0)]
    [InlineData(40, 2, true, 0, 0)] [InlineData(100, 3, true, 0, 0)]
    [InlineData(40, 2, false, 0.03, 0.5)] [InlineData(110, 3, true, 0.03, 0.5)]
    public void GandolfiRadialProfile(double twoThetaDeg, double halfWidthDeg, bool dSpacing, double tau, double phi)
    {
        const double lambda = 0.1, r = 80, rad = Math.PI / 180;
        const int width = 340, height = 81, sub = 16, bins = 90;
        double lower = (twoThetaDeg - halfWidthDeg) * rad, upper = (twoThetaDeg + halfWidthDeg) * rad;
        var ip = new IntegralProperty
        {
            WaveLength = lambda, FilmDistance = r, GandolfiRadius = r, Camera = IntegralProperty.CameraEnum.Gandolfi,
            SrcWidth = width, SrcHeight = height, CenterX = 169.7, CenterY = 40.2, PixSizeX = 1, PixSizeY = 1.1, tau = tau, phi = phi,
            IsFull = true, IsRectangle = true, ConcentricMode = false, RadialSectorAngle = 360.0 / bins,
            StartAngle = 1 * rad, EndAngle = 5 * rad, StepAngle = 0.1 * rad, // 同心円モードの範囲 (使われない)
        };
        if (dSpacing)
        {
            double d1 = lambda / 2 / Math.Sin(lower / 2), d2 = lambda / 2 / Math.Sin(upper / 2);
            (ip.Mode, ip.RadialRadiusDspacing, ip.RadialRadiusDspacingRange) = (HorizontalAxis.d, (d1 + d2) / 2, (d1 - d2) / 2);
        }
        else
            (ip.Mode, ip.RadialRadiusAngle, ip.RadialRadiusAngleRange) = (HorizontalAxis.Angle, twoThetaDeg * rad, halfWidthDeg * rad);

        var image = new double[width * height];
        for (int j = 0; j < height; j++)
            for (int i = 0; i < width; i++)
                image[i + j * width] = 10 + 0.02 * i + 0.05 * j;
        Ring.SrcImgSize = new Size(width, height);
        Ring.Intensity = image;
        (Ring.IsSpots, Ring.IsThresholdOver, Ring.IsThresholdUnder, Ring.IsValid) = (new bool[image.Length], new bool[image.Length], new bool[image.Length], new bool[image.Length]);
        Ring.IP = ip;
        Ring.SetInsideArea(ip);
        Ring.SetMask(false, false, false);

        // 円筒の点の 2θ と方位。傾きが無いときは式を直接書く
        (double TwoTheta, double Chi) direction(double x, double y)
        {
            double a = (x - ip.CenterX) * ip.PixSizeX / r;
            var (X, Y, Z) = tau == 0 ? (r * Math.Sin(a), (y - ip.CenterY) * ip.PixSizeY, r * Math.Cos(a)) : Ring.ConvertCoordinateFromDetectorToRealSpace(x, y);
            return (Math.Atan2(Math.Sqrt(X * X + Y * Y), Z), Math.Atan2(Y, X));
        }
        var expected = new double[bins];
        for (int j = 0; j < height; j++)
            for (int i = 0; i < width; i++)
            {
                bool inside = direction(i, j).TwoTheta is var center && center >= lower && center <= upper;
                Assert.Equal(inside, Ring.IsValid[i + j * width]); // 帯の中の画素だけが有効
                if (inside)
                    for (int n = 0; n < sub * sub; n++)
                    {
                        var (twoTheta, chi) = direction(i - 0.5 + (n % sub + 0.5) / sub, j - 0.5 + (n / sub + 0.5) / sub);
                        if (twoTheta >= lower && twoTheta <= upper)
                            expected[((int)Math.Round(chi / (2 * Math.PI / bins)) + bins) % bins] += image[i + j * width] / sub / sub;
                    }
            }
        // GetProfile の χ は、向きの設定 (ChiRotation・ChiDirection) で並びが変わるので、値の並びではなく大きさの順と合計で比べる
        var actual = Ring.GetProfile(ip).Pt.Select(p => p.Y).ToArray();
        Assert.Equal(bins, actual.Length);
        Assert.True(expected.Sum() > 100);
        Assert.InRange(actual.Sum() / expected.Sum(), 0.995, 1.005);
        foreach (var (e, a) in expected.Order().Zip(actual.Order()))
            Assert.True(Math.Abs(e - a) < 0.02 * expected.Max(), $"{e} {a}");
    }
    #endregion

    #region 画像の読み込み
    /// <summary>RINT-RAPID II の画像は、画像の種類とビット数を自分のものにする (以前は直前に読んだ画像のものが残った)</summary>
    [Fact]
    public void RintRapid2SetsTheImageType()
    {
        var path = Path.GetTempFileName();
        try
        {
            var bytes = new byte[17408 + 2 * 6];
            Encoding.ASCII.GetBytes("{\nHEADER_BYTES=17408;\nSIZE1=3;\nSIZE2=2;\n}\n").CopyTo(bytes, 0);
            for (int i = 0; i < 6; i++) bytes[17408 + 2 * i] = (byte)(i + 1);
            File.WriteAllBytes(path, bytes);
            (Ring.ImageType, Ring.BitsPerPixels) = (Ring.ImageTypeEnum.HDF5, 32);
            Assert.True(ImageIO.RintRapid2Unroll(path));
            Assert.Equal((Ring.ImageTypeEnum.Rigaku_RINT_RAPID_II, 16), (Ring.ImageType, Ring.BitsPerPixels));
            Assert.Equal([1.0, 2, 3, 4, 5, 6], Ring.Intensity);
        }
        finally { File.Delete(path); }
        // 番号は設定の保存に使われるので、前からあるものを動かさない
        Assert.Equal((int)Ring.ImageTypeEnum.PXD + 1, (int)Ring.ImageTypeEnum.Rigaku_RINT_RAPID_II);
        Assert.Equal(Ring.ImageTypeEnum.Rigaku_RINT_RAPID_II, Enum.GetValues<Ring.ImageTypeEnum>().Max());
    }

    /// <summary>mar345 の画像: 見出し (4096 バイト)、65535 を超える画素の番地と値の組、圧縮したデータ (V1 と V2)。圧縮は CCP4 の pack_c.c と同じく 16 ビットの計算で行う</summary>
    [Theory]
    [InlineData(1, false, 5)] [InlineData(2, false, 5)] [InlineData(1, true, 0)] [InlineData(2, true, 1500)] [InlineData(1, false, 1500)]
    public void Mar345RoundTrip(int version, bool bigEndian, int highCount)
    {
        int[] widths = version == 1 ? [0, 4, 5, 6, 7, 8, 16, 32] : [0, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 32];
        const int width = 97, height = 72;
        var random = new Random(1);
        var image = new uint[width * height];
        for (int n = 0; n < image.Length; n++) // 18 行ごとに明るさを変え (5000〜65000)、その中で隣との差を 0 から 16 ビットまで広げていく
        {
            var (band, row) = Math.DivRem(n / width, 18);
            image[n] = (uint)Math.Clamp(5000 + 20000 * band + (row < 2 ? 0 : random.Next(-(1 << row - 2), 1 << row - 2)), 0, 65535);
        }
        foreach (int n in Enumerable.Range(0, image.Length).OrderBy(_ => random.Next()).Take(highCount))
            image[n] = (uint)random.Next(65536, 250001);
        Assert.True(image.Count(v => v is > 32767 and < 65536) > 1000);

        // 65535 を超える画素は、圧縮したデータには下の 16 ビットだけが残る
        var difference = new int[image.Length];
        for (int n = 0; n < image.Length; n++)
        {
            int pixel(int k) => (short)image[k];
            difference[n] = (short)(pixel(n) - (n > width ? (pixel(n - 1) + pixel(n - width + 1) + pixel(n - width) + pixel(n - width - 1) + 2) / 4 : n > 0 ? pixel(n - 1) : 0));
        }
        var bytes = new List<byte>(); int used = 8;
        void write(uint value, int count)
        {
            for (int k = 0; k < count; k++)
            {
                if (used == 8) { bytes.Add(0); used = 0; }
                bytes[^1] |= (byte)((value >> k & 1) << used++);
            }
        }
        var codes = new HashSet<int>();
        for (int n = 0; n < image.Length;)
        {
            int exponent = random.Next(8);
            while (n + (1 << exponent) > image.Length) exponent--;
            var part = difference.AsSpan(n, 1 << exponent);
            int code = 0; // 符号つきで入る、いちばん狭い幅
            foreach (int d in part)
                while (widths[code] < 32 && (widths[code] == 0 ? d != 0 : d < -(1 << widths[code] - 1) || d >= 1 << widths[code] - 1)) code++;
            codes.Add(code);
            write((uint)exponent, 3); write((uint)code, version == 1 ? 3 : 4);
            foreach (int d in part) write((uint)d, widths[code]);
            n += part.Length;
        }
        Assert.True(highCount > 100 || codes.Count >= widths.Length - 2, $"使った幅の種類 {codes.Count}");

        byte[] integers(params int[] values) => [.. values.SelectMany(v => bigEndian ? BitConverter.GetBytes(v).Reverse() : BitConverter.GetBytes(v))];
        var pairs = Enumerable.Range(0, image.Length).Where(n => image[n] > 65535).SelectMany(n => new[] { n + 1, (int)image[n] }).ToList();
        while (pairs.Count % 16 != 0) pairs.Add(0); // 8 組ずつ
        byte[] header = new byte[4096];
        integers(1234, width, highCount, 1, 0, image.Length).CopyTo(header, 0);
        var path = Path.GetTempFileName();
        try
        {
            File.WriteAllBytes(path, [.. header, .. integers([.. pairs]), .. Encoding.ASCII.GetBytes($"\nCCP4 packed image{(version == 1 ? "" : " V2")}, X: {width:0000}, Y: {height:0000}\n"), .. bytes, 0, 0, 0, 0, 0, 0, 0, 0]);
            Assert.True(ImageIO.MAR(path));
        }
        finally { File.Delete(path); }
        Assert.Equal((new Size(width, height), Ring.ImageTypeEnum.MAR), (Ring.SrcImgSize, Ring.ImageType));
        // ReciPro の画像は、上下が逆
        Assert.Equal(image.Chunk(width).Reverse().SelectMany(row => row).Select(v => (double)v), Ring.Intensity);
    }
    #endregion
}
