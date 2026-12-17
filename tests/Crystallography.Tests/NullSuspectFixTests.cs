using System.Drawing;
using System.IO;
using System.Numerics;
using System.Text.RegularExpressions;
using PureHDF;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: null 許容の作業で見つけた不具合の疑いのうち、優先度の高い 3 件の直しを確かめる
/// (.project-guidance/reports/nullable_261217/bug_suspects.md)。NXS の読み込み・楕円の当てはめの係数・Dsf の無い原子。
/// Ring は static の状態を持つので、Ring の試験と同じ Collection で並列に走らせない</summary>
[Collection("Ring static state")]
public class NullSuspectFixTests
{
    #region NXS (HDF) の読み込み
    private const string DataPath = "/entry/instrument/detector/data";

    /// <summary>数値として読めない型 (HDF5 の compound) を作るための構造体</summary>
    private struct Pair { public int A; public int B; }

    /// <summary>NeXus の形の .nxs を書く。data が null ならデータセットを置かない</summary>
    private static string WriteNxs(H5Dataset data)
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_nxs_{Guid.NewGuid():N}.nxs");
        var detector = new H5Group();
        if (data != null)
            detector["data"] = data;
        detector["distance"] = new H5Dataset(new double[] { 100 }, fileDims: [1]);
        new H5File { ["entry"] = new H5Group { ["instrument"] = new H5Group { ["detector"] = detector } } }.Write(path);
        return path;
    }

    /// <summary>表示中の画像と連番データ (1 枚) を置いてから .nxs を読み、結果とその後の Ring の状態を返す。
    /// Ring の状態 (ReadImage が書き換えるもの全部) は最後に元へ戻す</summary>
    private static (bool Ok, double[] Intensity, Size Size, int Frames, string Comments) ReadNxs(string path)
    {
        var saved = (Ring.Intensity, Ring.SrcImgSize, Ring.IntensityOriginal, Ring.SrcImgSizeOriginal, Ring.SequentialImageNames, Ring.SequentialImageIntensities,
            Ring.SequentialImageEnergy, Ring.SequentialImagePulsePower, Ring.Comments, Ring.ImageType);
        try
        {
            Ring.Intensity = [1, 2, 3]; Ring.SrcImgSize = new Size(3, 1); Ring.IntensityOriginal = [7, 8, 9];
            Ring.SequentialImageNames = ["a"]; Ring.SequentialImageIntensities = [[1, 2, 3]]; Ring.Comments = "keep";
            var ok = ImageIO.ReadImage(path);
            return (ok, Ring.Intensity, Ring.SrcImgSize, Ring.SequentialImageIntensities?.Count ?? 0, Ring.Comments);
        }
        finally
        {
            (Ring.Intensity, Ring.SrcImgSize, Ring.IntensityOriginal, Ring.SrcImgSizeOriginal, Ring.SequentialImageNames, Ring.SequentialImageIntensities,
                Ring.SequentialImageEnergy, Ring.SequentialImagePulsePower, Ring.Comments, Ring.ImageType) = saved; // Ring を先に戻す (ファイルの削除が失敗しても状態は残さない)
            File.Delete(path);
        }
    }

    /// <summary>失敗したときに、表示中の画像と連番データ (1 枚) が読む前のまま残っていること</summary>
    private static void AssertKept((bool Ok, double[] Intensity, Size Size, int Frames, string Comments) r)
    {
        Assert.False(r.Ok);
        Assert.Equal(new double[] { 1, 2, 3 }, r.Intensity);
        Assert.Equal(new Size(3, 1), r.Size);
        Assert.Equal(1, r.Frames);
        Assert.Equal("keep", r.Comments);
    }

    /// <summary>試験の書き方が正しいことの確認: 3 次元のデータセットは 1 枚でも複数枚でも読める</summary>
    [Fact]
    public void Nxs_ReadsThreeDimensionalData()
    {
        var one = ReadNxs(WriteNxs(new H5Dataset(new double[] { 1, 2, 3, 4, 5, 6 }, fileDims: [1, 2, 3])));
        Assert.True(one.Ok);
        Assert.Equal(new double[] { 1, 2, 3, 4, 5, 6 }, one.Intensity);
        Assert.Equal(new Size(3, 2), one.Size);
        Assert.Equal(0, one.Frames); // 1 枚のときは連番データを持たない
        Assert.Contains("distance", one.Comments);

        var two = ReadNxs(WriteNxs(new H5Dataset(new ushort[] { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 }, fileDims: [2, 2, 3])));
        Assert.True(two.Ok);
        Assert.Equal(2, two.Frames);
        Assert.Equal(new double[] { 1, 2, 3, 4, 5, 6 }, two.Intensity);
    }

    /// <summary>所定のデータセットが無い・2 次元・枚数や高さが 0 のファイルは false で、表示中の画像が残る (以前は NRE か添字の範囲外)</summary>
    [Fact]
    public void Nxs_WithoutUsableData_ReturnsFalseAndKeepsTheImage()
    {
        foreach (var data in new[] { null, new H5Dataset(new double[] { 1, 2, 3, 4, 5, 6 }, fileDims: [2, 3]),
            new H5Dataset(Array.Empty<double>(), fileDims: [0, 2, 3]), new H5Dataset(Array.Empty<double>(), fileDims: [2, 0, 3]) })
            AssertKept(ReadNxs(WriteNxs(data)));
    }

    /// <summary>数値として読めない型のデータは、1 枚でも複数枚でも false (以前は null の強度のまま true を返し、ReadImage の複製で NRE。状態も戻らなかった)</summary>
    [Fact]
    public void Nxs_UnsupportedType_ReturnsFalseAndKeepsTheImage()
    {
        foreach (ulong frames in new ulong[] { 1, 2 })
        {
            var path = WriteNxs(new H5Dataset(Enumerable.Range(0, (int)frames * 2).Select(i => new Pair { A = i, B = -i }).ToArray(), fileDims: [frames, 1, 2]));
            using (var hdf = new HDF(path))
                Assert.Null(hdf.GetDataset(DataPath).ReadAsDoubleArray()); // 前提: この型は読めない
            AssertKept(ReadNxs(path));
        }
    }
    #endregion

    #region 楕円の当てはめ (GetPixelShape)
    /// <summary>x 半径 a・y 半径 b の楕円の上の n 点 (mm)。a = b = 0 なら全点が原点 (逆行列が求まらない)</summary>
    private static EllipseParameter Ellipse(int n, double a, double b, double r)
    {
        var e = new EllipseParameter { millimeterCalc = r };
        for (int i = 0; i < n; i++)
        {
            double t = 2 * Math.PI * i / n;
            var (s, c) = Math.SinCos(t);
            e.Add(a == 0 ? 0 : 1 / Math.Sqrt(c * c / (a * a) + s * s / (b * b)), t);
        }
        return e;
    }

    /// <summary>双曲線 x² − y² = 100 の上の 10 点 (係数は求まるが、4ac − b² &lt; 0 で楕円を表さない)</summary>
    private static EllipseParameter Hyperbola(double r)
    {
        var e = new EllipseParameter { millimeterCalc = r };
        foreach (var deg in new[] { -30, -15, 0, 15, 30, 150, 165, 180, 195, 210 })
        {
            double t = deg * Math.PI / 180;
            var (s, c) = Math.SinCos(t);
            e.Add(10 / Math.Sqrt(c * c - s * s), t);
        }
        return e;
    }

    private static (bool Ok, double PixX, double PixY, double Ksi, double PixXDev, double PixYDev, double KsiDev) Shape(params EllipseParameter[] ellipses)
    {
        double pixX = 0.1, pixY = 0.1, ksi = 0, pixXDev = -1, pixYDev = -1, ksiDev = -1;
        var ok = Geometry.GetPixelShape(ellipses, ref pixX, ref pixY, ref ksi, ref pixXDev, ref pixYDev, ref ksiDev, true);
        return (ok, pixX, pixY, ksi, pixXDev, pixYDev, ksiDev);
    }

    /// <summary>平行な 2 直線 (x + y)² = 1 の上の 6 点 (三角関数を通さずに座標を入れる)。正規化した係数は (a, b, c) = (1, 2, 1) で、4ac − b² がちょうど 0。
    /// C が無限大で PixY/C = 0 と有限になるので、GetPixelShape は判別式の検査で除く (codex2 の N2-80 の案)</summary>
    private static EllipseParameter ParallelLines()
    {
        var e = new EllipseParameter { millimeterCalc = 1 };
        e.points = [new(1, 0), new(-1, 0), new(0, 1), new(0, -1), new(1, -2), new(-1, 2)];
        return e;
    }

    /// <summary>使えない楕円の見本: 点が 5 個未満・全点が原点 (係数が null)・双曲線・millimeterCalc = 0・平行な 2 直線 (係数はあるが楕円を表さない)</summary>
    private static EllipseParameter[] Unusable() => [Ellipse(4, 10, 11, 10.5), Ellipse(8, 0, 0, 10.5), Hyperbola(10.5), Ellipse(12, 10, 11, 0), ParallelLines()];

    /// <summary>使えない楕円は除き、残りの楕円だけで求める (以前は係数が null で NRE、双曲線などは NaN が平均に混ざった)</summary>
    [Fact]
    public void PixelShape_SkipsUnusableEllipses()
    {
        var u = Unusable();
        foreach (var e in u) e.SetCoeff();
        Assert.Null(u[0].Coeff); // 前提: 点が足りない・全点が原点は係数が求まらない
        Assert.Null(u[1].Coeff);
        Assert.True(u[2].Coeff is { } h && 4 * h[0] * h[2] - h[1] * h[1] < 0); // 前提: 双曲線の係数は求まる
        Assert.NotNull(u[3].Coeff);
        Assert.True(u[4].Coeff is { } p && 4 * p[0] * p[2] - p[1] * p[1] == 0 && p[0] > 0); // 前提: 平行な 2 直線は 4ac − b² がちょうど 0 (正規化の前でも 0)

        var expected = Shape(Ellipse(12, 10, 11, 10.5), Ellipse(12, 20, 22, 21));
        Assert.True(expected.Ok);
        Assert.True(expected.PixY < expected.PixX); // y に伸びて見える楕円 → y の画素を大きく見積もっていた (正しい y の画素は小さい)
        var actual = Shape([u[0], Ellipse(12, 10, 11, 10.5), u[1], u[2], Ellipse(12, 20, 22, 21), u[3], u[4]]);
        Assert.True(actual.Ok);
        Assert.Equal(expected.PixX, actual.PixX, 1e-12);
        Assert.Equal(expected.PixY, actual.PixY, 1e-12);
        Assert.Equal(expected.Ksi, actual.Ksi, 1e-12);
        Assert.Equal(expected.PixXDev, actual.PixXDev, 1e-12);
        Assert.Equal(expected.KsiDev, actual.KsiDev, 1e-12);
    }

    /// <summary>使える楕円が 1 つだけなら、値はその楕円から求め、偏差 (標本の偏差) は NaN</summary>
    [Fact]
    public void PixelShape_WithOneUsableEllipse_HasNoDeviation()
    {
        var one = Shape([Ellipse(12, 10, 11, 10.5), .. Unusable()]);
        Assert.True(one.Ok);
        Assert.True(double.IsFinite(one.PixX) && double.IsFinite(one.PixY) && double.IsFinite(one.Ksi));
        Assert.Equal(Shape(Ellipse(12, 10, 11, 10.5)).PixY, one.PixY, 1e-12);
        Assert.True(double.IsNaN(one.PixXDev) && double.IsNaN(one.PixYDev) && double.IsNaN(one.KsiDev));
    }

    /// <summary>使える楕円が 1 つも無ければ false で、値は変えない (以前は NRE。楕円が 0 個なら Average の例外)</summary>
    [Fact]
    public void PixelShape_WithoutUsableEllipses_ReturnsFalseAndKeepsTheValues()
    {
        foreach (var ellipses in new[] { Unusable(), Array.Empty<EllipseParameter>() })
            Assert.Equal((false, 0.1, 0.1, 0.0, -1.0, -1.0, -1.0), Shape(ellipses));
    }
    #endregion

    #region Dsf の無い原子
    /// <summary>new Atoms() の原子は、B 型・等方・B = 0 の温度因子を持ち、B が未設定の席と判定される。
    /// 利用側 (null 許容が無効) が null を入れた原子も、既定値で複製できる</summary>
    [Fact]
    public void NewAtoms_HaveIsotropicZeroB()
    {
        var a = new Atoms();
        Assert.NotNull(a.Dsf);
        Assert.True(a.Dsf.UseIso);
        Assert.Equal(DiffuseScatteringFactor.Type.B, a.Dsf.OriginalType);
        Assert.Equal(0, a.Dsf.BisoEffective);
        Assert.True(DiffuseScatteringFactor.IsMissing(a.Dsf));
        Assert.NotSame(a.Dsf, ((Atoms)a.Clone()).Dsf);

        a.Dsf = null;
        Assert.True(((Atoms)a.Clone()).Dsf is { UseIso: true, BisoEffective: 0 });
    }

    private static Crystal GaAs()
    {
        var c = ConvertCrystalData.ConvertFromCifText(CbedSymmetryTests.GaAsCif).ToCrystal();
        Assert.Equal(2, c.Atoms.Length);
        return c;
    }

    /// <summary>結晶リストを XML に保存し、edit で本文を書き換えてから読み戻す</summary>
    private static Crystal SaveAndLoad(Crystal c, Func<string, string> edit)
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_dsf_{Guid.NewGuid():N}.xml");
        try
        {
            Assert.True(ConvertCrystalData.SaveCrystalListXml([c], path));
            File.WriteAllText(path, edit(File.ReadAllText(path)));
            return ConvertCrystalData.ConvertToCrystalList(path).Single();
        }
        finally { File.Delete(path); }
    }

    /// <summary>Dsf の要素が無い原子を XML から読んでも、構造因子・CIF の書き出し・Crystal2 への変換・菊池のハッシュが落ちない (以前はどれも NRE)。
    /// 結果は B = 0 を明示した結晶と同じ</summary>
    [Fact]
    public void CrystalListWithoutDsf_LoadsAsZeroB()
    {
        var c = GaAs();
        foreach (var a in c.Atoms)
            a.Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, 0, 0, new double[6], new double[6], c.CellValue);
        c.NotifyStructureChanged();

        var loaded = SaveAndLoad(c, xml =>
        {
            var stripped = Regex.Replace(xml, @"\s*<Dsf\b[^>]*?(/>|>.*?</Dsf>)", "", RegexOptions.Singleline);
            Assert.Contains("<Dsf", xml);
            Assert.DoesNotContain("<Dsf", stripped);
            return stripped;
        });
        Assert.Equal(c.Atoms.Length, loaded.Atoms.Length);
        Assert.All(loaded.Atoms, a => Assert.True(a.Dsf is { UseIso: true, BisoEffective: 0 }));

        foreach (var wave in new[] { WaveSource.Xray, WaveSource.Electron, WaveSource.Neutron })
            foreach (var hkl in new[] { (1, 1, 1), (2, 0, 0), (2, 2, 0) })
            {
                Complex e = c.GetStructureFactor(wave, hkl), f = loaded.GetStructureFactor(wave, hkl);
                Assert.True(Complex.Abs(e - f) <= 1e-12 * Math.Max(1, Complex.Abs(e)), $"{wave} {hkl}: {e} vs {f}");
            }
        Assert.Contains("_atom_site_label", ConvertCrystalData.ConvertToCIF(loaded));
        Assert.Equal(c.Atoms.Length, loaded.ToCrystal2().atoms.Count);
        Assert.Equal(KikuchiPotentialSnapshot.ComputeCrystalHash(c), KikuchiPotentialSnapshot.ComputeCrystalHash(loaded));
    }

    /// <summary>Dsf の要素がある原子は、既定値 (等方) の実体を使い回さずに読む: UseIso を省いた異方性の値と、空の &lt;Dsf /&gt; (既定の構築子 = 異方性・成分 0) は異方性のまま</summary>
    [Fact]
    public void CrystalList_KeepsAnisotropicAndEmptyDsf()
    {
        var c = GaAs();
        c.Atoms[0].Dsf = new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, false, 0, 0, [0.004, 0.004, 0.004, 0, 0, 0], new double[6], c.CellValue);
        c.Atoms[1].Dsf = new DiffuseScatteringFactor();
        c.NotifyStructureChanged();

        var loaded = SaveAndLoad(c, xml =>
        {
            Assert.Contains("<Dsf />", xml);
            Assert.DoesNotContain("<UseIso>", xml); // 異方性の UseIso (= false) は保存されない
            return xml;
        });
        Assert.False(loaded.Atoms[0].Dsf.UseIso);
        Assert.Equal(0.004, loaded.Atoms[0].Dsf.Aniso11);
        Assert.Equal(0.004, loaded.Atoms[0].Dsf.Aniso33);
        Assert.False(loaded.Atoms[1].Dsf.UseIso);
        Assert.True(loaded.Atoms[1].Dsf.IsZero);
    }
    #endregion
}
