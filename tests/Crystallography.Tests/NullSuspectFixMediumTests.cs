using System.IO;
using System.Numerics;
using System.Reflection;
using MathNet.Numerics.LinearAlgebra.Double;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: null 許容の作業で見つけた不具合の疑いのうち、優先度 中の直しを確かめる
/// (.project-guidance/reports/nullable_261217/bug_suspects.md)。番号は査読の答えのもの (N2-16 など)。
/// WinForms・レジストリに触れる試験は <see cref="NullSuspectFixMediumWindowsTests"/> (Windows でだけ組む)</summary>
public class NullSuspectFixMediumTests
{
    private static Crystal GaAs() => ConvertCrystalData.ConvertFromCifText(CbedSymmetryTests.GaAsCif).ToCrystal();

    #region N2-16・N2-17: Crystal2 (データベース・クリップボードの形)
    /// <summary>N2-16: Atoms2 の占有率・B に null を入れても落ちず、「未設定」(null) として持つ。以前は ToBytes の Trim で NRE</summary>
    [Fact]
    public void Atoms2_AcceptsNullOccupancyAndB()
    {
        var a = new Atoms2 { OccText = "0.5", IsoText = "0.25" };
        a.OccText = null;
        a.IsoText = null;
        Assert.Null(a.OccText);
        Assert.Null(a.IsoText);
    }

    private static Crystal2 Copy(Crystal2 c) => Crystal2.Deserialize(Crystal2.Serialize(c));

    /// <summary>N2-17・N2-82: 占有率・B・ラベル・名前・著者・節・異方性の無いレコードも読める。占有率の無い原子は 1 (CIF・AMC の省略と同じ)、
    /// B の無い原子は値の無い印 ("" = B の欠測) と同じ。密度・構造因子は有限で、占有率 1 を明示したレコードと同じ</summary>
    [Fact]
    public void Crystal2_WithoutOptionalFields_IsRead()
    {
        var c2 = Crystal2.FromCrystal(GaAs());
        var explicitOne = Copy(c2);
        explicitOne.atoms[0].OccText = "1";
        explicitOne.atoms[0].IsoText = "";
        var missing = Copy(c2);
        missing.atoms[0].OccText = null;
        missing.atoms[0].IsoText = null;
        missing.atoms[0].Label = null;
        missing.atoms[1].AnisoTexts = [];
        missing.name = missing.auth = missing.sect = null;

        Crystal expected = Crystal2.GetCrystal(explicitOne), actual = Crystal2.GetCrystal(missing);
        Assert.Equal(2, actual.Atoms.Length);
        Assert.Equal(1.0, actual.Atoms[0].Occ);
        Assert.True(double.IsNaN(actual.Atoms[0].Dsf.Iso)); // B の欠測
        Assert.Equal(expected.Atoms[0].Dsf.Iso, actual.Atoms[0].Dsf.Iso);
        Assert.Equal(expected.Atoms[1].Occ, actual.Atoms[1].Occ);
        Assert.Equal("", actual.Atoms[0].Label);
        Assert.Equal("", actual.Name);
        Assert.True(double.IsFinite(actual.Density) && actual.Density > 0);
        Assert.Equal(expected.Density, actual.Density);
        foreach (var wave in new[] { WaveSource.Xray, WaveSource.Electron })
        {
            Complex e = expected.GetStructureFactor(wave, (1, 1, 1)), f = actual.GetStructureFactor(wave, (1, 1, 1));
            Assert.True(double.IsFinite(f.Real) && double.IsFinite(f.Imaginary));
            Assert.Equal(e, f);
        }
    }

    /// <summary>N2-17: 格子定数・原子の座標の無いレコードは InvalidDataException (以前は ArgumentNullException・NRE)</summary>
    [Fact]
    public void Crystal2_WithoutCellOrPosition_ThrowsInvalidData()
    {
        var c2 = Crystal2.FromCrystal(GaAs());
        var noCell = Copy(c2);
        noCell.CellTexts = null;
        Assert.Throws<InvalidDataException>(() => Crystal2.GetCrystal(noCell));
        Assert.Throws<InvalidDataException>(() => noCell.CellOnlyValue);
        Assert.Throws<InvalidDataException>(() => noCell.CellOnlyValueFloat);

        var shortCell = Copy(c2);
        shortCell.CellTexts = ["5.65", "5.65", "5.65"];
        Assert.Throws<InvalidDataException>(() => Crystal2.GetCrystal(shortCell));

        var noPosition = Copy(c2);
        noPosition.atoms[1].PositionTexts = null;
        Assert.Throws<InvalidDataException>(() => Crystal2.GetCrystal(noPosition));

        // N2-83: 保存された配列の内側が null・異方性が 6 つに足りない (以前は getter の NRE・構築子の添字の例外)
        var innerNull = Copy(c2);
        var field = typeof(Atoms2).GetField("positionBytes", BindingFlags.NonPublic | BindingFlags.Instance);
        var bytes = (byte[][])field.GetValue(innerNull.atoms[1]);
        bytes[1] = null;
        Assert.Throws<InvalidDataException>(() => Crystal2.GetCrystal(innerNull));

        var shortAniso = Copy(c2);
        shortAniso.atoms[1].AnisoTexts = ["0.1", "0.1"];
        Assert.Throws<InvalidDataException>(() => Crystal2.GetCrystal(shortAniso));
    }
    #endregion

    #region N2-19: strHKL の無い面
    /// <summary>N2-19: strHKL の無い面 (直接作った面) の強度は、同じ h k l の "h k l" を持つ面と同じ。以前は NRE</summary>
    [Fact]
    public void PeakIntensity_PlaneWithoutHklText_IsComputedFromIndices()
    {
        var c = GaAs();
        var d = 1 / (c.A_Star + c.B_Star + c.C_Star).Length;
        c.Plane = [new Plane { h = 1, k = 1, l = 1, d = d, Multi = [8] }, new Plane { h = 1, k = 1, l = 1, d = d, Multi = [8], strHKL = "1 1 1" }];
        c.SetPeakIntensity(WaveSource.Xray, WaveColor.Monochrome, 0.154, null);
        Assert.True(c.Plane[1].RawIntensity > 0);
        Assert.Equal(c.Plane[1].RawIntensity, c.Plane[0].RawIntensity);
        Assert.Single(c.Plane[0].F);
    }
    #endregion

    #region N2-21: TIFF
    /// <summary>N2-21: 位置の表 (StripOffsets) はあるが長さの表 (StripByteCounts) の無い TIFF は EndOfStreamException。以前は NRE</summary>
    [Fact]
    public void Tiff_WithoutStripByteCounts_IsDamaged()
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_nostrip_{Guid.NewGuid():N}.tif");
        try
        {
            using (var w = new BinaryWriter(File.Create(path)))
            {
                void Tag(ushort id, ushort type, int count, int value) { w.Write(id); w.Write(type); w.Write(count); w.Write(value); }
                const ushort tags = 7;
                int pixelOffset = 8 + 2 + tags * 12 + 4;
                w.Write((ushort)0x4949); w.Write((ushort)42); w.Write(8); w.Write(tags);
                Tag(256, 4, 1, 2); Tag(257, 4, 1, 1); Tag(258, 3, 1, 32); Tag(259, 3, 1, 1);
                Tag(273, 4, 1, pixelOffset); Tag(278, 4, 1, 1); Tag(339, 3, 1, 3); // 279 (StripByteCounts) を置かない
                w.Write(0);
                w.Write(1f); w.Write(2f);
            }
            Assert.Throws<EndOfStreamException>(() => new Tiff.Loader(path));
        }
        finally { File.Delete(path); }
    }

    /// <summary>N2-85: 長さの表が無く、説明 (タグ 270) が PF の形でない (短い) TIFF も EndOfStreamException。以前は PF の欄を読んで ArgumentOutOfRangeException</summary>
    [Fact]
    public void Tiff_WithShortDescriptionAndNoStripByteCounts_IsDamaged()
    {
        var path = Path.Combine(Path.GetTempPath(), $"recipro_shortdesc_{Guid.NewGuid():N}.tif");
        try
        {
            using (var w = new BinaryWriter(File.Create(path)))
            {
                void Tag(ushort id, ushort type, int count, int value) { w.Write(id); w.Write(type); w.Write(count); w.Write(value); }
                const ushort tags = 8;
                int pixelOffset = 8 + 2 + tags * 12 + 4;
                w.Write((ushort)0x4949); w.Write((ushort)42); w.Write(8); w.Write(tags);
                Tag(256, 4, 1, 2); Tag(257, 4, 1, 1); Tag(258, 3, 1, 32); Tag(259, 3, 1, 1);
                Tag(270, 2, 4, 'a' | 'b' << 8 | 'c' << 16); // 説明 "abc" (4 バイトに収まるので値の欄に置く)
                Tag(273, 4, 1, pixelOffset); Tag(278, 4, 1, 1); Tag(339, 3, 1, 3); // 279 (StripByteCounts) を置かない
                w.Write(0);
                w.Write(1f); w.Write(2f);
            }
            Assert.Throws<EndOfStreamException>(() => new Tiff.Loader(path));
        }
        finally { File.Delete(path); }
    }
    #endregion

    #region N2-25: Geometry.Enclosed
    /// <summary>N2-25: 面が 250 以上で、切り取られて消える面 (平行で外側の面) があっても閉じた立体と判定する。以前は NRE。
    /// 立方体 (|x|, |y|, |z| ≤ 1) の 6 面の前に、x ≥ −1 − k の余分な面を 250 枚置く</summary>
    [Fact]
    public void Enclosed_WithManyRedundantPlanes_IsTrue()
    {
        var bounds = new List<double[]>();
        for (int k = 1; k <= 250; k++)
            bounds.Add([1, 0, 0, 1 + k]);
        bounds.AddRange([[1, 0, 0, 1], [-1, 0, 0, 1], [0, 1, 0, 1], [0, -1, 0, 1], [0, 0, 1, 1], [0, 0, -1, 1]]);
        Assert.Null(Geometry.GetClippedPolygon(0, [.. bounds])); // 消える面 (この試験の前提)
        Assert.True(Geometry.Enclosed([.. bounds]));
    }
    #endregion

    #region N2-30: Molecule(0)
    /// <summary>N2-30: 元素の無い分子 (new Molecule(0)) は空の元素リストを持ち、Contain・Compound.AddMolecule が落ちない。以前は NRE</summary>
    [Fact]
    public void EmptyMolecule_HasNoElements()
    {
        var empty = new Molecule(0);
        Assert.Empty(empty.Elements);
        Assert.Equal(-1, empty.Contain(26));
        Assert.Empty(new Molecule().Elements);

        var compound = new Compound("test");
        compound.AddMolecule(new Molecule("FeO", 0, 0.5, 0.5), false, false);
        compound.AddMolecule(empty, false, false);
        Assert.Equal(2, compound.Molecules.Count);
        Assert.Equal(new[] { 26, 8 }, compound.Elements.Select(e => e.Z).OrderDescending());
    }

    /// <summary>N2-84: 重量比のモードで空の分子が混ざっても、ほかの分子のモル比を求め直す (以前は 0/0 の NaN で合計が NaN になり、FeO の古い比が残った)。
    /// FeO・MgO を重量比 1 : 1 で入れたモル比は、空の分子が無いときと同じ</summary>
    [Fact]
    public void EmptyMolecule_IsIgnoredInWeightMode()
    {
        static Compound Make(bool withEmpty)
        {
            var c = new Compound("test") { WeightMode = true };
            c.AddMolecule(new Molecule("FeO", 0, 0.5, 0.9), false, false);
            if (withEmpty) c.AddMolecule(new Molecule(0), false, false);
            c.AddMolecule(new Molecule("MgO", 0, 0.5, 0.9), false, false);
            return c;
        }
        Compound with = Make(true), without = Make(false);
        var feo = with.Molecules[0].MolarAbundance;
        var mgo = with.Molecules[2].MolarAbundance;
        Assert.Equal(0, with.Molecules[1].MolarAbundance);
        Assert.Equal(without.Molecules[0].MolarAbundance, feo, 12);
        Assert.Equal(without.Molecules[1].MolarAbundance, mgo, 12);
        Assert.Equal(1, feo + mgo, 12);
        Assert.True(mgo > feo); // MgO の方が軽いので、同じ重量ならモル数が多い
    }
    #endregion

    #region N2-31: Elasticity
    /// <summary>N2-31: 特異な剛性行列 (コンプライアンスが無い) では、どの式も GetStrainTriclinic と同じく歪み 0。以前は 3 つの式が NRE</summary>
    [Fact]
    public void Elasticity_WithoutCompliance_GivesZeroStrain()
    {
        var e = new Elasticity(new DenseMatrix(6, 6), Elasticity.Mode.Stiffness);
        Assert.Null(e.Compliance);
        var stress = new Matrix3D(1, 0.2, 0.3, 0.2, 2, 0.4, 0.3, 0.4, 3);
        foreach (var strain in new[] { e.GetStrainTriclinic(stress), e.GetStrainTrigonal(stress), e.GetStrainOrthorhombic(stress), e.GetStrainCubic(stress) })
            Assert.Equal(new double[9], strain.ToArrayRowMajorOrder());
    }
    #endregion

    #region N2-41: ElementName の無い原子
    /// <summary>N2-41: ElementName の無い原子 (new Atoms()) を足しても組成の計算・結合の設定が落ちない。元素記号の無い原子 (原子番号 0) は組成に入れない。
    /// 以前は ElementName の NRE</summary>
    [Fact]
    public void AtomWithoutElementName_IsSkippedInFormula()
    {
        var c = GaAs();
        var formula = c.ChemicalFormulaSum;
        var density = c.Density;
        Assert.True(c.AddAtoms(new Atoms()));
        Assert.Equal(formula, c.ChemicalFormulaSum);
        Assert.Equal(density, c.Density);
        ConvertCrystalData.SetOpenGL_property(c);
        Assert.NotNull(c.Bonds);

        // N2-86: 組成に数える原子が無くなったら (元素記号の無い原子だけ)、前の組成・密度を残さない
        c.Atoms = [c.Atoms[^1]];
        c.GetFormulaAndDensity();
        Assert.Equal("", c.ChemicalFormulaSum);
        Assert.Equal(0, c.Density);
        Assert.Equal(0, c.WeightPerFormula);
        Assert.Equal(0, c.ChemicalFormulaZ);
    }
    #endregion
}
