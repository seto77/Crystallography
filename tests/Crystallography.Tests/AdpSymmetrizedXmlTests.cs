using System.Drawing;
using System.Xml.Serialization;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261226Cl 新規: 異方性の値を席の対称で平均し直した印 (Atoms.AdpSymmetrized) が、結晶リストの XML に残ること</summary>
public class AdpSymmetrizedXmlTests
{
    /// <summary>P 1 2/m 1 の原点に Si が 1 個の結晶。席の対称は 2/m なので、U12 と U23 は 0 のはず。u12 = 記録の U12 (nm²)</summary>
    private static Crystal Monoclinic(double u12 = 0)
    {
        const int series = 57;
        var cell = (0.5, 0.6, 0.7, Math.PI / 2, 1.7, Math.PI / 2);
        return new(cell, null, series, "Test", Color.Gray, Matrix3D.Identity,
            [new("Si", 14, 0, 0, null, series, new Vector3DBase(0, 0, 0), 1, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1.0e-4, 1.2e-4, 1.4e-4, u12, 0, 0], new double[6], cell))], (null, "", null, ""), []);
    }

    private static string Xml(Crystal crystal)
    {
        var writer = new StringWriter();
        new XmlSerializer(typeof(Crystal[])).Serialize(writer, new[] { crystal });
        return writer.ToString();
    }

    /// <summary>保存されるのは平均した後の値なので、読み直すだけでは印が立たない</summary>
    [Theory, InlineData(0.0, false), InlineData(0.3e-4, true)]
    public void TheMarkOfAnAveragedRecordSurvivesTheCrystalList(double u12, bool marked)
    {
        var crystal = Monoclinic(u12);
        Assert.Equal((marked, 0.0), (crystal.Atoms[0].AdpSymmetrized, crystal.Atoms[0].Dsf.U12));
        var xml = Xml(crystal);
        Assert.Equal(marked, xml.Contains("AdpSymmetrized")); // 立っていない席では書かない
        var back = ((Crystal[])new XmlSerializer(typeof(Crystal[])).Deserialize(new StringReader(xml)))[0];
        foreach (var atom in back.Atoms) atom.ResetSymmetry(back.SymmetrySeriesNumber);
        Assert.Equal(marked, new Crystal(back).Atoms[0].AdpSymmetrized);
    }
}
