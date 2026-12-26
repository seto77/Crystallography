using System.Drawing;
using System.Reflection;
using System.Xml.Serialization;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261226Cl 新規: 結晶リストの XML に保存される項目が、結晶の複製 (new Crystal(元)) に残ること</summary>
public class CrystalCopyTests
{
    /// <summary>P 1 2/m 1 の原点に Si が 1 個の結晶</summary>
    private static Crystal Monoclinic()
    {
        const int series = 57;
        var cell = (0.5, 0.6, 0.7, Math.PI / 2, 1.7, Math.PI / 2);
        return new(cell, null, series, "Test", Color.Gray, Matrix3D.Identity,
            [new("Si", 14, 0, 0, null, series, new Vector3DBase(0, 0, 0), 1, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.U, false, 0, 0, [1.0e-4, 1.2e-4, 1.4e-4, 0, 0, 0], new double[6], cell))], (null, "", null, ""), []);
    }

    private static string Xml(Crystal crystal)
    {
        var writer = new StringWriter();
        new XmlSerializer(typeof(Crystal[])).Serialize(writer, new[] { crystal });
        return writer.ToString();
    }

    /// <summary>保存される数・文字・真偽の項目を 1 つずつ変えて、複製に残るかを見る。id は多結晶の画面が振り直す番号なので除く</summary>
    [Fact]
    public void TheCopyKeepsEverySavedNumberTextAndFlag()
    {
        var (names, lost) = (new HashSet<string>(), new List<string>());
        foreach (var member in typeof(Crystal).GetMembers(BindingFlags.Public | BindingFlags.Instance))
        {
            if (member is not (FieldInfo or PropertyInfo { CanWrite: true, SetMethod.IsPublic: true }) || member.IsDefined(typeof(XmlIgnoreAttribute)) || member.Name == nameof(Crystal.id)) continue;
            var type = (member as FieldInfo)?.FieldType ?? ((PropertyInfo)member).PropertyType;
            object value = type == typeof(double) ? 0.123 : type == typeof(int) ? 3 : type == typeof(bool) ? true : type == typeof(string) ? "abc" : null;
            if (value is null) continue; // 配列と部品
            var source = Monoclinic();
            if (member is FieldInfo field) field.SetValue(source, value);
            else ((PropertyInfo)member).SetValue(source, value);
            if (Xml(source) != Xml(new Crystal(source))) lost.Add(member.Name);
            names.Add(member.Name);
        }
        Assert.Superset(new HashSet<string> { nameof(Crystal.A), nameof(Crystal.Argb), nameof(Crystal.Journal), nameof(Crystal.JournalYear), nameof(Crystal.GrainSize), nameof(Crystal.SubDivision), nameof(Crystal.DoesUseEOS) }, names);
        Assert.True(lost.Count == 0, $"複製に残らない項目: {string.Join(", ", lost)}");
    }
}
