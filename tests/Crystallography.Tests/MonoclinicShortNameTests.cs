using System.Reflection;
using Xunit;
using static Crystallography.Tests.SymmetryReference;

namespace Crystallography.Tests;

/// <summary>261226Cl 新規: 単斜晶の短い名前 (P 21/m など) は、どの軸が 90° でないかで設定を決める。CIF と AMC の両方で見る</summary>
public class MonoclinicShortNameTests
{
    [Fact]
    public void AShortMonoclinicNameFollowsTheUniqueAxisOfTheCell()
    {
        var search = typeof(ConvertCrystalData).GetMethod("SearchSGseriesNumberForCIF", BindingFlags.NonPublic | BindingFlags.Static);
        var wrong = new List<string>();
        foreach (var series in Enumerable.Range(1, 530).Where(i => SymmetryStatic.Symmetries[i].CrystalSystemNumber == 2))
        {
            double[] cell = SymmetryStatic.Symmetries[series].MainAxis switch { "a" => [5, 6, 7, 100, 90, 90], "b" => [5, 6, 7, 90, 100, 90], _ => [5, 6, 7, 90, 90, 100] };
            var name = string.Join(" ", Groups[series].HmFull.Split(' ').Where(t => t != "1")); // P 1 2_1/m 1 → P 2_1/m
            void Check(string kind, int got)
            {
                if (got <= 0 || !Groups[series].OpKeys.SetEquals(GeneralPositionKeys(got))) wrong.Add($"{kind} '{name}' ({SymmetryStatic.Symmetries[series].MainAxis} 軸) → {got} ({(got > 0 ? SymmetryStatic.Symmetries[got].SpaceGroupHMStr : "")}), 正しくは {series} ({SymmetryStatic.Symmetries[series].SpaceGroupHMStr})");
            }
            Check("CIF", (int)search.Invoke(null, [name.Replace("_", ""), "", Groups[series].Number, false, cell[3] == 90, cell[4] == 90, cell[5] == 90, null]));
            Check("AMC", ConvertCrystalData.ConvertFromAmc(["Test", "A B", "Journal 1 (2000) 1-2", "Title", "_database_code_amcsd 0000001", $"{string.Join(" ", cell)} {name.Replace(" ", "")}", "atom   x   y   z", "Si   .137   .271   .419"])?.sym ?? -1);
        }
        Assert.True(wrong.Count == 0, $"{wrong.Count} 件\n{string.Join("\n", wrong)}");
    }
}
