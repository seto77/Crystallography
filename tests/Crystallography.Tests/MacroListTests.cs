using System.Collections.Generic;
using System.Linq;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261220Cl 追加: 保存するマクロの一覧の突き合わせ</summary>
public class MacroListTests
{
    // ReciPro を 2 つ開いていて、片方が先にマクロを保存したとき、後から保存するほうは自分の変更だけを加える 
    [Theory]
    [InlineData("A1 B1", "A1 B1", "B1 C1", "B1 C1")] // 何も変えていない: ほかでの削除・追加のまま
    [InlineData("A1 B1", "A1 B2 C1", "A1 B1", "A1 B2 C1")] // ほかは変わっていない: 自分の一覧のまま
    [InlineData("A1 B1", "A1 B2", "B1", "B2")] // ほかで削除した A は戻らず、自分の編集は入る
    [InlineData("A1 B1", "B1", "A1 B1 C1", "B1 C1")] // 自分が削除、ほかが追加
    [InlineData("A1 B1", "B1 D1", "A2 B1", "A2 B1 D1")] // 自分が削除したものを、ほかが編集していたら残す
    [InlineData("A1", "A2", "B1", "B1 A2")] // ほかが削除したものを、自分が編集していたら残す
    [InlineData("A1 B1", "A2 B1", "A3 B1", "A2 A (2)3 B1")] // 両方が編集: どちらも残す
    [InlineData("", "A1", "A2", "A1 A (2)2")] // 両方が同じ名前で追加
    [InlineData("", "A1 B1", "A1", "A1 B1")] // 両方が同じものを追加
    [InlineData("A1 A2", "A1 A3", "A1 A2 B1", "A1 A3 B1")] // 同じ名前のマクロが 2 つ
    [InlineData("A1 B1", "B1 A1", "A1 B1 C1", "A1 B1 C1")] // 並べ替えだけなら、保存されている順のまま
    [InlineData("A1 A2", "A2", "A1", "")] // 261220Ch: 違う方を削除
    [InlineData("A1 A2", "A1", "A2", "")]
    [InlineData("A1 A2", "A2", "A3 A2", "A3 A2")]
    [InlineData("A1 A2", "A2 A3", "A1 B1", "A3 B1")]
    [InlineData("A1 A2", "A2 A3", "A1 A4", "A2 A3 A (2)4")] // 261220Ch: 2 件とも編集
    [InlineData("A1 A2", "A1 A4", "A2 A3", "A2 A4 A (2)3")]
    public void MergesMacrosOfSeveralWindows(string loaded, string mine, string stored, string expected)
    {
        // "A1" は名前 A・本文 1
        static List<KeyValuePair<string, string>> list(string s) => [.. System.Text.RegularExpressions.Regex.Matches(s, @"([A-Z](?: \(\d\))?)(\d)").Select(m => KeyValuePair.Create(m.Groups[1].Value, m.Groups[2].Value))];
        Assert.Equal(list(expected), MacroList.Merge(list(loaded), list(mine), list(stored)));
    }
}
