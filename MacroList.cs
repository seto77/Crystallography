using System.Collections.Generic;
using System.Linq;

namespace Crystallography;

/// <summary>261220Cl 追加: アプリに保存するマクロの一覧 (名前と本文) の処理。画面 (Crystallography.Controls の FormMacro) に依存しない部分</summary>
public static class MacroList
{
    /// <summary>261220Cl 追加: 同じアプリを 2 つ以上開いているとき、後から保存するほうが、ほかで保存したマクロを消したり、ほかで削除したマクロを戻したりしないように、
    /// 自分がした変更 (追加・編集・削除) だけを、いま保存されている一覧に加える。同じマクロを両方で変えたときは、自分のものを元の名前で残し、ほかのものを「名前 (2)」として残す</summary>
    /// <param name="loaded">自分が前に読んだ (保存した) ときの一覧</param>
    /// <param name="mine">自分のいまの一覧</param>
    /// <param name="stored">いま保存されている一覧</param>
    public static List<KeyValuePair<string, string>> Merge(IReadOnlyCollection<KeyValuePair<string, string>> loaded, IReadOnlyCollection<KeyValuePair<string, string>> mine, IReadOnlyCollection<KeyValuePair<string, string>> stored)
    {
        if (mine.SequenceEqual(loaded)) return [.. stored];
        if (stored.SequenceEqual(loaded)) return [.. mine];

        // 同じ名前のマクロが 2 つ以上あってもよいので、(名前, その名前の何番目か) で対応させる
        static List<((string Name, int Number) Key, string Body)> numbered(IEnumerable<KeyValuePair<string, string>> list)
        {
            var count = new Dictionary<string, int>();
            return [.. list.Select(m => ((m.Key, count[m.Key] = count.GetValueOrDefault(m.Key) + 1), m.Value))];
        }
        var (old, my) = (numbered(loaded).ToDictionary(m => m.Key, m => m.Body), numbered(mine).ToDictionary(m => m.Key, m => m.Body));
        var names = loaded.Concat(mine).Concat(stored).Select(m => m.Key).ToHashSet();
        var result = new List<KeyValuePair<string, string>>();
        var seen = new HashSet<(string, int)>();
        foreach (var (key, body) in numbered(stored))
        {
            seen.Add(key);
            var unchangedThere = old.TryGetValue(key, out var before) && before == body;
            if (!my.TryGetValue(key, out var m)) // 自分の一覧にない: 自分が削除したか、ほかで追加されたか
            {
                if (!unchangedThere) result.Add(new(key.Name, body)); // ほかで追加・編集されたものは残す
            }
            else if (m == body || m == before) result.Add(new(key.Name, body)); // 自分は変えていない
            else
            {
                result.Add(new(key.Name, m));
                if (unchangedThere) continue;
                var n = 2;
                while (!names.Add($"{key.Name} ({n})")) n++;
                result.Add(new($"{key.Name} ({n})", body));
            }
        }
        // 保存されている一覧にないもの: 自分が追加・編集したものは加え、変えていないもの (ほかで削除された) は加えない
        result.AddRange(numbered(mine).Where(m => !seen.Contains(m.Key) && !(old.TryGetValue(m.Key, out var before) && before == m.Body)).Select(m => KeyValuePair.Create(m.Key.Name, m.Body)));
        return result;
    }
}
