using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Crystallography;

/// <summary>261220Cl 追加: マクロの先頭の「# mcp」の行 (MCP の AI クライアントに見せる説明・引数・出力の扱い)。マクロの実行 (FormMacro)・登録の窓・MCP の道具が同じ読み方をする
/// <code>
/// # mcp: 説明 (複数行に分けてよい)
/// # mcp-arg: 名前 型 既定値 説明      … 型は number・integer・boolean・string、既定値は JSON の値、説明は省ける。マクロの中では mcp_args["名前"]
/// # mcp-return: output                … print の出力を AI に返す
/// </code>
/// 最初の文より前の行だけを読む。ここに書いてあるだけでは AI から実行できない (実行の許可は利用者が登録の窓で与える)</summary>
public sealed partial class MacroHeader
{
    /// <summary>引数 1 つ。Default はマクロに渡す値、DefaultJson は書いてあったとおりの JSON</summary>
    public sealed record Argument(string Name, string Type, object Default, string DefaultJson, string Description);

    /// <summary>「# mcp:」の説明。この行が無ければ null (AI に見せる候補でない)</summary>
    public string? Description { get; private set; }
    public List<Argument> Arguments { get; } = [];
    /// <summary>print の出力を AI に返すと書いてあるか</summary>
    public bool ReturnsOutput { get; private set; }
    /// <summary>書き方の誤り (最初の 1 つ、行番号つき)。無ければ null</summary>
    public string? Error { get; private set; }

    /// <summary>文字列の引数の長さの上限</summary>
    public const int MaxStringLength = 4000;

    [GeneratedRegex(@"^#\s*mcp(-[a-z]+)?\s*:\s*(.*)$", RegexOptions.CultureInvariant)]
    private static partial Regex HeaderLine();
    /// <summary>コロンを忘れた行 (普通のコメントとして黙って無視すると、引数や出力の宣言が効かない理由が分からない)</summary>
    [GeneratedRegex(@"^#\s*mcp-(arg|return)s?(\s+[^:\s]|\s*$)", RegexOptions.CultureInvariant)]
    private static partial Regex MissingColon();
    [GeneratedRegex(@"^([A-Za-z_][A-Za-z0-9_]{0,39})\s+([a-z]+)\s+(.+)$", RegexOptions.CultureInvariant)]
    private static partial Regex ArgumentLine();

    public static MacroHeader Parse(string body)
    {
        var h = new MacroHeader();
        int n = 0;
        var top = true; // まだ最初の文の前か
        var quoted = false; // 三重引用符の文字列の中か (その中の「# mcp」は宣言の書き誤りでない)
        foreach (var span in body.AsSpan().EnumerateLines())
        {
            n++;
            var line = span.Trim().ToString();
            if (line.Length == 0) continue;
            if (line[0] != '#' || quoted)
            {
                top = false;
                if ((line.Split("\"\"\"").Length + line.Split("'''").Length) % 2 == 1) quoted = !quoted;
                continue;
            }
            var m = HeaderLine().Match(line);
            if (!m.Success && !(top && MissingColon().IsMatch(line))) continue;
            var error = !m.Success ? "a colon is needed, as in '# mcp-arg:' and '# mcp-return:'."
                : top ? h.Add(m.Groups[1].Value, m.Groups[2].Value.Trim()) : "'# mcp' lines must come before the first statement of the macro.";
            if (error == null) continue;
            h.Error = $"Line {n}: {error}";
            break;
        }
        if (h.Error == null && h.Description == null && (h.Arguments.Count > 0 || h.ReturnsOutput))
            h.Error = "A line '# mcp: description' is needed.";
        return h;
    }

    /// <summary>1 行を読む。誤りがあればその文を返す</summary>
    string? Add(string kind, string value)
    {
        switch (kind)
        {
            case "":
                if (value.Length == 0) return "the description is empty.";
                Description = Description == null ? value : Description + " " + value;
                return Description.Length <= 1000 ? null : "the description is longer than 1000 characters.";
            case "-return":
                if (value != "output") return "'# mcp-return:' takes only 'output'.";
                ReturnsOutput = true;
                return null;
            case "-arg":
                const string usage = "'# mcp-arg:' takes a name, a type (number, integer, boolean or string), a default value and an optional description, for example: # mcp-arg: voltage_kv number 200 Accelerating voltage in kV";
                var m = ArgumentLine().Match(value);
                if (!m.Success) return usage;
                var (name, type) = (m.Groups[1].Value, m.Groups[2].Value);
                if (Arguments.Any(a => a.Name == name)) return $"the argument '{name}' is declared twice.";
                if (Arguments.Count == 32) return "there are more than 32 arguments.";
                // 既定値は JSON の値を 1 つだけ読み、残りが説明
                var bytes = Encoding.UTF8.GetBytes(m.Groups[3].Value);
                try
                {
                    var reader = new Utf8JsonReader(bytes);
                    using var doc = JsonDocument.ParseValue(ref reader);
                    if (!TryConvert(type, doc.RootElement, out var v, out var expected))
                        return expected.Length == 0 ? usage : $"the default value of '{name}' must be {expected}.";
                    Arguments.Add(new Argument(name, type, v, doc.RootElement.GetRawText(), Encoding.UTF8.GetString(bytes.AsSpan((int)reader.BytesConsumed)).Trim()));
                    return null;
                }
                catch (JsonException) { return $"the default value of '{name}' is not a JSON value (a text needs double quotes: \"text\")."; }
            default:
                return $"'# mcp{kind}:' is not known. Use '# mcp:', '# mcp-arg:' or '# mcp-return:'.";
        }
    }

    /// <summary>JSON の値を、宣言した型のマクロ (Python) の値にする。合わなければ false と、求める値の説明 (型の名前が無いときは空)</summary>
    public static bool TryConvert(string type, JsonElement v, out object value, out string expected)
    {
        (value, expected) = (false, type switch
        {
            "number" => "a finite number", "integer" => "an integer between -2^53 and 2^53", "boolean" => "true or false",
            "string" => $"a valid text of at most {MaxStringLength} characters", _ => ""
        });
        switch (type)
        {
            case "number" when v.ValueKind == JsonValueKind.Number && v.TryGetDouble(out var d) && double.IsFinite(d):
                value = d;
                return true;
            // 3.0 や 1e3 も整数として受ける。double を経ると 2^53 の近くで隣の整数に丸まるので、decimal で読む
            case "integer" when v.ValueKind == JsonValueKind.Number && v.TryGetDecimal(out var m) && m == decimal.Truncate(m) && Math.Abs(m) <= 1L << 53:
                value = Math.Abs(m) <= int.MaxValue ? (object)(int)m : new BigInteger(m); // IronPython の int になる型 (Int64 は .NET の型のまま見える)
                return true;
            case "boolean" when v.ValueKind is JsonValueKind.True or JsonValueKind.False:
                value = v.GetBoolean();
                return true;
            case "string" when v.ValueKind == JsonValueKind.String && Text(v) is { Length: <= MaxStringLength } s:
                value = s;
                return true;
        }
        return false;

        // 対にならないサロゲート ("\ud800") を含む文字列は null
        static string? Text(JsonElement v) { try { return v.GetString(); } catch (InvalidOperationException) { return null; } }
    }
}
