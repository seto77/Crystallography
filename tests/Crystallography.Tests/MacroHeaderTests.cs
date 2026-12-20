using System.Numerics;
using System.Text.Json;
using Crystallography;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261220Cl 追加: マクロの先頭の「# mcp」の行の読み取り</summary>
public class MacroHeaderTests
{
    [Fact]
    public void ReadsDescriptionArgumentsAndReturn()
    {
        var h = MacroHeader.Parse("""
            # A normal comment

            # mcp: Export selected planes
            #mcp:  as a table
            # mcp-arg: voltage_kv number 200 Accelerating voltage in kV
            # mcp-arg: n integer -3 Count
            # mcp-arg: big integer 4294967296 Large
            # mcp-arg: flag boolean true
            # mcp-arg: label string "a \"b\" # 日本\n" Figure label: "quoted"
            # mcp-return: output
            import math
            # mcpx: not a header
            print("# mcp: in a string is not at the beginning of a line")
            """);
        Assert.Null(h.Error);
        Assert.Equal("Export selected planes as a table", h.Description);
        Assert.True(h.ReturnsOutput);
        Assert.Equal(["voltage_kv", "n", "big", "flag", "label"], h.Arguments.Select(a => a.Name));
        Assert.Equal([200.0, -3, new BigInteger(4294967296), true, "a \"b\" # 日本\n"], h.Arguments.Select(a => a.Default));
        Assert.Equal("Accelerating voltage in kV", h.Arguments[0].Description);
        Assert.Equal("", h.Arguments[3].Description);
        Assert.Equal("Figure label: \"quoted\"", h.Arguments[4].Description);
        Assert.Equal("200", h.Arguments[0].DefaultJson);
    }

    [Fact]
    public void MacrosWithoutTheLinesAreNotCandidates()
    {
        foreach (var body in new[] { "", "import math\nprint(1)", "# MCP: upper case is an ordinary comment\nx = 1", "# mcp is mentioned here",
            "text = \"\"\"\n# mcp: inside a string\n# mcp-arg: too\n\"\"\"\nprint(text)", "t = '''\n# mcp: x\n'''" })
        {
            var h = MacroHeader.Parse(body);
            Assert.True(h is { Description: null, Error: null, ReturnsOutput: false, Arguments.Count: 0 }, body);
        }
    }

    [Theory]
    [InlineData("# mcp:", "Line 1")]
    [InlineData("x = 1\n# mcp: too late", "Line 2")]
    [InlineData("# mcp: a\n\nx = 1\r\n# mcp-arg: n integer 1 late", "Line 4")]
    [InlineData("x = '''a'''\ny = \"\"\"\nb\"\"\"\n# mcp: too late", "Line 4")]
    [InlineData("# mcp: a\n# mcp-return: files", "only 'output'")]
    [InlineData("# mcp: a\n# mcp-args: n integer 1", "'# mcp-args:' is not known")]
    [InlineData("# mcp: a\n# mcp-arg: n integer", "takes a name")]
    [InlineData("# mcp: a\n# mcp-arg n integer 1 x", "Line 2: a colon is needed")]
    [InlineData("# mcp: a\n#mcp-return output", "Line 2: a colon is needed")]
    [InlineData("# mcp: a\n# mcp-arg: n float 1 x", "takes a name")]
    [InlineData("# mcp: a\n# mcp-arg: 1n integer 1 x", "takes a name")]
    [InlineData("# mcp: a\n# mcp-arg: n integer 1.5 x", "must be an integer")]
    [InlineData("# mcp: a\n# mcp-arg: n number 1e999 x", "must be a finite number")]
    [InlineData("# mcp: a\n# mcp-arg: n boolean 1 x", "must be true or false")]
    [InlineData("# mcp: a\n# mcp-arg: n string plain text", "not a JSON value")]
    [InlineData("# mcp: a\n# mcp-arg: n string 5 x", "must be a valid text")]
    [InlineData("# mcp: a\n# mcp-arg: n string \"\\ud800\" x", "must be a valid text")]
    [InlineData("# mcp: a\n# mcp-arg: n integer 1\n# mcp-arg: n integer 2", "declared twice")]
    [InlineData("# mcp-arg: n integer 1", "'# mcp: description' is needed")]
    [InlineData("# mcp-return: output", "'# mcp: description' is needed")]
    public void ReportsTheFirstMistake(string body, string expected) => Assert.Contains(expected, MacroHeader.Parse(body).Error);

    [Theory]
    [InlineData("number", "3", true)]
    [InlineData("number", "\"3\"", false)]
    [InlineData("integer", "3.0", true)]
    [InlineData("integer", "3.5", false)]
    [InlineData("integer", "1e300", false)]
    [InlineData("integer", "1e3", true)]
    [InlineData("integer", "9007199254740992", true)]
    [InlineData("integer", "9007199254740993", false)]
    [InlineData("integer", "-9007199254740993", false)]
    [InlineData("integer", "9007199254740991.5", false)]
    [InlineData("boolean", "0", false)]
    [InlineData("string", "null", false)]
    [InlineData("string", "\"\"", true)]
    [InlineData("string", "\"\\ud800\"", false)]
    [InlineData("crystal", "\"x\"", false)]
    public void ConvertsOnlyTheDeclaredType(string type, string json, bool ok) => Assert.Equal(ok, MacroHeader.TryConvert(type, JsonDocument.Parse(json).RootElement, out _, out _));

    [Fact]
    public void TextLengthIsLimited()
    {
        static bool ok(int n) => MacroHeader.TryConvert("string", JsonSerializer.SerializeToElement(new string('x', n)), out _, out _);
        Assert.True(ok(MacroHeader.MaxStringLength));
        Assert.False(ok(MacroHeader.MaxStringLength + 1));
    }
}
