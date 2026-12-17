using System.Windows.Forms;
using Microsoft.Win32;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261217Cl 新規: <see cref="NullSuspectFixMediumTests"/> のうち、WinForms・レジストリに触れる試験。
/// この試験プロジェクトは Linux でも組んで走らせるので、このファイルは Windows でだけ組む (csproj の Compile Remove)</summary>
public class NullSuspectFixMediumWindowsTests
{
    /// <summary>N2-24: フォームに属していない Control は読み書きしない (以前は try の外で NRE)</summary>
    [Fact]
    public void Reg_DetachedControl_IsSkipped()
    {
        var name = $@"Software\Crystallography.Tests\{Guid.NewGuid():N}";
        using (var key = Registry.CurrentUser.CreateSubKey(name))
            try
            {
                using var box = new TextBox { Name = "box", Text = "abc" };
                Reg.RW<string>(key, Reg.Mode.Write, box, nameof(TextBox.Text));
                Reg.RW<string>(key, Reg.Mode.Read, box, nameof(TextBox.Text));
                Assert.Equal(0, key.ValueCount);
                Assert.Equal("abc", box.Text);
            }
            finally { Registry.CurrentUser.DeleteSubKeyTree(name, false); }
    }

    /// <summary>N2-27: Form 以外の Control・ToolStripItem に直接呼んでも落ちない (当てる資源が無いので何もしない)。以前は NRE</summary>
    [Fact]
    public void Language_ChangeOnControlOrItem_DoesNothing()
    {
        using var button = new Button { Name = "button", Text = "abc" };
        Language.Change(button);
        Assert.Equal("abc", button.Text);
        using var item = new ToolStripMenuItem { Text = "item" };
        Language.Change(item);
        Assert.Equal("item", item.Text);
    }
}
