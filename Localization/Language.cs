// 261217Cl 変更: null 許容の注釈
using System.ComponentModel;
using System.Threading;
using System.Windows.Forms;

namespace Crystallography;

public enum Languages { English, Japanese };

public static class Language
{
    public static void Change(object obj, ComponentResourceManager? resources = null)
    {
        if (obj is Form form)
        {
            var form_resources = new ComponentResourceManager(form.GetType());
            form_resources.ApplyResources(form, "$this", Thread.CurrentThread.CurrentUICulture);
            foreach (var fm in form.OwnedForms) { Change(fm, form_resources); }
            foreach (var fm in form.MdiChildren) { Change(fm, form_resources); }
            foreach (var c in form.Controls) { Change(c, form_resources); }
        }
        else if (resources == null) // 261217Cl 追加 (N2-27): Form 以外に直接呼ぶと resources が無く NRE だった。当てる資源が無いので何もしない
            return;
        else if (obj is ToolStripItem item)
        {
            //resources!.ApplyResources(item, item.Name!, Thread.CurrentThread.CurrentUICulture); // 261217Cl 変更前
            if (!string.IsNullOrEmpty(item.Name)) // 261217Cl 変更 (N2-27): 名前の無い項目には当てない (ApplyResources は null の名前で ArgumentNullException)
                resources.ApplyResources(item, item.Name, Thread.CurrentThread.CurrentUICulture);
            if (item is ToolStripDropDownItem dditem)
                foreach (ToolStripItem tsi in dditem.DropDownItems) { Change(tsi, resources); }
        }
        else if (obj is Control ctrl)
        {
            //resources!.ApplyResources(ctrl, ctrl.Name, Thread.CurrentThread.CurrentUICulture); // 261217Cl 変更前
            resources.ApplyResources(ctrl, ctrl.Name, Thread.CurrentThread.CurrentUICulture); // 261217Cl 変更 (N2-27): null は上で返した
            foreach (Control c in ctrl.Controls) { Change(c, resources); }
            if (ctrl is ToolStrip ts)
                foreach (ToolStripItem tsi in ts.Items) { Change(tsi, resources); }
        }
    }
}