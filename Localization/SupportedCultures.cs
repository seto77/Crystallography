using System;
using System.Linq;
using System.Threading;

namespace Crystallography;

// 260617Cl 追加: UI がサポートする言語 (カルチャ) の中央 allow-list。
// 多言語化方針 (.project-guidance/ReciPro/ReciPro_多言語UI保守.md, Phase 0) に基づき、
// 従来 ja/en の二値前提で各所に散っていた判定
//   - Reg.cs のカルチャ復元 (ja で始まれば ja / それ以外 en に潰していた)
//   - FontHelper の UI フォント選択
//   - FormMain の言語メニューのチェック状態と切替
//   - Program.cs / GuiCapture の --capture カルチャ指定
// を、この 1 箇所の配列駆動へ統一する。新言語を増やすときは原則ここへ 1 行足すだけにするのが目的。

/// <summary>UI がサポートする 1 言語 (カルチャ) の定義。</summary>
public sealed class UiCulture
{
    /// <summary>CultureInfo の neutral 名。サテライトアセンブリのフォルダ名にもなる。例 "en" / "ja" / "de" / "zh-Hans"。</summary>
    public string Name { get; }

    /// <summary>言語メニュー等に表示する自言語表記。例 "English" / "日本語" / "Deutsch" / "简体中文"。</summary>
    public string NativeName { get; }

    /// <summary>この言語の UI フォントファミリ。Latin 系は "Segoe UI"、日本語は "Yu Gothic UI"、中国語簡体字は "Microsoft YaHei UI"。</summary>
    public string FontFamily { get; }

    /// <summary>GitHub Pages マニュアルの言語ディレクトリ (neutral 名。例 "en"/"ja"/"de"/"zh-Hans")。
    /// 260623Cl: 全 9 言語のマニュアル(全 40 ページ)が揃ったため各言語が自分のディレクトリを指す。
    /// マニュアル未整備の言語があれば "en" にフォールバックさせる運用 (値そのものがマニュアル整備済みフラグ)。</summary>
    public string HelpCulture { get; }

    /// <summary>UI 翻訳 (resx) が出荷可能な水準まで用意できているか。
    /// false の言語はプラミングだけ先行整備済みで、言語メニューには出さない (翻訳が揃った段階で true にする)。</summary>
    public bool Released { get; }

    public UiCulture(string name, string nativeName, string fontFamily, string helpCulture, bool released)
    {
        Name = name;
        NativeName = nativeName;
        FontFamily = fontFamily;
        HelpCulture = helpCulture;
        Released = released;
    }
}

/// <summary>対応言語の中央定義と、カルチャ名→対応言語の解決。</summary>
public static class SupportedCultures
{
    // Released=false は「プラミングは N 言語対応済だが翻訳 resx 未整備」を意味する。
    // 翻訳が揃ったら Released を true にする (言語メニューは各アプリがこの All から作るので、Designer に項目を足さない) (261230Cl 訂正)。
    public static readonly UiCulture[] All = new UiCulture[]
    {
        new("en",      "English",   "Segoe UI",              "en",      true ),
        new("ja",      "日本語",     "Yu Gothic UI",          "ja",      true ),
        // 260623Cl: HelpCulture を "en" → 各言語コードへ flip。全 9 言語の GitHub Pages マニュアル(全 40 ページ)が揃い
        //   機械ハーネス 40/0・mkdocs --strict 通過・本番 live になったため、F1/Help(WEB) を各言語マニュアルへ向ける。
        //   ko/pt も同日 Released 化(作者判断: 非商用ソフトゆえ完成度が多少低くても公開する方針・prose ネイティブ校閲は継続課題)。
        new("de",      "Deutsch",   "Segoe UI",              "de",      true ), // 260618Cl Released(波A) / 260623Cl HelpCulture "en"→"de"
        new("fr",      "Français",  "Segoe UI",              "fr",      true ), // 260621Cl Released(波A) / 260623Cl HelpCulture "en"→"fr"
        new("es",      "Español",   "Segoe UI",              "es",      true ), // 260621Cl Released(波A) / 260623Cl HelpCulture "en"→"es"
        new("pt",      "Português", "Segoe UI",              "pt",      true ), // 260623Cl Released(作者判断: 非商用ゆえ完成度低めでも公開可・要ネイティブ校閲) / HelpCulture "en"→"pt"
        new("it",      "Italiano",  "Segoe UI",              "it",      true ), // 260617Cl 追加 / 260621Cl Released(波A) / 260623Cl HelpCulture "en"→"it"
        new("ru",      "Русский",   "Segoe UI",              "ru",      true ), // 260617Cl 追加 / 260621Cl Released(波A) / 260623Cl HelpCulture "en"→"ru"
        new("zh-Hans", "简体中文",   "Microsoft YaHei UI",    "zh-Hans", true ), // 260621Cl Released(波B) / 260623Cl HelpCulture "en"→"zh-Hans"
        new("zh-Hant", "繁體中文",   "Microsoft JhengHei UI", "zh-Hant", true ), // 260617Cl 追加 / 260621Cl Released(波B) / 260623Cl HelpCulture "en"→"zh-Hant" (261230Cl 訂正: 「zh-Hans より長い接頭辞」は誤り。長さは同じで、互いに一致しない)
        new("ko",      "한국어",     "Malgun Gothic",         "ko",      true ), // 260617Cl 追加 / 260623Cl Released(作者判断: 非商用ゆえ完成度低めでも公開可・要ネイティブ校閲) / HelpCulture "en"→"ko"
    };

    /// <summary>261111Cl 追加: 接頭辞を照合する順 (名前の長い順。同じ長さは All の順 = 旧 Resolve の OrderByDescending (安定な並べ替え) と同じ並び)。
    /// All より後に書くこと (静的フィールドの初期化子は書いた順に実行される)</summary>
    private static readonly UiCulture[] byNameLengthDesc = [.. All.OrderByDescending(c => c.Name.Length)];

    /// <summary>既定言語 (英語)。未知カルチャはここへ解決する。</summary>
    public static UiCulture Default => All[0];

    /// <summary>
    /// カルチャ名を対応言語へ解決する。完全一致 → 接頭辞一致 (例 "ja-JP"→"ja"、"zh-Hans-CN"→"zh-Hans") → 既定 (en)。
    /// 接頭辞は長い順に評価して "zh-Hans" を "zh" より優先する。
    /// </summary>
    public static UiCulture Resolve(string cultureName)
    {
        if (string.IsNullOrWhiteSpace(cultureName)) return Default;
        var name = cultureName.Trim();

        //var exact = All.FirstOrDefault(c => string.Equals(c.Name, name, StringComparison.OrdinalIgnoreCase)); // 261111Cl 変更前 (6 行)
        //if (exact != null) return exact;
        //
        //foreach (var c in All.OrderByDescending(c => c.Name.Length))
        //    if (name.StartsWith(c.Name, StringComparison.OrdinalIgnoreCase))
        //        return c;
        // 261111Cl 変更: UI の文字列を解決するたびに (Localization.Loc → Current) LINQ と並べ替えをしていたのを、ループと並べ替え済みの表にする (結果は同じ)
        foreach (var c in All)
            if (string.Equals(c.Name, name, StringComparison.OrdinalIgnoreCase))
                return c;

        foreach (var c in byNameLengthDesc)
            //if (name.StartsWith(c.Name, StringComparison.OrdinalIgnoreCase)) // 261230Cl 変更前
            // 261230Cl 変更: 言語名の切れ目 (英数字以外) で終わる一致だけを採る ("jafoo" を日本語、"kok-IN" (コンカニ語) を韓国語としていた)。長さが同じなら上の完全一致で返っている
            if (name.StartsWith(c.Name, StringComparison.OrdinalIgnoreCase) && !char.IsLetterOrDigit(name[c.Name.Length]))
                return c;

        // 260617Cl: script を含まない OS ロケール (例 "zh-TW"→親"zh-Hant"、"zh-CN"→親"zh-Hans") を
        // CultureInfo の親チェーンで再解決する (接頭辞一致では拾えないため)。
        try
        {
            for (var ci = System.Globalization.CultureInfo.GetCultureInfo(name).Parent;
                 !string.IsNullOrEmpty(ci.Name); ci = ci.Parent)
            {
                //var byParent = All.FirstOrDefault(c => string.Equals(c.Name, ci.Name, StringComparison.OrdinalIgnoreCase)); // 261111Cl 変更前 (2 行)
                //if (byParent != null) return byParent;
                foreach (var c in All) // 261111Cl 変更: ループにする (結果は同じ)
                    if (string.Equals(c.Name, ci.Name, StringComparison.OrdinalIgnoreCase))
                        return c;
            }
        }
        catch { /* 未知カルチャ名は GetCultureInfo が投げる → 既定へ */ }

        return Default;
    }

    /// <summary>現在の UICulture に対応する言語。</summary>
    public static UiCulture Current => Resolve(Thread.CurrentThread.CurrentUICulture.Name);
}
