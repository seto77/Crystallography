// 261217Cl 変更: null 許容の注釈
#region using
using System;
using System.Collections.Frozen;
using System.Collections.Generic;
using System.ComponentModel;
using System.Data;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Linq;
// using System.Linq.Dynamic.Core;       // 260427Cl DynamicExpresso へ置換
// using System.Linq.Expressions;         // 260427Cl Expression.Parameter 不要になったため削除
//using DynamicExpresso; // 261111Cl 削除: 対称操作式は AffineGen.Parse で読む
using System.Buffers; // 261111Cl 追加: SearchValues (対称操作式の文字の確認)
using System.Text;
using System.Text.RegularExpressions; // 260427Cl 追加: 対称操作式の暗黙乗算変換に使用 (261111Cl: その用途は無くなった。CifNumberWithUncertaintyRegex で使う)
using System.Threading;
// using ZLinq; // 261111Cl 削除: ZLinq を外したため
using V3 = OpenTK.Mathematics.Vector3d;
#endregion

namespace Crystallography;

/// <summary>261219Cl 追加: CIF を読んだときに利用者へ知らせる事柄。<see cref="ConvertCrystalData.ConvertToCrystal"/> などに渡すと埋まる (対話的な読み込みの通知に使う)。
/// 読み込み 1 回ごとに新しく作る (前の読み込みの結果を消さない)</summary>
public sealed class CifReadReport
{
    /// <summary>元素を決められずに読まなかった原子の席のラベル</summary>
    public List<string> SkippedSites { get; } = [];

    /// <summary>格子と原子の席を持つデータブロックの数 (データブロックが 2 つ以上のときだけ数える)。2 以上なら最初の 1 つだけを読んだ</summary>
    public int StructureBlocks { get; set; }

    /// <summary>読んだデータブロックの名前 (data_ の後ろ)。StructureBlocks を数えたときだけ</summary>
    public string BlockName { get; set; } = "";

    /// <summary>空間群 (の設定) を決められなかったので読まなかった</summary>
    public bool SpaceGroupNotFound { get; set; }

    // 261231Cl 追加 (4 つ、作者の決定): 結晶は読めたが、結果に関わるので知らせること (Note にも英語で書く)
    /// <summary>空間群の記号も対称操作も読めず、書いてある原子だけを置いた</summary>
    public bool SymmetryMissing { get; set; }

    /// <summary>空間群の対称操作のうち、CIF の並びで確かめた数と全体の数。全部を確かめたときと P1 では (0, 0)</summary>
    public (int Found, int Total) PartlyConfirmedSymmetry { get; set; }

    /// <summary>原子の表はあるが、空か、値の数が列の数と合わないので、原子を読めなかった</summary>
    public bool AtomTableUnreadable { get; set; }

    /// <summary>占有率が不明 ('?') なので 1 とした原子の席の数と、席の総数</summary>
    public (int Unknown, int Total) UnknownOccupancy { get; set; }
}

//public class ConvertCrystalData // 261111Cl 変更前
public partial class ConvertCrystalData // 261111Cl 変更: [GeneratedRegex] のため partial (このクラスの宣言はこのファイルだけ)
{
    private static readonly StringComparison Ord = StringComparison.Ordinal;
    /// <summary>261111Cl 追加: ファイル形式の数値の読み書きに使うカルチャ (小数点 '.'。日本語・英語の環境と同じ書式)</summary>
    private static readonly System.Globalization.CultureInfo Inv = System.Globalization.CultureInfo.InvariantCulture;

    // 260427Cl 追加: CIF/特殊位置の "2x" のような暗黙乗算を "2*x" に変換 (DynamicExpresso は暗黙乗算非対応)
    //private static readonly Regex ImplicitMulRegex = new(@"([0-9])([xyz])", RegexOptions.Compiled); // 261111Cl 変更前
    // 261111Cl 変更: 実行時にコンパイルする Regex の代わりにソース生成 (パターン・オプションは同じ。呼び出し側はそのまま ImplicitMulRegex.Replace)
    //private static Regex ImplicitMulRegex => ImplicitMulRegexGenerated(); // 261111Cl 削除 (3 行): DynamicExpresso をやめ、AffineGen.Parse が "2x" をそのまま読む
    //[GeneratedRegex(@"([0-9])([xyz])")]
    //private static partial Regex ImplicitMulRegexGenerated();

    /// <summary>261111Cl 追加: CIF の対称操作の確認 (ConvertFromCIF) で読む文字。小文字にして空白を除いた後、これ以外 ("2*x" の * や括弧など) を含む操作は読まず、確認を飛ばす</summary>
    private static readonly SearchValues<char> SymopChars = SearchValues.Create("xyz0123456789+-/.");

    /// <summary>261111Cl 追加: scaleValueText が読む CIF の数値 ("0.071(1)"、"1.2E-3(3)"、"1.2(3)E-3" など)。旧は呼ぶたびに静的 Regex.Match へパターン文字列を渡していた (パターンは同じ)</summary>
    [GeneratedRegex(@"^([+-]?(?:\d+\.?\d*|\.\d+))(?:\((\d+)\))?(?:[eE]([+-]?\d+))?(?:\((\d+)\))?$")]
    private static partial Regex CifNumberWithUncertaintyRegex();

    /// <summary>261231Cl 追加: 空白の無い H-M 記号 ("P12sub1/c1"、"Fd-3m") を要素に分ける</summary>
    [GeneratedRegex(@"-?\d(?:sub\d)?(?:/[a-z])?|[A-Za-z]")]
    private static partial Regex HMSymbolElementRegex();

    #region 文字列操作の高速化を狙った関数群

    //static bool Is90(string s) => s == "90" || s == "90.0" || s == "90.00" || s == "90.000" || s == "90.0000"; // 261231Cl 変更前
    /// <summary>261231Cl 変更: 桁数 ("90.000000") と不確かさ ("90.0(1)") によらず、数値として 90 かどうか</summary>
    static bool Is90(string s) => double.TryParse(s.AsSpan(0, s.IndexOf('(') is var p and >= 0 ? p : s.Length),
        System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var v) && v == 90;

    static void Replace(ref string str, string oldValue, string newValue)
    {
        if (str.Contains(oldValue))
            str = str.Replace(oldValue, newValue);
    }

    // 261230Cl 変更前: 使う所が 1 か所だけだったので、ConvertFromCIF に string.Trim(' ') で展開
    //static void TrimStartEnd(ref string str)
    //{
    //    if (str.StartsWith(' '))
    //        str = str.TrimStart(' ');
    //    if (str.EndsWith(' '))
    //        str = str.TrimEnd(' ');
    //}
    public static void EscapeString(ref string s)
    {
        Replace(ref s, "&amp;", "&");
        Replace(ref s, "&lt;", "<");
        Replace(ref s, "&gt;", ">");
        Replace(ref s, "&quot;", "\"");
        Replace(ref s, "&nbsp;", " ");
        Replace(ref s, "&#39;", "'");
    }

    // 261111Cl 変更前: 呼ぶたびに配列を作り直す (O(N)) ので、CIF の前処理で行を消すたびに全体を複写していた (O(N²))。
    // 前処理は List<string> の RemoveRange / Insert と 1 パスのフィルタにしたので使わない
    //static void RemoveAt(ref string[] str, int index) => str = [..str[..index] , ..str[(index + 1)..]];
    //static void RemoveRange(ref string[] str, int start, int count) => str = [..str[..start] ,.. str[(start + count)..]];
    //
    //static void Insert(ref string[] str, int index, string value) => str = [.. str[..index], value, .. str[index..]];

    #endregion

    #region CrystalList(xml形式)の読み込み/書き込み
    public static bool SaveCrystalListXml(Crystal[] crystals, string filename)
    {
        if (crystals == null || crystals.Length == 0 || crystals[0] == null) return false; // 261124Cl 追加 (codex2 の査読): 空・先頭が null は保存せず false
        if (crystals != null && crystals.Length != 0 && crystals[0].FlexibleMode)
            crystals[0].FlexiblePlane = crystals[0].Plane;

        //try // 261124Cl 変更前: FileMode.Create で先に切り詰めていたので、直列化の途中で失敗すると元のリストが消えた (PDIndexer の査読 C-03)
        //{
        //    var serializer = new System.Xml.Serialization.XmlSerializer(typeof(Crystal[]));
        //    //var fs = new FileStream(filename, FileMode.Create);
        //    //serializer.Serialize(fs, crystals);
        //    //fs.Close();
        //    using var fs = new FileStream(filename, FileMode.Create); // 260718Cl: Serialize 例外時に FileStream がリークしファイルロックが残るため using 化
        //    serializer.Serialize(fs, crystals);
        //    return true;
        //}
        //catch { return false; }
        return XYFile.SaveReplacing(filename, fs => new System.Xml.Serialization.XmlSerializer(typeof(Crystal[])).Serialize(fs, crystals)); // 261124Cl 変更: 書き切ってから置き換える
    }


    public static Crystal[]? ConvertToCrystalList(string filename)
    {
        var cry = Array.Empty<Crystal>();
        //if (filename.ToLower().EndsWith("xml", Ord))//XML形式のリストを読み込んだとき // 261111Cl 変更前
        if (filename.EndsWith("xml", StringComparison.OrdinalIgnoreCase))//XML形式のリストを読み込んだとき // 261111Cl 変更: 一時文字列と現在のカルチャへの依存をなくす
        {
            //if (new FileInfo(filename).Length > 10000000)//なぜかファイルが3GBとかになったことが有ったので、それに対する対処. 10MB以上だったらスキップすることにした. // 261124Cl 変更前: 選んだ直後にファイルが消えると FileNotFoundException が呼び出し元まで抜けた (PDIndexer の査読 C-01 関連)
            //    return cry;
            try // 261124Cl 変更: 消えた・読めないファイルは下の読込の失敗と同じく null
            {
                if (new FileInfo(filename).Length > 10000000)//なぜかファイルが3GBとかになったことが有ったので、それに対する対処. 10MB以上だったらスキップすることにした.
                    return cry;
            }
            catch { return null; }

            #region old code
            //プロパティ文字列が変更にたいする対処
            // 261105Cl 修正: 開くだけで元のファイルを書き換えていた (全行を置換して同じファイルへ上書き。読み取り専用なら読込そのものが失敗し、
            //  書き込みの途中で失敗すると原本が壊れる)。旧書式との互換の置換はメモリ上だけで行い、ファイルへは書き戻さない (PdiFile の 5c4c99a と同じ)
            string xmlText; // 261105Cl 追加: 互換の置換を済ませた XML 本文
            try
            {
                // 261230Cl 変更前
                //var reader = new StreamReader(filename, Encoding.GetEncoding("UTF-8")); // 261111Cl 変更前
                //var reader = new StreamReader(filename, Encoding.UTF8); // 261111Cl 変更: 同じ UTF-8 (読み込みは BOM の有無を問わない)
                //var strList = new List<string>();
                //string? tempstr;
                //while ((tempstr = reader.ReadLine()) != null)
                //{
                //    tempstr = tempstr.Replace("Kprime0", "Kp0");
                //    tempstr = tempstr.Replace("Birch_Murnaghan", "BM3");
                //    strList.Add(tempstr);
                //}

                //reader.Close();

                //var writer = new StreamWriter(filename, false, Encoding.GetEncoding("UTF-8")); // 261105Cl 変更前: 元のファイルへ書き戻していた
                //for (int i = 0; i < strList.Count; i++)
                //    writer.WriteLine(strList[i]);
                //writer.Flush();
                //writer.Close();
                //xmlText = string.Join(Environment.NewLine, strList); // 261105Cl 追加
                xmlText = string.Join(Environment.NewLine, File.ReadLines(filename).Select(s => s.Replace("Kprime0", "Kp0").Replace("Birch_Murnaghan", "BM3"))); // 261105Cl 追加 // 261230Cl 変更 (File.ReadLines の既定も UTF-8)
            }
            catch { return null; };
            //プロパティ文字列が変更にたいする対処　ここまで
            #endregion old code
            try
            {
                //using var fs = new FileStream(filename, FileMode.Open); // 261105Cl 変更前
                using var fs = new StringReader(xmlText); // 261105Cl 変更: 置換済みの本文から読む
                var serializer = new System.Xml.Serialization.XmlSerializer(typeof(Crystal[]));


                #region 261111Cl 変更前: BackgroundWorker + UI スレッドで Thread.Sleep(1) を最大 1 万回ポーリング。例外や 0 件のときは約 2.5 分固まってから空を返していた
                //var worker = new BackgroundWorker();
                //worker.DoWork += (sender, e) => cry = (Crystal[])serializer.Deserialize(fs);
                //worker.RunWorkerAsync();
                //
                //var timeout = 10000;
                //var sw = new Stopwatch();
                //for (int i = 0; i < timeout; i++)
                //{
                //    if (cry.Length != 0)
                //        break;
                //    if (i == timeout - 1)
                //    {
                //        throw new Exception();
                //    }
                //    Thread.Sleep(1);
                //}
                #endregion
                // 261111Cl 変更: Task で読み、終わるまで (上限 30 秒) 待つ。読込の例外はその場で Wait から上がり、下の catch で従来どおり空の配列を返す。
                // 0 件のリストもすぐ返る (従来は 0 件を「未完了」と区別できず、上限まで待っていた)。30 秒を過ぎたら TimeoutException → 空の配列
                var task = System.Threading.Tasks.Task.Run(() => (Crystal[]?)serializer.Deserialize(fs));
                if (!task.Wait(TimeSpan.FromSeconds(30)))
                    throw new TimeoutException();
                //cry = task.Result;// 261112Cl 変更前: Deserialize が null を返す (ルートが nil など) と、下の cry.Where / cry.Length で NullReferenceException
                cry = task.Result ?? [];// 261112Cl 変更: null は空の配列として扱う

                foreach (var c in cry.Where(e => e.FlexiblePlane != null && e.FlexiblePlane.Count > 0))
                    c.Plane = c.FlexiblePlane;
            }
            catch { }
        }
        //else if (filename.EndsWith("out", Ord))//SMAP形式を読み込んだとき // 261105Cl 変更前
        else if (filename.EndsWith("out", StringComparison.OrdinalIgnoreCase))//SMAP形式を読み込んだとき // 261105Cl 変更 (監査 A21): 大文字の ".OUT" も読む (xml の判定と同じく大文字小文字を区別しない)
        {
            // 261230Cl 変更前 (7 行)
            //var stringList = new List<string>();
            //string? strTemp;
            //var reader = new StreamReader(filename);
            //while ((strTemp = reader.ReadLine()) != null)
            //    stringList.Add(strTemp);
            //reader.Close();
            //cry = ConvertFromSMAP([.. stringList]);
            cry = ConvertFromSMAP(File.ReadAllLines(filename)); // 261230Cl 変更
        }

        for (int i = 0; i < cry.Length; i++)
        {
            cry[i].Reset();
            cry[i].SaveInitialCellConstants();
        }

        return cry;
    }

    #endregion

    #region SMAPの出力ファイル(*.out)読込

    /// <summary>SMAPのoutファイル読み込み</summary>
    public static Crystal[] ConvertFromSMAP(string[] str)
    {
        string wavelength = "";
        string ChemicalFormula = "";
        double a = 0, b = 0, c = 0, alpha = 0, beta = 0, gamma = 0;
        int spaceGroupSeriesNum = 0;
        int line = 0;

        for (; line < str.Length; line++)
            if (str[line].StartsWith(" wave length", Ord))
            {
                wavelength = str[line];
                break;
            }
        for (; line < str.Length; line++)
            if (str[line].StartsWith(" Chemical Formula", Ord))
            {
                ChemicalFormula = str[line];
                break;
            }
        for (; line < str.Length; line++)
            if (str[line].StartsWith(" Cell Constants", Ord))
            {
                string[] cellconstants = str[line + 1].Split(' ', true);
                //a = Convert.ToDouble(cellconstants[0]) / 10.0; // 261111Cl 変更前 (6 行)
                //b = Convert.ToDouble(cellconstants[1]) / 10.0;
                //c = Convert.ToDouble(cellconstants[2]) / 10.0;
                //alpha = Convert.ToDouble(cellconstants[3]) / 180 * Math.PI;
                //beta = Convert.ToDouble(cellconstants[4]) / 180 * Math.PI;
                //gamma = Convert.ToDouble(cellconstants[5]) / 180 * Math.PI;
                // 261111Cl 変更: ファイルの数値は現在のカルチャでなく Invariant で読む (小数点がカンマの環境で "5.43" が 543 になっていた)
                a = Convert.ToDouble(cellconstants[0], Inv) / 10.0;
                b = Convert.ToDouble(cellconstants[1], Inv) / 10.0;
                c = Convert.ToDouble(cellconstants[2], Inv) / 10.0;
                alpha = Convert.ToDouble(cellconstants[3], Inv) / 180 * Math.PI;
                beta = Convert.ToDouble(cellconstants[4], Inv) / 180 * Math.PI;
                gamma = Convert.ToDouble(cellconstants[5], Inv) / 180 * Math.PI;
                break;
            }

        for (; line < str.Length; line++)
            if (str[line].StartsWith(" Space Group Number", Ord))
            {
                string s = (str[line].Split('=', true)[1]).Trim();
                int num = Convert.ToInt32(s.Substring(1, 3));
                int sub = Convert.ToInt32(s.Substring(4, 1));
                spaceGroupSeriesNum = SymmetryStatic.GetSeriesNumber(num, sub);
                break;
            }

        int n = 0;
        //ここから原始座標読み取り
        var cry = new List<Crystal>();
        while (line < str.Length)
        {
            for (; line < str.Length; line++)
                if (str[line].StartsWith("No =", Ord))
                {
                    var tempCrystal = new Crystal((a, b, c, alpha, beta, gamma), null, spaceGroupSeriesNum,
                        ChemicalFormula.Split('=', true)[1].Trim() + "-" + (n++).ToString(), Color.Blue)
                    {
                        Note = $"{wavelength}  {ChemicalFormula}\r\n{str[line]}"
                    };
                    line++;
                    for (; line < str.Length; line++)
                    {
                        if (str[line].Length == 0)
                            break;
                        string[] s = str[line].Split(' ', true);
                        string label = s[0];
                        //ラベル名から元素を決める
                        string temp;

                        int atomicNumber = 0;
                        //for (int q = label.Length; q > 0; q--)
                        for (int q = label.Length; q > 0 && atomicNumber == 0; q--) // 260718Cl: 一致後も外側ループが回り続け、より短いプレフィックス一致 (例: "Si1"→Si の後に S) が上書きするバグを修正 (AMC 経路と同形の最長一致ガード)
                        {
                            temp = label[..q];
                            for (int k = 0; k <= 96; k++)
                            {
                                if (AtomStatic.AtomicName(k) == temp)
                                {
                                    atomicNumber = k;
                                    break;
                                }
                            }
                        }
                        //double x = ZeroToOne(Convert.ToDouble(s[2])); // 261111Cl 変更前 (3 行)
                        //double y = ZeroToOne(Convert.ToDouble(s[3]));
                        //double z = ZeroToOne(Convert.ToDouble(s[4]));
                        double x = ZeroToOne(Convert.ToDouble(s[2], Inv)); // 261111Cl 変更: Invariant で読む
                        double y = ZeroToOne(Convert.ToDouble(s[3], Inv));
                        double z = ZeroToOne(Convert.ToDouble(s[4], Inv));

                        tempCrystal.AddAtoms(label, atomicNumber, 0, 0, null, x, y, z, 1, new DiffuseScatteringFactor(), true);
                    }
                    //SetOpenGL_property(tempCrystal);
                    cry.Add(tempCrystal);
                }
        }
        return [.. cry];
    }

    /// <summary>ConvertFromSMAPから呼び出される</summary>
    public static double ZeroToOne(double x)
    {
        if (x < 0)
            while (x < 0)
                x++;
        else if (x > 1)
            while (x > 1)
                x--;
        return x;
    }

    #endregion SMAPの出力ファイル(*.out)読込

    #region AMCとCIFの読み込みインターフェース ConvertCrystal(filename)  

    public static Crystal2? ConvertToCrystal2(string fileName)
    {
        try
        {
            Crystal2? c2 = null;
            //if (fileName.EndsWith("amc", Ord)) // 261105Cl 変更前 (4 行)
            //    c2 = ConvertFromAmc(fileName);
            //else if (fileName.EndsWith("cif", Ord))
            //    c2 = ConvertFromCIF(fileName);
            // 261105Cl 変更: 拡張子の大文字小文字を区別しない (以前は ".CIF" などを読めなかった。監査 #28)
            if (fileName.EndsWith("amc", StringComparison.OrdinalIgnoreCase))
                c2 = ConvertFromAmc(fileName);
            else if (fileName.EndsWith("cif", StringComparison.OrdinalIgnoreCase))
                c2 = ConvertFromCIF(fileName);

            // 261230Cl 変更前 (7 行)
            //if (c2 != null)
            //{
            //    c2.fileName = Path.GetFileNameWithoutExtension(fileName);
            //    return c2;
            //}
            //else
            //    return null;
            c2?.fileName = Path.GetFileNameWithoutExtension(fileName); // 261230Cl 変更
            return c2;
        }
        catch (Exception e)
        {
            if (AssemblyState.IsDebug)
                _ = System.Windows.Forms.MessageBox.Show(fileName + " " + e.Message);
            return null;
        }
    }

    // public static Crystal? ConvertToCrystal(string fileName) // 261219Cl 変更前
    /// <param name="report">261219Cl 追加: CIF のとき、利用者に知らせる事柄 (複数の構造・読まなかった席・空間群を決められない) を入れる。null なら集めない</param>
    public static Crystal? ConvertToCrystal(string fileName, CifReadReport? report = null)
    {
        try
        {
            //if (fileName.EndsWith("amc", Ord)) // 261105Cl 変更前 (拡張子の判定 2 か所)
            //else if (fileName.EndsWith("cif", Ord))
            if (fileName.EndsWith("amc", StringComparison.OrdinalIgnoreCase)) // 261105Cl 変更: 大文字小文字を区別しない (監査 #28)
            {
                var c = ConvertFromAmc(fileName);
                return c?.ToCrystal();
            }
            else if (fileName.EndsWith("cif", StringComparison.OrdinalIgnoreCase))
            {
                // var c = ConvertFromCIF(fileName); // 261219Cl 変更前
                var c = ConvertFromCIF(fileName, report); // 261219Cl 変更
                return c?.ToCrystal();
            }
            else
                return null;
        }
        catch (Exception e)
        {
            if (AssemblyState.IsDebug)
                System.Windows.Forms.MessageBox.Show(e.Message);
            return null;
        }

    }

    /// <summary>260805Cl 追加: CIF テキスト (ファイル内容そのもの) から Crystal を生成する。失敗時は null。ReciPro マクロ Crystal.LoadCifText 用。</summary>
    public static Crystal? ConvertToCrystalFromCifText(string cifText)
    {
        try { return ConvertFromCifText(cifText)?.ToCrystal(); }
        catch (Exception e)
        {
            if (AssemblyState.IsDebug)
                System.Windows.Forms.MessageBox.Show(e.Message);
            return null;
        }
    }
    #endregion

    #region amcファイルの読み込み
    private static Crystal2? ConvertFromAmc(string fileName)
    {
        // 261230Cl 変更前 (7 行)
        //using var reader = new StreamReader(fileName);
        //var stringList = new List<string>();
        //string? strTemp;
        //while ((strTemp = reader.ReadLine()) != null)
        //    if (strTemp != "")
        //        stringList.Add(strTemp);
        //return ConvertFromAmc([.. stringList]);
        return ConvertFromAmc([.. File.ReadLines(fileName).Where(s => s != "")]); // 261230Cl 変更
    }


    /// <summary>261225Cl 追加: AMC の原子の行の、前後が空白の 1 つの数値 (小数・分数・誤差つき)</summary>
    [GeneratedRegex(@"(?<!\S)(?:[-+]?(?:\d+[.,]?\d*|[.,]\d+)(?:\(\d+\))?|-?\d+/\d+)(?!\S)")]
    private static partial Regex AmcNumberRegex();

    /// <summary>amcファイルの読み込み</summary>
    public static Crystal2? ConvertFromAmc(string[] str)
    {
        var n = 0;
        if (str[n].Length == 0)
            n++;

        var Name = str[n];//結晶の名前

        n++; if (str.Length <= n) return null;

        var AuthorName = str[n];//著者の名前
        n++; if (str.Length <= n) return null;
        while ((str[n][^1] < '.' || str[n][^1] > '9') && !str[n].Contains("doi.org") && !str[n].Contains("DOI: ")
            && !str[n].Contains("Mineralogy") )//行の最後の文字が数字ではないとき　(ただし、"doi.org"の文字列が存在するときは除外) 
        {
            AuthorName += ", " + str[n];
            n++; if (str.Length <= n) return null;
        }

        var Reference = str[n];//引用文献
        n++; if (str.Length <= n) return null;

        var Title = str[n];//文献タイトル
        n++; if (str.Length <= n) return null;

        //ここで格子定数、対称性とタイトル
        Crystal2? crystal;
        string? extra;
        while (((crystal,extra) = CellParamForAmc(str[n])) == (null,null))
        {
            if (str[n].Length > 0 && char.IsLower(str[n][0]))
                Title += " " + str[n];
            else
                Title += "\r\n" + str[n];
            n++;
            if (str.Length <= n) return null;
        }

        if (Title.Contains("_cod_database_code"))
            Title = Title.Replace("_cod_database_code", "\r\nCOD:");
        else if (Title.Contains("_database_code_amcsd"))
            Title = Title.Replace("_database_code_amcsd", "\r\nAMCSD:");

        n++; if (str.Length <= n) return null;

        double xShift = 0, yShift = 0, zShift = 0;
        if (!str[n].StartsWith("atom", Ord) && str[n].Split(" ", true).Length == 3)
        {
            xShift = ConvertToDouble(str[n].Split(" ", true)[0]);
            yShift = ConvertToDouble(str[n].Split(" ", true)[1]);
            zShift = ConvertToDouble(str[n].Split(" ", true)[2]);
            n++; if (str.Length <= n) return null;
        }

        //2ndセッティングにもかかわらず、shift量がゼロでないときは、1stセッティングに戻す。
        if ((xShift != 0 || yShift != 0 || zShift != 0) && SymmetryStatic.SpaceGroupListWithoutSpace[crystal!.sym].EndsWith("(2)", Ord))
            crystal.sym--;


        // 261225Cl 追加: 見出しから下のタブを 8 桁ごとの空白に直す。桁の位置で欄を切るため、1 文字のままだと後ろの欄がずれる (0014932 で Uiso の .00669 を 669 と読んでいた)
        for (int i = n; i < str.Length; i++)
            for (int p; (p = str[i].IndexOf('\t')) >= 0;)
                str[i] = str[i][..p] + new string(' ', 8 - p % 8) + str[i][(p + 1)..];

        //ここから原子座標の読み取り
        //bool IsOcc = false, IsisoUsed = false, IsanisoUsed = false, IsUtypeUsed = false; // 261224Cl 変更前
        // 261224Cl 変更: U か B かの印を、等方の列と異方性の列で別々に持つ。以前は 1 つで、後から見る異方性の列で上書きしていたため、見出しに Biso と U(1,1) の両方がある記録で、
        // 等方の値だけを持つ原子の B を U と読み、8π² = 78.96 倍にしていた (133 記録の 986 原子。例: 0000784 Althausite の H が 1.6 → 126.3 Å²)。Uiso と B(1,1) の記録では 78.96 分の 1 (11 記録の 43 原子)
        bool IsOcc = false, IsisoUsed = false, IsanisoUsed = false, isoIsU = false, anisoIsU = false;
        if (str[n].Contains("occ"))
            IsOcc = true;


        if (str[n].Contains("Uiso") || str[n].Contains("uiso"))
        {
            IsisoUsed = true;
            //IsUtypeUsed = true; // 261224Cl 変更前
            isoIsU = true;
        }
        else if (str[n].Contains("Biso") || str[n].Contains("biso"))
        {
            IsisoUsed = true;
            //IsUtypeUsed = false; // 261224Cl 変更前
            isoIsU = false;
        }

        if (str[n].Contains("U(1,1)") || str[n].Contains("u(1,1)"))
        {
            IsanisoUsed = true;
            //IsUtypeUsed = true; // 261224Cl 変更前
            anisoIsU = true;
        }
        else if (str[n].Contains("B(1,1)") || str[n].Contains("b(1,1)"))
        {
            IsanisoUsed = true;
            //IsUtypeUsed = false; // 261224Cl 変更前
            anisoIsU = false;
        }

        var tempStr = str[n].Split(" ", true);
        var l = new int[tempStr.Length + 1];
        l[0] = 0;

        for (int i = 0; i < tempStr.Length; i++)//各入力値の文字位置を決める。
            l[i + 1] = str[n].IndexOf(tempStr[i]) + tempStr[i].Length;
        for (int i = n + 1; i < str.Length; i++)//最初のatomラベルだけ例外があるようなのでそれに対処
            if (l[1] < str[i].Split(" ", true)[0].Length)
                l[1] = str[i].Split(" ", true)[0].Length;

        // 261105Cl 追加: AMC の異方性の列は U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3) (B(i,j) も同じ) の順だが、Atoms2 と ReciPro の並びは
        // (11, 22, 33, 12, 23, 31) (CIF の読込も [u11, u22, u33, u12, u23, u13] に並べ替えている)。以前は列の順のまま入れていたため、
        // AMC 由来の結晶では 23 と 31 (13) が入れ替わっていた (同梱の AMCSD.cdb3 で、単斜晶 b 軸の 2 回軸上の原子が U23≠0・U13=0 になる型が 14,841 原子)
        int column13 = str[n].IndexOf("1,3)", Ord), column23 = str[n].IndexOf("2,3)", Ord);
        bool anisoColumn13Before23 = column13 >= 0 && column23 >= 0 && column13 < column23;

        var atoms = new List<Atoms2>();
        double smallestIso = double.PositiveInfinity; // 261225Cl 追加: 記録の中の、水素以外の原子の等方の値の最小
        for (int i = n + 1; i < str.Length; i++)
        {//原子座標読み取りループ開始
            str[i] = str[i].PadRight(str[n].Length, ' ');

            var item = str[i].Split(" ", true);
            if (item.Length != l.Length - 1)
            {
                // 261225Cl 追加: 見出しの桁からはみ出した数値を途中で切らない。欄の境目が 1 つの数値の中に来たら、右端の近い方の欄にその数値を丸ごと入れるように、境目をずらす
                // (以前は 0007365 Cordierite の x = -.17361 の符号が落ち、0009551 Afwillite の .102 が .10 になるなど、24 記録の 75 欄で切れていた)
                var edge = (int[])l.Clone();
                foreach (Match m in AmcNumberRegex().Matches(str[i]))
                    for (int k = 1; k < l.Length; k++)
                        if (m.Index < l[k] && l[k] < m.Index + m.Length)
                        {
                            int end = m.Index + m.Length;
                            edge[k] = k + 1 < l.Length && Math.Abs(l[k + 1] - end) < Math.Abs(l[k] - end) ? m.Index : end;
                        }

                item = new string[l.Length - 1];
                for (int k = 0; k < item.Length; k++)
                {
                    //item[k] = str[i][l[k]..l[k + 1]].Trim().TrimEnd(); // 261225Cl 変更前
                    item[k] = str[i][edge[k]..edge[k + 1]].Trim().TrimEnd();
                    item[k] = item[k].Replace(',', '.');//たまにカンマとピリオドが間違えられている
                    if (item[k].Length > 3 && item[k][1] == ' ')
                    {
                        //二文字目がスペースの場合は、数字がずれている可能性が考えられる。(.123 .456 => ".12", "3 .456" )　
                        //この場合は、二文字目までを削除して対応する
                        item[k] = item[k][2..];
                    }
                }
            }

            int j = 0;
            var label = item[j++];
            var x = item[j++];
            var y = item[j++];
            var z = item[j++];

            if (xShift != 0 || yShift != 0 || zShift != 0)
            {
                //x = (x.ToDouble() + xShift).ToString("f8").TrimEnd(['0']); // 261111Cl 変更前 (3 行)
                //y = (y.ToDouble() + yShift).ToString("f8").TrimEnd(['0']);
                //z = (z.ToDouble() + zShift).ToString("f8").TrimEnd(['0']);
                // 261111Cl 変更: Invariant で書く (小数点がカンマの環境では "0,375" になり、内部形式 (ToBytes) がカンマを表せず座標が壊れていた)
                x = (x.ToDouble() + xShift).ToString("f8", Inv).TrimEnd(['0']);
                y = (y.ToDouble() + yShift).ToString("f8", Inv).TrimEnd(['0']);
                z = (z.ToDouble() + zShift).ToString("f8", Inv).TrimEnd(['0']);
            }

            var occ = "1";
            if (IsOcc)
            {
                occ = item[j++];
                if (occ.Length == 0) occ = "1";
            }

            var iso = "";
            if (IsisoUsed)
                iso = item[j++];

            var aniso = new string[6];
            if (IsanisoUsed)
            {
                for (int k = 0; k < 6; k++)
                    aniso[k] = item[j++];
                if (anisoColumn13Before23) // 261105Cl 追加: (12, 13, 23) → (12, 23, 31)
                    (aniso[4], aniso[5]) = (aniso[5], aniso[4]);
            }
            else
                aniso = null;

            //ラベル名から元素を決める
            var atomicNumber = 0;
            for (int q = label.Length; q > 0 && atomicNumber == 0; q--)
            {
                //var temp = label[..q]; // 261111Cl 変更前 (11 行)
                //for (int k = 0; k <= 96 && atomicNumber == 0; k++)
                //{
                //    if (AtomStatic.AtomicName(k) == temp)
                //    {
                //        atomicNumber = k;
                //        q = -1;
                //        break;
                //    }
                //}
                //if (temp == "OH") //OH基のとき
                //    atomicNumber = -1;
                // 261111Cl 変更: 部分文字列を作らず span 版で 1〜96 を大文字小文字を区別して探す (AtomicName(0) = "" は一致しないので同じ。
                // 一致したら atomicNumber ≠ 0 で外側のループを抜けるので q = -1 は不要)。OH/D/Wat の特例を後で見る順は同じ
                var temp = label.AsSpan(0, q);
                atomicNumber = AtomStatic.AtomicNumber(temp, caseSensitive: true);
                if (temp is "OH") //OH基のとき
                    atomicNumber = -1;
                else if (temp is "D") //重水素のとき
                    atomicNumber = 255;
                else if (temp is "Wat" or "WAT" or "wat") //水のとき
                    atomicNumber = -2;
            }

            var IsIso = aniso == null || aniso.All(e => e.Length == 0);

            if (atomicNumber > 1 && double.TryParse(iso, System.Globalization.NumberStyles.Float, Inv, out var isoValue) && isoValue > 0) // 261225Cl 追加
                smallestIso = Math.Min(smallestIso, isoValue);

            // 261224Cl 追加: Atoms2 の U・B の印は原子ごとに 1 つ。使う方の列の種類を印にする (等方の列が無い記録は、以前と同じく異方性の列の種類)。
            // 異方性の原子に添えられた等価な等方の値は、列の種類が違えば、同じ種類へ換算して入れる (CIF の読み込みと同じ考え方)
            bool isU = IsIso && IsisoUsed ? isoIsU : anisoIsU;
            if (!IsIso && IsisoUsed && isoIsU != anisoIsU)
                iso = double.TryParse(iso, System.Globalization.NumberStyles.Float, Inv, out var value) ? (isoIsU ? value * 8 * Math.PI * Math.PI : value / (8 * Math.PI * Math.PI)).ToString("0.######", Inv) : "";

            if (atomicNumber > 0)
            {
                atoms.Add(new Atoms2(label, (byte)atomicNumber, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
            }
            else if (atomicNumber == -1)//"OH"のときの対処
            {
                atoms.Add(new Atoms2(label, 1, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
                atoms.Add(new Atoms2(label, 8, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
            }
            else if (atomicNumber == -2)//"Wat"水のときの対処
            {
                atoms.Add(new Atoms2(label, 1, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
                atoms.Add(new Atoms2(label, 1, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
                atoms.Add(new Atoms2(label, 8, 0, 0, [x, y, z], occ, IsIso, isU, iso, aniso));
            }
        }

        // 261225Cl 追加: 見出しは Uiso なのに、水素以外の原子の値がどれも 0.5 Å² を超える記録は、B の値に Uiso の見出しが付いたものとして読む。
        // U = 0.5 Å² は B = 39 Å² で、いちばん動かない原子の値としてはあり得ない (AMCSD では 0005315 十字石の 0.91 だけ。同じ論文の姉妹記録は Biso。次に大きい記録は 0.246)
        // 異方性の列が U の記録は除く (等方の値が乱れた水だけにある記録で、ほんとうに大きい U を B と取り違えないように)
        if (isoIsU && !anisoIsU && smallestIso > 0.5 && double.IsFinite(smallestIso))
        {
            foreach (var a in atoms)
            {
                if (a.IsIso)
                    a.IsU = false;
                else if (double.TryParse(a.IsoText, System.Globalization.NumberStyles.Float, Inv, out var eq))
                    a.IsoText = (eq / (8 * Math.PI * Math.PI)).ToString("0.######", Inv); // 等価な等方の値も、U でなく B から換算したものにする
            }
            addNote(crystal!, "ReciPro: the values under Uiso are too large for U in square angstroms and were read as Biso.");
        }

        crystal!.name = Name;
        crystal.sect = Title;
        crystal.auth = AuthorName;
        crystal.jour = Reference;
        crystal.atoms = atoms;

        // 261211Cl 追加: 原本の異方性 ADP の誤り (列の順・0 と書かれた従属の成分・別の席の値) を、席の対称性で見つけて直す (例: AMCSD 0019092 Rutile は値が行の順)
        if (extra == null && IsanisoUsed && FixAmcAnisoColumnOrder(crystal, anisoColumn13Before23) is { } fixNote)
            //crystal.note = string.IsNullOrEmpty(crystal.note) ? fixNote : crystal.note + "\r\n" + fixNote; // 261225Cl 変更前
            addNote(crystal, fixNote);

        // 261225Cl 追加: COD から取り込まれた記録 (_cod_database_code がある) には、B(1,1) の見出しで、無次元の β でなく B_ij [Å²] を載せているものがある (YBCO の 0016291〜0016332、尿素 0016652 など 67 記録)。
        // β と読むと B が数十〜数千 Å² になる。β としてはあり得ない大きさ (いちばん動かない原子でも等価な B > 10 Å²) のときだけ、U_ij = B_ij/8π² に直して入れる。67 記録とも COD の CIF の項目名は aniso_B で、β 読みの最小は 29.9 Å²。
        // β で載っている COD 由来の記録 (0018262 Kieserite) は 0.3 Å²。COD 由来でない記録は、β を 10 倍・1000 倍で載せたもの (0009309・0018536) もあって値だけでは決められないので、そのまま読む (tools/AmcsdBuild の suspect が一覧に出す)。
        // 上の FixAmcAnisoColumnOrder は原本の文字列の桁を丸めの幅に使うので、換算はその後に行う
        if (IsanisoUsed && !anisoIsU && str.Take(n).Any(s => s.Contains("_cod_database_code", Ord)))
        {
            var beq = crystal.ToCrystal().Atoms.Where(a => a.AtomicNumber > 1 && !a.Dsf.UseIso && a.Dsf.Biso000 > 0).Select(a => a.Dsf.Biso000 * 100).ToArray(); // nm² → Å²
            if (beq.Length > 0 && beq.Min() > 10)
            {
                static string toU(string? s) => double.TryParse(s, System.Globalization.NumberStyles.Float, Inv, out var b) ? (b / (8 * Math.PI * Math.PI)).ToString("0.#######", Inv) : s ?? "";
                foreach (var a in atoms.Where(a => !a.IsIso))
                    (a.IsU, a.IsoText, a.AnisoTexts) = (true, toU(a.IsoText), [.. a.AnisoTexts!.Select(toU)]);
                addNote(crystal, "ReciPro: the columns B(1,1)... of this record hold B_ij in square angstroms (as in the COD file), not the dimensionless beta_ij; they were converted to U_ij.");
            }
        }

        static void addNote(Crystal2 c, string note) => c.note = string.IsNullOrEmpty(c.note) ? note : c.note + "\r\n" + note; // 261225Cl 追加

        //最後に,extra (ファイル中の空間格子と、ソフト内の空間格子の記号が違う場合のみ)を処理
        if (extra != null)
        {
            var c = crystal.ToCrystal();
            (double X, double Y, double Z)[] translation = extra switch
            {
                "A" => [(0, 0, 0), (0.0, 0.5, 0.5)],
                "B" => [(0, 0, 0), (0.5, 0.0, 0.5)],
                "C" => [(0, 0, 0), (0.5, 0.5, 0)],
                "I" => [(0, 0, 0), (0.5, 0.5, 0.5)],
                "F" => [(0, 0, 0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0)],
                _ => [(0, 0, 0)],
            };

            var atomsEx = new List<Atoms>();
            foreach (var a in c.Atoms)
            {
                foreach (var (X, Y, Z) in translation) 
                    atomsEx.Add(new Atoms(a.Label!,a.AtomicNumber,a.SubNumberXray,a.SubNumberElectron,a.Isotope,a.SymmetrySeriesNumber,
                        new Vector3DBase( a.X+X,a.Y+Y,a.Z+Z ), a.PositionError,a.Occ,a.Occ_err,a.Dsf,a.Material,a.Radius,true,false));
            }
            c.Atoms = [.. atomsEx];
            crystal = c.ToCrystal2();
        }



        return crystal;
    }

    /// <summary>261211Cl 追加: AMC の異方性 ADP の、原本の誤りを席の対称性で見つけて直す。直したときは注記の文を返し、それ以外は null。
    /// (1) 列の順: 値が見出しと違う列の順で書かれている記録 (例: 0019092 Rutile は行の順 11 12 13 22 23 33)。見出しの順では、ある原子が
    ///     席の対称性をはっきり破り、別の順 (13 と 23 の入れ替え、または行の順) の 1 つだけで、すべての原子が席の対称性を満たし正定値になるときに限り並べ替える。
    ///     正定値だけの判定は使わない (非対角を小さくする並べ替えはたまたま正定値になりやすく、誤って直す)。
    /// (2) 原子ごと: なお席の対称性を破る原子のうち、0 と書かれた従属の成分を制約から埋めれば満たすもの (例: 赤鉄鉱 0017806 の Fe は U22・U12 が 0)、
    ///     同じ軌道の別の席の値が書かれているもの (その席の対称性を満たす) を、代表の席の値に直す。それでも残る原子は、Atoms を作るときに席の対称操作で平均する。
    /// 席の対称操作の回転部は長さの等しい軸どうしだけを混ぜるので、β と U の違い (a*ᵢ a*ⱼ の因子) は判定に効かない。</summary>
    /// <param name="anisoColumn13Before23">見出しで 13 が 23 より前か (読み込みで 4 と 5 を入れ替えたか)</param>
    private static string? FixAmcAnisoColumnOrder(Crystal2 crystal, bool anisoColumn13Before23)
    {
        if (AdpSiteSymmetry.Operations(crystal.sym).Length == 0) return null;

        static double Value(string t) => string.IsNullOrWhiteSpace(t) ? double.NaN : t.Split('(')[0].Trim().ToDouble();
        static double Unit(string t)
        {   // 最後の桁の単位 (丸めの幅)
            var b = t.Split('(')[0].Trim();
            if (b.IndexOfAny(['e', 'E']) is var e and >= 0) b = b[..e];
            var d = b.IndexOf('.');
            return d < 0 ? 1 : Math.Pow(10, -(b.Length - d - 1));
        }
        // 格納の順 (11, 22, 33, 12, 23, 31) の値から対称行列
        static double[,] Tensor(double[] s) => AdpSiteSymmetry.Tensor(s[0], s[1], s[2], s[3], s[4], s[5]);

        // 原本の列の順の候補 (列 k に書かれている成分)。格納の順 (11, 22, 33, 12, 23, 31) へ移す添字の表で持つ
        (string Order, int[] ToStored)[] orders =
        [
            ("11 22 33 12 13 23", [0, 1, 2, 3, 5, 4]),
            ("11 22 33 12 23 13", [0, 1, 2, 3, 4, 5]),
            ("11 12 13 22 23 33", [0, 3, 5, 1, 4, 2]),
        ];
        var headerOrder = anisoColumn13Before23 ? orders[0].Order : orders[1].Order;

        var targets = new List<(Atoms2 Atom, double[] Position, string[] Columns, double[] Values, double Tolerance, List<double[,]> SiteR)>();
        foreach (var a in crystal.atoms!)
        {
            if (a.IsIso || a.AnisoTexts is not { Length: 6 } texts || a.PositionTexts is not { Length: 3 } pos) continue;
            var x = pos.Select(Value).ToArray();
            // 読み込みの入れ替えを戻して、原本の列の順の文字列にする
            var columns = anisoColumn13Before23 ? [texts[0], texts[1], texts[2], texts[3], texts[5], texts[4]] : texts;
            var values = columns.Select(Value).ToArray();
            if (x.Any(double.IsNaN) || values.Any(double.IsNaN) || values.All(v => v == 0)) continue;
            // 許容幅の下限 = 最後の桁の 2 単位
            var tolerance = 2 * columns.Where(c => c.Contains('.')).Select(Unit).DefaultIfEmpty(1e-4).Max();
            targets.Add((a, x, columns, values, tolerance, AdpSiteSymmetry.SiteRotations(crystal.sym, x[0], x[1], x[2])));
        }
        if (targets.Count == 0) return null;

        static double[] ToStored(double[] v, int[] map) => [.. map.Select(k => v[k])];
        var notes = new List<string>();

        // (1) 列の順。見出しの順で席の対称性をはっきり破る原子があるときだけ候補を調べる
        var header = orders.First(o => o.Order == headerOrder);
        if (targets.Any(t => AdpSiteSymmetry.Residual(t.SiteR, Tensor(ToStored(t.Values, header.ToStored)), t.Tolerance) > 2))
        {
            var valid = orders.Where(o => o.Order != headerOrder && targets.All(t =>
            {
                var m = Tensor(ToStored(t.Values, o.ToStored));
                return AdpSiteSymmetry.PositiveDefinite(m) && AdpSiteSymmetry.Residual(t.SiteR, m, t.Tolerance) <= 1;
            })).ToArray();
            if (valid.Length == 1)
            {
                foreach (var t in targets)
                    t.Atom.AnisoTexts = [.. valid[0].ToStored.Select(k => t.Columns[k])];
                notes.Add($"ReciPro: the anisotropic displacement parameters were read in the column order {valid[0].Order} instead of the header's {headerOrder}; in the header's order they break the site symmetry.");
            }
        }

        // (2) 原子ごと: 0 と書かれた従属の成分を埋める、または別の席の値を代表の席へ移す
        List<string> filled = [], moved = [];
        foreach (var t in targets)
        {
            var s = t.Atom.AnisoTexts!.Select(Value).ToArray();
            var m = Tensor(s);
            if (AdpSiteSymmetry.Residual(t.SiteR, m, t.Tolerance) <= 1) continue;
            double[,]? repaired;
            if ((repaired = AdpSiteSymmetry.FillOmitted(t.SiteR, m, t.Tolerance)) != null)
                filled.Add(t.Atom.Label!);
            else if ((repaired = AdpSiteSymmetry.FromOrbitMember(crystal.sym, t.Position[0], t.Position[1], t.Position[2], m, t.Tolerance)) != null)
                moved.Add(t.Atom.Label!);
            else
                continue;
            var c = AdpSiteSymmetry.Components(repaired);
            // 変わらない成分は原本の文字列のまま。変わった成分は 7 桁で書く
            t.Atom.AnisoTexts = [.. Enumerable.Range(0, 6).Select(k => Math.Abs(c[k] - s[k]) <= t.Tolerance * 1e-6 ? t.Atom.AnisoTexts![k] : c[k].ToString("0.#######", Inv))];
        }
        if (filled.Count > 0)
            notes.Add($"ReciPro: anisotropic components written as 0 were completed from the site symmetry for {string.Join(", ", filled)}.");
        if (moved.Count > 0)
            notes.Add($"ReciPro: the anisotropic displacement parameters of {string.Join(", ", moved)} were given for another site of the same orbit and were transformed to the listed site.");

        return notes.Count == 0 ? null : string.Join("\r\n", notes);
    }

    private static (Crystal2?, string?) CellParamForAmc(string str)
    {
        string? extra = null;

        double A, B, C, Alpha, Beta, Gamma;
        int symmetrySeriesNumber = -1;
        var s = str.Split(" ", true);
        if (s.Length != 7)
            return (null,null);
        try
        {
            for (int i = 0; i < 6; i++) if (s[i].EndsWith(',')) s[i] = s[i].TrimEnd(','); //最後に','が入っているときは削除

            A = s[0].ToDouble();
            B = s[1].ToDouble();
            C = s[2].ToDouble();
            Alpha = s[3].ToDouble();
            Beta = s[4].ToDouble();
            Gamma = s[5].ToDouble();
            if (double.IsNaN(A) || double.IsNaN(B) || double.IsNaN(C) || double.IsNaN(Alpha) || double.IsNaN(Beta) || double.IsNaN(Gamma))
                return (null, null);
        }
        catch { return (null, null); }
        string SgName = s[6];

        SgName = SgName.Replace("_", "sub");
        bool isAsterisk = SgName.Contains('*');
        SgName = SgName.Replace("*", "");

        if (SgName.Contains(":2"))
            isAsterisk = true;
        SgName = SgName.Replace(":1", "");
        SgName = SgName.Replace(":2", "");

        #region 空間群の場合分け

        if (SgName == "Pm3") SgName = "Pm-3";
        else if (SgName == "Pn3") SgName = "Pn-3";
        else if (SgName == "Fm3") SgName = "Fm-3";
        else if (SgName == "Fd3") SgName = "Fd-3";
        else if (SgName == "Im3") SgName = "Im-3";
        else if (SgName == "Pa3") SgName = "Pa-3";
        else if (SgName == "Ia3") SgName = "Ia-3";

        else if (SgName == "Pm3m") SgName = "Pm-3m";
        //else if (SgName == "Pn3n") SgName = "Pm-3m";
        else if (SgName == "Pn3n") SgName = "Pn-3n"; // 260718Cl: Pn3n (SG222) が Pm-3m (SG221) に誤マップされていたコピペバグを修正 (前後の行は全て文字保存の変換)
        else if (SgName == "Pm3n") SgName = "Pm-3n";
        else if (SgName == "Pn3m") SgName = "Pn-3m";
        else if (SgName == "Fm3m") SgName = "Fm-3m";
        else if (SgName == "Fm3c") SgName = "Fm-3c";
        else if (SgName == "Fd3m") SgName = "Fd-3m";
        else if (SgName == "Fd3c") SgName = "Fd-3c";
        else if (SgName == "Im3m") SgName = "Im-3m";
        else if (SgName == "Ia3d") SgName = "Ia-3d";
        else if (SgName == "P4/m-32/m") SgName = "Pm-3m";

        else if (SgName == "I2sub1/a-3") SgName = "Ia-3";

        else if (SgName == "R-32/c") SgName = "R-3c";

        else if (SgName == "P2" && Alpha == 90.0 && Gamma == 90.0) SgName = "P121";
        else if (SgName == "P2" && Alpha == 90.0 && Beta == 90.0) SgName = "P112";
        else if (SgName == "P2" && Beta == 90.0 && Gamma == 90.0) SgName = "P211";
        else if (SgName == "P2sub1" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12sub11";
        else if (SgName == "P2sub1" && Alpha == 90.0 && Beta == 90.0) SgName = "P112sub1";
        else if (SgName == "P2sub1" && Beta == 90.0 && Gamma == 90.0) SgName = "P2sub111";
        else if (SgName == "C2" && Alpha == 90.0 && Gamma == 90.0) SgName = "C121";
        else if (SgName == "A2" && Alpha == 90.0 && Gamma == 90.0) SgName = "A121";
        else if (SgName == "I2" && Alpha == 90.0 && Gamma == 90.0) SgName = "I121";
        else if (SgName == "A2" && Alpha == 90.0 && Beta == 90.0) SgName = "A112";
        else if (SgName == "B2" && Alpha == 90.0 && Beta == 90.0) SgName = "B112";
        else if (SgName == "I2" && Alpha == 90.0 && Beta == 90.0) SgName = "I112";
        else if (SgName == "B2" && Beta == 90.0 && Gamma == 90.0) SgName = "B211";
        else if (SgName == "C2" && Beta == 90.0 && Gamma == 90.0) SgName = "C211";
        else if (SgName == "I2" && Beta == 90.0 && Gamma == 90.0) SgName = "I211";
        else if (SgName == "Pm" && Alpha == 90.0 && Gamma == 90.0) SgName = "P1m1";
        else if (SgName == "Pm" && Alpha == 90.0 && Beta == 90.0) SgName = "P11m";
        else if (SgName == "Pm" && Beta == 90.0 && Gamma == 90.0) SgName = "Pm11";
        else if (SgName == "Pc" && Alpha == 90.0 && Gamma == 90.0) SgName = "P1c1";
        else if (SgName == "Pn" && Alpha == 90.0 && Gamma == 90.0) SgName = "P1n1";
        else if (SgName == "Pa" && Alpha == 90.0 && Gamma == 90.0) SgName = "P1a1";
        else if (SgName == "Pa" && Alpha == 90.0 && Beta == 90.0) SgName = "P11a";
        else if (SgName == "Pn" && Alpha == 90.0 && Beta == 90.0) SgName = "P11n";
        else if (SgName == "Pb" && Alpha == 90.0 && Beta == 90.0) SgName = "P11b";
        else if (SgName == "Pb" && Beta == 90.0 && Gamma == 90.0) SgName = "Pb11";
        else if (SgName == "Pn" && Beta == 90.0 && Gamma == 90.0) SgName = "Pn11";
        else if (SgName == "Pc" && Beta == 90.0 && Gamma == 90.0) SgName = "Pc11";
        else if (SgName == "Cm" && Alpha == 90.0 && Gamma == 90.0) SgName = "C1m1";
        else if (SgName == "Am" && Alpha == 90.0 && Gamma == 90.0) SgName = "A1m1";
        else if (SgName == "Im" && Alpha == 90.0 && Gamma == 90.0) SgName = "I1m1";
        else if (SgName == "Am" && Alpha == 90.0 && Beta == 90.0) SgName = "A11m";
        else if (SgName == "Bm" && Alpha == 90.0 && Beta == 90.0) SgName = "B11m";
        else if (SgName == "Im" && Alpha == 90.0 && Beta == 90.0) SgName = "I11m";
        else if (SgName == "Bm" && Beta == 90.0 && Gamma == 90.0) SgName = "Bm11";
        else if (SgName == "Cm" && Beta == 90.0 && Gamma == 90.0) SgName = "Cm11";
        else if (SgName == "Im" && Beta == 90.0 && Gamma == 90.0) SgName = "Im11";
        else if (SgName == "Cc" && Alpha == 90.0 && Gamma == 90.0) SgName = "C1c1";
        else if (SgName == "An" && Alpha == 90.0 && Gamma == 90.0) SgName = "A1n1";
        else if (SgName == "Ia" && Alpha == 90.0 && Gamma == 90.0) SgName = "I1a1";
        else if (SgName == "Aa" && Alpha == 90.0 && Gamma == 90.0) SgName = "A1a1";
        else if (SgName == "Cn" && Alpha == 90.0 && Gamma == 90.0) SgName = "C1n1";
        else if (SgName == "Ic" && Alpha == 90.0 && Gamma == 90.0) SgName = "I1c1";
        else if (SgName == "Aa" && Alpha == 90.0 && Beta == 90.0) SgName = "A11a";
        else if (SgName == "Bn" && Alpha == 90.0 && Beta == 90.0) SgName = "B11n";
        else if (SgName == "Ib" && Alpha == 90.0 && Beta == 90.0) SgName = "I11b";
        else if (SgName == "Bb" && Alpha == 90.0 && Beta == 90.0) SgName = "B11b";
        else if (SgName == "An" && Alpha == 90.0 && Beta == 90.0) SgName = "A11n";
        else if (SgName == "Ia" && Alpha == 90.0 && Beta == 90.0) SgName = "I11a";
        else if (SgName == "Bb" && Beta == 90.0 && Gamma == 90.0) SgName = "Bb11";
        else if (SgName == "Cn" && Beta == 90.0 && Gamma == 90.0) SgName = "Cn11";
        else if (SgName == "Ic" && Beta == 90.0 && Gamma == 90.0) SgName = "Ic11";
        else if (SgName == "Cc" && Beta == 90.0 && Gamma == 90.0) SgName = "Cc11";
        else if (SgName == "Bn" && Beta == 90.0 && Gamma == 90.0) SgName = "Bn11";
        else if (SgName == "Ib" && Beta == 90.0 && Gamma == 90.0) SgName = "Ib11";
        else if (SgName == "P2/m" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12/m1";
        else if (SgName == "P2/m" && Alpha == 90.0 && Beta == 90.0) SgName = "P112/m";
        else if (SgName == "P2/m" && Beta == 90.0 && Gamma == 90.0) SgName = "P2/m11";
        // 261226Cl 変更 (3 行): 照合する名前を "P2sub/m" から "P2sub1/m" へ直した。以前は P 21/m がどれにも当たらず、b 軸以外の設定でも b 軸の設定で読んでいた
        else if (SgName == "P2sub1/m" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12sub1/m1";
        else if (SgName == "P2sub1/m" && Alpha == 90.0 && Beta == 90.0) SgName = "P112sub1/m";
        else if (SgName == "P2sub1/m" && Beta == 90.0 && Gamma == 90.0) SgName = "P2sub1/m11";
        else if (SgName == "C2/m" && Alpha == 90.0 && Gamma == 90.0) SgName = "C12/m1";
        else if (SgName == "A2/m" && Alpha == 90.0 && Gamma == 90.0) SgName = "A12/m1";
        else if (SgName == "I2/m" && Alpha == 90.0 && Gamma == 90.0) SgName = "I12/m1";
        else if (SgName == "A2/m" && Alpha == 90.0 && Beta == 90.0) SgName = "A112/m";
        else if (SgName == "B2/m" && Alpha == 90.0 && Beta == 90.0) SgName = "B112/m";
        else if (SgName == "I2/m" && Alpha == 90.0 && Beta == 90.0) SgName = "I112/m";
        else if (SgName == "B2/m" && Beta == 90.0 && Gamma == 90.0) SgName = "B2/m11";
        else if (SgName == "C2/m" && Beta == 90.0 && Gamma == 90.0) SgName = "C2/m11";
        else if (SgName == "I2/m" && Beta == 90.0 && Gamma == 90.0) SgName = "I2/m11";
        else if (SgName == "P2/c" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12/c1";
        else if (SgName == "P2/n" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12/n1";
        else if (SgName == "P2/a" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12/a1";
        else if (SgName == "P2/a" && Alpha == 90.0 && Beta == 90.0) SgName = "P112/a";
        else if (SgName == "P2/n" && Alpha == 90.0 && Beta == 90.0) SgName = "P112/n";
        else if (SgName == "P2/b" && Alpha == 90.0 && Beta == 90.0) SgName = "P112/b";
        else if (SgName == "P2/b" && Beta == 90.0 && Gamma == 90.0) SgName = "P2/b11";
        else if (SgName == "P2/n" && Beta == 90.0 && Gamma == 90.0) SgName = "P2/n11";
        else if (SgName == "P2/c" && Beta == 90.0 && Gamma == 90.0) SgName = "P2/c11";
        else if (SgName == "P2sub1/c" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12sub1/c1";
        else if (SgName == "P2sub1/n" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12sub1/n1";
        else if (SgName == "P2sub1/a" && Alpha == 90.0 && Gamma == 90.0) SgName = "P12sub1/a1";
        else if (SgName == "P2sub1/a" && Alpha == 90.0 && Beta == 90.0) SgName = "P112sub1/a";
        else if (SgName == "P2sub1/n" && Alpha == 90.0 && Beta == 90.0) SgName = "P112sub1/n";
        else if (SgName == "P2sub1/b" && Alpha == 90.0 && Beta == 90.0) SgName = "P112sub1/b";
        else if (SgName == "P2sub1/b" && Beta == 90.0 && Gamma == 90.0) SgName = "P2sub1/b11";
        else if (SgName == "P2sub1/n" && Beta == 90.0 && Gamma == 90.0) SgName = "P2sub1/n11";
        else if (SgName == "P2sub1/c" && Beta == 90.0 && Gamma == 90.0) SgName = "P2sub1/c11";
        else if (SgName == "C2/c" && Alpha == 90.0 && Gamma == 90.0) SgName = "C12/c1";
        else if (SgName == "A2/n" && Alpha == 90.0 && Gamma == 90.0) SgName = "A12/n1";
        else if (SgName == "I2/a" && Alpha == 90.0 && Gamma == 90.0) SgName = "I12/a1";
        else if (SgName == "A2/a" && Alpha == 90.0 && Gamma == 90.0) SgName = "A12/a1";
        else if (SgName == "C2/n" && Alpha == 90.0 && Gamma == 90.0) SgName = "C12/n1";
        else if (SgName == "I2/c" && Alpha == 90.0 && Gamma == 90.0) SgName = "I12/c1";
        else if (SgName == "A2/a" && Alpha == 90.0 && Beta == 90.0) SgName = "A112/a";
        else if (SgName == "B2/n" && Alpha == 90.0 && Beta == 90.0) SgName = "B112/n";
        else if (SgName == "I2/b" && Alpha == 90.0 && Beta == 90.0) SgName = "I112/b";
        else if (SgName == "B2/b" && Alpha == 90.0 && Beta == 90.0) SgName = "B112/b";
        else if (SgName == "A2/n" && Alpha == 90.0 && Beta == 90.0) SgName = "A112/n";
        else if (SgName == "I2/a" && Alpha == 90.0 && Beta == 90.0) SgName = "I112/a";
        else if (SgName == "B2/b" && Beta == 90.0 && Gamma == 90.0) SgName = "B2/b11";
        else if (SgName == "C2/n" && Beta == 90.0 && Gamma == 90.0) SgName = "C2/n11";
        else if (SgName == "I2/c" && Beta == 90.0 && Gamma == 90.0) SgName = "I2/c11";
        else if (SgName == "C2/c" && Beta == 90.0 && Gamma == 90.0) SgName = "C2/c11";
        else if (SgName == "B2/n" && Beta == 90.0 && Gamma == 90.0) SgName = "B2/n11";
        else if (SgName == "I2/b" && Beta == 90.0 && Gamma == 90.0) SgName = "I2/b11";

        else if (SgName == "C2sub1" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12sub11"; extra = "C"; }
        else if (SgName == "C2sub1" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112sub1"; extra = "C"; }
        else if (SgName == "C2sub1" && Beta == 90.0 && Gamma == 90.0) { SgName = "P2sub111"; extra = "C"; }
        else if (SgName == "C2/a" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12/a1"; extra = "C"; }
        else if (SgName == "C2/a" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112/a"; extra = "C"; }
        else if (SgName == "C2sub1/a" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12sub1/a1"; extra = "C"; }
        else if (SgName == "C2sub1/a" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112sub1/a"; extra = "C"; }

        else if (SgName == "F2/m" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12/m1"; extra = "F"; }
        else if (SgName == "F2/m" && Beta == 90.0 && Gamma == 90.0) { SgName = "P2/m11"; extra = "F"; }
        else if (SgName == "F2/m" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112/m"; extra = "F"; }

        else if (SgName == "B2sub1" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12sub11"; extra = "B"; }
        else if (SgName == "B2sub1" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112sub1"; extra = "B"; }
        else if (SgName == "B2sub1" && Beta == 90.0 && Gamma == 90.0) { SgName = "P2sub111"; extra = "B"; }
        else if (SgName == "B2sub1/m" && Alpha == 90.0 && Gamma == 90.0) { SgName = "P12sub1/m1"; extra = "B"; }
        else if (SgName == "B2sub1/m" && Alpha == 90.0 && Beta == 90.0) { SgName = "P112sub1/m"; extra = "B"; }
        else if (SgName == "B2sub1/m" && Beta == 90.0 && Gamma == 90.0) { SgName = "P2sub1/m11"; extra = "B"; }
        
        else if (SgName == "Imab" && Beta == 90.0 && Gamma == 90.0) { SgName = "Pmab"; extra = "I"; }

        else if (SgName == "F4/mmm") { SgName = "P4/mmm"; extra = "F"; }

        #endregion 空間群の場合分け (261230Cl 訂正)

        //文字列を含んでいて、かつ、文字数が少ない空間群を選択する (C1とC121などを見分けるため)
        int length = int.MaxValue;

        var sg = SymmetryStatic.SpaceGroupListWithoutSpace;
        for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
        {
            if (sg[i].Length < length)
            {
                var sg_list = new List<string>([sg[i]]);

                if (sg[i].Contains('e'))
                {
                    sg_list.Add(sg[i].Replace('e', 'a'));
                    sg_list.Add(sg[i].Replace('e', 'b'));
                    sg_list.Add(sg[i].Replace('e', 'c'));
                }

                if (sg_list.Any(s => s.IndexOf(SgName, 0) != -1))
                {
                    symmetrySeriesNumber = i;
                    length = sg[i].Length;
                }
            }
        }
        if (symmetrySeriesNumber == -1)
            return (null, null);
        //Rhombohedoralのときの処置
        if (A == B && B == C && Alpha == Beta && Beta == Gamma && SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupHMStr.Contains("Hex", StringComparison.CurrentCulture))
            symmetrySeriesNumber++;

        //Asteriskの時(2nd setting)の処理
        if (isAsterisk && sg[symmetrySeriesNumber].EndsWith("(1)", Ord))
            symmetrySeriesNumber++;


        if (symmetrySeriesNumber >= 0)
        {
            var r = new Random();
            return (new Crystal2
            {

                CellTexts = [s[0], s[1], s[2], s[3], s[4], s[5]],
                sym = (short)symmetrySeriesNumber,
                argb = Color.FromArgb(r.Next(255), r.Next(255), r.Next(255)).ToArgb()
            },extra);
        }
        else
            return (null, null);
    }

    private static double ConvertToDouble(string str, bool IsHex = false)
    {
        try
        {
            if (str.Trim().Length == 0)
                return 0;
            else if (str.IndexOf('/') > 0)
            {
                var temp = str.Split('/', true);
                //return temp.Length == 2 ? Convert.ToDouble(temp[0]) / Convert.ToDouble(temp[1]) : 0; // 261111Cl 変更前
                return temp.Length == 2 ? Convert.ToDouble(temp[0], Inv) / Convert.ToDouble(temp[1], Inv) : 0; // 261111Cl 変更: Invariant で読む
            }
            else if (IsHex)
            {
                if (str.Contains(".0833")) return 1.0 / 12.0;
                else if (str.Contains(".1667")) return 1.0 / 6.0;
                else if (str.Contains(".16667")) return 1.0 / 6.0;
                else if (str.Contains(".166667")) return 1.0 / 6.0;
                else if (str.Contains(".333333")) return 1.0 / 3.0;
                else if (str.Contains(".33333")) return 1.0 / 3.0;
                else if (str.Contains(".3333")) return 1.0 / 3.0;
                else if (str.Contains(".4167")) return 5.0 / 12.0;
                else if (str.Contains(".5833")) return 7.0 / 12.0;
                else if (str.Contains(".666667")) return 2.0 / 3.0;
                else if (str.Contains(".66667")) return 2.0 / 3.0;
                else if (str.Contains(".6667")) return 2.0 / 3.0;
                else if (str.Contains(".8333")) return 5.0 / 6.0;
                else if (str.Contains(".9167")) return 11.0 / 12.0;

                if (str.Contains(",0833")) return 1.0 / 12.0;
                else if (str.Contains(",1667")) return 1.0 / 6.0;
                else if (str.Contains(",16667")) return 1.0 / 6.0;
                else if (str.Contains(",166667")) return 1.0 / 6.0;
                else if (str.Contains(",333333")) return 1.0 / 3.0;
                else if (str.Contains(",33333")) return 1.0 / 3.0;
                else if (str.Contains(",3333")) return 1.0 / 3.0;
                else if (str.Contains(",4167")) return 5.0 / 12.0;
                else if (str.Contains(",5833")) return 7.0 / 12.0;
                else if (str.Contains(",666667")) return 2.0 / 3.0;
                else if (str.Contains(",66667")) return 2.0 / 3.0;
                else if (str.Contains(",6667")) return 2.0 / 3.0;
                else if (str.Contains(",8333")) return 5.0 / 6.0;
                else if (str.Contains(",9167")) return 11.0 / 12.0;
            }

            //return Convert.ToDouble(str); // 261111Cl 変更前
            return Convert.ToDouble(str, Inv); // 261111Cl 変更: Invariant で読む (小数点がカンマの環境で AMC の原点シフト "0.25" が 25 になっていた)
        }
        catch
        {
            return 0;
        }
    }

    #endregion

    #region CIFファイルの読み込み
    static readonly Random rnd = Random.Shared;

    static readonly FrozenSet<string> ignoreWords1 = ["_shelx_hkl_file", "_shelxl_hkl_file", "_shelx_fab_file", "_shelx_res_file", "_shelxl_res_file", "_iucr_refine_reflections_details"];//語尾に何もつかない

    static readonly FrozenSet<string> ignoreWords2 = ["_shelx_hkl_", "_shelx_fab_", "_shelx_res_"];//語尾に fileかchecksumがつく

    static readonly FrozenSet<string> ignoreWords3 = ["_refln", "_geom", "_platon", "_diffrn_refln"];
    // private static Crystal2? ConvertFromCIF(string fileName) // 261219Cl 変更前
    private static Crystal2? ConvertFromCIF(string fileName, CifReadReport? report = null) // 261219Cl 変更: report を追加
    {
        //260805Cl 変更: 本文をテキスト版 ConvertFromCifText へ抽出 (ReciPro マクロ Crystal.LoadCifText 用)。処理内容は不変
        using var reader = new StreamReader(fileName);
        // return ConvertFromCifText(reader.ReadToEnd()); // 261219Cl 変更前
        return ConvertFromCifText(reader.ReadToEnd(), report: report); // 261219Cl 変更
    }

    /// <summary>261219Cl 追加: CIF にデータブロックが 2 つ以上あるとき、格子と原子の席を持つ最初のブロック (構造のブロック) の文章だけを返す。
    /// 以前はファイル全体を 1 つとして読み、空間群の名前・対称操作・異方性の温度因子をすべてのブロックから集めたので、後ろのブロック
    /// (論文の補足資料の別の温度・別の相) の値が混ざりえた。また、ブロックの境の data_ の行が直前のループの値として読まれ、そのループが捨てられていた
    /// (codex2 261219 a2 §3)。書誌だけのブロック (補足資料の data_global など) も読まない (codex2 261219 a3 §2。前に足すと、その複数行の文字列の中の
    /// 行が空間群として読まれ、別の文献の物質名・著者も混ざった。別のブロックの書誌を失う方が、構造が混ざるより良い)。
    /// ブロックの区切りは Crystallography.Mcp の InputImport.SplitBlocks と同じ規則 (行頭の ';' で囲まれた文字列の中は見ない。data_ は大文字小文字・行頭の空白を問わない)。
    /// データブロックが 1 つ以下なら、元の文章をそのまま返す (従来どおり)。2 つ以上あって構造のブロックが無ければ null
    /// (格子だけのブロックと原子だけのブロックを合わせて 1 つの結晶にしない。codex2 261219 a3 §3)</summary>
    // private static string SelectStructureBlock(string cifText, CifReadReport? report) // 261219Cl 変更前
    private static string? SelectStructureBlock(string cifText, CifReadReport? report) // 261219Cl 変更: 構造のブロックが無ければ null
    {
        var blocks = new List<(string DataLine, StringBuilder Body, HashSet<string> Tags)>();
        var inText = false;
        foreach (var line in cifText.Replace("\r\n", "\n").Replace('\r', '\n').Split('\n'))
        {
            if (line.StartsWith(';')) inText = !inText;
            else if (!inText)
            {
                var s = line.TrimStart();
                if (s.StartsWith("data_", StringComparison.OrdinalIgnoreCase))
                {
                    blocks.Add((s.TrimEnd(), new StringBuilder(), new HashSet<string>(StringComparer.Ordinal)));
                    continue;
                }
                if (s.StartsWith('_') && blocks.Count > 0)
                    blocks[^1].Tags.Add(s.Split([' ', '\t'], 2)[0].ToLowerInvariant());
            }
            if (blocks.Count > 0) blocks[^1].Body.Append(line).Append('\n');
        }
        if (blocks.Count < 2) return cifText;
        var structures = blocks.Where(b => b.Tags.Contains("_cell_length_a") && b.Tags.Contains("_atom_site_fract_x")).ToList();
        // if (structures.Count == 0) return cifText; // 261219Cl 変更前
        if (structures.Count == 0) return null; // 261219Cl 変更 (codex2 a3 §3)
        var chosen = structures[0];
        if (report != null) (report.StructureBlocks, report.BlockName) = (structures.Count, chosen.DataLine[5..].Trim());
        // var sb = new StringBuilder(chosen.DataLine).Append('\n'); // 261219Cl 変更前 (4 行): 書誌だけのブロックを前に足していた
        // foreach (var b in blocks.Where(b => !b.Tags.Any(t => t.StartsWith("_cell_", Ord) || t.StartsWith("_symmetry_", Ord) || t.StartsWith("_space_group", Ord) || t.StartsWith("_atom_site", Ord))))
        //     sb.Append(b.Body);
        // return sb.Append(chosen.Body).ToString();
        return $"{chosen.DataLine}\n{chosen.Body}"; // 261219Cl 変更 (codex2 a3 §2)
    }

    /// <summary>260805Cl 追加: CIF ファイルの内容 (テキストそのもの) から Crystal2 を生成する。ReciPro マクロ Crystal.LoadCifText 用の入口。</summary>
    // public static Crystal2 ConvertFromCifText(string cifText) // 261211Cl 変更前
    /// <param name="skippedSites">261211Cl 追加: 元素を決められずに落とした席のラベルを入れる (null なら集めない)。MCP の import_input が、席の脱落を黙って通さないために使う</param>
    // public static Crystal2? ConvertFromCifText(string cifText, List<string>? skippedSites = null) // 261219Cl 変更前
    /// <param name="report">261219Cl 追加: 利用者に知らせる事柄 (複数の構造・読まなかった席・空間群を決められない) を入れる。null なら集めない。
    /// skippedSites が null なら、読まなかった席は report.SkippedSites に入れる</param>
    public static Crystal2? ConvertFromCifText(string cifText, List<string>? skippedSites = null, CifReadReport? report = null)
    {
        skippedSites ??= report?.SkippedSites; // 261219Cl 追加
        // cifText = SelectStructureBlock(cifText, report); // 261219Cl 追加: データブロックが複数なら、最初の構造のブロックだけを読む // 261219Cl 変更前
        if (SelectStructureBlock(cifText, report) is not { } selected) return null; // 261219Cl 変更: データブロックが複数なら最初の構造のブロックだけを読む。構造のブロックが無ければ読まない
        cifText = selected;
        string[] str;
        {
            var strTemp = cifText;
            Replace(ref strTemp, "\r\n", "\n");
            Replace(ref strTemp, "\r", "\n");

            //EscapeString(ref strTemp); // 261227Cl 変更前: DecodeValue で、語に分けた後に戻す ("The &quot;A&quot; phase" の囲みが途中で終わらないように)
            Replace(ref strTemp, "&nbsp;", " "); // 261227Cl 追加: 空白は語の区切りなので、ここで戻す

            foreach (var word in ignoreWords1 )
            {
                if (strTemp.Contains(word + "\n;"))
                {
                    int start = strTemp.IndexOf(word + "\n;");
                    //int end = strTemp.IndexOf("\n;", start + word.Length + 3); // 261227Cl 変更前: 中身が空の値 (; の次の行がすぐ ;) の閉じを見落とし、後ろの ; の値までの項目を全部消していた
                    int end = strTemp.IndexOf("\n;", start + word.Length + 2); // 261227Cl 変更
                    if (end > start && end + 3 < strTemp.Length)
                        strTemp = string.Concat(strTemp[..start], strTemp[(end + 3)..]);
                }
            }

            str = strTemp.Split('\n', true);
        }

        // 261111Cl 変更: 行の削除は List<string> の RemoveRange (その場で詰める) で行う。旧は消すたびに配列全体を作り直していた (O(N²))。
        // 探す条件・消す範囲・順序は旧と同じ。最後に配列へ戻す
        //var lines = new List<string>(str); // 261111Cl 追加 // 261227Cl 変更前
        var lines = JoinValues(str); // 261227Cl 変更: 注釈を除き、囲まれた値を 1 つの語にする処理を、ConvertFromCIF からここへ移した
        foreach (var word in ignoreWords2)
        {
            int start = -1, end = -1;
            //while ((start = Array.IndexOf( str, word + "file")) > -1 && // 261111Cl 変更前 (3 行)
            //    (end =Array.FindIndex(str, s => s.StartsWith(word + "checksum", Ord))) > -1)
            //    RemoveRange(ref str, Math.Min(start, end), Math.Abs(start - end) + 1);
            while ((start = lines.IndexOf(word + "file")) > -1 &&
                (end = lines.FindIndex(s => s.StartsWith(word + "checksum", Ord))) > -1)
                lines.RemoveRange(Math.Min(start, end), Math.Abs(start - end) + 1);
        }


        foreach (var word in ignoreWords3)
        {
            int start = -1;
            int from = 0; // 261111Cl 追加: 次に探し始める行。前回見つけた行の 1 つ前 (start) より前の行は一致せず、消されもしないので、そこから探しても旧 (毎回先頭から) と同じ
            //while ((start = Array.FindIndex(str, s => s.Trim().StartsWith(word, Ord)) - 1) > -1) // 261111Cl 変更前
            while ((start = lines.FindIndex(from, s => s.Trim().StartsWith(word, Ord)) - 1) > -1)
            {
                from = start; // 261111Cl 追加
                //if (str[start] == "loop_") // 261111Cl 変更前 (この中の str[…] を lines[…] に、RemoveRange を lines.RemoveRange にした)
                // 261219Cl 変更 (この中の 3 か所): 行頭・行末の空白を許す。SHELXL-97 などの CIF は全ての行に空白が付く ("loop_ "、" _geom_bond_…") ので、
                //   以前は loop_ の行と見分けられずにタグの行だけを消し、ラベルの無い loop_ が残って ConvertFromCIF が 0 で割り、ファイル全体が開けなかった
                //   (American Mineralogist の補足資料。codex2 261219 の議論の後の確認で判明)
                // if (lines[start] == "loop_") // 261219Cl 変更前
                if (lines[start].Trim() == "loop_")
                {
                    var end = start + 1;
                    //while (str[end].StartsWith(word, Ord)) // 261111Cl 変更前
                    // while ((end < lines.Count ? lines[end] : throw new IndexOutOfRangeException()).StartsWith(word, Ord)) // 261111Cl 変更: 末尾を越えたときの例外も旧 (配列) と同じ型にする // 261219Cl 変更前
                    //while ((end < lines.Count ? lines[end] : throw new IndexOutOfRangeException()).TrimStart().StartsWith(word, Ord)) // 261219Cl 変更 // 261227Cl 変更前
                    while (end < lines.Count && lines[end].TrimStart().StartsWith(word, Ord)) // 261227Cl 変更: 値の無い表で終わる CIF も読む (例外にしない)
                        end++;

                    //for (; end < str.Length; end++) // 261111Cl 変更前 (4 行)
                    //    if (str[end] == "loop_" || str[end].StartsWith("_", Ord) || str[end].StartsWith("#", Ord))
                    //        break;
                    //RemoveRange(ref str, start, end - start);
                    for (; end < lines.Count; end++)
                        // if (lines[end] == "loop_" || lines[end].StartsWith("_", Ord) || lines[end].StartsWith("#", Ord)) // 261219Cl 変更前
                        if (lines[end].Trim() == "loop_" || lines[end].TrimStart().StartsWith('_') || lines[end].StartsWith('#')) // 261219Cl 変更 (注釈は従来どおり 1 桁目の # だけ)
                            break;
                    lines.RemoveRange(start, end - start);
                }
                else
                {
                    //RemoveAt(ref str, start + 1); // 261105Cl 変更前
                    // 261105Cl 変更: loop_ の外の単独のタグは、値もいっしょに消す。値が ; で囲まれた複数行のときは閉じの ; の行まで。
                    // 以前はタグの行だけを消して ; の文章を残したため、文章が直前のループの行として読まれ、ループ全体が読めなくなっていた。
                    // SHELXL の CIF では _geom_special_details が _atom_site_aniso のループの直後に来るので、異方性の温度因子が全部捨てられていた
                    // (tools/EbsdCheck/testdata/koseki_cif/888769.cif など。tools/AdpCheck realcif)
                    var tag = start + 1;
                    var last = tag;
                    // 値はタグの次の「コメントでない行」にある。タグと値の間のコメント行もいっしょに消す (Codex2 r3。以前はタグとコメントだけを消して値を残していた)
                    var next = tag + 1;
                    //while (next < str.Length && str[next].TrimStart().StartsWith('#')) // 261111Cl 変更前 (12 行。str → lines、RemoveRange → lines.RemoveRange)
                    //    next++;
                    //if (next < str.Length && str[next].StartsWith(';'))
                    //{
                    //    last = next + 1;
                    //    while (last < str.Length - 1 && !str[last].StartsWith(';'))
                    //        last++;
                    //}
                    //else if (next < str.Length && str[tag].Trim().Split((char[])null, StringSplitOptions.RemoveEmptyEntries).Length == 1
                    //    && !str[next].TrimStart().StartsWith('_') && !str[next].TrimStart().StartsWith("loop_", Ord) && !str[next].StartsWith("data_", Ord))
                    //    last = next; // タグだけの行で、値が次の (コメントでない) 行にあるとき
                    //RemoveRange(ref str, tag, last - tag + 1);
                    while (next < lines.Count && lines[next].TrimStart().StartsWith('#'))
                        next++;
                    //if (next < lines.Count && lines[next].StartsWith(';'))
                    //{
                    //    last = next + 1;
                    //    while (last < lines.Count - 1 && !lines[last].StartsWith(';'))
                    //        last++;
                    //} // 261227Cl 変更前: 複数行の値は、JoinValues で 1 行になっている
                    //else if (next < lines.Count &&
                    if (next < lines.Count && lines[tag].Trim().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries).Length == 1
                        && !lines[next].TrimStart().StartsWith('_') && !lines[next].TrimStart().StartsWith("loop_", Ord) && !lines[next].StartsWith("data_", Ord))
                        last = next; // タグだけの行で、値が次の (コメントでない) 行にあるとき
                    lines.RemoveRange(tag, last - tag + 1);
                }
            }
        }

        //return ConvertFromCIF(str); // 261111Cl 変更前
        // return ConvertFromCIF([.. lines]); // 261111Cl 変更 // 261211Cl 変更前
        // return ConvertFromCIF([.. lines], skippedSites); // 261211Cl 変更 // 261219Cl 変更前
        return ConvertFromCIF([.. lines], skippedSites, report); // 261219Cl 変更
    }

    /// <summary>261227Cl 追加: CIF の囲まれた値の先頭に付ける印。囲まれた値は、_ や loop_ や # で始まっていても、項目名や注釈ではない</summary>
    private const char ValueMark = '\u0001';

    /// <summary>261227Cl 追加: 囲まれた値を、空白を含まない 1 つの語にする (空白は薔に置き換える。空の値は空白 1 字)。戻すのは DecodeValue。
    /// 値の全体がもう一度囲まれているとき ('"P 41"' や、CIF 2.0 の三重の引用符) は、それも外す ('"A", "B"' のように、中に別の囲みがあるときは外さない)</summary>
    private static string EncodeValue(string value)
    {
        while (value.Length > 1 && value[0] is '\'' or '"' && ClosingQuote(value, 0) == value.Length - 1 && !value[..^1].Contains($" {value[0]}"))
            value = value[1..^1].Trim();
        return ValueMark + (value == "" ? "薔" : value.Replace(' ', '薔').Replace('\t', '薔'));
    }

    #region 測定についての項目 (261228Cl 追加)
    /// <summary>261228Cl 追加: Note に書く、測定についての CIF の項目</summary>
    private static readonly HashSet<string> MeasurementTags = new([
        "_cell_measurement_pressure", "_diffrn_ambient_pressure", "_diffrn_radiation_probe", "_diffrn_radiation_type", "_diffrn_radiation_wavelength",
        "_cod_struct_determination_method", "_cod_data_source_block", "_refine_ls_R_factor_gt", "_refine_ls_R_factor_obs", "_refine_ls_R_factor_all", "_pd_proc_ls_prof_wR_factor"], StringComparer.OrdinalIgnoreCase);

    /// <summary>261228Cl 追加: 粉末回折の項目。_pd_block_id や _pd_phase_name は、単結晶の CIF にもあるので、入れない</summary>
    [GeneratedRegex("^_pd_(?:meas_|proc_|calc_method$)", RegexOptions.IgnoreCase)]
    private static partial Regex PowderTag();

    /// <summary>261228Cl 追加: 特性 X 線の書き方 (MoK\a、Mo-K\a、Mo_K\a、MoK\=\a、MoKalpha、Cu K-alpha、Cu K\a~1~、Cu K/a など)。文の一部のこともある (X-ray Cu K\a mean)</summary>
    [GeneratedRegex(@"(?<![a-z])([a-z]{2})[\s_/-]*k[\s_~'?=\\/-]*(?:α|alpha|a)(?![a-z])[\s_~]*([12]?)[\s~]*", RegexOptions.IgnoreCase)]
    private static partial Regex CharacteristicLine();

    /// <summary>261228Cl 追加: 元素の書いていない Kα (K\a~1~)。放射光の CIF にもあるので、線源の名前としては採らない (波長だけを書く)</summary>
    [GeneratedRegex(@"^[\W_]*k[\W_]*(?:α|alpha|a)[\W_]*[12]?[\W_]*$", RegexOptions.IgnoreCase)]
    private static partial Regex LineWithoutElement();

    /// <summary>261228Cl 追加: 数だけの値 (0.71073、1.0660(1)、2.6e+05(5)、1.33(5)E6)。圧力だけは、単位まで書いた 3.70(5)GPa も</summary>
    [GeneratedRegex(@"^([0-9]*\.?[0-9]+\.?)(e[-+]?[0-9]{1,2})?(?:\([0-9.]+\))?(e[-+]?[0-9]{1,2})?(GPa)?$", RegexOptions.IgnoreCase)]
    private static partial Regex PlainNumber();

    /// <summary>261228Cl 追加: text が数なら、その値。それ以外は 0。圧力は GPa で返す (決まりでは kPa。「1 100 000」のように、桁を空白で区切ったものもある)</summary>
    private static decimal MeasuredNumber(string text, bool isPressure = false)
        => PlainNumber().Match(isPressure ? text.Replace(" ", "") : text) is { Success: true } m && (isPressure || !m.Groups[4].Success)
            && decimal.TryParse(m.Groups[1].Value + m.Groups[2].Value + m.Groups[3].Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var value)
            ? !isPressure || m.Groups[4].Success ? value
                : value is >= 99_900 and <= 102_000 ? 0 // 100000 や 101325 は、常圧を Pa で書いたものかもしれない (COD に両方ある)
                : value / 1_000_000 : 0;

    /// <summary>261228Cl 追加: 測定した圧力・粉末・線源と波長・R 因子を、Note の文にする (作者の指示)。決まりどおりの値だけを書き、読み方の分からない値と、CIF の中で食い違う値は書かない。
    /// 圧力は 10 MPa (0.01 GPa) 以上のときだけ (常圧と、GPa のつもりで書いた「2.98」は書かない)。R は 1 以下のときだけ (1 を超えるものは、% か別の量かが分からない)</summary>
    private static IEnumerable<string> MeasurementNotes(Dictionary<string, List<string>> measured, bool isPowder)
    {
        string text(string tag) => measured.TryGetValue(tag, out var all) ? all[0].StartsWith('.') ? "0" + all[0] : all[0] : ""; // .039 → 0.039

        // 圧力。温度と同じく、格子の欄を使い、無ければ回折の欄。1 % を超えて違えば両方
        var pressures = new[] { (Name: "Cell", Tag: "_cell_measurement_pressure"), (Name: "Diffraction data", Tag: "_diffrn_ambient_pressure") }.Select(p => (p.Name, GPa: MeasuredNumber(text(p.Tag), true))).Where(p => p.GPa is >= 0.01m and < 1000).ToArray();
        // 元のブロック名に「1.18GPa」と書いてあれば、それと合うものだけ (欄の桁か単位の間違い。COD 2021878 は 11800000、1520201 は 14.4 GPa を 14400)
        var named = Regex.Matches(text("_cod_data_source_block"), @"([0-9]+\.[0-9]+)[\s_-]*GPa", RegexOptions.IgnoreCase).Select(m => MeasuredNumber(m.Groups[1].Value)).ToArray();
        if (named.Length > 0) pressures = Array.FindAll(pressures, p => named.Any(n => Math.Abs(p.GPa - n) <= Math.Max(p.GPa, n) * 0.15m + 0.02m));
        if (pressures.Length == 2 && Math.Abs(pressures[0].GPa - pressures[1].GPa) <= pressures[0].GPa / 100) pressures = pressures[..1];
        foreach (var (at, gpa) in pressures) yield return FormattableString.Invariant($"{at} measured at {gpa:0.######} GPa.");

        List<string> how = [];
        isPowder |= text("_cod_struct_determination_method").Equals("powder diffraction", StringComparison.OrdinalIgnoreCase);
        if (isPowder) how.Add("Powder diffraction.");
        // 種類か線源が 2 通りあれば、いくつかの測定を並べた CIF で、どれでこの構造を決めたかが分からない。Cu Kα1 と Cu Kα2 が並ぶのは、1 つの線源
        var types = measured.GetValueOrDefault("_diffrn_radiation_type", []).FindAll(t => !LineWithoutElement().IsMatch(t));
        if (types.Select(t => CharacteristicLine().Match(t) is { Success: true } line && line.Length == t.Length ? line.Groups[1].Value : t).Distinct(StringComparer.OrdinalIgnoreCase).Count() <= 1
            && measured.GetValueOrDefault("_diffrn_radiation_probe", []).Distinct(StringComparer.OrdinalIgnoreCase).Count() <= 1
            && RadiationNote(types.FirstOrDefault(""), text("_diffrn_radiation_probe").ToLowerInvariant(), text("_diffrn_radiation_wavelength"), measured.GetValueOrDefault("_diffrn_radiation_wavelength")) is { } radiation)
            how.Add($"Radiation: {radiation}.");
        (string Name, string Tag)[] factors = isPowder ? [("Rwp", "_pd_proc_ls_prof_wR_factor")] : [("R", "_refine_ls_R_factor_gt"), ("R", "_refine_ls_R_factor_obs"), ("R (all reflections)", "_refine_ls_R_factor_all")];
        if (Array.Find(factors, f => MeasuredNumber(text(f.Tag)) is > 0 and <= 1) is { Tag: not null } factor) how.Add($"{factor.Name} = {text(factor.Tag)}.");
        if (how.Count > 0) yield return string.Join(' ', how);
    }

    /// <summary>261228Cl 追加: 線源と波長 (「Mo Kα, 0.71073 Å」)。無いときと、書いてあることが食い違うときは null。
    /// 食い違うもの: X 線・中性子・電子線のうちの 2 つを指す (neutron と MoK\a)、2 つの元素の Kα、Kα の波長が元素と合わない (MoK\a と 1.5418)、中性子なのに Mo や Cu の Kα の波長 (ひな形の値)、電子線の波長が長すぎるか、加速電圧と合わない</summary>
    private static string? RadiationNote(string type, string probe, string wavelength, List<string>? wavelengths)
    {
        var length = MeasuredNumber(wavelength) is > 0 and < 20 and var value ? value : 0;
        if (wavelengths?.Any(w => MeasuredNumber(w) is var other && Math.Abs(other - length) > length / 100) == true) length = 0; // Kα1 と Kα2 のほかに、離れた波長もある
        var line = CharacteristicLine().Match(type);
        var element = line.Success ? line.Groups[1].Value : type.StartsWith("Molybdenum", StringComparison.OrdinalIgnoreCase) ? "Mo" : type.StartsWith("Copper", StringComparison.OrdinalIgnoreCase) ? "Cu" : type.Length == 2 ? type : "";
        var z = AtomStatic.AtomicNumber(element.AsSpan(), caseSensitive: false);
        bool says(string word) => type.Contains(word, StringComparison.OrdinalIgnoreCase) || probe.Contains(word);
        var (isXray, isNeutron, isElectron) = (z > 0 || says("x-ray") || says("xray") || says("synchrotron"), says("neutron"), says("electron"));
        if (isXray && isNeutron || isNeutron && isElectron || isElectron && isXray) return null;
        if (CharacteristicLine().Matches(type).Select(m => m.Groups[1].Value).Distinct(StringComparer.OrdinalIgnoreCase).Count() > 1) return null; // 「MoK\a (CCD), CuK\a (Pbar)」
        if (!isElectron && Regex.IsMatch(type, @"[0-9]\s*k?eV", RegexOptions.IgnoreCase)) return null; // 「16,039 eV」。書いてある波長と合わないものがある
        if (length > 0 && z > 0 && !((double)length >= AtomStatic.CharacteristicXrayWavelength(z, XrayLine.Ka1) * 0.995 && (double)length <= AtomStatic.CharacteristicXrayWavelength(z, XrayLine.Ka2) * 1.005)) return null;
        if (isNeutron && length is 0.71073m or 1.5418m or 1.54178m or 1.54184m) return null;
        if (isElectron && length > 0 && (length > 0.1m || Regex.Match(type, @"([0-9]+)\s*ke?V", RegexOptions.IgnoreCase) is { Success: true } kV && Math.Abs((double)length / (UniversalConstants.Convert.EnergyToElectronWaveLength(double.Parse(kV.Groups[1].Value)) * 10) - 1) > 0.03)) return null;

        type = line.Success && line.Length == type.Length ? $"{char.ToUpperInvariant(type[0])}{char.ToLowerInvariant(type[1])} Kα{line.Groups[2].Value}"
            : !type.Any(char.IsLetter) ? "" // 「4」「-」
            : type.Replace("~~", ",").Replace(@"\alpha", "α").Replace(@"\beta", "β").Replace(@"\a", "α").Replace(@"\b", "β").Replace("~", "").Replace("\r", "").Replace('\n', ' ').Trim(' ', '.');
        if (type.Length > 60) type = type[..60].TrimEnd() + "…";
        if (type.ToLowerInvariant() is var plain && plain is "synchrotron" or "neutron" or "neutrons" or "electron" or "electrons") type = plain;
        if (probe is "x-ray" or "x-rays") probe = "X-ray";
        var source = type == "" ? probe : probe is "neutron" or "electron" && !type.Contains(probe, StringComparison.OrdinalIgnoreCase) ? $"{probe} ({type})" : type;
        return string.Join(", ", new[] { source, length > 0 ? $"{wavelength} Å" : "" }.Where(t => t != "")) is { Length: > 0 } note ? note : null;
    }
    #endregion

    /// <summary>261227Cl 追加: Windows-1252 の 0x80〜0x9F の字 (無いものは空白)</summary>
    private const string Windows1252 = "€ ‚ƒ„…†‡ˆ‰Š‹Œ Ž  ‘’“”•–—˜™š›œ žŸ";

    /// <summary>261227Cl 追加: EncodeValue で直した語を元の文字に戻す。HTML の文字参照 (&amp;quot; や &amp;#x2212; など) もここで戻す (先に戻すと、囲みの記号と区別できない)</summary>
    private static string DecodeValue(string word)
    {
        word = word.Replace("薔", " ").Replace($"{ValueMark}", "");
        if (word.Contains('&'))
        {
            EscapeString(ref word);
            // 番号の文字参照は、COD の題名・著者の約 5 % にある。0x80〜0x9F は、HTML の決まりどおり Windows-1252 の字とみなす (COD 9015468 の NaM&#x0092; は NaM’)
            word = string.Concat(System.Net.WebUtility.HtmlDecode(word).Select(c => c is >= '\u0080' and <= '\u009F' ? Windows1252[c - 0x80] : c)
                .Select(c => char.IsControl(c) || c == '\u00A0' ? ' ' : c)).Trim();
        }
        return word;
    }

    /// <summary>261227Cl 追加: start の位置の記号 (' か ") で始まる囲みの終わりの位置。CIF の決まりでは、後ろに空白か行末が来る同じ記号 (無ければ -1)</summary>
    private static int ClosingQuote(string line, int start)
    {
        for (int i = start + 1; i < line.Length; i++)
            if (line[i] == line[start] && (i + 1 == line.Length || line[i + 1] is ' ' or '\t'))
                return i;
        return -1;
    }

    /// <summary>261227Cl 追加: CIF の 1 行の中の、' か " で囲まれた値を 1 つの語にし、語の頭の # から後ろの注釈を捨てる。
    /// 囲みは語の頭の記号だけで始まる (C18'・H1" などのラベルや、'V\'azquez-L\'opez, E.' の中の ' は囲みではない)。
    /// 決まりどおりの終わりが無いときは、次の同じ記号までを値とする</summary>
    private static string JoinQuotedWords(string line)
    {
        if (line.AsSpan().IndexOfAny('\'', '"', '#') < 0) return line;
        var sb = new StringBuilder(line.Length);
        for (int i = 0; i < line.Length; i++)
        {
            if (i == 0 || line[i - 1] is ' ' or '\t')
            {
                if (line[i] == '#') break;
                if (line[i] is '\'' or '"')
                {
                    var end = ClosingQuote(line, i);
                    if (end < 0) end = line.IndexOf(line[i], i + 1);
                    if (end > 0)
                    {
                        sb.Append(EncodeValue(line[(i + 1)..end]));
                        i = end;
                        continue;
                    }
                }
            }
            sb.Append(line[i]);
        }
        return sb.ToString();
    }

    /// <summary>261231Cl 追加: ConvertFromCIF が読む項目のうち、標準の名前に大文字があるもの (ほかの項目名は小文字にそろえる)</summary>
    private static readonly HashSet<string> MixedCaseTags = new([
        "_journal_coden_ASTM", "_atom_site_U_iso_or_equiv", "_atom_site_B_iso_or_equiv",
        .. from type in "UB" from ij in new[] { "11", "22", "33", "12", "13", "23" } select $"_atom_site_aniso_{type}_{ij}"], StringComparer.OrdinalIgnoreCase);

    /// <summary>261227Cl 追加: CIF の行から注釈を除き、囲まれた値 (; と ; の間の複数行、' '、" ") を 1 つの語にする。
    /// 不要な項目を消す処理や表を読む処理より先に行うので、値の中の _ や loop_ で始まる行を項目と取り違えない
    /// (COD 7037876 は、吸収補正の説明に貼られた _platon_squeeze_details のために、原子の表が全部捨てられていた)。
    /// ; の書き損じ (閉じ忘れ・余分な ;) があっても、格子や原子の表を文章に含めない</summary>
    private static List<string> JoinValues(string[] str)
    {
        //static bool isTag(string s) => s.StartsWith('_') || s.StartsWith("loop_", Ord); // 261231Cl 変更前
        static bool isTag(string s) => s.StartsWith('_') || s.StartsWith("loop_", StringComparison.OrdinalIgnoreCase); // 261231Cl 変更
        // n 行目から後ろで最初の、注釈でも空白でもない行 (無ければ null)
        string? find(int n)
        {
            for (; n < str.Length; n++)
                if (str[n].TrimStart() is { Length: > 0 } s && s[0] != '#') return str[n];
            return null;
        }

        var lines = new List<string>(str.Length);
        int columns = -1, values = 0; // 表の列の数 (表の外では -1) と、読んだ値の数
        var alone = false; // 直前が、値のまだ無い項目 1 語だけの行 (表の外)
        void add(string line)
        {
            var s = line.TrimStart();
            // 261231Cl 追加 (codex2): CIF の項目名・loop_・data_ は大文字と小文字を区別しないので、後の比較に使う綴りにそろえる。以前は _atom_site_Occupancy などを黙って読み飛ばし、占有率が 1 になった
            if (isTag(s) || s.StartsWith("data_", StringComparison.OrdinalIgnoreCase))
            {
                var tag = s[0] == '_' ? s.Split([' ', '\t'], 2)[0] : s[..5];
                s = (MixedCaseTags.TryGetValue(tag, out var spelling) ? spelling : tag.ToLowerInvariant()) + s[tag.Length..];
                line = line[..^s.Length] + s;
            }
            lines.Add(line);
            var words = s.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries).Length;
            if (s.StartsWith("loop_", Ord)) (columns, values, alone) = (0, 0, false);
            else if (s.StartsWith('_') && columns >= 0 && values == 0) (columns, values) = (columns + 1, words - 1);
            else if (s.StartsWith('_') || s.StartsWith("data_", Ord)) (columns, alone) = (-1, s[0] == '_' && words == 1);
            else if (columns >= 0) values += words;
            else alone = false;
        }

        for (int n = 0; n < str.Length; n++)
        {
            if (str[n].StartsWith('#')) continue;
            if (!str[n].StartsWith(';'))
            {
                var line = JoinQuotedWords(str[n]);
                if (!string.IsNullOrWhiteSpace(line)) add(line);
                continue;
            }

            // 値は ; のすぐ後ろから始まる (以前は、; と同じ行に書かれた題名や物質名の 1 行目を捨てていた。COD 9013510 など)。;\ は、行を折り返す印
            var first = str[n][1..].Trim() is var head && head == "\\" ? "" : head;
            var end = Array.FindIndex(str, n + 1, s => s.StartsWith(';')); // 閉じの ;
            // 閉じの ; の後に、項目・loop_・ファイルの終わりでないものが来るか。表の外では起きないので、そのときは ; の書き損じがある
            var broken = end > 0 && (JoinQuotedWords(str[end][1..]).Trim() is { Length: > 0 } rest ? rest : find(end + 1)?.TrimStart()) is { } after && !isTag(after) && !after.StartsWith("data_", StringComparison.OrdinalIgnoreCase); // 261231Cl 変更: data_ も大文字小文字を問わない
            // 値の要る所 (項目 1 語の後か、表の行の途中) でなければ、余分な ; かもしれない。閉じが無いときと、次に項目が続くときは、その行を捨てる
            if (!alone && !(columns > 0 && values % columns != 0)
                && (end < 0 || str[n].Trim() == ";" && isTag(find(n + 1) ?? "") && (columns < 0 || broken))) continue;
            // 閉じ忘れなら (見つけた ; は次の値の始まり)、最初の項目の手前で終える
            var tag = Array.FindIndex(str, n + 1, (end < 0 ? str.Length : end) - n - 1, isTag);
            if (end < 0 || broken && columns < 0 && tag > 0) end = tag > 0 ? tag : str.Length;

            var text = new StringBuilder(first);
            foreach (var s in str[(n + 1)..end])
            {
                if (text.Length > 1 && text[^1] == '\\' && text[^2] != '\\') text.Length--; // 行末の \ は、次の行へ空白なしで続く印
                else text.Append(' ');
                text.Append(s.TrimEnd());
            }
            add(EncodeValue(text.ToString().Trim()));
            n = end < str.Length && str[end].StartsWith(';') ? end : end - 1;
        }
        return lines;
    }

    /// <summary>CIFファイルを読み込む</summary>
    // private static Crystal2 ConvertFromCIF(string[] str) // 261211Cl 変更前
    // private static Crystal2? ConvertFromCIF(string[] str, List<string>? skippedSites = null) // 261211Cl 変更: skippedSites を追加 // 261219Cl 変更前
    private static Crystal2? ConvertFromCIF(string[] str, List<string>? skippedSites = null, CifReadReport? report = null) // 261219Cl 変更: report を追加
    {
        //まず ;と; で囲まれている複数にわたる行を一行にする
        //var str = new List<string>();
        //var note = ""; // 261227Cl 変更前 (3 行): 使っていなかった
        //if (str[0].StartsWith("data", Ord))
        //    note = str[0];
        if (str.Length == 0) return null; // 261227Cl 追加
        //for (int n = 0; n < str.Length; n++) // 261105Cl 変更前 (5 行)
        //{
        //    //全てのコメントを削除
        //    while (str[n].StartsWith("#", Ord) && n < str.Length - 1)
        //        RemoveAt(ref str, n);
        //}
        // 261105Cl 変更: 全てのコメントを削除 (最後の行も)。以前は n < str.Length - 1 の条件で最後の行のコメントだけ残り、
        // 前処理で末尾の _geom のループが除かれたあと最後に残る「# 10. MOLECULAR GEOMETRY」のような区切り (CCDC の CIF に多い) が、
        // 直前のループ (_atom_site_aniso) のデータとして読まれ、異方性の温度因子が全部捨てられていた (tools/EbsdCheck/testdata/koseki_cif/818186_OAc.cif)
        //str = [.. str.Where(s => !s.StartsWith('#'))]; // 261227Cl 変更前: JoinValues へ移した
        #region 261111Cl 変更前: ; で囲まれた複数行を 1 行にするたびに RemoveRange で配列全体を作り直していた
        //for (int n = 0; n < str.Length; n++)
        //{
        //    if (str[n].StartsWith(";", Ord))//;で始まる行を見つけたら
        //    {
        //        //次の;の位置を見つけて mに格納
        //        int m = n + 1;
        //        for (; m < str.Length; m++)
        //            if (str[m].StartsWith(';'))
        //                break;
        //        //直後の行が「loop_」の場合や「_」で始まる場合は、;を一文字だけ消す
        //        if (n + 1 < str.Length && (str[n + 1].StartsWith("loop_", Ord) || str[n + 1].StartsWith("_", Ord)))
        //            str[n] = "";
        //        //次の;が見つからない場合も、;を一文字だけ消す
        //        else if (m == str.Length)
        //            str[n] = "";
        //        else
        //        {
        //            var temp = new StringBuilder();
        //            //次に;が出てくるところまですすめてまとめて一行にする
        //            for (int i = n + 1; i < m; i++)
        //                temp.Append(str[i] + " ");
        //            str[n] = $"'{temp.ToString().Trim().TrimEnd()}'";
        //            RemoveRange(ref str, n + 1, m - n);
        //        }
        //    }
        //}
        #endregion
        #region 261227Cl 変更前: ; で囲まれた複数行を 1 行にする処理。JoinValues へ移した
        //// 261111Cl 変更: 1 パスで新しい List に書き出す。まとめた行の中身 (n+1〜m 行目) は読み飛ばす (旧の RemoveRange(n + 1, m - n) と同じ行)。
        //// 旧で消した行はどれも処理済みの行なので、後ろの行から見た「次の行」「次の ;」は同じ
        //{
        //    var merged = new List<string>(str.Length);
        //    for (int n = 0; n < str.Length; n++)
        //    {
        //        if (str[n].StartsWith(";", Ord))//;で始まる行を見つけたら
        //        {
        //            //次の;の位置を見つけて mに格納
        //            int m = n + 1;
        //            for (; m < str.Length; m++)
        //                if (str[m].StartsWith(';'))
        //                    break;
        //            //直後の行が「loop_」の場合や「_」で始まる場合は、;を一文字だけ消す
        //            if (n + 1 < str.Length && (str[n + 1].StartsWith("loop_", Ord) || str[n + 1].StartsWith("_", Ord)))
        //                merged.Add("");
        //            //次の;が見つからない場合も、;を一文字だけ消す
        //            else if (m == str.Length)
        //                merged.Add("");
        //            else
        //            {
        //                var temp = new StringBuilder();
        //                //次に;が出てくるところまですすめてまとめて一行にする
        //                for (int i = n + 1; i < m; i++)
        //                    temp.Append(str[i] + " ");
        //                merged.Add($"'{temp.ToString().Trim().TrimEnd()}'");
        //                n = m;
        //            }
        //        }
        //        else
        //            merged.Add(str[n]);
        //    }
        //    str = [.. merged];
        //}
        #endregion

        //if (str[^1]=="")
        //    str[^1] = "#End of data"; // 261227Cl 変更前: 空の行は JoinValues が除くので、起きない

        //for (int n = 0; n <str.Length; n++) // 261111Cl 変更前 (7 行): 空行を 1 行消すたびに配列全体を作り直していた
        //{
        //    Replace(ref str[n], "\t", " ");
        //    TrimStartEnd(ref str[n]);
        //    if (str[n] == "")
        //        RemoveAt(ref str, n--);
        //}
        // 261111Cl 変更: 1 パスのフィルタ (タブを空白に → 前後の空白を除く → 空なら捨てる。順は同じ)
        // 261230Cl 変更前 (12 行)
        //{
        //    var kept = new List<string>(str.Length);
        //    foreach (var line in str)
        //    {
        //        var s = line;
        //        Replace(ref s, "\t", " ");
        //        TrimStartEnd(ref s);
        //        if (s != "")
        //            kept.Add(s);
        //    }
        //    str = [.. kept];
        //}
        str = [.. str.Select(s => s.Replace('\t', ' ').Trim(' ')).Where(s => s != "")]; // 261230Cl 変更

        // 261227Cl 変更前: 引用は最初に出てきた同じ記号で閉じていた ('V\'azquez-L\'opez, E.' が途中で切れ、C1" などのラベルで列がずれた)。JoinValues に置き換え
        ////次に'あるいは"で囲まれている文字列中の空白を偶然出てこないような文字列に変換する
        //for (int n = 0; n < str.Length; n++)
        //{
        //    if (str[n].Contains("''"))//''という文字列が含まれていたら
        //    {
        //        //var temp = str[n][str[n].IndexOf("'")..]; // 261111Cl 変更前
        //        var temp = str[n][str[n].IndexOf('\'')..]; // 261111Cl 変更: 文字で探す (Ordinal。旧の文字列版は現在のカルチャで比べていた)
        //        Replace(ref temp, "''", "薔");
        //        //str[n] = $"{str[n][..str[n].IndexOf("'")]}{temp}"; // 261111Cl 変更前
        //        str[n] = $"{str[n][..str[n].IndexOf('\'')]}{temp}"; // 261111Cl 変更
        //    }

        //    if (str[n].Contains('\''))//'が含まれていたら
        //    {
        //        while (str[n].Contains('\''))
        //        {
        //            var firstIndex = str[n].IndexOf('\'');
        //            // 261226Cl 追加: 語の途中の ' (H18'a・C18' などのラベル) は、引用の始まりではない。以前は次の ' までを 1 つの値にして列がずれ、原子の表が全部捨てられていた (COD 2003718 など)
        //            while (firstIndex > 0 && str[n][firstIndex - 1] != ' ')
        //                firstIndex = str[n].IndexOf('\'', firstIndex + 1);
        //            if (firstIndex < 0)
        //                break;
        //            var next = str[n].IndexOf('\'', firstIndex + 1);
        //            if (next == -1)
        //                break;
        //            var substring = str[n].Substring(firstIndex, next - firstIndex + 1);
        //            Replace(ref substring, " ", "薔");
        //            Replace(ref substring, "'", "");

        //            str[n] = $"{str[n][..firstIndex]}{substring}{str[n][(next + 1)..]}";
        //        }
        //    }

        //    if (str[n].Contains("\"\""))// 261219Cl 追加: "" (空の値) も '' と同じく空白 1 字の値にする (以前は値が消え、タグだけの行として次の行を値にした。codex2 261219 a3 §5)
        //    {
        //        var temp = str[n][str[n].IndexOf('"')..];
        //        Replace(ref temp, "\"\"", "薔");
        //        str[n] = $"{str[n][..str[n].IndexOf('"')]}{temp}";
        //    }

        //    if (str[n].Contains('"'))//\"が含まれていたら
        //    {
        //        while (str[n].Contains('"'))
        //        {
        //            var firstIndex = str[n].IndexOf('"');
        //            var next = str[n].IndexOf('"', firstIndex + 1);
        //            if (next == -1)
        //                break;
        //            var substring = str[n].Substring(firstIndex, next - firstIndex + 1);
        //            Replace(ref substring, " ", "薔");
        //            Replace(ref substring, "\"", "");
        //            str[n] = $"{str[n][..firstIndex]}{substring}{str[n][(next + 1)..]}";
        //        }
        //    }
        //}

        //次にloop_に続く行が　"label  data"だった時に対応
        //for (int n = 0; n < str.Length - 1; n++) // 261111Cl 変更前 (9 行)
        //{
        //    if (str[n].StartsWith("loop_", Ord) && str[n + 1].Contains(' '))
        //    {
        //        var temp = str[n + 1].Split(' ', true);
        //        str[n + 1] = temp[0];
        //        Insert(ref str, n + 2, temp[1]);
        //    }
        //}
        // 261111Cl 変更: 挿入は List<string>.Insert で行う (旧は挿入のたびに配列全体を作り直していた)。挿入した行も続けて調べるのは同じ
        {
            var list = new List<string>(str);
            for (int n = 0; n < list.Count - 1; n++)
            {
                if (list[n].StartsWith("loop_", Ord) && list[n + 1].Contains(' '))
                {
                    var temp = list[n + 1].Split(' ', true);
                    list[n + 1] = temp[0];
                    list.Insert(n + 2, temp[1]);
                }
            }
            str = [.. list];
        }

        var CIF = new List<List<(string Label, string Data)>>();
        for (int n = 0; n < str.Length; n++)
        {
            if (str[n].Trim().StartsWith("_", Ord))
            {//単体アイテムのとき
                var temp = str[n].Split(' ', true);
                string tempLabel = temp[0], tempData;
                if (temp.Length == 2)
                    tempData = temp[1];
                else if (temp.Length == 1)
                {
                    //n++; // 261227Cl 変更前 (2 行)
                    //tempData = str[n];
                    // 261227Cl 変更: 値の無い項目は空とし、次の項目や loop_ を値にしない (以前は格子や原子の表が消えた)。囲まれた値には印が付くので、_ で始まる値とは区別できる
                    tempData = n + 1 < str.Length && !str[n + 1].StartsWith('_') && !str[n + 1].StartsWith("loop_", Ord) ? str[++n] : "";
                }
                else
                    //tempData = ""; // 261227Cl 変更前
                    // 261227Cl 変更: 題名・物質名・雑誌名・空間群の記号は、語が余っても捨てずにつなぐ (囲みの無い題名、"The "red" phase" など、決まりに合わない書き方)。
                    // 囲みの無い P 21/n を捨てると、番号 14 の最初の設定 (P 21/c) で黙って読んでしまう。空間群は、記号の字だけのときに限る ("P b n m (62)" や、引用符が片方だけの 'P 21/n などは従来どおり捨て、対称操作か番号で決める)
                    tempData = tempLabel.StartsWith("_publ_", Ord) || tempLabel.StartsWith("_chemical_", Ord) || tempLabel.StartsWith("_journal_", Ord)
                        || tempLabel.Contains("_space_group_name_", StringComparison.OrdinalIgnoreCase) && temp[1..].All(w => w.All("PABCIFRHabcdemnuvwxyz0123456789-/:*=".Contains)) ? string.Join(' ', temp[1..]) : "";
                //CIF.Add(new List<(string Label, string Data)>([(tempLabel, tempData.Replace("薔", " "))])); // 261227Cl 変更前
                CIF.Add(new List<(string Label, string Data)>([(tempLabel, DecodeValue(tempData))])); // 261227Cl 変更
            }
            else if (str[n].Trim().StartsWith("loop_", Ord))
            {//ループのとき
                var tempLoopLabels = new List<string>();
                var tempLoopDatas = new List<string>();
                n++;
                //"_"で始まるラベルを数える
                while (n < str.Length && str[n].Trim().StartsWith("_", Ord))
                    tempLoopLabels.Add(str[n++].Trim());

                //次に"_"か"loop_"か"#End of"で始まる行が出てくるまでループ
                while (n < str.Length && !str[n].Trim().StartsWith("_", Ord) && !str[n].Trim().StartsWith("loop_", Ord) && !str[n].Trim().StartsWith("#End of", Ord))
                {
                    // 261230Cl 変更前 (3 行)
                    //var temp = str[n].Split(' ', true);
                    //for (int i = 0; i < temp.Length; i++)
                    //    tempLoopDatas.Add(temp[i]);
                    tempLoopDatas.AddRange(str[n].Split(' ', true)); // 261230Cl 変更
                    n++;
                }
                n--;
                // if (tempLoopDatas.Count % tempLoopLabels.Count == 0) // 261219Cl 変更前
                if (tempLoopLabels.Count > 0 && tempLoopDatas.Count % tempLoopLabels.Count == 0) // 261219Cl 変更: ラベルの無い loop_ は読まない (以前は 0 で割り、ファイル全体が開けなかった)
                {
                    for (int i = 0; i < tempLoopDatas.Count / tempLoopLabels.Count; i++)
                    {
                        var cif_Group = new List<(string Label, string Data)>();
                        for (int j = 0; j < tempLoopLabels.Count; j++)
                            //cif_Group.Add((tempLoopLabels[j], tempLoopDatas[i * tempLoopLabels.Count + j].Replace("薔", " "))); // 261227Cl 変更前
                            cif_Group.Add((tempLoopLabels[j], DecodeValue(tempLoopDatas[i * tempLoopLabels.Count + j]))); // 261227Cl 変更
                        CIF.Add(cif_Group);
                    }
                }
            }
        }
        //ここまでで、CIF (単独の項目かループの 1 行ごとの、項目名と値の組のリストを並べたもの) が完成 (261230Cl 訂正)

        // 261219Cl 追加: 対称操作のタグがあったか。表の値の数が列の数で割り切れずに表ごと捨てたとき (行末の注釈など) も true (codex2 261219 a3 §1)
        var operationTagSeen = str.Any(s => s.StartsWith("_space_group_symop_operation_xyz", StringComparison.OrdinalIgnoreCase)
            || s.StartsWith("_symmetry_equiv_pos_as_xyz", StringComparison.OrdinalIgnoreCase));

        //格子定数は、CIFファイル中に何回も記載されている場合があるため、リストにする。
        List<(int index, string value)> aList = [], bList = [], cList = [], alphaList = [], betaList = [], gammaList = [];

        string name = "", sectionTitle = "", journalNameFull = "", journalCodenASTM = "";
        string volume = "", year = "", pageFirst = "", pageLast = "", issue = "";
        var journal = new StringBuilder();
        List<string> spaceGroupNameHM = [], spaceGroupNameHall = [];
        string chemical_formula_sum = "", chemical_formula_structural = "";
        var symmetry_Int_Tables_number = -1;
        var spaceGroupItNumber = -1; // 261219Cl 追加: _space_group_IT_number (空間群の名前が無く、対称操作で設定を決めるときの照合だけに使う)
        var author = new List<string>();
        var operations = new List<string>();
        string cellTemperature = "", ambientTemperature = ""; // 261227Cl 追加: 格子・回折を測った温度 (K)
        var operationLabel = ""; // 261226Cl 追加: 対称操作を読んだ表の名前
        var measured = new Dictionary<string, List<string>>(StringComparer.OrdinalIgnoreCase); // 261228Cl 追加: 測定についての項目 (MeasurementTags) の値 (同じ値は 1 つに)
        var isPowder = false; // 261228Cl 追加: 粉末回折の測定か解析の項目に、値があるか

        for (int i = 0; i < CIF.Count; i++)
            // 261230Cl 変更前 (4 行)
            //for (int j = 0; j < CIF[i].Count; j++)
            //{
            //    var label = CIF[i][j].Label;
            //    var data = CIF[i][j].Data;
            foreach (var (label, data) in CIF[i]) // 261230Cl 変更
            {
                //if (label.StartsWith("_chemical_name", Ord)) name += data + " "; // 261227Cl 変更前
                // 261227Cl 変更: 値の無い欄 (? と .) は名前に入れない。以前は「? 」が名前になり、下の化学式への置き換えも効かなかった (SHELXL が書いた CIF など、COD の約 2 割)
                if (label.StartsWith("_chemical_name", Ord) && data.Trim() is not ("" or "?" or ".")) name += data + " ";
                // 261228Cl 追加 (6 行)
                if (MeasurementTags.Contains(label) && data.Trim() is { } said && said is not ("" or "?" or "."))
                {
                    if (!measured.TryGetValue(label, out var all)) measured[label] = all = [];
                    if (!all.Contains(said)) all.Add(said);
                }
                if (!isPowder && label.StartsWith("_pd_", StringComparison.OrdinalIgnoreCase) && data.Trim() is not ("" or "?" or ".")) isPowder = PowderTag().IsMatch(label);

                //ここから格子定数
                if (label == "_cell_length_a") aList.Add((i, data));
                else if (label == "_cell_length_b") bList.Add((i, data));
                else if (label == "_cell_length_c") cList.Add((i, data));
                else if (label == "_cell_angle_alpha") alphaList.Add((i, data));
                else if (label == "_cell_angle_beta") betaList.Add((i, data));
                else if (label == "_cell_angle_gamma") gammaList.Add((i, data));

                //ここからジャーナル情報
                else if (label == "_publ_author_name") author.Add(data);
                else if (label == "_publ_section_title") sectionTitle = data;
                else if (label == "_journal_name_full") journalNameFull = data;
                else if (label == "_journal_coden_ASTM") journalCodenASTM = data;
                else if (label == "_journal_year") year = data;
                else if (label == "_journal_volume") volume = data;
                else if (label == "_journal_page_first") pageFirst = data;
                else if (label == "_journal_page_last") pageLast = data;
                else if (label == "_journal_issue") issue = data;
                //ここから対称性
                // 261219Cl 変更 (空間群の名前・番号・対称操作の 6 か所): 大文字小文字を問わない。以前は _SPACE_GROUP_SYMOP_OPERATION_XYZ などを読まず、
                //   名前が ? のとき操作の表が無いものとして番号の最初の設定に救済され、原点を誤った (Fd-3m 原点 2 の 8 原子が 16 原子。codex2 261219 a3 §1)
                // else if (label.Contains("_space_group_name_H-M")) spaceGroupNameHM.Add(data); // 261219Cl 変更前
                // else if (label.Contains("_space_group_name_Hall")) spaceGroupNameHall.Add(data); // 261219Cl 変更前
                // else if (label.Contains("_Int_Tables_number")) int.TryParse(data, out symmetry_Int_Tables_number); // 261219Cl 変更前
                else if (label.Contains("_space_group_name_H-M", StringComparison.OrdinalIgnoreCase)) spaceGroupNameHM.Add(data);
                else if (label.Contains("_space_group_name_Hall", StringComparison.OrdinalIgnoreCase)) spaceGroupNameHall.Add(data);
                else if (label.Contains("_Int_Tables_number", StringComparison.OrdinalIgnoreCase)) int.TryParse(data, out symmetry_Int_Tables_number);
                else if (label.Equals("_space_group_IT_number", StringComparison.OrdinalIgnoreCase)) int.TryParse(data, out spaceGroupItNumber); // 261219Cl 追加
                else if (label == "_chemical_formula_sum") chemical_formula_sum = data;
                else if (label == "_cell_measurement_temperature") cellTemperature = data; // 261227Cl 追加 (2 行)
                else if (label == "_diffrn_ambient_temperature") ambientTemperature = data;
                else if (label == "_chemical_formula_structural") chemical_formula_structural = data;
                // else if (label == "_space_group_symop_operation_xyz") operations.Add(data); // 261219Cl 変更前
                // else if (label == "_symmetry_equiv_pos_as_xyz") operations.Add(data); // 261219Cl 変更前
                // else if (label.Equals("_space_group_symop_operation_xyz", StringComparison.OrdinalIgnoreCase)) operations.Add(data); // 261226Cl 変更前 (2 行)
                // else if (label.Equals("_symmetry_equiv_pos_as_xyz", StringComparison.OrdinalIgnoreCase)) operations.Add(data);
                else if (label.Equals("_space_group_symop_operation_xyz", StringComparison.OrdinalIgnoreCase) || label.Equals("_symmetry_equiv_pos_as_xyz", StringComparison.OrdinalIgnoreCase))
                {
                    // 261226Cl 変更: 新旧の名前の表が両方あるときは、先にある表だけを使う (COD 2010088 は、後ろの表にだけ誤植がある)。値の無い行 (?) は飛ばす
                    if (data is "?" or "." || operations.Count != 0 && label != operationLabel) continue;
                    operations.Add(data);
                    operationLabel = label;
                }
            }

        if (aList.Count == 0 || bList.Count == 0 || cList.Count == 0 || alphaList.Count == 0 || betaList.Count == 0 || gammaList.Count == 0) return null;

        if (name.Length == 0 || name == "?" || name == "? ?" || name.Trim().Length == 0)
            //name = chemical_formula_sum; // 261227Cl 変更前
            name = chemical_formula_sum.Trim() is "" or "?" or "." && str[0].StartsWith("data_", Ord) ? str[0][5..] : chemical_formula_sum; // 261227Cl 変更: 化学式も無ければ、データブロックの名前

        //"_atom_site_label"というラベルを含むCIF番号をリストする。 (最初の連続した番号のみを使う)
        //さらに、格子定数Listの中で、どれが正しい値なのかを判別する
        string a = "", b = "", c = "", alpha = "", beta = "", gamma = "";
        var atomCIF = new List<List<(string Label, string Data)>>();
        bool flag = false;
        for (int i = 0; i < CIF.Count; i++)
            if (flag || atomCIF.Count == 0)
            {
                if (CIF[i].Exists(item => item.Label == "_atom_site_label"))
                {
                    atomCIF.Add(CIF[i]);
                    flag = true;
                }
                else if (atomCIF.Count != 0)
                {
                    flag = false;
                    a = aList.Count == 1 ? aList[0].value : aList.Last(e => e.index < i).value;
                    b = bList.Count == 1 ? bList[0].value : bList.Last(e => e.index < i).value;
                    c = cList.Count == 1 ? cList[0].value : cList.Last(e => e.index < i).value;
                    alpha = alphaList.Count == 1 ? alphaList[0].value : alphaList.Last(e => e.index < i).value;
                    beta = betaList.Count == 1 ? betaList[0].value : betaList.Last(e => e.index < i).value;
                    gamma = gammaList.Count == 1 ? gammaList[0].value : gammaList.Last(e => e.index < i).value;
                }
            }
        if (a == "") a = aList[0].value;
        if (b == "") b = bList[0].value;
        if (c == "") c = cList[0].value;
        if (alpha == "") alpha = alphaList[0].value;
        if (beta == "") beta = betaList[0].value;
        if (gamma == "") gamma = gammaList[0].value;

        #region 空間群を調べる部分
        //空間群を検索
        int sgnum = 0;
        // 261219Cl 追加: 空間群の名前 (H-M・Hall) が無いか ?・.・空で、対称操作の並びがあるときは、操作の集合そのものから設定を決める (codex2 261219 a2 §4)。
        //   以前は、名前のタグが無いと series 0 (Unknown、恒等操作だけ) のまま非対称単位の原子だけを置き (Fd-3m の 792 原子が 14 原子)、
        //   名前が ? だと、番号があればその最初の設定を採り (原点の選択を誤りうる)、番号も無ければ開けなかった (SHELXL-97 が書いた CIF)
        static bool named(string s) => !string.IsNullOrWhiteSpace(s) && s.Trim() is not ("?" or ".");
        // if (operations.Count > 0 && !spaceGroupNameHM.Any(named) && !spaceGroupNameHall.Any(named)) // 261219Cl 変更前 (2 行)
        //     sgnum = SearchSGseriesNumberFromOperations(operations, symmetry_Int_Tables_number is >= 1 and <= 230 ? symmetry_Int_Tables_number : spaceGroupItNumber);
        // 261219Cl 変更 (codex2 261219 a3 §1・§4): 操作のタグがあれば、表を読めずに操作が 0 個でも番号や series 0 に救済しない (誤った原点・非対称単位だけで読まない)。
        //   新旧の番号 (_symmetry_Int_Tables_number・_space_group_IT_number) は、1〜230 のものを両方とも照合する (食い違えば読まない)
        var fromOperations = operationTagSeen && !spaceGroupNameHM.Any(named) && !spaceGroupNameHall.Any(named);
        if (fromOperations)
        {
            var numbers = new[] { symmetry_Int_Tables_number, spaceGroupItNumber }.Where(n => n is >= 1 and <= 230).Distinct().ToArray();
            sgnum = operations.Count == 0 || numbers.Length > 1 ? -1 : SearchSGseriesNumberFromOperations(operations, numbers.Length == 1 ? numbers[0] : -1);
        }
        // if (spaceGroupNameHM.Count == 0 && spaceGroupNameHall.Count == 0) // 261219Cl 変更前
        else if (spaceGroupNameHM.Count == 0 && spaceGroupNameHall.Count == 0) // 261219Cl 変更: 名前も対称操作も無いときは従来どおり (series 0)
            sgnum = 0;
        else
        {
            for (int i = 0; i < Math.Max(spaceGroupNameHall.Count, spaceGroupNameHM.Count); i++)
            {
                var HM = i < spaceGroupNameHM.Count ? spaceGroupNameHM[i] : "";
                var Hall = i < spaceGroupNameHall.Count ? spaceGroupNameHall[i] : "";
                //sgnum = SearchSGseriesNumberForCIF(HM, Hall, symmetry_Int_Tables_number,  // 261105Cl 変更前
                //    a == b && b == c && alpha == beta && beta == gamma, Is90(alpha), Is90(beta), Is90(gamma));
                sgnum = SearchSGseriesNumberForCIF(HM, Hall, symmetry_Int_Tables_number, // 261105Cl: 対称操作も渡す (曖昧な空白なし Hall 記号の判定用)
                    a == b && b == c && alpha == beta && beta == gamma, Is90(alpha), Is90(beta), Is90(gamma), operations); // 261105Cl
                if (sgnum != -1)
                    break;
            }
        }

        if (sgnum == -1)
        {
            if (report != null) report.SpaceGroupNotFound = true; // 261219Cl 追加
            return null;
        }

        #region 対象操作がCIFファイル中に記載されている場合は、本当に現在の空間群でよいかどうかをチェック

        var shift = new V3(0, 0, 0);
        var p = new V3(0.111, 0.234, 0.457);//適当な一般位置
        var tempAtom = WyckoffPosition.GetEquivalentAtomsPosition((p.X, p.Y, p.Z), sgnum).Atom;

        // 261226Cl 変更: 操作の列に、表に無い操作が 1 つでもあれば読まない (null)。以前は、数が違う・合う原点が無いときも黙って表の操作で展開し、別の構造になっていた
        //   (COD 2108841)。同じ操作が 2 回以上あってもよい。
        //   操作の列が無い・足りない・読めないときは、確かめられないだけなので以前と同じく読み、Note に書く
        var found = fromOperations ? tempAtom.Length : 0; // 261226Cl 追加: 表の操作のうち、CIF にもあると確かめた数
        // if (operations.Count != 0 && operations.Count == tempAtom.Length) // 261219Cl 変更前
        // if (!fromOperations && operations.Count != 0 && operations.Count == tempAtom.Length) // 261219Cl 変更: 操作の集合から設定を決めたときは、原点も合っている (確かめ直さない。codex2 a3 §7) // 261226Cl 変更前
        if (!fromOperations && operations.Count != 0)
        {
            //var th = 0.0000001; // 261226Cl 変更前
            var th = 0.0012; // 261226Cl 変更: 1/3 と 2/3 を 0.333・0.666 と書いた操作も合わせる (3 成分ともずれると 0.00115。p の像は、違う操作どうしでは 0.0026 以上離れている)
            // 260427Cl DynamicExpresso へ置換。"x, y+1/2, z" のような対称操作 3 成分文字列を、カンマで分割して各成分を個別に Func<double,double,double,double> へコンパイルする。
            // var prms = new[] { "x", "y", "z" }.Select(s => Expression.Parameter(typeof(double), s)).ToArray();
            //var interpreter = new Interpreter(); // 261111Cl 変更前 (DynamicExpresso)
            //文字列からラムダ式を返すローカル関数
            // 261111Cl 変更: DynamicExpresso (CIF ごとに new Interpreter、1 操作につき 3 回 Expression.Compile) をやめ、AffineGen.Parse で読む。
            //   小文字にしてから読むので、大文字の X, Y, Z の操作も確認する (以前は DynamicExpresso が読めず、確認を飛ばしていた。作者承認の挙動の変化)。
            //   "x+0.5" のような小数も読む (allowDecimal)。x,y,z・数字・+-/. 以外 ("2*x" や括弧など) を含む操作は読まず、従来の読めないときと同じく確認を飛ばす
            Func<double, double, double, V3>? func(string sExpr)
            {
                #region 261111Cl 変更前 (DynamicExpresso)
                //try
                //{
                //    sExpr = sExpr.Replace(" ", "").Replace(",+", ",").TrimStart(['+']);
                //    sExpr = sExpr.Replace("/", ".0/").Replace(".0.0", ".0");//分子に小数点を加える
                //    // (260427Ch) DynamicExpresso は "2x" のような暗黙の掛け算を受け付けないため、CIF/特殊位置表記を明示的な掛け算に直す。
                //    // foreach (var v in new[] { 'x', 'y', 'z' })                                  // 260427Cl 旧: 30回の Replace ループ → 単一 Regex に統合
                //    //     for (var coefficient = 0; coefficient <= 9; coefficient++)
                //    //         sExpr = sExpr.Replace($"{coefficient}{v}", $"{coefficient}*{v}");
                //    sExpr = ImplicitMulRegex.Replace(sExpr, "$1*$2"); // 260427Cl
                //    // sExpr = "new [] {" + sExpr.Replace("/", ".0/").Replace(".0.0", ".0") + "}"; // 260427Cl 旧: System.Linq.Dynamic.Core 用の配列リテラル形式
                //    // var f = DynamicExpressionParser.ParseLambda(prms, typeof(double[]), sExpr).Compile() as Func<double, double, double, double[]>;
                //    // return (x, y, z) => { var d = f(x, y, z); return new V3(d[0], d[1], d[2]); };
                //    var parts = sExpr.Split(',');
                //    if (parts.Length != 3) return null;
                //    var fx = interpreter.ParseAsDelegate<Func<double, double, double, double>>(parts[0], "x", "y", "z");
                //    var fy = interpreter.ParseAsDelegate<Func<double, double, double, double>>(parts[1], "x", "y", "z");
                //    var fz = interpreter.ParseAsDelegate<Func<double, double, double, double>>(parts[2], "x", "y", "z");
                //    return (x, y, z) => new V3(fx(x, y, z), fy(x, y, z), fz(x, y, z));
                //}
                //catch (Exception e)
                //{
                //    if (AssemblyState.IsDebug)
                //        System.Windows.Forms.MessageBox.Show(e.Message);
                //    return null;
                //}
                #endregion
                var parts = sExpr.ToLowerInvariant().Replace(" ", "").Split(','); // 261111Cl
                if (parts.Length != 3 || parts.Any(t => t.AsSpan().ContainsAnyExcept(SymopChars))) return null; // 261111Cl
                try // 261111Cl
                {
                    var g = AffineGen.Parse(parts[0], parts[1], parts[2], allowDecimal: true); // 261111Cl
                    return (x, y, z) => { var (X, Y, Z) = g.Apply(x, y, z); return new V3(X, Y, Z); }; // 261111Cl
                }
                catch (FormatException e) // 261111Cl ("x+", "1/0" など)
                {
                    if (AssemblyState.IsDebug)
                        System.Windows.Forms.MessageBox.Show(e.Message);
                    return null;
                }
            }

            //var funcs = operations.Select(s => func(s)).ToArray(); // 261226Cl 変更前 (2 行)
            //if (funcs.All(f => f != null))
            var funcs = operations.Select(s => func(s)).Where(f => f != null).ToArray(); // 261226Cl 変更: 読めた操作だけで確かめる
            if (funcs.Length != 0)
            {
                //var shiftCandidates = new[] { 0, 0.125, 0.25, -0.125, -0.25 }; // 261226Cl 変更前
                // 261226Cl 変更: 三方・六方で、原点が 1/3 ずれた CIF も合わせる (COD の石英・ベルリナイトなどが、原子の数の違う別の構造として読まれていた)
                var shiftCandidates = new[] { 0, 0.125, 0.25, -0.125, -0.25, 1.0 / 3, -1.0 / 3 };

                //var temp = tempAtom.Select(a => norm(new V3(a.X, a.Y, a.Z))).ToList(); // 261226Cl 変更前 (3 行)
                //temp.Sort((o1, o2) => Math.Abs(o1.X - o2.X) > th ? o1.X.CompareTo(o2.X) : (Math.Abs(o1.Y - o2.Y) > th ? o1.Y.CompareTo(o2.Y) : o1.Z.CompareTo(o2.Z)));
                //var source = temp.Select((pos, i) => (pos, i)).ToList();
                var source = tempAtom.Select(a => norm(new V3(a.X, a.Y, a.Z))).ToList(); // 261226Cl 変更: 並べ替えず、操作ごとに同じ像を探す

                var match = false;
                foreach (var sX in shiftCandidates)
                    foreach (var sY in shiftCandidates)
                        foreach (var sZ in shiftCandidates)
                            if (!match)
                            {
                                // var target = funcs.Select(f => f(p.X + sX, p.Y + sY, p.Z + sZ)).Select(r => norm(new V3(r.X - sX, r.Y - sY, r.Z - sY))).ToList(); // 260427Ch 旧: Z 成分から sY を引いていた
                                var target = funcs.Select(f => f!(p.X + sX, p.Y + sY, p.Z + sZ)).Select(r => norm(new V3(r.X - sX, r.Y - sY, r.Z - sZ))).ToList(); // (260427Ch)
                                //target.Sort((o1, o2) => Math.Abs(o1.X - o2.X) > th ? o1.X.CompareTo(o2.X) : (Math.Abs(o1.Y - o2.Y) > th ? o1.Y.CompareTo(o2.Y) : o1.Z.CompareTo(o2.Z))); // 261226Cl 変更前 (2 行)
                                //if (source.All(o => (o.pos - target[o.i]).Length < th))
                                var hits = target.Select(r => source.FindIndex(o => (o - r).Length < th)).ToHashSet(); // 261226Cl 変更: 表の何番目の操作か (無ければ -1)
                                if (!hits.Contains(-1))
                                {
                                    match = true;
                                    found = hits.Count; // 261226Cl 追加
                                    //shift = new V3(sX, sY, sZ); // 261226Cl 変更前
                                    shift = new V3(-sX, -sY, -sZ); // 261226Cl 変更: 上で合わせたのは 表の操作(p) = CIF の操作(p + s) − s なので、表の座標 = CIF の座標 − s (1/4 のずれでは逆でも同じ結晶になることが多く、気づかなかった)
                                }

                            }
                if (!match) // 261226Cl 追加
                {
                    if (report != null) report.SpaceGroupNotFound = true;
                    return null;
                }
            }
        }
        // 261226Cl 追加: 確かめられなかったことを Note に書く (結晶の画面の Note の欄に出る)。P1 (sgnum = 1) は確かめるまでもない
        var symmetryNote = found == tempAtom.Length || sgnum == 1 ? null : sgnum == 0
            ? "ReciPro: this CIF file has no readable space-group symbol or symmetry operations. Only the listed atoms were placed."
            : $"ReciPro: {found} of the {tempAtom.Length} symmetry operations of the space group were found in this CIF file; the others were taken from the space-group symbol. Please check the number of atoms.";

        // 261227Cl 追加: 測定温度も Note に書く (作者の指示。COD の CIF の約 9 割にある)。格子の欄を使い、無ければ回折の欄。1 K を超えて違えば、どちらが正しいか決められないので両方書く
        var temperatures = new[] { (Name: "Cell", Text: cellTemperature), (Name: "Diffraction data", Text: ambientTemperature) }
            .Select(t => (t.Name, t.Text, Value: Regex.Match(t.Text, @"^([0-9]+(?:\.[0-9]*)?)(?:\([0-9.]+\))?$") is { Success: true } m ? double.Parse(m.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture) : 0))
            .Where(t => t.Value > 0).ToArray(); // 数だけのもの (100(2) など)。? や単位つきの文は書かない
        if (temperatures.Length == 2 && Math.Abs(temperatures[0].Value - temperatures[1].Value) <= 1) temperatures = temperatures[..1];
        // 261227Cl 追加: 原子の表があるのに読めなかったとき (表が空か、値の数が列の数で割り切れない) は、原子の無い結晶を黙って作らない
        var atomNote = atomCIF.Count == 0 && str.Any(s => s == "_atom_site_label" || s.StartsWith("_atom_site_label ", Ord))
            ? "ReciPro: no atoms were read, because the table of atoms is empty or the number of its values does not fit the number of columns." : null;
        if (report != null) // 261231Cl 追加: 画面と AI にも知らせる
        {
            report.SymmetryMissing = symmetryNote != null && sgnum == 0;
            if (symmetryNote != null && sgnum != 0) report.PartlyConfirmedSymmetry = (found, tempAtom.Length);
            report.AtomTableUnreadable = atomNote != null;
        }
        #endregion

        #endregion

        var atoms = new List<Atoms2>();
        int unknownOccupancy = 0, skipped = 0; // 261231Cl 追加: 占有率が不明の席と、元素を決められずに落とした席の数
        // 261211Cl 追加: 異方性の温度因子の行をラベルで引く表 (同じラベルが複数あれば最初の行。下の旧い走査と同じ)。席ごとに全行を走査すると、席の多い CIF で席の数の 2 乗に比例して遅くなる
        var anisoByLabel = new Dictionary<string, List<(string Label, string Data)>>();
        foreach (var g in CIF)
            foreach (var item in g)
                if (item.Label == "_atom_site_aniso_label")
                    anisoByLabel.TryAdd(item.Data, g);
        foreach (var cif in atomCIF)
        {
            //原子の情報
            //string atomLabel = "", atomSymbol = "", thermalDisplaceType = ""; // 261230Cl 変更前
            string atomLabel = "", atomSymbol = ""; // 261230Cl 変更: 入れるだけで読まれない thermalDisplaceType を外した
            string x = "", y = "", z = "", occ = "1";
            string uIso = "", u11 = "", u22 = "", u33 = "", u12 = "", u13 = "", u23 = "";
            string bIso = "", b11 = "", b22 = "", b33 = "", b12 = "", b13 = "", b23 = "";

            //まず基本的な原子位置や占有率などの情報を探す
            // 261230Cl 変更前 (4 行)
            //for (int j = 0; j < cif.Count; j++)
            //{
            //    var label = cif[j].Label;
            //    var data = cif[j].Data;
            foreach (var (label, data) in cif) // 261230Cl 変更
            {
                if (label == "_atom_site_type_symbol") atomSymbol = data;
                else if (label == "_atom_site_label") atomLabel = data;
                //else if (label == "_atom_site_thermal_displace_type") thermalDisplaceType = data; // 261230Cl 変更前
                else if (data != "?" && data != ".")
                {
                    if (label == "_atom_site_fract_x") x = data;// + shift.X;
                    else if (label == "_atom_site_fract_y") y = data;// + shift.X;
                    else if (label == "_atom_site_fract_z") z = data;// + shift.X;
                    else if (label == "_atom_site_occupancy") occ = data;
                    else if (label == "_atom_site_U_iso_or_equiv") uIso = data;
                    else if (label == "_atom_site_B_iso_or_equiv") bIso = data;
                }
            }

            if (shift.X != 0 || shift.Y != 0 || shift.Z != 0)
            {
                //var _x = Crystal2.Decompose(x, sgnum); // 261105Cl 変更前 (6 行)
                //var _y = Crystal2.Decompose(y, sgnum);
                //var _z = Crystal2.Decompose(z, sgnum);
                //x = Crystal2.Compose(_x.Value + shift.X, _x.Error);
                //y = Crystal2.Compose(_y.Value + shift.Y, _y.Error);
                //z = Crystal2.Compose(_z.Value + shift.Z, _z.Error);
                // 261105Cl 変更: x などは CIF の生の値 ("0.4689(2)")。Crystal2.Decompose は内部形式 (|誤差|) 用で括弧を読めず NaN になり、
                // Compose が空文字を返すので、原点をずらした結晶の誤差つきの座標が全部消えていた (COD 2104403 など。tools/AdpCheck r3)。
                // CIF の数値として読んでずらす。CIF の数値でないもの (分数 "1/4" など) は従来どおり Decompose で読む
                string shiftText(string s, double d) => scaleValueText(s, 1, d) is { Length: > 0 } t ? t
                    : Crystal2.Decompose(s, sgnum) is var (v, e) && !double.IsNaN(v) ? Crystal2.Compose(v + d, e) : s;
                (x, y, z) = (shiftText(x, shift.X), shiftText(y, shift.Y), shiftText(z, shift.Z));
            }

            //次に異方性の温度散乱因子をさがす (等方性の温度因子は既に上のループで読み込まれている)
            // for (int k = 0; k < CIF.Count; k++) // 261211Cl 変更前 (2 行と下の break)
            // {
            //     if (CIF[k].Exists(item => item.Label == "_atom_site_aniso_label" && item.Data == atomLabel))
            if (anisoByLabel.TryGetValue(atomLabel, out var anisoRow)) // 261211Cl 変更: 表で引く
                {
                    //for (int l = 0; l < anisoRow.Count; l++) // 261230Cl 変更前
                    foreach (var (label, data) in anisoRow) // 261230Cl 変更
                    {
                        // var label = CIF[k][l].Label; // 261211Cl 変更前 (2 行)
                        // var data = CIF[k][l].Data;
                        //var (label, data) = anisoRow[l]; // 261211Cl 変更 // 261230Cl 変更前
                        if (data != "?" && data != ".")
                        {
                            if (label == "_atom_site_aniso_U_11") u11 = data;
                            else if (label == "_atom_site_aniso_U_22") u22 = data;
                            else if (label == "_atom_site_aniso_U_33") u33 = data;
                            else if (label == "_atom_site_aniso_U_12") u12 = data;
                            else if (label == "_atom_site_aniso_U_13") u13 = data;
                            else if (label == "_atom_site_aniso_U_23") u23 = data;
                            else if (label == "_atom_site_aniso_B_11") b11 = data;
                            else if (label == "_atom_site_aniso_B_22") b22 = data;
                            else if (label == "_atom_site_aniso_B_33") b33 = data;
                            else if (label == "_atom_site_aniso_B_12") b12 = data;
                            else if (label == "_atom_site_aniso_B_13") b13 = data;
                            else if (label == "_atom_site_aniso_B_23") b23 = data;
                        }
                    }
                    // break; // 261211Cl 変更前
                }
            // } // 261211Cl 変更前
            //ラベル名から元素を探す
            //int atomicNumber = 0; // 261228Cl 変更前
            // 261228Cl 変更: Bk と Cf は、下の探し方 (96 番まで) では B と C になるので、種類の欄に書いてあるときだけ先に決める。ラベル (Cf1 など) は、炭素の番号のことがあるので使わない
            int atomicNumber = atomSymbol.StartsWith("Bk", Ord) ? 97 : atomSymbol.StartsWith("Cf", Ord) ? 98 : 0;
            var atomName = atomSymbol.Length == 0 ? atomLabel : atomSymbol;

            for (int q = atomName.Length; q > 0 && atomicNumber == 0; q--)
            {
                //var temp = atomName[..q]; // 261111Cl 変更前 (6 行)
                //for (int k = 0; k <= 96 && atomicNumber == 0; k++)
                //{
                //    if (AtomStatic.AtomicName(k).ToLower() == temp.ToLower())
                //        atomicNumber = k;
                //}
                // 261111Cl 変更: 1 文字ずつ ToLower() した文字列を q×97 回作っていたのを、span 版 (ASCII の大文字小文字を区別しない Ordinal 比較) にする。
                // 現在のカルチャに依らなくなる (tr-TR で "SI1" が S になっていた)。日本語・英語の環境では結果は同じ
                var temp = atomName.AsSpan(0, q);
                atomicNumber = AtomStatic.AtomicNumber(temp, caseSensitive: false);

                if (temp is "OH")
                {
                    atomicNumber = -1;
                    break;
                }
                else if (temp is "D")
                {
                    atomicNumber = 255;
                    break;
                }
            }

            ////Bタイプが全て ”” だったら、Uタイプと判定 // 261105Cl 変更前 (14 行)
            //var isU = bIso.Length == 0 && b11.Length == 0 && b12.Length == 0 && b13.Length == 0 && b22.Length == 0 && b23.Length == 0 && b33.Length == 0;
            ////非等方性が全て ”” だったら、等方性と判断
            //var isIso = isU ?
            //    u11.Length == 0 && u12.Length == 0 && u13.Length == 0 && u22.Length == 0 && u23.Length == 0 && u33.Length == 0 :
            //    b11.Length == 0 && b12.Length == 0 && b13.Length == 0 && b22.Length == 0 && b23.Length == 0 && b33.Length == 0;
            //
            //var iso = isU ? uIso : bIso;
            //
            //if (iso.Length == 0)
            //    iso = "0";
            //
            //string[] aniso = isU ? //11, 22, 33, 12, 23, 31の順番
            //    [u11, u22, u33, u12, u23, u13] :
            //    [b11, b22, b33, b12, b23, b13];
            // 261105Cl 変更: 異方性があるときは U 型にそろえる。
            // (1) CIF の _atom_site_aniso_B_ij は Å² の B (= 8π²U、CIF core 辞書) だが、ReciPro の B 型の異方性は無次元の β (exp(−hᵀβh)) なので、
            //     以前のように B_ij をそのまま B 型として入れると DW が桁違いになっていた (格子の大きさで変わる。tools/AdpCheck cifb で 260 倍)。B_ij / 8π² = U_ij に直す。
            // (2) 以前は _atom_site_B_iso_or_equiv があるだけで B 型と判定したため、B_iso と _atom_site_aniso_U_ij が並ぶ CIF では U_ij を捨てていた
            bool anyAnisoU = u11.Length + u22.Length + u33.Length + u12.Length + u13.Length + u23.Length > 0;
            bool anyAnisoB = b11.Length + b22.Length + b33.Length + b12.Length + b13.Length + b23.Length > 0;
            const double bToU = 1 / (8 * Math.PI * Math.PI);
            bool isU, isIso;
            string iso;
            string[] aniso; //11, 22, 33, 12, 23, 31の順番
            if (anyAnisoU || anyAnisoB)
            {
                isU = true;
                isIso = false;
                aniso = anyAnisoU ? [u11, u22, u33, u12, u23, u13] : [.. new[] { b11, b22, b33, b12, b23, b13 }.Select(s => scaleValueText(s, bToU))];
                iso = uIso.Length > 0 ? uIso : bIso.Length > 0 ? scaleValueText(bIso, bToU) : "0";
            }
            else
            {
                isU = bIso.Length == 0;
                isIso = true;
                iso = isU ? uIso : bIso;
                aniso = isU ? [u11, u22, u33, u12, u23, u13] : [b11, b22, b33, b12, b23, b13];
            }
            if (iso.Length == 0)
                iso = "0";

            if (atomicNumber != 0 && cif.Contains(("_atom_site_occupancy", "?"))) unknownOccupancy++; // 261231Cl 追加
            if (atomicNumber > 0)
                atoms.Add(new Atoms2(atomLabel, atomicNumber, 0, 0, [x, y, z], occ, isIso, isU, iso, aniso));
            else if (atomicNumber == -1)//"OH"のときの対処
            {
                atoms.Add(new Atoms2(atomLabel, 1, 0, 0, [x, y, z], occ, isIso, isU, iso, aniso));
                atoms.Add(new Atoms2(atomLabel, 8, 0, 0, [x, y, z], occ, isIso, isU, iso, aniso));
            }
            //else skippedSites?.Add(atomLabel); // 261211Cl 追加: 元素を決められなかった席 // 261231Cl 変更前
            else // 261231Cl 変更
            {
                skippedSites?.Add(atomLabel);
                skipped++;
            }
        }

        // 261231Cl 追加 (積み残し B01): 占有率が「不明」(?) の席は 1 として読むので、そう書く。「.」は規約どおりの 1 なので書かない。元素を決められずに落とした席は数えない
        var occupancyNote = unknownOccupancy == 0 ? null : $"ReciPro: the occupancy of {unknownOccupancy} of the {atomCIF.Count - skipped} atom sites is unknown ('?') in this CIF file; 1 was used.";
        if (report != null && unknownOccupancy > 0) report.UnknownOccupancy = (unknownOccupancy, atomCIF.Count - skipped);
        //var notes = temperatures.Select(t => $"{t.Name} measured at {t.Text} K.").Prepend(symmetryNote).Where(s => s != null).ToArray(); // 261227Cl 変更前
        //var notes = temperatures.Select(t => $"{t.Name} measured at {t.Text} K.").Prepend(atomNote).Prepend(symmetryNote).Where(s => s != null).ToArray(); // 261227Cl 変更 // 261228Cl 変更前
        // 261228Cl 変更: 測定についての項目も。理論計算の構造では、測定したようには書かない (線源の欄に、書式のひな形の Mo Kα などが残っていることもある)
        var isTheoretical = measured.TryGetValue("_cod_struct_determination_method", out var method) && method[0].Equals("theoretical", StringComparison.OrdinalIgnoreCase);
        var notes = (isTheoretical ? ["Theoretical structure (not measured)."] : temperatures.Select(t => $"{t.Name} measured at {t.Text} K.").Concat(MeasurementNotes(measured, isPowder))).Prepend(occupancyNote).Prepend(atomNote).Prepend(symmetryNote).Where(s => s != null).ToArray();

        if (journalNameFull != "" || journalCodenASTM != "") journal.Append(journalNameFull).Append(' ').Append(journalCodenASTM);
        if (issue != "") journal.Append(", ").Append(issue);
        if (volume != "") journal.Append(", ").Append(volume);
        if (year != "") journal.Append('(').Append(year).Append(')');
        if (pageFirst != "") journal.Append(", ").Append(pageFirst);
        if (pageLast != "") journal.Append('-').Append(pageLast);

        // 261230Cl 変更前 (6 行)
        //var authors = new StringBuilder();
        //for(int i = 0; i< author.Count; i++)
        //    if(i== author.Count -1)
        //        authors.Append(author[i].Replace(",", ""));
        //    else
        //        authors.Append(author[i].Replace(",", "") + ", \r\n");
        var authors = string.Join(", \r\n", author.Select(s => s.Replace(",", ""))); // 261230Cl 変更

        return new Crystal2
        {
            CellTexts = [a, b, c, alpha, beta, gamma],
            sym = (short)sgnum,
            note = notes.Length == 0 ? null : string.Join("\r\n", notes), // 261226Cl 追加 // 261227Cl 変更: 測定温度も
            name = name,
            atoms = atoms,
            //auth = authors.ToString().TrimEnd([' ', ',']).Replace(".", ""), // 261230Cl 変更前
            auth = authors.TrimEnd([' ', ',']).Replace(".", ""), // 261230Cl 変更
            jour = journal.ToString(),
            sect = sectionTitle,
            argb = Color.FromArgb(rnd.Next(255), rnd.Next(255), rnd.Next(255)).ToArgb()
        };
    }

 

    private static V3 norm(V3 v)
    {
        var d = new[] { v.X, v.Y, v.Z };
        for (int i = 0; i < 3; i++)
        {
            while (d[i] > 0.9999999)
                d[i]--;
            while (d[i] < -0.0000001)
                d[i]++;
        }
        return new V3(d[0], d[1], d[2]);
    }

    /// <summary>261111Cl 追加: 530 設定の空間群記号を、SearchSGseriesNumberForCIF で比べる形に直した表。CIF 1 件ごとに 530 設定ぶんの
    /// Split/Join と Replace (計 530×4 回) をしていたのを、最初に使うときの 1 回だけにする。値は旧来の式と同じ</summary>
    private static class SgNameTables
    {
        /// <summary>Hall 記号の連続する空白・タブを空白 1 つにまとめる (旧 SearchSGseriesNumberForCIF 内の normalizeHall と同じ式)</summary>
        public static string NormalizeHall(string s) => string.Join(" ", s.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries));
        /// <summary>標準 Hall 記号 (SpaceGroupHallStandardStr) を NormalizeHall したもの</summary>
        public static readonly string[] HallStandardNormalized;
        /// <summary>標準 Hall 記号から空白を除いたもの</summary>
        public static readonly string[] HallStandardCompact;
        /// <summary>従来の Hall 記号 (SpaceGroupHallStr) から空白を除いたもの</summary>
        public static readonly string[] HallCompact;
        /// <summary>完全 H-M 記号 (SpaceGroupHMfullStr) から空白を除いたもの</summary>
        public static readonly string[] HMfullCompact;
        static SgNameTables()
        {
            var syms = SymmetryStatic.Symmetries;
            int n = SymmetryStatic.TotalSpaceGroupNumber;
            HallStandardNormalized = new string[n];
            HallStandardCompact = new string[n];
            HallCompact = new string[n];
            HMfullCompact = new string[n];
            for (int i = 0; i < n; i++)
            {
                HallStandardNormalized[i] = NormalizeHall(syms[i].SpaceGroupHallStandardStr);
                HallStandardCompact[i] = syms[i].SpaceGroupHallStandardStr.Replace(" ", "");
                HallCompact[i] = syms[i].SpaceGroupHallStr.Replace(" ", "");
                HMfullCompact[i] = syms[i].SpaceGroupHMfullStr.Replace(" ", "");
            }
        }
    }

    /// <summary>261219Cl 追加: CIF の対称操作の並び (中心化の併進も含む完全な集合。CIF の辞書の決まり) と、操作の集合 (回転 R と、格子併進を除いた併進 t) が
    /// 一致する設定を、ITA の 530 の設定 (series 1〜530) から探す。空間群の名前 (H-M・Hall) が無いときに使う (codex2 261219 a2 §4)。
    /// 一致する設定が無い・操作を読めない・同じ操作が重なる・番号 (spaceGroupNumber が 1〜230 のとき) と食い違うときは -1。
    /// 原点の移動・中心化の補い・531 以降 (ReciPro 独自の中心化した三斜晶) は扱わない (中心化を省いた並びは、別の群と区別できないことがある。例 I222 の 4 操作 = P222)。
    /// 530 の設定で操作の集合が同じなのは 322/324・326/328・330/332 (Ccce・Aeaa・Bbeb の原点 1) だけで、最初の設定を採る</summary>
    private static int SearchSGseriesNumberFromOperations(List<string> operations, int spaceGroupNumber)
    {
        // 操作 (x,y,z) → R x + t を、原点と基底ベクトルの像から (R, t) に分け、R は整数、t は 1/24 の倍数 (格子併進を除いて 0〜23) の文字列のキーにする。
        // R が整数でない・t が 1/24 の倍数から 1e-3 より離れているなら null (小数の併進 "x+0.3333" は読むが、任意の値を丸めて合わせない)
        static string? key(Func<double, double, double, (double X, double Y, double Z)> f)
        {
            var o = f(0, 0, 0);
            var images = new[] { f(1, 0, 0), f(0, 1, 0), f(0, 0, 1) };
            var sb = new StringBuilder();
            foreach (var axis in new Func<(double X, double Y, double Z), double>[] { p => p.X, p => p.Y, p => p.Z })
            {
                foreach (var image in images)
                {
                    var r = axis(image) - axis(o);
                    // if (Math.Abs(r - Math.Round(r)) > 1e-6) return null; // 261219Cl 変更前 (同じ日の修正。NaN を通していた)
                    if (!double.IsFinite(r) || Math.Abs(r - Math.Round(r)) > 1e-6) return null;
                    sb.Append((int)Math.Round(r)).Append(',');
                }
                // var t = axis(o) * 24; // 261219Cl 変更前 (3 行、同じ日の修正)
                // if (Math.Abs(t - Math.Round(t)) > 0.024) return null;
                // sb.Append(((int)Math.Round(t) % 24 + 24) % 24).Append(';');
                // 格子併進 (整数) を先に除いてから 1/24 に量子化する (大きな併進で int を越えない)。1e-9 は ±1e-3 の境を丸め誤差で非対称にしないため (codex2 a3 §7)
                var t = (axis(o) - Math.Floor(axis(o))) * 24;
                if (!double.IsFinite(t) || Math.Abs(t - Math.Round(t)) > 0.024 + 1e-9) return null;
                sb.Append((int)Math.Round(t) % 24).Append(';');
            }
            return sb.ToString();
        }

        var cif = new HashSet<string>(StringComparer.Ordinal);
        try
        {
            foreach (var op in operations)
            {
                var c = op.ToLowerInvariant().Replace(" ", "").Split(',');
                if (c.Length != 3 || !c.All(s => s.Length > 0 && s.All("xyz0123456789+-/.".Contains)))
                    return -1;
                if (key(AffineGen.Parse(c[0], c[1], c[2], allowDecimal: true).Apply) is not { } k || !cif.Add(k))
                    return -1; // 読めない、または同じ操作が重なる
            }
        }
        catch (Exception e) when (e is FormatException or OverflowException) { return -1; }

        for (int i = 1; i <= 530; i++)
        {
            var generators = SymmetryStatic.WyckoffPositions[i][0].PositionGenerator; // 一般位置 (中心化の併進を含む)
            if (generators.Length == cif.Count && generators.All(g => key(g.Apply) is { } k && cif.Contains(k)))
                return spaceGroupNumber is >= 1 and <= 230 && SymmetryStatic.Symmetries[i].SpaceGroupNumber != spaceGroupNumber ? -1 : i;
        }
        return -1;
    }

    //private static int SearchSGseriesNumberForCIF(string SgNameHM, string SgNameHall, int SpaceGroupNumber, bool isRhomboShape, bool isAlpha90, bool isBeta90, bool isGamma90) // 261105Cl 変更前
    /// <param name="operations">261105Cl 追加: CIF の対称操作 (_space_group_symop_operation_xyz / _symmetry_equiv_pos_as_xyz)。
    /// 空白なしの Hall 記号が違う群の複数の設定に当たるとき、どれを採るかの判定に使う。null や空なら使わない。</param>
    private static int SearchSGseriesNumberForCIF(string SgNameHM, string SgNameHall, int SpaceGroupNumber, bool isRhomboShape, bool isAlpha90, bool isBeta90, bool isGamma90, IEnumerable<string>? operations = null) // 261105Cl operations を追加
    {
        int symmetrySeriesNumber = -1;
        if (SgNameHall != "")
        {
            // 261105Cl 修正: Hall 記号では空白が区切りの意味を持つ (例 'P 3 2' = P312 と 'P 32' = P3_2)。旧実装は CIF 側の空白を除き、
            //   空白なしの表 (SpaceGroupHallStr) と比べていたため、P312 → P3_2、P622 → P6_2 に誤って割り当てていた。また表の表記が標準
            //   (ITA/spglib) と異なる 57 設定では一致せず H-M 経路に落ちていた。標準表記 (SpaceGroupHallStandardStr, 空白あり) と、
            //   連続する空白を 1 つにまとめた文字列どうしで比べる。空白なしの表記 (旧版が書き出した CIF など) は、空白を除いた比較で
            //   1 つの設定に決まる場合だけ受け付ける。
            //var hall = SgNameHall.Replace(" ", ""); // 261105Cl 変更前
            //for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
            //    if (hall == SymmetryStatic.Symmetries[i].SpaceGroupHallStr)
            //    {
            //        symmetrySeriesNumber = i;
            //        break;
            //    }
            //if (symmetrySeriesNumber != -1)
            //    return symmetrySeriesNumber;
            //static string normalizeHall(string s) => string.Join(" ", s.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries)); // 261111Cl 変更前 (SgNameTables.NormalizeHall へ)
            //var hall = normalizeHall(SgNameHall);
            //for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
            //    if (hall == normalizeHall(SymmetryStatic.Symmetries[i].SpaceGroupHallStandardStr))
            //        return i;
            // 261111Cl 変更: 530 設定側の正規化は SgNameTables に 1 回だけ作った表を使う (最初に一致した設定を採るのは同じ)
            var hall = SgNameTables.NormalizeHall(SgNameHall);
            for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
                if (hall == SgNameTables.HallStandardNormalized[i])
                    return i;

            // 空白なしの比較は、標準表記と従来表記 (SpaceGroupHallStr。旧版が CIF に書き出していた表記) の両方で行う。
            // 'P32' (P3_2 と P312) や 'P62' (P6_2 と P622) のように複数の設定に当たるときは採らず、H-M 記号で決める。
            // 261105Cl 追記: 複数の設定に当たっても、それらがすべて同じ群 (対称操作の集合が同じ。'C22-1bc' の Ccce(1) abc と ba-c など) なら最初の設定を採る。
            //   違う群のときは、CIF の対称操作と一致する設定がちょうど 1 つならそれを採る。決まらなければ H-M 記号で、H-M 記号も無ければ番号で決める。
            var compact = hall.Replace(" ", "");
            // 261105Cl 追加: 群どうしの比較は、一般位置 p の像の集合で行う (座標の差が格子併進なら同じ点)。
            //   CIF の対称操作は、x, y, z と整数・分数だけの式 ('-x+y, -x, z+2/3' など) なら読む。それ以外 (小数など) を含むときは使わない。
            var p = (X: 0.111, Y: 0.234, Z: 0.457); // 261105Cl 追加 (下の対称操作の確認と同じ一般位置)
            static bool covers(IEnumerable<(double X, double Y, double Z)> a, IEnumerable<(double X, double Y, double Z)> b) // 261105Cl 追加: a の各点が b のどれかと格子併進を除いて一致
                => a.All(u => b.Any(v => Math.Abs(Math.IEEERemainder(u.X - v.X, 1)) < 1e-6 && Math.Abs(Math.IEEERemainder(u.Y - v.Y, 1)) < 1e-6 && Math.Abs(Math.IEEERemainder(u.Z - v.Z, 1)) < 1e-6));
            (double X, double Y, double Z)[]? cifOrbit = null; // 261105Cl 追加
            try // 261105Cl 追加
            { // 261105Cl 追加
                var ops = operations?.Select(o => o.ToLowerInvariant().Replace(" ", "").Split(',')).ToArray(); // 261105Cl 追加
                if (ops?.Length > 0 && ops.All(c => c.Length == 3 && c.All(t => t.Length > 0 && t.All("xyz0123456789+-/".Contains)))) // 261105Cl 追加 (AffineGen.Parse は想定外の文字 (小数点など) があると先へ進まず無限ループになるので、先に弾く)
                    cifOrbit = [.. ops.Select(c => AffineGen.Parse(c[0], c[1], c[2]).Apply(p.X, p.Y, p.Z))]; // 261105Cl 追加
            } // 261105Cl 追加
            catch (Exception e) when (e is FormatException or OverflowException) { cifOrbit = null; } // 261105Cl 追加 ('1/' など)
            // 261105Cl 追記: その後 AffineGen.Parse 自身も読めない式で FormatException を投げるようにした (無限ループしない)。上の文字の確認は、大文字を小文字にしてから読むために残す
            foreach (var standard in new[] { true, false })
            {
                //int hit = -1, hitCount = 0; // 261105Cl 変更前
                var hits = new List<int>(); // 261105Cl
                var table = standard ? SgNameTables.HallStandardCompact : SgNameTables.HallCompact; // 261111Cl 追加
                for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
                {
                    //var s = SymmetryStatic.Symmetries[i]; // 261111Cl 変更前 (2 行)
                    //if (compact == (standard ? s.SpaceGroupHallStandardStr : s.SpaceGroupHallStr).Replace(" ", ""))
                    if (compact == table[i]) // 261111Cl 変更: 空白を除いた表を 1 回だけ作って比べる (一致の順・件数は同じ)
                        hits.Add(i); // 261105Cl
                    //{ // 261105Cl 変更前
                    //    hit = i;
                    //    hitCount++;
                    //}
                }
                //if (hitCount == 1) // 261105Cl 変更前
                //    return hit;
                if (hits.Count == 1) // 261105Cl
                    return hits[0]; // 261105Cl
                if (hits.Count > 1) // 261105Cl 追加
                {
                    var orbits = hits.Select(i => SymmetryStatic.WyckoffPositions[i][0].GeneratePositions(p.X, p.Y, p.Z).Select(v => (v.X, v.Y, v.Z)).ToArray()).ToArray(); // 261105Cl 追加
                    if (orbits.All(o => covers(o, orbits[0]) && covers(orbits[0], o))) // 261105Cl 追加: すべて同じ群
                        return hits[0]; // 261105Cl 追加
                    var matched = hits.Where((_, k) => cifOrbit != null && covers(orbits[k], cifOrbit) && covers(cifOrbit, orbits[k])).ToArray(); // 261105Cl 追加
                    if (matched.Length == 1) // 261105Cl 追加
                        return matched[0]; // 261105Cl 追加
                }
            }
        }

        SgNameHM = SgNameHM.TrimStart(' ').TrimEnd(' ');


        if (!SgNameHM.Contains(' ') && SgNameHM.Contains('_'))
            for (int i = 1; i < SgNameHM.Length - 1; i++)
                if (SgNameHM[i] == '_' && '0' < SgNameHM[i - 1] && '9' > SgNameHM[i - 1] && '0' < SgNameHM[i + 1] && '9' > SgNameHM[i + 1])
                {
                    SgNameHM = SgNameHM.Remove(i, 1);
                    SgNameHM = SgNameHM.Insert(i, "sub");
                    i += 3;
                }

        Replace(ref SgNameHM, "_", " ");

        Replace(ref SgNameHM, "{hexagonal axes}", " ");
        Replace(ref SgNameHM, "{rhombohedral axes}", " ");

        SgNameHM = SgNameHM.TrimStart(' ').TrimEnd(' ');

        if (SgNameHM.EndsWith("RS", Ord) || SgNameHM.EndsWith("HR", Ord))
            SgNameHM = SgNameHM[..^2].TrimEnd(' ');

        if (SgNameHM.EndsWith("H", Ord) || SgNameHM.EndsWith("h", Ord) || SgNameHM.EndsWith("R", Ord) || SgNameHM.EndsWith("r", Ord))
            SgNameHM = SgNameHM[..^1].TrimEnd(' ');

        if (SgNameHM.EndsWith(":", Ord))
            SgNameHM = SgNameHM[..^1].TrimEnd(' ');

        bool IsOrigineChoice2 = false;
        if (SgNameHM.EndsWith("Z", Ord))//最後にZがついていたらOriginChoice2
        {
            IsOrigineChoice2 = true;
            SgNameHM = SgNameHM.TrimEnd('Z').TrimEnd();
        }
        if (SgNameHM.EndsWith("S", Ord))//最後がSだったらOriginChoice1
            SgNameHM = SgNameHM.TrimEnd('S').TrimEnd();

        // 261230Cl 変更前 (34 行)
        //if (SgNameHM.EndsWith("S1", Ord))//最後がS1だったらOriginChoice1
        //    SgNameHM = SgNameHM.Replace("S1", "").TrimEnd();
        //if (SgNameHM.EndsWith("Z1", Ord))//最後がZ1だったらOriginChoice1
        //    SgNameHM = SgNameHM.Replace("Z1", "").TrimEnd();
        //if (SgNameHM.EndsWith(":S1", Ord))//最後が:S1だったらOriginChoice1
        //    SgNameHM = SgNameHM.Replace(":S1", "").TrimEnd();
        //if (SgNameHM.EndsWith(":1", Ord))//最後が:1だったらOriginChoice1
        //    SgNameHM = SgNameHM.Replace(":1", "").TrimEnd();

        //if (SgNameHM.EndsWith("S2", Ord))//最後がS2だったらOriginChoice2
        //{
        //    SgNameHM = SgNameHM.Replace("S2", "").TrimEnd();
        //    IsOrigineChoice2 = true;
        //}
        //if (SgNameHM.EndsWith("Z2", Ord))//最後がZ2だったらOriginChoice2
        //{
        //    SgNameHM = SgNameHM.Replace("Z2", "").TrimEnd();
        //    IsOrigineChoice2 = true;
        //}
        //if (SgNameHM.EndsWith(":S2", Ord))//最後が:S2だったらOriginChoice2
        //{
        //    SgNameHM = SgNameHM.Replace(":S2", "").TrimEnd();
        //    IsOrigineChoice2 = true;
        //}
        //if (SgNameHM.EndsWith(":2", Ord))//最後が:S2だったらOriginChoice2
        //{
        //    SgNameHM = SgNameHM.Replace(":2", "").TrimEnd();
        //    IsOrigineChoice2 = true;
        //}
        //if (SgNameHM.EndsWith("O2", Ord))//最後が:S2だったらOriginChoice2
        //{
        //    SgNameHM = SgNameHM.Replace("O2", "").TrimEnd();
        //    IsOrigineChoice2 = true;
        //}
        // 261230Cl 変更: 最後が S1・Z1・:S1・:1 なら OriginChoice1、S2・Z2・:S2・:2・O2 なら OriginChoice2 (この順に、当たるたびに外す)
        //foreach (var (suffix, isChoice2) in new[] { ("S1", false), ("Z1", false), (":S1", false), (":1", false), ("S2", true), ("Z2", true), (":S2", true), (":2", true), ("O2", true) }) // 261231Cl 変更前
        // 261231Cl 変更: ":S1"・":S2" を "S1"・"S2" より先に外す (後だと ':' が残り、どの設定にも当たらなかった)
        foreach (var (suffix, isChoice2) in new[] { (":S1", false), ("S1", false), ("Z1", false), (":1", false), (":S2", true), ("S2", true), ("Z2", true), (":2", true), ("O2", true) })
            if (SgNameHM.EndsWith(suffix, Ord))
            {
                SgNameHM = SgNameHM.Replace(suffix, "").TrimEnd();
                IsOrigineChoice2 |= isChoice2;
            }

     

        Replace(ref SgNameHM, "~", "");

        // 261105Cl 追加: H-M 記号が無い (空白なしの Hall 記号が違う群の複数の設定に当たり、対称操作でも決まらなかった場合など) と、
        //   下の SgNameHM[0] で IndexOutOfRangeException になり、呼び出し側の catch で CIF が開けなかった。H-M 記号では探せないので、
        //   末尾の救済と同じく番号の最初の設定を採る。番号も無ければ -1 (決まらない)。
        if (SgNameHM.Length == 0) // 261105Cl 追加
            return SpaceGroupNumber is >= 1 and <= 230 ? Array.FindIndex(SymmetryStatic.Symmetries, s => s.SpaceGroupNumber == SpaceGroupNumber) : -1; // 261105Cl 追加

        //一文字目以降の英字は全て小文字に
        //SgNameHM = SgNameHM[0] + SgNameHM[1..].ToLower();// 261112Cl 変更前: 現在のカルチャに依存 (tr-TR では I が点のない ı になり、記号が見つからない)
        SgNameHM = SgNameHM[0] + SgNameHM[1..].ToLowerInvariant();// 261112Cl 変更: カルチャに依存しない小文字化

        // 261231Cl 追加: 空白が無い ("P4122") か、格子の記号の後だけにある ("P 4122") 記号は、表の記号と丸ごと比べる (正方晶〜立方晶)。
        //   下の部分的な置換では、P422 が P4₂22、P622 が P6₂22、P43 が P432 になり、P41・P4122・P3112・P4332 などは見つからなかった
        var joined = SgNameHM.Replace(" ", "");
        var exact = SgNameHM.AsSpan(1).Trim().Contains(' ') ? null
            : SymmetryStatic.Symmetries.FirstOrDefault(s => s.SpaceGroupNumber >= 75 && s.SpaceGroupHMStr.Replace("sub", "") == joined).SpaceGroupHMStr;

        Replace(ref SgNameHM,"P(-1)", "P-1");

        Replace(ref SgNameHM,"R 32", "R32");

        Replace(ref SgNameHM,"P3(1)21", "P 3sub1 2 1");
        Replace(ref SgNameHM,"P3(2)21", "P 3sub2 2 1");
        Replace(ref SgNameHM,"P3121", "P 3sub1 2 1");
        Replace(ref SgNameHM,"P3221", "P 3sub2 2 1");
        Replace(ref SgNameHM,"P 31 21", "P 3sub1 2 1");
        Replace(ref SgNameHM,"P 32 21", "P 3sub2 2 1");
        Replace(ref SgNameHM,"P321", "P 3 2 1");

        Replace(ref SgNameHM,"P61", "P 6sub1");
        Replace(ref SgNameHM,"P62", "P 6sub2");
        Replace(ref SgNameHM,"P63", "P 6sub3");
        Replace(ref SgNameHM,"P64", "P 6sub4");
        Replace(ref SgNameHM,"P65", "P 6sub5");

        Replace(ref SgNameHM,"I41", "I 4sub1");
        Replace(ref SgNameHM,"P42", "P 4sub2");

        Replace(ref SgNameHM,"P42/m b c", "P 4sub2/m b c");

        Replace(ref SgNameHM,"P4322", "P 4sub3 2 2");

        Replace(ref SgNameHM," 61", " 6sub1");
        Replace(ref SgNameHM," 62", " 6sub2");
        Replace(ref SgNameHM," 63", " 6sub3");
        Replace(ref SgNameHM," 64", " 6sub4");
        Replace(ref SgNameHM," 65", " 6sub5");
        Replace(ref SgNameHM," 41", " 4sub1");
        Replace(ref SgNameHM," 42", " 4sub2");
        Replace(ref SgNameHM," 43", " 4sub3");
        Replace(ref SgNameHM," 31", " 3sub1");
        Replace(ref SgNameHM," 32", " 3sub2");
        Replace(ref SgNameHM," 21", " 2sub1");

        Replace(ref SgNameHM,"2(1)", " 2sub1");
        Replace(ref SgNameHM,"3(1)", " 3sub1");
        Replace(ref SgNameHM,"3(2)", " 3sub2");
        Replace(ref SgNameHM,"4(1)", " 4sub1");
        Replace(ref SgNameHM,"4(2)", " 4sub2");
        Replace(ref SgNameHM,"4(3)", " 4sub3");
        Replace(ref SgNameHM,"6(1)", " 6sub1");
        Replace(ref SgNameHM,"6(2)", " 6sub2");
        Replace(ref SgNameHM,"6(3)", " 6sub3");
        Replace(ref SgNameHM,"6(4)", " 6sub4");
        Replace(ref SgNameHM,"6(5)", " 6sub5");

        Replace(ref SgNameHM,"21", " 2sub1");

        Replace(ref SgNameHM,"  ", " ");

        if (exact != null) SgNameHM = exact; // 261231Cl 追加
        string temp = SgNameHM.Replace(" ", "");
        #region
        if (temp == "Pm3") SgNameHM = "P m -3";
        else if (temp == "Pn3") SgNameHM = "P n -3";
        else if (temp == "Fm3") SgNameHM = "F m -3";
        else if (temp == "Fd3") SgNameHM = "F d -3";
        else if (temp == "Im3") SgNameHM = "I m -3";
        else if (temp == "Pa3") SgNameHM = "P a -3";
        else if (temp == "Ia3") SgNameHM = "I a -3";

        else if (temp == "Pm3m") SgNameHM = "P m -3 m";
        //else if (temp == "Pn3n") SgNameHM = "P m -3 m";
        else if (temp == "Pn3n") SgNameHM = "P n -3 n"; // 260718Cl: AMC 経路 (CellParamForAmc) と同じ Pn3n→Pm-3m 誤マップを修正 (261230Cl 訂正)
        else if (temp == "Pm3n") SgNameHM = "P m -3 n";
        else if (temp == "Pn3m") SgNameHM = "P n -3 m";
        else if (temp == "Fm3m") SgNameHM = "F m -3 m";
        else if (temp == "Fm3c") SgNameHM = "F m -3 c";
        else if (temp == "Fd3m") SgNameHM = "F d -3 m";
        else if (temp == "Fd3c") SgNameHM = "F d -3 c";
        else if (temp == "Im3m") SgNameHM = "I m -3 m";
        else if (temp == "Ia3d") SgNameHM = "I a -3 d";
        //else if (temp == "I2sub1/a-3") SgNameHM = "I a 3";
        else if (temp == "I2sub1/a-3") SgNameHM = "I a -3"; // 260718Cl: マイナス欠落。空白除去後の検索語 "Ia3" はテーブル名 "Ia-3" と絶対に一致しない (AMC 経路は正しく Ia-3)


        else if (temp == "R-32/c") SgNameHM = "R -3 c";

        else if (temp == "P2" && isAlpha90 && isGamma90) SgNameHM = "P 1 2 1";
        else if (temp == "P2" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2";
        else if (temp == "P2" && isBeta90 && isGamma90) SgNameHM = "P 2 1 1";
        else if (temp == "P2sub1" && isAlpha90 && isGamma90) SgNameHM = "P 1 2sub1 1";
        else if (temp == "P2sub1" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2sub1";
        else if (temp == "P2sub1" && isBeta90 && isGamma90) SgNameHM = "P 2sub1 1 1";
        else if (temp == "C2" && isAlpha90 && isGamma90) SgNameHM = "C 1 2 1";
        else if (temp == "A2" && isAlpha90 && isGamma90) SgNameHM = "A 1 2 1";
        else if (temp == "I2" && isAlpha90 && isGamma90) SgNameHM = "I 1 2 1";
        else if (temp == "A2" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 2";
        else if (temp == "B2" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 2";
        else if (temp == "I2" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 2";
        else if (temp == "B2" && isBeta90 && isGamma90) SgNameHM = "B 2 1 1";
        else if (temp == "C2" && isBeta90 && isGamma90) SgNameHM = "C 2 1 1";
        else if (temp == "I2" && isBeta90 && isGamma90) SgNameHM = "I 2 1 1";
        else if (temp == "Pm" && isAlpha90 && isGamma90) SgNameHM = "P 1 m 1";
        else if (temp == "Pm" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 m";
        else if (temp == "Pm" && isBeta90 && isGamma90) SgNameHM = "P m 1 1";
        else if (temp == "Pc" && isAlpha90 && isGamma90) SgNameHM = "P 1 c 1";
        else if (temp == "Pn" && isAlpha90 && isGamma90) SgNameHM = "P 1 n 1";
        else if (temp == "Pa" && isAlpha90 && isGamma90) SgNameHM = "P 1 a 1";
        else if (temp == "Pa" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 a";
        else if (temp == "Pn" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 n";
        else if (temp == "Pb" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 b";
        else if (temp == "Pb" && isBeta90 && isGamma90) SgNameHM = "P b 1 1";
        else if (temp == "Pn" && isBeta90 && isGamma90) SgNameHM = "P n 1 1";
        else if (temp == "Pc" && isBeta90 && isGamma90) SgNameHM = "P c 1 1";
        else if (temp == "Cm" && isAlpha90 && isGamma90) SgNameHM = "C 1 m 1";
        else if (temp == "Am" && isAlpha90 && isGamma90) SgNameHM = "A 1 m 1";
        else if (temp == "Im" && isAlpha90 && isGamma90) SgNameHM = "I 1 m 1";
        else if (temp == "Am" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 m";
        else if (temp == "Bm" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 m";
        else if (temp == "Im" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 m";
        else if (temp == "Bm" && isBeta90 && isGamma90) SgNameHM = "B m 1 1";
        else if (temp == "Cm" && isBeta90 && isGamma90) SgNameHM = "C m 1 1";
        else if (temp == "Im" && isBeta90 && isGamma90) SgNameHM = "I m 1 1";
        else if (temp == "Cc" && isAlpha90 && isGamma90) SgNameHM = "C 1 c 1";
        else if (temp == "An" && isAlpha90 && isGamma90) SgNameHM = "A 1 n 1";
        else if (temp == "Ia" && isAlpha90 && isGamma90) SgNameHM = "I 1 a 1";
        else if (temp == "Aa" && isAlpha90 && isGamma90) SgNameHM = "A 1 a 1";
        else if (temp == "Cn" && isAlpha90 && isGamma90) SgNameHM = "C 1 n 1";
        else if (temp == "Ic" && isAlpha90 && isGamma90) SgNameHM = "I 1 c 1";
        else if (temp == "Aa" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 a";
        else if (temp == "Bn" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 n";
        else if (temp == "Ib" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 b";
        else if (temp == "Bb" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 b";
        else if (temp == "An" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 n";
        else if (temp == "Ia" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 a";
        else if (temp == "Bb" && isBeta90 && isGamma90) SgNameHM = "B b 1 1";
        else if (temp == "Cn" && isBeta90 && isGamma90) SgNameHM = "C n 1 1";
        else if (temp == "Ic" && isBeta90 && isGamma90) SgNameHM = "I c 1 1";
        else if (temp == "Cc" && isBeta90 && isGamma90) SgNameHM = "C c 1 1";
        else if (temp == "Bn" && isBeta90 && isGamma90) SgNameHM = "B n 1 1";
        else if (temp == "Ib" && isBeta90 && isGamma90) SgNameHM = "I b 1 1";
        else if (temp == "P2/m" && isAlpha90 && isGamma90) SgNameHM = "P 1 2/m 1";
        else if (temp == "P2/m" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2/m";
        else if (temp == "P2/m" && isBeta90 && isGamma90) SgNameHM = "P 2/m 1 1";
        // 261226Cl 変更 (3 行): AMC と同じく、照合する名前を "P2sub/m" から "P2sub1/m" へ直した。以前は P 21/m がどれにも当たらず、b 軸以外の設定でも b 軸の設定で読んでいた
        else if (temp == "P2sub1/m" && isAlpha90 && isGamma90) SgNameHM = "P 1 2sub1/m 1";
        else if (temp == "P2sub1/m" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2sub1/m";
        else if (temp == "P2sub1/m" && isBeta90 && isGamma90) SgNameHM = "P 2sub1/m 1 1";
        else if (temp == "C2/m" && isAlpha90 && isGamma90) SgNameHM = "C 1 2/m 1";
        else if (temp == "A2/m" && isAlpha90 && isGamma90) SgNameHM = "A 1 2/m 1";
        else if (temp == "I2/m" && isAlpha90 && isGamma90) SgNameHM = "I 1 2/m 1";
        else if (temp == "A2/m" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 2/m";
        else if (temp == "B2/m" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 2/m";
        else if (temp == "I2/m" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 2/m";
        else if (temp == "B2/m" && isBeta90 && isGamma90) SgNameHM = "B 2/m 1 1";
        else if (temp == "C2/m" && isBeta90 && isGamma90) SgNameHM = "C 2/m 1 1";
        else if (temp == "I2/m" && isBeta90 && isGamma90) SgNameHM = "I 2/m 1 1";
        else if (temp == "P2/c" && isAlpha90 && isGamma90) SgNameHM = "P 1 2/c 1";
        else if (temp == "P2/n" && isAlpha90 && isGamma90) SgNameHM = "P 1 2/n 1";
        else if (temp == "P2/a" && isAlpha90 && isGamma90) SgNameHM = "P 1 2/a 1";
        else if (temp == "P2/a" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2/a";
        else if (temp == "P2/n" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2/n";
        else if (temp == "P2/b" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2/b";
        else if (temp == "P2/b" && isBeta90 && isGamma90) SgNameHM = "P 2/b 1 1";
        else if (temp == "P2/n" && isBeta90 && isGamma90) SgNameHM = "P 2/n 1 1";
        else if (temp == "P2/c" && isBeta90 && isGamma90) SgNameHM = "P 2/c 1 1";
        else if (temp == "P2sub1/c" && isAlpha90 && isGamma90) SgNameHM = "P 1 2sub1/c 1";
        else if (temp == "P2sub1/n" && isAlpha90 && isGamma90) SgNameHM = "P 1 2sub1/n 1";
        else if (temp == "P2sub1/a" && isAlpha90 && isGamma90) SgNameHM = "P 1 2sub1/a 1";
        else if (temp == "P2sub1/a" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2sub1/a";
        else if (temp == "P2sub1/n" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2sub1/n";
        else if (temp == "P2sub1/b" && isAlpha90 && isBeta90) SgNameHM = "P 1 1 2sub1/b";
        else if (temp == "P2sub1/b" && isBeta90 && isGamma90) SgNameHM = "P 2sub1/b 1 1";
        else if (temp == "P2sub1/n" && isBeta90 && isGamma90) SgNameHM = "P 2sub1/n 1 1";
        else if (temp == "P2sub1/c" && isBeta90 && isGamma90) SgNameHM = "P 2sub1/c 1 1";
        else if (temp == "C2/c" && isAlpha90 && isGamma90) SgNameHM = "C 1 2/c 1";
        else if (temp == "A2/n" && isAlpha90 && isGamma90) SgNameHM = "A 1 2/n 1";
        else if (temp == "I2/a" && isAlpha90 && isGamma90) SgNameHM = "I 1 2/a 1";
        else if (temp == "A2/a" && isAlpha90 && isGamma90) SgNameHM = "A 1 2/a 1";
        else if (temp == "C2/n" && isAlpha90 && isGamma90) SgNameHM = "C 1 2/n 1";
        else if (temp == "I2/c" && isAlpha90 && isGamma90) SgNameHM = "I 1 2/c 1";
        else if (temp == "A2/a" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 2/a";
        else if (temp == "B2/n" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 2/n";
        else if (temp == "I2/b" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 2/b";
        else if (temp == "B2/b" && isAlpha90 && isBeta90) SgNameHM = "B 1 1 2/b";
        else if (temp == "A2/n" && isAlpha90 && isBeta90) SgNameHM = "A 1 1 2/n";
        else if (temp == "I2/a" && isAlpha90 && isBeta90) SgNameHM = "I 1 1 2/a";
        else if (temp == "B2/b" && isBeta90 && isGamma90) SgNameHM = "B 2/b 1 1";
        else if (temp == "C2/n" && isBeta90 && isGamma90) SgNameHM = "C 2/n 1 1";
        else if (temp == "I2/c" && isBeta90 && isGamma90) SgNameHM = "I 2/c 1 1";
        else if (temp == "C2/c" && isBeta90 && isGamma90) SgNameHM = "C 2/c 1 1";
        else if (temp == "B2/n" && isBeta90 && isGamma90) SgNameHM = "B 2/n 1 1";
        else if (temp == "I2/b" && isBeta90 && isGamma90) SgNameHM = "I 2/b 1 1";
        #endregion

        // 261105Cl 追加: 完全記号 (例 'P 21/b 21/n 21/m', 'F 41/d -3 2/m :2', 'R -3 2/m :R') と完全に一致する設定を先に探す。
        //   下の部分一致は短縮記号の表 (SpaceGroupListWithoutSpace) だけを見るため、直方晶・正方晶・立方晶の非標準設定や原点選択 2 を
        //   完全記号で書いた CIF は一致せず、番号による救済で標準設定 (原点選択 1) になっていた。
        //   同じ完全記号の設定が複数あるときは、菱面体軸/六方晶軸 (セルの形) と原点選択で絞る。それでも残る場合 (Cmme とその ba-c 設定の
        //   ように H-M 記号だけでは区別できない組) は最初の設定を採る。一致しなければ従来どおり下の部分一致に進む。
        var fullName = SgNameHM.Replace(" ", "");
        var fullHits = new List<int>();
        for (int i = 1; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
            //if (SymmetryStatic.Symmetries[i].SpaceGroupHMfullStr.Replace(" ", "") == fullName) // 261111Cl 変更前
            if (SgNameTables.HMfullCompact[i] == fullName) // 261111Cl 変更: 空白を除いた表を 1 回だけ作って比べる
                fullHits.Add(i);
        if (fullHits.Count > 0)
        {
            static string hmOf(int i) => SymmetryStatic.Symmetries[i].SpaceGroupHMStr;
            IEnumerable<int> narrowed = fullHits;
            if (narrowed.Any(i => hmOf(i).Contains("Rho", Ord)))
                narrowed = narrowed.Where(i => hmOf(i).Contains(isRhomboShape ? "Rho" : "Hex", Ord));
            if (narrowed.Any(i => hmOf(i).Contains("(1)", Ord) || hmOf(i).Contains("(2)", Ord)))
                narrowed = narrowed.Where(i => hmOf(i).Contains(IsOrigineChoice2 ? "(2)" : "(1)", Ord));
            symmetrySeriesNumber = narrowed.DefaultIfEmpty(fullHits[0]).First();
        }

        //文字列を含んでいて、かつ、文字数が少ない空間群を選択する (C1とC121などを見分けるため)

        int length = int.MaxValue;
        var sg = SymmetryStatic.SpaceGroupListWithoutSpace;
        Replace(ref SgNameHM, " ", "");
        for (int i = 0; fullHits.Count == 0 && i < SymmetryStatic.TotalSpaceGroupNumber; i++) // 261105Cl: 完全記号で決まったときは部分一致を行わない
        {
            if (sg[i].Length < length)
            {
                var sg_list = new List<string>([sg[i]]);

                if (sg[i].Contains('e'))
                {
                    sg_list.Add(sg[i].Replace('e', 'a'));
                    sg_list.Add(sg[i].Replace('e', 'b'));
                    sg_list.Add(sg[i].Replace('e', 'c'));
                }

                if (sg_list.Any(s => s.IndexOf(SgNameHM, 0) != -1))
                {
                    symmetrySeriesNumber = i;
                    length = sg[i].Length;
                }
            }
        }

        //Rhombohedoralのときの処置
        //if (isRhomboShape && SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupHMStr.Contains("Hex", StringComparison.Ordinal))
        if (isRhomboShape && symmetrySeriesNumber >= 0 && SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupHMStr.Contains("Hex", StringComparison.Ordinal)) // 260718Cl: HM名不一致 (-1) のとき Symmetries[-1] で例外になり、番号による救済 (下の SpaceGroupNumber ループ) が死んでいたため -1 ガードを追加 (3箇所)
            symmetrySeriesNumber++;

        //originChoiceが2のときの対処
        //if (IsOrigineChoice2 && SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupHMStr.Contains("(1)"))
        if (IsOrigineChoice2 && symmetrySeriesNumber >= 0 && SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupHMStr.Contains("(1)"))
            symmetrySeriesNumber++;

        if (SpaceGroupNumber >= 1 && SpaceGroupNumber <= 230)
            //if (symmetrySeriesNumber >= 1 || SpaceGroupNumber != SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupNumber)
            //if (symmetrySeriesNumber == -1 || symmetrySeriesNumber >= 1 || SpaceGroupNumber != SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupNumber) // 261105Cl 変更前
            // 261105Cl 修正: 条件の `symmetrySeriesNumber >= 1 ||` により、H-M 記号で設定が見つかっても常に「その番号の最初の設定」で
            //   上書きしていた (Hall 記号の無い CIF で P 1 21/n 1 → P 1 21/c 1、P b n m → Pnma など、530 設定中 299 設定)。
            //   CIF の対称操作による後段の確認は原点の移動しか探さないため、誤った設定のまま原子が展開されていた。
            //   H-M 記号で見つからない (-1, 0) か、見つかった設定の番号が CIF の番号と食い違うときだけ、番号で救済する。
            if (symmetrySeriesNumber <= 0 || SpaceGroupNumber != SymmetryStatic.Symmetries[symmetrySeriesNumber].SpaceGroupNumber)
                for (int i = 0; i < SymmetryStatic.TotalSpaceGroupNumber; i++)
                    if (SymmetryStatic.Symmetries[i].SpaceGroupNumber == SpaceGroupNumber)
                    {
                        symmetrySeriesNumber = i;
                        break;
                    }

        return symmetrySeriesNumber;
    }
    #endregion

    #region CIFファイルへの変換

    /// <summary>261105Cl 追加: CIF の数値の文字列 ("0.071(1)"、"-.0030(9)"、"1.2E-3(3)"、"1.2(3)E-3" など。括弧は仮数の最後の桁の標準不確かさ) に係数を掛けた、
    /// 同じ形式の文字列を返す (不確かさも同じ係数)。Atoms2 のコンストラクタに CIF の生の値として渡す。
    /// Crystal2.Decompose は内部形式 (|誤差|) 用で CIF の括弧を読めないので使わない。指数を使わない InvariantCulture の書式で書く。
    /// 読めない文字列は換算できないので空 (= 未設定) を返す (未換算のまま別の型として採用しない)。
    /// 値は、不確かさの有効数字 3〜4 桁目の位まで出す (不確かさの桁で丸めて値の精度を落とさないため)。
    /// offset (261105Cl 追加) を足すと、原点の移動にも使える。係数 1 で指数が無いときは、元の小数の桁と不確かさの表記をそのまま使う。</summary>
    //private static string scaleValueText(string s, double factor) // 261105Cl 変更前
    private static string scaleValueText(string s, double factor, double offset = 0)
    {
        if (string.IsNullOrWhiteSpace(s))
            return s;
        // 不確かさは指数の前 ("7.896(13)E-1") と後ろ (CIF 1.1 の文法どおりの "7.896E-1(13)") のどちらでも読む。どちらも仮数の最後の桁に対する値
        //var m = Regex.Match(s.Trim(), @"^([+-]?(?:\d+\.?\d*|\.\d+))(?:\((\d+)\))?(?:[eE]([+-]?\d+))?(?:\((\d+)\))?$"); // 261111Cl 変更前
        var m = CifNumberWithUncertaintyRegex().Match(s.Trim()); // 261111Cl 変更: ソース生成の Regex
        if (!m.Success || (m.Groups[2].Success && m.Groups[4].Success))
            return "";
        var ci = System.Globalization.CultureInfo.InvariantCulture;
        var mantissa = m.Groups[1].Value;
        var v = double.Parse(mantissa, System.Globalization.NumberStyles.Float, ci);
        var decimals = mantissa.Contains('.') ? mantissa.Length - mantissa.IndexOf('.') - 1 : 0;
        var su = m.Groups[2].Success ? m.Groups[2] : m.Groups[4];
        var e = su.Success ? long.Parse(su.Value, ci) * Math.Pow(10, -decimals) : double.NaN;
        if (m.Groups[3].Success)
        {
            var p = Math.Pow(10, int.Parse(m.Groups[3].Value, ci));
            v *= p;
            e *= p;
        }
        //v *= factor; // 261105Cl 変更前
        v = v * factor + offset; // 261105Cl 変更: 原点の移動 (offset) も
        e *= Math.Abs(factor);
        if (factor == 1 && !m.Groups[3].Success) // 261105Cl 追加: 平行移動だけなら元の桁で書く (0.336 + 0.25 を 0.5860000000000001 にしない)
        {
            //var outDecimals = Math.Max(decimals, offset == 0 ? 0 : 3); // 原点の移動は 1/8 刻みなので小数 3 桁あれば表せる ("0" + 0.25 を "0" にしない) // 261226Cl 変更前
            var outDecimals = Math.Max(decimals, offset == 0 ? 0 : offset * 8 % 1 == 0 ? 3 : 6); // 261226Cl 変更: 1/3 の移動は小数で表しきれないので 6 桁まで書く (8 桁以上にすると、丸めた座標を特殊位置へ戻す処理が効かない)
            var suText = su.Success ? "(" + long.Parse(su.Value, ci) * (long)Math.Pow(10, outDecimals - decimals) + ")" : "";
            return v.ToString("F" + outDecimals, ci) + suText;
        }
        if (double.IsNaN(e) || e <= 0)
            return v.ToString("0.####################", ci);
        var digits = Math.Clamp((int)Math.Ceiling(-Math.Log10(e)) + 3, 0, 20); // 不確かさの有効数字 3〜4 桁まで出す (値を不確かさの桁で丸めて精度を落とさないため)
        var errDigits = (long)Math.Round(e * Math.Pow(10, digits));
        return v.ToString("F" + digits, ci) + "(" + errDigits + ")";
    }

    public static string ConvertToCIF(Crystal crystal)
    {
        var sb = new StringBuilder();
        //sb.AppendLine("# This file is exported from \"" + Process.GetCurrentProcess().ProcessName + "\""); // 261111Cl 変更前: Process を Dispose していなかった
        sb.AppendLine("# This file is exported from \"" + Path.GetFileNameWithoutExtension(Environment.ProcessPath) + "\""); // 261111Cl 変更: 実行ファイル名 (拡張子なし) = 旧の ProcessName と同じ
        sb.AppendLine("# https://github.com/seto77/");

        sb.AppendLine("data_global");
        sb.AppendLine("_chemical_name '" + crystal.Name + "'");

        if (crystal.PublAuthorName != string.Empty)
        {
            sb.AppendLine("loop_");
            sb.AppendLine("_publ_author_name");
            foreach (string str in crystal.PublAuthorName.Split(',', true))
                sb.AppendLine("'" + str.Trim() + "'");
        }

        if(crystal.Journal != string.Empty)
            //sb.AppendLine("_journal_name '" + crystal.Journal + "'"); // 261231Cl 変更前
            sb.AppendLine("_journal_name_full '" + crystal.Journal + "'"); // 261231Cl 変更: CIF の辞書にある名前 (ConvertFromCIF が読むのもこちら)

        #region 論文タイトル
        if (crystal.PublSectionTitle != "")
        {
            sb.AppendLine("_publ_section_title");
            sb.AppendLine(";");
            string title = "";
            foreach (string t in crystal.PublSectionTitle.Split(' ', true))
            {
                if ((title + " " + t).Length > 80)
                {
                    sb.AppendLine(title);
                    title = "";
                }
                title += " " + t;
            }
            if (title != "")
                sb.AppendLine(title);
            sb.AppendLine(";");
        }
        #endregion

        #region 格子定数、対称性
        //sb.AppendLine("_chemical_formula_sum '" + crystal.ChemicalFormulaSum + "'"); // 261231Cl 変更前
        // 261231Cl 変更: CIF に書けない形 ("Fe2 O3  *32/3" と、小数点がカンマの環境の "Fe0,5") は、単位胞の中の数で書く
        var formula = crystal.ChemicalFormulaSum;
        if (formula != null && formula.AsSpan().ContainsAny('*', ','))
            formula = string.Join(" ", crystal.ElementName!.Zip(crystal.ElementNum!, (e, n) => n == 1 ? e : string.Create(Inv, $"{e}{n:0.######}")));
        sb.AppendLine("_chemical_formula_sum '" + formula + "'");
        //sb.AppendLine("_cell_length_a " + (crystal.A * 10).ToString("f6")); // 261105Cl 変更前 (8 行)
        //sb.AppendLine("_cell_length_b " + (crystal.B * 10).ToString("f6"));
        //sb.AppendLine("_cell_length_c " + (crystal.C * 10).ToString("f6"));
        //sb.AppendLine("_cell_angle_alpha " + (crystal.Alpha / Math.PI * 180).ToString("f6"));
        //sb.AppendLine("_cell_angle_beta " + (crystal.Beta / Math.PI * 180).ToString("f6"));
        //sb.AppendLine("_cell_angle_gamma " + (crystal.Gamma / Math.PI * 180).ToString("f6"));
        //sb.AppendLine("_cell_volume " + (crystal.Volume * 1000).ToString("f6"));
        //sb.AppendLine("_exptl_crystal_density_diffrn " + crystal.Density.ToString("f6"));
        // 261105Cl 変更: 数値は InvariantCulture で書く (小数点がカンマの環境では、正当な CIF の数値にならなかった)。原子の 2 つのループも同じ
        var ci = System.Globalization.CultureInfo.InvariantCulture;
        sb.AppendLine(ci, $"_cell_length_a {crystal.A * 10:f6}");
        sb.AppendLine(ci, $"_cell_length_b {crystal.B * 10:f6}");
        sb.AppendLine(ci, $"_cell_length_c {crystal.C * 10:f6}");
        sb.AppendLine(ci, $"_cell_angle_alpha {crystal.Alpha / Math.PI * 180:f6}");
        sb.AppendLine(ci, $"_cell_angle_beta {crystal.Beta / Math.PI * 180:f6}");
        sb.AppendLine(ci, $"_cell_angle_gamma {crystal.Gamma / Math.PI * 180:f6}");
        sb.AppendLine(ci, $"_cell_volume {crystal.Volume * 1000:f6}");
        sb.AppendLine(ci, $"_exptl_crystal_density_diffrn {crystal.Density:f6}");

        var sym = crystal.Symmetry;
        sb.AppendLine("_space_group_IT_number " + sym.SpaceGroupNumber);
        sb.AppendLine("_symmetry_Int_Tables_number " + sym.SpaceGroupNumber);
        sb.AppendLine("_symmetry_cell_setting '" + sym.CrystalSystemStr + "'");
        // 261231Cl 変更前 (3 行): "P2sub1/c=P12sub1/c1" や "Fd-3m(2)" のまま書いていて、ほかのソフトで読めなかった
        //var hm = sym.SpaceGroupHMStr;
        //hm = hm.Replace("Hex", "");
        //hm = hm.Replace("Rho", "");
        // 261231Cl 変更 (作者の決定): 標準の形 ("P 1 21/c 1"、"F d -3 m:2"、"R -3 m:H") で書く。"=" があれば、2 番目が軸の向きまで書いた記号
        var hm = sym.SpaceGroupHMStr.Split('=') is { Length: > 1 } names ? names[1] : sym.SpaceGroupHMStr;
        var setting = "";
        foreach (var (tail, code) in new[] { ("(1)", ":1"), ("(2)", ":2"), ("Hex", ":H"), ("Rho", ":R") })
            if (hm.EndsWith(tail, Ord))
                (hm, setting) = (hm[..^tail.Length], code);
        if (sym.SpaceGroupNumber > 0) // 空間群が決まっていない ("Unknown") ときは分けない
            hm = string.Join(" ", HMSymbolElementRegex().Matches(hm).Select(m => m.Value.Replace("sub", ""))) + setting;
        sb.AppendLine("_symmetry_space_group_name_H-M '" + hm + "'");
        //sb.AppendLine("_symmetry_space_group_name_Hall '" + sym.SpaceGroupHallStr + "'"); // 261105Cl 変更前
        // 261105Cl 修正: 空白なしの Hall 記号は標準外で、P312 が 'P32' (= P3_2) と読まれるなど他のソフトで誤解釈される。標準表記を書き出す。
        sb.AppendLine("_symmetry_space_group_name_Hall '" + sym.SpaceGroupHallStandardStr + "'");
        #endregion

        #region 原子の等価位置
        sb.AppendLine("loop_");
        sb.AppendLine("_symmetry_equiv_pos_as_xyz");
        // 261230Cl 変更前 (7 行)
        //bool[][] flag = [];
        //if (sym.LatticeTypeStr == "P") flag = [[false, false, false]];
        //else if (sym.LatticeTypeStr == "A") flag = [[false, false, false], [false, true, true]];
        //else if (sym.LatticeTypeStr == "B") flag = [[false, false, false], [true, false, true]];
        //else if (sym.LatticeTypeStr == "C") flag = [[false, false, false], [true, true, false]];
        //else if (sym.LatticeTypeStr == "I") flag = [[false, false, false], [true, true, true]];
        //else if (sym.LatticeTypeStr == "F") flag = [[false, false, false], [false, true, true], [true, false, true], [true, true, false]];
        bool[][] flag = sym.LatticeTypeStr switch // 261230Cl 変更
        {
            //"P" => [[false, false, false]], // 261231Cl 変更前
            "P" or "R" => [[false, false, false]], // 261231Cl 変更: 菱面体軸の設定 (R3Rho など) で対称操作が 1 つも書かれなかった。六方晶軸の R 格子は下の else で書く
            "A" => [[false, false, false], [false, true, true]],
            "B" => [[false, false, false], [true, false, true]],
            "C" => [[false, false, false], [true, true, false]],
            "I" => [[false, false, false], [true, true, true]],
            "F" => [[false, false, false], [false, true, true], [true, false, true], [true, true, false]],
            _ => []
        };

        foreach (string wp in SymmetryStatic.WyckoffPositions[crystal.SymmetrySeriesNumber][0].PositionStr)
        {
            if (sym.SpaceGroupHMsubStr != "H")
            {
                for (int i = 0; i < flag.Length; i++)
                {
                    string[] xyz = wp.Split(',', true);
                    for (int j = 0; j < flag[i].Length; j++)
                    {
                        if (flag[i][j])
                        {
                            if (xyz[j].EndsWith("+1/2", Ord)) xyz[j] = xyz[j].Replace("+1/2", "");
                            else if (xyz[j].EndsWith("+1/4", Ord)) xyz[j] = xyz[j].Replace("+1/4", "+3/4");
                            else if (xyz[j].EndsWith("+3/4", Ord)) xyz[j] = xyz[j].Replace("+3/4", "+1/4");
                            else xyz[j] += "+1/2";
                        }
                    }
                    sb.AppendLine($"  '{xyz[0]},{xyz[1]},{xyz[2]}'");
                }
            }
            else//R格子のHexセッティングのとき
            {
                sb.AppendLine("  '" + wp + "'");//(0,0,0)
                                                //(1/3,2/3,2/3)
                string[] xyz = wp.Split(',', true);
                xyz[0] += "+1/3";
                xyz[1] += "+2/3";
                if (xyz[2].EndsWith("+1/2", Ord)) xyz[2] = xyz[2].Replace("+1/2", "+1/6");
                else xyz[2] += "+2/3";
                sb.AppendLine($"  '{xyz[0]},{xyz[1]},{xyz[2]}'");
                //(2/3,1/3,1/3)
                xyz = wp.Split(',', true);
                xyz[0] += "+2/3";
                xyz[1] += "+1/3";
                if (xyz[2].EndsWith("+1/2", Ord)) xyz[2] = xyz[2].Replace("+1/2", "+5/6");
                else xyz[2] += "+1/3";
                sb.AppendLine($"  '{xyz[0]},{xyz[1]},{xyz[2]}'");
            }
        }
        #endregion

        #region 各原子の情報
        sb.AppendLine("loop_");
        sb.AppendLine("_atom_site_label");
        sb.AppendLine("_atom_site_type_symbol");
        sb.AppendLine("_atom_site_fract_x");
        sb.AppendLine("_atom_site_fract_y");
        sb.AppendLine("_atom_site_fract_z");
        sb.AppendLine("_atom_site_occupancy");
        sb.AppendLine("_atom_site_U_iso_or_equiv");

        // 261227Cl 追加: 空白を含む名前や、CIF で別の意味になる字 (# は注釈、_ は項目など) で始まる名前は、囲んで書く。囲まないと、読み直したときに原子が消える
        static string quote(string? s) => s is { Length: > 0 } && !s.Any(char.IsWhiteSpace) && !"#_;'\"$[]".Contains(s[0]) ? s : s?.Contains('"') == true ? $"'{s}'" : $"\"{s}\"";

        foreach (var a in crystal.Atoms)
        {
            //var u = double.IsNaN(a.Dsf.Uiso) ? 0 : a.Dsf.Uiso * 100; // 261105Cl 変更前
            // 261105Cl 変更: 異方性の原子は、テンソルから求めた等価な等方 U (U_eq = B_eq/8π²、Hamilton / Fischer & Tillmanns) を書く。
            // 以前は保存されている Iso をそのまま書いたため、異方性だけ入力した原子 (Iso=0) では 0 になっていた
            var uRaw = a.Dsf.UseIso ? a.Dsf.Uiso : a.Dsf.BisoEffective / (8 * Math.PI * Math.PI);
            var u = double.IsNaN(uRaw) ? 0 : uRaw * 100;
            //sb.AppendLine($" {a.Label} {AtomStatic.AtomicName(a.AtomicNumber)} {a.X:f6} {a.Y:f6} {a.Z:f6} {a.Occ:f6} {u:f6}"); // 261105Cl 変更前
            sb.AppendLine(ci, $" {quote(a.Label)} {AtomStatic.AtomicName(a.AtomicNumber)} {a.X:f6} {a.Y:f6} {a.Z:f6} {a.Occ:f6} {u:f6}"); // 261105Cl 変更: InvariantCulture
        }


        if (crystal.Atoms.Any(a => !a.Dsf.UseIso))
        {
            sb.AppendLine("loop_");
            sb.AppendLine("_atom_site_aniso_label");
            sb.AppendLine("_atom_site_aniso_U_11");
            sb.AppendLine("_atom_site_aniso_U_22");
            sb.AppendLine("_atom_site_aniso_U_33");
            sb.AppendLine("_atom_site_aniso_U_23");
            sb.AppendLine("_atom_site_aniso_U_13");
            sb.AppendLine("_atom_site_aniso_U_12");
            foreach (var a in crystal.Atoms.Where(e => !e.Dsf.UseIso))
            {
                var u11 = double.IsNaN(a.Dsf.U11) ? 0 : a.Dsf.U11 * 100;
                var u22 = double.IsNaN(a.Dsf.U22) ? 0 : a.Dsf.U22 * 100;
                var u33 = double.IsNaN(a.Dsf.U33) ? 0 : a.Dsf.U33 * 100;
                var u23 = double.IsNaN(a.Dsf.U23) ? 0 : a.Dsf.U23 * 100;
                var u31 = double.IsNaN(a.Dsf.U31) ? 0 : a.Dsf.U31 * 100;
                var u12 = double.IsNaN(a.Dsf.U12) ? 0 : a.Dsf.U12 * 100;
                //sb.AppendLine($" {a.Label} {u11:f6} {u22:f6} {u33:f6} {u23:f6} {u31:f6} {u12:f6}"); // 261105Cl 変更前
                sb.AppendLine(ci, $" {quote(a.Label)} {u11:f6} {u22:f6} {u33:f6} {u23:f6} {u31:f6} {u12:f6}"); // 261105Cl 変更: InvariantCulture
            }
        }
        #endregion

        return sb.ToString();
    }
    #endregion

    #region OpenGLのためのBond設定
    public static void SetOpenGL_property(Crystal c)
    {
        foreach (Atoms a in c.Atoms)
            a.ResetVesta();
        //c.Bonds = Bonds.GetVestaBonds(c.Atoms.Select(a => a.ElementName!).Distinct()); // 261217Cl 変更前
        c.Bonds = Bonds.GetVestaBonds(c.Atoms.Select(a => a.AtomicNumber)); // 261217Cl 変更 (N2-41): 原子番号から "26: Fe" の形を作る口へ (ElementName は null のことがある)
    }
    #endregion
}
