// 261217Cl 変更: null 許容の注釈
using System;
using System.Buffers;// 261111Cl 追加
using System.Buffers.Binary;// 261111Cl 追加
using System.Collections.Generic;
using System.Data;
using System.Drawing;
using System.Drawing.Imaging;
using System.IO;
using System.Linq;
using System.Numerics;// 261111Cl 追加
using System.Runtime.CompilerServices;// 261111Cl 追加
using System.Runtime.InteropServices;// 261111Cl 追加
using System.Text;
using System.Text.RegularExpressions;
using System.Windows.Forms;
using System.Xml.Serialization;
// using ZLinq; // 261111Cl 削除: ZLinq を外したため

namespace Crystallography;
//260317Cl 変更: GeneratedRegex使用のためpartial化
public static partial class ImageIO
{
    public static string[] ListOfExtension =
    [
            "img",
            "stl",
            "ccd",
            "ipf",
            "ipa",
            "0???",
            "gel",
            "osc",
            "mar*",
            "mccd",
            "his",
            //"h5", // 261124Cl 削除 (所見 10): HDF5 の読込本体はコメントアウトされていて常に false。読めない形式をファイルの選択肢・ドロップの対象に出さない (NeXus .nxs は読める)
            "dm?",
            "raw",
            "bmp",
            "jpg",
            "tif",
            "tiff",
            "png",
            "smv",
            "mrc",
            "nxs",
        ];

    public static string FilterString
    {
        get
        {
            var filterString = "FujiBAS2000/2500; R-AXIS4/5; ITEX; Bruker CCD; IP Display; IPAimage; Fuji FDL; Rayonix; Marresearch; Perkin Elmer; ADSC; RadIcon; general image |";

            // 261230Cl 変更前
            //for (int i = 0; i < ListOfExtension.Length; i++)
            //    if (i < ListOfExtension.Length - 1)
            //        filterString += "*." + ListOfExtension[i] + ";";
            //    else
            //        filterString += "*." + ListOfExtension[i];
            filterString += string.Join(";", ListOfExtension.Select(e => "*." + e)); // 261230Cl 変更
            
            return filterString;
        }
    }

    private static readonly char[] separator = ['='];

    /// <summary>拡張子を渡して、その拡張子が読み込み可能かどうかを返す。</summary>
    public static bool IsReadable(string _ext)
    {
        var ext = _ext.StartsWith('.') ? _ext[1..] : _ext;
        return ListOfExtension.Contains(ext.ToLower()) || ext.StartsWith('0') || ext.StartsWith("mar") || ext.StartsWith("dm");
    }

    #region BinaryReaderから読み込んで整数や実数に変換
    //260712Cl ビッグエンディアン読み取りを BinaryPrimitives.ReverseEndianness で定石化 (byte[4] 割り当てと4回の ReadByte を除去。結果はビット一致)
    public static int convertToInt(BinaryReader br)
        => System.Buffers.Binary.BinaryPrimitives.ReverseEndianness(br.ReadInt32());

    public static float convertToSingle(BinaryReader br)
        => BitConverter.Int32BitsToSingle(System.Buffers.Binary.BinaryPrimitives.ReverseEndianness(br.ReadInt32()));

    public static void SetBytePosition(string str, ref BinaryReader br, int count)
    {
        br.Close();
        br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));
        br.ReadBytes(count);
    }

    /// <summary>261111Cl 追加: stream の現在位置から dst.Length 個の T を 64K 要素ずつ一括で読み、double へ広げて dst に書く (画素ごとの BinaryReader 呼び出しの代わり)。
    /// bigEndian = true ならバイト順を反転する (浮動小数点は同じ幅の整数として反転)。table を渡すと、値を添字にした table の値を書く。
    /// 途中でファイルが尽きたときは、それまでに読めた完全な要素だけを書いてから EndOfStreamException を投げる (BinaryReader で 1 要素ずつ読んでいたときと同じ)。
    /// 261126Cl 変更: zeroFillAtEnd (足りないバイトを 0 として扱う) は廃止。唯一の利用者だった TIFF は途中切れを失敗にする。
    /// .NET の BinaryReader は先読みしないので、BinaryReader で読んでいる途中の BaseStream に対して呼んでよい。</summary>
    //internal static void ReadPixels<T>(Stream stream, Span<double> dst, bool bigEndian = false, ReadOnlySpan<double> table = default, bool zeroFillAtEnd = false) // 261126Cl 変更前
    internal static void ReadPixels<T>(Stream stream, Span<double> dst, bool bigEndian = false, ReadOnlySpan<double> table = default) // 261126Cl 変更
        where T : unmanaged, INumberBase<T>
    {
        const int chunk = 1 << 16;
        if (dst.IsEmpty) return;
        var buf = ArrayPool<T>.Shared.Rent(Math.Min(chunk, dst.Length));
        try
        {
            for (int i = 0; i < dst.Length; i += chunk)
            {
                var s = buf.AsSpan(0, Math.Min(chunk, dst.Length - i));
                var bytes = MemoryMarshal.AsBytes(s);
                int got = stream.ReadAtLeast(bytes, bytes.Length, throwOnEndOfStream: false);
                int n = s.Length;
                if (got < bytes.Length)
                {
                    //if (zeroFillAtEnd) // 261126Cl 変更前 (3 行)
                    //    bytes[got..].Clear();
                    //else
                        n = got / Unsafe.SizeOf<T>();
                }
                var v = s[..n];
                if (bigEndian)
                    switch (Unsafe.SizeOf<T>())
                    {
                        case 2: { var u = MemoryMarshal.Cast<T, ushort>(v); BinaryPrimitives.ReverseEndianness(u, u); break; }
                        case 4: { var u = MemoryMarshal.Cast<T, uint>(v); BinaryPrimitives.ReverseEndianness(u, u); break; }
                        case 8: { var u = MemoryMarshal.Cast<T, ulong>(v); BinaryPrimitives.ReverseEndianness(u, u); break; }
                    }
                var d = dst.Slice(i, n);
                if (table.IsEmpty)
                    for (int k = 0; k < d.Length; k++)
                        d[k] = double.CreateTruncating(v[k]);
                else
                    for (int k = 0; k < d.Length; k++)
                        d[k] = table[int.CreateTruncating(v[k])];
                if (n < s.Length)
                    stream.ReadExactly(bytes[got..]);//ファイル末尾: 従来の BinaryReader と同じ EndOfStreamException を投げる
            }
        }
        finally { ArrayPool<T>.Shared.Return(buf); }
    }
    #endregion

    #region 画像形式を判定する関数群
    public static bool IsRAxisImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(6));
        br.Close();
        return temp == "R-AXIS" || temp == "ipdsc\0";
    }

    public static bool IsRintRapid2UnrollImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(46));
        br.Close();
        return temp == "{\nHEADER_BYTES=17408;\nBYTE_ORDER=little_endian";
    }
    public static bool IsITEXImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(2));
        br.Close();
        return temp == "IM";
    }

    public static bool IsADSCImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(16));
        br.Close();
        return temp == "{\nHEADER_BYTES= ";
    }

    public static bool IsADXVImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(46));
        br.Close();
        return temp == "{\nHEADER_BYTES=  512;\nCOMMENT=Written by adxv;";
    }

    public static bool IsTiffImage(string fileName)
    {
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        var temp = new byte[2];
        br.Read(temp, 0, 2);
        br.Close();
        return (temp[0] == 0x49 && temp[1] == 0x49) || (temp[0] == 0x4D && temp[1] == 0x4D);
    }

    /// <summary>
    /// Rigaku 2D-PXD d*TREK extended IMG
    /// </summary>
    public static bool IsRigakuPXD(string fileName)
    {
        using var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        br.BaseStream.Position = 0;
        var temp = new string(br.ReadChars(16));
        br.Close();
        if (temp != "{\nHEADER_BYTES= ")
            return false;

        using var sr = new StreamReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        for (int i = 0; i < 5; i++)//5行以内に"Rigaku 2D-PXD Image Header Format"が含まれているはずなので、5行読む
        {
            //if (sr.ReadLine().Contains("Rigaku 2D-PXD Image Header Format"))// (260715Ch) 旧: 5行未満の短いファイルで null を逆参照した
            if (sr.ReadLine()?.Contains("Rigaku 2D-PXD Image Header Format", StringComparison.Ordinal) == true)// (260715Ch)
                return true;
        }
        return false;
    }



    public static bool Check_PF_RAW(string fileName)
    {
        //references\ImageExsample\BL18c 柴咲さん　のヘッダ情報を参考
        //最初の4バイトと、次の4バイトは、文字列であり、数値に変換可能で、"0236"と"0052"
        var br = new BinaryReader(new FileStream(fileName, FileMode.Open, FileAccess.Read));
        var str1 = new string(br.ReadChars(4));
        var str2 = new string(br.ReadChars(4));
        br.Close();
        return str1 == "0236" && str2 == "0052";

    }
    #endregion

    /// <summary>指定された file を読み込み、読み込んだ内容はRing.***に保存される。失敗したときは false を返す。flagはノーマライズするかどうか。</summary>
    public static bool ReadImage(string str, bool? flag = null)
    {
        str = str.TrimEnd('\n');
        str = str.TrimEnd('\r');
        if (!File.Exists(str))
            return false;

        // 261124Cl 修正 (IPAnalyzer の査読の所見 9、作者決定 11-24): 形式が分からない・読めなかったときは、読む前の状態 (いま表示中の画像と連番データ) に戻す。
        //          旧は形式を判定する前に連番データを消し、読込関数が false を返しても IntensityOriginal を (読みかけの) Ring.Intensity で上書きしていた。
        //          呼び出し側 (IPAnalyzer・ReciPro) はどれも false を失敗として扱う。
        //var saved = (Ring.Comments, Ring.SequentialImageIntensities, Ring.SequentialImageEnergy, Ring.SequentialImageNames, Ring.SequentialImagePulsePower,
        //    Ring.Intensity, Ring.SrcImgSize); // 261217Cl 変更前
        // 261217Cl 変更 (N2-112): DM の付帯情報 (DigitalMicrographProperty) も戻す。DM の読込関数は画素を読む前にこれを書き換える
        var saved = (Ring.Comments, Ring.SequentialImageIntensities, Ring.SequentialImageEnergy, Ring.SequentialImageNames, Ring.SequentialImagePulsePower,
            Ring.Intensity, Ring.SrcImgSize, Ring.DigitalMicrographProperty);

        Ring.Comments = "";
        Ring.SequentialImageIntensities = null;
        Ring.SequentialImageEnergy = null;
        Ring.SequentialImageNames = null;
        Ring.SequentialImagePulsePower = null;
        // 261124Cl 読込関数の多くは、大きさが同じなら Ring.Intensity の配列にそのまま書く。読みかけで失敗しても元の画像が残るよう、必ず新しい配列へ読ませる
        //          (前の中身を使う読込関数は無い。大きさが違えば従来も新しく確保していた)
        Ring.Intensity = [];

        // (261106Ch) 未認識だけを早期終了。読込関数が false を返した場合も従来どおり原画像を保存する。
        //var result = ReadImageData(str, flag); // 261124Cl 変更前
        //if (result is null)
        //    return false;
        bool? result;
        try { result = ReadImageData(str, flag); }
        catch { restore(); throw; } // 261124Cl 例外は従来どおり呼び出し側へ。状態だけ戻す
        if (result != true)
        {
            restore();
            return false;
        }

        Ring.IntensityOriginal = [.. Ring.Intensity];
        Ring.SrcImgSizeOriginal = new Size(Ring.SrcImgSize.Width, Ring.SrcImgSize.Height);
        //return result.Value; // 261124Cl 変更前
        return true;

        //void restore() => (Ring.Comments, Ring.SequentialImageIntensities, Ring.SequentialImageEnergy, Ring.SequentialImageNames, Ring.SequentialImagePulsePower,
        //    Ring.Intensity, Ring.SrcImgSize) = saved; // 261217Cl 変更前
        void restore() => (Ring.Comments, Ring.SequentialImageIntensities, Ring.SequentialImageEnergy, Ring.SequentialImageNames, Ring.SequentialImagePulsePower,
            Ring.Intensity, Ring.SrcImgSize, Ring.DigitalMicrographProperty) = saved; // 261217Cl 変更 (N2-112)
    }

    /// <summary>形式別の読込。null は未認識、true/false は選択した読込関数の結果。(261106Ch) 追加</summary>
    private static bool? ReadImageData(string str, bool? flag)
    {
        // .img と mar の大小文字の扱い、カルチャ依存の小文字化は既存の判定仕様を維持する。
        if (str.EndsWith("img"))
            return ReadImg(str);

        string lower = str.ToLower();
        string ext = Path.GetExtension(str).TrimStart(['.']);
        return lower switch
        {
            _ when lower.EndsWith("stl") || lower.EndsWith("osc") => Raxis4(str),
            _ when ext.StartsWith('0') && IsTiffImage(str) => RayonixSX200(str),
            _ when lower.EndsWith(".ccd") => Brucker(str),
            _ when lower.EndsWith(".gel") => Gel(str),
            _ when lower.EndsWith(".ipf") => Ipf(str),
            _ when ext.StartsWith("mar") => MAR(str),
            _ when lower.EndsWith(".mccd") => Mccd(str),
            _ when lower.EndsWith(".his") => IsITEXImage(str) ? ITEX(str) : HIS(str),
            _ when lower.EndsWith("ipa") && str != "ClipBoard.ipa" => IPA(str),
            _ when lower.EndsWith("bmp") || lower.EndsWith("jpg") || lower.EndsWith("png") => GeneralImage(str),
            _ when lower.EndsWith("tif") || lower.EndsWith("tiff") => Tiff(str, flag),
            _ when lower.EndsWith("h5") => HDF5(str, flag),
            _ when lower.EndsWith("dm3") || lower.EndsWith("dm4") => DM(str),
            _ when lower.EndsWith("raw") => RadIcon(str),
            _ when lower.EndsWith("smv") => SMV(str),
            _ when lower.EndsWith("mrc") => MRC(str),
            _ when lower.EndsWith("nxs") => NXS(str),
            _ => null
        };
    }

    /// <summary>.img の副ファイルとヘッダーを優先順に判定する。null は未認識。(261106Ch) 追加</summary>
    private static bool? ReadImg(string str)
    {
        if (File.Exists(str[..^3] + "inf"))
        {
            // 261230Cl 変更前
            //using var reader = new StreamReader(str[..^3] + "inf");
            //var lines = new List<string>();
            //string? line;
            //while ((line = reader.ReadLine()) != null)
            //    lines.Add(line);
            //if (lines.Count == 0 || !lines[0].Contains("BAS_IMAGE_FILE", StringComparison.Ordinal))
            var lines = File.ReadAllLines(str[..^3] + "inf"); // 261230Cl 変更
            if (lines.Length == 0 || !lines[0].Contains("BAS_IMAGE_FILE", StringComparison.Ordinal))
                return null; // 不正な .inf が存在する場合は .tem / ヘッダーへフォールバックしない。
            //return BAS2000or2500(str, [.. lines]); // 261230Cl 変更前
            return BAS2000or2500(str, lines); // 261230Cl 変更
        }
        if (File.Exists(str[..^3] + "tem"))
            return FujiFDL(str);

        return str switch
        {
            _ when IsRAxisImage(str) => Raxis4(str),
            _ when IsRintRapid2UnrollImage(str) => RintRapid2Unroll(str),
            _ when IsADXVImage(str) => ADXV(str),
            _ when IsRigakuPXD(str) => RigakuPXD(str),
            _ when IsITEXImage(str) => ITEX(str),
            _ when IsADSCImage(str) => ADSC(str),
            _ when IsTiffImage(str) => Tiff(str),
            _ => null
        };
    }

    #region (261106Ch) 変更前: ReadImage の形式判定と読込をまとめた実装
    /*
    public static bool ReadImage(string str, bool? flag = null)
    {
        str = str.TrimEnd('\n');
        str = str.TrimEnd('\r');
        
        if (!File.Exists(str))
            return false;

        Ring.Comments = "";
        Ring.SequentialImageIntensities = null;
        Ring.SequentialImageEnergy = null;
        Ring.SequentialImageNames = null;
        Ring.SequentialImagePulsePower = null;
        //Ring.SequentialImagePulsePowerNormarize = false;

        bool result = true;

        string ext = Path.GetExtension(str).TrimStart(['.']);
        if (str.EndsWith("img"))//R-Axis5 or Fuji BAS or Fuji FDL
        {
            if (File.Exists(str[..^3] + "inf"))
            {//Fujiのとき
                //var reader = new StreamReader($"{str[..^3]}inf");// (260715Ch) 旧: 読み込み後もファイルを解放しない
                using var reader = new StreamReader($"{str[..^3]}inf");// (260715Ch)
                var strList = new List<string>();
                string tempstr;
                while ((tempstr = reader.ReadLine()) != null)
                    strList.Add(tempstr);

                if (strList != null && strList.Count != 0 && strList[0].Contains("BAS_IMAGE_FILE", StringComparison.Ordinal))//BAS2000
                    result = BAS2000or2500(str, [.. strList]);
                else
                {
                    return false;
                }
            }
            else if (File.Exists(str[..^3] + "tem"))
                result = FujiFDL(str);
            else if (IsRAxisImage(str))//R-Axis5
                result = Raxis4(str);
            else if (IsRintRapid2UnrollImage(str))//Rigaku RINT-RAPID II
                result = RintRapid2Unroll(str);
            else if (IsADXVImage(str))
                result = ADXV(str);
            else if (IsRigakuPXD(str))
                result = RigakuPXD(str);
            else if (IsITEXImage(str))
                result = ITEX(str);
            else if (IsADSCImage(str))
                result = ADSC(str);
            else if (IsTiffImage(str))
                result = Tiff(str);

            else
                return false;
        }
        else if (str.ToLower().EndsWith("stl"))//Rigaku R-Axis4
            result = Raxis4(str);
        else if (str.ToLower().EndsWith("osc"))//Rigaku R-Axis4_Osc
            result = Raxis4(str);
        else if (Path.GetExtension(str).TrimStart(['.']).StartsWith('0') && IsTiffImage(str))
            result = RayonixSX200(str);
        else if (str.ToLower().EndsWith(".ccd"))//Bruker CCD
            result = Brucker(str);
        else if (str.ToLower().ToLower().EndsWith(".gel"))//gelイメージ
            result = Gel(str);
        else if (str.ToLower().EndsWith(".ipf"))
            result = Ipf(str);
        else if (ext.StartsWith("mar"))
            result = MAR(str);
        else if (str.ToLower().EndsWith(".mccd"))
            result = Mccd(str);
        else if (str.ToLower().EndsWith(".his"))//hisイメージ
        {
            if (IsITEXImage(str))
                result = ITEX(str);
            else
                result = HIS(str);
        }
        else if (str.ToLower().EndsWith("ipa") && str != "ClipBoard.ipa")
            result = IPA(str);
        else if (str.ToLower().EndsWith("bmp") || str.ToLower().EndsWith("jpg") || str.ToLower().EndsWith("png"))
            result = GeneralImage(str);//General Image
        else if (str.ToLower().ToLower().EndsWith("tif") || str.ToLower().ToLower().EndsWith("tiff"))//Tiffイメージ
            result = Tiff(str, flag);
        else if (str.ToLower().EndsWith("h5"))
            result = HDF5(str, flag);
        else if (str.ToLower().EndsWith("dm3") || str.ToLower().EndsWith("dm4"))//Digital micrograph
            result = DM(str);
        else if (str.ToLower().EndsWith("raw"))
            result = RadIcon(str);
        else if (str.ToLower().EndsWith("smv"))//Dexela
            result = SMV(str);
        else if (str.ToLower().EndsWith("mrc"))
            result = MRC(str);
        else if (str.ToLower().EndsWith("nxs"))
            result = NXS(str);
        else
            return false;

        Ring.IntensityOriginal = [.. Ring.Intensity];
        Ring.SrcImgSizeOriginal = new Size(Ring.SrcImgSize.Width, Ring.SrcImgSize.Height);

        return result;
    }
    */
    #endregion

    #region SMV
    private static bool SMV(string filename)
    {
        try
        {
            int headersize = 0;
            using (var sr = new StreamReader(new FileStream(filename, FileMode.Open, FileAccess.Read)))
            {
                if (sr.ReadLine() != "{")
                    return false;
                var str = sr.ReadLine();
                if (!str!.StartsWith("HEADER_BYTES="))
                    return false;
                headersize = Convert.ToInt32(str.Split(['=', ';'])[1]);
            }

            using BinaryReader br = new(new FileStream(filename, FileMode.Open, FileAccess.Read));
            //var headers = new string(br.ReadChars(headersize)).Split(['{', '}', '\n', ';'], StringSplitOptions.RemoveEmptyEntries);
            //261111Cl 変更: ヘッダはバイト列として読む (UTF-8 として読むと、非 ASCII のバイトで文字数とバイト数がずれる)
            var headers = Encoding.Latin1.GetString(br.ReadBytes(headersize)).Split(['{', '}', '\n', ';'], StringSplitOptions.RemoveEmptyEntries);
            //var little_endian = headers.First(h => h.StartsWith("BYTE_ORDER=")).Split(['='])[1] == "little_endian";// 261111Cl 変更前: 読むだけで使っていなかった
            //261111Cl 変更 (作者承認・挙動が変わる): BYTE_ORDER の値が big_endian (大小無視) のときだけビッグエンディアンで読む。little_endian や認識できない値は従来どおりリトルエンディアン
            //  (BYTE_ORDER 行が無いときは、従来どおり First が例外を出して false)
            //var bigEndian = headers.First(h => h.StartsWith("BYTE_ORDER=")).Split(['='])[1].Trim().Equals("big_endian", StringComparison.OrdinalIgnoreCase);// 261112Cl 変更前
            //261112Cl 変更 (作者承認・挙動が変わる): BYTE_ORDER 行が無いときは例外 (読み込み失敗) にせず、リトルエンディアンとして読む
            var bigEndian = headers.FirstOrDefault(h => h.StartsWith("BYTE_ORDER="))?.Split(['='])[1].Trim().Equals("big_endian", StringComparison.OrdinalIgnoreCase) ?? false;
            var type = headers.First(h => h.StartsWith("TYPE=")).Split(separator)[1];
            var size1 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE1=")).Split(['='])[1]);
            var size2 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE2=")).Split(['='])[1]);
            var size3 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE3=")).Split(['='])[1]);
            var size4 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE4=")).Split(['='])[1]);

            if (type != "UNSIGNED_SHORT" && type != "float")
                return false;

            int imageWidth = size1, imageHeight = size2;
            int numberOfFrame = size3;
            long length = imageWidth * imageHeight;

            Ring.SequentialImageIntensities = [];
            Ring.SequentialImageNames = [];

            //var read = type == "UNSIGNED_SHORT" ? new Func<double>(() => br.ReadUInt16()) : new Func<double>(() => br.ReadSingle());

            for (int j = 0; j < numberOfFrame; j++)
            {
                Ring.SequentialImageIntensities.Add([]);
                br.BaseStream.Position = headersize + j * length * (type == "UNSIGNED_SHORT" ? 2 : 4);
                Ring.SequentialImageIntensities[j] = new double[length];
                //for (int i = 0; i < length; i++)
                //    Ring.SequentialImageIntensities[j][i] = read();
                //261111Cl 変更: 1 画素ずつの Func 呼び出しをやめ、一括で読む
                //if (type == "UNSIGNED_SHORT")
                //    ReadPixels<ushort>(br.BaseStream, Ring.SequentialImageIntensities[j]);
                //else
                //    ReadPixels<float>(br.BaseStream, Ring.SequentialImageIntensities[j]);
                if (type == "UNSIGNED_SHORT")// 261111Cl 変更: BYTE_ORDER に従う
                    ReadPixels<ushort>(br.BaseStream, Ring.SequentialImageIntensities[j], bigEndian: bigEndian);
                else
                    ReadPixels<float>(br.BaseStream, Ring.SequentialImageIntensities[j], bigEndian: bigEndian);
                Ring.SequentialImageNames.Add(j.ToString("000"));
            }

            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];
            for (int i = 0; i < length; i++)
                Ring.Intensity[i] = Ring.SequentialImageIntensities[0][i];

            Ring.BitsPerPixels = type == "UNSIGNED_SHORT" ? 2 : 4;

            Ring.SrcImgSize = new Size(imageWidth, imageHeight);
            Ring.ImageType = Ring.ImageTypeEnum.SMV;
            Ring.Comments = "Num. of Frame: " + numberOfFrame.ToString(); ;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion



    #region PXD
    private static bool RigakuPXD(string filename)
    {
        try
        {
            int headersize = 0;
            using (var sr = new StreamReader(new FileStream(filename, FileMode.Open, FileAccess.Read)))
            {
                if (sr.ReadLine() != "{")
                    return false;
                var str = sr.ReadLine();
                if (!str!.StartsWith("HEADER_BYTES="))
                    return false;
                headersize = Convert.ToInt32(str.Split(['=', ';'])[1]);
            }

            using BinaryReader br = new(new FileStream(filename, FileMode.Open, FileAccess.Read));
            //var headers = new string(br.ReadChars(headersize)).Split(['{', '}', '\n', ';'], StringSplitOptions.RemoveEmptyEntries);
            //261111Cl 変更: ヘッダはバイト列として読む (UTF-8 として読むと、非 ASCII のバイトで文字数とバイト数がずれる)
            var headers = Encoding.Latin1.GetString(br.ReadBytes(headersize)).Split(['{', '}', '\n', ';'], StringSplitOptions.RemoveEmptyEntries);



            //var little_endian = headers.First(h => h.StartsWith("BYTE_ORDER=")).Contains("little_endian");// 261111Cl 変更前: 読むだけで使っていなかった
            //261111Cl 変更 (作者承認・挙動が変わる): BYTE_ORDER の値 (実ファイルは "BYTE_ORDER= little_endian" と = の後に空白がある) が big_endian (大小無視) のときだけ
            //  ビッグエンディアンで読む。little_endian や認識できない値は従来どおりリトルエンディアン (BYTE_ORDER 行が無いときは、従来どおり First が例外を出して false)
            //var bigEndian = headers.First(h => h.StartsWith("BYTE_ORDER=")).Split(['='])[1].Trim().Equals("big_endian", StringComparison.OrdinalIgnoreCase);// 261112Cl 変更前
            //261112Cl 変更 (作者承認・挙動が変わる): BYTE_ORDER 行が無いときは例外 (読み込み失敗) にせず、リトルエンディアンとして読む
            var bigEndian = headers.FirstOrDefault(h => h.StartsWith("BYTE_ORDER="))?.Split(['='])[1].Trim().Equals("big_endian", StringComparison.OrdinalIgnoreCase) ?? false;
            var size1 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE1=")).Split(['='])[1]);
            var size2 = Convert.ToInt32(headers.First(h => h.StartsWith("SIZE2=")).Split(['='])[1]);


            var type = headers.First(h => h.StartsWith("Data_type=")).Split(separator)[1].TrimStart().TrimEnd();


            int imageWidth = size1, imageHeight = size2;
            long length = imageWidth * imageHeight;

            //Func<double> read = type switch
            //{
            //    "unsigned long int" => new Func<double>(() => br.ReadUInt32()),
            //    "long int" => new Func<double>(() => br.ReadInt32()),
            //    _ => throw new NotImplementedException()
            //};
            //261111Cl 変更: 型の判定 (未対応なら例外) は従来と同じ位置で行い、画素は下で一括で読む
            bool isUnsigned = type switch
            {
                "unsigned long int" => true,
                "long int" => false,
                _ => throw new NotImplementedException()
            };

            br.BaseStream.Position = headersize;

            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];
            //for (int i = 0; i < length; i++)
            //    Ring.Intensity[i] = read();
            //if (isUnsigned)// 261111Cl
            //    ReadPixels<uint>(br.BaseStream, Ring.Intensity.AsSpan(0, (int)length));
            //else
            //    ReadPixels<int>(br.BaseStream, Ring.Intensity.AsSpan(0, (int)length));
            if (isUnsigned)// 261111Cl 変更: BYTE_ORDER に従う
                ReadPixels<uint>(br.BaseStream, Ring.Intensity.AsSpan(0, (int)length), bigEndian: bigEndian);
            else
                ReadPixels<int>(br.BaseStream, Ring.Intensity.AsSpan(0, (int)length), bigEndian: bigEndian);



            Ring.BitsPerPixels = type == "unsigned long int" ? 4 : 0;

            Ring.SrcImgSize = new Size(imageWidth, imageHeight);
            //Ring.ImageType = Ring.ImageTypeEnum.SMV; // 261124Cl 変更前
            Ring.ImageType = Ring.ImageTypeEnum.PXD; // 261124Cl 修正 (所見 7): Rigaku PXD は SMV (Dexela) と設定を共有しない
            //Ring.Comments = "Num. of Frame: " + numberOfFrame.ToString(); ;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region  rawファイル (RadIcon など)

    /// <summary> 指定された行幅wに対して、行折り返し不連続性と縦方向連続性の平均を計算する </summary> 
    private static (double WrapAvg, double VertAvg) CalcWrapAndVertAvg(int w, int h)
    {
        double wrapSum = 0, vertSum = 0;
        for (int row = 0; row < h - 1; row++)
        {
            int rowStart = row * w;
            wrapSum += Math.Abs(Ring.Intensity[rowStart + w] - Ring.Intensity[rowStart + w - 1]);// 行折り返し不連続性: 行末と次行先頭のピクセル差
            for (int x = 0; x < w; x++)
                vertSum += Math.Abs(Ring.Intensity[rowStart + w + x] - Ring.Intensity[rowStart + x]); // 縦方向連続性: 同列の隣接行ピクセル差
        }
        return (wrapSum / Math.Max(h - 1, 1), vertSum / Math.Max((long)(h - 1) * w, 1));
    }

    static readonly Size[] RadIconSize
        = [new (688, 2064), new(2048, 2048), new(2064, 1548), new(2064, 2236), new(2080, 2238), new(3096, 3100), new(1300, 4608), new(2940, 4608), new(5888, 4608),];
    public static bool RadIcon(string str)
    {
        try
        {
            var fileSize = new FileInfo(str).Length;
            #region RadIcon検出器
            if (RadIconSize.Any(e => e.Width * e.Height * 2 == fileSize))
            {
                Ring.SrcImgSize = RadIconSize.First(e => e.Width * e.Height * 2 == fileSize);
                var length = Ring.SrcImgSize.Width * Ring.SrcImgSize.Height;
                var sameSize = Ring.Intensity.Length == length;

                if (!sameSize)//前回と同じサイズではないとき
                    Ring.Intensity = new double[length];

                using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));
                //for (int n = 0; n < length; n++)
                //{
                //    //マイナスの値が入ることを考慮した変更 2024/02/27 辻野さんからのメール参考
                //    var val = (short)(256 * br.ReadByte() + br.ReadByte());
                //    Ring.Intensity[n] = val;
                //}
                //261111Cl 変更: ビッグエンディアンの符号付き 16bit ((short)(256 * 上位 + 下位) と同じ) を一括で読む
                //マイナスの値が入ることを考慮した変更 2024/02/27 辻野さんからのメール参考
                ReadPixels<short>(br.BaseStream, Ring.Intensity.AsSpan(0, length), bigEndian: true);
                br.Close();

                //全く同じファイルサイズで、2064x1548と1548x2064のケースがある (20200410辻野さんへの対応)
                //横方向連続性、縦方向連続性、行折り返し不連続性を評価しRing.SrcImgSizeのwidthとheightを入れ替える
                if (Ring.SrcImgSize.Width != Ring.SrcImgSize.Height)
                {
                    var original = CalcWrapAndVertAvg(Ring.SrcImgSize.Width, Ring.SrcImgSize.Height);
                    var swapped = CalcWrapAndVertAvg(Ring.SrcImgSize.Height, Ring.SrcImgSize.Width);

                    bool swapNeeded;
                    if (original.WrapAvg == 0 || swapped.WrapAvg == 0)// どちらか一方でもwrapAvgがゼロなら、vertAvgだけで評価 (小さい方が正しい向き)
                        swapNeeded = swapped.VertAvg < original.VertAvg;
                    else// スコア = 行折り返し不連続性 / 縦方向連続性 (大きいほど行幅が正しい)
                        swapNeeded = swapped.WrapAvg / (swapped.VertAvg + 1e-10) > original.WrapAvg / (original.VertAvg + 1e-10);

                    if (swapNeeded)
                        Ring.SrcImgSize = new Size(Ring.SrcImgSize.Height, Ring.SrcImgSize.Width);
                }

                Ring.BitsPerPixels = 16;
                Ring.ImageType = Ring.ImageTypeEnum.RadIcon;
                Ring.Comments = "";

                return true;
            }
            #endregion

            #region 2020年に導入された、PFのRAWファイル形式 (references\ImageExsample\BL18c 柴咲さん  を参考せよ)
            else if (Check_PF_RAW(str))
            {
                //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));
                using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更: 例外時もファイルを閉じる
                #region 261111Cl 変更前: ヘッダを UTF-8 の文字として読んでいた (非 ASCII のバイトで文字数とバイト数がずれる)
                //var offsetToFirstImage = new string(br.ReadChars(4));
                //var gapBetweenImages = new string(br.ReadChars(4));
                //
                ////保存ソフト型名
                //var software = new string(br.ReadChars(16));
                ////センサ型式
                //var sensor = new string(br.ReadChars(20));
                ////画像情報 予備
                //var temp = new string(br.ReadChars(2));
                ////画像情報 画像の補正状態
                //var correction = new string(br.ReadChars(1));
                ////画像情報 画像の種別
                //var type = new string(br.ReadChars(1));
                ////画像情報 Y方向ビニング
                //var binning_Y = new string(br.ReadChars(1));
                ////画像情報 X方向ビニング
                //var binning_X = new string(br.ReadChars(1));
                ////画像情報 読み出し方向
                //var direction = new string(br.ReadChars(1));
                ////画像情報 有効ビット幅
                //var bitLength = new string(br.ReadChars(1));
                //
                ////画像取得時の積算回数
                //var accumulation_number = new string(br.ReadChars(4)).ToInt();
                //
                ////露光時間(μS) ExposureTime
                //var exposure_time = new string(br.ReadChars(8)).ToInt();
                ////間隔(frame)
                //var frame = new string(br.ReadChars(4)).ToInt();
                ////格納画像枚数 Number of stored images
                //var num_of_stored_images = new string(br.ReadChars(4)).ToInt();
                #endregion
                //261111Cl 変更: ヘッダの文字列はバイト列を読んで 1 バイト = 1 文字 (Latin1) にする
                string readText(int n) => Encoding.Latin1.GetString(br.ReadBytes(n));
                var offsetToFirstImage = readText(4);
                var gapBetweenImages = readText(4);

                //保存ソフト型名
                var software = readText(16);
                //センサ型式
                var sensor = readText(20);
                //画像情報 予備
                var temp = readText(2);
                //画像情報 画像の補正状態
                var correction = readText(1);
                //画像情報 画像の種別
                var type = readText(1);
                //画像情報 Y方向ビニング
                var binning_Y = readText(1);
                //画像情報 X方向ビニング
                var binning_X = readText(1);
                //画像情報 読み出し方向
                var direction = readText(1);
                //画像情報 有効ビット幅
                var bitLength = readText(1);

                //画像取得時の積算回数
                var accumulation_number = readText(4).ToInt();

                //露光時間(μS) ExposureTime
                var exposure_time = readText(8).ToInt();
                //間隔(frame)
                var frame = readText(4).ToInt();
                //格納画像枚数 Number of stored images
                var num_of_stored_images = readText(4).ToInt();
                //使用画素欠陥データ ファイル名
                var filename_pixel_defects = Encoding.UTF8.GetString(br.ReadBytes(32));
                //使用暗電流データ ファイル名
                var filename_dark = Encoding.UTF8.GetString(br.ReadBytes(32));
                //使用感度補正データ ファイル名
                var filename_correction = Encoding.UTF8.GetString(br.ReadBytes(32));

                Ring.SequentialImageIntensities = [];
                Ring.SequentialImageNames = [];

                //var read = bitLength == "7" ? new Func<double>(() => br.ReadByte()) : new Func<double>(() => br.ReadInt16());

                //画像サイズ (H)
                //var width = new string(br.ReadChars(8)).ToInt();
                var width = readText(8).ToInt();// 261111Cl
                //画像サイズ (V)
                //var height = new string(br.ReadChars(8)).ToInt();
                var height = readText(8).ToInt();// 261111Cl

                //画像読み込みループ
                for (int i = 0; i < num_of_stored_images; i++)
                {
                    //var num = new string(br.ReadChars(4)).ToInt();
                    //var time = new string(br.ReadChars(16));
                    var num = readText(4).ToInt();// 261111Cl
                    var time = readText(16);// 261111Cl
                    var option = Encoding.UTF8.GetString(br.ReadBytes(32));

                    Ring.SequentialImageNames.Add(num.ToString());
                    Ring.SequentialImageIntensities.Add([]);
                    Ring.SequentialImageIntensities[i] = new double[width * height];
                    //for (int y = 0; y < height; y++)
                    //    for (int x = 0; x < width; x++)
                    //        Ring.SequentialImageIntensities[i][y * width + x] = read();
                    //261111Cl 変更: 1 画素ずつの Func 呼び出しをやめ、一括で読む (有効ビット幅 "7" は 8bit、それ以外は符号付き 16bit)
                    if (bitLength == "7")
                        ReadPixels<byte>(br.BaseStream, Ring.SequentialImageIntensities[i]);
                    else
                        ReadPixels<short>(br.BaseStream, Ring.SequentialImageIntensities[i]);
                }

                if (Ring.Intensity.Length != Ring.SequentialImageIntensities[0].Length)//前回と同じサイズではないとき
                    Ring.Intensity = new double[Ring.SequentialImageIntensities[0].Length];
                for (int i = 0; i < Ring.SequentialImageIntensities[0].Length; i++)
                    Ring.Intensity[i] = Ring.SequentialImageIntensities[0][i];

                br.Close();

                Ring.SrcImgSize = new Size(width, height);
                Ring.ImageType = Ring.ImageTypeEnum.RadIconPF;
                Ring.Comments =
                    "Software: " + software.TrimEnd() + "\r\n" +
                    "Sensor: " + sensor.TrimEnd() + "\r\n" +
                    "Num. of stored images: " + num_of_stored_images.ToString() + "\r\n" +
                    //"Exposure time (us): " + exposure_time.ToString() + " ms."; // 261231Cl 変更前: 値は μs
                    "Exposure time (us): " + exposure_time.ToString(); // 261231Cl 変更

                return true;
            }
            #endregion

            return false;


        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
    }
    #endregion

    #region DigitalMicrograph
    private static bool DM(string str)
    {
        //260712Cl try/catch がコメントアウトされたままで、破損 dm3/dm4 の例外が呼び出し元 ReadImage を突き抜けて未処理クラッシュになっていた。
        //         他のリーダーと同様に catch して false を返すよう有効化。
        try
        {
            Ring.Comments = "";
            var t = new DigitalMicrograph.Loader(str);

            double pixelScale = (float)t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Calibrations"].Tag["Dimension"].Tag["0"].Tag["Scale"].Values![0]!;

            double accVol = 200000;
            try
            {
                var test = t.Tag["ImageList"].Tag["1"].Tag["ImageTags"].Tag["Microscope Info"].Tag["Voltage"].Values![0];
                if (test is float accF)
                    accVol = (double)accF;
                else if (test is double accD)
                    accVol = accD;
            }
            catch { }

            var pixelSize = 0.1;
            //CCDカメラの場合
            if (t.Tag["ImageList"].Tag["1"].Tag["ImageTags"].Tag.TryGetValue("Acquisition", out DigitalMicrograph.TagInfo? value1))
                pixelSize = (float)(value1.Tag["Device"].Tag["CCD"].Tag["Pixel Size (um)"].Values![0]!);
            //DigiScanの場合
            else if (t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Calibrations"].Tag.TryGetValue("Dimension", out DigitalMicrograph.TagInfo? value2))
                pixelSize = (float)value2.Tag["0"].Tag["Scale"].Values![0]!;

            var temp = t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Calibrations"].Tag["Dimension"].Tag["0"].Tag["Units"].Values!.Select(c => (ushort)c!).ToArray();
            var units = new string([.. temp.Select(c => (char)c)]);
            // 261230Cl 変更前
            //var unit = LengthUnitEnum.None;
            //if (units == "1/nm")
            //    unit = LengthUnitEnum.NanoMeterInverse;
            //else if (units == "µm")
            //    unit = LengthUnitEnum.MicroMeter;
            //else if (units == "nm")
            //    unit = LengthUnitEnum.NanoMeter;
            var unit = units switch // 261230Cl 変更
            {
                "1/nm" => LengthUnitEnum.NanoMeterInverse,
                "µm" => LengthUnitEnum.MicroMeter,
                "nm" => LengthUnitEnum.NanoMeter,
                _ => LengthUnitEnum.None
            };

            Ring.DigitalMicrographProperty = new DigitalMicrograph.Property(accVol, pixelSize, pixelScale, unit);

            int imageWidth = (int)(uint)t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Dimensions"].Tag["0"].Values![0]!;
            int imageHeight = (int)(uint)t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Dimensions"].Tag["1"].Values![0]!;
            Ring.SrcImgSize = new Size(imageWidth, imageHeight);
       
            #region 261111Cl 変更前: 画素データを object[] (1 画素ずつボックス化) から型付き配列へ取り出していた
            //var obj = t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Data"].Values;
            //if (obj != null && obj.Length != 0)
            //{
            //    // (261106Ch) dynamic の添字アクセスを型付き配列に分離。型変換・書込の順序は維持する。
            //    Array intensity;
            //    if (obj[0].GetType() == typeof(float))
            //    {
            //        if (obj.Length == imageHeight * imageWidth)
            //            intensity = obj.Select(v => (float)v).ToArray();
            //        else
            //        {
            //            Ring.DigitalMicrographProperty.IsFFT = true;
            //            intensity = DecodeDigitalMicrographFft(obj.Select(v => (float)v).ToArray(), imageWidth, imageHeight);
            //        }
            //    }
            //    else if (obj[0].GetType() == typeof(uint))
            //        intensity = obj.Select(v => (uint)v).ToArray();
            //    else if (obj[0].GetType() == typeof(int))
            //        intensity = obj.Select(v => (int)v).ToArray();
            //    else
            //        return false;
            //
            //    CopyDigitalMicrographIntensity(intensity, imageWidth * imageHeight);
            //}
            #endregion
            //261111Cl 変更 (T3): 大きな画素データは TagInfo.TypedValues に型付き配列で入る (ボックス化しない)。小さい画像は従来どおり Values (object[]) から型付き配列を作る。
            //  F3 (挙動が変わる): 旧式は ushort / short / double / byte の画像を「未対応」として false を返していた。要素数が画素数と一致する 2 次元画像なら読む。
            //  要素数が違うもの (スタック・複素 128bit など) は従来どおり未対応 (false)。
            var dataTag = t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Data"];
            var data = dataTag.TypedValues;
            var obj = dataTag.Values;
            if (data == null && obj != null && obj.Length != 0)
            {
                var t0 = obj[0]!.GetType();//旧式と同じく obj[0].GetType() で判定 (null なら例外)
                if (t0 == typeof(float)) data = obj.Select(v => (float)v!).ToArray();
                else if (t0 == typeof(uint)) data = obj.Select(v => (uint)v!).ToArray();
                else if (t0 == typeof(int)) data = obj.Select(v => (int)v!).ToArray();
                else if (t0 == typeof(ushort)) data = obj.Select(v => (ushort)v!).ToArray();
                else if (t0 == typeof(short)) data = obj.Select(v => (short)v!).ToArray();
                else if (t0 == typeof(double)) data = obj.Select(v => (double)v!).ToArray();
                else if (t0 == typeof(byte)) data = obj.Select(v => (byte)v!).ToArray();
                else
                    return false;
            }
            //261111Cl 追加 (作者承認・挙動が変わる): 画像データが 3 次元 (Dimensions が w, h, n の 3 つ) で、要素数が w×h×n のスタックなら、先頭フレーム (先頭の w×h 個) を読む (2 枚目以降は使わない)。
            //  従来は要素数が w×h と合わないため、float は FFT と誤認して例外、ushort / short / byte / double は false になっていた (uint / int は要素数を確かめず、もともと先頭の w×h 個を読んでいた)。
            var dimensions = t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Dimensions"].Tag;
            long frames = dimensions.Count == 3 && dimensions.TryGetValue("2", out var dimension2) ? Convert.ToInt64(dimension2.Values![0]) : 1;
            bool isStack = frames > 1 && data != null && data.Length == (long)imageWidth * imageHeight * frames;
            // 261217Cl 追加 (N2-112): 画素データが無い・空なら読めない (以前は画素を写さずに true を返し、大きさだけあって中身の空の画像が確定した)
            if (data == null || data.Length == 0)
                return false;
            if (data != null && data.Length != 0)
            {
                Array intensity;
                var type = data.GetType();
                if (type == typeof(float[]))
                {
                    var values = (float[])data;
                    //if (values.Length == imageHeight * imageWidth)
                    if (values.Length == imageHeight * imageWidth || isStack)// 261111Cl 変更: スタックは先頭フレームを読む (FFT ではない)
                        intensity = values;
                    else
                    {
                        Ring.DigitalMicrographProperty.IsFFT = true;
                        intensity = DecodeDigitalMicrographFft(values, imageWidth, imageHeight);
                    }
                }
                else if (type == typeof(uint[]) || type == typeof(int[]))//従来どおり (要素数は確かめない)
                    intensity = data;
                //else if ((type == typeof(ushort[]) || type == typeof(short[]) || type == typeof(byte[]) || type == typeof(double[])) && data.Length == imageHeight * imageWidth)
                //    intensity = data;//F3: 新たに読む型は、要素数が画素数と一致する 2 次元画像だけ (スタックや複素数は従来どおり未対応)
                else if ((type == typeof(ushort[]) || type == typeof(short[]) || type == typeof(byte[]) || type == typeof(double[])) && (data.Length == imageHeight * imageWidth || isStack))
                    intensity = data;//261111Cl 変更: 2 次元画像に加えて、3 次元のスタックも先頭フレームを読む (CopyDigitalMicrographIntensity が先頭の w×h 個を写す)。複素数は従来どおり未対応
                else
                    return false;

                CopyDigitalMicrographIntensity(intensity, imageWidth * imageHeight);
            }
            //Ring.BitsPerPixels = t.BitsPerSampleGray;
            Ring.ImageType = Ring.ImageTypeEnum.DM;
        }
        catch (Exception e) //260712Cl 破損 DM ファイルの例外を捕捉し false を返す (旧: コメントアウトされ未処理クラッシュだった)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    /// <summary>DM の複素FFT配列を表示用の強度配列へ展開する。(261106Ch) 追加</summary>
    private static double[] DecodeDigitalMicrographFft(float[] values, int width, int height)
    {
        var intensity = new double[height * width];
        for (int i = 0; i < values.Length; i += 2)
        {
            int row = (i / 2) / (width / 2 + 1);
            int col = (i / 2) % (width / 2 + 1);
            // 積・和を float で計算した後に double へ広げる従来の丸めを維持する。
            var magnitude = Math.Sqrt(values[i] * values[i] + values[i + 1] * values[i + 1]);
            if (col == 0)
                intensity[row * width + width / 2] = magnitude;
            else if (width % 2 == 0 && col == width / 2)
                intensity[row * width] = magnitude;
            else if (height % 2 == 0 && row == 0)
            {
                intensity[width / 2 + col] = magnitude;
                intensity[width / 2 - col] = magnitude;
            }
            else
            {
                intensity[row * width + width / 2 + col] = magnitude;
                int mirrorRow = height % 2 == 0 ? height - row : height - row - 1;
                intensity[mirrorRow * width + width / 2 - col] = magnitude;
            }
        }
        return intensity;
    }

    /// <summary>DM の型付き配列を既存の強度バッファへコピーする。(261106Ch) 追加</summary>
    private static void CopyDigitalMicrographIntensity(Array intensity, int count)
    {
        if (Ring.Intensity.Length != count)
            Ring.Intensity = new double[count];
        // サイズ一致時の配列再利用と、不正な短い配列での部分書込・例外を従来どおり保つ。
        switch (intensity)
        {
            case float[] values:
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            // CLR は int[] と uint[] の型パターンを互換とするため、符号を実際の配列型で判定する。
            case uint[] values when intensity.GetType() == typeof(uint[]):
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            case int[] values:
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            case double[] values:
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            // 261111Cl 追加 (F3): ushort / short / byte の画像。ushort[] と short[] も CLR では互換なので、符号を実際の配列型で判定する
            case ushort[] values when intensity.GetType() == typeof(ushort[]):
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            case short[] values:
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
            case byte[] values when intensity.GetType() == typeof(byte[]):
                for (int i = 0; i < count; i++) Ring.Intensity[i] = values[i];
                break;
        }
    }

    #region (261106Ch) 変更前: DM の dynamic による変換とコピー
    /*
                dynamic intensity;

                //object o = t.Tag["ImageList"].Tag["1"].Tag["ImageData"].Tag["Data"].Values[0];
                if (obj[0].GetType() == typeof(float))
                {
                    if (obj.Length == imageHeight * imageWidth)//実数データの時
                        intensity = obj.Select(v => (float)v).ToArray();
                    else   //複素数データの時  20251210土山さんメール参照
                    {
                        Ring.DigitalMicrographProperty.IsFFT = true;
                        var tmp1 = obj.Select(v => (float)v).ToArray();
                        intensity = new double[imageHeight * imageWidth];

                        for (int i = 0; i < tmp1.Length; i += 2)
                        {
                            int row = (i / 2) / (imageWidth / 2 + 1);
                            int col = (i / 2) % (imageWidth / 2 + 1);
                            var magnitude = Math.Sqrt(tmp1[i] * tmp1[i] + tmp1[i + 1] * tmp1[i + 1]);
                            if (col == 0)
                                intensity[row * imageWidth + imageWidth / 2] = magnitude;
                            else if (imageWidth % 2 == 0 && col == imageWidth / 2)
                                intensity[row * imageWidth] = magnitude;
                            else if (imageHeight % 2 == 0 && row == 0)
                            {
                                intensity[imageWidth / 2 + col] = magnitude;
                                intensity[imageWidth / 2 - col] = magnitude;
                            }
                            else
                            {
                                intensity[row * imageWidth + imageWidth / 2 + col] = magnitude;
                                if (imageHeight % 2 == 0)
                                    intensity[(imageHeight - row) * imageWidth + imageWidth / 2 - col] = magnitude;
                                else
                                    intensity[(imageHeight - row -1) * imageWidth + imageWidth / 2 - col] = magnitude;
                            }
                        }
                    }
                }
                else if (obj[0].GetType() == typeof(uint))
                    intensity = obj.Select(v => (uint)v).ToArray();
                else if (obj[0].GetType() == typeof(int))
                    intensity = obj.Select(v => (int)v).ToArray();
                else
                    return false;

                if (Ring.Intensity.Length != imageWidth * imageHeight)//前回と同じサイズではないとき
                    Ring.Intensity = new double[imageHeight * imageWidth];
                for (int i = 0; i < imageHeight * imageWidth; i++)
                    Ring.Intensity[i] = intensity[i];
    */
    #endregion
    #endregion

    #region MRC
    private static bool MRC(string str)
    {
        try
        {
            var mrc = new MRC(str);
            Ring.SrcImgSize = new Size(mrc.NX, mrc.NY);
            Ring.Intensity = [.. mrc.Images![0]];
            Ring.MRC = mrc;
            Ring.ImageType = Ring.ImageTypeEnum.MRC;

            return true;
        }
        catch
        {
            return false;
        }

    }
    #endregion

    #region MAR
    public static bool MAR(string str)
    {
        try
        {
            var img = Array.Empty<uint>();
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更: 例外時もファイルを閉じる
            int n = 0;
            int ver = 0;
            int imageWidth = 0, imageHeight = 0;
            #region 261111Cl 変更前: 先頭から 1 バイトずつシークして 17 文字読み、"CCP4 packed image" を探していた (最大 1 万回)
            //while (n < 10000)
            //{
            //    br.BaseStream.Position = n++;
            //    try
            //    {
            //        string s = new(br.ReadChars(17));
            //        if (s.StartsWith("CCP4 packed image"))
            //        {
            //            if (br.ReadChar() == ',')
            //                ver = 1;
            //            else
            //                ver = 2;
            //            break;
            //        }
            //    }
            //    catch { }
            //}
            #endregion
            //261111Cl 変更 (T23): 先頭 10,017 バイト (開始位置 0〜9999 の 17 文字を含む範囲) を一度に読み、バイト列のまま探す。
            //  見つかればその直後の 1 文字で版を決める (旧式と同じ位置)。見つからなければ旧式の最後の試行の直後 (9999 + 17) から続ける
            // 261231Cl 追加 (作者の決定): mar345 は、65535 を超える画素の番地 (1 から) と値の組 (int32 × 2) を、見出しと圧縮したデータの間に 8 組ずつ置く。
            //  組の数は見出しの 3 番目の整数。最初の整数 1234 で、バイトの並びが分かる (1234 でなければ、組の無い形式とみなす)
            var top = br.ReadBytes(12);
            br.BaseStream.Position = 0;
            bool little = BinaryPrimitives.ReadInt32LittleEndian(top) == 1234, big = BinaryPrimitives.ReadInt32BigEndian(top) == 1234;
            int readInt(ReadOnlySpan<byte> bytes) => little ? BinaryPrimitives.ReadInt32LittleEndian(bytes) : BinaryPrimitives.ReadInt32BigEndian(bytes);
            int highLength = little || big ? (int)Math.Clamp((readInt(top.AsSpan(8)) + 7L) / 8 * 64, 0, br.BaseStream.Length) : 0;
            var high = Array.Empty<byte>();
            {
                var marker = "CCP4 packed image"u8;
                //var head = new byte[10000 - 1 + marker.Length]; // 261231Cl 変更前
                var head = new byte[10000 - 1 + marker.Length + highLength]; // 261231Cl 変更: 組の分だけ先まで探す
                int got = br.BaseStream.ReadAtLeast(head, head.Length, throwOnEndOfStream: false);
                int idx = head.AsSpan(0, got).IndexOf(marker);
                if (idx >= 0)
                {
                    if (highLength > 0 && idx > highLength) // 261231Cl 追加: 目印の前の改行の、すぐ前まで
                        high = head[(idx - 1 - highLength)..(idx - 1)];
                    br.BaseStream.Position = idx + marker.Length;
                    if (br.ReadChar() == ',')
                        ver = 1;
                    else
                        ver = 2;
                }
                else
                    br.BaseStream.Position = 10000 - 1 + marker.Length;
            }
            while (br.ReadChar() != 'X')
            { }
            br.ReadChars(2);
            imageWidth = Convert.ToInt32(new string(br.ReadChars(4)));
            br.ReadChars(5);
            imageHeight = Convert.ToInt32(new string(br.ReadChars(4)));
            br.ReadChar();

            if (ver == 1)
                img = CCP4.unpack(br, imageWidth, imageHeight);
            else
                img = CCP4.v2unpack(br, imageWidth, imageHeight);
            for (int k = 0; k + 8 <= high.Length; k += 8) // 261231Cl 追加
                if (readInt(high.AsSpan(k)) is int address && address > 0 && address <= img.Length)
                    img[address - 1] = (uint)readInt(high.AsSpan(k + 4));

            br.Close();
            int length = imageWidth * imageHeight;

            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];
            n = 0;
            for (int y = 0; y < imageHeight; y++)
                for (int x = 0; x < imageWidth; x++)
                    Ring.Intensity[n++] = img[(imageHeight - y - 1) * imageWidth + x];
         
            Ring.SrcImgSize = new Size(imageWidth, imageHeight);
            Ring.ImageType = Ring.ImageTypeEnum.MAR;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region RayonixSX200

    public static bool RayonixSX200(string str)
    {
        try
        {
            Tiff.Loader t = new(str);
            if (t.IsGray == false || t.NumberOfFrames != 1)
                return false;
            Ring.Comments = "";
            Ring.SrcImgSize = new Size(t.ImageWidth, t.ImageLength);

            //Ring.Intensity = [.. t.Images[0].Value];
            Ring.Intensity = t.Images[0].Value!;// 261111Cl 変更 (T9): t はこの関数内だけのローカルで、読み込んだ配列は他から参照されないので複製せずに受け取る

            Ring.BitsPerPixels = t.BitsPerSampleGray;
            Ring.ImageType = Ring.ImageTypeEnum.RayonixSX200;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    #endregion

    #region GEL
    public static bool Gel(string str)
    {
        try
        {
            Tiff.Loader t = new(str);
            if (t.IsGray == false || t.NumberOfFrames != 1)
                return false;
            Ring.Comments = "";
            Ring.SrcImgSize = new Size(t.ImageWidth, t.ImageLength);

            if (Ring.Intensity.Length != t.ImageWidth * t.ImageLength)//前回と同じサイズではないとき
                Ring.Intensity = new double[t.ImageWidth * t.ImageLength];
            for (int i = 0; i < t.ImageLength * t.ImageWidth; i++)
                Ring.Intensity[i] = t.Images[0].Value![i] * t.Images[0].MDScaleFactor;

            Ring.BitsPerPixels = t.BitsPerSampleGray;
            //Ring.ImageType = Ring.ImageTypeEnum.MCCD; // 261124Cl 変更前
            Ring.ImageType = Ring.ImageTypeEnum.FLA7000; // 261124Cl 修正 (所見 7): GE の gel 形式は MCCD (Rayonix) と設定を共有しない
            //Ring.Scale = t.MDScaleFactor;
            Ring.Comments = t.Images[0].ImageDescription;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region MCCD
    public static bool Mccd(string str)
    {
        /*  try
          {
              Tiff.Loader t = new Tiff.Loader(str);

              if (t.IsGray == false)
                  return false;
              Ring.Coments = "";
              Ring.SrcImgSize = new Size(t.ImageWidth, t.ImageLength);
              if (Ring.Intensity.Count != t.ImageWidth * t.ImageLength)//前回と同じサイズではないとき
              {
                  Ring.Intensity.Clear();
                  for (int i = 0; i < t.ImageLength * t.ImageWidth; i++)
                      Ring.Intensity.Add(t.ValueGray[i] * t.MDScaleFactor);
              }
              else
              {
                  for (int i = 0; i < t.ImageLength * t.ImageWidth; i++)
                      Ring.Intensity[i] = t.ValueGray[i] * t.MDScaleFactor;
              }

              Ring.BitsPerPixels = t.BitsPerSampleGray;
              Ring.ImageType = Ring.ImageTypeEnum.MCCD;
              //Ring.Scale = t.MDScaleFactor;
              Ring.Coments = t.ImageDescription;
          }
          */

        try
        {
            var t = new Tiff.Loader(str);
            if (t.IsGray == false || t.NumberOfFrames != 1)
                return false;
            Ring.Comments = "";
            Ring.SrcImgSize = new Size(t.ImageWidth, t.ImageLength);

            //Ring.Intensity = [.. t.Images[0].Value];
            Ring.Intensity = t.Images[0].Value!;// 261111Cl 変更 (T9): t はローカルなので複製せずに受け取る

            Ring.BitsPerPixels = t.BitsPerSampleGray;
            Ring.ImageType = Ring.ImageTypeEnum.MCCD;
            //Ring.Scale = t.MDScaleFactor;
            Ring.Comments = t.Images[0].ImageDescription;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion


    public static bool NXS(string filename)
    {
        //var hdf = new HDF(filename);// (260715Ch) 旧: Dataset 読み込み後も HDF5 ファイルを解放しない
        using var hdf = new HDF(filename);// (260715Ch)

        var header = "/entry/instrument/detector/";

        var data = hdf.GetDataset(header + "data");

        //int num = (int)data!.Space.Dimensions[0], height = (int)data.Space.Dimensions[1], width = (int)data.Space.Dimensions[2]; // 261217Cl 変更前
        // 261217Cl 修正: 所定のデータセットが無い・3 次元 (枚数, 高さ, 幅) でない・どれかの次元が 0 か int を超える・1 枚の画素数が配列の上限を超えるときは、
        //          false (読めなかった) を返す。以前は NRE・添字の範囲外・キャストの桁あふれで落ちた。呼び出し側の ReadImage は false を受けると読む前の状態に戻す
        if (data?.Space.Dimensions is not { Length: 3 } dims || dims.Any(d => d < 1 || d > int.MaxValue) || dims[1] * dims[2] > (ulong)Array.MaxLength)
            return false;
        int num = (int)dims[0], height = (int)dims[1], width = (int)dims[2];

        // 261217Cl 修正: 数値の型が読めない (ReadAsDoubleArray が null) ときも false を返す。以前は null の強度のまま true を返し、
        //          ReadImage の IntensityOriginal の複製 (状態を戻す try の外) で落ちた
        if (num == 1)
        {
            //Ring.Intensity = data.ReadAsDoubleArray()!; // 261217Cl 変更前
            var intensity = data.ReadAsDoubleArray();
            if (intensity == null)
                return false;
            Ring.Intensity = intensity;
        }
        else
        {
            int[] blocks = [1, height, width];
            Ring.SequentialImageIntensities = [];
            for (int i = 0; i < num; i++)
            {
                //Ring.SequentialImageIntensities.Add(data.ReadAsDoubleArray([i, 0, 0], blocks)!); // 261217Cl 変更前
                var frame = data.ReadAsDoubleArray([i, 0, 0], blocks);
                if (frame == null)
                    return false;
                Ring.SequentialImageIntensities.Add(frame);
            }

            //260317Cl 変更: Enumerable.Range → ValueEnumerable.Range
            //260712Cl off-by-one 修正: Range 第2引数は要素数なので num+1 だとフレーム数 num より1個多い名前が生成されていた
            // Ring.SequentialImageNames = [.. ValueEnumerable.Range(1, num).Select(e => e.ToString("000"))]; // 261111Cl 変更前
            Ring.SequentialImageNames = [.. Enumerable.Range(1, num).Select(e => e.ToString("000"))]; // 261111Cl 変更: ZLinq を外したので標準 LINQ
            Ring.Intensity = Ring.SequentialImageIntensities[0];
        }

        Ring.SrcImgSize = new Size(width, height);
        Ring.ImageType = Ring.ImageTypeEnum.NXS;

        #region コメント情報の取得
        var sb = new StringBuilder();
        foreach (var d in hdf.Datasets.Where(d => d.Name != "data" && d.Space.Rank == 1 && d.Space.Dimensions != null && d.Space.Dimensions.Length > 0 && d.Space.Dimensions[0] == 1))
        {
            try
            {
                var name = d.Path.Replace(header, "");
                var str = d.ReadAsStr();
                sb.AppendLine($"{name}: {str}");
            }
            catch { }
        }
        Ring.Comments = sb.ToString();
        #endregion

        return true;
    }


    #region HDF5
    public static bool HDF5(string str, bool? normarize = null)
    {

        

        return false;

        #region 以下はPilutus時代のコードだが、もう需要がないのでお蔵入り。
        //try
        //{
        //    Ring.IP ??= new IntegralProperty();

        //    var hdf = new HDF(str);

        //    var groupID2name = hdf.Paths.Where(g => g.Depth == 0 && !g.Name.Contains("file_info")).First().Name;


        //    //パルスパワー読込
        //    (float[] dataPulsePower, _) = hdf.GetValue1<float>(groupID2name + "/event_info/bl_3/oh_2/bm_2_pulse_energy_in_joule");
        //    if (dataPulsePower != null)
        //    {
        //        Ring.SequentialImagePulsePower = [];
        //        for (int i = 0; i < dataPulsePower.Length; i++)
        //            Ring.SequentialImagePulsePower.Add(dataPulsePower[i]);
        //    }
        //    else//佐野さんから依頼された検出器
        //        normarize = false;

        //    //X線エネルギー読込
        //    (float[] dataPhotonEnergy, _) = hdf.GetValue1<float>(groupID2name + "/event_info/bl_3/oh_2/photon_energy_in_eV");
        //    if (dataPhotonEnergy != null)
        //    {
        //        Ring.SequentialImageEnergy = [];
        //        for (int i = 0; i < dataPhotonEnergy.Length; i++)
        //            Ring.SequentialImageEnergy.Add(dataPhotonEnergy[i]);
        //    }
        //    //左側イメージ検出器、右側イメージ検出器、エネルギースペクトルがどの検出器番号に対応するかを判定
        //    int leftDetector = -1, rightDetector = -1, energySpectrum = -1;

        //    for (int i = 1; i < 4; i++)
        //    {
        //        (int detectorType, _) = hdf.GetValue0<int>($"{groupID2name}/detector_2d_{i}/detector_info/detector_type");

        //        if (detectorType == 1 || detectorType == 0)//イメージ検出器の場合
        //        {
        //            //detector_2d_1　と _2の位置関係を調べる

        //            (float[] dataCoordinate, _) = hdf.GetValue1<float>($"{groupID2name}/detector_2d_{i}/detector_info/detector_coordinate_in_micro_meter");

        //            if (dataCoordinate == null)//佐野さんから依頼された検出器
        //            {
        //                leftDetector = 1;
        //                rightDetector = 2;
        //            }
        //            else if (dataCoordinate[0] == 0)
        //                leftDetector = i;
        //            else
        //                rightDetector = i;
        //        }
        //        else if (detectorType == 7)
        //            energySpectrum = i;
        //    }

        //    //ピクセルサイズ読み込み
        //    (float[] dataPixelSize, _) = hdf.GetValue1<float>(groupID2name + "/detector_2d_1/detector_info/pixel_size_in_micro_meter");
        //    if (dataPixelSize != null)
        //    {
        //        Ring.IP.PixSizeX = dataPixelSize[0] * 0.001;
        //        Ring.IP.PixSizeY = dataPixelSize[1] * 0.001;
        //    }
        //    else//佐野さんから依頼された検出器
        //    {
        //        (var data_size, _) = hdf.GetValue1<float>(groupID2name + "/detector_2d_1/detector_info/data_scale(XYZT)");
        //        if (data_size != null)
        //        {
        //            Ring.IP.PixSizeX = data_size[0] * 0.001;
        //            Ring.IP.PixSizeY = data_size[1] * 0.001;
        //        }
        //        else
        //        {
        //            Ring.IP.PixSizeX = Ring.IP.PixSizeY = 0.05;
        //        }
        //    }

        //    //tag番号を調べる
        //    var tag = new List<string>();
        //    foreach (var (Name, Parent, Depth) in hdf.Paths)
        //    {
        //        var tmp = Name.Split(["/"], StringSplitOptions.RemoveEmptyEntries);
        //        if (tmp.Length != 0 && tmp[^1].StartsWith("tag_") && !tag.Contains(tmp[^1]))
        //            tag.Add(tmp[^1]);
        //    }

        //    //各tagの画像を読み込み
        //    Ring.SequentialImageIntensities = [];
        //    Ring.SequentialImageNames = [];
        //    int imageWidth = 1024, imageHeight = 1024;
        //    for (int i = 0; i < tag.Count; i++)
        //    {
        //        (float[][] dataImageLeft, _) = hdf.GetValue2<float>($"{groupID2name}/detector_2d_{leftDetector}/{tag[i]}/detector_data");

        //        (float[][] dataImageRight, _) = hdf.GetValue2<float>($"{groupID2name}/detector_2d_{rightDetector}/{tag[i]}/detector_data");



        //        if (dataImageLeft != null && dataImageRight != null)
        //        {
        //            Ring.SequentialImageIntensities.Add(new double[imageHeight * imageWidth]);
        //            int n = 0;
        //            for (int h = 0; h < imageHeight; h++)
        //            {
        //                for (int w = 0; w < imageWidth / 2; w++)
        //                    Ring.SequentialImageIntensities[i][n++] =dataImageLeft[h][w];
        //                for (int w = 0; w < imageWidth / 2; w++)
        //                    Ring.SequentialImageIntensities[i][n++] = dataImageRight[h][w];
        //            }
        //        }
        //        else if (dataImageLeft != null)
        //        {
        //            imageWidth = 512;
        //            Ring.SequentialImageIntensities.Add(new double[imageHeight * imageWidth]);
        //            int n = 0;
        //            for (int h = 0; h < imageHeight; h++)
        //                for (int w = 0; w < imageWidth; w++)
        //                    Ring.SequentialImageIntensities[i][n++] = dataImageLeft[h][w];
        //        }
        //        else
        //            Ring.SequentialImageIntensities.Add([]);

        //        //強度をノーマライズする場合
        //        normarize ??= MessageBox.Show("Normarize intensities by pulse power?", "HDF file option", MessageBoxButtons.YesNo) == DialogResult.Yes;

        //        if (normarize == true && dataPulsePower[i] > 0)
        //            Ring.SequentialImageIntensities[i] = [.. Ring.SequentialImageIntensities[i].Select(d => d / (double)dataPulsePower[i] / 10000)];

        //        Ring.PulsePowerNormarized = normarize == true;

        //        if (i == 0)
        //        {
        //            Ring.Intensity = new double[imageHeight * imageWidth];
        //            for (int j = 0; j < imageHeight * imageWidth; j++)
        //                Ring.Intensity[j] =Ring.SequentialImageIntensities[0][j];
        //        }

        //        Ring.SequentialImageNames.Add(tag[i].Replace("tag_", ""));
        //    }


        //    Ring.SrcImgSize = new Size(imageWidth, imageHeight);
        //    Ring.ImageType = Ring.ImageTypeEnum.HDF5;

        //    Ring.Comments = "Num. of Frame: " + tag.Count.ToString() + "\r\n";
        //    return true;

        //}
        //catch (Exception)
        //{
        //    MessageBox.Show("Can not open *.h5 file. Some dll files may be not imported properly, or the *.h5 file may be corrupeted");
        //    return false;
        //}
        #endregion
    }
    #endregion

    #region HIS
    public static bool HIS(string str)
    {
        try
        {
            //var img = Array.Empty<uint>(); // 261230Cl 未使用のためコメントアウト
            //BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));
            using BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更 (F8): 例外時もファイルを閉じる

            int ID = br.ReadUInt16();
            int headerSize = br.ReadUInt16();
            int headerVersion = br.ReadUInt16();
            uint fileSize = br.ReadUInt32();
            int imageHeaderSize = br.ReadUInt16();
            int ULX = br.ReadUInt16();
            int ULY = br.ReadUInt16();
            int BRX = br.ReadUInt16();
            int BRY = br.ReadUInt16();
            int numberOfFrame = br.ReadUInt16();
            int correction = br.ReadUInt16();
            double frameTimeInMicroseconds = br.ReadDouble();//不明
            int frameTimeInMilliseconds = br.ReadUInt16();

            int tag1 = br.ReadUInt16();
            int tag2 = br.ReadUInt16();
            int tag3 = br.ReadUInt16();
            int tag4 = br.ReadUInt16();
            int tag5 = br.ReadUInt16();
            int tag6 = br.ReadUInt16();
            int tag7 = br.ReadUInt16();
            int tag8 = br.ReadUInt16();

            //int numberOfFrame = br.ReadUInt16();
            //int numberOfFrame = br.ReadUInt16();

            int imageWidth = BRX - ULX + 1, imageHeight = BRY - ULY + 1;
            Ring.SequentialImageIntensities = [];
            Ring.SequentialImageNames = [];

            for (int j = 0; j < numberOfFrame; j++)
            {
                Ring.SequentialImageIntensities.Add(new double[imageHeight * imageWidth]);
                //br.BaseStream.Position = headerSize + imageHeaderSize + j * imageWidth * imageHeight * 2; // 261112Cl 変更前: int の積が 2 GB を超えると桁あふれして負の位置になっていた
                br.BaseStream.Position = headerSize + imageHeaderSize + (long)j * imageWidth * imageHeight * 2; // 261112Cl 変更: long で計算する
                //for (int i = 0; i < imageHeight * imageWidth; i++)
                //    Ring.SequentialImageIntensities[j][i] = br.ReadUInt16();
                ReadPixels<ushort>(br.BaseStream, Ring.SequentialImageIntensities[j]);// 261111Cl 変更: 一括で読む
                Ring.SequentialImageNames.Add(j.ToString("000"));
            }

            if (Ring.Intensity.Length != imageWidth * imageHeight)//前回と同じサイズではないとき
                Ring.Intensity = new double[imageWidth * imageHeight];
            for (int i = 0; i < imageHeight * imageWidth; i++)
                Ring.Intensity[i] = Ring.SequentialImageIntensities[0][i];

            br.Close();

            Ring.SrcImgSize = new Size(imageWidth, imageHeight);
            Ring.ImageType = Ring.ImageTypeEnum.HIS;
            Ring.Comments = $"Num. of Frame: {numberOfFrame}\r\nFrame time: {frameTimeInMilliseconds} ms.";
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region ADXV (20221107丹羽さんからの依頼, PILATUSのcbfファイルを、adxvというソフトを介してimgファイルに変換したもの)
    public static bool ADXV(string str)
    {
        try
        {
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// (260715Ch) 旧: 解析例外時にファイルを解放しない
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// (260715Ch)
            var headers = new string(br.ReadChars(512)).Split('\n');

            int imageWidth = Convert.ToInt32(headers[4].Split(['=', ';'])[1]);
            int imageHeight = Convert.ToInt32(headers[5].Split(['=', ';'])[1]);


            var data_length = 0; // 0 は ushort (16bit), 1 は uint (32bit), それ以外は無効
            if (headers.Length > 13 && headers[13] == "TYPE=long_integer;")
                data_length = 1;

            Ring.SrcImgSize = new Size(imageWidth, imageHeight);

            Ring.Comments = "";
            for (int i = 2; i < 13; i++)
                Ring.Comments += headers[i] + "\r\n";

            br.BaseStream.Position = 512;
            int length = imageWidth * imageHeight;

            Ring.Intensity=new double[length];
            #region 261111Cl 変更前: 1 画素ずつ読んでいた
            //if (data_length == 0)
            //    for (int i = 0; i < length; i++)
            //        Ring.Intensity[i]=br.ReadUInt16();
            //else
            //    for (int i = 0; i < length; i++)
            //    {
            //        var val = br.ReadUInt32();
            //        if (val > uint.MaxValue / 2)
            //            val = 0;
            //        Ring.Intensity[i] = val;
            //    }
            #endregion
            //261111Cl 変更: 一括で読む。32bit のとき uint.MaxValue / 2 を超える値を 0 にする処理は、読んだ後に同じ条件で行う (整数値の比較なので結果は同じ)
            if (data_length == 0)
                ReadPixels<ushort>(br.BaseStream, Ring.Intensity);
            else
            {
                try { ReadPixels<uint>(br.BaseStream, Ring.Intensity); }
                finally//ファイルが途中で尽きた場合も、読めた分は従来どおり 0 に置き換えた状態にする
                {
                    for (int i = 0; i < length; i++)
                        if (Ring.Intensity[i] > uint.MaxValue / 2)
                            Ring.Intensity[i] = 0;
                }
            }


            Ring.BitsPerPixels = data_length == 0 ? 16 : 32;


            Ring.ImageType = Ring.ImageTypeEnum.ADXV;

            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region ITEX
    public static bool ITEX(string str)
    {
        try
        {
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// (260715Ch) 旧: 解析例外時にファイルを解放しない
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// (260715Ch)
            br.BaseStream.Position = 0;

            //ヘッダ部分読み込み
            int fileType = 1, length = 0;
            Ring.Comments = "";

            //var readData = new Func<double>(() => 0); // 261230Cl 未使用のためコメントアウト (代入と呼び出しは 261111Cl に一括読みへ置き換え済み)
            var readHeader = new Func<bool>(() =>
            {
                if (br.BaseStream.Length - br.BaseStream.Position < 64 || new string(br.ReadChars(2)) != "IM")
                    return false;
                int commentLength = br.ReadInt16();
                int imageWidth = br.ReadInt16();
                int imageHeight = br.ReadInt16();
                int xOffset = br.ReadInt16();
                int yOffset = br.ReadInt16();
                fileType = br.ReadInt16();
                if (fileType != 0 && fileType != 2 && fileType != 3)
                    return false;

                //readData = fileType switch { 0 => () => br.ReadByte(), 2 => () => br.ReadUInt16(), 3 => () => br.ReadUInt32(), _ => () => 0 };// 261111Cl 変更: 画素は下のループで fileType に応じて一括で読む
                br.ReadBytes(50);

                Ring.SrcImgSize = new Size(imageWidth, imageHeight);
                //if (commentLength > 0)
                //    Ring.Comments += new string(br.ReadChars(commentLength)).Replace(",", "\r\n");
                //261111Cl 変更 (作者承認・挙動が変わる): commentLength はバイト数。ReadChars は文字数で読むため、コメントに複数バイトの文字 (UTF-8 の日本語など) があると
                //  余分にバイトを読み、以降の画素と次のフレームの位置がずれていた。commentLength バイトを読んでから UTF-8 として解釈する (ASCII なら従来と同じ文字列)
                if (commentLength > 0)
                    Ring.Comments += Encoding.UTF8.GetString(br.ReadBytes(commentLength)).Replace(",", "\r\n");

                length = imageWidth * imageHeight;
                return true;
            });

            //Ring.BitsPerPixels = fileType switch { 0 => 8, 2 => 16, 3 => 32, _ => 0 };// (260715Ch) 旧: 最初のヘッダーを読む前なので初期値 fileType=1 から常に 0 になった
            Ring.SequentialImageIntensities = [];
            Ring.SequentialImageNames = [];

            int n = 0;
            while (readHeader() && n < 10000)
            {
                Ring.SequentialImageIntensities.Add(new double[length]);
                //for (int i = 0; i < length; i++)
                //    Ring.SequentialImageIntensities[n][i] = readData();
                //261111Cl 変更: 1 画素ずつの Func 呼び出しをやめ、一括で読む (readHeader が通るのは fileType が 0, 2, 3 のときだけ)
                switch (fileType)
                {
                    case 0: ReadPixels<byte>(br.BaseStream, Ring.SequentialImageIntensities[n]); break;
                    case 2: ReadPixels<ushort>(br.BaseStream, Ring.SequentialImageIntensities[n]); break;
                    case 3: ReadPixels<uint>(br.BaseStream, Ring.SequentialImageIntensities[n]); break;
                }
                Ring.SequentialImageNames.Add(n.ToString("0000"));
                n++;
                //100GBを超えたら読み込み終了
                if (Ring.SequentialImageIntensities.Count * (long)Ring.SequentialImageIntensities[0].Length * 8 > 100000000000)
                    break;
            }

            Ring.BitsPerPixels = fileType switch { 0 => 8, 2 => 16, 3 => 32, _ => 0 };// (260715Ch) 実際に読み取った ITEX fileType を反映する
            Ring.Intensity = [.. Ring.SequentialImageIntensities[0]];
            Ring.ImageType = Ring.ImageTypeEnum.ITEX;

            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    #endregion

    #region ADSC

    public static bool ADSC(string str)
    {
        StringBuilder sb = new() { Capacity = 100000 };
        try
        {
            //BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));
            using BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更 (F8): 例外時もファイルを閉じる

            //ヘッダ部分読み込み { から }までを読み込む
            br.BaseStream.Position = 2;

            //260712Cl 末尾判定を毎回 sb.ToString().EndsWith (O(N²) 割り当て) から直近文字の比較に (意味は同一)
            char c;
            do
            {
                c = br.ReadChar();
                sb.Append(c);
            } while (c != '}');

            var tags = new Dictionary<string, string>();
            foreach (var tag in sb.ToString().Split([';', '\n'], StringSplitOptions.RemoveEmptyEntries))
            {
                var temp = tag.Split('='); //260712Cl 分割済みの temp を再利用 (Split を3回→1回、char オーバーロードで区切り配列も不要)
                if (temp.Length == 2)
                    tags.Add(temp[0], temp[1]);
            }

            int imageWidth = Convert.ToInt32(tags["SIZE1"]);
            int imageHeight = Convert.ToInt32(tags["SIZE2"]);
            //261111Cl 追加 (作者承認・挙動が変わる): BYTE_ORDER の値が big_endian (大小無視) のときだけビッグエンディアンで読む。無い・認識できない値は従来どおりリトルエンディアン
            bool bigEndian = tags.TryGetValue("BYTE_ORDER", out var byteOrder) && byteOrder.Trim().Equals("big_endian", StringComparison.OrdinalIgnoreCase);

            br.BaseStream.Position = Convert.ToInt32(tags["HEADER_BYTES"]);

            Ring.Comments =
                "Date: " + tags["DATE"] + "\r\n" +
                "Time: " + tags["TIME"] + "\r\n" +
                "PixelSize: " + tags["PIXEL_SIZE"] + "\r\n" +
                "BIN: " + tags["BIN"] + "\r\n" +
                "Center: " + tags["BEAM_CENTER_X"] + "," + tags["BEAM_CENTER_Y"] + "\r\n";
            Ring.SrcImgSize = new Size(imageWidth, imageHeight);

            //イメージデータ読みこみ
            int length = imageWidth * imageHeight;

            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];
            //int n = 0;
            //for (int y = 0; y < imageHeight; y++)
            //    for (int x = 0; x < imageWidth; x++)
            //        Ring.Intensity[n++] = ((uint)(br.ReadByte() + br.ReadByte() * 256));
            //ReadPixels<ushort>(br.BaseStream, Ring.Intensity.AsSpan(0, length));// 261111Cl 変更: リトルエンディアンの 16bit (下位 + 上位 * 256 と同じ) を一括で読む
            ReadPixels<ushort>(br.BaseStream, Ring.Intensity.AsSpan(0, length), bigEndian: bigEndian);// 261111Cl 変更: BYTE_ORDER に従う (little_endian なら従来と同じ)

            Ring.BitsPerPixels = 16;
            Ring.ImageType = Ring.ImageTypeEnum.ADSC;

            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region RAXIS4

    public static bool Raxis4(string str, uint[]? convertTable = null)
    {
        try
        {
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更 (T22): 開き直しをやめたので using にする (例外時もファイルを閉じる)

            //ヘッダ部分読み込み
            Ring.Comments = "";
            br.BaseStream.Position = 0;
            Ring.Comments += new string(br.ReadChars(10));//Device
            br.BaseStream.Position = 10;
            Ring.Comments += "\r\n" + new string(br.ReadChars(10));//Version
            br.BaseStream.Position = 20;
            Ring.Comments += "\r\n" + new string(br.ReadChars(20));//Sample
            br.BaseStream.Position = 92;
            Ring.Comments += "\r\n" + new string(br.ReadChars(80));//Comment
            br.BaseStream.Position = 256;
            Ring.Comments += "\r\n" + new string(br.ReadChars(12));//Date
            br.BaseStream.Position = 268;
            Ring.Comments += "\r\n" + new string(br.ReadChars(20));//Operator
            br.BaseStream.Position = 288;
            Ring.Comments += "\r\n" + new string(br.ReadChars(4));//Target
            var wl = convertToSingle(br);//Wavelength (A)
            br.ReadBytes(48);
            var camera_len = br.ReadSingle();//Camera length (mm)
            br.ReadBytes(420);
            var num_x_pixs = convertToInt(br);//Number of pixel X
            var num_y_pixs = convertToInt(br);//Number of pixel Y
            var x_pix_size = convertToSingle(br);//Pixel size  X (mm)
            var y_pix_size = convertToSingle(br);//Pixel size  Y (mm)
            var rec_len = convertToInt(br);//Record length
            var num_recs = convertToInt(br);//Number of record
            br.ReadBytes(8);
            var hilo = convertToSingle(br); //Hi/Lo 最上位ビットが1のときは最上位ビットを0にしてhiloをかけるらしい。
            br.ReadBytes(18);
            var ip_type = new string(br.ReadChars(10));//IP type

            Ring.SrcImgSize = new Size(num_x_pixs, num_y_pixs);

            if (convertTable == null || convertTable.Length != 65536)
            {
                convertTable = new uint[65536];
                for (uint i = 0; i < 65536; i++)
                    if (i > 0x7fff)
                        convertTable[i] = (uint)((i & 0x7fff) * hilo);
                    else
                        convertTable[i] = i;
            }

            //イメージデータ読みこみ
            var length = num_x_pixs * num_y_pixs;

            #region 261111Cl 変更前: ファイルを開き直して読み飛ばし、1 画素ずつ読んでから上下反転していた
            //SetBytePosition(str, ref br, num_x_pixs * 2);
            //
            //if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
            //    Ring.Intensity = new double[length];
            //int n = 0;
            //for (int y = 0; y < num_y_pixs; y++)
            //    for (int x = 0; x < num_x_pixs; x++)
            //        Ring.Intensity[n++] = convertTable[(ushort)(256 * br.ReadByte() + br.ReadByte())];
            ////画像を上下反転させるための処理
            //for (int y = 0; y < num_y_pixs / 2; y++)
            //    for (int x = 0; x < num_x_pixs; x++)
            //    {
            //        (Ring.Intensity[(num_y_pixs - y - 1) * num_x_pixs + x], Ring.Intensity[y * num_x_pixs + x])
            //            = (Ring.Intensity[y * num_x_pixs + x], Ring.Intensity[(num_y_pixs - y - 1) * num_x_pixs + x]);
            //    }
            #endregion
            //261111Cl 変更 (T22): 画像データはヘッダ 1 レコード (num_x_pixs * 2 バイト) の後から。開き直さず Position を合わせる。
            //  各行 (ビッグエンディアン 16bit → 変換表) を、上下反転した後の行の位置へ直接読み込む (行の入れ替えと同じ結果)
            br.BaseStream.Position = num_x_pixs * 2;

            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];
            var table = new double[65536];
            for (int i = 0; i < table.Length; i++)
                table[i] = convertTable[i];
            for (int y = 0; y < num_y_pixs; y++)
                ReadPixels<ushort>(br.BaseStream, Ring.Intensity.AsSpan((num_y_pixs - y - 1) * num_x_pixs, num_x_pixs), bigEndian: true, table: table);

            Ring.BitsPerPixels = 16;

            if (str.EndsWith("img"))
                Ring.ImageType = Ring.ImageTypeEnum.Rigaku_RAxis_V;
            else if (str.EndsWith("osc"))
                Ring.ImageType = Ring.ImageTypeEnum.Rigaku_RAxis_IV_Osc;
            else
                Ring.ImageType = Ring.ImageTypeEnum.Rigaku_RAxis_IV;

            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    #endregion

    #region Unrolled image from Rigaku RINT-RAPID II
    public static bool RintRapid2Unroll(string str, uint[]? convertTable = null)
    {
        try
        {
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read)); //260712Cl using化 (旧: Close が無く読込のたびにハンドルリーク)

            //ヘッダ部分読み込み
            Ring.Comments = "";
            br.BaseStream.Position = 0;
            string headerText = new(br.ReadChars(17408)); // HEADER_BYTES 分読み取る
            //260317Cl 変更: Regex.Match → GeneratedRegex
            // 261230Cl 変更前
            //Match matchMemo = RxMemo().Match(headerText); // Device
            //Ring.Comments += "\r\n" + matchMemo.Groups[1].Value;
            //Match matchVersion = RxDtrekVersion().Match(headerText); // Version
            //Ring.Comments += "\r\n" + matchVersion.Groups[1].Value;
            //Match matchSample = RxSampleName().Match(headerText); // Sample
            //Ring.Comments += "\r\n" + matchSample.Groups[1].Value;
            //Match matchDate = RxCreateDate().Match(headerText); // Date
            //Ring.Comments += "\r\n" + matchDate.Groups[1].Value;
            //Match matchOperator = RxOperatorName().Match(headerText); // Operator
            //Ring.Comments += "\r\n" + matchOperator.Groups[1].Value;
            //Match matchTarget = RxSourceTarget().Match(headerText); // Target
            //Ring.Comments += "\r\n" + matchTarget.Groups[1].Value;
            foreach (var rx in (Regex[])[RxMemo(), RxDtrekVersion(), RxSampleName(), RxCreateDate(), RxOperatorName(), RxSourceTarget()]) // 261230Cl 変更: Device, Version, Sample, Date, Operator, Target の順
                Ring.Comments += "\r\n" + rx.Match(headerText).Groups[1].Value;

            Match matchSize1 = RxSize1().Match(headerText);
            Match matchSize2 = RxSize2().Match(headerText);

            int num_x_pixs = int.Parse(matchSize1.Groups[1].Value); // Number of pixel X
            int num_y_pixs = int.Parse(matchSize2.Groups[1].Value); // Number of pixel Y
            Ring.SrcImgSize = new Size(num_x_pixs, num_y_pixs);

            //イメージデータ読みこみ
            br.BaseStream.Position = 17408; // HEADER_BYTES 分読み取った後の位置にセット
            int length = num_x_pixs * num_y_pixs;

            //260712Cl バグ修正: Ring.Intensity のサイズ確認・再確保が無く、起動後初回や前回より大きい画像で IndexOutOfRange→読込失敗していた。
            //         他の全リーダーと同様にサイズガードを追加。あわせて恒等 convertTable (256KB, i→i) を廃止し直接代入。
            //旧: convertTable = new uint[65536]; for (uint i = 0; i < 65536; i++) convertTable[i] = i;
            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];

            // ヘッダ部分にData_type = unsigned short int;と書かれていた。
            //for (int i = 0; i < length; i++)
            //    Ring.Intensity[i] = br.ReadUInt16();
            ReadPixels<ushort>(br.BaseStream, Ring.Intensity.AsSpan(0, length));// 261111Cl 変更: 一括で読む

            // 261231Cl 追加 (2 行。作者の決定): 以前は設定せず、直前に読んだ画像の種類とビット数が残っていた
            Ring.BitsPerPixels = 16;
            Ring.ImageType = Ring.ImageTypeEnum.Rigaku_RINT_RAPID_II;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    #endregion

    #region Bruker CCD


    public static bool Brucker(string str)
    {
        try
        {
            //BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));
            using BinaryReader br = new(new FileStream(str, FileMode.Open, FileAccess.Read));// 261111Cl 変更 (F8): 例外時もファイルを閉じる
            Ring.Comments = "";
            //ヘッダ部分読み込み
            #region 261111Cl 変更前: ヘッダを UTF-8 の文字として読んでいた (非 ASCII のバイトで文字数とバイト数がずれ、以降の項目がずれる)
            //br.ReadBytes(8); var format = new string(br.ReadChars(72));
            //br.ReadBytes(8); var version = new string(br.ReadChars(72));
            //br.ReadBytes(8); var hdrblks = new string(br.ReadChars(72));
            //br.ReadBytes(8); var type = new string(br.ReadChars(72));
            //br.ReadBytes(8); var site = new string(br.ReadChars(72));
            //br.ReadBytes(8); var model = new string(br.ReadChars(72));
            //br.ReadBytes(8); var user = new string(br.ReadChars(72));
            //br.ReadBytes(8); var sample = new string(br.ReadChars(72));
            //br.ReadBytes(8); var setname = new string(br.ReadChars(72));
            //br.ReadBytes(8); var run = new string(br.ReadChars(72));
            //br.ReadBytes(8); var sampnum = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title1 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title2 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title3 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title4 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title5 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title6 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title7 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var title8 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var ncounts = new string(br.ReadChars(72));
            //br.ReadBytes(8); var noverfl = new string(br.ReadChars(72));
            //br.ReadBytes(8); var minimum = new string(br.ReadChars(72));
            //br.ReadBytes(8); var maximum = new string(br.ReadChars(72));
            //br.ReadBytes(8); var nontime = new string(br.ReadChars(72));
            //br.ReadBytes(8); var nlate = new string(br.ReadChars(72));
            //br.ReadBytes(8); var filename = new string(br.ReadChars(72));
            //br.ReadBytes(8); var created = new string(br.ReadChars(72));
            //br.ReadBytes(8); var cumulat = new string(br.ReadChars(72));
            //br.ReadBytes(8); var elapsdr = new string(br.ReadChars(72));
            //br.ReadBytes(8); var elapsda = new string(br.ReadChars(72));
            //br.ReadBytes(8); var oscilla = new string(br.ReadChars(72));
            //br.ReadBytes(8); var nsteps = new string(br.ReadChars(72));
            //br.ReadBytes(8); var range = new string(br.ReadChars(72));
            //br.ReadBytes(8); var start = new string(br.ReadChars(72));
            //br.ReadBytes(8); var increme = new string(br.ReadChars(72));
            //br.ReadBytes(8); var number = new string(br.ReadChars(72));
            //br.ReadBytes(8); var nframes = new string(br.ReadChars(72));
            //br.ReadBytes(8); var angle = new string(br.ReadChars(72));
            //br.ReadBytes(8); var nover64 = new string(br.ReadChars(72));
            //br.ReadBytes(8); var npixelb = Convert.ToInt32(new string(br.ReadChars(72)));
            //br.ReadBytes(8); var nrows = Convert.ToInt32(new string(br.ReadChars(72)));
            //br.ReadBytes(8); var ncols = Convert.ToInt32(new string(br.ReadChars(72)));
            #endregion
            //261111Cl 変更: ヘッダの文字列はバイト列を読んで 1 バイト = 1 文字 (Latin1) にする
            string readText(int n) => Encoding.Latin1.GetString(br.ReadBytes(n));
            br.ReadBytes(8); var format = readText(72);
            br.ReadBytes(8); var version = readText(72);
            br.ReadBytes(8); var hdrblks = readText(72);
            br.ReadBytes(8); var type = readText(72);
            br.ReadBytes(8); var site = readText(72);
            br.ReadBytes(8); var model = readText(72);
            br.ReadBytes(8); var user = readText(72);
            br.ReadBytes(8); var sample = readText(72);
            br.ReadBytes(8); var setname = readText(72);
            br.ReadBytes(8); var run = readText(72);
            br.ReadBytes(8); var sampnum = readText(72);
            br.ReadBytes(8); var title1 = readText(72);
            br.ReadBytes(8); var title2 = readText(72);
            br.ReadBytes(8); var title3 = readText(72);
            br.ReadBytes(8); var title4 = readText(72);
            br.ReadBytes(8); var title5 = readText(72);
            br.ReadBytes(8); var title6 = readText(72);
            br.ReadBytes(8); var title7 = readText(72);
            br.ReadBytes(8); var title8 = readText(72);
            br.ReadBytes(8); var ncounts = readText(72);
            br.ReadBytes(8); var noverfl = readText(72);
            br.ReadBytes(8); var minimum = readText(72);
            br.ReadBytes(8); var maximum = readText(72);
            br.ReadBytes(8); var nontime = readText(72);
            br.ReadBytes(8); var nlate = readText(72);
            br.ReadBytes(8); var filename = readText(72);
            br.ReadBytes(8); var created = readText(72);
            br.ReadBytes(8); var cumulat = readText(72);
            br.ReadBytes(8); var elapsdr = readText(72);
            br.ReadBytes(8); var elapsda = readText(72);
            br.ReadBytes(8); var oscilla = readText(72);
            br.ReadBytes(8); var nsteps = readText(72);
            br.ReadBytes(8); var range = readText(72);
            br.ReadBytes(8); var start = readText(72);
            br.ReadBytes(8); var increme = readText(72);
            br.ReadBytes(8); var number = readText(72);
            br.ReadBytes(8); var nframes = readText(72);
            br.ReadBytes(8); var angle = readText(72);
            br.ReadBytes(8); var nover64 = readText(72);
            br.ReadBytes(8); var npixelb = Convert.ToInt32(readText(72));
            br.ReadBytes(8); var nrows = Convert.ToInt32(readText(72));
            br.ReadBytes(8); var ncols = Convert.ToInt32(readText(72));
            br.ReadBytes(7680 - 42 * 80);

            Ring.SrcImgSize = new Size(ncols, nrows);

            //261111Cl 変更 (T24): 恒等変換 (i → i) の表 uint[65536] は不要なので作らない
            //var convertTable = new uint[65536];
            //for (uint i = 0; i < 65536; i++)
            //    convertTable[i] = i;

            int length = ncols * nrows;
            Ring.Intensity = new double[length];
            //イメージデータ読みこみ
            //if (npixelb == 1)
            //    for (int i = 0; i < length; i++)
            //        Ring.Intensity[i] = convertTable[br.ReadByte()];
            //else if (npixelb == 2)
            //    for (int i = 0; i < length; i++)
            //        Ring.Intensity[i] = convertTable[(ushort)(br.ReadByte() + 256 * br.ReadByte())];
            //261111Cl 変更: 一括で読む (2 バイトはリトルエンディアン: 下位 + 256 * 上位 と同じ)
            if (npixelb == 1)
                ReadPixels<byte>(br.BaseStream, Ring.Intensity);
            else if (npixelb == 2)
                ReadPixels<ushort>(br.BaseStream, Ring.Intensity);
            else
            {
                br.Close();
                return false;
            }

            Ring.BitsPerPixels = 16;

            Ring.ImageType = Ring.ImageTypeEnum.Brucker_CCD;
            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region IPF
    public static bool Ipf(string str)
    {
        try
        {
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read)) /* 260718Cl: 読取専用処理につき ReadWrite→Read (書込ロック不要・読み取り専用ファイルも開ける) */;
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read)) /* 260718Cl: 読取専用処理につき ReadWrite→Read (書込ロック不要・読み取り専用ファイルも開ける) */;// 261111Cl 変更 (F8): 例外時もファイルを閉じる
            Ring.SrcImgSize = new Size(8000, 4000);
            Ring.Intensity = new double[Ring.SrcImgSize.Width * Ring.SrcImgSize.Height];

            //uint[] convertTable = new uint[65536];
            //261111Cl 変更: 変換表は double で持つ (値は uint で計算してから double にするので従来と同じ)
            var convertTable = new double[65536];
            for (uint i = 0; i < 65536; i++)
            {
                if ((i & 0x8000) != 0)
                    convertTable[i] = ((0xffff ^ i) << 8);
                else
                    convertTable[i] = i;
            }
            //イメージデータ読みこみ
            //for (int i = 0; i < Ring.SrcImgSize.Width * Ring.SrcImgSize.Height; i++)
            //    Ring.Intensity[i] = convertTable[(ushort)(256 * br.ReadByte() + br.ReadByte())];
            ReadPixels<ushort>(br.BaseStream, Ring.Intensity, bigEndian: true, table: convertTable);// 261111Cl 変更: ビッグエンディアン 16bit を一括で読み、変換表を通す

            Ring.BitsPerPixels = 16;

            Ring.ImageType = Ring.ImageTypeEnum.Unknown;

            br.Close();
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region General Image
    public static bool GeneralImage(string str)
    {
        //260712Cl Image.FromFile は Dispose まで元ファイルをロックし続ける GDI+ の既知挙動。読込後にファイルを削除/上書きできない実害があったため、
        //         loaded を using で確実に解放し、Clone/new Bitmap の中間 Bitmap もリークしないよう try/finally で破棄する。
        Bitmap? loaded = null;
        try
        {
            loaded = (Bitmap)Image.FromFile(str);
            var bitmap = loaded;
            try
            {
                if (bitmap.PixelFormat != PixelFormat.Format24bppRgb)
                {
                    if (bitmap.PixelFormat == PixelFormat.Format32bppArgb)
                        bitmap = bitmap.Clone(new Rectangle(0, 0, bitmap.Width, bitmap.Height), PixelFormat.Format24bppRgb);
                    else
                    {
                        using var tmp = new Bitmap(bitmap);
                        bitmap = tmp.Clone(new Rectangle(0, 0, tmp.Width, tmp.Height), PixelFormat.Format24bppRgb);
                    }
                }

                Ring.SrcImgSize = new Size(bitmap.Width, bitmap.Height);

                //Ring.Intensity = new uint[bitmap.Width * bitmap.Height];
                Ring.BitsPerPixels = 8;

                //イメージデータ読みこみ
                //Byte[] src = BitmapConverter.ToByteGray(bitmap); //260712Cl 冗長な (Bitmap) キャスト除去
                //Ring.Intensity = new double[bitmap.Width * bitmap.Height];
                //int n = 0;
                ////for (int h = bitmap.Height - 1; h >= 0; h--)
                //for (int h = 0; h < bitmap.Height; h++)
                //    for (int w = 0; w < bitmap.Width; w++)
                //        Ring.Intensity[n++] = src[bitmap.Width * h + w];
                //261111Cl 変更 (T30): 画素全体の byte[] と灰色の byte[] を経由せず、LockBits した各行から灰色を Ring.Intensity へ直接書く。
                //  ここでの bitmap は必ず 24bppRgb。灰色の式は BitmapConverter.ToByteGray と同じ (byte)((B + G + R) / 3.0)
                var rect = new Rectangle(0, 0, bitmap.Width, bitmap.Height);
                var bmpData = bitmap.LockBits(rect, ImageLockMode.ReadOnly, bitmap.PixelFormat);
                try
                {
                    int width = bitmap.Width, height = bitmap.Height;
                    var intensity = GC.AllocateUninitializedArray<double>(width * height);
                    unsafe
                    {
                        for (int h = 0, n = 0; h < height; h++)
                        {
                            var row = new ReadOnlySpan<byte>((byte*)bmpData.Scan0 + (long)bmpData.Stride * h, width * 3);
                            for (int w = 0; w < width; w++, n++)
                                intensity[n] = (byte)((row[w * 3] + row[w * 3 + 1] + row[w * 3 + 2]) / 3.0);
                        }
                    }
                    Ring.Intensity = intensity;
                }
                finally { bitmap.UnlockBits(bmpData); }

                Ring.ImageType = Ring.ImageTypeEnum.Unknown;
            }
            finally { if (!ReferenceEquals(bitmap, loaded)) bitmap.Dispose(); } //変換で新規生成した中間 Bitmap を破棄
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        finally { loaded?.Dispose(); } //元ファイルのロックを解放
        return true;
    }
    #endregion

    #region BAS 2000/2500
    public static bool BAS2000or2500(string str, string[] inf)
    {
        try
        {
            #region BAS2000
            /*******************************************************************
                         inf file format for standard BAS2000
                            1 line: BAS_IMAGE_FILE (Magic string) not found in MACBAS
                            2 line: Original File Name
                            3 line: IP type                 "20*40" "20*25"
                            4 line: Main Raster Pixel Size  "100" "200"
                            5 line: Sub Raster Pixel Size   "100" "200"
                            6 line: Bits of a pixel         "8" "10"
                            7 line: Pixels of Main Raster   "1024" "2048"
                            8 line: Pixels of Sub Raster    "1280" "2560" "2048" "4096"
                            9 line: Sensitivity             "400" "1000" "4000" "10000"
                           10 line: Latitude                "1.0" "2.0" "3.0" "4.0"
                           11 line: Date
                           12 line:
                           13 line:
                           14 line:
                           15 line: Comment
                        ********************************************************************/
            /*  read parameters  */
            //string image_type = "";
            //if (inf[3].IndexOf("20*40") == -1 && inf[3].IndexOf("20*40") == -1)
            //    image_type = "BAS2500";
            //else if (inf[3].IndexOf("100") == -1 && inf[3].IndexOf("200") == -1)
            //    image_type = "BAS2500";
            double pixelSizeX = Convert.ToDouble(inf[3]) / 1000;

            //if (inf[4].IndexOf("100") == -1 && inf[4].IndexOf("200") == -1)
            //    image_type = "BAS2500";
            //double pixelSizeY = Convert.ToDouble(inf[4]) / 1000;

            int bitsPerPixel = Convert.ToInt16(inf[5]);
            //if (bitsPerPixel > 10)
            //    image_type = "BAS2500";

            int numPixelX = Convert.ToInt16(inf[6]);
            int numPixelY = Convert.ToInt16(inf[7]);

            int sensitivity = Convert.ToInt16(inf[8]);
            //if ((sensitivity != 400) && (sensitivity != 1000) && (sensitivity != 4000) && (sensitivity != 10000))
            //    image_type = "BAS2500";

            double latitude = Convert.ToDouble(inf[9]);
            //if ((latitude != 1.0) && (latitude != 2.0) && (latitude != 3.0) && (latitude != 4.0))
            //    image_type = "BAS2500";

            string date = inf[10];
            string comment = inf[14];

            Ring.SrcImgSize = new Size(numPixelX, numPixelY);
            int length = Ring.SrcImgSize.Width * Ring.SrcImgSize.Height;
            //イメージデータ読みこみ
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read)) /* 260718Cl: 読取専用処理につき ReadWrite→Read (書込ロック不要・読み取り専用ファイルも開ける) */;
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read)) /* 260718Cl: 読取専用処理につき ReadWrite→Read (書込ロック不要・読み取り専用ファイルも開ける) */;// 261111Cl 変更 (F8): 例外時もファイルを閉じる

            // var x = latitude / Math.Pow(2, bitsPerPixel);
            var x = Math.ScaleB(latitude, -bitsPerPixel);
            //uint[] convertTable = new uint[65536];

            var convertTable = new double[65536];
            // int maxLevel = (int)Math.Pow(2, bitsPerPixel);
            int maxLevel = 1 << bitsPerPixel;
            double maxIntensity = Math.Pow(10, maxLevel * x) - 1;

            //double maxValue = Math.Pow(10, Math.Pow(2, bitsPerPixel) * x);

            for (int i = 0; i < 65536; i++)
                if (i < maxLevel)
                    convertTable[i] = Math.Pow(10, i * x) - 1;
                else
                    convertTable[i] = maxIntensity;

            Ring.Intensity = new double[length];

            //if (bitsPerPixel > 8)
            //    for (int i = 0; i < length; i++)
            //        Ring.Intensity[i] = convertTable[(ushort)(256 * br.ReadByte() + br.ReadByte())];
            ////  Ring.Intensity.Add((uint)(256 * br.ReadByte() + br.ReadByte())) ;
            //else
            //    for (int i = 0; i < length; i++)
            //        Ring.Intensity[i] = convertTable[br.ReadByte()];
            //261111Cl 変更: 一括で読み、変換表を通す (8bit を超えるときはビッグエンディアン 16bit)
            if (bitsPerPixel > 8)
                ReadPixels<ushort>(br.BaseStream, Ring.Intensity, bigEndian: true, table: convertTable);
            else
                ReadPixels<byte>(br.BaseStream, Ring.Intensity, table: convertTable);
            //Ring.Scale = 1 *maxValue / uint.MaxValue;

            br.Close();

            Ring.BitsPerPixels = 16;
            if (bitsPerPixel < 16)
                Ring.ImageType = Ring.ImageTypeEnum.Fuji_BAS2000;
            else
                Ring.ImageType = Ring.ImageTypeEnum.Fuji_BAS2500;

            Ring.Comments = "Latitude: " + latitude.ToString() + "\r\nBits/Pixel: " + bitsPerPixel.ToString() + "\r\nSensitivity: " + sensitivity.ToString();
        }
        catch (Exception e) { MessageBox.Show(e.Message); return false; }

        return true;
        #endregion
    }
    #endregion

    #region Fuji FDL
    public static bool FujiFDL(string str)
    {
        try
        {
            //var reader = new StreamReader(str[..^3] + "tem");// (260715Ch) 旧: 正常終了・例外のどちらでもテンプレートファイルを解放しない
            // 261230Cl 変更前
            //using var reader = new StreamReader(str[..^3] + "tem");// (260715Ch)
            //var strList = new List<string>();
            //string? tempstr;
            //while ((tempstr = reader.ReadLine()) != null)
            //    strList.Add(tempstr);
            List<string> strList = [.. File.ReadLines(str[..^3] + "tem")]; // 261230Cl 変更

            double pixelSizeX = Convert.ToDouble(strList[3]) / 1000.0;
            double pixelSizeY = Convert.ToDouble(strList[4]) / 1000.0;
            int bitsPerPixel = Convert.ToInt32(strList[5]);
            int numPixelX = Convert.ToInt32(strList[6]);
            int numPixelY = Convert.ToInt32(strList[7]);

            Ring.SrcImgSize = new Size(numPixelX, numPixelY);
            int length = Ring.SrcImgSize.Width * Ring.SrcImgSize.Height;
            //イメージデータ読みこみ
            //var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.ReadWrite));// (260715Ch) 旧: 解析例外時に画像ファイルを解放しない
            using var br = new BinaryReader(new FileStream(str, FileMode.Open, FileAccess.Read));// (260715Ch), 260718Cl: 読取専用処理につき ReadWrite→Read

            //var convertTable = new uint[65536];// 261111Cl 変更 (T24): 使っていない表なので作らない

            bool renew = Ring.Intensity.Length != length;//前回と同じサイズではないとき
            //int n = 0;
            if (renew)
                Ring.Intensity = new double[length];
            //for (int y = 0; y < numPixelX; y++)
            //    for (int x = 0; x < numPixelY; x++)
            //        Ring.Intensity[n++] = (ushort)(256 * br.ReadByte() + br.ReadByte());
            ReadPixels<ushort>(br.BaseStream, Ring.Intensity.AsSpan(0, numPixelX * numPixelY), bigEndian: true);// 261111Cl 変更: ビッグエンディアン 16bit を一括で読む (画素数は numPixelX * numPixelY = length)

            br.Close();

            Ring.BitsPerPixels = 16;
            Ring.ImageType = Ring.ImageTypeEnum.Fuji_FDL;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    #region TIFF
    public static bool Tiff(string str, bool? normarize = null)
    {
        try
        {
            var t = new Tiff.Loader(str);

            if (t.NumberOfFrames < 1)
                return false;
            if (t.IsGray == false)
            {
                t.IsGray = true;
                for (int j = 0; j < t.NumberOfFrames; j++)
                {
                    //t.Images[j].Value = [.. t.Images[j].ValueRed.Select(intValue => (double)intValue)];
                    //261111Cl 変更 (T9): LINQ をやめ、赤の値を double 配列へ直接変換する
                    var red = t.Images[j].ValueRed!;
                    var green = t.Images[j].ValueGreen!; // 261112Cl 追加
                    var blue = t.Images[j].ValueBlue!; // 261112Cl 追加
                    var value = GC.AllocateUninitializedArray<double>(red.Length);
                    for (int i = 0; i < red.Length; i++)
                        //value[i] = red[i]; // 261112Cl 変更前: 赤だけを強度にしていた
                        // 261112Cl 変更: 輝度 (BT.601 の重み) にする。R = G = B の画素は値が変わらない
                        value[i] = red[i] == green[i] && green[i] == blue[i] ? red[i] : 0.299 * red[i] + 0.587 * green[i] + 0.114 * blue[i];
                    t.Images[j].Value = value;
                }
            }
            Ring.Comments = "";
            Ring.SrcImgSize = new Size(t.ImageWidth, t.ImageLength);

            Ring.SequentialImageIntensities = new List<double[]>(t.NumberOfFrames);
            Ring.SequentialImageEnergy = new List<double>(t.NumberOfFrames);
            Ring.SequentialImageNames = new List<string>(t.NumberOfFrames);
            Ring.SequentialImagePulsePower = new List<double>(t.NumberOfFrames);

            for (int j = 0; j < t.NumberOfFrames; j++)
            {
                Ring.SequentialImageIntensities.Add([]);
                if (t.Images[j].Value != null)
                    //Ring.SequentialImageIntensities[j] = [.. t.Images[j].Value];
                    Ring.SequentialImageIntensities[j] = t.Images[j].Value!;// 261111Cl 変更 (T9): t はローカルで、各フレームの配列は別々に確保されているので複製せずに受け取る

                //hdfファイルに埋め込まれた情報の処理
                //if (!double.IsNaN(t.Images[j].XrayEnergy)) // 261124Cl 変更前 (値のあるフレームだけを詰めて入れていたので、欠けがあるとフレーム番号と添字がずれた)
                //    Ring.SequentialImageEnergy.Add(t.Images[j].XrayEnergy);
                //if (!double.IsNaN(t.Images[j].PulsePower))
                //    Ring.SequentialImagePulsePower.Add(t.Images[j].PulsePower);
                // 261124Cl 修正 (所見 8): フレームごとに入れ、欠けは NaN で埋めて添字をフレーム番号に揃える (どのフレームにも無いときは下で空にする)
                Ring.SequentialImageEnergy.Add(t.Images[j].XrayEnergy);
                Ring.SequentialImagePulsePower.Add(t.Images[j].PulsePower);

                if (t.Images[j].Name.Length == 0)
                    Ring.SequentialImageNames.Add(j.ToString("000"));
                else
                    Ring.SequentialImageNames.Add(t.Images[j].Name);
            }

            // 261124Cl 所見 8: どのフレームにも値が無ければ従来どおり空のリストにする (アプリは Count が枚数と同じかで使うかを決める)。
            //          X 線のエネルギーは全フレームに揃っているときだけ残す (一部だけだと NaN の波長が使われかねない。旧も枚数が合わず使われなかった)
            if (Ring.SequentialImageEnergy.Any(double.IsNaN))
                Ring.SequentialImageEnergy.Clear();
            if (Ring.SequentialImagePulsePower.All(double.IsNaN))
                Ring.SequentialImagePulsePower.Clear();
            // 261124Cl 作者決定 11-24: パルス強度が欠けた (NaN・0 以下) フレームが 1 枚でもあれば正規化しない (フレームごとに尺度が混ざるのを避ける)。そのことを知らせる
            bool pulsePowerComplete = Ring.SequentialImagePulsePower.Count != 0 && Ring.SequentialImagePulsePower.All(p => p > 0);
            if (Ring.SequentialImagePulsePower.Count != 0 && !pulsePowerComplete)
            {
                if (normarize != false)
                    MessageBox.Show("Some images in this file have no pulse power. The intensities are not normalized by pulse power.", "read file option", MessageBoxButtons.OK, MessageBoxIcon.Information);
                normarize = false;
            }

            //hdfだった場合のノーマライズ処理
            //if (Ring.SequentialImagePulsePower.Count != 0 && normarize == null) // 261124Cl 変更前
            if (pulsePowerComplete && normarize == null)
                normarize = MessageBox.Show("This file contains pulse power in each image. Normarize intensities by pulse power?", "read file option", MessageBoxButtons.YesNo) == DialogResult.Yes;

            for (int j = 0; j < t.NumberOfFrames; j++)
            {
                //if (normarize == true && Ring.SequentialImagePulsePower[j] > 0) // 261124Cl 変更前
                if (normarize == true && pulsePowerComplete) // 261124Cl 全フレームに正の値があるときだけ
                {
                    //Ring.SequentialImageIntensities[j] = [.. Ring.SequentialImageIntensities[j].Select(d => d / Ring.SequentialImagePulsePower[j] / 10000)];
                    //261111Cl 変更 (T9): 上で受け取った配列 (このフレーム専用) をその場で正規化する。式 d / P / 10000 は同じ
                    var frame = Ring.SequentialImageIntensities[j];
                    var p = Ring.SequentialImagePulsePower[j];
                    for (int i = 0; i < frame.Length; i++)
                        frame[i] = frame[i] / p / 10000;
                }
            }
            Ring.PulsePowerNormarized = normarize == true;

            Ring.Intensity = [.. Ring.SequentialImageIntensities[0]];//複製のまま (Ring.Intensity は後で書き換えられることがあるので、フレーム 0 と共有しない)

            //Ring.BitsPerPixels = t.BitsPerSampleGray;
            Ring.ImageType = Ring.ImageTypeEnum.Tiff;

            //TIA経由のTiffファイルだった時
            if (t.Images.Count > 0)
                Ring.TIA_PixelSize = t.Images[0].TIA_PixelSizeX;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }
    #endregion

    public static IPAImage IPAImageGenerator(double[] data, int width, int height, PointD center, double resolution, double cameralength, WaveProperty waveProperty)
    {
        IPAImage ipa = new()
        {
            IntensityDouble = data,
            Width = width,
            Height = height,
            Center = center,
            Resolution = resolution,
            CameraLength = cameralength,
            WaveProperty = waveProperty
        };

        return ipa;
    }

    public static void IPAImageWriter(string fileName, double[] data, double resolution, Size size, PointD center, double cameralength, WaveProperty waveProperty)
    {
        var ipa = IPAImageGenerator(data, size.Width, size.Height, center, resolution, cameralength, waveProperty);
        var serializer = new XmlSerializer(typeof(IPAImage));
        using var fs = new FileStream(fileName, FileMode.Create);
        serializer.Serialize(fs, ipa);//シリアル化し、XML ファイルに保存する (261230Cl 訂正)
        fs.Close();
    }

    public static bool IPA(string fileName)
    {
        try
        {
            IPAImage ipa = GetIPA_Object(fileName);
            Ring.SrcImgSize = new Size(ipa.Width, ipa.Height);
            //イメージデータ読みこみ
            int length = ipa.Version == 0.0 ? ipa.Intensity.Length : ipa.IntensityDouble.Length;
            
            if (Ring.Intensity.Length != length)//前回と同じサイズではないとき
                Ring.Intensity = new double[length];

            //260712Cl 評価順依存の難読コード (Ring.Intensity[i] = ipa.Intensity[i++]) を解消。Version はループ不変なので分岐をループ外へ、else は Array.Copy に
            if (ipa.Version == 0.0)
                for (int i = 0; i < length; i++)
                    Ring.Intensity[i] = ipa.Intensity[i] * ipa.Scale;
            else
                Array.Copy(ipa.IntensityDouble, Ring.Intensity, length);

            Ring.ImageType = Ring.ImageTypeEnum.IPAImage;
            Ring.BitsPerPixels = 16;
            Ring.IP ??= new IntegralProperty();
            Ring.IP.FilmDistance = ipa.CameraLength;
            Ring.IP.PixSizeX = Ring.IP.PixSizeY = ipa.Resolution;
            Ring.IP.CenterX = ipa.Center.X;
            Ring.IP.CenterY = ipa.Center.Y;
            Ring.IP.WaveProperty = ipa.WaveProperty;
        }
        catch (Exception e)
        {
            MessageBox.Show(e.Message);
            return false;
        }
        return true;
    }

    public static IPAImage GetIPA_Object(string fileName)
    {
        var serializer = new XmlSerializer(typeof(IPAImage));
        //260712Cl using化 + FileAccess.Read (旧: Deserialize が例外時に fs が閉じられずファイルロック残留、書込権限も不要)
        using var fs = new FileStream(fileName, FileMode.Open, FileAccess.Read);
        return (IPAImage)serializer.Deserialize(fs)!;
    }

    [Serializable()]
    public class IPAImage
    {
        public double Version = 1.0;
        public uint[] Intensity;
        public double[] IntensityDouble;
        public double Scale;
        public int Width;
        public int Height;
        public PointD Center;
        public double Resolution;
        public WaveProperty WaveProperty;
        public double CameraLength;
        public double FilmBlur = 200;

        public IPAImage()
        {
            Intensity = [];
            IntensityDouble = [];
            Scale = 1;
            Width = 1;
            Height = 1;
            Center = new PointD(0, 0);
            Resolution = 1;
            WaveProperty = new WaveProperty(29, XrayLine.Ka);
            CameraLength = 1;
            FilmBlur = 200;
        }

        public IPAImage(double version, uint[] intensity, double[] intensityDouble, double scale, int width, int height, PointD center, double resolution, WaveProperty waveProperty, double cameraLength, double filmBlur)
        {
            Version = version;
            Intensity = intensity;
            IntensityDouble = intensityDouble;
            Scale = scale;
            Width = width;
            Height = height;
            Center = center;
            Resolution = resolution;
            WaveProperty = waveProperty;
            CameraLength = cameraLength;
            FilmBlur = filmBlur;
        }
        //  public uint[] ConvertTable = new uint[65536];
    }

    //260317Cl 追加: GeneratedRegex (RintRapid2Unroll用)
    [System.Text.RegularExpressions.GeneratedRegex(@"MEMO=([^;]+);")]
    private static partial Regex RxMemo();
    [System.Text.RegularExpressions.GeneratedRegex(@"DTREK_VERSION=([^;]+);")]
    private static partial Regex RxDtrekVersion();
    [System.Text.RegularExpressions.GeneratedRegex(@"SAMPLE_NAME=([^;]+);")]
    private static partial Regex RxSampleName();
    [System.Text.RegularExpressions.GeneratedRegex(@"RX_CREATE_DATE=([^;]+);")]
    private static partial Regex RxCreateDate();
    [System.Text.RegularExpressions.GeneratedRegex(@"OPERATOR_NAME=([^;]+);")]
    private static partial Regex RxOperatorName();
    [System.Text.RegularExpressions.GeneratedRegex(@"SOURCE_TARGET=([^;]+);")]
    private static partial Regex RxSourceTarget();
    [System.Text.RegularExpressions.GeneratedRegex(@"SIZE1=(\d+);")]
    private static partial Regex RxSize1();
    [System.Text.RegularExpressions.GeneratedRegex(@"SIZE2=(\d+);")]
    private static partial Regex RxSize2();
}
