// 261217Cl 変更: null 許容の注釈
using PureHDF;
using System;
using System.Collections.Generic;
using System.Data;
using System.Linq;
using System.Numerics;// 261111Cl 追加 (ToDouble の INumberBase)

namespace Crystallography;
//public class HDF// (260715Ch) 旧: OpenRead した NativeFile の所有権を保持・解放できなかった
public class HDF : IDisposable// (260715Ch)
{
    private readonly IDisposable file;// (260715Ch) H5DatasetAdv の遅延 Read が終わるまで NativeFile を保持する

    /// <summary>データ型が不明なときに使うダミークラス</summary>
    private class Unknown() { }

    /// <summary>IH5Datasetを使いやすくするため拡張したクラス (階層構造を把握するためにPathを追加した)</summary>
    public class H5DatasetAdv
    {
        private readonly IH5Dataset dataset;
        public string Path;
        public Type DataType;

        public H5DatasetAdv(IH5Dataset dataset, string path)
        {
            this.dataset = dataset;
            Path = path;
            DataType = Type.Class switch
            {
                H5DataTypeClass.String => typeof(string),
                H5DataTypeClass.VariableLength => typeof(string),
                H5DataTypeClass.FixedPoint => Type.Size switch
                {
                    1 => Type.FixedPoint.IsSigned ? typeof(sbyte) : typeof(byte),
                    2 => Type.FixedPoint.IsSigned ? typeof(short) : typeof(ushort),
                    4 => Type.FixedPoint.IsSigned ? typeof(int) : typeof(uint),
                    8 => Type.FixedPoint.IsSigned ? typeof(long) : typeof(ulong),
                    _ => typeof(Unknown),
                },
                H5DataTypeClass.FloatingPoint => Type.Size switch
                {
                    4 => typeof(float),
                    8 => typeof(double),
                    _ => typeof(Unknown),
                },
                _ => typeof(Unknown),
            };
        }

        public string Name => dataset.Name;

        /// <summary>Datasetの次元など</summary>
        public IH5Dataspace Space => dataset.Space;

        /// <summary>データセットのデータ型など</summary>
        public IH5DataType Type => dataset.Type;

        public T Read<T>() => dataset.Read<T>();

        /// <summary>データ読み込み (多次元配列の一部を読み込むときに使用)</summary>
        public T Read<T>(ulong[] starts, ulong[] blocks) => dataset.Read<T>(new PureHDF.Selections.HyperslabSelection(starts.Length, starts, blocks), null, null);

        /// <summary>
        /// データ読み込み (多次元配列の一部を読み込むときに使用)
        /// </summary>
        public T Read<T>(int[] starts, int[] blocks) => Read<T>([.. starts.Select(s => (ulong)s)], [.. blocks.Select(b => (ulong)b)]);


        #region 261111Cl 変更前: 20 の分岐がすべて [.. Read<T[]>().Select(e => (double)e)] (double でも無駄に複製していた)
        ///// <summary>数値配列(1次元)データを読み込み、double配列に変換して返す</summary>
        ///// <returns></returns>
        //public double[] ReadAsDoubleArray()
        //{
        //    if (DataType == typeof(sbyte))
        //        return [.. Read<sbyte[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(byte))
        //        return [.. Read<byte[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(short))
        //        return [.. Read<short[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(ushort))
        //        return [.. Read<ushort[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(int))
        //        return [.. Read<int[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(uint))
        //        return [.. Read<uint[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(long))
        //        return [.. Read<long[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(ulong))
        //        return [.. Read<ulong[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(float))
        //        return [.. Read<float[]>().Select(e => (double)e)];
        //    else if (DataType == typeof(double))
        //        return [.. Read<double[]>()];
        //    else
        //        return null;
        //}
        //
        ///// <summary>数値配列(2次元以上)データを読み込み、double配列(1次元)に変換して返す</summary>
        ///// <returns></returns>
        //public double[] ReadAsDoubleArray(ulong[] starts, ulong[] blocks)
        //{
        //    if (DataType == typeof(sbyte))
        //        return [.. Read<sbyte[]>(starts,blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(byte))
        //        return [.. Read<byte[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(short))
        //        return [.. Read<short[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(ushort))
        //        return [.. Read<ushort[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(int))
        //        return [.. Read<int[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(uint))
        //        return [.. Read<uint[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(long))
        //        return [.. Read<long[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(ulong))
        //        return [.. Read<ulong[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(float))
        //        return [.. Read<float[]>(starts, blocks).Select(e => (double)e)];
        //    else if (DataType == typeof(double))
        //        return [.. Read<double[]>(starts, blocks)];
        //    else
        //        return null;
        //}
        #endregion

        /// <summary>読み込んだ数値配列を double 配列へ変換する (値は (double)e のキャストと同じ)。double 配列は読み込んだものをそのまま返す。261111Cl 追加</summary>
        private static double[] ToDouble<T>(T[] s) where T : INumberBase<T>
        {
            if (s is double[] d)
                return d;
            var r = GC.AllocateUninitializedArray<double>(s.Length);
            for (int i = 0; i < s.Length; i++)
                r[i] = double.CreateTruncating(s[i]);
            return r;
        }

        /// <summary>数値配列(1次元)データを読み込み、double配列に変換して返す</summary>
        public double[]? ReadAsDoubleArray()// 261111Cl 変更: 変換を ToDouble に一本化
            => System.Type.GetTypeCode(DataType) switch // 261230Cl 変更: if の連なりを switch 式に
            {
                TypeCode.SByte => ToDouble(Read<sbyte[]>()),
                TypeCode.Byte => ToDouble(Read<byte[]>()),
                TypeCode.Int16 => ToDouble(Read<short[]>()),
                TypeCode.UInt16 => ToDouble(Read<ushort[]>()),
                TypeCode.Int32 => ToDouble(Read<int[]>()),
                TypeCode.UInt32 => ToDouble(Read<uint[]>()),
                TypeCode.Int64 => ToDouble(Read<long[]>()),
                TypeCode.UInt64 => ToDouble(Read<ulong[]>()),
                TypeCode.Single => ToDouble(Read<float[]>()),
                TypeCode.Double => Read<double[]>(),
                _ => null,
            };
        // 261230Cl 変更前
        //{
        //    if (DataType == typeof(sbyte))
        //        return ToDouble(Read<sbyte[]>());
        //    else if (DataType == typeof(byte))
        //        return ToDouble(Read<byte[]>());
        //    else if (DataType == typeof(short))
        //        return ToDouble(Read<short[]>());
        //    else if (DataType == typeof(ushort))
        //        return ToDouble(Read<ushort[]>());
        //    else if (DataType == typeof(int))
        //        return ToDouble(Read<int[]>());
        //    else if (DataType == typeof(uint))
        //        return ToDouble(Read<uint[]>());
        //    else if (DataType == typeof(long))
        //        return ToDouble(Read<long[]>());
        //    else if (DataType == typeof(ulong))
        //        return ToDouble(Read<ulong[]>());
        //    else if (DataType == typeof(float))
        //        return ToDouble(Read<float[]>());
        //    else if (DataType == typeof(double))
        //        return Read<double[]>();
        //    else
        //        return null;
        //}

        /// <summary>数値配列(2次元以上)データを読み込み、double配列(1次元)に変換して返す</summary>
        public double[]? ReadAsDoubleArray(ulong[] starts, ulong[] blocks)// 261111Cl 変更: 変換を ToDouble に一本化
            => System.Type.GetTypeCode(DataType) switch // 261230Cl 変更: if の連なりを switch 式に
            {
                TypeCode.SByte => ToDouble(Read<sbyte[]>(starts, blocks)),
                TypeCode.Byte => ToDouble(Read<byte[]>(starts, blocks)),
                TypeCode.Int16 => ToDouble(Read<short[]>(starts, blocks)),
                TypeCode.UInt16 => ToDouble(Read<ushort[]>(starts, blocks)),
                TypeCode.Int32 => ToDouble(Read<int[]>(starts, blocks)),
                TypeCode.UInt32 => ToDouble(Read<uint[]>(starts, blocks)),
                TypeCode.Int64 => ToDouble(Read<long[]>(starts, blocks)),
                TypeCode.UInt64 => ToDouble(Read<ulong[]>(starts, blocks)),
                TypeCode.Single => ToDouble(Read<float[]>(starts, blocks)),
                TypeCode.Double => Read<double[]>(starts, blocks),
                _ => null,
            };
        // 261230Cl 変更前
        //{
        //    if (DataType == typeof(sbyte))
        //        return ToDouble(Read<sbyte[]>(starts, blocks));
        //    else if (DataType == typeof(byte))
        //        return ToDouble(Read<byte[]>(starts, blocks));
        //    else if (DataType == typeof(short))
        //        return ToDouble(Read<short[]>(starts, blocks));
        //    else if (DataType == typeof(ushort))
        //        return ToDouble(Read<ushort[]>(starts, blocks));
        //    else if (DataType == typeof(int))
        //        return ToDouble(Read<int[]>(starts, blocks));
        //    else if (DataType == typeof(uint))
        //        return ToDouble(Read<uint[]>(starts, blocks));
        //    else if (DataType == typeof(long))
        //        return ToDouble(Read<long[]>(starts, blocks));
        //    else if (DataType == typeof(ulong))
        //        return ToDouble(Read<ulong[]>(starts, blocks));
        //    else if (DataType == typeof(float))
        //        return ToDouble(Read<float[]>(starts, blocks));
        //    else if (DataType == typeof(double))
        //        return Read<double[]>(starts, blocks);
        //    else
        //        return null;
        //}

        /// <summary>数値配列(2次元以上)データを読み込み、double配列(1次元)に変換して返す</summary>
        public double[]? ReadAsDoubleArray(int[] starts, int[] blocks)
            =>ReadAsDoubleArray([.. starts.Select(s => (ulong)s)], [.. blocks.Select(b => (ulong)b)]);

        /// <summary>データ読み込み (文字列専用)</summary>
        public string ReadStr() => dataset.Read<string>();

        /// <summary>データ(形式は問わないが、配列はNG)を読み込み文字列として返す</summary>
        public string ReadAsStr()
            => System.Type.GetTypeCode(DataType) switch // 261230Cl 変更: if の連なりを switch 式に
            {
                TypeCode.String => Read<string>(),
                TypeCode.SByte => Read<sbyte>().ToString(),
                TypeCode.Byte => Read<byte>().ToString(),
                TypeCode.Int16 => Read<short>().ToString(),
                TypeCode.UInt16 => Read<ushort>().ToString(),
                TypeCode.Int32 => Read<int>().ToString(),
                TypeCode.UInt32 => Read<uint>().ToString(),
                TypeCode.Int64 => Read<long>().ToString(),
                TypeCode.UInt64 => Read<ulong>().ToString(),
                TypeCode.Single => Read<float>().ToString(),
                TypeCode.Double => Read<double>().ToString(),
                _ => "",
            };
        // 261230Cl 変更前
        //{
        //    if (DataType == typeof(string))
        //        return Read<string>();
        //    else if (DataType == typeof(sbyte))
        //        return Read<sbyte>().ToString();
        //    else if (DataType == typeof(byte))
        //        return Read<byte>().ToString();
        //    else if (DataType == typeof(short))
        //        return Read<short>().ToString();
        //    else if (DataType == typeof(ushort))
        //        return Read<ushort>().ToString();
        //    else if (DataType == typeof(int))
        //        return Read<int>().ToString();
        //    else if (DataType == typeof(uint))
        //        return Read<uint>().ToString();
        //    else if (DataType == typeof(long))
        //        return Read<long>().ToString();
        //    else if (DataType == typeof(ulong))
        //        return Read<ulong>().ToString();
        //    else if (DataType == typeof(float))
        //        return Read<float>().ToString();
        //    else if (DataType == typeof(double))
        //        return Read<double>().ToString();
        //    else
        //        return "";
        //}
    }

    /// <summary>HDFファイルに含まれるDatasetのリスト</summary>
    public List<H5DatasetAdv> Datasets = [];

    /// <summary>pathで指定したデータセットを取得する</summary>
    public H5DatasetAdv? GetDataset(string path) => Datasets.FirstOrDefault(d => d.Path == path); // 261230Cl 変更: 同じ条件を 2 度確かめていた
    // 261230Cl 変更前
    //public H5DatasetAdv? GetDataset(string path)
    //{
    //    var dataset = Datasets.FirstOrDefault(d => d.Path == path);
    //    return (dataset!=null && path == dataset.Path) ? dataset : null;
    //}

    public HDF(string filename)
    {
        // 全てのデータセットを再帰的に取得するためのローカル関数
        void addDatasetRecursively (IH5Group group, string path)
        {
            // 261230Cl 変更前
            //List<IH5Dataset> datasets = [];
            //List<IH5Group> groups = [];
            //foreach (var obj in group.Children())
            //{
            //    if (obj is IH5Group childGroup)
            //        groups.Add(childGroup);
            //    else if (obj is IH5Dataset childDataset)
            //        datasets.Add(childDataset);
            //}
            //Datasets.AddRange(datasets.Select(d => new H5DatasetAdv(d, $"{path}/{d.Name}")));
            //
            //foreach (var childGroup in groups)
            //    addDatasetRecursively(childGroup, $"{path}/{childGroup.Name}");
            var children = group.Children().ToArray(); // 261230Cl 変更: グループとデータセットの振り分けを OfType に
            Datasets.AddRange(children.OfType<IH5Dataset>().Select(d => new H5DatasetAdv(d, $"{path}/{d.Name}")));
            foreach (var childGroup in children.OfType<IH5Group>())
                addDatasetRecursively(childGroup, $"{path}/{childGroup.Name}");
        }

        //var file = H5File.OpenRead(filename);// (260715Ch) 旧: ローカル変数のまま破棄されず、ファイルハンドルをリークした
        var openedFile = H5File.OpenRead(filename);// (260715Ch)
        file = openedFile;
        try
        {
            addDatasetRecursively(openedFile.Group("/"), "");
        }
        catch
        {
            openedFile.Dispose();// (260715Ch) 列挙中に例外が出たコンストラクタ経路でも所有ハンドルを解放する
            throw;
        }
    }

    /// <summary>HDF5 ファイルと、そこから取得した遅延読み込み Dataset の所有リソースを解放する。</summary>
    public void Dispose() => file.Dispose();// (260715Ch)

}
