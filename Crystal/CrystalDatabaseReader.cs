// 261217Cl 変更: null 許容の注釈
using MemoryPack;
using MemoryPack.Compression;
using System;
using System.Buffers;
using System.Collections.Generic;
using System.IO;

namespace Crystallography;

/// <summary>261211Cl 追加: 結晶のデータベース (.cdb4) を画面なしで読む (ReciPro の MCP サーバーが使う)。
/// 形式は Crystallography.Controls の CrystalDatabaseControl と同じ: 先頭 1 バイトの印 (100 = 単一ファイル・200 = 分割)、
/// 4 バイトの総数、以下「4 バイトの長さ + Brotli で圧縮した MemoryPack の Crystal2[]」の塊の列。
/// Controls の読み取りは DataTable へ入れる処理と一体なので、ここでは塊を読むところだけを持つ
/// (Controls は姉妹アプリと共有しており、核の版がずれるとビルドが壊れるので、今はそちらを書き換えない)。</summary>
public static class CrystalDatabaseReader
{
    /// <summary>261211Cl 追加: レコードをファイルの順に返す。知らない形式なら <see cref="InvalidDataException"/></summary>
    public static IEnumerable<Crystal2> ReadRecords(string filename)
    {
        using var fs = new FileStream(filename, FileMode.Open, FileAccess.Read, FileShare.Read);
        int flag = fs.ReadByte();
        var four = new byte[4]; // 反復子の中なので Span は使わない
        fs.ReadExactly(four); // 総数 (使わない)
        if (flag == 100)
        {
            while (fs.Position != fs.Length)
                foreach (var c in ReadBlock(fs))
                    yield return c;
        }
        else if (flag == 200)
        {
            fs.ReadExactly(four);
            var fileNum = BitConverter.ToInt32(four);
            for (int i = 0; i < fileNum; i++)
            {
                var fn = Path.Combine(filename[..^5], $"{Path.GetFileNameWithoutExtension(filename)}.{i:000}");
                using var stream = new FileStream(fn, FileMode.Open, FileAccess.Read, FileShare.Read);
                while (stream.Position != stream.Length)
                    foreach (var c in ReadBlock(stream))
                        yield return c;
            }
        }
        else
            throw new InvalidDataException($"The database {Path.GetFileName(filename)} has an unknown format ({flag}).");
    }

    /// <summary>261211Cl 追加: 長さつきの塊を 1 つ読む (CrystalDatabaseControl.deserialize と同じ)</summary>
    static Crystal2[] ReadBlock(Stream stream)
    {
        Span<byte> four = stackalloc byte[4];
        stream.ReadExactly(four);
        var length = BitConverter.ToInt32(four);
        var buffer = ArrayPool<byte>.Shared.Rent(length);
        try
        {
            stream.ReadExactly(buffer, 0, length);
            using var decompressor = new BrotliDecompressor();
            return MemoryPackSerializer.Deserialize<Crystal2[]>(decompressor.Decompress(buffer.AsSpan(0, length)))!;
        }
        finally { ArrayPool<byte>.Shared.Return(buffer); }
    }
}
