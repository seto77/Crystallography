// 261217Cl 変更: null 許容の注釈
using MemoryPack;
using System;

namespace Crystallography;

/// <summary>Atoms2クラス</summary>
//[Serializable()]
[MemoryPackable]
public partial class Atoms2
{
    //[BrotliStringFormatter]
    public string? Label;

    [MemoryPackInclude]
    private byte[][]? positionBytes;//x,y,z の 順番

    [MemoryPackInclude]
    private byte[]? occBytes;//Occ 

    public byte SubXray;

    public byte SubElectron;

    public byte AtomNo;//原子番号 ただし、255は重水素D

    public bool IsU;

    public bool IsIso;

    [MemoryPackInclude]
    private byte[]? isoBytes;//B(U)iso

    [MemoryPackInclude]
    private byte[][]? anisoBytes;//B(U)11, B(U)22, B(U)33, B(U)12, B(U)23, B(U)31の順番

    /// <summary>x,y,zの順番. 無次元</summary>
    [MemoryPackIgnore]
    public string[]? PositionTexts
    {
        get => positionBytes == null ? null : Array.ConvertAll(positionBytes, Crystal2.ToString);
        // (260320Ch) null 指定時も内部状態を同期して古い値を残さない
        set => positionBytes = value == null ? null : Array.ConvertAll(value, Crystal2.ToBytes);
    }

    /// <summary>Occ. 無次元</summary>
    [MemoryPackIgnore]
    // (260320Ch) 未設定時は null を返して getter 側の NRE を防ぐ
    //[System.Diagnostics.CodeAnalysis.DisallowNull] // 261217Cl 変更前 (下の行も)
    //public string? OccText { get => occBytes == null ? null : Crystal2.ToString(occBytes); set => occBytes = Crystal2.ToBytes(value); }
    // 261217Cl 変更 (N2-16): null を入れると Crystal2.ToBytes の Trim で NRE になっていた。PositionTexts と同じく、null は「未設定」として持つ
    public string? OccText { get => occBytes == null ? null : Crystal2.ToString(occBytes); set => occBytes = value == null ? null : Crystal2.ToBytes(value); }

    /// <summary>単位は Å^2.</summary>
    [MemoryPackIgnore]
    // (260320Ch) 未設定時は null を返して getter 側の NRE を防ぐ
    //[System.Diagnostics.CodeAnalysis.DisallowNull] // 261217Cl 変更前 (下の行も)
    //public string? IsoText { get => isoBytes == null ? null : Crystal2.ToString(isoBytes); set => isoBytes = Crystal2.ToBytes(value); }
    // 261217Cl 変更 (N2-16): OccText と同じ
    public string? IsoText { get => isoBytes == null ? null : Crystal2.ToString(isoBytes); set => isoBytes = value == null ? null : Crystal2.ToBytes(value); }

    /// <summary>Bの場合は、無次元. Uの場合、Å^2.</summary>
    [MemoryPackIgnore]
    public string[]? AnisoTexts
    {
        get => anisoBytes == null ? null : Array.ConvertAll(anisoBytes, Crystal2.ToString);
        // (260320Ch) null 指定時も内部状態を同期して古い値を残さない
        set => anisoBytes = value == null ? null : Array.ConvertAll(value, Crystal2.ToBytes);
    }

    /// <summary>261217Cl 追加 (N2-17・N2-83): 保存された配列がそろっているか。座標は 3 つ以上で内側に null が無いこと。
    /// 異方性は無い (null・長さ 0) か、6 つ以上で内側に null が無いこと。そろっていないレコードを、getter の NRE や構築子の添字の例外にしないため</summary>
    internal bool HasCompleteArrays()
        => positionBytes is { Length: >= 3 } p && Array.TrueForAll(p, b => b != null)
        && (anisoBytes is null or { Length: 0 } || (anisoBytes.Length >= 6 && Array.TrueForAll(anisoBytes, b => b != null)));

    [MemoryPackConstructor]
    public Atoms2() { }

    /// <summary>コンストラクタ. Uの単位はÅ</summary>
    public Atoms2(in string label, in int atomNo, in int sfx, in int sfe, string[] pos, in string occ, in bool isIso, in bool isU, in string iso, string[]? aniso)

    {
        PositionTexts = pos;
        Label = label;
        OccText = occ;

        SubXray = (byte)sfx;
        SubElectron = (byte)sfe;
        AtomNo = (byte)atomNo;

        IsIso = isIso;
        IsU = isU;

        AnisoTexts = aniso;
        IsoText = iso;
    }
}
