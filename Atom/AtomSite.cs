namespace Crystallography;

/// <summary>270102Cl 追加: 原子の席 1 つを読むための値 (マクロの Crystal.GetAtoms と、MCP の crystal_structure の原子の表)。元の <see cref="Atoms"/> を後で変えても変わらない。
/// 設定子は付けない (record の init はマクロから代入でき、結晶が変わったと誤解させる)</summary>
public sealed class AtomSite(Atoms a)
{
    /// <summary>前後の空白を除いたラベル (同梱の結晶のラベルは "Mg1 " のように空白が付く)</summary>
    public string Label { get; } = a.Label?.Trim() ?? "";
    public string Element { get; } = AtomStatic.AtomicName(a.AtomicNumber);
    /// <summary>分率座標 (Y・Z も)</summary>
    public double X { get; } = a.X;
    public double Y { get; } = a.Y;
    public double Z { get; } = a.Z;
    public double Occ { get; } = a.Occ;
    /// <summary>B (Å²。内部は nm²)。異方性の席は U から求めた等価な値、値の無い席は 0</summary>
    public double BIso { get; } = (a.Dsf?.BisoEffective ?? 0) * 100; // null 許容が無効な利用側が null を入れうる
    /// <summary>[U11, U22, U33, U12, U13, U23] (Å²)。等方性の席は null</summary>
    public double[]? UAniso { get; } = a.Dsf is { UseIso: false } d ? [d.U11 * 100, d.U22 * 100, d.U33 * 100, d.U12 * 100, d.U31 * 100, d.U23 * 100] : null;
    public string WyckoffLetter { get; } = a.WyckoffLeter ?? "";
    public int Multiplicity { get; } = a.Multiplicity;
    public string SiteSymmetry { get; } = a.SiteSymmetry ?? "";
    /// <summary>単位胞の中の等価な位置 [x, y, z] (0 以上 1 未満)</summary>
    public double[][] EquivalentPositions { get; } = [.. a.Atom.Select(p => new[] { p.X, p.Y, p.Z })];

    public override string ToString() => FormattableString.Invariant($"{Label} {Element} ({X:G6}, {Y:G6}, {Z:G6}) Occ {Occ:G6}, BIso {BIso:G4}, {Multiplicity}{WyckoffLetter} {SiteSymmetry}");
}
