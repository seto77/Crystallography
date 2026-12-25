using Xunit;

namespace Crystallography.Tests;

/// <summary>261224Cl 新規: AMC (AMCSD) の読み込みで、等方の列と異方性の列の種類 (U・B) が違う記録を正しく読む。
/// 以前は U か B かの印が 1 つで、等方の値だけを持つ原子の B を U と読んで 8π² = 78.96 倍にしていた (逆の組み合わせでは 78.96 分の 1)</summary>
public class AmcDisplacementTypeTests
{
    private const double EightPi2 = 8 * Math.PI * Math.PI;

    /// <summary>AMC の 1 件を作って読む (header = 見出しの、座標より後ろの列)</summary>
    private static Atoms[] Read(string header, params string[] rows)
        => ConvertCrystalData.ConvertFromAmc([ "Test", "Author A", "Journal 1 (2000) 1-2", "Title", "_database_code_amcsd 0000000", "8.258 6.054 14.383 90 90 90 Pnma", header, .. rows ])!.ToCrystal().Atoms;

    /// <summary>等方 B と異方性 U (0000784 Althausite の実際の行)。H は B = 1.6 Å² のまま、Mg は U_ij のまま</summary>
    [Fact]
    public void IsotropicBWithAnisotropicU()
    {
        var a = Read("atom      x      y      z occ Biso U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3)",
                     "Mg1  .13402 .00414 .16858          0.0067 0.0049 0.0085 0.0009 0.0004 0.0009",
                     "H    .15400    .25 .03500 .37  1.6");
        Assert.True(a[1].Dsf.UseIso); Assert.Equal(DiffuseScatteringFactor.Type.B, a[1].Dsf.OriginalType); Assert.Equal(0.016, a[1].Dsf.Biso, 12); Assert.Equal(0.37, a[1].Occ, 12);
        Assert.False(a[0].Dsf.UseIso); Assert.Equal(DiffuseScatteringFactor.Type.U, a[0].Dsf.OriginalType); Assert.Equal(0.000067, a[0].Dsf.U11, 12); Assert.Equal(0.000085, a[0].Dsf.U33, 12);
    }

    /// <summary>等方 U と異方性 B (= β)。等方だけの原子は U のまま、異方性の原子に添えられた U_eq は、異方性の値から求めた等価な B と合う (β11 = 2π² a*² U11 で作った、U = 0.02 Å² の丸い振動)</summary>
    [Fact]
    public void IsotropicUWithAnisotropicB()
    {
        double Beta(double axis) => 2 * Math.PI * Math.PI * 0.02 / (axis * axis);
        var a = Read("atom      x      y      z   Uiso  B(1,1)  B(2,2)  B(3,3)  B(1,2)  B(1,3)  B(2,3)",
                     FormattableString.Invariant($"Na1  .13402 .00414 .16858 .02000 {Beta(8.258):f5} {Beta(6.054):f5} {Beta(14.383):f5}  .00000  .00000  .00000"),
                     "H1   .15400 .25000 .03500   .044");
        Assert.True(a[1].Dsf.UseIso); Assert.Equal(DiffuseScatteringFactor.Type.U, a[1].Dsf.OriginalType); Assert.Equal(0.00044 * EightPi2, a[1].Dsf.Biso, 12);
        Assert.False(a[0].Dsf.UseIso); Assert.Equal(DiffuseScatteringFactor.Type.B, a[0].Dsf.OriginalType); Assert.Equal(0.0002 * EightPi2, a[0].Dsf.Biso000, 4); Assert.Equal(a[0].Dsf.Biso000, a[0].Dsf.Biso, 4);
    }

    /// <summary>異方性の原子に添えられた等価な B は、U に換算して持つ (B = 1.6 Å² は U = 0.0203 Å²)</summary>
    [Fact]
    public void EquivalentIsotropicValueFollowsTheAnisotropicType()
    {
        var a = Read("atom      x      y      z Biso U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3)",
                     "Mg1  .13402 .00414 .16858  1.6 0.0203 0.0203 0.0203 0.0000 0.0000 0.0000");
        Assert.False(a[0].Dsf.UseIso); Assert.Equal(DiffuseScatteringFactor.Type.U, a[0].Dsf.OriginalType); Assert.Equal(0.016, a[0].Dsf.Biso, 6); Assert.Equal(a[0].Dsf.Biso000, a[0].Dsf.Biso, 4);
    }

    /// <summary>種類が 1 つだけの記録と、値の無い原子は、今までと同じ</summary>
    [Theory]
    [InlineData("Uiso", "", ".02", 0.0002 * EightPi2)]
    [InlineData("Biso", "", "1.6", 0.016)]
    [InlineData("Uiso", " U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3)", ".02", 0.0002 * EightPi2)]
    [InlineData("Biso", " B(1,1) B(2,2) B(3,3) B(1,2) B(1,3) B(2,3)", "1.6", 0.016)]
    [InlineData("Biso", " U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3)", "", double.NaN)]
    public void OneTypeOrMissing(string iso, string aniso, string value, double expected)
    {
        var a = Read("atom      x      y      z " + iso + aniso, "H1   .15400 .25000 .03500 " + value.PadLeft(4));
        Assert.True(a[0].Dsf.UseIso); Assert.Equal(expected, a[0].Dsf.Biso, 12);
    }

    /// <summary>261225Cl 追加: 見出しは Uiso でも、水素以外の原子の値がどれも 0.5 Å² を超える記録は B と読む (0005315 十字石の実際の行)。
    /// 0.5 Å² 以下の原子が 1 つでもあれば (高温のドロマイト 0003620、乱れた水のある記録など)、大きいのが水素だけなら、また異方性の列が U なら、見出しどおり U と読む</summary>
    [Theory]
    [InlineData("Fe8      0      0      0  1.068", "Fe9      0      0     .5    .91", false)]
    [InlineData("Fe8      0      0      0  1.068", "Fe9      0      0     .5    .91", false, " B(1,1) B(2,2) B(3,3) B(1,2) B(1,3) B(2,3)")]
    [InlineData("Fe8      0      0      0  1.068", "Fe9      0      0     .5    .91", true, " U(1,1) U(2,2) U(3,3) U(1,2) U(1,3) U(2,3)")]
    [InlineData("Ca1      0      0      0   .278", "C1       0      0 .24000   .374", true)]
    [InlineData("Si1      0      0      0   .020", "O1       0      0     .5   .900", true)]
    [InlineData("Si1      0      0      0       ", "H1       0      0     .5   .900", true)]
    public void ImpossiblyLargeUisoIsReadAsB(string row1, string row2, bool isU, string aniso = "")
    {
        var a = Read("atom      x      y      z   Uiso" + aniso, row1, row2);
        var value = double.Parse(row2[^5..], System.Globalization.CultureInfo.InvariantCulture) / 100;
        Assert.Equal(isU ? value * EightPi2 : value, a[1].Dsf.Biso, 12);
    }

    /// <summary>261225Cl 追加: 見出しの桁からはみ出した数値と、タブの入った行を、数値の途中で切らずに読む (0007365 Cordierite・0014932 Potassic-arfvedsonite と同じ形)</summary>
    [Fact]
    public void NumbersAreNotCutAtTheColumnEdges()
    {
        var a = Read("atom        x      y      z  occ   Uiso",
                     "Al1 -.17361 .27795     .5       .00873",
                     "NaM4        0 .27795     .5\t  .0165",
                     "Si1    .27470 .08610 .29088\t .00669",
                     "O1     .10992 .09152  .2078       .00961");
        Assert.Equal(-0.17361, a[0].X, 12); Assert.Equal(0.27795, a[0].Y, 12); Assert.Equal(0.0000873 * EightPi2, a[0].Dsf.Biso, 12);
        Assert.Equal(0.000165 * EightPi2, a[1].Dsf.Biso, 12); Assert.Equal(1, a[1].Occ, 12);
        Assert.Equal(0.29088, a[2].Z, 12); Assert.Equal(0.0000669 * EightPi2, a[2].Dsf.Biso, 12);
        Assert.Equal(0.0000961 * EightPi2, a[3].Dsf.Biso, 12);
    }

    /// <summary>261225Cl 追加: COD から取り込まれた記録で、B(1,1) の列に B_ij [Å²] が入っているもの (0016652 尿素の実際の値) は、B_ij として読む。
    /// COD 由来でない記録と、β としてふつうの大きさの記録は、β のまま</summary>
    [Theory]
    [InlineData(true, "2.35   2.35    .85", (2.35 + 2.35 + .85) / 3)]
    [InlineData(false, "2.35   2.35    .85", 4 * (2.35 * 5.661 * 5.661 * 2 + .85 * 4.712 * 4.712) / 3)]
    [InlineData(true, ".0183  .0183  .0096", 4 * (.0183 * 5.661 * 5.661 * 2 + .0096 * 4.712 * 4.712) / 3)]
    public void CodRecordsWithBijInsteadOfBeta(bool fromCod, string b, double expected)
    {
        var a = ConvertCrystalData.ConvertFromAmc([ "Urea", "Author A", "Journal 1 (2000) 1-2", "Title", .. fromCod ? new[] { "_cod_database_code 1008776" } : [], "_database_code_amcsd 0016652", "5.661 5.661 4.712 90 90 90 P-42_1m",
            "atom     x     y     z B(1,1) B(2,2) B(3,3) B(1,2) B(1,3) B(2,3)",
            "C1       0    .5  .333   " + b + "      0      0      0" ])!.ToCrystal().Atoms;
        Assert.False(a[0].Dsf.UseIso); Assert.Equal(expected, a[0].Dsf.Biso000 * 100, 4);
    }
}
