using System.Drawing;
using MemoryPack;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 新規 (cdb4): 粉末回折線 (Crystal.GetPowderLines、Crystal2.lineD・lineI・GetStrongLines)。
/// 参照 = この試験の中の直接の計算: 球 |G| &lt; 1/0.08 nm の中の全部の hkl を総当たりし、|F|² (GetStructureFactor) を d ごとに足す (多重度・等価面・消滅則の判定を使わない)</summary>
public class PowderLinesTests
{
    private static readonly double Deg = Math.PI / 180;
    private static int Sg(int number, string hm = null) => Enumerable.Range(0, SymmetryStatic.TotalSpaceGroupNumber).First(i => SymmetryStatic.Symmetries[i].SpaceGroupNumber == number && (hm == null || SymmetryStatic.Symmetries[i].SpaceGroupHMStr == hm));
    private static Atoms At(string n, int z, double x, double y, double w, int sg, double b = 0.005, double occ = 1) => new(n, z, 0, 0, null, sg, new Vector3DBase(x, y, w), new Vector3DBase(0, 0, 0), occ, 0, new DiffuseScatteringFactor(DiffuseScatteringFactor.Type.B, true, b, 0, new double[6], new double[6], (1, 1, 1, 90 * Deg, 90 * Deg, 90 * Deg)));
    private static Crystal Make(double a, double b, double c, double al, double be, double ga, int sg, params Func<int, Atoms>[] atoms) => new((a, b, c, al * Deg, be * Deg, ga * Deg), null, sg, "PowderLinesTests", Color.Gray, new Matrix3D(), [.. atoms.Select(f => f(sg))], ("", "", "", ""), []);

    private static Crystal NaCl => Make(0.564, 0.564, 0.564, 90, 90, 90, Sg(225), s => At("Na", 11, 0, 0, 0, s), s => At("Cl", 17, 0.5, 0.5, 0.5, s));
    /// <summary>非中心対称・三斜 (フリーデル対も独立な面の判定も、参照では使わない)</summary>
    private static Crystal Triclinic => Make(0.52, 0.61, 0.73, 82, 97, 108, Sg(1), s => At("Zn", 30, 0.1, 0.2, 0.3, s), s => At("S", 16, 0.62, 0.47, 0.81, s, 0.008, 0.7), s => At("O", 8, 0.35, 0.9, 0.12, s, 0.011));
    private static Crystal Quartz => Make(0.4913, 0.4913, 0.5405, 90, 90, 120, Sg(154), s => At("Si", 14, 0.4697, 0, 0, s), s => At("O", 8, 0.4133, 0.2672, 0.1188, s));

    /// <summary>温度因子が大きく、高角の帯の線が全部 0.002 倍より弱い (帯ごとの強い 4 本だけが残る)</summary>
    private static Crystal Soft => Make(0.91, 0.97, 1.03, 90, 99, 90, Sg(1), s => At("Cl", 17, 0.1, 0.2, 0.3, s, 0.06), s => At("O", 8, 0.62, 0.47, 0.81, s, 0.07));

    /// <summary>参照: 全部の hkl の総当たり。d の大きい順に、ほとんど同じ d (相対 1e-9) をまとめた (d, Σ|F|² d²/V²)</summary>
    private static List<(double D, double W)> BruteForce(Crystal c)
    {
        double gMax = 1 / 0.08; int n(double len) => (int)(gMax * len) + 1; var list = new List<(double D, double W)>();
        for (int h = -n(c.A); h <= n(c.A); h++) for (int k = -n(c.B); k <= n(c.B); k++) for (int l = -n(c.C); l <= n(c.C); l++)
        {
            if ((h, k, l) == (0, 0, 0)) continue; var g = (h * c.A_Star + k * c.B_Star + l * c.C_Star).Length; if (g >= gMax) continue;
            list.Add((1 / g, Crystal.GetStructureFactor(WaveSource.Xray, c.Atoms, (h, k, l), g * g / 4) is var f ? (f.Real * f.Real + f.Imaginary * f.Imaginary) / g / g / c.Volume / c.Volume : 0));
        }
        var r = new List<(double D, double W)>(); foreach (var (d, w) in list.OrderByDescending(x => x.D)) if (r.Count > 0 && r[^1].D - d < 1e-9 * d) r[^1] = (r[^1].D, r[^1].W + w); else r.Add((d, w));
        return r;
    }

    [Theory, InlineData("NaCl"), InlineData("Triclinic"), InlineData("Quartz"), InlineData("Soft")]
    public void Lines_MatchBruteForce(string which)
    {
        //var c = which == "NaCl" ? NaCl : which == "Quartz" ? Quartz : which == "Soft" ? Soft : Triclinic; var (D, I) = c.GetPowderLines(); Assert.NotNull(D); Assert.Equal(D.Length, I.Length); // 261230Cl 変更前
        var c = which switch { "NaCl" => NaCl, "Quartz" => Quartz, "Soft" => Soft, _ => Triclinic }; // 261230Cl 変更
        var (D, I) = c.GetPowderLines(); Assert.NotNull(D); Assert.Equal(D.Length, I.Length);
        // 同じ符号 (丸めの ±1 は許す) の参照の線を足して比べる
        var bins = BruteForce(c).GroupBy(x => (int)Math.Round(Math.Log(x.D / 0.05) * 9000)).ToDictionary(g => g.Key, g => g.Sum(x => x.W)); double max = bins.Values.Max();
        Assert.True(D.Zip(D.Skip(1)).All(p => p.First > p.Second), "d の大きい順・重複なし"); Assert.Contains((byte)0, I);
        for (int i = 0; i < D.Length; i++)
        {
            int key = new[] { D[i], D[i] - 1, D[i] + 1 }.First(bins.ContainsKey); double expect = -Math.Log(bins[key] / max) / Math.Log(1.04);
            Assert.True(Math.Abs(expect - I[i]) <= 0.51 || I[i] == 255 && expect > 254, $"{which} {D[i]}: {I[i]} (参照 {expect:f3})"); Assert.Equal(Math.Exp(D[i] / 9000.0) * 0.05, Crystal2.LineToD(D[i]), 15);
        }
        // 残す線の決まり: 帯 (ln d の幅 0.35) ごとに、強い 12 本まで・最強の 0.002 倍より弱い線は強い 4 本まで
        var kept = bins.Where(x => x.Value > 1e-9 * max).GroupBy(x => (int)Math.Floor(Math.Log(0.05 * Math.Exp(x.Key / 9000.0)) / 0.35)).Select(g => (g.Key, N: g.OrderByDescending(x => x.Value).Take(12).Where((x, i) => x.Value >= 0.002 * max || i < 4).Count())).ToDictionary(x => x.Key, x => x.N);
        var got = D.GroupBy(d => (int)Math.Floor(Math.Log(Crystal2.LineToD(d)) / 0.35)).ToDictionary(g => g.Key, g => g.Count()); Assert.Equal(kept.OrderBy(x => x.Key), got.OrderBy(x => x.Key));
    }

    /// <summary>大きい単位胞でも 0.08 nm まで列挙する (SetPlanes の既定の 8000 面で打ち切らない)</summary>
    [Fact]
    public void LargeCell_ReachesDmin()
    {
        var c = Make(2.1, 2.3, 2.7, 90, 101, 90, Sg(1), s => At("Fe", 26, 0.1, 0.2, 0.3, s, 0.001), s => At("O", 8, 0.63, 0.41, 0.87, s, 0.001)); var (D, _) = c.GetPowderLines();
        Assert.True(c.Plane.Count > 20000, $"{c.Plane.Count}"); Assert.True(c.Plane.Min(p => p.d) < 0.0801); Assert.True(Crystal2.LineToD(D[^1]) < 0.1);
    }

    [Fact]
    public void NoAtoms_NoLines()
    {
        var (D, I) = Make(0.5, 0.5, 0.5, 90, 90, 90, Sg(225)).GetPowderLines(); Assert.Null(D); Assert.Null(I);
        Assert.Empty(new Crystal2().GetStrongLines());
    }

    /// <summary>GetStrongLines = 線に Cu Kα の LP をかけて強い 16 本 (参照は別の書き方の LP)。2θ の上限を超える線は入らない</summary>
    [Fact]
    public void StrongLines_MatchDirectLp()
    {
        foreach (var c in new[] { NaCl, Triclinic, Quartz }) foreach (var wave in new[] { 0.154, 0.229 }) // 0.229 (Cr Kα) では 2θ の上限 150° (d = 0.1185 nm) が効く
        {
            var c2 = c.ToCrystal2(); (c2.lineD, c2.lineI) = c.GetPowderLines();
            var expect = Enumerable.Range(0, c2.lineD.Length).Select(i => (D: 0.05 * Math.Exp(c2.lineD[i] / 9000.0), W: Math.Pow(1.04, -c2.lineI[i]))).Where(x => wave / 2 / x.D <= Math.Sin(75 * Deg))
                .Select(x => { double th = Math.Asin(wave / 2 / x.D); return (x.D, W: x.W / x.D / x.D * (1 + Math.Pow(Math.Cos(2 * th), 2)) / (Math.Sin(2 * th) * Math.Sin(th))); }).OrderByDescending(x => x.W).Take(16).Select(x => (float)x.D).ToArray();
            Assert.Equal(expect, c2.GetStrongLines(wave)); if (wave == 0.154) Assert.Equal(expect, c2.GetStrongLines());
        }
    }

    /// <summary>保存と読み込みで線が残る。アプリ間の受け渡し (FromCrystal) には線を入れない</summary>
    [Fact]
    public void MemoryPack_KeepsLines()
    {
        var c2 = Quartz.ToCrystal2(); Assert.Null(c2.lineD); (c2.lineD, c2.lineI) = Quartz.GetPowderLines(); c2.fileName = "x"; c2.datatype = 2;
        var back = Crystal2.Deserialize(Crystal2.Serialize(c2)); Assert.Equal(c2.lineD, back.lineD); Assert.Equal(c2.lineI, back.lineI); Assert.Equal(("x", (byte)2), (back.fileName, back.datatype));
        var arr = MemoryPackSerializer.Deserialize<Crystal2[]>(MemoryPackSerializer.Serialize(new[] { c2, Quartz.ToCrystal2() })); Assert.Equal(c2.lineD, arr[0].lineD); Assert.Null(arr[1].lineI);
    }
}
