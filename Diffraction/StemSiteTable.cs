using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using MathNet.Numerics.Integration;

namespace Crystallography;

/// <summary>261223Cl 新規: J_m(x) の表 (0 ≤ x ≤ Max、3 次の Hermite 補間。誤差 3e-9 以下)</summary>
internal sealed class BesselTable
{
    const double Step = 1 / 32.0; readonly double[][] j; public readonly double Max; public readonly int Order;
    public BesselTable(int order, double max, ParallelOptions options)
    {
        Order = order; Max = max; int n = (int)Math.Ceiling(max / Step) + 3; j = [.. Enumerable.Range(0, order + 2).Select(_ => new double[n])];
        Parallel.For(0, n, options, i => { var b = BetheMethod.BesselJs(order + 1, i * Step); for (int m = 0; m < b.Length; m++) j[m][i] = b[m]; });
    }
    public double this[int m, double x]
    {
        get
        {
            int am = Math.Abs(m); double sign = m < 0 && (am & 1) == 1 ? -1 : 1, u = x / Step; int i = (int)u; u -= i;
            var f = j[am]; var next = j[am + 1]; var prev = am > 0 ? j[am - 1] : null;
            double d0 = prev == null ? -next[i] : (prev[i] - next[i]) / 2, d1 = prev == null ? -next[i + 1] : (prev[i + 1] - next[i + 1]) / 2, v = 1 - u;
            return sign * (v * v * (1 + 2 * u) * f[i] + u * u * (1 + 2 * v) * f[i + 1] + Step * u * v * (v * d0 - u * d1));
        }
    }
}

/// <summary>261223Cl 新規: STEM の計算で使う、波数の範囲と原子のまわりの刻みの設定</summary>
internal sealed record StemSiteSettings
{
    /// <summary>出口側の波の帯域 (nm⁻¹)。透過関数は、波数の移りが Band まではそのまま、Band·Taper で 0 になるように落とす</summary>
    public double Band { get; init; } = 115;
    public double Taper { get; init; } = 1.25;
    /// <summary>入射側の平均の波の帯域 (nm⁻¹)</summary>
    public double WaveBand { get; init; } = 60;
    /// <summary>出口側・入射側の波の格子の細かさ (格子の波数の範囲 ÷ 帯域)。波 (帯域 1) × 透過関数 (1.25) の折り返しが帯域に入らないのは 3.25 からだが、
    /// 折り返すのは帯域の端どうしの大きな移りだけなので、2.2 でも結果の変化は 4e-4 以下 (金・STO・ダイヤモンドほかの 30・200 kV。3 との比較)。2.0 では 1.5e-3 になる</summary>
    public double Oversampling { get; init; } = 2.2;
    /// <summary>検出器の外側の縁と収束の円の半径 (sin θ / λ)、結晶、いちばん厚い厚さ (ビームに沿った nm) に合わせた帯域。
    /// <para>出口側: 検出器の外側の縁の 1.15〜1.55 倍 (厚い試料や幅の狭い環ほど大きい。下の margin。261230Cl 訂正) か、外側の縁 + 収束の円の半径 (入射の円の端から検出器の端までの移り) の大きい方。帯域より高い角へ散らされた電子は計算から失われ、その後の散乱も電離も数えられないので、その期待回数が、Rutherford の式で 0.04 以下になる波数も、帯域を決める目安にする (伝播できる波数を超えるときは、満たせない)
    /// (原子 1 つの、波数 q より外への散乱断面積は π(γλ·4cZ)²/q²、c = <see cref="AtomStatic.MottBetheMonopoleCoefficient"/>。重い元素の厚い試料だけで効く)。</para>
    /// <para>入射側: 平均の波の高角の成分は熱振動で弱まる (強度 e^{−4π²u²q²}) ので、それが 0.3 % になる波数の √2 倍まで持つ (q を 2 回に分けて受け取る散乱では、弱まり方が e^{−4π²u²q²/2} にとどまる)。√2 倍しないと、高次ラウエ帯の環の弾性散乱が抜ける (W 200 kV 60 nm の 200–250 mrad で −1.5 %。帯域の外は凍結フォノンの試作も同じように失うので、比べても見えない) (261225Cl)。振動が小さいと、高次ラウエ帯の環まで要る。</para></summary>
    //public static StemSiteSettings For(StemStack stack, double voltage, double outer, double aperture, double thickness) // 261225Cl 変更前
    public static StemSiteSettings For(StemStack stack, double voltage, double outer, double aperture, double thickness, double inner = 0)
    {
        // ビームに沿った結晶の周期 (nm)。見つからなければ 0 (4 nm より長いとみなす)
        double repeat = 0; for (int n = 1; n <= 40 && repeat == 0; n++) { double x = n * stack.Shift.X, y = n * stack.Shift.Y, a = x * stack.B1.X + y * stack.B1.Y, b = x * stack.B2.X + y * stack.B2.Y; a -= Math.Round(a); b -= Math.Round(b); if (Math.Pow(a * stack.A1.X + b * stack.A2.X, 2) + Math.Pow(a * stack.A1.Y + b * stack.A2.Y, 2) < 1e-6) repeat = stack.Thickness(n * stack.Layers.Length); }
        // 261226Cl 追加: ビームが晶帯軸から少し (50 mrad まで) 傾いていても、高次ラウエ帯の環は残り、中心が off だけずれる。上の周期だけを見ていたので、傾くと環の途中で切っていた (下限 40 nm⁻¹ では、10 mrad 傾けた MgO の 80–250 mrad で +3.6 %)
        double off = 0; if (stack.Axis.Length > 0 && (repeat == 0 || stack.Axis.Length < 0.5 * repeat)) (repeat, off) = (stack.Axis.Length, stack.K * Math.Sin(stack.Axis.Angle));
        // 入射側の波の帯域の下限 (nm⁻¹)。収束の円の外側には、20 nm⁻¹ を足した分も残す。261226Cl: 60 → 40。ただし、環の位置が分かり、基本単位胞が 0.05 nm³ より大きいときだけ (画素の差は、SrTiO3 を 5〜60 mrad、石英・スピネル・ジルコン・かんらん石を 10 mrad 傾けて、最大 0.13 %)。
        // 環の位置が分からないと 0.4 %、単位胞が小さいと逆格子点がまばらで、失う分の足し戻し (原子ごとの和) が合わず 1 % (60 mrad 傾けた MgO) になるので、60 のまま (差は 0.1 % 以下)
        double low = repeat > 0 && stack.Area * stack.Thickness(stack.Layers.Length) > 0.05 ? 40 : 60;
        double Reach(double radius) { var c = stack.Center(radius); return radius + Math.Sqrt(c.X * c.X + c.Y * c.Y); } // 傾いた面の上では、円の中心がずれる
        double gamma = 1 + UniversalConstants.e0 * voltage * 1E3 / UniversalConstants.m0 / UniversalConstants.c2, tail = gamma / stack.K * 4 * AtomStatic.MottBetheMonopoleCoefficient, square = stack.Layers.Sum(l => l.Sites.Where(s => s.Parent < 0).Sum(s => stack.Types[s.Type].Sum(o => o.Fraction * o.Z * o.Z)));
        double lost = Math.Sqrt(Math.PI * tail * tail * square / stack.Area * thickness / stack.Thickness(stack.Layers.Length) / 0.04), inside = Reach(aperture) + low - 20; // 261226Cl 変更前: inside = Reach(aperture) + 40
        // 検出器の外縁の外へ出た電子も、もう一度散乱されて環へ戻る。外縁のすぐ外で波を切ると、その分だけ外の環が少なくなる (余白 1.15 倍の Au の 200–250 mrad で、10・20・40 nm が −0.7・−1.4・−3.4 %、80–250 mrad で −0.1・−0.2・−0.8 %)。戻る分は、外へ出る割合 (lost / 外縁)² とともに増えるので、余白もそれに合わせる (Au 20・40 nm で 1.28・1.41 倍、STO 20 nm で 1.16 倍) (261225Cl)
        double margin = 1.15 + 0.2 * Math.Min(Math.Pow(lost / Reach(outer), 2), 2); // 261225Cl: 1.15 → margin
        margin += Narrow(inner, outer, 3, 2.5) * Math.Max(0, 1.5 - margin); // 幅の狭い環では、広い環なら環の中で打ち消し合う、外縁をまたぐ出入りがそのまま残る (BST 300 kV の 160–170 mrad で +2.5 → +0.5 %、SrTiO3 1000 kV 60 nm の 70–80 mrad で −2.3 → −0.6 %) (261225Cl)
        double band = Math.Min(Math.Max(Math.Max(Math.Max(margin * Reach(outer), Reach(outer) + Reach(aperture)), inside), Math.Max(70, lost)), Reach(stack.K)), u = stack.Types.SelectMany(t => t).Select(o => Math.Sqrt(o.Variance.Min)).DefaultIfEmpty(0).Min();
        //return new() { Aperture = Reach(aperture), Band = band, WaveBand = u > 0 ? Math.Clamp(WaveFactor / u, Math.Min(band, Math.Max(60, inside)), band) : band }; // 加速電圧が低いと、band (≤ 1/λ + 円の中心のずれ) が 60 nm⁻¹ より狭い (261225Cl 変更前)
        // 上の規則は、いちばん振動の小さい原子に合わせるので、軽い原子が 1 つでも小さく振動すると、結晶全体の計算が重くなる。帯域を狭めて失うのは、帯域の外へ直接出る弾性散乱だけなので、その強度 (原子ごとの和。2 回の弾性散乱で届く分は、弱まり方が半分の指数で、厚さ ÷ 平均自由行程に比例) が、環に入る散漫散乱の WaveLoss 倍に収まる所まで狭める (261225Cl)
        double full = u > 0 ? Math.Clamp(WaveFactor / u, Math.Min(band, Math.Max(low, inside)), band) : band, narrowest = Math.Min(full, Math.Max(low, inside)), wave = full;
        if (narrowest < full)
        {
            const double dq = 0.5; int count = (int)(Math.Max(band, Reach(outer)) / dq); double[] once = new double[count], twice = new double[count], random = new double[count]; double all = 0, scale = gamma / stack.K; // 散乱因子 (nm) → 振幅 (nm²)
            foreach (var type in stack.Layers.SelectMany(l => l.Sites).Where(s => s.Parent < 0).GroupBy(s => s.Type))
                for (int i = 0; i < count; i++)
                {
                    double q = (i + 0.5) * dq, mean = 0, half = 0, total = 0; foreach (var o in stack.Types[type.Key]) { double f = scale * AtomStatic.ElectronScatteringKirkland[o.Z].Factor(q * q / 4), v = 2 * Math.PI * Math.PI * o.Variance.Min * q * q; mean += o.Fraction * f * Math.Exp(-v); half += o.Fraction * f * Math.Exp(-v / 2); total += o.Fraction * f * f; }
                    double area = 2 * Math.PI * q * dq * type.Count(); once[i] += area * mean * mean; twice[i] += area * half * half; random[i] += area * Math.Max(total - mean * mean, 0); all += area * mean * mean;
                }
            double paths = all / stack.Area * thickness / stack.Thickness(stack.Layers.Length), sum = 0; int first = (int)(Reach(inner) / dq), last = Math.Min((int)(Reach(outer) / dq), count); for (int i = first; i < last; i++) sum += random[i];
            // 失う分は、出口側で原子ごとの和として足し戻す (Ladder の tail)。合わないのは、その後の散乱と、高次ラウエ帯の環の干渉の分だけなので、散乱の弱い結晶では許す割合を増やす
            double allowed = WaveLoss + WaveTail * Math.Min(1, Math.Pow(0.3 / paths, 2)) * (repeat > 0 ? Math.Min(1, repeat * repeat) : 1) /* 周期が短いと、環ごとの強さのばらつきが平均されない */, lose = 0; int at = (int)(full / dq) /* 環の外縁 (last) から数えると、外縁の外へ出て戻る波を黙って切る。熱振動が 0 の結晶で最大 −4 % (PbTe) (261225Cl) */; while (at > first && at * dq > narrowest && (lose += once[at - 1] + paths * twice[at - 1]) <= allowed * sum) at--; wave = at == (int)(full / dq) ? full : Math.Clamp(at * dq, narrowest, full);
            // ビームに沿った結晶の周期 P が短いと、高次ラウエ帯の環 (q² = 2K n / P) の間隔が広く、環のすぐ内側で切ると、原子ごとの和では補えない (MgO 200 kV [001] の 61.4 nm⁻¹ の環を 60 で切ると −5 %)。環と環の中間 (n + 1/2) まで広げる (261225Cl)
            if (repeat > 0) wave = Math.Min(Math.Sqrt((Math.Ceiling(repeat * Math.Max(wave * wave - off * off, 0) / (2 * stack.K) - 0.5 - 1e-6) + 0.5) * 2 * stack.K / repeat + off * off), full); // 261226Cl off を追加
        }
        return new() { Aperture = Reach(aperture), Band = band, WaveBand = wave }; // 加速電圧が低いと、band (≤ 1/λ + 円の中心のずれ) が 60 nm⁻¹ より狭い
    }
    /// <summary>検出器の環の幅の狭さ (0〜1): 外縁/内縁が <paramref name="wide"/> 以上で 0、<paramref name="thin"/> 以下で 1、その間はなめらかにつなぐ (内縁/外縁について 3x² − 2x³)。
    /// 環の縁を動かしたときに、設定が急に変わって像が跳ばないようにする (261225Cl 追加)</summary>
    internal static double Narrow(double inner, double outer, double wide, double thin) { double x = inner > 0 ? Math.Clamp((inner / outer - 1 / wide) / (1 / thin - 1 / wide), 0, 1) : 0; return x * x * (3 - 2 * x); }
    const double WaveFactor = 0.543; // 0.384 × √2 (e^{−4π²u²q²} = 0.3 % になる q·u の √2 倍)
    const double WaveLoss = 2e-3, WaveTail = 0.03; // 帯域の外へ出る弾性散乱の、環に入る散漫散乱に対する割合の上限
    /// <summary>原子とともに動く部分 (芯) の半径 (nm)。その外の裾は、熱振動で平均した形のまま動かないとみなす (混じった席・空席では、占める原子で平均した形)。
    /// 裾の動きが散らす電子は低い角へ行き、加速電圧が低いほど多い (0.12 nm では、30 kV の STO 20 nm で弾性の電子の 0.9 %、0.2 nm で 0.1 %)</summary>
    public double Core { get; init; } = 0.2;
    /// <summary>局所の積分の半径 = 芯 + CoreMargin + 2.5 × 変位の標準偏差 (いちばん大きい向き) + 席の中心からのずれ</summary>
    public double CoreMargin { get; init; } = 0.01;
    public double RadiusOf(StemStack.Occupant[] o) => Core + CoreMargin + o.Max(x => 2.5 * Math.Sqrt(x.Variance.Max) + Math.Sqrt(x.X * x.X + x.Y * x.Y));
    /// <summary>動径の節点の数 (0 なら、帯域と半径から決める)</summary>
    public int RadialNodes { get; init; }
    /// <summary>動径の節点の密度の係数 (点の数 ÷ (帯域 × 半径))</summary>
    public double RadialDensity { get; init; } = 2.1;
    /// <summary>原子を 1 回読み取るときに使う、変位 (と、占める原子) の点の数。毎回、点の集まり (<see cref="StemSiteTable.Hexagonal"/>) から、散らす波の強さに応じた確率で選ぶ (<see cref="StemSiteTable.Pick"/>)。0 なら全部の点を使う (選び方のばらつきを除いて確かめるため)</summary>
    public int Draws { get; init; } = 12;
    /// <summary>収束の円の半径 (sin α / λ、nm⁻¹)。入射の波の基底は、横の波数 p の重みが、円の中では 1、外では 1/(1 + ((p − 半径)/WaveSpread)²) の平面波を表すように選ぶ</summary>
    public double Aperture { get; init; }
    public double WaveSpread { get; init; } = 8;
    /// <summary>円の中の重みの和を、円の外の和と同じになるまで上げるか。上げないと、収束角が小さいとき、入射の円の波の表し方が粗くなる</summary>
    public bool Balanced { get; init; } = true;
    /// <summary>入射の波の基底の、特異値の比の下限。1e-2 なら、基底を十分に増やしたときとの差は、どの環でも像の画素で 0.5 % 以下 (STO の 200 kV・1〜25 mrad、B = 0.2 Å² の金。明視野の環の散漫散乱だけは数 % ずれるが、強度の全体では 0.2 % 以下)</summary>
    public double BasisTolerance { get; init; } = 1e-2;
    /// <summary>固有値 (特異値の 2 乗) の絶対の下限。強さの違う席で、同じ誤差に揃えるのに使う (0 なら使わない)</summary>
    public double BasisFloor { get; init; }
    /// <summary>乱数で原子の位置を選ぶ計算 (凍結フォノン) に使う、変位の点ごとの表 (<see cref="StemSiteTable.Field"/>) を作るか</summary>
    public bool Sampled { get; init; } = true;
    /// <summary>出口側の波を通す超格子の幅の下限 (nm) と、読み取る面積・体積の合計の下限 (超格子の面積 × 回数、nm²。面積 × 厚さ × 回数、nm³)</summary>
    public double SuperWidth { get; init; } = 0.75;
    public double SampleArea { get; init; } = 16;
    public double SampleVolume { get; init; } = 400;
}

/// <summary>261223Cl 新規: 席の種類 1 つの散乱の表。
/// <para>原子の投影ポテンシャルの位相 v(r) を、中心から <see cref="StemSiteSettings.Core"/> までの芯 (原子とともに動く) と、なめらかな裾 v_far (動かない) に分ける。
/// 透過関数は e^{i v_far の和} × Π_j t_j、t_j = e^{i(v − v_far)} = 1 + τ_j。τ は芯の外で 0 なので、原子ごとに独立に扱える。</para>
/// <para>平均からのずれ δτ = τ(r − u) − ⟨τ⟩ が散らす波 (熱散漫散乱と、混じった席・空席の無秩序による散乱) を、変位 u の代表点ごとに求めて足す。
/// 点の集まりは正規分布を正確に表す細かいものにしておき、読み取るたびに、その中から少数を選ぶ (<see cref="Pick"/>)。平均 ⟨τ⟩ は、選んだ点からではなく正確に求めて引く。</para>
/// <para>入射の波は、δτ の大きさで重みを付けた少数の関数 b_μ(r)e^{imθ} で展開する。</para></summary>
internal sealed class StemSiteTable
{
    internal sealed record Basis(int M, double[] B);

    public readonly StemStack.Occupant[] Occupants; public readonly StemSiteSettings Settings;
    /// <summary>受け持つ分 (<see cref="StemStack.Separate"/>)。Thermal は、平均の透過と裾を持たない</summary>
    public readonly StemStack.Part Part;
    /// <summary>局所の積分の半径 (nm) と、動径の節点・重み (2πr dr 込み)、δτ の大きさ</summary>
    public readonly double Radius; public readonly double[] R, WR, Size;
    /// <summary>極座標の節点 (環ごとに向きを等分)</summary>
    public readonly int[] RingStart, RingSize; public readonly double[] X, Y; public int Nodes => X.Length;
    /// <summary>変位の点の数、1 回に使う数、点を選ぶ確率の累積。節点での δτ × 積分の重み / δτ の大きさ (× 使う点の重みの平方根) [点][節点][実部, 虚部]</summary>
    public readonly int Count, Draws; readonly double[] cumulative; public readonly float[] Field;
    public readonly Basis[] Waves;
    /// <summary>基底を選ぶときの、いちばん大きい固有値</summary>
    public readonly double Strongest;
    /// <summary>入射の波 ψ の成分 ∫ F(r) e^{−imθ} ψ d²r (F は基底の動径の関数 × δτ の大きさ) を、格子の点の和で求めるための、F を直した関数 [基底][i] (r = i·LocalStep。m < 0 の基底は空で、動径の関数が同じ m > 0 のものを使う)。
    /// <para>格子の点の和は、格子の細かさだけ離れた波数の成分も拾う。そこで、F の Fourier 変換のうち、入射側の波の帯域の中は変えず、帯域 × (<see cref="StemSiteSettings.Oversampling"/> − 1) より外を消す。
    /// 半径 LocalRadius の外で 0 になるように、Kaiser の窓 g を使う (F/g の変換を、その中間の波数で切り、戻してから g を掛ける)。誤差も折り返しも、帯域の中の最大の 3e-4 ほど</para></summary>
    public const double LocalStep = 1e-4; public readonly double LocalRadius; public readonly double[][] Local = [];
    /// <summary>席が空いている確率</summary>
    public readonly double Vacancy;
    /// <summary>τ(r) (占める原子ごと) の表。刻み <see cref="TauStep"/>、値は r ≥ TauStep·(長さ − 1) で 0</summary>
    public const double TauStep = 5e-5; public readonly Complex[][] Tau; public readonly double TauRadius;
    /// <summary>τ(r) の表の単精度の写し [原子][実部, 虚部, …]</summary>
    public readonly float[][] TauSingle;
    /// <summary>芯の平均の透過 ⟨τ⟩(r) (刻み MeanStep)。隣の席から見た値に使う (芯どうしの重なりは小さいので、異方性の席も向きで平均した値で足りる)</summary>
    public const double MeanStep = 1e-3; public readonly Complex[] MeanCore; // 向きの平均
    /// <summary>動かない裾の位相 (占有率で平均、rad) の表。刻み FarStep、FarRadius より外は 0</summary>
    public const double FarStep = 5e-4, FarRadius = 1.0; public readonly double[] Far;
    /// <summary>τ (占める原子ごと。熱振動などで平均する前) の 2 次元 Fourier 変換 (nm²。帯域の端で 0 へ落としたもの) [原子][i]。q = i·QStep。平均 ⟨τ⟩ にするのは <see cref="MeanTau"/> (261230Cl 訂正)</summary>
    public const double QStep = 0.5; readonly Complex[][] windowed;

    /// <summary>この設定の表を作るのに要る範囲の、Bessel 関数の表 (席の種類で共通)</summary>
    public static BesselTable Bessel(StemSiteSettings s, IEnumerable<StemStack.Occupant[]> types, ParallelOptions options)
    {
        double reach = Math.Max(types.Select(s.RadiusOf).DefaultIfEmpty(0).Max(), s.Core + TauMargin + MeanMargin);
        return new((int)(2 * Math.PI * (s.Aperture + 3 * s.WaveSpread) * reach) + 20, 2 * Math.PI * Math.Max(s.Band * s.Taper, s.Oversampling / 2 * s.WaveBand) * reach + 1, options);
    }
    const double TauMargin = 0.04, MeanMargin = 0.08;

    /// <param name="alike">対称操作で移り合う種類の表。あれば、同じ基底を使う (<see cref="StemExitWaves.Average"/> で平均できるように)</param>
    /// <param name="target">電離を読み取る席では、席の中心のまわりの電離の確率の分布 (r の関数)。基底を選ぶ重みに、散漫散乱と同じ割合で入れる (散漫散乱を起こさない席でも、基底を作る)</param>
    public StemSiteTable(StemStack.Occupant[] occupants, double voltage, StemSiteSettings settings, BesselTable bessel, ParallelOptions options, StemSiteTable? alike = null, Func<double, double>? target = null)
    {
        Occupants = occupants; Settings = settings; double core = settings.Core; Part = occupants[0].Part; bool moving = Part == StemStack.Part.Thermal;
        int nq = (int)Math.Ceiling(settings.Band * settings.Taper / QStep) + 1; double[] q = [.. Enumerable.Range(0, nq).Select(i => i * QStep)];
        double[] window = [.. q.Select(x => x <= settings.Band ? 1 : x >= settings.Band * settings.Taper ? 0 : Math.Pow(Math.Cos(Math.PI / 2 * (x - settings.Band) / (settings.Band * (settings.Taper - 1))), 2))];
        double[] wq = [.. q.Select((x, i) => i == 0 ? Math.PI / 6 * QStep * QStep : 2 * Math.PI * x * QStep)]; // ∫ 2πq dq (台形。q = 0 の端は Euler–Maclaurin の補正の項)
        // 芯の積分の節点 (原点の近くは対数の刻み)
        var edges = new List<double> { 0 }; for (int i = 0; i <= 12; i++) edges.Add(1e-5 * Math.Pow(core * 0.25 / 1e-5, i / 12.0)); for (int i = 1; i <= 12; i++) edges.Add(core * (0.25 + 0.75 * i / 12));
        var rc = new List<double>(); var wc = new List<double>();
        for (int e = 0; e + 1 < edges.Count; e++) { double width = edges[e + 1] - edges[e]; int parts = Math.Max(1, (int)Math.Ceiling(2 * Math.PI * settings.Band * settings.Taper * width / 40)); for (int i = 0; i < parts; i++) { var rule = new GaussLegendreRule(edges[e] + width * i / parts, edges[e] + width * (i + 1) / parts, 20); rc.AddRange(rule.Abscissas); wc.AddRange(rule.Weights); } } // 1 つの区間 (20 点) の中の位相の動きを 40 rad 以下にする (加速電圧と検出器の角が大きいとき)

        Far = new double[(int)Math.Round(FarRadius / FarStep) + 2]; windowed = new Complex[occupants.Length][]; Tau = new Complex[occupants.Length][];
        TauRadius = core + TauMargin; int nTau = (int)Math.Ceiling(TauRadius / TauStep) + 2;
        for (int a = 0; a < occupants.Length; a++)
        {
            var o = occupants[a]; var v = Phase(o.Z, voltage); const double h = 2e-3;
            double m2 = v(core - 2 * h), m1 = v(core - h), c0 = v(core), p1 = v(core + h), p2 = v(core + 2 * h), d1 = (m2 - 8 * m1 + 8 * p1 - p2) / (12 * h), d2 = (-m2 + 16 * m1 - 30 * c0 + 16 * p1 - p2) / (12 * h * h);
            double C = (d2 - d1 / core) / (8 * core * core), B = (d1 / core - 4 * C * core * core) / 2, A = c0 - core * core * (B + C * core * core); // 芯の外の v に、値・傾き・曲率がつながる偶関数
            double far(double r) => r >= core ? v(r) : A + r * r * (B + C * r * r);
            var smear = SmearPoints(Math.Sqrt((o.Uxx + o.Uyy + o.X * o.X + o.Y * o.Y) / 2));
            for (int i = 0; i < Far.Length && !moving; i++) { double r = i * FarStep; if (r < FarRadius) Far[i] += o.Fraction * smear.Sum(p => p.W * far(Math.Sqrt((r - p.X) * (r - p.X) + p.Y * p.Y))) * (r > 0.9 * FarRadius ? Math.Pow(Math.Cos(Math.PI / 2 * (r / FarRadius - 0.9) / 0.1), 2) : 1); }
            Complex[] g = [.. rc.Select((r, i) => (Complex.Exp(Complex.ImaginaryOne * (v(r) - far(r))) - 1) * 2 * Math.PI * r * wc[i])];
            var tq = new Complex[nq]; Parallel.For(0, nq, options, i => { Complex s = 0; for (int k = 0; k < g.Length; k++) s += g[k] * bessel[0, 2 * Math.PI * q[i] * rc[k]]; tq[i] = s; });
            var win = windowed[a] = [.. tq.Select((x, i) => x * window[i])];
            var tau = Tau[a] = new Complex[nTau]; Parallel.For(0, nTau - 1, options, i => { Complex s = 0; double r = i * TauStep; for (int k = 0; k < nq; k++) s += win[k] * (wq[k] * bessel[0, 2 * Math.PI * q[k] * r]); tau[i] = s * (r > core + 0.02 ? Math.Pow(Math.Cos(Math.PI / 2 * Math.Min((r - core - 0.02) / 0.0195, 1)), 2) : 1); });
        }

        TauSingle = [.. Tau.Select(t => t.SelectMany(x => new[] { (float)x.Real, (float)x.Imaginary }).ToArray())];
        {
            int turns = 24 + (int)(2 * Math.PI * q[^1] * occupants.Max(o => Math.Sqrt(o.X * o.X + o.Y * o.Y))); Complex[] m = [.. q.Select((x, i) => { Complex sum = 0; for (int k = 0; k < turns; k++) { var (sin, cos) = Math.SinCos(2 * Math.PI * k / turns); sum += MeanTau(x * cos, x * sin); } return sum / turns * wq[i]; })]; MeanCore = new Complex[(int)((TauRadius + MeanMargin) / MeanStep)]; Parallel.For(0, MeanCore.Length, options, i => { Complex sum = 0; for (int k = 0; k < nq; k++) sum += m[k] * bessel[0, 2 * Math.PI * q[k] * i * MeanStep]; MeanCore[i] = sum; });
        }


        // 極座標の節点。向きの数は、入る波と出る波の帯域と、δτ の角の成分 (変位の長さで頭打ちになる) の和で決まる。動径の節点は、区間の端では密だが真ん中では疎なので、変位した芯のある所 (moved) の間隔で決まることもある。
        // 熱振動でほとんどぼけない原子が 1 つでもある席 (sharp。混じった席・空席だけの散漫散乱も) では、節点の粗さによる誤差が変位で平均されないので、細かくする。
        // 係数は、環ごとの散漫散乱の、点を十分に増やしたときとの差が 1e-3 以下になるように選んだ (金・STO・ケイ素の B = 0〜5 Å²、混じった席・空席・0.08 nm に分かれた席、30・200 kV)。帯域の端に近い細い環 (内側の縁が外側の半分より大きい) では、2.1 だと 1〜3 % ずれるので、2.7 にする (<see cref="StemSiteSettings.RadialDensity"/>)
        double u = occupants.Max(o => Math.Sqrt(o.Variance.Max)), offset = occupants.Max(o => Math.Sqrt(o.X * o.X + o.Y * o.Y)), total = settings.Band + settings.Aperture; bool sharp = 2 * Math.PI * occupants.Min(o => Math.Sqrt(o.Variance.Min)) * settings.Band < 2; Radius = alike?.Radius ?? settings.RadiusOf(occupants);
        double moved = Math.Min(2.5 * u + offset, Radius / 2); int nr = alike?.R.Length ?? (settings.RadialNodes > 0 ? settings.RadialNodes : (int)Math.Ceiling(total * Math.Max((sharp ? 3.1 : settings.RadialDensity) * Radius, 2 * Math.PI * Math.Sqrt(moved * (Radius - moved)))));
        var radial = new GaussLegendreRule(0, Radius, nr); R = radial.Abscissas; WR = [.. R.Select((r, i) => 2 * Math.PI * r * radial.Weights[i])]; // 同じ基底を使う席では、節点も同じ
        RingSize = alike?.RingSize ?? [.. R.Select(r => LaneFft<float>.GoodSize((int)Math.Ceiling(2 * Math.PI * total * ((sharp ? 1 : 0.8) * r + Math.Min(r, 3 * u + offset))) + 6, 4))]; RingStart = new int[nr + 1]; for (int i = 0; i < nr; i++) RingStart[i + 1] = RingStart[i] + RingSize[i]; X = new double[RingStart[nr]]; Y = new double[RingStart[nr]];
        for (int i = 0; i < nr; i++) for (int j = 0; j < RingSize[i]; j++) { var (s, c) = Math.SinCos(2 * Math.PI * j / RingSize[i]); X[RingStart[i] + j] = R[i] * c; Y[RingStart[i] + j] = R[i] * s; }
        // 変位の点: 平均のための細かい求積と、散らされる波を数える代表点
        var fine = new List<(double W, int A, double X, double Y)>(); var samples = new List<(double W, int A, double X, double Y)>(); Vacancy = 1 - occupants.Sum(o => o.Fraction); if (Vacancy < 1e-9 || moving) Vacancy = 0;
        for (int a = 0; a < occupants.Length; a++)
        {
            var o = occupants[a]; if (!(o.Variance.Max > 0)) { fine.Add((o.Fraction, a, o.X, o.Y)); samples.Add((o.Fraction, a, o.X, o.Y)); continue; }
            var (xx, yx, yy) = o.Amplitude; const double spread = 3.8; int lengths = (int)Math.Ceiling(Math.PI * settings.Band * spread * u) + 4, angles = (int)Math.Ceiling(2 * Math.PI * settings.Band * spread * u) + 6;
            var rule = new GaussLegendreRule(0, spread, lengths); double[] w = [.. rule.Abscissas.Select((x, i) => rule.Weights[i] * x * Math.Exp(-x * x / 2))]; double norm = w.Sum() * angles / o.Fraction;
            for (int i = 0; i < lengths; i++) for (int j = 0; j < angles; j++) { var (s, c) = Math.SinCos(2 * Math.PI * (j + 0.5 * (i & 1)) / angles); double x = rule.Abscissas[i] * c, y = rule.Abscissas[i] * s; fine.Add((w[i] / norm, a, o.X + xx * x, o.Y + yx * x + yy * y)); }
            foreach (var (weight, x, y) in Hexagonal(Math.Min(0.8, 7.255 / (2 * Math.PI * Math.Sqrt(o.Variance.Max) * settings.Band + 3)), 4)) samples.Add((o.Fraction * weight, a, o.X + xx * x, o.Y + yx * x + yy * y));
        }
        if (Vacancy > 0) samples.Add((Vacancy, -1, 0, 0));
        if (samples.Count == 1) samples.Clear(); // 振動も無秩序も無い席は、弾性散乱だけ
        Complex At(int a, double x, double y) { double r = Math.Sqrt(x * x + y * y) / TauStep; int i = (int)r; var t = Tau[a]; return i + 1 < t.Length ? t[i] + (r - i) * (t[i + 1] - t[i]) : 0; }
        Count = samples.Count; Draws = settings.Draws > 0 ? Math.Min(settings.Draws, Count) : Count; cumulative = new double[Count]; bool all = Draws == Count, drawn = settings.Sampled;
        if (drawn && 2L * Count * Nodes > Array.MaxLength) throw new InvalidOperationException("The thermal vibration of the atoms is too large for this detector angle and accelerating voltage."); StemMultislice.Workers(1, 0, (drawn ? 8.0 * Count * Nodes : 0) + 24.0 * Nodes); // メモリが足りなければ、ここで断る
        Field = drawn ? new float[2 * (long)Count * Nodes] : []; var mean = new Complex[Nodes]; var square = new double[Nodes];
        double here = moving ? occupants[0].Fraction : 1; // 熱振動だけの席では、その原子がいるときの平均を引く
        Parallel.For(0, Nodes, options, n =>
        {
            Span<Complex> own = stackalloc Complex[occupants.Length]; foreach (var (w, a, x, y) in fine) { var t = At(a, X[n] - x, Y[n] - y); own[a] += w * t; square[n] += w * (t.Real * t.Real + t.Imaginary * t.Imaginary); }
            if (Part == StemStack.Part.Static) { square[n] = 0; for (int a = 0; a < own.Length; a++) square[n] += (own[a].Real * own[a].Real + own[a].Imaginary * own[a].Imaginary) / occupants[a].Fraction; }
            foreach (var m in own) mean[n] += m / here; square[n] -= here * (mean[n].Real * mean[n].Real + mean[n].Imaginary * mean[n].Imaginary);
        });
        if (alike != null) Size = alike.Size;
        else
        {
            double[] s2 = [.. R.Select((_, i) => { double sum = 0; for (int n = RingStart[i]; n < RingStart[i + 1]; n++) sum += square[n]; return Count == 0 ? 0 : Math.Max(sum / RingSize[i], 0); })];
            if (target != null) { double[] aim = [.. R.Select(r => Math.Max(target(r), 0))]; double all1 = s2.Select((x, i) => x * WR[i]).Sum(), all2 = aim.Select((x, i) => x * WR[i]).Sum(), scale = all2 > 0 ? (all1 > 0 ? all1 : 1e-4) / all2 : 0; for (int i = 0; i < nr; i++) s2[i] += scale * aim[i]; }
            Size = [.. s2.Select(x => Math.Sqrt(x) + 1e-9)];
        }
        var strength = new double[Count]; // 点ごとの、散らす強さ ∫|δτ|² d²r
        if (drawn) Parallel.For(0, Count, options, k =>
        {
            var (_, a, x, y) = samples[k]; double sum = 0;
            for (int i = 0; i < nr; i++) { double f = WR[i] / Size[i], ring = 0; for (int n = RingStart[i]; n < RingStart[i + 1]; n++) { var v = (a < 0 ? 0 : At(a, X[n] - x, Y[n] - y)) - mean[n]; ring += v.Real * v.Real + v.Imaginary * v.Imaginary; long at = 2 * ((long)k * Nodes + n); Field[at] = (float)(f * v.Real); Field[at + 1] = (float)(f * v.Imaginary); } sum += ring * WR[i] / RingSize[i]; }
            strength[k] = sum;
        });

        // 点を選ぶ確率 p は、(重み) × (その原子・空席の、散らす強さの平均 + 全体の平均の 2 割) に比例させる (少しだけ混じった重い原子を取りこぼさない。同じ原子の点どうしは、高角へ散らす強さがほぼ同じなので、重みだけで選ぶ)。選んだ波には √(重み / (p × 選ぶ数)) を掛ける
        double overall = samples.Select((s, k) => s.W * strength[k]).Sum() / Math.Max(samples.Sum(s => s.W), 1e-300); var power = samples.Select((s, k) => (s.A, s.W, Strength: s.W * strength[k])).GroupBy(x => x.A).ToDictionary(g => g.Key, g => g.Sum(x => x.Strength) / g.Sum(x => x.W) + 0.2 * overall + 1e-300);
        double sum2 = 0; for (int k = 0; k < Count; k++) cumulative[k] = sum2 += samples[k].W * power[samples[k].A];
        if (drawn) Parallel.For(0, Count, options, k => { float f = (float)Math.Sqrt(all ? samples[k].W : sum2 / (power[samples[k].A] * Draws)); for (long i = 2L * k * Nodes; i < 2L * (k + 1) * Nodes; i++) Field[i] *= f; });

        if (Count == 0 && target == null) { Waves = []; return; }
        if (alike != null) { (Waves, Local, LocalRadius) = (alike.Waves, alike.Local, alike.LocalRadius); return; }
        (Waves, Strongest, LocalRadius, Local) = Functions(settings, bessel, Radius, R, WR, Size, options); // 261226Cl 変更: 下の関数に切り出した (電離の確率でも使う)
    }

    /// <summary>入射の波を、大きさ size (r の関数) の重みで表す基底 (動径の節点 r・重み wr での値) と、そのいちばん大きい固有値、格子の点の和のための動径の関数 (<see cref="Local"/>) とその半径 (261226Cl コンストラクターから切り出した)</summary>
    internal static (Basis[] Waves, double Strongest, double LocalRadius, double[][] Local) Functions(StemSiteSettings settings, BesselTable bessel, double radius, double[] r0, double[] wr, double[] size, ParallelOptions options)
    {
        int nr = r0.Length; double strongest = 0;
        // 入射の波の基底: 横の波数 p の重みが、収束の円の中では 1、外では 1/(1 + ((p − 半径)/広がり)²) の平面波の集まり (円の外は、原子に散らされた分) を、δτ の大きさの重みで表す。特異値がいちばん大きいもの (m = 0) の BasisTolerance 倍を超える関数をすべて使う
        double pin = settings.WaveBand, rim = Math.Min(settings.Aperture, pin); int whole = Math.Max(6, (int)Math.Ceiling(pin * radius)), within = rim > 0 ? Math.Max(1, (int)Math.Ceiling(whole * rim / pin)) : 0, beyond = rim < pin ? Math.Max(1, (int)Math.Ceiling(whole * (1 - rim / pin))) : 0; // 円の縁で区間を切る
        var nodes = Enumerable.Range(0, within + beyond).SelectMany(e => { var rule = e < within ? new GaussLegendreRule(rim * e / within, rim * (e + 1) / within, 10) : new GaussLegendreRule(rim + (pin - rim) * (e - within) / beyond, rim + (pin - rim) * (e - within + 1) / beyond, 10); return rule.Abscissas.Zip(rule.Weights, (x, w) => (P: x, W: w * x / Math.Pow(1 + Math.Pow(Math.Max(x - rim, 0) / settings.WaveSpread, 2), 2), Inside: e < within)); }).ToArray();
        double lift = settings.Balanced && within > 0 ? Math.Max(1, nodes.Where(x => !x.Inside).Sum(x => x.W) / nodes.Where(x => x.Inside).Sum(x => x.W)) : 1; double[] p = [.. nodes.Select(x => x.P)], wp = [.. nodes.Select(x => x.Inside ? lift * x.W : x.W)];
        var waves = new List<Basis>(); double limit = 0;
        for (int m = 0; ; m++)
        {
            if (m >= bessel.Order) throw new InvalidOperationException("The incident waves around an atom need too many functions.");
            var J = new double[nr, p.Length]; for (int i = 0; i < nr; i++) for (int k = 0; k < p.Length; k++) J[i, k] = bessel[m, 2 * Math.PI * p[k] * r0[i]] * size[i] * Math.Sqrt(wr[i] * wp[k]);
            var A = MathNet.Numerics.LinearAlgebra.Matrix<double>.Build.DenseOfArray(J); var evd = (A * A.Transpose()).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric); // 固有値は小さい順
            if (m == 0) { strongest = evd.EigenValues[nr - 1].Real; limit = Math.Clamp(settings.BasisFloor, strongest * settings.BasisTolerance * settings.BasisTolerance, Math.Max(0.1, settings.BasisTolerance * settings.BasisTolerance) * strongest); } double[][] found = [.. Enumerable.Range(0, nr).Select(k => nr - 1 - k).TakeWhile(k => evd.EigenValues[k].Real > limit).Select(k => Enumerable.Range(0, nr).Select(i => evd.EigenVectors[i, k] / Math.Sqrt(wr[i])).ToArray())];
            if (found.Length == 0) break; if (m > 0) waves.AddRange(found.Select(b => new Basis(-m, b))); waves.AddRange(found.Select(b => new Basis(m, b)));
        }

        // 格子の点の和のための動径の関数。半径は、その外の δτ の大きさの積分が、全体の 1e-4 になる所
        int inside = nr; double rest = 1e-4 * size.Select((x, i) => x * wr[i]).Sum(); while (inside > 1 && (rest -= size[inside - 1] * wr[inside - 1]) > 0) inside--; double reach = inside < nr ? (r0[inside - 1] + r0[inside]) / 2 : radius, cut = settings.Oversampling / 2 * settings.WaveBand, beta = Math.Min(2 * Math.PI * reach * (cut - settings.WaveBand), 8);
        double Window(double r) { double x = beta * beta * (1 - r * r / (reach * reach)) / 4, sum = 1, term = 1; for (int k = 1; term > 1e-16 * sum; k++) { term *= x / ((double)k * k); sum += term; } return sum; } // I₀(β√(1 − r²/半径²))。大きさは打ち消し合う
        // 波数の積分 (0 〜 cut) は閉じた式: ∫ k J_m(ak) J_m(bk) dk = K / (a² − b²) · [a J_{m+1}(aK) J_m(bK) − b J_m(aK) J_{m+1}(bK)]、a = b では K²/2 · [J_m² − J_{m−1} J_{m+1}] (261224Cl)
        Basis[] list = [.. waves.Where(x => x.M >= 0)]; var made = list.Select(_ => new double[(int)(reach / LocalStep) + 4]).ToArray(); int length = made[0].Length, last = Math.Min(length, (int)Math.Ceiling(reach / LocalStep)); double[] wide = [.. Enumerable.Range(0, last).Select(i => Window(i * LocalStep))]; double k0 = 2 * Math.PI * cut;
        Parallel.ForEach(list.Select((x, f) => (x.M, x.B, F: f)).GroupBy(x => x.M), options, group =>
        {
            int m = group.Key; double[] Jm = new double[inside], Jn = new double[inside]; for (int i = 0; i < inside; i++) (Jm[i], Jn[i]) = (bessel[m, k0 * r0[i]], bessel[m + 1, k0 * r0[i]]);
            var mine = group.Select(x => (To: made[x.F], C: Enumerable.Range(0, inside).Select(i => x.B[i] * size[i] * wr[i] / Window(r0[i]) * cut).ToArray())).ToArray(); var kernel = new double[inside];
            for (int n = 0; n < last; n++)
            {
                double r = n * LocalStep, am = bessel[m, k0 * r], an = bessel[m + 1, k0 * r];
                for (int i = 0; i < inside; i++) { double t = r0[i], d = r - t; if (Math.Abs(d) * k0 < 1e-3) { double x = k0 * (r + t) / 2, u = bessel[m, x]; kernel[i] = k0 / 2 * (u * u - bessel[m - 1, x] * bessel[m + 1, x]); } else kernel[i] = (r * an * Jm[i] - t * am * Jn[i]) / (d * (r + t)); }
                foreach (var (to, c) in mine) { double sum = 0; for (int i = 0; i < inside; i++) sum += c[i] * kernel[i]; to[n] = sum * wide[n]; }
            }
        });
        int next = 0; return ([.. waves], strongest, reach, [.. waves.Select(x => x.M < 0 ? Array.Empty<double>() : made[next++])]);
    }

    /// <summary>原子 1 つの投影ポテンシャルが波に与える位相 v(r) (rad、r は nm)</summary>
    internal static Func<double, double> Phase(int z, double voltage)
    {
        double gamma = 1 + UniversalConstants.e0 * voltage * 1E3 / UniversalConstants.m0 / UniversalConstants.c2, lambda = UniversalConstants.Convert.EnergyToElectronWaveLength(voltage);
        var es = AtomStatic.ElectronScatteringKirkland[z]; double a0 = UniversalConstants.a0 * 1E10, scale = gamma * lambda * 10 / (2 * Math.PI * a0 * UniversalConstants.Ry * 2 * a0); // V·Å → 位相
        return r => scale * es.ProjectedPotential!(Math.Max(r, 1e-7) * 10);
    }

    /// <summary>標準偏差 u の 2 次元の正規分布の求積点 (7 × 7 の Gauss–Hermite、y は正の側だけ)</summary>
    static (double W, double X, double Y)[] SmearPoints(double u)
    {
        if (!(u > 0)) return [(1, 0, 0)];
        double[] x = [0, 0.816287882858965, 1.673551628767471, 2.651961356835233], w = [0.810264617556807, 0.425607252610128, 0.0545155828191270, 9.71781245099519e-4]; double norm = 1 / Math.PI, s = u * Math.Sqrt(2);
        return [.. from i in Enumerable.Range(-3, 7) from j in Enumerable.Range(0, 4) select (norm * w[Math.Abs(i)] * w[j] * (j == 0 ? 1 : 2), s * Math.Sign(i) * x[Math.Abs(i)], s * x[j])];
    }

    /// <summary>2 次元の標準正規分布を表す点: 間隔 step の六角格子に、正規分布の重みを付けたもの (半径 radius まで。分散が 1 になるように伸ばす)。中心に近い順。
    /// 熱振動は、波数の差 q の成分を e^{−k²/2} (k = 2πq × 変位の標準偏差) に弱める。格子の点では、特性関数 Σ w e^{ik·u} が k = 7.255 / step のまわりで 1 に戻ってしまうので、
    /// 帯域の端の波数の差よりも 3 以上外へ出るように間隔を決める (間隔 0.8 なら 91 点)。保証するのは、差が帯域までの組だけで、反対向きの端どうしのように差がそれより大きい組は、点を選ばずに全部を使っても厳密には 0 にならない</summary>
    internal static (double W, double X, double Y)[] Hexagonal(double step, double radius)
    {
        int n = (int)(radius / step) * 2; var p = (from i in Enumerable.Range(-n, 2 * n + 1) from j in Enumerable.Range(-n, 2 * n + 1) let x = step * (i + 0.5 * j) let y = step * Math.Sqrt(0.75) * j let r2 = x * x + y * y where r2 <= radius * radius + 1e-9 orderby Math.Round(r2, 6), Math.Atan2(y, x) select (W: Math.Exp(-r2 / 2), X: x, Y: y)).ToArray();
        double sum = p.Sum(t => t.W), f = Math.Sqrt(2 * sum / p.Sum(t => t.W * (t.X * t.X + t.Y * t.Y))); return [.. p.Select(t => (t.W / sum, t.X * f, t.Y * f))];
    }
    /// <summary>1 回の読み取りに使う <see cref="Draws"/> 個の点を選ぶ。確率の累積を等間隔に区切り、始まりの位置だけを乱数 (0 以上 1 未満) で決めるので、どの点も決めた確率のとおりに選ばれ、偏りがない</summary>
    public void Pick(double start, Span<int> points)
    {
        if (Draws == Count) { for (int k = 0; k < Count; k++) points[k] = k; return; }
        for (int j = 0, k = 0; j < Draws; j++) { double x = (start + j) / Draws * cumulative[^1]; while (k < Count - 1 && cumulative[k] <= x) k++; points[j] = k; }
    }

    /// <summary>基底ごとの、動径の関数が同じで角運動量が逆符号の基底の番号</summary>
    public int[] Mirrored() => [.. Waves.Select((w, i) => w.M == 0 ? i : Array.FindIndex(Waves, v => v.M == -w.M && v.B == w.B))];

    /// <summary>平均の透過 ⟨t⟩ − 1 の 2 次元 Fourier 変換 (nm²)。only ≥ 0 なら、その原子の分だけ</summary>
    public Complex MeanTau(double qx, double qy, int only = -1)
    {
        double x = Math.Sqrt(qx * qx + qy * qy) / QStep; int i = (int)x; if (i + 1 >= windowed[0].Length || Part == StemStack.Part.Thermal) return 0;
        Complex s = 0; double f = x - i;
        for (int a = Math.Max(only, 0); a < (only < 0 ? Occupants.Length : only + 1); a++)
        {
            var o = Occupants[a]; var t = windowed[a]; Complex c0 = t[Math.Abs(i - 1)], c1 = t[i], c2 = t[i + 1], c3 = i + 2 < t.Length ? t[i + 2] : 0;
            var value = c1 + 0.5 * f * (c2 - c0 + f * (2 * c0 - 5 * c1 + 4 * c2 - c3 + f * (3 * (c1 - c2) + c3 - c0)));
            value *= o.Fraction * Math.Exp(-2 * Math.PI * Math.PI * (o.Uxx * qx * qx + o.Uyy * qy * qy + 2 * o.Uxy * qx * qy));
            if (o.X != 0 || o.Y != 0) value *= Complex.FromPolarCoordinates(1, -2 * Math.PI * (qx * o.X + qy * o.Y));
            s += value;
        }
        return s;
    }

    /// <summary>散漫散乱の強さ ⟨|τ|²⟩ − |⟨τ⟩|² (nm⁴) の、波数 q (nm⁻¹) での値 (向きは平均の代わりに x の向き)</summary>
    public double Diffuse(double q)
    {
        double x = q / QStep; int i = (int)x; if (i + 1 >= windowed[0].Length) return 0; double sum = 0;
        for (int a = 0; a < Occupants.Length; a++) { var c = windowed[a][i] + (x - i) * (windowed[a][i + 1] - windowed[a][i]); sum += Occupants[a].Fraction * (c.Real * c.Real + c.Imaginary * c.Imaginary); }
        var mean = MeanTau(q, 0); return Math.Max(sum - mean.Real * mean.Real - mean.Imaginary * mean.Imaginary, 0);
    }

    /// <summary>動かない裾の位相 (rad)</summary>
    public double FarPhase(double r) { double x = r / FarStep; int i = (int)x; return i + 1 >= Far.Length ? 0 : Far[i] + (x - i) * (Far[i + 1] - Far[i]); }

    public override string ToString() => FormattableString.Invariant($"{string.Join("/", Occupants.Select(o => $"Z{o.Z} x{o.Fraction:f2} u{Math.Sqrt(o.Uxx) * 1e3:f2} pm{(o.X != 0 || o.Y != 0 ? $" at {o.X * 1e3:f1},{o.Y * 1e3:f1} pm" : "")}"))}: radius {Radius:f3} nm, {Nodes} nodes, {Draws}/{Count} displacements, {Waves.Length} wave functions (|m| <= {Waves.Select(w => Math.Abs(w.M)).DefaultIfEmpty(0).Max()})");
}
