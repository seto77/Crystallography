using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;

namespace Crystallography;

/// <summary>261223Cl 新規: 結晶を、ビームにほぼ垂直な格子面 (hkl) に平行な原子の層の積み重ねとして表す。
/// <para>面の中には必ず 2 次元の周期があるので、ビームが晶帯軸からどれだけ傾いていても、同じ面を使い続けられる (傾きの 0 の所で方法が切り替わらない)。試料の表面もこの面に平行とする。</para>
/// <para>座標は実験室の x・y (ビームに垂直な面)。面の上の点は、ビームに沿って射影した位置 R で表す。こうすると、傾きは
/// (1) 周期の射影 A₁・A₂ と 1 周期ごとのずれ Shift、(2) 層と層の間の伝播の位相 <see cref="Rate"/>、(3) ビームから角 θ の円錐の中心のずれ <see cref="Center"/> だけに現れ、
/// 原子の投影ポテンシャル (ビームに沿った積分) は R の上で円対称のまま変わらない。</para>
/// <para>波は ψ(R) = e^{2πi Q₀·R} Σ_q ψ_q e^{2πi q·R}。Q₀ はビームの中心の波が面の上に作る波数で、q はそこからの差 (傾きが無ければ q は横の波数そのもの)。</para></summary>
internal sealed unsafe class StemStack
{
    /// <summary>席の種類が受け持つ分: 全部、平均の透過と「どの原子がいるか」の乱れだけ、原子 1 つの熱振動の散漫散乱だけ (<see cref="Separate"/>)</summary>
    internal enum Part { Whole, Static, Thermal }
    /// <summary>1 つの席を占めうる原子。位置は席の中心からのずれ (nm)、熱振動は変位の分散 (nm²)。どちらもビームに垂直な面への射影</summary>
    internal sealed record Occupant(int Z, int Ion, double Fraction, double X, double Y, double Uxx, double Uyy, double Uxy, Part Part = Part.Whole)
    {
        /// <summary>変位の分散の、いちばん大きい向きと小さい向きの値 (nm²)</summary>
        public (double Max, double Min) Variance { get { double m = (Uxx + Uyy) / 2, d = Math.Sqrt((Uxx - Uyy) * (Uxx - Uyy) / 4 + Uxy * Uxy); return (m + d, Math.Max(m - d, 0)); } }
        /// <summary>標準正規分布の独立な 2 つの数 n₁・n₂ から、変位 (XX n₁, YX n₁ + YY n₂) を作る係数 (nm)</summary>
        public (double XX, double YX, double YY) Amplitude { get { double xx = Math.Sqrt(Uxx), limit = Math.Sqrt(Uyy), yx = xx > 0 ? Math.Clamp(Uxy / xx, -limit, limit) : 0; return (xx, yx, Math.Sqrt(Math.Max(Uyy - yx * yx, 0))); } }
    }
    /// <param name="Parent">熱振動の分だけの席 (<see cref="Part.Thermal"/>) の、もとの席の番号</param>
    internal readonly record struct Site(int Type, double X, double Y, int Parent = -1);
    internal sealed record Layer(double Height, Site[] Sites);

    /// <summary>層に平行な格子面 (ビームの進む側を向く)。法線とビームの角 (rad)</summary>
    public (int H, int K, int L) Plane { get; private init; }
    public double Tilt { get; private init; }
    /// <summary>面内の周期、1 周期 (面間隔) 進むごとのずれ (どれも実験室の x・y へ射影、nm)、面間隔 (法線に沿った nm)</summary>
    public (double X, double Y) A1 { get; private init; }
    public (double X, double Y) A2 { get; private init; }
    public (double X, double Y) Shift { get; private init; }
    public double Period { get; private init; }
    /// <summary>261225Cl 追加: 原子の列の向き (ビームに沿う、またはごく近い、短い並進 U a₁ + V a₂ + N a₃)。並進で重なる列は、表面から最初の原子までの深さが N 通りに分かれる。(0, 0, 1) なら、深さはそろっているか、分けて考えない</summary>
    public (int U, int V, int N) Column { get; private init; } = (0, 0, 1);
    /// <summary>261225Cl 追加: ビームに近い並進 (原子の列の 1 周期) の長さ (nm) と、ビームとの角 (rad)。短い並進が無ければ (0, 0)</summary>
    public (double Length, double Angle) Axis { get; private init; }
    /// <summary>261225Cl 追加: 像の Fourier 成分 (h, k) が、並進で重なる列のすべてに共通か (g·[uvw] = 0 の反射だけが作る成分)。共通の成分だけを足すと、像は、N 通りの深さの列を平均したものになる</summary>
    public bool Common(int h, int k) => (h * Column.U + k * Column.V) % Column.N == 0;
    /// <summary>面内の単位胞の幅 (射影しない長さ、nm)。A₂ に平行な辺どうし・A₁ に平行な辺どうしの間隔</summary>
    public (double Across1, double Across2) Width { get; private init; }
    /// <summary>射影した単位胞の面積 (nm²)</summary>
    public double Area => A1.X * A2.Y - A1.Y * A2.X;
    /// <summary>1 周期の中の層 (ビームが先に通る順) と、その次の層までの間隔 (法線に沿った nm)</summary>
    public Layer[] Layers { get; private init; } = [];
    public double[] Gap { get; private init; } = [];
    /// <summary>席の種類 (占める原子の一覧)</summary>
    public Occupant[][] Types { get; private init; } = [];
    /// <summary>真空の波数 (nm⁻¹)</summary>
    public double K { get; private init; }
    /// <summary>熱振動の平均 2 乗変位の上限 (nm²。B = 20 Å²)。これより大きい値は、多くがデータの誤り (AMCSD では B と U の取り違え) で、独立な原子の調和振動とみなす模型も成り立たない。SrTiO₃ の酸素を全部 B = 30 Å² にした 5 nm の HAADF で、20 に抑えると平均 +0.7 %、画素で最大 +2.8 % 変わる</summary>
    internal const double LargestSpread = 0.2 / (8 * Math.PI * Math.PI);
    /// <summary>熱振動を上限に抑えた原子 (名前と、もとの B)。無ければ空</summary>
    public string Limited { get; private init; } = "";
    double nx, ny, nb; // 法線の成分 (実験室の x・y と、ビームの進む向き)
    /// <summary>イオンの電荷が作る位相 (中性原子との差) の、層ごとの面内の Fourier 係数 [層][h][k + kMax] (h ≥ 0)。遠くまで届くので、実空間の和ではなく級数で表す。中性原子だけなら空</summary>
    Complex[][][] ionic = [];

    /// <summary>A₁・A₂ の逆格子 (nm⁻¹)</summary>
    public (double X, double Y) B1 => (A2.Y / Area, -A2.X / Area);
    public (double X, double Y) B2 => (-A1.Y / Area, A1.X / Area);

    // 面内の波数が Q₀ + q の波 (|K| = k)。K∥ = Q − n(n·Q) (Q = Q₀ + q はビームに垂直な成分だけを持つ)、S = n·Q、法線方向の波数の 2 乗 k² − |K∥|²
    (double Square, double S) Wave(double qx, double qy)
    {
        double x = qx - K * nx / nb, y = qy - K * ny / nb, s = nx * x + ny * y;
        return (K * K - (x * x + y * y - s * s), s);
    }
    /// <summary>波 q が前へ進む波か。減衰する波 (法線方向の波数が虚数) と、ビームに逆らって進む波は計算に入れない</summary>
    public bool Propagates(double qx, double qy) { var (square, s) = Wave(qx, qy); return square > 0 && Math.Sqrt(square) > s; }
    /// <summary>波 q が、法線に沿って 1 nm 進むごとの位相 (周期の数、nm⁻¹)。ビームの中心の波との差</summary>
    public double Rate(double qx, double qy) { var (square, s) = Wave(qx, qy); return Math.Sqrt(Math.Max(square, 0)) - s - K / nb; }
    /// <summary>ビームから角 θ の円錐 (横の波数 k sin θ = radius) は、q の面の上でも同じ半径の円になり、中心だけが (1 − cos θ) に比例してずれる (q = p + (k − √(k² − p²))·n⊥/n_b)</summary>
    public (double X, double Y) Center(double radius) { double s = (K - Math.Sqrt(Math.Max(K * K - radius * radius, 0))) / nb; return (s * nx, s * ny); }
    /// <summary>面の上の波数 q の波の、ビームに垂直な波数 p (実験室の x・y)。法線に沿って進む分の波数の、ビームに垂直な成分を加えたもの (傾きが無ければ p = q)</summary>
    public (double X, double Y) Transverse((double X, double Y) q) { double s = Rate(q.X, q.Y); return (q.X + nx * s, q.Y + ny * s); }
    /// <summary>波 q のセルのうち、ビームから inner ≤ k sin θ &lt; outer の環に入る面積の割合</summary>
    public double Share(DirectionCell cell, double qx, double qy, double inner, double outer)
    {
        double Inside(double radius)
        {
            if (!(radius > 0)) return 0;
            var c = Center(radius); double x = qx - c.X, y = qy - c.Y, r = Math.Sqrt(x * x + y * y);
            return r + cell.Radius <= radius ? 1 : r - cell.Radius >= radius ? 0 : cell.Overlap([(x, y, radius)]);
        }
        return Math.Max(Inside(outer) - Inside(inner), 0);
    }

    /// <summary>入口から n 層を通り抜けた所 (次の層との真ん中) までの、ビームに沿った厚さ (nm)。入口の面も、最初の層とその手前の層との真ん中</summary>
    public double Thickness(int n)
    {
        int m = Layers.Length, rest = n % m; double z = n / m * Period; if (rest > 0) z += Layers[rest - 1].Height - Layers[0].Height + (Gap[rest - 1] + Gap[m - 1]) / 2;
        return z / nb;
    }
    /// <summary>1 周期の中の、試料の切れ目にする位置 (通り抜けた層の数。最初は 0、最後は 1 周期)</summary>
    int[] cuts = [];
    /// <summary>切れ目: そこまでの原子の数が、どの元素でも厚さに比例する (手前の側も残りの側も、組成が化学式から 1 % 以内になる) 位置。1 周期ごとのほか、らせん・映進のある結晶では、その途中にもある。
    /// 任意の層で切ると、薄い試料の組成と EDX の比が化学式からずれる。間が 3 nm を超えるときだけは、強度の厚さによる振動を補間で失わないように、途中の約 2 nm ごとの層でも切る</summary>
    int[] Cuts(int entry = 0) // 261226Cl entry (入口の層。位置は入口から数える) を追加
    {
        int m = Layers.Length; double Thickness(int n) => this.Thickness(entry + n) - this.Thickness(entry); double Count(int z, int n) => Enumerable.Range(entry, n).Sum(l => Layers[l % m].Sites.Where(s => s.Parent < 0).Sum(s => Types[s.Type].Sum(o => o.Z == z ? o.Fraction : 0))); int[] elements = [.. Types.SelectMany(t => t).Select(o => o.Z).Distinct()];
        int[] whole = [.. Enumerable.Range(0, m + 1).Where(n => Thickness(n) / Thickness(m) is var f && (n == 0 || n == m || elements.All(z => Math.Abs(Count(z, n) / Count(z, m) - f) < 0.01 * Math.Min(f, 1 - f))))];
        return [.. whole.Zip(whole.Skip(1)).SelectMany(x =>
        {
            double from = Thickness(x.First), length = Thickness(x.Second) - from; int parts = Math.Max((int)Math.Round(length / 2), 1);
            return Enumerable.Range(0, parts).Select(i => Enumerable.Range(x.First, x.Second - x.First).MinBy(n => Math.Abs(Thickness(n) - from - i * length / parts)));
        }).Distinct(), m];
    }
    /// <summary>ビームに沿った厚さ (nm) の試料を、前後の切れ目 (<see cref="Cuts"/>) を出口とする 2 つの試料の強度の、厚さが合うような混ぜ合わせで表す (表面に段のある試料の、面積での平均にあたる)</summary>
    /// <param name="entry">入口の層 (261226Cl 追加)。出口の位置は、層 0 から数える</param>
    public (int Layers, double Weight)[] Exits(double thickness, int entry = 0)
    {
        if (!(thickness > 0)) return [(entry, 1)];
        double Thickness(int n) => this.Thickness(entry + n) - this.Thickness(entry); int[] cuts = entry == 0 ? this.cuts : Cuts(entry); int m = Layers.Length; double period = Thickness(m); int whole = (int)(thickness / period + 1e-9); double rest = Math.Max(thickness - whole * period, 0);
        int k = Math.Min(Array.FindLastIndex(cuts, n => Thickness(n) <= rest), cuts.Length - 2); double z0 = Thickness(cuts[k]), f = (rest - z0) / (Thickness(cuts[k + 1]) - z0); whole = whole * m + entry;
        return f < 1e-6 ? [(whole + cuts[k], 1)] : f > 1 - 1e-6 ? [(whole + cuts[k + 1], 1)] : [(whole + cuts[k], 1 - f), (whole + cuts[k + 1], f)];
    }

    /// <summary>261226Cl 追加: 試料の表面の高さを、1 周期の中で一様に動かした平均を表す、入口の層と重み。表面の高さを spacing (nm、ビームに沿って) ほどの間隔で選び、その下の最初の層を入口とする。
    /// 層が 1 周期に何枚もあると、像は、どの層から始まるかで変わる (石英 [001] の HAADF は、5 nm で画素の 7 %、20 nm で 2 %。1 つの入口だけでは、らせん軸の対称も崩れる)。平均した像は、層に平行な面の選び方にもよらない (0.2〜0.6 %)。
    /// らせん・映進で移り合う入口の分は、像を対称操作で写せば得られるので (<see cref="Turns"/>)、入口は、その 1 つ分の範囲だけから選ぶ。copies が偽なら、写して得られる入口も並べる</summary>
    public (int Layer, double Weight)[] Entries(double spacing, bool copies = true)
    {
        int up = Layers.Length / Turns.Length; double part = Period / nb / Turns.Length; int count = Math.Max((int)Math.Round(part / spacing), 1); // 層 n の深さ = 層 0 からの高さの差 / nb。範囲の最後の層より下の表面では、その次 (層 up) が入口になり、それは層 0 を写したもの
        var own = Enumerable.Range(0, count).Select(i => Enumerable.Range(0, up).FirstOrDefault(n => (Layers[n].Height - Layers[0].Height) / nb >= i * part / count - 1e-6)).GroupBy(n => n).Select(g => (g.Key, g.Count() / (double)count)).ToArray();
        return copies ? own : [.. from i in Enumerable.Range(0, Turns.Length) from x in own select (x.Key + i * up, x.Item2 / Turns.Length)];
    }

    /// <summary>261224Cl 続いた層を、高さの幅が span (nm) 以内のかたまりごとに 1 つにまとめた積み重ね (散らされた電子を出口まで運ぶ側で使う) と、もとの層ごとの、まとめた後の層と、席の番号の始まり。
    /// 試料の切れ目 (<see cref="Cuts"/>) と、渡した出口の位置 (層の数。261226Cl 追加。入口が層 0 でない試料の出口は、層 0 から数えた切れ目とは限らない) は、どれもかたまりの境目になる。らせん・映進で移り合う所は、出口の位置で分かれなければ、同じ形にまとまる</summary>
    public (StemStack Stack, (int Layer, int First)[] Place) Merge(double span, IEnumerable<int>? exits = null)
    {
        var place = new (int, int)[Layers.Length]; var layers = new List<Layer>(); var charge = new List<Complex[][]>(); int[] edges = [.. cuts.Concat((exits ?? []).Select(n => n % Layers.Length)).Distinct().Order()]; // 261226Cl 変更前: cuts
        foreach (var (from, to) in edges.Zip(edges.Skip(1)))
            for (int n = from, end; n < to; n = end)
            {
                end = n + 1; while (end < to && Layers[end].Height - Layers[n].Height <= span + 1e-9) end++; int count = 0; for (int l = n; l < end; l++) { place[l] = (layers.Count, count); count += Layers[l].Sites.Length; }
                int Own(int l) => Layers[l].Sites.Count(s => s.Parent < 0); layers.Add(new(Enumerable.Range(n, end - n).Sum(l => Layers[l].Height * Own(l)) / Enumerable.Range(n, end - n).Sum(Own), [.. Enumerable.Range(n, end - n).SelectMany(l => Layers[l].Sites.Select(s => s.Parent < 0 ? s : s with { Parent = s.Parent + place[l].Item2 }))]));
                if (ionic.Length > 0) charge.Add([.. ionic[n].Select((row, h) => row.Select((_, k) => { Complex sum = 0; for (int l = n; l < end; l++) sum += ionic[l][h][k]; return sum; }).ToArray())]);
            }
        double[] gap = [.. layers.Select((l, i) => (i + 1 < layers.Count ? layers[i + 1].Height : Period + layers[0].Height) - l.Height)];
        return (new() { Plane = Plane, Tilt = Tilt, A1 = A1, A2 = A2, Shift = Shift, Period = Period, Width = Width, Column = Column, Axis = Axis, Layers = [.. layers], Gap = gap, Types = Types, Limited = Limited, K = K, nx = nx, ny = ny, nb = nb, cuts = [.. cuts.Select(n => n == Layers.Length ? layers.Count : place[n].Item1)], ionic = [.. charge] }, place);
    }

    /// <summary>261224Cl 1 つの席の中で原子の位置が離れている (分かれた席) とき、その散漫散乱を、独立な 2 つの分に分けた積み重ね。
    /// <para>席には同時に 1 つの原子しかいないので、透過関数の分散は Σ p⟨ττ*⟩ − ⟨T⟩⟨T⟩* = Σ p (⟨ττ*⟩ − m m*) + (Σ p m m* − ⟨T⟩⟨T⟩*) と厳密に分かれる (m = 熱振動で平均した τ)。
    /// 第 1 項は原子ごとの熱振動で、原子の自分の位置を中心とする席 (<see cref="Part.Thermal"/>。平均の透過には入れない) に、第 2 項は、どの原子がいるかの乱れで、もとの席 (<see cref="Part.Static"/>) に受け持たせる。
    /// 共通の中心のまわりで全部を展開すると、離れた原子の高角の散乱に、多くの角運動量が要る</para></summary>
    public StemStack Separate()
    {
        bool Apart(Occupant[] t) => t.Any(o => o.X * o.X + o.Y * o.Y > Same * Same); if (!Types.Any(Apart)) return this;
        var types = Types.Select(t => Apart(t) ? [.. t.Select(o => o with { Part = Part.Static })] : t).ToList();
        var moving = Types.Select(t => !Apart(t) ? [] : t.Where(o => o.Variance.Max > 0).Select(o => { Occupant[] own = [o with { X = 0, Y = 0, Part = Part.Thermal }]; int k = types.FindIndex(u => Overlap(own, u, 1, 0, 0, 1, Same)); if (k < 0) { k = types.Count; types.Add(own); } return (Type: k, o.X, o.Y); }).ToArray()).ToArray();
        Layer[] layers = [.. Layers.Select(l => l with { Sites = [.. l.Sites, .. l.Sites.SelectMany((s, j) => moving[s.Type].Select(m => new Site(m.Type, s.X + m.X, s.Y + m.Y, j)))] })];
        return new() { Plane = Plane, Tilt = Tilt, A1 = A1, A2 = A2, Shift = Shift, Period = Period, Width = Width, Column = Column, Axis = Axis, Layers = layers, Gap = Gap, Types = [.. types], Limited = Limited, K = K, nx = nx, ny = ny, nb = nb, cuts = cuts, ionic = ionic };
    }

    /// <param name="mergeTolerance">高さの差がこれ以下の原子は同じ層にまとめる (nm)。0.03 nm なら、弾性散乱の像の変化は平均の 0.1〜2 % 以内 (0.05 nm では 5 %、0.1 nm では、高次ラウエ帯の環が入る検出器で 20 % に達する結晶がある)</param>
    /// <param name="plane">使う格子面 (null なら自動で選ぶ)</param>
    /// <param name="ions">イオンの散乱因子の扱い</param>
    /// <param name="average">261225Cl 追加: 並進で重なる列を平均した像にするか (<see cref="Common"/>)</param>
    public static StemStack Create(Crystal crystal, Matrix3D rotation, double voltage, double mergeTolerance = 0.03, (int H, int K, int L)? plane = null, ElasticIonModel ions = ElasticIonModel.Neutral, bool average = false)
    {
        var mat = rotation * crystal.MatrixInverseTransposed; var real = rotation * crystal.MatrixReal;
        // 単位胞の原子。熱振動は、ビームに垂直な面へ射影する
        var cell = new List<(double[] F, Occupant Occ)>(); double[][] lab = [[rotation.E11, rotation.E12, rotation.E13], [rotation.E21, rotation.E22, rotation.E23]];
        var limited = new List<string>();
        foreach (var at in crystal.Atoms.Where(at => at.Occ > 0))
        {
            (double X, double Y, double Xy) Spread(Vector3D p) // 上限に抑えた値
            {
                var (x, y, xy) = Projected(p); double most = (x + y) / 2 + Math.Sqrt((x - y) * (x - y) / 4 + xy * xy); if (!(most > LargestSpread)) return (x, y, xy);
                string text = FormattableString.Invariant($"{at.Label} (B = {most * 8 * Math.PI * Math.PI * 100:f1} A2)"); if (!limited.Contains(text)) limited.Add(text); double f = LargestSpread / most; return (f * x, f * y, f * xy);
            }
            (double X, double Y, double Xy) Projected(Vector3D p) // 原子 p の、ビームに垂直な面での平均 2 乗変位
            {
                double iso = at.Dsf.BisoEffective / (8 * Math.PI * Math.PI); if (at.Dsf.UseIso || at.Dsf.IsZero) return (iso, iso, 0);
                var t = BetheMethod.TensorAbsorption.CartesianU(crystal, at.Dsf, p); if (!BetheMethod.TensorAbsorption.IsPhysical(t)) return (iso, iso, 0); // 熱振動として意味のないテンソルは、等方の値を使う (ほかの計算と同じ)
                double U(int i, int j) { double s = 0; for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) s += lab[i][k] * t[k, l] * lab[j][l]; return s; }
                double xx = U(0, 0), yy = U(1, 1), xy = U(0, 1), mean = (xx + yy) / 2, e = (xx - yy) / 2, d = Math.Sqrt(e * e + xy * xy), low = Math.Max(mean - d, 0), f = d > 0 ? (Math.Max(mean + d, 0) - low) / (2 * d) : 0; // 丸めや誤差で少しだけ負になる向きの値は 0 にする
                return (low + f * (d + e), low + f * (d - e), f * xy);
            }
            // 特別な位置の座標が丸めてある (1/3 が 0.33 など) と、対称操作が、1 つの原子を、少しずつずれた何個もの原子に増やす。0.02 nm 以内に続いて並び、占有率の和が 1 を超えるものは、平均の位置にある 1 つの原子とみる
            double occupancy = Math.Min(at.Occ, 1); double[] Step(Vector3D p, Vector3D q) => [q.X - p.X - Math.Round(q.X - p.X), q.Y - p.Y - Math.Round(q.Y - p.Y), q.Z - p.Z - Math.Round(q.Z - p.Z)];
            for (var rest = at.Atom.ToList(); rest.Count > 0;)
            {
                List<Vector3D> near = [rest[0]]; rest.RemoveAt(0);
                for (int i = 0; i < near.Count; i++) { var p = near[i]; bool Beside(Vector3D q) => Step(p, q) is var d && real * new Vector3DBase(d[0], d[1], d[2]) is var v && v.X * v.X + v.Y * v.Y + v.Z * v.Z < 0.02 * 0.02; near.AddRange(rest.Where(Beside)); rest.RemoveAll(Beside); }
                foreach (var g in near.Count * occupancy > 1.05 ? [near] : near.Select(p => new List<Vector3D> { p }))
                {
                    double[][] step = [.. g.Select(q => Step(g[0], q))]; var spread = g.Select(Spread).ToArray();
                    cell.Add(([g[0].X + step.Average(d => d[0]), g[0].Y + step.Average(d => d[1]), g[0].Z + step.Average(d => d[2])], new(at.AtomicNumber, ions == ElasticIonModel.Neutral ? 0 : at.SubNumberElectron, occupancy, 0, 0, spread.Average(x => x.X), spread.Average(x => x.Y), spread.Average(x => x.Xy))));
                }
            }
        }
        if (cell.Count == 0) throw new InvalidOperationException("The crystal has no atoms.");
        // 許される逆格子の基底 a (行 = 指数。どの並進でも位相が変わらない点の集まり) と、その双対 (実格子の基本単位の基底、列 = [uvw])
        var (translations, kind) = Translations(cell, real); bool allowed(int h, int k, int l) => translations.All(t => t[0] * h + t[1] * k + t[2] * l is var x && Math.Abs(x - Math.Round(x)) < 1e-6);
        int fold = Enumerable.Range(1, translations.Length).First(d => translations.All(t => t.All(x => Math.Abs(x * d - Math.Round(x * d)) < 1e-6))); var gens = new List<(int, int, int)>();
        for (int h = -fold; h <= fold; h++) for (int k = -fold; k <= fold; k++) for (int l = -fold; l <= fold; l++) if ((h, k, l) != (0, 0, 0) && allowed(h, k, l)) gens.Add((h, k, l));
        var a = IntegerSublattice.HermiteBasis(gens); // 上三角
        double[] Dual(double t0, double t1, double t2) // a·T = t を解く (上三角の後退代入)
        {
            double w = t2 / a[2]![2], v = (t1 - a[1]![2] * w) / a[1]![1], u = (t0 - a[0]![1] * v - a[0]![2] * w) / a[0]![0];
            return [u, v, w];
        }
        long[]? Primitive(int h, int k, int l) // 基底 a での係数 (前進代入)。最大公約数が 1 でなければ、間に別の面がある
        {
            if ((h, k, l) == (0, 0, 0) || !allowed(h, k, l)) return null;
            long n0 = h / a[0]![0], n1 = (k - n0 * a[0]![1]) / a[1]![1], n2 = (l - n0 * a[0]![2] - n1 * a[1]![2]) / a[2]![2];
            return Math.Abs(IntegerLattice.ExtGcd(IntegerLattice.ExtGcd(n0, n1).Gcd, n2).Gcd) == 1 ? [n0, n1, n2] : null;
        }
        static double Length(Vector3DBase v) => Math.Sqrt(v.X * v.X + v.Y * v.Y + v.Z * v.Z);

        // 1. 格子面を選ぶ: 単位胞の面積 (∝ |G|) が小さく、法線がビーム (−z) に近いもの。|h| ≤ |G||a| で、手間 ≥ |G| なので、見つかった面の手間から、調べる指数の範囲が決まる
        (int H, int K, int L) best = default; long[]? n = null; double cost = double.PositiveInfinity, volume = Math.Abs(real.Determinant()) / translations.Length; // volume = 基本単位胞の体積 (nm³)。|G| × volume = 面内の単位胞の面積
        if (plane is { } given) { (best, n) = (given, Primitive(given.H, given.K, given.L)); if (n == null || !((mat * given).Z < -0.1 * Length(mat * given))) throw new ArgumentException("The layers cannot be parallel to this lattice plane."); }
        else
            for (int m = 2; ; m *= 2)
            {
                int Bound(double axis) => (int)Math.Min(m, cost * axis); double[] axes = [Length(real * new Vector3DBase(1, 0, 0)), Length(real * new Vector3DBase(0, 1, 0)), Length(real * new Vector3DBase(0, 0, 1))];
                int hs = Bound(axes[0]), ks = Bound(axes[1]), ls = Bound(axes[2]);
                for (int h = -hs; h <= hs; h++) for (int k = -ks; k <= ks; k++) for (int l = -ls; l <= ls; l++)
                        {
                            var g = mat * (h, k, l); double length = Length(g); if (!(-g.Z > 0.8 * length)) continue; // 約 37° 以内
                            // 等しい列 (Column) と、表面の高さ (Entries) を平均した像は、面を替えてもほぼ変わらないので (傾き 35° までの面で 0.2〜0.6 %)、計算の速い、面積の小さい面を選ぶ。面積が 0.3 nm² より小さくなっても、速さはあまり変わらない。
                            // 傾いた面では、同じ層の中の原子の高さがそろわず、層が細かく分かれるので、傾きにも罰をかける (261226Cl 変更。頑火輝石 [110]・[211]、パイロープ [210] では、同じ日のほかの高速化と合わせて、20 nm の HAADF が 3〜6 倍速くなった)
                            //double tilt = Math.Atan2(Math.Sqrt(g.X * g.X + g.Y * g.Y), -g.Z), c = length * (1 + tilt * tilt / 0.04); // 261225Cl 変更前
                            //double tilt = Math.Atan2(Math.Sqrt(g.X * g.X + g.Y * g.Y), -g.Z), c = length * Math.Pow(1 + tilt * tilt / 0.12 * (1 + 10 / (g.Z * g.Z)), 2.0 / 3); // 261226Cl 変更前
                            double tilt = Math.Atan2(Math.Sqrt(g.X * g.X + g.Y * g.Y), -g.Z), c = (length + 0.3 / volume) * (1 + tilt * tilt / 0.2);
                            if (c < cost * (1 - 1e-9) && Primitive(h, k, l) is { } p) (best, n, cost) = ((h, k, l), p, c);
                        }
                if (cost * axes.Max() < m + 1) break;
                if (m >= 64 * fold) { if (n != null) break; throw new InvalidOperationException("No lattice plane was found near the plane normal to the beam."); }
            }

        // 2. 面内の並進 t1・t2 (n·t = 0) と、隣の面への並進 t3 (n·t = 1)
        long[] t1, t2, t3; var (u, v, w) = (n![0], n[1], n[2]); long gcd = IntegerLattice.ExtGcd(u, v).Gcd;
        if (gcd == 0) (t1, t2, t3) = ([1, 0, 0], [0, 1, 0], [0, 0, w]); // w = ±1
        else
        {
            long up = u / gcd, vp = v / gcd; var (_, al, be) = IntegerLattice.ExtGcd(up, vp); var (_, x, y) = IntegerLattice.ExtGcd(gcd, w);
            (t1, t2, t3) = ([vp, -up, 0], [w * al, w * be, -gcd], [al * x, be * x, y]);
        }
        double[] f1 = Dual(t1[0], t1[1], t1[2]), f2 = Dual(t2[0], t2[1], t2[2]), f3 = Dual(t3[0], t3[1], t3[2]);
        // 基底の選び方・原子の並び順は、結晶の中の長さと角だけで決める (射影した長さで決めると、ごく小さな傾きで等しい長さの大小が入れ替わり、並びも乱数の割り当ても変わってしまう)
        Vector3DBase Lab(double[] f) => real * new Vector3DBase(f[0], f[1], f[2]);
        double Dot(double[] p, double[] q) { var (x, y) = (Lab(p), Lab(q)); return x.X * y.X + x.Y * y.Y + x.Z * y.Z; }
        static double[] Add(double[] p, double[] q, double m) => [p[0] + m * q[0], p[1] + m * q[1], p[2] + m * q[2]];
        for (int iter = 0; iter < 1000; iter++) // 基底の簡約 (Lagrange–Gauss)
        {
            if (Dot(f1, f1) > Dot(f2, f2) * (1 + 1e-9)) (f1, f2) = (f2, f1);
            double mu = Dot(f1, f2) / Dot(f1, f1); if (Math.Abs(mu) < 0.5 + 1e-9) break;
            f2 = Add(f2, f1, -Math.Round(mu));
        }
        if (Lab(f1).X * Lab(f2).Y - Lab(f1).Y * Lab(f2).X < 0) f2 = [-f2[0], -f2[1], -f2[2]];
        double g11 = Dot(f1, f1), g12 = Dot(f1, f2), g22 = Dot(f2, f2), det = g11 * g22 - g12 * g12;
        (double C1, double C2) InPlane(double[] r) { double p = Dot(r, f1), q = Dot(r, f2); return ((p * g22 - q * g12) / det, (q * g11 - p * g12) / det); } // 面内の成分 (法線の成分は数えない)
        { var (c1, c2) = InPlane(f3); f3 = Add(Add(f3, f1, -Math.Floor(c1 + 0.5 - 1e-6)), f2, -Math.Floor(c2 + 0.5 - 1e-6)); }
        var (a1, a2, a3) = (Lab(f1), Lab(f2), Lab(f3)); double g13 = Dot(f1, f3), g23 = Dot(f2, f3), g33 = Dot(f3, f3); var (s1, s2) = InPlane(f3); var normal = mat * best; double gLength = Length(normal), period = 1 / gLength;

        // 3. 1 周期 (1 つの基本単位胞) の原子 r = c₁a₁ + c₂a₂ + h a₃ (h = 高さ / 面間隔)。並進で重なる translations.Length 個ずつを 1 つにする
        var atoms = new List<(double C1, double C2, double H, Occupant Occ)>(); var all = new List<(double C1, double C2, double H)>();
        for (int i = 0; i < cell.Count; i++)
        {
            var (f, occ) = cell[i]; double h = best.H * f[0] + best.K * f[1] + best.L * f[2], m = Math.Floor(h + 1e-6); h -= m; if (h < 1e-6) h = 0;
            var (c1, c2) = InPlane(Add(f, f3, -(m + h))); c1 -= Math.Floor(c1 + 1e-6); c2 -= Math.Floor(c2 + 1e-6);
            if (translations.Length == 1 || all.Where((o, j) => kind[j] == kind[i] && Near(o, (c1, c2, h), 3 * Same) != null).Count() % translations.Length == 0) atoms.Add((c1, c2, h, occ)); all.Add((c1, c2, h));
        }
        if (atoms.Count * translations.Length != cell.Count) throw new InvalidOperationException("The atoms of the crystal do not fit its translations.");
        double Square(double x, double y, double z) => x * x * g11 + y * y * g22 + z * z * g33 + 2 * (x * y * g12 + x * z * g13 + y * z * g23);
        // 位置 q の、p にいちばん近い写し (距離が limit 以内のとき)。結晶の中の 3 次元の距離で測る
        (double C1, double C2, double H)? Near((double C1, double C2, double H) p, (double C1, double C2, double H) q, double limit)
        {
            double d1 = q.C1 - p.C1, d2 = q.C2 - p.C2, d3 = q.H - p.H, least = limit * limit; (double, double, double)? found = null;
            for (int k = (int)Math.Ceiling(-limit / period - d3); k <= limit / period - d3; k++) // 高さの差が limit 以内の周期ごとに、面内でいちばん近いもの (基底は簡約してあるので、丸めた所の隣まで見れば足りる)
            {
                double z = d3 + k, i0 = Math.Round(d1 + z * s1), j0 = Math.Round(d2 + z * s2);
                for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++)
                    {
                        double x = d1 - i0 + i, y = d2 - j0 + j, r2 = Square(x, y, z);
                        if (r2 <= least) (least, found) = (r2, (p.C1 + x, p.C2 + y, p.H + z));
                    }
            }
            return found;
        }

        // 4. 席: 0.1 nm 以内 (水素どうしは 0.07 nm 以内) にあり、占有率の和が 1 を超えない原子は、同時には存在できないので (混じった席、分かれた席)、1 つの席を分け合うとみなす。水素とほかの元素は、隣り合って存在できるので別にする。
        //  近い組から順にまとめる (単位胞の原点や原子の並び順に依らないように)。1 つの席の広がりは 0.2 nm まで。占有率の和が 1 をわずかに (5 % まで) 超えるのは丸めや測定の誤差とみて、和で割る。0.02 nm 以内の、同じ元素の原子と、どちらも満席ではない (水素以外の) 原子は、和がもっと大きくても同じ席とみて、和で割る
        var atom = atoms.OrderByDescending(o => o.Occ.Fraction).ThenByDescending(o => o.Occ.Z).ThenBy(o => Math.Round(o.H, 6)).ThenBy(o => Math.Round(o.C1, 6)).ThenBy(o => o.C2).ToArray(); int[] seat = [.. Enumerable.Range(0, atom.Length)]; // 原子ごとの、席の番号
        (double C1, double C2, double H) Place(int i) => (atom[i].C1, atom[i].C2, atom[i].H); int[] Seat(int i) => [.. Enumerable.Range(0, atom.Length).Where(k => seat[k] == seat[i])];
        var close = from j in Enumerable.Range(0, atom.Length) from i in Enumerable.Range(0, j) let hydrogen = atom[i].Occ.Z == 1 where hydrogen == (atom[j].Occ.Z == 1) && (atom[i].Occ.Fraction + atom[j].Occ.Fraction < 1.05 + 1e-6 || atom[i].Occ.Z == atom[j].Occ.Z || Math.Max(atom[i].Occ.Fraction, atom[j].Occ.Fraction) < 1 - 1e-6)
                    let q = Near(Place(i), Place(j), hydrogen ? 0.07 : 0.1) where q != null let away = Math.Round(Math.Sqrt(Square(q.Value.C1 - atom[i].C1, q.Value.C2 - atom[i].C2, q.Value.H - atom[i].H)), 5) orderby away select (i, j, Same: away <= 0.02);
        foreach (var (i, j, same) in close.ToArray())
        {
            int[] first = Seat(i), second = Seat(j); if (seat[i] == seat[j] || !same && first.Concat(second).Sum(k => atom[k].Occ.Fraction) > 1.05 + 1e-6) continue;
            var (q, o) = (Near(Place(i), Place(j), 0.1)!.Value, atom[j]); double d1 = q.C1 - o.C1, d2 = q.C2 - o.C2, d3 = q.H - o.H; if (first.Any(k => second.Any(l => Square(atom[l].C1 + d1 - atom[k].C1, atom[l].C2 + d2 - atom[k].C2, atom[l].H + d3 - atom[k].H) > 0.2 * 0.2))) continue;
            foreach (int l in second) { atom[l] = (atom[l].C1 + d1, atom[l].C2 + d2, atom[l].H + d3, atom[l].Occ); seat[l] = seat[i]; }
        }
        var groups = atom.Select((o, i) => (Atom: o, Seat: seat[i])).GroupBy(x => x.Seat, x => x.Atom).Select(g => g.ToArray());
        var types = new List<Occupant[]>(); var sites = new List<(double C1, double C2, double H, int Type)>();
        foreach (var g in groups)
        {
            double sum = g.Sum(o => o.Occ.Fraction), full = sum > 1 - 1e-6 ? sum : 1, c1 = g.Sum(o => o.Occ.Fraction * o.C1) / sum, c2 = g.Sum(o => o.Occ.Fraction * o.C2) / sum, h = g.Sum(o => o.Occ.Fraction * o.H) / sum;
            double Offset(double x) => Math.Abs(x) < 1e-6 ? 0 : x;
            Occupant[] occ = [.. g.Select(o => { double d1 = o.C1 - c1, d2 = o.C2 - c2, d3 = o.H - h; return o.Occ with { Fraction = o.Occ.Fraction / full, X = Offset(d1 * a1.X + d2 * a2.X + d3 * a3.X), Y = Offset(d1 * a1.Y + d2 * a2.Y + d3 * a3.Y) }; })
                .OrderByDescending(o => o.Z).ThenBy(o => o.Ion).ThenByDescending(o => Math.Round(o.Fraction, 6)).ThenBy(o => Math.Round(o.X, 5)).ThenBy(o => Math.Round(o.Y, 5)).ThenBy(o => o.Uxx)];
            int type = types.FindIndex(t => Overlap(occ, t, 1, 0, 0, 1, 2 * Same)); // 対称操作の許容の 2 倍までは同じ種類とみなす (こうすると、操作が 1 つの種類を 2 つの種類へ移すことが起こらない)
            if (type < 0) { type = types.Count; types.Add(occ); }
            h -= Math.Floor(h + 1e-6); if (h < 1e-6) h = 0;
            sites.Add((c1 - Math.Floor(c1 + 1e-6), c2 - Math.Floor(c2 + 1e-6), h, type));
        }

        // 5. 高さで層に分ける。層の高さは、席の高さの平均。高さの隙間 (最後の席は、次の周期の最初の席との間) のうち、許す高さの差より広いものと、いちばん広いものでは必ず分け、続いた席の群れを周期の境目で切らない
        sites = [.. sites.OrderBy(s => Math.Round(s.H, 6)).ThenBy(s => Math.Round(s.C1, 6)).ThenBy(s => s.C2)]; double[] space = [.. sites.Select((s, i) => ((i + 1 < sites.Count ? sites[i + 1].H : sites[0].H + 1) - s.H) * period)]; double widest = space.Max(); bool Apart(int i) => space[i] > mergeTolerance + 1e-6 || space[i] > widest - Same;
        var layers = new List<Layer>(); var members = new List<(double C1, double C2, double H, int Type)>(); int last = Enumerable.Range(0, sites.Count).Last(Apart);
        for (int each = 0; each < sites.Count; each++)
        {
            int i = (last + 1 + each) % sites.Count; var s = i > last ? sites[i] with { H = sites[i].H - 1 } : sites[i];
            if (members.Count > 0 && (Apart((i + sites.Count - 1) % sites.Count) || (s.H - members[0].H) * period > mergeTolerance + 1e-6)) Close();
            members.Add(s);
        }
        Close();
        void Close() { layers.Add(new(members.Average(s => s.H) * period, [.. members.Select(s => new Site(s.Type, s.C1 * a1.X + s.C2 * a2.X + s.H * a3.X, s.C1 * a1.Y + s.C2 * a2.Y + s.H * a3.Y))])); members.Clear(); }
        // 6. 試料の入口は、層の間隔がいちばん広い所。同じ広さの所がいくつもあれば、そこから先の層の重さ (占有率 × Z² の和) と間隔の並びで決める (重い層が先)。どちらも、単位胞の原点の選び方や傾きに左右されない
        double[] Gaps() => [.. layers.Select((l, i) => (i + 1 < layers.Count ? layers[i + 1].Height : period + layers[0].Height) - l.Height)];
        {
            double[] gap = Gaps(), weight = [.. layers.Select(l => l.Sites.Sum(s => types[s.Type].Sum(o => o.Fraction * o.Z * o.Z)))]; double most = gap.Max(); int count = layers.Count;
            // それでも決まらないとき (Si [001] など) は、面内の並び (層 i と、その k 枚先の層の、面内の構造因子の積 conj(F_i)·F_{i+k}。原点をずらしても変わらない) で決める
            double cross = a1.X * a2.Y - a1.Y * a2.X; (int H, int K)[] waves = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2), (2, 1), (1, 2), (2, -1), (1, -2)];
            Complex F(int l, (int H, int K) g) => layers[l % count].Sites.Aggregate(Complex.Zero, (sum, s) => { double x = s.X + l / count * a3.X, y = s.Y + l / count * a3.Y; return sum + Complex.FromPolarCoordinates(types[s.Type].Sum(o => o.Fraction * o.Z), 2 * Math.PI * (g.H * (x * a2.Y - y * a2.X) + g.K * (a1.X * y - a1.Y * x)) / cross); });
            IEnumerable<int> Pattern(int i, int j) => Enumerable.Range(1, count).SelectMany(k => waves.SelectMany(g => { var (p, q) = (Complex.Conjugate(F(i, g)) * F(i + k, g), Complex.Conjugate(F(j, g)) * F(j + k, g)); double small = 1e-3 * (1 + p.Magnitude); return new[] { Math.Abs(p.Real - q.Real) < small ? 0 : p.Real.CompareTo(q.Real), Math.Abs(p.Imaginary - q.Imaginary) < small ? 0 : p.Imaginary.CompareTo(q.Imaginary) }; }));
            int start = Enumerable.Range(0, count).Where(i => gap[(i + count - 1) % count] > most - Same).MaxBy(i => i, Comparer<int>.Create((i, j) => Enumerable.Range(0, count).SelectMany(k => new[] { weight[(i + k) % count] - weight[(j + k) % count], gap[(i + k) % count] - gap[(j + k) % count] }).Select(x => Math.Abs(x) < 1e-3 ? 0 : Math.Sign(x)).Concat(Pattern(i, j)).FirstOrDefault(x => x != 0)));
            layers = [.. layers.Skip(start), .. layers.Take(start).Select(l => new Layer(l.Height + period, [.. l.Sites.Select(s => s with { X = s.X + a3.X, Y = s.Y + a3.Y })]))];
        }
        // 7. 261225Cl 追加: 原子の列の向き。ビームに近い並進のうち、短くて傾きの小さいもの。傾き 20 mrad で長さ 2 倍と同じ重みにすると、[001] から 2° ほど傾けても [001] を選び、[1 3 7] のような長い晶帯軸にぴったり合わせたときは、その軸を選ぶ。
        //    傾きが 50 mrad を超えるか、周期が 4 nm を超えるなら、列として扱わない
        (int U, int V, int N) column = (0, 0, 1); (double Length, double Angle) axis = (0, 0);
        {
            double cross = a1.X * a2.Y - a1.Y * a2.X, least = double.PositiveInfinity;
            for (int m = 1; m * period < Math.Min(least, 4); m++)
            {
                double c1 = -m * (a3.X * a2.Y - a3.Y * a2.X) / cross, c2 = -m * (a1.X * a3.Y - a1.Y * a3.X) / cross;
                for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++)
                    {
                        var (p, q) = ((int)Math.Round(c1) + i, (int)Math.Round(c2) + j); var r = a1 * p + a2 * q + a3 * m; double angle = Math.Atan2(Math.Sqrt(r.X * r.X + r.Y * r.Y), Math.Abs(r.Z)), value = Length(r) * (1 + angle * angle / 4e-4);
                        if (angle < 0.05 && Length(r) < 4 && value < least * (1 - 1e-9)) (least, column, axis) = (value, (p, q, m), (Length(r), angle));
                    }
            }
        }
        var stack = new StemStack
        {
            Column = average ? column : (0, 0, 1), Axis = axis,
            Plane = best, Tilt = Math.Atan2(Math.Sqrt(normal.X * normal.X + normal.Y * normal.Y), -normal.Z), A1 = (a1.X, a1.Y), A2 = (a2.X, a2.Y), Shift = (a3.X, a3.Y), Period = period, Width = (Math.Sqrt(det / g22), Math.Sqrt(det / g11)),
            Layers = [.. layers], Gap = Gaps(), Types = [.. types], Limited = string.Join(", ", limited),
            K = UniversalConstants.Convert.EnergyToElectronWaveNumber(voltage), nx = normal.X / gLength, ny = normal.Y / gLength, nb = -normal.Z / gLength,
        };
        stack.cuts = stack.Cuts();
        if (stack.Types.Any(t => t.Any(o => o.Ion != 0)))
        {
            // 単極子の項は、単位胞が中性のときだけ加える (ほかの計算と同じ)。電荷は、席にまとめた後の (占有率の和を直した) 原子で数える
            bool monopole = ions == ElasticIonModel.IonFull && Math.Abs(stack.Layers.Sum(l => l.Sites.Sum(x => stack.Types[x.Type].Sum(o => o.Fraction * AtomStatic.ElectronScatteringPeng[o.Z][o.Ion].Valence)))) <= 1e-6;
            stack.ionic = [.. Enumerable.Range(0, stack.Layers.Length).Select(l => stack.Ionic(l, voltage, monopole))];
        }
        return stack;
    }

    /// <summary>並進・対称操作で重なるとみなす、位置のずれの許容 (nm)</summary>
    const double Same = 1e-4;
    /// <summary>単位胞の中の、結晶をそれ自身に (原子を 1 対 1 に) 重ねる並進 (分率座標、0 を含む) と、原子の種類の番号。心出しのほか、空間群に現れないもの (P 1 で書いた結晶など) も見つける。候補は、いちばん数の少ない種類の原子の、位置の差</summary>
    static (double[][] Translations, int[] Kind) Translations(List<(double[] F, Occupant Occ)> cell, Matrix3D real)
    {
        var kinds = new List<Occupant>(); int[] kind = [.. cell.Select(x => { int i = kinds.FindIndex(k => Overlap([x.Occ], [k], 1, 0, 0, 1, Same)); if (i < 0) { i = kinds.Count; kinds.Add(x.Occ); } return i; })]; var same = Enumerable.Range(0, cell.Count).ToLookup(i => kind[i]);
        static double[] Plus(double[] p, double[] t, int n) => [p[0] + n * t[0], p[1] + n * t[1], p[2] + n * t[2]];
        bool Meet(double[] p, double[] q) { double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2]; var v = real * new Vector3DBase(x - Math.Round(x), y - Math.Round(y), z - Math.Round(z)); return v.X * v.X + v.Y * v.Y + v.Z * v.Z < Same * Same; }
        bool Fits(double[] t) { var rest = same.ToDictionary(g => g.Key, g => g.ToList()); return Enumerable.Range(0, cell.Count).All(i => { var moved = Plus(cell[i].F, t, 1); var list = rest[kind[i]]; int at = list.FindIndex(k => Meet(moved, cell[k].F)); if (at >= 0) list.RemoveAt(at); return at >= 0; }); }
        double[] zero = [0, 0, 0]; List<double[]> group = [zero]; int[] rare = [.. same.MinBy(g => g.Count())!];
        foreach (int j in rare.Skip(1))
        {
            var t = Plus(cell[j].F, cell[rare[0]].F, -1); if (group.Exists(g => Meet(g, t)) || !Fits(t)) continue;
            int order = Enumerable.Range(2, rare.Length).FirstOrDefault(n => Meet(Plus(zero, t, n), zero)); if (order == 0) continue;
            t = [.. t.Select(x => Math.Round(x * order) / order)]; double[][] old = [.. group]; for (int n = 1; !old.Any(g => Meet(g, Plus(zero, t, n))); n++) group.AddRange(old.Select(g => Plus(g, t, n)));
        }
        return ([.. group], kind);
    }
    /// <summary>席を占める原子の一覧 from を行列 [[xx, xy], [yx, yy]] で移すと、to と 1 対 1 に重なるか (順番は問わない)。limit = 位置のずれの許容 (nm)</summary>
    static bool Overlap(Occupant[] from, Occupant[] to, double xx, double xy, double yx, double yy, double limit)
    {
        if (from.Length != to.Length) return false; var rest = to.ToList();
        return from.All(o =>
        {
            double x = xx * o.X + xy * o.Y, y = yx * o.X + yy * o.Y, uxx = xx * xx * o.Uxx + 2 * xx * xy * o.Uxy + xy * xy * o.Uyy, uyy = yx * yx * o.Uxx + 2 * yx * yy * o.Uxy + yy * yy * o.Uyy, uxy = xx * yx * o.Uxx + (xx * yy + xy * yx) * o.Uxy + xy * yy * o.Uyy;
            int i = rest.FindIndex(p => o.Z == p.Z && o.Ion == p.Ion && o.Part == p.Part && Math.Abs(o.Fraction - p.Fraction) < 0.01 * limit && (x - p.X) * (x - p.X) + (y - p.Y) * (y - p.Y) < limit * limit && Math.Abs(uxx - p.Uxx) + Math.Abs(uyy - p.Uyy) + 2 * Math.Abs(uxy - p.Uxy) < limit * (o.Uxx + o.Uyy + 1e-8));
            if (i >= 0) rest.RemoveAt(i); return i >= 0;
        });
    }

    /// <summary>ビームの向きも、どの層も変えない対称操作 1 つ: 位置 R を S·R + t へ移すと、どの層もそれ自身に重なる。
    /// S A₁ = a A₁ + c A₂、S A₂ = b A₁ + d A₂ (整数)、t は nm。向き θ は、回転なら θ + Angle へ、鏡映なら Angle − θ へ移る。Map[層][席] = 移った先の席、Types[種類] = 移った先の種類
    /// <para>らせん・映進は、層を別の層へ移すので使わない。無限に厚い結晶の対称で、決まった層から始まる試料の対称ではない (使うと、入射の方向ごとに違う層から始まる試料の結果を混ぜることになる)。
    /// 261226Cl: 入口の層を変えた試料の像を互いに写すためにだけ使う (<see cref="Turns"/>。Map は、移った先の層の中の席)</para></summary>
    internal sealed record Operation(int A, int B, int C, int D, double X, double Y, bool Mirror, double Angle, int[][] Map, int[] Types)
    {
        int Det => A * D - B * C;
        /// <summary>波数 (h/m₁) B₁ + (k/m₂) B₂ を S で移したものの (h, k)。B₁・B₂ を m₁ × m₂ に細かく分けた格子がそれ自身に重なること (<see cref="Fits"/>)</summary>
        public (int H, int K) Wave(int h, int k, int m1 = 1, int m2 = 1) => ((D * h - C * m1 / m2 * k) * Det, (A * k - B * m2 / m1 * h) * Det);
        public bool Fits(int m1, int m2) => C * m1 % m2 == 0 && B * m2 % m1 == 0;
        /// <summary>先に g、次にこの操作を行ったものが、h と同じか</summary>
        public bool Follows(Operation g, Operation h) => (h.A, h.B, h.C, h.D) == (A * g.A + B * g.C, A * g.B + B * g.D, C * g.A + D * g.C, C * g.B + D * g.D) && g.Types.Select(t => Types[t]).SequenceEqual(h.Types) && g.Map.Select((m, l) => m.Select(j => Map[l][j]).SequenceEqual(h.Map[l])).All(x => x);
    }

    /// <summary>積み重ねをそれ自身に重ねる対称操作 (最初は恒等)。伝播の位相と検出器は法線の傾きの向きにも依るので、傾いたビームでは、その向きを変えない鏡映だけが残る。
    /// 席と種類は 1 対 1 に移ること、操作の集まりが群になる (2 つ続けて行ったものも含まれる) ことを確かめ、群にならなければ恒等だけを返す</summary>
    public Operation[] Symmetry() // 261226Cl 変更: 操作を探す所を Find に分けた
    {
        var result = Find(0); return result.All(g => result.All(h => result.Exists(k => g.Follows(h, k)))) ? [.. result] : [result[0]];
    }

    Operation[]? turns;
    /// <summary>261226Cl 追加: 1 周期を等分した枚数だけ層をずらして重ねる対称操作 (らせん・映進)。最初は恒等で、k 番めは k/(操作の数) 周期のずれ。層 l から始まる試料の像を操作で移すと、ずれた先の層から始まる試料の像になる。無ければ恒等だけ</summary>
    public Operation[] Turns
    {
        get
        {
            if (turns != null) return turns; int m = Layers.Length;
            for (int up = 1; up < m; up++) if (m % up == 0 && Enumerable.Range(1, m / up - 1).Select(k => Find(k * up).FirstOrDefault()).ToArray() is var found && found.All(g => g != null)) return turns = [Find(0)[0], .. found.Select(g => g!)];
            return turns = [Find(0)[0]];
        }
    }

    /// <summary>層 l を層 l + up に重ねる操作。up = 0 では、最初は恒等</summary>
    List<Operation> Find(int up)
    {
        double area = Area, g11 = A1.X * A1.X + A1.Y * A1.Y, g22 = A2.X * A2.X + A2.Y * A2.Y, g12 = A1.X * A2.X + A1.Y * A2.Y;
        bool Whole(double x, double y) // (x, y) が周期の並進か
        {
            double u = (x * A2.Y - y * A2.X) / area, v = (A1.X * y - A1.Y * x) / area; u -= Math.Round(u); v -= Math.Round(v); x = u * A1.X + v * A2.X; y = u * A1.Y + v * A2.Y; return x * x + y * y < Same * Same;
        }
        static bool OneToOne(int[] map) => !map.Contains(-1) && map.Distinct().Count() == map.Length;
        int count = Layers.Length; double Above(int l) => Layers[l % count].Height + l / count * Period; if (Enumerable.Range(0, count).Any(l => Math.Abs(Above(l + up) - Above(up) - Above(l) + Above(0)) > Same || Layers[l].Sites.Length != Layers[(l + up) % count].Sites.Length)) return [];
        Site[] To(int l) => l + up < count ? Layers[l + up].Sites : [.. Layers[l + up - count].Sites.Select(s => s with { X = s.X + Shift.X, Y = s.Y + Shift.Y })]; // 重なる先の席
        var identity = new Operation(1, 0, 0, 1, 0, 0, false, 0, [.. Layers.Select(l => Enumerable.Range(0, l.Sites.Length).ToArray())], [.. Enumerable.Range(0, Types.Length)]);
        var result = up == 0 ? new List<Operation> { identity } : []; var pivot = Layers.SelectMany((l, i) => l.Sites.GroupBy(s => s.Type).Select(g => (Layer: i, Sites: g.ToArray()))).MinBy(x => x.Sites.Length); var from = pivot.Sites[0];
        foreach (var (a, b, c, d) in Enumerable.Range(0, 81).Select(i => (i % 3 - 1, i / 3 % 3 - 1, i / 9 % 3 - 1, i / 27 - 1))) // 簡約した基底なので、等長の操作の成分は −1〜1
        {
            if (up == 0 && (a, b, c, d) == (1, 0, 0, 1) || a * d - b * c is not (1 or -1) || Math.Abs(a * a * g11 + 2 * a * c * g12 + c * c * g22 - g11) + Math.Abs(b * b * g11 + 2 * b * d * g12 + d * d * g22 - g22) + Math.Abs(a * b * g11 + (a * d + b * c) * g12 + c * d * g22 - g12) > 1e-7 * (g11 + g22)) continue;
            // S の行列 = (移った A₁・A₂) × (A₁・A₂ の逆)
            double x1 = a * A1.X + c * A2.X, y1 = a * A1.Y + c * A2.Y, x2 = b * A1.X + d * A2.X, y2 = b * A1.Y + d * A2.Y, xx = x1 * B1.X + x2 * B2.X, xy = x1 * B1.Y + x2 * B2.Y, yx = y1 * B1.X + y2 * B2.X, yy = y1 * B1.Y + y2 * B2.Y;
            if (Math.Abs(xx * nx + xy * ny - nx) + Math.Abs(yx * nx + yy * ny - ny) > 1e-7 || !Whole(xx * Shift.X + xy * Shift.Y - Shift.X, yx * Shift.X + yy * Shift.Y - Shift.Y)) continue;
            int[] types = [.. Types.Select(t => Array.FindIndex(Types, u => Overlap(t, u, xx, xy, yx, yy, Same)))]; if (!OneToOne(types)) continue;
            foreach (var to in To(pivot.Layer).Where(s => s.Type == types[from.Type]))
            {
                double tx = to.X - xx * from.X - xy * from.Y, ty = to.Y - yx * from.X - yy * from.Y;
                int[][] map = [.. Layers.Select((l, n) => { var goal = To(n); var used = new bool[goal.Length]; return l.Sites.Select(s => { int j = Enumerable.Range(0, goal.Length).FirstOrDefault(j => !used[j] && goal[j] is var q && q.Type == types[s.Type] && Whole(xx * s.X + xy * s.Y + tx - q.X, yx * s.X + yy * s.Y + ty - q.Y), -1); if (j >= 0) used[j] = true; return j; }).ToArray(); })];
                if (map.All(OneToOne)) { result.Add(new(a, b, c, d, tx, ty, a * d - b * c < 0, Math.Atan2(yx, xx), map, types)); break; } // S が同じ操作は 1 つだけ (2 つあれば、その差は、単位胞より短い並進になる)
            }
        }
        return result;
    }

    /// <summary>層 l の、イオンと中性原子の散乱因子の差 (熱振動で平均したもの) が作る位相の Fourier 係数 [h][k + kMax] (h ≥ 0。(−h, −k) の分も含めて 2 倍してある)。
    /// 差は外側の電子だけから来るので、低い波数に限られる。イオンの表 (Peng) は s = 2 Å⁻¹ あたりから外れるので、s = 1〜1.5 Å⁻¹ で 0 へ落とす。平均 (h = k = 0) は波全体の位相なので入れない</summary>
    Complex[][] Ionic(int l, double voltage, bool monopole)
    {
        const double low = 20, high = 30; double gamma = 1 + UniversalConstants.e0 * voltage * 1E3 / UniversalConstants.m0 / UniversalConstants.c2, scale = 2 * gamma * UniversalConstants.Convert.EnergyToElectronWaveLength(voltage) / Area;
        int hMax = (int)(high * Math.Sqrt(A1.X * A1.X + A1.Y * A1.Y)), kMax = (int)(high * Math.Sqrt(A2.X * A2.X + A2.Y * A2.Y)); var c = new Complex[hMax + 1][];
        for (int h = 0; h <= hMax; h++)
        {
            c[h] = new Complex[2 * kMax + 1];
            for (int k = h == 0 ? 1 : -kMax; k <= kMax; k++)
            {
                double x = h * B1.X + k * B2.X, y = h * B1.Y + k * B2.Y, q2 = x * x + y * y, q = Math.Sqrt(q2); if (q >= high) continue;
                double window = q <= low ? 1 : Math.Pow(Math.Cos(Math.PI / 2 * (q - low) / (high - low)), 2); Complex sum = 0;
                foreach (var s in Layers[l].Sites) foreach (var o in Types[s.Type]) if (o.Ion != 0)
                        {
                            var ion = AtomStatic.ElectronScatteringPeng[o.Z][o.Ion]; double f = ion.Factor(q2 / 4) - AtomStatic.ElectronScatteringPeng[o.Z][0].Factor(q2 / 4) + (monopole ? AtomStatic.MottBetheMonopoleCoefficient * ion.Valence / (q2 / 4) : 0);
                            sum += o.Fraction * f * Math.Exp(-2 * Math.PI * Math.PI * (o.Uxx * x * x + o.Uyy * y * y + 2 * o.Uxy * x * y)) * Complex.FromPolarCoordinates(1, -2 * Math.PI * (x * (s.X + o.X) + y * (s.Y + o.Y)));
                        }
                c[h][k + kMax] = scale * window * sum;
            }
        }
        return c;
    }

    /// <summary>層 l の、位置 (x, y) での、動かない裾の位相の和 (rad)</summary>
    [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveOptimization)]
    public double FarSum(StemSiteTable[] tables, int l, double x, double y)
    {
        double sum = 0, area = Area; const double r = StemSiteTable.FarRadius;
        if (ionic.Length > 0) // Σ_h e^{2πi hu} Σ_k c_hk e^{2πi kv} の実部 (Horner 法)
        {
            var c = ionic[l]; int kMax = c[0].Length / 2; double pu = 2 * Math.PI * (x * A2.Y - y * A2.X) / area, pv = 2 * Math.PI * (A1.X * y - A1.Y * x) / area; Complex u = Complex.FromPolarCoordinates(1, pu), v = Complex.FromPolarCoordinates(1, pv), s = 0;
            for (int h = c.Length - 1; h >= 0; h--) { Complex row = 0; for (int k = 2 * kMax; k >= 0; k--) row = row * v + c[h][k]; s = s * u + row; }
            sum = (s * Complex.FromPolarCoordinates(1, -kMax * pv)).Real;
        }
        int m1 = (int)Math.Ceiling(r * Math.Sqrt(A2.X * A2.X + A2.Y * A2.Y) / area + 0.5), m2 = (int)Math.Ceiling(r * Math.Sqrt(A1.X * A1.X + A1.Y * A1.Y) / area + 0.5);
        foreach (var s in Layers[l].Sites)
        {
            double dx = x - s.X, dy = y - s.Y, n1 = Math.Round((dx * A2.Y - dy * A2.X) / area), n2 = Math.Round((A1.X * dy - A1.Y * dx) / area); dx -= n1 * A1.X + n2 * A2.X; dy -= n1 * A1.Y + n2 * A2.Y;
            for (int i = -m1; i <= m1; i++) for (int j = -m2; j <= m2; j++) { double u = dx - i * A1.X - j * A2.X, v = dy - i * A1.Y - j * A2.Y, d2 = u * u + v * v; if (d2 < r * r) sum += tables[s.Type].FarPhase(Math.Sqrt(d2)); }
        }
        return sum;
    }

    /// <summary>層 l の平均の透過関数 ⟨T⟩ (単位胞の n1 × n2 の格子、[i·n2 + j])。波数の移りが band を超える成分は落とす</summary>
    public Complex[] MeanTransmission(StemSiteTable[] tables, int l, int n1, int n2, double band, ParallelOptions options)
    {
        const int fine = 2; int m1 = fine * n1, m2 = fine * n2; var t = new Complex[m1 * m2]; double area = Area;
        Parallel.For(0, m1, options, i => { for (int j = 0; j < m2; j++) { double u = (double)i / m1, v = (double)j / m2; t[i * m2 + j] = Complex.Exp(Complex.ImaginaryOne * FarSum(tables, l, u * A1.X + v * A2.X, u * A1.Y + v * A2.Y)); } });
        foreach (var s in Layers[l].Sites)
        {
            if (s.Parent >= 0) continue; var f = new Complex[m1 * m2];
            Parallel.For(0, m1, options, i =>
            {
                for (int j = 0; j < m2; j++)
                {
                    int h = i <= m1 / 2 ? i : i - m1, k = j <= m2 / 2 ? j : j - m2; double qx = h * B1.X + k * B2.X, qy = h * B1.Y + k * B2.Y;
                    f[i * m2 + j] = tables[s.Type].MeanTau(qx, qy) / area * Complex.FromPolarCoordinates(1, -2 * Math.PI * (qx * s.X + qy * s.Y));
                }
            });
            Fft2(f, m1, m2, true, options);
            Parallel.For(0, m1, options, i => { for (int j = i * m2; j < (i + 1) * m2; j++) t[j] *= 1 + f[j]; });
        }
        Fft2(t, m1, m2, false, options); var r = new Complex[n1 * n2];
        for (int i = 0; i < m1; i++) for (int j = 0; j < m2; j++)
            {
                int h = i <= m1 / 2 ? i : i - m1, k = j <= m2 / 2 ? j : j - m2; double qx = h * B1.X + k * B2.X, qy = h * B1.Y + k * B2.Y;
                if (qx * qx + qy * qy <= band * band) r[((h % n1) + n1) % n1 * n2 + ((k % n2) + n2) % n2] += t[i * m2 + j] / (m1 * m2);
            }
        Fft2(r, n1, n2, true, options);
        return r;
    }

    /// <summary>席 1 つの、電離の確率の分布 (<see cref="Ionization"/> の、席 1 つの分。席の中心から r での値) の、角の成分 e^{ikφ} (k = 0 〜 orders − 1) [k][動径]: 熱振動の楕円の向きとつぶれ具合 (偶数の k だけ)、原子が席の中心から外れているときは、ずれの向きで決まる。
    /// cut と flat は <see cref="Ionization"/> と同じ (261226Cl StemLadder から移し、入射側でも使う)</summary>
    internal static Complex[][] Density(IEnumerable<Occupant> atoms, IonizationData data, double cut, double[] r, int orders, BesselTable bessel, double flat = 1)
    {
        const int panels = 48; var unit = new MathNet.Numerics.Integration.GaussLegendreRule(0, 1, 8); double[] q = [.. Enumerable.Range(0, panels).SelectMany(i => unit.Abscissas.Select(u => (i + u) / panels * cut))], shape = new double[q.Length]; data.Shape.Evaluate([.. q.Select(u => u / 2)], shape);
        for (int k = 0; k < q.Length; k++) shape[k] *= data.TotalCrossSectionNm2 * 2 * Math.PI * q[k] * unit.Weights[k % 8] / panels * cut * (q[k] > flat * cut ? Math.Pow(Math.Cos(Math.PI / 2 * (q[k] / cut - flat) / (1 - flat)), 2) : 1); var p = Enumerable.Range(0, orders).Select(_ => new Complex[r.Length]).ToArray();
        foreach (var o in atoms)
        {
            double middle = (o.Uxx + o.Uyy) / 2, d = Math.Sqrt((o.Uxx - o.Uyy) * (o.Uxx - o.Uyy) / 4 + o.Uxy * o.Uxy), turn = Math.Atan2(o.Uxy, (o.Uxx - o.Uyy) / 2), off = Math.Sqrt(o.X * o.X + o.Y * o.Y), toward = Math.Atan2(o.Y, o.X); bool aside = off > 1e-4; if (aside || d < 1e-9) d = 0;
            double[][] scaled = d > 0 ? [.. q.Select(x => StemLadder.ScaledBesselI(2 * Math.PI * Math.PI * x * x * d, (orders - 1) / 2))] : []; // e^{−2π²q²·middle} I_n(z) = e^{−2π²q²(middle − d)} · e^{−z}I_n(z)、z = 2π²q²d (つぶれた楕円では I_n(z) があふれるので、e^{−z} を掛けた値で扱う)
            for (int m = 0; m < orders; m++)
            {
                if (m > 0 && !aside && (d == 0 || (m & 1) != 0)) continue; Complex e = Complex.FromPolarCoordinates(1, aside ? -m * toward : -m / 2 * turn);
                double[] g = [.. q.Select((x, k) => shape[k] * o.Fraction * Math.Exp(-2 * Math.PI * Math.PI * (middle - d) * x * x) * (aside ? bessel[m, 2 * Math.PI * x * off] : d > 0 ? scaled[k][m / 2] : 1))];
                for (int i = 0; i < r.Length; i++) { double sum = 0; for (int k = 0; k < g.Length; k++) sum += g[k] * bessel[m, 2 * Math.PI * q[k] * r[i]]; p[m][i] += e * sum; }
            }
        }
        return p;
    }

    /// <summary>層 l を通る電子が、通った位置で data の殻を電離する確率 (熱振動で平均したもの)。単位胞の n1 × n2 の格子の点での値 [i·n2 + j]。面積で積分すると、占有率 × 断面積の和になる。対象の元素が無い層では null。
    /// <para>波数が cut (nm⁻¹) までの成分だけで表す。波の側の帯域が限られているので、これで足りる (波数の差が cut を超える、帯域の端どうしの組の分だけは正しくない。その影響は、格子を細かくしたときとの差で 4e-4 以下)。値だけを見ると、振動の小さい原子の尖った分布では負の所もできる。
    /// flat &lt; 1 なら、cut × flat から cut までの成分をなめらかに 0 へ落とす (負の所が、原子のすぐまわりのわずかな分だけになる)</para></summary>
    public double[]? Ionization(int l, IonizationData data, int n1, int n2, double cut, ParallelOptions options, double flat = 1)
    {
        var groups = Layers[l].Sites.GroupBy(s => s.Type).Select(g => (Atoms: Types[g.Key].Where(o => o.Z == data.Target.Z && o.Part != Part.Thermal).ToArray(), Sites: g.ToArray())).Where(g => g.Atoms.Length > 0).ToArray(); if (groups.Length == 0) return null;
        int m1 = Math.Min((int)(cut * Math.Sqrt(A1.X * A1.X + A1.Y * A1.Y)), (n1 - 1) / 2), m2 = Math.Min((int)(cut * Math.Sqrt(A2.X * A2.X + A2.Y * A2.Y)), (n2 - 1) / 2);
        var f = new Complex[n1 * n2]; double scale = data.TotalCrossSectionNm2 / Area;
        Parallel.For(-m1, m1 + 1, options, h =>
        {
            var s = new double[2 * m2 + 1]; var shape = new double[2 * m2 + 1]; int row = (h < 0 ? h + n1 : h) * n2;
            for (int k = -m2; k <= m2; k++) { double x = h * B1.X + k * B2.X, y = h * B1.Y + k * B2.Y; s[k + m2] = Math.Min(Math.Sqrt(x * x + y * y), cut) / 2; }
            data.Shape.Evaluate(s, shape);
            foreach (var (atoms, sites) in groups) foreach (var o in atoms) foreach (var site in sites)
                    {
                        double px = site.X + o.X, py = site.Y + o.Y; Complex phase = Complex.FromPolarCoordinates(1, -2 * Math.PI * ((h * B1.X - m2 * B2.X) * px + (h * B1.Y - m2 * B2.Y) * py)), step = Complex.FromPolarCoordinates(1, -2 * Math.PI * (B2.X * px + B2.Y * py));
                        for (int k = -m2; k <= m2; k++, phase *= step)
                        {
                            double x = h * B1.X + k * B2.X, y = h * B1.Y + k * B2.Y, q = Math.Sqrt(x * x + y * y) / cut; if (q > 1) continue;
                            f[row + (k < 0 ? k + n2 : k)] += scale * o.Fraction * shape[k + m2] * Math.Exp(-2 * Math.PI * Math.PI * (o.Uxx * x * x + o.Uyy * y * y + 2 * o.Uxy * x * y)) * (q > flat ? Math.Pow(Math.Cos(Math.PI / 2 * (q - flat) / (1 - flat)), 2) : 1) * phase;
                        }
                    }
        });
        Fft2(f, n1, n2, true, options); return [.. f.Select(x => x.Real)];
    }

    /// <summary>2 次元 FFT (規格化なし、[i·n2 + j])。inverse なら e^{+2πi}</summary>
    static void Fft2(Complex[] f, int n1, int n2, bool inverse, ParallelOptions options)
    {
        int w = Vector<double>.Count; Pass(n2, n1, 1, n2); Pass(n1, n2, n2, 1);
        void Pass(int n, int count, int stride, int next) // 長さ n (要素の間隔 stride) の列を count 本 (列の間隔 next)
        {
            var fft = new LaneFft<double>(n);
            Parallel.For(0, (count + w - 1) / w, options, b =>
            {
                using var x = new NativeBuffer<double>(2L * n * w); using var y = new NativeBuffer<double>(2L * n * w); int lanes = Math.Min(w, count - b * w);
                for (int i = 0; i < n; i++) for (int e = 0; e < lanes; e++) { var v = f[(b * w + e) * next + i * stride]; (x.P[2 * i * w + e], x.P[(2 * i + 1) * w + e]) = inverse ? (v.Imaginary, v.Real) : (v.Real, v.Imaginary); }
                var r = (double*)fft.Forward((Vector<double>*)x.P, (Vector<double>*)y.P);
                for (int i = 0; i < n; i++) for (int e = 0; e < lanes; e++) { double re = r[2 * i * w + e], im = r[(2 * i + 1) * w + e]; f[(b * w + e) * next + i * stride] = inverse ? new(im, re) : new(re, im); }
            });
        }
    }

    public override string ToString() => FormattableString.Invariant($"plane ({Plane.H} {Plane.K} {Plane.L}), tilt {Tilt * 1e3:f3} mrad, A1 ({A1.X:f4}, {A1.Y:f4}) A2 ({A2.X:f4}, {A2.Y:f4}) area {Area:f5} nm2, period {Period:f5} nm shift ({Shift.X:f4}, {Shift.Y:f4}), cuts after {string.Join(" ", cuts)} layers, {Layers.Length} layers: ")
        + string.Join(" ", Layers.Select((l, i) => FormattableString.Invariant($"[{l.Height:f4}: {string.Join(" ", l.Sites.Select(s => FormattableString.Invariant($"{string.Join("/", Types[s.Type].Select(o => o.Z))}({s.X:f3},{s.Y:f3})")))}]")));
}
