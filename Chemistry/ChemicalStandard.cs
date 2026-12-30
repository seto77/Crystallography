// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;

namespace Crystallography
{
    [Serializable()]
    public class Element
    {
        /// <summary>原子番号</summary>
        public int Z;

        /// <summary>原子名</summary>
        public string? AtomicName;

        /// <summary>存在度</summary>
        public double MolarAbundance;

        /// <summary>重量比</summary>
        public double WeightRatio;

        /// <summary>原子量</summary>
        public double MolarWeight;

        /// <summary>X線検出時間</summary>
        public double XrayCountTime;

        /// <summary>X線強度</summary>
        public double XrayCPS;

        /// <summary>X線種類</summary>
        public XrayLine Line;

        /// <summary>価数</summary>
        public double Valence;

        public double Kratio;

        /// <summary>電流値</summary>
        public double BeamCurrent;

        /// <summary>この元素が100%存在した場合の強度 (マトリックス効果を考慮しない)</summary>
        public double ApparentFullCPS;

        /// <summary>この元素が100%存在した場合の強度 (マトリックス効果を考慮)</summary>
        public double IdealFullCPS;

        public string? StandardName;

        public double S;
        public double R;
        public double A;
        public double FchGamma;
        public double FcoGamma;

        public Element Clone()
        {
            return Deep.Copy<Element>(this);
        }

        public Element()
        {
        }

        public Element(int atomicNumber, double valence, double molarAbundance = 1, XrayLine line = XrayLine.Ka, double count = 0, double countTime = 1)
        {
            Z = atomicNumber;
            AtomicName = AtomStatic.AtomicName(Z);
            MolarAbundance = molarAbundance;
            Valence = valence;
            MolarWeight = AtomStatic.AtomicWeight(Z);
        }

        public override string ToString()
        {
            // 261230Cl 変更前 (9 行)
            //string? s = AtomicName;
            //if (Line == XrayLine.Ka || Line == XrayLine.Ka1 || Line == XrayLine.Ka2)
            //    s += " Ka";
            //else
            //    s += " La";
            //if (StandardName == null || StandardName.Length == 0)
            //    return s;
            //else
            //    return s + " in " + StandardName;
            // 261230Cl 変更
            var s = AtomicName + (Line is XrayLine.Ka or XrayLine.Ka1 or XrayLine.Ka2 ? " Ka" : " La");
            return string.IsNullOrEmpty(StandardName) ? s : s + " in " + StandardName;
        }
    }

    [Serializable()]
    public class Molecule
    {
        /// <summary>価数</summary>
        public double Valence;

        /// <summary>分子量</summary>
        public double MolarWeight;

        /// <summary>構成元素リスト</summary>
        //public List<Element>? Elements; // 261217Cl 変更前
        public List<Element> Elements = []; // 261217Cl 変更 (N2-30): new Molecule(0)・new Molecule() では null のままで、Contain・Compound.AddMolecule が NRE だった。元素の無い分子は空のリスト

        public string? Formula;

        public double MolarAbundance;
        public double WeightRatio;

        public Molecule Clone()
        {
            return Deep.Copy<Molecule>(this);
        }

        public Molecule()
        { }

        /// <summary>単原子分子のコンストラクタ</summary>
        /// <param name="z">原子番号</param>
        /// <param name="valence">価数</param>
        /// <param name="weightRatio">重量比</param>
        public Molecule(int z, double valence = 0, double weightRatio = 0, double molarAbundance = 0)
        {
            if (z != 0)
            {
                Element e = new Element(z, 0);
                Elements = new List<Element>();
                Elements.Add(e);
                e.MolarAbundance = 1;
                MolarWeight = e.MolarWeight;
                Valence = valence;
                WeightRatio = weightRatio;
                MolarAbundance = molarAbundance;
                Formula = AtomStatic.AtomicName(z);
            }
        }

        /// <summary>複合原子分子</summary>
        /// <param name="formula">組成式(文字列)</param>
        /// <param name="valence">価数</param>
        /// <param name="weightRatio">重量比</param>
        /// <param name="molarAbundance">モル存在度</param>
        public Molecule(string formula, double valence = 0, double weightRatio = 0, double molarAbundance = 0)
        {
            Formula = formula;
            Dictionary<int, double> form = GetFormula(formula);
            // 261230Cl 変更前 (3 行)
            //Elements = new List<Element>();
            //foreach (int n in form.Keys)
            //    Elements.Add(new Element(n, 0, form[n]));
            Elements = [.. form.Select(p => new Element(p.Key, 0, p.Value))]; // 261230Cl 変更
            MolarWeight = 0;
            foreach (Element e in Elements)
                MolarWeight += e.MolarWeight * e.MolarAbundance;
            Valence = valence;
            WeightRatio = weightRatio;
            MolarAbundance = molarAbundance;
        }

        /// <summary>複合原子分子</summary>
        /// <param name="elemenets">Element[] 配列</param>
        /// <param name="valence">価数</param>
        /// <param name="weightRatio">重量比</param>
        /// <param name="molarAbundance">モル存在度</param>
        public Molecule(Element[] elemenets, double valence = 0, double weightRatio = 0, double molarAbundance = 0)
        {
            Formula = "";
            for (int i = 0; i < elemenets.Length; i++)
                Formula += elemenets[i].AtomicName + elemenets[i].MolarAbundance.ToString();
            Elements = new List<Element>();
            Elements.AddRange(elemenets);
            MolarWeight = 0;
            foreach (Element e in Elements)
                MolarWeight += e.MolarWeight * e.MolarAbundance;
            Valence = valence;
            WeightRatio = weightRatio;
            MolarAbundance = molarAbundance;
        }

        /// <summary>原子番号Zの元素を含むかどうか。含んでいたらそのindexを、含んでいなかったら-1を返す</summary>
        public int Contain(int z)
        {
            for (int i = 0; i < Elements!.Count; i++)
                if (Elements[i].Z == z)
                    return i;
            return -1;
        }

        public override string? ToString()
        {
            return Formula;
        }

        public static Molecule[] DefinedIon = new Molecule[]{
            new Molecule("O", -2),
            new Molecule("OH", -1),
            new Molecule("Cl", -1),
            new Molecule("F", -1),
            new Molecule("CO3", -2),
            new Molecule("BO3", -3),
            new Molecule("SO4", -2),
            //new Molecule("PO4", -2  )};
            new Molecule("PO4", -3)}; // 260718Cl: リン酸イオン PO4³⁻ は -3 (SO4 -2 からのコピペで -2 になっていた)

        /// <summary>二つのMoleculeを結合した分子式(文字列)を返す</summary>
        public static string CombineCationAndAnion(Molecule m1, Molecule m2)
        {
            // 261217Cl 追加 (N2-47・N2-109): 組成式の無い分子 (原子番号 0 に後から価数を入れたもの) とは組み合わせない (以前は Count で ArgumentNullException。
            //   null を空として続けると、相手の係数が残りの元素に付いて別の組成式になる)
            if (string.IsNullOrEmpty(m1.Formula) || string.IsNullOrEmpty(m2.Formula)) return "";
            string formula = "";

            if (m1.Valence * m2.Valence < 0)
            {
                double a = Math.Abs(m2.Valence), b = Math.Abs(m1.Valence);
                for (int j = 1; j < 10; j++)
                {
                    a *= j; b *= j;
                    if (a % 1 == 0 && b % 1 == 0)
                    {
                        for (int i = (int)Math.Max(a, b); i >= 1; i--)
                            if (a / i % 1 == 0 && b / i % 1 == 0)
                            {
                                a /= i;
                                b /= i;
                            }
                        break;
                    }
                }
                // 260718Cl: 括弧判定を「文字数>2」から「大文字2個以上(=多元素)」に変更。旧判定は "OH"(2文字2元素) を素通しし Mg(OH)₂ が "MgOH2" になっていた。
                //           OH→(OH)、CO3→(CO3)、Cl→Cl(単元素は括弧なし) が正しく出る。
                //if (a != 1 && m1.Formula.Length > 2) formula += "(" + m1.Formula + ")";
                if (a != 1 && m1.Formula.Count(char.IsAsciiLetterUpper) >= 2) formula += "(" + m1.Formula + ")"; // 261217Cl: 上の検査で null でない (旧 m1.Formula!)
                else formula += m1.Formula;
                if (a != 1) formula += a.ToString();

                //if (b != 1 && m2.Formula.Length > 2) formula += "(" + m2.Formula + ")";
                if (b != 1 && m2.Formula.Count(char.IsAsciiLetterUpper) >= 2) formula += "(" + m2.Formula + ")"; // 261217Cl: 上の検査で null でない (旧 m2.Formula!)
                else formula += m2.Formula;
                if (b != 1) formula += b.ToString();
            }
            return formula;
        }

        /// <summary>文字列を分解して、化学組成を返す。戻り値は、Dictionary<Key, Value> で、Keyには原子番号、Valueにはモル比</summary>
        public static Dictionary<int, double> GetFormula(string str)
        {
            var formula = new Dictionary<int, double>();
            for (int i = 0; i < str.Length; i++)
            {
                if (str[i] >= 'A' && str[i] <= 'Z')
                {
                    int z = 0;
                    if (i + 1 < str.Length && str[i + 1] >= 'a' && str[i + 1] <= 'z')
                        z = AtomStatic.AtomicNumber(str.Substring(i++, 2));
                    else
                        z = AtomStatic.AtomicNumber(str.Substring(i, 1));

                    string numStr = "";
                    while (i + 1 < str.Length && str[i + 1] >= '0' && str[i + 1] <= '9')
                        numStr += str[i++ + 1];
                    //260317Cl 変更: Convert.ToInt32 → int.Parse
                    //int num = numStr.Length == 0 ? 1 : Convert.ToInt32(numStr);
                    int num = numStr.Length == 0 ? 1 : int.Parse(numStr);

                    //260317Cl 変更: ContainsKey+indexer → CollectionsMarshal.GetValueRefOrAddDefault
                    //if (formula.ContainsKey(z))
                    //    formula[z] += num;
                    //else
                    //    formula.Add(z, num);
                    ref var valZ = ref System.Runtime.InteropServices.CollectionsMarshal.GetValueRefOrAddDefault(formula, z, out _);
                    valZ += num;
                }

                if (str[i] == '(')  //かっこの始まりが現れたら
                {
                    int count = 1;
                    for (int j = i + 1; j < str.Length; j++)//対応するかっこの終りをみつける
                    {
                        if (str[j] == '(') count++;
                        else if (str[j] == ')') count--;
                        if (count == 0)//見つかったら
                        {
                            Dictionary<int, double> temp = GetFormula(str.Substring(i + 1, j - i - 1));
                            string numStr = "";
                            while (j + 1 < str.Length && str[j + 1] >= '0' && str[j + 1] <= '9')// ")"のあとが数値だったら
                                numStr += str[j++ + 1];
                            //260317Cl 変更: Convert.ToInt32 → int.Parse
                            int num = numStr.Length == 0 ? 1 : int.Parse(numStr);

                            //260317Cl 変更: ContainsKey+indexer → CollectionsMarshal.GetValueRefOrAddDefault
                            foreach (int n in temp.Keys)
                            {
                                //if (formula.ContainsKey(n))
                                //    formula[n] += num * temp[n];
                                //else
                                //    formula.Add(n, num * temp[n]);
                                ref var valN = ref System.Runtime.InteropServices.CollectionsMarshal.GetValueRefOrAddDefault(formula, n, out _);
                                valN += num * temp[n];
                            }
                            i = j;
                            break;
                        }
                    }
                }
            }
            return formula;
        }
    }

    //CompoundはMoleculeの集合体である. MoleculeはElementの集合体である。
    [Serializable()]
    public class Compound
    {
        public string Name = "";
        public List<Molecule> Molecules = new List<Molecule>();
        public List<Element> Elements = new List<Element>();

        public Molecule MoleculeTotal = new Molecule();
        public Element ElementTotal = new Element();

        public bool WeightMode = true;
        public bool KratioMode = false;
        public double IncidentEnergy = 20;
        public double TakeoffAngle = 35 / 180.0 * Math.PI;

        private int iterationNumber = 10;
        public int IterationNumber { set { iterationNumber = value; } get { return iterationNumber; } }

        override public string ToString()
        {
            return Name;
        }

        public Compound Clone()
        {
            return Deep.Copy<Compound>(this);
        }

        public Compound()
        {
        }

        public Compound(Compound c)
        {
            Name = c.Name;
            Molecules.AddRange(c.Molecules.ToArray());
            Elements.AddRange(c.Elements.ToArray());
            WeightMode = c.WeightMode;
            KratioMode = c.KratioMode;
            IncidentEnergy = c.IncidentEnergy;
            TakeoffAngle = c.TakeoffAngle;
        }

        public Compound(string name)
        {
            Name = name;
        }

        public Compound(string name, Molecule[] molecules, Element[] elements, bool weightMode, bool kratioMode, double incidentEnergy, double takeoffAngle)
        {
            Name = name;
            Molecules.AddRange(molecules);
            Elements.AddRange(elements);
            WeightMode = weightMode;
            KratioMode = kratioMode;
            IncidentEnergy = incidentEnergy;
            TakeoffAngle = takeoffAngle;
            CalculateElementRatio();
        }

        /// <summary>Moleculeを追加する. weightモードではないときは、molarモード. molarモードのときは全てのMoleculeのweight値を再計算する.</summary>
        public void AddMolecule(Molecule e, bool calcZAFParameters = true, bool calcIdealAndApparentIntensity = true)
        {
            Molecules.Add(e);
            CalculateElementRatio();
            if (calcZAFParameters)
                CalculateZAFParameters();
            if (calcIdealAndApparentIntensity)
                CaluculateIdealIntensity();
        }

        public void AddMolecule(Molecule[] e, bool calcZAFParameters = true, bool calcIdealAndApparentIntensity = true)
        {
            Molecules.AddRange(e);
            CalculateElementRatio();
            if (calcZAFParameters)
                CalculateZAFParameters();
            if (calcIdealAndApparentIntensity)
                CaluculateIdealIntensity();
        }

        public void ReplaceMolecules(Molecule m, int p, bool calcZAFParameters = true, bool calcIdealAndApparentIntensity = true)
        {
            if (p < Molecules.Count)
                Molecules[p] = m;
            CalculateElementRatio();
            if (calcZAFParameters)
                CalculateZAFParameters();
            if (calcIdealAndApparentIntensity)
                CaluculateIdealIntensity();
        }

        public void RemoveMoleculeAll()
        {
            Molecules.Clear();
        }

        /// <summary>index位置のMoleculeを削除. indexが不正の時は何もしない</summary>
        public void RemoveMoleculeAt(int index)
        {
            if (index < Molecules.Count && index >= 0)
                Molecules.RemoveAt(index);
            CalculateElementRatio();
        }

        public void CalculateElementRatio()
        {
            for (int i = 0; i < Elements.Count; i++)
            {
                Elements[i].WeightRatio = 0;
                Elements[i].MolarAbundance = 0;
                Elements[i].StandardName = this.Name;
                if (!Molecules.Any(m => m.Elements!.Any(e => e.Z == Elements[i].Z)))
                    Elements.RemoveAt(i--);
            }

            if (WeightMode)
            {
                double totalMol = 0;
                //for (int i = 0; i < Molecules.Count; i++) // 261217Cl 変更前 (5 行)
                //    totalMol += Molecules[i].WeightRatio / Molecules[i].MolarWeight;
                //if (totalMol > 0)
                //    for (int i = 0; i < Molecules.Count; i++)
                //        Molecules[i].MolarAbundance = Molecules[i].WeightRatio / Molecules[i].MolarWeight / totalMol;
                // 261217Cl 変更 (N2-84): 分子量 0 の分子 (元素の無い new Molecule(0)) は合計にも規格化にも入れない (0/0 の NaN で合計が NaN になり、
                //   ほかの分子のモル比が更新されずに古い値が残っていた)。その分子のモル比は 0
                for (int i = 0; i < Molecules.Count; i++)
                    if (Molecules[i].MolarWeight > 0)
                        totalMol += Molecules[i].WeightRatio / Molecules[i].MolarWeight;
                    else
                        Molecules[i].MolarAbundance = 0; // 261217Cl 追加 (N2-88): 合計が 0 で下の規格化をしないときも、分子量 0 の分子のモル比は 0
                if (totalMol > 0)
                    for (int i = 0; i < Molecules.Count; i++)
                        Molecules[i].MolarAbundance = Molecules[i].MolarWeight > 0 ? Molecules[i].WeightRatio / Molecules[i].MolarWeight / totalMol : 0;
            }
            else
            {
                double totalWeight = 0;
                for (int i = 0; i < Molecules.Count; i++)
                    totalWeight += Molecules[i].MolarWeight * Molecules[i].MolarAbundance;
                if (totalWeight > 0)
                    for (int i = 0; i < Molecules.Count; i++)
                        Molecules[i].WeightRatio = Molecules[i].MolarWeight * Molecules[i].MolarAbundance / totalWeight;
            }

            foreach (Molecule m in Molecules)
                foreach (Element e in m.Elements!)
                {
                    int j = Elements.FindIndex(e1 => e1.Z == e.Z);
                    if (j >= 0)//見つかったら
                    {
                        Elements[j].WeightRatio += m.WeightRatio * e.MolarAbundance * e.MolarWeight / m.MolarWeight;
                        Elements[j].MolarAbundance += m.MolarAbundance * e.MolarAbundance;
                    }
                    else
                    {
                        Element element = Deep.Copy<Element>(e);
                        element.StandardName = this.Name;
                        Elements.Add(element);
                        Elements[^1].WeightRatio = m.WeightRatio * e.MolarAbundance * e.MolarWeight / m.MolarWeight;
                        Elements[^1].MolarAbundance = m.MolarAbundance * e.MolarAbundance;
                    }
                }

            //酸素を含んでいたら、最後に回す
            for (int i = 0; i < Elements.Count; i++)
                if (Elements[i].Z == 8)
                {
                    Elements.Add(Elements[i]);
                    Elements.RemoveAt(i);
                    break;
                }

            ElementTotal.WeightRatio = ElementTotal.MolarAbundance = 0;
            foreach (Element e in Elements)
            {
                ElementTotal.WeightRatio += e.WeightRatio;
                ElementTotal.MolarAbundance += e.MolarAbundance;
            }
            MoleculeTotal.WeightRatio = MoleculeTotal.MolarAbundance = 0;
            foreach (Molecule m in Molecules)
            {
                MoleculeTotal.WeightRatio += m.WeightRatio;
                MoleculeTotal.MolarAbundance += m.MolarAbundance;
            }
        }

        public void CalculateZAFParameters()
        {
            for (int i = 0; i < Elements.Count; i++)
            {
                //原子番号補正
                Elements[i].S = ZAFCorrection.StoppingFactor(Elements.ToArray(), i, IncidentEnergy);
                Elements[i].R = ZAFCorrection.BackscatteredFactor(Elements.ToArray(), i, IncidentEnergy);

                //吸収補正の計算
                Elements[i].A = ZAFCorrection.AbsorptionCorrectionFunction(Elements.ToArray(), i, IncidentEnergy, TakeoffAngle);

                //蛍光補正
                Elements[i].FchGamma = ZAFCorrection.CharacteristicFluorescenceFactor(Elements.ToArray(), i, IncidentEnergy, TakeoffAngle);
                Elements[i].FcoGamma = ZAFCorrection.ChontinuousFluorescenceFactor(Elements.ToArray(), i, IncidentEnergy, TakeoffAngle);
            }
        }

        public void CaluculateIdealIntensity()
        {
            for (int i = 0; i < Elements.Count; i++)
            {
                Elements[i].ApparentFullCPS = Elements[i].XrayCPS / Elements[i].WeightRatio;
                Elements[i].IdealFullCPS = Elements[i].ApparentFullCPS / (Elements[i].R / Elements[i].S * Elements[i].A * (1 + Elements[i].FchGamma + Elements[i].FcoGamma));
            }
        }

        public void CalculateMatrixCorrection()
        {
            //まず、初期濃度を設定
            for (int i = 0; i < Elements.Count; i++)
                Elements[i].WeightRatio = 0;

            for (int i = 0; i < Elements.Count; i++)
            {
                if (KratioMode)
                    Elements[i].XrayCPS = Elements[i].ApparentFullCPS * Elements[i].Kratio;
                else
                    Elements[i].Kratio = Elements[i].XrayCPS / Elements[i].ApparentFullCPS;
            }

            for (int i = 0; i < Elements.Count; i++)
            {
                if (Elements[i].ApparentFullCPS != 0)//スタンダード登録されている元素であれば
                {
                    for (int j = 0; j < Molecules.Count; j++) //その元素が入力されている分子を探して、
                    {
                        int k = Molecules[j].Contain(Elements[i].Z);
                        if (k >= 0)//見つかったら
                        {
                            Molecules[j].WeightRatio = Molecules[j].MolarWeight / (Molecules[j].Elements![k].MolarWeight * Molecules[j].Elements![k].MolarAbundance) * Elements[i].XrayCPS / Elements[i].ApparentFullCPS;
                            break;
                        }
                    }
                }
            }
            // 261230Cl 変更前 (3 行)
            //double[] beforeWeight = new double[Molecules.Count];
            //for (int i = 0; i < Molecules.Count; i++)
            //    beforeWeight[i] = Molecules[i].WeightRatio;
            double[] beforeWeight = [.. Molecules.Select(m => m.WeightRatio)]; // 261230Cl 変更

            //与えられた重量比に従って、ZAF値を計算
            for (int n = 0; n < IterationNumber; n++)
            {
                CalculateElementRatio();
                //totalを1に規格化 (261230Cl 訂正)
                double weightTotal = 0;
                for (int i = 0; i < Molecules.Count; i++)
                    weightTotal += Molecules[i].WeightRatio;
                for (int i = 0; i < Molecules.Count; i++)
                    Molecules[i].WeightRatio /= weightTotal;

                CalculateZAFParameters();
                for (int i = 0; i < Elements.Count; i++)
                    if (Elements[i].ApparentFullCPS != 0)//スタンダード登録されている元素であれば
                    {
                        for (int j = 0; j < Molecules.Count; j++) //その元素が入力されている分子を探して、
                        {
                            int k = Molecules[j].Contain(Elements[i].Z);
                            if (k >= 0)//見つかったら
                            {
                                double zaf = Elements[i].R / Elements[i].S * Elements[i].A * (1 + Elements[i].FchGamma + Elements[i].FcoGamma);
                                Molecules[j].WeightRatio = Molecules[j].MolarWeight / (Molecules[j].Elements![k].MolarWeight * Molecules[j].Elements![k].MolarAbundance) * Elements[i].XrayCPS / Elements[i].IdealFullCPS / zaf;
                                break;
                            }
                        }
                    }

                //変化率がすべての分子で0.1%以下になったら終了 (261230Cl 訂正)
                bool flag = true;
                for (int i = 0; i < Molecules.Count && flag; i++)
                    if (Math.Abs(beforeWeight[i] - Molecules[i].WeightRatio) / Molecules[i].WeightRatio > 0.001)
                        flag = false;
                if (flag)
                    break;
                else
                    for (int i = 0; i < Molecules.Count; i++)
                        beforeWeight[i] = Molecules[i].WeightRatio;
            }
            CalculateElementRatio();
        }
    }

    public static class ZAFCorrection
    {
        /// <summary>連続X線による蛍光励起補正</summary>
        public static double ChontinuousFluorescenceFactor(Element[] elements, int index, double E0, double TakeoffAngle)
        {
            int zA = elements[index].Z;
            // 261230Cl 変更前 (7 行)
            //XrayLineEdge edgeA = XrayLineEdge.K;
            //XrayLine lineA = XrayLine.Ka;
            //if (elements[index].Line == XrayLine.La1 || elements[index].Line == XrayLine.La2 || elements[index].Line == XrayLine.Lb1 || elements[index].Line == XrayLine.Lb2)
            //{
            //    edgeA = XrayLineEdge.L3;
            //    lineA = XrayLine.La1;
            //}
            // 261230Cl 変更
            var (edgeA, lineA) = elements[index].Line is XrayLine.La1 or XrayLine.La2 or XrayLine.Lb1 or XrayLine.Lb2
                ? (XrayLineEdge.L3, XrayLine.La1) : (XrayLineEdge.K, XrayLine.Ka);
            double EcA = AtomStatic.CharacteristicXrayEnergy(zA, edgeA);
            double E = AtomStatic.CharacteristicXrayEnergy(zA, elements[index].Line);

            double c = lineA == XrayLine.Ka ? 4.34E-6 : 3.13E-6;

            double mu_rhoAAe = AtomStatic.MassAbsorption(EcA, zA);
            double mu_rhoUnkAe = 0;
            double mu_rhoUnkA = 0;
            double zAve = 0;
            for (int i = 0; i < elements.Length; i++)
            {
                mu_rhoUnkAe += elements[i].WeightRatio * AtomStatic.MassAbsorption(EcA, elements[i].Z);
                mu_rhoUnkA += elements[i].WeightRatio * AtomStatic.MassAbsorption(E, elements[i].Z);
                zAve += elements[i].WeightRatio * elements[i].Z;
            }
            double gamma = AtomStatic.AbsorptionJumpRatio(zA, edgeA);
            double gammaMinusOnePerGamma = (gamma - 1) / gamma;
            if (lineA == XrayLine.La1)
                gammaMinusOnePerGamma = (gamma - 1) / gamma / AtomStatic.AbsorptionJumpRatio(zA, XrayLineEdge.L2) / AtomStatic.AbsorptionJumpRatio(zA, XrayLineEdge.L1);

            double chi = mu_rhoUnkA / Math.Sin(TakeoffAngle);
            double g = chi / mu_rhoUnkAe;
            double U0A = E0 / EcA;

            return c * elements[index].MolarWeight * zAve * EcA * mu_rhoAAe / mu_rhoUnkAe * gammaMinusOnePerGamma * Math.Log(1 + g * U0A) / g / U0A;
        }

        // 260718Cl: betaの値を保管するキャッシュ。旧実装は Dictionary[100]+手動lock で、TryGetValue と Dictionary 生成がロック外・Add のみロック内という破綻したプロトコルで、
        //           並行呼び出し時に Dictionary 破損や重複 Add 例外が起き得た。(zB, EcA) キーの ConcurrentDictionary 1個に置換し、GetOrAdd で解決する。
        private static readonly System.Collections.Concurrent.ConcurrentDictionary<(int zB, double EcA), double[]> betaArray = new();

        /// <summary>特性X線による蛍光励起補正</summary>
        public static double CharacteristicFluorescenceFactor(Element[] elements, int index, double E0, double takeoff)
        {
            //まず、被励起X線 A[] と励起X線 B[] の組み合わせを選択

            int zA = elements[index].Z;
            // 261230Cl 変更前 (8 行)
            //XrayLineEdge edgeA = XrayLineEdge.K;
            //XrayLine lineA = XrayLine.Ka;
            //double energyA = AtomStatic.CharacteristicXrayEnergy(zA, elements[index].Line);
            //if (elements[index].Line == XrayLine.La1 || elements[index].Line == XrayLine.La2 || elements[index].Line == XrayLine.Lb1 || elements[index].Line == XrayLine.Lb2)
            //{
            //    edgeA = XrayLineEdge.L3;
            //    lineA = XrayLine.La1;
            //}
            // 261230Cl 変更
            double energyA = AtomStatic.CharacteristicXrayEnergy(zA, elements[index].Line);
            var (edgeA, lineA) = elements[index].Line is XrayLine.La1 or XrayLine.La2 or XrayLine.Lb1 or XrayLine.Lb2
                ? (XrayLineEdge.L3, XrayLine.La1) : (XrayLineEdge.K, XrayLine.Ka);
            double EcA = AtomStatic.CharacteristicXrayEnergy(zA, edgeA);

            double fchGamma = 0;
            double U0A = E0 / EcA;
            double gamma = AtomStatic.AbsorptionJumpRatio(zA, edgeA);
            double gammaMinusOnePerGamma = (gamma - 1) / gamma;
            if (lineA == XrayLine.La1)
                gammaMinusOnePerGamma = (gamma - 1) / gamma / AtomStatic.AbsorptionJumpRatio(zA, XrayLineEdge.L2) / AtomStatic.AbsorptionJumpRatio(zA, XrayLineEdge.L1);

            double mu_rhoUnkA = 0;
            for (int k = 0; k < elements.Length; k++)
                mu_rhoUnkA += elements[k].WeightRatio * AtomStatic.MassAbsorption(energyA, elements[k].Z);

            var sigmaA = 4.5E5 / (Math.Pow(E0, 1.65) - Math.Pow(EcA, 1.65));

            for (int i = 0; i < elements.Length; i++)
            {
                if (i != index)
                {
                    var zB = elements[i].Z;
                    var omega = AtomStaticSub.FluorescentYieldK[zB];
                    double JAwithoutP = 0.5 * gammaMinusOnePerGamma * omega * AtomStatic.AtomicWeight(zA) / AtomStatic.AtomicWeight(zB);

                    //"Kab": beta = 1.1;  "Kb": beta = 0.1; "Lab": beta = 1.4;  "Lb": beta = 0.4;　計算効率を上げるため、一度計算したbetaは再利用する.
                    var beta = betaArray.GetOrAdd((zB, EcA), _ =>
                    {
                        if (EcA < AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.La1)) return new[] { 1.1, 1.4 };
                        else if (EcA < AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.Lb1)) return new[] { 1.1, 0.4 };
                        else if (EcA < AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.Ka1)) return new[] { 1.1 };
                        else if (EcA < AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.Kb1)) return new[] { 0.1 };
                        return Array.Empty<double>();
                    });

                    for (int j = 0; j < beta.Length; j++)//j==0ならK系列, j==1ならL系列
                    {
                        XrayLineEdge edgeB = j == 0 ? XrayLineEdge.K : XrayLineEdge.L3;
                        double EcB = AtomStatic.CharacteristicXrayEnergy(zB, edgeB);
                        double U0B = E0 / EcB;
                        if (E0 > EcB)
                        {
                            double fchCb = elements[i].WeightRatio * beta[j];

                            double P = 1;
                            if (lineA == XrayLine.Ka && j == 1) P = 4.2;
                            else if (lineA == XrayLine.La1 && j == 1) P = 0.24;

                            double JA = JAwithoutP * P;

                            double D = Math.Pow((U0B - 1) / (U0A - 1), 1.67);

                            double energyB = j == 0 ? AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.Ka) : AtomStatic.CharacteristicXrayEnergy(zB, XrayLine.La1);

                            double mu_rhoAB = AtomStatic.MassAbsorption(energyB, zA);
                            double mu_rhoUnkB = 0;
                            for (int k = 0; k < elements.Length; k++)
                                mu_rhoUnkB += elements[k].WeightRatio * AtomStatic.MassAbsorption(energyB, elements[k].Z);

                            double x = mu_rhoUnkA / mu_rhoUnkB / Math.Sin(takeoff);
                            double gx = Math.Log(1 + x) / x;

                            double y = sigmaA / mu_rhoUnkB;
                            double gy = Math.Log(1 + y) / y;

                            fchGamma += 0.5 * fchCb * JA * D * mu_rhoAB / mu_rhoUnkB * (gx + gy);
                        }
                    }
                }
            }
            return fchGamma;
        }

        /// <summary>阻止能</summary>
        public static double StoppingFactor(Element[] elements, int index, double incidentEnergy)
        {
            int z = elements[index].Z;
            XrayLine line = elements[index].Line;
            // 261230Cl 変更前 (3 行)
            //XrayLineEdge edge;
            //if (line == XrayLine.Ka || line == XrayLine.Ka1 || line == XrayLine.Ka2) edge = XrayLineEdge.K;
            //else edge = XrayLineEdge.L3;
            var edge = line is XrayLine.Ka or XrayLine.Ka1 or XrayLine.Ka2 ? XrayLineEdge.K : XrayLineEdge.L3; // 261230Cl 変更
            double s = 0;
            for (int i = 0; i < elements.Length; i++)
                s += elements[i].WeightRatio * AtomStatic.StoppingFactor(AtomStatic.CharacteristicXrayEnergy(z, edge), incidentEnergy, elements[i].Z);
            return s;
        }

        /// <summary>後方散乱係数</summary>
        public static double BackscatteredFactor(Element[] elements, int index, double incidentEnergy)
        {
            int z = elements[index].Z;
            XrayLine line = elements[index].Line;
            // 261230Cl 変更前 (3 行)
            //XrayLineEdge edge;
            //if (line == XrayLine.Ka || line == XrayLine.Ka1 || line == XrayLine.Ka2) edge = XrayLineEdge.K;
            //else edge = XrayLineEdge.L3;
            var edge = line is XrayLine.Ka or XrayLine.Ka1 or XrayLine.Ka2 ? XrayLineEdge.K : XrayLineEdge.L3; // 261230Cl 変更
            double r = 0;
            for (int i = 0; i < elements.Length; i++)
                r += elements[i].WeightRatio * AtomStatic.BackScatteredFactor(AtomStatic.CharacteristicXrayEnergy(z, edge), incidentEnergy, elements[i].Z);
            return r;
        }

        /// <summary>吸収補正の因子 (261230Cl 訂正)</summary>
        public static double AbsorptionCorrectionFunction(Element[] elements, int index, double incidentEnergy, double theta)
        {
            int z = elements[index].Z;

            XrayLine line = elements[index].Line;
            // 261230Cl 変更前 (3 行)
            //XrayLineEdge edge;
            //if (elements[index].Line == XrayLine.Ka || elements[index].Line == XrayLine.Ka1 || elements[index].Line == XrayLine.Ka2) edge = XrayLineEdge.K;
            //else edge = XrayLineEdge.L3;
            var edge = line is XrayLine.Ka or XrayLine.Ka1 or XrayLine.Ka2 ? XrayLineEdge.K : XrayLineEdge.L3; // 261230Cl 変更

            double mu_rho = 0;
            double h = 0;
            for (int i = 0; i < elements.Length; i++)
            {
                mu_rho += elements[i].WeightRatio * AtomStatic.MassAbsorption(AtomStatic.CharacteristicXrayEnergy(z, line), elements[i].Z);
                h += elements[i].WeightRatio * 1.2 * AtomStatic.AtomicWeight(elements[i].Z) / elements[i].Z / elements[i].Z;
            }

            double chi = mu_rho / Math.Sin(theta);
            double ec = AtomStatic.CharacteristicXrayEnergy(z, edge);
            double sigma = 4.5E5 / (Math.Pow(incidentEnergy, 1.65) - Math.Pow(ec, 1.65));
            return (1 + h) / (1 + chi / sigma) / (1 + h * (1 + chi / sigma));
        }
    }
}