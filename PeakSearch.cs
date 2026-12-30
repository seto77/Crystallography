// 261217Cl 変更: null 許容の注釈
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using System;
using System.Collections.Generic;
using System.Drawing;

namespace Crystallography;

public enum PeakFunctionForm
{
    Simple,
    PseudoVoigt,
    Peason,
    SplitPseudoVoigt,
    SplitPearson
}

[Serializable]
public class PeakFunction : IComparable
{
    public PeakFunctionForm Option = PeakFunctionForm.PseudoVoigt;
    public double intensity;
    public double eta;
    public double etaH;
    public double etaL;
    public double Rl;
    public double Rh;
    public double Hk;
    public double X;
    public double Xerr;
    public double Int;
    public double A;
    public double B1, B2, B3;
    public double m;
    public double range;
    public double Residual;
    public bool Success = true;
    public int GroupIndex;
    public Color Color;

    /// <summary>Fitting時に、PeakTop(X値)を探すか。falseの場合は、初期X値をそのまま使う</summary>
    public bool SearchPeakTop { get; set; } = false;

    public int CompareTo(object? o)
    {
        //return X.CompareTo(((PeakFunction)o!).X); // 261217Cl 変更前
        if (o is null) return 1; // 261217Cl 変更 (N2-28): null より大きい (IComparable の約束。以前は NRE)
        return X.CompareTo(((PeakFunction)o).X);
    }

    public PeakFunction()
    {
    }

    public PeakFunction(double X, double Hk, double range, PeakFunctionForm Option)
    {
        this.X = X;
        this.Hk = Hk;
        this.range = range;
        this.Option = Option;
    }

    public PeakFunction Copy()
    {
        return new PeakFunction
        {
            Option = this.Option,
            intensity = this.intensity,
            eta = this.eta,
            etaH = this.etaH,
            etaL = this.etaL,
            Rl = this.Rl,
            Rh = this.Rh,
            X = this.X,
            Hk = this.Hk,
            Int = this.Int,
            A = this.A,//非対称パラメータ
            B1 = this.B1,
            B2 = this.B2,
            B3 = this.B3,
            m = this.m,
            range = this.range
        };
    }

    public int GetParamNumber()
    {
        return Option switch
        {
            PeakFunctionForm.PseudoVoigt or PeakFunctionForm.Peason => 4,
            PeakFunctionForm.SplitPseudoVoigt or PeakFunctionForm.SplitPearson => 6,
            _ => int.MinValue
        };
    }

    public void RenewParameter()
    {
        if (Option == PeakFunctionForm.Peason)
            RenewParamPearsonIV();
        else if (Option == PeakFunctionForm.SplitPseudoVoigt)
            RenewParamSplitPseudoVoigt();
        else if (Option == PeakFunctionForm.SplitPearson)
            RenewParamSplitPearsonIV();
    }

    public double GetValue(double x, bool IsNewParamNeeded, bool withBackground = false)
    {
        if (IsNewParamNeeded)
            RenewParameter();
        var y = Option switch
        {
            PeakFunctionForm.PseudoVoigt => PseudoVoigt(x),
            PeakFunctionForm.Peason => PeasonIV(x),
            PeakFunctionForm.SplitPseudoVoigt => SplitPseudoVoigt(x),
            PeakFunctionForm.SplitPearson => SplitPearsonIV(x),
            _ => 0
        };

        if (withBackground)
            y += B1 + B2 * (x - X);
        return y;
    }

    public double[]? GetDifferentialValue(double x, bool IsNewParamNeeded)
    {
        int n = GetParamNumber();
        if (n < 0) { if (IsNewParamNeeded) RenewParameter(); return null; }
        var d = new double[n];
        GetDifferentialValue(x, IsNewParamNeeded, d);
        return d;
    }

    /// <summary>偏微分値を呼び出し側バッファ d へ書き込む (割り当てなし版)。d は GetParamNumber() 以上の長さが必要。260718Cl 追加</summary>
    public void GetDifferentialValue(double x, bool IsNewParamNeeded, Span<double> d)
    {
        if (IsNewParamNeeded)
            RenewParameter();

        switch (Option)
        {
            case PeakFunctionForm.PseudoVoigt: differentialPseudoVoigt(x, d); break;
            case PeakFunctionForm.Peason: differectialPeasonIV(x, d); break;
            case PeakFunctionForm.SplitPseudoVoigt: differentialSplitPseudoVoigt(x, d); break;
            case PeakFunctionForm.SplitPearson: differentialSplitPearsonIV(x, d); break;
        }
    }

    public double GetIntegral()
    {
        if (Option == PeakFunctionForm.PseudoVoigt)
            return Int;
        else if (Option == PeakFunctionForm.SplitPseudoVoigt)
            return Int * Hk * PI / 2 * (1 / (1 + Math.Exp(-A)) / (etaL + SqrtLn2PI * (1 - etaL)) + 1 / (1 + Math.Exp(A)) / (etaH + SqrtLn2PI * (1 - etaH)));
        else if (Option == PeakFunctionForm.Peason)
            return Hk * Int * Math.Sqrt(Math.PI) * GammaFunction.gamma(m - 0.5) / 2 / Math.Sqrt(Math.Pow(2, 1 / m) - 1) / GammaFunction.gamma(m);
        else if (Option == PeakFunctionForm.SplitPearson)
        {
            double gh1 = GammaFunction.gamma(Rh);
            double gh2 = GammaFunction.gamma(Rh - 0.5);
            double gl1 = GammaFunction.gamma(Rl);
            double gl2 = GammaFunction.gamma(Rl - 0.5);
            double a1 = Math.Pow(2, 1 / Rl);
            double a2 = Math.Pow(2, 1 / Rh);
            //return ((gh2 / (Math.Sqrt(-1 + a2) * gh1) + (A * gl2) / (Math.Sqrt(-1 + a1) * gl1)) * Hk * Int * Math.Sqrt(Math.PI)) / (2 * (1 + A));
            // 261105Cl A → e^A。低角側の半値半幅は Hk/(1+e^-A)、高角側は Hk/(1+e^A) (Z1, Z2 参照) なので、∫f dx = √π·Hk·Int/(2(1+e^A))·[Γ(Rh-½)/(Γ(Rh)√(2^(1/Rh)-1)) + e^A·Γ(Rl-½)/(Γ(Rl)√(2^(1/Rl)-1))]
            var expA = Math.Exp(A); // 261105Cl 追加
            return ((gh2 / (Math.Sqrt(-1 + a2) * gh1) + (expA * gl2) / (Math.Sqrt(-1 + a1) * gl1)) * Hk * Int * Math.Sqrt(Math.PI)) / (2 * (1 + expA)); // 261105Cl
        }
        else
            return 0;
    }

    private const double SqrtLn2PI = 1.4756646266356059;// Math.Sqrt(Math.Log(2) * Math.PI)
    private const double SqrtLn2PerPI = 0.46971863934982566;// Math.Sqrt(Math.Log(2) / Math.PI);
    private const double Ln2 = 0.69314718055994529;// Math.Log(2);
    private const double Ln2Pow15 = 0.57708288138613972;// Math.Sqrt(Ln2) * Ln2;
    private const double PI = Math.PI;
    private const double SqrtPI = 1.7724538509055159;// Math.Sqrt(PI);

    private double Z1, Z2, a1, a2, a3, a4, a5, a6, a7, a8, a9, b, b1, b2, b3, b4, b5, b6, b7;

    //Pseudo Voigt ここから
    private double PseudoVoigt(double x)
    {
        var fourx2PerHk2 = 4 * (x - X) * (x - X) / Hk / Hk;
        return Int * ((eta / Math.PI / (1 + fourx2PerHk2) + (1 - eta) * SqrtLn2PerPI * Math.Exp(-Ln2 * fourx2PerHk2)) * 2 / Hk);
    }

    private void differentialPseudoVoigt(double x, Span<double> d) // 260718Cl: return [...] (double[] 割り当て) を Span への書き込みに変更 (式は不変)
    {
        var tmp3 = 4 * (X - x) * (X - x);
        var tmp2 = Hk * Hk;
        var tmp1 = tmp3 / tmp2;
        var tmp4 = 1 / (1 + tmp1);
        var tmp5 = SqrtLn2PI * Math.Exp(-Ln2 * tmp1);
        var tmp6 = 2.0 / Hk / PI;
        var _eta = 1 - eta;
        d[0] = tmp6 * (eta * tmp4 + _eta * tmp5);
        d[1] = Int * tmp6 * (tmp4 - tmp5);
        //d[2] = -2 * Int * (eta * (tmp2 - tmp3) / PI / (tmp2 + tmp3) / (tmp2 + tmp3) + _eta * (tmp2 - 2 * tmp3 * Ln2) / (tmp2 * tmp2) * tmp5);
        d[2] = -2 * Int * (eta * (tmp2 - tmp3) / PI / (tmp2 + tmp3) / (tmp2 + tmp3) + _eta * (tmp2 - 2 * tmp3 * Ln2) / (tmp2 * tmp2) * tmp5 / PI); // 261105Cl ガウス項の /PI が抜けて π 倍になっていた (tmp5 = √(π·ln2)·exp(..) なので √(ln2/π) にするには /π が要る)
        d[3] = Int * 8 * tmp6 * (X - x) / tmp2 * (-eta * tmp4 * tmp4 - _eta * Ln2 * tmp5);
    }
    //Pseudo Voigt ここまで

    //Split Pseudo Voigt ここから
    private void RenewParamSplitPseudoVoigt()
    {
        var exp = Math.Exp(A);
        Z1 = 1 / exp + 1;
        Z2 = exp + 1;
        a1 = etaL - 1;
        a2 = etaH - 1;
        a3 = a1 * SqrtLn2PI;
        a4 = a2 * SqrtLn2PI;
        a5 = 1 / (etaL - a3);
        a6 = 1 / (etaH - a4);
        a7 = 1 / Hk;
        a8 = a1 * Ln2Pow15 * SqrtPI;
        a9 = a2 * Ln2Pow15 * SqrtPI;
    }

    private double SplitPseudoVoigt(double x)
    {
        b = x - X;

        if (b < 0)
        {
            b1 = b * b * a7 * a7 * Z1 * Z1;
            b3 = 1 / (1 + b1);
            b5 = Math.Pow(2, -b1);
            return a5 * (-a3 * b5 + b3 * etaL) * Int;
        }
        else
        {
            b2 = b * b * a7 * a7 * Z2 * Z2;
            b4 = 1 / (1 + b2);
            b6 = Math.Pow(2, -b2);
            return a6 * (-a4 * b6 + b4 * etaH) * Int;
        }
    }

    private void differentialSplitPseudoVoigt(double x, Span<double> d) // 260718Cl: double[] 割り当てを廃し Span へ書き込み (式は不変)
    {
        b = x - X;

        if (b < 0)
        {
            b1 = b * b * a7 * a7 * Z1 * Z1;
            b3 = 1 / (1 + b1);
            b5 = Math.Pow(2, -b1);

            d[0] = a5 * (-(a3 * b5) + b3 * etaL);
            d[1] = 2 * a5 * a7 * a7 * a7 * b * b * (-(a8 * b5) + b3 * b3 * etaL) * Int * Z1 * Z1;
            d[2] = (2 * a5 * b1 * (-(a8 * b5) + b3 * b3 * etaL) * Int) / Z2;
            d[3] = -((a5 * a5 * Int * SqrtLn2PI * ((-1 + b5) * Hk * Hk + b * b * b5 * Z1 * Z1)) / (Hk * Hk + b * b * Z1 * Z1));
            d[4] = 0;
            d[5] = 2 * a5 * a7 * a7 * b * (-(a8 * b5) + b3 * b3 * etaL) * Int * Z1 * Z1;
        }
        else
        {
            b2 = b * b * a7 * a7 * Z2 * Z2;
            b4 = 1 / (1 + b2);
            b6 = Math.Pow(2, -b2);

            d[0] = a6 * (-(a4 * b6) + b4 * etaH);
            d[1] = 2 * a6 * a7 * a7 * a7 * b * b * (-(a9 * b6) + b4 * b4 * etaH) * Int * Z2 * Z2;
            d[2] = (2 * a6 * b2 * (a9 * b6 - b4 * b4 * etaH) * Int) / Z1;
            d[3] = 0;
            d[4] = -((a6 * a6 * Int * SqrtLn2PI * ((-1 + b6) * Hk * Hk + b * b * b6 * Z2 * Z2)) / (Hk * Hk + b * b * Z2 * Z2));
            d[5] = 2 * a6 * a7 * a7 * b * (-(a9 * b6) + b4 * b4 * etaH) * Int * Z2 * Z2;
        }
    }

    //Split Pseudo Voigt ここまで

    //Pearson VII ここから
    private void RenewParamPearsonIV()
    {
        a1 = 1 / Hk;
        a2 = Math.Pow(2, 1.0 / m);
    }

    private double PeasonIV(double x)
    {
        a3 = x - X;
        a4 = a2 - 1;
        a5 = 1 + 4 * a1 * a1 * a3 * a3 * a4;
        a6 = Math.Pow(a5, -m);
        return Int * a6;
    }

    private void differectialPeasonIV(double x, Span<double> d) // 260718Cl: double[] 割り当てを廃し Span へ書き込み (式は不変)
    {
        a3 = x - X;
        a4 = a2 - 1;
        a5 = 1 + 4 * a1 * a1 * a3 * a3 * a4;
        a6 = Math.Pow(a5, -m);
        d[0] = a6;
        d[1] = (8 * a1 * a1 * a1 * a3 * a3 * a4 * a6 * Int * m) / a5;
        d[2] = a6 * Int * ((4 * a2 * a3 * a3 * Ln2) / ((4 * a3 * a3 * a4 + Hk * Hk) * m) - Math.Log(a5));
        d[3] = (8 * a1 * a1 * a3 * a4 * a6 * Int * m) / a5;
    }

    //Pearson VII ここまで

    //Split Pearson VII ここから
    private void RenewParamSplitPearsonIV()
    {
        var exp = Math.Exp(A);
        Z1 = 1 / exp + 1;
        Z2 = exp + 1;
        a1 = Math.Pow(2, 1 / Rl);
        a2 = Math.Pow(2, 1 / Rh);
        a3 = a1 - 1;
        a4 = a2 - 1;
        a5 = 1 / Hk;
        a6 = a3 * a5 * a5;
        a7 = a4 * a5 * a5;
        a8 = Int * Z1 * Z1;
        a9 = Int * Z2 * Z2;
    }

    private double SplitPearsonIV(double x)
    {
        b1 = x - X;
        if (b1 < 0)
            return Int * Math.Pow(1 + a6 * b1 * b1 * Z1 * Z1, -Rl);
        else
            return Int * Math.Pow(1 + a7 * b1 * b1 * Z2 * Z2, -Rh);
    }

    private void differentialSplitPearsonIV(double x, Span<double> d) // 260718Cl: double[] 割り当てを廃し Span へ書き込み (式は不変)
    {
        b1 = x - X;

        if (b1 < 0)
        {
            b2 = 1 + a6 * b1 * b1 * Z1 * Z1;
            b4 = Math.Pow(b2, -Rl);
            b6 = b1 * b1 * b4;

            d[0] = b4;
            d[1] = (2 * a5 * a6 * a8 * b6 * Rl) / b2;
            d[2] = (2 * a6 * a8 * b6 * Rl) / (b2 * Z2);
            d[3] = (a1 * a5 * a5 * a8 * b6 * Ln2) / (b2 * Rl) - b4 * Int * Math.Log(b2);
            d[4] = 0;
            d[5] = (2 * a6 * a8 * b1 * b4 * Rl) / b2;
        }
        else
        {
            b3 = 1 + a7 * b1 * b1 * Z2 * Z2;
            b5 = Math.Pow(b3, -Rh);
            b7 = b1 * b1 * b5;

            d[0] = b5;
            d[1] = (2 * a5 * a7 * a9 * b7 * Rh) / b3;
            d[2] = (-2 * a7 * a9 * b7 * Rh) / (b3 * Z1);
            d[3] = 0;
            d[4] = (a2 * a5 * a5 * a9 * b7 * Ln2) / (b3 * Rh) - b5 * Int * Math.Log(b3);
            d[5] = (2 * a7 * a9 * b1 * b5 * Rh) / b3;
        }
    }

    //Split Pearson VII ここまで
}

public class FittingPeak
{
    //private static readonly double SqrtLn2PI = Math.Sqrt(Math.Log(2) * Math.PI); // 261230Cl 変更前: 下の Ln2 とともに、使っていたのは旧式の Marcal2D だけ (261126Cl にコメントアウト)

    //static double SqrtLn2PerPI = Math.Sqrt(Math.Log(2) / Math.PI);
    //private static readonly double Ln2 = Math.Log(2); // 261230Cl 変更前

    //private static readonly double PI = Math.PI; // 261126Cl 変更前: FittingPeak の中で使っていたのは旧式の Marcal2D だけ

    public FittingPeak()
    {
    }

    //angle から±range内でピークをサーチせよ
    public static PointD FitPeakAsSimple(double angle, double range, PointD[] pt)
    {
        double temp = 0;
        double x = 0;
        for (int i = 0; i < pt.Length; i++)
            if (Math.Abs(pt[i].X - angle) <= range)
                if (temp < pt[i].Y)
                {
                    temp = pt[i].Y;
                    x = pt[i].X;
                }
        return new PointD(x, temp);
    }


    public static void FitPeakThread(List<PointD> pt, bool BackgroundFitting, double RemoveBadSN, ref PeakFunction p)
    {
        var param = new PeakFunction[1];
        param[0] = p;
        FitMultiPeaksThread(pt, BackgroundFitting, RemoveBadSN, ref param);
        p = param[0];
    }


    /// <summary>複数ピークをフィッティングする. 戻り値は、R値</summary>
    /// <param name="_pt">フィッティング対象プロファイルのデータ配列</param>
    /// <param name="BackgroundFitting">バックグラウンドをフィッティングするかどうか</param>
    /// <param name="RemoveBadSN">SN比の悪いピークについてはNaNを返すかどうか</param>
    /// <param name="prms">ピーク関数 格納されている中心値、半値幅、フィッティングRangeを設定しておく</param>
    public static double FitMultiPeaksThread(List<PointD> _pt, bool BackgroundFitting, double RemoveBadSN, ref PeakFunction[] prms)
    {
        //マルカールの方法でPseudoVoigtをとく。高速になるはず

        //MathNet.Numerics.Control.TryUseNativeMKL();//260711Cl 廃止: provider 初期化は MathNetProviderManager.Initialize へ一元化 (呼び出しごとの probe は不要かつ有害)

        var _prms = prms;
        double Failed()//失敗した時に呼び出すローカル関数. パラメータにNaNを代入してから無限大を返す。　
        {
            foreach (var p in _prms)
            {
                p.X = double.NaN;
                p.intensity = double.NaN;
                p.Hk = double.NaN;
            }
            return double.PositiveInfinity;
        }

        foreach (var p in prms)//一旦、全てSuccessをfalseにする。最後まで行ったらTrueにする。
            p.Success = false;

        if (prms.Length == 0)
            return Failed();
        if (_pt == null || _pt.Count < 3)
            return Failed();

        //まずここからプロファイルをとる領域や強度ななどの情報を集める
        var pt = new List<(double X, double Y)>();
        //var PtY = new List<double>();
        double sum = 0;
        double temp = double.NegativeInfinity;
        double tempMin = double.PositiveInfinity;

        //指定された範囲内のプロファイルをptに格納 (261230Cl 訂正)
        for (int i = 0; i < _pt.Count; i++)
            if (_pt[i].X >= Math.Min(prms[0].X - prms[0].range, prms[^1].X - prms[^1].range) && _pt[i].X <= Math.Max(prms[0].X + prms[0].range, prms[^1].X + prms[^1].range))
            {
                pt.Add((_pt[i].X, _pt[i].Y / 1000));
                //PtY.Add(pt[i].Y / 1000);
                sum += _pt[i].Y / 1000;
                if (temp < _pt[i].Y / 1000)
                    temp = _pt[i].Y / 1000;
            }

        for (int i = 0; i < prms.Length; i++)
            if (prms[i].SearchPeakTop)
            {
                var max = double.NegativeInfinity;
                double tempX = 0;
                for (int j = 0; j < pt.Count; j++)
                    //if (pt[j].X >= prms[i].X - prms[i].range && pt[j].X <= prms[0].X + prms[0].range)
                    if (pt[j].X >= prms[i].X - prms[i].range && pt[j].X <= prms[i].X + prms[i].range) // 260718Cl: 探索窓の上限だけ prms[0] 固定だったコピペバグを修正。i 番ピークが 0 番より高角側だと窓が空になり tempX=0 → prms[i].X=0 に破綻していた
                        if (max < pt[j].Y)
                        {
                            max = pt[j].Y;
                            tempX = pt[j].X;
                        }
                prms[i].X = tempX;
            }

        //最も小さい強度を探す
        for (int i = 0; i < _pt.Count; i++)
            if (_pt[i].X >= Math.Min(prms[0].X - prms[0].range, prms[^1].X - prms[^1].range) && _pt[i].X <= Math.Max(prms[0].X + prms[0].range, prms[^1].X + prms[^1].range))
            {
                if (tempMin > _pt[i].Y / 1000)
                    tempMin = _pt[i].Y / 1000;
            }

        if (pt.Count < 3 || (pt[^1].Y == 0 && pt[^2].Y == 0 && pt[^3].Y == 0))
        {
            for (int i = 0; i < prms.Length; i++)
                prms[i].X = prms[i].Int = double.NaN;
            return Failed();
        }
        int length = pt.Count;

        //ここから決めなければいけないパラメータの数を設定する
        int ParamNum = 0;
        for (int i = 0; i < prms.Length; i++)
            ParamNum += prms[i].GetParamNumber();
        if (ParamNum < 0)
        {
            for (int i = 0; i < prms.Length; i++)
            {
                prms[i].X = double.NaN;
                prms[i].Int = double.NaN;
            }
            return Failed();
        }

        var diff = new double[ParamNum + 2, length];
        var Alpha = new DenseMatrix(ParamNum + 2, ParamNum + 2);
        var Beta = new DenseVector(ParamNum + 2);

        var pCurrent = new PeakFunction[prms.Length];
        var pNew = new PeakFunction[prms.Length];
        for (int i = 0; i < prms.Length; i++)
        {
            pCurrent[i] = new PeakFunction();
            pNew[i] = new PeakFunction();
            pCurrent[i] = prms[i].Copy();
        }
        //ここまで

        //Intの値を大雑把に決める
        var peakIntensity = new double[prms.Length];
        for (var i = 0; i < prms.Length; i++)
        {
            var d = double.PositiveInfinity;
            for (int j = 0; j < length; j++)
                if (d > Math.Abs(pt[j].X - prms[i].X))
                {
                    d = Math.Abs(pt[j].X - prms[i].X);
                    peakIntensity[i] = pt[j].Y;
                }
            peakIntensity[i] -= tempMin;
        }
        //相対値として再配分する
        peakIntensity = Statistics.Normarize(peakIntensity);

        double[] ResidualCurrent = GC.AllocateUninitializedArray<double>(length);
        double[] ResidualNew = GC.AllocateUninitializedArray<double>(length);
        double[] IntCurrent = GC.AllocateUninitializedArray<double>(length);
        double[] IntNew = GC.AllocateUninitializedArray<double>(length);
        double ResidualSquareCurrent, ResidualSquareNew = 0, residual = double.NaN; // 261124Cl 変更: 初期値 NaN (C-19 で反復の外でも使う)
        double centerX = (pt[0].X + pt[^1].X) / 2;
        double B1 = 0, B2 = 0, B1_New, B2_New;

        double bestResidual = double.PositiveInfinity;
        int bestInitial = 0, startInitial = 0, endInitial = 11;// 2;

        int counter;
        Span<double> dbuf = stackalloc double[6]; // 260718Cl: 偏微分値の受け皿。外側の Initial ループ・内側の do ループの両方の外で1回だけ確保して再利用 (CA2014 回避)
        for (int Initial = startInitial; Initial < endInitial; Initial++)
        {
            double[] c = Initial switch
            {
                00 => [1, 1, 1],
                01 => [1, 1, 2],
                02 => [1, 1, 0.5],
                03 => [0.5, 1, 1],
                04 => [0.5, 1, 2],
                05 => [0.5, 1, 0.5],
                06 => [2, 1, 1],
                07 => [2, 1, 0.5],
                08 => [2, 1, 2],
                09 => [1, 1.5, 1],
                10 => [1, 0.5, 1],
                _ => [0.5, 1.5, 2]
            };
            //ここから初期値をきめる
            //Xはすでに代入済み
            //Int以外のの初期値を大雑把に決める
            for (int i = 0; i < prms.Length; i++)
            {
                pCurrent[i].X = prms[i].X;
                pCurrent[i].Hk = prms[i].Hk > 0 ? prms[i].Hk * c[0] : prms[i].range * 0.5 * c[0];
                pCurrent[i].eta = pCurrent[i].etaH = pCurrent[i].etaL = 0.5 * c[1];
                pCurrent[i].m = 2 * c[1];
                pCurrent[i].Rl = pCurrent[i].Rh = 2 * c[1];
                pCurrent[i].A = 0;
            }
            B1 = tempMin;
            B2 = 0;
            //Int
            for (int i = 0; i < prms.Length; i++)
            {
                pCurrent[i].Int = 1; //こうしておかないと、pCurrent[i].GetIntegral()がゼロを返してしまう
                pCurrent[i].Int = (sum - tempMin * length) * (pt[1].X - pt[0].X) * peakIntensity[i] / pCurrent[i].GetIntegral() * c[2];
            }
            //ここまで初期値決め

            //現在の残差を計算
            for (int i = 0; i < length; i++)
                IntCurrent[i] = B1 + B2 * (pt[i].X - centerX);
            for (int j = 0; j < prms.Length; j++)
            {
                pCurrent[j].RenewParameter();
                for (int i = 0; i < length; i++)
                    IntCurrent[i] += pCurrent[j].GetValue(pt[i].X, false);
            }
            ResidualSquareCurrent = 0;
            for (int i = 0; i < length; i++)
            {
                ResidualCurrent[i] = pt[i].Y - IntCurrent[i];
                ResidualSquareCurrent += ResidualCurrent[i] * ResidualCurrent[i];
            }
            double ramda = 10;
            counter = 0;
            do
            {
                counter++;
                //偏微分を作る
                int n = 0, m = 0;
                for (int j = 0; j < prms.Length; j++)
                {
                    n = m;
                    pCurrent[j].RenewParameter();
                    int pn = pCurrent[j].GetParamNumber();
                    for (int i = 0; i < length; i++)
                    {
                        m = n;
                        pCurrent[j].GetDifferentialValue(pt[i].X, false, dbuf);
                        for (int k = 0; k < pn; k++)
                        {
                            diff[m, i] = dbuf[k];
                            m++;
                        }
                    }
                }
                for (int i = 0; i < length; i++)
                {//バックグラウンド変数の偏微分
                    diff[ParamNum, i] = 1;
                    diff[ParamNum + 1, i] = pt[i].X - centerX;
                }
                //偏微分を作る ここまで

                //行列Alpha, Betaを作る
                for (int i = 0; i < ParamNum + 2; i++)
                {
                    for (int j = i; j < ParamNum + 2; j++)
                    {
                        //Alpha[i, j] = 0;
                        //for (int k = 0; k < length; k++)
                        //    Alpha[i, j] += diff[i, k] * diff[j, k];
                        //Alpha[j, i] = Alpha[i, j];
                        //if (i == j)
                        //    Alpha[i, j] *= (1 + ramda);
                        // 261111Cl 変更: 内側ループで MathNet のインデクサを呼ばず、ローカル変数に同じ順序で累積して最後に代入する (結果はビット一致)
                        double sumA = 0;
                        for (int k = 0; k < length; k++)
                            sumA += diff[i, k] * diff[j, k];
                        Alpha[j, i] = sumA;
                        Alpha[i, j] = i == j ? sumA * (1 + ramda) : sumA;
                    }
                    //Beta[i] = 0;
                    //for (int k = 0; k < length; k++)
                    //    Beta[i] += ResidualCurrent[k] * diff[i, k];
                    double sumB = 0; // 261111Cl 変更: 同上
                    for (int k = 0; k < length; k++)
                        sumB += ResidualCurrent[k] * diff[i, k];
                    Beta[i] = sumB;
                }
                //行列Alpha、Beta、ここまで

                var alphaInv = Alpha.TryInverse();

                if (alphaInv == null)
                {
                    for (int i = 0; i < prms.Length; i++)
                        prms[i].X = prms[i].Int = double.NaN;
                    return Failed();
                }

                var delta = alphaInv.Multiply(Beta);

                //新しいパラメータをセットして適宜修正
                n = 0;
                bool flag = true;
                for (int j = 0; j < prms.Length; j++)
                {
                    pNew[j] = pCurrent[j].Copy();
                    if (prms[j].Option == PeakFunctionForm.PseudoVoigt)//PseudoVoigt:      Int, Eta, Hk, X ;
                    {
                        pNew[j].Int = pCurrent[j].Int + delta[n++];
                        pNew[j].eta = pCurrent[j].eta + delta[n++];
                        pNew[j].Hk = pCurrent[j].Hk + delta[n++];
                        pNew[j].X = pCurrent[j].X + delta[n++];

                        if (pNew[j].eta < 0)
                            pNew[j].eta = 0;
                        else if (pNew[j].eta > 1)
                            pNew[j].eta = 1;
                    }
                    else if (prms[j].Option == PeakFunctionForm.Peason)//PearsonVII:       Int, Hk,  m,  X
                    {
                        pNew[j].Int = pCurrent[j].Int + delta[n++];
                        pNew[j].Hk = pCurrent[j].Hk + delta[n++];
                        pNew[j].m = pCurrent[j].m + delta[n++];
                        pNew[j].X = pCurrent[j].X + delta[n++];

                        if (pNew[j].m <= 0.5 || pNew[j].m >= 10)
                            flag = false;
                    }
                    else if (prms[j].Option == PeakFunctionForm.SplitPseudoVoigt)//SplitPseudoVoigt:  Int, Hk,  A,  etaL , etaH, X
                    {
                        pNew[j].Int = pCurrent[j].Int + delta[n++];
                        pNew[j].Hk = pCurrent[j].Hk + delta[n++];
                        pNew[j].A = pCurrent[j].A + delta[n++];
                        pNew[j].etaL = pCurrent[j].etaL + delta[n++];
                        pNew[j].etaH = pCurrent[j].etaH + delta[n++];
                        pNew[j].X = pCurrent[j].X + delta[n++];
                        if (pNew[j].etaL < 0 || pNew[j].etaL > 1)
                            flag = false;
                        if (pNew[j].etaH < 0 || pNew[j].etaH > 1)
                            flag = false;
                        if (pNew[j].A < -2 || pNew[j].A > 2)
                            flag = false;
                    }
                    else if (prms[j].Option == PeakFunctionForm.SplitPearson)//SplitPearsonVII:  Int, Hk,  A,  Rl , Rh, X
                    {
                        pNew[j].Int = pCurrent[j].Int + delta[n++];
                        pNew[j].Hk = pCurrent[j].Hk + delta[n++];
                        pNew[j].A = pCurrent[j].A + delta[n++];
                        pNew[j].Rl = pCurrent[j].Rl + delta[n++];
                        pNew[j].Rh = pCurrent[j].Rh + delta[n++];
                        pNew[j].X = pCurrent[j].X + delta[n++];
                        if (pNew[j].Rl <= 0.5 || pNew[j].Rl >= 10)
                            flag = false;
                        if (pNew[j].Rh <= 0.5 || pNew[j].Rh >= 10)
                            flag = false;
                        if (pNew[j].A < -2 || pNew[j].A > 2)
                            flag = false;
                    }

                    if (pNew[j].Hk < 0)
                        flag = false; //pNew[j].Hk = pCurrent[j].Hk;

                    //2本以上のフィッティングの場合、XがRangeの1/8以上動いたらもどす
                    if (prms.Length > 1)
                        if (pNew[j].X - prms[j].X > prms[j].range / 8 || pNew[j].X - prms[j].X < -prms[j].range / 8)
                            pNew[j].X = pCurrent[j].X;
                }
                B1_New = B1 + delta[ParamNum];
                B2_New = B2 + delta[ParamNum + 1];

                //あたらしいパラメータでの残差を計算
                if (flag)
                {
                    for (int i = 0; i < length; i++)
                        IntNew[i] = B1_New + B2_New * (pt[i].X - centerX);
                    for (int j = 0; j < prms.Length; j++)
                    {
                        pNew[j].RenewParameter();
                        for (int i = 0; i < length; i++)
                            IntNew[i] += pNew[j].GetValue(pt[i].X, false);
                    }
                    ResidualSquareNew = 0;
                    for (int i = 0; i < length; i++)
                    {
                        ResidualNew[i] = pt[i].Y - IntNew[i];
                        ResidualSquareNew += ResidualNew[i] * ResidualNew[i];

                    }
                }
                //残差計算ここまで

                //新旧の値を比較
                if (flag && ResidualSquareCurrent >= ResidualSquareNew)
                {
                    ramda *= 0.5;
                    Array.Copy(ResidualNew, ResidualCurrent, length);
                    for (int j = 0; j < prms.Length; j++)
                        pCurrent[j] = pNew[j].Copy();
                    B1 = B1_New;
                    B2 = B2_New;
                    if (counter > 50 && (ResidualSquareCurrent - ResidualSquareNew) / ResidualSquareCurrent < 0.0000000001)
                        break;
                    ResidualSquareCurrent = ResidualSquareNew;
                }
                else
                    ramda *= 4;
            } while (ramda < 1000000000 && counter < 500);

            // 261124Cl 変更 (PDIndexer の査読 C-19): 終わった後の評価を、最後に試した (棄却されたかもしれない) pNew, B1_New, B2_New ではなく、
            //  採用された pCurrent, B1, B2 で行う (返す解と残差が別のパラメータになっていた)。変更前:
            //for (int i = 0; i < length; i++)
            //    IntNew[i] = B1_New + B2_New * (pt[i].X - centerX);
            //for (int j = 0; j < prms.Length; j++)
            //{
            //    pNew[j].RenewParameter();
            //    for (int i = 0; i < length; i++)
            //        IntNew[i] += pNew[j].GetValue(pt[i].X, false);
            //}
            for (int i = 0; i < length; i++)
                IntNew[i] = B1 + B2 * (pt[i].X - centerX);
            for (int j = 0; j < prms.Length; j++)
            {
                pCurrent[j].RenewParameter();
                for (int i = 0; i < length; i++)
                    IntNew[i] += pCurrent[j].GetValue(pt[i].X, false);
            }
            residual = 0;
            for (int i = 0; i < length; i++)
                residual += (IntNew[i] - pt[i].Y) / IntNew[i] * (IntNew[i] - pt[i].Y) / IntNew[i];
            residual /= length;
            if (bestResidual > residual)//最も結果のよかったカウントを格納
            {
                bestResidual = residual;
                bestInitial = Initial;
            }
            if (Math.Sqrt(residual) < 0.25)//平均2乗残差の平方根が25%未満だったら終了 (261230Cl 訂正)
                break;
            if (Initial == endInitial - 1 && endInitial - startInitial > 2)//25%未満のものが見つからなかったとき (261230Cl 訂正)
            {
                //90%を超えるくらいひどかったら (261230Cl 訂正)
                if (Math.Sqrt(bestResidual) > 0.90)
                {
                    for (int i = 0; i < prms.Length; i++)
                        prms[i].X = prms[i].Int = double.NaN;
                    return Failed();
                }
                //一番ましな初期値でやり直す
                startInitial = bestInitial - 1;
                Initial = bestInitial - 1;
                endInitial = bestInitial + 1;
            }
        }

        //行列アルファを決める
        for (int i = 0; i < ParamNum + 2; i++)
            for (int j = i; j < ParamNum + 2; j++)
            {
                //Alpha[i, j] = 0;
                //for (int k = 0; k < length; k++)
                //    Alpha[i, j] += diff[i, k] * diff[j, k];
                //Alpha[j, i] = Alpha[i, j];
                // 261111Cl 変更: ローカル変数に同じ順序で累積して最後に代入する (結果はビット一致)
                double sumA = 0;
                for (int k = 0; k < length; k++)
                    sumA += diff[i, k] * diff[j, k];
                Alpha[i, j] = sumA;
                Alpha[j, i] = sumA;
            }
        // 261105Cl 追加: X の標準誤差 σ_X = √(s²·[(JᵀJ)⁻¹]_XX), s² = Σr²/(n − p) (n: 点数, p: ピークのパラメータ数 + 背景 2)。
        //   旧式 1/√(JᵀJ)_XX は (1) 逆行列ではなく行列の対角を使い (他のパラメータとの相関を無視)、(2) 残差分散 s² を掛けず、
        //   (3) 強度を 1/1000 にした J に依存していた (統計的な標準誤差ではなかった)。s²·(JᵀJ)⁻¹ は強度のスケールに依らない。
        var covariance = length > ParamNum + 2 ? Alpha.TryInverse() : null; // 261105Cl 追加
        double s2 = 0; // 261105Cl 追加
        for (int k = 0; k < length; k++) // 261105Cl 追加: ResidualCurrent は採用された最終パラメータでの残差
            s2 += ResidualCurrent[k] * ResidualCurrent[k];
        s2 /= length - (ParamNum + 2); // 261105Cl 追加
        counter = 0;
        //最後にそれぞれもとまった数値を入れる。
        for (int i = 0; i < prms.Length; i++)
        {
            //p[i] = pCurrent[i].Copy();
            prms[i].Option = pCurrent[i].Option;
            prms[i].intensity = pCurrent[i].intensity;
            prms[i].eta = pCurrent[i].eta;
            prms[i].etaH = pCurrent[i].etaH;
            prms[i].etaL = pCurrent[i].etaL;
            prms[i].Rl = pCurrent[i].Rl;
            prms[i].Rh = pCurrent[i].Rh;
            prms[i].X = pCurrent[i].X;
            prms[i].Hk = pCurrent[i].Hk;
            prms[i].Int = pCurrent[i].Int;
            prms[i].A = pCurrent[i].A;
            prms[i].B1 = pCurrent[i].B1;
            prms[i].B2 = pCurrent[i].B2;
            prms[i].B3 = pCurrent[i].B3;
            counter += prms[i].GetParamNumber();
            //prms[i].Xerr = 1 / Math.Sqrt(Alpha[counter - 1, counter - 1]);
            prms[i].Xerr = covariance != null ? Math.Sqrt(s2 * covariance[counter - 1, counter - 1]) : double.NaN; // 261105Cl 標準誤差 (自由度が 0 以下、または JᵀJ が特異なら NaN)
            prms[i].m = pCurrent[i].m;
            prms[i].range = pCurrent[i].range;
            //prms[i].Residual = bestResidual; // 261124Cl 変更前: 別の初期値の試行の残差を、最後の試行の解に付けていた (C-19)
            prms[i].Residual = residual; // 261124Cl 変更: 返す解 (最後の試行の pCurrent) の残差
            prms[i].Int *= 1000;
            prms[i].B1 = B1 + B2 * (pCurrent[i].X - centerX);
            prms[i].B2 = B2;
            prms[i].B1 *= 1000;
            prms[i].B2 *= 1000;
        }

        //これより下は主にIPAからだけ呼ばれる部分
        if (RemoveBadSN > 0)
        {
            //S/N比が悪いデータは除去する
            double BackGround = 0;
            double Signal = 0;
            prms[0].RenewParameter();
            for (int i = 0; i < length; i++)
            {
                Signal += prms[0].GetValue(pt[i].X, false);
                //BackGround += prms[0].B1 + prms[0].B2 * (prms[0].X - pt[i].X); // 261231Cl 変更前: 傾きの符号が逆だった
                BackGround += prms[0].B1 + prms[0].B2 * (pt[i].X - prms[0].X); // 261231Cl 変更
            }
            //if (double.IsNaN(Signal / (BackGround + Signal)) || double.IsInfinity(Signal / (BackGround + Signal)) || (Signal / (BackGround + Signal)) < RemoveBadSN) // 261230Cl 変更前
            var signalRatio = Signal / (BackGround + Signal); // 261230Cl 変更
            if (!double.IsFinite(signalRatio) || signalRatio < RemoveBadSN)
                prms[0].X = double.NaN;

            //中心位置が外れて過ぎても失格
            if (prms[0].X < pt[0].X || pt[^1].X < prms[0].X)
                prms[0].X = double.NaN;
        }
        /*if (counter < 1000)
            return true;
        else
            return false;*/
        foreach (var p in prms)//ここまで来れたら、全てSuccessをtrueにする。
            p.Success = true;

        //return bestResidual; // 261124Cl 変更前 (codex2 の査読): 戻り値だけが別の初期値の試行の残差だった
        return residual; // 261124Cl 変更: Residual プロパティと同じ (返す解の残差)
    }

    public static PointD FitPeakAsPseudoVoigtByMarcal2D(double[] values, int width, PointD center, int range)
    {
        int height = values.Length / width;

        double[,] tempIntensity = new double[range * 2 + 1, range * 2 + 1];
        if (center.Y < range + 2 || center.Y > height - range - 2 || center.X < range + 2 || center.X > width - range - 2)
            return new PointD(center.X, center.Y);
        // 261111Cl 追加: 中心が NaN だと上の判定をすり抜け、.NET 9 以降は (int)NaN = 0 で画像の左上を読んでしまう (.NET 8 までは int.MinValue で IndexOutOfRange)。範囲外と同じく center を返す
        if (!double.IsFinite(center.X) || !double.IsFinite(center.Y))
            return new PointD(center.X, center.Y);

        for (int i = 0; i < range * 2 + 1; i++)
            for (int j = 0; j < range * 2 + 1; j++)
                tempIntensity[i, j] = values[((int)(center.Y + 0.5 - range) + j) * width + (int)((center.X + 0.5 - range) + i)];
        PointD offset = FittingPeak.FitPeakAsPseudoVoigtByMarcal2D(tempIntensity);
        if (double.IsNaN(offset.X))
            return center;

        return new PointD(offset.X + (int)(center.X + 0.5 - range), offset.Y + (int)(center.Y + 0.5 - range));
    }

    /// <summary>二次元データに対してPseudoVoigt関数でフィッティングする</summary>
    public static PointD FitPeakAsPseudoVoigtByMarcal2D(double[,] intensity)
    {
        int xLength = intensity.GetLength(0);
        int yLength = intensity.GetLength(1);

        double A = 1, Eta = 0.5, Hk = (xLength + yLength) / 4.0, X = xLength / 2.0, Y = yLength / 2.0, B1 = 0, B2 = 0, B3 = 0, C = 1;
        //double A_New, Eta_New, Hk_New, X_New, Y_New, /*B1_New, B2_New, B3_New,*/ C_New; // 261130Cl 変更前
        double A_New, Eta_New, Hk_New, X_New, Y_New, B1_New, /*B2_New, B3_New,*/ C_New; // 261130Cl 変更: 定数背景 B1 も解く

        //範囲内で一番高い点を探す
        // double MaxIntensity = double.NegativeInfinity;

        //intensityを規格化
        double sum = 0;
        foreach (double d in intensity)
            if (!double.IsNaN(d))
                sum += d;
        if (!(sum > 0) || double.IsInfinity(sum)) return new PointD(double.NaN, double.NaN); // 261126Cl 追加: 全部がマスク・総和が 0 以下なら規格化できない (呼び出し側は元の中心を返す)

        // 261130Cl 追加 (作者の決定 11-30、codex2 の設計): 有効画素が足りない・一直線上・全部同じ値なら中心が決まらないので失敗 (呼び出し側は元の中心を返す)
        {
            int nValid = 0, i1 = 0, j1 = 0, di = 0, dj = 0;
            bool second = false, planar = false, varied = false;
            double first = 0;
            for (int i = 0; i < xLength; i++)
                for (int j = 0; j < yLength; j++)
                {
                    if (double.IsNaN(intensity[i, j])) continue;
                    if (nValid++ == 0) { (i1, j1, first) = (i, j, intensity[i, j]); continue; }
                    if (!second) { (di, dj, second) = (i - i1, j - j1, true); }
                    else if (di * (j - j1) != dj * (i - i1)) planar = true;
                    if (intensity[i, j] != first) varied = true;
                }
            if (nValid <= 7 || !planar || !varied) return new PointD(double.NaN, double.NaN);
        }

        for (int i = 0; i < xLength; i++)
            for (int j = 0; j < yLength; j++)
                if (!double.IsNaN(intensity[i, j]))
                {
                    intensity[i, j] /= sum;
                    //   if (MaxIntensity < intensity[i, j])
                    //   {
                    //       MaxIntensity = intensity[i, j];
                    //       X = i;
                    //       Y = j;
                    //   }
                }
        //if (initialCenter != null)
        //{ X = initialCenter.X; Y = initialCenter.Y; }
        //double[,,] diff = new double[9, xLength, yLength]; // 261126Cl 変更前 (3 行)
        //var Alpha = new DenseMatrix(9, 9);
        //var Beta = new DenseMatrix(9, 1);
        // 261126Cl 変更 (codex2 査読 s13 中 1): 背景 (B1〜B3) は 0 に固定して更新しない (残差の評価にも入れていない) ので、正規方程式も 6 列 (A, η, Hk, X, Y, C) で解く。
        //  以前は背景の 3 列も入れて解き、その 3 成分を捨てていた (背景のある画像で中心がずれる)
        //const int nFit = 6; // 261130Cl 変更前
        // 261130Cl 変更 (作者の決定 11-30、codex2 の設計): 規格化後の符号付きの定数背景 B1 を、有効画素の上でピークと同時に推定する (7 列目)。傾き B2・B3 は 0 のまま。
        //  背景を 0 に固定すると、背景がピークの 4〜20 % ある直接光で、擬 Voigt の裾 (正規化した 2D Cauchy) が背景に合わせにいき中心がずれる
        //  (IPAnalyzer の実画像 23 件: 窓 ±8 px で最大 0.50 px)。総和で割った後なので B1 = b / sum (b は元の画像の背景。負でもよい)
        const int nFit = 7;
        bool accepted = false; // 261130Cl 追加: 有限な改善を一度でも採用したか
        // 261130Cl 追加: 背景の初期値 = 有効画素の中央値、ピークの初期面積 = それを超えた分の和。背景 0・面積 1 から始めると、窓 ±20 px・背景 20 % 以上で
        //  広い初期の幅から抜け出せず、中心が 0.1〜13 px 外れる例があった (合成 216 件中 21 件 → 0 件)
        {
            var valid = new System.Collections.Generic.List<double>(xLength * yLength);
            foreach (double d in intensity)
                if (!double.IsNaN(d)) valid.Add(d);
            valid.Sort();
            B1 = valid.Count % 2 == 1 ? valid[valid.Count / 2] : (valid[valid.Count / 2 - 1] + valid[valid.Count / 2]) / 2;
            double above = 0;
            foreach (double d in valid)
                if (d > B1) above += d - B1;
            if (above > 0) A = above;
        }
        double[,,] diff = new double[nFit, xLength, yLength];
        var Alpha = new DenseMatrix(nFit, nFit);
        var Beta = new DenseMatrix(nFit, 1);
        double[,] ResidualCurrent = new double[xLength, yLength];
        double[,] ResidualNew = new double[xLength, yLength];
        double ResidualSquareCurrent, ResidualSquareNew = 0;
        int count = 0;

        //関数形は (261126Cl 変更前)
        //F= 2 A / / Hk / PI
        // ( eta  / (1 + 4 * ( (X-x)^2 + C (Y-y)^2 ) / Hk^2))
        //+  (1 - eta) * Sqrt(Ln2 * PI) * Exp(-4 * Ln2 * ( (X-x)^2 + C (Y-y)^2 ) / Hk^2) ) )
        //+ B1 + B2 * (X-x) + B3 * (Y-y)
        // 261126Cl 変更 (作者の決定 11-26: 2D 擬 Voigt は全入口で同じ正規化した式。Marquardt.PseudoVoigt (PV2E) と同じ):
        //  主軸を hx = Hk/2, hy = Hk/(2√C), θ = 0 とし、q = 4 ((X-x)^2 + C (Y-y)^2) / Hk^2 (q = 1 が半値の楕円で、旧式と同じ)、P = 1/(π hx hy) = 4√C/(π Hk^2)。
        //  F = A [ (1-η) P ln2 2^(-q) + η P c/2 (1 + c q)^(-3/2) ] + B1 + B2 (X-x) + B3 (Y-y)。A は全平面の積分、η は Lorentz の面積比。
        //  旧式は Lorentz が (1 + q)^(-1) (平面の積分が発散) で、Gauss の係数も 1 次元の形だった
        const double cL = 0.58740105196819947475170563927231; // 261126Cl 追加: 4^(1/3) - 1 (Marquardt と同じ)
        // 261126Cl 追加: ピークの値 F0、q による偏微分 Fq (P を固定)、Gauss・Lorentz の単位面積の成分 G・L、q を返す
        static (double F0, double Fq, double G, double L, double q) Peak(double a, double eta, double hk, double cc, double dx, double dy)
        {
            double q = 4 * (dx * dx + cc * dy * dy) / (hk * hk);
            double P = 4 * Math.Sqrt(cc) / (Math.PI * hk * hk);
            double lo = 1 + cL * q, ln2 = Math.Log(2);
            double G = P * ln2 * Math.Exp(-ln2 * q), L = P * cL / (2 * lo * Math.Sqrt(lo));
            return (a * ((1 - eta) * G + eta * L), a * (-(1 - eta) * ln2 * G - eta * 1.5 * cL * L / lo), G, L, q);
        }

        //double Ln2 = Math.Log(2); // 261126Cl 変更前 (3 行): 旧式の偏微分にだけ使っていた
        //double Ln2PI = Math.Sqrt(Ln2 * Math.PI);
        //double tmp0, tmp1, tmp2, tmp3, tmp4, tmp5;

        //現在の残差を計算
        ResidualSquareCurrent = 0;
        for (int i = 0; i < xLength; i++)
            for (int j = 0; j < yLength; j++)
                if (!double.IsNaN(intensity[i, j]))
                {
                    //tmp3 = ((X - i) * (X - i) + C * (Y - j) * (Y - j)) / Hk / Hk; // 261126Cl 変更前 (6 行)
                    //ResidualCurrent[i, j] = intensity[i, j] -
                    //  (
                    //  2 * A / Hk / PI * (Eta / (1 + 4 * tmp3) + (1 - Eta) * SqrtLn2PI * Math.Exp(-4 * Ln2 * tmp3))
                    //    + B1 + B2 * (X - i) + B3 * (Y - j)
                    //  );
                    ResidualCurrent[i, j] = intensity[i, j] - (Peak(A, Eta, Hk, C, X - i, Y - j).F0 + B1 + B2 * (X - i) + B3 * (Y - j)); // 261126Cl (B2・B3 は常に 0)
                    ResidualSquareCurrent += ResidualCurrent[i, j] * ResidualCurrent[i, j];
                }

        double lambda = 1;

        while (lambda < 1000000000 && count < 300)//lambdaが大きくなりすぎた時か、試行回数が一定以上になった時、止める
        {
            // 261130Cl 追加 (codex2 の査読): 反復の先頭で残差を見る。有限でなければ失敗、ちょうど 0 なら今の解で成功 (逆行列の失敗より先に)
            if (!double.IsFinite(ResidualSquareCurrent)) return new PointD(double.NaN, double.NaN);
            if (ResidualSquareCurrent == 0) return new PointD(X, Y);
            count++;
            for (int i = 0; i < xLength; i++)//偏微分を作る
                for (int j = 0; j < yLength; j++)
                {
                    // 261126Cl 追加: マスク (NaN) の画素は残差に入れていないので、正規方程式からも外す (以前は微分だけ Alpha に足していた)
                    if (double.IsNaN(intensity[i, j]))
                    {
                        for (int k = 0; k < nFit; k++) diff[k, i, j] = 0;
                        continue;
                    }
                    /* 261126Cl 変更前 (旧式の偏微分)
                    tmp0 = 1 / Hk / Math.PI;
                    tmp1 = (X - i) * (X - i) + C * (Y - j) * (Y - j);
                    tmp2 = 1 / (Hk * Hk);
                    tmp3 = tmp1 * tmp2;
                    tmp4 = Math.Exp(-4 * Ln2 * tmp3);
                    tmp5 = 1 / (1 + 4 * tmp3);

                    //∂F/∂A
                    diff[0, i, j] = 2 * tmp0 * ((1 - Eta) * Ln2PI * tmp4 + Eta * tmp5);
                    //∂F/∂eta
                    diff[1, i, j] = 2 * A * tmp0 * (-Ln2PI * tmp4 + tmp5);
                    //∂F/∂Hk
                    diff[2, i, j] = 1 / Math.PI * 2 * A * tmp2 * ((-1 + Eta) * Ln2PI * tmp4 - Eta * tmp5 + 8 * tmp3 * ((1 - Eta) * Ln2 * Ln2PI * tmp4 + Eta * tmp5 * tmp5));
                    //∂F/∂X
                    diff[3, i, j] = B2 + 16 * A * tmp0 * tmp2 * ((-1 + Eta) * Ln2 * Ln2PI * tmp4 - Eta * tmp5 * tmp5) * (X - i);
                    //∂F/∂Y
                    diff[4, i, j] = B3 + 16 * A * C * tmp0 * tmp2 * ((-1 + Eta) * Ln2 * Ln2PI * tmp4 - Eta * tmp5 * tmp5) * (Y - j);
                    //∂F/∂C
                    diff[5, i, j] = 8 * A * tmp0 * tmp2 * ((-1 + Eta) * Ln2 * Ln2PI * tmp4 - Eta * tmp5 * tmp5) * (Y - j) * (Y - j);
                    */
                    // 261126Cl 変更: 新しい式の偏微分。P は Hk (∂P/∂Hk = -2P/Hk) と C (∂P/∂C = P/(2C)) にも依存する
                    var (f0, fq, g, l, q) = Peak(A, Eta, Hk, C, X - i, Y - j);
                    double dx = X - i, dy = Y - j;
                    diff[0, i, j] = (1 - Eta) * g + Eta * l; //∂F/∂A
                    diff[1, i, j] = A * (l - g); //∂F/∂eta
                    diff[2, i, j] = -2 * (f0 + fq * q) / Hk; //∂F/∂Hk
                    diff[3, i, j] = B2 + fq * 8 * dx / (Hk * Hk); //∂F/∂X
                    diff[4, i, j] = B3 + fq * 8 * C * dy / (Hk * Hk); //∂F/∂Y
                    diff[5, i, j] = f0 / (2 * C) + fq * 4 * dy * dy / (Hk * Hk); //∂F/∂C
                    //∂F/∂B1 = 1
                    //diff[6, i, j] = 1; // 261126Cl 変更前: 背景は解かない
                    diff[6, i, j] = 1; // 261130Cl 変更: 定数背景を解く
                    //∂F/∂B2 = (X-x)
                    //diff[7, i, j] = X - i; // 261126Cl 変更前
                    //∂F/∂B3 = (Y-y)
                    //diff[8, i, j] = Y - j; // 261126Cl 変更前
                }

            //行列Alpha, Betaを作る
            //for (int k = 0; k < 9; k++) // 261126Cl 変更前 (2 か所の 9)
            for (int k = 0; k < nFit; k++)
            {
                for (int l = 0; l < nFit; l++)
                {
                    //Alpha[k, l] = 0;
                    //for (int i = 0; i < xLength; i++)
                    //    for (int j = 0; j < yLength; j++)
                    //        Alpha[k, l] += diff[k, i, j] * diff[l, i, j];

                    //if (k == l)
                    //    Alpha[k, l] *= (1 + lambda);
                    // 261111Cl 変更: 内側ループで MathNet のインデクサを呼ばず、ローカル変数に同じ順序で累積して最後に代入する (結果はビット一致)
                    double sumA = 0;
                    for (int i = 0; i < xLength; i++)
                        for (int j = 0; j < yLength; j++)
                            sumA += diff[k, i, j] * diff[l, i, j];
                    Alpha[k, l] = k == l ? sumA * (1 + lambda) : sumA;
                }

                //Beta[k, 0] = 0;
                //for (int i = 0; i < xLength; i++)
                //    for (int j = 0; j < yLength; j++)
                //        Beta[k, 0] += ResidualCurrent[i, j] * diff[k, i, j];
                double sumB = 0; // 261111Cl 変更: 同上
                for (int i = 0; i < xLength; i++)
                    for (int j = 0; j < yLength; j++)
                        sumB += ResidualCurrent[i, j] * diff[k, i, j];
                Beta[k, 0] = sumB;
            }

            for (int k = 0; k < nFit; k++) // 261130Cl 追加: 正規方程式が有限でなければ反転の前に失敗
                if (!double.IsFinite(Beta[k, 0]) || !double.IsFinite(Alpha[k, k])) return new PointD(double.NaN, double.NaN);
            // 261130Cl 変更 (作者の決定 11-30「原因を調べて直す」、codex2 の設計): 境界にいて外向きに動こうとする成分だけをその試行で固定し、残りを解き直す。
            //  X・Y・Hk が範囲の外へ出る試行は全部捨てて λ を増やし、A・η・C は境界へ寄せる。以前は、外へ出た成分だけを捨てて残りを採用していたので、
            //  X などが凍ったまま 300 回で打ち切られることがあった (IPA の実画像 2392 行で 300 回に達した行 495 → 194、基準から 1 px 超 61 → 52)
            {
                double[] prm = [A, Eta, Hk, X, Y, C, B1], lower = [0, 0, 1e-12, 0, 0, 0.1, double.NegativeInfinity], upper = [double.PositiveInfinity, 1, (xLength + yLength) * 4.0, xLength, yLength, 10, double.PositiveInfinity];
                var step = new double[nFit];
                var free = new System.Collections.Generic.List<int>(nFit);
                for (int k = 0; k < nFit; k++) free.Add(k);
                while (true)
                {
                    var sub = DenseMatrix.Create(free.Count, free.Count, (r, c) => Alpha[free[r], free[c]]);
                    var rhs = DenseVector.Create(free.Count, r => Beta[free[r], 0]);
                    var sol = sub.LU().Solve(rhs);
                    Array.Clear(step);
                    for (int k = 0; k < free.Count; k++)
                    {
                        if (!double.IsFinite(sol[k])) return new PointD(double.NaN, double.NaN); // 分解の失敗 (特異) も非有限として現れる
                        step[free[k]] = sol[k];
                    }
                    if (free.RemoveAll(k => prm[k] <= lower[k] && step[k] < 0 || prm[k] >= upper[k] && step[k] > 0) == 0) break;
                }
                for (int k = 0; k < nFit; k++) prm[k] += step[k];
                if (prm[2] < lower[2] || prm[2] > upper[2] || prm[3] < lower[3] || prm[3] > upper[3] || prm[4] < lower[4] || prm[4] > upper[4])
                {
                    lambda *= 1.6;
                    continue;
                }
                A_New = Math.Max(prm[0], 0);
                Eta_New = Math.Clamp(prm[1], 0, 1);
                (Hk_New, X_New, Y_New) = (prm[2], prm[3], prm[4]);
                C_New = Math.Clamp(prm[5], 0.1, 10);
                B1_New = prm[6];
            }
            /* 261130Cl 変更前 (外れた成分だけを捨てる形)
            if (!Alpha.TryInverse(out Matrix<double> alphaInv))
                return new PointD(double.NaN, double.NaN);

            var delta = alphaInv * Beta;
            for (int k = 0; k < nFit; k++) // 261130Cl 追加: 有限でない更新量は失敗
                if (!double.IsFinite(delta[k, 0])) return new PointD(double.NaN, double.NaN);

            A_New = A + delta[0, 0];
            if (A_New < 0) A_New = A;
            Eta_New = Eta + delta[1, 0];
            if (Eta_New > 1 || Eta_New < 0) Eta_New = Eta;
            Hk_New = Hk + delta[2, 0];
            //if (Hk_New < 0 || Hk_New > (xLength + yLength) * 4) Hk_New = Hk; // 261130Cl 変更前 (0 を許していた)
            if (Hk_New <= 0 || Hk_New > (xLength + yLength) * 4) Hk_New = Hk; // 261130Cl 変更: 幅は厳密に正
            X_New = X + delta[3, 0];
            if (X_New < 0 || X_New > xLength) X_New = X;
            Y_New = Y + delta[4, 0];
            if (Y_New < 0 || Y_New > yLength) Y_New = Y;
            C_New = C + delta[5, 0];
            if (C_New < 0.1 || C_New > 10) C_New = C;
            //B1_New = B1 + delta.E[6, 0];
            B1_New = B1 + delta[6, 0]; // 261130Cl 変更: 符号の制約は付けない
            //B2_New = B2 + delta.E[7, 0];
            //B3_New = B3 + delta.E[8, 0];

            */

            //あたらしいパラメータでの残差の二乗和を計算
            ResidualSquareNew = 0;
            for (int i = 0; i < xLength; i++)
                for (int j = 0; j < yLength; j++)
                    if (!double.IsNaN(intensity[i, j]))
                    {
                        //tmp3 = ((X_New - i) * (X_New - i) + C_New * (Y_New - j) * (Y_New - j)) / Hk_New / Hk_New; // 261126Cl 変更前 (6 行)
                        //ResidualNew[i, j] = intensity[i, j] -
                        //  (
                        //  2 * A_New / Hk_New / PI * (Eta_New / (1 + 4 * tmp3) + (1 - Eta_New) * SqrtLn2PI * Math.Exp(-4 * Ln2 * tmp3))
                        //  // + B1_New + B2_New * (X_New - i) + B3_New * (Y_New - j)
                        //  );
                        //ResidualNew[i, j] = intensity[i, j] - Peak(A_New, Eta_New, Hk_New, C_New, X_New - i, Y_New - j).F0; // 261126Cl // 261130Cl 変更前
                        ResidualNew[i, j] = intensity[i, j] - (Peak(A_New, Eta_New, Hk_New, C_New, X_New - i, Y_New - j).F0 + B1_New); // 261130Cl 変更: B1
                        ResidualSquareNew += ResidualNew[i, j] * ResidualNew[i, j];
                    }

            if (ResidualSquareCurrent > ResidualSquareNew)//新旧の残差の二乗和を比較
            {//改善したとき
                //if ((ResidualSquareCurrent - ResidualSquareNew) / ResidualSquareCurrent > 0.000001 || count < 15 || lambda > 1) // 261130Cl 変更前 (1e-6)
                if ((ResidualSquareCurrent - ResidualSquareNew) / ResidualSquareCurrent > 1e-9 || count < 15 || lambda > 1) // 261130Cl 変更: 1e-9
                {//改善率が1e-9より大きい (まだまだ改善の余地がある)、あるいはcountが15未満 (回数が少ない)、あるいはlambdaが1より大きいとき (まだまだ改善の余地がある) (261230Cl 訂正)
                    ResidualSquareCurrent = ResidualSquareNew;//残差の二乗和を書き換える
                    lambda *= 0.625;//lambdaを小さくする
                    for (int i = 0; i < xLength; i++)
                        for (int j = 0; j < yLength; j++)
                            ResidualCurrent[i, j] = ResidualNew[i, j];//残差行列を書き換える
                    A = A_New; Eta = Eta_New; Hk = Hk_New; X = X_New; Y = Y_New; C = C_New; B1 = B1_New; accepted = true; /* 261130Cl: B1・accepted */ // 260718Cl: C が書き戻されず「残差は C_New・保持は旧C」の不整合だった (C も delta 適用・残差評価されるフィット対象)。B1/B2/B3 は delta 適用も残差も除外で一貫のためコメントアウトのまま維持 (261130Cl: 当時の説明。今は B1 だけ解いて書き戻す。B2・B3 は 0 のまま)
                }
                else
                    break;
            }

            else//改善しなかったとき
                lambda *= 1.6;//lambdaを大きくする
        }

        if (!accepted || !(A > 0)) return new PointD(double.NaN, double.NaN); // 261130Cl 追加: 一度も改善できない・ピークの面積が 0 なら失敗 (呼び出し側は元の中心を返す)。300 回か λ の上限なら最後に採用した中心を返す
        return new PointD(X, Y);
    }
}