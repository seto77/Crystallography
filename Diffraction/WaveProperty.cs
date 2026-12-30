using System;

namespace Crystallography;

[Serializable]
public class WaveProperty
{
    /// <summary>波の種類 (X線 or 電子線 or 中性子)</summary>
    public WaveSource Source;

    /// <summary>波長 (nm)</summary>
    public double WaveLength;

    /// <summary>特性X線の場合は原子番号、特性X線でないX線は0, X線でない場合は-1</summary>
    public int XrayElementNumber;

    /// <summary>特性X線の場合の線種</summary>
    public XrayLine XrayLine;

    /// <summary>エネルギー。このクラスが求めるときは X 線・電子線が eV、中性子が neV。WaveLengthControl などの画面が渡すものは X 線・電子線が keV、中性子が meV (多結晶回折の .ipa は 0) (261230Cl 訂正)</summary>
    public double Energy;

    /// <summary>単色性</summary>
    public double Monochromaticity = 0;

    /// <summary>発散角 (radian)</summary>
    public double Convergence = 0;

    public WaveProperty()
    {

    }

    public WaveProperty(WaveSource source, double xrayWaveLength, int xrayElementNumber, XrayLine xrayLine, double electronAccVoltage)
    {
        Source = source;
        WaveLength = xrayWaveLength;
        XrayElementNumber = xrayElementNumber;
        XrayLine = xrayLine;
        Energy = electronAccVoltage;
    }

    public WaveProperty(int xrayElementNumber, XrayLine xrayLine)
    {
        Source = WaveSource.Xray;
        //WaveLength = AtomStatic.CharacteristicXrayWavelength(xrayElementNumber, xrayLine);
        //Energy = AtomStatic.CharacteristicXrayWavelength(xrayElementNumber, xrayLine);
        // 260718Cl: 4点修正 — (1) CharacteristicXrayWavelength は Å を返すため nm 規約 (本クラスの WaveLength doc) に *0.1 で換算
        //           (2) Energy に波長が代入されていたコピペバグ → CharacteristicXrayEnergy (keV) * 1000 = eV
        //           (3)(4) XrayElementNumber / XrayLine が未設定で 0 (=特性X線でないマーカー) のままだった
        WaveLength = AtomStatic.CharacteristicXrayWavelength(xrayElementNumber, xrayLine) * 0.1;
        Energy = AtomStatic.CharacteristicXrayEnergy(xrayElementNumber, xrayLine) * 1000;
        XrayElementNumber = xrayElementNumber;
        XrayLine = xrayLine;
    }

    public WaveProperty(WaveSource source, double value, bool isEnergy = true)
    {
        Source = source;
        XrayElementNumber = -1;
        if (isEnergy)
        {
            Energy = value;
            if (source == WaveSource.Xray)
            {
                WaveLength = UniversalConstants.Convert.EnergyToXrayWaveLength(Energy);
                XrayElementNumber = 0;
            }
            else if (source == WaveSource.Electron)
                WaveLength = UniversalConstants.Convert.EnergyToElectronWaveLength(Energy / 1000);
            else if (source == WaveSource.Neutron)
                //WaveLength = UniversalConstants.Convert.EnergyToNeutronWaveLength(Energy); // 261231Cl 変更前
                WaveLength = UniversalConstants.Convert.EnergyToNeutronWaveLength(Energy * 1E9); // 261231Cl 変更: Energy は eV、UniversalConstants の関数は neV
        }
        else
        {
            WaveLength = value;
            if (source == WaveSource.Xray)
            {
                Energy = UniversalConstants.Convert.WavelengthToXrayEnergy(WaveLength);
                XrayElementNumber = 0;
            }
            else if (source == WaveSource.Electron)
                Energy = UniversalConstants.Convert.WaveLengthToElectronEnergy(WaveLength) * 1000;
            else if (source == WaveSource.Neutron)
                //Energy = UniversalConstants.Convert.WaveLengthToNeutronEnergy(WaveLength); // 261231Cl 変更前
                Energy = UniversalConstants.Convert.WaveLengthToNeutronEnergy(WaveLength) * 1E-9; // 261231Cl 変更: neV → eV
        }
    }

    public WaveProperty(WaveSource source, double energy, double monochromaticity, double convergence, bool isEnergy = true)
        : this(source, energy, isEnergy)
    {
        Monochromaticity = monochromaticity;
        Convergence = convergence;
    }
}