using System;
using System.Linq;
using System.Threading;
using OpenTK.Mathematics;

namespace Crystallography;

/// <summary>261221Ch 追加: 後方散乱電子の生成条件。方位・検出器・分布の軸・動力学の基底は含めない。</summary>
public sealed record EbsdTransportKey(
    string Composition, double Density, double Z, double A, double Valence, double MeanJEv, double MeanBNm2,
    double EnergyKeV, double TiltRad, double CutoffKeV, double AcceptanceKeV, double BandGapEv,
    MonteCarlo.StoppingPowerModels Stopping, MonteCarlo.ElasticScatteringModels Elastic,
    MonteCarlo.InelasticScatteringModels Inelastic, string TransportVersion, string Recording)
{
    // 261221Ch 追加: 生成に渡す結晶のコピー (欠けた B を補完済み) から取る。散乱表や記録の意味を変えたら版を更新する。
    public static EbsdTransportKey Capture(Crystal prepared, double energyKeV, double tiltRad, double thresholdKeV)
    {
        var (z, a, valence, j) = MonteCarlo.GetMeanAtomicParameters(prepared.Atoms);
        // BuildElasticSpecies と同じ元素別の個数。密度と合わせて数密度を決める。丸めた結晶指紋やハッシュは使わない。
        var counts = prepared.Atoms.Where(atom => atom.AtomicNumber > 0 && atom.Multiplicity * atom.Occ > 0)
            .GroupBy(atom => atom.AtomicNumber).OrderBy(g => g.Key)
            .Select(g => FormattableString.Invariant($"{g.Key}:{g.Sum(atom => atom.Multiplicity * atom.Occ):R}"));
        return new(string.Join(";", counts), prepared.Density, z, a, valence, j, MonteCarlo.GetMeanDebyeWallerBNm2(prepared.Atoms),
            energyKeV, tiltRad, thresholdKeV, thresholdKeV, 0,
            MonteCarlo.StoppingPowerModels.BetheRelativisticJoyLuo, MonteCarlo.ElasticScatteringModels.MottNistSampler2023,
            MonteCarlo.InelasticScatteringModels.DiscreteBulkDiimfpApproximation, "261221", "exit+inelastic+decoherence-v1");
    }
}

/// <summary>261221Ch 追加: 完走した 1 回の電子列と、その入力の写し。完了数は射出電子数とは異なる。</summary>
public sealed class EbsdElectronSample
{
    public EbsdTransportKey Key { get; } // 261221Ch 追加
    public int Completed { get; } // 261221Ch 追加
    public EbsdBackscatteredElectron[] Electrons { get; } // 261221Ch 追加

    // 261221Ch 追加
    private EbsdElectronSample(EbsdTransportKey key, int completed, EbsdBackscatteredElectron[] electrons)
        => (Key, Completed, Electrons) = (key, completed, electrons);

    // 261221Ch 追加: 明示の再抽選は previous を渡さない。検出器や手動の軸を含め、範囲以下は呼び出し側で再評価する。
    public static EbsdElectronSample Obtain(Crystal prepared, double energyKeV, double tiltRad, double thresholdKeV, int count,
        EbsdElectronSample? previous = null, Action<int, int>? reportProgress = null, CancellationToken cancellationToken = default,
        int maxParallelism = 0)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var k = EbsdTransportKey.Capture(prepared, energyKeV, tiltRad, thresholdKeV);
        if (previous != null && previous.Completed == count && previous.Electrons.Length > 0 && previous.Key == k)
            return previous;

        var monte = new MonteCarlo(k.Z, k.A, k.Density, k.EnergyKeV, k.TiltRad, k.CutoffKeV, k.Stopping, k.Elastic,
            k.Inelastic, k.Valence, k.BandGapEv, prepared.Atoms, k.MeanJEv);
        // Run は Parallel.For が全件終了したときだけ戻る。進捗通知の順や受理した電子の数から完了を推測しない。
        var electrons = EbsdBackscatterSimulator.Run(monte, count, k.AcceptanceKeV, Matrix3d.CreateRotationX(k.TiltRad),
            reportProgress, cancellationToken, maxParallelism);
        cancellationToken.ThrowIfCancellationRequested();
        return new(k, count, electrons);
    }

    // 261221Ch 追加: 旧版や条件の不明なファイル、試行数・記録とヘッダーの矛盾はミス。
    public static EbsdElectronSample? FromFile(MasterPatternFileInfo info, EbsdBackscatteredElectron[] electrons,
        EbsdTransportKey current, int count)
    {
        if (info.McTransport != current || info.BeamEnergyKeV != current.EnergyKeV || info.McSampleTiltRad != current.TiltRad
            || info.McEnergyThresholdKeV != current.CutoffKeV || info.McIncidentCount != count
            || electrons.Length == 0 || electrons.Length > count || electrons.Length != info.BackscatteredElectronCount)
            return null;
        return new(current, count, electrons);
    }
}
