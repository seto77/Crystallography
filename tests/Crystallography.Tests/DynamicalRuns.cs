using System.ComponentModel;
using System.Numerics;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261201Cl 新規: 小さな CBED・STEM・EBSD を任意の結晶で走らせて値の並びを返す試験の道具 (ほかの経路が変わっていないこと・同じになることの比較用)。完了の通知はスレッドプールで受ける</summary>
internal static class DynamicalRuns
{
    internal static Vector3DBase[] Grid(int div, double sin)
    {
        var dirs = new Vector3DBase[div * div];
        for (int h = 0; h < div; h++)
            for (int w = 0; w < div; w++)
            {
                double x = (w - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin, y = -(h - div / 2.0 + 0.5) / (div / 2.0 - 0.5) * sin;
                dirs[h * div + w] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
            }
        return dirs;
    }

    private static void Wait(Action<RunWorkerCompletedEventHandler> add, Action<RunWorkerCompletedEventHandler> remove, Action start, string what)
    {
        using var done = new ManualResetEventSlim(); Exception error = null;
        void C(object s, RunWorkerCompletedEventArgs e) { error = e.Error; done.Set(); }
        var context = SynchronizationContext.Current; SynchronizationContext.SetSynchronizationContext(null);
        add(C);
        try { start(); Assert.True(done.Wait(TimeSpan.FromMinutes(5)), what + " が終わらない"); }
        finally { remove(C); SynchronizationContext.SetSynchronizationContext(context); }
        Assert.Null(error);
    }

    /// <summary>CBED の円盤の複素振幅 (9×9 方向)。指数の並びも返す</summary>
    public static ((int, int, int)[] Hkl, Complex[] Psi) Cbed(BetheMethod b, Matrix3D rot, double kV = 200, int n = 40)
        => CbedAt(b, rot, kV, n); // 261202Cl 変更: 中身を CbedAt へ (旧の 5 行は CbedAt と同じ: 9×9・sin 0.008・厚さ 20・60 nm)

    /// <summary>261202Cl 追加: 分割と半角の sin を指定する CBED (div×div 方向、厚さ 20・60 nm)。並びは [厚さ][反射][画素]</summary>
    public static ((int, int, int)[] Hkl, Complex[] Psi) CbedAt(BetheMethod b, Matrix3D rot, double kV = 200, int n = 40, int div = 9, double sin = 0.008)
    {
        Wait(h => b.CBED_Completed += h, h => b.CBED_Completed -= h, () => b.RunCBED(n, kV, rot, [20.0, 60.0], Grid(div, sin), false, BetheMethod.Solver.Eigen_Eigen, 4), "CBED");
        var r = b.ResultCbed;
        return ([.. r.Beams.Select(x => ((int, int, int))x.Index)], [.. r.Disks.SelectMany(t => t).SelectMany(d => d.RawAmplitudes)]);
    }

    /// <summary>TDS ありの小さな STEM の像 (4×4 画素、全体・弾性・TDS)。sliceThickness 2 nm・検出器 40〜150 mrad</summary>
    public static double[] Stem(BetheMethod b, Matrix3D rot, double kV = 200, int n = 50, Action afterStart = null, // 261212Cl afterStart (受理の直後に呼ぶ)・基底と核の指定・方向を追加
        bool? holzBothSides = null, StemTdsKernel? tdsKernel = null, Vector3DBase[] directions = null, StemCalculationOptions options = null) // 261231Cl options (方法の指定) を追加
    {
        Wait(h => b.StemCompleted += h, h => b.StemCompleted -= h, () => { b.RunSTEM(n, kV, 1.0e6, 3, 2, new System.Drawing.Size(4, 4), 0.05, 0, rot, [30.0], [0.0], directions ?? Grid(3, 0.010), 0.010, 0.040, 0.150,
            holzBothSides: holzBothSides, tdsKernel: tdsKernel, options: options); afterStart?.Invoke(); }, "STEM");
        var r = b.ResultStem;
        return [.. new[] { r.ImageBoth, r.ImageEla, r.ImageTDS }.SelectMany(s => s.Planes).SelectMany(t => t).SelectMany(p => p)];
    }

    /// <summary>小さな EBSD の強度 (6×6×2 方向、深さ 2 点、1 スレッド、TDS 背景あり)</summary>
    public static double[] Ebsd(BetheMethod b, double kV = 20, int n = 24)
    {
        Vector3DBase[] dirs = [.. MasterPattern.CreateDirectionsSquare(6, MasterPattern.Hemisphere.PositiveZ), .. MasterPattern.CreateDirectionsSquare(6, MasterPattern.Hemisphere.NegativeZ)];
        b.EbsdRepresentativeDirectionBlockSize = 1; b.UseLocalSurfacePerBeamDirection = false;
        Wait(h => b.EBSD_Completed += h, h => b.EBSD_Completed -= h, () => b.RunEBSDNew(n, [kV], Matrix3D.IdentityMatrix, [10.0, 20.0], dirs, BetheMethod.Solver.Eigen_Eigen, 1, includeTDSBackground: true), "EBSD");
        return [.. b.Disks[0].SelectMany(d => d.Amplitudes.Take(dirs.Length).Select(a => a.Magnitude * a.Magnitude))];
    }
}
