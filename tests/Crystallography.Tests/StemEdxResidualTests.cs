using System.Numerics; // 261221Ch 追加
using System.Globalization;
using Xunit;

namespace Crystallography.Tests;

/// <summary>261221Ch 追加: 方向別と行列共有の STEM-EDX で、検査に落ちた殻・条件・像の未更新を失わない。</summary>
[Collection("Bethe global settings")]
public class StemEdxResidualTests
{
    // 261221Ch 追加: 許容値ちょうどは通し、±q と原点のどちらの超過でも止める。
    [Fact]
    public void Check_AcceptsEqualityAndRejectsEachExcess()
    {
        var channel = new IonizationChannelSpec(79, IonizationShell.MTotal);
        double limit = new StemIonizationRequest(channel).HermitianTolerance;
        Assert.Equal(0.01, limit);
        StemEdxResidualException.Check(channel, limit, limit, limit, 0.001, StemMethod.Conventional);
        foreach (var (r, i) in new[] { (Math.BitIncrement(limit), 0.0), (0.0, Math.BitIncrement(limit)), (double.NaN, 0.0) })
        {
            var error = Assert.Throws<StemEdxResidualException>(() => StemEdxResidualException.Check(channel, r, i, limit, 0.001, StemMethod.Conventional));
            Assert.Contains("Au-M", error.Message);
        }
    }

    // 261221Ch 追加: ステータス欄だけでも未更新と分かる。自動で退避した後や共有の失敗時には自動を勧めない。
    [Theory]
    [InlineData("en", "Per direction", "Shared matrix", "STEM-EDX Au-L stopped. The image was not updated.")]
    [InlineData("ja", "入射方向別", "行列共有", "STEM-EDX Au-L の計算を停止しました。像は更新していません。")]
    [InlineData("de", "Je Richtung", "Gemeinsame Matrix", "STEM-EDX Au-L wurde angehalten. Das Bild wurde nicht aktualisiert.")]
    [InlineData("fr", "Par direction", "Matrice commune", "Calcul STEM-EDX Au-L arrêté. L’image n’a pas été mise à jour.")]
    [InlineData("es", "Por dirección", "Matriz común", "Se detuvo el cálculo STEM-EDX Au-L. La imagen no se actualizó.")]
    [InlineData("pt", "Por direção", "Matriz comum", "O cálculo STEM-EDX Au-L foi interrompido. A imagem não foi atualizada.")]
    [InlineData("it", "Per direzione", "Matrice comune", "Calcolo STEM-EDX Au-L interrotto. L’immagine non è stata aggiornata.")]
    [InlineData("ru", "По направлениям", "Общая матрица", "Расчёт STEM-EDX Au-L остановлен. Изображение не обновлено.")]
    [InlineData("zh-Hans", "逐入射方向", "共享矩阵", "STEM-EDX Au-L 计算已停止。图像未更新。")]
    [InlineData("zh-Hant", "逐入射方向", "共用矩陣", "STEM-EDX Au-L 計算已停止。影像未更新。")]
    [InlineData("ko", "입사 방향별", "행렬 공유", "STEM-EDX Au-L 계산이 중단되었습니다. 영상은 갱신되지 않았습니다.")]
    public void Message_ReportsActualStepAndOnlySuggestsAutoForExplicitPerDirection(string culture, string perDirection, string shared, string summary)
    {
        var old = CultureInfo.CurrentUICulture;
        try
        {
            CultureInfo.CurrentUICulture = CultureInfo.GetCultureInfo(culture);
            var channel = new IonizationChannelSpec(79, IonizationShell.LTotal);
            var direct = Assert.Throws<StemEdxResidualException>(() =>
                StemEdxResidualException.Check(channel, 0.01379, 1.043e-16, 0.01, 0.00040072, StemMethod.Conventional, suggestAuto: true));
            Assert.Equal(summary, direct.Summary);
            Assert.StartsWith(summary, direct.Message);
            foreach (var text in new[] { perDirection, shared, "0.40072 mrad", "0.01379", "1.043E-16", "0.01" })
                Assert.Contains(text, direct.Message);
            var fallback = Assert.Throws<StemEdxResidualException>(() =>
                StemEdxResidualException.Check(channel, 0.01379, 0, 0.01, 0.00040072, StemMethod.Conventional));
            Assert.DoesNotContain(shared, fallback.Message);
            var coset = Assert.Throws<StemEdxResidualException>(() =>
                StemEdxResidualException.Check(channel, 0, 0.003, 0.002, 0.00033, StemMethod.Coset));
            Assert.Contains(shared, coset.Message);
            Assert.Contains("0.33 mrad", coset.Message);
            Assert.Contains("0.003", coset.Message);
            Assert.Contains("0.002", coset.Message);
            Assert.Equal(fallback.Message.Split('\n').Length, coset.Message.Split('\n').Length);
        }
        finally { CultureInfo.CurrentUICulture = old; }
    }

    // 261221Ch 追加: Au [001] の小格子で L と M を同時に要求。worker の例外と、失敗時に結果を公開しないことを検査する。
    [NativeStemFact]
    public void PerDirection_AuEdxFailsBeforePublishingAnImage()
    {
        const string au = """
            data_Au
            _cell_length_a 4.07825
            _cell_length_b 4.07825
            _cell_length_c 4.07825
            _cell_angle_alpha 90
            _cell_angle_beta 90
            _cell_angle_gamma 90
            _symmetry_space_group_name_H-M 'F m -3 m'
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            _atom_site_occupancy
            Au1 Au 0 0 0 1
            """;
        var crystal = ConvertCrystalData.ConvertFromCifText(au).ToCrystal();
        var rot = CrystalOrientation.FromZoneAxis(crystal, (0, 0, 1)).Rotation;
        crystal.RotationMatrix = rot;
        var bethe = new BetheMethod(crystal);
        bethe.StemLatticeGridForTest = false; // 261222Cl 追加 (③): 晶帯軸ではそろえた格子 (K+q が格子点) になって止まらないので、止まる経路 (正方の格子と補間。傾いた入射では今も通る) に固定する
        const int width = 16;
        double pitch = 2 * Math.Sin(0.025 * 1.05) / (width - 1);
        var dirs = new Vector3DBase[width * width];
        for (int i = 0; i < dirs.Length; i++)
        {
            double x = (i % width - 7.5) * pitch, y = (7.5 - i / width) * pitch;
            dirs[i] = new Vector3DBase(x, y, -Math.Sqrt(1 - x * x - y * y));
        }
        using var done = new ManualResetEventSlim();
        Exception error = null;
        bethe.StemCompleted += (_, e) => { error = e.Error; done.Set(); };
        bethe.RunSTEM(24, 200, 1e6, 2.38, 1, new System.Drawing.Size(4, 4), 0.002, 0.020, rot, [20], [-57.8],
            dirs, 0.025, 0, 0.020, thread: 2, ionizations: [new(new(79, IonizationShell.LTotal)), new(new(79, IonizationShell.MTotal))],
            options: new StemCalculationOptions { Method = StemMethod.Conventional, AngularStep = 0.0525 / width });
        Assert.True(done.Wait(TimeSpan.FromMinutes(2)));
        var failure = Assert.IsType<StemEdxResidualException>(error);
        Assert.Contains("Au-L", failure.Summary);
        Assert.Contains((pitch * 1000).ToString("G6", CultureInfo.InvariantCulture) + " mrad", failure.Message);
        Assert.Null(bethe.ResultStem);
    }

    // 261221Ch 追加: 両方式共用。分母は全平面、q=0 は虚部だけ、負の総量の検査用には各面の最大も返す。
    [Fact]
    public void StemResidual_UsesUncorrectedPairsAndFailsClosedForEdx()
    {
        var channel = new IonizationChannelSpec(79, IonizationShell.MTotal);
        Complex[][] data = [[new(1, 2), 4], [new(3, 4), 0], [new(1, -1), 4]];
        // 261221Ch 追加
        ReadOnlySpan<Complex> Read(int q, bool reverse) => data[reverse ? 2 - q : q];
        var scale = new double[2];
        var r = BetheMethod.MeasureStemResidual(3, 1, scale, Read, channel, 17);
        Assert.Equal(new double[] { 5, 4 }, scale);
        Assert.Equal((0.2, 0.8, 5.0), r);
        foreach (var (zero, n) in new[] { (-1, 17), (1, 0) })
        {
            var e = Assert.Throws<StemEdxResidualException>(() => BetheMethod.MeasureStemResidual(3, zero, new double[2], Read, channel, n));
            Assert.Contains("Au-M", e.Summary);
            Assert.Contains("q=0", e.Message);
        }
        data[2] = [];
        var missing = Assert.Throws<StemEdxResidualException>(() => BetheMethod.MeasureStemResidual(3, 1, new double[2], Read, channel, 17));
        Assert.Contains("Au-M", missing.Summary);
        Assert.Contains("−q", missing.Message);
        Assert.Equal(5, BetheMethod.MeasureStemResidual(3, 1, new double[2], Read).Scale);
        data = [[0, 0], [0, 0], [0, 0]];
        Assert.Equal((0.0, 0.0, 0.0), BetheMethod.MeasureStemResidual(3, 1, new double[2], Read, channel, 17));
    }
}
