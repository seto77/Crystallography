using Xunit;

namespace Crystallography.Tests;

/// <summary>261210Cl 新規 (作者の指示 12-10「マクロの項目も足してください」の続き): STEM の線源のぼかし (<see cref="ImageProcess.GaussianBlurFast(ref double[], int, double, int)"/>) も
/// 並列の本数 thread を受け取る。本数は行・列の分け方だけを変え、各画素の演算と順序は同じなので、結果は本数に依らない (丸めの範囲で同じ)</summary>
public class GaussianBlurThreadTests
{
    [Fact]
    public void ThreadCountDoesNotChangeTheBlur()
    {
        const int width = 37, height = 23;
        var rnd = new Random(261210);
        var image = new double[width * height];
        for (int i = 0; i < image.Length; i++) image[i] = rnd.NextDouble();
        var all = ImageProcess.GaussianBlurFast(image, width, 2.5);
        double scale = all.Max(Math.Abs);
        foreach (var thread in new[] { 1, 3 })
        {
            var capped = ImageProcess.GaussianBlurFast(image, width, 2.5, thread);
            var inPlace = (double[])image.Clone();
            ImageProcess.GaussianBlurFast(ref inPlace, width, 2.5, thread);
            for (int i = 0; i < all.Length; i++)
            {
                Assert.True(Math.Abs(capped[i] - all[i]) <= 1e-14 * scale, $"thread {thread}, pixel {i}: {capped[i]} vs {all[i]}");
                Assert.True(Math.Abs(inPlace[i] - all[i]) <= 1e-14 * scale, $"thread {thread} (in place), pixel {i}: {inPlace[i]} vs {all[i]}");
            }
        }
        Assert.NotEqual(image[width * 11 + 18], all[width * 11 + 18]); // ぼかしが実際に掛かっている
    }
}
