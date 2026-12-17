// 261217Cl 変更: null 許容の注釈
using System;
using System.Linq;
using System.Threading.Tasks;

namespace Crystallography
{
    /// <summary>二次元検出器クラス</summary>
    [Serializable]
    public class AreaDetector
    {
        /// <summary>Detectorのカメラ長(mm)</summary>
        public double CameraLength { get; set; }

        /// <summary>入射線源の波長 (nm)</summary>
        public double WaveLength { get { return WaveProperty.WaveLength; } set { WaveProperty.WaveLength = value; } }

        /// <summary>入射線の種類</summary>
        public WaveSource WaveSource { get { return WaveProperty.Source; } set { WaveProperty.Source = value; } }

        /// <summary>入射線の発散角 (radian)</summary>
        public double Convergence { get { return WaveProperty.Convergence; } set { WaveProperty.Convergence = value; } }

        /// <summary>入射線の単色性</summary>
        public double Monochromaticity { get { return WaveProperty.Monochromaticity; } set { WaveProperty.Monochromaticity = value; } }

        /// <summary>入射線のプロパティ</summary>
        public WaveProperty WaveProperty { set; get; }

        /// <summary>Detectorの幅(ピクセル)</summary>
        public int ImageWidth { get; set; }

        /// <summary>Detectorの高さ(ピクセル)</summary>
        public int ImageHeight { get; set; }

        /// <summary>Detectorの全ピクセル数</summary>
        public int ImageLength { get { return ImageWidth * ImageHeight; } }

        /// <summary>Detectorの解像度 (mm/pixel)</summary>
        public double Resolution { get; set; }

        /// <summary>Detectorの中心(ダイレクトスポット)位置 (ピクセル単位)</summary>
        public PointD Center { get; set; }

        /// <summary>マスクされたピクセル</summary>
        public bool[]? MaskedArea { get; set; }

        /// <summary>ピクセルが対応する逆空間ベクトルと面積</summary>
        public ((double X, double Y, double Z) Vec, double Area)[]? Reciprocal { get; set; }

        /// <summary>逆空間における最大Z値</summary>
        public double MaxReciproZ { get; set; }

        public AreaDetector(int width, int height, double resolution, PointD center, WaveProperty waveProperty, double cameraLength)
        {
            ImageWidth = width;
            ImageHeight = height;
            Resolution = resolution;
            Center = center;
            WaveProperty = waveProperty;
            CameraLength = cameraLength;
        }

        //public byte[] PolycrystallineImageArray;

        /// <summary>ピクセル位置X,Yが相当する逆空間ベクトルを返す</summary>
        /// <param name="x"></param>
        /// <param name="y"></param>
        /// <returns></returns>
        public Vector3DBase convertClientToReciprocalSpace(double x, double y)
        {
            #region 261111Cl 変更前 (本体は下のタプル版へ移した。計算式は同一)
            ////まずフィルム上の位置を取得
            //double px = (x - Center.X) * Resolution, py = -(y - Center.Y) * Resolution, len = Math.Sqrt(px * px + py * py);
            ////次に、それを逆空間上の点に変換
            ////まず、sinθを求める
            //double theta = Math.Atan(len / CameraLength) / 2;
            //double sin = Math.Sin(theta);
            ////var Z = (1 - Math.Cos(twoTheta)) / WaveLength;
            //var Z = 2 * sin * sin / WaveLength;
            ////var temp = 1 / pLen * Math.Sqrt((4 * sinTheta * sinTheta / WaveLength / WaveLength) - Z * Z);
            //var temp = Z / len * Math.Sqrt(1 / (sin * sin) - 1);
            //return new Vector3DBase(px * temp, py * temp, Z);
            #endregion
            return new Vector3DBase(convertClientToReciprocalSpaceTuple(x, y)); // 261111Cl
        }

        /// <summary>ピクセル位置X,Yが相当する逆空間ベクトルを返す (内部用のタプル版。割り当てなし)</summary>
        private (double X, double Y, double Z) convertClientToReciprocalSpaceTuple(double x, double y) // 261111Cl 追加
        {
            //まずフィルム上の位置を取得
            double px = (x - Center.X) * Resolution, py = -(y - Center.Y) * Resolution, len = Math.Sqrt(px * px + py * py);
            //次に、それを逆空間上の点に変換
            //まず、sinθを求める
            double theta = Math.Atan(len / CameraLength) / 2;
            double sin = Math.Sin(theta);
            //var Z = (1 - Math.Cos(twoTheta)) / WaveLength;
            var Z = 2 * sin * sin / WaveLength;
            //var temp = 1 / pLen * Math.Sqrt((4 * sinTheta * sinTheta / WaveLength / WaveLength) - Z * Z);
            var temp = Z / len * Math.Sqrt(1 / (sin * sin) - 1);
            return (px * temp, py * temp, Z);
        }


        public void SetReciprocalSpace()
        {
            SetReciporocalAreaAndVectors();
            setMaxReciprocalZ();
        }

        public void setMaxReciprocalZ()
        {
            if (MaskedArea == null || MaskedArea.Length != ImageLength)
            {
                if (Reciprocal != null && Reciprocal.Length > 0)
                    MaxReciproZ = new[] { Reciprocal[0].Vec.Z, Reciprocal[ImageWidth - 1].Vec.Z, Reciprocal[(ImageHeight - 1) * ImageWidth].Vec.Z, Reciprocal[ImageLength - 1].Vec.Z }.Max();
                else
                {
                    MaxReciproZ = new[] {
                        convertClientToReciprocalSpace(0, 0).Z,
                        convertClientToReciprocalSpace(ImageWidth-1, 0).Z,
                        convertClientToReciprocalSpace(0, ImageHeight-1).Z,
                        convertClientToReciprocalSpace(ImageWidth-1, ImageHeight-1).Z
                    }.Max();
                }
            }
            else
            {
                double max = double.NegativeInfinity;
                for (int h = 0; h < ImageHeight; h++)
                    for (int w = 0; w < ImageWidth; w++)
                        if (!MaskedArea[h * ImageWidth + w])
                            // 260712Cl 修正: Resolution(mm/pixel)は線形量。旧 sqrt(dist²*Resolution)=dist*√Resolution は単位破綻していた。
                            // max にはピクセル距離²のみを蓄積し、下で sqrt(max)*Resolution により線形距離へ変換する (正準変換 convertClientToReciprocalSpace L72 と整合)。
                            // max = Math.Max(((...)+(...)) * Resolution, max); // 260712Cl 変更前
                            max = Math.Max((h - Center.Y) * (h - Center.Y) + (w - Center.X) * (w - Center.X), max);
                // MaxReciproZ = (1 - Math.Cos(Math.Atan(Math.Sqrt(max) / CameraLength))) / WaveLength; // 260712Cl 変更前
                MaxReciproZ = (1 - Math.Cos(Math.Atan(Math.Sqrt(max) * Resolution / CameraLength))) / WaveLength;
            }
        }

        /// <summary>ピクセルが対応する逆空間の面積およびベクトルを計算し、ReciprocalAreasにセットする</summary>
        private void SetReciporocalAreaAndVectors()
        {
            Reciprocal = new ((double X, double Y, double Z) Vec, double Area)[ImageWidth * ImageHeight];
            Parallel.For(0, ImageHeight, y =>
            {
                for (int x = 0; x < ImageWidth; x++)
                {
                    #region 261111Cl 変更前 (画素ごとに Vector3DBase を 8 個割り当てていた)
                    //var right = convertClientToReciprocalSpace(x + 0.5, y);
                    //var left = convertClientToReciprocalSpace(x - 0.5, y);
                    //var bottom = convertClientToReciprocalSpace(x, y + 0.5);
                    //var top = convertClientToReciprocalSpace(x, y - 0.5);

                    //Reciprocal[y * ImageWidth + x] = (convertClientToReciprocalSpace(x, y).Tuple, Vector3DBase.VectorProduct(right - left, top - bottom).Length);
                    #endregion
                    // 261111Cl タプル版でスカラー計算。引き算・外積 (VectorProduct)・長さ (Length) の式と順序は同一
                    var right = convertClientToReciprocalSpaceTuple(x + 0.5, y);
                    var left = convertClientToReciprocalSpaceTuple(x - 0.5, y);
                    var bottom = convertClientToReciprocalSpaceTuple(x, y + 0.5);
                    var top = convertClientToReciprocalSpaceTuple(x, y - 0.5);
                    double ax = right.X - left.X, ay = right.Y - left.Y, az = right.Z - left.Z;
                    double bx = top.X - bottom.X, by = top.Y - bottom.Y, bz = top.Z - bottom.Z;
                    double cx = ay * bz - az * by, cy = az * bx - ax * bz, cz = ax * by - ay * bx;

                    Reciprocal[y * ImageWidth + x] = (convertClientToReciprocalSpaceTuple(x, y), Math.Sqrt(cx * cx + cy * cy + cz * cz));
                }
            });
        }
    }
}