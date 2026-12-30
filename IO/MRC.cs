// 261217Cl 変更: null 許容の注釈
using System;
using System.Collections.Generic;
using System.IO;
using System.Runtime.InteropServices;// 261111Cl 追加

namespace Crystallography
{
    public class MRC
    {

        #region プロパティ 基本 https://www.ccpem.ac.uk/mrc_format/mrc2014.php
        /// <summary>number of columns in 3D data array (fast axis)</summary>
        public int NX { get; set; }
        /// <summary>number of rows in 3D data array (medium axis)</summary>
        public int NY { get; set; }
        /// <summary>number of sections in 3D data array (slow axis)</summary>
        public int NZ { get; set; }
        /// <summary>
        /// 0: 8-bit signed integer (range -128 to 127);
        /// 1: 16-bit signed integer;
        /// 2: 32-bit signed real;
        /// 3: transform : complex 16-bit integers;
        /// 4: transform : complex 32-bit reals;
        /// 6: 16-bit unsigned integer;
        /// 12: 16-bit float (IEEE 754 half);   (261112Cl 追記: 3・4 は振幅として読む。12 も読む)
        /// </summary>
        public int MODE { get; set; }
        /// <summary>location of first column in unit cell</summary>
        public int NXSTART { get; set; }
        /// <summary>location of first row in unit cell</summary>
        public int NYSTART { get; set; }
        /// <summary>location of first section in unit cell</summary>
        public int NZSTART { get; set; }
        /// <summary>sampling along X axis of unit cell</summary>
        public int MX { get; set; }
        /// <summary>sampling along Y axis of unit cell</summary>
        public int MY { get; set; }
        /// <summary>sampling along Z axis of unit cell</summary>
        public int MZ { get; set; }
        /// <summary>cell dimensions in angstroms</summary>
        public double[]? CELLA { get; set; }
        /// <summary>cell angles in degrees</summary>
        public double[]? CELLB { get; set; }

        /// <summary>axis corresp to cols (1,2,3 for X,Y,Z)</summary>
        public int MAPC { get; set; }

        /// <summary>axis corresp to rows (1,2,3 for X,Y,Z)</summary>
        public int MAPR { get; set; }

        /// <summary>axis corresp to sections (1,2,3 for X,Y,Z)</summary>
        public int MAPS { get; set; }

        /// <summary>minimum density value</summary>
        public double DMIN { get; set; }

        /// <summary>maximum density value</summary>
        public double DMAX { get; set; }
        /// <summary>mean density value</summary>
        public double DMEAN { get; set; }

        /// <summary>space group number</summary>
        public int ISPG { get; set; }
        /// <summary>size of extended header (which follows main header) in bytes</summary>
        public int NSYMBT { get; set; }
        /// <summary>extra space used for anything - 0 by default</summary>
        public int EXTLA { get; set; }

        /// <summary>code for the type of extended header</summary>
        public string? EXTTYP { get; set; }
        /// <summary>version of the MRC format</summary>
        public int NVERSION { get; set; }

        /// <summary>phase origin (pixels) or origin of subvolume (A)</summary>
        public double[]? ORIGIN { get; set; }

        /// <summary>character string 'MAP ' to identify file type</summary>
        public string? MAP { get; set; }
        /// <summary>machine stamp encoding byte ordering of data</summary>
        public string? MACHST { get; set; }

        /// <summary>rms deviation of map from mean density</summary>
        public double RMS { get; set; }

        /// <summary>number of labels being used</summary>
        public int NLABEL { get; set; }

        /// <summary>10 80-character text labels</summary>
        public string? LABEL { get; set; }

        #endregion

        #region 拡張ヘッダ

        //イメージ、装置、アプリケーション
        /// <summary>
        /// 0; 0x0000; Int32; NA;
        /// Metadata size[bytes]
        /// </summary>
        public int Metadata_size { get; set; }
        /// <summary>
        /// 4; 0x0004; Int32; NA; 
        /// Version ID of the metadata format. 0 = Initial version which is described here
        /// </summary>
        public int Metadata_version { get; set; }
        /// <summary>
        ///  8; 0x0008; UInt32; NA; 
        ///  Individual bits indicate which metadata fields are set.  
        /// </summary>
        public uint Bitmask_1 { get; set; }
        /// <summary>
        ///  12; 0x000C; Float64; Bitmask 1 – #0; 
        ///  Time when the image was taken. The used format is the DATE data type that is used in OLE automation by Microsoft:
        ///   Microsoft OLE DATE data type specification (https://msdn.microsoft.com/enus/ llibrary/38wh24td.aspx)
        /// </summary>
        public double Timestamp { get; set; }
        /// <summary>
        /// 20; 0x0014; 16 chars; Bitmask 1 – #1; 
        /// Identifier for microscope type (Krios, Talos, Titan, Metrios, etc.)
        /// </summary>
        public string? Microscope_type { get; set; }// 
        /// <summary>
        ///  36; 0x0024; 16 chars; Bitmask 1 – #2;
        ///  Microscope identifier
        /// </summary>
        public string? D_Number { get; set; }//
        /// <summary>
        ///  52; 0x0034; 16 chars; Bitmask 1 – #3;
        ///  Application name
        /// </summary>
        public string? Application { get; set; }//
        /// <summary>68; 0x0044; 16 chars; Bitmask 1 – #4;</summary>
        public string? Application_version { get; set; }//

        //電子銃 
        /// <summary>
        /// 84; 0x0054; Float64; Bitmask 1 – #5;
        /// High tension [Volt]
        /// </summary>
        public double HT { get; set; }
        /// <summary>
        /// 92; 0x005C; Float64; Bitmask 1 – #6;
        /// Dose[electrons / m²]
        /// </summary>
        public double Dose { get; set; }//

        //ステージ 
        /// <summary>
        /// 100; 0x0064; Float64; Bitmask 1 – #7;
        /// Holder Alpha tilt along axis[degr.]
        /// </summary>
        public double Alpha_tilt { get; set; }//
        /// <summary>
        /// 108; 0x006C; Float64; Bitmask 1 – #8;
        /// Holder Beta tilt along axis[degr.]
        /// </summary>
        public double Beta_tilt { get; set; } //
        /// <summary>
        /// 116; 0x0074; Float64; Bitmask 1 – #9;
        /// Stage X position[m]
        /// </summary>
        public double X_Stage { get; set; }//
        /// <summary>
        /// 124; 0x007C; Float64; Bitmask 1 – #10;
        /// Stage Y position[m]
        /// </summary>
        public double Y_Stage { get; set; }// 
        /// <summary>
        /// 132; 0x0084; Float64; Bitmask 1 – #11;
        /// Stage Z position[m]
        /// </summary>
        public double Z_Stage { get; set; }// 
        /// <summary>
        ///  140; 0x008C; Float64; Bitmask 1 – #12;
        ///  Angle of tilt axis in image[degr.]
        /// </summary>
        public double Tilt_axis_angle { get; set; }//
        /// <summary>
        /// 148; 0x0094; Float64; Bitmask 1 – #13;
        /// Measured rotation angle after b flip [degr.] (Tomography only)
        /// </summary>
        public double Dual_axis_rotation { get; set; }// 

        //ピクセルサイズ
        /// <summary>
        /// 156; 0x009C; Float64; Bitmask 1 – #14.
        /// Pixel size X[m]
        /// </summary>
        public double Pixel_size_X { get; set; }//
        /// <summary>
        ///  164; 0x00A4; Float64; Bitmask 1 – #15;
        ///  Pixel size Y[m]
        /// </summary>
        public double Pixel_size_Y { get; set; }//

        //光学系
        /// <summary>
        /// 220; 0x00DC; Float64; Bitmask 1 – #22;
        /// Defocus[m]
        /// </summary>
        public double Defocus { get; set; }// 
        /// <summary>
        /// 228 0x00E4 Float64 Bitmask 1 – #23;
        /// STEM defocus [m]
        /// </summary>
        public double STEM_Defocus { get; set; }// 
        /// <summary>
        /// 236 0x00EC Float64 Bitmask 1 – #24;
        /// Relative defocus applied by application[m]
        /// </summary>
        public double Applied_defocus { get; set; }// 
        /// <summary>
        /// 244 0x00F4 Int32 Bitmask 1 – #25;
        /// 1:TEM, 2:STEM
        /// </summary>
        public int Instrument_mode { get; set; }//
        /// <summary>
        /// 248 0x00F8 Int32  Bitmask 1 – #26;
        /// 1: Imaging, 2: Diffraction
        /// </summary>
        public int Projection_mode { get; set; }// 
        /// <summary>
        /// 252 0x00FC 16 chars Bitmask 1 – #27;
        /// LM, HM, Lorentz
        /// </summary>
        public string? Objective_lens_mode { get; set; }// 
        /// <summary>
        /// 268 0x010C 16 chars Bitmask 1 – #28;
        /// Mi, SA, Mh
        /// </summary>
        public string? High_magnification_mode { get; set; }// 
        /// <summary>
        /// 284 0x011C Int32 Bitmask 1 – #29;
        /// 1 = micro, 2 = nano 
        /// </summary>
        public int Probe_mode { get; set; }// 
        /// <summary>
        /// 288 0x0120 Bool Bitmask 1 – #30;
        /// TRUE when the magnifications are adapted to the energy filter
        /// </summary>
        public bool EFTEM_On { get; set; } // 
        /// <summary>
        ///  289 0x0121 Float64 Bitmask 1 – #31 ;
        ///  Nominal magnification
        /// </summary>
        public double Magnification { get; set; }//
        /// <summary>
        /// 297 0x0129 UInt32 NA;
        /// Individual bits indicate which metadata fields are set.
        /// </summary>
        public uint Bitmask_2 { get; set; } // 
        /// <summary>
        ///  301 0x012D Float64 Bitmask 2 – #0;
        ///   Nominal camera length[m]
        /// </summary>
        public double Camera_length { get; set; }//
        /// <summary>309 0x0135 Int32 Bitmask 2 – #1</summary>
        public int Spot_index { get; set; }// 
        /// <summary>
        /// 313 0x0139 Float64 Bitmask 2 – #2;
        /// TEM: beam diameter in meters, STEM: not used, Undefined on 2 lens condenser systems
        /// </summary>
        public double Illuminated_area { get; set; }// 
        /// <summary>
        /// 321 0x0141 Float64 Bitmask 2 – #3;
        /// Uncalibrated measure of beam diameter on 2 lens condenser systems
        /// </summary>
        public double Intensity { get; set; }// 
        /// <summary>
        /// 329 0x0149 Float64 Bitmask 2 – #4;
        /// [degr.] Undefined on 2 lens condenser systems
        /// </summary>
        public double Convergence_angle { get; set; }// 
        /// <summary>
        /// 337 0x0151 16 chars Bitmask 2 – #5;
        /// None, Parallel, Probe, Free, Undefined on 2 lens condenser systems
        /// </summary>
        public string? Illumination_mode { get; set; }// 
        /// <summary>
        ///  353 0x0161 Bool Bitmask 2 – #6;
        ///  Undefined on 2 lens condenser systems
        /// </summary>
        public bool Wide_convergence_angle_range { get; set; }//


        //EFTEM イメージ
        /// <summary>354 0x0162 Bool Bitmask 2 – #7</summary>
        public bool Slit_inserted { get; set; }//
        /// <summary>
        /// 355 0x0163 Float64 Bitmask 2 – #8;
        /// Slit width [eV]
        /// </summary>
        public double Slit_width { get; set; }// 
        /// <summary>
        ///  363 0x016B Float64 Bitmask 2 – #9;
        ///  [Volt] 
        /// </summary>
        public double Acceleration_voltage_offset { get; set; }//
        /// <summary>
        /// 371 0x0173 Float64 Bitmask 2 – #10;
        /// [Volt]
        /// </summary>
        public double Drift_tube_voltage { get; set; }//
        /// <summary>
        /// 379 0x017B Float64 Bitmask 2 – #11;
        /// [eV]
        /// </summary>
        public double Energy_shift { get; set; }// 
        /// <summary>
        ///  387 0x0183 Float64 Bitmask 2 – #12;
        ///  Corrective image or beam shift relative to exposure preset (in logical units).
        ///  TEM: pure image shift, STEM: image-beamshift-
        /// </summary>
        public double Shift_offset_X { get; set; }//
        /// <summary>
        ///  395 0x018B Float64 Bitmask 2 – #13. 
        ///  Corrective image or beam shift relative to exposure preset (in logical units).
        ///  TEM: pure image shift, STEM: image-beamshift-
        /// </summary>
        public double Shift_offset_Y { get; set; }//
        /// <summary>
        /// 403 0x0193 Float64 Bitmask 2 – #14;
        /// Applied shift due to optimized position and tracking(in logical units).
        /// TEM: image beam shift, STEM: beam shift-
        /// </summary>
        public double Shift_X { get; set; }// 
        /// <summary>
        /// 411 0x019B Float64 Bitmask 2 – #15;
        /// Applied shift due to optimized position and tracking(in logical units).
        /// TEM: image beam shift; STEM: beam shift-
        /// </summary>
        public double Shift_Y { get; set; }// 
        /// <summary>
        /// 419 0x01A3 Float64 Bitmask 2 – #16;
        /// Camera or dose fraction exposure time
        /// </summary>
        public double Integration_time { get; set; }// 
        /// <summary>427 0x01AB Int32 Bitmask 2 – #17 -</summary>
        public int Binning_Width { get; set; }// 
        /// <summary>431 0x01AF Int32 Bitmask 2 – #18 -</summary>
        public int Binning_Height { get; set; }// 


        //カメラ
        /// <summary>
        /// 435 0x01B3 16 chars Bitmask 2 – #19;
        /// TEM: Name of the camera; STEM imaging: <empty>
        /// </summary>
        public string? Camera_name { get; set; }//

        /// <summary>451 0x01C3 Int32 Bitmask 2 – #20 -</summary>
        public int Readout_area_left { get; set; }// 
        /// <summary>455 0x01C7 Int32 Bitmask 2 – #21 -</summary>
        public int Readout_area_top { get; set; }// 
        /// <summary>459 0x01CB Int32 Bitmask 2 – #22 -</summary>
        public int Readout_area_right { get; set; }// 
        /// <summary>463 0x01CF Int32 Bitmask 2 – #23 -</summary>
        public int Readout_area_bottom { get; set; }// 
        /// <summary>467 0x01D3 Bool Bitmask 2 – #24. -</summary>
        public bool Ceta_noise_reduction { get; set; }// 
        /// <summary>468 0x01D4 Int32 Bitmask 2 – #25. Number of frames summed for dynamic range</summary>
        public int Ceta_frames_summed { get; set; }// 
        /// <summary>472 0x01D8 Bool Bitmask 2 – #26. -</summary>
        public bool Direct_detector_electron_counting { get; set; }// 
        /// <summary>473 0x01D9 Bool Bitmask 2 – #27 -</summary>
        public bool Direct_detector_align_frames { get; set; }// 
        /// <summary>474 0x01DA Int32 Bitmask 2 – #28 -</summary>
        public int Camera_param_reserved_0 { get; set; }// 
        /// <summary>478 0x01DE Int32 Bitmask 2 – #29 -</summary>
        public int Camera_param_reserved_1 { get; set; }// 
        /// <summary>482 0x01E2 Int32 Bitmask 2 – #30 -</summary>
        public int Camera_param_reserved_2 { get; set; }// 
        /// <summary>486 0x01E6 Int32 Bitmask 2 – #31 -</summary>
        public int Camera_param_reserved_3 { get; set; }// 
        /// <summary>490 0x01EA UInt32 NA Individual bits indicate which metadata fields are set.</summary>
        public uint Bitmask_3 { get; set; }// 
        /// <summary>494 0x01EE Int32 Bitmask 3 – #0 -</summary>
        public int Camera_param_reserved_4 { get; set; }// 
        /// <summary>498 0x01F2 Int32 Bitmask 3 – #1 -</summary>
        public int Camera_param_reserved_5 { get; set; }// 
        /// <summary>502 0x01F6 Int32 Bitmask 3 – #2 -</summary>
        public int Camera_param_reserved_6 { get; set; }// 
        /// <summary>506 0x01FA Int32 Bitmask 3 – #3 -</summary>
        public int Camera_param_reserved_7 { get; set; }// 
        /// <summary>519 0x0207 16 chars Bitmask 3 – #7 -</summary>
        public string? STEM_Detector_name { get; set; }// 
        /// <summary>535 0x0217 Float64 Bitmask 3 – #8 -</summary>
        public double Gain { get; set; }// 
        /// <summary>543 0x021F Float64 Bitmask 3 – #9 -</summary>
        public double Offset { get; set; }// 
        /// <summary>551 0x0227 Int32 Bitmask 3 – #10 -</summary>
        public int STEM_param_reserved_0 { get; set; }// 
        /// <summary>555 0x022B Int32 Bitmask 3 – #11 -</summary>
        public int STEM_param_reserved_1 { get; set; }// 
        /// <summary>559 0x022F Int32 Bitmask 3 – #12 -</summary>
        public int STEM_param_reserved_2 { get; set; }// 
        /// <summary>563 0x0233 Int32 Bitmask 3 – #13 -</summary>
        public int STEM_param_reserved_3 { get; set; }// 
        /// <summary>567 0x0237 Int32 Bitmask 3 – #14 -</summary>
        public int STEM_param_reserved_4 { get; set; }// 

        //スキャン設定
        /// <summary>
        ///  571 0x023B Float64 Bitmask 3 – #15;
        ///  Dwell time per pixel [sec]
        /// </summary>
        public double Dwell_time { get; set; }//
        /// <summary>
        /// 579 0x0243 Float64 Bitmask 3 – #16;
        /// Frame time [sec] (currently it will not be used)
        /// </summary>
        public double Frame_time { get; set; }// 
        /// <summary>587 0x024B Int32 Bitmask 3 – #17 -</summary>
        public int Scan_size_left { get; set; }// 
        /// <summary>591 0x024F Int32 Bitmask 3 – #18 -</summary>
        public int Scan_size_top { get; set; }//
        /// <summary>595 0x0253 Int32 Bitmask 3 – #19 -</summary>
        public int Scan_size_right { get; set; }// 
        /// <summary>599 0x0257 Int32 Bitmask 3 – #20 -</summary>
        public int Scan_size_bottom { get; set; }// 
        /// <summary>603 0x025B Float64 Bitmask 3 – #21 Field of view[m]</summary>
        public double Full_scan_FOV_X { get; set; }// 
        /// <summary>611 0x0263 Float64 Bitmask 3 – #22 -</summary>
        public double Full_scan_FOV_Y { get; set; }// 


        //EDS元素マップ
        /// <summary>619 0x026B 16 chars Bitmask 3 – #23 -</summary>
        public string? Element { get; set; }
        /// <summary>635 0x027B Float64 Bitmask 3 – #24 -</summary>
        public double Energy_interval_lower { get; set; }
        /// <summary>643 0x0283 Float64 Bitmask 3 – #25 -</summary>
        public double Energy_interval_higher { get; set; }
        /// <summary>651 0x028B Int32 Bitmask 3 – #26 -</summary>
        public int Method { get; set; }


        //ドーズ 
        /// <summary>655 0x028F Bool Bitmask 3 – #27 -</summary>
        bool Is_dose_fraction { get; set; }
        /// <summary>656 0x0290 Int32 Bitmask 3 – #28 -</summary>
        int Fraction_number { get; set; }
        /// <summary>660 0x0294 Int32 Bitmask 3 – #29 -</summary>
        int Start_frame { get; set; }
        /// <summary>664 0x0298 Int32 Bitmask 3 – #30 -</summary>
        int End_frame { get; set; }

        //再構築
        /// <summary>668 0x029C 80 chars Bitmask 3 – #31 -</summary>
        string? Input_stack_filename { get; set; }

        /// <summary>748 0x02EC UInt32 NA. Individual bits indicate which metadata fields are set.</summary>
        uint Bitmask_4 { get; set; }
        /// <summary>
        /// 752 0x02F0 Float64 Bitmask 4 – #0
        /// Alpha tilt min (261230Cl 訂正)
        /// </summary>
        double Alpha_tilt_min { get; set; }

        /// <summary>760 0x02F8 Float64 Bitmask 4 – #1</summary>
        double Alpha_tilt_max { get; set; }
        #endregion

        public List<List<double>>? Images { get; set; }


        public MRC(string filename)
        {
            try
            {
                //using var br = new BinaryReader(new FileStream(filename, FileMode.Open, FileAccess.Read)); // 261112Cl 変更前
                // 261112Cl 変更 (作者承認・挙動が変わる): バイト順の印 MACHST (212 バイト目) が 0x11 0x11 ならビッグエンディアン (MRC2014)。
                //  以前は常にリトルエンディアンとして読み、ビッグエンディアンのファイルではヘッダも画素も誤読していた。
                //  基本ヘッダ (1024 バイト) を先に読み、ビッグエンディアンなら数値の欄 (4 バイトの整数・実数) だけを反転してから、従来と同じ順に読む。
                //  文字の欄 (EXTTYP 104・MAP 208・MACHST 212・LABEL 224〜) は反転しない。拡張ヘッダ (FEI1) からはファイルを直接読む。
                using var file = new BinaryReader(new FileStream(filename, FileMode.Open, FileAccess.Read));
                var header = file.ReadBytes(1024);
                if (header.Length < 1024)
                    throw new EndOfStreamException();//従来と同じく、短すぎるファイルは読めない (下の catch で Images = null)
                bool bigEndian = header[212] == 0x11 && header[213] == 0x11;
                if (bigEndian)
                    foreach (var (start, end) in new[] { (0, 104), (108, 208), (216, 224) })
                        for (int p = start; p < end; p += 4)
                            Array.Reverse(header, p, 4);
                var br = new BinaryReader(new MemoryStream(header));

                #region 基本ヘッダ
                NX = br.ReadInt32();//position: 0
                NY = br.ReadInt32();//4
                NZ = br.ReadInt32();//8
                MODE = br.ReadInt32();//12
                NXSTART = br.ReadInt32();//16
                NYSTART = br.ReadInt32();//20
                NZSTART = br.ReadInt32();//24
                MX = br.ReadInt32();//28
                MY = br.ReadInt32();//32
                MZ = br.ReadInt32();//36
                // 261230Cl 変更前
                //CELLA = new double[3];
                //CELLA[0] = br.ReadSingle();//40
                //CELLA[1] = br.ReadSingle();//44
                //CELLA[2] = br.ReadSingle();//48
                //CELLB = new double[3];
                //CELLB[0] = br.ReadSingle();//52
                //CELLB[1] = br.ReadSingle();//56
                //CELLB[2] = br.ReadSingle();//60
                CELLA = [br.ReadSingle(), br.ReadSingle(), br.ReadSingle()];//40, 44, 48 // 261230Cl 変更
                CELLB = [br.ReadSingle(), br.ReadSingle(), br.ReadSingle()];//52, 56, 60 // 261230Cl 変更

                MAPC = br.ReadInt32();//64
                MAPR = br.ReadInt32();//68
                MAPS = br.ReadInt32();//72

                DMIN = br.ReadSingle();//76
                DMAX = br.ReadSingle();//80
                DMEAN = br.ReadSingle();//84

                ISPG = br.ReadInt32();//88

                NSYMBT = br.ReadInt32();//92

                br.BaseStream.Position = 104;
                EXTTYP = new string(br.ReadChars(4));//104

                NVERSION = br.ReadInt32();//108

                br.BaseStream.Position = 196;
                ORIGIN = new double[3];
                ORIGIN[0] = br.ReadSingle();//196
                ORIGIN[1] = br.ReadSingle();//200
                ORIGIN[2] = br.ReadSingle();//204

                MAP = new string(br.ReadChars(4));//208

                MACHST = new string(br.ReadChars(4));//212

                RMS = br.ReadSingle();//216

                NLABEL = br.ReadInt32();//220

                LABEL = new string(br.ReadChars(800)).TrimEnd(new[] { '\0' });//224

                #endregion

                br = file; // 261112Cl 追加: ここから先 (拡張ヘッダと画素) はファイルから読む

                #region FEI1ヘッダ
                if (EXTTYP == "FEI1")
                {
                    //イメージ、装置、アプリケーション
                    br.BaseStream.Position = 1024 + 0;
                    Metadata_size = br.ReadInt32();//0
                    Metadata_version = br.ReadInt32();//4
                    Bitmask_1 = br.ReadUInt32();//8
                    Timestamp = br.ReadDouble();//12
                    Microscope_type = new string(br.ReadChars(16));//20
                    D_Number = new string(br.ReadChars(16));//36 // 260718Cl: D_Number (オフセット36) の読み込みが抜けており、Application/Application_version が 1 フィールド分ずれていた (次セクションは Position 再設定のため波及なし)
                    Application = new string(br.ReadChars(16));//52
                    Application_version = new string(br.ReadChars(16));//68

                    //電子銃
                    br.BaseStream.Position = 1024 + 84;
                    HT = br.ReadDouble();//84
                    Dose = br.ReadDouble();//92

                    //ステージ
                    br.BaseStream.Position = 1024 + 100;
                    Alpha_tilt = br.ReadDouble();//100
                    Beta_tilt = br.ReadDouble();//108
                    X_Stage = br.ReadDouble();//116
                    Y_Stage = br.ReadDouble();//124
                    Z_Stage = br.ReadDouble();//132
                    Tilt_axis_angle = br.ReadDouble();//140
                    Dual_axis_rotation = br.ReadDouble();//148

                    //ピクセルサイズ
                    Pixel_size_X = br.ReadDouble();//156
                    Pixel_size_Y = br.ReadDouble();//164

                    //光学系
                    br.BaseStream.Position = 1024 + 220;
                    Defocus = br.ReadDouble();//220
                    STEM_Defocus = br.ReadDouble();//228
                    Applied_defocus = br.ReadDouble();//236
                    Instrument_mode = br.ReadInt32();//244
                    Projection_mode = br.ReadInt32();//248
                    Objective_lens_mode = new string(br.ReadChars(16));//252
                    High_magnification_mode = new string(br.ReadChars(16));//268
                    Probe_mode = br.ReadInt32();//284
                    EFTEM_On = br.ReadBoolean();//288
                    Magnification = br.ReadDouble();//289
                    Bitmask_2 = br.ReadUInt32();//297
                    Camera_length = br.ReadDouble();//301
                    Spot_index = br.ReadInt32(); //309
                    Illuminated_area = br.ReadDouble();//313
                    Intensity = br.ReadDouble();//321
                    Convergence_angle = br.ReadDouble();//329
                    Illumination_mode = new string(br.ReadChars(16));//337
                    Wide_convergence_angle_range = br.ReadBoolean();//353

                    //EFTEM イメージ
                    br.BaseStream.Position = 1024 + 354;
                    Slit_inserted = br.ReadBoolean();//354
                    Slit_width = br.ReadDouble();//355
                    Acceleration_voltage_offset = br.ReadDouble();//363
                    Drift_tube_voltage = br.ReadDouble();//371
                    Energy_shift = br.ReadDouble();//379
                    Shift_offset_X = br.ReadDouble();//387
                    Shift_offset_Y = br.ReadDouble();//395
                    Shift_X = br.ReadDouble();//403
                    Shift_Y = br.ReadDouble();//411
                    Integration_time = br.ReadDouble();//419
                    Binning_Width = br.ReadInt32();//427
                    Binning_Height = br.ReadInt32();//431

                    //カメラ
                    br.BaseStream.Position = 1024 + 435;
                    Camera_name = new string(br.ReadChars(16));//435
                    Readout_area_left = br.ReadInt32();//451
                    Readout_area_top = br.ReadInt32();//455
                    Readout_area_right = br.ReadInt32();//459
                    Readout_area_bottom = br.ReadInt32();//463
                    Ceta_noise_reduction = br.ReadBoolean();//467
                    Ceta_frames_summed = br.ReadInt32();//468
                    Direct_detector_electron_counting = br.ReadBoolean();//472
                    Direct_detector_align_frames = br.ReadBoolean();//473
                    Camera_param_reserved_0 = br.ReadInt32();//474
                    Camera_param_reserved_1 = br.ReadInt32();//478
                    Camera_param_reserved_2 = br.ReadInt32();//482
                    Camera_param_reserved_3 = br.ReadInt32();//486
                    Bitmask_3 = br.ReadUInt32();//490
                    Camera_param_reserved_4 = br.ReadInt32();//494
                    Camera_param_reserved_5 = br.ReadInt32();//498
                    Camera_param_reserved_6 = br.ReadInt32();//502
                    Camera_param_reserved_7 = br.ReadInt32();//506

                    //STEM 
                    br.BaseStream.Position = 1024 + 519;
                    STEM_Detector_name = new string(br.ReadChars(16));//519
                    Gain = br.ReadDouble();//535
                    Offset = br.ReadDouble();//543
                    STEM_param_reserved_0 = br.ReadInt32();//551
                    STEM_param_reserved_1 = br.ReadInt32();//555
                    STEM_param_reserved_2 = br.ReadInt32();//559
                    STEM_param_reserved_3 = br.ReadInt32();//563
                    STEM_param_reserved_4 = br.ReadInt32();//567

                    //スキャン設定
                    br.BaseStream.Position = 1024 + 571;
                    Dwell_time = br.ReadDouble();//571
                    Frame_time = br.ReadDouble();//579
                    Scan_size_left = br.ReadInt32();//587
                    Scan_size_top = br.ReadInt32();//591
                    Scan_size_right = br.ReadInt32();//595
                    Scan_size_bottom = br.ReadInt32();//599
                    Full_scan_FOV_X = br.ReadDouble();//603
                    Full_scan_FOV_Y = br.ReadDouble();//611

                    //EDS元素マップ
                    br.BaseStream.Position = 1024 + 619;
                    Element = new string(br.ReadChars(16));//619
                    Energy_interval_lower = br.ReadDouble();//635
                    Energy_interval_higher = br.ReadDouble();//643
                    Method = br.ReadInt32();//651

                    //ドーズ
                    br.BaseStream.Position = 1024 + 655;
                    Is_dose_fraction = br.ReadBoolean();//655
                    Fraction_number = br.ReadInt32();//656
                    Start_frame = br.ReadInt32();//660
                    End_frame = br.ReadInt32();//664

                    //再構築
                    br.BaseStream.Position = 1024 + 668;
                    Input_stack_filename = new string(br.ReadChars(80));//668
                    Bitmask_4 = br.ReadUInt32();//748
                    Alpha_tilt_min = br.ReadDouble();//752
                    Alpha_tilt_max = br.ReadDouble();//760

                    br.BaseStream.Position = 1024 + NSYMBT;// Metadata_size;
                }
                #endregion

                #region 画像強度を読み込み
                //261111Cl 追加 (作者承認・挙動が変わる): MRC2014 (https://www.ccpem.ac.uk/mrc_format/mrc2014.php) では、画素データは 1024 バイトの基本ヘッダと
                //  NSYMBT バイトの拡張ヘッダ (EXTTYP が CCP4, MRCO, SERI, AGAR, FEI1, FEI2, HDF5 のどれでも同じ) の後から始まる。
                //  従来は FEI1 のときだけ上で 1024 + NSYMBT へ移り、それ以外は LABEL を読み終えた位置 (ふつう 1024) から読んでいたため、
                //  拡張ヘッダを持つ FEI1 以外のファイル (SerialEM の SERI、FEI2 など) では画素がずれていた。負の NSYMBT (壊れたヘッダ) は 0 とみなす (従来の読み出し位置)。
                //261112Cl 追加 (作者承認・挙動が変わる): IMOD の印 (152 バイト目 imodStamp = 1146047817) があり、符号付きの旗 (156 バイト目 imodFlags の bit0) が 0 なら、
                //  MODE 0 は符号なし 8bit (0〜255) として書かれている (IMOD の定義。古い IMOD や SerialEM のファイル)。それ以外は MRC2014 どおり符号付き
                //br.BaseStream.Position = 152; // 261112Cl 変更前
                //bool unsignedMode0 = br.ReadInt32() == 1146047817 && (br.ReadInt32() & 1) == 0;
                bool unsignedMode0 = BitConverter.ToInt32(header, 152) == 1146047817 && (BitConverter.ToInt32(header, 156) & 1) == 0; // 261112Cl 変更: バイト順をそろえた基本ヘッダから読む
                br.BaseStream.Position = 1024L + Math.Max(NSYMBT, 0);

                //ここから画像を読み込み
                //if (NX * NY * NZ == 0) // 261124Cl 変更前: int の積が 2^32 (例 4096×4096×256) でちょうど 0 に桁あふれし、有効なスタックを空とみなしていた (codex2 第 1 回 C1-24)
                if (NX <= 0 || NY <= 0 || NZ <= 0) // 261124Cl 変更: 各次元を直接見る
                    Images = null;
                else
                {
                    #region 261111Cl 変更前: 容量指定なしの List に 1 画素ずつ Add していた
                    //var read = MODE switch
                    //{
                    //    0 => new Func<double>(() => (double)br.ReadByte() - 128),
                    //    1 => new Func<double>(() => (double)br.ReadInt16()),
                    //    2 => new Func<double>(() => (double)br.ReadSingle()),
                    //    6 => new Func<double>(() => (double)br.ReadUInt16()),
                    //    _ => new Func<double>(() => 0.0)
                    //};
                    //Images = new List<List<double>>();
                    //for (int z = 0; z < NZ; z++)
                    //{
                    //    Images.Add(new List<double>());
                    //    for (int y = 0; y < NY; y++)
                    //        for (int x = 0; x < NX; x++)
                    //            Images[z].Add(read());
                    //}
                    #endregion
                    //261111Cl 変更: 各フレームの List を画素数で確保して要素数をそろえ、その中身へ一括で読み込む (公開型 List<List<double>> は維持)。
                    //  MODE 0 は (double)byte - 128 を表で引く。未対応の MODE は従来どおり読まずに 0。
                    //double[] table0 = null;
                    //if (MODE == 0)
                    //{
                    //    table0 = new double[256];
                    //    for (int i = 0; i < 256; i++)
                    //        table0[i] = (double)i - 128;
                    //}
                    //261111Cl 変更 (作者承認・挙動が変わる): MODE 0 は MRC2014 (https://www.ccpem.ac.uk/mrc_format/mrc2014.php) の定義どおり
                    //  符号付き 8bit 整数 (sbyte, -128〜127) として読む。従来の byte - 128 は、バイト 0x00〜0x7F を -128〜-1、0x80〜0xFF を 0〜127 にずらしていた。
                    //int n = Math.Max(NX, 0) * Math.Max(NY, 0);//旧ループ (y < NY, x < NX) の回数と同じ // 261124Cl 変更前: 1 面の画素数も int で桁あふれした (例 65536×65536 で 0。codex2 第 3 回)
                    long nLong = (long)NX * NY; // 261124Cl 変更: 上で NX, NY > 0 を確かめてある
                    if (nLong > Array.MaxLength) throw new InvalidDataException($"MRC: one section has too many pixels ({NX} x {NY}).");
                    int n = (int)nLong;//旧ループ (y < NY, x < NX) の回数と同じ
                    Images = new List<List<double>>(Math.Max(NZ, 0));
                    for (int z = 0; z < NZ; z++)
                    {
                        var image = new List<double>(n);
                        Images.Add(image);
                        CollectionsMarshal.SetCount(image, n);
                        var span = CollectionsMarshal.AsSpan(image);
                        switch (MODE)
                        {
                            //case 0: ImageIO.ReadPixels<byte>(br.BaseStream, span, table: table0); break;
                            //case 0: ImageIO.ReadPixels<sbyte>(br.BaseStream, span); break;// 261111Cl 変更: 符号付き 8bit (MRC2014)
                            case 0:// 261112Cl 変更: IMOD の符号なしの旗があれば byte、それ以外は符号付き 8bit (MRC2014)
                                if (unsignedMode0) ImageIO.ReadPixels<byte>(br.BaseStream, span);
                                else ImageIO.ReadPixels<sbyte>(br.BaseStream, span);
                                break;
                            //case 1: ImageIO.ReadPixels<short>(br.BaseStream, span); break; // 261112Cl 変更前
                            //case 2: ImageIO.ReadPixels<float>(br.BaseStream, span); break;
                            //case 6: ImageIO.ReadPixels<ushort>(br.BaseStream, span); break;
                            // 261112Cl 変更: ビッグエンディアンのファイルはバイト順を反転して読む
                            case 1: ImageIO.ReadPixels<short>(br.BaseStream, span, bigEndian); break;
                            case 2: ImageIO.ReadPixels<float>(br.BaseStream, span, bigEndian); break;
                            case 6: ImageIO.ReadPixels<ushort>(br.BaseStream, span, bigEndian); break;
                            // 261112Cl 追加: 半精度実数 (MODE 12)
                            case 12: ImageIO.ReadPixels<Half>(br.BaseStream, span, bigEndian); break;
                            // 261112Cl 追加: 複素数 (MODE 3 = 16 bit 整数の組、MODE 4 = 32 bit 実数の組) は振幅 √(実部² + 虚部²) にする (以前は読まずに 0)
                            case 3 or 4:
                                {
                                    const int chunk = 1 << 15;
                                    var pair = new double[2 * Math.Min(chunk, Math.Max(n, 1))];
                                    for (int i = 0; i < n; i += chunk)
                                    {
                                        int m = Math.Min(chunk, n - i);
                                        var t = pair.AsSpan(0, 2 * m);
                                        if (MODE == 3) ImageIO.ReadPixels<short>(br.BaseStream, t, bigEndian);
                                        else ImageIO.ReadPixels<float>(br.BaseStream, t, bigEndian);
                                        for (int k = 0; k < m; k++)
                                            span[i + k] = Math.Sqrt(t[2 * k] * t[2 * k] + t[2 * k + 1] * t[2 * k + 1]);
                                    }
                                }
                                break;
                            default: span.Clear(); break;
                        }
                    }

                }
                #endregion
            }
            catch { Images = null; }

        }

    }
}
