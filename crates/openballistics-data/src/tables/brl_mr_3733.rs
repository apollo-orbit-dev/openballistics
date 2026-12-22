// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Tables 1, 2, 3, 4, 5, 6, 7 of R. L. McCoy, *The Aerodynamic Characteristics
//! of 7.62mm Match Bullets*, Memorandum Report BRL-MR-3733, US Army Ballistic
//! Research Laboratory, Aberdeen Proving Ground, Maryland, December 1988 (DTIC
//! ADA205633), printed pp. 51–57. The report is approved for public release
//! and is a work of the US Government.
//!
//! This file is generated from a verified transcription of the report. Do not
//! edit it by hand. Each number is written as the integer formed by its
//! printed digits and the count of digits printed after the decimal point; `N`
//! is a cell printed as dashes and `I` a cell that is not legible with
//! certainty in the scanned report.
//!
//! The tables are transcribed from the pages of the report cited above. Any
//! change to a cell must be checked against the printed page of the report,
//! naming the table and the printed page, and the expected values of this
//! crate's tests must be changed independently of it, from the report and not
//! from this file.

#[allow(unused_imports)]
use super::{
    AeroRow, MotionRow, PhysicalRow,
    Raw::{I, N, P},
    RawNote, SketchRow,
};

/// Table 1, "Average Physical Characteristics of 7.62mm Match Bullets",
/// printed p. 51.
///
/// Columns: reference diameter (mm), weight (g), centre of gravity (calibres
/// from the base), axial moment of inertia (g·cm²), transverse moment of
/// inertia (g·cm²).
pub(crate) static TABLE_1: [PhysicalRow; 3] = [
    PhysicalRow {
        name: "M118",
        cells: [(782, 2), (1127, 2), (180, 2), (716, 3), (678, 2)],
    },
    PhysicalRow {
        name: "190 Sierra",
        cells: [(782, 2), (1227, 2), (181, 2), (787, 3), (768, 2)],
    },
    PhysicalRow {
        name: "168 Sierra",
        cells: [(782, 2), (1089, 2), (154, 2), (722, 3), (538, 2)],
    },
];

/// Table 2, "Aerodynamic Characteristics of the M118 Match Bullet", printed p.
/// 52.
///
/// Columns after the round number: Mach number, total angle of attack α_t
/// (degrees), then the cells C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N
/// (calibres from the base).
pub(crate) static TABLE_2: [AeroRow; 11] = [
    AeroRow {
        label: "13903",
        mach: (2191, 3),
        total_yaw: (260, 2),
        cells: [
            P(3290, 4),
            P(254, 2),
            P(261, 2),
            P(10, 2),
            P(-581, 2),
            P(266, 2),
        ],
    },
    AeroRow {
        label: "13901",
        mach: (2184, 3),
        total_yaw: (203, 2),
        cells: [
            P(3263, 4),
            P(257, 2),
            P(260, 2),
            P(23, 2),
            P(-687, 2),
            P(268, 2),
        ],
    },
    AeroRow {
        label: "13902",
        mach: (2181, 3),
        total_yaw: (210, 2),
        cells: [
            P(3219, 4),
            P(255, 2),
            P(259, 2),
            P(13, 2),
            P(-635, 2),
            P(268, 2),
        ],
    },
    AeroRow {
        label: "13906",
        mach: (1848, 3),
        total_yaw: (101, 2),
        cells: [P(3361, 4), P(278, 2), N, P(-17, 2), P(-404, 2), N],
    },
    AeroRow {
        label: "13907",
        mach: (1801, 3),
        total_yaw: (193, 2),
        cells: [P(3436, 4), P(272, 2), N, P(7, 2), P(-599, 2), N],
    },
    AeroRow {
        label: "13912",
        mach: (1407, 3),
        total_yaw: (664, 2),
        cells: [
            P(4629, 4),
            P(289, 2),
            P(212, 2),
            P(32, 2),
            P(-810, 2),
            P(292, 2),
        ],
    },
    AeroRow {
        label: "13911",
        mach: (1395, 3),
        total_yaw: (220, 2),
        cells: [
            P(3907, 4),
            P(298, 2),
            P(237, 2),
            P(-12, 2),
            P(-316, 2),
            P(288, 2),
        ],
    },
    AeroRow {
        label: "13918",
        mach: (1098, 3),
        total_yaw: (322, 2),
        cells: [
            P(4326, 4),
            P(318, 2),
            P(172, 2),
            P(-35, 2),
            P(147, 2),
            P(327, 2),
        ],
    },
    AeroRow {
        label: "13920",
        mach: (1086, 3),
        total_yaw: (760, 2),
        cells: [
            P(4968, 4),
            P(309, 2),
            P(164, 2),
            P(16, 2),
            P(-580, 2),
            P(324, 2),
        ],
    },
    AeroRow {
        label: "13929",
        mach: (803, 3),
        total_yaw: (361, 2),
        cells: [
            P(1459, 4),
            P(335, 2),
            P(141, 2),
            P(-27, 2),
            P(14, 2),
            P(395, 2),
        ],
    },
    AeroRow {
        label: "13930",
        mach: (798, 3),
        total_yaw: (1080, 2),
        cells: [
            P(2425, 4),
            P(316, 2),
            P(147, 2),
            P(-1, 2),
            P(-230, 2),
            P(365, 2),
        ],
    },
];

/// Table 3, "Aerodynamic Characteristics of the 190 Grain Sierra Matchking
/// Bullet", printed p. 53.
///
/// Columns after the round number: Mach number, total angle of attack α_t
/// (degrees), then the cells C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N
/// (calibres from the base).
pub(crate) static TABLE_3: [AeroRow; 12] = [
    AeroRow {
        label: "13904",
        mach: (2208, 3),
        total_yaw: (143, 2),
        cells: [P(3306, 4), P(282, 2), N, P(-2, 2), P(-785, 2), N],
    },
    AeroRow {
        label: "13905",
        mach: (2138, 3),
        total_yaw: (325, 2),
        cells: [
            P(3411, 4),
            P(283, 2),
            P(302, 2),
            P(10, 2),
            P(-695, 2),
            P(265, 2),
        ],
    },
    AeroRow {
        label: "13909",
        mach: (1821, 3),
        total_yaw: (241, 2),
        cells: [P(3615, 4), P(298, 2), N, P(5, 2), P(-518, 2), N],
    },
    AeroRow {
        label: "13908",
        mach: (1800, 3),
        total_yaw: (211, 2),
        cells: [
            P(3560, 4),
            P(296, 2),
            P(241, 2),
            P(1, 2),
            P(-562, 2),
            P(288, 2),
        ],
    },
    AeroRow {
        label: "13914",
        mach: (1440, 3),
        total_yaw: (237, 2),
        cells: [
            P(3971, 4),
            P(318, 2),
            P(223, 2),
            P(-13, 2),
            P(-553, 2),
            P(302, 2),
        ],
    },
    AeroRow {
        label: "13915",
        mach: (1347, 3),
        total_yaw: (452, 2),
        cells: [
            P(4390, 4),
            P(319, 2),
            P(211, 2),
            P(16, 2),
            P(-751, 2),
            P(306, 2),
        ],
    },
    AeroRow {
        label: "13922",
        mach: (1140, 3),
        total_yaw: (423, 2),
        cells: [
            P(4588, 4),
            P(333, 2),
            P(193, 2),
            P(2, 2),
            P(-512, 2),
            P(320, 2),
        ],
    },
    AeroRow {
        label: "13921",
        mach: (1114, 3),
        total_yaw: (293, 2),
        cells: [P(4394, 4), P(335, 2), N, P(-54, 2), P(180, 2), N],
    },
    AeroRow {
        label: "13935",
        mach: (763, 3),
        total_yaw: (373, 2),
        cells: [P(1441, 4), P(358, 2), N, P(5, 2), P(-111, 2), N],
    },
    AeroRow {
        label: "13933",
        mach: (732, 3),
        total_yaw: (316, 2),
        cells: [
            P(1452, 4),
            P(357, 2),
            P(164, 2),
            P(-58, 2),
            P(282, 2),
            P(381, 2),
        ],
    },
    AeroRow {
        label: "13934",
        mach: (673, 3),
        total_yaw: (1406, 2),
        cells: [
            P(2844, 4),
            P(315, 2),
            P(158, 2),
            P(15, 2),
            P(-406, 2),
            P(350, 2),
        ],
    },
    AeroRow {
        label: "13931",
        mach: (639, 3),
        total_yaw: (1829, 2),
        cells: [
            P(3848, 4),
            P(294, 2),
            P(197, 2),
            P(3, 2),
            P(-256, 2),
            P(306, 2),
        ],
    },
];

/// Table 4, "Aerodynamic Characteristics of the 168 Grain Sierra International
/// Bullet", printed p. 54.
///
/// Columns after the round number: Mach number, total angle of attack α_t
/// (degrees), then the cells C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N
/// (calibres from the base).
pub(crate) static TABLE_4: [AeroRow; 16] = [
    AeroRow {
        label: "12135",
        mach: (2219, 3),
        total_yaw: (624, 2),
        cells: [
            P(3995, 4),
            P(261, 2),
            P(269, 2),
            P(10, 2),
            P(-556, 2),
            P(239, 2),
        ],
    },
    AeroRow {
        label: "12130",
        mach: (2217, 3),
        total_yaw: (163, 2),
        cells: [P(3404, 4), P(269, 2), N, P(-17, 2), P(-440, 2), N],
    },
    AeroRow {
        label: "12129",
        mach: (2210, 3),
        total_yaw: (104, 2),
        cells: [P(3371, 4), P(266, 2), N, P(-23, 2), P(-948, 2), N],
    },
    AeroRow {
        label: "12136",
        mach: (2202, 3),
        total_yaw: (695, 2),
        cells: [
            P(4099, 4),
            P(262, 2),
            P(269, 2),
            P(10, 2),
            P(-555, 2),
            P(239, 2),
        ],
    },
    AeroRow {
        label: "12138",
        mach: (1826, 3),
        total_yaw: (129, 2),
        cells: [P(3664, 4), P(289, 2), N, P(-41, 2), P(-609, 2), N],
    },
    AeroRow {
        label: "12137",
        mach: (1817, 3),
        total_yaw: (130, 2),
        cells: [
            P(3678, 4),
            P(288, 2),
            P(230, 2),
            P(-29, 2),
            P(-922, 2),
            P(262, 2),
        ],
    },
    AeroRow {
        label: "12144",
        mach: (1775, 3),
        total_yaw: (660, 2),
        cells: [
            P(4496, 4),
            P(284, 2),
            P(253, 2),
            P(11, 2),
            P(-578, 2),
            P(249, 2),
        ],
    },
    AeroRow {
        label: "12145",
        mach: (1773, 3),
        total_yaw: (681, 2),
        cells: [
            P(4503, 4),
            P(284, 2),
            P(249, 2),
            P(9, 2),
            P(-583, 2),
            P(251, 2),
        ],
    },
    AeroRow {
        label: "12151",
        mach: (1450, 3),
        total_yaw: (175, 2),
        cells: [P(4111, 4), P(306, 2), N, N, N, N],
    },
    AeroRow {
        label: "12152",
        mach: (1412, 3),
        total_yaw: (208, 2),
        cells: [
            P(4182, 4),
            P(306, 2),
            P(202, 2),
            P(-37, 2),
            P(-372, 2),
            P(279, 2),
        ],
    },
    AeroRow {
        label: "13924",
        mach: (1150, 3),
        total_yaw: (779, 2),
        cells: [
            P(5451, 4),
            P(300, 2),
            P(188, 2),
            P(-6, 2),
            P(-465, 2),
            P(278, 2),
        ],
    },
    AeroRow {
        label: "13923",
        mach: (1119, 3),
        total_yaw: (179, 2),
        cells: [P(4433, 4), P(299, 2), N, N, N, N],
    },
    AeroRow {
        label: "13959",
        mach: (866, 3),
        total_yaw: (412, 2),
        cells: [P(2033, 4), P(317, 2), N, P(-179, 2), P(1384, 2), N],
    },
    AeroRow {
        label: "13939",
        mach: (817, 3),
        total_yaw: (418, 2),
        cells: [
            P(1713, 4),
            P(336, 2),
            P(150, 2),
            P(-141, 2),
            P(1360, 2),
            P(355, 2),
        ],
    },
    AeroRow {
        label: "13936",
        mach: (753, 3),
        total_yaw: (373, 2),
        cells: [
            P(1592, 4),
            P(335, 2),
            P(139, 2),
            P(-102, 2),
            P(1074, 2),
            P(371, 2),
        ],
    },
    AeroRow {
        label: "13941",
        mach: (703, 3),
        total_yaw: (465, 2),
        cells: [P(1538, 4), P(329, 2), N, P(66, 2), P(-802, 2), N],
    },
];

/// Table 5, "Flight Motion Parameters of the M118 Match Bullet", printed p.
/// 55.
///
/// Columns after the round number: Mach number, then the cells S_g, S_d, λ_F ×
/// 10³ and λ_S × 10³ (per calibre), K_F, K_S, φ′_F and φ′_S (radians per
/// calibre) and the spin p d/V (radians per calibre).
pub(crate) static TABLE_5: [MotionRow<9>; 11] = [
    MotionRow {
        label: "13903",
        mach: (2191, 3),
        cells: [
            P(181, 2),
            P(84, 2),
            P(-106, 3),
            P(-65, 3),
            P(276, 4),
            P(316, 4),
            P(161, 4),
            P(32, 4),
            P(183, 3),
        ],
    },
    MotionRow {
        label: "13901",
        mach: (2184, 3),
        cells: [
            P(179, 2),
            P(102, 2),
            P(-95, 3),
            P(-98, 3),
            P(229, 4),
            P(232, 4),
            P(161, 4),
            P(32, 4),
            P(184, 3),
        ],
    },
    MotionRow {
        label: "13902",
        mach: (2181, 3),
        cells: [
            P(177, 2),
            P(86, 2),
            P(-110, 3),
            P(-71, 3),
            P(217, 4),
            P(256, 4),
            P(159, 4),
            P(33, 4),
            P(181, 3),
        ],
    },
    MotionRow {
        label: "13906",
        mach: (1848, 3),
        cells: [
            P(166, 2),
            P(-16, 2),
            P(-164, 3),
            P(42, 3),
            P(41, 4),
            P(166, 4),
            P(160, 4),
            P(36, 4),
            P(186, 3),
        ],
    },
    MotionRow {
        label: "13907",
        mach: (1801, 3),
        cells: [
            P(161, 2),
            P(62, 2),
            P(-130, 3),
            P(-32, 3),
            P(176, 4),
            P(262, 4),
            P(154, 4),
            P(37, 4),
            P(181, 3),
        ],
    },
    MotionRow {
        label: "13912",
        mach: (1407, 3),
        cells: [
            P(158, 2),
            P(101, 2),
            P(-101, 3),
            P(-106, 3),
            P(808, 4),
            P(738, 4),
            P(155, 4),
            P(38, 4),
            P(183, 3),
        ],
    },
    MotionRow {
        label: "13911",
        mach: (1395, 3),
        cells: [
            P(152, 2),
            P(46, 2),
            P(-108, 3),
            P(-7, 3),
            P(172, 4),
            P(332, 4),
            P(152, 4),
            P(40, 4),
            P(182, 3),
        ],
    },
    MotionRow {
        label: "13918",
        mach: (1098, 3),
        cells: [
            P(139, 2),
            N,
            P(-60, 3),
            P(46, 3),
            P(353, 4),
            P(435, 4),
            P(145, 4),
            P(45, 4),
            P(180, 3),
        ],
    },
    MotionRow {
        label: "13920",
        mach: (1086, 3),
        cells: [
            P(143, 2),
            P(85, 2),
            P(-92, 3),
            P(-62, 3),
            P(920, 4),
            P(955, 4),
            P(147, 4),
            P(43, 4),
            P(180, 3),
        ],
    },
    MotionRow {
        label: "13929",
        mach: (803, 3),
        cells: [
            P(130, 2),
            P(-201, 2),
            P(-78, 3),
            P(62, 3),
            P(393, 4),
            P(490, 4),
            P(140, 4),
            P(49, 4),
            P(179, 3),
        ],
    },
    MotionRow {
        label: "13930",
        mach: (798, 3),
        cells: [
            P(138, 2),
            P(73, 2),
            P(-55, 3),
            P(-17, 3),
            P(1287, 4),
            P(1358, 4),
            P(144, 4),
            P(45, 4),
            P(179, 3),
        ],
    },
];

/// Table 6, "Flight Motion Parameters of the 190 Grain Sierra Matchking
/// Bullet", printed p. 56.
///
/// Columns after the round number: Mach number, then the cells S_g, S_d, λ_F ×
/// 10³ and λ_S × 10³ (per calibre), K_F, K_S, φ′_F and φ′_S (radians per
/// calibre) and the spin p d/V (radians per calibre).
pub(crate) static TABLE_6: [MotionRow<9>; 12] = [
    MotionRow {
        label: "13904",
        mach: (2208, 3),
        cells: [
            P(169, 2),
            P(30, 2),
            P(-171, 3),
            P(17, 3),
            P(157, 4),
            P(192, 4),
            P(152, 4),
            P(33, 4),
            P(181, 3),
        ],
    },
    MotionRow {
        label: "13905",
        mach: (2138, 3),
        cells: [
            P(172, 2),
            P(82, 2),
            P(-118, 3),
            P(-67, 3),
            P(313, 4),
            P(412, 4),
            P(156, 4),
            P(33, 4),
            P(185, 3),
        ],
    },
    MotionRow {
        label: "13909",
        mach: (1821, 3),
        cells: [
            P(161, 2),
            P(70, 2),
            P(-101, 3),
            P(-36, 3),
            P(240, 4),
            P(320, 4),
            P(152, 4),
            P(36, 4),
            P(184, 3),
        ],
    },
    MotionRow {
        label: "13908",
        mach: (1800, 3),
        cells: [
            P(161, 2),
            P(65, 2),
            P(-119, 3),
            P(-34, 3),
            P(180, 4),
            P(300, 4),
            P(152, 4),
            P(36, 4),
            P(183, 3),
        ],
    },
    MotionRow {
        label: "13914",
        mach: (1440, 3),
        cells: [
            P(154, 2),
            P(26, 2),
            P(-157, 3),
            P(14, 3),
            P(143, 4),
            P(372, 4),
            P(150, 4),
            P(38, 4),
            P(184, 3),
        ],
    },
    MotionRow {
        label: "13915",
        mach: (1347, 3),
        cells: [
            P(154, 2),
            P(78, 2),
            P(-121, 3),
            P(-58, 3),
            P(440, 4),
            P(580, 4),
            P(150, 4),
            P(38, 4),
            P(184, 3),
        ],
    },
    MotionRow {
        label: "13922",
        mach: (1140, 3),
        cells: [
            P(143, 2),
            P(61, 2),
            P(-113, 3),
            P(-22, 3),
            P(475, 4),
            P(560, 4),
            P(143, 4),
            P(42, 4),
            P(180, 3),
        ],
    },
    MotionRow {
        label: "13921",
        mach: (1114, 3),
        cells: [
            P(142, 2),
            P(-102, 1),
            P(-108, 3),
            P(92, 3),
            P(294, 4),
            P(414, 4),
            P(143, 4),
            P(42, 4),
            P(181, 3),
        ],
    },
    MotionRow {
        label: "13935",
        mach: (763, 3),
        cells: [
            P(129, 2),
            N,
            P(-43, 3),
            P(29, 3),
            P(440, 4),
            P(478, 4),
            P(134, 4),
            P(48, 4),
            P(178, 3),
        ],
    },
    MotionRow {
        label: "13933",
        mach: (732, 3),
        cells: [
            P(130, 2),
            N,
            P(-98, 3),
            P(134, 3),
            P(316, 4),
            P(444, 4),
            P(136, 4),
            P(47, 4),
            P(179, 3),
        ],
    },
    MotionRow {
        label: "13934",
        mach: (673, 3),
        cells: [
            P(152, 2),
            P(112, 2),
            P(-31, 3),
            P(-54, 3),
            P(1753, 4),
            P(1676, 4),
            P(147, 4),
            P(39, 4),
            P(181, 3),
        ],
    },
    MotionRow {
        label: "13931",
        mach: (639, 3),
        cells: [
            P(168, 2),
            P(105, 2),
            P(-40, 3),
            P(-33, 3),
            P(2179, 4),
            P(2253, 4),
            P(154, 4),
            P(34, 4),
            P(184, 3),
        ],
    },
];

/// Table 7, "Flight Motion Parameters of the 168 Grain Sierra International
/// Bullet", printed p. 57.
///
/// Columns after the round number: Mach number, then the cells S_g, S_d, λ_F ×
/// 10³ and λ_S × 10³ (per calibre), K_F, K_S, φ′_F and φ′_S (radians per
/// calibre) and the spin p d/V (radians per calibre).
pub(crate) static TABLE_7: [MotionRow<9>; 16] = [
    MotionRow {
        label: "12135",
        mach: (2219, 3),
        cells: [
            P(195, 2),
            P(76, 2),
            P(-134, 3),
            P(-66, 3),
            P(622, 4),
            P(836, 4),
            P(194, 4),
            P(35, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "12130",
        mach: (2217, 3),
        cells: [
            P(192, 2),
            P(15, 2),
            P(-176, 3),
            P(16, 3),
            P(91, 4),
            P(258, 4),
            P(195, 4),
            P(36, 4),
            P(172, 3),
        ],
    },
    MotionRow {
        label: "12129",
        mach: (2210, 3),
        cells: [
            P(188, 2),
            P(0, 2),
            P(-355, 3),
            P(64, 3),
            P(17, 4),
            P(172, 4),
            P(191, 4),
            P(36, 4),
            P(169, 3),
        ],
    },
    MotionRow {
        label: "12136",
        mach: (2202, 3),
        cells: [
            P(194, 2),
            P(77, 2),
            P(-132, 3),
            P(-66, 3),
            P(719, 4),
            P(908, 4),
            P(194, 4),
            P(35, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "12138",
        mach: (1826, 3),
        cells: [
            P(178, 2),
            P(-38, 2),
            P(-305, 3),
            P(102, 3),
            P(14, 4),
            P(206, 4),
            P(191, 4),
            P(39, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "12137",
        mach: (1817, 3),
        cells: [
            P(178, 2),
            P(-5, 2),
            P(-365, 3),
            P(79, 3),
            P(16, 4),
            P(213, 4),
            P(190, 4),
            P(39, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "12144",
        mach: (1775, 3),
        cells: [
            P(184, 2),
            P(75, 2),
            P(-138, 3),
            P(-65, 3),
            P(571, 4),
            P(882, 4),
            P(194, 4),
            P(38, 4),
            P(173, 3),
        ],
    },
    MotionRow {
        label: "12145",
        mach: (1773, 3),
        cells: [
            P(184, 2),
            P(70, 2),
            P(-145, 3),
            P(-58, 3),
            P(561, 4),
            P(934, 4),
            P(194, 4),
            P(38, 4),
            P(173, 3),
        ],
    },
    MotionRow {
        label: "12151",
        mach: (1450, 3),
        cells: [
            P(168, 2),
            P(-7, 2),
            N,
            N,
            P(3, 4),
            P(273, 4),
            P(188, 4),
            P(42, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "12152",
        mach: (1412, 3),
        cells: [
            P(168, 2),
            P(-43, 2),
            P(-220, 3),
            P(79, 3),
            P(44, 4),
            P(339, 4),
            P(187, 4),
            P(42, 4),
            P(171, 3),
        ],
    },
    MotionRow {
        label: "13924",
        mach: (1150, 3),
        cells: [
            P(189, 2),
            P(34, 2),
            P(-152, 3),
            P(-10, 3),
            P(848, 4),
            P(1045, 4),
            P(203, 4),
            P(38, 4),
            P(180, 3),
        ],
    },
    MotionRow {
        label: "13923",
        mach: (1119, 3),
        cells: [
            P(188, 2),
            N,
            N,
            N,
            P(111, 4),
            P(263, 4),
            P(202, 4),
            P(38, 4),
            P(179, 3),
        ],
    },
    MotionRow {
        label: "13959",
        mach: (866, 3),
        cells: [
            P(168, 2),
            N,
            P(-21, 3),
            P(387, 3),
            P(199, 4),
            P(621, 4),
            P(192, 4),
            P(43, 4),
            P(175, 3),
        ],
    },
    MotionRow {
        label: "13939",
        mach: (817, 3),
        cells: [
            P(161, 2),
            N,
            P(64, 3),
            P(271, 3),
            P(260, 4),
            P(644, 4),
            P(189, 4),
            P(45, 4),
            P(175, 3),
        ],
    },
    MotionRow {
        label: "13936",
        mach: (753, 3),
        cells: [
            P(163, 2),
            N,
            P(66, 3),
            P(181, 3),
            P(316, 4),
            P(555, 4),
            P(192, 4),
            P(45, 4),
            P(176, 3),
        ],
    },
    MotionRow {
        label: "13941",
        mach: (703, 3),
        cells: [
            P(164, 2),
            P(133, 2),
            P(-47, 3),
            P(-187, 3),
            P(648, 4),
            P(473, 4),
            P(191, 4),
            P(44, 4),
            P(175, 3),
        ],
    },
];

/// Remarks on the tables above: cells that are damaged in the scanned report
/// and how they were read, cells given as illegible, and oddities of the
/// printed tables that are kept as printed.
pub(crate) static NOTES: [RawNote; 3] = [
    RawNote {
        projectile: "190 Sierra",
        table: 3,
        round: "13915",
        text: "Drag coefficient: the second digit is damaged in the scanned report. .4390 reproduces the printed centre of pressure of this round (3.06); .4590 gives 3.05.",
    },
    RawNote {
        projectile: "190 Sierra",
        table: 3,
        round: "13934",
        text: "Total yaw: the first two digits are damaged in the scanned report. 14.06 is the reading consistent with the yaw amplitudes of Table 6 for this round (K_F .1753 and K_S .1676, together 13.9 degrees; the printed total yaw of the other rounds is 0 to 10 percent above that figure).",
    },
    RawNote {
        projectile: "168 Sierra",
        table: 7,
        round: "12135",
        text: "K_F: the third digit is damaged in the scanned report. .0622 gives the same ratio of the printed total yaw to the yaw amplitude as the companion round 12136 (1.05); .0322 gives 1.22.",
    },
];

/// The dimensions of the report's dimensioned sketches, in calibres, each with
/// the number of its figure and its printed page: total length, nose length,
/// ogive radius, meplat diameter, boattail length and boattail angle (degrees
/// and minutes of arc). `None` is a dimension the sketch does not give. An
/// empty name is a sketch that the report gives for all of its projectiles.
pub(crate) static SKETCHES: [SketchRow; 3] = [
    SketchRow {
        name: "M118",
        figure: 3,
        page: 11,
        total_length: (419, 2),
        nose_length: (216, 2),
        ogive_radius: (700, 2),
        meplat_diameter: Some((18, 2)),
        boattail_length: (74, 2),
        boattail_angle: Some((9, 30)),
    },
    SketchRow {
        name: "190 Sierra",
        figure: 4,
        page: 12,
        total_length: (431, 2),
        nose_length: (209, 2),
        ogive_radius: (880, 2),
        meplat_diameter: Some((21, 2)),
        boattail_length: (69, 2),
        boattail_angle: Some((11, 0)),
    },
    SketchRow {
        name: "168 Sierra",
        figure: 5,
        page: 13,
        total_length: (398, 2),
        nose_length: (226, 2),
        ogive_radius: (700, 2),
        meplat_diameter: Some((25, 2)),
        boattail_length: (51, 2),
        boattail_angle: Some((13, 0)),
    },
];
