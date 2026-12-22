// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Tables 1, 3, 4, 5, 6 of R. L. McCoy, *Aerodynamic and Flight Dynamic
//! Characteristics of the New Family of 5.56mm NATO Ammunition*, Memorandum
//! Report BRL-MR-3476, US Army Ballistic Research Laboratory, Aberdeen Proving
//! Ground, Maryland, October 1985 (DTIC ADA162133), printed pp. 48–53. The
//! report is approved for public release and is a work of the US Government.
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

/// Table 1, "Average Physical Characteristics of 5.56mm NATO Projectiles",
/// printed p. 48.
///
/// Columns: reference diameter (mm), weight (g), centre of gravity (calibres
/// from the base), axial moment of inertia (g·cm²), transverse moment of
/// inertia (g·cm²).
pub(crate) static TABLE_1: [PhysicalRow; 4] = [
    PhysicalRow {
        name: "Ball, SS-109",
        cells: [(569, 2), (403, 2), (152, 2), (1425, 4), (1112, 3)],
    },
    PhysicalRow {
        name: "Ball, M855",
        cells: [(569, 2), (405, 2), (154, 2), (1426, 4), (1150, 3)],
    },
    PhysicalRow {
        name: "Tracer, L110",
        cells: [(569, 2), (409, 2), (252, 2), (1573, 4), (1874, 3)],
    },
    PhysicalRow {
        name: "Tracer, M856",
        cells: [(569, 2), (419, 2), (257, 2), (1634, 4), (1987, 3)],
    },
];

/// Table 3, "Aerodynamic Coefficients of 5.56mm NATO Ball Projectiles",
/// printed p. 50.
///
/// Columns after the round number: Mach number, total angle of attack α_t
/// (degrees), then the cells C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N
/// (calibres from the base).
pub(crate) static TABLE_3: [AeroRow; 19] = [
    AeroRow {
        label: "16221",
        mach: (2638, 3),
        total_yaw: (130, 2),
        cells: [P(2898, 4), P(252, 2), N, P(-4, 2), P(-377, 2), N],
    },
    AeroRow {
        label: "16220",
        mach: (2622, 3),
        total_yaw: (128, 2),
        cells: [
            P(2857, 4),
            P(255, 2),
            P(282, 2),
            P(-3, 2),
            P(-642, 2),
            P(234, 2),
        ],
    },
    AeroRow {
        label: "16231",
        mach: (1964, 3),
        total_yaw: (88, 2),
        cells: [P(3346, 4), P(276, 2), N, N, N, N],
    },
    AeroRow {
        label: "16230",
        mach: (1860, 3),
        total_yaw: (378, 2),
        cells: [
            P(3730, 4),
            P(277, 2),
            P(267, 2),
            P(4, 2),
            P(-502, 2),
            P(243, 2),
        ],
    },
    AeroRow {
        label: "16238",
        mach: (1179, 3),
        total_yaw: (290, 2),
        cells: [
            P(4614, 4),
            P(297, 2),
            P(215, 2),
            P(-31, 2),
            P(-315, 2),
            P(265, 2),
        ],
    },
    AeroRow {
        label: "16239",
        mach: (1138, 3),
        total_yaw: (147, 2),
        cells: [P(4488, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16245(a)",
        mach: (757, 3),
        total_yaw: (257, 2),
        cells: [P(1753, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16245(b)",
        mach: (746, 3),
        total_yaw: (406, 2),
        cells: [P(1832, 4), N, P(181, 2), N, N, N],
    },
    AeroRow {
        label: "16246",
        mach: (736, 3),
        total_yaw: (482, 2),
        cells: [
            P(2204, 4),
            P(305, 2),
            P(161, 2),
            P(-16, 2),
            P(-22, 2),
            P(319, 2),
        ],
    },
    AeroRow {
        label: "*14414",
        mach: (2645, 3),
        total_yaw: (40, 2),
        cells: [P(2834, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "*14416",
        mach: (2629, 3),
        total_yaw: (170, 2),
        cells: [P(2919, 4), P(254, 2), N, P(16, 2), P(-705, 2), N],
    },
    AeroRow {
        label: "*14415",
        mach: (2625, 3),
        total_yaw: (184, 2),
        cells: [P(2956, 4), I, N, P(13, 2), P(-738, 2), N],
    },
    AeroRow {
        label: "16222",
        mach: (2730, 3),
        total_yaw: (190, 2),
        cells: [
            P(3039, 4),
            P(240, 2),
            P(261, 2),
            P(10, 2),
            P(-552, 2),
            P(236, 2),
        ],
    },
    AeroRow {
        label: "16223",
        mach: (2714, 3),
        total_yaw: (122, 2),
        cells: [P(3007, 4), P(235, 2), N, P(-3, 2), P(-651, 2), N],
    },
    AeroRow {
        label: "16228",
        mach: (1875, 3),
        total_yaw: (162, 2),
        cells: [P(3741, 4), P(266, 2), N, N, N, N],
    },
    AeroRow {
        label: "16229",
        mach: (1869, 3),
        total_yaw: (365, 2),
        cells: [
            P(3851, 4),
            P(264, 2),
            P(259, 2),
            P(6, 2),
            P(-499, 2),
            P(242, 2),
        ],
    },
    AeroRow {
        label: "16237",
        mach: (1137, 3),
        total_yaw: (227, 2),
        cells: [P(4874, 4), P(282, 2), P(216, 2), N, N, P(260, 2)],
    },
    AeroRow {
        label: "16238",
        mach: (1072, 3),
        total_yaw: (287, 2),
        cells: [
            P(4826, 4),
            P(285, 2),
            P(214, 2),
            P(-59, 2),
            P(127, 2),
            P(262, 2),
        ],
    },
    AeroRow {
        label: "16243",
        mach: (674, 3),
        total_yaw: (604, 2),
        cells: [
            P(2918, 4),
            P(267, 2),
            P(185, 2),
            P(-47, 2),
            P(0, 1),
            P(279, 2),
        ],
    },
];

/// The projectile type printed in Table 3, on the first row of each group,
/// with the index of that row and the index after the last row of the group.
pub(crate) const TABLE_3_GROUPS: [(&str, usize, usize); 2] = [("SS-109", 0, 12), ("M855", 12, 19)];

/// Table 4, "Aerodynamic Coefficients of 5.56mm NATO Tracer Projectiles",
/// printed p. 51.
///
/// Columns after the round number: Mach number, total angle of attack α_t
/// (degrees), then the cells C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N
/// (calibres from the base).
pub(crate) static TABLE_4: [AeroRow; 16] = [
    AeroRow {
        label: "16224",
        mach: (2543, 3),
        total_yaw: (78, 2),
        cells: [P(2983, 4), P(244, 2), N, P(39, 2), P(-104, 1), N],
    },
    AeroRow {
        label: "16225",
        mach: (2533, 3),
        total_yaw: (276, 2),
        cells: [
            P(3083, 4),
            P(226, 2),
            P(296, 2),
            P(44, 2),
            P(-101, 1),
            P(321, 2),
        ],
    },
    AeroRow {
        label: "16234",
        mach: (1890, 3),
        total_yaw: (614, 2),
        cells: [
            P(4267, 4),
            P(250, 2),
            P(289, 2),
            P(89, 2),
            P(-186, 1),
            P(327, 2),
        ],
    },
    AeroRow {
        label: "16235",
        mach: (1822, 3),
        total_yaw: (52, 2),
        cells: [P(3737, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16242",
        mach: (1121, 3),
        total_yaw: (521, 2),
        cells: [P(5398, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16249(a)",
        mach: (854, 3),
        total_yaw: (431, 2),
        cells: [P(2470, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16249(b)",
        mach: (841, 3),
        total_yaw: (529, 2),
        cells: [P(2074, 4), N, N, N, N, N],
    },
    AeroRow {
        label: "16226",
        mach: (2575, 3),
        total_yaw: (164, 2),
        cells: [
            P(3044, 4),
            P(228, 2),
            P(273, 2),
            P(45, 2),
            P(-146, 1),
            P(332, 2),
        ],
    },
    AeroRow {
        label: "16227",
        mach: (2566, 3),
        total_yaw: (170, 2),
        cells: [
            P(3140, 4),
            P(229, 2),
            P(281, 2),
            P(56, 2),
            P(-125, 1),
            P(330, 2),
        ],
    },
    AeroRow {
        label: "16232",
        mach: (1995, 3),
        total_yaw: (277, 2),
        cells: [
            P(3308, 4),
            P(276, 2),
            P(287, 2),
            P(59, 2),
            P(-149, 1),
            P(343, 2),
        ],
    },
    AeroRow {
        label: "16233",
        mach: (1870, 3),
        total_yaw: (401, 2),
        cells: [P(4025, 4), P(270, 2), N, P(95, 2), P(-198, 1), N],
    },
    AeroRow {
        label: "16240(a)",
        mach: (1184, 3),
        total_yaw: (403, 2),
        cells: [P(5031, 4), P(288, 2), P(210, 2), N, N, P(367, 2)],
    },
    AeroRow {
        label: "16240(b)",
        mach: (1140, 3),
        total_yaw: (595, 2),
        cells: [P(5334, 4), P(286, 2), P(211, 2), N, N, P(365, 2)],
    },
    AeroRow {
        label: "16241",
        mach: (1117, 3),
        total_yaw: (467, 2),
        cells: [P(4850, 4), P(287, 2), P(205, 2), I, P(-515, 2), P(370, 2)],
    },
    AeroRow {
        label: "16247",
        mach: (758, 3),
        total_yaw: (759, 2),
        cells: [P(3174, 4), P(293, 2), P(192, 2), N, N, P(387, 2)],
    },
    AeroRow {
        label: "16248",
        mach: (738, 3),
        total_yaw: (1004, 2),
        cells: [P(2847, 4), N, N, N, N, N],
    },
];

/// The projectile type printed in Table 4, on the first row of each group,
/// with the index of that row and the index after the last row of the group.
pub(crate) const TABLE_4_GROUPS: [(&str, usize, usize); 2] = [("L110", 0, 7), ("M856", 7, 16)];

/// Table 5, "Flight Motion Parameters of 5.56mm NATO Ball Projectiles",
/// printed p. 52.
///
/// Columns after the round number: Mach number, then the cells S_g, S_d, λ_F ×
/// 10³ and λ_S × 10³ (per calibre), K_F, K_S, φ′_F and φ′_S (radians per
/// calibre). The table has no spin column.
pub(crate) static TABLE_5: [MotionRow<8>; 19] = [
    MotionRow {
        label: "16221",
        mach: (2638, 3),
        cells: [
            P(253, 2),
            P(79, 2),
            P(-106, 3),
            P(-63, 3),
            P(147, 4),
            P(163, 4),
            P(224, 4),
            P(28, 4),
        ],
    },
    MotionRow {
        label: "16220",
        mach: (2622, 3),
        cells: [
            P(256, 2),
            P(51, 2),
            P(-179, 3),
            P(-44, 3),
            P(115, 4),
            P(174, 4),
            P(227, 4),
            P(28, 4),
        ],
    },
    MotionRow {
        label: "16231",
        mach: (1964, 3),
        cells: [P(239, 2), N, N, N, P(48, 4), P(142, 4), P(227, 4), P(31, 4)],
    },
    MotionRow {
        label: "16230",
        mach: (1860, 3),
        cells: [
            P(236, 2),
            P(73, 2),
            P(-125, 3),
            P(-60, 3),
            P(376, 4),
            P(497, 4),
            P(225, 4),
            P(31, 4),
        ],
    },
    MotionRow {
        label: "16238",
        mach: (1179, 3),
        cells: [
            P(224, 2),
            P(-26, 2),
            P(-167, 3),
            P(40, 3),
            P(160, 4),
            P(468, 4),
            P(225, 4),
            P(33, 4),
        ],
    },
    MotionRow {
        label: "16239",
        mach: (1138, 3),
        cells: [N, N, N, N, P(17, 4), P(203, 4), N, N],
    },
    MotionRow {
        label: "16245(a)",
        mach: (757, 3),
        cells: [N, N, N, N, P(71, 4), P(403, 4), N, N],
    },
    MotionRow {
        label: "16245(b)",
        mach: (746, 3),
        cells: [N, N, N, N, P(80, 4), P(695, 4), N, N],
    },
    MotionRow {
        label: "16246",
        mach: (736, 3),
        cells: [
            P(206, 2),
            P(19, 2),
            P(-36, 3),
            P(1, 3),
            P(556, 4),
            P(625, 4),
            P(215, 4),
            P(35, 4),
        ],
    },
    MotionRow {
        label: "*14414",
        mach: (2645, 3),
        cells: [N, N, N, N, P(34, 4), P(49, 4), N, N],
    },
    MotionRow {
        label: "*14416",
        mach: (2629, 3),
        cells: [
            P(259, 2),
            P(74, 2),
            P(-154, 3),
            P(-77, 3),
            P(134, 4),
            P(204, 4),
            P(229, 4),
            P(28, 4),
        ],
    },
    MotionRow {
        label: "*14415",
        mach: (2625, 3),
        cells: [
            P(254, 2),
            P(68, 2),
            P(-172, 3),
            P(-73, 3),
            P(126, 4),
            P(240, 4),
            P(229, 4),
            P(28, 4),
        ],
    },
    MotionRow {
        label: "16222",
        mach: (2730, 3),
        cells: [
            P(249, 2),
            P(81, 2),
            P(-118, 3),
            P(-72, 3),
            P(207, 4),
            P(232, 4),
            P(213, 4),
            P(27, 4),
        ],
    },
    MotionRow {
        label: "16223",
        mach: (2714, 3),
        cells: [
            P(250, 2),
            P(44, 2),
            P(-155, 3),
            P(-27, 3),
            P(107, 4),
            P(173, 4),
            P(211, 4),
            P(27, 4),
        ],
    },
    MotionRow {
        label: "16228",
        mach: (1875, 3),
        cells: [
            P(227, 2),
            N,
            N,
            N,
            P(115, 4),
            P(252, 4),
            P(213, 4),
            P(31, 4),
        ],
    },
    MotionRow {
        label: "16229",
        mach: (1869, 3),
        cells: [
            P(229, 2),
            P(77, 2),
            P(-115, 3),
            P(-62, 3),
            P(353, 4),
            P(492, 4),
            P(213, 4),
            P(30, 4),
        ],
    },
    MotionRow {
        label: "16237",
        mach: (1137, 3),
        cells: [P(227, 2), N, N, N, P(63, 4), P(366, 4), P(218, 4), P(32, 4)],
    },
    MotionRow {
        label: "16236",
        mach: (1072, 3),
        cells: [
            P(219, 2),
            P(-116, 1),
            P(-109, 3),
            P(96, 3),
            P(118, 4),
            P(467, 4),
            P(215, 4),
            P(32, 4),
        ],
    },
    MotionRow {
        label: "16243",
        mach: (674, 3),
        cells: [
            P(218, 2),
            P(-287, 2),
            P(-113, 3),
            P(76, 3),
            P(372, 4),
            P(951, 4),
            P(206, 4),
            P(31, 4),
        ],
    },
];

/// The projectile type printed in Table 5, on the first row of each group,
/// with the index of that row and the index after the last row of the group.
pub(crate) const TABLE_5_GROUPS: [(&str, usize, usize); 2] = [("SS-109", 0, 12), ("M855", 12, 19)];

/// Table 6, "Flight Motion Parameters of 5.56mm NATO Tracer Projectiles",
/// printed p. 53.
///
/// Columns after the round number: Mach number, then the cells S_g, S_d, λ_F ×
/// 10³ and λ_S × 10³ (per calibre), K_F, K_S, φ′_F and φ′_S (radians per
/// calibre). The table has no spin column.
pub(crate) static TABLE_6: [MotionRow<8>; 16] = [
    MotionRow {
        label: "16224",
        mach: (2543, 3),
        cells: [
            P(188, 2),
            P(119, 2),
            P(-74, 3),
            P(-127, 3),
            P(108, 4),
            P(68, 4),
            P(140, 4),
            P(26, 4),
        ],
    },
    MotionRow {
        label: "16225",
        mach: (2533, 3),
        cells: [
            P(206, 2),
            P(134, 2),
            P(-55, 3),
            P(-158, 3),
            P(399, 4),
            P(219, 4),
            P(143, 4),
            P(24, 4),
        ],
    },
    MotionRow {
        label: "16234",
        mach: (1890, 3),
        cells: [
            P(183, 2),
            P(131, 2),
            P(-82, 3),
            P(-240, 3),
            P(881, 4),
            P(506, 4),
            P(139, 4),
            P(27, 4),
        ],
    },
    MotionRow {
        label: "16235",
        mach: (1822, 3),
        cells: [N, N, N, N, P(49, 4), P(61, 4), N, N],
    },
    MotionRow {
        label: "16242",
        mach: (1121, 3),
        cells: [N, N, N, N, P(1, 4), P(849, 4), N, N],
    },
    MotionRow {
        label: "16249(a)",
        mach: (854, 3),
        cells: [N, N, N, N, P(104, 4), P(722, 4), N, N],
    },
    MotionRow {
        label: "16249(b)",
        mach: (841, 3),
        cells: [N, N, N, N, P(41, 4), P(920, 4), N, N],
    },
    MotionRow {
        label: "16226",
        mach: (2575, 3),
        cells: [
            P(195, 2),
            P(102, 2),
            P(-128, 3),
            P(-136, 3),
            P(191, 4),
            P(170, 4),
            P(135, 4),
            P(24, 4),
        ],
    },
    MotionRow {
        label: "16227",
        mach: (2566, 3),
        cells: [
            P(191, 2),
            P(132, 2),
            P(-64, 3),
            P(-173, 3),
            P(239, 4),
            P(137, 4),
            P(133, 4),
            P(24, 4),
        ],
    },
    MotionRow {
        label: "16232",
        mach: (1995, 3),
        cells: [
            P(169, 2),
            P(120, 2),
            P(-91, 3),
            P(-177, 3),
            P(395, 4),
            P(205, 4),
            P(133, 4),
            P(29, 4),
        ],
    },
    MotionRow {
        label: "16233",
        mach: (1870, 3),
        cells: [
            P(166, 2),
            P(133, 2),
            P(-81, 3),
            P(-257, 3),
            P(597, 4),
            P(225, 4),
            P(130, 4),
            P(29, 4),
        ],
    },
    MotionRow {
        label: "16240(a)",
        mach: (1184, 3),
        cells: [
            P(157, 2),
            N,
            N,
            N,
            P(107, 4),
            P(654, 4),
            P(128, 4),
            P(32, 4),
        ],
    },
    MotionRow {
        label: "16240(b)",
        mach: (1140, 3),
        cells: [
            P(164, 2),
            N,
            N,
            N,
            P(89, 4),
            P(1018, 4),
            P(132, 4),
            P(30, 4),
        ],
    },
    MotionRow {
        label: "16241",
        mach: (1117, 3),
        cells: [
            P(162, 2),
            P(-15, 2),
            P(-164, 3),
            P(41, 3),
            P(347, 4),
            P(704, 4),
            P(131, 4),
            P(31, 4),
        ],
    },
    MotionRow {
        label: "16247",
        mach: (758, 3),
        cells: [P(149, 2), N, N, N, P(847, 4), P(1008, 4), I, P(33, 4)],
    },
    MotionRow {
        label: "16248",
        mach: (738, 3),
        cells: [N, N, N, N, P(29, 4), P(1622, 4), N, N],
    },
];

/// The projectile type printed in Table 6, on the first row of each group,
/// with the index of that row and the index after the last row of the group.
pub(crate) const TABLE_6_GROUPS: [(&str, usize, usize); 2] = [("L110", 0, 7), ("M856", 7, 16)];

/// Remarks on the tables above: cells that are damaged in the scanned report
/// and how they were read, cells given as illegible, and oddities of the
/// printed tables that are kept as printed.
pub(crate) static NOTES: [RawNote; 14] = [
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "16220",
        text: "The last digit of the round number is damaged in Table 3 of the scanned report; Table 5 prints 16220.",
    },
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "16245(a)",
        text: "Drag coefficient: a digit of .1753 is damaged in the scanned report.",
    },
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "16246",
        text: "The pitch damping sum is printed as a minus sign, a space and .22; it is taken as -.22.",
    },
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "*14414",
        text: "Drag coefficient: a digit of .2834 is damaged in the scanned report.",
    },
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "*14415",
        text: "C_Mα: printed 2.?5; the middle digit is not legible in the scanned report (5, 6 or 3). The cell is given as illegible and is not used in any derived quantity.",
    },
    RawNote {
        projectile: "Ball, M855",
        table: 3,
        round: "16238",
        text: "Table 3 prints this round, the M855 round at Mach 1.072, as 16238, a number it also gives to the SS-109 round at Mach 1.179; Table 5 prints it as 16236. The label of Table 3 is kept.",
    },
    RawNote {
        projectile: "Ball, M855",
        table: 3,
        round: "16243",
        text: "Mach number: the first digit is damaged in Table 3 of the scanned report; Table 5 prints .674 for this round.",
    },
    RawNote {
        projectile: "Tracer, M856",
        table: 4,
        round: "16241",
        text: "C_Mpα: printed -.?0; the first decimal is not legible in the scanned report (3 or 2). The cell is given as illegible.",
    },
    RawNote {
        projectile: "Ball, M855",
        table: 5,
        round: "16243",
        text: "λ_S is printed positive (.076, after a stray dot), which the printed S_d of -2.87 requires.",
    },
    RawNote {
        projectile: "Ball, M855",
        table: 5,
        round: "16243",
        text: "K_S: a digit of .0951 is damaged in the scanned report.",
    },
    RawNote {
        projectile: "Tracer, M856",
        table: 6,
        round: "16227",
        text: "φ′_F: a digit of .0133 is damaged in the scanned report.",
    },
    RawNote {
        projectile: "Tracer, M856",
        table: 6,
        round: "16247",
        text: "φ′_F: printed .012 followed by a digit that is not legible in the scanned report (3 or 2). The cell is given as illegible and is not used in any derived quantity.",
    },
    RawNote {
        projectile: "",
        table: 3,
        round: "",
        text: "The text of the report says that thirty-six of the forty rounds fired gave useful data; Tables 3 and 4 together hold 35 rows.",
    },
    RawNote {
        projectile: "Ball, SS-109",
        table: 3,
        round: "",
        text: "The three rounds marked with a star (14414, 14416 and 14415) were fired earlier, from another barrel of the same 7 inch twist, as the footnote of Tables 3 and 5 states.",
    },
];

/// The dimensions of the report's dimensioned sketches, in calibres, each with
/// the number of its figure and its printed page: total length, nose length,
/// ogive radius, meplat diameter, boattail length and boattail angle (degrees
/// and minutes of arc). `None` is a dimension the sketch does not give. An
/// empty name is a sketch that the report gives for all of its projectiles.
pub(crate) static SKETCHES: [SketchRow; 4] = [
    SketchRow {
        name: "Ball, SS-109",
        figure: 2,
        page: 20,
        total_length: (407, 2),
        nose_length: (276, 2),
        ogive_radius: (84, 1),
        meplat_diameter: None,
        boattail_length: (45, 2),
        boattail_angle: Some((9, 45)),
    },
    SketchRow {
        name: "Ball, M855",
        figure: 2,
        page: 20,
        total_length: (405, 2),
        nose_length: (271, 2),
        ogive_radius: (79, 1),
        meplat_diameter: None,
        boattail_length: (40, 2),
        boattail_angle: Some((8, 30)),
    },
    SketchRow {
        name: "Tracer, L110",
        figure: 3,
        page: 21,
        total_length: (513, 2),
        nose_length: (274, 2),
        ogive_radius: (84, 1),
        meplat_diameter: None,
        boattail_length: (26, 2),
        boattail_angle: None,
    },
    SketchRow {
        name: "Tracer, M856",
        figure: 3,
        page: 21,
        total_length: (518, 2),
        nose_length: (302, 2),
        ogive_radius: (97, 1),
        meplat_diameter: None,
        boattail_length: (37, 2),
        boattail_angle: None,
    },
];
