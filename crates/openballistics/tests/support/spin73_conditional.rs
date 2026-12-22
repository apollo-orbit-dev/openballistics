// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(dead_code)]

//! Cells of the sample outputs printed in R. H. Whyte, *SPIN-73, An Updated
//! Version of the SPINNER Computer Program*, Picatinny Arsenal Technical
//! Report 4588, November 1973, Tables 4, 8, 9, 10 and 14, used as expected
//! values, and the cells of one deciding column (Table 8, CMQ), which are
//! not expected values.
//!
//! Class CONDITIONAL: at least one input that the column depends on has a
//! digit that is doubtful in the input echo of the printout in the
//! available copy of the report. That input is decided by one other printed
//! column of the same table (the deciding column), and the deciding column
//! is never used as an expected value for that table. The tests that use
//! these cells name the doubtful input and the deciding column.
//!
//! Each entry is (node, printed value): node 1 to 17 is the row of the
//! printout, in the order of the report's 17 Mach numbers. Only cells that
//! are clearly legible are listed, so some rows are absent. The values are
//! in the report's normalisation (coefficients per pd/2V and qd/2V).

/// Table 4 (printed p. 35), column CLP (spin deceleration coefficient).
pub const TABLE_4_CLP: [(usize, f64); 13] = [
    (1, -0.046),
    (2, -0.046),
    (3, -0.044),
    (4, -0.037),
    (5, -0.032),
    (6, -0.030),
    (7, -0.030),
    (8, -0.030),
    (9, -0.030),
    (11, -0.029),
    (12, -0.029),
    (14, -0.027),
    (17, -0.024),
];

/// Table 9 (printed p. 50), column CLP (spin deceleration coefficient).
pub const TABLE_9_CLP: [(usize, f64); 16] = [
    (1, -0.037),
    (2, -0.037),
    (3, -0.035),
    (4, -0.030),
    (5, -0.026),
    (6, -0.024),
    (7, -0.024),
    (8, -0.024),
    (10, -0.023),
    (11, -0.023),
    (12, -0.023),
    (13, -0.022),
    (14, -0.021),
    (15, -0.020),
    (16, -0.020),
    (17, -0.019),
];

/// Table 10 (printed p. 53), column CLP (spin deceleration coefficient).
pub const TABLE_10_CLP: [(usize, f64); 17] = [
    (1, -0.030),
    (2, -0.030),
    (3, -0.029),
    (4, -0.024),
    (5, -0.021),
    (6, -0.020),
    (7, -0.020),
    (8, -0.020),
    (9, -0.019),
    (10, -0.019),
    (11, -0.019),
    (12, -0.019),
    (13, -0.018),
    (14, -0.017),
    (15, -0.017),
    (16, -0.016),
    (17, -0.016),
];

/// Table 14 (printed p. 65), column CLP (spin deceleration coefficient).
///
/// Nodes 12 and 16 are ties: with a total length of 5.510 calibres the
/// exact values are -0.0225 and -0.0195, on the rounding boundary of the
/// three printed decimals; the report prints both towards zero.
pub const TABLE_14_CLP: [(usize, f64); 17] = [
    (1, -0.036),
    (2, -0.036),
    (3, -0.035),
    (4, -0.029),
    (5, -0.025),
    (6, -0.024),
    (7, -0.024),
    (8, -0.024),
    (9, -0.023),
    (10, -0.023),
    (11, -0.023),
    (12, -0.022),
    (13, -0.022),
    (14, -0.021),
    (15, -0.020),
    (16, -0.019),
    (17, -0.019),
];

/// Table 4 (printed p. 35), column CYPA (Magnus force coefficient).
pub const TABLE_4_CYPA: [(usize, f64); 9] = [
    (4, -1.260),
    (6, -1.470),
    (7, -1.330),
    (11, -1.120),
    (12, -1.120),
    (13, -1.120),
    (14, -1.120),
    (16, -1.120),
    (17, -1.120),
];

/// Table 8 (printed p. 47; the same sheet is also reproduced as Table 7,
/// printed p. 44), column CYPA (Magnus force coefficient).
pub const TABLE_8_CYPA: [(usize, f64); 12] = [
    (1, -0.802),
    (2, -0.802),
    (3, -0.802),
    (9, -0.802),
    (10, -0.802),
    (11, -0.802),
    (12, -0.802),
    (13, -0.802),
    (14, -0.802),
    (15, -0.802),
    (16, -0.802),
    (17, -0.802),
];

/// Table 9 (printed p. 50), column CYPA (Magnus force coefficient).
pub const TABLE_9_CYPA: [(usize, f64); 17] = [
    (1, -0.952),
    (2, -0.952),
    (3, -0.952),
    (4, -1.063),
    (5, -1.342),
    (6, -1.231),
    (7, -1.119),
    (8, -1.063),
    (9, -0.952),
    (10, -0.952),
    (11, -0.952),
    (12, -0.952),
    (13, -0.952),
    (14, -0.952),
    (15, -0.952),
    (16, -0.952),
    (17, -0.952),
];

/// Table 14 (printed p. 65), column CYPA (Magnus force coefficient).
pub const TABLE_14_CYPA: [(usize, f64); 11] = [
    (6, -1.257),
    (7, -1.147),
    (9, -0.982),
    (10, -0.982),
    (11, -0.982),
    (12, -0.982),
    (13, -0.982),
    (14, -0.982),
    (15, -0.982),
    (16, -0.982),
    (17, -0.982),
];

/// Table 9 (printed p. 50), column CPF-1 (Magnus centre of pressure, calibres from the nose).
pub const TABLE_9_CPF_1: [(usize, f64); 17] = [
    (1, 3.029),
    (2, 3.029),
    (3, 3.217),
    (4, 3.534),
    (5, 3.719),
    (6, 3.848),
    (7, 3.984),
    (8, 4.054),
    (9, 4.136),
    (10, 4.155),
    (11, 4.164),
    (12, 4.173),
    (13, 4.183),
    (14, 4.192),
    (15, 4.201),
    (16, 4.201),
    (17, 4.201),
];

/// Table 10 (printed p. 53), column CPF-1 (Magnus centre of pressure, calibres from the nose).
pub const TABLE_10_CPF_1: [(usize, f64); 16] = [
    (1, 2.205),
    (2, 2.205),
    (3, 2.396),
    (5, 2.970),
    (6, 3.087),
    (7, 3.208),
    (8, 3.270),
    (9, 3.331),
    (10, 3.350),
    (11, 3.360),
    (12, 3.369),
    (13, 3.379),
    (14, 3.388),
    (15, 3.398),
    (16, 3.398),
    (17, 3.398),
];

/// Table 9 (printed p. 50), column CNPA (Magnus moment coefficient).
pub const TABLE_9_CNPA: [(usize, f64); 12] = [
    (5, 0.509),
    (7, 0.720),
    (8, 0.759),
    (9, 0.757),
    (10, 0.775),
    (11, 0.784),
    (12, 0.793),
    (13, 0.802),
    (14, 0.811),
    (15, 0.820),
    (16, 0.820),
    (17, 0.820),
];

/// Table 10 (printed p. 53), column CNPA (Magnus moment coefficient).
pub const TABLE_10_CNPA: [(usize, f64); 15] = [
    (3, -0.242),
    (4, 0.028),
    (5, 0.283),
    (6, 0.377),
    (7, 0.451),
    (8, 0.482),
    (9, 0.478),
    (10, 0.493),
    (11, 0.500),
    (12, 0.507),
    (13, 0.515),
    (14, 0.522),
    (15, 0.529),
    (16, 0.529),
    (17, 0.529),
];

/// Table 10 (printed p. 53), column CMQ (damping moment coefficient).
pub const TABLE_10_CMQ: [(usize, f64); 9] = [
    (1, -9.419),
    (2, -9.419),
    (3, -9.419),
    (4, -11.750),
    (5, -14.259),
    (6, -18.321),
    (7, -17.984),
    (15, -18.992),
    (17, -18.992),
];

// The stability sheet of Table 14 (printed p. 65) and the columns of its
// aerodynamic sheet that the stability formulas take as inputs. Rows 8 to
// 14 are left out: the pitch damping of a boattailed body is not estimated
// there.

/// Table 14 (printed p. 65), column CX (axial force coefficient).
pub const TABLE_14_CX: [(usize, f64); 7] = [
    (4, 0.132),
    (5, 0.175),
    (6, 0.305),
    (7, 0.339),
    (15, 0.199),
    (16, 0.164),
    (17, 0.146),
];

/// Table 14 (printed p. 65), column CNA (normal force coefficient slope).
pub const TABLE_14_CNA: [(usize, f64); 7] = [
    (4, 1.263),
    (5, 1.298),
    (6, 1.624),
    (7, 1.879),
    (15, 2.723),
    (16, 2.623),
    (17, 2.523),
];

/// Table 14 (printed p. 65), column GYRO (gyroscopic stability factor).
pub const TABLE_14_GYRO: [(usize, f64); 7] = [
    (4, 1.352),
    (5, 1.373),
    (6, 1.453),
    (7, 1.486),
    (15, 2.269),
    (16, 2.289),
    (17, 2.313),
];

/// Table 14 (printed p. 65), column SBAR (dynamic stability factor).
pub const TABLE_14_SBAR: [(usize, f64); 7] = [
    (4, 0.559),
    (5, 0.718),
    (6, 0.814),
    (7, 1.039),
    (15, 1.203),
    (16, 1.197),
    (17, 1.189),
];

/// Table 14 (printed p. 65), column L1 (nutation damping factor, per foot).
pub const TABLE_14_L1: [(usize, f64); 5] = [
    (4, -0.000349),
    (7, -0.000223),
    (15, -0.000219),
    (16, -0.000220),
    (17, -0.000222),
];

/// Table 14 (printed p. 65), column L2 (precession damping factor, per foot).
pub const TABLE_14_L2: [(usize, f64); 6] = [
    (4, -0.000035),
    (6, -0.000190),
    (7, -0.000285),
    (15, -0.000391),
    (16, -0.000383),
    (17, -0.000375),
];

/// Table 8 (printed p. 47; the same sheet is also reproduced as Table 7,
/// printed p. 44), column CMQ (damping moment coefficient). This is the
/// deciding column for the boattail length of Table 8: it is used to show
/// that the length is decided, never as an expected value of the pitch
/// damping.
pub const TABLE_8_CMQ: [(usize, f64); 4] = [(1, -7.495), (2, -7.495), (3, -7.495), (5, -12.134)];
