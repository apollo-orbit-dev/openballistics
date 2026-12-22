// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(dead_code)]

//! Cells of the sample outputs printed in R. H. Whyte, *SPIN-73, An Updated
//! Version of the SPINNER Computer Program*, Picatinny Arsenal Technical
//! Report 4588, November 1973, Tables 5, 8 and 12, used as expected values.
//!
//! Class STRICT: every input that the column depends on is clearly legible
//! in the input echo of the printout in the available copy of the report,
//! or follows from an exact relation between clearly legible printed cells
//! that does not involve the estimated coefficients (the centre of gravity,
//! from CMA = CNA x (CG - CPN) between three printed columns).
//!
//! Each entry is (node, printed value): node 1 to 17 is the row of the
//! printout, in the order of the report's 17 Mach numbers. Only cells that
//! are clearly legible are listed, so some rows are absent. The values are
//! in the report's normalisation (coefficients per pd/2V and qd/2V).

/// Table 5 (printed p. 38), column CLP (spin deceleration coefficient).
pub const TABLE_5_CLP: [(usize, f64); 15] = [
    (1, -0.059),
    (2, -0.059),
    (3, -0.057),
    (4, -0.048),
    (5, -0.041),
    (6, -0.039),
    (7, -0.039),
    (8, -0.039),
    (9, -0.038),
    (12, -0.037),
    (13, -0.036),
    (14, -0.034),
    (15, -0.033),
    (16, -0.032),
    (17, -0.031),
];

/// Table 8 (printed p. 47; the same sheet is also reproduced as Table 7,
/// printed p. 44), column CLP (spin deceleration coefficient).
pub const TABLE_8_CLP: [(usize, f64); 16] = [
    (1, -0.031),
    (2, -0.031),
    (3, -0.030),
    (4, -0.025),
    (5, -0.022),
    (7, -0.020),
    (8, -0.020),
    (9, -0.020),
    (10, -0.020),
    (11, -0.020),
    (12, -0.019),
    (13, -0.019),
    (14, -0.018),
    (15, -0.017),
    (16, -0.017),
    (17, -0.016),
];

/// Table 12 (printed p. 59), column CLP (spin deceleration coefficient).
pub const TABLE_12_CLP: [(usize, f64); 15] = [
    (1, -0.030),
    (2, -0.030),
    (4, -0.024),
    (5, -0.021),
    (6, -0.020),
    (7, -0.019),
    (8, -0.019),
    (9, -0.019),
    (10, -0.019),
    (11, -0.019),
    (12, -0.018),
    (13, -0.018),
    (14, -0.017),
    (15, -0.016),
    (17, -0.016),
];

/// Table 5 (printed p. 38), column CYPA (Magnus force coefficient).
pub const TABLE_5_CYPA: [(usize, f64); 17] = [
    (1, -1.440),
    (2, -1.440),
    (3, -1.440),
    (4, -1.620),
    (5, -2.070),
    (6, -1.890),
    (7, -1.710),
    (8, -1.620),
    (9, -1.440),
    (10, -1.440),
    (11, -1.440),
    (12, -1.440),
    (13, -1.440),
    (14, -1.440),
    (15, -1.440),
    (16, -1.440),
    (17, -1.440),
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

/// Table 5 (printed p. 38), column CMQ (damping moment coefficient).
pub const TABLE_5_CMQ: [(usize, f64); 17] = [
    (1, -71.175),
    (2, -71.175),
    (3, -71.175),
    (4, -74.409),
    (5, -76.706),
    (6, -80.734),
    (7, -80.487),
    (8, -85.099),
    (9, -90.441),
    (10, -100.139),
    (11, -114.066),
    (12, -120.066),
    (13, -126.066),
    (14, -132.066),
    (15, -132.066),
    (16, -126.066),
    (17, -117.066),
];

/// Table 8 (printed p. 47; the same sheet is also reproduced as Table 7,
/// printed p. 44), column CMQ (damping moment coefficient).
pub const TABLE_8_CMQ: [(usize, f64); 4] = [(1, -7.495), (2, -7.495), (3, -7.495), (5, -12.134)];
