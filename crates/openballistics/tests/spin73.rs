// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Tests of the SPIN-73 coefficient estimator against the sample outputs
//! printed in R. H. Whyte, *SPIN-73, An Updated Version of the SPINNER
//! Computer Program*, Picatinny Arsenal Technical Report 4588, November
//! 1973 (Tables 4 to 14, printed pp. 35 to 65), and of its input checks,
//! withheld regions and algebraic properties.
//!
//! The expected values are cells of the report's printouts. They are split
//! in two classes that are never mixed in one test:
//!
//! - `strict_*` tests use only inputs that are clearly legible in the
//!   available copy of the report (or follow from an exact relation between
//!   clearly legible printed cells);
//! - `conditional_*` tests use at least one input with a digit that is
//!   doubtful in the available copy. Each states which input that is and
//!   which other printed column decided it; that column is not an expected
//!   value for its table.
//!
//! No boattailed sample case has clearly legible echoes of both its total
//! length and its boattail length, so the `strict_*` tests hold no
//! boattailed case: the boattail terms of the Magnus force and of the pitch
//! damping are checked by `conditional_*` tests only, like the Magnus
//! moment and its centre of pressure.
//!
//! Comparison rule: the report prints three decimals, so a computed value
//! must lie within 0.0005 (plus 1e-9 for the `f64` evaluation) of the
//! printed one. The library's coefficients are per pd/V and qd/V, half the
//! report's, so twice the library value is compared; the centre of pressure
//! is compared directly.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

#[path = "support/spin73_conditional.rs"]
mod conditional;
#[path = "support/spin73_strict.rs"]
mod strict;

use openballistics::Error;
use openballistics::drag::Interpolation;
use openballistics::estimation::spin73::{
    MACH_NUMBERS, MAGNUS_MOMENT_PROBABLE_ERRORS, PITCH_DAMPING_PROBABLE_ERRORS, Spin73Coefficient,
    Spin73Estimate, Spin73Geometry, Spin73Node, Spin73Warning, estimate_coefficients,
};
use openballistics::estimation::{Body, BoundaryLayer, Profile, ProjectileGeometry};
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::units::{Density, Length, Mass, MomentOfInertia};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// Half a unit of the third printed decimal, plus the allowance for the
/// `f64` evaluation.
const PRINT_TOLERANCE: f64 = 0.0005 + 1e-9;

/// A geometry with a reference diameter inside the span of the report's
/// comparison cases; the coefficients do not depend on it.
fn geometry(
    total_length: f64,
    nose_length: f64,
    boattail_length: f64,
    center_of_gravity: f64,
) -> Spin73Geometry {
    Spin73Geometry::new(
        Length::from_millimeters(105.0),
        total_length,
        nose_length,
        center_of_gravity,
    )
    .unwrap()
    .with_boattail(boattail_length)
    .unwrap()
}

fn estimate(
    total_length: f64,
    nose_length: f64,
    boattail_length: f64,
    center_of_gravity: f64,
) -> Spin73Estimate {
    estimate_coefficients(&geometry(
        total_length,
        nose_length,
        boattail_length,
        center_of_gravity,
    ))
}

/// Compares printed cells with `scale` times the library's value at the
/// same node, and returns the number of cells compared.
fn check(
    label: &str,
    estimate: &Spin73Estimate,
    cells: &[(usize, f64)],
    scale: f64,
    value: impl Fn(&Spin73Node) -> Option<f64>,
) -> usize {
    for &(node, printed) in cells {
        let n = &estimate.nodes()[node - 1];
        let computed = scale
            * value(n)
                .unwrap_or_else(|| panic!("{label}: no estimate at node {node} (cell {printed})"));
        assert!(
            (computed - printed).abs() <= PRINT_TOLERANCE,
            "{label}, node {node} (Mach {}): computed {computed}, printed {printed}",
            n.mach
        );
    }
    cells.len()
}

fn spin_damping(n: &Spin73Node) -> Option<f64> {
    Some(n.spin_damping)
}
fn magnus_force(n: &Spin73Node) -> Option<f64> {
    Some(n.magnus_force)
}
fn magnus_moment(n: &Spin73Node) -> Option<f64> {
    n.magnus_moment
}
fn magnus_center(n: &Spin73Node) -> Option<f64> {
    n.magnus_center_of_pressure
}
fn pitch_damping(n: &Spin73Node) -> Option<f64> {
    n.pitch_damping
}

// The echoed inputs of the sample cases, in calibres. A value marked
// "legible" is clearly legible in the input echo of the printout; "by
// relation" follows from CMA = CNA x (CG - CPN) between clearly legible
// cells of three printed columns that this estimator does not produce;
// "doubtful" has at least one digit that cannot be read with certainty in
// the available copy.

/// Table 5 (printed p. 38): total length 9.000 (legible), boattail 0.000
/// (legible), centre of gravity 5.050 (by relation, on 9 rows). The nose
/// length (2.000) is doubtful; no column tested with this case depends on
/// it.
const TABLE_5: (f64, f64, f64, f64) = (9.0, 2.0, 0.0, 5.05);
/// Table 8 (printed p. 47; the same sheet is reproduced again as Table 7,
/// printed p. 44): total length 4.700 (legible). Boattail 0.500: doubtful
/// (the first decimal reads 5 or 9 in one of the two reproductions),
/// decided by the CMQ column. Centre of gravity 2.980 (by relation; the
/// relation leaves 2.980 or 2.981, and the echo's last digit reads 0). The
/// nose length (2.300) is doubtful; no column tested with this case depends
/// on it.
const TABLE_8: (f64, f64, f64, f64) = (4.7, 2.3, 0.5, 2.98);
/// Table 12 (printed p. 59): total length 4.510 (legible). Nose length,
/// boattail and centre of gravity are doubtful; only the spin damping,
/// which depends on the total length alone, is tested with this case.
const TABLE_12: (f64, f64, f64, f64) = (4.51, 2.45, 0.45, 2.96);
/// Table 4 (printed p. 35): total length 7.000 (doubtful), boattail 0.000
/// (legible), centre of gravity 4.040 (legible), nose length 2.000
/// (doubtful, not used by the columns tested).
const TABLE_4: (f64, f64, f64, f64) = (7.0, 2.0, 0.0, 4.04);
/// Table 9 (printed p. 50): total length 5.580 (doubtful), nose length
/// 2.900 (legible), boattail 0.590 (doubtful), centre of gravity 3.340
/// (legible).
const TABLE_9: (f64, f64, f64, f64) = (5.58, 2.9, 0.59, 3.34);
/// Table 10 (printed p. 53): total length 4.590 (doubtful), nose length
/// 2.150 (legible), boattail 0.350 (legible), centre of gravity 2.710 (by
/// relation, on 9 rows).
const TABLE_10: (f64, f64, f64, f64) = (4.59, 2.15, 0.35, 2.71);
/// Table 14 (printed p. 65): total length 5.510 (doubtful), nose length
/// 2.910 (doubtful), boattail 1.000 (doubtful), centre of gravity 3.500
/// (legible).
const TABLE_14: (f64, f64, f64, f64) = (5.51, 2.91, 1.0, 3.5);

fn case(inputs: (f64, f64, f64, f64)) -> Spin73Estimate {
    estimate(inputs.0, inputs.1, inputs.2, inputs.3)
}

#[test]
fn mach_numbers_are_the_printed_grid() {
    // The Mach column of every sample printout of the report (Tables 2 to
    // 15): .010, .600, .800, .900, .950, 1.000, 1.050, 1.100, 1.200, 1.350,
    // 1.500, 1.750, 2.000, 2.500, 3.000, 4.000, 5.000.
    assert_eq!(
        MACH_NUMBERS,
        [
            0.01, 0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0,
            5.0
        ]
    );
    let e = case(TABLE_8);
    assert_eq!(e.nodes().len(), 17);
    assert_eq!(e.report_rows().len(), 17);
    for (n, &mach) in e.nodes().iter().zip(MACH_NUMBERS.iter()) {
        assert_eq!(n.mach, mach);
    }
}

// ---------------------------------------------------------------------
// Class STRICT.
// ---------------------------------------------------------------------

/// STRICT. Spin damping depends on the total length only, which is clearly
/// legible on Tables 5, 8 and 12. 46 cells, all 17 Mach numbers covered.
#[test]
fn strict_spin_damping_reproduces_tables_5_8_and_12() {
    let mut cells = 0;
    cells += check(
        "Table 5 CLP",
        &case(TABLE_5),
        &strict::TABLE_5_CLP,
        2.0,
        spin_damping,
    );
    cells += check(
        "Table 8 CLP",
        &case(TABLE_8),
        &strict::TABLE_8_CLP,
        2.0,
        spin_damping,
    );
    cells += check(
        "Table 12 CLP",
        &case(TABLE_12),
        &strict::TABLE_12_CLP,
        2.0,
        spin_damping,
    );
    assert_eq!(cells, 46);
    let mut covered = [false; 17];
    for &(node, _) in strict::TABLE_5_CLP
        .iter()
        .chain(&strict::TABLE_8_CLP)
        .chain(&strict::TABLE_12_CLP)
    {
        covered[node - 1] = true;
    }
    assert!(covered.iter().all(|&c| c));
}

/// STRICT. The Magnus force depends on the total length and the boattail
/// length, both clearly legible on Table 5 (a square base). 17 cells, all
/// 17 Mach numbers. The boattail term is not tested in this class.
#[test]
fn strict_magnus_force_reproduces_table_5() {
    let cells = check(
        "Table 5 CYPA",
        &case(TABLE_5),
        &strict::TABLE_5_CYPA,
        2.0,
        magnus_force,
    );
    assert_eq!(cells, 17);
}

/// STRICT. The pitch damping depends on the total length, the boattail
/// length and the centre of gravity. Table 5 (square base, longer than 6
/// calibres) gives all 17 Mach numbers. 17 cells. The boattail terms are
/// not tested in this class.
#[test]
fn strict_pitch_damping_reproduces_table_5() {
    let cells = check(
        "Table 5 CMQ",
        &case(TABLE_5),
        &strict::TABLE_5_CMQ,
        2.0,
        pitch_damping,
    );
    assert_eq!(cells, 17);
}

/// The STRICT cases give placeholder values to the inputs their columns do
/// not depend on (the doubtful nose length of Table 5; for Tables 8 and 12
/// everything but the total length). This shows that those inputs cannot
/// affect the columns tested: changing them leaves the values bit for bit
/// equal.
#[test]
fn strict_columns_do_not_depend_on_the_inputs_left_doubtful() {
    let a = estimate(9.0, 1.2, 0.0, 5.05);
    let b = estimate(9.0, 3.7, 0.0, 5.05);
    for (x, y) in a.nodes().iter().zip(b.nodes()) {
        assert_eq!(x.spin_damping, y.spin_damping);
        assert_eq!(x.magnus_force, y.magnus_force);
        assert_eq!(x.pitch_damping, y.pitch_damping);
    }
    for (vl, (vn, vb, cg)) in [(4.7, (2.3, 0.5, 2.98)), (4.51, (2.45, 0.45, 2.96))] {
        let a = estimate(vl, vn, vb, cg);
        let b = estimate(vl, 1.3, 0.0, 1.0);
        for (x, y) in a.nodes().iter().zip(b.nodes()) {
            assert_eq!(x.spin_damping, y.spin_damping);
        }
    }
}

// ---------------------------------------------------------------------
// Class CONDITIONAL.
// ---------------------------------------------------------------------

/// CONDITIONAL. Spin damping on Tables 4, 9, 10 and 14, whose total length
/// has a doubtful digit in the available copy:
///
/// - Table 4: total length 7.000, decided by the CMQ column;
/// - Table 9: total length 5.580, decided by the CMQ column (jointly with
///   the boattail length);
/// - Table 10: total length 4.590, decided by the CYPA column;
/// - Table 14: total length 5.510, decided by the CMQ column (jointly with
///   the boattail length).
///
/// "Decided" means that the value is the common reading of the echo and the
/// only value with three decimals inside the report's dimension limits that
/// reproduces every clearly legible cell of the deciding column. 63 cells,
/// two of them ties (Table 14, Mach 1.75 and 4.0), which the rule accepts
/// at its boundary.
#[test]
fn conditional_spin_damping_reproduces_tables_4_9_10_and_14() {
    let mut cells = 0;
    for (label, inputs, printed) in [
        ("Table 4 CLP", TABLE_4, &conditional::TABLE_4_CLP[..]),
        ("Table 9 CLP", TABLE_9, &conditional::TABLE_9_CLP[..]),
        ("Table 10 CLP", TABLE_10, &conditional::TABLE_10_CLP[..]),
        ("Table 14 CLP", TABLE_14, &conditional::TABLE_14_CLP[..]),
    ] {
        cells += check(label, &case(inputs), printed, 2.0, spin_damping);
    }
    assert_eq!(cells, 63);
}

/// CONDITIONAL. Magnus force on Tables 4, 8, 9 and 14. Doubtful inputs:
/// the total length of Tables 4, 9 and 14 (7.000, 5.580, 5.510) and the
/// boattail length of Tables 8, 9 and 14 (0.500, 0.590, 1.000). All are
/// decided by the CMQ column of the same table, which is therefore not an
/// expected value there (for Table 8 see
/// `conditional_table_8_boattail_length_is_decided_by_its_cmq_column`).
/// Table 10 is absent because its total length is decided by this very
/// column. 49 cells.
#[test]
fn conditional_magnus_force_reproduces_tables_4_8_9_and_14() {
    let mut cells = 0;
    for (label, inputs, printed) in [
        ("Table 4 CYPA", TABLE_4, &conditional::TABLE_4_CYPA[..]),
        ("Table 8 CYPA", TABLE_8, &conditional::TABLE_8_CYPA[..]),
        ("Table 9 CYPA", TABLE_9, &conditional::TABLE_9_CYPA[..]),
        ("Table 14 CYPA", TABLE_14, &conditional::TABLE_14_CYPA[..]),
    ] {
        cells += check(label, &case(inputs), printed, 2.0, magnus_force);
    }
    assert_eq!(cells, 49);
    assert_eq!(conditional::TABLE_8_CYPA.len(), 12);
}

/// The evidence that decides the doubtful boattail length of Table 8. This
/// is not a test of the pitch damping against the report: the CMQ column
/// of Table 8 is the deciding column and is used for nothing else.
///
/// The boattail echo of Table 8 reads 0.500, with a first decimal that
/// could be a 9 in one of the two reproductions of the sheet. With the
/// clearly legible total length 4.700 and the centre of gravity 2.980, the
/// four clearly legible CMQ cells of the table (-7.495 at Mach 0.01, 0.6
/// and 0.8; -12.134 at Mach 0.95) are reproduced to their three decimals
/// by exactly one boattail length with three decimals between 0 and 2
/// calibres: 0.500. The other reading, 0.900, misses the first cell by
/// more than 2. With the other value that the relation allows for the
/// centre of gravity, 2.981, no boattail length reproduces the four cells.
#[test]
fn conditional_table_8_boattail_length_is_decided_by_its_cmq_column() {
    let reproduces = |boattail: f64, center_of_gravity: f64| {
        let e = estimate(4.7, 2.3, boattail, center_of_gravity);
        conditional::TABLE_8_CMQ.iter().all(|&(node, printed)| {
            let computed = 2.0 * e.nodes()[node - 1].pitch_damping.unwrap();
            (computed - printed).abs() <= PRINT_TOLERANCE
        })
    };
    let nodes: Vec<usize> = conditional::TABLE_8_CMQ.iter().map(|&(n, _)| n).collect();
    assert_eq!(nodes, [1, 2, 3, 5]);
    let thousandths = |center_of_gravity: f64| -> Vec<u32> {
        (0..=2000)
            .filter(|&i| reproduces(f64::from(i) / 1000.0, center_of_gravity))
            .collect()
    };
    assert_eq!(thousandths(2.98), [500]);
    assert!(thousandths(2.981).is_empty());
    // The other reading of the echo.
    let other = 2.0
        * estimate(4.7, 2.3, 0.9, 2.98).nodes()[0]
            .pitch_damping
            .unwrap();
    assert!((other - -7.495).abs() > 2.0);
}

/// CONDITIONAL. Magnus centre of pressure (bodies of at most 6 calibres)
/// on Tables 9 and 10. Doubtful inputs: Table 9, total length 5.580 and
/// boattail length 0.590, decided jointly by its CMQ column; Table 10,
/// total length 4.590, decided by its CYPA column. The nose lengths (2.900,
/// 2.150) are clearly legible. 33 cells, all 17 Mach numbers covered.
///
/// Indirect dependence on Table 10: the centre of pressure is a numerator
/// divided by the Magnus force (CPF = -CNPAN/CYPA), and CYPA is the column
/// that decides the total length of that table. The 16 cells of Table 10
/// are kept because the numerator is not fixed by CYPA: it carries the
/// constant XE2 of each Mach number and the nose and afterbody terms, none
/// of which enters CYPA.
///
/// No sample case of the report has clearly legible echoes of all the
/// inputs this output needs, so it has no STRICT test.
#[test]
fn conditional_magnus_center_of_pressure_reproduces_tables_9_and_10() {
    let mut cells = 0;
    cells += check(
        "Table 9 CPF-1",
        &case(TABLE_9),
        &conditional::TABLE_9_CPF_1,
        1.0,
        magnus_center,
    );
    cells += check(
        "Table 10 CPF-1",
        &case(TABLE_10),
        &conditional::TABLE_10_CPF_1,
        1.0,
        magnus_center,
    );
    assert_eq!(cells, 33);
    assert_eq!(conditional::TABLE_9_CPF_1.len(), 17);
}

/// CONDITIONAL. Magnus moment (bodies of at most 6 calibres) on Table 9.
/// Doubtful inputs: total length 5.580 and boattail length 0.590, decided
/// jointly by the CMQ column of that table. 12 cells, Mach 0.95 and 1.05
/// to 5.
///
/// The Magnus moment is (centre of gravity - CPF) x CYPA, so these cells
/// follow from the centre of pressure and Magnus force cells of the same
/// table, which are tested above; what they add is that product and the
/// clearly legible centre of gravity. Neither factor is a deciding column
/// on Table 9.
///
/// Table 10 is not used for this output: there CYPA, a factor of the
/// product, is the column that decides the total length, so its CNPA cells
/// would test nothing that the deciding column and the centre of pressure
/// cells do not already fix. Table 14 is not used either: its nose length
/// is decided by the CPF-1 column, the other factor.
///
/// No sample case of the report has clearly legible echoes of all the
/// inputs this output needs, so it has no STRICT test.
#[test]
fn conditional_magnus_moment_reproduces_table_9() {
    let cells = check(
        "Table 9 CNPA",
        &case(TABLE_9),
        &conditional::TABLE_9_CNPA,
        2.0,
        magnus_moment,
    );
    assert_eq!(cells, 12);
    let nodes: Vec<usize> = conditional::TABLE_9_CNPA.iter().map(|&(n, _)| n).collect();
    assert_eq!(nodes, [5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17]);
}

/// The size of the difference between a Magnus moment at 1 degree of yaw
/// and at zero yaw that the documentation states. The report defines its
/// cubic and quintic Magnus moment columns (CNPA3, CNPA5) as derivatives
/// with respect to the cube and the fifth power of the sine of the yaw
/// (p. 8), so the secant slope at 1 degree differs from the zero-yaw value
/// by CNPA3 sin² 1° + CNPA5 sin⁴ 1°. On the clearly legible cells of the
/// report's sample outputs this is largest on Table 13 (printed p. 62) at
/// Mach 0.01 and 0.6, where CNPA3 = 110.072 and CNPA5 = -1063.222:
///
/// ```text
/// sin² 1° = 0.000304586
/// 110.072 x 0.000304586 - 1063.222 x 0.000304586²  = 0.033526 - 0.000099
///                                                  = 0.03343
/// ```
///
/// against probable errors of 0.18 to 0.12: 0.186 to 0.279 of them.
#[test]
fn one_degree_yaw_changes_the_magnus_moment_by_less_than_the_probable_error() {
    let s2 = 1.0_f64.to_radians().sin().powi(2);
    assert!((s2 - 0.000_304_586).abs() < 5e-10);
    let difference = 110.072 * s2 - 1063.222 * s2 * s2;
    assert!((difference - 0.033_43).abs() < 5e-6);
    let largest = MAGNUS_MOMENT_PROBABLE_ERRORS
        .iter()
        .map(|e| e.probable_error)
        .fold(0.0, f64::max);
    let smallest = MAGNUS_MOMENT_PROBABLE_ERRORS
        .iter()
        .map(|e| e.probable_error)
        .fold(f64::INFINITY, f64::min);
    assert_eq!((largest, smallest), (0.18, 0.12));
    assert!((difference / largest - 0.186).abs() < 5e-4);
    assert!((difference / smallest - 0.279).abs() < 5e-4);
}

/// CONDITIONAL. Pitch damping of a boattailed body on Table 10. Doubtful
/// input: the total length 4.590, decided by the CYPA column. Boattail
/// length 0.350 clearly legible; centre of gravity 2.710 by relation. 9
/// cells: nodes 1 to 7, 15 and 17.
///
/// Mach 4.0 (node 16) of the boattail branch has no expected value in
/// either class. Its cell on this table is not clearly legible. It is
/// clearly legible on Tables 9, 12, 13, 14 and 15, none of which can be
/// used: on Tables 9, 12, 13 and 14 the total length or the boattail
/// length has a doubtful digit that only the CMQ column itself can decide
/// (the CYPA column leaves several values), and the total length of
/// Table 15 is illegible.
#[test]
fn conditional_pitch_damping_reproduces_table_10() {
    let cells = check(
        "Table 10 CMQ",
        &case(TABLE_10),
        &conditional::TABLE_10_CMQ,
        2.0,
        pitch_damping,
    );
    assert_eq!(cells, 9);
    let nodes: Vec<usize> = conditional::TABLE_10_CMQ.iter().map(|&(n, _)| n).collect();
    assert_eq!(nodes, [1, 2, 3, 4, 5, 6, 7, 15, 17]);
}

/// CONDITIONAL. A worked evaluation of the method's statements for the
/// inputs of Table 14 at Mach 3.0 (node 15: XE1 = -.16, XE2 = 3.05,
/// XF1 = 5.21, XF2 = 3.40, XF3 = 1., XF4 = -1.59, XF5 = -1.26, XF7 = -.73,
/// XF8 = -1.83, XG1 = -.0200), in the report's normalisation:
///
/// ```text
/// CYP   = -0.16 x 5.51                                   = -0.8816
/// CYPA  = -0.8816 - 0.1 x 1.0                            = -0.9816
/// CXCL  = 5.51 - 2.91 - 1.0 - 1.5                        =  0.1
/// CVN   = 2.91 - 2.5                                     =  0.41
/// CNPAN = 0.8816 x (3.05 + 0.055 + 0.328) + 5.51/4.7     =  4.19887
/// CPF   = 4.19887 / 0.9816                               =  4.27758
/// CNPA  = (3.5 - 4.27758) x (-0.9816)                    =  0.76327
/// CKH   = 5.21 + 3.4 x 0.51 + 0.51^2 - 1.59 x 0.5
///         - 1.26 x 0.5 x 0.51 - 0.73 x 0.5 x 1.0 - 1.83  =  3.8928
/// CMQ   = -5.093 x 3.8928                                = -19.82603
/// CLP   = -0.0200 x 5.51 / 5.51                          = -0.0200
/// ```
///
/// The report prints -.982 for CYPA and -.020 for CLP on that row. Its
/// CMQ and CPF-1 cells are not compared: those columns decide doubtful
/// input digits of this table (and CNPA follows from CPF-1 and CYPA).
#[test]
fn conditional_worked_example_of_table_14_at_mach_3() {
    let e = case(TABLE_14);
    let row = e.report_rows()[14];
    assert_eq!(row.mach, 3.0);
    assert!((row.cypa - -0.9816).abs() < 1e-12);
    assert!((row.cpf.unwrap() - 4.27758).abs() < 5e-6);
    assert!((row.cnpa.unwrap() - 0.76327).abs() < 5e-6);
    assert!((row.cmq.unwrap() - -19.82603).abs() < 5e-6);
    assert!((row.clp - -0.02).abs() < 1e-12);
    for (computed, printed) in [(row.cypa, -0.982), (row.clp, -0.020)] {
        assert!((computed - printed).abs() <= PRINT_TOLERANCE);
    }
}

/// The densities ρ > 0 for which |ρ c − printed| ≤ half_unit + ρ t, as a
/// closed interval (empty if the lower end is above the upper end).
fn admissible_densities(c: f64, t: f64, printed: f64, half_unit: f64) -> (f64, f64) {
    let (mut low, mut high) = (0.0_f64, f64::INFINITY);
    // (c − t) ρ ≤ printed + half_unit and −(c + t) ρ ≤ −(printed − half_unit).
    for (k, b) in [
        (c - t, printed + half_unit),
        (-(c + t), half_unit - printed),
    ] {
        if k > 0.0 {
            high = high.min(b / k);
        } else if k < 0.0 {
            low = low.max(b / k);
        } else if b < 0.0 {
            high = f64::NEG_INFINITY;
        }
    }
    (low, high)
}

/// One L1 or L2 cell of the stability sheet: the densities at which it
/// holds with the library's coefficients, and with twice those.
struct DampingCell {
    column: &'static str,
    node: usize,
    admissible: (f64, f64),
    doubled: (f64, f64),
}

/// CONDITIONAL. Ties the factor ½ and the signs of the Magnus moment and
/// of the pitch damping to numbers printed by the report's own program: the
/// stability sheet of Table 14 (printed p. 65).
///
/// The dynamic stability factor SBAR also contains the spin damping, with
/// enough weight to test it: with the spin damping alone doubled, with its
/// sign reversed or with it removed, every SBAR row misses its printed
/// value by more than ten times the rounding bound, and with it scaled by
/// 1.1 every row misses the bound. So the SBAR cells check the factor ½
/// and the sign of the spin damping as well. The damping factors L1 and L2
/// do not contain it. The test says nothing about the Magnus force, which
/// enters none of these formulas.
///
/// Inputs echoed on the sheet: transverse inertia 10850 lb-in², weight
/// 148 lb, centre of gravity 3.500: clearly legible. Diameter 6.885 in and
/// axial inertia 954 lb-in²: doubtful digits; the diameter is the only
/// reading that reproduces the SPIN column of the same sheet. Geometry:
/// total length 5.510 and boattail 1.000 (doubtful, decided by the CMQ
/// column), nose length 2.910 (doubtful, decided by the CPF-1 column).
/// None of the columns asserted here (SBAR, L1, L2) is a deciding column.
///
/// Formulas, from the report (p. 17 and listing statements 135, 257 to
/// 259), with the library's coefficients L (per pd/V, qd/V; the report's
/// are twice these), k₁⁻² = W d²/I_x, k₂⁻² = W d²/I_y, and the printed CX,
/// CNA and GYRO of the row:
///
/// - s_d = 2 (CNA − CX + k₁⁻² L_Mpα) / (CNA − CX − k₂⁻² L_Mq + k₁⁻² L_lp);
/// - τ = 1/√(1 − 1/GYRO), F = ρ g A/(4 W) with A = 0.7854 d² and
///   g = 32.174 ft/s²;
/// - L2 = F [−CNA (1 + τ) + k₂⁻² (1 − τ) L_Mq − 2 k₁⁻² τ L_Mpα];
/// - L1 = F [−CNA (1 − τ) + k₂⁻² (1 + τ) L_Mq + 2 k₁⁻² τ L_Mpα].
///
/// Rounding bound of a cell: half a unit of the last printed place of the
/// column, plus the effect of half a unit of the last printed place of
/// each printed cell the formula uses (CX, CNA, GYRO, to three decimals),
/// from the partial derivatives. Nothing else is allowed for.
///
/// The air density. L1 and L2 are proportional to the density ρ, and the
/// sheet echoes it rounded to five decimals, .00238 slug/ft³ (the last
/// digit is itself doubtful in the available copy). The printout thus
/// gives the density to five decimals only, and the program's own density
/// constant cannot be read to its last digit in the available copy. The
/// test therefore does not pick a density per cell: it asserts that ONE
/// density, inside the rounding interval of the echo (0.002375 to
/// 0.002385), satisfies all eleven L1 and L2 cells within the rounding
/// bound above. Such densities exist: they are those from 0.0023743 to
/// 0.0023781 (evaluated separately from this library, from the formulas
/// above and the statements of the method, and asserted below), so the
/// common density lies between 0.002375 and 0.0023781. That interval of
/// admissible densities is 0.38 of the echo's rounding interval wide, and
/// the part of it inside the rounding interval 0.31. The echoed value
/// 0.00238 itself is not one of them: at 0.00238, L1 at Mach 0.9 and 4.0
/// and L2 at Mach 3.0 miss their rounding bound. The check of L1 and L2 is
/// thus conditional on the unrounded density, as well as on the doubtful
/// inputs named above.
///
/// Negative controls: with the report's coefficients taken as if they were
/// per pd/V (twice the library's values), every row misses the printed
/// SBAR by more than ten times its bound, and no L1 or L2 cell holds at
/// any density inside the rounding interval of the echo; and the controls
/// on the spin damping alone described above.
#[test]
fn conditional_table_14_stability_sheet_fixes_the_factor_one_half() {
    let e = case(TABLE_14);
    let diameter_in = 6.885_f64;
    let axial_inertia = 954.0;
    let transverse_inertia = 10850.0;
    let weight = 148.0;
    let echoed_density = 0.00238;
    let echo_interval = (0.002_375, 0.002_385);
    let gravity = 32.174;
    // 0.7854 is the constant of the report's program (its π/4), kept as
    // printed.
    #[allow(clippy::approx_constant)]
    let area_ft2 = 0.7854 * (diameter_in / 12.0) * (diameter_in / 12.0);
    // FACT of the listing per unit of density.
    let fact = gravity * area_ft2 / (4.0 * weight);
    let k1 = weight * diameter_in * diameter_in / axial_inertia;
    let k2 = weight * diameter_in * diameter_in / transverse_inertia;
    let half = 0.0005;
    let half_damping = 0.5e-6;

    let cell = |cells: &[(usize, f64)], node: usize| -> Option<f64> {
        cells.iter().find(|&&(n, _)| n == node).map(|&(_, v)| v)
    };

    let mut sbar_cells = 0;
    let mut damping: Vec<DampingCell> = Vec::new();
    for &(node, sbar) in &conditional::TABLE_14_SBAR {
        let n = &e.nodes()[node - 1];
        let cx = cell(&conditional::TABLE_14_CX, node).unwrap();
        let cna = cell(&conditional::TABLE_14_CNA, node).unwrap();
        let gyro = cell(&conditional::TABLE_14_GYRO, node).unwrap();
        let lm = n.magnus_moment.unwrap();
        let lq = n.pitch_damping.unwrap();
        let ll = n.spin_damping;

        // Dynamic stability factor (independent of the density).
        // `f` scales all three coefficients, `spin` the spin damping alone.
        let s_d_with = |f: f64, spin: f64| {
            let top = cna - cx + k1 * f * lm;
            let bottom = cna - cx - k2 * f * lq + k1 * f * spin * ll;
            (2.0 * top / bottom, top, bottom)
        };
        let s_d = |f: f64| s_d_with(f, 1.0);
        let (s, top, bottom) = s_d(1.0);
        // ∂s/∂CNA = 2 (bottom − top)/bottom² = −∂s/∂CX.
        let tolerance = half + 2.0 * half * (2.0 * (bottom - top) / (bottom * bottom)).abs();
        assert!(
            (s - sbar).abs() <= tolerance,
            "SBAR node {node}: computed {s}, printed {sbar}"
        );
        let (doubled, _, _) = s_d(2.0);
        assert!(
            (doubled - sbar).abs() >= 10.0 * tolerance,
            "SBAR node {node}: the doubled coefficients are not excluded"
        );
        // The spin damping alone: doubled, sign reversed, removed.
        for spin in [2.0, -1.0, 0.0] {
            let (altered, _, _) = s_d_with(1.0, spin);
            assert!(
                (altered - sbar).abs() >= 10.0 * tolerance,
                "SBAR node {node}: spin damping x {spin} is not excluded"
            );
        }
        let (altered, _, _) = s_d_with(1.0, 1.1);
        assert!(
            (altered - sbar).abs() > tolerance,
            "SBAR node {node}: spin damping x 1.1 is not excluded"
        );
        sbar_cells += 1;

        // Damping factors per unit of density, and their rounding bounds
        // per unit of density (CNA and GYRO each half a printed unit).
        let tau = 1.0 / (1.0 - 1.0 / gyro).sqrt();
        let dtau = 0.5 * tau * tau * tau / (gyro * gyro) * half;
        let precession = |f: f64| {
            let value =
                fact * (-cna * (1.0 + tau) + k2 * (1.0 - tau) * f * lq - 2.0 * k1 * tau * f * lm);
            let bound = half * (fact * (1.0 + tau)).abs()
                + dtau * (fact * (-cna - k2 * f * lq - 2.0 * k1 * f * lm)).abs();
            (value, bound)
        };
        let nutation = |f: f64| {
            let value =
                fact * (-cna * (1.0 - tau) + k2 * (1.0 + tau) * f * lq + 2.0 * k1 * tau * f * lm);
            let bound = half * (fact * (1.0 - tau)).abs()
                + dtau * (fact * (cna + k2 * f * lq + 2.0 * k1 * f * lm)).abs();
            (value, bound)
        };
        if let Some(l1) = cell(&conditional::TABLE_14_L1, node) {
            let (c, t) = nutation(1.0);
            let (c2, t2) = nutation(2.0);
            damping.push(DampingCell {
                column: "L1",
                node,
                admissible: admissible_densities(c, t, l1, half_damping),
                doubled: admissible_densities(c2, t2, l1, half_damping),
            });
        }
        if let Some(l2) = cell(&conditional::TABLE_14_L2, node) {
            let (c, t) = precession(1.0);
            let (c2, t2) = precession(2.0);
            damping.push(DampingCell {
                column: "L2",
                node,
                admissible: admissible_densities(c, t, l2, half_damping),
                doubled: admissible_densities(c2, t2, l2, half_damping),
            });
        }
    }
    assert_eq!(sbar_cells, 7);
    assert_eq!(damping.iter().filter(|d| d.column == "L1").count(), 5);
    assert_eq!(damping.iter().filter(|d| d.column == "L2").count(), 6);

    // One density satisfies all eleven cells, and it lies inside the
    // rounding interval of the echo.
    let low = damping.iter().map(|d| d.admissible.0).fold(0.0, f64::max);
    let high = damping
        .iter()
        .map(|d| d.admissible.1)
        .fold(f64::INFINITY, f64::min);
    assert!(low <= high, "no common density: {low} to {high}");
    assert!(low.max(echo_interval.0) <= high.min(echo_interval.1));
    // The common interval, evaluated separately from this library:
    // 0.00237428 to 0.00237807.
    assert!((low - 0.002_374_28).abs() < 5e-9, "{low}");
    assert!((high - 0.002_378_07).abs() < 5e-9, "{high}");
    // The echoed five-decimal value is not such a density: exactly three
    // cells exclude it.
    let excluding: Vec<(&str, usize)> = damping
        .iter()
        .filter(|d| !(d.admissible.0 <= echoed_density && echoed_density <= d.admissible.1))
        .map(|d| (d.column, d.node))
        .collect();
    assert_eq!(excluding, [("L1", 4), ("L2", 15), ("L1", 16)]);

    // Negative control: with doubled coefficients no cell holds at any
    // density inside the rounding interval of the echo.
    for d in &damping {
        let (low, high) = d.doubled;
        assert!(
            low.max(echo_interval.0) > high.min(echo_interval.1),
            "{} node {}: the doubled coefficients are not excluded",
            d.column,
            d.node
        );
    }
}

// ---------------------------------------------------------------------
// Report rows and conventions.
// ---------------------------------------------------------------------

#[test]
fn report_rows_are_exactly_twice_the_library_coefficients() {
    for inputs in [TABLE_5, TABLE_8, TABLE_10, TABLE_14] {
        let e = case(inputs);
        for (n, r) in e.nodes().iter().zip(e.report_rows()) {
            assert_eq!(n.mach, r.mach);
            assert_eq!(2.0 * n.spin_damping, r.clp);
            assert_eq!(2.0 * n.magnus_force, r.cypa);
            assert_eq!(n.magnus_moment.map(|v| 2.0 * v), r.cnpa);
            assert_eq!(n.pitch_damping.map(|v| 2.0 * v), r.cmq);
            assert_eq!(n.magnus_center_of_pressure, r.cpf);
        }
    }
}

#[test]
fn signs_follow_the_library_conventions() {
    // Negative spin damping (the spin decays), negative Magnus force (the
    // usual sign of C_Npα), negative pitch damping (it damps).
    for inputs in [TABLE_5, TABLE_8, TABLE_10, TABLE_14] {
        for n in case(inputs).nodes() {
            assert!(n.spin_damping < 0.0);
            assert!(n.magnus_force < 0.0);
            if let Some(q) = n.pitch_damping {
                assert!(q < 0.0);
            }
        }
    }
}

// ---------------------------------------------------------------------
// Input validation.
// ---------------------------------------------------------------------

fn new(vl: f64, vn: f64, cg: f64) -> Result<Spin73Geometry, Error> {
    Spin73Geometry::new(Length::from_millimeters(105.0), vl, vn, cg)
}

fn invalid_parameter(result: Result<Spin73Geometry, Error>) -> &'static str {
    match result {
        Err(Error::InvalidParameter { parameter, .. }) => parameter,
        other => panic!("expected an invalid parameter, got {other:?}"),
    }
}

#[test]
fn accepts_the_dimension_limits_and_refuses_beyond_them() {
    // Report, Figure 1 (printed p. 27): total length 2.5 to 10, nose length
    // 1.2 to 5.5, boattail length 0 to 2 calibres.
    assert!(new(2.5, 1.2, 1.0).is_ok());
    assert!(new(10.0, 5.5, 5.0).is_ok());
    assert_eq!(invalid_parameter(new(2.499_999, 1.2, 1.0)), "total length");
    assert_eq!(invalid_parameter(new(10.000_001, 3.0, 5.0)), "total length");
    assert_eq!(invalid_parameter(new(5.0, 1.199_999, 2.5)), "nose length");
    assert_eq!(invalid_parameter(new(9.0, 5.500_001, 4.5)), "nose length");
    // The nose cannot be longer than the body.
    assert_eq!(invalid_parameter(new(2.5, 2.6, 1.0)), "nose length");
    assert!(new(2.5, 2.5, 1.0).is_ok());
    // Centre of gravity strictly inside the body.
    assert_eq!(invalid_parameter(new(5.0, 2.0, 0.0)), "centre of gravity");
    assert_eq!(invalid_parameter(new(5.0, 2.0, 5.0)), "centre of gravity");
    assert_eq!(invalid_parameter(new(5.0, 2.0, -1.0)), "centre of gravity");
    assert!(new(5.0, 2.0, 4.999).is_ok());

    let g = new(5.0, 2.0, 3.0).unwrap();
    assert!(g.with_boattail(0.0).is_ok());
    assert!(g.with_boattail(2.0).is_ok());
    assert_eq!(
        invalid_parameter(g.with_boattail(-0.001)),
        "boattail length"
    );
    assert_eq!(
        invalid_parameter(g.with_boattail(2.000_001)),
        "boattail length"
    );
    // Nose and boattail together cannot be longer than the body.
    let short = new(3.0, 2.0, 1.5).unwrap();
    assert!(short.with_boattail(1.0).is_ok());
    assert_eq!(
        invalid_parameter(short.with_boattail(1.000_001)),
        "boattail length"
    );
}

#[test]
fn refuses_non_finite_inputs_and_bad_diameters() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(invalid_parameter(new(bad, 2.0, 3.0)), "total length");
        assert_eq!(invalid_parameter(new(5.0, bad, 3.0)), "nose length");
        assert_eq!(invalid_parameter(new(5.0, 2.0, bad)), "centre of gravity");
        assert_eq!(
            invalid_parameter(new(5.0, 2.0, 3.0).unwrap().with_boattail(bad)),
            "boattail length"
        );
        assert_eq!(
            invalid_parameter(Spin73Geometry::new(Length::from_meters(bad), 5.0, 2.0, 3.0)),
            "reference diameter"
        );
    }
    for bad in [0.0, -0.1] {
        assert_eq!(
            invalid_parameter(Spin73Geometry::new(Length::from_meters(bad), 5.0, 2.0, 3.0)),
            "reference diameter"
        );
    }
}

#[test]
fn error_messages_state_the_valid_range() {
    let message = new(11.0, 2.0, 3.0).unwrap_err().to_string();
    assert!(
        message.contains("2.5") && message.contains("10"),
        "{message}"
    );
    let message = new(5.0, 1.0, 3.0).unwrap_err().to_string();
    assert!(
        message.contains("1.2") && message.contains("5.5"),
        "{message}"
    );
}

#[test]
fn accessors_return_the_inputs() {
    let g = geometry(5.58, 2.9, 0.59, 3.34);
    assert_eq!(g.reference_diameter(), Length::from_millimeters(105.0));
    assert_eq!(g.total_length(), 5.58);
    assert_eq!(g.nose_length(), 2.9);
    assert_eq!(g.boattail_length(), 0.59);
    assert_eq!(g.center_of_gravity(), 3.34);
    assert_eq!(*estimate_coefficients(&g).geometry(), g);
}

// ---------------------------------------------------------------------
// Withheld regions.
// ---------------------------------------------------------------------

fn withheld(result: Result<CoefficientTable, Error>) -> (&'static str, f64, f64, &'static str) {
    match result {
        Err(Error::Spin73CoefficientWithheld {
            coefficient,
            min,
            max,
            reason,
        }) => (coefficient, min, max, reason),
        other => panic!("expected a withheld coefficient, got {other:?}"),
    }
}

#[test]
fn magnus_moment_is_withheld_for_bodies_longer_than_six_calibres() {
    let cubic = Interpolation::MonotoneCubic;
    // Exactly 6 calibres: all 17 Mach numbers.
    let six = estimate(6.0, 2.5, 0.0, 3.5);
    assert!(
        six.nodes()
            .iter()
            .all(|n| n.magnus_moment.is_some() && n.magnus_center_of_pressure.is_some())
    );
    assert_eq!(
        six.available_mach_ranges(Spin73Coefficient::MagnusMoment),
        [(0.01, 5.0)]
    );
    assert!(
        six.coefficient_table(Spin73Coefficient::MagnusMoment, cubic)
            .is_ok()
    );

    // Longer: none at any Mach number, and the report rows agree.
    for vl in [6.000_001, 7.0, 10.0] {
        let long = estimate(vl, 2.5, 0.0, 3.5);
        assert!(
            long.nodes()
                .iter()
                .all(|n| n.magnus_moment.is_none() && n.magnus_center_of_pressure.is_none())
        );
        assert!(
            long.report_rows()
                .iter()
                .all(|r| r.cnpa.is_none() && r.cpf.is_none())
        );
        assert!(
            long.available_mach_ranges(Spin73Coefficient::MagnusMoment)
                .is_empty()
        );
        let (coefficient, min, max, reason) =
            withheld(long.coefficient_table(Spin73Coefficient::MagnusMoment, cubic));
        assert_eq!(coefficient, "the Magnus moment coefficient");
        assert_eq!((min, max), (0.01, 5.0));
        assert!(reason.contains("6 calibres"), "{reason}");
        let (_, min, max, _) = withheld(long.coefficient_table_between(
            Spin73Coefficient::MagnusMoment,
            2.0,
            5.0,
            cubic,
        ));
        assert_eq!((min, max), (0.01, 5.0));
        // The other coefficients are not affected.
        for c in [
            Spin73Coefficient::SpinDamping,
            Spin73Coefficient::MagnusForce,
            Spin73Coefficient::PitchDamping,
        ] {
            assert!(long.coefficient_table(c, cubic).is_ok());
            assert_eq!(long.available_mach_ranges(c), [(0.01, 5.0)]);
        }
    }
}

#[test]
fn boattail_pitch_damping_is_withheld_from_mach_1_1_to_2_5() {
    let cubic = Interpolation::MonotoneCubic;
    // Square base: all 17 Mach numbers, also with the centre of gravity at
    // exactly 3 calibres.
    for cg in [3.0, 2.7] {
        let square = estimate(5.0, 2.5, 0.0, cg);
        assert!(square.nodes().iter().all(|n| n.pitch_damping.is_some()));
        assert!(
            square
                .coefficient_table(Spin73Coefficient::PitchDamping, cubic)
                .is_ok()
        );
    }
    // Boattail: nodes 8 to 14 withheld, whatever the centre of gravity
    // (also at exactly 3 calibres, where the missing constant would be
    // multiplied by zero).
    for cg in [3.0, 2.7] {
        let boattail = estimate(5.0, 2.5, 0.5, cg);
        for (index, n) in boattail.nodes().iter().enumerate() {
            let node = index + 1;
            assert_eq!(
                n.pitch_damping.is_none(),
                (8..=14).contains(&node),
                "node {node}"
            );
        }
        assert_eq!(
            boattail.available_mach_ranges(Spin73Coefficient::PitchDamping),
            [(0.01, 1.05), (3.0, 5.0)]
        );
        let (coefficient, min, max, reason) =
            withheld(boattail.coefficient_table(Spin73Coefficient::PitchDamping, cubic));
        assert_eq!(coefficient, "the pitch damping moment coefficient");
        assert_eq!((min, max), (1.1, 2.5));
        assert!(reason.contains("boattail"), "{reason}");

        // The two runs build.
        let low = boattail
            .coefficient_table_between(Spin73Coefficient::PitchDamping, 0.01, 1.05, cubic)
            .unwrap();
        assert_eq!(low.mach_range(), (0.01, 1.05));
        assert_eq!(low.points().count(), 7);
        let high = boattail
            .coefficient_table_between(Spin73Coefficient::PitchDamping, 3.0, 5.0, cubic)
            .unwrap();
        assert_eq!(high.mach_range(), (3.0, 5.0));
        assert_eq!(high.points().count(), 3);
        // An interval reaching into the gap is refused.
        let (_, min, max, _) = withheld(boattail.coefficient_table_between(
            Spin73Coefficient::PitchDamping,
            0.9,
            1.2,
            cubic,
        ));
        assert_eq!((min, max), (1.1, 2.5));
        // So is one holding fewer than two Mach numbers of the grid.
        for (a, b) in [(3.0, 3.9), (4.1, 4.9), (0.0, 0.005)] {
            assert!(matches!(
                boattail.coefficient_table_between(Spin73Coefficient::PitchDamping, a, b, cubic),
                Err(Error::InvalidParameter { .. })
            ));
        }
        // And a reversed or non-finite interval.
        for (a, b) in [(5.0, 3.0), (f64::NAN, 5.0), (3.0, f64::INFINITY)] {
            assert!(matches!(
                boattail.coefficient_table_between(Spin73Coefficient::PitchDamping, a, b, cubic),
                Err(Error::InvalidParameter { .. })
            ));
        }
    }
}

#[test]
fn withheld_error_message_names_coefficient_interval_and_cause() {
    let boattail = estimate(5.0, 2.5, 0.5, 3.0);
    let error = boattail
        .coefficient_table(Spin73Coefficient::PitchDamping, Interpolation::Linear)
        .unwrap_err();
    let message = error.to_string();
    assert!(
        message.starts_with(
            "the SPIN-73 estimate of the pitch damping moment coefficient is not available from Mach 1.1 to Mach 2.5: "
        ),
        "{message}"
    );
}

#[test]
fn tables_hold_the_node_values_and_do_not_extrapolate() {
    let e = case(TABLE_8);
    for interpolation in [Interpolation::Linear, Interpolation::MonotoneCubic] {
        let table = e
            .coefficient_table(Spin73Coefficient::SpinDamping, interpolation)
            .unwrap();
        assert_eq!(table.interpolation(), interpolation);
        assert_eq!(table.mach_range(), (0.01, 5.0));
        for (n, (mach, value)) in e.nodes().iter().zip(table.points()) {
            assert_eq!(mach, n.mach);
            assert_eq!(value, n.spin_damping);
            assert_eq!(table.coefficient(mach).unwrap(), n.spin_damping);
        }
        assert!(matches!(
            table.coefficient(0.005),
            Err(Error::MachOutOfRange { .. })
        ));
        assert!(matches!(
            table.coefficient(5.01),
            Err(Error::MachOutOfRange { .. })
        ));
    }
    let force = e
        .coefficient_table(Spin73Coefficient::MagnusForce, Interpolation::Linear)
        .unwrap();
    let moment = e
        .coefficient_table(Spin73Coefficient::MagnusMoment, Interpolation::Linear)
        .unwrap();
    for (n, ((_, f), (_, m))) in e.nodes().iter().zip(force.points().zip(moment.points())) {
        assert_eq!(f, n.magnus_force);
        assert_eq!(Some(m), n.magnus_moment);
    }
    // A sub-range holds exactly the nodes inside it.
    let part = e
        .coefficient_table_between(
            Spin73Coefficient::MagnusForce,
            0.85,
            1.2,
            Interpolation::Linear,
        )
        .unwrap();
    let mach: Vec<f64> = part.points().map(|(m, _)| m).collect();
    assert_eq!(mach, [0.9, 0.95, 1.0, 1.05, 1.1, 1.2]);
}

/// A table never interpolates across Mach numbers where the coefficient is
/// not provided, and is never extrapolated.
#[test]
fn tables_do_not_bridge_withheld_mach_numbers_or_extrapolate() {
    let boattail = estimate(5.0, 2.5, 0.5, 3.0);
    let pitch = Spin73Coefficient::PitchDamping;
    for interpolation in [Interpolation::Linear, Interpolation::MonotoneCubic] {
        // No table over all Mach numbers, nor over any interval that holds
        // a Mach number from 1.1 to 2.5 of the grid.
        assert!(matches!(
            boattail.coefficient_table(pitch, interpolation),
            Err(Error::Spin73CoefficientWithheld { .. })
        ));
        for (a, b) in [
            (0.01, 5.0),
            (1.05, 3.0),
            (1.0, 1.1),
            (2.5, 3.0),
            (0.0, 10.0),
        ] {
            assert!(
                matches!(
                    boattail.coefficient_table_between(pitch, a, b, interpolation),
                    Err(Error::Spin73CoefficientWithheld {
                        min: 1.1,
                        max: 2.5,
                        ..
                    })
                ),
                "{a} to {b}"
            );
        }
        // The two tables on either side end at Mach 1.05 and start at
        // Mach 3: neither answers in between.
        let low = boattail
            .coefficient_table_between(pitch, 0.01, 1.05, interpolation)
            .unwrap();
        let high = boattail
            .coefficient_table_between(pitch, 3.0, 5.0, interpolation)
            .unwrap();
        assert!(low.coefficient(1.05).is_ok());
        assert!(high.coefficient(3.0).is_ok());
        for mach in [1.050_001, 1.1, 1.75, 2.5, 2.999_999] {
            for table in [&low, &high] {
                assert!(
                    matches!(table.coefficient(mach), Err(Error::MachOutOfRange { .. })),
                    "Mach {mach}"
                );
            }
        }
        // Below Mach 0.01 and above Mach 5 nothing answers, for a full
        // table as for these two.
        let full = boattail
            .coefficient_table(Spin73Coefficient::MagnusMoment, interpolation)
            .unwrap();
        assert!(full.coefficient(0.01).is_ok());
        assert!(full.coefficient(5.0).is_ok());
        for mach in [0.0, 0.009_999, 5.000_001, 6.0] {
            for table in [&full, &low, &high] {
                assert!(
                    matches!(table.coefficient(mach), Err(Error::MachOutOfRange { .. })),
                    "Mach {mach}"
                );
            }
        }
        // A wider interval does not widen the table.
        let wide = boattail
            .coefficient_table_between(pitch, 2.6, 9.0, interpolation)
            .unwrap();
        assert_eq!(wide.mach_range(), (3.0, 5.0));
    }
}

// ---------------------------------------------------------------------
// Applying the estimate to spin properties.
// ---------------------------------------------------------------------

fn bare_spin_properties() -> SpinProperties {
    SpinProperties::new(
        Mass::from_kilograms(15.0),
        Length::from_millimeters(105.0),
        MomentOfInertia::from_kilogram_square_meters(0.023),
        MomentOfInertia::from_kilogram_square_meters(0.23),
        Twist::right_hand(Length::from_meters(1.9)).unwrap(),
    )
    .unwrap()
}

#[test]
fn apply_to_sets_only_the_named_tables() {
    let linear = Interpolation::Linear;
    let marker = CoefficientTable::new(&[(0.0, 1.25), (5.0, 1.5)]).unwrap();
    let before = bare_spin_properties()
        .with_overturning_moment(marker.clone())
        .with_lift_force(marker.clone())
        .with_magnus_moment(marker.clone())
        .with_pitch_damping_force(marker.clone());
    let e = case(TABLE_8);
    let after = e
        .apply_to(
            before.clone(),
            &[
                Spin73Coefficient::SpinDamping,
                Spin73Coefficient::MagnusForce,
            ],
            linear,
        )
        .unwrap();
    assert_eq!(
        after.spin_damping(),
        Some(
            &e.coefficient_table(Spin73Coefficient::SpinDamping, linear)
                .unwrap()
        )
    );
    assert_eq!(
        after.magnus_force(),
        Some(
            &e.coefficient_table(Spin73Coefficient::MagnusForce, linear)
                .unwrap()
        )
    );
    // Everything else is as it was, including a Magnus moment table the
    // caller had set and did not name.
    assert_eq!(after.mass(), before.mass());
    assert_eq!(after.diameter(), before.diameter());
    assert_eq!(
        after.axial_moment_of_inertia(),
        before.axial_moment_of_inertia()
    );
    assert_eq!(
        after.transverse_moment_of_inertia(),
        before.transverse_moment_of_inertia()
    );
    assert_eq!(after.twist(), before.twist());
    assert_eq!(after.overturning_moment(), Some(&marker));
    assert_eq!(after.lift_force(), Some(&marker));
    assert_eq!(after.magnus_moment(), Some(&marker));
    assert_eq!(after.pitch_damping_force(), Some(&marker));
    assert_eq!(after.pitch_damping(), None);
    assert_eq!(after.yaw_drag(), None);
    assert_eq!(after.overturning_moment_yaw_term(), None);
    assert_eq!(after.yaw_dependent_magnus_moment(), None);
    // Undoing the two named tables gives back the original exactly.
    assert_eq!(
        before
            .clone()
            .with_spin_damping(after.spin_damping().unwrap().clone())
            .with_magnus_force(after.magnus_force().unwrap().clone()),
        after
    );

    // Naming a table replaces one the caller had set.
    let replaced = e
        .apply_to(before.clone(), &[Spin73Coefficient::MagnusMoment], linear)
        .unwrap();
    assert_eq!(
        replaced.magnus_moment(),
        Some(
            &e.coefficient_table(Spin73Coefficient::MagnusMoment, linear)
                .unwrap()
        )
    );
    assert_eq!(replaced.spin_damping(), None);
}

#[test]
fn apply_to_fails_as_a_whole_and_refuses_an_empty_list() {
    let linear = Interpolation::Linear;
    // Table 8 has a boattail: its pitch damping is withheld at some nodes.
    let e = case(TABLE_8);
    let result = e.apply_to(
        bare_spin_properties(),
        &[
            Spin73Coefficient::SpinDamping,
            Spin73Coefficient::PitchDamping,
        ],
        linear,
    );
    assert!(matches!(
        result,
        Err(Error::Spin73CoefficientWithheld {
            min: 1.1,
            max: 2.5,
            ..
        })
    ));
    assert!(matches!(
        e.apply_to(bare_spin_properties(), &[], linear),
        Err(Error::InvalidParameter { .. })
    ));
    // All four at once for a short square-based body.
    let all = estimate(5.0, 2.5, 0.0, 3.0)
        .apply_to(
            bare_spin_properties(),
            &[
                Spin73Coefficient::SpinDamping,
                Spin73Coefficient::MagnusForce,
                Spin73Coefficient::MagnusMoment,
                Spin73Coefficient::PitchDamping,
            ],
            linear,
        )
        .unwrap();
    assert!(all.spin_damping().is_some());
    assert!(all.magnus_force().is_some());
    assert!(all.magnus_moment().is_some());
    assert!(all.pitch_damping().is_some());
    assert!(all.overturning_moment().is_none());
    assert!(all.lift_force().is_none());
}

// ---------------------------------------------------------------------
// Conversion from the drag estimator's geometry and mass properties.
// ---------------------------------------------------------------------

#[test]
fn from_geometry_takes_the_center_of_gravity_of_the_mass_properties() {
    // A homogeneous cone of length 2 calibres on a cylinder of length 3
    // calibres. Volumes (in units of π r² × calibre): cone 2/3 with its
    // centroid at 3/4 × 2 = 1.5 calibres from the tip; cylinder 3 with its
    // centroid at 2 + 1.5 = 3.5. Centre of gravity from the tip:
    // (2/3 × 1.5 + 3 × 3.5)/(2/3 + 3) = 11.5/(11/3) = 34.5/11 calibres.
    let diameter = Length::from_millimeters(30.0);
    let shape = ProjectileGeometry::new(diameter, 5.0, 2.0, 0.0, BoundaryLayer::TurbulentTurbulent)
        .unwrap();
    let properties = Body::new(
        Profile::from_geometry(&shape).unwrap(),
        Density::from_kilograms_per_cubic_meter(7800.0),
    )
    .unwrap()
    .mass_properties();
    let g = Spin73Geometry::from_geometry(&shape, &properties).unwrap();
    assert_eq!(g.reference_diameter(), diameter);
    assert_eq!(g.total_length(), 5.0);
    assert_eq!(g.nose_length(), 2.0);
    assert_eq!(g.boattail_length(), 0.0);
    assert!((g.center_of_gravity() - 34.5 / 11.0).abs() < 1e-12);

    // A boattail keeps its length; its base diameter is not used.
    let boattailed = shape.with_boattail(0.6, 0.8).unwrap();
    let properties = Body::new(
        Profile::from_geometry(&boattailed).unwrap(),
        Density::from_kilograms_per_cubic_meter(7800.0),
    )
    .unwrap()
    .mass_properties();
    let g = Spin73Geometry::from_geometry(&boattailed, &properties).unwrap();
    assert_eq!(g.boattail_length(), 0.6);
    assert!(g.center_of_gravity() < 34.5 / 11.0);

    // A flare (base wider than the body) cannot be described.
    let flared = shape.with_boattail(0.6, 1.2).unwrap();
    assert!(matches!(
        Spin73Geometry::from_geometry(&flared, &properties),
        Err(Error::InvalidParameter {
            parameter: "base diameter",
            ..
        })
    ));
    // Anything the constructor refuses is refused here too: a nose shorter
    // than 1.2 calibres.
    let blunt = ProjectileGeometry::new(diameter, 5.0, 1.0, 0.0, BoundaryLayer::TurbulentTurbulent)
        .unwrap();
    assert!(matches!(
        Spin73Geometry::from_geometry(&blunt, &properties),
        Err(Error::InvalidParameter {
            parameter: "nose length",
            ..
        })
    ));
}

#[test]
fn meplat_and_band_diameters_are_checked_against_the_report_limits() {
    // Report, Figure 1 (printed p. 27): meplat diameter up to 0.35 calibre,
    // band diameter 1.0 to 1.06 calibres. Report, p. 19: the comparison
    // cases reach a meplat of 0.26 and a band of 1.05.
    let g = new(5.0, 2.0, 3.0).unwrap();
    assert_eq!(g.meplat_diameter(), None);
    assert_eq!(g.band_diameter(), None);
    assert!(estimate_coefficients(&g).warnings().is_empty());

    for ok in [0.0, 0.26, 0.35] {
        assert_eq!(
            g.with_meplat_diameter(ok).unwrap().meplat_diameter(),
            Some(ok)
        );
    }
    for bad in [-0.001, 0.350_001, 1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            invalid_parameter(g.with_meplat_diameter(bad)),
            "meplat diameter"
        );
    }
    for ok in [1.0, 1.05, 1.06] {
        assert_eq!(g.with_band_diameter(ok).unwrap().band_diameter(), Some(ok));
    }
    for bad in [0.999_999, 1.060_001, 2.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            invalid_parameter(g.with_band_diameter(bad)),
            "band diameter"
        );
    }
    let message = g.with_meplat_diameter(0.4).unwrap_err().to_string();
    assert!(message.contains("0.35"), "{message}");
    let message = g.with_band_diameter(1.1).unwrap_err().to_string();
    assert!(message.contains("1.06"), "{message}");

    // Warnings beyond the comparison cases, on each side of the bound.
    let warned = |g: Spin73Geometry| estimate_coefficients(&g).warnings().to_vec();
    assert!(warned(g.with_meplat_diameter(0.26).unwrap()).is_empty());
    assert_eq!(
        warned(g.with_meplat_diameter(0.261).unwrap()),
        [Spin73Warning::MeplatOutsideComparisons]
    );
    assert!(warned(g.with_band_diameter(1.05).unwrap()).is_empty());
    assert_eq!(
        warned(g.with_band_diameter(1.051).unwrap()),
        [Spin73Warning::BandOutsideComparisons]
    );
    let both = g
        .with_meplat_diameter(0.3)
        .unwrap()
        .with_band_diameter(1.06)
        .unwrap();
    assert_eq!(
        warned(both),
        [
            Spin73Warning::MeplatOutsideComparisons,
            Spin73Warning::BandOutsideComparisons
        ]
    );
    // They change no coefficient.
    assert_eq!(
        estimate_coefficients(&both).nodes(),
        estimate_coefficients(&g).nodes()
    );
}

#[test]
fn from_geometry_carries_and_checks_the_meplat_and_band_diameters() {
    let diameter = Length::from_millimeters(30.0);
    let shape = ProjectileGeometry::new(diameter, 5.0, 2.0, 0.0, BoundaryLayer::TurbulentTurbulent)
        .unwrap();
    let properties = Body::new(
        Profile::from_geometry(&shape).unwrap(),
        Density::from_kilograms_per_cubic_meter(7800.0),
    )
    .unwrap()
    .mass_properties();
    // The same mass properties are passed throughout: only the checks on
    // the meplat and band are under test.
    let from = |shape: &ProjectileGeometry| Spin73Geometry::from_geometry(shape, &properties);

    // The drag estimator's defaults: no meplat, no band.
    let plain = from(&shape).unwrap();
    assert_eq!(plain.meplat_diameter(), Some(0.0));
    assert_eq!(plain.band_diameter(), Some(1.0));
    assert!(estimate_coefficients(&plain).warnings().is_empty());

    // Inside the comparison spans, on their bounds.
    let inside = shape
        .with_meplat_diameter(0.26)
        .unwrap()
        .with_band_diameter(1.05)
        .unwrap();
    let g = from(&inside).unwrap();
    assert_eq!(g.meplat_diameter(), Some(0.26));
    assert_eq!(g.band_diameter(), Some(1.05));
    assert!(estimate_coefficients(&g).warnings().is_empty());

    // Beyond the comparison spans, inside the limits of Figure 1: warned.
    let beyond = shape
        .with_meplat_diameter(0.35)
        .unwrap()
        .with_band_diameter(1.06)
        .unwrap();
    assert_eq!(
        estimate_coefficients(&from(&beyond).unwrap()).warnings(),
        [
            Spin73Warning::MeplatOutsideComparisons,
            Spin73Warning::BandOutsideComparisons
        ]
    );

    // Beyond the limits of Figure 1: refused.
    let wide_meplat = shape.with_meplat_diameter(0.36).unwrap();
    assert!(matches!(
        from(&wide_meplat),
        Err(Error::InvalidParameter {
            parameter: "meplat diameter",
            ..
        })
    ));
    let wide_band = shape.with_band_diameter(1.07).unwrap();
    assert!(matches!(
        from(&wide_band),
        Err(Error::InvalidParameter {
            parameter: "band diameter",
            ..
        })
    ));
}

// ---------------------------------------------------------------------
// Comparison-range warnings.
// ---------------------------------------------------------------------

fn warnings(diameter_mm: f64, vl: f64, vn: f64, vb: f64) -> Vec<Spin73Warning> {
    let g = Spin73Geometry::new(Length::from_millimeters(diameter_mm), vl, vn, vl / 2.0)
        .unwrap()
        .with_boattail(vb)
        .unwrap();
    let e = estimate_coefficients(&g);
    assert_eq!(e.within_comparison_ranges(), e.warnings().is_empty());
    e.warnings().to_vec()
}

#[test]
fn warnings_mark_geometries_outside_the_report_comparison_cases() {
    // Inside every span, on each bound: 20 mm and 175 mm; total length 3.8;
    // nose length 1.6; boattail 1.0 (report, p. 19 and the titles of
    // Tables 2 to 15).
    assert!(warnings(20.0, 3.8, 1.6, 1.0).is_empty());
    assert!(warnings(175.0, 10.0, 5.5, 0.0).is_empty());
    assert_eq!(
        warnings(19.999, 5.0, 2.0, 0.5),
        [Spin73Warning::CaliberOutsideComparisons]
    );
    assert_eq!(
        warnings(175.001, 5.0, 2.0, 0.5),
        [Spin73Warning::CaliberOutsideComparisons]
    );
    assert_eq!(
        warnings(105.0, 3.799, 2.0, 0.5),
        [Spin73Warning::LengthOutsideComparisons]
    );
    assert_eq!(
        warnings(105.0, 5.0, 1.599, 0.5),
        [Spin73Warning::NoseOutsideComparisons]
    );
    assert_eq!(
        warnings(105.0, 5.0, 2.0, 1.001),
        [Spin73Warning::BoattailOutsideComparisons]
    );
    // A rifle bullet: flagged, and still estimated.
    let g = Spin73Geometry::new(Length::from_millimeters(7.62), 4.0, 2.2, 2.4)
        .unwrap()
        .with_boattail(0.5)
        .unwrap();
    let e = estimate_coefficients(&g);
    assert_eq!(e.warnings(), [Spin73Warning::CaliberOutsideComparisons]);
    assert!(!e.within_comparison_ranges());
    assert!(e.nodes().iter().all(|n| n.spin_damping.is_finite()));
    // All four at once, in a fixed order.
    assert_eq!(
        warnings(7.62, 3.0, 1.3, 1.5),
        [
            Spin73Warning::CaliberOutsideComparisons,
            Spin73Warning::LengthOutsideComparisons,
            Spin73Warning::NoseOutsideComparisons,
            Spin73Warning::BoattailOutsideComparisons,
        ]
    );
}

// ---------------------------------------------------------------------
// Probable errors.
// ---------------------------------------------------------------------

#[test]
fn probable_errors_are_the_cells_of_table_1() {
    // Report, Table 1 (printed p. 28): probable error (number of data
    // points), in the report's normalisation. Damping moment coefficient:
    // 3.0 (78) at Mach 0.80 and 1.05, 3.0 (63) at 1.50 and 2.00. Magnus
    // moment coefficient: 0.18 (72) at 0.80, 0.16 (72) at 0.95 and 1.10,
    // 0.12 (59) at 1.20, 1.50, 2.00 and 2.50.
    let pitch: Vec<(f64, f64, u32)> = PITCH_DAMPING_PROBABLE_ERRORS
        .iter()
        .map(|p| (p.mach, p.probable_error, p.data_points))
        .collect();
    assert_eq!(
        pitch,
        [
            (0.8, 3.0, 78),
            (1.05, 3.0, 78),
            (1.5, 3.0, 63),
            (2.0, 3.0, 63)
        ]
    );
    let magnus: Vec<(f64, f64, u32)> = MAGNUS_MOMENT_PROBABLE_ERRORS
        .iter()
        .map(|p| (p.mach, p.probable_error, p.data_points))
        .collect();
    assert_eq!(
        magnus,
        [
            (0.8, 0.18, 72),
            (0.95, 0.16, 72),
            (1.1, 0.16, 72),
            (1.2, 0.12, 59),
            (1.5, 0.12, 59),
            (2.0, 0.12, 59),
            (2.5, 0.12, 59)
        ]
    );
    for p in PITCH_DAMPING_PROBABLE_ERRORS
        .iter()
        .chain(&MAGNUS_MOMENT_PROBABLE_ERRORS)
    {
        assert_eq!(p.in_library_convention(), p.probable_error / 2.0);
    }
    assert_eq!(
        PITCH_DAMPING_PROBABLE_ERRORS[0].in_library_convention(),
        1.5
    );
    assert_eq!(
        MAGNUS_MOMENT_PROBABLE_ERRORS[0].in_library_convention(),
        0.09
    );
}

// ---------------------------------------------------------------------
// Properties that the method's statements imply, on random geometries.
// ---------------------------------------------------------------------

/// A uniform deviate in [0, 1).
fn unit(rng: &mut ChaCha20Rng) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let value = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
    value
}

fn between(rng: &mut ChaCha20Rng, low: f64, high: f64) -> f64 {
    low + (high - low) * unit(rng)
}

/// A random valid geometry: (total length, nose length, boattail length,
/// centre of gravity).
fn random_inputs(rng: &mut ChaCha20Rng) -> (f64, f64, f64, f64) {
    let vl = between(rng, 2.5, 10.0);
    let vn = between(rng, 1.2, vl.min(5.5));
    let vb = if unit(rng) < 0.3 {
        0.0
    } else {
        between(rng, 0.0, (vl - vn).min(2.0))
    };
    let cg = between(rng, 0.05 * vl, 0.95 * vl);
    (vl, vn, vb, cg)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs()) + 1e-12
}

const SAMPLES: usize = 2000;

#[test]
fn property_spin_damping_is_proportional_to_total_length_only() {
    let mut rng = ChaCha20Rng::seed_from_u64(73);
    for _ in 0..SAMPLES {
        let (vl, vn, vb, cg) = random_inputs(&mut rng);
        let a = estimate(vl, vn, vb, cg);
        // Another body of total length k × vl, with other proportions.
        let vl2 = between(&mut rng, vn + vb, 10.0).max(2.5);
        let cg2 = between(&mut rng, 0.05 * vl2, 0.95 * vl2);
        let b = estimate(vl2, vn, 0.0, cg2);
        for (x, y) in a.nodes().iter().zip(b.nodes()) {
            assert!(close(x.spin_damping * vl2, y.spin_damping * vl));
        }
        // Not a function of nose, boattail or centre of gravity.
        let c = estimate(vl, 1.2_f64.max(vn * 0.9), 0.0, 0.5 * vl);
        for (x, y) in a.nodes().iter().zip(c.nodes()) {
            assert_eq!(x.spin_damping, y.spin_damping);
        }
    }
}

#[test]
fn property_magnus_force_is_linear_in_total_and_boattail_length() {
    let mut rng = ChaCha20Rng::seed_from_u64(74);
    for _ in 0..SAMPLES {
        let (vl, vn, vb, cg) = random_inputs(&mut rng);
        let a = estimate(vl, vn, vb, cg);
        let square = estimate(vl, vn, 0.0, cg);
        // Independent of nose length and centre of gravity.
        let other = estimate(vl, between(&mut rng, 1.2, (vl - vb).min(5.5)), vb, 0.4 * vl);
        // Two more total lengths at the same boattail.
        let low = (vn + vb).max(2.5);
        let vl1 = between(&mut rng, low, 10.0);
        let vl2 = between(&mut rng, low, 10.0);
        let b1 = estimate(vl1, vn, vb, 0.5 * vl1);
        let b2 = estimate(vl2, vn, vb, 0.5 * vl2);
        for (index, x) in a.nodes().iter().enumerate() {
            assert!(x.magnus_force.is_finite() && x.magnus_force < 0.0);
            assert_eq!(x.magnus_force, other.nodes()[index].magnus_force);
            // The boattail adds −0.1 × its length in the report's
            // normalisation, −0.05 × its length in the library's.
            assert!(close(
                x.magnus_force - square.nodes()[index].magnus_force,
                -0.05 * vb
            ));
            // Slope in total length: a constant of the Mach number alone
            // (the same for every geometry of this run and the next).
            let slope_1 = (b1.nodes()[index].magnus_force - x.magnus_force) * (vl2 - vl);
            let slope_2 = (b2.nodes()[index].magnus_force - x.magnus_force) * (vl1 - vl);
            assert!(
                (slope_1 - slope_2).abs() <= 1e-12 * (1.0 + slope_1.abs()),
                "{slope_1} {slope_2}"
            );
        }
    }
}

#[test]
fn property_magnus_moment_is_force_times_arm() {
    let mut rng = ChaCha20Rng::seed_from_u64(75);
    for _ in 0..SAMPLES {
        // A body of at most 6 calibres.
        let vl = between(&mut rng, 2.5, 6.0);
        let vn = between(&mut rng, 1.2, vl.min(5.5));
        let vb = between(&mut rng, 0.0, (vl - vn).min(2.0));
        let cg = between(&mut rng, 0.05 * vl, 0.95 * vl);
        let cg2 = between(&mut rng, 0.05 * vl, 0.95 * vl);
        let a = estimate(vl, vn, vb, cg);
        let b = estimate(vl, vn, vb, cg2);
        for (x, y) in a.nodes().iter().zip(b.nodes()) {
            let center = x.magnus_center_of_pressure.unwrap();
            // The centre of pressure does not depend on the centre of
            // gravity.
            assert_eq!(Some(center), y.magnus_center_of_pressure);
            // M(CG₂) − M(CG₁) = (CG₂ − CG₁) × force.
            assert!(close(
                y.magnus_moment.unwrap() - x.magnus_moment.unwrap(),
                (cg2 - cg) * x.magnus_force
            ));
            // M = (CG − centre of pressure) × force.
            assert!(close(
                x.magnus_moment.unwrap(),
                (cg - center) * x.magnus_force
            ));
            // Zero with the centre of gravity at the centre of pressure
            // (when that lies inside the body).
            if center > 0.0 && center < vl {
                let at = estimate(vl, vn, vb, center);
                let node = at.nodes().iter().find(|n| n.mach == x.mach).unwrap();
                assert!(node.magnus_moment.unwrap().abs() <= 1e-12);
            }
        }
    }
}

#[test]
fn property_square_base_center_of_pressure_moves_with_the_lengths() {
    let mut rng = ChaCha20Rng::seed_from_u64(76);
    for _ in 0..SAMPLES {
        let vn = between(&mut rng, 1.2, 5.5);
        let low = vn.max(2.5);
        let vl = between(&mut rng, low, 6.0);
        let vl2 = between(&mut rng, low, 6.0);
        let vn2 = between(&mut rng, 1.2, vl.min(5.5));
        let a = estimate(vl, vn, 0.0, 0.5 * vl);
        let longer = estimate(vl2, vn, 0.0, 0.5 * vl2);
        let nose = estimate(vl, vn2, 0.0, 0.5 * vl);
        for index in 0..17 {
            let c = a.nodes()[index].magnus_center_of_pressure.unwrap();
            // 0.55 per calibre of total length at a fixed nose length.
            assert!(close(
                longer.nodes()[index].magnus_center_of_pressure.unwrap() - c,
                0.55 * (vl2 - vl)
            ));
            // 0.8 − 0.55 = 0.25 per calibre of nose length at a fixed total
            // length.
            assert!(close(
                nose.nodes()[index].magnus_center_of_pressure.unwrap() - c,
                0.25 * (vn2 - vn)
            ));
        }
    }
}

#[test]
fn property_pitch_damping_is_linear_in_center_of_gravity_and_boattail() {
    let mut rng = ChaCha20Rng::seed_from_u64(77);
    for _ in 0..SAMPLES {
        let (vl, vn, vb, _) = random_inputs(&mut rng);
        // Three equally spaced centres of gravity.
        let cg = between(&mut rng, 0.2 * vl, 0.8 * vl);
        let step = between(&mut rng, 0.01, 0.15) * vl;
        let e = [
            estimate(vl, vn, vb, cg - step),
            estimate(vl, vn, vb, cg),
            estimate(vl, vn, vb, cg + step),
        ];
        for index in 0..17 {
            let values: Vec<Option<f64>> =
                e.iter().map(|x| x.nodes()[index].pitch_damping).collect();
            if let [Some(a), Some(b), Some(c)] = values[..] {
                let scale = a.abs().max(b.abs()).max(c.abs());
                assert!((a - 2.0 * b + c).abs() <= 1e-12 * scale + 1e-12);
            } else {
                assert!(values.iter().all(Option::is_none));
            }
        }
        // Three equally spaced boattail lengths (all positive, so that the
        // same nodes are offered).
        let room = (vl - vn).min(2.0);
        if room > 0.3 {
            let base = between(&mut rng, 0.05, room / 3.0);
            let e = [
                estimate(vl, vn, base, cg),
                estimate(vl, vn, 2.0 * base, cg),
                estimate(vl, vn, 3.0 * base, cg),
            ];
            for index in 0..17 {
                let values: Vec<Option<f64>> =
                    e.iter().map(|x| x.nodes()[index].pitch_damping).collect();
                if let [Some(a), Some(b), Some(c)] = values[..] {
                    let scale = a.abs().max(b.abs()).max(c.abs());
                    assert!((a - 2.0 * b + c).abs() <= 1e-12 * scale + 1e-12);
                } else {
                    assert!(values.iter().all(Option::is_none));
                    assert!((7..14).contains(&index));
                }
            }
        }
    }
}

#[test]
fn property_values_are_continuous_at_six_calibres() {
    // Pitch damping has a long-body term that starts at 6 calibres with a
    // value of zero; spin damping and Magnus force have none.
    let mut rng = ChaCha20Rng::seed_from_u64(78);
    for _ in 0..SAMPLES {
        let vn = between(&mut rng, 1.2, 5.5);
        let vb = between(&mut rng, 0.0, (6.0 - vn).min(2.0));
        let cg = between(&mut rng, 0.5, 5.5);
        let at = estimate(6.0, vn, vb, cg);
        let above = estimate(6.0 + 1e-9, vn, vb, cg);
        for (x, y) in at.nodes().iter().zip(above.nodes()) {
            assert!((x.spin_damping - y.spin_damping).abs() < 1e-6);
            assert!((x.magnus_force - y.magnus_force).abs() < 1e-6);
            assert_eq!(x.pitch_damping.is_some(), y.pitch_damping.is_some());
            if let (Some(p), Some(q)) = (x.pitch_damping, y.pitch_damping) {
                assert!((p - q).abs() < 1e-6);
            }
        }
    }
}

// ---------------------------------------------------------------------
// Sweep of the whole valid box.
// ---------------------------------------------------------------------

#[test]
fn sweep_gives_finite_values_and_absences_exactly_where_stated() {
    let linear = Interpolation::Linear;
    let steps = |low: f64, high: f64, count: u32| -> Vec<f64> {
        (0..=count)
            .map(|i| {
                if i == count {
                    high
                } else {
                    low + (high - low) * f64::from(i) / f64::from(count)
                }
            })
            .collect()
    };
    let mut count = 0_u32;
    for &vl in &steps(2.5, 10.0, 15) {
        for &vn in &steps(1.2, 5.5, 8) {
            if vn > vl {
                continue;
            }
            for &vb in &steps(0.0, 2.0, 8) {
                if vn + vb > vl {
                    continue;
                }
                for fraction in [1e-6, 0.25, 0.5, 0.75, 1.0 - 1e-6] {
                    let cg = fraction * vl;
                    let e = estimate(vl, vn, vb, cg);
                    assert_eq!(e.nodes().len(), 17);
                    for (index, n) in e.nodes().iter().enumerate() {
                        let node = index + 1;
                        assert!(n.spin_damping.is_finite() && n.spin_damping < 0.0);
                        assert!(n.magnus_force.is_finite() && n.magnus_force < 0.0);
                        let magnus_offered = vl <= 6.0;
                        assert_eq!(n.magnus_moment.is_some(), magnus_offered);
                        assert_eq!(n.magnus_center_of_pressure.is_some(), magnus_offered);
                        let pitch_offered = vb == 0.0 || !(8..=14).contains(&node);
                        assert_eq!(n.pitch_damping.is_some(), pitch_offered);
                        for value in [
                            n.magnus_moment,
                            n.magnus_center_of_pressure,
                            n.pitch_damping,
                        ]
                        .into_iter()
                        .flatten()
                        {
                            assert!(value.is_finite());
                        }
                    }
                    for c in [
                        Spin73Coefficient::SpinDamping,
                        Spin73Coefficient::MagnusForce,
                        Spin73Coefficient::MagnusMoment,
                        Spin73Coefficient::PitchDamping,
                    ] {
                        let full = e.coefficient_table(c, linear);
                        let ranges = e.available_mach_ranges(c);
                        assert_eq!(full.is_ok(), ranges == [(0.01, 5.0)]);
                        for (low, high) in ranges {
                            assert!(e.coefficient_table_between(c, low, high, linear).is_ok());
                        }
                    }
                    count += 1;
                }
            }
        }
    }
    assert!(count > 3000, "{count}");
}

// ---------------------------------------------------------------------
// Probable errors as uncertainties of a coefficient table.
// ---------------------------------------------------------------------

#[test]
fn probable_errors_become_absolute_normal_uncertainties_at_the_table_1_mach_numbers() {
    use openballistics::estimation::spin73::{
        magnus_moment_uncertainty, pitch_damping_uncertainty,
    };
    use openballistics::stability::CoefficientKind;
    use openballistics::uncertainty::{CoefficientScale, Deviate, MachCorrelation};

    // The cells of Table 1 (printed p. 28) as in the test above, halved
    // for this library's normalisation (per pd/V, qd/V) and divided by the
    // upper quartile of the standard normal distribution,
    // 0.674 489 750 196 081 7 (established in tests/statistics.rs): the
    // standard deviation of a normal error with that probable error.
    const QUARTILE: f64 = 0.674_489_750_196_081_7;
    let pitch = [(0.8, 3.0), (1.05, 3.0), (1.5, 3.0), (2.0, 3.0)];
    let magnus = [
        (0.8, 0.18),
        (0.95, 0.16),
        (1.1, 0.16),
        (1.2, 0.12),
        (1.5, 0.12),
        (2.0, 0.12),
        (2.5, 0.12),
    ];
    for across_mach in [MachCorrelation::Full, MachCorrelation::Independent] {
        let cases: [(_, &[(f64, f64)]); 2] = [
            (pitch_damping_uncertainty(across_mach).unwrap(), &pitch),
            (magnus_moment_uncertainty(across_mach).unwrap(), &magnus),
        ];
        for (uncertainty, cells) in cases {
            assert_eq!(uncertainty.scale(), CoefficientScale::Absolute);
            assert_eq!(uncertainty.deviate(), Deviate::Normal);
            assert_eq!(uncertainty.across_mach(), across_mach);
            let points = uncertainty.profile().points();
            assert_eq!(points.len(), cells.len());
            for (&(mach, value), &(cell_mach, printed)) in points.iter().zip(cells) {
                assert_eq!(mach, cell_mach);
                let expected = printed / 2.0 / QUARTILE;
                assert!(
                    (value / expected - 1.0).abs() <= 4.0 * f64::EPSILON,
                    "Mach {mach}: {value} vs {expected}"
                );
            }
            // Never used outside the report's Mach numbers.
            assert_eq!(uncertainty.profile().value_at(0.6), None);
            assert_eq!(uncertainty.profile().value_at(3.0), None);
            assert!(uncertainty.profile().value_at(0.8).is_some());
        }
    }
    // 1.5/0.6745 = 2.224 and 0.09/0.6745 = 0.1334, 0.06/0.6745 = 0.0890.
    let p = pitch_damping_uncertainty(MachCorrelation::Full).unwrap();
    assert!((p.profile().value_at(1.2).unwrap() - 2.224).abs() <= 5e-4);
    let m = magnus_moment_uncertainty(MachCorrelation::Full).unwrap();
    assert!((m.profile().value_at(0.8).unwrap() - 0.1334).abs() <= 5e-5);
    assert!((m.profile().value_at(2.5).unwrap() - 0.0890).abs() <= 5e-5);
    // Halfway between Mach 1.1 (0.08/0.6745) and 1.2 (0.06/0.6745):
    // 0.07/0.6745, by the linear interpolation between the table's rows.
    assert!((m.profile().value_at(1.15).unwrap() - 0.07 / QUARTILE).abs() <= 1e-15);
    assert_eq!(
        CoefficientKind::from(Spin73Coefficient::MagnusMoment),
        CoefficientKind::MagnusMoment
    );
    assert_eq!(
        CoefficientKind::from(Spin73Coefficient::PitchDamping),
        CoefficientKind::PitchDamping
    );
    assert_eq!(
        CoefficientKind::from(Spin73Coefficient::SpinDamping),
        CoefficientKind::SpinDamping
    );
    assert_eq!(
        CoefficientKind::from(Spin73Coefficient::MagnusForce),
        CoefficientKind::MagnusForce
    );
}

#[test]
fn a_spin73_uncertainty_is_refused_for_a_table_beyond_the_report_s_mach_numbers() {
    use openballistics::atmosphere::StandardAtmosphere;
    use openballistics::drag::ConstantDrag;
    use openballistics::estimation::spin73::magnus_moment_uncertainty;
    use openballistics::stability::CoefficientKind;
    use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
    use openballistics::uncertainty::{
        CoefficientUncertainties, MachCorrelation, Target, TargetShape, UncertainInputs,
        UncertaintyAnalysis,
    };
    use openballistics::units::{ArealDensity, Velocity};

    // A Magnus moment table (illustrative values) over given Mach numbers,
    // in a point-mass shot: only the validation is under test.
    let analysis_error = |machs: &[f64], extend: bool| {
        let points: Vec<(f64, f64)> = machs.iter().map(|&m| (m, -0.3)).collect();
        let spin = SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_pound_square_inches(0.000_247),
            MomentOfInertia::from_pound_square_inches(0.001_838),
            Twist::right_hand(Length::from_inches(12.0)).unwrap(),
        )
        .unwrap()
        .with_magnus_moment(CoefficientTable::new(&points).unwrap());
        let shot = Shot::new(
            Projectile::new(
                ConstantDrag::new(0.3).unwrap(),
                BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                    .unwrap(),
            )
            .with_spin(spin),
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(800.0),
        );
        let mut uncertainty = magnus_moment_uncertainty(MachCorrelation::Full).unwrap();
        if extend {
            // The caller's own figure below the report's first Mach number.
            uncertainty = uncertainty.with_knot(0.01, 0.2);
        }
        let terms =
            CoefficientUncertainties::new().with(CoefficientKind::MagnusMoment, uncertainty);
        let target = Target::new(
            Length::from_meters(100.0),
            TargetShape::Circle {
                radius: Length::from_meters(1.0),
            },
        );
        UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
            .with_coefficient_uncertainties(terms)
            .nominal_impact()
            .err()
    };
    // The whole grid: Mach 0.01 is the first node outside 0.8 to 2.5.
    match analysis_error(&MACH_NUMBERS, false) {
        Some(Error::InvalidParameter {
            parameter, value, ..
        }) => {
            assert_eq!(parameter, "coefficient uncertainty profile");
            assert_eq!(value, 0.01);
        }
        other => panic!("expected the coverage error, got {other:?}"),
    }
    // The grid from Mach 0.8 to 2.5 is covered.
    let inside: Vec<f64> = MACH_NUMBERS
        .iter()
        .copied()
        .filter(|m| (0.8..=2.5).contains(m))
        .collect();
    assert_eq!(inside.len(), 12);
    assert_eq!(analysis_error(&inside, false), None);
    // With the caller's knot at Mach 0.01 the lower part is covered, and
    // the first uncovered node is Mach 3.
    match analysis_error(&MACH_NUMBERS, true) {
        Some(Error::InvalidParameter { value, .. }) => assert_eq!(value, 3.0),
        other => panic!("expected the coverage error, got {other:?}"),
    }
}
