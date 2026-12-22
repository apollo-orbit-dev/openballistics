// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

//! Borrowing the coefficients of a reference projectile.
//!
//! Origin of the expected values: the printed tables of the reports
//! (through the crate's rounds and through `expected`, which was computed
//! from the printed tables independently of this crate), hand
//! calculations stated beside each test, and closed forms. Nothing was
//! produced by running the code under test.

mod expected;
mod support;

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Geometry, estimate_coefficients,
};
use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
use openballistics::stability::{
    CenterOfGravityShift, CoefficientKind, CoefficientOrigin, CoefficientTable, EstimationMethod,
    SpinProperties, Twist, normal_force_table, transfer_moment_coefficient,
};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::uncertainty::{
    CoefficientScale, FailedSamples, MachCorrelation, Target, TargetShape, UncertainInputs,
    UncertaintyAnalysis,
};
use openballistics::units::{Length, Velocity};
use openballistics_data::{
    BorrowWarning, BorrowedCoefficients, Coefficient, Error, OwnProjectile, ReferenceProjectile,
    STUDY_SPAN_BOATTAIL_ANGLE_DEGREES, STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
    STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS, STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS,
    STUDY_SPAN_NOSE_LENGTH_CALIBERS, STUDY_SPAN_OGIVE_RADIUS_CALIBERS,
    STUDY_SPAN_TOTAL_LENGTH_CALIBERS, YawReduction,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

use ReferenceProjectile::{
    ApitM20BurntTracer, ApitM20LiveTracer, BallM33, M118Match, Sierra168International,
    Sierra190Matchking, TracerL110,
};
use support::{geometry_of, named, own_like, own_with_center_of_gravity_from_nose};

/// Linear interpolation in a list of nodes (Mach number, value), in
/// increasing order of Mach number; the test's own.
fn interpolate(nodes: &[(f64, f64)], mach: f64) -> f64 {
    for pair in nodes.windows(2) {
        let ((x0, y0), (x1, y1)) = (pair[0], pair[1]);
        if mach >= x0 && mach <= x1 {
            return y0 + (y1 - y0) * (mach - x0) / (x1 - x0);
        }
    }
    panic!("Mach {mach} is outside the nodes");
}

fn expected_nodes(name: &str, coefficient: &str) -> Vec<(f64, f64)> {
    expected::NODES
        .iter()
        .find(|&&(projectile, c, _, _)| projectile == name && c == coefficient)
        .unwrap()
        .3
        .iter()
        .map(|node| (node.mach, node.value))
        .collect()
}

fn expected_normal_force(name: &str) -> Vec<(f64, f64)> {
    expected::NORMAL_FORCE_NODES
        .iter()
        .find(|&&(projectile, _)| projectile == name)
        .unwrap()
        .1
        .iter()
        .map(|node| (node.mach, node.value))
        .collect()
}

fn with_tables() -> impl Iterator<Item = ReferenceProjectile> {
    ReferenceProjectile::all()
        .iter()
        .copied()
        .filter(|projectile| !projectile.rounds().is_empty())
}

/// The reports print, for each round, the centre of pressure of the normal
/// force CP_N in calibres from the base. With the normal force
/// C_Nα = C_Lα + C_D of the same round and the centre of gravity of
/// Table 1, R. L. McCoy, *Modern Exterior Ballistics*, (2.25) gives
/// CP_N = CG + C_Mα/C_Nα when both positions are measured from the base
/// (a positive C_Mα puts the centre of pressure ahead of the centre of
/// gravity). The printed numbers satisfy this for all 87 rounds that have
/// the four cells: the largest difference is 0.010146 calibre (round 13550
/// of the APIT M20), found from the printed tables in exact rational
/// arithmetic independently of this crate, where the columns are printed
/// to 0.01. Without the drag in the normal force the differences are 0.07
/// to 0.54 calibre. This fixes the sign and the datum of the transfer and
/// the place of the drag in the normal force against printed numbers,
/// without any of the transfer code. (The rounding bounds of the same
/// relation, row by row, are in `printed_tables.rs`.)
///
/// The same through the transfer: a table of one round's C_Mα moved to
/// that round's printed centre of pressure is zero within the same
/// difference times C_Nα.
#[test]
fn the_printed_center_of_pressure_is_reproduced() {
    const LARGEST_DIFFERENCE: f64 = 0.010_146;
    let constant = |value: f64| {
        CoefficientTable::with_interpolation(&[(0.5, value), (3.0, value)], Interpolation::Linear)
            .unwrap()
    };
    let mut rounds = 0;
    let mut largest: f64 = 0.0;
    let mut without_drag: (f64, f64) = (f64::INFINITY, 0.0);
    for projectile in with_tables() {
        let physical = projectile.physical_characteristics();
        let center_of_gravity = physical.center_of_gravity_calibers();
        let length = projectile.external_shape().total_length_calibers();
        for round in projectile.rounds() {
            let (Some(moment), Some(lift), Some(drag), Some(pressure)) = (
                round.overturning_moment().value(),
                round.lift_force().value(),
                round.drag().value(),
                round.normal_force_center_of_pressure().value(),
            ) else {
                continue;
            };
            rounds += 1;
            let difference = center_of_gravity + moment / (lift + drag) - pressure;
            largest = largest.max(difference.abs());
            let other = (center_of_gravity + moment / lift - pressure).abs();
            without_drag = (without_drag.0.min(other), without_drag.1.max(other));

            // Through the library: the normal force table, and the moment
            // moved from the centre of gravity to the printed centre of
            // pressure, both from the nose (the total length cancels).
            let normal =
                normal_force_table(&constant(lift), &constant(drag), Interpolation::Linear)
                    .unwrap();
            assert!((normal.coefficient(1.0).unwrap() - (lift + drag)).abs() <= 1e-15);
            let shift = CenterOfGravityShift::between_positions_from_nose(
                length - center_of_gravity,
                length - pressure,
            )
            .unwrap();
            let moved = transfer_moment_coefficient(
                &constant(moment),
                &normal,
                shift,
                Interpolation::Linear,
            )
            .unwrap()
            .coefficient(1.0)
            .unwrap();
            assert!(
                moved.abs() <= (LARGEST_DIFFERENCE + 1e-6) * (lift + drag),
                "{projectile:?} round {}: {moved}",
                round.label()
            );
            // The moment about the centre of pressure, as a position.
            assert!((moved / (lift + drag) - difference).abs() <= 1e-12);
        }
    }
    assert_eq!(rounds, 87);
    assert!((largest - LARGEST_DIFFERENCE).abs() < 5e-7, "{largest}");
    // 0.073514 and 0.537123, from the same independent computation.
    assert!(
        (without_drag.0 - 0.073_514).abs() < 5e-7,
        "{without_drag:?}"
    );
    assert!(
        (without_drag.1 - 0.537_123).abs() < 5e-7,
        "{without_drag:?}"
    );
}

/// The normal force at each lift force node is the node plus the mean
/// printed drag of its rounds, against values formed from the printed
/// tables in exact arithmetic, independently of this crate. By hand for
/// the top node of the 168 Grain Sierra International (BRL-MR-3733,
/// Table 4, rounds 12136 and 12135): C_Lα 2.69 and 2.69, C_D .4099 and
/// .3995, so 2.69 + .4047 = 3.0947.
#[test]
fn normal_force_nodes_are_lift_plus_the_drag_of_the_same_rounds() {
    assert_eq!(expected::NORMAL_FORCE_NODES.len(), 10);
    for &(name, nodes) in expected::NORMAL_FORCE_NODES {
        let projectile = named(name);
        let table = projectile.normal_force_table().unwrap();
        assert_eq!(table.interpolation(), Interpolation::Linear);
        assert_eq!(table.origin(), &CoefficientOrigin::Given);
        let points: Vec<(f64, f64)> = table.points().collect();
        assert_eq!(points.len(), nodes.len(), "{name}");
        let lift = projectile.nodes(Coefficient::LiftForce).unwrap();
        for ((point, node), lift) in points.iter().zip(nodes).zip(&lift) {
            assert_eq!(point.0, node.mach, "{name}");
            assert_eq!(lift.count(), node.rounds, "{name}");
            // Two correctly rounded means and one sum.
            assert!(
                (point.1 - node.value).abs() <= 2.0 * f64::EPSILON * node.value,
                "{name} at Mach {}: {} against {}",
                node.mach,
                point.1,
                node.value
            );
            // The drag is between 5 and 25 % of the normal force.
            let drag = point.1 - lift.value();
            assert!(drag > 0.05 * point.1 && drag < 0.25 * point.1, "{name}");
        }
    }
    let top = Sierra168International
        .normal_force_table()
        .unwrap()
        .coefficient(2.2105)
        .unwrap();
    assert!((top - 3.0947).abs() <= 1e-15);
    assert!(matches!(
        ApitM20LiveTracer.normal_force_table(),
        Err(Error::NotAvailable { .. })
    ));
}

/// The borrowed tables against the printed data: for several shifts of
/// the centre of gravity, the overturning moment at every node of the
/// borrowed table is the reference's C_Mα there plus the shift times its
/// C_Nα there, both interpolated by this test from node values that were
/// formed from the printed tables independently of this crate; the lift
/// force is the reference's own; and both tables cover the Mach numbers
/// common to the reference's C_Mα and C_Lα nodes.
#[test]
fn borrowed_tables_are_the_transfer_of_the_measured_nodes() {
    for &(name, low, high) in expected::COMMON_MACH_RANGES {
        let reference = named(name);
        let moment_nodes = expected_nodes(name, "overturning_moment");
        let lift_nodes = expected_nodes(name, "lift_force");
        let normal_nodes = expected_normal_force(name);
        let from_nose = reference
            .physical_characteristics()
            .center_of_gravity_from_nose_calibers(&reference.external_shape());
        for offset in [-0.25, -0.0625, 0.125, 0.5] {
            let own = own_with_center_of_gravity_from_nose(reference, from_nose + offset);
            let borrowed = reference.borrow_for(&own).unwrap();
            let context = format!("{name}, shift {offset}");
            assert_eq!(borrowed.reference(), reference);
            assert_eq!(borrowed.shift().calibers(), offset, "{context}");
            assert_eq!(borrowed.mach_range(), (low, high), "{context}");
            assert_eq!(borrowed.lift_force_table().mach_range(), (low, high));
            // The reference's normal force: the same points, marked as
            // borrowed where the reference's own table is not.
            let own_normal = reference.normal_force_table().unwrap();
            assert_eq!(
                borrowed.normal_force_table().points().collect::<Vec<_>>(),
                own_normal.points().collect::<Vec<_>>()
            );
            assert_eq!(own_normal.origin(), &CoefficientOrigin::Given);
            assert_eq!(
                borrowed.normal_force_table().origin(),
                &CoefficientOrigin::Borrowed {
                    reference: name.into()
                }
            );

            let moment = borrowed.overturning_moment_table();
            assert_eq!(moment.interpolation(), Interpolation::Linear);
            // The grid: the ends, and every C_Mα and C_Nα node between.
            let mut grid: Vec<f64> = moment_nodes
                .iter()
                .chain(&normal_nodes)
                .map(|&(mach, _)| mach)
                .filter(|&mach| mach > low && mach < high)
                .chain([low, high])
                .collect();
            grid.sort_by(f64::total_cmp);
            grid.dedup();
            let machs: Vec<f64> = moment.points().map(|(mach, _)| mach).collect();
            assert_eq!(machs, grid, "{context}");
            for (mach, value) in moment.points() {
                let expected =
                    interpolate(&moment_nodes, mach) + offset * interpolate(&normal_nodes, mach);
                assert!(
                    (value - expected).abs() <= 1e-12,
                    "{context} at Mach {mach}: {value} against {expected}"
                );
            }
            // Between the nodes too: the table is the transfer of the two
            // straight lines at every Mach number.
            for pair in grid.windows(2) {
                let mach = 0.5 * (pair[0] + pair[1]);
                let expected =
                    interpolate(&moment_nodes, mach) + offset * interpolate(&normal_nodes, mach);
                assert!((moment.coefficient(mach).unwrap() - expected).abs() <= 1e-12);
            }

            let lift = borrowed.lift_force_table();
            assert_eq!(lift.interpolation(), Interpolation::Linear);
            let mut lift_grid: Vec<f64> = lift_nodes
                .iter()
                .map(|&(mach, _)| mach)
                .filter(|&mach| mach > low && mach < high)
                .chain([low, high])
                .collect();
            lift_grid.sort_by(f64::total_cmp);
            let machs: Vec<f64> = lift.points().map(|(mach, _)| mach).collect();
            assert_eq!(machs, lift_grid, "{context}");
            for (mach, value) in lift.points() {
                assert!((value - interpolate(&lift_nodes, mach)).abs() <= 1e-12);
            }

            // Both are marked with the reference's printed name.
            let origin = CoefficientOrigin::Borrowed {
                reference: name.into(),
            };
            assert_eq!(moment.origin(), &origin);
            assert_eq!(lift.origin(), &origin);
        }
    }
}

/// By hand, for the 168 Grain Sierra International and a centre of gravity
/// a quarter of a calibre further aft, at the top of the range (Mach
/// 2.2105, a node of both coefficients; BRL-MR-3733 Table 4, rounds 12136
/// and 12135): C_Nα = 2.69 + (.4099 + .3995)/2 = 3.0947, so the moment
/// rises by 0.25 × 3.0947 = 0.773675 above the node of the measured table.
#[test]
fn a_quarter_caliber_aft_adds_a_quarter_of_the_normal_force() {
    let reference = Sierra168International;
    // 3.98 − 1.54 = 2.44 calibres from the nose (Figure 5 and Table 1).
    let own = own_with_center_of_gravity_from_nose(reference, 2.44 + 0.25);
    let borrowed = reference.borrow_for(&own).unwrap();
    assert_eq!(borrowed.shift().calibers(), 0.25);
    let differences = borrowed.differences();
    assert_eq!(
        differences.reference_center_of_gravity_from_nose_calibers(),
        2.44
    );
    assert_eq!(differences.own_center_of_gravity_from_nose_calibers(), 2.69);
    assert_eq!(differences.center_of_gravity_shift().calibers(), 0.25);
    let measured = reference
        .coefficient_table(Coefficient::OverturningMoment)
        .unwrap();
    let rise = borrowed
        .overturning_moment_table()
        .coefficient(2.2105)
        .unwrap()
        - measured.coefficient(2.2105).unwrap();
    assert!((rise - 0.773_675).abs() <= 1e-14, "{rise}");
    // Toward the nose the moment falls by as much.
    let forward = reference
        .borrow_for(&own_with_center_of_gravity_from_nose(
            reference,
            2.44 - 0.25,
        ))
        .unwrap();
    let fall = forward
        .overturning_moment_table()
        .coefficient(2.2105)
        .unwrap()
        - measured.coefficient(2.2105).unwrap();
    assert!((fall + 0.773_675).abs() <= 1e-14, "{fall}");
    // The lift force does not move.
    assert_eq!(
        borrowed.lift_force_table().coefficient(2.2105).unwrap(),
        2.69
    );
}

/// With the reference's own centre of gravity nothing changes: at every
/// node of the reference inside the common range both borrowed tables
/// return the reference's node bit for bit, and at the nodes added to the
/// grid the reference's own table.
#[test]
fn the_reference_own_center_of_gravity_changes_nothing() {
    for reference in with_tables() {
        let from_nose = reference
            .physical_characteristics()
            .center_of_gravity_from_nose_calibers(&reference.external_shape());
        let own = own_with_center_of_gravity_from_nose(reference, from_nose);
        let borrowed = reference.borrow_for(&own).unwrap();
        assert_eq!(borrowed.shift().calibers(), 0.0, "{reference:?}");
        let (low, high) = borrowed.mach_range();
        for (coefficient, table) in [
            (
                Coefficient::OverturningMoment,
                borrowed.overturning_moment_table(),
            ),
            (Coefficient::LiftForce, borrowed.lift_force_table()),
        ] {
            let own_table = reference.coefficient_table(coefficient).unwrap();
            let mut inside = 0;
            for (mach, value) in own_table.points() {
                if mach >= low && mach <= high {
                    assert_eq!(
                        table.coefficient(mach).unwrap().to_bits(),
                        value.to_bits(),
                        "{reference:?} {coefficient:?} at Mach {mach}"
                    );
                    inside += 1;
                }
            }
            assert!(inside >= 1, "{reference:?} {coefficient:?}");
            for (mach, value) in table.points() {
                assert_eq!(
                    value.to_bits(),
                    own_table.coefficient(mach).unwrap().to_bits(),
                    "{reference:?} {coefficient:?} at Mach {mach}"
                );
            }
            // The values are the reference's; the mark is not.
            assert!(matches!(table.origin(), CoefficientOrigin::Borrowed { .. }));
            assert_eq!(own_table.origin(), &CoefficientOrigin::Given);
        }
        // The same body as its own reference is inside every span.
        assert!(
            borrowed.within_study_span(),
            "{reference:?}: {:?}",
            borrowed.warnings()
        );
    }
}

/// The Mach ranges printed in the README, and the speeds they correspond
/// to at the sea-level speed of sound of this library's standard
/// atmosphere (340.294 m/s at 15 °C and 101 325 Pa in dry air). The
/// printed range lies inside the real one: the lower end is rounded up and
/// the upper end down, to a thousandth in Mach number and to a metre per
/// second in speed. The ends themselves are the lowest and highest Mach
/// numbers common to the nodes of both coefficients, formed from the
/// printed tables independently of this crate.
#[test]
fn the_documented_mach_ranges_are_the_borrowed_ranges() {
    use openballistics::atmosphere::Atmosphere;
    #[rustfmt::skip]
    const DOCUMENTED: &[(&str, f64, f64, f64, f64)] = &[
        ("M118 Match", 0.801, 2.185, 273.0, 743.0),
        ("190 Grain Sierra Matchking", 0.656, 2.138, 224.0, 727.0),
        ("168 Grain Sierra International", 0.753, 2.210, 257.0, 752.0),
        ("Ball, M33", 0.551, 2.653, 188.0, 902.0),
        ("API, M8", 0.799, 2.639, 272.0, 898.0),
        ("APIT, M20 (Burnt Tracer)", 0.819, 2.309, 279.0, 785.0),
        ("Ball, SS-109", 0.741, 2.622, 253.0, 892.0),
        ("Ball, M855", 0.674, 2.722, 230.0, 926.0),
        ("Tracer, L110", 1.890, 2.533, 644.0, 861.0),
        ("Tracer, M856", 0.758, 2.570, 258.0, 874.0),
    ];
    let sound = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .speed_of_sound
        .meters_per_second();
    assert!((sound - 340.294).abs() < 5e-4, "{sound}");
    assert_eq!(DOCUMENTED.len(), expected::COMMON_MACH_RANGES.len());
    for &(name, low, high, slow, fast) in DOCUMENTED {
        let reference = named(name);
        let (range_low, range_high) = reference
            .borrow_for(&own_like(reference))
            .unwrap()
            .mach_range();
        let &(_, expected_low, expected_high) = expected::COMMON_MACH_RANGES
            .iter()
            .find(|&&(projectile, _, _)| projectile == name)
            .unwrap();
        assert_eq!((range_low, range_high), (expected_low, expected_high));
        // A thousandth inward (the slack keeps a bound that is itself a
        // whole number of thousandths, such as 0.753).
        assert_eq!((range_low * 1000.0 - 1e-9).ceil() / 1000.0, low, "{name}");
        assert_eq!(
            (range_high * 1000.0 + 1e-9).floor() / 1000.0,
            high,
            "{name}"
        );
        assert_eq!((range_low * sound).ceil(), slow, "{name}");
        assert_eq!((range_high * sound).floor(), fast, "{name}");
        // The printed range is inside the real one.
        assert!(low >= range_low && high <= range_high);
        assert!(slow / sound >= range_low && fast / sound <= range_high);
    }
}

/// The 168 Grain Sierra International described as a caller's projectile,
/// with one dimension changed.
fn sierra(change: impl Fn(&mut [f64; 6])) -> OwnProjectile {
    // Total length, nose length, headshape, meplat diameter, boattail
    // length and base diameter of the sketch (Figure 5 of BRL-MR-3733).
    let sketch = geometry_of(Sierra168International);
    let mut dimensions = [
        sketch.total_length(),
        sketch.nose_length(),
        sketch.headshape(),
        sketch.meplat_diameter(),
        sketch.boattail_length(),
        sketch.base_diameter(),
    ];
    change(&mut dimensions);
    let [total, nose, headshape, meplat, boattail, base] = dimensions;
    let geometry = ProjectileGeometry::new(
        sketch.reference_diameter(),
        total,
        nose,
        headshape,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_meplat_diameter(meplat)
    .unwrap()
    .with_boattail(boattail, base)
    .unwrap();
    // The centre of gravity stays 2.44 calibres from the nose tip.
    let diameter = geometry.reference_diameter().meters();
    OwnProjectile::new(geometry, Length::from_meters((total - 2.44) * diameter)).unwrap()
}

fn outside(borrowed: &BorrowedCoefficients) -> Vec<BorrowWarning> {
    borrowed
        .warnings()
        .iter()
        .copied()
        .filter(|warning| {
            !matches!(
                warning,
                BorrowWarning::SingleRoundNodes { .. } | BorrowWarning::LargestNodeGap { .. }
            )
        })
        .collect()
}

/// Each warning that a difference is outside the comparison is raised just
/// beyond its span and not at it, in both directions, and carries the
/// difference and the span.
#[test]
fn warnings_fire_beyond_each_span_and_not_at_it() {
    let reference = Sierra168International;
    let borrow = |own: OwnProjectile| reference.borrow_for(&own).unwrap();
    assert!(outside(&borrow(sierra(|_| {}))).is_empty());
    let beyond = 1e-6;

    // Total length (the centre of gravity keeps its distance from the
    // nose, so nothing else changes).
    for sign in [1.0, -1.0] {
        let at = borrow(sierra(|d| d[0] += sign * STUDY_SPAN_TOTAL_LENGTH_CALIBERS));
        assert!(outside(&at).is_empty(), "{:?}", at.warnings());
        let over = borrow(sierra(|d| {
            d[0] += sign * (STUDY_SPAN_TOTAL_LENGTH_CALIBERS + beyond);
        }));
        let [
            BorrowWarning::TotalLengthDifferenceOutsideStudy {
                difference,
                study_span,
            },
        ] = outside(&over)[..]
        else {
            panic!("{:?}", over.warnings());
        };
        assert!((difference - sign * (STUDY_SPAN_TOTAL_LENGTH_CALIBERS + beyond)).abs() < 1e-12);
        assert_eq!(study_span, 0.33);
        assert!(!over.within_study_span());
    }

    // Boattail length, with the base diameter that keeps the angle.
    let tangent = 13.0_f64.to_radians().tan();
    for sign in [1.0, -1.0] {
        let longer = |extra: f64| {
            borrow(sierra(|d| {
                d[4] += extra;
                d[5] = 1.0 - 2.0 * d[4] * tangent;
            }))
        };
        assert!(outside(&longer(sign * STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS)).is_empty());
        let over = longer(sign * (STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS + beyond));
        let [
            BorrowWarning::BoattailLengthDifferenceOutsideStudy {
                difference,
                study_span,
            },
        ] = outside(&over)[..]
        else {
            panic!("{:?}", over.warnings());
        };
        assert!((difference - sign * (STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS + beyond)).abs() < 1e-12);
        assert_eq!(study_span, 0.23);
    }

    // Boattail angle, with the length kept: 13° ± 3.5°.
    for sign in [1.0, -1.0] {
        let angled = |degrees: f64| {
            borrow(sierra(|d| {
                d[5] = 1.0 - 2.0 * d[4] * degrees.to_radians().tan();
            }))
        };
        let at = angled(13.0 + sign * STUDY_SPAN_BOATTAIL_ANGLE_DEGREES);
        assert!(outside(&at).is_empty(), "{:?}", at.warnings());
        assert!(
            (at.differences().boattail_angle().unwrap().degrees()
                - sign * STUDY_SPAN_BOATTAIL_ANGLE_DEGREES)
                .abs()
                < 1e-12
        );
        let over = angled(13.0 + sign * (STUDY_SPAN_BOATTAIL_ANGLE_DEGREES + beyond));
        let [
            BorrowWarning::BoattailAngleDifferenceOutsideStudy {
                difference,
                study_span,
            },
        ] = outside(&over)[..]
        else {
            panic!("{:?}", over.warnings());
        };
        assert!(
            (difference.degrees() - sign * (STUDY_SPAN_BOATTAIL_ANGLE_DEGREES + beyond)).abs()
                < 1e-10
        );
        assert!((study_span.degrees() - 3.5).abs() < 1e-13);
    }

    // Centre of gravity.
    for sign in [1.0, -1.0] {
        let shifted = |shift: f64| {
            borrow(own_with_center_of_gravity_from_nose(
                reference,
                2.44 + shift,
            ))
        };
        let at = shifted(sign * STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS);
        assert!(outside(&at).is_empty(), "{:?}", at.warnings());
        let over = shifted(sign * (STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS + beyond));
        let [BorrowWarning::CenterOfGravityShiftOutsideStudy { shift, study_span }] =
            outside(&over)[..]
        else {
            panic!("{:?}", over.warnings());
        };
        assert!(
            (shift - sign * (STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS + beyond)).abs() < 1e-12
        );
        assert_eq!(study_span, 0.11);
    }

    // Meplat: wider or narrower than 0.25 calibre. The nose arc changes
    // with the meplat, and with it the ogive radius of the caller's body,
    // by far less than the span of the radius.
    for sign in [1.0, -1.0] {
        let at = borrow(sierra(|d| {
            d[3] += sign * STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS
        }));
        assert!(outside(&at).is_empty(), "{:?}", at.warnings());
        let over = borrow(sierra(|d| {
            d[3] += sign * (STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS + beyond);
        }));
        let [
            BorrowWarning::MeplatDifferenceOutsideStudy {
                difference,
                study_span,
            },
        ] = outside(&over)[..]
        else {
            panic!("{:?}", over.warnings());
        };
        assert!((difference - sign * (STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS + beyond)).abs() < 1e-12);
        assert_eq!(study_span, 0.07);
    }
}

/// The nose length and the ogive radius, on a body without a meplat, where
/// the radius of the caller's ogive is (L_N² + ¼)/headshape in closed form
/// (ARBRL-TR-02293, Eq. 20). The reference is the 190 Grain Sierra
/// Matchking (BRL-MR-3733, Figure 4 and Table 1): total length 4.31, nose
/// 2.09, ogive radius 8.80, meplat 0.21, boattail 0.69 calibres at 11°,
/// centre of gravity 1.81 calibres from the base. The body here has no
/// meplat, so the meplat differs by 0.21, beyond its span, in every case.
#[test]
fn nose_length_and_ogive_radius_warnings_use_the_callers_ogive() {
    let reference = Sierra190Matchking;
    let body = |nose: f64, radius: Option<f64>| {
        let headshape = radius.map_or(0.0, |radius| (nose * nose + 0.25) / radius);
        let geometry = ProjectileGeometry::new(
            Length::from_millimeters(7.82),
            4.31,
            nose,
            headshape,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_boattail(0.69, 1.0 - 2.0 * 0.69 * 11.0_f64.to_radians().tan())
        .unwrap();
        OwnProjectile::new(geometry, Length::from_millimeters(1.81 * 7.82)).unwrap()
    };
    let meplat_only = |warnings: &[BorrowWarning]| {
        matches!(
            warnings,
            [BorrowWarning::MeplatDifferenceOutsideStudy { difference, .. }]
                if (*difference + 0.21).abs() < 1e-15
        )
    };
    let beyond = 1e-6;

    let own = body(2.09, Some(8.8));
    assert!((own.ogive_radius_calibers().unwrap() - 8.8).abs() <= 1e-13);
    let same = reference.borrow_for(&own).unwrap();
    assert!((same.differences().ogive_radius_calibers().unwrap()).abs() <= 1e-13);
    assert!(meplat_only(&outside(&same)), "{:?}", same.warnings());

    for sign in [1.0, -1.0] {
        // Ogive radius 8.80 ± 1.80 at the same nose length.
        let at = reference
            .borrow_for(&body(
                2.09,
                Some(8.8 + sign * STUDY_SPAN_OGIVE_RADIUS_CALIBERS),
            ))
            .unwrap();
        assert!(meplat_only(&outside(&at)), "{:?}", at.warnings());
        let over = reference
            .borrow_for(&body(
                2.09,
                Some(8.8 + sign * (STUDY_SPAN_OGIVE_RADIUS_CALIBERS + beyond)),
            ))
            .unwrap();
        let found = outside(&over);
        assert_eq!(found.len(), 2, "{found:?}");
        let BorrowWarning::OgiveRadiusDifferenceOutsideStudy {
            difference,
            study_span,
        } = found[1]
        else {
            panic!("{found:?}");
        };
        assert!((difference - sign * (STUDY_SPAN_OGIVE_RADIUS_CALIBERS + beyond)).abs() < 1e-9);
        assert_eq!(study_span, 1.8);

        // Nose length 2.09 ± 0.17 with the ogive radius kept.
        let at = reference
            .borrow_for(&body(
                2.09 + sign * STUDY_SPAN_NOSE_LENGTH_CALIBERS,
                Some(8.8),
            ))
            .unwrap();
        assert!(meplat_only(&outside(&at)), "{:?}", at.warnings());
        let over = reference
            .borrow_for(&body(
                2.09 + sign * (STUDY_SPAN_NOSE_LENGTH_CALIBERS + beyond),
                Some(8.8),
            ))
            .unwrap();
        let found = outside(&over);
        assert_eq!(found.len(), 2, "{found:?}");
        let BorrowWarning::NoseLengthDifferenceOutsideStudy {
            difference,
            study_span,
        } = found[0]
        else {
            panic!("{found:?}");
        };
        assert!((difference - sign * (STUDY_SPAN_NOSE_LENGTH_CALIBERS + beyond)).abs() < 1e-12);
        assert_eq!(study_span, 0.17);
    }

    // A cone has no ogive radius: nothing to compare.
    let cone = body(2.09, None);
    assert_eq!(cone.ogive_radius_calibers(), None);
    let borrowed = reference.borrow_for(&cone).unwrap();
    assert_eq!(borrowed.differences().ogive_radius_calibers(), None);
    assert!(meplat_only(&outside(&borrowed)));
}

/// The radius of the caller's ogive with a meplat, in closed form for the
/// tangent ogive: the circle through (0, m) and (L, ½) that is tangent to
/// the cylinder at the shoulder has its centre at (L, ½ − R), so
/// L² + (½ − m − R)² = R² and R = (L² + δ²)/(2δ) with δ = ½ − m. And for
/// the arcs of the sketches, whose headshape this test's own geometry
/// computes from the printed radius: the library returns that radius.
#[test]
fn the_callers_ogive_radius_is_that_of_its_nose_arc() {
    let own = |nose: f64, meplat: f64, headshape: f64| {
        let geometry = ProjectileGeometry::new(
            Length::from_millimeters(7.82),
            4.0,
            nose,
            headshape,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_meplat_diameter(meplat)
        .unwrap()
        // A rotating band does not change the nose.
        .with_band_diameter(1.02)
        .unwrap();
        OwnProjectile::new(geometry, Length::from_millimeters(12.0)).unwrap()
    };
    for (nose, meplat) in [(2.0, 0.2), (2.26, 0.25), (3.0, 0.1)] {
        let rise = 0.5 - 0.5 * meplat;
        let tangent = (nose * nose + rise * rise) / (2.0 * rise);
        let radius = own(nose, meplat, 1.0).ogive_radius_calibers().unwrap();
        assert!(
            (radius - tangent).abs() <= 1e-12 * tangent,
            "{radius} {tangent}"
        );
    }
    for projectile in ReferenceProjectile::all() {
        let radius = own_like(*projectile).ogive_radius_calibers().unwrap();
        let printed = projectile.external_shape().ogive_radius_calibers();
        assert!(
            (radius - printed).abs() <= 1e-10 * printed,
            "{projectile:?}: {radius} against {printed}"
        );
    }
}

/// The statements about the reference's nodes and about bodies that cannot
/// be compared.
#[test]
fn warnings_describe_the_reference() {
    // Caliber .50: range values at yaw.
    let borrowed = BallM33.borrow_for(&own_like(BallM33)).unwrap();
    assert!(
        borrowed
            .warnings()
            .contains(&BorrowWarning::ReferenceNodesNotReducedToZeroYaw)
    );
    assert!(matches!(
        borrowed.nodes(Coefficient::LiftForce)[0].yaw_reduction(),
        YawReduction::RangeValuesBelow { .. }
    ));
    // It does not put the body outside the spans of the comparison.
    assert!(borrowed.within_study_span());
    let borrowed = Sierra168International
        .borrow_for(&own_like(Sierra168International))
        .unwrap();
    assert!(
        !borrowed
            .warnings()
            .contains(&BorrowWarning::ReferenceNodesNotReducedToZeroYaw)
    );

    // Single-round nodes and the largest gap, against the node counts
    // formed independently of this crate. For the 168 Grain Sierra
    // International the common range is Mach 0.753 to 2.2105: the C_Mα
    // node at 0.728 (two rounds) lies below it and bounds the first
    // segment, so it is among the nodes the table rests on.
    let moment: Vec<_> = expected::NODES
        .iter()
        .find(|n| n.0 == "168 Grain Sierra International" && n.1 == "overturning_moment")
        .unwrap()
        .3
        .iter()
        .map(|node| (node.mach, node.count))
        .collect();
    let lift: Vec<_> = expected::NODES
        .iter()
        .find(|n| n.0 == "168 Grain Sierra International" && n.1 == "lift_force")
        .unwrap()
        .3
        .iter()
        .map(|node| (node.mach, node.count))
        .collect();
    assert_eq!(moment[0].0, 0.728);
    assert_eq!(lift[0].0, 0.753);
    let found: Vec<_> = borrowed
        .nodes(Coefficient::OverturningMoment)
        .iter()
        .map(|node| (node.mach(), node.count()))
        .collect();
    assert_eq!(found, moment);
    let found: Vec<_> = borrowed
        .nodes(Coefficient::LiftForce)
        .iter()
        .map(|node| (node.mach(), node.count()))
        .collect();
    assert_eq!(found, lift);
    for (coefficient, nodes) in [
        (Coefficient::OverturningMoment, &moment),
        (Coefficient::LiftForce, &lift),
    ] {
        let singles = nodes.iter().filter(|node| node.1 == 1).count();
        let warned = borrowed
            .warnings()
            .iter()
            .find_map(|warning| match warning {
                BorrowWarning::SingleRoundNodes {
                    coefficient: c,
                    count,
                } if *c == coefficient => Some(*count),
                _ => None,
            });
        assert_eq!(warned, (singles > 0).then_some(singles), "{coefficient:?}");
        let (from, to) =
            nodes
                .windows(2)
                .map(|pair| (pair[0].0, pair[1].0))
                .fold((0.0, 0.0), |widest, gap| {
                    if gap.1 - gap.0 > widest.1 - widest.0 {
                        gap
                    } else {
                        widest
                    }
                });
        assert!(
            borrowed
                .warnings()
                .contains(&BorrowWarning::LargestNodeGap {
                    coefficient,
                    from,
                    to
                })
        );
        assert_eq!(borrowed.largest_node_gap(coefficient), to - from);
    }
    // The gap of the lift force: Mach 1.788333 (rounds at 1.781, 1.787
    // and 1.797) to 2.2105, the top node.
    assert!((borrowed.largest_node_gap(Coefficient::LiftForce) - 0.422_167).abs() < 1e-6);

    // Every borrowing reports the largest gap of both coefficients.
    for reference in with_tables() {
        let borrowed = reference.borrow_for(&own_like(reference)).unwrap();
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            assert_eq!(
                borrowed
                    .warnings()
                    .iter()
                    .filter(|warning| matches!(
                        warning,
                        BorrowWarning::LargestNodeGap { coefficient: c, .. } if *c == coefficient
                    ))
                    .count(),
                1
            );
        }
    }

    // A rounded boattail without an angle (the tracers), and a caller's
    // body without a boattail: no angle to compare.
    let tracer = TracerL110.borrow_for(&own_like(TracerL110)).unwrap();
    assert!(
        tracer
            .warnings()
            .contains(&BorrowWarning::BoattailShapeNotComparable)
    );
    assert_eq!(tracer.differences().boattail_angle(), None);
    let flat_base = OwnProjectile::new(
        ProjectileGeometry::new(
            Length::from_millimeters(7.82),
            3.98,
            2.26,
            0.8,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap(),
        Length::from_millimeters(1.54 * 7.82),
    )
    .unwrap();
    let borrowed = Sierra168International.borrow_for(&flat_base).unwrap();
    assert!(
        borrowed
            .warnings()
            .contains(&BorrowWarning::BoattailShapeNotComparable)
    );
    assert_eq!(borrowed.differences().boattail_angle(), None);
    // The boattail length still differs: 0 against 0.51 calibre.
    assert!((borrowed.differences().boattail_length_calibers() + 0.51).abs() < 1e-15);
    assert!(borrowed.warnings().iter().any(|warning| matches!(
        warning,
        BorrowWarning::BoattailLengthDifferenceOutsideStudy { .. }
    )));
}

/// A diameter that differs by more than half a unit of the reference's
/// printed 0.01 mm is reported with the ratio; a .308 inch bullet
/// (7.8232 mm against 7.82 mm) is not.
#[test]
fn a_different_diameter_is_reported() {
    let reference = Sierra168International;
    let with_diameter = |millimeters: f64| {
        let geometry = ProjectileGeometry::new(
            Length::from_millimeters(millimeters),
            3.98,
            2.26,
            0.8,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_meplat_diameter(0.25)
        .unwrap()
        .with_boattail(0.51, 0.76)
        .unwrap();
        let own =
            OwnProjectile::new(geometry, Length::from_millimeters(1.54 * millimeters)).unwrap();
        reference.borrow_for(&own).unwrap()
    };
    let inch = with_diameter(0.308 * 25.4);
    assert!(
        !inch
            .warnings()
            .iter()
            .any(|warning| matches!(warning, BorrowWarning::DifferentDiameter { .. }))
    );
    assert!((inch.differences().diameter_ratio() - 7.8232 / 7.82).abs() < 1e-15);
    for millimeters in [7.826, 7.814, 12.95] {
        let other = with_diameter(millimeters);
        let ratio = other
            .warnings()
            .iter()
            .find_map(|warning| match warning {
                BorrowWarning::DifferentDiameter { ratio } => Some(*ratio),
                _ => None,
            })
            .unwrap();
        assert!((ratio - millimeters / 7.82).abs() < 1e-15);
        assert!(!other.within_study_span());
        // The diameter does not enter the coefficients: the shift is in
        // calibres of each body.
        assert!((other.shift().calibers()).abs() < 1e-14);
    }
}

#[test]
fn impossible_requests_are_typed_errors() {
    // The live tracer has drag measurements only.
    let own = own_like(Sierra168International);
    let Err(Error::NotAvailable { projectile, .. }) = ApitM20LiveTracer.borrow_for(&own) else {
        panic!("the live tracer has no tables");
    };
    assert_eq!(projectile, ApitM20LiveTracer);

    // A centre of gravity outside the body.
    let geometry = geometry_of(Sierra168International);
    let length = 3.98 * 0.00782;
    for from_base in [0.0, -0.001, length, 2.0 * length, f64::NAN, f64::INFINITY] {
        let Err(Error::Core(openballistics::Error::InvalidParameter { parameter, .. })) =
            OwnProjectile::new(geometry, Length::from_meters(from_base))
        else {
            panic!("{from_base} m from the base is not inside the body");
        };
        assert_eq!(parameter, "centre of gravity from the base");
    }
    assert!(OwnProjectile::new(geometry, Length::from_meters(0.5 * length)).is_ok());

    // Standard deviations must be finite and positive.
    let borrowed = Sierra168International.borrow_for(&own).unwrap();
    for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            borrowed.node_scatter_uncertainties(bad, 0.05),
            Err(Error::Core(openballistics::Error::InvalidParameter { .. }))
        ));
        assert!(matches!(
            borrowed.node_scatter_uncertainties(0.05, bad),
            Err(Error::Core(openballistics::Error::InvalidParameter { .. }))
        ));
        assert!(matches!(
            borrowed.shift_uncertainty(bad),
            Err(Error::Core(openballistics::Error::InvalidParameter { .. }))
        ));
    }
}

/// The scatter of the nodes as uncertainty terms. For a lift force node of
/// n rounds and a round standard deviation s, the error of the node is
/// s/√n; it changes C_Lα at the node by that much and the transferred C_Mα
/// by Δ times as much, with one deviate, and falls to zero at the
/// neighbouring nodes. The sum of the terms of all nodes is the error that
/// is independent from node to node and linear between them.
#[test]
fn node_scatter_terms_tie_the_lift_force_to_its_image_in_the_moment() {
    let reference = Sierra168International;
    let lift_nodes: Vec<(f64, usize)> = expected::NODES
        .iter()
        .find(|n| n.0 == reference.name() && n.1 == "lift_force")
        .unwrap()
        .3
        .iter()
        .map(|node| (node.mach, node.count))
        .collect();
    let (lift_sd, moment_sd) = (0.12, 0.03);
    for delta in [0.25, -0.125, 0.0] {
        let borrowed = reference
            .borrow_for(&own_with_center_of_gravity_from_nose(
                reference,
                2.44 + delta,
            ))
            .unwrap();
        let terms = borrowed
            .node_scatter_uncertainties(lift_sd, moment_sd)
            .unwrap();
        let terms = terms.terms();
        assert_eq!(terms.len(), 1 + lift_nodes.len());

        // Term 0: the reference's own node scatter of C_Mα.
        let [(kind, moment)] = terms[0].members() else {
            panic!("one member");
        };
        assert_eq!(*kind, CoefficientKind::OverturningMoment);
        assert_eq!(
            moment,
            &reference
                .node_scatter_uncertainty(Coefficient::OverturningMoment, moment_sd)
                .unwrap()
        );
        assert_eq!(moment.across_mach(), MachCorrelation::Independent);

        // One term for each lift force node.
        let mut lift_sum = vec![0.0; lift_nodes.len()];
        for (index, term) in terms[1..].iter().enumerate() {
            let members = term.members();
            assert_eq!(members.len(), if delta == 0.0 { 1 } else { 2 });
            let error = lift_sd / (lift_nodes[index].1 as f64).sqrt();
            for (member, scale) in members.iter().zip([1.0, delta]) {
                assert_eq!(
                    member.0,
                    if scale == 1.0 {
                        CoefficientKind::LiftForce
                    } else {
                        CoefficientKind::OverturningMoment
                    }
                );
                assert_eq!(member.1.scale(), CoefficientScale::Absolute);
                assert_eq!(member.1.across_mach(), MachCorrelation::Full);
                let points = member.1.profile().points();
                assert_eq!(points.len(), lift_nodes.len());
                for (knot, (point, node)) in points.iter().zip(&lift_nodes).enumerate() {
                    assert_eq!(point.0, node.0);
                    let expected = if knot == index { scale * error } else { 0.0 };
                    assert!((point.1 - expected).abs() <= 1e-15, "{point:?}");
                }
            }
            for (sum, point) in lift_sum.iter_mut().zip(members[0].1.profile().points()) {
                *sum += point.1;
            }
        }
        // Together: the knots of the reference's own node scatter of C_Lα.
        let own = reference
            .node_scatter_uncertainty(Coefficient::LiftForce, lift_sd)
            .unwrap();
        for (sum, point) in lift_sum.iter().zip(own.profile().points()) {
            assert!((sum - point.1).abs() <= 1e-15);
        }

        // The shift: σ C_Nα at the nodes of the normal force, one deviate.
        let shift = borrowed.shift_uncertainty(0.05).unwrap();
        assert_eq!(shift.scale(), CoefficientScale::Absolute);
        assert_eq!(shift.across_mach(), MachCorrelation::Full);
        let normal = expected_normal_force(reference.name());
        assert_eq!(shift.profile().points().len(), normal.len());
        for (point, node) in shift.profile().points().iter().zip(&normal) {
            assert_eq!(point.0, node.0);
            assert!((point.1 - 0.05 * node.1).abs() <= 1e-15);
        }
    }
}

/// A caller's .308 bullet with the borrowed tables and SPIN-73 estimates
/// of its own geometry for the spin damping, the Magnus force and the
/// Magnus moment. All inputs are illustrative.
fn borrowed_shot(
    model: Model,
    muzzle_feet_per_second: f64,
) -> (Shot<G7Drag, StandardAtmosphere>, BorrowedCoefficients) {
    let reference = Sierra168International;
    let own = own_with_center_of_gravity_from_nose(reference, 2.44 + 0.05);
    let borrowed = reference.borrow_for(&own).unwrap();
    let physical = reference.physical_characteristics();
    let twist = Twist::right_hand(Length::from_inches(12.0)).unwrap();
    let spin = borrowed.apply_to(physical.spin_properties(twist).unwrap());
    let geometry = Spin73Geometry::new(physical.reference_diameter(), 3.98, 2.26, 2.49)
        .unwrap()
        .with_boattail(0.51)
        .unwrap();
    let spin = estimate_coefficients(&geometry)
        .apply_to(
            spin,
            &[
                Spin73Coefficient::SpinDamping,
                Spin73Coefficient::MagnusForce,
                Spin73Coefficient::MagnusMoment,
            ],
            Interpolation::Linear,
        )
        .unwrap();
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        physical.mass(),
        physical.reference_diameter(),
        1.0,
    )
    .unwrap()
    .with_spin(spin);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(muzzle_feet_per_second),
    )
    .with_model(model);
    (shot, borrowed)
}

const BORROWED: [CoefficientKind; 2] = [
    CoefficientKind::OverturningMoment,
    CoefficientKind::LiftForce,
];
const ESTIMATED: [CoefficientKind; 3] = [
    CoefficientKind::SpinDamping,
    CoefficientKind::MagnusMoment,
    CoefficientKind::MagnusForce,
];

/// `apply_to` sets exactly the two tables, and every trajectory point of
/// every model says which coefficients are borrowed and which estimated.
#[test]
fn results_say_which_coefficients_are_borrowed() {
    let models = [
        Model::PointMass,
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::Classical,
        },
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::Bradley,
        },
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        },
    ];
    let ranges = [
        Length::from_meters(0.0),
        Length::from_meters(150.0),
        Length::from_meters(300.0),
    ];
    for model in models {
        // Mach 2.06 at the muzzle: inside the borrowed range.
        let (shot, borrowed) = borrowed_shot(model, 2300.0);
        let spin: &SpinProperties = shot.projectile().spin().unwrap();
        // Exactly the two tables are the borrowed ones.
        assert_eq!(
            spin.overturning_moment().unwrap(),
            borrowed.overturning_moment_table()
        );
        assert_eq!(spin.lift_force().unwrap(), borrowed.lift_force_table());
        let name = CoefficientOrigin::Borrowed {
            reference: "168 Grain Sierra International".into(),
        };
        for kind in BORROWED {
            assert_eq!(spin.coefficient_origin(kind), Some(&name));
        }
        for kind in ESTIMATED {
            assert_eq!(
                spin.coefficient_origin(kind),
                Some(&CoefficientOrigin::Estimated {
                    method: EstimationMethod::Spin73
                })
            );
        }
        assert_eq!(spin.coefficient_origin(CoefficientKind::PitchDamping), None);

        let origins = shot.coefficient_origins();
        assert_eq!(origins.borrowed().collect::<Vec<_>>(), BORROWED);
        let mut estimated: Vec<_> = origins.estimated().collect();
        estimated.sort_by_key(|kind| ESTIMATED.iter().position(|k| k == kind));
        assert_eq!(estimated, ESTIMATED);
        let rows = shot.trajectory(&ranges).unwrap();
        assert_eq!(rows.len(), 3);
        for row in &rows {
            assert_eq!(row.coefficient_origins, origins, "{model:?}");
            assert!(!row.coefficient_origins.is_all_given());
        }
    }
}

/// A Monte Carlo analysis and an error budget with all the terms of the
/// borrowing keep the record, although every sample changes the values of
/// the borrowed tables.
#[test]
fn analyses_say_which_coefficients_are_borrowed() {
    let (shot, borrowed) = borrowed_shot(
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        },
        2300.0,
    );
    let terms = borrowed
        .node_scatter_uncertainties(0.12, 0.03)
        .unwrap()
        .with(
            CoefficientKind::OverturningMoment,
            borrowed.shift_uncertainty(0.05).unwrap(),
        );
    let target = Target::new(
        Length::from_meters(300.0),
        TargetShape::Circle {
            radius: Length::from_meters(5.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_failed_samples(FailedSamples::Count);
    let mut rng = ChaCha20Rng::seed_from_u64(20_261_222);
    let result = analysis.monte_carlo(200, &mut || rng.next_u64()).unwrap();
    assert_eq!(result.samples, 200);
    assert!(result.failures.is_empty());
    assert_eq!(result.coefficient_origins, shot.coefficient_origins());
    assert_eq!(
        result.coefficient_origins.borrowed().collect::<Vec<_>>(),
        BORROWED
    );
    assert_eq!(result.coefficient_origins.estimated().count(), 3);
    // The samples differ: the tables were changed.
    let spread = result.percentile(0.95).unwrap().windage.meters()
        - result.percentile(0.05).unwrap().windage.meters();
    assert!(spread > 0.0);

    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.coefficient_origins, shot.coefficient_origins());
    // One row for each term: the C_Mα scatter, each C_Lα node, the shift.
    assert_eq!(
        budget.contributions.len(),
        1 + borrowed.nodes(Coefficient::LiftForce).len() + 1
    );
}

/// Nothing exists outside the borrowed Mach range: the tables return an
/// error there, and a shot launched above it stops with the same error
/// instead of extrapolating.
#[test]
fn nothing_is_extrapolated_beyond_the_borrowed_range() {
    let model = Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::Classical,
    };
    let (shot, borrowed) = borrowed_shot(model, 2300.0);
    let (low, high) = borrowed.mach_range();
    assert_eq!((low, high), (0.753, 2.2105));
    for table in [
        borrowed.overturning_moment_table(),
        borrowed.lift_force_table(),
    ] {
        assert!(table.coefficient(low).is_ok());
        assert!(table.coefficient(high).is_ok());
        for mach in [low - 1e-9, high + 1e-9, 0.5, 2.5, 3.0] {
            let Err(openballistics::Error::MachOutOfRange { mach: at, min, max }) =
                table.coefficient(mach)
            else {
                panic!("a value at Mach {mach}");
            };
            assert_eq!((at, min, max), (mach, low, high));
        }
    }
    let ranges = [Length::from_meters(100.0)];
    assert!(shot.trajectory(&ranges).is_ok());
    // 2600 ft/s is Mach 2.33 at sea level, above the range.
    let (fast, _) = borrowed_shot(model, 2600.0);
    assert!(matches!(
        fast.trajectory(&ranges),
        Err(openballistics::Error::MachOutOfRange { .. })
    ));
    // The point-mass model does not read the tables and runs.
    let (point_mass, _) = borrowed_shot(Model::PointMass, 2600.0);
    assert!(point_mass.trajectory(&ranges).is_ok());
}

/// The three references of 7.62 mm for one body: the differences are the
/// body's dimensions minus each sketch's, by subtraction of the printed
/// numbers (Figures 3 to 5 of BRL-MR-3733 and Table 1).
#[test]
fn differences_are_own_minus_reference() {
    // The 168 Grain Sierra International as the caller's body: 3.98, 2.26,
    // 7.00 R, 0.25, 0.51, 13°; centre of gravity 1.54 from the base.
    let own = own_like(Sierra168International);
    // (reference, total, nose, ogive radius, meplat, boattail, angle,
    // centre of gravity from the nose).
    let sketches = [
        (M118Match, 4.19, 2.16, 7.00, 0.18, 0.74, 9.5, 4.19 - 1.80),
        (
            Sierra190Matchking,
            4.31,
            2.09,
            8.80,
            0.21,
            0.69,
            11.0,
            4.31 - 1.81,
        ),
        (
            ApitM20BurntTracer,
            4.46,
            2.56,
            8.77,
            0.18,
            0.78,
            9.0,
            4.46 - 1.88,
        ),
    ];
    for (reference, total, nose, radius, meplat, boattail, angle, from_nose) in sketches {
        let borrowed = reference.borrow_for(&own).unwrap();
        let differences = borrowed.differences();
        let close = |value: f64, expected: f64| (value - expected).abs() <= 1e-12;
        assert!(close(differences.total_length_calibers(), 3.98 - total));
        assert!(close(differences.nose_length_calibers(), 2.26 - nose));
        assert!(close(
            differences.boattail_length_calibers(),
            0.51 - boattail
        ));
        assert!(close(
            differences.boattail_angle().unwrap().degrees(),
            13.0 - angle
        ));
        assert!(close(
            differences.meplat_diameter_calibers().unwrap(),
            0.25 - meplat
        ));
        assert!((differences.ogive_radius_calibers().unwrap() - (7.00 - radius)).abs() <= 1e-9);
        assert!(close(
            differences.reference_center_of_gravity_from_nose_calibers(),
            from_nose
        ));
        assert!(close(
            differences.own_center_of_gravity_from_nose_calibers(),
            3.98 - 1.54
        ));
        assert!(close(
            differences.center_of_gravity_shift().calibers(),
            (3.98 - 1.54) - from_nose
        ));
        assert_eq!(differences.center_of_gravity_shift(), borrowed.shift());
        let ratio = 7.82
            / reference
                .physical_characteristics()
                .reference_diameter()
                .millimeters();
        assert!(close(differences.diameter_ratio(), ratio));
    }
}

/// Repeating the transfer for another centre of gravity with the normal
/// force of the borrowing gives a table marked as borrowed, also from the
/// reference's own (unmarked) moment table: the stronger origin of the two
/// inputs is kept. With the reference's own normal force table, which is
/// that projectile's measurement and unmarked, nothing marks the result.
#[test]
fn a_repeated_transfer_with_the_borrowed_normal_force_is_borrowed() {
    for reference in [M118Match, Sierra168International, BallM33] {
        let own = own_like(reference);
        let borrowed = reference.borrow_for(&own).unwrap();
        let marked = CoefficientOrigin::Borrowed {
            reference: reference.name().into(),
        };
        assert_eq!(borrowed.normal_force_table().origin(), &marked);
        let moment = reference
            .coefficient_table(Coefficient::OverturningMoment)
            .unwrap();
        assert_eq!(moment.origin(), &CoefficientOrigin::Given);
        let shift = CenterOfGravityShift::from_calibers(0.0625).unwrap();
        let again = transfer_moment_coefficient(
            &moment,
            borrowed.normal_force_table(),
            shift,
            Interpolation::Linear,
        )
        .unwrap();
        assert_eq!(again.origin(), &marked);
        // The values are those of the transfer with the unmarked table.
        let unmarked = transfer_moment_coefficient(
            &moment,
            &reference.normal_force_table().unwrap(),
            shift,
            Interpolation::Linear,
        )
        .unwrap();
        assert_eq!(unmarked.origin(), &CoefficientOrigin::Given);
        assert_eq!(
            again.points().collect::<Vec<_>>(),
            unmarked.points().collect::<Vec<_>>()
        );
        // Set on spin properties, the repeated transfer is reported.
        let spin = reference
            .spin_properties(Twist::right_hand(Length::from_meters(0.3)).unwrap())
            .unwrap()
            .with_overturning_moment(again);
        assert_eq!(
            spin.coefficient_origins().borrowed().collect::<Vec<_>>(),
            [CoefficientKind::OverturningMoment]
        );
    }
}

/// The largest total angle of attack that the reports print for a round
/// inside a lift force node, for each projectile, and the size of the
/// factor cos α_t that the normal force leaves out there: the numbers the
/// documentation of `ReferenceProjectile::normal_force_table` quotes.
///
/// The expected values were computed outside this crate from the printed
/// cells of the rounds (α_t, C_Lα, C_D), with the arithmetic written here:
/// (1 − cos α_t) C_Lα for the round, over the node's C_Lα + mean C_D, and
/// times 0.11 calibre over the C_Mα table at the node's Mach number.
#[test]
fn the_documented_largest_yaw_of_the_lift_rounds_is_that_of_the_data() {
    // (projectile, largest printed α_t in degrees, its round).
    let expected = [
        (M118Match, 10.80, "13930"),
        (Sierra190Matchking, 18.29, "13931"),
        (Sierra168International, 7.79, "13924"),
        (BallM33, 3.54, "18896"),
        (ReferenceProjectile::ApiM8, 5.00, "18926"),
        (ApitM20BurntTracer, 2.55, "13559"),
        (ReferenceProjectile::BallSs109, 4.82, "16246"),
        (ReferenceProjectile::BallM855, 6.04, "16243"),
        (TracerL110, 6.14, "16234"),
        (ReferenceProjectile::TracerM856, 7.59, "16247"),
    ];
    let mut checked = 0;
    for reference in ReferenceProjectile::all() {
        if reference.rounds().is_empty() {
            continue;
        }
        let nodes = reference.nodes(Coefficient::LiftForce).unwrap();
        let mut largest: Option<(f64, &str)> = None;
        let mut largest_term = 0.0_f64;
        for node in &nodes {
            for label in node.round_labels() {
                let round = reference
                    .rounds()
                    .iter()
                    .find(|round| round.label() == label)
                    .unwrap();
                let degrees = round.printed_total_yaw().value();
                assert!((round.total_yaw().degrees() - degrees).abs() < 1e-12);
                let term = (1.0 - degrees.to_radians().cos()) * round.lift_force().value().unwrap();
                largest_term = largest_term.max(term);
                if largest.is_none_or(|(other, _)| degrees > other) {
                    largest = Some((degrees, label));
                }
            }
        }
        let (degrees, label) = largest.unwrap();
        let &(_, expected_degrees, expected_label) = expected
            .iter()
            .find(|(projectile, _, _)| projectile == reference)
            .unwrap_or_else(|| panic!("{}", reference.name()));
        assert_eq!(degrees, expected_degrees, "{}", reference.name());
        assert_eq!(label, expected_label, "{}", reference.name());
        // The documented bound for the eight other projectiles.
        if ![M118Match, Sierra190Matchking].contains(reference) {
            assert!(degrees <= 7.79, "{}", reference.name());
            assert!(largest_term <= 0.02, "{}: {largest_term}", reference.name());
        }
        checked += 1;
    }
    assert_eq!(checked, 10);

    // The two documented cases: (projectile, round, 1 − cos in %, the term
    // in C_Nα, its share of the node's C_Nα in %, the change of a C_Mα
    // transferred by 0.11 calibre and its share of C_Mα in %).
    for (reference, label, factor, term, share, moment, moment_share) in [
        (
            Sierra190Matchking,
            "13931",
            5.05,
            0.0995,
            4.72,
            0.0109,
            0.31,
        ),
        (M118Match, "13930", 1.77, 0.0260, 1.59, 0.0029, 0.08),
    ] {
        let round = reference
            .rounds()
            .iter()
            .find(|round| round.label() == label)
            .unwrap();
        let yaw = round.printed_total_yaw().value().to_radians();
        let got_factor = 100.0 * (1.0 - yaw.cos());
        let got_term = (1.0 - yaw.cos()) * round.lift_force().value().unwrap();
        let node = reference
            .nodes(Coefficient::LiftForce)
            .unwrap()
            .into_iter()
            .find(|node| node.round_labels().any(|other| other == label))
            .unwrap();
        let drags: Vec<f64> = node
            .round_labels()
            .map(|other| {
                let round = reference
                    .rounds()
                    .iter()
                    .find(|round| round.label() == other)
                    .unwrap();
                round.drag().value().unwrap()
            })
            .collect();
        let normal = node.value() + drags.iter().sum::<f64>() / drags.len() as f64;
        let measured = reference
            .coefficient_table(Coefficient::OverturningMoment)
            .unwrap()
            .coefficient(node.mach())
            .unwrap();
        assert!((got_factor - factor).abs() < 0.005, "{got_factor}");
        assert!((got_term - term).abs() < 5e-5, "{got_term}");
        assert!((100.0 * got_term / normal - share).abs() < 0.005);
        assert!((0.11 * got_term - moment).abs() < 5e-5);
        assert!((100.0 * 0.11 * got_term / measured - moment_share).abs() < 0.005);
    }
}

/// The pooled scatter of repeat shots as a share of the node values, as
/// the documentation of `BorrowedCoefficients` quotes it: the pooled
/// standard deviation over the largest and over the smallest node value of
/// the same projectile's table. Also the bound quoted for the product of
/// the errors of the shift and of the normal force:
/// (pooled C_Lα scatter / √n / C_Nα)² at the lift force nodes.
///
/// The expected values were computed outside this crate from the printed
/// cells of the rounds (pooled within nodes of two rounds or more).
#[test]
fn the_documented_scatter_shares_are_those_of_the_data() {
    // (projectile, lowest and highest share of C_Mα in %, of C_Lα in %,
    // largest product ratio in %); NaN where no node has two rounds.
    let none = f64::NAN;
    let expected = [
        (M118Match, 0.55, 0.73, 3.28, 5.93, 0.136),
        (Sierra190Matchking, 0.39, 0.49, 9.13, 16.82, 2.386),
        (Sierra168International, 1.54, 1.93, 3.73, 7.22, 0.419),
        (BallM33, 1.44, 2.10, 5.07, 8.31, 0.575),
        (ReferenceProjectile::ApiM8, 1.24, 2.09, 5.60, 9.94, 0.816),
        (ApitM20BurntTracer, 0.34, 0.49, 7.12, 13.17, 1.468),
        (
            ReferenceProjectile::BallSs109,
            0.50,
            0.60,
            5.01,
            8.27,
            0.293,
        ),
        (ReferenceProjectile::BallM855, 0.94, 1.13, none, none, none),
        (TracerL110, 5.09, 5.42, none, none, none),
        (
            ReferenceProjectile::TracerM856,
            0.31,
            0.40,
            1.46,
            2.18,
            0.035,
        ),
    ];
    let shares = |reference: ReferenceProjectile, coefficient| {
        let scatter = reference.repeat_shot_scatter(coefficient).ok()?;
        let values: Vec<f64> = reference
            .nodes(coefficient)
            .unwrap()
            .iter()
            .map(|node| node.value().abs())
            .collect();
        let smallest = values.iter().copied().fold(f64::INFINITY, f64::min);
        let largest = values.iter().copied().fold(0.0, f64::max);
        let deviation = scatter.standard_deviation();
        Some((100.0 * deviation / largest, 100.0 * deviation / smallest))
    };
    let close = |got: Option<f64>, expected: f64, context: &str| match got {
        Some(got) => assert!((got - expected).abs() < 0.005, "{context}: {got}"),
        None => assert!(expected.is_nan(), "{context}"),
    };
    for (reference, moment_low, moment_high, lift_low, lift_high, product) in expected {
        let name = reference.name();
        let moment = shares(reference, Coefficient::OverturningMoment);
        close(moment.map(|m| m.0), moment_low, name);
        close(moment.map(|m| m.1), moment_high, name);
        let lift = shares(reference, Coefficient::LiftForce);
        close(lift.map(|l| l.0), lift_low, name);
        close(lift.map(|l| l.1), lift_high, name);

        // (σ_N / C_Nα)² with σ_N the pooled scatter over √n.
        let ratio = reference
            .repeat_shot_scatter(Coefficient::LiftForce)
            .ok()
            .map(|scatter| {
                let normal = reference.normal_force_table().unwrap();
                reference
                    .nodes(Coefficient::LiftForce)
                    .unwrap()
                    .iter()
                    .map(|node| {
                        let deviation = scatter.standard_deviation() / (node.count() as f64).sqrt();
                        100.0 * (deviation / normal.coefficient(node.mach()).unwrap()).powi(2)
                    })
                    .fold(0.0, f64::max)
            });
        match ratio {
            Some(ratio) => assert!((ratio - product).abs() < 0.0005, "{name}: {ratio}"),
            None => assert!(product.is_nan(), "{name}"),
        }
    }
    // The documented ranges: 0.3 to 2.1 % and 5.1 to 5.4 % of C_Mα; 1.5 to
    // 2.2 %, 9 to 17 % and 3 to 13 % of C_Lα; at most 2.4 %, 1.5 % and
    // below 1 % for the product.
    let others: Vec<_> = expected.iter().filter(|row| row.0 != TracerL110).collect();
    assert!(others.iter().all(|row| row.1 >= 0.25 && row.2 < 2.15));
    let middle: Vec<_> = expected
        .iter()
        .filter(|row| {
            !row.3.is_nan()
                && row.0 != Sierra190Matchking
                && row.0 != ReferenceProjectile::TracerM856
        })
        .collect();
    assert_eq!(middle.len(), 6);
    assert!(middle.iter().all(|row| row.3 >= 2.5 && row.4 < 13.5));
    assert!(
        expected
            .iter()
            .filter(|row| !row.5.is_nan()
                && row.0 != Sierra190Matchking
                && row.0 != ApitM20BurntTracer)
            .all(|row| row.5 < 1.0)
    );
}
