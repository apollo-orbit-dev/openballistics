// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

//! One projectile of the crate predicted from another by borrowing.
//!
//! **This test documents the measured disagreement between projectiles. It
//! is not an accuracy of the method**, and it validates the borrowing for
//! no projectile outside the ten of this crate: the pairs are few, and the
//! errors it records are as large as 26 %.
//!
//! What it does check is that the library forms the borrowed tables as
//! stated: every predicted node agrees with a computation that shares no
//! code with the library (`expected/pairs.rs`; see its header for where
//! its numbers come from), and the statistics of the documentation's
//! table follow from those nodes.

mod support;

#[path = "expected/pairs.rs"]
mod pairs;

use openballistics_data::{
    Coefficient, STUDY_SPAN_BOATTAIL_ANGLE_DEGREES, STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
    STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS, STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS,
    STUDY_SPAN_NOSE_LENGTH_CALIBERS, STUDY_SPAN_OGIVE_RADIUS_CALIBERS,
    STUDY_SPAN_TOTAL_LENGTH_CALIBERS,
};

use support::{named, own_like};

/// Agreement asked of each predicted node, relative: the two computations
/// interpolate and add in a different order, which costs a few units in
/// the last place.
const NODE_TOLERANCE: f64 = 1e-12;

fn close(value: f64, expected: f64) -> bool {
    (value - expected).abs() <= NODE_TOLERANCE * expected.abs().max(1.0)
}

/// Mean, root mean square and largest (by magnitude) of the relative
/// errors (predicted − measured)/measured of the nodes of a band.
fn cell(nodes: &[(f64, f64, f64)], high: bool) -> Option<(usize, f64, f64, f64)> {
    let errors: Vec<f64> = nodes
        .iter()
        .filter(|&&(mach, _, _)| (mach >= 1.2) == high)
        .map(|&(_, measured, predicted)| (predicted - measured) / measured)
        .collect();
    if errors.is_empty() {
        return None;
    }
    let count = errors.len() as f64;
    let mean = errors.iter().sum::<f64>() / count;
    let rms = (errors.iter().map(|e| e * e).sum::<f64>() / count).sqrt();
    let worst = errors.iter().copied().fold(
        0.0,
        |worst: f64, e| if e.abs() > worst.abs() { e } else { worst },
    );
    Some((errors.len(), mean, rms, worst))
}

fn assert_cell(
    found: Option<(usize, f64, f64, f64)>,
    expected: Option<&pairs::Cell>,
    context: &str,
) {
    match (found, expected) {
        (None, None) => {}
        (Some((count, mean, rms, worst)), Some(expected)) => {
            assert_eq!(count, expected.count, "{context}");
            assert!((mean - expected.mean).abs() <= 1e-11, "{context}: mean");
            assert!((rms - expected.rms).abs() <= 1e-11, "{context}: rms");
            assert!((worst - expected.worst).abs() <= 1e-11, "{context}: worst");
        }
        (found, _) => panic!("{context}: {found:?}"),
    }
}

#[test]
fn every_predicted_node_matches_the_independent_computation() {
    assert_eq!(pairs::PAIRS.len(), 22);
    let mut moment_nodes = 0;
    let mut lift_nodes = 0;
    for pair in pairs::PAIRS {
        let context = format!("{} -> {}", pair.reference, pair.target);
        let reference = named(pair.reference);
        let target = named(pair.target);
        let borrowed = reference.borrow_for(&own_like(target)).unwrap();
        let (low, high) = borrowed.mach_range();

        // The shift and the differences in length.
        assert!(
            (borrowed.shift().calibers() - pair.shift).abs() <= 1e-12,
            "{context}: shift {}",
            borrowed.shift().calibers()
        );
        let differences = borrowed.differences();
        assert!(
            (differences.total_length_calibers() - pair.total_length_difference).abs() <= 1e-12
        );
        assert!((differences.nose_length_calibers() - pair.nose_length_difference).abs() <= 1e-12);
        assert!(
            (differences.boattail_length_calibers() - pair.boattail_length_difference).abs()
                <= 1e-12
        );

        // The overturning moment: every node of the target inside the
        // borrowed range is in the fixture, and no other.
        let own_table = reference
            .coefficient_table(Coefficient::OverturningMoment)
            .unwrap();
        let target_nodes: Vec<_> = target
            .nodes(Coefficient::OverturningMoment)
            .unwrap()
            .into_iter()
            .filter(|node| node.mach() >= low && node.mach() <= high)
            .collect();
        assert_eq!(
            target_nodes.len(),
            pair.overturning_moment.len(),
            "{context}"
        );
        let mut unchanged = Vec::new();
        let mut transferred = Vec::new();
        for (node, expected) in target_nodes.iter().zip(pair.overturning_moment) {
            assert_eq!(node.mach(), expected.mach, "{context}");
            assert_eq!(node.value(), expected.measured, "{context}");
            let as_is = own_table.coefficient(node.mach()).unwrap();
            let moved = borrowed
                .overturning_moment_table()
                .coefficient(node.mach())
                .unwrap();
            assert!(close(as_is, expected.unchanged), "{context}: {as_is}");
            assert!(
                close(moved, expected.transferred),
                "{context} at Mach {}: {moved} against {}",
                node.mach(),
                expected.transferred
            );
            unchanged.push((node.mach(), node.value(), as_is));
            transferred.push((node.mach(), node.value(), moved));
            moment_nodes += 1;
        }

        // The lift force: the fixture compares over the whole Mach range of
        // the reference's lift force nodes. The borrowed table is cut to
        // the range it shares with the overturning moment and is the
        // reference's own table there; a node of the target outside that
        // range is compared with the reference's own table, and the
        // borrowed table has no value for it.
        let own_lift = reference.coefficient_table(Coefficient::LiftForce).unwrap();
        let (lift_low, lift_high) = own_lift.mach_range();
        let target_lift: Vec<_> = target
            .nodes(Coefficient::LiftForce)
            .unwrap()
            .into_iter()
            .filter(|node| node.mach() >= lift_low && node.mach() <= lift_high)
            .collect();
        assert_eq!(target_lift.len(), pair.lift_force.len(), "{context}");
        let mut lift = Vec::new();
        for (node, expected) in target_lift.iter().zip(pair.lift_force) {
            assert_eq!(node.mach(), expected.mach, "{context}");
            assert_eq!(node.value(), expected.measured, "{context}");
            let as_is = own_lift.coefficient(node.mach()).unwrap();
            assert!(close(as_is, expected.unchanged), "{context}: {as_is}");
            assert_eq!(expected.transferred, expected.unchanged);
            let borrowed_value = borrowed.lift_force_table().coefficient(node.mach());
            if node.mach() >= low && node.mach() <= high {
                assert!(
                    close(borrowed_value.unwrap(), expected.unchanged),
                    "{context}"
                );
            } else {
                assert!(matches!(
                    borrowed_value,
                    Err(openballistics::Error::MachOutOfRange { .. })
                ));
            }
            lift.push((node.mach(), node.value(), as_is));
            lift_nodes += 1;
        }

        // The statistics of the documentation's table, from the library's
        // values.
        assert_cell(
            cell(&unchanged, true),
            pair.moment_unchanged_high.as_ref(),
            &format!("{context}: unchanged, M >= 1.2"),
        );
        assert_cell(
            cell(&transferred, true),
            pair.moment_transferred_high.as_ref(),
            &format!("{context}: transferred, M >= 1.2"),
        );
        assert_cell(
            cell(&transferred, false),
            pair.moment_transferred_low.as_ref(),
            &format!("{context}: transferred, M < 1.2"),
        );
        assert_cell(
            cell(&lift, true),
            pair.lift_high.as_ref(),
            &format!("{context}: lift, M >= 1.2"),
        );
        assert_cell(
            cell(&lift, false),
            pair.lift_low.as_ref(),
            &format!("{context}: lift, M < 1.2"),
        );
    }
    assert!(
        moment_nodes > 100 && lift_nodes > 90,
        "{moment_nodes} {lift_nodes}"
    );
}

/// One row of the table of the documentation (`BorrowedCoefficients` and
/// the README), typed from it: the five cells as mean / root mean square /
/// worst in percent and the number of nodes.
type Row = (
    &'static str,
    &'static str,
    [Option<(f64, f64, f64, usize)>; 5],
);

#[rustfmt::skip]
const DOCUMENTED: &[Row] = &[
    ("Ball, M33", "API, M8", [Some((3.3, 3.5, 5.2, 3)), Some((2.5, 2.8, 4.3, 3)), Some((0.7, 6.7, -12.1, 5)), Some((-5.6, 7.2, -10.4, 3)), Some((1.9, 4.7, 7.2, 4))]),
    ("Ball, M33", "APIT, M20 (Burnt Tracer)", [Some((12.7, 12.7, 13.9, 5)), Some((4.5, 4.6, 5.4, 5)), Some((5.1, 5.9, 10.2, 5)), Some((0.9, 11.9, 21.1, 5)), Some((7.2, 8.5, 13.4, 3))]),
    ("API, M8", "Ball, M33", [Some((-2.8, 2.9, -4.4, 4)), Some((-2.0, 2.2, -3.5, 4)), Some((2.2, 6.2, 10.4, 3)), Some((2.0, 5.4, 7.3, 4)), Some((0.1, 3.6, -4.8, 3))]),
    ("API, M8", "APIT, M20 (Burnt Tracer)", [Some((9.8, 9.9, 11.1, 5)), Some((2.3, 2.9, 3.8, 5)), Some((7.0, 9.5, 15.9, 4)), Some((2.9, 13.8, 26.1, 5)), Some((3.9, 6.2, 9.0, 3))]),
    ("APIT, M20 (Burnt Tracer)", "Ball, M33", [Some((-11.1, 11.2, -11.9, 3)), Some((-4.6, 4.7, -5.1, 3)), Some((-4.8, 4.8, -5.1, 3)), Some((-6.3, 8.4, -12.7, 3)), Some((-2.6, 6.3, -10.7, 3))]),
    ("APIT, M20 (Burnt Tracer)", "API, M8", [Some((-9.5, 9.5, -9.7, 2)), Some((-3.0, 3.1, -3.9, 2)), Some((-6.3, 8.4, -14.1, 3)), Some((-5.1, 12.8, -16.8, 2)), Some((-2.7, 4.2, -6.8, 3))]),
    ("Ball, SS-109", "Ball, M855", [Some((4.5, 4.5, 4.5, 1)), Some((-0.1, 0.1, -0.1, 1)), Some((1.7, 1.7, 2.0, 2)), Some((3.2, 3.2, 3.2, 1)), Some((-3.5, 3.6, -4.6, 2))]),
    ("Ball, M855", "Ball, SS-109", [Some((-4.8, 4.8, -5.2, 3)), Some((-0.4, 0.6, -0.8, 3)), Some((-5.2, 6.2, -8.6, 2)), Some((-5.4, 5.8, -7.5, 2)), Some((6.3, 7.9, 11.0, 2))]),
    ("M118 Match", "190 Grain Sierra Matchking", [Some((-7.5, 7.5, -9.2, 4)), Some((2.5, 2.5, 3.0, 4)), Some((1.7, 1.7, 1.7, 1)), Some((-2.7, 7.4, -14.6, 4)), Some((-8.4, 8.4, -8.4, 1))]),
    ("M118 Match", "168 Grain Sierra International", [Some((-3.7, 3.7, -4.3, 2)), Some((0.9, 1.0, 1.3, 2)), Some((6.3, 6.5, 7.8, 2)), Some((5.3, 8.1, 11.4, 2)), Some((-4.0, 4.2, -5.0, 2))]),
    ("190 Grain Sierra Matchking", "M118 Match", [Some((7.7, 7.7, 8.0, 2)), Some((-2.7, 2.8, -3.2, 2)), Some((-1.4, 1.7, -2.3, 2)), Some((-2.9, 2.9, -2.9, 1)), Some((15.1, 15.2, 17.3, 2))]),
    ("190 Grain Sierra Matchking", "168 Grain Sierra International", [Some((3.7, 3.8, 4.2, 2)), Some((-1.7, 1.9, -2.5, 2)), Some((4.5, 4.6, 5.6, 3)), Some((3.6, 6.2, 8.6, 2)), Some((11.8, 13.6, 19.1, 3))]),
    ("168 Grain Sierra International", "M118 Match", [Some((4.1, 4.2, 5.2, 3)), Some((-1.0, 1.1, -1.5, 3)), Some((-5.9, 6.1, -7.5, 2)), Some((-3.7, 7.6, -10.3, 2)), Some((5.1, 5.8, 8.0, 2))]),
    ("168 Grain Sierra International", "190 Grain Sierra Matchking", [Some((-4.4, 4.5, -5.2, 5)), Some((1.2, 1.7, 2.7, 5)), Some((-5.1, 5.1, -5.1, 1)), Some((-6.2, 8.0, -12.3, 4)), Some((-3.2, 3.2, -3.2, 1))]),
    ("Tracer, L110", "Tracer, M856", [Some((-10.3, 10.3, -10.3, 1)), Some((-10.3, 10.3, -10.3, 1)), None, Some((1.1, 1.1, 1.1, 1)), None]),
    ("Tracer, M856", "Tracer, L110", [Some((3.4, 6.0, 8.4, 2)), Some((3.4, 6.0, 8.4, 2)), None, Some((-5.1, 5.2, -6.2, 2)), None]),
    ("M118 Match", "Ball, M33", [Some((-20.0, 20.1, -21.0, 3)), Some((1.2, 2.0, 3.3, 3)), Some((-7.1, 8.6, -12.8, 3)), Some((6.0, 7.1, 10.6, 3)), Some((3.9, 4.6, 6.1, 3))]),
    ("Ball, M33", "M118 Match", [Some((26.4, 26.4, 27.5, 3)), Some((-0.5, 2.0, -2.6, 3)), Some((7.6, 7.8, 9.4, 2)), Some((-10.2, 10.2, -10.5, 2)), Some((1.7, 3.0, 4.1, 2))]),
    ("Ball, SS-109", "168 Grain Sierra International", [Some((-3.1, 3.8, -5.5, 3)), Some((-14.4, 14.4, -15.4, 3)), Some((-13.1, 13.2, -14.6, 2)), Some((8.1, 9.8, 15.2, 3)), Some((18.6, 19.1, 23.9, 3))]),
    ("168 Grain Sierra International", "Ball, SS-109", [Some((2.5, 2.6, 3.3, 2)), Some((14.2, 14.2, 14.8, 2)), Some((11.8, 11.8, 11.8, 1)), Some((-7.0, 7.0, -7.0, 1)), Some((-11.8, 11.8, -11.8, 1))]),
    ("Ball, SS-109", "Tracer, L110", [Some((10.0, 10.0, 10.7, 2)), Some((17.6, 17.6, 18.0, 2)), None, Some((-6.4, 6.4, -7.4, 2)), None]),
    ("Tracer, L110", "Ball, SS-109", [Some((-10.0, 10.0, -10.0, 1)), Some((-17.2, 17.2, -17.2, 1)), None, None, None]),
];

/// The table printed in the documentation is the independent computation
/// rounded to a tenth of a percent, row by row.
#[test]
fn the_documented_table_is_the_independent_computation_rounded() {
    assert_eq!(DOCUMENTED.len(), pairs::PAIRS.len());
    let tenth = |fraction: f64| (fraction * 1000.0).round() / 10.0;
    for &(reference, target, cells) in DOCUMENTED {
        let pair = pairs::PAIRS
            .iter()
            .find(|pair| pair.reference == reference && pair.target == target)
            .unwrap();
        let computed = [
            &pair.moment_unchanged_high,
            &pair.moment_transferred_high,
            &pair.moment_transferred_low,
            &pair.lift_high,
            &pair.lift_low,
        ];
        for (index, (documented, computed)) in cells.iter().zip(computed).enumerate() {
            let context = format!("{reference} -> {target}, cell {index}");
            match (documented, computed) {
                (None, None) => {}
                (Some((mean, rms, worst, count)), Some(computed)) => {
                    assert_eq!(*count, computed.count, "{context}");
                    assert_eq!(*mean, tenth(computed.mean), "{context}: mean");
                    assert_eq!(*rms, tenth(computed.rms), "{context}: rms");
                    assert_eq!(*worst, tenth(computed.worst), "{context}: worst");
                }
                _ => panic!("{context}"),
            }
        }
    }
}

/// The public spans are the largest differences within the three groups of
/// similar projectiles, as the independent computation finds them from the
/// sketches.
#[test]
fn the_spans_are_the_largest_differences_of_the_groups() {
    let spans = [
        STUDY_SPAN_TOTAL_LENGTH_CALIBERS,
        STUDY_SPAN_NOSE_LENGTH_CALIBERS,
        STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
        STUDY_SPAN_BOATTAIL_ANGLE_DEGREES,
        STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS,
        STUDY_SPAN_OGIVE_RADIUS_CALIBERS,
        STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS,
    ];
    for (span, expected) in spans.iter().zip(pairs::SPANS) {
        assert!(
            (span - expected).abs() <= 1e-12,
            "{span} against {expected}"
        );
    }
}

/// Every pair within those groups is inside every span and raises no
/// warning that a difference is outside the comparison; the pairs with a
/// difference at a span are among them.
#[test]
fn the_pairs_of_the_groups_are_within_the_spans() {
    let groups: [&[&str]; 3] = [
        &["Ball, M33", "API, M8", "APIT, M20 (Burnt Tracer)"],
        &["Ball, SS-109", "Ball, M855"],
        &[
            "M118 Match",
            "190 Grain Sierra Matchking",
            "168 Grain Sierra International",
        ],
    ];
    let mut pairs = 0;
    for group in groups {
        for reference in group {
            for target in group {
                if reference == target {
                    continue;
                }
                let borrowed = named(reference)
                    .borrow_for(&own_like(named(target)))
                    .unwrap();
                assert!(
                    borrowed.within_study_span(),
                    "{reference} -> {target}: {:?}",
                    borrowed.warnings()
                );
                pairs += 1;
            }
        }
    }
    assert_eq!(pairs, 14);
    // Outside the groups: the pair of different calibre, and the pairs
    // that are not similar.
    for (reference, target) in [
        ("M118 Match", "Ball, M33"),
        ("Ball, SS-109", "168 Grain Sierra International"),
        ("Ball, SS-109", "Tracer, L110"),
        ("Tracer, L110", "Tracer, M856"),
    ] {
        let borrowed = named(reference)
            .borrow_for(&own_like(named(target)))
            .unwrap();
        assert!(!borrowed.within_study_span(), "{reference} -> {target}");
    }
}
