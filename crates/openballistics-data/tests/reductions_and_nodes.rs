// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

//! The quantities derived from the printed tables: the squared yaws of a
//! round, the overturning moment reduced to zero yaw, and the measured
//! nodes.
//!
//! Origin of the expected values: hand arithmetic from the printed
//! numbers, written out in the test; and the values of `expected`,
//! computed from the printed tables independently of this crate, in
//! exact rational arithmetic (see that file).

mod expected;

use openballistics::drag::Interpolation;
use openballistics::units::Angle;
use openballistics_data::{
    Coefficient, CoefficientNode, Error, RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES,
    REPEAT_SHOT_MACH_WIDTH, ReferenceProjectile, Round, YawReduction,
};

use ReferenceProjectile::{
    ApiM8, ApitM20BurntTracer, ApitM20LiveTracer, BallM33, BallM855, BallSs109, M118Match,
    Sierra168International, Sierra190Matchking, TracerL110, TracerM856,
};

fn named(name: &str) -> ReferenceProjectile {
    *ReferenceProjectile::all()
        .iter()
        .find(|projectile| projectile.name() == name)
        .unwrap()
}

fn round(projectile: ReferenceProjectile, label: &str) -> &'static Round {
    projectile
        .rounds()
        .iter()
        .find(|round| round.label() == label)
        .unwrap()
}

fn coefficient(name: &str) -> Coefficient {
    match name {
        "overturning_moment" => Coefficient::OverturningMoment,
        "lift_force" => Coefficient::LiftForce,
        other => panic!("unknown coefficient {other}"),
    }
}

fn close(value: Option<f64>, expected: Option<f64>, tolerance: f64) -> bool {
    match (value, expected) {
        (Some(value), Some(expected)) => (value - expected).abs() <= tolerance,
        (None, None) => true,
        _ => false,
    }
}

/// Round 12135 of the 168 Grain Sierra International (BRL-MR-3733 Tables
/// 4 and 7): K_F = .0622, K_S = .0836, φ′_F = .0194, φ′_S = .0035,
/// C_Mα = 2.61, Mach 2.219, C_2 = −4.4 above Mach 1.
///
/// K_F² = 0.00386884, K_S² = 0.00698896, sum 0.01085780.
/// φ′_F K_F² − φ′_S K_S² = 7.5055496e-5 − 2.4461360e-5 = 5.0594136e-5;
/// divided by φ′_F − φ′_S = 0.0159: 0.0031820211.
/// δ_e² = 0.0108578000 + 0.0031820211 = 0.0140398211.
/// C_Mα0 = 2.61 + 4.4 × 0.0140398211 = 2.6717752.
#[test]
fn squared_yaws_and_zero_yaw_moment_of_a_supersonic_round_by_hand() {
    let r = round(Sierra168International, "12135");
    assert!((r.mean_squared_yaw().unwrap() - 0.010_857_80).abs() < 1e-10);
    assert!((r.effective_squared_yaw().unwrap() - 0.014_039_821_1).abs() < 1e-10);
    assert!((r.zero_yaw_overturning_moment().unwrap() - 2.671_775_2).abs() < 1e-7);
}

/// Round 13930 of the M118 (BRL-MR-3733 Tables 2 and 5), subsonic:
/// K_F = .1287, K_S = .1358, φ′_F = .0144, φ′_S = .0045, C_Mα = 3.16, Mach
/// .798, C_2 = −4.3 below Mach 1.
///
/// K_F² = 0.01656369, K_S² = 0.01844164, sum 0.03500533.
/// φ′_F K_F² − φ′_S K_S² = 2.38517136e-4 − 8.298738e-5 = 1.55529756e-4;
/// divided by 0.0099: 0.0157100764.
/// δ_e² = 0.0350053300 + 0.0157100764 = 0.0507154064.
/// C_Mα0 = 3.16 + 4.3 × 0.0507154064 = 3.3780762.
#[test]
fn squared_yaws_and_zero_yaw_moment_of_a_subsonic_round_by_hand() {
    let r = round(M118Match, "13930");
    assert!((r.mean_squared_yaw().unwrap() - 0.035_005_33).abs() < 1e-10);
    assert!((r.effective_squared_yaw().unwrap() - 0.050_715_406_4).abs() < 1e-10);
    assert!((r.zero_yaw_overturning_moment().unwrap() - 3.378_076_2).abs() < 1e-7);
}

/// Round 16230 of the SS-109 (BRL-MR-3476 Table 5): K_F = .0376,
/// K_S = .0497, so K_F² + K_S² = 0.00141376 + 0.00247009 = 0.00388385.
/// The report prints no cubic overturning moment coefficient, so there is
/// no zero-yaw value; nor for the caliber .50 rounds.
#[test]
fn rounds_of_the_other_reports_have_squared_yaws_but_no_reduction() {
    let r = round(BallSs109, "16230");
    assert!((r.mean_squared_yaw().unwrap() - 0.003_883_85).abs() < 1e-12);
    assert!(r.effective_squared_yaw().is_some());
    assert_eq!(r.zero_yaw_overturning_moment(), None);
    assert_eq!(BallSs109.overturning_moment_cubic_coefficient(), None);
    assert_eq!(round(BallM33, "18892").zero_yaw_overturning_moment(), None);
    assert_eq!(BallM33.overturning_moment_cubic_coefficient(), None);
}

/// The numbers the reports print for the dependence on yaw: C_2 on
/// Figures 24–26 of BRL-MR-3733 and C_Dδ² on pp. 12–13 of BRL-MR-3476.
#[test]
fn printed_yaw_coefficients() {
    let cubic = |projectile: ReferenceProjectile| {
        let c = projectile.overturning_moment_cubic_coefficient().unwrap();
        (c.supersonic(), c.subsonic())
    };
    assert_eq!(cubic(M118Match), (-5.0, -4.3));
    assert_eq!(cubic(Sierra190Matchking), (-5.6, -4.3));
    assert_eq!(cubic(Sierra168International), (-4.4, -4.3));
    let yaw_drag = |projectile: ReferenceProjectile| {
        let c = projectile.yaw_drag_coefficient().unwrap();
        (c.supersonic(), c.subsonic())
    };
    assert_eq!(yaw_drag(BallSs109), (7.0, 9.8));
    assert_eq!(yaw_drag(BallM855), (7.0, 9.8));
    assert_eq!(yaw_drag(TracerL110), (5.7, 6.4));
    assert_eq!(yaw_drag(TracerM856), (5.7, 6.4));
    for projectile in [
        M118Match,
        Sierra190Matchking,
        Sierra168International,
        BallM33,
        ApiM8,
        ApitM20BurntTracer,
        ApitM20LiveTracer,
    ] {
        assert_eq!(projectile.yaw_drag_coefficient(), None);
    }
}

/// Every round: the squared yaws and the zero-yaw overturning moment
/// against the independently computed values, including where they are
/// undefined.
#[test]
fn squared_yaws_of_every_round_match_the_independent_values() {
    assert_eq!(expected::YAWS.len(), 126);
    let mut index = 0;
    for projectile in ReferenceProjectile::all() {
        for round in projectile.rounds() {
            let yaw = &expected::YAWS[index];
            index += 1;
            assert_eq!(yaw.projectile, projectile.name());
            assert_eq!(yaw.label, round.label());
            assert_eq!(yaw.mach, round.mach());
            let label = round.label();
            assert!(
                close(round.mean_squared_yaw(), yaw.mean_squared, 1e-15),
                "{label}"
            );
            assert!(
                close(round.effective_squared_yaw(), yaw.effective_squared, 1e-15),
                "{label}"
            );
            assert!(
                close(
                    round.zero_yaw_overturning_moment(),
                    yaw.zero_yaw_overturning_moment,
                    1e-13
                ),
                "{label}"
            );
            // K_F² + K_S² is defined wherever both amplitudes are printed.
            assert_eq!(
                round.mean_squared_yaw().is_some(),
                round.fast_yaw_amplitude().value().is_some()
                    && round.slow_yaw_amplitude().value().is_some()
            );
        }
    }
    assert_eq!(index, expected::YAWS.len());
    // The largest effective squared yaw of BRL-MR-3733 is 0.145 (round
    // 13931, 18.29 degrees).
    let largest = [M118Match, Sierra190Matchking, Sierra168International]
        .iter()
        .flat_map(|projectile| projectile.rounds())
        .filter_map(Round::effective_squared_yaw)
        .fold(0.0, f64::max);
    assert!((largest - 0.144_791_667).abs() < 1e-9);
    assert_eq!(
        round(Sierra190Matchking, "13931").effective_squared_yaw(),
        Some(largest)
    );
}

/// The spread (highest minus lowest) of C_Mα within a group of repeat
/// shots, before and after the reduction to zero yaw.
fn spreads(node: &CoefficientNode) -> (f64, f64) {
    let raw: Vec<f64> = node
        .rounds()
        .iter()
        .map(|round| round.overturning_moment().value().unwrap())
        .collect();
    let lowest = raw.iter().copied().fold(f64::INFINITY, f64::min);
    let highest = raw.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    (highest - lowest, node.highest() - node.lowest())
}

/// Where a group of repeat shots of BRL-MR-3733 mixes small and large
/// yaw, the reduction to zero yaw brings the rounds together: the reason
/// for reducing before averaging. Spreads of C_Mα before and after,
/// computed independently of this crate (raw spreads are differences of
/// printed values):
///
/// | bullet, Mach | raw | reduced |
/// |---|---|---|
/// | 168 gr, 2.21 | 0.08 | 0.0378 |
/// | 168 gr, 1.80 | 0.05 | 0.0186 |
/// | M118, 0.80 | 0.19 | 0.0065 |
/// | M118, 1.40 | 0.09 | 0.0028 |
/// | M118, 1.09 | 0.09 | 0.0184 |
/// | 190 gr, 0.66 | 0.21 | 0.0234 |
///
/// The reduction does not always help, and the exceptions are recorded
/// here rather than hidden: the two 168 gr rounds near Mach 1.13 (1.79 and
/// 7.79 degrees) are 0.01 apart as printed and 0.1140 apart after it, and
/// the two near Mach 0.84 (both about 4 degrees) stay 0.19 apart.
#[test]
fn reduction_to_zero_yaw_collapses_repeat_shots_of_mixed_yaw() {
    let cases = [
        (Sierra168International, 2.212, 0.08, 0.0378),
        (Sierra168International, 1.797_75, 0.05, 0.0186),
        (M118Match, 0.8005, 0.19, 0.0065),
        (M118Match, 1.401, 0.09, 0.0028),
        (M118Match, 1.092, 0.09, 0.0184),
        (Sierra190Matchking, 0.656, 0.21, 0.0234),
        // The exceptions.
        (Sierra168International, 1.1345, 0.01, 0.1140),
        (Sierra168International, 0.8415, 0.19, 0.1933),
    ];
    for (projectile, mach, raw, reduced) in cases {
        let nodes = projectile.nodes(Coefficient::OverturningMoment).unwrap();
        let node = nodes
            .iter()
            .find(|node| (node.mach() - mach).abs() < 1e-9)
            .unwrap();
        let (raw_spread, reduced_spread) = spreads(node);
        assert!((raw_spread - raw).abs() < 1e-9, "{mach}: raw {raw_spread}");
        assert!(
            (reduced_spread - reduced).abs() < 5e-5,
            "{mach}: reduced {reduced_spread}"
        );
    }
}

/// Every node of every projectile and coefficient against the values
/// computed independently of this crate.
#[test]
fn nodes_match_the_independent_values() {
    assert_eq!(expected::NODES.len(), 20);
    let mut total = 0;
    let mut single = 0;
    let mut widest: f64 = 0.0;
    for &(name, coefficient_name, usable, expected_nodes) in expected::NODES {
        let projectile = named(name);
        let coefficient = coefficient(coefficient_name);
        let nodes = projectile.nodes(coefficient).unwrap();
        let context = format!("{name} {coefficient_name}");
        assert_eq!(nodes.len(), expected_nodes.len(), "{context}");
        let count: usize = nodes.iter().map(CoefficientNode::count).sum();
        assert_eq!(count, usable, "{context}: usable rounds");
        for (node, expected) in nodes.iter().zip(expected_nodes) {
            let context = format!("{context} at Mach {}", expected.mach);
            assert_eq!(node.coefficient(), coefficient);
            // Means of printed numbers are correctly rounded; the
            // reduced values carry a few rounding errors.
            assert_eq!(node.mach(), expected.mach, "{context}");
            assert!((node.value() - expected.value).abs() <= 1e-13, "{context}");
            assert_eq!(node.count(), expected.count, "{context}");
            assert!(
                (node.lowest() - expected.lowest).abs() <= 1e-13,
                "{context}"
            );
            assert!(
                (node.highest() - expected.highest).abs() <= 1e-13,
                "{context}"
            );
            assert_eq!(node.lowest_mach(), expected.lowest_mach, "{context}");
            assert_eq!(node.highest_mach(), expected.highest_mach, "{context}");
            assert!(
                (node.largest_total_yaw().degrees() - expected.largest_total_yaw_degrees).abs()
                    <= 1e-13,
                "{context}"
            );
            assert!(
                close(
                    node.largest_effective_squared_yaw(),
                    expected.largest_effective_squared_yaw,
                    1e-15
                ),
                "{context}"
            );
            let labels: Vec<&str> = node.round_labels().collect();
            assert_eq!(labels.join(" "), expected.rounds, "{context}");
            // Invariants of a node.
            assert!(node.lowest() <= node.value() && node.value() <= node.highest());
            assert!(node.lowest_mach() <= node.mach() && node.mach() <= node.highest_mach());
            assert_eq!(node.rounds().len(), node.count());
            for pair in node.rounds().windows(2) {
                assert!(pair[0].mach() <= pair[1].mach());
                assert!(pair[1].mach() - pair[0].mach() <= REPEAT_SHOT_MACH_WIDTH + 1e-12);
            }
            total += 1;
            if node.count() == 1 {
                single += 1;
                assert_eq!(node.lowest(), node.highest());
            }
            widest = widest.max(node.highest_mach() - node.lowest_mach());
        }
        for pair in nodes.windows(2) {
            assert!(pair[1].lowest_mach() - pair[0].highest_mach() > REPEAT_SHOT_MACH_WIDTH);
        }
    }
    // 120 nodes, 70 of them single rounds; the widest is the top node of
    // the API M8 (Mach 2.600 to 2.686).
    assert_eq!((total, single), (120, 70));
    assert!((widest - 0.086).abs() < 1e-12);
}

/// The number of nodes of each table, C_Mα then C_Lα.
#[test]
fn node_counts() {
    let counts = [
        (M118Match, 5, 4),
        (Sierra190Matchking, 8, 7),
        (Sierra168International, 6, 6),
        (BallM33, 10, 9),
        (ApiM8, 8, 7),
        (ApitM20BurntTracer, 10, 8),
        (BallSs109, 5, 4),
        (BallM855, 5, 5),
        (TracerL110, 2, 2),
        (TracerM856, 5, 4),
    ];
    for (projectile, moment, lift) in counts {
        assert_eq!(
            projectile
                .nodes(Coefficient::OverturningMoment)
                .unwrap()
                .len(),
            moment,
            "{}",
            projectile.name()
        );
        assert_eq!(
            projectile.nodes(Coefficient::LiftForce).unwrap().len(),
            lift,
            "{}",
            projectile.name()
        );
    }
}

/// Rounds 13941 and 13936 of the 168 Grain Sierra International are at
/// Mach .703 and .753, exactly the grouping width apart: not more than
/// it, so they form one node at Mach (.703 + .753)/2 = .728. (In binary
/// floating point .753 − .703 exceeds 0.05; the grouping is decided on
/// the printed decimals.)
#[test]
fn rounds_exactly_the_width_apart_are_one_node() {
    assert_eq!(REPEAT_SHOT_MACH_WIDTH, 0.05);
    let nodes = Sierra168International
        .nodes(Coefficient::OverturningMoment)
        .unwrap();
    let lowest = &nodes[0];
    assert_eq!(
        lowest.round_labels().collect::<Vec<_>>(),
        ["13941", "13936"]
    );
    assert_eq!(lowest.mach(), 0.728);
    assert_eq!(
        (lowest.lowest_mach(), lowest.highest_mach()),
        (0.703, 0.753)
    );
}

/// How the yaw of the rounds was treated, by report and coefficient, and
/// the limit of 6 degrees for the caliber .50 rounds: no node of those
/// contains a round at or above it (their tables have none between 5.00
/// and 7.34 degrees).
#[test]
fn yaw_treatment_is_reported_per_node() {
    for projectile in [M118Match, Sierra190Matchking, Sierra168International] {
        for node in projectile.nodes(Coefficient::OverturningMoment).unwrap() {
            assert_eq!(node.yaw_reduction(), YawReduction::ReducedToZeroYaw);
        }
        for node in projectile.nodes(Coefficient::LiftForce).unwrap() {
            assert_eq!(
                node.yaw_reduction(),
                YawReduction::NoSignificantYawDependenceReported
            );
            // As printed: the mean of printed values.
            let mean = node
                .rounds()
                .iter()
                .map(|round| round.lift_force().value().unwrap())
                .sum::<f64>()
                / node.count() as f64;
            assert!((node.value() - mean).abs() < 1e-14);
        }
    }
    for projectile in [BallSs109, BallM855, TracerL110, TracerM856] {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            for node in projectile.nodes(coefficient).unwrap() {
                assert_eq!(
                    node.yaw_reduction(),
                    YawReduction::NoSignificantYawDependenceReported
                );
            }
        }
    }
    assert_eq!(RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES, 6.0);
    let limit = Angle::from_degrees(RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES);
    let mut largest: f64 = 0.0;
    for projectile in [BallM33, ApiM8, ApitM20BurntTracer] {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            for node in projectile.nodes(coefficient).unwrap() {
                assert_eq!(
                    node.yaw_reduction(),
                    YawReduction::RangeValuesBelow { total_yaw: limit }
                );
                for round in node.rounds() {
                    assert!(round.printed_total_yaw().value() <= 5.0);
                    if let Some(yaw) = round.effective_squared_yaw() {
                        largest = largest.max(yaw);
                    }
                }
                if let Some(yaw) = node.largest_effective_squared_yaw() {
                    assert!(yaw <= 0.0104);
                }
            }
        }
    }
    // The largest effective squared yaw of a round used: 0.010358, round
    // 18926 of the API M8 (computed independently of this crate).
    assert!((largest - 0.010_357_92).abs() < 1e-8);
    // The API M8 fired six rounds above the limit; they are in the
    // tables of rounds and in no node.
    let above = ApiM8
        .rounds()
        .iter()
        .filter(|round| round.printed_total_yaw().value() >= 6.0)
        .count();
    assert_eq!(above, 6);
    assert_eq!(
        ApiM8
            .rounds()
            .iter()
            .filter(|round| round.overturning_moment().value().is_some())
            .count(),
        23
    );
}

/// The limit of 6 degrees is this library's choice. The reason given for
/// it is that the tables of BRL-MR-3810 have no round between 5.00 and
/// 7.34 degrees (Table 3, API M8: rounds 18926 and 18930), so that any
/// limit between the two gives the same nodes; the other two projectiles
/// have no round above 3.54 degrees (Table 2, round 18896) and 2.55
/// degrees (Table 4, round 13559).
#[test]
fn the_yaw_limit_falls_in_a_gap_of_the_printed_yaws() {
    let yaws = |projectile: ReferenceProjectile| -> Vec<f64> {
        let mut yaws: Vec<f64> = projectile
            .rounds()
            .iter()
            .map(|round| round.printed_total_yaw().value())
            .collect();
        yaws.sort_by(f64::total_cmp);
        yaws
    };
    let m8 = yaws(ApiM8);
    let below: Vec<f64> = m8.iter().copied().filter(|&yaw| yaw < 6.0).collect();
    let above: Vec<f64> = m8.iter().copied().filter(|&yaw| yaw >= 6.0).collect();
    assert_eq!(below.last(), Some(&5.0));
    assert_eq!(above.first(), Some(&7.34));
    assert_eq!(above.last(), Some(&13.57));
    assert_eq!(above.len(), 6);
    assert_eq!(round(ApiM8, "18926").printed_total_yaw().value(), 5.0);
    assert_eq!(round(ApiM8, "18930").printed_total_yaw().value(), 7.34);
    assert_eq!(yaws(BallM33).last(), Some(&3.54));
    assert_eq!(yaws(ApitM20BurntTracer).last(), Some(&2.55));
}

/// The largest yaw of a node, by hand for two nodes. The top C_Mα node of
/// the 168 Grain Sierra International holds rounds 12136, 12129, 12130
/// and 12135 (BRL-MR-3733 Table 4: 6.95, 1.04, 1.63 and 6.24 degrees):
/// 6.95. The API M8 node at Mach 1.148 holds rounds 18874, 18875 and
/// 18926 (BRL-MR-3810 Table 3: 1.84, 4.48 and 5.00 degrees): 5.00; it has
/// no largest effective squared yaw, since that of two of its rounds
/// cannot be formed, but it has a largest yaw.
#[test]
fn the_largest_yaw_of_a_node_is_that_of_its_rounds() {
    let nodes = Sierra168International
        .nodes(Coefficient::OverturningMoment)
        .unwrap();
    let top = &nodes[5];
    assert!((top.largest_total_yaw().degrees() - 6.95).abs() < 1e-13);
    let nodes = ApiM8.nodes(Coefficient::LiftForce).unwrap();
    let node = nodes
        .iter()
        .find(|node| node.round_labels().any(|label| label == "18926"))
        .unwrap();
    assert_eq!(
        node.round_labels().collect::<Vec<_>>(),
        ["18874", "18875", "18926"]
    );
    assert!((node.largest_total_yaw().degrees() - 5.0).abs() < 1e-13);
    assert_eq!(node.largest_effective_squared_yaw(), None);
    for projectile in ReferenceProjectile::all() {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            for node in projectile.nodes(coefficient).unwrap_or_default() {
                let largest = node
                    .rounds()
                    .iter()
                    .map(|round| round.printed_total_yaw().value())
                    .fold(0.0, f64::max);
                assert!((node.largest_total_yaw().degrees() - largest).abs() < 1e-13);
            }
        }
    }
}

/// The grouping value bounds the gap between neighbouring rounds, not the
/// span of a node. The widest node, found independently of this crate from
/// the printed tables, is the top C_Mα node of the API M8: rounds 18920, 18923, 18856, 18922 and
/// 18857 (BRL-MR-3810 Table 3), from Mach 2.600 to 2.686, a span of
/// 0.086, which the documentation of `REPEAT_SHOT_MACH_WIDTH` states.
#[test]
fn a_node_can_span_more_than_the_grouping_value() {
    let mut widest: Option<CoefficientNode> = None;
    for projectile in ReferenceProjectile::all() {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            for node in projectile.nodes(coefficient).unwrap_or_default() {
                let span = node.highest_mach() - node.lowest_mach();
                // Strictly wider only: the first of equally wide nodes.
                if widest
                    .as_ref()
                    .is_none_or(|w| span > w.highest_mach() - w.lowest_mach() + 1e-12)
                {
                    widest = Some(node);
                }
            }
        }
    }
    let widest = widest.unwrap();
    assert!(
        widest
            .rounds()
            .iter()
            .all(|round| round.projectile() == ApiM8)
    );
    assert_eq!(widest.coefficient(), Coefficient::OverturningMoment);
    assert_eq!(
        widest.round_labels().collect::<Vec<_>>(),
        ["18920", "18923", "18856", "18922", "18857"]
    );
    assert_eq!((widest.lowest_mach(), widest.highest_mach()), (2.6, 2.686));
    assert!(widest.highest_mach() - widest.lowest_mach() > REPEAT_SHOT_MACH_WIDTH);
    // Each gap between neighbouring rounds inside it is within the value.
    let machs: Vec<f64> = widest.rounds().iter().map(|round| round.mach()).collect();
    for pair in machs.windows(2) {
        assert!(pair[1] - pair[0] <= REPEAT_SHOT_MACH_WIDTH + 1e-12);
    }
}

/// The largest difference of Mach number between two neighbouring nodes
/// of one table, which the documentation of
/// `ReferenceProjectile::coefficient_table` states: 0.861, in the C_Lα
/// table of the Ball M855, between the nodes at Mach 1.869 (round 16229)
/// and 2.730 (round 16222); 2.730 − 1.869 = 0.861.
#[test]
fn the_largest_gap_between_nodes_is_the_documented_one() {
    let mut largest = (0.0, "", "", 0.0, 0.0);
    for projectile in ReferenceProjectile::all() {
        for (coefficient, name) in [
            (Coefficient::OverturningMoment, "overturning_moment"),
            (Coefficient::LiftForce, "lift_force"),
        ] {
            let nodes = projectile.nodes(coefficient).unwrap_or_default();
            for pair in nodes.windows(2) {
                let gap = pair[1].mach() - pair[0].mach();
                if gap > largest.0 {
                    largest = (gap, projectile.name(), name, pair[0].mach(), pair[1].mach());
                }
            }
        }
    }
    let (projectile, coefficient, lower, upper, gap) = expected::LARGEST_NODE_GAP;
    assert_eq!(
        (largest.1, largest.2, largest.3, largest.4),
        (projectile, coefficient, lower, upper)
    );
    assert!((largest.0 - gap).abs() < 1e-12);
    // What the documentation says.
    assert_eq!((projectile, coefficient), ("Ball, M855", "lift_force"));
    assert_eq!((lower, upper), (1.869, 2.730));
    assert!((gap - 0.861).abs() < 1e-12);
}

/// The statements that the documentation of
/// `YawReduction::RangeValuesBelow` makes about the bias of the caliber
/// .50 nodes, against values computed independently of this crate in
/// exact rational arithmetic from the printed tables.
///
/// The bound of a node is 15 (C_Mα) or 20 (C_Lα), the extreme ordinates
/// of Figures 27 and 31 of BRL-MR-3810, times the largest effective
/// squared yaw of its rounds. For rounds 18875 and 18874 of the API M8,
/// whose φ′_S is ".005" and an illegible last digit, that computation
/// evaluates δ_e² for each of the ten digits and takes the largest
/// (0.008293 and 0.000799).
#[test]
fn the_documented_bias_bounds_of_the_caliber_50_nodes_hold() {
    let illegible = expected::EFFECTIVE_SQUARED_YAW_BOUNDS;
    assert_eq!(illegible.len(), 2);
    assert_eq!(illegible[0].0, "18875");
    assert!(illegible[0].1 <= 0.0083 && illegible[0].1 > 0.0082);
    assert_eq!(illegible[1].0, "18874");
    assert!(illegible[1].1 <= 0.0008 && illegible[1].1 > 0.0007);

    let mut index = 0;
    // (largest δ_e², largest bound, largest fraction) per coefficient.
    let mut moment = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut lift = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut lift_fractions_above_three_degrees = Vec::new();
    let mut lift_fractions_below = Vec::new();
    for (projectile, largest_documented) in [
        (BallM33, 0.0070),
        (ApiM8, 0.0104),
        (ApitM20BurntTracer, 0.0024),
    ] {
        let mut largest_of_projectile: f64 = 0.0;
        for (coefficient, name, ordinate) in [
            (Coefficient::OverturningMoment, "overturning_moment", 15.0),
            (Coefficient::LiftForce, "lift_force", 20.0),
        ] {
            for node in projectile.nodes(coefficient).unwrap() {
                let (expected_projectile, expected_coefficient, mach, yaw, bound, fraction) =
                    expected::YAW_BIAS_BOUNDS[index];
                index += 1;
                assert_eq!(
                    (expected_projectile, expected_coefficient, mach),
                    (projectile.name(), name, node.mach())
                );
                // The largest δ_e² of the node from the crate, with the
                // independently computed bound for the rounds that have none.
                let largest = node
                    .rounds()
                    .iter()
                    .map(|round| {
                        round.effective_squared_yaw().unwrap_or_else(|| {
                            illegible
                                .iter()
                                .find(|(label, _)| *label == round.label())
                                .unwrap()
                                .1
                        })
                    })
                    .fold(0.0, f64::max);
                assert!((largest - yaw).abs() < 1e-15);
                assert!((ordinate * largest - bound).abs() < 1e-13);
                assert!((ordinate * largest / node.value() - fraction).abs() < 1e-13);
                if let Some(own) = node.largest_effective_squared_yaw() {
                    assert_eq!(own, largest);
                }
                largest_of_projectile = largest_of_projectile.max(yaw);
                let totals = if coefficient == Coefficient::LiftForce {
                    if node.largest_total_yaw().degrees() > 3.0 {
                        lift_fractions_above_three_degrees.push(fraction);
                    } else {
                        lift_fractions_below.push(fraction);
                    }
                    &mut lift
                } else {
                    &mut moment
                };
                *totals = (
                    totals.0.max(yaw),
                    totals.1.max(bound),
                    totals.2.max(fraction),
                );
            }
        }
        // "at most 0.0070 for the Ball M33, 0.0104 for the API M8 and
        // 0.0024 for the APIT M20".
        assert!(largest_of_projectile <= largest_documented);
        assert!(largest_of_projectile > largest_documented - 0.0001);
    }
    assert_eq!(index, expected::YAW_BIAS_BOUNDS.len());
    // "C_Mα: low by at most 0.16, at most 5.1 % of the value of any node."
    assert!(moment.1 <= 0.16 && moment.1 > 0.15);
    assert!(moment.2 <= 0.051 && moment.2 > 0.050);
    // "C_Lα: high by at most 0.21, up to 13.7 % of the value of a node."
    assert!(lift.1 <= 0.21 && lift.1 > 0.20);
    assert!(lift.2 <= 0.137 && lift.2 > 0.136);
    // "For the seven nodes that contain a round of more than 3 degrees
    // the bound is 3.6 to 13.7 %; for the other seventeen at most 3.3 %."
    assert_eq!(lift_fractions_above_three_degrees.len(), 7);
    assert_eq!(lift_fractions_below.len(), 17);
    let lowest = lift_fractions_above_three_degrees
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    assert!((0.036..0.037).contains(&lowest));
    let highest_below = lift_fractions_below.iter().copied().fold(0.0, f64::max);
    assert!(highest_below <= 0.033 && highest_below > 0.032);
}

/// The second figure that the documentation of
/// `YawReduction::RangeValuesBelow` gives for C_Lα: BRL-MR-3810 does not
/// print which squared yaw belongs to a range value of the lift force
/// coefficient, so the bound is also formed with the largest, round by
/// round, of five squared yaws: K_F² + K_S², δ_e², 2 K_F² + K_S²,
/// K_F² + 2 K_S² and (K_F + K_S)².
///
/// What holds between them, for amplitudes that are not negative:
/// (K_F + K_S)² − (K_F² + K_S²) = 2 K_F K_S ≥ 0, so the last is never
/// less than the first. It is not an upper limit of the others:
/// K_F² + 2 K_S² exceeds it where K_S > 2 K_F, 2 K_F² + K_S² where
/// K_F > 2 K_S, and δ_e², which equals
/// (φ′_F (2 K_F² + K_S²) − φ′_S (K_F² + 2 K_S²))/(φ′_F − φ′_S) and so lies
/// outside the interval of those two, can exceed all of them. The counts
/// of rounds for which each happens, and every expected value, were
/// computed independently of this crate in exact rational arithmetic
/// from the printed tables.
///
/// By hand for round 18926 of the API M8 (Table 6: K_F .0576, K_S
/// .0629): (K_F + K_S)² = 0.1205² = 0.01452025, and 20 times that is
/// 0.290405, the largest bound; the node (rounds 18874, 18875, 18926)
/// has C_Lα (1.63 + 1.65 + 1.79)/3 = 1.69, so the bound is 17.18 % of it.
#[test]
fn the_documented_lift_bias_with_the_largest_squared_yaw_holds() {
    let illegible = expected::EFFECTIVE_SQUARED_YAW_BOUNDS;
    // (K_F² + K_S², δ_e², 2 K_F² + K_S², K_F² + 2 K_S², (K_F + K_S)²).
    let squared_yaws = |round: &Round| -> [f64; 5] {
        let fast = round.fast_yaw_amplitude().value().unwrap();
        let slow = round.slow_yaw_amplitude().value().unwrap();
        assert!(fast >= 0.0 && slow >= 0.0);
        let effective = round.effective_squared_yaw().unwrap_or_else(|| {
            illegible
                .iter()
                .find(|(label, _)| *label == round.label())
                .unwrap()
                .1
        });
        [
            fast * fast + slow * slow,
            effective,
            2.0 * fast * fast + slow * slow,
            fast * fast + 2.0 * slow * slow,
            (fast + slow) * (fast + slow),
        ]
    };
    let by_hand = squared_yaws(round(ApiM8, "18926"));
    assert_eq!(
        round(ApiM8, "18926").fast_yaw_amplitude().value(),
        Some(0.0576)
    );
    assert_eq!(
        round(ApiM8, "18926").slow_yaw_amplitude().value(),
        Some(0.0629)
    );
    assert!((by_hand[4] - 0.014_520_25).abs() < 1e-15);

    let mut index = 0;
    let mut largest_bound: f64 = 0.0;
    let mut largest_fraction: f64 = 0.0;
    let mut above_three_degrees = Vec::new();
    let mut others = Vec::new();
    let mut used: Vec<&Round> = Vec::new();
    for projectile in [BallM33, ApiM8, ApitM20BurntTracer] {
        for node in projectile.nodes(Coefficient::OverturningMoment).unwrap() {
            used.extend(node.rounds().iter().copied());
        }
        for node in projectile.nodes(Coefficient::LiftForce).unwrap() {
            used.extend(node.rounds().iter().copied());
            let (name, mach, squared_yaw, bound, fraction) =
                expected::LIFT_BIAS_BOUNDS_LARGEST_SQUARED_YAW[index];
            index += 1;
            assert_eq!((name, mach), (projectile.name(), node.mach()));
            let largest = node
                .rounds()
                .iter()
                .flat_map(|round| squared_yaws(round))
                .fold(0.0, f64::max);
            assert!((largest - squared_yaw).abs() < 1e-15);
            assert!((20.0 * largest - bound).abs() < 1e-13);
            assert!((20.0 * largest / node.value() - fraction).abs() < 1e-13);
            largest_bound = largest_bound.max(bound);
            if fraction > largest_fraction {
                largest_fraction = fraction;
                // The worst node is the one worked by hand above.
                assert!(
                    fraction < 0.16
                        || node.round_labels().collect::<Vec<_>>() == ["18874", "18875", "18926"]
                );
            }
            if node.largest_total_yaw().degrees() > 3.0 {
                above_three_degrees.push(fraction);
            } else {
                others.push(fraction);
            }
        }
    }
    assert_eq!(index, expected::LIFT_BIAS_BOUNDS_LARGEST_SQUARED_YAW.len());
    // "high by at most 0.29, which is up to 17.2 % of a node".
    assert!((largest_bound - 0.290_405).abs() < 1e-12);
    assert!(largest_fraction <= 0.172 && largest_fraction > 0.171);
    // "For the seven nodes with a round of more than 3 degrees that is
    // 6.0 to 17.2 %; for the other seventeen at most 6.3 %."
    assert_eq!((above_three_degrees.len(), others.len()), (7, 17));
    let lowest = above_three_degrees
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    assert!((0.060..0.061).contains(&lowest));
    let highest = others.iter().copied().fold(0.0, f64::max);
    assert!(highest <= 0.063 && highest > 0.062);

    // "(K_F + K_S)² is never less than the mean squared yaw and is the
    // largest of the five for most rounds, but the other three exceed it
    // for some rounds."
    used.sort_by(|a, b| a.label().cmp(b.label()));
    used.dedup_by(|a, b| a.label() == b.label() && a.projectile() == b.projectile());
    let (rounds, effective, fast_mode, slow_mode) =
        expected::ROUNDS_EXCEEDING_SQUARED_AMPLITUDE_SUM;
    assert_eq!(used.len(), rounds);
    let exceeding = |index: usize| {
        used.iter()
            .filter(|round| {
                let all = squared_yaws(round);
                all[index] > all[4]
            })
            .count()
    };
    assert_eq!(exceeding(0), 0);
    assert_eq!(
        (exceeding(1), exceeding(2), exceeding(3)),
        (effective, fast_mode, slow_mode)
    );
    assert!(effective > 0 && fast_mode > 0 && slow_mode > 0);
    assert!(2 * (effective + fast_mode + slow_mode) < rounds);
}

/// A round enters the C_Mα nodes of the 7.62 mm match bullets only if its
/// reduction to zero yaw can be formed. In the data shipped that is every
/// round: BRL-MR-3733 prints C_Mα, K_F, K_S, φ′_F and φ′_S legibly for all
/// 11 + 12 + 16 = 39 rounds of its Tables 2 to 7 (counted from the tables
/// independently of this crate; the same count finds no round at Mach 1 —
/// the nearest is 0.086 away — and no round with equal frequencies), so each
/// of them is in exactly one node and none is left out silently.
#[test]
fn every_round_of_the_match_bullets_with_a_printed_moment_is_in_a_node() {
    for (projectile, count) in [
        (M118Match, 11),
        (Sierra190Matchking, 12),
        (Sierra168International, 16),
    ] {
        let nodes = projectile.nodes(Coefficient::OverturningMoment).unwrap();
        let mut complete = 0;
        for round in projectile.rounds() {
            let legible = [
                round.overturning_moment(),
                round.fast_yaw_amplitude(),
                round.slow_yaw_amplitude(),
                round.fast_frequency(),
                round.slow_frequency(),
            ]
            .iter()
            .all(|cell| cell.value().is_some());
            let holding = nodes
                .iter()
                .filter(|node| node.round_labels().any(|label| label == round.label()))
                .count();
            if legible {
                complete += 1;
                assert!(round.zero_yaw_overturning_moment().is_some());
                assert_eq!(holding, 1, "round {}", round.label());
            } else {
                assert_eq!(holding, 0, "round {}", round.label());
            }
        }
        assert_eq!(complete, count, "{}", projectile.name());
        assert_eq!(
            nodes.iter().map(CoefficientNode::count).sum::<usize>(),
            count
        );
    }
    // The other way round, with a real case: the API M8 rounds 18875 and
    // 18874 have an illegible φ′_S and so no effective squared yaw, but
    // their C_Lα and C_Mα are printed and are not reduced, so they are in
    // nodes; rounds at or above 6 degrees are in none.
    let nodes = ApiM8.nodes(Coefficient::OverturningMoment).unwrap();
    for round in ApiM8.rounds() {
        let holding = nodes
            .iter()
            .filter(|node| node.round_labels().any(|label| label == round.label()))
            .count();
        let expected = usize::from(
            round.overturning_moment().value().is_some() && round.printed_total_yaw().value() < 6.0,
        );
        assert_eq!(holding, expected, "round {}", round.label());
    }
    assert_eq!(round(ApiM8, "18875").effective_squared_yaw(), None);
}

/// No rounds, no nodes: the live-tracer M20 has drag measurements only.
#[test]
fn the_live_tracer_projectile_has_no_nodes() {
    for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
        let error = ApitM20LiveTracer.nodes(coefficient).unwrap_err();
        assert!(matches!(
            error,
            Error::NotAvailable {
                projectile: ApitM20LiveTracer,
                ..
            }
        ));
        assert!(error.to_string().contains("APIT, M20 (Live Tracer)"));
        assert!(matches!(
            ApitM20LiveTracer.coefficient_table(coefficient),
            Err(Error::NotAvailable { .. })
        ));
    }
}

/// The table of a coefficient is its nodes, interpolated linearly and
/// not extrapolated.
#[test]
fn tables_are_the_nodes_with_linear_interpolation() {
    for &(name, coefficient_name, _, expected_nodes) in expected::NODES {
        let table = named(name)
            .coefficient_table(coefficient(coefficient_name))
            .unwrap();
        assert_eq!(table.interpolation(), Interpolation::Linear);
        let points: Vec<(f64, f64)> = table.points().collect();
        assert_eq!(points.len(), expected_nodes.len());
        for (point, node) in points.iter().zip(expected_nodes) {
            assert_eq!(point.0, node.mach);
            assert!((point.1 - node.value).abs() <= 1e-13);
        }
        let first = &expected_nodes[0];
        let second = &expected_nodes[1];
        let last = &expected_nodes[expected_nodes.len() - 1];
        assert_eq!(table.mach_range(), (first.mach, last.mach));
        // Halfway between the first two nodes: the mean of their values.
        let halfway = table.coefficient(0.5 * (first.mach + second.mach)).unwrap();
        assert!((halfway - 0.5 * (first.value + second.value)).abs() <= 1e-12);
        // Outside the nodes: an error, not a value.
        for mach in [first.mach - 0.001, last.mach + 0.001] {
            assert!(matches!(
                table.coefficient(mach),
                Err(openballistics::Error::MachOutOfRange { .. })
            ));
        }
    }
}

/// Values of the curves that R. L. McCoy, *Modern Exterior Ballistics*,
/// Ch. 9, Appendix A (p. 217) tabulates for the 168 grain Sierra
/// International bullet: only the tabulated Mach numbers on either side
/// of each node compared below, as `(Mach number, C_Mα0, C_Lα)`. No other
/// tabulated Mach number lies inside any of the six intervals used.
const PUBLISHED_CURVES: [(f64, f64, f64); 10] = [
    (0.5, 3.26, 1.63),
    (0.8, 3.38, 1.45),
    (0.85, 3.40, 1.40),
    (1.1, 3.15, 1.70),
    (1.2, 3.12, 1.90),
    (1.4, 3.06, 2.15),
    (1.6, 2.98, 2.32),
    (1.8, 2.88, 2.45),
    (2.2, 2.69, 2.68),
    (2.5, 2.56, 2.85),
];

/// The pairs of neighbouring tabulated Mach numbers of the book's table
/// that are both in [`PUBLISHED_CURVES`] (the table also has rows at
/// Mach 0, 0.90, 0.95, 1.0, 1.05 and 2.0, which are not copied here, so
/// the pairs 0.85 to 1.1 and 1.8 to 2.2 are not intervals of the table).
const INTERVALS: [(f64, f64); 6] = [
    (0.5, 0.8),
    (0.8, 0.85),
    (1.1, 1.2),
    (1.4, 1.6),
    (1.6, 1.8),
    (2.2, 2.5),
];

/// The published curves at a Mach number, `(C_Mα0, C_Lα)`, by a straight
/// line between the two neighbouring tabulated points. Panics if the Mach
/// number is not inside one of [`INTERVALS`].
fn published(mach: f64) -> (f64, f64) {
    let (low, high) = INTERVALS
        .iter()
        .copied()
        .find(|&(low, high)| low <= mach && mach <= high)
        .unwrap_or_else(|| panic!("Mach {mach} is outside the intervals copied"));
    let point = |at: f64| {
        PUBLISHED_CURVES
            .iter()
            .copied()
            .find(|&(tabulated, _, _)| tabulated == at)
            .unwrap()
    };
    let (_, moment_low, lift_low) = point(low);
    let (_, moment_high, lift_high) = point(high);
    let fraction = (mach - low) / (high - low);
    (
        moment_low + fraction * (moment_high - moment_low),
        lift_low + fraction * (lift_high - lift_low),
    )
}

/// The nodes of the 168 Grain Sierra International against the curves
/// that R. L. McCoy, *Modern Exterior Ballistics*, Ch. 9, Appendix A
/// tabulates for the same bullet (McCoy's reduction of the same firings,
/// used here only as a comparison).
///
/// Differences, computed independently of this crate (node minus curve):
/// C_Mα0 +0.0025 at Mach 0.728, +0.0155 at 1.431, +0.0116 at 1.798 and
/// −0.0036 at 2.212; −0.1143 at Mach 0.8415 and −0.0891 at 1.1345, in the
/// transonic region, where the book's curve is a smoothed synthesis and
/// the nodes are two rounds each. C_Lα within 0.1402 (at Mach 1.412; the
/// report fits one C_Lα curve to all three bullets).
///
/// The three bounds are not accuracy claims for either set of numbers.
/// 0.12 (C_Mα0 at the two transonic nodes) and 0.15 (C_Lα) are the
/// observed differences rounded up, and say only that nothing is grossly
/// wrong. 0.02 (C_Mα0 at the lowest node and at the three nodes from
/// Mach 1.4 up) is the observed 0.0155 rounded up, and it does
/// discriminate: without the reduction to zero yaw the top node would be
/// the mean of the printed values of rounds 12136, 12129, 12130 and
/// 12135, (2.62 + 2.66 + 2.69 + 2.61)/4 = 2.645, which is 0.0398 from
/// the curve (2.6848 at Mach 2.212) and fails the bound that the reduced
/// node (2.6812) meets.
#[test]
fn nodes_agree_loosely_with_the_published_curves_for_the_same_bullet() {
    // By hand at the lowest node, Mach 0.728: 3.26 + (0.228/0.3) × 0.12 =
    // 3.3512.
    assert!((published(0.728).0 - 3.3512).abs() < 1e-12);
    let nodes = Sierra168International
        .nodes(Coefficient::OverturningMoment)
        .unwrap();
    assert_eq!(nodes.len(), 6);
    for node in nodes {
        let difference = node.value() - published(node.mach()).0;
        let bound = if node.mach() >= 1.4 || node.mach() <= 0.76 {
            0.02
        } else {
            0.12
        };
        assert!(
            difference.abs() < bound,
            "C_Mα at Mach {}: {difference}",
            node.mach()
        );
    }
    let nodes = Sierra168International
        .nodes(Coefficient::LiftForce)
        .unwrap();
    assert_eq!(nodes.len(), 6);
    for node in nodes {
        let difference = node.value() - published(node.mach()).1;
        assert!(
            difference.abs() < 0.15,
            "C_Lα at Mach {}: {difference}",
            node.mach()
        );
    }
    // Without the reduction the top node would be the mean of the printed
    // values, 2.645, which is 0.0398 below the curve at Mach 2.212
    // (2.69 − (0.012/0.3) × 0.13 = 2.6848): outside the bound that the
    // reduced node meets.
    let top = Sierra168International
        .nodes(Coefficient::OverturningMoment)
        .unwrap()
        .pop()
        .unwrap();
    let printed: Vec<f64> = top
        .rounds()
        .iter()
        .map(|round| round.overturning_moment().value().unwrap())
        .collect();
    assert_eq!(printed, [2.62, 2.66, 2.69, 2.61]);
    let unreduced = printed.iter().sum::<f64>() / 4.0;
    assert!((unreduced - 2.645).abs() < 1e-12);
    assert!((published(2.212).0 - 2.6848).abs() < 1e-12);
    assert!((unreduced - published(2.212).0 + 0.0398).abs() < 1e-12);
    assert!((unreduced - published(2.212).0).abs() > 0.02);
    assert!((top.value() - published(2.212).0).abs() < 0.02);
}

// ---------------------------------------------------------------------
// Repeat-shot scatter and node scatter as an uncertainty.
// ---------------------------------------------------------------------

#[test]
fn repeat_shot_scatter_is_the_pooled_deviation_of_the_multi_round_nodes_by_hand() {
    // Pooled within-node variance: Σ over nodes with at least two rounds of
    // Σ (x − x̄)², divided by Σ (n − 1). For a node of two rounds
    // Σ (x − x̄)² = (x₁ − x₂)²/2.
    //
    // Ball M33, C_Mα (range values as printed in the round table, rounds
    // below the yaw limit). Multi-round nodes and their rounds:
    //   4.42, 4.39          → 0.03²/2 = 0.00045
    //   4.24, 4.19, 4.04    → mean 12.47/3; Σx² − (Σx)²/3
    //                         = 51.8553 − 155.5009/3 = 0.021 666 6…
    //   3.70, 3.69          → 0.01²/2 = 0.00005
    //   3.39, 3.40          → 0.00005
    //   3.07, 3.01          → 0.06²/2 = 0.0018
    // Sum 0.024 016 6…, degrees of freedom 1 + 2 + 1 + 1 + 1 = 6.
    let m33 = BallM33
        .repeat_shot_scatter(Coefficient::OverturningMoment)
        .unwrap();
    let sum = 0.000_45 + (51.8553 - 155.5009 / 3.0) + 0.000_05 + 0.000_05 + 0.0018;
    assert_eq!(m33.degrees_of_freedom(), 6);
    assert_eq!(m33.nodes(), 5);
    assert_eq!(m33.rounds(), 11);
    let expected = (sum / 6.0_f64).sqrt();
    assert!((expected - 0.063_27).abs() <= 5e-6);
    assert!(
        (m33.standard_deviation() / expected - 1.0).abs() <= 1e-11,
        "{} vs {expected}",
        m33.standard_deviation()
    );

    // Tracer M856, C_Lα (as printed):
    //   2.05, 2.11, 2.10    → 13.0646 − 39.1876/3 = 0.002 066 6…
    //   2.81, 2.73          → 0.08²/2 = 0.0032
    // Degrees of freedom 2 + 1 = 3.
    let m856 = TracerM856
        .repeat_shot_scatter(Coefficient::LiftForce)
        .unwrap();
    let sum = (13.0646 - 39.1876 / 3.0) + 0.0032;
    assert_eq!(m856.degrees_of_freedom(), 3);
    assert_eq!(m856.nodes(), 2);
    assert_eq!(m856.rounds(), 5);
    let expected = (sum / 3.0_f64).sqrt();
    assert!((expected - 0.041_90).abs() <= 5e-6);
    assert!((m856.standard_deviation() / expected - 1.0).abs() <= 1e-11);

    // Every projectile and coefficient: the same statistic recomputed
    // here from the rounds each node names (for the match bullets' C_Mα,
    // from their values reduced to zero yaw, which the nodes average).
    for &projectile in ReferenceProjectile::all() {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            let Ok(nodes) = projectile.nodes(coefficient) else {
                continue;
            };
            let (mut squares, mut freedom) = (0.0, 0);
            for node in nodes.iter().filter(|node| node.count() >= 2) {
                let values: Vec<f64> = node
                    .rounds()
                    .iter()
                    .map(|round| match (coefficient, node.yaw_reduction()) {
                        (Coefficient::OverturningMoment, YawReduction::ReducedToZeroYaw) => {
                            round.zero_yaw_overturning_moment().unwrap()
                        }
                        (Coefficient::OverturningMoment, _) => {
                            round.overturning_moment().value().unwrap()
                        }
                        _ => round.lift_force().value().unwrap(),
                    })
                    .collect();
                let mean = values.iter().sum::<f64>() / values.len() as f64;
                squares += values.iter().map(|x| (x - mean).powi(2)).sum::<f64>();
                freedom += values.len() - 1;
            }
            match projectile.repeat_shot_scatter(coefficient) {
                Ok(scatter) => {
                    assert_eq!(scatter.degrees_of_freedom(), freedom);
                    let expected = (squares / freedom as f64).sqrt();
                    assert!(
                        (scatter.standard_deviation() - expected).abs() <= 1e-12,
                        "{projectile:?} {coefficient:?}"
                    );
                }
                Err(error) => {
                    assert_eq!(freedom, 0, "{projectile:?} {coefficient:?}");
                    assert!(matches!(error, Error::NotAvailable { .. }));
                }
            }
        }
    }
    // No node of the Ball M855 or the Tracer L110 has two rounds with a
    // lift force coefficient, and the live-tracer projectile has no nodes.
    for projectile in [BallM855, TracerL110, ApitM20LiveTracer] {
        assert!(matches!(
            projectile.repeat_shot_scatter(Coefficient::LiftForce),
            Err(Error::NotAvailable { .. })
        ));
    }
}

#[test]
fn node_scatter_uncertainty_is_the_round_deviation_over_root_n_at_the_nodes() {
    use openballistics::stability::CoefficientKind;
    use openballistics::uncertainty::{CoefficientScale, Deviate, MachCorrelation};

    // The mean of n rounds with independent errors of standard deviation σ
    // has the standard deviation σ/√n: one knot per node, at its Mach
    // number, each node with an error of its own.
    for &projectile in ReferenceProjectile::all() {
        for coefficient in [Coefficient::OverturningMoment, Coefficient::LiftForce] {
            let Ok(table) = projectile.coefficient_table(coefficient) else {
                assert!(
                    projectile
                        .node_scatter_uncertainty(coefficient, 0.05)
                        .is_err()
                );
                continue;
            };
            let nodes = projectile.nodes(coefficient).unwrap();
            let uncertainty = projectile
                .node_scatter_uncertainty(coefficient, 0.05)
                .unwrap();
            assert_eq!(uncertainty.scale(), CoefficientScale::Absolute);
            assert_eq!(uncertainty.deviate(), Deviate::Normal);
            assert_eq!(uncertainty.across_mach(), MachCorrelation::Independent);
            let knots = uncertainty.profile().points();
            assert_eq!(knots.len(), nodes.len());
            for (&(mach, value), node) in knots.iter().zip(&nodes) {
                assert_eq!(mach, node.mach());
                assert!((value * (node.count() as f64).sqrt() - 0.05).abs() <= 1e-16);
            }
            // The knots are the Mach numbers of the table's nodes.
            let table_machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
            let knot_machs: Vec<f64> = knots.iter().map(|&(mach, _)| mach).collect();
            assert_eq!(table_machs, knot_machs);
        }
    }
    // A node of four rounds: 0.05/2.
    let sierra = Sierra168International
        .node_scatter_uncertainty(Coefficient::OverturningMoment, 0.05)
        .unwrap();
    assert_eq!(sierra.profile().points().last().unwrap().1, 0.025);
    // The argument must be a positive, finite number.
    for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            Sierra168International.node_scatter_uncertainty(Coefficient::LiftForce, bad),
            Err(Error::Core(openballistics::Error::InvalidParameter { .. }))
        ));
    }
    assert_eq!(
        CoefficientKind::from(Coefficient::OverturningMoment),
        CoefficientKind::OverturningMoment
    );
    assert_eq!(
        CoefficientKind::from(Coefficient::LiftForce),
        CoefficientKind::LiftForce
    );
}
