// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

//! The Moore 1972 normal-force estimator of `openballistics` against the
//! spark-range measurements of this crate, below Mach 1.19: six
//! small-arms bullets that the estimator was not fitted to.
//!
//! **Every bound in this file documents measured disagreement, not
//! accuracy.** The estimator is an empirical method fitted to artillery
//! shells; this file records how far it is from measurement for small
//! arms, so that the figures quoted in the documentation stay true and a
//! change of the estimator that moves them is noticed. A bound here is not
//! a tolerance the estimator is expected to meet for another projectile.
//!
//! Bodies: the dimensioned sketches of the reports (BRL-MR-3733,
//! Figures 3 to 5; BRL-MR-3810, Figure 4), in calibres: total length,
//! nose length, ogive radius, meplat diameter, boattail length and
//! boattail angle. The nose is the circular arc of the given radius from
//! the edge of the meplat to the start of the cylinder. Idealisations of
//! this comparison: the caliber .50 bullets have a cannelure, a rounded
//! base corner and a rounded tip, described here as a clean body with a
//! flat meplat; their coefficients are range values not reduced to zero
//! yaw.
//!
//! Estimates: `Moore72Geometry::from_profile` and `coefficients_at` at
//! the Mach number of each measured node. The centre of gravity is the
//! printed distance from the base.
//!
//! Which drag enters the lift: the lift force slope is the estimated
//! normal-force slope less a drag coefficient, which should be the
//! zero-yaw drag coefficient. This crate cannot provide one for these
//! six projectiles: their reports give the yaw drag as plotted curves
//! only, so `Round::drag` is the drag at the round's yaw (the only
//! zero-yaw drag this crate holds is the report's own reduction for the
//! tracer-on firings of the APIT M20, which have no lift or moment
//! data). The comparison therefore uses the mean of `Round::drag` over
//! the rounds of each node. That is higher than the zero-yaw drag and
//! lowers the estimated lift. How much of the lift disagreement this
//! accounts for is not established by these data. A second computation
//! with the lowest drag among the rounds of each node gives an
//! indication only: the rms difference below Mach 1.05 moves from
//! 14.4 % to 13.9 % and the mean above it from −19.0 % to −18.6 %. It is
//! a lower limit on the effect and not a bound, for two reasons. Only 6
//! of the 19 nodes have more than one round (for the other 13 the lowest
//! is the mean). And the lowest round is still at yaw: at the node with
//! the largest disagreement below Mach 1.05, the 190 grain Sierra at
//! Mach 0.656 (−32.5 %), the two rounds read 0.3848 and 0.2844 at 18.3
//! and 14.1 degrees of yaw, while the same bullet's single round at Mach
//! 0.732 and 3.2 degrees reads 0.1452.
//!
//! Projectiles of this crate that are not compared, and why. The
//! estimator is offered only for a nose that starts at a flat meplat, one
//! cylinder and one conical boattail. As their sketches in BRL-MR-3476
//! were read for this comparison, the 5.56 mm SS109 and M855 have a
//! rounded tip with no meplat diameter given, and the tracer M856 has a
//! boattail that is not one cone. The tracer L110 has no node of either
//! coefficient below Mach 1.19 in this crate. The APIT M20 with its
//! tracer burning has no lift or moment measurement at all.
//!
//! Expected values: the per-node estimates and the summary statistics
//! were computed beforehand by a separate implementation of the report's
//! listing (not this library, and written in another language), from the
//! same bodies and the same measured nodes. They are printed here to the
//! three decimals of that computation.

use openballistics::estimation::moore72::{Moore72Geometry, Moore72Warning, coefficients_at};
use openballistics::estimation::{Curvature, Profile};
use openballistics::units::Length;
use openballistics_data::{Coefficient, ReferenceProjectile};

/// A body of the comparison, in calibres and degrees.
struct Body {
    projectile: ReferenceProjectile,
    total_length: f64,
    nose_length: f64,
    ogive_radius: f64,
    meplat_diameter: f64,
    boattail_length: f64,
    boattail_angle_degrees: f64,
}

const fn body(
    projectile: ReferenceProjectile,
    total_length: f64,
    nose_length: f64,
    ogive_radius: f64,
    meplat_diameter: f64,
    boattail_length: f64,
    boattail_angle_degrees: f64,
) -> Body {
    Body {
        projectile,
        total_length,
        nose_length,
        ogive_radius,
        meplat_diameter,
        boattail_length,
        boattail_angle_degrees,
    }
}

/// BRL-MR-3733, Figures 3 (M118), 4 (190 grain Sierra) and 5 (168 grain
/// Sierra); BRL-MR-3810, Figure 4 (the caliber .50 contour, shared by the
/// three bullets).
const BODIES: [Body; 6] = [
    body(
        ReferenceProjectile::M118Match,
        4.19,
        2.16,
        7.00,
        0.18,
        0.74,
        9.5,
    ),
    body(
        ReferenceProjectile::Sierra190Matchking,
        4.31,
        2.09,
        8.80,
        0.21,
        0.69,
        11.0,
    ),
    body(
        ReferenceProjectile::Sierra168International,
        3.98,
        2.26,
        7.00,
        0.25,
        0.51,
        13.0,
    ),
    body(
        ReferenceProjectile::BallM33,
        4.46,
        2.56,
        8.77,
        0.18,
        0.78,
        9.0,
    ),
    body(
        ReferenceProjectile::ApiM8,
        4.46,
        2.56,
        8.77,
        0.18,
        0.78,
        9.0,
    ),
    body(
        ReferenceProjectile::ApitM20BurntTracer,
        4.46,
        2.56,
        8.77,
        0.18,
        0.78,
        9.0,
    ),
];

/// The upper end of the comparison: the estimator ends at Mach 1.18.
const MACH_LIMIT: f64 = 1.19;

/// The split of the summaries: the upper end of the Mach numbers of the
/// sample output printed in the estimator's source report.
const SPLIT: f64 = 1.05;

fn geometry(body: &Body) -> Moore72Geometry {
    let d = Length::from_meters(0.01);
    let base_radius = 0.5 - body.boattail_length * body.boattail_angle_degrees.to_radians().tan();
    let cylinder_end = body.total_length - body.boattail_length;
    let profile = Profile::builder(0.0 * d, 0.5 * body.meplat_diameter * d)
        .arc_to(
            body.nose_length * d,
            0.5 * d,
            body.ogive_radius * d,
            Curvature::Convex,
        )
        .line_to(cylinder_end * d, 0.5 * d)
        .line_to(body.total_length * d, base_radius * d)
        .build()
        .unwrap();
    let from_base = body
        .projectile
        .physical_characteristics()
        .center_of_gravity_calibers();
    Moore72Geometry::from_profile(&profile, (body.total_length - from_base) * d).unwrap()
}

/// One compared node: Mach number, estimate, measurement.
#[derive(Debug, Clone, Copy)]
struct Compared {
    mach: f64,
    normal_force_slope: f64,
    center_of_pressure: f64,
    estimate: f64,
    measured: f64,
}

impl Compared {
    fn relative_error(&self) -> f64 {
        self.estimate / self.measured - 1.0
    }
}

/// Which drag coefficient of a node's rounds is taken off the estimated
/// normal-force slope.
#[derive(Debug, Clone, Copy)]
enum NodeDrag {
    /// The mean over the rounds: the comparison.
    Mean,
    /// The lowest among the rounds: the round of least yaw drag, which
    /// is still at yaw. An indication of the effect of using drag at
    /// yaw, from the nodes that have more than one round; not a bound.
    Lowest,
}

fn lift_nodes(body: &Body) -> Vec<Compared> {
    lift_nodes_with(body, NodeDrag::Mean)
}

fn lift_nodes_with(body: &Body, choice: NodeDrag) -> Vec<Compared> {
    let geometry = geometry(body);
    body.projectile
        .nodes(Coefficient::LiftForce)
        .unwrap()
        .iter()
        .filter(|node| node.mach() < MACH_LIMIT)
        .map(|node| {
            let drags: Vec<f64> = node
                .rounds()
                .iter()
                .filter_map(|round| round.drag().value())
                .collect();
            let drag = match choice {
                NodeDrag::Mean => drags.iter().sum::<f64>() / drags.len() as f64,
                NodeDrag::Lowest => drags.iter().copied().fold(f64::INFINITY, f64::min),
            };
            let estimate = coefficients_at(&geometry, node.mach()).unwrap();
            Compared {
                mach: node.mach(),
                normal_force_slope: estimate.normal_force_slope,
                center_of_pressure: estimate.center_of_pressure,
                estimate: estimate.lift_force_slope(drag),
                measured: node.value(),
            }
        })
        .collect()
}

fn moment_nodes(body: &Body) -> Vec<Compared> {
    let geometry = geometry(body);
    body.projectile
        .nodes(Coefficient::OverturningMoment)
        .unwrap()
        .iter()
        .filter(|node| node.mach() < MACH_LIMIT)
        .map(|node| {
            let estimate = coefficients_at(&geometry, node.mach()).unwrap();
            Compared {
                mach: node.mach(),
                normal_force_slope: estimate.normal_force_slope,
                center_of_pressure: estimate.center_of_pressure,
                estimate: estimate.overturning_moment_slope,
                measured: node.value(),
            }
        })
        .collect()
}

/// Estimated less measured centre of pressure of the normal force,
/// calibres (positive: estimated further aft), for every round below the
/// Mach limit that has one, with the round's Mach number.
fn center_of_pressure_differences() -> Vec<(f64, f64)> {
    let mut differences = Vec::new();
    for body in &BODIES {
        let geometry = geometry(body);
        for round in body.projectile.rounds() {
            let Some(from_base) = round.normal_force_center_of_pressure().value() else {
                continue;
            };
            if round.mach() >= MACH_LIMIT {
                continue;
            }
            let estimate = coefficients_at(&geometry, round.mach()).unwrap();
            let measured = body.total_length - from_base;
            differences.push((round.mach(), estimate.center_of_pressure - measured));
        }
    }
    differences
}

struct Summary {
    count: usize,
    mean: f64,
    median: f64,
    rms: f64,
    lowest: f64,
    highest: f64,
}

fn summary(values: &[f64]) -> Summary {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let count = sorted.len();
    let median = if count % 2 == 1 {
        sorted[count / 2]
    } else {
        0.5 * (sorted[count / 2 - 1] + sorted[count / 2])
    };
    Summary {
        count,
        mean: sorted.iter().sum::<f64>() / count as f64,
        median,
        rms: (sorted.iter().map(|v| v * v).sum::<f64>() / count as f64).sqrt(),
        lowest: sorted[0],
        highest: sorted[count - 1],
    }
}

/// Half a unit of the third decimal, to which the expected estimates are
/// printed.
const PRINTED: f64 = 0.000_51;

#[test]
fn bodies_are_in_the_offered_class_with_a_limited_boattail() {
    for body in &BODIES {
        let geometry = geometry(body);
        // Every boattail is steeper than the method credits: all six are
        // computed with the limiting slope, an effective base diameter of
        // 0.86 to 0.91 calibre against 0.73 to 0.77 actual.
        assert_eq!(geometry.effective_boattail_slope(), -0.0872);
        assert!((0.73..=0.77).contains(&geometry.base_diameter()));
        assert!((0.86..=0.92).contains(&geometry.effective_base_diameter()));
        let estimate = openballistics::estimation::moore72::estimate_coefficients(&geometry);
        assert!(
            estimate
                .warnings()
                .iter()
                .any(|warning| matches!(warning, Moore72Warning::BoattailAngleLimited { .. }))
        );
        // Afterbodies of 1.12 to 1.53 calibres.
        assert!((1.11..=1.54).contains(&geometry.afterbody_length()));
    }
}

#[test]
fn lift_force_estimates_match_the_separate_computation() {
    // Per projectile: (Mach to three decimals, C_Nα estimated, C_Lα
    // estimated), from the separate implementation.
    let expected: [&[(f64, f64, f64)]; 6] = [
        &[(0.800, 1.622, 1.428), (1.092, 1.785, 1.320)],
        &[
            (0.656, 1.532, 1.198),
            (0.732, 1.555, 1.410),
            (1.140, 1.687, 1.229),
        ],
        &[
            (0.753, 1.826, 1.667),
            (0.817, 1.933, 1.762),
            (1.150, 2.027, 1.482),
        ],
        &[
            (0.551, 1.581, 1.449),
            (0.888, 1.745, 1.608),
            (1.011, 1.812, 1.470),
            (1.158, 1.781, 1.405),
        ],
        &[
            (0.799, 1.630, 1.490),
            (0.894, 1.744, 1.605),
            (0.976, 1.736, 1.497),
            (1.148, 1.787, 1.392),
        ],
        &[
            (0.819, 1.674, 1.548),
            (1.075, 1.820, 1.441),
            (1.134, 1.795, 1.421),
        ],
    ];
    for (body, expected) in BODIES.iter().zip(expected) {
        let nodes = lift_nodes(body);
        assert_eq!(nodes.len(), expected.len(), "{:?}", body.projectile);
        for (node, &(mach, normal_force_slope, lift_force_slope)) in nodes.iter().zip(expected) {
            assert!((node.mach - mach).abs() < PRINTED, "{node:?}");
            assert!(
                (node.normal_force_slope - normal_force_slope).abs() < PRINTED,
                "{:?} {node:?}",
                body.projectile
            );
            assert!(
                (node.estimate - lift_force_slope).abs() < 2.0 * PRINTED,
                "{:?} {node:?}",
                body.projectile
            );
        }
    }
}

#[test]
fn overturning_moment_estimates_match_the_separate_computation() {
    // Per projectile: (Mach to three decimals, centre of pressure
    // estimated in calibres from the nose to two decimals, C_Mα
    // estimated about the centre of gravity). The centre of pressure was
    // rounded twice (to three decimals, then to two), so it is held to
    // 0.006.
    let expected: [&[(f64, f64, f64)]; 6] = [
        &[(0.800, 0.07, 3.763), (1.092, 0.11, 4.072)],
        &[
            (0.656, 0.35, 3.295),
            (0.748, 0.24, 3.528),
            (1.127, 0.14, 3.990),
        ],
        &[
            (0.728, 0.47, 3.547),
            (0.842, 0.36, 4.156),
            (1.135, 0.41, 4.152),
        ],
        &[
            (0.551, 0.44, 3.541),
            (0.606, 0.41, 3.575),
            (0.903, -0.12, 4.890),
            (1.011, 0.06, 4.745),
            (1.158, 0.23, 4.361),
        ],
        &[
            (0.692, 0.37, 3.674),
            (0.799, 0.12, 4.151),
            (0.894, -0.11, 4.839),
            (0.968, -0.15, 4.909),
            (1.148, 0.22, 4.380),
        ],
        &[
            (0.710, 0.34, 3.579),
            (0.819, 0.09, 4.163),
            (0.941, -0.16, 4.778),
            (1.075, 0.16, 4.403),
            (1.134, 0.20, 4.266),
        ],
    ];
    for (body, expected) in BODIES.iter().zip(expected) {
        let nodes = moment_nodes(body);
        assert_eq!(nodes.len(), expected.len(), "{:?}", body.projectile);
        for (node, &(mach, center_of_pressure, moment_slope)) in nodes.iter().zip(expected) {
            assert!((node.mach - mach).abs() < 2.0 * PRINTED, "{node:?}");
            assert!(
                (node.center_of_pressure - center_of_pressure).abs() < 0.006,
                "{:?} {node:?}",
                body.projectile
            );
            assert!(
                (node.estimate - moment_slope).abs() < PRINTED,
                "{:?} {node:?}",
                body.projectile
            );
        }
    }
}

#[test]
fn lift_force_disagreement_with_measurement() {
    // This documents measured disagreement, not accuracy.
    let nodes: Vec<Compared> = BODIES.iter().flat_map(lift_nodes).collect();
    let errors: Vec<f64> = nodes.iter().map(Compared::relative_error).collect();
    // No node is further than 40 % from its measurement.
    assert!(errors.iter().all(|error| error.abs() <= 0.40));
    // 19 nodes: mean −7 %, median −7 %, rms 17 %, from −36 % to +20 %.
    let all = summary(&errors);
    assert_eq!(all.count, 19);
    assert!((all.mean - -0.07).abs() <= 0.01, "{}", all.mean);
    assert!((all.median - -0.07).abs() <= 0.01, "{}", all.median);
    assert!((all.rms - 0.17).abs() <= 0.01, "{}", all.rms);
    assert!((all.lowest - -0.36).abs() <= 0.01, "{}", all.lowest);
    assert!((all.highest - 0.20).abs() <= 0.01, "{}", all.highest);
    // Mach 1.05 and below, 12 nodes: mean about 0, rms about 14 %.
    let split = |keep: fn(f64) -> bool| -> Vec<f64> {
        nodes
            .iter()
            .filter(|node| keep(node.mach))
            .map(Compared::relative_error)
            .collect()
    };
    let below = summary(&split(|mach| mach <= SPLIT));
    assert_eq!(below.count, 12);
    assert!(below.mean.abs() <= 0.01, "{}", below.mean);
    assert!((below.rms - 0.14).abs() <= 0.01, "{}", below.rms);
    // Above Mach 1.05, 7 nodes: every estimate low, mean about −19 %,
    // rms about 21 %.
    let above = summary(&split(|mach| mach > SPLIT));
    assert_eq!(above.count, 7);
    assert!(above.highest < 0.0);
    assert!((above.mean - -0.19).abs() <= 0.01, "{}", above.mean);
    assert!((above.rms - 0.21).abs() <= 0.01, "{}", above.rms);
}

#[test]
fn lift_force_disagreement_with_the_lowest_drag_of_each_node() {
    // The drag of the comparison is the drag at each round's yaw. With
    // the lowest drag among the rounds of each node instead (computed by
    // the same separate implementation): Mach 1.05 and below, mean
    // +0.0106 and rms 0.1387 (against +0.0040 and 0.1437); above, mean
    // −0.1855 and rms 0.2069 (against −0.1898 and 0.2108).
    //
    // This is an indication, not a bound. Only 6 of the 19 nodes have
    // more than one round, and the lowest round is still at yaw.
    let mut several = 0;
    for body in &BODIES {
        for node in body
            .projectile
            .nodes(Coefficient::LiftForce)
            .unwrap()
            .iter()
            .filter(|node| node.mach() < MACH_LIMIT)
        {
            let drags: Vec<f64> = node
                .rounds()
                .iter()
                .filter_map(|round| round.drag().value())
                .collect();
            if drags.len() > 1 {
                several += 1;
            }
            // The node furthest off below Mach 1.05: two rounds at high
            // yaw, both far above the 0.1452 of the same bullet's round
            // at Mach 0.732.
            if body.projectile == ReferenceProjectile::Sierra190Matchking
                && (node.mach() - 0.656).abs() < 1e-9
            {
                assert_eq!(drags, [0.3848, 0.2844]);
            }
            if body.projectile == ReferenceProjectile::Sierra190Matchking
                && (node.mach() - 0.732).abs() < 1e-9
            {
                assert_eq!(drags, [0.1452]);
            }
        }
    }
    assert_eq!(several, 6);
    let nodes: Vec<Compared> = BODIES
        .iter()
        .flat_map(|body| lift_nodes_with(body, NodeDrag::Lowest))
        .collect();
    let split = |keep: fn(f64) -> bool| -> Vec<f64> {
        nodes
            .iter()
            .filter(|node| keep(node.mach))
            .map(Compared::relative_error)
            .collect()
    };
    let below = summary(&split(|mach| mach <= SPLIT));
    assert_eq!(below.count, 12);
    assert!((below.mean - 0.0106).abs() <= 0.001, "{}", below.mean);
    assert!((below.rms - 0.1387).abs() <= 0.001, "{}", below.rms);
    let above = summary(&split(|mach| mach > SPLIT));
    assert_eq!(above.count, 7);
    assert!((above.mean - -0.1855).abs() <= 0.001, "{}", above.mean);
    assert!((above.rms - 0.2069).abs() <= 0.001, "{}", above.rms);
    // And the comparison itself, to the same precision.
    let nodes: Vec<Compared> = BODIES.iter().flat_map(lift_nodes).collect();
    let split = |keep: fn(f64) -> bool| -> Vec<f64> {
        nodes
            .iter()
            .filter(|node| keep(node.mach))
            .map(Compared::relative_error)
            .collect()
    };
    let below = summary(&split(|mach| mach <= SPLIT));
    assert!((below.mean - 0.0040).abs() <= 0.001, "{}", below.mean);
    assert!((below.rms - 0.1437).abs() <= 0.001, "{}", below.rms);
    let above = summary(&split(|mach| mach > SPLIT));
    assert!((above.mean - -0.1898).abs() <= 0.001, "{}", above.mean);
    assert!((above.rms - 0.2108).abs() <= 0.001, "{}", above.rms);
}

#[test]
fn overturning_moment_disagreement_with_measurement() {
    // This documents measured disagreement, not accuracy.
    let nodes: Vec<Compared> = BODIES.iter().flat_map(moment_nodes).collect();
    let errors: Vec<f64> = nodes.iter().map(Compared::relative_error).collect();
    assert!(errors.iter().all(|error| error.abs() <= 0.40));
    // 23 nodes: mean +11 %, median +11.5 %, rms 16 %, from −7 % to +36 %.
    let all = summary(&errors);
    assert_eq!(all.count, 23);
    assert!((all.mean - 0.11).abs() <= 0.01, "{}", all.mean);
    assert!((all.median - 0.115).abs() <= 0.01, "{}", all.median);
    assert!((all.rms - 0.16).abs() <= 0.01, "{}", all.rms);
    assert!((all.lowest - -0.07).abs() <= 0.01, "{}", all.lowest);
    assert!((all.highest - 0.36).abs() <= 0.01, "{}", all.highest);
    let split = |keep: fn(f64) -> bool| -> Vec<f64> {
        nodes
            .iter()
            .filter(|node| keep(node.mach))
            .map(Compared::relative_error)
            .collect()
    };
    // Mach 1.05 and below, 16 nodes: mean about +6 %, rms about 11 %.
    let below = summary(&split(|mach| mach <= SPLIT));
    assert_eq!(below.count, 16);
    assert!((below.mean - 0.06).abs() <= 0.01, "{}", below.mean);
    assert!((below.rms - 0.11).abs() <= 0.01, "{}", below.rms);
    // Above Mach 1.05, 7 nodes: every estimate high, mean about +23 %,
    // rms about 24 %.
    let above = summary(&split(|mach| mach > SPLIT));
    assert_eq!(above.count, 7);
    assert!(above.lowest > 0.0);
    assert!((above.mean - 0.23).abs() <= 0.01, "{}", above.mean);
    assert!((above.rms - 0.24).abs() <= 0.01, "{}", above.rms);
}

#[test]
fn center_of_pressure_disagreement_with_measurement() {
    // This documents measured disagreement, not accuracy. 28 rounds:
    // estimate less measurement mean −0.42 calibre (the estimate is too
    // far forward), median −0.46, rms 0.53, from −0.95 to +0.18.
    let differences = center_of_pressure_differences();
    let values: Vec<f64> = differences
        .iter()
        .map(|&(_, difference)| difference)
        .collect();
    let all = summary(&values);
    assert_eq!(all.count, 28);
    assert!((all.mean - -0.42).abs() <= 0.01, "{}", all.mean);
    assert!((all.median - -0.46).abs() <= 0.02, "{}", all.median);
    assert!((all.rms - 0.53).abs() <= 0.01, "{}", all.rms);
    assert!((all.lowest - -0.95).abs() <= 0.01, "{}", all.lowest);
    assert!((all.highest - 0.18).abs() <= 0.01, "{}", all.highest);
    // Worst above Mach 1.07: every estimate there is 0.55 to 0.96
    // calibre too far forward.
    for &(mach, difference) in &differences {
        if mach > 1.07 {
            assert!((-0.96..=-0.55).contains(&difference), "{mach} {difference}");
        }
    }
}
