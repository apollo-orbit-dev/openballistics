// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the transfer of a moment coefficient to another centre of
//! gravity.
//!
//! The relation under test is R. L. McCoy, *Modern Exterior Ballistics*,
//! Table 2.1 (also (13.67), (14.14)): Ĉ_Mα = C_Mα + Δ_CG C_Nα, with Δ_CG the
//! shift of the centre of gravity in calibres, positive toward the tail,
//! and (13.72): C_Nα = C_Lα + C_D at zero yaw. The centre of pressure is
//! that of (2.25): C_Mα = C_Nα (CG − CP_N), positions in calibres from the
//! nose.
//!
//! Every expected value here is an exact identity, a hand calculation
//! with numbers that binary floating point represents exactly, or the
//! closed form of a body with a constant normal force and centre of
//! pressure. None was produced by running the library.

use std::f64::consts::PI;

use openballistics::Error;
use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{ConstantDrag, Interpolation};
use openballistics::stability::{
    CenterOfGravityShift, CoefficientKind, CoefficientOrigin, CoefficientTable, SpinProperties,
    Twist, normal_force_table, shift_uncertainty, transfer_moment_coefficient,
};
use openballistics::statistics::normal_deviate;
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, YawOfRepose,
};
use openballistics::uncertainty::{
    CoefficientScale, CoefficientUncertainties, Deviate, MachCorrelation, Target, TargetShape,
    UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{
    AngularVelocity, ArealDensity, Length, Mass, MomentOfInertia, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

const LINEAR: Interpolation = Interpolation::Linear;

fn linear(points: &[(f64, f64)]) -> CoefficientTable {
    CoefficientTable::with_interpolation(points, LINEAR).unwrap()
}

fn shift(calibers: f64) -> CenterOfGravityShift {
    CenterOfGravityShift::from_calibers(calibers).unwrap()
}

fn points(table: &CoefficientTable) -> Vec<(f64, f64)> {
    table.points().collect()
}

/// The spacing of doubles at `x`.
fn ulp(x: f64) -> f64 {
    let x = x.abs();
    f64::from_bits(x.to_bits() + 1) - x
}

/// A moment and a force table on different nodes and ranges: the moment
/// from Mach 0.5 to 2.5, the force from 0.75 to 3. All numbers are exact
/// in binary.
fn moment() -> CoefficientTable {
    linear(&[(0.5, 3.0), (1.0, 3.5), (1.5, 2.75), (2.5, 2.25)])
}

fn force() -> CoefficientTable {
    linear(&[(0.75, 2.0), (1.25, 3.0), (2.0, 2.5), (3.0, 2.0)])
}

// ---------------------------------------------------------------------
// The shift
// ---------------------------------------------------------------------

#[test]
fn a_shift_is_the_new_position_minus_the_old_from_the_nose() {
    // McCoy Table 2.1: Δ_CG positive toward the tail. A centre of gravity
    // 2.75 calibres behind the nose is 0.25 calibre aft of one at 2.5.
    let aft = CenterOfGravityShift::between_positions_from_nose(2.5, 2.75).unwrap();
    assert_eq!(aft.calibers(), 0.25);
    assert_eq!(aft.reversed().calibers(), -0.25);
    assert_eq!(aft.reversed().reversed(), aft);
    assert_eq!(
        CenterOfGravityShift::between_positions_from_nose(2.75, 2.5).unwrap(),
        aft.reversed()
    );
    // 1.905 mm toward the tail on a 7.62 mm body: a quarter of a calibre.
    let from_lengths = CenterOfGravityShift::from_lengths(
        Length::from_meters(0.001_905),
        Length::from_meters(0.007_62),
    )
    .unwrap();
    assert!((from_lengths.calibers() - 0.25).abs() <= 1e-16);
}

#[test]
fn a_shift_that_is_not_finite_is_an_error() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            CenterOfGravityShift::from_calibers(bad),
            Err(Error::InvalidParameter { .. })
        ));
        assert!(matches!(
            CenterOfGravityShift::between_positions_from_nose(bad, 1.0),
            Err(Error::InvalidParameter { .. })
        ));
        assert!(matches!(
            CenterOfGravityShift::between_positions_from_nose(1.0, bad),
            Err(Error::InvalidParameter { .. })
        ));
        assert!(matches!(
            CenterOfGravityShift::from_lengths(Length::from_meters(bad), Length::from_meters(0.01)),
            Err(Error::InvalidParameter { .. })
        ));
    }
    for bad in [0.0, -0.01, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            CenterOfGravityShift::from_lengths(
                Length::from_meters(0.001),
                Length::from_meters(bad)
            ),
            Err(Error::InvalidParameter { .. })
        ));
    }
    // The difference of two finite positions can overflow.
    assert!(matches!(
        CenterOfGravityShift::between_positions_from_nose(-f64::MAX, f64::MAX),
        Err(Error::InvalidParameter { .. })
    ));
}

// ---------------------------------------------------------------------
// The grid
// ---------------------------------------------------------------------

/// The grid rule on tables with different nodes and ranges: the interval
/// is the intersection [0.75, 2.5], and the nodes are its two ends and
/// every node of either table inside it.
#[test]
fn the_grid_is_the_union_of_the_nodes_on_the_common_interval() {
    let moved = transfer_moment_coefficient(&moment(), &force(), shift(0.5), LINEAR).unwrap();
    let machs: Vec<f64> = moved.points().map(|(mach, _)| mach).collect();
    assert_eq!(machs, [0.75, 1.0, 1.25, 1.5, 2.0, 2.5]);
    assert_eq!(moved.mach_range(), (0.75, 2.5));
    assert_eq!(moved.interpolation(), LINEAR);
    // Nothing outside: the result is not extrapolated to either input's
    // range.
    for outside in [0.5, 0.749, 2.501, 3.0] {
        assert!(matches!(
            moved.coefficient(outside),
            Err(Error::MachOutOfRange { min, max, .. }) if min == 0.75 && max == 2.5
        ));
    }
    // The same rule for the normal force.
    let normal = normal_force_table(&moment(), &force(), LINEAR).unwrap();
    assert_eq!(
        normal.points().map(|(mach, _)| mach).collect::<Vec<_>>(),
        machs
    );
    // Equal nodes appear once.
    let same = transfer_moment_coefficient(&moment(), &moment(), shift(0.5), LINEAR).unwrap();
    assert_eq!(
        same.points().map(|(mach, _)| mach).collect::<Vec<_>>(),
        [0.5, 1.0, 1.5, 2.5]
    );
}

/// Hand values on that grid. Moment by linear interpolation at
/// 0.75, 1, 1.25, 1.5, 2, 2.5: 3.25, 3.5, 3.125, 2.75, 2.5, 2.25. Force:
/// 2, 2.5, 3, 2 + 2/3 (between 3 at 1.25 and 2.5 at 2.0), 2.5, 2.25.
#[test]
fn each_node_is_formed_from_both_tables_there() {
    let moment_values = [3.25, 3.5, 3.125, 2.75, 2.5, 2.25];
    let force_values = [2.0, 2.5, 3.0, 3.0 - 0.5 / 3.0, 2.5, 2.25];
    let moved = transfer_moment_coefficient(&moment(), &force(), shift(0.5), LINEAR).unwrap();
    let normal = normal_force_table(&moment(), &force(), LINEAR).unwrap();
    for (index, ((_, got), (_, sum))) in moved.points().zip(normal.points()).enumerate() {
        let (m, f) = (moment_values[index], force_values[index]);
        // One interpolation of each table, one product and one sum: a few
        // units in the last place at most.
        assert!((got - (m + 0.5 * f)).abs() <= 4.0 * ulp(got), "{index}");
        assert!((sum - (m + f)).abs() <= 4.0 * ulp(sum), "{index}");
    }
    // With linear tables the result is the combination at every Mach
    // number, not only at the nodes.
    for mach in [0.8, 1.1, 1.3, 1.75, 2.2, 2.4999] {
        let exact = moment().coefficient(mach).unwrap() + 0.5 * force().coefficient(mach).unwrap();
        let got = moved.coefficient(mach).unwrap();
        assert!((got - exact).abs() <= 8.0 * ulp(exact), "{mach}");
    }
}

#[test]
fn tables_without_a_common_interval_are_a_typed_error() {
    let low = linear(&[(0.5, 1.0), (1.0, 2.0)]);
    let high = linear(&[(1.5, 1.0), (2.0, 2.0)]);
    let touching = linear(&[(1.0, 1.0), (2.0, 2.0)]);
    for (a, b) in [(&low, &high), (&high, &low), (&low, &touching)] {
        let expected = Error::CoefficientTablesDoNotOverlap {
            first: a.mach_range(),
            second: b.mach_range(),
        };
        assert_eq!(
            transfer_moment_coefficient(a, b, shift(0.1), LINEAR),
            Err(expected.clone())
        );
        assert_eq!(normal_force_table(a, b, LINEAR), Err(expected.clone()));
        let message = expected.to_string();
        assert!(message.contains("no interval in common"), "{message}");
    }
}

// ---------------------------------------------------------------------
// Exact identities
// ---------------------------------------------------------------------

/// A shift of zero: every node of the moment table inside the common
/// interval comes back bit for bit, and the nodes added from the force
/// table hold the moment table's own interpolation.
#[test]
fn a_zero_shift_returns_the_moment_bit_for_bit() {
    for interpolation in [Interpolation::Linear, Interpolation::MonotoneCubic] {
        let moment = CoefficientTable::with_interpolation(
            &[(0.5, 3.1), (1.0, 3.7), (1.5, 2.9), (2.5, 2.3)],
            interpolation,
        )
        .unwrap();
        let force = CoefficientTable::with_interpolation(
            &[(0.75, 2.1), (1.25, 3.3), (2.0, 2.6), (3.0, 1.9)],
            interpolation,
        )
        .unwrap();
        for zero in [0.0, -0.0] {
            let moved =
                transfer_moment_coefficient(&moment, &force, shift(zero), interpolation).unwrap();
            let moved = points(&moved);
            assert_eq!(moved.len(), 6);
            for (mach, value) in moved {
                let own = moment.coefficient(mach).unwrap();
                assert_eq!(value.to_bits(), own.to_bits(), "{mach}");
            }
            for (mach, value) in [(1.0, 3.7_f64), (1.5, 2.9), (2.5, 2.3)] {
                let got = transfer_moment_coefficient(&moment, &force, shift(zero), interpolation)
                    .unwrap()
                    .coefficient(mach)
                    .unwrap();
                assert_eq!(got.to_bits(), value.to_bits(), "{mach}");
            }
        }
    }
}

/// There and back on a common grid: (C + Δ N) − Δ N. The product Δ N is
/// formed identically both ways, so only the two sums round: the error is
/// at most half a unit in the last place of the transferred value plus
/// half a unit of the result, which is at most one unit in the last place
/// of the larger of the two.
#[test]
fn there_and_back_returns_the_original_to_rounding() {
    let machs = [0.5, 0.9, 1.3, 1.7, 2.6];
    let moment = linear(&[(0.5, 3.1), (0.9, 3.7), (1.3, 2.9), (1.7, 2.3), (2.6, 2.05)]);
    let force = linear(&[(0.5, 2.1), (0.9, 3.3), (1.3, 2.6), (1.7, 1.9), (2.6, 2.45)]);
    let mut worst = 0.0_f64;
    for delta in [0.01, 0.11, -0.29, 0.333_333, -1.7, 3.0] {
        let there = transfer_moment_coefficient(&moment, &force, shift(delta), LINEAR).unwrap();
        let back =
            transfer_moment_coefficient(&there, &force, shift(delta).reversed(), LINEAR).unwrap();
        assert_eq!(
            back.points().map(|(mach, _)| mach).collect::<Vec<_>>(),
            machs
        );
        for (((_, original), (_, moved)), (_, returned)) in
            moment.points().zip(there.points()).zip(back.points())
        {
            let bound = ulp(original.abs().max(moved.abs()));
            let error = (returned - original).abs();
            worst = worst.max(error / bound);
            assert!(
                error <= bound,
                "Δ {delta}: {original} → {moved} → {returned}"
            );
        }
    }
    eprintln!("there and back: worst error {worst} of the stated bound");
}

/// Two shifts in a row equal their sum, to rounding: three sums and two
/// products against two and one, so a few units in the last place of the
/// largest term.
#[test]
fn shifts_add() {
    let moment = linear(&[(0.5, 3.1), (0.9, 3.7), (1.3, 2.9), (2.6, 2.05)]);
    let force = linear(&[(0.5, 2.1), (0.9, 3.3), (1.3, 2.6), (2.6, 2.45)]);
    for (first, second) in [(0.25, 0.5), (0.11, -0.29), (-0.07, -0.13), (1.5, -1.5)] {
        let one = transfer_moment_coefficient(&moment, &force, shift(first), LINEAR).unwrap();
        let two = transfer_moment_coefficient(&one, &force, shift(second), LINEAR).unwrap();
        let direct =
            transfer_moment_coefficient(&moment, &force, shift(first + second), LINEAR).unwrap();
        for (((_, c), (_, n)), ((_, a), (_, b))) in moment
            .points()
            .zip(force.points())
            .zip(two.points().zip(direct.points()))
        {
            let scale = c.abs() + (first.abs() + second.abs()) * n.abs();
            assert!(
                (a - b).abs() <= 4.0 * ulp(scale),
                "{first} + {second}: {a} vs {b}"
            );
        }
    }
}

// ---------------------------------------------------------------------
// Hand calculation and the closed-form body
// ---------------------------------------------------------------------

/// McCoy Table 2.1 by hand, with numbers that are exact in binary:
/// C_Mα = 2.5, C_Nα = 2.75. A quarter of a calibre toward the tail:
/// 2.5 + 0.25 × 2.75 = 3.1875. Half a calibre toward the nose:
/// 2.5 − 0.5 × 2.75 = 1.125.
#[test]
fn the_transfer_by_hand() {
    let moment = linear(&[(0.5, 2.5), (2.5, 2.5)]);
    let force = linear(&[(0.5, 2.75), (2.5, 2.75)]);
    for (delta, expected) in [(0.25, 3.1875), (-0.5, 1.125)] {
        let moved = transfer_moment_coefficient(&moment, &force, shift(delta), LINEAR).unwrap();
        assert_eq!(points(&moved), [(0.5, expected), (2.5, expected)]);
        assert_eq!(moved.coefficient(1.25).unwrap(), expected);
    }
}

/// A body with a constant normal force coefficient C_Nα = 2 acting 1.5
/// calibres behind the nose: by (2.25), C_Mα(x) = 2 (x − 1.5) for a centre
/// of gravity x calibres behind the nose. Every number is exact in binary,
/// so the transfer between any two centres of gravity must give the
/// closed form exactly.
#[test]
fn a_body_with_a_constant_centre_of_pressure() {
    let closed_form = |x: f64| 2.0 * (x - 1.5);
    let force = linear(&[(0.5, 2.0), (3.0, 2.0)]);
    let from = 2.5;
    let moment = linear(&[(0.5, closed_form(from)), (3.0, closed_form(from))]);
    assert_eq!(closed_form(from), 2.0);
    for to in [2.75, 1.5, 2.5, 2.0, 3.25, 0.0, 4.5] {
        let delta = CenterOfGravityShift::between_positions_from_nose(from, to).unwrap();
        let moved = transfer_moment_coefficient(&moment, &force, delta, LINEAR).unwrap();
        for (_, value) in moved.points() {
            assert_eq!(value, closed_form(to), "{to}");
        }
    }
    // The two the text names: 2.75 calibres gives 2.5, and the centre of
    // gravity at the centre of pressure gives no moment.
    assert_eq!(closed_form(2.75), 2.5);
    assert_eq!(closed_form(1.5), 0.0);
    // The moment grows as the centre of gravity moves aft: the centre of
    // pressure of a spin-stabilized body is ahead of it.
    assert!(closed_form(2.75) > closed_form(2.5));
}

/// C_Nα = C_Lα + C_D, McCoy (13.72), by hand.
#[test]
fn the_normal_force_by_hand() {
    let lift = linear(&[(0.5, 2.5), (1.5, 2.75), (2.5, 2.25)]);
    let drag = linear(&[(0.5, 0.25), (1.5, 0.375), (2.5, 0.3125)]);
    let normal = normal_force_table(&lift, &drag, LINEAR).unwrap();
    assert_eq!(points(&normal), [(0.5, 2.75), (1.5, 3.125), (2.5, 2.5625)]);
}

/// The Magnus pair uses the same relation (McCoy Table 2.1):
/// Ĉ_Mpα = C_Mpα + Δ C_Npα. A Magnus force that acts behind the centre of
/// gravity, C_Npα = −0.5 acting 0.5 calibre aft of it, has by the same
/// arm rule as (2.25) the moment C_Mpα = C_Npα (CG − CP) = (−0.5)(−0.5) =
/// 0.25. Moving the centre of gravity half a calibre aft puts it at the
/// centre of pressure: the moment vanishes. Moving it a full calibre aft
/// puts the force half a calibre ahead of it and reverses the moment.
#[test]
fn the_magnus_pair_follows_the_same_rule() {
    let magnus_moment = linear(&[(0.5, 0.25), (2.5, 0.25)]);
    let magnus_force = linear(&[(0.5, -0.5), (2.5, -0.5)]);
    for (delta, expected) in [(0.5, 0.0), (1.0, -0.25), (-0.5, 0.5)] {
        let moved =
            transfer_moment_coefficient(&magnus_moment, &magnus_force, shift(delta), LINEAR)
                .unwrap();
        assert_eq!(moved.coefficient(1.0).unwrap(), expected, "{delta}");
    }
}

// ---------------------------------------------------------------------
// The uncertainty of the shift
// ---------------------------------------------------------------------

#[test]
fn the_shift_uncertainty_profile_is_sigma_times_the_force() {
    let force = force();
    let uncertainty = shift_uncertainty(&force, 0.125).unwrap();
    assert_eq!(uncertainty.scale(), CoefficientScale::Absolute);
    assert_eq!(uncertainty.across_mach(), MachCorrelation::Full);
    assert_eq!(uncertainty.deviate(), Deviate::Normal);
    // σ C_N at each node of the force: 0.125 × (2, 3, 2.5, 2).
    assert_eq!(
        uncertainty.profile().points(),
        [(0.75, 0.25), (1.25, 0.375), (2.0, 0.3125), (3.0, 0.25)]
    );
    // A force of the other sign keeps its sign in the profile: the moment
    // then moves the other way for the same error of the shift.
    let negative = linear(&[(0.5, -0.5), (1.5, 0.25)]);
    assert_eq!(
        shift_uncertainty(&negative, 0.5)
            .unwrap()
            .profile()
            .points(),
        [(0.5, -0.25), (1.5, 0.125)]
    );
    for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            shift_uncertainty(&force, bad),
            Err(Error::InvalidParameter { .. })
        ));
    }
}

/// The profile is the standard deviation of the transferred coefficient
/// under a normally distributed error of the shift: sampled directly, with
/// the library's normal deviate from a seeded generator.
///
/// With n = 20 000 samples of a normal variable the sample standard
/// deviation has the relative standard error 1/√(2n) = 0.005; the bound
/// 5.5 of them (0.0275) has a two-sided tail of 3.8 × 10⁻⁸. The seed is
/// fixed and was not chosen by trial.
#[test]
fn a_sampled_shift_reproduces_the_profile() {
    let (moment, force) = (moment(), force());
    let (nominal, sigma) = (0.25, 0.04);
    let uncertainty = shift_uncertainty(&force, sigma).unwrap();
    let mut generator = ChaCha20Rng::seed_from_u64(20_261_222);
    let mut source = || generator.next_u64();
    let n = 20_000;
    let mach = 1.25;
    let mut values = Vec::with_capacity(n);
    for _ in 0..n {
        let delta = nominal + sigma * normal_deviate(&mut source);
        let moved = transfer_moment_coefficient(&moment, &force, shift(delta), LINEAR).unwrap();
        values.push(moved.coefficient(mach).unwrap());
    }
    let mean = values.iter().sum::<f64>() / n as f64;
    let variance = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n as f64 - 1.0);
    let expected = uncertainty.profile().value_at(mach).unwrap();
    assert_eq!(expected, sigma * 3.0);
    let ratio = variance.sqrt() / expected;
    eprintln!("sampled shift: standard deviation ratio {ratio}");
    assert!((ratio - 1.0).abs() <= 5.5 / (2.0 * n as f64).sqrt());
    // The mean is the nominal transfer, within 5.5 standard errors.
    let nominal_value = 3.125 + nominal * 3.0;
    assert!((mean - nominal_value).abs() <= 5.5 * expected / (n as f64).sqrt());
}

// The closed-form case of the modified point-mass model used by the
// coefficient uncertainty tests: no drag, horizontal fire, constant
// coefficients, classical yaw of repose (McCoy (9.57), (9.59)). The
// windage at range R is z = [x/(1 + x²)] g R²/(2V²) with
// x = (I_x/m d²)(C_Lα/C_Mα)(2π d/ℓ), ℓ the twist length; the derivation is
// in the header of `coefficient_uncertainty.rs`. Its error is of relative
// order (g R/V²)², 2.1 × 10⁻⁵ at 300 m.
const G: f64 = 9.806_65;
const V: f64 = 800.0;
const MASS: f64 = 168.0 * 64.798_91e-6;
const DIAMETER: f64 = 0.308 * 0.0254;
const AXIAL: f64 = 0.000_247 * 0.453_592_37 * 0.0254 * 0.0254;
const TWIST: f64 = 12.0 * 0.0254;

fn x_of(lift: f64, overturning: f64) -> f64 {
    AXIAL / (MASS * DIAMETER * DIAMETER) * (lift / overturning) * (2.0 * PI * DIAMETER / TWIST)
}

fn windage(x: f64, r: f64) -> f64 {
    x / (1.0 + x * x) * G * r * r / (2.0 * V * V)
}

fn closed_form_spin(lift: CoefficientTable, overturning: CoefficientTable) -> SpinProperties {
    SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(linear(&[(0.0, 0.0), (5.0, 0.0)]))
    .with_lift_force(lift)
    .with_overturning_moment(overturning)
}

fn closed_form_shot(spin: SpinProperties, model: Model) -> Shot<ConstantDrag, StandardAtmosphere> {
    Shot::new(
        Projectile::new(
            ConstantDrag::new(0.0).unwrap(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                .unwrap(),
        )
        .with_spin(spin),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(V),
    )
    .with_model(model)
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    ))
}

const CLASSICAL: Model = Model::ModifiedPointMass {
    yaw_of_repose: YawOfRepose::Classical,
};

/// The transfer and its uncertainty through a trajectory. A constant
/// C_Lα = 2 and C_Nα = 2.75, and C_Mα = 2.5 moved a quarter of a calibre
/// aft: 3.1875 (the hand value above). The windage of the closed-form
/// case is z(C_Mα) with x = x(2, C_Mα). An error u σ of the shift, σ =
/// 0.02, changes C_Mα by u σ C_Nα, so the sensitivity to the term's
/// deviate is
///
/// ∂z/∂u = −(σ C_Nα/C_Mα) x (1 − x²)/(1 + x²)² g R²/(2V²):
///
/// negative, because a centre of gravity further aft raises the
/// overturning moment and lowers the yaw of repose.
#[test]
fn a_transferred_moment_and_its_shift_uncertainty_in_a_trajectory() {
    let r = 300.0;
    let lift = linear(&[(0.0, 2.0), (5.0, 2.0)]);
    let normal = linear(&[(0.0, 2.75), (5.0, 2.75)]);
    let reference = linear(&[(0.0, 2.5), (5.0, 2.5)]);
    let moved = transfer_moment_coefficient(&reference, &normal, shift(0.25), LINEAR).unwrap();
    let shot = closed_form_shot(closed_form_spin(lift, moved), CLASSICAL);
    let point = shot.trajectory(&[Length::from_meters(r)]).unwrap()[0];
    let x = x_of(2.0, 3.1875);
    let expected = windage(x, r);
    let got = point.windage.meters();
    eprintln!(
        "transferred moment: windage {got:e} vs {expected:e} (rel {:.2e})",
        got / expected - 1.0
    );
    assert!((got / expected - 1.0).abs() <= 3e-5);
    // The unmoved moment gives a different windage, by the ratio of the
    // two moments to first order in x²: the test can tell them apart.
    assert!((windage(x_of(2.0, 2.5), r) / expected - 1.0).abs() > 0.2);

    let sigma = 0.02;
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        shift_uncertainty(&normal, sigma).unwrap(),
    );
    let target = Target::new(
        Length::from_meters(r),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let sensitivities = analysis.sensitivities().unwrap();
    assert_eq!(sensitivities.len(), 1);
    let slope = (1.0 - x * x) / (1.0 + x * x).powi(2);
    let expected = -(sigma * 2.75 / 3.1875) * x * slope * G * r * r / (2.0 * V * V);
    let got = sensitivities[0].windage_per_standard_deviation.meters();
    eprintln!(
        "shift uncertainty: windage per σ {got:e} vs {expected:e} (rel {:.2e})",
        got / expected - 1.0
    );
    assert!(expected < 0.0);
    // The closed form's own error (2.1e-5) and the truncation of the
    // difference quotient, as for the other coefficient sensitivities.
    assert!((got / expected - 1.0).abs() <= 1e-4);
}

// ---------------------------------------------------------------------
// The origin of a derived table
// ---------------------------------------------------------------------

fn borrowed(name: &str) -> CoefficientOrigin {
    CoefficientOrigin::Borrowed {
        reference: name.to_owned(),
    }
}

#[test]
fn a_derived_table_takes_the_stronger_origin_of_its_inputs() {
    let given = moment();
    let other = force();
    let a = moment().marked_borrowed("A");
    let b = force().marked_borrowed("B");
    type Form = fn(&CoefficientTable, &CoefficientTable) -> CoefficientTable;
    let forms: [Form; 2] = [
        |first, second| transfer_moment_coefficient(first, second, shift(0.1), LINEAR).unwrap(),
        |first, second| normal_force_table(first, second, LINEAR).unwrap(),
    ];
    for form in forms {
        assert_eq!(*form(&given, &other).origin(), CoefficientOrigin::Given);
        assert_eq!(*form(&a, &other).origin(), borrowed("A"));
        assert_eq!(*form(&given, &b).origin(), borrowed("B"));
        // Both borrowed: the first table's.
        assert_eq!(*form(&a, &b).origin(), borrowed("A"));
    }
}

#[cfg(feature = "serde")]
#[test]
fn a_shift_serializes_and_is_validated() {
    let json = serde_json::to_string(&shift(0.25)).unwrap();
    assert_eq!(json, r#"{"calibers":0.25}"#);
    assert_eq!(
        serde_json::from_str::<CenterOfGravityShift>(&json).unwrap(),
        shift(0.25)
    );
    assert!(serde_json::from_str::<CenterOfGravityShift>(r#"{"calibers":1e999}"#).is_err());
}
