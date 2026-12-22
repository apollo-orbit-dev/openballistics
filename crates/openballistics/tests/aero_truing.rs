// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the fit of a correction of the ratio of the lift force to the
//! overturning moment coefficient against observed windage.
//!
//! # The closed-form case
//!
//! Most expected values come from a case of the modified point-mass model
//! of R. L. McCoy, *Modern Exterior Ballistics*, §9.7, whose drift has a
//! closed form: horizontal fire in air of constant density with constant
//! coefficients C_D, C_Lα, C_Mα and C_lp. The numbers of the projectile are
//! illustrative; only the algebra is under test.
//!
//! With the classical yaw of repose (9.57) and the lift of (9.59), the
//! lift acceleration of a projectile flying along x under gravity is
//! h_L g/(1 + h_L²) to the right (for a right-hand spin), with
//! h_L = (I_x/(m d²))(C_Lα/C_Mα)(p d/v) (the derivation is in
//! `coefficient_uncertainty.rs`). To first order in h_L the sideways
//! acceleration is a_z = I_x p g R/(m d v), R = C_Lα/C_Mα.
//!
//! Sideways motion with drag: dv_z/dt = −k v v_z + a_z, k = ρ S C_D/(2m),
//! while along the flat path dv/dt = −k v². Hence
//! d(v_z/v)/dt = a_z/v, and with dx = v dt and dz/dx = v_z/v,
//!
//! z(X) = ∫₀^X a_z(x) (X − x)/v(x)² dx = (g R/(m d)) ∫₀^X I_x p(x) (X − x)/v(x)³ dx.
//!
//! For constant C_D, v = V₀ e^{−kx}; for constant C_lp the spin of (9.60)
//! is p = p₀ e^{Kx}, K = ρ S d² C_lp/(2 I_x), p₀ = 2π V₀/ℓ (twist length
//! ℓ). With c = 3k + K:
//!
//! z(X) = (I_x p₀ g R/(m d V₀³)) (e^{cX} − 1 − cX)/c².
//!
//! Neglected: the factor 1/(1 + h_L²) (relative −h_L²) and the fall of the
//! projectile (the path is not flat and the speed changes by the fall),
//! of relative order (g T/v)² with T the time of flight and v the speed at
//! X. An integration of the printed equations (9.57), (9.59) and (9.60),
//! written separately from this library in another language and run
//! outside this repository, differs from the closed form by −1.4·10⁻⁴,
//! −1.6·10⁻⁴ and −2.1·10⁻⁴ relative at 100, 300 and 600 m for the values
//! used here. The tolerance of every comparison with the closed form is
//! 2 (h_L² + (g T/v)²), computed from the inputs.
//!
//! The windage is proportional to R = C_Lα/C_Mα and to nothing else of the
//! two tables: it determines one factor on that ratio.
//!
//! # Statistical tolerances
//!
//! Every seed is fixed and none was tried and replaced. The acceptance
//! band of a coverage count is the exact binomial 99.9 % band, computed
//! here, so a correct implementation fails such a test with a probability
//! of at most 10⁻³ over the choice of seed.

mod support;

use std::f64::consts::PI;

use openballistics::Error;
use openballistics::atmosphere::{StandardAtmosphere, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable, Interpolation};
use openballistics::effects::EarthRotation;
use openballistics::stability::{
    CoefficientKind, CoefficientOrigin, CoefficientTable, EstimationMethod, SpinProperties, Twist,
};
use openballistics::statistics::normal_deviate;
use openballistics::trajectory::{
    AdaptiveTolerances, Integrator, Model, Projectile, Shot, Wind, YawOfRepose,
};
use openballistics::truing::{
    Configuration, LiftMomentCorrection, Observation, ObservationUncertainty, Parameter,
    ParameterEstimate, ParameterStandardError, Truing,
};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, Target, TargetShape, UncertainInputs,
    UncertaintyAnalysis,
};
use openballistics::units::{
    Angle, AngularVelocity, Density, Length, Mass, MomentOfInertia, Temperature, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// Standard gravity, the default of a shot (m/s²).
const G: f64 = 9.806_65;
/// Muzzle velocity (m/s).
const V0: f64 = 800.0;
/// Mass: 168 grains of exactly 64.798 91 mg (kg).
const MASS: f64 = 168.0 * 64.798_91e-6;
/// Diameter: 0.308 in (m).
const DIAMETER: f64 = 0.308 * 0.0254;
/// Axial moment of inertia: 0.000247 lb·in², 1 lb = 0.453 592 37 kg (kg·m²).
const AXIAL: f64 = 0.000_247 * 0.453_592_37 * 0.0254 * 0.0254;
/// Twist length: 12 in (m).
const TWIST: f64 = 12.0 * 0.0254;
/// Air density of the closed-form case (kg/m³).
const DENSITY: f64 = 1.225;
/// The constant coefficients of the closed-form case.
const DRAG: f64 = 0.3;
const SPIN_DAMPING: f64 = -0.012;
const LIFT: f64 = 2.0;
const MOMENT: f64 = 3.0;
/// A constant normal force coefficient for the shift of the centre of
/// gravity.
const NORMAL_FORCE: f64 = 2.5;

const CLASSICAL: Model = Model::ModifiedPointMass {
    yaw_of_repose: YawOfRepose::Classical,
};
const LIESKE_REITER: Model = Model::ModifiedPointMass {
    yaw_of_repose: YawOfRepose::LieskeReiter,
};

fn area() -> f64 {
    PI * DIAMETER * DIAMETER / 4.0
}

/// k = ρ S C_D/(2m), 1/m.
fn drag_rate() -> f64 {
    DENSITY * area() * DRAG / (2.0 * MASS)
}

/// K = ρ S d² C_lp/(2 I_x), 1/m.
fn spin_rate() -> f64 {
    DENSITY * area() * DIAMETER * DIAMETER * SPIN_DAMPING / (2.0 * AXIAL)
}

/// The closed-form windage at range `x` for the ratio C_Lα/C_Mα.
fn closed_form(ratio: f64, x: f64) -> f64 {
    let c = 3.0 * drag_rate() + spin_rate();
    let p0 = 2.0 * PI * V0 / TWIST;
    AXIAL * p0 * G * ratio / (MASS * DIAMETER * V0.powi(3)) * ((c * x).exp() - 1.0 - c * x)
        / (c * c)
}

/// h_L at the muzzle for the ratio C_Lα/C_Mα.
fn h_l(ratio: f64) -> f64 {
    AXIAL / (MASS * DIAMETER * DIAMETER) * ratio * (2.0 * PI * DIAMETER / TWIST)
}

/// The relative error bound of the closed form at range `x`:
/// 2 (h_L² + (g T/v)²), T = (e^{kx} − 1)/(k V₀), v = V₀ e^{−kx}.
fn closed_form_bound(ratio: f64, x: f64) -> f64 {
    let k = drag_rate();
    let time = ((k * x).exp() - 1.0) / (k * V0);
    let speed = V0 * (-k * x).exp();
    2.0 * (h_l(ratio).powi(2) + (G * time / speed).powi(2))
}

/// The relative error bound of the derivative of the closed form with
/// respect to a factor on the ratio. The sideways acceleration is
/// h_L g/(1 + h_L²); its derivative with respect to a factor on h_L is
/// h_L g (1 − h_L²)/(1 + h_L²)², which is h_L g (1 − 3 h_L²) to this order,
/// where the acceleration itself is h_L g (1 − h_L²). So the bound is
/// 2 (3 h_L² + (g T/v)²), with h_L taken where it is largest, at the end
/// of the flight: p d/v has grown there by e^{(K + k) x}.
fn derivative_bound(ratio: f64, x: f64) -> f64 {
    let k = drag_rate();
    let time = ((k * x).exp() - 1.0) / (k * V0);
    let speed = V0 * (-k * x).exp();
    let h = h_l(ratio) * ((spin_rate() + k) * x).exp();
    2.0 * (3.0 * h * h + (G * time / speed).powi(2))
}

fn constant(value: f64) -> CoefficientTable {
    CoefficientTable::with_interpolation(&[(0.0, value), (5.0, value)], Interpolation::Linear)
        .unwrap()
}

/// The spin properties of the closed-form case with the given lift force
/// and overturning moment tables.
fn spin_with(lift: CoefficientTable, moment: CoefficientTable) -> SpinProperties {
    SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(constant(SPIN_DAMPING))
    .with_lift_force(lift)
    .with_overturning_moment(moment)
}

fn test_spin() -> SpinProperties {
    spin_with(constant(LIFT), constant(MOMENT))
}

/// Tolerances far below every closed-form error here, and tighter than
/// those of a fit.
fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

type TestShot = Shot<ConstantDrag, UniformAtmosphere>;

/// The closed-form case: constant drag coefficient, air of constant
/// density, horizontal fire, no rotation of the earth.
fn test_shot(spin: SpinProperties, model: Model) -> TestShot {
    Shot::new(
        Projectile::from_mass_and_diameter(
            ConstantDrag::new(DRAG).unwrap(),
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            1.0,
        )
        .unwrap()
        .with_spin(spin),
        UniformAtmosphere::new(
            Density::from_kilograms_per_cubic_meter(DENSITY),
            Velocity::from_meters_per_second(340.0),
            Temperature::from_kelvin(288.15),
        )
        .unwrap(),
        Velocity::from_meters_per_second(V0),
    )
    .with_model(model)
    .with_integrator(tight())
}

fn meters(values: &[f64]) -> Vec<Length> {
    values.iter().map(|&x| Length::from_meters(x)).collect()
}

/// The windages of a shot at the given ranges (m).
fn windages<D, A>(shot: &Shot<D, A>, ranges: &[f64]) -> Vec<f64>
where
    D: openballistics::drag::DragModel,
    A: openballistics::atmosphere::Atmosphere,
{
    shot.trajectory(&meters(ranges))
        .unwrap()
        .iter()
        .map(|p| p.windage.meters())
        .collect()
}

/// Windage observations with a common standard uncertainty (m).
fn observe(ranges: &[f64], values: &[f64], sigma: f64) -> Vec<Observation> {
    ranges
        .iter()
        .zip(values)
        .map(|(&x, &z)| {
            Observation::windage(
                Length::from_meters(x),
                Length::from_meters(z),
                Length::from_meters(sigma),
            )
        })
        .collect()
}

/// A fit of a correction for data without the rotation of the earth.
fn truing(correction: LiftMomentCorrection) -> Truing {
    Truing::new()
        .with_lift_moment_correction(correction)
        .with_earth_rotation_required(false)
}

fn shift_carrier() -> LiftMomentCorrection {
    LiftMomentCorrection::CenterOfGravityShift {
        normal_force: constant(NORMAL_FORCE),
    }
}

const RANGES: [f64; 6] = [100.0, 200.0, 300.0, 400.0, 500.0, 600.0];

/// The windage of the model against the closed form, within the stated
/// bound.
#[test]
fn windage_matches_the_closed_form() {
    let shot = test_shot(test_spin(), CLASSICAL);
    for (&x, z) in [100.0, 300.0, 600.0]
        .iter()
        .zip(windages(&shot, &[100.0, 300.0, 600.0]))
    {
        let expected = closed_form(LIFT / MOMENT, x);
        let bound = closed_form_bound(LIFT / MOMENT, x);
        assert!(bound < 2e-3);
        assert!(
            (z / expected - 1.0).abs() <= bound,
            "{x} m: windage {z}, closed form {expected}, bound {bound}"
        );
        // The neglected terms lower the drift: the sign of the difference
        // is that of −h_L² and of the independent integration.
        assert!(z < expected);
    }
}

/// Observations equal to the closed form with the ratio multiplied by
/// 1.20: each carrier returns the value that gives that ratio, within the
/// accuracy of the closed form.
#[test]
fn each_carrier_recovers_the_factor_on_the_ratio() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let truth = 1.20;
    let values: Vec<f64> = RANGES
        .iter()
        .map(|&x| closed_form(truth * LIFT / MOMENT, x))
        .collect();
    let observations = observe(&RANGES, &values, 1e-3);
    let configurations = [Configuration::new(&shot, &observations)];
    let bound = closed_form_bound(truth * LIFT / MOMENT, 600.0);

    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .fit(&configurations)
        .unwrap();
    let k = fit.lift_force_scale().unwrap();
    assert!((k.value / truth - 1.0).abs() <= bound, "k = {}", k.value);
    assert!(k.lower < k.value && k.value < k.upper && k.standard_error > 0.0);
    assert_eq!(fit.parameters, [Parameter::LiftForceScale]);
    assert_eq!(
        fit.lift_moment_correction(),
        Some(&LiftMomentCorrection::LiftForceScale)
    );
    assert!(fit.overturning_moment_scale().is_none());
    assert!(fit.center_of_gravity_shift().is_none());
    assert!(fit.windage_offset().is_none());
    assert!(fit.crosswinds().is_empty());
    assert!(fit.prior_residuals.is_empty());
    assert_eq!(fit.degrees_of_freedom, RANGES.len() - 1);
    assert!(matches!(
        fit.estimates()[0],
        ParameterEstimate::LiftForceScale(e) if e == k
    ));

    // The overturning moment carries the factor as its reciprocal.
    let fit = truing(LiftMomentCorrection::OverturningMomentScale)
        .fit(&configurations)
        .unwrap();
    let k = fit.overturning_moment_scale().unwrap();
    assert!((k.value * truth - 1.0).abs() <= bound, "k = {}", k.value);
    assert_eq!(fit.parameters, [Parameter::OverturningMomentScale]);

    // The shift: C_Mα + Δ C_Nα = C_Mα/1.20, so Δ = C_Mα (1/1.20 − 1)/C_Nα
    // = −0.2 calibre. A relative error ε of the ratio is an error
    // ε (C_Mα/1.20)/C_Nα = ε calibres of Δ.
    let fit = truing(shift_carrier()).fit(&configurations).unwrap();
    let shift = fit.center_of_gravity_shift().unwrap();
    let expected = MOMENT * (1.0 / truth - 1.0) / NORMAL_FORCE;
    assert!((expected + 0.2).abs() < 1e-15);
    assert!(
        (shift.value - expected).abs() <= bound * (MOMENT / truth) / NORMAL_FORCE,
        "Δ = {}",
        shift.value
    );
    assert_eq!(fit.parameters, [Parameter::CenterOfGravityShift]);
    assert_eq!(fit.lift_moment_correction(), Some(&shift_carrier()));
}

/// Windages of the integration of the printed equations McCoy (9.57),
/// (9.59) and (9.60) that was written separately from this library (pure
/// Python, classical Runge–Kutta at a fixed step of 2·10⁻⁵ s, run outside
/// this repository) for the closed-form case with the lift force
/// coefficient 0.85 × 2.0: `(range in m, windage in m)`. Halving the step
/// from 4·10⁻⁵ s changed no value by more than 9·10⁻¹⁴ relative. No number
/// here comes from this library.
const INDEPENDENT_WINDAGES: [(f64, f64); 6] = [
    (100.0, 8.165_607_561_450e-4),
    (200.0, 3.520_764_048_484e-3),
    (300.0, 8.561_802_630_555e-3),
    (400.0, 1.649_572_829_236e-2),
    (500.0, 2.801_084_870_770e-2),
    (600.0, 4.395_914_289_193e-2),
];

/// The fit of the independent solver's windages returns the factor that
/// solver used, 0.85. Tolerance 10⁻⁸ relative: the fixture is printed to
/// 13 digits (5·10⁻¹³ relative), its step error is below 10⁻¹³, the
/// trajectories of the fit are integrated to a relative tolerance of
/// 10⁻¹² per step, and the iteration stops at a step of 10⁻¹⁰ of the
/// factor; 10⁻⁸ leaves two orders of magnitude for the accumulation of
/// the integration error along the path.
#[test]
fn windages_of_an_independent_solver_return_its_factor() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let (ranges, values): (Vec<f64>, Vec<f64>) = INDEPENDENT_WINDAGES.iter().copied().unzip();
    let observations = observe(&ranges, &values, 1e-3);
    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let k = fit.lift_force_scale().unwrap().value;
    assert!((k / 0.85 - 1.0).abs() <= 1e-8, "k = {k}");
    // Every residual is far below the stated 1 mm.
    assert!(fit.chi_squared < 1e-10, "χ² = {}", fit.chi_squared);
}

/// With the classical yaw of repose the two tables enter the trajectory
/// through their ratio alone (the acceleration is a function of h_L), so a
/// common factor on both changes nothing, and a factor s on the lift force
/// gives the trajectory of a factor 1/s on the overturning moment. Both
/// are exact in real arithmetic; the tolerance of 10⁻¹¹ relative is for
/// the rounding of the tables and its effect on the adaptive steps.
#[test]
fn classical_trajectory_depends_on_the_ratio_alone() {
    let rows = |lift: f64, moment: f64| {
        test_shot(spin_with(constant(lift), constant(moment)), CLASSICAL)
            .trajectory(&meters(&RANGES))
            .unwrap()
    };
    let nominal = rows(LIFT, MOMENT);
    let common = rows(1.3 * LIFT, 1.3 * MOMENT);
    let lift_scaled = rows(1.3 * LIFT, MOMENT);
    let moment_scaled = rows(LIFT, MOMENT / 1.3);
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-11 * b.abs();
    for (pair, name) in [
        (nominal.iter().zip(&common), "common factor"),
        (
            lift_scaled.iter().zip(&moment_scaled),
            "lift against moment",
        ),
    ] {
        for (a, b) in pair {
            assert!(
                close(a.windage.meters(), b.windage.meters()),
                "{name}: windage {} against {}",
                a.windage.meters(),
                b.windage.meters()
            );
            assert!(close(a.height.meters(), b.height.meters()), "{name}");
            assert!(close(
                a.velocity.meters_per_second(),
                b.velocity.meters_per_second()
            ));
            assert!(close(a.time.seconds(), b.time.seconds()));
        }
    }
    // The lift scale did change the windage, in proportion to the factor
    // up to the relative term h_L².
    for (a, b) in nominal.iter().zip(&lift_scaled) {
        let ratio = b.windage.meters() / a.windage.meters();
        assert!((ratio / 1.3 - 1.0).abs() <= 2.0 * (1.3 * h_l(LIFT / MOMENT)).powi(2));
    }
}

/// With the Magnus force and moment (the Lieske–Reiter form) a factor s on
/// the lift force and a factor 1/s on the overturning moment are no longer
/// the same trajectory, because the moment also divides the two Magnus
/// terms. The sideways acceleration is proportional to
///
/// F = (h_L + h_M h_P)/[(1 − h_M)² + (h_P + h_L)²],
///
/// h_M = (I_x/(m d²))(C_Npα/C_Mα)(p d/v)², h_P = (C_Mpα/C_Mα)(p d/v) (the
/// lift and Magnus force of (9.59) with the solution of the moment
/// balance of (9.56); the unit test of the solver checks this form). The
/// first case has (s h_L, h_M, h_P), the second (s h_L, s h_M, s h_P), and
/// to first order in the small quantities
///
/// ln F₂ − ln F₁ = (s² − 1) h_M h_P/(s h_L) + 2 (s − 1) h_M
///                 − (s² − 1) h_P² − 2 s (s − 1) h_P h_L.
///
/// The windages must agree to twice the sum of the absolute values of
/// these terms, taken where p d/v is largest (the end of the flight), and
/// must not agree to rounding: the difference is of the stated order, not
/// zero.
#[test]
fn lift_and_moment_scales_agree_to_the_order_of_the_magnus_terms() {
    let (magnus_force, magnus_moment) = (-0.3, -0.5);
    let s = 1.3;
    let rows = |lift: f64, moment: f64| {
        let spin = spin_with(constant(lift), constant(moment))
            .with_magnus_force(constant(magnus_force))
            .with_magnus_moment(constant(magnus_moment));
        windages(&test_shot(spin, LIESKE_REITER), &RANGES)
    };
    let lift_scaled = rows(s * LIFT, MOMENT);
    let moment_scaled = rows(LIFT, MOMENT / s);
    // p d/v at the end of the flight: (2π d/ℓ) e^{(K + k) X}.
    let x = RANGES[RANGES.len() - 1];
    let spin_ratio = 2.0 * PI * DIAMETER / TWIST * ((spin_rate() + drag_rate()) * x).exp();
    let inertia = AXIAL / (MASS * DIAMETER * DIAMETER);
    let h_l = inertia * (LIFT / MOMENT) * spin_ratio;
    let h_m = inertia * (magnus_force / MOMENT) * spin_ratio * spin_ratio;
    let h_p = (magnus_moment / MOMENT) * spin_ratio;
    let bound = 2.0
        * (((s * s - 1.0) * h_m * h_p / (s * h_l)).abs()
            + (2.0 * (s - 1.0) * h_m).abs()
            + ((s * s - 1.0) * h_p * h_p).abs()
            + (2.0 * s * (s - 1.0) * h_p * h_l).abs());
    assert!(bound < 5e-3, "bound {bound}");
    for (a, b) in lift_scaled.iter().zip(&moment_scaled) {
        let difference = (b / a - 1.0).abs();
        assert!(
            difference <= bound,
            "difference {difference}, bound {bound}"
        );
        assert!(difference > 1e-9, "difference {difference}");
    }
}

/// The derivative of the windage with respect to the lift force scale is
/// the windage itself (the windage is proportional to the ratio): with
/// one observation of uncertainty σ the standard error of the factor is
/// σ/|∂z/∂k| = σ/z, with z the closed form, within the bound of its
/// derivative.
#[test]
fn the_sensitivity_to_the_lift_scale_is_the_windage() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let sigma = 2e-3;
    for x in [300.0, 600.0] {
        let observations = observe(&[x], &[0.0], sigma);
        let precision = truing(LiftMomentCorrection::LiftForceScale)
            .expected_precision(&[Configuration::new(&shot, &observations)])
            .unwrap();
        let ParameterStandardError::LiftForceScale(error) = precision.standard_errors()[0] else {
            panic!("unexpected parameter");
        };
        assert_eq!(precision.lift_moment_correction(), Some(error));
        let expected = sigma / closed_form(LIFT / MOMENT, x);
        let bound = derivative_bound(LIFT / MOMENT, x);
        assert!(bound < 5e-3);
        assert!(
            (error / expected - 1.0).abs() <= bound,
            "{x} m: {error} against {expected}"
        );
        assert_eq!(precision.parameters, [Parameter::LiftForceScale]);
        assert!((precision.correlation[0][0] - 1.0).abs() < 1e-12);
        assert!((precision.condition_number - 1.0).abs() < 1e-12);
    }
}

/// The precision that a design can give equals the standard errors of a
/// fit to observations that equal the model's predictions, and does not
/// read the observed values.
#[test]
fn expected_precision_is_the_fit_of_exact_data() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let exact = windages(&shot, &RANGES);
    let sigma = 5e-4;
    let observations = observe(&RANGES, &exact, sigma);
    let truing = truing(LiftMomentCorrection::LiftForceScale).with_windage_offset(true);
    let configurations = [Configuration::new(&shot, &observations)];
    let fit = truing.fit(&configurations).unwrap();
    let precision = truing.expected_precision(&configurations).unwrap();
    assert_eq!(precision.parameters, fit.parameters);
    assert_eq!(
        precision.parameters,
        [Parameter::LiftForceScale, Parameter::WindageOffset]
    );
    let errors = precision.standard_errors();
    let k = fit.lift_force_scale().unwrap();
    let offset = fit.windage_offset().unwrap();
    // The data are the model at the starting point, so the fit ends there
    // (to the 10⁻¹² of its integrator) and its linearisation is this one.
    assert!((k.value - 1.0).abs() < 1e-6 * k.standard_error);
    let ParameterStandardError::LiftForceScale(a) = errors[0] else {
        panic!("unexpected parameter");
    };
    let ParameterStandardError::WindageOffset(b) = errors[1] else {
        panic!("unexpected parameter");
    };
    assert!((a / k.standard_error - 1.0).abs() < 1e-6);
    assert!((b.radians() / offset.standard_error.radians() - 1.0).abs() < 1e-6);
    assert!((precision.correlation[0][1] - fit.correlation[0][1]).abs() < 1e-6);
    assert!((precision.condition_number / fit.condition_number - 1.0).abs() < 1e-6);
    // Other observed values, same design: the same precision.
    let other = observe(&RANGES, &[0.3, -0.2, 0.1, 0.0, 5.0, -4.0], sigma);
    let again = truing
        .expected_precision(&[Configuration::new(&shot, &other)])
        .unwrap();
    assert_eq!(again, precision);
    // The offset costs precision: without it the factor is better known.
    let alone = self::truing(LiftMomentCorrection::LiftForceScale)
        .expected_precision(&configurations)
        .unwrap()
        .lift_moment_correction()
        .unwrap();
    assert!(alone < a);
}

/// A crosswind with a stated uncertainty σ_w is a nuisance parameter w
/// with the observation w = 0 ± σ_w. For a model linear in the parameters
/// this is generalised least squares on the other parameters with the
/// observation covariance Σ = diag(σ²) + σ_w² j jᵀ, j = ∂z/∂w: the
/// variance of the factor k is 1/(aᵀ Σ⁻¹ a) with a = ∂z/∂k, and by the
/// Sherman–Morrison formula
///
/// aᵀ Σ⁻¹ a = A − σ_w² B²/(1 + σ_w² C),
/// A = Σ a_i²/σ_i², B = Σ a_i j_i/σ_i², C = Σ j_i²/σ_i².
///
/// The test forms a and j from trajectories of its own (central
/// differences of a model that is linear in both to the order h_L²) and
/// compares the standard error with that formula, to 10⁻⁵ relative.
#[test]
fn a_crosswind_uncertainty_is_generalised_least_squares() {
    let sigma = 5e-4;
    let sigma_w = 0.05;
    let lifted = |k: f64| {
        windages(
            &test_shot(spin_with(constant(k * LIFT), constant(MOMENT)), CLASSICAL),
            &RANGES,
        )
    };
    let blown = |w: f64| {
        let shot = test_shot(test_spin(), CLASSICAL).with_wind(Wind::new(
            Velocity::from_meters_per_second(0.0),
            Velocity::from_meters_per_second(0.0),
            Velocity::from_meters_per_second(w),
        ));
        windages(&shot, &RANGES)
    };
    let difference = |plus: Vec<f64>, minus: Vec<f64>, width: f64| -> Vec<f64> {
        plus.iter()
            .zip(&minus)
            .map(|(p, m)| (p - m) / width)
            .collect()
    };
    let a = difference(lifted(1.01), lifted(0.99), 0.02);
    let j = difference(blown(0.5), blown(-0.5), 1.0);
    let sum = |x: &[f64], y: &[f64]| -> f64 {
        x.iter().zip(y).map(|(p, q)| p * q).sum::<f64>() / (sigma * sigma)
    };
    let (aa, ab, bb) = (sum(&a, &a), sum(&a, &j), sum(&j, &j));
    let expected =
        (1.0 / (aa - sigma_w * sigma_w * ab * ab / (1.0 + sigma_w * sigma_w * bb))).sqrt();
    // Without the wind error the variance would be 1/A: the wind matters.
    assert!(expected > 3.0 * (1.0 / aa).sqrt());

    let shot = test_shot(test_spin(), CLASSICAL);
    let observations = observe(&RANGES, &windages(&shot, &RANGES), sigma);
    let configurations = [Configuration::new(&shot, &observations)];
    let truing = truing(LiftMomentCorrection::LiftForceScale)
        .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(sigma_w));
    let precision = truing.expected_precision(&configurations).unwrap();
    let error = precision.lift_moment_correction().unwrap();
    assert!(
        (error / expected - 1.0).abs() <= 1e-5,
        "{error} against {expected}"
    );
    let fit = truing.fit(&configurations).unwrap();
    assert_eq!(
        fit.parameters,
        [
            Parameter::LiftForceScale,
            Parameter::Crosswind { configuration: 0 }
        ]
    );
    let k = fit.lift_force_scale().unwrap();
    assert!((k.standard_error / expected - 1.0).abs() <= 1e-5);
    // One parameter and one observation more: the degrees of freedom are
    // those of the fit of the factor alone.
    assert_eq!(fit.degrees_of_freedom, RANGES.len() - 1);
    let crosswinds = fit.crosswinds();
    assert_eq!(crosswinds.len(), 1);
    assert_eq!(crosswinds[0].0, 0);
    let w = crosswinds[0].1;
    // The variance of w in the same notation: A/(A (C + 1/σ_w²) − B²).
    let expected_w = (aa / (aa * (bb + 1.0 / (sigma_w * sigma_w)) - ab * ab)).sqrt();
    assert!((w.standard_error.meters_per_second() / expected_w - 1.0).abs() <= 1e-5);
    // The data hold no wind: w = 0, and its residual is 0.
    assert!(w.value.meters_per_second().abs() < 1e-6 * sigma_w);
    assert_eq!(fit.prior_residuals.len(), 1);
    assert!(fit.prior_residuals[0].abs() < 1e-6);
    assert_eq!(fit.residuals.len(), 1);
    assert_eq!(fit.residuals[0].len(), RANGES.len());

    // The residual of the crosswind is (0 − w)/σ_w and is part of χ²: data
    // from a true crosswind, fitted without the factor (crosswind alone,
    // which the windages determine), give the w that minimises
    // Σ (y − w j)²/σ² + w²/σ_w², w = (Σ y j/σ²)/(C + 1/σ_w²).
    let observed = blown(0.2);
    let nominal = windages(&shot, &RANGES);
    let excess: Vec<f64> = observed.iter().zip(&nominal).map(|(y, f)| y - f).collect();
    let observations = observe(&RANGES, &observed, sigma);
    let fit = Truing::new()
        .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(sigma_w))
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let w = fit.crosswinds()[0].1.value.meters_per_second();
    let expected = sum(&excess, &j) / (bb + 1.0 / (sigma_w * sigma_w));
    assert!((w / expected - 1.0).abs() <= 1e-5, "{w} against {expected}");
    assert!(w < 0.2);
    assert!((fit.prior_residuals[0] + w / sigma_w).abs() <= 1e-9);
    let from_rows: f64 = fit.residuals[0].iter().map(|r| r * r).sum::<f64>()
        + fit.prior_residuals[0] * fit.prior_residuals[0];
    assert!((fit.chi_squared / from_rows - 1.0).abs() <= 1e-12);
}

#[allow(clippy::panic)]
fn refused(
    result: Result<openballistics::truing::TruingResult, Error>,
) -> (&'static str, &'static str) {
    match result {
        Err(Error::ParametersNotIdentifiable {
            parameter, reason, ..
        }) => (parameter, reason),
        other => panic!("expected a refusal, got {other:?}"),
    }
}

/// What the observations cannot determine is refused.
#[test]
fn designs_that_cannot_determine_the_correction_are_refused() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let lift = || truing(LiftMomentCorrection::LiftForceScale);
    let at = |ranges: &[f64], sigma: f64| observe(ranges, &windages(&shot, ranges), sigma);

    // A correction and a zero offset from two observations at one range:
    // both move that one windage, and nothing separates them.
    let same_range = [at(&[500.0], 1e-3), at(&[500.0], 1e-3)].concat();
    let (_, reason) = refused(
        lift()
            .with_windage_offset(true)
            .fit(&[Configuration::new(&shot, &same_range)]),
    );
    assert!(reason.contains("condition number"), "{reason}");
    // Two configurations at the same range each: the same.
    let other = at(&[500.0], 1e-3);
    let (_, reason) = refused(lift().with_windage_offset(true).fit(&[
        Configuration::new(&shot, &other),
        Configuration::new(&shot, &other),
    ]));
    assert!(reason.contains("condition number"), "{reason}");
    assert!(matches!(
        lift()
            .with_windage_offset(true)
            .expected_precision(&[Configuration::new(&shot, &same_range)]),
        Err(Error::ParametersNotIdentifiable { .. })
    ));

    // A correction and a zero offset from one observation.
    let single = at(&[500.0], 1e-3);
    let (parameter, reason) = refused(
        lift()
            .with_windage_offset(true)
            .fit(&[Configuration::new(&shot, &single)]),
    );
    assert_eq!(parameter, "windage offset");
    assert!(reason.contains("fewer observations"), "{reason}");
    // Without the offset one windage does determine the factor (if the
    // zero is exact): one observation, one parameter.
    let fit = lift().fit(&[Configuration::new(&shot, &single)]).unwrap();
    assert_eq!(fit.degrees_of_freedom, 0);
    assert!((fit.lift_force_scale().unwrap().value - 1.0).abs() < 1e-9);

    // A span too short for the precision of the windages: 100 to 300 m at
    // 20 mm with the zero offset. The condition number does not refuse
    // this; the interval of the factor reaches zero, and the precision
    // asked for beforehand says so (a standard error above 1/1.96 of the
    // factor puts zero inside the 95 % interval).
    let short = at(&[100.0, 200.0, 300.0], 0.02);
    let configurations = [Configuration::new(&shot, &short)];
    let precision = lift()
        .with_windage_offset(true)
        .expected_precision(&configurations)
        .unwrap();
    assert!(precision.condition_number < 1e3);
    let error = precision.lift_moment_correction().unwrap();
    assert!(error > 1.0 / 1.96, "standard error {error}");
    let (parameter, reason) = refused(lift().with_windage_offset(true).fit(&configurations));
    assert_eq!(parameter, "lift force scale");
    assert!(reason.contains("reaches a coefficient of zero"), "{reason}");
    // The same for the other carriers.
    for (correction, name) in [
        (
            LiftMomentCorrection::OverturningMomentScale,
            "overturning moment scale",
        ),
        (shift_carrier(), "centre of gravity shift"),
    ] {
        let (parameter, reason) = refused(
            truing(correction)
                .with_windage_offset(true)
                .fit(&configurations),
        );
        assert_eq!(parameter, name);
        assert!(reason.contains("reaches a coefficient of zero"), "{reason}");
    }
    // The rule is the interval at the level asked for, not a fixed
    // threshold: with windages to 600 m whose uncertainty is set so that
    // the standard error of the factor is 0.4, the 95 % interval
    // (1 ± 1.96 × 0.4) stays above zero and the fit is returned; the 99 %
    // interval (1 ± 2.58 × 0.4) reaches zero and the fit is refused.
    let reference = lift()
        .with_windage_offset(true)
        .expected_precision(&[Configuration::new(&shot, &at(&RANGES, 1e-3))])
        .unwrap()
        .lift_moment_correction()
        .unwrap();
    let wide = at(&RANGES, 1e-3 * 0.4 / reference);
    let configurations = [Configuration::new(&shot, &wide)];
    let fit = lift()
        .with_windage_offset(true)
        .fit(&configurations)
        .unwrap();
    let k = fit.lift_force_scale().unwrap();
    assert!((k.standard_error - 0.4).abs() < 1e-6);
    assert!(k.lower > 0.2 && k.lower < 0.23);
    let (_, reason) = refused(
        lift()
            .with_windage_offset(true)
            .with_confidence_level(0.99)
            .fit(&configurations),
    );
    assert!(reason.contains("reaches a coefficient of zero"), "{reason}");

    // The point-mass model does not read the tables.
    let point_mass = test_shot(test_spin(), Model::PointMass);
    let observations = at(&RANGES, 1e-3);
    let (parameter, reason) =
        refused(lift().fit(&[Configuration::new(&point_mass, &observations)]));
    assert_eq!(parameter, "lift force scale");
    assert!(reason.contains("does not read the table"), "{reason}");
}

/// Observed windages of the sign opposite to the model's drift (a twist
/// of the other hand, or windage counted positive to the left) drive the
/// correction to the edge of its domain. The fit refuses, and the message
/// names the twist and the sign convention.
#[test]
fn windages_of_the_opposite_sign_are_refused() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let mirrored: Vec<f64> = windages(&shot, &RANGES).iter().map(|z| -z).collect();
    let observations = observe(&RANGES, &mirrored, 1e-3);
    for correction in [
        LiftMomentCorrection::LiftForceScale,
        LiftMomentCorrection::OverturningMomentScale,
        shift_carrier(),
    ] {
        let (_, reason) = refused(
            truing(correction)
                .with_max_iterations(30)
                .fit(&[Configuration::new(&shot, &observations)]),
        );
        assert!(reason.contains("hand of the twist"), "{reason}");
        assert!(reason.contains("positive to the right"), "{reason}");
    }
}

/// Settings that are invalid, before any trajectory.
#[test]
fn invalid_settings_are_errors() {
    let shot = test_shot(test_spin(), CLASSICAL);
    let observations = observe(&RANGES, &windages(&shot, &RANGES), 1e-3);
    let configurations = [Configuration::new(&shot, &observations)];
    let lift = || truing(LiftMomentCorrection::LiftForceScale);
    let invalid = |truing: Truing, name: &str| match truing.fit(&configurations) {
        Err(Error::InvalidParameter { parameter, .. }) => {
            assert_eq!(parameter, name);
            // The precision of the design applies the same validation.
            assert!(matches!(
                truing.expected_precision(&configurations),
                Err(Error::InvalidParameter { .. })
            ));
        }
        other => panic!("expected an invalid parameter, got {other:?}"),
    };
    let wind = Velocity::from_meters_per_second;
    invalid(
        lift().with_crosswind_uncertainty(1, wind(0.2)),
        "configuration of a crosswind uncertainty",
    );
    invalid(
        lift()
            .with_crosswind_uncertainty(0, wind(0.2))
            .with_crosswind_uncertainty(0, wind(0.3)),
        "configuration of a crosswind uncertainty",
    );
    for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        invalid(
            lift().with_crosswind_uncertainty(0, wind(bad)),
            "crosswind uncertainty",
        );
    }
    invalid(
        lift()
            .with_crosswind_uncertainty(0, wind(0.2))
            .with_observation_uncertainty(ObservationUncertainty::RelativeOnly),
        "crosswind uncertainty",
    );
    // The rotation of the earth is required for a correction unless the
    // requirement is switched off by name; it is not required otherwise.
    invalid(
        Truing::new().with_lift_moment_correction(LiftMomentCorrection::LiftForceScale),
        "earth rotation",
    );
    assert!(
        Truing::new()
            .with_windage_offset(true)
            .fit(&configurations)
            .is_ok()
    );
    let rotating = test_shot(test_spin(), CLASSICAL).with_earth_rotation(
        EarthRotation::new(Angle::from_degrees(45.0), Angle::from_degrees(0.0)).unwrap(),
    );
    let rotating_observations = observe(&RANGES, &windages(&rotating, &RANGES), 1e-3);
    let fit = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .fit(&[Configuration::new(&rotating, &rotating_observations)])
        .unwrap();
    assert!((fit.lift_force_scale().unwrap().value - 1.0).abs() < 1e-8);

    // A projectile without the data of the carrier.
    let missing =
        |shot: &TestShot, correction: LiftMomentCorrection, what: &str| match truing(correction)
            .fit(&[Configuration::new(shot, &observations)])
        {
            Err(Error::MissingProjectileData { data }) => {
                assert!(data.contains(what), "{data}");
            }
            other => panic!("expected missing data, got {other:?}"),
        };
    let bare = Shot::new(
        Projectile::from_mass_and_diameter(
            ConstantDrag::new(DRAG).unwrap(),
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            1.0,
        )
        .unwrap(),
        UniformAtmosphere::new(
            Density::from_kilograms_per_cubic_meter(DENSITY),
            Velocity::from_meters_per_second(340.0),
            Temperature::from_kelvin(288.15),
        )
        .unwrap(),
        Velocity::from_meters_per_second(V0),
    );
    missing(
        &bare,
        LiftMomentCorrection::LiftForceScale,
        "spin properties",
    );
    let no_tables = SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap();
    let without = test_shot(no_tables, Model::PointMass);
    missing(&without, LiftMomentCorrection::LiftForceScale, "lift force");
    missing(
        &without,
        LiftMomentCorrection::OverturningMomentScale,
        "overturning moment",
    );
    missing(&without, shift_carrier(), "overturning moment");

    // A second correction replaces the first: two cannot be selected.
    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .with_lift_moment_correction(LiftMomentCorrection::OverturningMomentScale)
        .fit(&configurations)
        .unwrap();
    assert_eq!(fit.parameters, [Parameter::OverturningMomentScale]);
    assert_eq!(
        fit.lift_moment_correction(),
        Some(&LiftMomentCorrection::OverturningMomentScale)
    );
    // And none can be selected again.
    assert!(matches!(
        truing(LiftMomentCorrection::LiftForceScale)
            .without_lift_moment_correction()
            .fit(&configurations),
        Err(Error::InvalidParameter { parameter, .. }) if parameter == "fitted parameters"
    ));
    // A result without a correction has none to apply.
    let fit = Truing::new()
        .with_windage_offset(true)
        .fit(&configurations)
        .unwrap();
    assert!(fit.lift_moment_correction().is_none());
    assert!(matches!(
        fit.corrected_spin_properties(&test_spin()),
        Err(Error::InvalidParameter { .. })
    ));
    assert!(matches!(
        fit.coefficient_uncertainties(),
        Err(Error::InvalidParameter { .. })
    ));
}

/// A name, a way to mark a table and the origin the mark gives.
type Marking = (
    &'static str,
    fn(CoefficientTable) -> CoefficientTable,
    CoefficientOrigin,
);

/// The three origins of a table.
fn origins() -> [Marking; 3] {
    [
        ("given", |t| t, CoefficientOrigin::Given),
        (
            "estimated",
            |t| t.marked_estimated(EstimationMethod::Moore72),
            CoefficientOrigin::Estimated {
                method: EstimationMethod::Moore72,
            },
        ),
        (
            "borrowed",
            |t| t.marked_borrowed("Reference A"),
            CoefficientOrigin::Borrowed {
                reference: "Reference A".to_owned(),
            },
        ),
    ]
}

/// The corrected spin properties: the carrier's table holds the corrected
/// values on the grid of the transfer or of the table itself, keeps its
/// origin and gains the fitted mark; nothing else changes; the shot with
/// them reproduces the fit; and every result computed from it lists the
/// coefficient as fitted, next to what it was.
#[test]
fn corrected_properties_keep_their_origin_and_gain_the_fitted_mark() {
    let truth = 1.20;
    let values: Vec<f64> = RANGES
        .iter()
        .map(|&x| closed_form(truth * LIFT / MOMENT, x))
        .collect();
    let sigma = 1e-3;
    let observations = observe(&RANGES, &values, sigma);
    for (name, mark, origin) in origins() {
        for (correction, kind) in [
            (
                LiftMomentCorrection::LiftForceScale,
                CoefficientKind::LiftForce,
            ),
            (
                LiftMomentCorrection::OverturningMomentScale,
                CoefficientKind::OverturningMoment,
            ),
            (
                LiftMomentCorrection::CenterOfGravityShift {
                    normal_force: mark(constant(NORMAL_FORCE)),
                },
                CoefficientKind::OverturningMoment,
            ),
        ] {
            let spin = spin_with(mark(constant(LIFT)), mark(constant(MOMENT)));
            let shot = test_shot(spin.clone(), CLASSICAL);
            let fit = truing(correction.clone())
                .fit(&[Configuration::new(&shot, &observations)])
                .unwrap();
            let corrected = fit.corrected_spin_properties(&spin).unwrap();
            let table = corrected.coefficient_table(kind).unwrap();
            assert!(table.is_fitted(), "{name}, {correction:?}");
            assert_eq!(*table.origin(), origin, "{name}, {correction:?}");
            assert_eq!(corrected.coefficient_origin(kind), Some(&origin));
            // The corrected values.
            let nominal = spin.coefficient_table(kind).unwrap();
            assert_eq!(table.interpolation(), nominal.interpolation());
            assert_eq!(table.mach_range(), nominal.mach_range());
            let (factor, offset) = match &correction {
                LiftMomentCorrection::LiftForceScale => {
                    (fit.lift_force_scale().unwrap().value, 0.0)
                }
                LiftMomentCorrection::OverturningMomentScale => {
                    (fit.overturning_moment_scale().unwrap().value, 0.0)
                }
                _ => (
                    1.0,
                    fit.center_of_gravity_shift().unwrap().value * NORMAL_FORCE,
                ),
            };
            for ((mach, value), (nominal_mach, nominal_value)) in
                table.points().zip(nominal.points())
            {
                assert_eq!(mach, nominal_mach);
                let expected = nominal_value * factor + offset;
                assert!((value / expected - 1.0).abs() <= 4.0 * f64::EPSILON);
            }
            // Every other table and property is as it was.
            for other in [
                CoefficientKind::SpinDamping,
                CoefficientKind::LiftForce,
                CoefficientKind::OverturningMoment,
            ] {
                if other != kind {
                    assert_eq!(
                        corrected.coefficient_table(other),
                        spin.coefficient_table(other)
                    );
                    assert!(!corrected.coefficient_table(other).unwrap().is_fitted());
                }
            }
            assert_eq!(corrected.mass(), spin.mass());
            assert_eq!(corrected.twist(), spin.twist());
            assert_eq!(
                corrected.axial_moment_of_inertia(),
                spin.axial_moment_of_inertia()
            );

            // The record of the projectile: fitted, and what it was.
            let record = corrected.coefficient_origins();
            assert_eq!(record.fitted().collect::<Vec<_>>(), [kind]);
            assert!(!record.is_all_given());
            assert_eq!(
                record.borrowed().collect::<Vec<_>>(),
                spin.coefficient_origins().borrowed().collect::<Vec<_>>()
            );
            assert_eq!(
                record.estimated().collect::<Vec<_>>(),
                spin.coefficient_origins().estimated().collect::<Vec<_>>()
            );
            assert_eq!(spin.coefficient_origins().fitted().count(), 0);

            // The corrected shot reproduces the observations as the fit
            // left them: prediction = observed − residual σ.
            let corrected_shot = test_shot(corrected.clone(), CLASSICAL);
            assert_eq!(corrected_shot.coefficient_origins(), record);
            let rows = corrected_shot.trajectory(&meters(&RANGES)).unwrap();
            for ((row, y), r) in rows.iter().zip(&values).zip(&fit.residuals[0]) {
                assert_eq!(row.coefficient_origins, record);
                assert!((row.windage.meters() - (y - r * sigma)).abs() <= 1e-11);
            }

            // Analyses of the corrected shot, with the uncertainty that
            // the fit reports: the samples perturb the fitted table, and
            // the results still say that it is fitted.
            let target = Target::new(
                Length::from_meters(300.0),
                TargetShape::Circle {
                    radius: Length::from_meters(10.0),
                },
            );
            let analysis =
                UncertaintyAnalysis::new(&corrected_shot, target, UncertainInputs::new())
                    .with_coefficient_uncertainties(fit.coefficient_uncertainties().unwrap());
            assert_eq!(analysis.coefficient_origins(), record);
            let mut generator = ChaCha20Rng::seed_from_u64(11);
            let result = analysis
                .monte_carlo(16, &mut || generator.next_u64())
                .unwrap();
            assert_eq!(result.coefficient_origins, record);
            assert!(result.covariance[1][1].square_meters() > 0.0);
            assert_eq!(analysis.error_budget().unwrap().coefficient_origins, record);

            #[cfg(feature = "serde")]
            {
                let back: SpinProperties =
                    serde_json::from_str(&serde_json::to_string(&corrected).unwrap()).unwrap();
                assert_eq!(
                    back.coefficient_table(kind),
                    corrected.coefficient_table(kind)
                );
                assert_eq!(back.coefficient_origins(), record);
                // The result keeps its correction, and applies it again.
                let json = serde_json::to_string(&fit).unwrap();
                let again: openballistics::truing::TruingResult =
                    serde_json::from_str(&json).unwrap();
                assert_eq!(again.lift_moment_correction(), Some(&correction));
                assert_eq!(
                    again
                        .corrected_spin_properties(&spin)
                        .unwrap()
                        .coefficient_table(kind),
                    corrected.coefficient_table(kind)
                );
                // A result serialized before these fields existed.
                let mut value = serde_json::to_value(&fit).unwrap();
                let object = value.as_object_mut().unwrap();
                object.remove("prior_residuals");
                object.remove("correction");
                let old: openballistics::truing::TruingResult =
                    serde_json::from_value(value).unwrap();
                assert!(old.lift_moment_correction().is_none());
                assert!(old.prior_residuals.is_empty());
            }
        }
    }
    // A shift with tables of two origins takes the origin of the transfer:
    // the stronger of the two (borrowed before estimated before given).
    let spin = test_spin();
    let shot = test_shot(spin.clone(), CLASSICAL);
    let fit = truing(LiftMomentCorrection::CenterOfGravityShift {
        normal_force: constant(NORMAL_FORCE).marked_borrowed("Reference B"),
    })
    .fit(&[Configuration::new(&shot, &observations)])
    .unwrap();
    let corrected = fit.corrected_spin_properties(&spin).unwrap();
    let table = corrected.overturning_moment().unwrap();
    assert!(table.is_fitted());
    assert_eq!(
        *table.origin(),
        CoefficientOrigin::Borrowed {
            reference: "Reference B".to_owned()
        }
    );
}

/// The uncertainty that the fit reports for its corrected table, put
/// through the linear error budget, is the standard error of the fitted
/// value times the derivative of the windage: with z₁ the closed-form
/// windage at the nominal ratio, z = k z₁ for the lift scale, z₁/k for the
/// moment scale and z₁ C_Mα/(C_Mα + Δ C_Nα) for the shift, so
/// |∂z/∂k| = z₁, z₁/k², z₁ C_Mα C_Nα/(C_Mα + Δ C_Nα)². Within the bound of
/// the derivative of the closed form (which includes the nonlinearity in
/// h_L).
#[test]
fn the_reported_uncertainty_gives_the_spread_of_the_fitted_value() {
    let truth = 1.20;
    let values: Vec<f64> = RANGES
        .iter()
        .map(|&x| closed_form(truth * LIFT / MOMENT, x))
        .collect();
    let observations = observe(&RANGES, &values, 1e-3);
    let spin = test_spin();
    let shot = test_shot(spin.clone(), CLASSICAL);
    let at = 300.0;
    let z1 = closed_form(LIFT / MOMENT, at);
    let bound = derivative_bound(truth * LIFT / MOMENT, at);
    for correction in [
        LiftMomentCorrection::LiftForceScale,
        LiftMomentCorrection::OverturningMomentScale,
        shift_carrier(),
    ] {
        let fit = truing(correction.clone())
            .fit(&[Configuration::new(&shot, &observations)])
            .unwrap();
        let (estimate, derivative) = match &correction {
            LiftMomentCorrection::LiftForceScale => {
                let k = fit.lift_force_scale().unwrap();
                (k, z1)
            }
            LiftMomentCorrection::OverturningMomentScale => {
                let k = fit.overturning_moment_scale().unwrap();
                (k, z1 / (k.value * k.value))
            }
            _ => {
                let shift = fit.center_of_gravity_shift().unwrap();
                let moved = MOMENT + shift.value * NORMAL_FORCE;
                (shift, z1 * MOMENT * NORMAL_FORCE / (moved * moved))
            }
        };
        let corrected = test_shot(fit.corrected_spin_properties(&spin).unwrap(), CLASSICAL);
        let target = Target::new(
            Length::from_meters(at),
            TargetShape::Circle {
                radius: Length::from_meters(10.0),
            },
        );
        let terms = fit.coefficient_uncertainties().unwrap();
        assert_eq!(terms.terms().len(), 1);
        let budget = UncertaintyAnalysis::new(&corrected, target, UncertainInputs::new())
            .with_coefficient_uncertainties(terms)
            .error_budget()
            .unwrap();
        let spread = budget.windage_variance.square_meters().sqrt();
        let expected = estimate.standard_error * derivative;
        assert!(
            (spread / expected - 1.0).abs() <= bound,
            "{correction:?}: {spread} against {expected}"
        );
    }
    // A caller's own term for the same table would be replaced by it, not
    // added: the term is one relative term on the carrier.
    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let k = fit.lift_force_scale().unwrap();
    assert_eq!(
        fit.coefficient_uncertainties().unwrap(),
        CoefficientUncertainties::new().with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(k.standard_error / k.value)
        )
    );
}

// ---------------------------------------------------------------------
// A real bullet: the .308 in 168 gr bullet of McCoy's Example 9.1 with the
// coefficient tables of `support`, its own drag curve, the standard
// atmosphere and the rotation of the earth.
// ---------------------------------------------------------------------

type BulletShot = Shot<DragTable, StandardAtmosphere>;

fn bullet_mass() -> Mass {
    Mass::from_grains(168.0)
}

fn bullet_shot(spin: SpinProperties, muzzle_velocity: f64, form_factor: f64) -> BulletShot {
    Shot::new(
        Projectile::from_mass_and_diameter(
            support::drag_table(),
            bullet_mass(),
            support::diameter(),
            form_factor,
        )
        .unwrap()
        .with_spin(spin),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(muzzle_velocity),
    )
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(LIESKE_REITER)
    .with_earth_rotation(
        EarthRotation::new(Angle::from_degrees(45.0), Angle::from_degrees(90.0)).unwrap(),
    )
}

/// The bullet's spin properties with the lift force table multiplied by
/// `factor`, built from the points (not through the fit).
fn bullet_spin(factor: f64) -> SpinProperties {
    let lift: Vec<(f64, f64)> = support::LIFT_FORCE
        .iter()
        .map(|&(mach, value)| (mach, factor * value))
        .collect();
    support::modified_point_mass_properties(bullet_mass(), support::twist()).with_lift_force(
        CoefficientTable::with_interpolation(&lift, Interpolation::Linear).unwrap(),
    )
}

const BULLET_VELOCITY: f64 = 792.48;
const BULLET_RANGES: [f64; 8] = [100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0];
const TRUE_FACTOR: f64 = 1.15;
/// The true windage zero offset: 0.08 mrad.
const TRUE_OFFSET: f64 = 0.08e-3;

/// The true shot of the recovery tests: the truth's lift table, zero
/// offset and crosswind, integrated at a tolerance tighter than the fit's.
fn true_bullet_shot(crosswind: f64) -> BulletShot {
    bullet_shot(bullet_spin(TRUE_FACTOR), BULLET_VELOCITY, 1.0)
        .with_windage(Angle::from_radians(TRUE_OFFSET))
        .with_wind(Wind::new(
            Velocity::from_meters_per_second(0.0),
            Velocity::from_meters_per_second(0.0),
            Velocity::from_meters_per_second(crosswind),
        ))
        .with_integrator(tight())
}

/// Noise-free data of a known truth (factor, zero offset) return it.
#[test]
fn noise_free_data_recover_the_factor_and_the_zero_offset() {
    let observed = windages(&true_bullet_shot(0.0), &BULLET_RANGES);
    let observations = observe(&BULLET_RANGES, &observed, 2e-3);
    let shot = bullet_shot(bullet_spin(1.0), BULLET_VELOCITY, 1.0);
    let fit = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .with_windage_offset(true)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let k = fit.lift_force_scale().unwrap().value;
    let offset = fit.windage_offset().unwrap().value.radians();
    assert!((k / TRUE_FACTOR - 1.0).abs() <= 1e-8, "k = {k}");
    assert!(
        (offset / TRUE_OFFSET - 1.0).abs() <= 1e-8,
        "offset = {offset}"
    );
    assert!(fit.chi_squared < 1e-12);
}

/// The acceptance band of a coverage count: the smallest `lo` and largest
/// `hi` with P(X < lo) ≤ 0.0005 and P(X > hi) ≤ 0.0005 for X ~ Bin(n, p),
/// by exact summation of the probability mass function (in logarithms).
fn binomial_band(n: u64, p: f64) -> (u64, u64) {
    let ln_pmf = |k: u64| {
        let mut ln_choose = 0.0_f64;
        for j in 1..=k {
            ln_choose += ((n - j + 1) as f64).ln() - (j as f64).ln();
        }
        ln_choose + k as f64 * p.ln() + (n - k) as f64 * (1.0 - p).ln()
    };
    let pmf: Vec<f64> = (0..=n).map(|k| ln_pmf(k).exp()).collect();
    let mut lo = 0;
    let mut below = 0.0;
    while below + pmf[lo as usize] <= 0.0005 {
        below += pmf[lo as usize];
        lo += 1;
    }
    let mut hi = n;
    let mut above = 0.0;
    while above + pmf[hi as usize] <= 0.0005 {
        above += pmf[hi as usize];
        hi -= 1;
    }
    (lo, hi)
}

/// Standard uncertainty of the windages of the coverage test (m) and of
/// its crosswind (m/s).
const COVERAGE_SIGMA: f64 = 2e-3;
const COVERAGE_WIND_SIGMA: f64 = 0.03;

/// 200 independent data sets: windages at eight ranges with normal errors
/// of 2 mm, from a truth with the factor 1.15, a zero offset of 0.08 mrad
/// and, with known uncertainties, a crosswind drawn anew for each data set
/// from N(0, (0.03 m/s)²). The fit knows the crosswind only as
/// 0 ± 0.03 m/s.
/// The number of 95 % intervals that cover the truth must lie in the exact
/// binomial 99.9 % band for p = 0.95, n = 200, for the factor and for the
/// zero offset. The windage is linear in the three parameters (in the
/// factor to the order h_L²), where the intervals are exact.
///
/// With relative uncertainties only (no crosswind, whose stated
/// uncertainty is absolute), the same for the Student-t intervals.
#[test]
fn confidence_intervals_cover_the_truth_at_the_stated_rate() {
    const DATA_SETS: u64 = 200;
    let (lo, hi) = binomial_band(DATA_SETS, 0.95);
    let shot = bullet_shot(bullet_spin(1.0), BULLET_VELOCITY, 1.0);
    let base = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .with_windage_offset(true);
    // The design keeps the interval of the factor far from zero, so that
    // no data set is refused and the count is of all of them: with a standard
    // error below a tenth of the factor, the lower end 1.15 − 1.96 SE
    // reaches zero only for an estimate ten standard errors low. (The
    // uncertainties of the design were chosen for this, with a crosswind
    // known to 0.1 m/s the standard error would be 0.29 and a few data
    // sets in a hundred would be refused.)
    let placeholder = observe(&BULLET_RANGES, &[0.0; 8], COVERAGE_SIGMA);
    let known = base
        .clone()
        .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(COVERAGE_WIND_SIGMA));
    for truing in [&known, &base] {
        let error = truing
            .expected_precision(&[Configuration::new(&shot, &placeholder)])
            .unwrap()
            .lift_moment_correction()
            .unwrap();
        eprintln!("standard error of the factor by design: {error}");
        assert!(error < 0.115, "standard error {error}");
    }
    let calm = windages(&true_bullet_shot(0.0), &BULLET_RANGES);
    for (uncertainty, seed) in [
        (ObservationUncertainty::Known, 1),
        (ObservationUncertainty::RelativeOnly, 2),
    ] {
        let mut rng = ChaCha20Rng::seed_from_u64(seed);
        let mut deviate = || normal_deviate(&mut || rng.next_u64());
        let truing = match uncertainty {
            ObservationUncertainty::RelativeOnly => base
                .clone()
                .with_observation_uncertainty(ObservationUncertainty::RelativeOnly),
            _ => known.clone(),
        };
        let (mut factor, mut offset) = (0, 0);
        for _ in 0..DATA_SETS {
            let exact = match uncertainty {
                ObservationUncertainty::RelativeOnly => calm.clone(),
                _ => windages(
                    &true_bullet_shot(COVERAGE_WIND_SIGMA * deviate()),
                    &BULLET_RANGES,
                ),
            };
            let noisy: Vec<f64> = exact
                .iter()
                .map(|z| z + COVERAGE_SIGMA * deviate())
                .collect();
            let observations = observe(&BULLET_RANGES, &noisy, COVERAGE_SIGMA);
            let fit = truing
                .fit(&[Configuration::new(&shot, &observations)])
                .unwrap();
            let k = fit.lift_force_scale().unwrap();
            let o = fit.windage_offset().unwrap();
            if k.lower <= TRUE_FACTOR && TRUE_FACTOR <= k.upper {
                factor += 1;
            }
            if o.lower.radians() <= TRUE_OFFSET && TRUE_OFFSET <= o.upper.radians() {
                offset += 1;
            }
        }
        eprintln!(
            "{uncertainty:?}: coverage {factor}/{DATA_SETS} (factor), {offset}/{DATA_SETS} (zero \
             offset), band [{lo}, {hi}]"
        );
        for (name, covered) in [("factor", factor), ("zero offset", offset)] {
            assert!(
                (lo..=hi).contains(&(covered as u64)),
                "{uncertainty:?}: {name} covered {covered} of {DATA_SETS}, band [{lo}, {hi}]"
            );
        }
    }
}

/// A joint fit of the muzzle velocity, the ballistic-coefficient scale and
/// the factor, from heights and windages, returns the truth of all three;
/// and the factor is as well determined as when the other two are known:
/// the heights determine the velocity and the drag, the windages the
/// factor, and the two hardly couple. The standard error of the factor in
/// the joint fit is within 1 % of that of the fit of the factor alone.
#[test]
fn a_joint_fit_with_velocity_and_drag_leaves_the_factor_as_well_determined() {
    let (true_velocity, true_scale) = (786.0, 1.03);
    // A ballistic-coefficient scale k_C is a form factor 1/k_C.
    let truth = bullet_shot(bullet_spin(TRUE_FACTOR), true_velocity, 1.0 / true_scale)
        .with_integrator(tight());
    let rows = truth.trajectory(&meters(&BULLET_RANGES)).unwrap();
    let sigma = 0.02;
    let mut observations = Vec::new();
    for row in &rows {
        observations.push(Observation::windage(
            row.range,
            row.windage,
            Length::from_meters(sigma),
        ));
        observations.push(Observation::height(
            row.range,
            row.height_above_line_of_sight,
            Length::from_meters(sigma),
        ));
    }
    let nominal = bullet_shot(bullet_spin(1.0), BULLET_VELOCITY, 1.0);
    let joint = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .fit(&[Configuration::new(&nominal, &observations)])
        .unwrap();
    assert_eq!(
        joint.parameters,
        [
            Parameter::MuzzleVelocity,
            Parameter::BallisticCoefficientScale,
            Parameter::LiftForceScale
        ]
    );
    let v = joint.muzzle_velocity().unwrap().value.meters_per_second();
    let c = joint.ballistic_coefficient_scale().unwrap().value;
    let k = joint.lift_force_scale().unwrap();
    assert!((v / true_velocity - 1.0).abs() <= 1e-8, "V₀ = {v}");
    assert!((c / true_scale - 1.0).abs() <= 1e-8, "k_C = {c}");
    assert!(
        (k.value / TRUE_FACTOR - 1.0).abs() <= 1e-8,
        "k = {}",
        k.value
    );
    // The factor alone, with the velocity and the drag at their truth.
    let known = bullet_shot(bullet_spin(1.0), true_velocity, 1.0 / true_scale);
    let alone = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .fit(&[Configuration::new(&known, &observations)])
        .unwrap()
        .lift_force_scale()
        .unwrap();
    assert!((alone.value / TRUE_FACTOR - 1.0).abs() <= 1e-8);
    let ratio = k.standard_error / alone.standard_error;
    eprintln!(
        "standard error of the factor: joint {}, alone {}",
        k.standard_error, alone.standard_error
    );
    assert!(ratio >= 1.0 - 1e-9, "ratio {ratio}");
    assert!(ratio <= 1.01, "ratio {ratio}");
    // From windages alone the velocity and the drag are not determined:
    // the fit refuses or reports errors far above those with heights.
    let windages_only: Vec<Observation> = observations.iter().step_by(2).copied().collect();
    match Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .expected_precision(&[Configuration::new(&known, &windages_only)])
    {
        Ok(precision) => {
            let error = precision.lift_moment_correction().unwrap();
            assert!(error > 10.0 * alone.standard_error, "{error}");
        }
        Err(Error::ParametersNotIdentifiable { .. }) => {}
        Err(other) => panic!("unexpected error {other:?}"),
    }
}

/// A weak check against published values. McCoy, *Modern Exterior
/// Ballistics*, Example 9.1 (p. 198) prints the drift at 1000 yd of this
/// bullet for twists of 10, 12 and 14 in as 11.1, 9.3 and 8.0 in. Given as
/// three observations (one configuration per twist, the book's inputs,
/// ±0.1 in), with the book's own coefficient tables, the fit must return
/// "no correction": a factor within 2 % of 1.
///
/// The check is weak, and is meant as no more than this: the printed
/// values resolve 0.1 in in 8 to 11 in (about 1 %); they are results of
/// the book's six-degrees-of-freedom runs with a launch disturbance, while
/// the model here is the modified point mass, and the two differ by up to
/// about 0.1 in (see `modified_point_mass.rs`); and three twists rescale
/// the spin but do not probe the growth of the drift with range. It says
/// nothing about the intervals, and χ² is not asserted.
#[test]
fn the_drift_of_example_9_1_asks_for_no_correction() {
    let shots: Vec<BulletShot> = [10.0, 12.0, 14.0]
        .iter()
        .map(|&inches| {
            let twist = Twist::right_hand(Length::from_inches(inches)).unwrap();
            Shot::new(
                Projectile::from_mass_and_diameter(
                    support::drag_table(),
                    bullet_mass(),
                    support::diameter(),
                    1.0,
                )
                .unwrap()
                .with_spin(support::modified_point_mass_properties(
                    bullet_mass(),
                    twist,
                )),
                StandardAtmosphere::new(),
                Velocity::from_feet_per_second(2600.0),
            )
            .with_elevation(Angle::from_nato_mils(14.95))
            .with_model(LIESKE_REITER)
        })
        .collect();
    let observations: Vec<[Observation; 1]> = [11.1, 9.3, 8.0]
        .iter()
        .map(|&inches| {
            [Observation::windage(
                Length::from_yards(1000.0),
                Length::from_inches(inches),
                Length::from_inches(0.1),
            )]
        })
        .collect();
    let configurations: Vec<Configuration<'_, _, _, _>> = shots
        .iter()
        .zip(&observations)
        .map(|(shot, observations)| Configuration::new(shot, observations))
        .collect();
    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .fit(&configurations)
        .unwrap();
    let k = fit.lift_force_scale().unwrap();
    eprintln!("Example 9.1: factor {} ± {}", k.value, k.standard_error);
    assert!((0.98..=1.02).contains(&k.value), "k = {}", k.value);
}

/// The same weak check with the six-degrees-of-freedom model, launched
/// without a disturbance: the fit accepts any model of a shot, and the
/// quasi-steady part of the rigid-body motion gives the same drift. The
/// pitch damping force, which the book does not tabulate for this bullet,
/// is zero.
#[cfg(feature = "six-dof")]
#[test]
fn the_drift_of_example_9_1_asks_for_no_correction_in_six_degrees_of_freedom() {
    use openballistics::trajectory::SixDofLaunch;
    let zero =
        CoefficientTable::with_interpolation(&[(0.0, 0.0), (2.5, 0.0)], Interpolation::Linear)
            .unwrap();
    let shots: Vec<BulletShot> = [10.0, 12.0, 14.0]
        .iter()
        .map(|&inches| {
            let twist = Twist::right_hand(Length::from_inches(inches)).unwrap();
            Shot::new(
                Projectile::from_mass_and_diameter(
                    support::drag_table(),
                    bullet_mass(),
                    support::diameter(),
                    1.0,
                )
                .unwrap()
                .with_spin(
                    support::modified_point_mass_properties(bullet_mass(), twist)
                        .with_pitch_damping_force(zero.clone()),
                ),
                StandardAtmosphere::new(),
                Velocity::from_feet_per_second(2600.0),
            )
            .with_elevation(Angle::from_nato_mils(14.95))
            .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()))
        })
        .collect();
    let observations: Vec<[Observation; 1]> = [11.1, 9.3, 8.0]
        .iter()
        .map(|&inches| {
            [Observation::windage(
                Length::from_yards(1000.0),
                Length::from_inches(inches),
                Length::from_inches(0.1),
            )]
        })
        .collect();
    let configurations: Vec<Configuration<'_, _, _, _>> = shots
        .iter()
        .zip(&observations)
        .map(|(shot, observations)| Configuration::new(shot, observations))
        .collect();
    let fit = truing(LiftMomentCorrection::LiftForceScale)
        .fit(&configurations)
        .unwrap();
    let k = fit.lift_force_scale().unwrap();
    eprintln!(
        "Example 9.1, six degrees of freedom: factor {} ± {}",
        k.value, k.standard_error
    );
    assert!((0.98..=1.02).contains(&k.value), "k = {}", k.value);
}

#[cfg(feature = "serde")]
mod serialization {
    use super::*;
    use openballistics::truing::TruingResult;

    /// A result with a correction is the same after serialization, and
    /// still gives the corrected table. A result serialized before the
    /// correction existed has neither of the two new keys: it reads as a
    /// result without a correction and without crosswinds.
    #[test]
    fn a_result_keeps_its_correction_through_serialization() {
        let spin = test_spin();
        let shot = test_shot(spin.clone(), CLASSICAL);
        let truth = test_shot(spin_with(constant(1.2 * LIFT), constant(MOMENT)), CLASSICAL);
        let ranges = [200.0, 400.0, 600.0];
        let observations = observe(&ranges, &windages(&truth, &ranges), 1e-3);
        let configurations = [Configuration::new(&shot, &observations)];
        for correction in [LiftMomentCorrection::LiftForceScale, shift_carrier()] {
            let fit = truing(correction)
                .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(0.01))
                .fit(&configurations)
                .unwrap();
            let json = serde_json::to_string(&fit).unwrap();
            let back: TruingResult = serde_json::from_str(&json).unwrap();
            // (The numbers are compared to the last places: the JSON
            // reader used here does not round every number exactly.)
            assert_eq!(back.parameters, fit.parameters);
            assert_eq!(back.lift_moment_correction(), fit.lift_moment_correction());
            assert_eq!(back.prior_residuals.len(), 1);
            let (a, b) = (back.estimates(), fit.estimates());
            let value = |e: &ParameterEstimate| match *e {
                ParameterEstimate::LiftForceScale(k)
                | ParameterEstimate::CenterOfGravityShift(k) => k.value,
                ParameterEstimate::Crosswind { estimate, .. } => estimate.value.meters_per_second(),
                _ => f64::NAN,
            };
            for (x, y) in a.iter().zip(&b) {
                assert!((value(x) - value(y)).abs() <= 1e-15 * value(y).abs().max(1.0));
            }
            let corrected = back.corrected_spin_properties(&spin).unwrap();
            let carrier = match back.lift_moment_correction().unwrap() {
                LiftMomentCorrection::LiftForceScale => corrected.lift_force(),
                _ => corrected.overturning_moment(),
            };
            assert!(carrier.unwrap().is_fitted());

            let mut value = serde_json::to_value(&fit).unwrap();
            let object = value.as_object_mut().unwrap();
            assert!(object.remove("correction").is_some());
            assert!(object.remove("prior_residuals").is_some());
            let old: TruingResult = serde_json::from_value(value).unwrap();
            assert!(old.lift_moment_correction().is_none());
            assert!(old.prior_residuals.is_empty());
            assert!(matches!(
                old.corrected_spin_properties(&spin),
                Err(Error::InvalidParameter { .. })
            ));
        }
    }
}
