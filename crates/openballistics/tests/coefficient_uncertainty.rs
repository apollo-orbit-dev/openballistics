// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the uncertainty analysis with uncertain aerodynamic
//! coefficient tables.
//!
//! # The closed-form case
//!
//! Most expected values come from one case of the modified point-mass
//! model of R. L. McCoy, *Modern Exterior Ballistics*, §9.7, that has a
//! closed-form path: a projectile without drag, fired horizontally, with
//! constant coefficients. The numbers of the projectile are illustrative;
//! only the algebra is under test.
//!
//! Notation of McCoy §9.7: v⃗ the velocity relative to the air (here the
//! velocity, there being no wind), i = v⃗/v, p the spin rate, S = π d²/4,
//! α⃗_R the yaw of repose. The acceleration is (9.59),
//!
//! dV⃗/dt = −(ρSC_D/2m) v v⃗ + (ρSC_Lα/2m) v² α⃗_R + (ρSdC_Npα/2m) p (v⃗ × α⃗_R) + g⃗ + Λ⃗,
//!
//! here with C_D = 0, C_Npα = 0 and Λ⃗ = 0. The classical yaw of repose is
//! (9.57), α⃗_R = −2 I_x p (v⃗ × dV⃗/dt)/(ρ S d v⁴ C_Mα), in which dV⃗/dt
//! contains α⃗_R through the lift. Insert (9.59): with L = ρSC_Lα v²/(2m)
//! and v⃗ × α⃗_R = v (i × α⃗_R),
//!
//! α⃗_R = −B [L v (i × α⃗_R) + v⃗ × g⃗],  B = 2 I_x p/(ρ S d v⁴ C_Mα).
//!
//! B L v = (I_x/m d²)(C_Lα/C_Mα)(p d/v) = h_L, the h_L of Bradley's form
//! (9.61). So α⃗_R + h_L (i × α⃗_R) = −B (v⃗ × g⃗). Since α⃗_R ⊥ i,
//! i × (i × α⃗_R) = −α⃗_R; crossing the equation with i and eliminating
//! i × α⃗_R gives
//!
//! α⃗_R = −B [(v⃗ × g⃗) − h_L i × (v⃗ × g⃗)]/(1 + h_L²).
//!
//! For horizontal flight along x with g⃗ = −g ŷ (y up, z to the right):
//! v⃗ × g⃗ = −v g ẑ and i × (v⃗ × g⃗) = v g ŷ, so the lift acceleration is
//!
//! L α⃗_R = [h_L g/(1 + h_L²)] ẑ + [h_L² g/(1 + h_L²)] ŷ,
//!
//! using L B v = h_L: a constant acceleration to the right (for a
//! right-hand spin) and a small one upward. The air density has cancelled,
//! and the coefficients enter only through C_Lα/C_Mα. Without drag and
//! without spin damping (C_lp = 0 in (9.60)) v and p stay at their muzzle
//! values V and 2πV/ℓ (ℓ the twist length), so p d/v = 2π d/ℓ and
//!
//! h₀ = (I_x/m d²)(C_Lα/C_Mα)(2π d/ℓ).
//!
//! With the lift scaled by s and the overturning moment by q, h_L = x =
//! (s/q) h₀, and at range R, after the time R/V, with D = g R²/(2V²) the
//! drop in a vacuum:
//!
//! windage z = [x/(1 + x²)] D,  height y = −D [1 − x²/(1 + x²)].
//!
//! Neglected: the speed gained in falling and the tilt of the path, both
//! of relative order (g R/V²)² at the end of the flight (2.3 × 10⁻⁶ at
//! 100 m, 2.1 × 10⁻⁵ at 300 m). That is the stated accuracy of every
//! closed form here, and the tolerances below are set from it.
//!
//! # Statistical tolerances
//!
//! Every seed is fixed, so each test is deterministic, and no seed was
//! tried and replaced. Tolerances are chosen so that the probability of a
//! correct implementation failing a test, over the choice of seed, is
//! below 10⁻⁶; each test states its own. A bound of 5.5 standard errors
//! of an estimator that is normal has a two-sided tail of 3.8 × 10⁻⁸.

mod support;

use std::f64::consts::PI;

use openballistics::Error;
use openballistics::atmosphere::{Atmosphere, StandardAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable, Interpolation};
use openballistics::stability::{CoefficientKind, CoefficientTable, SpinProperties, Twist};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, Wind,
    YawOfRepose,
};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, Deviate, Distribution, FailedSamples, Input,
    InputValue, MachCorrelation, MachProfile, MonteCarloResult, SampleFailureKind, Target,
    TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Length, Mass, MomentOfInertia, Time, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// Standard gravity, the default of a shot (m/s²).
const G: f64 = 9.806_65;
/// Muzzle velocity (m/s).
const V: f64 = 800.0;
/// Mass: 168 grains of exactly 64.798 91 mg (kg).
const MASS: f64 = 168.0 * 64.798_91e-6;
/// Diameter: 0.308 in (m).
const DIAMETER: f64 = 0.308 * 0.0254;
/// Axial moment of inertia: 0.000247 lb·in², 1 lb = 0.453 592 37 kg (kg·m²).
const AXIAL: f64 = 0.000_247 * 0.453_592_37 * 0.0254 * 0.0254;
/// Transverse moment of inertia: 0.001838 lb·in² (kg·m²).
const TRANSVERSE: f64 = 0.001_838 * 0.453_592_37 * 0.0254 * 0.0254;
/// Twist length: 12 in (m).
const TWIST: f64 = 12.0 * 0.0254;
/// The constant lift force and overturning moment coefficients.
const LIFT: f64 = 2.0;
const OVERTURNING: f64 = 3.0;

/// p d/v at the muzzle: 2π d/ℓ.
fn spin_ratio() -> f64 {
    2.0 * PI * DIAMETER / TWIST
}

/// h₀ = (I_x/m d²)(C_Lα/C_Mα)(2π d/ℓ) for given coefficients.
fn h0(lift: f64, overturning: f64) -> f64 {
    AXIAL / (MASS * DIAMETER * DIAMETER) * (lift / overturning) * spin_ratio()
}

/// The drop in a vacuum at range `r`: D = g R²/(2V²).
fn drop_at(r: f64) -> f64 {
    G * r * r / (2.0 * V * V)
}

/// The closed-form windage [x/(1 + x²)] D.
fn windage(x: f64, r: f64) -> f64 {
    x / (1.0 + x * x) * drop_at(r)
}

/// The closed-form height −D [1 − x²/(1 + x²)].
fn height(x: f64, r: f64) -> f64 {
    -drop_at(r) * (1.0 - x * x / (1.0 + x * x))
}

fn constant_table(value: f64) -> CoefficientTable {
    CoefficientTable::with_interpolation(&[(0.0, value), (5.0, value)], Interpolation::Linear)
        .unwrap()
}

/// The spin properties of the closed-form case: constant C_Lα = 2 and
/// C_Mα = 3, no spin damping (a table of zeros).
fn test_spin() -> SpinProperties {
    SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(constant_table(0.0))
    .with_lift_force(constant_table(LIFT))
    .with_overturning_moment(constant_table(OVERTURNING))
}

/// Tolerances far below every closed-form error here.
fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

/// The closed-form case: no drag, horizontal fire, standard atmosphere
/// (the density does not enter), the given spin properties and yaw of
/// repose.
fn test_shot(
    spin: SpinProperties,
    yaw_of_repose: YawOfRepose,
) -> Shot<ConstantDrag, StandardAtmosphere> {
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
    .with_model(Model::ModifiedPointMass { yaw_of_repose })
    .with_integrator(tight())
}

fn classical() -> Shot<ConstantDrag, StandardAtmosphere> {
    test_shot(test_spin(), YawOfRepose::Classical)
}

fn target(distance: f64) -> Target {
    Target::new(
        Length::from_meters(distance),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    )
}

fn source(seed: u64) -> ChaCha20Rng {
    ChaCha20Rng::seed_from_u64(seed)
}

/// The deviates of the library's documented sampling, recomputed here from
/// the same generator: a uniform deviate is the top 53 bits of one integer
/// times 2⁻⁵³; a normal deviate is √(−2 ln(1 − u₁)) cos(2π u₂) from two
/// uniform deviates (Box–Muller, cosine branch).
struct Stream(ChaCha20Rng);

impl Stream {
    fn uniform(&mut self) -> f64 {
        (self.0.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0
    }

    fn normal(&mut self) -> f64 {
        let u1 = 1.0 - self.uniform();
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

/// Adaptive Simpson quadrature (Richardson-corrected).
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tolerance: f64) -> f64 {
    #[allow(clippy::too_many_arguments)]
    fn step(
        f: &dyn Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        tolerance: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
        let delta = left + right - whole;
        if depth >= 40 || delta.abs() <= 15.0 * tolerance {
            return left + right + delta / 15.0;
        }
        step(f, a, m, fa, flm, fm, left, 0.5 * tolerance, depth + 1)
            + step(f, m, b, fm, frm, fb, right, 0.5 * tolerance, depth + 1)
    }
    let (fa, fb, fm) = (f(a), f(b), f(0.5 * (a + b)));
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    step(f, a, b, fa, fm, fb, whole, tolerance, 0)
}

/// Composite Simpson's rule with `n` (even) panels, for a first estimate.
fn simpson_fixed(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Mean, variance and fourth central moment of y(U) for a standard normal
/// U, by adaptive quadrature over [−8.5, 8.5] (the library's deviates do
/// not exceed 8.57 in magnitude; the density beyond 8.5 is below 10⁻¹⁶),
/// each to 10⁻¹² relative to a first estimate of its size.
fn normal_moments(y: &dyn Fn(f64) -> f64) -> (f64, f64, f64) {
    let phi = |z: f64| (-0.5 * z * z).exp() / (2.0 * PI).sqrt();
    let integrate = |g: &dyn Fn(f64) -> f64| {
        let rough = simpson_fixed(g, -8.5, 8.5, 2000).abs();
        simpson(g, -8.5, 8.5, 1e-12 * rough)
    };
    let mean = integrate(&|z| y(z) * phi(z));
    let var = integrate(&|z| (y(z) - mean).powi(2) * phi(z));
    let m4 = integrate(&|z| (y(z) - mean).powi(4) * phi(z));
    (mean, var, m4)
}

/// Checks a Monte Carlo mean and sample variance of `n` values against
/// exact moments within 5.5 standard errors: √(Var/n) for the mean and
/// √((μ₄ − Var²)/n) for the sample variance.
///
/// False-failure probability: the outputs checked here are smooth, nearly
/// linear functions of one normal deviate, so the mean is normal to a very
/// good approximation (two-sided tail at 5.5 standard errors:
/// 3.8 × 10⁻⁸). The sample variance of n near-normal values is close to a
/// scaled χ² with n − 1 degrees of freedom, whose skewness makes the upper
/// tail heavier than the normal one: by the Wilson–Hilferty cube-root
/// approximation, for n = 2000 the upper bound 1 + 5.5 √(2/1999) = 1.174
/// lies 5.22 standard deviations out (tail 9 × 10⁻⁸) and the lower bound
/// 5.84 (3 × 10⁻⁹). Each call therefore fails a correct implementation
/// with probability below 2 × 10⁻⁷. A caller whose values are not of that
/// kind states its own figure.
fn check_moments(name: &str, mean: f64, var: f64, exact: (f64, f64, f64), n: usize) {
    let (mu, v, m4) = exact;
    let se_mean = (v / n as f64).sqrt();
    let se_var = ((m4 - v * v) / n as f64).sqrt();
    eprintln!(
        "{name}: mean {mean:e} vs {mu:e} ({:.2} SE), variance {var:e} vs {v:e} ({:.2} SE)",
        (mean - mu) / se_mean,
        (var - v) / se_var
    );
    assert!((mean - mu).abs() <= 5.5 * se_mean, "{name}: mean");
    assert!((var - v).abs() <= 5.5 * se_var, "{name}: variance");
}

fn windage_statistics(result: &MonteCarloResult) -> (f64, f64) {
    (
        result.mean.windage.meters(),
        result.covariance[1][1].square_meters(),
    )
}

fn monte_carlo<D, A, W>(
    analysis: &UncertaintyAnalysis<'_, D, A, W>,
    samples: usize,
    seed: u64,
) -> Result<MonteCarloResult, Error>
where
    D: openballistics::drag::DragModel,
    A: Atmosphere,
    W: openballistics::trajectory::WindModel,
{
    let mut rng = source(seed);
    analysis.monte_carlo(samples, &mut || rng.next_u64())
}

#[test]
fn the_closed_form_case_matches_the_model() {
    // The premise of this file: the model's path equals the closed form to
    // the stated order (g R/V²)², at both ranges used below.
    for r in [100.0, 300.0] {
        let p = classical().trajectory(&[Length::from_meters(r)]).unwrap()[0];
        let x = h0(LIFT, OVERTURNING);
        let bound = (G * r / (V * V)).powi(2);
        let z = p.windage.meters();
        let y = p.height_above_line_of_sight.meters();
        eprintln!(
            "R {r}: windage {z:e} vs {:e} (rel {:.2e}), height rel {:.2e}, bound {bound:.2e}",
            windage(x, r),
            z / windage(x, r) - 1.0,
            y / height(x, r) - 1.0
        );
        assert!((z / windage(x, r) - 1.0).abs() <= bound);
        assert!((y / height(x, r) - 1.0).abs() <= bound);
    }
}

fn lift_term(uncertainty: CoefficientUncertainty) -> CoefficientUncertainties {
    CoefficientUncertainties::new().with(CoefficientKind::LiftForce, uncertainty)
}

/// d/dx of x/(1 + x²).
fn windage_slope(x: f64) -> f64 {
    (1.0 - x * x) / (1.0 + x * x).powi(2)
}

#[test]
fn a_lift_scale_gives_the_closed_form_sensitivity_and_moments() {
    // Lift scaled by s = 1 + 0.05 u: x = s h₀, so
    // ∂z/∂u = 0.05 h₀ (1 − h₀²)/(1 + h₀²)² D and, from
    // y = −D + D x²/(1 + x²), ∂y/∂u = 0.05 · 2h₀²/(1 + h₀²)² D.
    let r = 300.0;
    let shot = classical();
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative(0.05)));
    let h = h0(LIFT, OVERTURNING);
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 1);
    assert_eq!(
        s[0].input,
        Input::CoefficientTerm {
            term: 0,
            knot: None
        }
    );
    assert_eq!(s[0].mean, InputValue::Dimensionless(0.0));
    assert_eq!(s[0].standard_deviation, InputValue::Dimensionless(1.0));
    assert_eq!(s[0].height_elasticity, None);
    assert_eq!(s[0].windage_elasticity, None);
    let expected_w = 0.05 * h * windage_slope(h) * drop_at(r);
    let expected_h = 0.05 * 2.0 * h * h / (1.0 + h * h).powi(2) * drop_at(r);
    let got_w = s[0].windage_per_standard_deviation.meters();
    let got_h = s[0].height_per_standard_deviation.meters();
    eprintln!(
        "lift scale: windage per σ {got_w:e} vs {expected_w:e} (rel {:.2e}); height per σ \
         {got_h:e} vs {expected_h:e} (diff {:.2e} m); checks {:e}, {:e}",
        got_w / expected_w - 1.0,
        got_h - expected_h,
        s[0].windage_difference_check.meters(),
        s[0].height_difference_check.meters()
    );
    // Closed-form error (g R/V²)² = 2.1e-5 at most, plus the truncation
    // of the difference (10⁻⁶ of the second-order variation).
    assert!((got_w / expected_w - 1.0).abs() <= 3e-5);
    // 9.4e-6 m; the difference of two impacts 1.9e-8 m apart, each good
    // to the position tolerance of 1e-12 m, is good to about 1e-9 m.
    assert!((got_h - expected_h).abs() <= 1e-8);
    // The difference check: far below the value for this smooth,
    // well-resolved dependence.
    assert!(s[0].windage_difference_check.meters() <= 1e-4 * got_w);
    assert!(s[0].windage_difference_check.meters() >= 0.0);

    // Monte Carlo against the exact moments of z(u) = windage((1 + 0.05u) h₀).
    let n = 2000;
    let mc = monte_carlo(&analysis, n, 101).unwrap();
    let exact = normal_moments(&|u| windage((1.0 + 0.05 * u) * h, r));
    let (mean, var) = windage_statistics(&mc);
    check_moments("lift scale", mean, var, exact, n);
    assert_eq!(mc.samples, n as u64);
    assert!(mc.failures.is_empty() && mc.sample_indices.is_empty());
    // The budget's one row is the squared sensitivity.
    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.contributions.len(), 1);
    assert_eq!(budget.contributions[0].input, s[0].input);
    assert_eq!(
        budget.contributions[0].windage_variance.square_meters(),
        got_w * got_w
    );
}

#[test]
fn an_overturning_moment_scale_enters_as_an_inverse() {
    // C_Mα scaled by q = 1 + 0.05 u: x = h₀/q, an inverse, so z(u) is not
    // linear in u. ∂z/∂u at u = 0 is −0.05 h₀ (1 − h₀²)/(1 + h₀²)² D.
    // The gyroscopic stability factor 1.49/q stays above 1 for every
    // deviate the generator can produce (q ≤ 1 + 0.05 · 8.57 = 1.43).
    let r = 300.0;
    let shot = classical();
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::relative(0.05),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let h = h0(LIFT, OVERTURNING);
    let s = analysis.sensitivities().unwrap();
    let expected = -0.05 * h * windage_slope(h) * drop_at(r);
    let got = s[0].windage_per_standard_deviation.meters();
    eprintln!(
        "overturning scale: windage per σ {got:e} vs {expected:e} (rel {:.2e})",
        got / expected - 1.0
    );
    assert!((got / expected - 1.0).abs() <= 3e-5);
    let n = 2000;
    let mc = monte_carlo(&analysis, n, 102).unwrap();
    let exact = normal_moments(&|u| windage(h / (1.0 + 0.05 * u), r));
    // The inverse shows in the exact mean: above the nominal windage by
    // about 0.05² of it (E[1/q] ≈ 1 + σ²).
    assert!(exact.0 > windage(h, r) * (1.0 + 0.002));
    let (mean, var) = windage_statistics(&mc);
    check_moments("overturning scale", mean, var, exact, n);
}

#[test]
fn a_common_factor_on_lift_and_overturning_moment_changes_nothing() {
    // The path depends on C_Lα/C_Mα only (module documentation of this
    // file): one deviate scaling both leaves it unchanged, exactly in real
    // arithmetic, while the yaw of repose itself scales by 1/(1 + 0.08u).
    // With a fixed step the two computations take the same steps, so they
    // differ by rounding only. S_g = 1.49/(1 + 0.08u) stays above 1 unless
    // u > 6.1, which has probability 5 × 10⁻¹⁰ per sample.
    let r = 300.0;
    let shot = classical().with_integrator(Integrator::FixedRungeKutta4 {
        step: Time::from_seconds(1e-3),
    });
    let shared = CoefficientUncertainties::new().with_shared(&[
        (
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.08),
        ),
        (
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(0.08),
        ),
    ]);
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(shared);
    let nominal = analysis.nominal_impact().unwrap();
    let mc = monte_carlo(&analysis, 200, 103).unwrap();
    let mut worst: f64 = 0.0;
    for impact in &mc.impacts {
        worst = worst
            .max((impact.windage.meters() / nominal.windage.meters() - 1.0).abs())
            .max((impact.height.meters() / nominal.height.meters() - 1.0).abs());
    }
    eprintln!("common factor: largest relative change {worst:e}");
    assert!(worst <= 1e-11);
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 1);
    assert!(s[0].windage_per_standard_deviation.meters().abs() <= 1e-11);
    assert!(s[0].height_per_standard_deviation.meters().abs() <= 1e-11);
    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.contributions.len(), 1);
    assert!(budget.contributions[0].total.square_meters() <= 1e-22);

    // The same two uncertainties as separate, independent terms: two rows,
    // each (0.08 h₀ (1 − h₀²)/(1 + h₀²)² D)², the lift and the overturning
    // moment having derivatives of equal size and opposite sign.
    let separate = CoefficientUncertainties::new()
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.08),
        )
        .with(
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(0.08),
        );
    let shot = classical();
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(separate);
    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.contributions.len(), 2);
    let h = h0(LIFT, OVERTURNING);
    let expected = (0.08 * h * windage_slope(h) * drop_at(r)).powi(2);
    for row in &budget.contributions {
        let got = row.windage_variance.square_meters();
        assert!(
            (got / expected - 1.0).abs() <= 1e-4,
            "{:?}: {got:e} vs {expected:e}",
            row.input
        );
    }
    let total = budget.windage_variance.square_meters();
    assert!((total / (2.0 * expected) - 1.0).abs() <= 1e-4);
}

/// The .308 bullet of the support data in a real case: its own drag
/// curve, a wind and an elevated bore, classical yaw of repose.
fn real_shot(spin: SpinProperties) -> Shot<DragTable, StandardAtmosphere> {
    let projectile = Projectile::from_mass_and_diameter(
        support::drag_table(),
        Mass::from_grains(168.0),
        support::diameter(),
        1.0,
    )
    .unwrap()
    .with_spin(spin);
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(790.0),
    )
    .with_elevation(Angle::from_milliradians(3.0))
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(2.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(3.0),
    ))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::Classical,
    })
    .with_integrator(tight())
}

#[test]
fn the_common_factor_invariance_holds_with_drag_and_wind_and_ends_with_yaw_drag() {
    // The invariance does not need the closed-form case: in (9.59) with
    // (9.57) the coefficients C_Lα and C_Mα enter only as their ratio
    // whatever the drag, the atmosphere and the wind. It ends where a term
    // depends on the size of the yaw of repose itself, which scales by the
    // inverse of the common factor: the yaw drag C_Dδ² sin²α_t.
    let twist = support::twist();
    let mass = Mass::from_grains(168.0);
    let shared = CoefficientUncertainties::new().with_shared(&[
        (
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.08),
        ),
        (
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(0.08),
        ),
    ]);
    let largest_change = |spin: SpinProperties| {
        let shot = real_shot(spin);
        let analysis = UncertaintyAnalysis::new(&shot, target(500.0), UncertainInputs::new())
            .with_coefficient_uncertainties(shared.clone());
        let nominal = analysis.nominal_impact().unwrap();
        let mc = monte_carlo(&analysis, 40, 104).unwrap();
        mc.impacts.iter().fold(0.0_f64, |worst, impact| {
            worst
                .max((impact.windage.meters() - nominal.windage.meters()).abs())
                .max((impact.height.meters() - nominal.height.meters()).abs())
        })
    };
    let without = largest_change(support::spin_properties(mass, twist));
    let with_yaw_drag = largest_change(
        support::spin_properties(mass, twist)
            .with_yaw_drag(CoefficientTable::new(&support::YAW_DRAG).unwrap()),
    );
    eprintln!(
        "common factor with drag and wind: largest change {without:e} m; with yaw drag \
         {with_yaw_drag:e} m"
    );
    // Without yaw drag the two runs differ by rounding in the right-hand
    // side, which the adaptive step control (position tolerance 1e-12 m per
    // step, a few hundred steps) cannot amplify beyond about 1e-10 m.
    assert!(without <= 1e-10);
    // With yaw drag the drag coefficient changes by C_Dδ² α_R² (1/a² − 1),
    // of the order of 7 × (2 × 10⁻⁴)² × 0.2 ≈ 6 × 10⁻⁸ against C_D ≈ 0.4
    // for the factors a sampled here: a relative change of the drag of
    // about 10⁻⁷, which moves the impact at 500 m by more than 10⁻⁹ m.
    assert!(with_yaw_drag >= 1e-9);
    assert!(with_yaw_drag >= 100.0 * without.max(1e-13));
}

/// The closed-form case with the Lieske–Reiter yaw of repose: a Magnus
/// force table of zeros and a constant Magnus moment coefficient.
fn magnus_spin(magnus_moment: f64) -> SpinProperties {
    test_spin()
        .with_magnus_force(constant_table(0.0))
        .with_magnus_moment(constant_table(magnus_moment))
}

#[test]
fn a_magnus_moment_offset_gives_the_closed_form() {
    // McCoy (9.56) is the moment balance with the Magnus moment kept:
    // ρ v² S d C_Mα α⃗_R + ρ S d² C_Mpα p v (i × α⃗_R) = −2 I_x p (v⃗ × dV⃗/dt)/v²
    // (the balance (9.57) solves without its second term). Dividing by
    // ρ v² S d C_Mα and inserting (9.59) as in the module documentation of
    // this file gives α⃗_R + (h_L + h_P)(i × α⃗_R) = −B (v⃗ × g⃗) with
    // h_P = (C_Mpα/C_Mα)(p d/v): the classical result with h_L replaced by
    // w = h_L + h_P in the solution, while the lift factor stays h_L:
    //
    // z = h₀ D/(1 + w²),  y = −D [1 − h₀ w/(1 + w²)],  w = h₀ + h_P.
    //
    // An absolute error e of C_Mpα shifts h_P by e k, k = (2π d/ℓ)/C_Mα:
    // ∂z/∂e = −2 h₀ w k D/(1 + w²)²,  ∂y/∂e = h₀ k D (1 − w²)/(1 + w²)².
    let r = 100.0;
    let shot = test_shot(magnus_spin(6.0), YawOfRepose::LieskeReiter);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::MagnusMoment,
        CoefficientUncertainty::absolute(0.6),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let h = h0(LIFT, OVERTURNING);
    let k = spin_ratio() / OVERTURNING;
    let d = drop_at(r);
    let z = |e: f64| {
        let w = h + (6.0 + e) * k;
        h * d / (1.0 + w * w)
    };
    let y = |e: f64| {
        let w = h + (6.0 + e) * k;
        -d * (1.0 - h * w / (1.0 + w * w))
    };
    let nominal = analysis.nominal_impact().unwrap();
    let bound = (G * r / (V * V)).powi(2);
    assert!((nominal.windage.meters() / z(0.0) - 1.0).abs() <= bound);
    assert!((nominal.height.meters() / y(0.0) - 1.0).abs() <= bound);
    let w = h + 6.0 * k;
    let expected_w = 0.6 * (-2.0 * h * w * k * d / (1.0 + w * w).powi(2));
    let expected_h = 0.6 * (h * k * d * (1.0 - w * w) / (1.0 + w * w).powi(2));
    let s = analysis.sensitivities().unwrap();
    let got_w = s[0].windage_per_standard_deviation.meters();
    let got_h = s[0].height_per_standard_deviation.meters();
    eprintln!(
        "Magnus offset: windage per σ {got_w:e} vs {expected_w:e} (rel {:.2e}); height per σ \
         {got_h:e} vs {expected_h:e} (rel {:.2e})",
        got_w / expected_w - 1.0,
        got_h / expected_h - 1.0
    );
    // Closed-form error (g R/V²)² = 2.3e-6; the differences are of two
    // impacts 3e-8 m apart, each good to 1e-12 m: about 5e-5 relative.
    assert!((got_w / expected_w - 1.0).abs() <= 2e-4);
    assert!((got_h / expected_h - 1.0).abs() <= 2e-4);
    let n = 2000;
    let mc = monte_carlo(&analysis, n, 105).unwrap();
    let exact = normal_moments(&|u| z(0.6 * u));
    let (mean, var) = windage_statistics(&mc);
    check_moments("Magnus offset", mean, var, exact, n);
}

#[test]
fn independent_knots_average_along_mach_number() {
    // C_Lα = 2 as a linear table with nodes at Mach 0 and 5, each node
    // with its own deviate: C′ = 2 (1 + 0.05 u₀) at Mach 0 and
    // 2 (1 + 0.05 u₁) at Mach 5. The flight is at the constant Mach number
    // M* = V/a₀ (no drag), a fraction t = M*/5 of the way, where the
    // table's linear interpolation gives 2 (1 + 0.05 [(1 − t) u₀ + t u₁]).
    // So the sensitivities to u₀ and u₁ are (1 − t) and t times that of
    // the fully correlated term, and since (1 − t) u₀ + t u₁ is normal
    // with variance (1 − t)² + t², the windage is distributed as for a
    // lift scale of standard deviation 0.05 √((1 − t)² + t²): about half
    // the variance of the fully correlated term.
    //
    // a₀: the speed of sound of the shot's atmosphere at the muzzle, an
    // input of the case. It changes by 8 × 10⁻⁶ over the drop.
    let r = 300.0;
    let a0 = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .speed_of_sound
        .meters_per_second();
    let t = V / a0 / 5.0;
    assert!(t > 0.45 && t < 0.49, "t = {t}");
    let factor = (1.0 - t).powi(2) + t * t;
    let shot = classical();
    let profile = MachProfile::knots(&[(0.0, 0.05), (5.0, 0.05)]);
    let analysis = |across_mach| {
        UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
            .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative_profile(
                profile.clone(),
                across_mach,
            )))
    };
    let independent = analysis(MachCorrelation::Independent);
    let h = h0(LIFT, OVERTURNING);
    let full_value = 0.05 * h * windage_slope(h) * drop_at(r);
    let s = independent.sensitivities().unwrap();
    assert_eq!(s.len(), 2);
    for (knot, weight) in [(0, 1.0 - t), (1, t)] {
        assert_eq!(
            s[knot].input,
            Input::CoefficientTerm {
                term: 0,
                knot: Some(knot)
            }
        );
        let got = s[knot].windage_per_standard_deviation.meters();
        let expected = weight * full_value;
        eprintln!(
            "knot {knot}: {got:e} vs {expected:e} (rel {:.2e})",
            got / expected - 1.0
        );
        assert!((got / expected - 1.0).abs() <= 1e-4);
    }
    // One budget row for the term: the sum of the squares.
    let budget = independent.error_budget().unwrap();
    assert_eq!(budget.contributions.len(), 1);
    assert_eq!(
        budget.contributions[0].input,
        Input::CoefficientTerm {
            term: 0,
            knot: None
        }
    );
    let row = budget.contributions[0].windage_variance.square_meters();
    assert!((row / (factor * full_value * full_value) - 1.0).abs() <= 2e-4);
    let sum: f64 = s
        .iter()
        .map(|s| s.windage_per_standard_deviation.meters().powi(2))
        .sum();
    assert!((row - sum).abs() <= 1e-15 * sum);

    let n = 2000;
    let mc = monte_carlo(&independent, n, 106).unwrap();
    let sigma = 0.05 * factor.sqrt();
    let exact = normal_moments(&|u| windage((1.0 + sigma * u) * h, r));
    let (mean, var) = windage_statistics(&mc);
    check_moments("independent knots", mean, var, exact, n);
    // The same profile fully correlated: the moments of the constant 0.05.
    let full = analysis(MachCorrelation::Full);
    let mc_full = monte_carlo(&full, n, 107).unwrap();
    let exact_full = normal_moments(&|u| windage((1.0 + 0.05 * u) * h, r));
    let (mean, var_full) = windage_statistics(&mc_full);
    check_moments(
        "the same knots, fully correlated",
        mean,
        var_full,
        exact_full,
        n,
    );
    eprintln!(
        "variance ratio independent/full: {} (exact {})",
        var / var_full,
        exact.1 / exact_full.1
    );
    assert!((exact.1 / exact_full.1 - factor).abs() <= 1e-3);
}

#[test]
fn a_spin_damping_scale_gives_the_closed_form() {
    // McCoy (9.60) without fin cant: dp/dt = (ρ S d² v/2I_x) p C_lp, so
    // along the path s (ds = v dt) dp/ds = K p with K = ρ S d² C_lp/(2 I_x)
    // and p = p₀ e^{Ks}. The speed stays V (no drag), so the h_L of the
    // file header, which is proportional to p d/v, is h(s) = h₀ e^{Ks}.
    // The classical yaw of repose (9.57) is algebraic in p (it contains no
    // dp/dt), so the lateral acceleration of the header holds at every
    // point with the local h: g h/(1 + h²), and with d²z/ds² = z̈/V² and
    // z = z′ = 0 at the muzzle (Cauchy's formula for a double integral)
    //
    // z(R) = (g/V²) ∫₀ᴿ (R − s) h/(1 + h²) ds,  h = h₀ e^{Ks}.
    //
    // A factor f on C_lp is a factor on K: ∂h/∂f = K s h at f = 1, and
    // d/dh [h/(1 + h²)] = (1 − h²)/(1 + h²)², so
    //
    // ∂z/∂f = (g/V²) ∫₀ᴿ (R − s) K s h (1 − h²)/(1 + h²)² ds.
    //
    // and, differentiating once more (d/dh [h (1 − h²)/(1 + h²)²] =
    // (1 − 6h² + h⁴)/(1 + h²)³),
    //
    // ∂²z/∂f² = (g/V²) ∫₀ᴿ (R − s) (K s)² h (1 − 6h² + h⁴)/(1 + h²)³ ds.
    //
    // No power of h is neglected. Neglected: (g R/V²)² = 2.3e-6 (file
    // header), and the change of the air density over the drop (7e-6 of
    // ρ, hence at most 7e-6 of K and of the derivative): 1e-5 together.
    //
    // ρ: the density of the shot's atmosphere at the muzzle, an input of
    // the case.
    //
    // Quadrature: composite Simpson's rule with 64 panels of Δ = R/64,
    // whose error is at most R Δ⁴/180 times the largest fourth derivative
    // of the integrand. With u = h/(1 + h²) = Σ (−1)ʲ h^{2j+1} and
    // w = h (1 − h²)/(1 + h²)² = Σ (−1)ʲ (2j+1) h^{2j+1}, and dⁿ(hᵐ)/dsⁿ =
    // (mK)ⁿ hᵐ, the n-th derivatives of u and w for n ≤ 4 are below
    // 2 |K|ⁿ h₀ (h₀ = 0.012: the terms after the first add less than
    // 3⁵ h₀² = 0.04). For F = (R − s) u: |F⁗| ≤ 2 h₀ (R K⁴ + 4 |K|³); for
    // G = K (R s − s²) w: |G⁗| ≤ 2 h₀ |K| (R² K⁴/4 + 4 R |K|³ + 12 K²).
    // With K = −2.5e-4 /m, R = 100 m, R Δ⁴/180 = 3.3 m⁵: the errors are
    // below 5e-12 of an integral near h₀ R²/2 = 58 (1e-13 relative) and
    // below 3.3 × 2 h₀ |K| × 12.3 K² = 1.5e-11 of an integral near
    // |K| h₀ R³/6 = 0.48 (3e-11 relative). The test also checks 64 panels
    // against 128, at 1e-10.
    let r = 100.0;
    // The term's scale sets the step of the difference and nothing else
    // here (no sample is drawn): a relative scale of 10 makes the two
    // outer impacts those of f = 1 ± 10⁻³ × 10 = 1 ± 0.01. It is chosen
    // for the error budget below, not as a plausible uncertainty.
    let scale = 10.0;
    let spin = test_spin().with_spin_damping(constant_table(-0.01));
    let shot = test_shot(spin, YawOfRepose::Classical);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::SpinDamping,
        CoefficientUncertainty::relative(scale),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let rho = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .density
        .kilograms_per_cubic_meter();
    let area = PI * DIAMETER * DIAMETER / 4.0;
    let k = rho * area * DIAMETER * DIAMETER * (-0.01) / (2.0 * AXIAL);
    let h_muzzle = h0(LIFT, OVERTURNING);
    let h = |s: f64| h_muzzle * (k * s).exp();
    let path = |s: f64| (r - s) * h(s) / (1.0 + h(s) * h(s));
    let slope = |s: f64| {
        let h = h(s);
        (r - s) * k * s * h * (1.0 - h * h) / ((1.0 + h * h) * (1.0 + h * h))
    };
    let curvature = |s: f64| {
        let h = h(s);
        let q = 1.0 + h * h;
        (r - s) * (k * s) * (k * s) * h * (1.0 - 6.0 * h * h + h.powi(4)) / (q * q * q)
    };
    let z = G / (V * V) * simpson_fixed(&path, 0.0, r, 64);
    let dz = G / (V * V) * simpson_fixed(&slope, 0.0, r, 64);
    let d2z = G / (V * V) * simpson_fixed(&curvature, 0.0, r, 64);
    assert!((G / (V * V) * simpson_fixed(&path, 0.0, r, 128) / z - 1.0).abs() <= 1e-10);
    assert!((G / (V * V) * simpson_fixed(&slope, 0.0, r, 128) / dz - 1.0).abs() <= 1e-10);
    assert!((G / (V * V) * simpson_fixed(&curvature, 0.0, r, 128) / d2z - 1.0).abs() <= 1e-8);
    let nominal = analysis.nominal_impact().unwrap();
    eprintln!(
        "spin damping: K = {k:e}, K R = {:e}; windage {:e} vs {z:e} (rel {:.2e})",
        k * r,
        nominal.windage.meters(),
        nominal.windage.meters() / z - 1.0
    );
    // The closed form is good to 1e-5 (above); the trajectory to far less.
    assert!((nominal.windage.meters() / z - 1.0).abs() <= 1e-5);
    let s = analysis.sensitivities().unwrap();
    let expected = scale * dz;
    let expected_check = 0.5e-3 * scale * scale * d2z.abs();
    let got = s[0].windage_per_standard_deviation.meters();
    let check = s[0].windage_difference_check.meters();
    eprintln!(
        "spin damping: windage per σ {got:e} vs {expected:e} (rel {:.2e}); difference check \
         {check:e} vs {expected_check:e} (difference {:.2e} of the value; check/value {:.2e})",
        got / expected - 1.0,
        (check - expected_check) / got.abs(),
        check / got.abs()
    );
    assert!(expected < 0.0 && expected.abs() < 1e-4);
    // Error budget. The two outer impacts are 2 × 10⁻³ × 7.3e-5 m =
    // 1.5e-7 m apart (with the scale of 0.1 that a plausible uncertainty
    // would have, they would be 1.5e-9 m apart, and the derivative limited
    // by integration error near 3e-5 of itself).
    //
    // - Integration error ε in each impact: up to 2ε/1.5e-7 of the
    //   derivative, and up to 4ε/1.5e-7 of the derivative in the module's
    //   difference check, which is the second difference of the same
    //   three impacts over the same step. ε is not known beforehand (the
    //   position tolerance of 1e-12 m bounds each step and not the whole
    //   path), so it is measured: the check must equal its own closed
    //   form, (h/2) |∂²z/∂f²| σ² with the half-step h = 10⁻³ and σ the
    //   scale, which is 5 × 10⁻⁴ × σ |∂²z/∂f²|/|∂z/∂f| = 6.2e-5 of the value
    //   (not 10⁻⁶ of anything: 10⁻⁶ is h², the order of the truncation
    //   error below). Asserted to 1e-5 of the value: ε ≤ 3.7e-13 m, and
    //   the derivative then has at most 5e-6 from this cause.
    // - Truncation of the central difference: (hσ)²/6 × |∂³z/∂f³|/|∂z/∂f|
    //   ≤ (0.01)²/6 × (K R)² = 1e-8.
    // - The closed form itself: 1e-5 (above).
    //
    // Together 1.5e-5; asserted at 2e-5.
    assert!(
        (check / expected_check - 1.0).abs() <= 0.1,
        "{check} {expected_check}"
    );
    assert!((expected_check / expected.abs() - 6.2e-5).abs() <= 1e-6);
    assert!((check - expected_check).abs() <= 1e-5 * got.abs());
    assert!((got / expected - 1.0).abs() <= 2e-5);
}

#[test]
fn a_one_sided_uniform_bound_shifts_the_centre() {
    // C_Mα lies between its table value and that value plus 0.16, every
    // value in between equally likely (the caller's assumption): an
    // absolute term with profile 0.16 and a deviate uniform on [0, 1].
    // The centre of the analysis is then C_Mα + 0.08, and every sample
    // lies between the closed forms at C_Mα and C_Mα + 0.16.
    let r = 300.0;
    let shot = classical();
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::absolute(0.16).with_deviate(Deviate::Uniform {
            low: 0.0,
            high: 1.0,
        }),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let z = |u: f64| windage(h0(LIFT, OVERTURNING + 0.16 * u), r);
    let bound = (G * r / (V * V)).powi(2);
    let nominal = analysis.nominal_impact().unwrap();
    assert!((nominal.windage.meters() / z(0.5) - 1.0).abs() <= bound);
    // It differs from the shot's own trajectory, by the shift of the centre.
    let own = shot.trajectory(&[Length::from_meters(r)]).unwrap()[0];
    assert!((own.windage.meters() / z(0.0) - 1.0).abs() <= bound);
    assert!(own.windage.meters() > nominal.windage.meters() * 1.02);
    let n = 1000;
    let mc = monte_carlo(&analysis, n, 108).unwrap();
    let (low, high) = (z(1.0), z(0.0));
    for impact in &mc.impacts {
        let w = impact.windage.meters();
        assert!(w >= low * (1.0 - bound) && w <= high * (1.0 + bound));
    }
    // Mean: ∫₀¹ z(u) du by quadrature. The sample mean of n values
    // confined to an interval of width W = z(0) − z(1) is within
    // W √(ln(2/ε)/(2n)) of its expectation with probability 1 − ε
    // (Hoeffding's inequality); ε = 10⁻⁶ gives 2.694 W/√n. The model's
    // departure from the closed form (2.1e-5 relative) is added.
    let exact_mean = simpson(&z, 0.0, 1.0, 1e-16);
    let width = high - low;
    let tolerance = 2.694 * width / (n as f64).sqrt() + bound * high;
    let mean = mc.mean.windage.meters();
    eprintln!(
        "one-sided bound: mean {mean:e} vs {exact_mean:e}, tolerance {tolerance:e} ({:.1} % \
         of the interval)",
        100.0 * tolerance / width
    );
    assert!((mean - exact_mean).abs() <= tolerance);
    // Sensitivity: the deviate has mean ½ and standard deviation 1/√12.
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s[0].mean, InputValue::Dimensionless(0.5));
    assert_eq!(
        s[0].standard_deviation,
        InputValue::Dimensionless(1.0 / 12.0_f64.sqrt())
    );
    // ∂z/∂u at u = ½: x = h₀(C_Mα + 0.16u) ∝ 1/(C_Mα + 0.16u).
    let c = OVERTURNING + 0.08;
    let x = h0(LIFT, c);
    let expected = (1.0 / 12.0_f64.sqrt()) * (-0.16 / c) * x * windage_slope(x) * drop_at(r);
    let got = s[0].windage_per_standard_deviation.meters();
    assert!(
        (got / expected - 1.0).abs() <= 3e-5,
        "{got:e} vs {expected:e}"
    );
}

fn bits(result: &MonteCarloResult) -> Vec<(u64, u64)> {
    result
        .impacts
        .iter()
        .map(|i| (i.height.meters().to_bits(), i.windage.meters().to_bits()))
        .collect()
}

#[test]
fn an_analysis_without_coefficient_terms_is_unchanged() {
    // The same scalar-input analysis with no coefficient uncertainties,
    // with an empty set of them, and with failed samples counted (none
    // fail): equal results, bit for bit.
    let shot = real_shot(support::spin_properties(
        Mass::from_grains(168.0),
        support::twist(),
    ));
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(
            Velocity::from_meters_per_second(790.0),
            Velocity::from_meters_per_second(3.0),
        ))
        .with_wind_crossrange(Distribution::uniform(
            Velocity::from_meters_per_second(2.0),
            Velocity::from_meters_per_second(4.0),
        ));
    let plain = UncertaintyAnalysis::new(&shot, target(400.0), inputs);
    let empty = UncertaintyAnalysis::new(&shot, target(400.0), inputs)
        .with_coefficient_uncertainties(CoefficientUncertainties::new());
    let counted = UncertaintyAnalysis::new(&shot, target(400.0), inputs)
        .with_failed_samples(FailedSamples::Count);
    let a = monte_carlo(&plain, 50, 201).unwrap();
    for other in [&empty, &counted] {
        let b = monte_carlo(other, 50, 201).unwrap();
        assert_eq!(a, b);
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(
            plain.sensitivities().unwrap(),
            other.sensitivities().unwrap()
        );
        assert_eq!(plain.error_budget().unwrap(), other.error_budget().unwrap());
        assert_eq!(
            plain.nominal_impact().unwrap(),
            other.nominal_impact().unwrap()
        );
    }
    assert_eq!(a.samples, 50);
    assert_eq!(a.hit_probability.failed, 0);
    assert!(a.failures.is_empty() && a.sample_indices.is_empty());
    assert!(a.stability_flags.is_empty());
    // Without coefficient terms the linear criteria are not evaluated:
    // absent counts, not counts of zero.
    assert_eq!(a.gyroscopically_unstable_samples, None);
    assert_eq!(a.dynamically_unstable_samples, None);
    assert_eq!(a.failure_fraction().unwrap().0, 0.0);
}

#[test]
fn zero_mean_terms_leave_the_centre_and_unused_tables_leave_every_sample() {
    // Every deviate at its mean of zero: the tables are the projectile's
    // own, and the impact at the means is the shot's own trajectory, bit
    // for bit.
    let r = 300.0;
    let spin = test_spin().with_pitch_damping(constant_table(-5.0));
    let shot = test_shot(spin, YawOfRepose::Classical);
    let own = shot.trajectory(&[Length::from_meters(r)]).unwrap()[0];
    let terms = CoefficientUncertainties::new()
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.05),
        )
        .with(
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::absolute_profile(
                MachProfile::knots(&[(0.0, 0.1), (5.0, 0.2)]),
                MachCorrelation::Independent,
            ),
        )
        .with(
            CoefficientKind::PitchDamping,
            CoefficientUncertainty::relative(0.3),
        );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let nominal = analysis.nominal_impact().unwrap();
    assert_eq!(
        nominal.height.meters().to_bits(),
        own.height_above_line_of_sight.meters().to_bits()
    );
    assert_eq!(
        nominal.windage.meters().to_bits(),
        own.windage.meters().to_bits()
    );

    // The modified point-mass model does not use the pitch damping
    // coefficient: a term on it alone leaves every sample at the nominal
    // impact bit for bit (the Monte Carlo run also asks the trajectory for
    // its muzzle point, which must not change the steps taken), and its
    // sensitivity is exactly zero.
    let unused = CoefficientUncertainties::new().with(
        CoefficientKind::PitchDamping,
        CoefficientUncertainty::relative(0.3),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(unused);
    let mc = monte_carlo(&analysis, 20, 202).unwrap();
    for impact in &mc.impacts {
        assert_eq!(
            impact.height.meters().to_bits(),
            own.height_above_line_of_sight.meters().to_bits()
        );
        assert_eq!(
            impact.windage.meters().to_bits(),
            own.windage.meters().to_bits()
        );
    }
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s[0].windage_per_standard_deviation.meters(), 0.0);
    assert_eq!(s[0].height_per_standard_deviation.meters(), 0.0);
    assert_eq!(s[0].windage_difference_check.meters(), 0.0);
}

#[test]
fn scalars_are_drawn_before_coefficient_deviates_in_every_sample() {
    // A normal muzzle velocity (two integers) and a relative lift term
    // (two integers): sample i is the closed form with V′ = V + 5 n₁ and
    // the lift scale 1 + 0.05 n₂, n₁ and n₂ being the i-th pair of normal
    // deviates of the stream, in that order. h₀ does not depend on V.
    let r = 300.0;
    let shot = classical();
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(V),
        Velocity::from_meters_per_second(5.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, target(r), inputs)
        .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative(0.05)));
    let mc = monte_carlo(&analysis, 100, 203).unwrap();
    let mut stream = Stream(source(203));
    let h = h0(LIFT, OVERTURNING);
    for impact in &mc.impacts {
        let v = V + 5.0 * stream.normal();
        let x = (1.0 + 0.05 * stream.normal()) * h;
        let expected = x / (1.0 + x * x) * G * r * r / (2.0 * v * v);
        assert!((impact.windage.meters() / expected - 1.0).abs() <= 3e-5);
    }
    // The sensitivity rows: the scalar first, then the term.
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].input, Input::MuzzleVelocity);
    assert!(matches!(s[1].input, Input::CoefficientTerm { term: 0, .. }));
}

/// ln Γ(ν/2) for a positive integer ν, from Γ(½) = √π, Γ(1) = 1 and
/// Γ(x + 1) = x Γ(x).
fn ln_gamma_half(nu: u32) -> f64 {
    let (mut x, mut value) = if nu % 2 == 0 {
        (1.0, 0.0)
    } else {
        (0.5, 0.5 * PI.ln())
    };
    while x < 0.5 * f64::from(nu) - 0.25 {
        value += x.ln();
        x += 1.0;
    }
    value
}

/// P(a ≤ χ²_ν ≤ b) outside: the probability that a χ² variable with ν
/// degrees of freedom falls below `a` or above `b`, by quadrature of its
/// density x^(ν/2 − 1) e^(−x/2)/(2^(ν/2) Γ(ν/2)). The upper tail is
/// integrated to ν + 60 √(2ν), beyond which the density is below 10⁻³⁰⁰.
fn chi_square_outside(nu: u32, a: f64, b: f64) -> f64 {
    let half = 0.5 * f64::from(nu);
    let norm = half * 2.0_f64.ln() + ln_gamma_half(nu);
    let density = |x: f64| {
        if x <= 0.0 {
            0.0
        } else {
            ((half - 1.0) * x.ln() - 0.5 * x - norm).exp()
        }
    };
    let top = f64::from(nu) + 60.0 * (2.0 * f64::from(nu)).sqrt();
    simpson(&density, 0.0, a, 1e-13) + simpson(&density, b, top, 1e-13)
}

#[test]
fn the_chi_square_quadrature_reproduces_known_values() {
    // χ²₂ is exponential: P(χ²₂ > b) = e^(−b/2); P(χ²₂ < a) = 1 − e^(−a/2).
    let outside = chi_square_outside(2, 1.0, 9.0);
    let exact = 1.0 - (-0.5_f64).exp() + (-4.5_f64).exp();
    assert!((outside - exact).abs() <= 1e-10);
    // χ²₁ = Z²: P(χ²₁ > 4) = 2 (1 − Φ(2)) = erfc(√2) = 0.045 500 263 896…
    // (from Φ(2) = 0.977 249 868 051 82, a standard tabulated value); the
    // density is unbounded at 0, so only the upper tail is checked.
    let upper = chi_square_outside(1, 0.0, 4.0);
    assert!((upper - 0.045_500_263_896).abs() <= 1e-9, "{upper}");
    // The total probability is 1: outside an empty band, for ν = 63.
    let all = chi_square_outside(63, 63.0, 63.0);
    assert!((all - 1.0).abs() <= 1e-9, "{all}");
}

#[test]
fn monte_carlo_means_converge_at_the_expected_rate() {
    // The lift-scale case: z(u) = windage((1 + 0.05 u) h₀), within 10⁻⁴
    // (h₀² relative) a linear function of the normal deviate, so the
    // windage is normal to that order with standard deviation σ_w.
    //
    // One run of N = 16384 samples. Its mean must be within 5.5 σ_w/√n of
    // the exact mean for the prefixes n = 256, 1024, 4096 and 16384 (each
    // a normal two-sided tail of 3.8 × 10⁻⁸). And the means of B batches
    // of n_B samples must scatter as σ_w²/n_B: the statistic
    // (B − 1) S²_B n_B/σ_w², S²_B being the sample variance of the batch
    // means, is χ² with B − 1 degrees of freedom. It is checked for
    // n_B = 16 (B = 1024) and n_B = 256 (B = 64): passing at both shows
    // the variance of a mean falling as 1/n over a factor of 16. The bands
    // are set from the Wilson–Hilferty approximation at 5.3 standard
    // deviations and their actual probability content is computed here by
    // quadrature and asserted (each band excludes less than 3 × 10⁻⁷).
    // Total false-failure probability: below 4 (3.8 × 10⁻⁸) + 2 (3 × 10⁻⁷)
    // < 8 × 10⁻⁷.
    let r = 300.0;
    let shot = classical();
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative(0.05)));
    let n = 16_384;
    let mc = monte_carlo(&analysis, n, 204).unwrap();
    let h = h0(LIFT, OVERTURNING);
    let (mu, variance, _) = normal_moments(&|u| windage((1.0 + 0.05 * u) * h, r));
    let sigma = variance.sqrt();
    let values: Vec<f64> = mc.impacts.iter().map(|i| i.windage.meters()).collect();
    assert_eq!(values.len(), n);
    for prefix in [256, 1024, 4096, 16_384] {
        let mean = values[..prefix].iter().sum::<f64>() / prefix as f64;
        let standard_error = sigma / (prefix as f64).sqrt();
        eprintln!(
            "n = {prefix}: mean off by {:.2} standard errors ({:e} m)",
            (mean - mu) / standard_error,
            mean - mu
        );
        // The bound of the closed form at 300 m, (g R/V²)² = 2.11e-5
        // relative (file header), is added; the departure observed in the
        // first test is 3.5e-6.
        assert!((mean - mu).abs() <= 5.5 * standard_error + 2.11e-5 * mu);
    }
    for (batch, count) in [(16_usize, 1024_usize), (256, 64)] {
        let means: Vec<f64> = values
            .chunks(batch)
            .map(|c| c.iter().sum::<f64>() / batch as f64)
            .collect();
        assert_eq!(means.len(), count);
        let grand = means.iter().sum::<f64>() / count as f64;
        let s2 = means.iter().map(|m| (m - grand).powi(2)).sum::<f64>() / (count - 1) as f64;
        let nu = (count - 1) as f64;
        let statistic = nu * s2 * batch as f64 / variance;
        let wilson_hilferty = |z: f64| {
            let c = 2.0 / (9.0 * nu);
            nu * (1.0 - c + z * c.sqrt()).powi(3)
        };
        let (low, high) = (wilson_hilferty(-5.3), wilson_hilferty(5.3));
        let excluded = chi_square_outside((count - 1) as u32, low, high);
        eprintln!(
            "batches of {batch}: statistic {statistic:.1} for {nu} degrees of freedom, band \
             [{low:.1}, {high:.1}] excluding {excluded:.2e}; variance of the batch mean \
             {s2:e} vs σ²/n = {:e}",
            variance / batch as f64
        );
        assert!(excluded < 3e-7);
        assert!(statistic >= low && statistic <= high);
    }
}

/// S_g of (10.85), McCoy, *Modern Exterior Ballistics*, Ch. 10:
/// I_x² p²/(2 ρ I_y S d V² C_Mα), at the muzzle (p = 2πV/ℓ) in the shot's
/// atmosphere.
fn gyroscopic_stability(overturning: f64) -> f64 {
    let rho = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .density
        .kilograms_per_cubic_meter();
    let area = PI * DIAMETER * DIAMETER / 4.0;
    let p = 2.0 * PI * V / TWIST;
    AXIAL * AXIAL * p * p / (2.0 * rho * TRANSVERSE * area * DIAMETER * V * V * overturning)
}

/// The closed-form case with C_Mα chosen for a gyroscopic stability
/// factor of 1.05; returns the spin properties and that C_Mα.
fn marginal_spin() -> (SpinProperties, f64) {
    let overturning = gyroscopic_stability(1.0) / 1.05;
    (
        test_spin().with_overturning_moment(constant_table(overturning)),
        overturning,
    )
}

/// Φ(x) for x ≥ 0: ½ + ∫₀ˣ φ.
fn normal_cdf(x: f64) -> f64 {
    0.5 + simpson(&|z| (-0.5 * z * z).exp() / (2.0 * PI).sqrt(), 0.0, x, 1e-15)
}

#[test]
fn gyroscopically_unstable_samples_are_counted_without_shifting_the_stream() {
    // S_g ∝ 1/C_Mα (10.85), and without drag or spin damping it is
    // constant along the path but for the air density over the drop
    // (relative 10⁻⁵). With C_Mα scaled by q = 1 + 0.10 u from S_g = 1.05,
    // the modified point-mass model rejects the sample (S_g ≤ 1) when
    // q > 1.05 and accepts it when q < 1.05; samples within 10⁻⁴ of the
    // limit are left out of the assertion. The deviates are recomputed
    // here from the same generator, two integers per sample whether the
    // sample fails or not: a failed sample that consumed more or fewer
    // numbers would put every later sample out of step.
    let r = 300.0;
    let (spin, overturning) = marginal_spin();
    assert!((gyroscopic_stability(overturning) - 1.05).abs() <= 1e-12);
    let shot = test_shot(spin, YawOfRepose::Classical);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::relative(0.10),
    );
    // Level 1 − 10⁻⁷ for the interval of the failure fraction below.
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_confidence_level(1.0 - 1e-7);
    let counted = analysis.clone().with_failed_samples(FailedSamples::Count);
    let n = 400;
    let mc = monte_carlo(&counted, n, 205).unwrap();

    let mut stream = Stream(source(205));
    let factors: Vec<f64> = (0..n).map(|_| 1.0 + 0.10 * stream.normal()).collect();
    let failed: Vec<usize> = mc.failures.iter().map(|f| f.index).collect();
    let mut guarded = 0;
    for (index, q) in factors.iter().enumerate() {
        if (q / 1.05 - 1.0).abs() <= 1e-4 {
            guarded += 1;
            continue;
        }
        assert_eq!(
            failed.contains(&index),
            *q > 1.05,
            "sample {index}, q = {q}"
        );
    }
    assert!(guarded <= 1);
    assert!(
        mc.failures
            .iter()
            .all(|f| f.kind == SampleFailureKind::GyroscopicallyUnstable)
    );
    assert!(failed.windows(2).all(|w| w[0] < w[1]));
    // The successful samples, in order, with their sample numbers, each
    // against the closed form with its own factor.
    assert_eq!(mc.samples, n as u64);
    assert_eq!(mc.hit_probability.samples, n as u64);
    assert_eq!(mc.hit_probability.failed, failed.len() as u64);
    assert_eq!(mc.impacts.len() + failed.len(), n);
    assert_eq!(mc.sample_indices.len(), mc.impacts.len());
    for (impact, &index) in mc.impacts.iter().zip(&mc.sample_indices) {
        assert!(!failed.contains(&index));
        let expected = windage(h0(LIFT, overturning * factors[index]), r);
        assert!((impact.windage.meters() / expected - 1.0).abs() <= 3e-5);
    }
    // Every successful sample hits the 10 m target; a failed one is not a
    // hit: the estimate is hits/N.
    assert_eq!(mc.hit_probability.hits, mc.impacts.len() as u64);
    assert_eq!(
        mc.hit_probability.estimate,
        mc.impacts.len() as f64 / n as f64
    );
    // Mean and covariance are those of the successful samples.
    let m = mc.impacts.len() as f64;
    let mean = mc.impacts.iter().map(|i| i.windage.meters()).sum::<f64>() / m;
    let var = mc
        .impacts
        .iter()
        .map(|i| (i.windage.meters() - mean).powi(2))
        .sum::<f64>()
        / (m - 1.0);
    assert!((mc.mean.windage.meters() / mean - 1.0).abs() <= 1e-13);
    assert!((mc.covariance[1][1].square_meters() / var - 1.0).abs() <= 1e-10);
    // The failure fraction and its exact interval: the probability of
    // failure is P(u > 0.5) = 1 − Φ(0.5) (the largest deviate, 8.57, does
    // not truncate it). The Clopper–Pearson interval at level 1 − 10⁻⁷
    // covers it with at least that probability: false failure ≤ 10⁻⁷.
    let (fraction, (low, high)) = mc.failure_fraction().unwrap();
    assert_eq!(fraction, failed.len() as f64 / n as f64);
    let p = 1.0 - normal_cdf(0.5);
    eprintln!(
        "gyroscopic failures: {} of {n} ({fraction:.4}), interval [{low:.4}, {high:.4}], \
         exact probability {p:.4}",
        failed.len()
    );
    assert!((p - 0.308_54).abs() <= 1e-5);
    assert!(low <= p && p <= high);
    // The model accepted every successful sample with S_g > 1, so none is
    // flagged gyroscopically unstable; without a pitch damping and a
    // Magnus moment table the dynamic criterion is not evaluated.
    assert!(mc.stability_flags.is_empty());

    // The same seed reproduces everything, failures included; another
    // seed does not.
    let again = monte_carlo(&counted, n, 205).unwrap();
    assert_eq!(mc, again);
    assert_eq!(bits(&mc), bits(&again));
    let other = monte_carlo(&counted, n, 206).unwrap();
    assert_ne!(mc.failures, other.failures);
    assert_ne!(bits(&mc), bits(&other));

    // With the default policy the analysis ends with the error of the
    // first failed sample: S_g = 1.05/q of the lowest failing index.
    let first = failed[0];
    match monte_carlo(&analysis, n, 205) {
        Err(Error::GyroscopicallyUnstable { stability_factor }) => {
            let expected = 1.05 / factors[first];
            assert!(
                (stability_factor / expected - 1.0).abs() <= 1e-4,
                "{stability_factor} vs {expected}"
            );
        }
        other => panic!("expected the first failure's error, got {other:?}"),
    }
}

#[test]
fn a_table_that_cannot_be_built_is_a_counted_failure() {
    // An absolute term of 10³⁰⁸ per unit deviate on the pitch damping
    // coefficient, which the modified point-mass model does not use: the
    // perturbed node value u · 10³⁰⁸ − 5 is not a finite number exactly
    // when |u| exceeds f64::MAX/10³⁰⁸ = 1.797 693…, and a table needs
    // finite values. No other sample can fail. (The size is absurd on
    // purpose: it is the only way a perturbed table can be unusable.)
    let r = 100.0;
    let spin = test_spin().with_pitch_damping(constant_table(-5.0));
    let shot = test_shot(spin, YawOfRepose::Classical);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::PitchDamping,
        CoefficientUncertainty::absolute(1e308),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms.clone())
        .with_failed_samples(FailedSamples::Count);
    let n = 400;
    let mc = monte_carlo(&analysis, n, 207).unwrap();
    let limit = f64::MAX / 1e308;
    let mut stream = Stream(source(207));
    let failed: Vec<usize> = mc.failures.iter().map(|f| f.index).collect();
    let mut expected_failures = 0;
    for index in 0..n {
        let u = stream.normal();
        if (u.abs() / limit - 1.0).abs() <= 1e-9 {
            continue;
        }
        let fails = u.abs() > limit;
        expected_failures += usize::from(fails);
        assert_eq!(failed.contains(&index), fails, "sample {index}, u = {u}");
    }
    assert!(expected_failures >= 1, "the seed gives no failure");
    assert!(
        mc.failures
            .iter()
            .all(|f| f.kind == SampleFailureKind::CoefficientPerturbation)
    );
    // The default policy returns the error itself, which names the
    // coefficient and the node.
    let aborting = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    match monte_carlo(&aborting, n, 207) {
        Err(Error::CoefficientPerturbationInvalid { mach, nominal, .. }) => {
            assert_eq!((mach, nominal), (0.0, -5.0));
        }
        other => panic!("expected the perturbation error, got {other:?}"),
    }

    // Fewer than two successful samples is an error. A deviate uniform on
    // [−100, 100] has mean 0 (the centre is the table itself) and leaves a
    // sample valid only if |u| < 1.797…: the three deviates of this seed,
    // recomputed here, leave fewer than two.
    let wide = CoefficientUncertainties::new().with(
        CoefficientKind::PitchDamping,
        CoefficientUncertainty::absolute(1e308).with_deviate(Deviate::Uniform {
            low: -100.0,
            high: 100.0,
        }),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(wide)
        .with_failed_samples(FailedSamples::Count);
    let mut stream = Stream(source(208));
    let valid = (0..3)
        .filter(|_| (-100.0 + 200.0 * stream.uniform()).abs() < limit)
        .count();
    assert!(valid < 2);
    assert!(matches!(
        monte_carlo(&analysis, 3, 208),
        Err(Error::InvalidParameter { parameter, .. })
            if parameter == "number of samples whose trajectory succeeded"
    ));
}

/// A configuration that fails at its centre and nowhere else that a
/// scripted source reaches: S_g = 0.999 with every input at its mean, and
/// C_Mα scaled by 1 + 0.10 u with u uniform on [−1, 1]. Returns the shot,
/// the terms and the S_g of a sample with deviate u (McCoy (10.85): S_g is
/// inversely proportional to C_Mα).
fn failing_centre() -> (
    Shot<ConstantDrag, StandardAtmosphere>,
    CoefficientUncertainties,
    impl Fn(f64) -> f64,
) {
    let overturning = gyroscopic_stability(1.0) / 0.999;
    let shot = test_shot(
        test_spin().with_overturning_moment(constant_table(overturning)),
        YawOfRepose::Classical,
    );
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::relative(0.10).with_deviate(Deviate::Uniform {
            low: -1.0,
            high: 1.0,
        }),
    );
    (shot, terms, |u: f64| 0.999 / (1.0 + 0.10 * u))
}

/// The integer whose uniform deviate (its top 53 bits times 2⁻⁵³) is `u`,
/// for u a multiple of 2⁻⁵³ in [0, 1).
fn integer_for(u: f64) -> u64 {
    ((u * 9_007_199_254_740_992.0) as u64) << 11
}

#[test]
fn under_abort_the_centre_is_not_evaluated() {
    // The default policy computes the samples and nothing else. With a
    // source that gives every sample the uniform deviate 0.1, u = −0.8
    // and S_g = 0.999/0.92 = 1.086: every sample passes, and the analysis
    // returns a result although the configuration fails at its centre.
    let (shot, terms, sg) = failing_centre();
    let analysis = UncertaintyAnalysis::new(&shot, target(100.0), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    assert!(sg(-0.8) > 1.0 && sg(0.0) < 1.0);
    let pass = integer_for(0.1);
    let mc = analysis.monte_carlo(5, &mut || pass).unwrap();
    assert_eq!(mc.impacts.len(), 5);
    assert!(mc.failures.is_empty());
    assert!(mc.impacts.iter().all(|i| *i == mc.impacts[0]));
    // The centre itself fails wherever it is evaluated.
    for result in [
        analysis.nominal_impact().map(|_| ()),
        analysis.sensitivities().map(|_| ()),
        analysis.error_budget().map(|_| ()),
    ] {
        match result {
            Err(Error::GyroscopicallyUnstable { stability_factor }) => {
                assert!((stability_factor / 0.999 - 1.0).abs() <= 1e-4);
            }
            other => panic!("expected the centre's error, got {other:?}"),
        }
    }
    // A sample that fails ends the analysis with its own error, not the
    // centre's: the third sample has the uniform deviate 0.9, u = 0.8 and
    // S_g = 0.999/1.08 = 0.925.
    let fail = integer_for(0.9);
    let mut script = [pass, pass, fail, pass, pass].into_iter().cycle();
    match analysis.monte_carlo(5, &mut || script.next().unwrap()) {
        Err(Error::GyroscopicallyUnstable { stability_factor }) => {
            assert!((stability_factor / sg(0.8) - 1.0).abs() <= 1e-4);
            assert!((stability_factor / 0.999 - 1.0).abs() > 0.05);
        }
        other => panic!("expected the sample's error, got {other:?}"),
    }
}

#[test]
fn under_count_a_failure_at_the_centre_ends_the_analysis() {
    // The same configuration and the same source, whose samples all
    // pass: with failed samples counted, the centre is computed first and
    // its error (S_g = 0.999) ends the analysis.
    let (shot, terms, sg) = failing_centre();
    let analysis = UncertaintyAnalysis::new(&shot, target(100.0), UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_failed_samples(FailedSamples::Count);
    assert!(sg(-0.8) > 1.0);
    let pass = integer_for(0.1);
    match analysis.monte_carlo(5, &mut || pass) {
        Err(Error::GyroscopicallyUnstable { stability_factor }) => {
            assert!((stability_factor / 0.999 - 1.0).abs() <= 1e-4);
        }
        other => panic!("expected the centre's error, got {other:?}"),
    }
    assert!(analysis.nominal_impact().is_err());
    assert!(analysis.sensitivities().is_err());
}

#[test]
fn failures_from_scalar_inputs_are_counted_by_the_same_rule() {
    // A muzzle velocity normal about 800 m/s with a standard deviation of
    // 400 m/s is negative for deviates below −2, and a shot needs a
    // positive muzzle velocity: those samples fail as invalid input, and
    // no other (a slow sample still reaches 20 m). The deviates are
    // recomputed here.
    let shot = classical();
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(V),
        Velocity::from_meters_per_second(400.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, target(20.0), inputs)
        .with_failed_samples(FailedSamples::Count);
    let n = 2000;
    let mc = monte_carlo(&analysis, n, 210).unwrap();
    let mut stream = Stream(source(210));
    let negative: Vec<usize> = (0..n)
        .filter(|_| V + 400.0 * stream.normal() <= 0.0)
        .collect();
    assert!(!negative.is_empty());
    for index in &negative {
        let failure = mc.failures.iter().find(|f| f.index == *index).unwrap();
        assert_eq!(failure.kind, SampleFailureKind::InvalidInput);
    }
    // Any further failure is a sample too slow for the model, not a
    // negative velocity that went unreported.
    assert!(mc.failures.len() >= negative.len());
    assert!(mc.failures.len() <= negative.len() + 2 * n / 100);
}

#[test]
fn dynamically_unstable_samples_are_flagged_and_kept() {
    // Constant coefficients: C_Lα = 2, C_D = 0, C_Mα = 3, the pitch
    // damping sum C_Mq + C_Mα̇ = −5, and a Magnus moment coefficient
    // C_Mpα = 0.2 with an absolute uncertainty of 0.2. McCoy (10.107):
    //
    // S_d = 2 (C_Lα + k_x⁻² C_Mpα)/(C_Lα − C_D − k_y⁻² (C_Mq + C_Mα̇)),
    //
    // k_x⁻² = m d²/I_x, k_y⁻² = m d²/I_y. The denominator is positive
    // (H > 0, (10.108)), so the motion is dynamically stable exactly when
    // 1/S_g < S_d (2 − S_d) (10.111), with S_g of (10.85) constant along
    // this path (no drag, no spin damping) but for 10⁻⁵ from the density.
    // The classical yaw of repose does not use the Magnus moment, so
    // every sample succeeds with the same impact, and the flagged samples
    // are exactly those whose C_Mpα = 0.2 + 0.2 u violates (10.111);
    // samples within 10⁻⁴ of equality are left out of the assertion.
    let r = 100.0;
    let spin = test_spin()
        .with_pitch_damping(constant_table(-5.0))
        .with_magnus_moment(constant_table(0.2));
    let shot = test_shot(spin, YawOfRepose::Classical);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::MagnusMoment,
        CoefficientUncertainty::absolute(0.2),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let n = 500;
    let mc = monte_carlo(&analysis, n, 211).unwrap();
    assert_eq!(mc.impacts.len(), n);
    let kx = MASS * DIAMETER * DIAMETER / AXIAL;
    let ky = MASS * DIAMETER * DIAMETER / TRANSVERSE;
    let sg = gyroscopic_stability(OVERTURNING);
    assert!(sg > 1.4 && sg < 1.6, "S_g = {sg}");
    let margin = |magnus: f64| {
        let sd = 2.0 * (LIFT + kx * magnus) / (LIFT - 0.0 - ky * (-5.0));
        sd * (2.0 - sd) - 1.0 / sg
    };
    assert!(margin(0.2) > 0.0, "the centre is dynamically stable");
    let mut stream = Stream(source(211));
    let flagged: Vec<usize> = mc.stability_flags.iter().map(|f| f.index).collect();
    let (mut unstable, mut guarded) = (0, 0);
    for index in 0..n {
        let m = margin(0.2 + 0.2 * stream.normal());
        if m.abs() <= 1e-4 {
            guarded += 1;
            continue;
        }
        unstable += usize::from(m < 0.0);
        assert_eq!(flagged.contains(&index), m < 0.0, "sample {index}");
    }
    eprintln!("dynamic stability: {unstable} of {n} flagged, {guarded} in the guard band");
    assert!(unstable >= 20 && guarded <= 2);
    assert!(
        mc.stability_flags
            .iter()
            .all(|f| f.dynamically_unstable && !f.gyroscopically_unstable)
    );
    // Both criteria were formed in every sample: counts, the gyroscopic
    // one a count of zero.
    assert_eq!(
        mc.dynamically_unstable_samples,
        Some(mc.stability_flags.len())
    );
    assert_eq!(mc.gyroscopically_unstable_samples, Some(0));
    // The same analysis without the pitch damping table: the dynamic
    // criterion cannot be formed, and is reported as not evaluated, not
    // as none flagged. The gyroscopic one still is.
    let bare = test_shot(
        test_spin().with_magnus_moment(constant_table(0.2)),
        YawOfRepose::Classical,
    );
    let bare_analysis = UncertaintyAnalysis::new(&bare, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(CoefficientUncertainties::new().with(
            CoefficientKind::MagnusMoment,
            CoefficientUncertainty::absolute(0.2),
        ));
    let bare_mc = monte_carlo(&bare_analysis, 20, 211).unwrap();
    assert!(bare_mc.stability_flags.is_empty());
    assert_eq!(bare_mc.dynamically_unstable_samples, None);
    assert_eq!(bare_mc.gyroscopically_unstable_samples, Some(0));
    // Flagged samples are kept: every impact is the nominal one, bit for
    // bit, the Magnus moment not entering this model's path.
    let nominal = analysis.nominal_impact().unwrap();
    assert!(mc.impacts.iter().all(|i| *i == nominal));
    assert!(mc.failures.is_empty());
}

#[test]
fn a_point_mass_sample_below_the_gyroscopic_limit_is_flagged_not_failed() {
    // The point-mass model does not use the spin properties for the path
    // and accepts any of them; the linear theory still has an opinion.
    // The case of the counted failures above (S_g = 1.05, C_Mα scaled by
    // q = 1 + 0.10 u) under the point-mass model: no sample fails, every
    // impact is the nominal one, and the samples with q > 1.05 are
    // flagged gyroscopically unstable (0 < S_g ≤ 1).
    let (spin, _) = marginal_spin();
    let shot = test_shot(spin, YawOfRepose::Classical).with_model(Model::PointMass);
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::relative(0.10),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target(300.0), UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let n = 300;
    let mc = monte_carlo(&analysis, n, 212).unwrap();
    assert_eq!(mc.impacts.len(), n);
    let nominal = analysis.nominal_impact().unwrap();
    assert!(mc.impacts.iter().all(|i| *i == nominal));
    let mut stream = Stream(source(212));
    let flagged: Vec<usize> = mc.stability_flags.iter().map(|f| f.index).collect();
    let mut count = 0;
    for index in 0..n {
        let q = 1.0 + 0.10 * stream.normal();
        if (q / 1.05 - 1.0).abs() <= 1e-4 {
            continue;
        }
        count += usize::from(q > 1.05);
        assert_eq!(
            flagged.contains(&index),
            q > 1.05,
            "sample {index}, q = {q}"
        );
    }
    assert!(count >= 20);
    assert!(
        mc.stability_flags
            .iter()
            .all(|f| f.gyroscopically_unstable && !f.dynamically_unstable)
    );
    assert_eq!(
        mc.gyroscopically_unstable_samples,
        Some(mc.stability_flags.len())
    );
    // No pitch damping or Magnus moment table: not evaluated.
    assert_eq!(mc.dynamically_unstable_samples, None);
}

#[test]
fn the_error_budget_has_one_row_per_term_and_matches_monte_carlo() {
    // A near-linear mixed case with the bullet's own drag, a wind and the
    // Lieske–Reiter yaw of repose: muzzle velocity and crosswind, a
    // scatter of the lift nodes (independent, one deviate per node), a
    // relative error common to lift and overturning moment, and an offset
    // of the Magnus moment. The inputs are small, so the impact is close
    // to linear in them and close to normal, and a sample variance of N
    // values has the relative standard error √(2/(N − 1)).
    let spin = support::modified_point_mass_properties(Mass::from_grains(168.0), support::twist());
    let shot = real_shot(spin).with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(
            Velocity::from_meters_per_second(790.0),
            Velocity::from_meters_per_second(0.3),
        ))
        .with_wind_crossrange(Distribution::normal(
            Velocity::from_meters_per_second(3.0),
            Velocity::from_meters_per_second(0.005),
        ));
    let scatter: Vec<(f64, f64)> = support::LIFT_FORCE
        .iter()
        .map(|&(m, _)| (m, 0.04))
        .collect();
    let terms = CoefficientUncertainties::new()
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative_profile(
                MachProfile::knots(&scatter),
                MachCorrelation::Independent,
            ),
        )
        .with_shared(&[
            (
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative(0.05),
            ),
            (
                CoefficientKind::OverturningMoment,
                CoefficientUncertainty::relative(0.05),
            ),
        ])
        .with(
            CoefficientKind::MagnusMoment,
            CoefficientUncertainty::absolute(0.1),
        );
    let analysis = UncertaintyAnalysis::new(&shot, target(500.0), inputs)
        .with_coefficient_uncertainties(terms);
    let sensitivities = analysis.sensitivities().unwrap();
    // Two scalars, sixteen lift nodes, one shared deviate, one Magnus.
    assert_eq!(sensitivities.len(), 2 + 16 + 1 + 1);
    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.contributions.len(), 5);
    let row = |input: Input| {
        budget
            .contributions
            .iter()
            .find(|c| c.input == input)
            .unwrap()
    };
    // The row of the scatter term is the sum over its sixteen deviates.
    let scatter_sum: f64 = sensitivities
        .iter()
        .filter(|s| matches!(s.input, Input::CoefficientTerm { term: 0, .. }))
        .map(|s| s.windage_per_standard_deviation.meters().powi(2))
        .sum();
    let scatter_row = row(Input::CoefficientTerm {
        term: 0,
        knot: None,
    })
    .windage_variance
    .square_meters();
    assert!(scatter_row > 0.0);
    assert!((scatter_row / scatter_sum - 1.0).abs() <= 1e-14);
    let sum_h: f64 = budget
        .contributions
        .iter()
        .map(|c| c.height_variance.square_meters())
        .sum();
    let sum_w: f64 = budget
        .contributions
        .iter()
        .map(|c| c.windage_variance.square_meters())
        .sum();
    assert!((sum_h - budget.height_variance.square_meters()).abs() <= 1e-14 * sum_h);
    assert!((sum_w - budget.windage_variance.square_meters()).abs() <= 1e-14 * sum_w);
    let fractions: f64 = budget.contributions.iter().map(|c| c.fraction).sum();
    assert!((fractions - 1.0).abs() <= 1e-14);
    for pair in budget.contributions.windows(2) {
        assert!(pair[0].total >= pair[1].total);
    }
    // The coefficient terms carry a visible share of the windage variance
    // here, so the comparison below tests them and not only the wind.
    let coefficient_share: f64 = budget
        .contributions
        .iter()
        .filter(|c| matches!(c.input, Input::CoefficientTerm { .. }))
        .map(|c| c.windage_variance.square_meters())
        .sum::<f64>()
        / sum_w;
    eprintln!("coefficient terms: {coefficient_share:.3} of the linearised windage variance");
    assert!(coefficient_share > 0.2);

    // Against Monte Carlo, N = 1000: budget/sample variance within
    // 5.5 √(2/(N − 1)) of 1. For a normal output the sample variance is a
    // scaled χ² with 999 degrees of freedom; by the Wilson–Hilferty
    // approximation ((x/ν)^⅓ is normal with mean 1 − c and variance
    // c = 2/(9ν) = 2.2245e-4) the bounds 1 ± 0.2461 on the sample variance
    // over the budget lie (1.2461^⅓ − 0.99978)/0.014915 = 5.12 and
    // (0.99978 − 0.7539^⅓)/0.014915 = 6.01 standard deviations out (tails
    // 1.6 × 10⁻⁷ and 9 × 10⁻¹⁰): false failure below 2 × 10⁻⁷ for each of
    // height and windage.
    let n = 1000;
    let mc = monte_carlo(&analysis, n, 213).unwrap();
    let (rh, rw) = budget.variance_ratio(&mc);
    let bound = 5.5 * (2.0 / (n as f64 - 1.0)).sqrt();
    eprintln!(
        "budget against Monte Carlo: height ratio {:.4}, windage ratio {:.4}, bound ±{bound:.3}",
        rh.unwrap(),
        rw.unwrap()
    );
    assert!((1.0 / rh.unwrap() - 1.0).abs() <= bound);
    assert!((1.0 / rw.unwrap() - 1.0).abs() <= bound);
}

#[cfg(feature = "six-dof")]
#[test]
fn the_six_degree_of_freedom_model_takes_terms_on_all_nine_tables() {
    use openballistics::trajectory::SixDofLaunch;

    let zero = CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap();
    let spin = support::modified_point_mass_properties(Mass::from_grains(168.0), support::twist())
        .with_pitch_damping_force(zero);
    let projectile = Projectile::from_mass_and_diameter(
        support::drag_table(),
        Mass::from_grains(168.0),
        support::diameter(),
        1.0,
    )
    .unwrap()
    .with_spin(spin);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()));
    let distance = Length::from_yards(100.0);
    let own = shot.trajectory(&[distance]).unwrap()[0];
    let kinds = [
        CoefficientKind::SpinDamping,
        CoefficientKind::OverturningMoment,
        CoefficientKind::LiftForce,
        CoefficientKind::PitchDamping,
        CoefficientKind::MagnusMoment,
        CoefficientKind::MagnusForce,
        CoefficientKind::YawDrag,
        CoefficientKind::OverturningMomentYawTerm,
        CoefficientKind::PitchDampingForce,
    ];
    let mut terms = CoefficientUncertainties::new();
    for kind in kinds {
        terms = terms.with(kind, CoefficientUncertainty::relative(0.02));
    }
    let analysis = UncertaintyAnalysis::new(
        &shot,
        Target::new(
            distance,
            TargetShape::Circle {
                radius: Length::from_meters(10.0),
            },
        ),
        UncertainInputs::new(),
    )
    .with_coefficient_uncertainties(terms);
    // The centre is the shot's own trajectory, bit for bit.
    let nominal = analysis.nominal_impact().unwrap();
    assert_eq!(
        nominal.height.meters().to_bits(),
        own.height_above_line_of_sight.meters().to_bits()
    );
    assert_eq!(
        nominal.windage.meters().to_bits(),
        own.windage.meters().to_bits()
    );
    // Four samples: all succeed, they differ from one another, and the
    // same seed reproduces them bit for bit.
    let mc = monte_carlo(&analysis, 4, 214).unwrap();
    assert_eq!(mc.impacts.len(), 4);
    assert!(mc.failures.is_empty());
    assert!(mc.impacts.windows(2).all(|w| w[0] != w[1]));
    let again = monte_carlo(&analysis, 4, 214).unwrap();
    assert_eq!(mc, again);
    assert_eq!(bits(&mc), bits(&again));
    // One sensitivity row per table; the tables of zeros (Magnus force,
    // pitch damping force) have none under a relative term.
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 9);
    for (row, kind) in s.iter().zip(kinds) {
        let zero_table = matches!(
            kind,
            CoefficientKind::MagnusForce | CoefficientKind::PitchDampingForce
        );
        let moved = row.windage_per_standard_deviation.meters() != 0.0
            || row.height_per_standard_deviation.meters() != 0.0;
        assert_eq!(moved, !zero_table, "{kind:?}");
    }
}

// ---------------------------------------------------------------------
// Tests designed for power.
//
// Each states its false-failure probability (below 10⁻⁶ over the choice
// of seed) and the smallest defect it detects with probability at least
// 0.999. The arithmetic of the second: an estimator with standard error
// e, accepted within ±k e of its exact value, rejects a defect that
// shifts its expectation by Δ with probability Φ((Δ − k e)/e′), e′ being
// its standard error under the defect; that is at least 0.999 when
// Δ ≥ k e + 3.09 e′ (Φ(3.09) = 0.999).
// ---------------------------------------------------------------------

/// E[y(U)ᵏ] for k = 1…4 and a standard normal U, by the quadrature of
/// [`normal_moments`].
fn normal_raw_moments(y: &dyn Fn(f64) -> f64) -> [f64; 4] {
    let phi = |z: f64| (-0.5 * z * z).exp() / (2.0 * PI).sqrt();
    let moment = |k: i32| {
        let g = |z: f64| y(z).powi(k) * phi(z);
        let rough = simpson_fixed(&g, -8.5, 8.5, 2000).abs();
        simpson(&g, -8.5, 8.5, 1e-13 * rough)
    };
    [moment(1), moment(2), moment(3), moment(4)]
}

#[test]
fn a_variance_dominated_by_a_coefficient_term_is_exact_to_fifteen_percent() {
    // The lift-scale case with an uncertain muzzle velocity as well. With
    // the lift scaled by 1 + 0.05 u and the muzzle velocity V + 4 w m/s
    // (u, w independent standard normal), the closed form of the file
    // header is a product,
    //
    // z = A(u) B(w),  A = x/(1 + x²) with x = (1 + 0.05 u) h₀,
    //                 B = g R²/(2 (V + 4w)²),
    //
    // because h₀ contains the speed only through p d/v = 2π d/ℓ, which the
    // muzzle velocity does not change. For independent factors
    // E[zᵏ] = E[Aᵏ] E[Bᵏ], so the mean, the variance m₂ − m₁² and the
    // fourth central moment m₄ − 4 m₃ m₁ + 6 m₂ m₁² − 3 m₁⁴ of z are exact
    // from one-dimensional quadratures. (The raw moments are good to
    // 10⁻¹²; the variance is 2.6 × 10⁻³ of m₁², so it keeps 10⁻⁹, and the
    // fourth central moment, 2 × 10⁻⁵ of m₁⁴, keeps 10⁻⁷.) The share of
    // the variance due to the coefficient, Var(E[z | u])/Var(z) =
    // Var(A) E[B]²/Var(z), is asserted to be at least 95 %.
    //
    // Statistic: the sample variance s² of n = 8192 windages over the
    // exact variance. Its standard error is e = √((κ − (n−3)/(n−1))/n) with
    // κ = μ₄/σ⁴ the exact kurtosis of z (3.0 to within 0.05, asserted:
    // z is nearly linear in two normal deviates), so e = 0.0156.
    //
    // False failure: accepted within 5.5 e = 0.0859. For a normal parent
    // s² (n − 1)/σ² is χ² with 8191 degrees of freedom, and the
    // probability outside the band is computed here by quadrature and
    // asserted below 10⁻⁷ (Wilson–Hilferty: 5.35 and 5.66 standard
    // deviations, 5 × 10⁻⁸). The parent's departure from normal changes
    // the variance of s² by the factor (κ − 1)/2, which the band uses.
    //
    // Power: a defect that multiplies the variance by 1 + δ shifts s²/σ²
    // by δ and its standard error to (1 + δ) e. Detected with probability
    // 0.999 when |δ| ≥ 5.5 e + 3.09 (1 + δ) e, that is for
    // δ ≥ 8.59 e/(1 − 3.09 e) = 0.142 or δ ≤ −8.59 e/(1 + 3.09 e) = −0.129.
    // A 15 % error of the variance in either direction is detected.
    //
    // The closed form's own error (2.3 × 10⁻⁶ at 100 m) is negligible.
    let r = 100.0;
    let n = 8192;
    let shot = classical();
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(V),
        Velocity::from_meters_per_second(4.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, target(r), inputs)
        .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative(0.05)));
    let h = h0(LIFT, OVERTURNING);
    let a = normal_raw_moments(&|u| {
        let x = (1.0 + 0.05 * u) * h;
        x / (1.0 + x * x)
    });
    let b = normal_raw_moments(&|w| G * r * r / (2.0 * (V + 4.0 * w).powi(2)));
    let m: Vec<f64> = a.iter().zip(&b).map(|(a, b)| a * b).collect();
    let mean = m[0];
    let variance = m[1] - mean * mean;
    let fourth = m[3] - 4.0 * m[2] * mean + 6.0 * m[1] * mean * mean - 3.0 * mean.powi(4);
    let kurtosis = fourth / (variance * variance);
    let share = (a[1] - a[0] * a[0]) * b[0] * b[0] / variance;
    eprintln!("power (i): coefficient share {share:.4}, kurtosis {kurtosis:.4}");
    assert!(share >= 0.95);
    assert!((kurtosis - 3.0).abs() <= 0.05);

    let started = std::time::Instant::now();
    let mc = monte_carlo(&analysis, n, 301).unwrap();
    let (sample_mean, s2) = windage_statistics(&mc);
    let nf = n as f64;
    let e = ((kurtosis - (nf - 3.0) / (nf - 1.0)) / nf).sqrt();
    let band = 5.5 * e;
    let nu = nf - 1.0;
    let excluded = chi_square_outside(n as u32 - 1, nu * (1.0 - band), nu * (1.0 + band));
    eprintln!(
        "power (i): n = {n}, s²/σ² = {:.4}, band ±{band:.4} (e = {e:.5}) excluding \
         {excluded:.2e}; mean off by {:.2} SE; {:.1} s",
        s2 / variance,
        (sample_mean - mean) / (variance / nf).sqrt(),
        started.elapsed().as_secs_f64()
    );
    assert!(excluded < 1e-7);
    assert!((e - 0.0156).abs() <= 2e-4);
    assert!((s2 / variance - 1.0).abs() <= band);
    // The detectable defects stated above, from the same numbers.
    assert!(0.142 >= band + 3.09 * 1.142 * e);
    assert!(0.129 >= band + 3.09 * 0.871 * e);
    // The mean, within 5.5 standard errors (3.8 × 10⁻⁸).
    assert!((sample_mean - mean).abs() <= 5.5 * (variance / nf).sqrt());
}

#[test]
fn full_and_independent_correlation_are_told_apart() {
    // The two-knot lift profile of `independent_knots_average_along_mach_
    // number`: knots at Mach 0 and 5 with 0.05 each, the flight at a
    // fraction t = M*/5 of the way. Independent across Mach number the
    // lift scale has the standard deviation 0.05 √((1 − t)² + t²); fully
    // correlated, 0.05. The exact variances of the windage are from the
    // quadrature of `normal_moments`, and their ratio ρ is 0.5018 (it
    // equals (1 − t)² + t² to the order h₀², and is asserted).
    //
    // Statistic: ln(s²_I/s²_F) from two independent runs of n = 4000,
    // against ln ρ. For near-normal parents (each windage is linear in
    // normal deviates to the order h₀² = 10⁻⁴) the logarithm of a
    // variance ratio with n − 1 degrees of freedom each is close to
    // normal with standard deviation e = √(2/(n−1) + 2/(n−1)) = 0.03163.
    //
    // False failure: accepted within 5.5 e = 0.1739 (two-sided normal tail
    // 3.80 × 10⁻⁸; by the F distribution with 3999 and 3999 degrees of
    // freedom itself, which the ratio of two sample variances of normal
    // parents has exactly, 3.88 × 10⁻⁸; the distribution of the logarithm
    // of an F ratio with equal degrees of freedom is symmetric).
    //
    // Power: the test accepts ratios from ρ e^(−0.1739) = 0.4217 to
    // ρ e^(0.1739) = 0.5971. By the normal approximation a ratio wrong by
    // a factor of e^(0.1739 + 3.09 × 0.03163) = e^0.2717 = 1.3122 either
    // way is rejected with probability 0.999; by the F distribution the
    // factor is 1.3122 too (the probabilities for the factors 1.31, 1.312
    // and 1.313 are 0.99881, 0.99898 and 0.99906; computed from the
    // regularised incomplete beta function). The claim made is the factor
    // 1.313. The two confusions this is for are far
    // outside: a ratio of 1 (independent treated as full, or the reverse)
    // is ln(1/ρ) = 0.690 away, (0.690 − 0.174)/0.03163 = 16 standard
    // deviations beyond the band; a ratio of 0.25 (the two deviates
    // averaged with weights ½ and the variance halved twice) is 0.697
    // away, also 16.
    let r = 300.0;
    let n = 4000;
    let a0 = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .speed_of_sound
        .meters_per_second();
    let t = V / a0 / 5.0;
    let factor = (1.0 - t).powi(2) + t * t;
    let shot = classical();
    let profile = MachProfile::knots(&[(0.0, 0.05), (5.0, 0.05)]);
    let analysis = |across_mach| {
        UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
            .with_coefficient_uncertainties(lift_term(CoefficientUncertainty::relative_profile(
                profile.clone(),
                across_mach,
            )))
    };
    let h = h0(LIFT, OVERTURNING);
    let exact_independent = normal_moments(&|u| windage((1.0 + 0.05 * factor.sqrt() * u) * h, r));
    let exact_full = normal_moments(&|u| windage((1.0 + 0.05 * u) * h, r));
    let rho = exact_independent.1 / exact_full.1;
    assert!((rho - factor).abs() <= 1e-3 && (rho - 0.5018).abs() <= 1e-3);
    let started = std::time::Instant::now();
    let independent = monte_carlo(&analysis(MachCorrelation::Independent), n, 302).unwrap();
    let full = monte_carlo(&analysis(MachCorrelation::Full), n, 303).unwrap();
    let ratio = windage_statistics(&independent).1 / windage_statistics(&full).1;
    let e = (4.0 / (n as f64 - 1.0)).sqrt();
    eprintln!(
        "power (ii): variance ratio {ratio:.4} vs {rho:.4}: {:.2} standard deviations of the \
         logarithm (e = {e:.5}); {:.1} s",
        (ratio / rho).ln() / e,
        started.elapsed().as_secs_f64()
    );
    assert!((e - 0.03163).abs() <= 1e-5);
    assert!((ratio / rho).ln().abs() <= 5.5 * e);
    // The stated separations.
    assert!(((1.0 / rho).ln() - 5.5 * e) / e > 16.0);
    assert!(((rho / 0.25).ln() - 5.5 * e) / e > 16.0);
    assert!(5.5 * e + 3.09 * e <= 1.313_f64.ln());
}

/// Mean, variance and fourth central moment of y(U₁, U₂) for independent
/// standard normal U₁, U₂: the composite Simpson rule with `panels`
/// panels over [−8.5, 8.5] in each variable.
fn normal_moments_2d(y: &dyn Fn(f64, f64) -> f64, panels: usize) -> (f64, f64, f64) {
    let phi = |z: f64| (-0.5 * z * z).exp() / (2.0 * PI).sqrt();
    let integrate = |g: &dyn Fn(f64, f64) -> f64| {
        simpson_fixed(
            &|v| phi(v) * simpson_fixed(&|u| g(u, v) * phi(u), -8.5, 8.5, panels),
            -8.5,
            8.5,
            panels,
        )
    };
    let mean = integrate(y);
    let var = integrate(&|u, v| (y(u, v) - mean).powi(2));
    let m4 = integrate(&|u, v| (y(u, v) - mean).powi(4));
    (mean, var, m4)
}

#[test]
fn a_shared_deviate_is_drawn_once_and_separate_terms_twice() {
    // 5 % on the lift force and 5 % on the overturning moment.
    //
    // Shared (one deviate u): x = h₀ (1 + 0.05u)/(1 + 0.05u) = h₀ in every
    // sample, so the windage has no spread at all: every impact is the
    // nominal one to rounding. If the shared term drew a deviate for each
    // member, the spread would be that of the separate terms below, a
    // standard deviation of 7 % of the windage. This half of the test is
    // deterministic: no false failure, and that defect is always
    // detected.
    //
    // Separate (deviates u₁, u₂): x = h₀ (1 + 0.05u₁)/(1 + 0.05u₂) and
    // z = windage(x). The exact mean, variance and fourth central moment
    // are from a two-dimensional quadrature (composite Simpson, step 0.05;
    // the integrand is analytic and Gaussian-damped, and the result is
    // checked here against step 0.1 to 10⁻⁹; 1 + 0.05u₂ ≥ 0.57 over the
    // range). The sample variance of n = 2000 windages is accepted within
    // 5.5 standard errors e = √((μ₄ − σ⁴)/n)/σ² (`check_moments`).
    //
    // False failure. This parent is not normal (a ratio of two normal
    // variables: skewness 0.216, kurtosis 3.110, standardised sixth
    // central moment 17.20, all from the quadrature and asserted below),
    // so the figure of `check_moments` does not apply as it stands. The
    // sample variance is, to the order 1/n = 5e-4 of itself, the mean of
    // the n values Y = (z − μ)²/σ², which have the variance κ − 1 = 2.110
    // and the third central moment m₆ − 3κ + 2 = 9.873: its skewness is
    // 9.873/(2.110^1.5 √2000) = 0.07205 (a normal parent gives √(8/n) =
    // 0.0632). A χ² variable with ν degrees of freedom has the skewness
    // √(8/ν); the one matched in skewness, ν = 8/0.07205² = 1540.9
    // (rounded down to 1540, the more skewed side), puts 1.1 × 10⁻⁷ outside ±5.5 of its standard deviations
    // (computed below by quadrature; nearly all of it above). The mean
    // has the skewness 0.216/√2000 = 0.0048 and 3.8 × 10⁻⁸ outside its
    // band (the same matching gives 2.2 × 10⁻⁸ above and 1.7 × 10⁻⁸
    // below). Together about 1.5 × 10⁻⁷. That is an approximation matched
    // in three moments, not a bound; the claim made is that the false
    // failure probability is below 10⁻⁶, which leaves a factor of six for
    // the error of the approximation.
    //
    // Power. With e = 0.032 the band is ±17.9 %, and a
    // defect of the variance by the factor 1 + δ is detected with
    // probability 0.999 for |δ| ≥ 5.5 e + 3.09 (1 + δ) e, that is for
    // δ ≥ 8.59 e/(1 − 3.09 e) = 0.31 or δ ≤ −8.59 e/(1 + 3.09 e) = −0.25
    // (asserted below as 0.32 and 0.26, e being known here to two
    // figures). The defects this is for are far larger: the two terms
    // sharing one deviate (variance 0, δ = −1), one of the two not applied
    // (δ = −0.5), or a deviate applied twice (δ = +1 or more).
    let r = 300.0;
    let shot = classical();
    let lift = (
        CoefficientKind::LiftForce,
        CoefficientUncertainty::relative(0.05),
    );
    let overturning = (
        CoefficientKind::OverturningMoment,
        CoefficientUncertainty::relative(0.05),
    );
    let shared = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(
            CoefficientUncertainties::new().with_shared(&[lift.clone(), overturning.clone()]),
        );
    let nominal = shared.nominal_impact().unwrap().windage.meters();
    let mc = monte_carlo(&shared, 200, 304).unwrap();
    let spread = mc
        .impacts
        .iter()
        .map(|i| (i.windage.meters() / nominal - 1.0).abs())
        .fold(0.0, f64::max);
    eprintln!("power (iii): shared, largest relative departure {spread:e}");
    assert!(spread <= 1e-12);
    assert!(mc.windage_standard_deviation().meters() <= 1e-12 * nominal);

    let separate = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(
            CoefficientUncertainties::new()
                .with(lift.0, lift.1)
                .with(overturning.0, overturning.1),
        );
    let h = h0(LIFT, OVERTURNING);
    let z = |u1: f64, u2: f64| windage(h * (1.0 + 0.05 * u1) / (1.0 + 0.05 * u2), r);
    let exact = normal_moments_2d(&z, 340);
    let coarse = normal_moments_2d(&z, 170);
    assert!((coarse.0 / exact.0 - 1.0).abs() <= 1e-9);
    assert!((coarse.1 / exact.1 - 1.0).abs() <= 1e-9);
    assert!((coarse.2 / exact.2 - 1.0).abs() <= 1e-9);
    // The spread the shared term must not have: 7 % of the windage.
    let relative = exact.1.sqrt() / exact.0;
    assert!((relative - 0.0709).abs() <= 1e-3, "{relative}");
    let n = 2000;
    let e = ((exact.2 - exact.1 * exact.1) / n as f64).sqrt() / exact.1;
    assert!((e - 0.032).abs() <= 1e-3, "{e}");
    eprintln!("power (iii): e = {e:.5}");
    // The moments of the false-failure figure above.
    let phi = |u: f64| (-0.5 * u * u).exp() / (2.0 * PI).sqrt();
    let central = |power: i32| {
        simpson_fixed(
            &|v| {
                phi(v)
                    * simpson_fixed(
                        &|u| (z(u, v) - exact.0).powi(power) * phi(u),
                        -8.5,
                        8.5,
                        340,
                    )
            },
            -8.5,
            8.5,
            340,
        )
    };
    let sd = exact.1.sqrt();
    let skewness = central(3) / sd.powi(3);
    let kurtosis = exact.2 / (exact.1 * exact.1);
    let sixth = central(6) / sd.powi(6);
    assert!((skewness - 0.216).abs() <= 1e-3, "{skewness}");
    assert!((kurtosis - 3.110).abs() <= 1e-3, "{kurtosis}");
    assert!((sixth - 17.20).abs() <= 1e-2, "{sixth}");
    let skewness_of_variance =
        (sixth - 3.0 * kurtosis + 2.0) / ((kurtosis - 1.0).powf(1.5) * (n as f64).sqrt());
    assert!((skewness_of_variance - 0.0720).abs() <= 1e-4);
    let nu = (8.0 / (skewness_of_variance * skewness_of_variance)).floor();
    assert_eq!(nu, 1540.0);
    let half_band = 5.5 * (2.0 * nu).sqrt();
    let outside = chi_square_outside(nu as u32, nu - half_band, nu + half_band);
    eprintln!("power (iii): matched chi-square, {nu} degrees of freedom, outside {outside:.3e}");
    assert!(outside > 1.0e-7 && outside < 1.2e-7, "{outside}");
    assert!(0.32 >= 5.5 * e + 3.09 * 1.32 * e && 0.26 >= 5.5 * e + 3.09 * 0.74 * e);
    let started = std::time::Instant::now();
    let mc = monte_carlo(&separate, n, 305).unwrap();
    let (mean, var) = windage_statistics(&mc);
    check_moments("power (iii): separate terms", mean, var, exact, n);
    eprintln!("power (iii): {:.1} s", started.elapsed().as_secs_f64());
}

// ---------------------------------------------------------------------
// A point without a derivative.
// ---------------------------------------------------------------------

#[test]
fn a_kink_of_the_cubic_interpolation_shows_in_the_difference_check() {
    // The shape-preserving cubic interpolation takes its slope at a node
    // from the secants on its two sides: their weighted harmonic mean when
    // they agree in sign, zero when they do not (the library's documented
    // rule: the slope formula of Fritsch and Butland, 1984, which meets
    // the monotonicity condition of Fritsch and Carlson, 1980). The lift table here has two equal
    // neighbouring nodes, at Mach 1.8 and 2.0, so the secant between them
    // is zero at the centre. Raising the node at Mach 2.0 makes that
    // secant positive, like the next one: the slope at Mach 2.0 is then a
    // harmonic mean, proportional to the small secant, hence to the
    // change of the node. Lowering it makes the secant negative: the
    // slope stays zero. Between Mach 2.0 and 2.7, where the flight is
    // (Mach 2.35, constant without drag), the interpolated C_Lα therefore
    // responds to the node with two different one-sided slopes: it is
    // continuous in the node value and not differentiable there.
    //
    // The windage is a smooth function of C_Lα at the flight Mach number,
    // so it inherits the kink. With one-sided derivatives s₊ and s₋, a
    // central difference gives (s₊ + s₋)/2, and the second difference of
    // the same three impacts gives |s₊ − s₋|/2: the module's difference
    // check is then of the size of the value itself and not, as at a
    // smooth point, (h/2)|y″|σ² with h = 10⁻³: 5 × 10⁻⁴ of the second-order
    // variation |y″|σ².
    //
    // Expected values: the three impacts are computed here directly, from
    // tables built with the node at Mach 2.0 changed by hand by
    // ±10⁻³ × 0.05 (the module's documented step of 10⁻³ standard
    // deviations of the deviate, times the profile), and the documented
    // formulas σ(y₊ − y₋)/(x₊ − x₋) and σ|y₊ − 2y₀ + y₋|/(x₊ − x₋) with
    // σ = 1 and x₊ − x₋ = 2 × 10⁻³.
    let r = 300.0;
    let nodes = [(0.0, 1.6), (1.8, 2.0), (2.0, 2.0), (2.7, 2.6), (5.0, 3.0)];
    let shot_with = |nodes: &[(f64, f64)], interpolation| {
        let lift = CoefficientTable::with_interpolation(nodes, interpolation).unwrap();
        test_shot(test_spin().with_lift_force(lift), YawOfRepose::Classical)
    };
    let direct = |change: f64, interpolation| {
        let mut changed = nodes;
        changed[2].1 += change;
        shot_with(&changed, interpolation)
            .trajectory(&[Length::from_meters(r)])
            .unwrap()[0]
            .windage
            .meters()
    };
    let knots: Vec<(f64, f64)> = nodes.iter().map(|&(mach, _)| (mach, 0.05)).collect();
    let row = |interpolation| {
        let shot = shot_with(&nodes, interpolation);
        let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
            .with_coefficient_uncertainties(CoefficientUncertainties::new().with(
                CoefficientKind::LiftForce,
                CoefficientUncertainty::absolute_profile(
                    MachProfile::knots(&knots),
                    MachCorrelation::Independent,
                ),
            ));
        let s = analysis.sensitivities().unwrap();
        assert_eq!(s.len(), 5);
        assert_eq!(
            s[2].input,
            Input::CoefficientTerm {
                term: 0,
                knot: Some(2)
            }
        );
        (
            s[2].windage_per_standard_deviation.meters(),
            s[2].windage_difference_check.meters(),
        )
    };
    let step = 1e-3 * 0.05;
    let expected = |interpolation| {
        let (plus, centre, minus) = (
            direct(step, interpolation),
            direct(0.0, interpolation),
            direct(-step, interpolation),
        );
        (
            (plus - minus) / 2e-3,
            (plus - 2.0 * centre + minus).abs() / 2e-3,
            (plus - centre) / (centre - minus),
        )
    };

    let (value, check) = row(Interpolation::MonotoneCubic);
    let (expected_value, expected_check, one_sided_ratio) = expected(Interpolation::MonotoneCubic);
    eprintln!(
        "kink: value {value:e} vs {expected_value:e}, check {check:e} vs {expected_check:e}; \
         check/value {:.3}; one-sided slopes in the ratio {one_sided_ratio:.3}",
        check / value.abs()
    );
    assert!((value / expected_value - 1.0).abs() <= 1e-9);
    assert!((check / expected_check - 1.0).abs() <= 1e-6);
    // The two one-sided slopes differ by more than a factor of two, and
    // the check reports it: at least a fifth of the value. (With the
    // harmonic mean weighted by the two intervals, 0.2 and 0.7 wide, the
    // slope at Mach 2.0 is near 3 (0.2 + 0.7)/(2 × 0.7 + 0.2) = 1.69 times
    // the small secant, the Hermite basis function of that slope at the
    // middle of the interval is 0.7/8, and the secant is the change over
    // 0.2: an added response of 1.69 × 0.0875/0.2 = 0.74 beside the 0.5
    // of the node itself, so s₊/s₋ is near 2.5 and the check near 0.4 of
    // the value. Only the looser statements are asserted.)
    assert!(one_sided_ratio > 2.0);
    assert!(check >= 0.2 * value.abs());

    // The same table with linear interpolation has no kink: the check is
    // then the usual small number.
    let (value, check) = row(Interpolation::Linear);
    let (expected_value, _, one_sided_ratio) = expected(Interpolation::Linear);
    eprintln!(
        "no kink (linear): check/value {:.2e}, one-sided ratio {one_sided_ratio:.6}",
        check / value.abs()
    );
    assert!((value / expected_value - 1.0).abs() <= 1e-9);
    assert!((one_sided_ratio - 1.0).abs() <= 1e-3);
    assert!(check <= 1e-3 * value.abs());
}

/// The shape-preserving cubic of a four-node table in its first interval,
/// written here from the published rule (the library's documentation of
/// its monotone-cubic interpolation, after Fritsch and Butland, 1984, and
/// Fritsch and Carlson, 1980) and not taken from the library:
///
/// - secants δᵢ = (yᵢ₊₁ − yᵢ)/hᵢ with hᵢ = xᵢ₊₁ − xᵢ;
/// - end slope: that of the parabola through the first three nodes,
///   d₀ = ((2h₀ + h₁) δ₀ − h₀ δ₁)/(h₀ + h₁); zero if its sign differs
///   from δ₀'s (or either is zero); limited to 3δ₀ if δ₀ and δ₁ differ in
///   sign and |d₀| > 3|δ₀|;
/// - interior slope at the second node: zero if δ₀ δ₁ ≤ 0, otherwise the
///   weighted harmonic mean (w₁ + w₂)/(w₁/δ₀ + w₂/δ₁) with w₁ = 2h₁ + h₀
///   and w₂ = h₁ + 2h₀;
/// - the cubic Hermite polynomial on [x₀, x₁] with those two slopes.
fn first_interval_of_the_monotone_cubic(nodes: &[(f64, f64); 4], x: f64) -> f64 {
    let (h0, h1) = (nodes[1].0 - nodes[0].0, nodes[2].0 - nodes[1].0);
    let (s0, s1) = (
        (nodes[1].1 - nodes[0].1) / h0,
        (nodes[2].1 - nodes[1].1) / h1,
    );
    let mut d0 = ((2.0 * h0 + h1) * s0 - h0 * s1) / (h0 + h1);
    if d0 * s0 <= 0.0 {
        d0 = 0.0;
    } else if s0 * s1 < 0.0 && d0.abs() > 3.0 * s0.abs() {
        d0 = 3.0 * s0;
    }
    let d1 = if s0 * s1 <= 0.0 {
        0.0
    } else {
        let (w1, w2) = (2.0 * h1 + h0, h1 + 2.0 * h0);
        (w1 + w2) / (w1 / s0 + w2 / s1)
    };
    let t = (x - nodes[0].0) / h0;
    assert!((0.0..=1.0).contains(&t));
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * nodes[0].1
        + (t3 - 2.0 * t2 + t) * h0 * d0
        + (-2.0 * t3 + 3.0 * t2) * nodes[1].1
        + (t3 - t2) * h0 * d1
}

#[test]
fn a_kink_of_an_end_slope_shows_without_equal_nodes() {
    // A lift table of four distinct, increasing nodes,
    // (0, 2), (4, 2.25), (8, 3), (12, 3.25): secants δ₀ = 1/16 and
    // δ₁ = 3/16, all widths 4. The end slope of the shape-preserving cubic
    // is that of the parabola through the first three nodes,
    // ((2h₀ + h₁) δ₀ − h₀ δ₁)/(h₀ + h₁) = (12/16 − 12/16)/8 = 0 here, and it
    // is set to zero when its sign differs from δ₀'s. Lowering the third
    // node by Δ lowers δ₁ and gives the slope +Δ/8; raising it would give
    // −Δ/8, which is replaced by zero. The flight is in the first
    // interval (Mach 2.35, constant without drag), where the curve also
    // depends on the third node through the slope at the second node
    // (the harmonic mean 2 δ₀ δ₁/(δ₀ + δ₁) for equal widths, whose
    // derivative in the node is (1/4) × 2 (δ₀/(δ₀ + δ₁))² = 1/32). With
    // the Hermite basis functions t(1 − t)² and −t²(1 − t) of the two
    // slopes, times the width 4, at t = 2.351/4 = 0.588 (0.0999 and
    // −0.1424): the derivative of C_Lα in the third node is
    // 4 × (0.0999 × (−1/8) − 0.1424/32) = −0.0677 below and
    // 4 × (−0.1424/32) = −0.0178 above, a ratio of 3.8. (At t = 1/2 the
    // two are −5/64 and −1/64.) No two nodes are equal.
    //
    // Expected values: C_Lα at the flight Mach number from the function
    // above, for the third node at 3 and at 3 ± 10⁻³ (the module's step
    // of 10⁻³ standard deviations of the deviate times the profile, 1
    // here: the profile only sets the step, and is not meant as a
    // plausible uncertainty); the windage from the closed form of the
    // file header, [x/(1 + x²)] D with x proportional to C_Lα; and the
    // documented formulas σ(y₊ − y₋)/(x₊ − x₋) and
    // σ|y₊ − 2y₀ + y₋|/(x₊ − x₋) with σ = 1 and x₊ − x₋ = 2 × 10⁻³.
    //
    // Error budget, relative to the value: the closed form, (g R/V²)² =
    // 2.1e-5 at 300 m; integration error ε in impacts 3.4e-7 m apart
    // (C_Lα changes by (0.0677 + 0.0178) × 10⁻³ = 8.6e-5 between the outer
    // two, and the windage by h₀ D/2 = 0.01166 × 0.6895/2 = 4.02e-3 m per
    // unit of C_Lα, the table value of the header's h₀ being 2), 2ε/3.4e-7
    // in the value and 4ε/3.4e-7 in the check, 5.9e-6 and 1.2e-5 for
    // ε = 1e-12 m. Together below 3.3e-5; asserted at 5e-5.
    let r = 300.0;
    let nodes = [(0.0, 2.0), (4.0, 2.25), (8.0, 3.0), (12.0, 3.25)];
    let a0 = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap()
        .speed_of_sound
        .meters_per_second();
    let mach = V / a0;
    assert!(mach > 2.3 && mach < 2.4);
    let impact = |change: f64| {
        let mut changed = nodes;
        changed[2].1 += change;
        windage(
            h0(
                first_interval_of_the_monotone_cubic(&changed, mach),
                OVERTURNING,
            ),
            r,
        )
    };
    let step = 1e-3;
    let (plus, centre, minus) = (impact(step), impact(0.0), impact(-step));
    let expected_value = (plus - minus) / 2e-3;
    let expected_check = (plus - 2.0 * centre + minus).abs() / 2e-3;
    let one_sided_ratio = (centre - minus) / (plus - centre);
    // The figures of the comment, from the same evaluation.
    assert!((plus - minus).abs() > 3.3e-7 && (plus - minus).abs() < 3.6e-7);
    assert!((one_sided_ratio - 3.8).abs() <= 0.05, "{one_sided_ratio}");

    let lift = CoefficientTable::with_interpolation(&nodes, Interpolation::MonotoneCubic).unwrap();
    let shot = test_shot(test_spin().with_lift_force(lift), YawOfRepose::Classical);
    let knots: Vec<(f64, f64)> = nodes.iter().map(|&(mach, _)| (mach, 1.0)).collect();
    let analysis = UncertaintyAnalysis::new(&shot, target(r), UncertainInputs::new())
        .with_coefficient_uncertainties(CoefficientUncertainties::new().with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::absolute_profile(
                MachProfile::knots(&knots),
                MachCorrelation::Independent,
            ),
        ));
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 4);
    assert_eq!(
        s[2].input,
        Input::CoefficientTerm {
            term: 0,
            knot: Some(2)
        }
    );
    let value = s[2].windage_per_standard_deviation.meters();
    let check = s[2].windage_difference_check.meters();
    eprintln!(
        "end kink: value {value:e} vs {expected_value:e} (rel {:.2e}), check {check:e} vs \
         {expected_check:e} (difference {:.2e} of the value); check/value {:.3}; one-sided \
         slopes in the ratio {one_sided_ratio:.3}",
        value / expected_value - 1.0,
        (check - expected_check) / value.abs(),
        check / value.abs()
    );
    assert!(expected_value < 0.0);
    assert!((value / expected_value - 1.0).abs() <= 5e-5);
    assert!((check - expected_check).abs() <= 5e-5 * value.abs());
    // (3.8 − 1)/(3.8 + 1) = 0.58 of the value: no single derivative.
    assert!(check >= 0.5 * value.abs());
}

// ---------------------------------------------------------------------
// Serialization.
// ---------------------------------------------------------------------

#[cfg(feature = "serde")]
#[test]
fn coefficient_uncertainties_serialize_and_validate_on_deserialization() {
    let terms = CoefficientUncertainties::new()
        .with_shared(&[
            (
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative(0.05),
            ),
            (
                CoefficientKind::OverturningMoment,
                CoefficientUncertainty::relative(-0.05),
            ),
        ])
        .with(
            CoefficientKind::MagnusMoment,
            CoefficientUncertainty::absolute_profile(
                MachProfile::knots(&[(0.0, 0.2), (1.1, 0.15), (3.0, 0.1)]),
                MachCorrelation::Independent,
            ),
        )
        .with(
            CoefficientKind::SpinDamping,
            CoefficientUncertainty::relative(0.1).with_deviate(Deviate::Uniform {
                low: 0.0,
                high: 1.0,
            }),
        );
    let json = serde_json::to_string(&terms).unwrap();
    let back: CoefficientUncertainties = serde_json::from_str(&json).unwrap();
    assert_eq!(back, terms);
    // The form, written out: one valid uncertainty of each kind.
    let uncertainty = |profile: &str, across: &str, deviate: &str| {
        format!(
            r#"{{"scale":"Relative","profile":{profile},"across_mach":"{across}","deviate":{deviate}}}"#
        )
    };
    let parse = |text: &str| serde_json::from_str::<CoefficientUncertainty>(text);
    let constant = parse(&uncertainty(r#"{"Constant":0.05}"#, "Full", r#""Normal""#)).unwrap();
    assert_eq!(constant, CoefficientUncertainty::relative(0.05));
    let knots = r#"{"Knots":[[0.0,0.1],[3.0,0.2]]}"#;
    assert!(parse(&uncertainty(knots, "Independent", r#""Normal""#)).is_ok());
    assert!(
        parse(&uncertainty(
            knots,
            "Full",
            r#"{"Uniform":{"low":-1.0,"high":1.0}}"#
        ))
        .is_ok()
    );

    // Refused on deserialization, by the rule an analysis would apply.
    let refused = |text: String, reason: &str| {
        let error = parse(&text).unwrap_err().to_string();
        assert!(error.contains(reason), "{text}: {error}");
    };
    let normal = r#""Normal""#;
    refused(
        uncertainty(r#"{"Constant":0.0}"#, "Full", normal),
        "a finite constant that is not zero",
    );
    refused(
        uncertainty(r#"{"Knots":[[0.0,0.1]]}"#, "Full", normal),
        "at least two knots",
    );
    refused(
        uncertainty(r#"{"Knots":[[1.0,0.1],[1.0,0.2]]}"#, "Full", normal),
        "strictly increasing",
    );
    refused(
        uncertainty(r#"{"Knots":[[-1.0,0.1],[1.0,0.2]]}"#, "Full", normal),
        "non-negative Mach numbers",
    );
    refused(
        uncertainty(r#"{"Knots":[[0.0,0.0],[1.0,0.0]]}"#, "Full", normal),
        "not all zero",
    );
    refused(
        uncertainty(r#"{"Constant":0.05}"#, "Independent", normal),
        "a profile given by knots",
    );
    refused(
        uncertainty(
            r#"{"Constant":0.05}"#,
            "Full",
            r#"{"Uniform":{"low":1.0,"high":1.0}}"#,
        ),
        "low < high",
    );
    // Finite bounds whose difference overflows (3.4e308).
    refused(
        uncertainty(
            r#"{"Constant":0.05}"#,
            "Full",
            r#"{"Uniform":{"low":-1.7e308,"high":1.7e308}}"#,
        ),
        "finite width",
    );
    // Terms: no member; a shared member independent across Mach number;
    // members with different deviates.
    let term = |members: &str| {
        serde_json::from_str::<CoefficientUncertainties>(&format!(
            r#"{{"terms":[{{"members":[{members}]}}]}}"#
        ))
    };
    let member = |kind: &str, u: &str| format!(r#"["{kind}",{u}]"#);
    let plain = uncertainty(r#"{"Constant":0.05}"#, "Full", normal);
    assert!(
        term(&format!(
            "{},{}",
            member("LiftForce", &plain),
            member("OverturningMoment", &plain)
        ))
        .is_ok()
    );
    let error = term("").unwrap_err().to_string();
    assert!(error.contains("at least one coefficient"), "{error}");
    let error = term(&format!(
        "{},{}",
        member("LiftForce", &plain),
        member(
            "OverturningMoment",
            &uncertainty(knots, "Independent", normal)
        )
    ))
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("full correlation across Mach number"),
        "{error}"
    );
    let error = term(&format!(
        "{},{}",
        member("LiftForce", &plain),
        member(
            "OverturningMoment",
            &uncertainty(
                r#"{"Constant":0.05}"#,
                "Full",
                r#"{"Uniform":{"low":0.0,"high":1.0}}"#
            )
        )
    ))
    .unwrap_err()
    .to_string();
    assert!(error.contains("the same deviate distribution"), "{error}");
    // A profile made invalid by its builder is not serialized.
    let invalid = MachProfile::constant(0.05).with_knot(1.0, 0.1);
    assert!(serde_json::to_string(&invalid).is_err());
}
