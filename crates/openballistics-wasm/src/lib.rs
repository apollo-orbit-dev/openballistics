// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! WebAssembly bindings for the `openballistics` library.
//!
//! This crate contains no physics. It converts plain JavaScript objects (in
//! SI units) to the core library's types, calls the core, and converts the
//! results and errors back. The idiomatic interface for JavaScript and
//! TypeScript users is the `openballistics` npm package, which wraps these
//! functions; they are not meant to be called directly.
//!
//! The conversions are ordinary Rust functions in [`api`], so they can be
//! used and tested without a JavaScript host.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

extern crate alloc;

pub mod analysis;
pub mod api;
pub mod error;
pub mod input;
pub mod models;
pub mod output;
#[cfg(feature = "reference-data")]
pub mod reference;
pub mod value;

use alloc::string::ToString;

use serde::Serialize;
use serde::de::DeserializeOwned;
use wasm_bindgen::JsValue;
use wasm_bindgen::prelude::wasm_bindgen;

use crate::analysis::{AnalysisInput, ConfigurationInput, TruingInput, VelocityAtInput};
use crate::error::{BindingError, ErrorObject};
use crate::input::{
    AtmosphereInput, BodyInput, CoefficientTableInput, CoefficientsInput, DragInput,
    EstimatedDragTableOptions, InterpolationInput, MillerStabilityInput, Moore72CoefficientInput,
    Moore72GeometryInput, Moore72TableOptions, MuzzleConditionsInput, MuzzleVelocityInput,
    ProfileInput, ProjectileGeometryInput, ProjectileInput, ShotInput, Spin73CoefficientInput,
    Spin73GeometryInput, Spin73TableOptions, SpinInput, StabilityParametersInput, ZeroOffsetInput,
    describe,
};
use crate::value::Value;

/// Converts a binding error to the plain object thrown to JavaScript.
fn error_to_js(error: &BindingError) -> JsValue {
    let object = ErrorObject::from(error);
    serde_wasm_bindgen::to_value(&object).unwrap_or_else(|_| JsValue::from_str(&error.to_string()))
}

/// Reads an input object. It is read first into a [`Value`] tree so that
/// every key is seen and unknown fields are rejected.
fn from_js<T: DeserializeOwned>(what: &str, value: JsValue) -> Result<T, JsValue> {
    let tree: Value =
        serde_wasm_bindgen::from_value(value).map_err(|e| error_to_js(&describe(what, &e)))?;
    T::deserialize(tree).map_err(|e| error_to_js(&describe(what, &e)))
}

/// Converts a result to JavaScript.
fn to_js<T: Serialize>(result: Result<T, BindingError>) -> Result<JsValue, JsValue> {
    let value = result.map_err(|e| error_to_js(&e))?;
    value
        .serialize(&serde_wasm_bindgen::Serializer::new().serialize_maps_as_objects(true))
        .map_err(|e| error_to_js(&describe("result", &e)))
}

/// Computes a trajectory table at the given distances (m) along the line
/// of sight. See `openballistics::trajectory::Shot::trajectory`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = trajectory)]
pub fn trajectory_js(shot: JsValue, ranges: JsValue) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let ranges: alloc::vec::Vec<f64> = from_js("ranges", ranges)?;
    to_js(api::trajectory(&shot, &ranges))
}

/// Solves for the bore angles that hit `offset` at `distance` (m). See
/// `openballistics::trajectory::Shot::zero`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = zero)]
pub fn zero_js(shot: JsValue, distance: f64, offset: JsValue) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let offset: Option<ZeroOffsetInput> = from_js("offset", offset)?;
    to_js(api::zero(&shot, distance, offset.unwrap_or_default()))
}

/// Finds where the path crosses the line `height_offset` (m) above the
/// line of sight, up to `max_range` (m). See
/// `openballistics::trajectory::Shot::zero_ranges`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = zeroRanges)]
pub fn zero_ranges_js(
    shot: JsValue,
    max_range: f64,
    height_offset: f64,
) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    to_js(api::zero_ranges(&shot, max_range, height_offset))
}

/// Finds the lead on a target at `distance` (m) crossing at
/// `target_velocity` (m/s). See `openballistics::trajectory::Shot::lead`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = lead)]
pub fn lead_js(shot: JsValue, distance: f64, target_velocity: f64) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    to_js(api::lead(&shot, distance, target_velocity))
}

/// Converts a ballistic coefficient (kg/m²) between drag models at a Mach
/// number. See `openballistics::trajectory::convert_ballistic_coefficient`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = convertBallisticCoefficient)]
pub fn convert_ballistic_coefficient_js(
    value: f64,
    from: JsValue,
    to: JsValue,
    mach: f64,
) -> Result<JsValue, JsValue> {
    let from: DragInput = from_js("from", from)?;
    let to: DragInput = from_js("to", to)?;
    to_js(api::convert_ballistic_coefficient(value, &from, &to, mach))
}

/// The drag coefficient of a drag model at a Mach number.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = dragCoefficient)]
pub fn drag_coefficient_js(drag: JsValue, mach: f64) -> Result<JsValue, JsValue> {
    let drag: DragInput = from_js("drag", drag)?;
    to_js(api::drag_coefficient(&drag, mach))
}

/// The zero-yaw drag coefficient of a projectile itself at a Mach number
/// and an airspeed (m/s). See
/// `openballistics::trajectory::Projectile::own_drag_coefficient`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = ownDragCoefficient)]
pub fn own_drag_coefficient_js(
    projectile: JsValue,
    mach: f64,
    airspeed: f64,
) -> Result<JsValue, JsValue> {
    let projectile: ProjectileInput = from_js("projectile", projectile)?;
    to_js(api::own_drag_coefficient(&projectile, mach, airspeed))
}

/// The air at an altitude (m) above mean sea level.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = airAt)]
pub fn air_at_js(atmosphere: JsValue, altitude: f64) -> Result<JsValue, JsValue> {
    let atmosphere: AtmosphereInput = from_js("atmosphere", atmosphere)?;
    to_js(api::air_at(&atmosphere, altitude))
}

/// WGS 84 normal gravity (m/s²) at a geodetic latitude (rad) and a height
/// (m) above the ellipsoid. See `openballistics::gravity::normal_gravity`.
///
/// # Errors
///
/// Throws an error object for any core error.
#[wasm_bindgen(js_name = normalGravity)]
pub fn normal_gravity_js(latitude: f64, ellipsoidal_height: f64) -> Result<JsValue, JsValue> {
    to_js(api::normal_gravity(latitude, ellipsoidal_height))
}

/// The drag coefficient estimated from projectile geometry at the given
/// Mach numbers. See `openballistics::estimation::estimate_drag`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimateDrag)]
pub fn estimate_drag_js(geometry: JsValue, mach_numbers: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    let mach_numbers: alloc::vec::Vec<f64> = from_js("machNumbers", mach_numbers)?;
    to_js(api::estimate_drag(&geometry, &mach_numbers))
}

/// The open interval of Mach numbers `[min, max]` the drag estimator
/// leaves out for a geometry. See
/// `openballistics::estimation::ProjectileGeometry::unverified_mach_band`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = unverifiedMachBand)]
pub fn unverified_mach_band_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    to_js(api::unverified_mach_band(&geometry))
}

/// A drag table (a `table` drag model object) of the estimated total drag
/// coefficients. See `openballistics::estimation::DragEstimate::drag_table`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimatedDragTable)]
pub fn estimated_drag_table_js(
    geometry: JsValue,
    mach_numbers: JsValue,
    options: JsValue,
) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    let mach_numbers: alloc::vec::Vec<f64> = from_js("machNumbers", mach_numbers)?;
    let options: EstimatedDragTableOptions = if options.is_undefined() || options.is_null() {
        EstimatedDragTableOptions::default()
    } else {
        from_js("options", options)?
    };
    to_js(api::estimated_drag_table(&geometry, &mach_numbers, options))
}

/// The SPIN-73 estimate of the spin damping, Magnus and pitch damping
/// coefficients of a geometry. See
/// `openballistics::estimation::spin73::estimate_coefficients`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimateSpin73)]
pub fn estimate_spin73_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: Spin73GeometryInput = from_js("geometry", geometry)?;
    // A coefficient that is not provided is `null`, not a missing field.
    api::estimate_spin73(&geometry)
        .map_err(|e| error_to_js(&e))?
        .serialize(
            &serde_wasm_bindgen::Serializer::new()
                .serialize_maps_as_objects(true)
                .serialize_missing_as_null(true),
        )
        .map_err(|e| error_to_js(&describe("result", &e)))
}

/// A coefficient table (a coefficient table input object) of one SPIN-73
/// coefficient. See
/// `openballistics::estimation::spin73::Spin73Estimate::coefficient_table`
/// and `coefficient_table_between`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = spin73CoefficientTable)]
pub fn spin73_coefficient_table_js(
    geometry: JsValue,
    coefficient: JsValue,
    options: JsValue,
) -> Result<JsValue, JsValue> {
    let geometry: Spin73GeometryInput = from_js("geometry", geometry)?;
    let coefficient: Spin73CoefficientInput = from_js("coefficient", coefficient)?;
    let options: Spin73TableOptions = if options.is_undefined() || options.is_null() {
        Spin73TableOptions::default()
    } else {
        from_js("options", options)?
    };
    to_js(api::spin73_coefficient_table(
        &geometry,
        coefficient,
        options,
    ))
}

/// The Moore 1972 estimate of the normal-force slope, centre of pressure
/// and moment slopes of a geometry below Mach 1.2. See
/// `openballistics::estimation::moore72::estimate_coefficients`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimateMoore72)]
pub fn estimate_moore72_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: Moore72GeometryInput = from_js("geometry", geometry)?;
    // A meplat diameter that is not stated is `null`, not a missing field.
    api::estimate_moore72(&geometry)
        .map_err(|e| error_to_js(&e))?
        .serialize(
            &serde_wasm_bindgen::Serializer::new()
                .serialize_maps_as_objects(true)
                .serialize_missing_as_null(true),
        )
        .map_err(|e| error_to_js(&describe("result", &e)))
}

/// The Moore 1972 estimate at one Mach number. See
/// `openballistics::estimation::moore72::coefficients_at`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = moore72CoefficientsAt)]
pub fn moore72_coefficients_at_js(geometry: JsValue, mach: f64) -> Result<JsValue, JsValue> {
    let geometry: Moore72GeometryInput = from_js("geometry", geometry)?;
    to_js(api::moore72_coefficients_at(&geometry, mach))
}

/// A coefficient table (a coefficient table input object) of one Moore
/// 1972 coefficient. See
/// `openballistics::estimation::moore72::Moore72Estimate::lift_force_table`
/// and `overturning_moment_table`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = moore72CoefficientTable)]
pub fn moore72_coefficient_table_js(
    geometry: JsValue,
    coefficient: JsValue,
    options: JsValue,
) -> Result<JsValue, JsValue> {
    let geometry: Moore72GeometryInput = from_js("geometry", geometry)?;
    let coefficient: Moore72CoefficientInput = from_js("coefficient", coefficient)?;
    let options: Moore72TableOptions = if options.is_undefined() || options.is_null() {
        Moore72TableOptions::default()
    } else {
        from_js("options", options)?
    };
    to_js(api::moore72_coefficient_table(
        &geometry,
        coefficient,
        &options,
    ))
}

/// The mass, centre of gravity and moments of inertia of a body of
/// revolution. See `openballistics::estimation::Body::mass_properties`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = massProperties)]
pub fn mass_properties_js(body: JsValue) -> Result<JsValue, JsValue> {
    let body: BodyInput = from_js("body", body)?;
    to_js(api::mass_properties(&body))
}

/// The profile of the body a drag-estimator geometry describes. See
/// `openballistics::estimation::Profile::from_geometry`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = profileFromGeometry)]
pub fn profile_from_geometry_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    to_js(api::profile_from_geometry(&geometry))
}

/// The radius (m) of a profile at the axial coordinate `x` (m), or
/// `undefined` outside the profile; at a step, the base side. See
/// `openballistics::estimation::Profile::radius_at`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = radiusAt)]
pub fn radius_at_js(profile: JsValue, x: f64) -> Result<JsValue, JsValue> {
    let profile: ProfileInput = from_js("profile", profile)?;
    to_js(api::radius_at(&profile, x))
}

/// The radius (m) of a profile at the axial coordinate `x` (m) as seen
/// from the nose side, or `undefined` outside the profile; at a step, the
/// nose side. See `openballistics::estimation::Profile::radius_ahead_of`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = radiusAheadOf)]
pub fn radius_ahead_of_js(profile: JsValue, x: f64) -> Result<JsValue, JsValue> {
    let profile: ProfileInput = from_js("profile", profile)?;
    to_js(api::radius_ahead_of(&profile, x))
}

/// The muzzle velocity (m/s) at a propellant temperature (K).
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = muzzleVelocityAt)]
pub fn muzzle_velocity_at_js(relation: JsValue, temperature: f64) -> Result<JsValue, JsValue> {
    let relation: MuzzleVelocityInput = from_js("relation", relation)?;
    to_js(api::muzzle_velocity_at(&relation, temperature))
}

/// The linear stability theory for spin properties in a state: density
/// (kg/m³), airspeed (m/s) and spin rate (rad/s). See
/// `openballistics::stability::linear_stability`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = linearStability)]
pub fn linear_stability_js(
    spin: JsValue,
    coefficients: JsValue,
    density: f64,
    airspeed: f64,
    spin_rate: f64,
) -> Result<JsValue, JsValue> {
    let spin: SpinInput = from_js("spin", spin)?;
    let coefficients: CoefficientsInput = from_js("coefficients", coefficients)?;
    to_js(api::linear_stability(
        &spin,
        &coefficients,
        density,
        airspeed,
        spin_rate,
    ))
}

/// The linear stability theory for dimensionless inputs. See
/// `openballistics::stability::LinearStability::from_parameters`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = linearStabilityFromParameters)]
pub fn linear_stability_from_parameters_js(parameters: JsValue) -> Result<JsValue, JsValue> {
    let parameters: StabilityParametersInput = from_js("parameters", parameters)?;
    to_js(api::linear_stability_from_parameters(&parameters))
}

/// The aerodynamic jump due to the wind at the muzzle. See
/// `openballistics::effects::aerodynamic_jump`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = aerodynamicJump)]
pub fn aerodynamic_jump_js(spin: JsValue, conditions: JsValue) -> Result<JsValue, JsValue> {
    let spin: SpinInput = from_js("spin", spin)?;
    let conditions: MuzzleConditionsInput = from_js("conditions", conditions)?;
    to_js(api::aerodynamic_jump(&spin, &conditions))
}

/// The gyroscopic stability factor at the muzzle estimated by Miller's
/// empirical rule. See
/// `openballistics::empirical::MillerStability::stability_factor`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = millerStabilityFactor)]
pub fn miller_stability_factor_js(rule: JsValue) -> Result<JsValue, JsValue> {
    let rule: MillerStabilityInput = from_js("rule", rule)?;
    to_js(api::miller_stability_factor(&rule))
}

/// The twist that Miller's empirical rule estimates for a stability
/// factor. See `openballistics::empirical::MillerStability::twist_for`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = millerTwistFor)]
pub fn miller_twist_for_js(rule: JsValue, stability_factor: f64) -> Result<JsValue, JsValue> {
    let rule: MillerStabilityInput = from_js("rule", rule)?;
    to_js(api::miller_twist_for(&rule, stability_factor))
}

/// Fits muzzle velocity, ballistic-coefficient scale, drag corrections and
/// a correction of the lift-to-moment ratio to observations. See
/// `openballistics::truing::Truing::fit`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = fitTruing)]
pub fn fit_truing_js(configurations: JsValue, settings: JsValue) -> Result<JsValue, JsValue> {
    let configurations: alloc::vec::Vec<ConfigurationInput> =
        from_js("configurations", configurations)?;
    let settings: TruingInput = from_js("settings", settings)?;
    to_js(analysis::fit_truing(&configurations, &settings))
}

/// The standard errors that the observations of the configurations would
/// give the parameters of the settings. See
/// `openballistics::truing::Truing::expected_precision`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = expectedTruingPrecision)]
pub fn expected_truing_precision_js(
    configurations: JsValue,
    settings: JsValue,
) -> Result<JsValue, JsValue> {
    let configurations: alloc::vec::Vec<ConfigurationInput> =
        from_js("configurations", configurations)?;
    let settings: TruingInput = from_js("settings", settings)?;
    to_js(analysis::expected_truing_precision(
        &configurations,
        &settings,
    ))
}

/// The table of the spin properties that carries a correction of the
/// lift-to-moment ratio, corrected by a value and marked fitted. See
/// `openballistics::truing::LiftMomentCorrection::applied_to`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = correctedCoefficientTable)]
pub fn corrected_coefficient_table_js(
    spin: JsValue,
    correction: JsValue,
    value: f64,
) -> Result<JsValue, JsValue> {
    let spin: SpinInput = from_js("spin", spin)?;
    let correction: analysis::LiftMomentCorrectionInput = from_js("correction", correction)?;
    to_js(analysis::corrected_coefficient_table(
        &spin,
        &correction,
        value,
    ))
}

/// The uncertainty of a table corrected by a fit, as terms of an
/// uncertainty analysis. See
/// `openballistics::truing::LiftMomentCorrection::uncertainty`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = truedCoefficientUncertainties)]
pub fn trued_coefficient_uncertainties_js(
    correction: JsValue,
    value: f64,
    standard_error: f64,
) -> Result<JsValue, JsValue> {
    let correction: analysis::LiftMomentCorrectionInput = from_js("correction", correction)?;
    to_js(analysis::trued_coefficient_uncertainties(
        &correction,
        value,
        standard_error,
    ))
}

/// Fits muzzle velocity and ballistic-coefficient scale to two measured
/// velocities. See
/// `openballistics::truing::ballistic_coefficient_from_velocities`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = ballisticCoefficientFromVelocities)]
pub fn ballistic_coefficient_from_velocities_js(
    shot: JsValue,
    near: JsValue,
    far: JsValue,
    uncertainty: f64,
) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let near: VelocityAtInput = from_js("near", near)?;
    let far: VelocityAtInput = from_js("far", far)?;
    to_js(analysis::ballistic_coefficient_from_velocities(
        &shot,
        near,
        far,
        uncertainty,
    ))
}

/// Monte Carlo analysis with a ChaCha20 generator seeded with `seed`. See
/// `openballistics::uncertainty::UncertaintyAnalysis::monte_carlo`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = monteCarlo)]
pub fn monte_carlo_js(
    analysis: JsValue,
    samples: f64,
    seed: f64,
    percentiles: JsValue,
) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    let percentiles: Option<alloc::vec::Vec<f64>> = from_js("percentiles", percentiles)?;
    to_js(analysis::monte_carlo(
        &input,
        samples,
        seed,
        &percentiles.unwrap_or_default(),
    ))
}

/// The sensitivity of the impact to each uncertain input. See
/// `openballistics::uncertainty::UncertaintyAnalysis::sensitivities`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = sensitivities)]
pub fn sensitivities_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::sensitivities(&input))
}

/// The linearised error budget. See
/// `openballistics::uncertainty::UncertaintyAnalysis::error_budget`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = errorBudget)]
pub fn error_budget_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::error_budget(&input))
}

/// The impact with every uncertain input at its mean. See
/// `openballistics::uncertainty::UncertaintyAnalysis::nominal_impact`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = nominalImpact)]
pub fn nominal_impact_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::nominal_impact(&input))
}

/// The standard deviation of a normal distribution from its probable
/// error. See
/// `openballistics::statistics::standard_deviation_from_probable_error`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = standardDeviationFromProbableError)]
pub fn standard_deviation_from_probable_error_js(probable_error: f64) -> Result<JsValue, JsValue> {
    to_js(analysis::standard_deviation_from_probable_error(
        probable_error,
    ))
}

/// The SPIN-73 probable errors of the pitch damping coefficient as an
/// uncertainty of its table. See
/// `openballistics::estimation::spin73::pitch_damping_uncertainty`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = spin73PitchDampingUncertainty)]
pub fn spin73_pitch_damping_uncertainty_js(across_mach: JsValue) -> Result<JsValue, JsValue> {
    let across_mach: analysis::AcrossMachValue = from_js("acrossMach", across_mach)?;
    to_js(analysis::spin73_pitch_damping_uncertainty(across_mach))
}

/// The SPIN-73 probable errors of the Magnus moment coefficient as an
/// uncertainty of its table. See
/// `openballistics::estimation::spin73::magnus_moment_uncertainty`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = spin73MagnusMomentUncertainty)]
pub fn spin73_magnus_moment_uncertainty_js(across_mach: JsValue) -> Result<JsValue, JsValue> {
    let across_mach: analysis::AcrossMachValue = from_js("acrossMach", across_mach)?;
    to_js(analysis::spin73_magnus_moment_uncertainty(across_mach))
}

/// The coefficients of a shot's projectile whose table is borrowed and
/// those whose table is estimated. See
/// `openballistics::trajectory::Shot::coefficient_origins`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = coefficientOrigins)]
pub fn coefficient_origins_js(shot: JsValue) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    to_js(api::coefficient_origins(&shot))
}

/// The angle of the conical boattail of a geometry, rad, or `undefined`
/// without a boattail or flare. See
/// `openballistics::estimation::ProjectileGeometry::boattail_angle`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = boattailAngle)]
pub fn boattail_angle_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    to_js(api::boattail_angle(&geometry))
}

/// The normal force coefficient table from a lift force table and a drag
/// coefficient table. See `openballistics::stability::normal_force_table`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = normalForceTable)]
pub fn normal_force_table_js(
    lift_force: JsValue,
    drag: JsValue,
    interpolation: JsValue,
) -> Result<JsValue, JsValue> {
    let lift_force: CoefficientTableInput = from_js("liftForce", lift_force)?;
    let drag: CoefficientTableInput = from_js("drag", drag)?;
    let interpolation: InterpolationInput = from_js("interpolation", interpolation)?;
    to_js(api::normal_force_table(&lift_force, &drag, interpolation))
}

/// A moment coefficient table transferred to a shifted centre of gravity.
/// See `openballistics::stability::transfer_moment_coefficient`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = transferMomentCoefficient)]
pub fn transfer_moment_coefficient_js(
    moment: JsValue,
    force: JsValue,
    shift: f64,
    interpolation: JsValue,
) -> Result<JsValue, JsValue> {
    let moment: CoefficientTableInput = from_js("moment", moment)?;
    let force: CoefficientTableInput = from_js("force", force)?;
    let interpolation: InterpolationInput = from_js("interpolation", interpolation)?;
    to_js(api::transfer_moment_coefficient(
        &moment,
        &force,
        shift,
        interpolation,
    ))
}

/// The uncertainty of a transferred moment coefficient from an uncertain
/// shift of the centre of gravity. See
/// `openballistics::stability::shift_uncertainty`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = shiftUncertainty)]
pub fn shift_uncertainty_js(
    force: JsValue,
    shift_standard_deviation: f64,
) -> Result<JsValue, JsValue> {
    let force: CoefficientTableInput = from_js("force", force)?;
    to_js(api::shift_uncertainty(&force, shift_standard_deviation))
}

/// The version of the core library.
#[wasm_bindgen(js_name = version)]
#[must_use]
pub fn version_js() -> alloc::string::String {
    openballistics::VERSION.to_string()
}

/// Converts a result of the reference projectile data to JavaScript, with
/// `null` for what a report does not give.
#[cfg(feature = "reference-data")]
fn reference_to_js<T: Serialize>(result: Result<T, BindingError>) -> Result<JsValue, JsValue> {
    let value = result.map_err(|e| error_to_js(&e))?;
    value
        .serialize(
            &serde_wasm_bindgen::Serializer::new()
                .serialize_maps_as_objects(true)
                .serialize_missing_as_null(true),
        )
        .map_err(|e| error_to_js(&describe("result", &e)))
}

/// The projectiles with reference data. See
/// `openballistics_data::ReferenceProjectile::all`.
///
/// # Errors
///
/// Throws an error object if a projectile has no representation here.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceProjectiles)]
pub fn reference_projectiles_js() -> Result<JsValue, JsValue> {
    reference_to_js(reference::reference_projectiles())
}

/// Everything held for one reference projectile. See
/// `openballistics_data::ReferenceProjectile`.
///
/// # Errors
///
/// Throws an error object for an unknown identifier.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceData)]
pub fn reference_data_js(id: JsValue) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    reference_to_js(reference::reference_data(&id))
}

/// The spin properties of a reference projectile for a twist, as a spin
/// input object. See
/// `openballistics_data::ReferenceProjectile::spin_properties`.
///
/// # Errors
///
/// Throws an error object for invalid input, a projectile without
/// coefficient tables or any core error.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceSpinProperties)]
pub fn reference_spin_properties_js(id: JsValue, twist: JsValue) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    let twist: crate::input::TwistInput = from_js("twist", twist)?;
    reference_to_js(reference::reference_spin_properties(&id, &twist))
}

/// The pooled within-node standard deviation of the rounds of a
/// coefficient of a reference projectile. See
/// `openballistics_data::ReferenceProjectile::repeat_shot_scatter`.
///
/// # Errors
///
/// Throws an error object for invalid input or where no node has two
/// rounds.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceRepeatShotScatter)]
pub fn reference_repeat_shot_scatter_js(
    id: JsValue,
    coefficient: JsValue,
) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    let coefficient: analysis::CoefficientName = from_js("coefficient", coefficient)?;
    reference_to_js(reference::reference_repeat_shot_scatter(&id, coefficient))
}

/// The scatter of the nodes of a coefficient of a reference projectile as
/// an uncertainty of its table. See
/// `openballistics_data::ReferenceProjectile::node_scatter_uncertainty`.
///
/// # Errors
///
/// Throws an error object for invalid input, a coefficient without a
/// table or any core error.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceNodeScatterUncertainty)]
pub fn reference_node_scatter_uncertainty_js(
    id: JsValue,
    coefficient: JsValue,
    round_standard_deviation: f64,
) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    let coefficient: analysis::CoefficientName = from_js("coefficient", coefficient)?;
    to_js(reference::reference_node_scatter_uncertainty(
        &id,
        coefficient,
        round_standard_deviation,
    ))
}

/// The dimensions of the report's sketch of a reference projectile. See
/// `openballistics_data::ReferenceProjectile::external_shape`.
///
/// # Errors
///
/// Throws an error object for an unknown identifier.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = referenceExternalShape)]
pub fn reference_external_shape_js(id: JsValue) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    reference_to_js(reference::reference_external_shape(&id))
}

/// The lift force and overturning moment coefficients of a reference
/// projectile taken over for the caller's projectile. See
/// `openballistics_data::ReferenceProjectile::borrow_for`.
///
/// # Errors
///
/// Throws an error object for invalid input, a projectile without
/// coefficient tables or any core error.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = borrowCoefficients)]
pub fn borrow_coefficients_js(id: JsValue, own: JsValue) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    let own: reference::OwnProjectileInput = from_js("own", own)?;
    reference_to_js(reference::borrow_coefficients(&id, &own))
}

/// The scatter of the reference's nodes as terms of an uncertainty
/// analysis of borrowed tables. See
/// `openballistics_data::BorrowedCoefficients::node_scatter_uncertainties`.
///
/// # Errors
///
/// Throws an error object for invalid input, a projectile without
/// coefficient tables or any core error.
#[cfg(feature = "reference-data")]
#[wasm_bindgen(js_name = borrowedNodeScatterUncertainties)]
pub fn borrowed_node_scatter_uncertainties_js(
    id: JsValue,
    own: JsValue,
    lift_round_standard_deviation: f64,
    moment_round_standard_deviation: f64,
) -> Result<JsValue, JsValue> {
    let id: alloc::string::String = from_js("id", id)?;
    let own: reference::OwnProjectileInput = from_js("own", own)?;
    to_js(reference::borrowed_node_scatter_uncertainties(
        &id,
        &own,
        lift_round_standard_deviation,
        moment_round_standard_deviation,
    ))
}
