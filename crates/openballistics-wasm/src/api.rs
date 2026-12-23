// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The binding operations as plain Rust functions over the input and
//! output types. Each builds the core types, calls one core function and
//! converts the result.

use alloc::vec::Vec;

use openballistics::atmosphere::Atmosphere;
use openballistics::drag::{DragModel, Interpolation};
use openballistics::effects::aerodynamic_jump as core_jump;
use openballistics::estimation::moore72::{
    Moore72Coefficient, coefficients_at as core_moore72_at,
    estimate_coefficients as core_estimate_moore72,
};
use openballistics::estimation::spin73::estimate_coefficients as core_estimate_spin73;
use openballistics::estimation::{Profile, estimate_drag as core_estimate_drag};
use openballistics::gravity::normal_gravity as core_normal_gravity;
use openballistics::stability::{
    CenterOfGravityShift, LinearStability, linear_stability as core_linear_stability,
    normal_force_table as core_normal_force_table, shift_uncertainty as core_shift_uncertainty,
    transfer_moment_coefficient as core_transfer,
};
use openballistics::trajectory::convert_ballistic_coefficient as core_convert;
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Density, Length, Temperature, Velocity,
};

use crate::analysis::CoefficientUncertaintyValue;
use crate::error::BindingError;
use crate::input::{
    AtmosphereInput, BodyInput, CoefficientTableInput, CoefficientsInput, DragInput,
    EstimatedDragTableOptions, InterpolationInput, MillerStabilityInput, Moore72CoefficientInput,
    Moore72GeometryInput, Moore72TableOptions, MuzzleConditionsInput, MuzzleVelocityInput,
    ProfileInput, ProjectileGeometryInput, ProjectileInput, ShotInput, Spin73CoefficientInput,
    Spin73GeometryInput, Spin73TableOptions, SpinInput, StabilityParametersInput, ZeroOffsetInput,
};
use crate::output::{
    AerodynamicJumpOutput, AirOutput, DragEstimateOutput, DragTableOutput, LeadOutput,
    LinearStabilityOutput, MassPropertiesOutput, MillerEstimateOutput, MillerTwistEstimateOutput,
    Moore72EstimateOutput, Moore72NodeOutput, ProfileOutput, Spin73CoefficientTableOutput,
    Spin73EstimateOutput, TrajectoryPointOutput, ZeroSolutionOutput,
};

/// The trajectory at distances `ranges` (m) along the line of sight.
///
/// # Errors
///
/// Any error building the shot or computing the trajectory.
pub fn trajectory(
    shot: &ShotInput,
    ranges: &[f64],
) -> Result<Vec<TrajectoryPointOutput>, BindingError> {
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let table = shot.build()?.trajectory(&ranges)?;
    Ok(table.iter().map(TrajectoryPointOutput::from).collect())
}

/// The bore angles that hit `offset` at `distance` (m).
///
/// # Errors
///
/// Any error building the shot or zeroing.
pub fn zero(
    shot: &ShotInput,
    distance: f64,
    offset: ZeroOffsetInput,
) -> Result<ZeroSolutionOutput, BindingError> {
    let solution = shot
        .build()?
        .zero(Length::from_meters(distance), offset.build())?;
    Ok(solution.into())
}

/// The distances (m) at which the path crosses the line `height_offset`
/// (m) above the line of sight, up to `max_range` (m).
///
/// # Errors
///
/// Any error building the shot or finding the crossings.
pub fn zero_ranges(
    shot: &ShotInput,
    max_range: f64,
    height_offset: f64,
) -> Result<Vec<f64>, BindingError> {
    let ranges = shot.build()?.zero_ranges(
        Length::from_meters(max_range),
        Length::from_meters(height_offset),
    )?;
    Ok(ranges.iter().map(|r| r.meters()).collect())
}

/// The lead on a target at `distance` (m) crossing at `target_velocity`
/// (m/s).
///
/// # Errors
///
/// Any error building the shot or finding the lead.
pub fn lead(
    shot: &ShotInput,
    distance: f64,
    target_velocity: f64,
) -> Result<LeadOutput, BindingError> {
    let lead = shot.build()?.lead(
        Length::from_meters(distance),
        Velocity::from_meters_per_second(target_velocity),
    )?;
    Ok(lead.into())
}

/// A ballistic coefficient (kg/m²) converted between drag models at a Mach
/// number.
///
/// # Errors
///
/// Any error building the drag models or converting.
pub fn convert_ballistic_coefficient(
    value: f64,
    from: &DragInput,
    to: &DragInput,
    mach: f64,
) -> Result<f64, BindingError> {
    let converted = core_convert(
        ArealDensity::from_kilograms_per_square_meter(value),
        &from.build()?,
        &to.build()?,
        mach,
    )?;
    Ok(converted.kilograms_per_square_meter())
}

/// The drag coefficient of a drag model at a Mach number.
///
/// # Errors
///
/// Any error building the drag model or evaluating it.
pub fn drag_coefficient(drag: &DragInput, mach: f64) -> Result<f64, BindingError> {
    Ok(drag.build()?.drag_coefficient(mach)?)
}

/// The zero-yaw drag coefficient of the projectile itself at a Mach
/// number and an airspeed (m/s). See
/// `openballistics::trajectory::Projectile::own_drag_coefficient`.
///
/// # Errors
///
/// Any error building the projectile or evaluating its drag.
pub fn own_drag_coefficient(
    projectile: &ProjectileInput,
    mach: f64,
    airspeed: f64,
) -> Result<f64, BindingError> {
    Ok(projectile
        .build()?
        .own_drag_coefficient(mach, Velocity::from_meters_per_second(airspeed))?)
}

/// The air at `altitude` (m) above mean sea level.
///
/// # Errors
///
/// Any error building the atmosphere or evaluating it.
pub fn air_at(atmosphere: &AtmosphereInput, altitude: f64) -> Result<AirOutput, BindingError> {
    Ok(atmosphere
        .build()?
        .air_at(Length::from_meters(altitude))?
        .into())
}

/// WGS 84 normal gravity (m/s²) at geodetic latitude `latitude` (rad) and
/// height `ellipsoidal_height` (m) above the ellipsoid.
///
/// # Errors
///
/// Any error of the core function.
pub fn normal_gravity(latitude: f64, ellipsoidal_height: f64) -> Result<f64, BindingError> {
    Ok(core_normal_gravity(
        Angle::from_radians(latitude),
        Length::from_meters(ellipsoidal_height),
    )?
    .meters_per_second_squared())
}

/// The muzzle velocity (m/s) at propellant temperature `temperature` (K).
///
/// # Errors
///
/// Any error building the relation or evaluating it.
pub fn muzzle_velocity_at(
    relation: &MuzzleVelocityInput,
    temperature: f64,
) -> Result<f64, BindingError> {
    Ok(relation
        .build()?
        .at(Temperature::from_kelvin(temperature))?
        .meters_per_second())
}

/// The linear stability theory for spin properties in a state: density
/// (kg/m³), airspeed (m/s) and spin rate (rad/s).
///
/// # Errors
///
/// Any error building the spin properties or of the core function.
pub fn linear_stability(
    spin: &SpinInput,
    coefficients: &CoefficientsInput,
    density: f64,
    airspeed: f64,
    spin_rate: f64,
) -> Result<LinearStabilityOutput, BindingError> {
    Ok(core_linear_stability(
        &spin.build()?,
        &coefficients.build(),
        Density::from_kilograms_per_cubic_meter(density),
        Velocity::from_meters_per_second(airspeed),
        AngularVelocity::from_radians_per_second(spin_rate),
    )?
    .into())
}

/// The linear stability theory for dimensionless inputs.
///
/// # Errors
///
/// Any error of the core function.
pub fn linear_stability_from_parameters(
    parameters: &StabilityParametersInput,
) -> Result<LinearStabilityOutput, BindingError> {
    Ok(LinearStability::from_parameters(&parameters.build())?.into())
}

/// The aerodynamic jump due to the wind at the muzzle, rad.
///
/// # Errors
///
/// Any error building the spin properties or of the core function.
pub fn aerodynamic_jump(
    spin: &SpinInput,
    conditions: &MuzzleConditionsInput,
) -> Result<AerodynamicJumpOutput, BindingError> {
    Ok(core_jump(&spin.build()?, &conditions.build())?.into())
}

/// The gyroscopic stability factor at the muzzle estimated by Miller's
/// empirical rule.
///
/// # Errors
///
/// Any error building the rule or of the core function.
pub fn miller_stability_factor(
    rule: &MillerStabilityInput,
) -> Result<MillerEstimateOutput, BindingError> {
    Ok(rule.build()?.stability_factor()?.into())
}

/// The twist that Miller's empirical rule estimates for a stability
/// factor.
///
/// # Errors
///
/// Any error building the rule or of the core function.
pub fn miller_twist_for(
    rule: &MillerStabilityInput,
    stability_factor: f64,
) -> Result<MillerTwistEstimateOutput, BindingError> {
    Ok(rule.build()?.twist_for(stability_factor)?.into())
}

/// The drag coefficient estimated from projectile geometry at each Mach
/// number.
///
/// # Errors
///
/// Any error building the geometry or of the core function.
pub fn estimate_drag(
    geometry: &ProjectileGeometryInput,
    mach_numbers: &[f64],
) -> Result<DragEstimateOutput, BindingError> {
    Ok((&core_estimate_drag(&geometry.build()?, mach_numbers)?).into())
}

/// The open interval of Mach numbers, `[min, max]`, that the drag
/// estimator leaves out for a geometry.
///
/// # Errors
///
/// Any error building the geometry.
pub fn unverified_mach_band(geometry: &ProjectileGeometryInput) -> Result<[f64; 2], BindingError> {
    let (min, max) = geometry.build()?.unverified_mach_band();
    Ok([min, max])
}

/// A drag table of the estimated total drag coefficients at the given Mach
/// numbers, refusing (unless `options.interpolate_unverified_band`) points
/// on both sides of the unverified band.
///
/// # Errors
///
/// Any error building the geometry, estimating, or building the table.
pub fn estimated_drag_table(
    geometry: &ProjectileGeometryInput,
    mach_numbers: &[f64],
    options: EstimatedDragTableOptions,
) -> Result<DragTableOutput, BindingError> {
    let estimate = core_estimate_drag(&geometry.build()?, mach_numbers)?;
    let (interpolation, name) = match options.interpolation {
        InterpolationInput::MonotoneCubic => (Interpolation::MonotoneCubic, "monotoneCubic"),
        InterpolationInput::Linear => (Interpolation::Linear, "linear"),
    };
    let table = if options.interpolate_unverified_band {
        estimate.drag_table_interpolating_unverified_band(interpolation)?
    } else {
        estimate.drag_table(interpolation)?
    };
    Ok(DragTableOutput {
        kind: "table",
        points: table.points().collect(),
        interpolation: name,
    })
}

/// The mass, centre of gravity and moments of inertia of a body of
/// revolution.
///
/// # Errors
///
/// Any error building the profiles or the body.
pub fn mass_properties(body: &BodyInput) -> Result<MassPropertiesOutput, BindingError> {
    Ok((&body.build()?.mass_properties()).into())
}

/// The profile of the body a drag-estimator geometry describes.
///
/// # Errors
///
/// Any error building the geometry or the profile.
pub fn profile_from_geometry(
    geometry: &ProjectileGeometryInput,
) -> Result<ProfileOutput, BindingError> {
    ProfileOutput::try_from(&Profile::from_geometry(&geometry.build()?)?)
}

/// The radius (m) of a profile at the axial coordinate `x` (m), or `None`
/// outside the profile. At a step: the base side.
///
/// # Errors
///
/// Any error building the profile.
pub fn radius_at(profile: &ProfileInput, x: f64) -> Result<Option<f64>, BindingError> {
    Ok(profile
        .build()?
        .radius_at(Length::from_meters(x))
        .map(Length::meters))
}

/// The radius (m) of a profile at the axial coordinate `x` (m) as seen
/// from the nose side, or `None` outside the profile. At a step: the nose
/// side.
///
/// # Errors
///
/// Any error building the profile.
pub fn radius_ahead_of(profile: &ProfileInput, x: f64) -> Result<Option<f64>, BindingError> {
    Ok(profile
        .build()?
        .radius_ahead_of(Length::from_meters(x))
        .map(Length::meters))
}

/// The SPIN-73 estimate of the spin damping, Magnus and pitch damping
/// coefficients of a geometry at the method's 17 Mach numbers.
///
/// # Errors
///
/// Any error building the geometry.
pub fn estimate_spin73(
    geometry: &Spin73GeometryInput,
) -> Result<Spin73EstimateOutput, BindingError> {
    Ok((&core_estimate_spin73(&geometry.build()?)).into())
}

/// A coefficient table of one SPIN-73 coefficient: over all 17 Mach
/// numbers, or over those inside `options.mach_range`.
///
/// # Errors
///
/// Any error building the geometry or the table.
pub fn spin73_coefficient_table(
    geometry: &Spin73GeometryInput,
    coefficient: Spin73CoefficientInput,
    options: Spin73TableOptions,
) -> Result<Spin73CoefficientTableOutput, BindingError> {
    let estimate = core_estimate_spin73(&geometry.build()?);
    let interpolation = options.interpolation.build();
    let table = match options.mach_range {
        Some((min, max)) => {
            estimate.coefficient_table_between(coefficient.build(), min, max, interpolation)?
        }
        None => estimate.coefficient_table(coefficient.build(), interpolation)?,
    };
    Spin73CoefficientTableOutput::from_core(&table)
}

/// The Moore 1972 estimate of the normal-force slope, centre of pressure
/// and moment slopes of a geometry at the Mach numbers of its grid.
///
/// # Errors
///
/// Any error building the geometry.
pub fn estimate_moore72(
    geometry: &Moore72GeometryInput,
) -> Result<Moore72EstimateOutput, BindingError> {
    Ok((&core_estimate_moore72(&geometry.build()?)).into())
}

/// The Moore 1972 estimate at one Mach number from 0 to 1.18.
///
/// # Errors
///
/// Any error building the geometry or evaluating the estimator.
pub fn moore72_coefficients_at(
    geometry: &Moore72GeometryInput,
    mach: f64,
) -> Result<Moore72NodeOutput, BindingError> {
    Ok((&core_moore72_at(&geometry.build()?, mach)?).into())
}

/// A coefficient table of one Moore 1972 coefficient over Mach 0 to 1.18
/// (for the lift force, the part of it that the drag model covers). The
/// lift force needs `options.projectile`.
///
/// # Errors
///
/// Any error building the geometry, the drag model or the table.
pub fn moore72_coefficient_table(
    geometry: &Moore72GeometryInput,
    coefficient: Moore72CoefficientInput,
    options: &Moore72TableOptions,
) -> Result<Spin73CoefficientTableOutput, BindingError> {
    let estimate = core_estimate_moore72(&geometry.build()?);
    let interpolation = options.interpolation.build();
    let table = match coefficient.build() {
        Moore72Coefficient::OverturningMoment => {
            estimate.overturning_moment_table(interpolation)?
        }
        Moore72Coefficient::LiftForce => {
            let Some(projectile) = &options.projectile else {
                return Err(BindingError::InvalidInput(
                    "options.projectile: the lift force needs the projectile's own zero-yaw drag (C_L\u{3b1} = C_N\u{3b1} \u{2212} C_D0), which is taken from the projectile as its trajectory takes it"
                        .into(),
                ));
            };
            estimate.lift_force_table(
                &projectile.build()?,
                options.speed_of_sound.map(Velocity::from_meters_per_second),
                interpolation,
            )?
        }
        _ => return Err(BindingError::Unsupported("a new Moore 1972 coefficient")),
    };
    Spin73CoefficientTableOutput::from_core(&table)
}

/// Which coefficient tables of the shot's projectile are borrowed or
/// estimated. See `openballistics::trajectory::Shot::coefficient_origins`.
///
/// # Errors
///
/// Any error building the shot.
pub fn coefficient_origins(
    shot: &ShotInput,
) -> Result<crate::output::CoefficientOriginsOutput, BindingError> {
    Ok(crate::output::CoefficientOriginsOutput(
        shot.build()?.coefficient_origins(),
    ))
}

/// The angle of the conical boattail of a geometry, rad: negative for a
/// flare, `None` without either. See
/// `openballistics::estimation::ProjectileGeometry::boattail_angle`.
///
/// # Errors
///
/// Any error building the geometry.
pub fn boattail_angle(geometry: &ProjectileGeometryInput) -> Result<Option<f64>, BindingError> {
    Ok(geometry
        .build()?
        .boattail_angle()
        .map(|angle| angle.radians()))
}

/// The normal force coefficient table C_Nα = C_Lα + C_D from a lift force
/// table and a drag coefficient table of the same body. See
/// `openballistics::stability::normal_force_table`.
///
/// # Errors
///
/// Any error building the tables or of the core function.
pub fn normal_force_table(
    lift_force: &CoefficientTableInput,
    drag: &CoefficientTableInput,
    interpolation: InterpolationInput,
) -> Result<Spin73CoefficientTableOutput, BindingError> {
    let table =
        core_normal_force_table(&lift_force.build()?, &drag.build()?, interpolation.build())?;
    Spin73CoefficientTableOutput::from_core(&table)
}

/// A moment coefficient table transferred to a centre of gravity shifted
/// by `shift` calibres toward the tail on the same external shape. See
/// `openballistics::stability::transfer_moment_coefficient`.
///
/// # Errors
///
/// Any error building the tables or the shift, or of the core function.
pub fn transfer_moment_coefficient(
    moment: &CoefficientTableInput,
    force: &CoefficientTableInput,
    shift: f64,
    interpolation: InterpolationInput,
) -> Result<Spin73CoefficientTableOutput, BindingError> {
    let table = core_transfer(
        &moment.build()?,
        &force.build()?,
        CenterOfGravityShift::from_calibers(shift)?,
        interpolation.build(),
    )?;
    Spin73CoefficientTableOutput::from_core(&table)
}

/// The uncertainty of a transferred moment coefficient from an uncertain
/// shift of the centre of gravity (standard deviation in calibres). See
/// `openballistics::stability::shift_uncertainty`.
///
/// # Errors
///
/// Any error building the table or of the core function.
pub fn shift_uncertainty(
    force: &CoefficientTableInput,
    shift_standard_deviation: f64,
) -> Result<CoefficientUncertaintyValue, BindingError> {
    CoefficientUncertaintyValue::from_core(&core_shift_uncertainty(
        &force.build()?,
        shift_standard_deviation,
    )?)
}
