// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Prints native results for a fixed set of scenarios as JSON.
//!
//! The tests of the JavaScript package run this program and check that the
//! WebAssembly build, called through the package, gives the same numbers.
//! The scenarios are built here directly with the Rust API; the package's
//! tests describe the same scenarios with its own input objects, so the
//! comparison also checks the conversion of every input kind.
//!
//! All values are printed in SI units (metres, seconds, radians, m/s, rad/s, J,
//! kg/m³, K, kg/m²).
//!
//! Run with `cargo run --example export_reference --features six-dof` (the
//! six-degree-of-freedom scenario is printed only with that feature, which
//! the JavaScript package always includes).

use openballistics::Error;
use openballistics::atmosphere::{
    ArmyStandardMetro, Atmosphere, Humidity, SiteAtmosphere, SiteConditions, StandardAtmosphere,
    UniformAtmosphere,
};
use openballistics::drag::{
    ConstantDrag, DragModel, DragTable, G1Drag, G2Drag, G5Drag, G6Drag, G7Drag, G8Drag,
    IngallsDrag, Interpolation, SmallSphereDrag,
};
use openballistics::effects::{EarthRotation, MuzzleConditions, aerodynamic_jump};
use openballistics::empirical::MillerStability;
use openballistics::estimation::spin73::{
    MACH_NUMBERS, MAGNUS_MOMENT_PROBABLE_ERRORS, PITCH_DAMPING_PROBABLE_ERRORS, Spin73Coefficient,
    Spin73Estimate, Spin73Geometry, Spin73ProbableError, Spin73Warning, estimate_coefficients,
};
use openballistics::estimation::spin73::{magnus_moment_uncertainty, pitch_damping_uncertainty};
use openballistics::estimation::{
    Body, BoundaryLayer, Curvature, DragEstimate, DragEstimateWarning, MassProperties, Profile,
    ProfileSegment, ProjectileGeometry, REPORT_MACH_NUMBERS, estimate_drag,
};
use openballistics::gravity::{NormalGravity, normal_gravity};
use openballistics::stability::CoefficientKind;
use openballistics::stability::{
    AerodynamicCoefficients, CenterOfGravityShift, CoefficientOrigin, CoefficientOrigins,
    CoefficientTable, EstimationMethod, LinearStability, SpinProperties, StabilityParameters,
    Twist, YawCoefficientTable, linear_stability, normal_force_table, shift_uncertainty,
    transfer_moment_coefficient,
};
use openballistics::statistics::standard_deviation_from_probable_error;
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, HeightProfileWind, Integrator, Model, MuzzleVelocity,
    Projectile, RangeSegmentedWind, Shot, TrajectoryPoint, Wind, WindModel, YawOfRepose,
    ZeroOffset, convert_ballistic_coefficient,
};
use openballistics::truing::{
    Configuration, ExpectedPrecision, LiftMomentCorrection, Observation, ObservationUncertainty,
    Parameter, ParameterEstimate, ParameterStandardError, Truing, TruingResult,
    ballistic_coefficient_from_velocities,
};
use openballistics::uncertainty::{
    CoefficientScale, CoefficientUncertainties, CoefficientUncertainty, Contribution, Deviate,
    Distribution, ErrorBudget, FailedSamples, Impact, Input, MachCorrelation, MachProfile,
    MonteCarloResult, SampleFailureKind, Sensitivity, Target, TargetShape, UncertainInputs,
    UncertaintyAnalysis,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Mass, MomentOfInertia,
    Pressure, Temperature, TemperatureSensitivity, Time, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use serde_json::{Map, Value, json};

/// An arbitrary smooth drag curve (not a published drag function), used
/// only to exercise the solver across the transonic range.
const DRAG_POINTS: [(f64, f64); 9] = [
    (0.0, 0.2),
    (0.5, 0.21),
    (0.8, 0.23),
    (0.9, 0.28),
    (1.0, 0.38),
    (1.1, 0.4),
    (1.5, 0.36),
    (2.0, 0.32),
    (3.0, 0.27),
];

fn table(interpolation: Interpolation) -> Result<DragTable, Error> {
    DragTable::with_interpolation(&DRAG_POINTS, interpolation)
}

fn points(table: &[TrajectoryPoint]) -> Value {
    Value::Array(
        table
            .iter()
            .map(|p| {
                let mut row = Map::new();
                row.insert("range".into(), json!(p.range.meters()));
                row.insert("horizontalRange".into(), json!(p.horizontal_range.meters()));
                row.insert("time".into(), json!(p.time.seconds()));
                row.insert("height".into(), json!(p.height.meters()));
                row.insert(
                    "heightAboveLineOfSight".into(),
                    json!(p.height_above_line_of_sight.meters()),
                );
                row.insert("windage".into(), json!(p.windage.meters()));
                row.insert("velocity".into(), json!(p.velocity.meters_per_second()));
                row.insert("airspeed".into(), json!(p.airspeed.meters_per_second()));
                row.insert("mach".into(), json!(p.mach));
                if let Some(e) = p.energy {
                    row.insert("energy".into(), json!(e.joules()));
                }
                if let Some(w) = p.spin_rate {
                    row.insert("spinRate".into(), json!(w.radians_per_second()));
                }
                if let Some(x) = p.gyroscopic_stability {
                    row.insert("gyroscopicStability".into(), json!(x));
                }
                if let Some(x) = p.dynamic_stability {
                    row.insert("dynamicStability".into(), json!(x));
                }
                if let Some(a) = p.yaw_of_repose {
                    row.insert("yawOfRepose".into(), json!(a.radians()));
                }
                if let Some(a) = p.yaw_of_repose_vertical {
                    row.insert("yawOfReposeVertical".into(), json!(a.radians()));
                }
                if let Some(a) = p.yaw_of_repose_horizontal {
                    row.insert("yawOfReposeHorizontal".into(), json!(a.radians()));
                }
                #[cfg(feature = "six-dof")]
                {
                    if let Some(a) = p.angle_of_attack {
                        row.insert("angleOfAttack".into(), json!(a.radians()));
                    }
                    if let Some(a) = p.angle_of_attack_vertical {
                        row.insert("angleOfAttackVertical".into(), json!(a.radians()));
                    }
                    if let Some(a) = p.angle_of_attack_horizontal {
                        row.insert("angleOfAttackHorizontal".into(), json!(a.radians()));
                    }
                    if let Some(x) = p.axis {
                        row.insert("axis".into(), json!(x));
                    }
                    if let Some(w) = p.angular_velocity {
                        row.insert(
                            "angularVelocity".into(),
                            json!(w.map(|c| c.radians_per_second())),
                        );
                    }
                    if let Some(e) = p.axis_length_error {
                        row.insert("axisLengthError".into(), json!(e));
                    }
                }
                row.insert(
                    "coefficientOrigins".into(),
                    origins_json(p.coefficient_origins),
                );
                Value::Object(row)
            })
            .collect(),
    )
}

/// The coefficients whose table is borrowed, those whose table is
/// estimated and those whose table is fitted.
fn origins_json(origins: CoefficientOrigins) -> Value {
    json!({
        "borrowed": origins.borrowed().map(coefficient_name).collect::<Vec<_>>(),
        "estimated": origins.estimated().map(coefficient_name).collect::<Vec<_>>(),
        "fitted": origins.fitted().map(coefficient_name).collect::<Vec<_>>(),
    })
}

fn meters(step: f64, count: u32) -> Vec<Length> {
    (0..=count)
        .map(|i| Length::from_meters(step * f64::from(i)))
        .collect()
}

fn yards(step: f64, count: u32) -> Vec<Length> {
    (0..=count)
        .map(|i| Length::from_yards(step * f64::from(i)))
        .collect()
}

fn trajectory<D: DragModel, A: Atmosphere, W: WindModel>(
    shot: &Shot<D, A, W>,
    ranges: &[Length],
) -> Result<Value, Error> {
    Ok(points(&shot.trajectory(ranges)?))
}

/// The rifle scenario shared by several entries: monotone-cubic table,
/// standard Army Standard Metro.
fn rifle() -> Result<Shot<DragTable, ArmyStandardMetro>, Error> {
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25))?;
    let projectile = Projectile::new(table(Interpolation::MonotoneCubic)?, bc)
        .with_mass(Mass::from_grains(150.0))?;
    Ok(Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(5.0))
    .with_sight_height(Length::from_inches(1.5)))
}

/// Arbitrary coefficient curves (not data for any real bullet), used only to
/// exercise spin decay, stability and aerodynamic jump.
fn spin_properties() -> Result<SpinProperties, Error> {
    Ok(SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_25),
        MomentOfInertia::from_pound_square_inches(0.0018),
        Twist::right_hand(Length::from_inches(11.0))?,
    )?
    .with_spin_damping(CoefficientTable::new(&[
        (0.0, -0.015),
        (1.0, -0.010),
        (3.0, -0.006),
    ])?)
    .with_overturning_moment(CoefficientTable::with_interpolation(
        &[(0.0, 3.0), (0.95, 3.45), (1.2, 3.1), (3.0, 2.5)],
        Interpolation::Linear,
    )?)
    .with_lift_force(CoefficientTable::new(&[
        (0.0, 1.7),
        (1.0, 1.4),
        (3.0, 3.0),
    ])?)
    .with_pitch_damping(CoefficientTable::new(&[
        (0.0, 1.0),
        (1.2, -3.0),
        (3.0, -8.0),
    ])?)
    .with_magnus_moment(CoefficientTable::new(&[(0.0, -2.0), (3.0, -0.3)])?))
}

/// [`spin_properties`] with the further (equally arbitrary) data of the
/// modified point-mass model.
fn modified_point_mass_properties() -> Result<SpinProperties, Error> {
    let deg = Angle::from_degrees;
    Ok(spin_properties()?
        .with_magnus_force(CoefficientTable::new(&[(0.0, 0.4), (3.0, 0.2)])?)
        .with_yaw_drag(CoefficientTable::new(&[
            (0.0, 2.9),
            (1.2, 6.5),
            (3.0, 4.0),
        ])?)
        .with_overturning_moment_yaw_term(CoefficientTable::new(&[(0.0, -4.3), (3.0, -4.4)])?)
        .with_yaw_dependent_magnus_moment(YawCoefficientTable::new(&[
            (0.0, [(deg(0.0), -2.0), (deg(5.0), 0.05), (deg(20.0), 0.05)]),
            (1.1, [(deg(0.0), -1.3), (deg(4.0), 0.05), (deg(20.0), 0.05)]),
            (3.0, [(deg(0.0), -0.3), (deg(2.0), 0.1), (deg(20.0), 0.1)]),
        ])?))
}

fn stability_json(s: &LinearStability) -> Value {
    let mut v = json!({
        "spinTerm": s.spin_term,
        "overturningTerm": s.overturning_term,
        "dampingTerm": s.damping_term,
        "magnusLiftTerm": s.magnus_lift_term,
        "gyroscopicStability": s.gyroscopic_stability,
        "dynamicStability": s.dynamic_stability,
        "fastMode": { "frequency": s.fast_mode.frequency, "damping": s.fast_mode.damping },
        "slowMode": { "frequency": s.slow_mode.frequency, "damping": s.slow_mode.damping },
        "dynamicallyStable": s.is_dynamically_stable(),
    });
    if let (Ok((f, sl)), Some(map)) = (s.approximate_modes(), v.as_object_mut()) {
        map.insert(
            "approximateFastMode".into(),
            json!({ "frequency": f.frequency, "damping": f.damping }),
        );
        map.insert(
            "approximateSlowMode".into(),
            json!({ "frequency": sl.frequency, "damping": sl.damping }),
        );
    }
    v
}

fn main() -> Result<(), Error> {
    let mut out = Map::new();
    out.insert("version".into(), json!(openballistics::VERSION));

    // Vacuum.
    let vacuum = UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_kelvin(288.15),
    )?;
    let shot = Shot::new(
        Projectile::new(
            ConstantDrag::new(0.3)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(350.0))?,
        ),
        vacuum,
        Velocity::from_meters_per_second(800.0),
    )
    .with_elevation(Angle::from_radians(0.01))
    .with_sight_height(Length::from_meters(0.05));
    out.insert("vacuum".into(), trajectory(&shot, &meters(100.0, 10))?);

    // Drag table, Army Standard Metro.
    out.insert(
        "tableMetro".into(),
        trajectory(&rifle()?, &yards(100.0, 10))?,
    );

    // Linear table, site atmosphere (relative humidity, CO₂), compass wind,
    // cant, inclined line of sight, lateral sight offset, windage angle.
    let site = SiteAtmosphere::new(
        SiteConditions::new(
            Length::from_meters(1500.0),
            Pressure::from_pascals(85_000.0),
            Temperature::from_celsius(10.0),
            Humidity::Relative(0.5),
        )
        .with_carbon_dioxide_fraction(0.00045),
    )?;
    let projectile = Projectile::new(
        table(Interpolation::Linear)?,
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?,
    )
    .with_mass(Mass::from_grams(11.0))?;
    let shot = Shot::new(projectile, site, Velocity::from_meters_per_second(850.0))
        .with_muzzle_altitude(Length::from_meters(1500.0))
        .with_wind(Wind::from_compass(
            Velocity::from_meters_per_second(5.0),
            Angle::from_degrees(45.0),
            Angle::from_degrees(10.0),
        ))
        .with_cant(Angle::from_degrees(2.0))
        .with_line_of_sight_angle(Angle::from_degrees(8.0))
        .with_lateral_sight_offset(Length::from_meters(0.01))
        .with_windage(Angle::from_radians(0.0005))
        .with_elevation(Angle::from_radians(0.004))
        .with_sight_height(Length::from_meters(0.04));
    out.insert(
        "siteWindCantInclined".into(),
        trajectory(&shot, &meters(100.0, 8))?,
    );

    // Banded ballistic coefficient, dew point, wind varying with height.
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(300.0),
        Pressure::from_hectopascals(980.0),
        Temperature::from_fahrenheit(75.0),
        Humidity::DewPoint(Temperature::from_fahrenheit(55.0)),
    ))?;
    let bc = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
        (
            Velocity::from_meters_per_second(500.0),
            ArealDensity::from_pounds_per_square_inch(0.24),
        ),
        (
            Velocity::from_meters_per_second(700.0),
            ArealDensity::from_pounds_per_square_inch(0.25),
        ),
    ])?;
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-50.0),
            Wind::new(
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(2.0),
            ),
        ),
        (
            Length::from_meters(50.0),
            Wind::from_clock(Velocity::from_miles_per_hour(10.0), 3.5),
        ),
    ])?;
    let shot = Shot::new(
        Projectile::new(table(Interpolation::MonotoneCubic)?, bc),
        site,
        Velocity::from_meters_per_second(820.0),
    )
    .with_muzzle_altitude(Length::from_meters(300.0))
    .with_wind(wind)
    .with_elevation(Angle::from_milliradians(3.0))
    .with_sight_height(Length::from_meters(0.045));
    out.insert(
        "bandedHeightProfileWind".into(),
        trajectory(&shot, &meters(100.0, 10))?,
    );

    // Density altitude, range-segmented wind.
    let site = SiteAtmosphere::from_density_altitude(
        Length::from_meters(1000.0),
        Length::from_feet(5000.0),
        Temperature::from_celsius(25.0),
    )?;
    let wind = RangeSegmentedWind::new(&[
        (
            Length::from_meters(0.0),
            Wind::from_clock(Velocity::from_meters_per_second(3.0), 9.0),
        ),
        (
            Length::from_meters(250.0),
            Wind::new(
                Velocity::from_meters_per_second(-1.0),
                Velocity::from_meters_per_second(0.5),
                Velocity::from_meters_per_second(4.0),
            ),
        ),
        (
            Length::from_meters(600.0),
            Wind::from_compass(
                Velocity::from_meters_per_second(6.0),
                Angle::from_degrees(270.0),
                Angle::from_degrees(0.0),
            ),
        ),
    ])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.28))?;
    let shot = Shot::new(
        Projectile::new(table(Interpolation::MonotoneCubic)?, bc),
        site,
        Velocity::from_meters_per_second(800.0),
    )
    .with_muzzle_altitude(Length::from_meters(1000.0))
    .with_wind(wind)
    .with_elevation(Angle::from_milliradians(4.0));
    out.insert(
        "densityAltitudeSegmentedWind".into(),
        trajectory(&shot, &meters(100.0, 9))?,
    );

    // Army Standard Metro at a site, constant drag, projectile from mass and
    // diameter, constant wind, fixed step, gravity and step limit.
    let metro = ArmyStandardMetro::at_site(
        Length::from_feet(4000.0),
        Temperature::from_fahrenheit(40.0),
        Pressure::from_inches_of_mercury(25.8),
    )?;
    let projectile = Projectile::from_mass_and_diameter(
        ConstantDrag::new(0.25)?,
        Mass::from_grains(230.0),
        Length::from_inches(0.452),
        1.1,
    )?;
    let shot = Shot::new(projectile, metro, Velocity::from_feet_per_second(860.0))
        .with_muzzle_altitude(Length::from_feet(4000.0))
        .with_wind(Wind::new(
            Velocity::from_meters_per_second(1.0),
            Velocity::from_meters_per_second(-0.2),
            Velocity::from_meters_per_second(-2.0),
        ))
        .with_integrator(Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(1e-3),
        })
        .with_gravity(Acceleration::from_meters_per_second_squared(9.80))
        .with_max_steps(100_000)
        .with_elevation(Angle::from_degrees(0.3));
    out.insert(
        "metroSiteFixedStep".into(),
        trajectory(&shot, &yards(25.0, 8))?,
    );

    // Standard atmosphere, adaptive integrator with custom tolerances.
    let shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.2))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(900.0),
    )
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-8)
            .with_position(Length::from_meters(1e-6))
            .with_velocity(Velocity::from_meters_per_second(1e-6))
            .with_spin(AngularVelocity::from_radians_per_second(1e-6)),
    ))
    .with_elevation(Angle::from_degrees(30.0));
    out.insert(
        "standardSteep".into(),
        trajectory(&shot, &meters(500.0, 6))?,
    );

    // Spin decay, stability, earth rotation and aerodynamic jump.
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(spin_properties()?);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_muzzle_altitude(Length::from_meters(400.0))
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(-1.0),
        Velocity::from_meters_per_second(0.3),
        Velocity::from_meters_per_second(4.5),
    ))
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(47.0),
        Angle::from_degrees(250.0),
    )?)
    .with_aerodynamic_jump(true)
    .with_elevation(Angle::from_milliradians(2.5))
    .with_sight_height(Length::from_inches(1.7));
    out.insert(
        "spinRotationJump".into(),
        trajectory(&shot, &meters(100.0, 10))?,
    );

    // The modified point-mass model with each yaw-of-repose formula, in a
    // wind that varies with height, with the rotation of the earth.
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(modified_point_mass_properties()?);
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-20.0),
            Wind::new(
                Velocity::from_meters_per_second(-1.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(2.0),
            ),
        ),
        (
            Length::from_meters(40.0),
            Wind::new(
                Velocity::from_meters_per_second(1.0),
                Velocity::from_meters_per_second(0.2),
                Velocity::from_meters_per_second(5.0),
            ),
        ),
    ])?;
    let mut modified = Map::new();
    for (name, yaw_of_repose) in [
        ("lieskeReiter", YawOfRepose::LieskeReiter),
        ("classical", YawOfRepose::Classical),
        ("bradley", YawOfRepose::Bradley),
    ] {
        let shot = Shot::new(
            projectile.clone(),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2650.0),
        )
        .with_wind(wind.clone())
        .with_earth_rotation(EarthRotation::new(
            Angle::from_degrees(47.0),
            Angle::from_degrees(250.0),
        )?)
        .with_elevation(Angle::from_milliradians(9.0))
        .with_model(Model::ModifiedPointMass { yaw_of_repose });
        modified.insert(name.into(), trajectory(&shot, &yards(100.0, 10))?);
    }
    out.insert("modifiedPointMass".into(), Value::Object(modified));

    // WGS 84 normal gravity along the path, with the point-mass and the
    // modified point-mass models, and the function itself.
    let gravity = NormalGravity::new(
        Angle::from_degrees(47.0),
        Length::from_meters(450.0),
        Angle::from_degrees(250.0),
    )?;
    let modified_shot = Shot::new(
        projectile.clone(),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(47.0),
        Angle::from_degrees(250.0),
    )?)
    .with_normal_gravity(gravity)
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    out.insert(
        "normalGravity".into(),
        json!({
            "pointMass": trajectory(&rifle()?.with_normal_gravity(gravity), &yards(100.0, 10))?,
            "modifiedPointMass": trajectory(&modified_shot, &yards(100.0, 10))?,
            "equator": normal_gravity(Angle::from_radians(0.0), Length::from_meters(0.0))?
                .meters_per_second_squared(),
            "site": normal_gravity(Angle::from_radians(0.8), Length::from_meters(1200.0))?
                .meters_per_second_squared(),
        }),
    );

    #[cfg(feature = "six-dof")]
    {
        use openballistics::trajectory::SixDofLaunch;
        // The modified point-mass data plus an (equally arbitrary) pitch
        // damping force, with a tip-off, an initial yaw and custom
        // tolerances.
        let rigid = Projectile::from_mass_and_diameter(
            table(Interpolation::MonotoneCubic)?,
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            1.05,
        )?
        .with_spin(
            modified_point_mass_properties()?
                .with_pitch_damping_force(CoefficientTable::new(&[(0.0, 0.5), (3.0, -0.5)])?),
        );
        let shot = Shot::new(
            rigid,
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2650.0),
        )
        .with_wind(wind.clone())
        .with_earth_rotation(EarthRotation::new(
            Angle::from_degrees(47.0),
            Angle::from_degrees(250.0),
        )?)
        .with_elevation(Angle::from_milliradians(9.0))
        .with_integrator(Integrator::AdaptiveRungeKutta4(
            AdaptiveTolerances::default()
                .with_axis(1e-9)
                .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-8)),
        ))
        .with_model(Model::SixDegreesOfFreedom(
            SixDofLaunch::default()
                .with_pitch(Angle::from_milliradians(2.0))
                .with_yaw(Angle::from_milliradians(-1.0))
                .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(10.0))
                .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(-4.0)),
        ));
        out.insert(
            "sixDegreesOfFreedom".into(),
            trajectory(&shot, &yards(100.0, 8))?,
        );
    }

    let coefficients = AerodynamicCoefficients::default()
        .with_drag(0.33)
        .with_lift_force(2.7)
        .with_overturning_moment(2.6)
        .with_pitch_damping(-8.0)
        .with_magnus_moment(-0.2);
    let state = linear_stability(
        &spin_properties()?,
        &coefficients,
        Density::from_kilograms_per_cubic_meter(1.2),
        Velocity::from_meters_per_second(780.0),
        AngularVelocity::from_radians_per_second(17_000.0),
    )?;
    let parameters = LinearStability::from_parameters(
        &StabilityParameters::default()
            .with_density_factor(2.1e-5)
            .with_axial_inertia_factor(9.2)
            .with_transverse_inertia_factor(1.24)
            .with_spin_ratio(0.05)
            .with_coefficients(coefficients),
    )?;
    out.insert(
        "linearStability".into(),
        json!({ "state": stability_json(&state), "unstable": stability_json(&parameters) }),
    );
    let jump = aerodynamic_jump(
        &spin_properties()?,
        &MuzzleConditions::new(
            Velocity::from_meters_per_second(800.0),
            2.3,
            Density::from_kilograms_per_cubic_meter(1.2),
        )
        .with_crosswind(Velocity::from_meters_per_second(4.0))
        .with_vertical_wind(Velocity::from_meters_per_second(-1.5)),
    )?;
    out.insert(
        "aerodynamicJump".into(),
        json!({ "vertical": jump.vertical.radians(), "horizontal": jump.horizontal.radians() }),
    );

    // Drag estimates from geometry: the 155 mm shell of the estimator's
    // report at its 24 Mach numbers, and a blunt flared body (which draws a
    // warning) at Mach numbers outside its unverified band.
    let shell = ProjectileGeometry::new(
        Length::from_millimeters(155.0),
        5.65,
        3.01,
        0.5,
        BoundaryLayer::TurbulentTurbulent,
    )?
    .with_boattail(0.58, 0.848)?
    .with_meplat_diameter(0.09)?
    .with_band_diameter(1.02)?;
    let flared = ProjectileGeometry::new(
        Length::from_millimeters(12.7),
        3.25,
        0.967,
        0.3,
        BoundaryLayer::LaminarTurbulent,
    )?
    .with_boattail(1.18, 1.63)?
    .with_meplat_diameter(0.2)?;
    out.insert(
        "dragEstimate".into(),
        json!({
            "shell": estimate_json(&estimate_drag(&shell, &REPORT_MACH_NUMBERS)?),
            "flared": estimate_json(&estimate_drag(&flared, &[0.55, 0.93, 1.0, 1.3, 2.7, 4.6])?),
            "shellTable": estimate_drag(&shell, &REPORT_MACH_NUMBERS)?
                .drag_table_interpolating_unverified_band(Interpolation::Linear)?
                .points()
                .map(|(m, c)| json!([m, c]))
                .collect::<Vec<_>>(),
            "flaredSupersonicTable": estimate_drag(&flared, &[1.3, 2.7, 4.6])?
                .drag_table(Interpolation::MonotoneCubic)?
                .points()
                .map(|(m, c)| json!([m, c]))
                .collect::<Vec<_>>(),
        }),
    );

    // Mass properties from geometry: a jacketed, polymer-tipped bullet with
    // a hollow base, and the profile of the flared body above (a meplat
    // and a secant nose, so the nose radius is solved for).
    let mm = Length::from_millimeters;
    let density = Density::from_kilograms_per_cubic_meter;
    let jacket = Profile::builder(mm(0.0), mm(0.0))
        .arc_to(mm(21.0), mm(3.91), mm(110.0), Curvature::Convex)
        .line_to(mm(29.0), mm(3.91))
        .line_to(mm(33.5), mm(3.2))
        .build()?;
    let core = Profile::builder(mm(6.5), mm(1.0))
        .tangent_ogive_to(mm(21.0), mm(3.2))
        .line_to(mm(29.0), mm(3.2))
        .line_to(mm(33.5), mm(2.5))
        .build()?;
    let tip = Profile::builder(mm(0.0), mm(0.0))
        .arc_to(mm(5.0), mm(1.2), mm(110.0), Curvature::Convex)
        .line_to(mm(5.0), mm(0.6))
        .line_to(mm(8.0), mm(0.6))
        .build()?;
    let hollow = Profile::builder(mm(31.5), mm(0.5))
        .arc_to(mm(33.5), mm(1.8), mm(9.0), Curvature::Concave)
        .build()?;
    let tip_base = jacket.radius_at(mm(5.0)).map(Length::meters);
    let tipped = Body::new(jacket, density(8900.0))?
        .with_insert(core, density(11_340.0))?
        .with_insert(tip, density(1100.0))?
        .with_cavity(hollow)?
        .with_insert(
            Profile::builder(mm(32.5), mm(0.4))
                .line_to(mm(33.5), mm(0.4))
                .build()?,
            density(2700.0),
        )?;
    let flared_profile = Profile::from_geometry(&flared)?;
    out.insert(
        "massProperties".into(),
        json!({
            "tipped": mass_properties_json(&tipped.mass_properties()),
            "tipBase": tip_base,
            "flaredProfile": profile_json(&flared_profile),
            "flared": mass_properties_json(&Body::new(flared_profile, density(7850.0))?.mass_properties()),
        }),
    );

    // SPIN-73 coefficient estimates: a short boattailed body (pitch damping
    // absent over part of the Mach range) and a long square-based one
    // (Magnus moment absent).
    let boattailed = estimate_coefficients(
        &Spin73Geometry::new(Length::from_meters(0.00782), 4.7, 2.3, 2.98)?.with_boattail(0.5)?,
    );
    let long = estimate_coefficients(
        &Spin73Geometry::new(Length::from_meters(0.105), 9.0, 2.0, 5.05)?
            .with_meplat_diameter(0.3)?
            .with_band_diameter(1.06)?,
    );
    let probable_errors = |errors: &[Spin73ProbableError]| {
        errors
            .iter()
            .map(|e| {
                json!({
                    "mach": e.mach,
                    "probableError": e.probable_error,
                    "dataPoints": e.data_points,
                })
            })
            .collect::<Vec<_>>()
    };
    let points = |table: CoefficientTable| {
        table
            .points()
            .map(|(m, c)| json!([m, c]))
            .collect::<Vec<_>>()
    };
    out.insert(
        "spin73".into(),
        json!({
            "boattailed": spin73_json(&boattailed),
            "long": spin73_json(&long),
            "magnusMomentTable": points(boattailed.coefficient_table(
                Spin73Coefficient::MagnusMoment, Interpolation::MonotoneCubic)?),
            "pitchDampingHighTable": points(boattailed.coefficient_table_between(
                Spin73Coefficient::PitchDamping, 3.0, 5.0, Interpolation::Linear)?),
            "longSpinDampingTable": points(long.coefficient_table(
                Spin73Coefficient::SpinDamping, Interpolation::Linear)?),
            "machNumbers": MACH_NUMBERS,
            "pitchDampingProbableErrors": probable_errors(&PITCH_DAMPING_PROBABLE_ERRORS),
            "magnusMomentProbableErrors": probable_errors(&MAGNUS_MOMENT_PROBABLE_ERRORS),
        }),
    );

    // Moore 1972 normal-force estimates: a secant-ogive body given by its
    // profile, and a body given by a table of points.
    {
        use openballistics::estimation::moore72;
        let d = Length::from_meters(0.00782);
        let profile = Profile::builder(0.0 * d, 0.09 * d)
            .arc_to(
                2.16 * d,
                0.5 * d,
                7.0 * d,
                openballistics::estimation::Curvature::Convex,
            )
            .line_to(3.45 * d, 0.5 * d)
            .line_to(4.19 * d, 0.3762 * d)
            .build()?;
        let ogival = moore72::Moore72Geometry::from_profile(&profile, 2.39 * d)?;
        let tabulated = moore72::Moore72Geometry::from_points(
            Length::from_meters(0.127),
            &[
                (0.0, 0.0828),
                (0.3950, 0.1711),
                (0.7900, 0.2498),
                (1.1849, 0.3188),
                (1.5800, 0.3784),
                (1.9749, 0.4287),
                (2.3700, 0.4698),
                (2.7499, 0.5),
                (4.1997, 0.5),
                (5.2, 0.3683),
            ],
            8,
            2.9,
        )?;
        let estimate = moore72::estimate_coefficients(&ogival);
        // The projectile of the lift tables: its own drag is the drag
        // model's times the form factor m/(C d²).
        let moore_spin = SpinProperties::new(
            Mass::from_kilograms(0.0113),
            d,
            MomentOfInertia::from_kilogram_square_meters(7.2e-8),
            MomentOfInertia::from_kilogram_square_meters(7.4e-7),
            Twist::right_hand(Length::from_meters(0.3048))?,
        )?;
        let g7_projectile = Projectile::new(
            openballistics::drag::G7Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(150.0))?,
        )
        .with_spin(moore_spin.clone());
        let g1_banded = Projectile::new(
            openballistics::drag::G1Drag::new(),
            BallisticCoefficient::banded(&[
                (
                    Velocity::from_meters_per_second(0.0),
                    ArealDensity::from_kilograms_per_square_meter(300.0),
                ),
                (
                    Velocity::from_meters_per_second(300.0),
                    ArealDensity::from_kilograms_per_square_meter(320.0),
                ),
            ])?,
        )
        .with_spin(moore_spin);
        out.insert(
            "moore72".into(),
            json!({
                "ogival": moore72_json(&estimate),
                "tabulated": moore72_json(&moore72::estimate_coefficients(&tabulated)),
                "at": moore72_node_json(&moore72::coefficients_at(&ogival, 0.83)?),
                "overturningMomentTable": points(
                    estimate.overturning_moment_table(Interpolation::MonotoneCubic)?),
                "liftForceTable": points(estimate.lift_force_table(
                    &g7_projectile, None, Interpolation::Linear)?),
                "liftForceTableBandedG1": points(estimate.lift_force_table(
                    &g1_banded,
                    Some(Velocity::from_meters_per_second(340.0)),
                    Interpolation::Linear)?),
                "ownDragCoefficient": [
                    g7_projectile.own_drag_coefficient(
                        0.9, Velocity::from_meters_per_second(306.0))?,
                    g1_banded.own_drag_coefficient(
                        0.85, Velocity::from_meters_per_second(289.0))?,
                    g1_banded.own_drag_coefficient(
                        0.9, Velocity::from_meters_per_second(306.0))?,
                ],
                "machRange": [moore72::MACH_RANGE.0, moore72::MACH_RANGE.1],
                "sampleMachSpan": [moore72::SAMPLE_MACH_SPAN.0, moore72::SAMPLE_MACH_SPAN.1],
            }),
        );
    }

    let rifle = rifle()?;
    let z = rifle.zero(
        Length::from_yards(100.0),
        ZeroOffset::new(Length::from_meters(0.01), Length::from_meters(-0.005)),
    )?;
    out.insert(
        "zero".into(),
        json!({ "elevation": z.elevation.radians(), "windage": z.windage.radians() }),
    );
    let z = rifle.zero(Length::from_meters(300.0), ZeroOffset::default())?;
    out.insert(
        "zeroDefaultOffset".into(),
        json!({ "elevation": z.elevation.radians(), "windage": z.windage.radians() }),
    );
    let crossings = rifle
        .clone()
        .with_elevation(Angle::from_milliradians(3.0))
        .zero_ranges(Length::from_meters(1000.0), Length::from_meters(0.0))?;
    out.insert(
        "zeroRanges".into(),
        json!(crossings.iter().map(|r| r.meters()).collect::<Vec<_>>()),
    );
    let crossings = rifle
        .clone()
        .with_elevation(Angle::from_milliradians(3.0))
        .zero_ranges(Length::from_meters(600.0), Length::from_meters(0.1))?;
    out.insert(
        "zeroRangesOffset".into(),
        json!(crossings.iter().map(|r| r.meters()).collect::<Vec<_>>()),
    );
    let lead = rifle.lead(
        Length::from_meters(500.0),
        Velocity::from_meters_per_second(3.0),
    )?;
    out.insert(
        "lead".into(),
        json!({
            "windage": lead.windage.radians(),
            "angle": lead.angle.radians(),
            "distance": lead.distance.meters(),
            "timeOfFlight": lead.time_of_flight.seconds(),
        }),
    );

    // Atmosphere evaluation.
    let air = |a: &dyn Atmosphere, z: f64| -> Result<Value, Error> {
        let air = a.air_at(Length::from_meters(z))?;
        Ok(json!({
            "density": air.density.kilograms_per_cubic_meter(),
            "speedOfSound": air.speed_of_sound.meters_per_second(),
            "temperature": air.temperature.kelvin(),
        }))
    };
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(500.0),
        Pressure::from_pascals(95_000.0),
        Temperature::from_kelvin(295.0),
        Humidity::Relative(0.8),
    ))?;
    out.insert(
        "air".into(),
        json!({
            "standard": air(&StandardAtmosphere::new(), 2000.0)?,
            "site": air(&site, 1200.0)?,
            "metro": air(&ArmyStandardMetro::standard(), 300.0)?,
        }),
    );

    // Ballistic coefficient conversion and drag coefficient.
    let converted = convert_ballistic_coefficient(
        ArealDensity::from_kilograms_per_square_meter(300.0),
        &table(Interpolation::MonotoneCubic)?,
        &ConstantDrag::new(0.3)?,
        1.2,
    )?;
    out.insert(
        "convertedBallisticCoefficient".into(),
        json!(converted.kilograms_per_square_meter()),
    );
    out.insert(
        "dragCoefficient".into(),
        json!(table(Interpolation::MonotoneCubic)?.drag_coefficient(0.95)?),
    );

    // The built-in analytic drag functions: drag coefficients on both sides
    // of zone boundaries, and a trajectory with each.
    let mach = [0.0, 0.5, 0.8, 1.0, 1.0981, 1.1, 1.5, 2.4, 3.2];
    let g1_drag = [0.03]
        .iter()
        .chain(&mach[1..])
        .chain(&[4.0, 5.3])
        .map(|&m| G1Drag::new().drag_coefficient(m))
        .collect::<Result<Vec<_>, _>>()?;
    out.insert(
        "analyticDragCoefficients".into(),
        json!({
            "g1": g1_drag,
            "ingalls": mach
                .iter()
                .map(|&m| IngallsDrag::new().drag_coefficient(m))
                .collect::<Result<Vec<_>, _>>()?,
            "smallSphere": mach[1..]
                .iter()
                .chain(&[4.0])
                .map(|&m| SmallSphereDrag::new().drag_coefficient(m))
                .collect::<Result<Vec<_>, _>>()?,
        }),
    );
    let shot = Shot::new(
        Projectile::new(
            G1Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(45.0));
    out.insert("g1Trajectory".into(), trajectory(&shot, &yards(100.0, 15))?);
    // The table-based standard drag functions: at the ends of their range,
    // at points and between points (including irregular spacings).
    let standard_mach = [
        0.0, 0.33, 0.7125, 0.9, 0.9625, 1.0, 1.0123, 1.45, 2.33, 4.1, 5.0,
    ];
    fn drag_coefficients<D: DragModel>(model: &D, mach: &[f64]) -> Result<Vec<f64>, Error> {
        mach.iter().map(|&m| model.drag_coefficient(m)).collect()
    }
    out.insert(
        "standardDragCoefficients".into(),
        json!({
            "g2": drag_coefficients(&G2Drag::new(), &standard_mach)?,
            "g5": drag_coefficients(&G5Drag::new(), &standard_mach)?,
            "g6": drag_coefficients(&G6Drag::new(), &standard_mach)?,
            "g7": drag_coefficients(&G7Drag::new(), &standard_mach)?,
            "g8": drag_coefficients(&G8Drag::new(), &standard_mach)?,
        }),
    );
    let shot = Shot::new(
        Projectile::new(
            G7Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(40.0));
    out.insert("g7Trajectory".into(), trajectory(&shot, &yards(100.0, 12))?);
    let shot = Shot::new(
        Projectile::new(
            IngallsDrag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?,
        ),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(60.0));
    out.insert(
        "ingallsTrajectory".into(),
        trajectory(&shot, &yards(100.0, 15))?,
    );
    let shot = Shot::new(
        Projectile::new(
            SmallSphereDrag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.107))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(1500.0),
    )
    .with_elevation(Angle::from_moa(30.0));
    out.insert(
        "smallSphereTrajectory".into(),
        trajectory(&shot, &yards(50.0, 6))?,
    );

    // Muzzle velocity from propellant temperature.
    let linear = MuzzleVelocity::linear(
        Velocity::from_feet_per_second(2800.0),
        Temperature::from_fahrenheit(59.0),
        TemperatureSensitivity::from_feet_per_second_per_fahrenheit(1.2),
    )?;
    let tabulated = MuzzleVelocity::table(&[
        (
            Temperature::from_celsius(-10.0),
            Velocity::from_meters_per_second(830.0),
        ),
        (
            Temperature::from_celsius(20.0),
            Velocity::from_meters_per_second(850.0),
        ),
        (
            Temperature::from_celsius(40.0),
            Velocity::from_meters_per_second(866.0),
        ),
    ])?;
    out.insert(
        "muzzleVelocity".into(),
        json!({
            "linear": linear.at(Temperature::from_fahrenheit(90.0))?.meters_per_second(),
            "table": tabulated.at(Temperature::from_celsius(30.0))?.meters_per_second(),
        }),
    );

    // Miller's empirical stability rule: the original form at its
    // reference conditions, and the plastic-tip form with a velocity and
    // an air density, each with the twist for a stability factor.
    let miller = MillerStability::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        Length::from_inches(1.226),
        Twist::right_hand(Length::from_inches(12.0))?,
    )?;
    let tipped = MillerStability::new(
        Mass::from_grains(53.0),
        Length::from_inches(0.224),
        Length::from_inches(0.829),
        Twist::left_hand(Length::from_inches(12.0))?,
    )?
    .with_metal_length(Length::from_inches(0.688))?
    .with_muzzle_velocity(Velocity::from_feet_per_second(3900.0))?
    .with_air_density(Density::from_kilograms_per_cubic_meter(1.31))?;
    let miller_json = |rule: &MillerStability, wanted: f64| -> Result<Value, Error> {
        let estimate = rule.stability_factor()?;
        let twist = rule.twist_for(wanted)?;
        Ok(json!({
            "stabilityFactor": {
                "value": estimate.value(),
                "lengthOutsideTestedRange": estimate.length_outside_tested_range(),
                "velocityOutsideTestedRange": estimate.velocity_outside_tested_range(),
                "plasticTipForm": estimate.plastic_tip_form(),
            },
            "twist": {
                "twist": {
                    "length": twist.twist().length().meters(),
                    "direction": if twist.twist().is_right_hand() { "right" } else { "left" },
                },
                "lengthOutsideTestedRange": twist.length_outside_tested_range(),
                "velocityOutsideTestedRange": twist.velocity_outside_tested_range(),
                "plasticTipForm": twist.plastic_tip_form(),
            },
        }))
    };
    out.insert(
        "millerStability".into(),
        json!({
            "original": miller_json(&miller, 2.0)?,
            "plasticTip": miller_json(&tipped, 1.4)?,
            "referenceMuzzleVelocity":
                MillerStability::reference_muzzle_velocity().meters_per_second(),
            "referenceAirDensity":
                MillerStability::reference_air_density().kilograms_per_cubic_meter(),
        }),
    );

    analysis_scenarios(&mut out)?;
    coefficient_uncertainty_scenarios(&mut out)?;
    coefficient_origin_scenarios(&mut out)?;
    spin_drift_truing_scenarios(&mut out)?;

    println!("{}", Value::Object(out));
    Ok(())
}

fn parameters_json(parameters: &[Parameter]) -> Vec<Value> {
    parameters
        .iter()
        .map(|p| match p {
            Parameter::MuzzleVelocity => json!({ "kind": "muzzleVelocity" }),
            Parameter::BallisticCoefficientScale => json!({ "kind": "ballisticCoefficientScale" }),
            Parameter::DragCorrection { mach } => json!({ "kind": "dragCorrection", "mach": mach }),
            Parameter::LiftForceScale => json!({ "kind": "liftForceScale" }),
            Parameter::OverturningMomentScale => json!({ "kind": "overturningMomentScale" }),
            Parameter::CenterOfGravityShift => json!({ "kind": "centerOfGravityShift" }),
            Parameter::WindageOffset => json!({ "kind": "windageOffset" }),
            Parameter::Crosswind { configuration } => {
                json!({ "kind": "crosswind", "configuration": configuration })
            }
            _ => json!({ "kind": "other" }),
        })
        .collect()
}

fn correction_json(correction: &LiftMomentCorrection) -> Value {
    match correction {
        LiftMomentCorrection::LiftForceScale => json!({ "kind": "liftForceScale" }),
        LiftMomentCorrection::OverturningMomentScale => json!({ "kind": "overturningMomentScale" }),
        LiftMomentCorrection::CenterOfGravityShift { normal_force } => json!({
            "kind": "centerOfGravityShift",
            "normalForce": coefficient_table_json(normal_force),
        }),
        _ => json!({ "kind": "other" }),
    }
}

fn precision_json(precision: &ExpectedPrecision) -> Value {
    let standard_errors: Vec<f64> = precision
        .standard_errors()
        .iter()
        .map(|e| match *e {
            ParameterStandardError::MuzzleVelocity(v) => v.meters_per_second(),
            ParameterStandardError::BallisticCoefficientScale(k)
            | ParameterStandardError::LiftForceScale(k)
            | ParameterStandardError::OverturningMomentScale(k)
            | ParameterStandardError::CenterOfGravityShift(k) => k,
            ParameterStandardError::DragCorrection { standard_error, .. } => standard_error,
            ParameterStandardError::WindageOffset(a) => a.radians(),
            ParameterStandardError::Crosswind { standard_error, .. } => {
                standard_error.meters_per_second()
            }
            _ => f64::NAN,
        })
        .collect();
    json!({
        "parameters": parameters_json(&precision.parameters),
        "standardErrors": standard_errors,
        "correlation": precision.correlation,
        "conditionNumber": precision.condition_number,
    })
}

fn truing_json(fit: &TruingResult) -> Value {
    let parameters = parameters_json(&fit.parameters);
    let estimates: Vec<Value> = fit
        .estimates()
        .iter()
        .map(|e| {
            let (value, standard_error, lower, upper) = match *e {
                ParameterEstimate::MuzzleVelocity(v) => (
                    v.value.meters_per_second(),
                    v.standard_error.meters_per_second(),
                    v.lower.meters_per_second(),
                    v.upper.meters_per_second(),
                ),
                ParameterEstimate::BallisticCoefficientScale(k) => {
                    (k.value, k.standard_error, k.lower, k.upper)
                }
                ParameterEstimate::DragCorrection { estimate: d, .. } => {
                    (d.value, d.standard_error, d.lower, d.upper)
                }
                ParameterEstimate::LiftForceScale(k)
                | ParameterEstimate::OverturningMomentScale(k)
                | ParameterEstimate::CenterOfGravityShift(k) => {
                    (k.value, k.standard_error, k.lower, k.upper)
                }
                ParameterEstimate::WindageOffset(a) => (
                    a.value.radians(),
                    a.standard_error.radians(),
                    a.lower.radians(),
                    a.upper.radians(),
                ),
                ParameterEstimate::Crosswind { estimate: w, .. } => (
                    w.value.meters_per_second(),
                    w.standard_error.meters_per_second(),
                    w.lower.meters_per_second(),
                    w.upper.meters_per_second(),
                ),
                _ => (f64::NAN, f64::NAN, f64::NAN, f64::NAN),
            };
            json!({
                "value": value,
                "standardError": standard_error,
                "lower": lower,
                "upper": upper,
            })
        })
        .collect();
    let mut object = json!({
        "parameters": parameters,
        "estimates": estimates,
        "correlation": fit.correlation,
        "chiSquared": fit.chi_squared,
        "degreesOfFreedom": fit.degrees_of_freedom,
        "uncertaintyScale": fit.uncertainty_scale,
        "confidenceLevel": fit.confidence_level,
        "conditionNumber": fit.condition_number,
        "residuals": fit.residuals,
        "iterations": fit.iterations,
        "priorResiduals": fit.prior_residuals,
    });
    // Present only when a correction of the lift-to-moment ratio is fitted.
    if let (Some(correction), Some(map)) = (fit.lift_moment_correction(), object.as_object_mut()) {
        map.insert("liftMomentCorrection".into(), correction_json(correction));
    }
    object
}

fn terms_json(terms: &CoefficientUncertainties) -> Value {
    Value::Array(
        terms
            .terms()
            .iter()
            .map(|term| {
                let members: Vec<Value> = term
                    .members()
                    .iter()
                    .map(|(kind, uncertainty)| {
                        json!({
                            "coefficient": coefficient_name(*kind),
                            "uncertainty": uncertainty_json(uncertainty),
                        })
                    })
                    .collect();
                json!({ "members": members })
            })
            .collect(),
    )
}

fn input_name(input: Input) -> &'static str {
    match input {
        Input::MuzzleVelocity => "muzzleVelocity",
        Input::BallisticCoefficientScale => "ballisticCoefficientScale",
        Input::WindDownrange => "windDownrange",
        Input::WindVertical => "windVertical",
        Input::WindCrossrange => "windCrossrange",
        Input::Temperature => "temperature",
        Input::Pressure => "pressure",
        Input::RelativeHumidity => "relativeHumidity",
        Input::Elevation => "elevation",
        Input::Windage => "windage",
        Input::Cant => "cant",
        Input::Range => "range",
        Input::CoefficientTerm { .. } => "coefficientTerm",
        _ => "other",
    }
}

fn coefficient_name(kind: CoefficientKind) -> &'static str {
    match kind {
        CoefficientKind::SpinDamping => "spinDamping",
        CoefficientKind::OverturningMoment => "overturningMoment",
        CoefficientKind::LiftForce => "liftForce",
        CoefficientKind::PitchDamping => "pitchDamping",
        CoefficientKind::MagnusMoment => "magnusMoment",
        CoefficientKind::MagnusForce => "magnusForce",
        CoefficientKind::YawDrag => "yawDrag",
        CoefficientKind::OverturningMomentYawTerm => "overturningMomentYawTerm",
        CoefficientKind::PitchDampingForce => "pitchDampingForce",
        _ => "other",
    }
}

fn failure_kind(kind: SampleFailureKind) -> &'static str {
    match kind {
        SampleFailureKind::CoefficientPerturbation => "coefficientPerturbation",
        SampleFailureKind::GyroscopicallyUnstable => "gyroscopicallyUnstable",
        SampleFailureKind::YawOfRepose => "yawOfRepose",
        SampleFailureKind::OutOfRange => "outOfRange",
        SampleFailureKind::Integration => "integration",
        SampleFailureKind::InvalidInput => "invalidInput",
        _ => "other",
    }
}

fn uncertainty_json(u: &CoefficientUncertainty) -> Value {
    let profile = match u.profile().constant_value() {
        Some(value) => json!(value),
        None => json!(u.profile().points()),
    };
    json!({
        "scale": match u.scale() {
            CoefficientScale::Relative => "relative",
            CoefficientScale::Absolute => "absolute",
            _ => "other",
        },
        "profile": profile,
        "acrossMach": match u.across_mach() {
            MachCorrelation::Full => "full",
            MachCorrelation::Independent => "independent",
            _ => "other",
        },
        "deviate": match u.deviate() {
            Deviate::Normal => json!({ "kind": "normal" }),
            Deviate::Uniform { low, high } => json!({ "kind": "uniform", "low": low, "high": high }),
            _ => json!({ "kind": "other" }),
        },
    })
}

/// The identification of a row of a coefficient term: its index, its
/// coefficients and, for a deviate of one knot, the knot and its Mach
/// number.
fn term_json(row: &mut Map<String, Value>, input: Input, terms: &CoefficientUncertainties) {
    let Input::CoefficientTerm { term, knot } = input else {
        return;
    };
    row.insert("term".into(), json!(term));
    if let Some(t) = terms.terms().get(term) {
        row.insert(
            "coefficients".into(),
            json!(t.coefficients().map(coefficient_name).collect::<Vec<_>>()),
        );
        if let Some(knot) = knot {
            row.insert("knot".into(), json!(knot));
            if let Some(mach) = t.knot_mach_numbers().get(knot) {
                row.insert("mach".into(), json!(mach));
            }
        }
    }
}

fn monte_carlo_json(mc: &MonteCarloResult, quantiles: &[f64]) -> Result<Value, Error> {
    let p = mc.hit_probability;
    let percentiles: Vec<Value> = quantiles
        .iter()
        .map(|&q| {
            let i = mc.percentile(q)?;
            Ok(json!({ "quantile": q, "height": i.height.meters(), "windage": i.windage.meters() }))
        })
        .collect::<Result<_, Error>>()?;
    let (fraction, interval) = mc.failure_fraction()?;
    let mut result = json!({
        "impacts": mc.impacts.iter().map(impact_json).collect::<Vec<_>>(),
        "mean": impact_json(&mc.mean),
        "covariance": mc.covariance.map(|row| row.map(|c| c.square_meters())),
        "hitProbability": {
            "hits": p.hits,
            "samples": p.samples,
            "estimate": p.estimate,
            "clopperPearson": [p.clopper_pearson.0, p.clopper_pearson.1],
            "wilson": [p.wilson.0, p.wilson.1],
            "confidenceLevel": p.confidence_level,
            "failed": p.failed,
        },
        "percentiles": percentiles,
        "samples": mc.samples,
        "failures": mc.failures.iter().map(|f| json!({
            "index": f.index,
            "kind": failure_kind(f.kind),
        })).collect::<Vec<_>>(),
        "sampleIndices": mc.sample_indices,
        "stabilityFlags": mc.stability_flags.iter().map(|f| json!({
            "index": f.index,
            "gyroscopicallyUnstable": f.gyroscopically_unstable,
            "dynamicallyUnstable": f.dynamically_unstable,
        })).collect::<Vec<_>>(),
        "failureFraction": { "estimate": fraction, "clopperPearson": [interval.0, interval.1] },
        "coefficientOrigins": origins_json(mc.coefficient_origins),
    });
    // A criterion that was not evaluated has no count: the key is absent.
    if let Some(object) = result.as_object_mut() {
        if let Some(count) = mc.gyroscopically_unstable_samples {
            object.insert("gyroscopicallyUnstableSamples".into(), json!(count));
        }
        if let Some(count) = mc.dynamically_unstable_samples {
            object.insert("dynamicallyUnstableSamples".into(), json!(count));
        }
    }
    Ok(result)
}

fn sensitivities_json(sensitivities: &[Sensitivity], terms: &CoefficientUncertainties) -> Value {
    Value::Array(
        sensitivities
            .iter()
            .map(|s| {
                let mut row = Map::new();
                row.insert("input".into(), json!(input_name(s.input)));
                row.insert("mean".into(), json!(s.mean.si_value()));
                row.insert(
                    "standardDeviation".into(),
                    json!(s.standard_deviation.si_value()),
                );
                row.insert(
                    "heightPerStandardDeviation".into(),
                    json!(s.height_per_standard_deviation.meters()),
                );
                row.insert(
                    "windagePerStandardDeviation".into(),
                    json!(s.windage_per_standard_deviation.meters()),
                );
                if let Some(e) = s.height_elasticity {
                    row.insert("heightElasticity".into(), json!(e));
                }
                if let Some(e) = s.windage_elasticity {
                    row.insert("windageElasticity".into(), json!(e));
                }
                row.insert(
                    "heightDifferenceCheck".into(),
                    json!(s.height_difference_check.meters()),
                );
                row.insert(
                    "windageDifferenceCheck".into(),
                    json!(s.windage_difference_check.meters()),
                );
                term_json(&mut row, s.input, terms);
                Value::Object(row)
            })
            .collect(),
    )
}

fn budget_json(budget: &ErrorBudget, terms: &CoefficientUncertainties) -> Value {
    let contribution = |c: &Contribution| {
        let mut row = Map::new();
        row.insert("input".into(), json!(input_name(c.input)));
        row.insert(
            "heightVariance".into(),
            json!(c.height_variance.square_meters()),
        );
        row.insert(
            "windageVariance".into(),
            json!(c.windage_variance.square_meters()),
        );
        row.insert("total".into(), json!(c.total.square_meters()));
        row.insert("fraction".into(), json!(c.fraction));
        term_json(&mut row, c.input, terms);
        Value::Object(row)
    };
    json!({
        "contributions": budget.contributions.iter().map(contribution).collect::<Vec<_>>(),
        "heightVariance": budget.height_variance.square_meters(),
        "windageVariance": budget.windage_variance.square_meters(),
        "coefficientOrigins": origins_json(budget.coefficient_origins),
    })
}

/// A coefficient table as the bindings write it: the origin is left out
/// for a table of the caller's own numbers.
fn coefficient_table_json(table: &CoefficientTable) -> Value {
    let mut object = Map::new();
    object.insert(
        "points".into(),
        json!(table.points().map(|(m, c)| [m, c]).collect::<Vec<_>>()),
    );
    object.insert(
        "interpolation".into(),
        json!(match table.interpolation() {
            Interpolation::MonotoneCubic => "monotoneCubic",
            Interpolation::Linear => "linear",
            _ => "other",
        }),
    );
    match table.origin() {
        CoefficientOrigin::Given => {}
        CoefficientOrigin::Estimated { method } => {
            object.insert(
                "origin".into(),
                json!({
                    "kind": "estimated",
                    "method": match method {
                        EstimationMethod::Spin73 => "spin73",
                        EstimationMethod::Moore72 => "moore72",
                        _ => "other",
                    },
                }),
            );
        }
        CoefficientOrigin::Borrowed { reference } => {
            object.insert(
                "origin".into(),
                json!({ "kind": "borrowed", "reference": reference }),
            );
        }
        _ => {
            object.insert("origin".into(), json!({ "kind": "other" }));
        }
    }
    // Present only on a table that a fit has corrected.
    if table.is_fitted() {
        object.insert("fitted".into(), json!(true));
    }
    Value::Object(object)
}

/// Truing of the lift-to-moment ratio against windages: the expected
/// precision, a fit of a scale of the lift force table with a zero offset
/// and a crosswind of stated uncertainty, a fit of a shift of the centre
/// of gravity, and the corrected tables with their uncertainty and their
/// origins. The tables are arbitrary and the observations are fixed
/// synthetic numbers (not data for any real bullet).
fn spin_drift_truing_scenarios(out: &mut Map<String, Value>) -> Result<(), Error> {
    let linear = Interpolation::Linear;
    let lift = CoefficientTable::with_interpolation(&[(0.0, 1.7), (1.0, 1.4), (3.0, 3.0)], linear)?
        .marked_borrowed("Reference A");
    let drag =
        CoefficientTable::with_interpolation(&[(0.0, 0.25), (1.1, 0.45), (3.0, 0.3)], linear)?;
    let normal = normal_force_table(&lift, &drag, linear)?;
    let spin = modified_point_mass_properties()?.with_lift_force(lift);
    let shot = Shot::new(
        Projectile::from_mass_and_diameter(
            table(Interpolation::MonotoneCubic)?,
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            1.05,
        )?
        .with_spin(spin.clone()),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    })
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(47.0),
        Angle::from_degrees(250.0),
    )?);
    let windy = shot.clone().with_wind(Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(1.0),
    ));
    let m = Length::from_meters;
    let string = |values: [f64; 6]| -> Vec<Observation> {
        values
            .iter()
            .zip([100.0, 200.0, 300.0, 400.0, 500.0, 600.0])
            .map(|(&value, distance)| Observation::windage(m(distance), m(value), m(0.002)))
            .collect()
    };
    let first = string(FIRST_STRING);
    let second = string(SECOND_STRING);
    let configurations = [
        Configuration::new(&shot, &first),
        Configuration::new(&windy, &second),
    ];
    let truing = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .with_windage_offset(true)
        .with_crosswind_uncertainty(1, Velocity::from_meters_per_second(0.05));
    let precision = truing.expected_precision(&configurations)?;
    let fit = truing.fit(&configurations)?;
    let corrected = fit.corrected_spin_properties(&spin)?;
    let corrected_shot = Shot::new(
        shot.projectile().clone().with_spin(corrected.clone()),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let shift_fit = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::CenterOfGravityShift {
            normal_force: normal,
        })
        .with_earth_rotation_required(false)
        .with_confidence_level(0.9)
        .fit(&configurations[..1])?;
    let shifted = shift_fit.corrected_spin_properties(&spin)?;
    out.insert(
        "truingSpinDrift".into(),
        json!({
            "precision": precision_json(&precision),
            "fit": truing_json(&fit),
            "liftForce": corrected.lift_force().map(coefficient_table_json),
            "uncertainties": terms_json(&fit.coefficient_uncertainties()?),
            "origins": origins_json(corrected_shot.coefficient_origins()),
            "trajectory": trajectory(&corrected_shot, &meters(200.0, 3))?,
            "shiftFit": truing_json(&shift_fit),
            "overturningMoment": shifted.overturning_moment().map(coefficient_table_json),
            "shiftUncertainties": terms_json(&shift_fit.coefficient_uncertainties()?),
        }),
    );
    Ok(())
}

/// Fixed synthetic windages (m) at 100, 200, ..., 600 m of the first
/// string of the spin drift truing scenario, and of the second, fired in a
/// crosswind.
const FIRST_STRING: [f64; 6] = [0.0071, 0.0158, 0.0362, 0.0569, 0.0911, 0.1287];
const SECOND_STRING: [f64; 6] = [0.0102, 0.0423, 0.0886, 0.1629, 0.2561, 0.3859];

/// Tables that are not the caller's own numbers: a lift force and an
/// overturning moment table marked as borrowed, the normal force formed
/// from the lift force and a drag table, the overturning moment
/// transferred to another centre of gravity, SPIN-73 estimates of the spin
/// damping and the Magnus force, and what a trajectory, a Monte Carlo
/// analysis and an error budget computed with them say about their origin.
/// The curves are arbitrary (not data for any real bullet).
fn coefficient_origin_scenarios(out: &mut Map<String, Value>) -> Result<(), Error> {
    let linear = Interpolation::Linear;
    let lift = CoefficientTable::with_interpolation(&[(0.0, 1.7), (1.0, 1.4), (3.0, 3.0)], linear)?
        .marked_borrowed("Reference A");
    let drag =
        CoefficientTable::with_interpolation(&[(0.0, 0.25), (1.1, 0.45), (3.0, 0.3)], linear)?;
    let moment = CoefficientTable::with_interpolation(
        &[(0.0, 3.0), (0.95, 3.45), (1.2, 3.1), (3.0, 2.5)],
        linear,
    )?
    .marked_borrowed("Reference A");
    let normal = normal_force_table(&lift, &drag, linear)?;
    let moved = transfer_moment_coefficient(
        &moment,
        &normal,
        CenterOfGravityShift::from_calibers(-0.07)?,
        linear,
    )?;
    let shift_term = shift_uncertainty(&normal, 0.03)?;

    let geometry =
        Spin73Geometry::new(Length::from_inches(0.308), 4.0, 2.25, 2.4)?.with_boattail(0.55)?;
    let estimate = estimate_coefficients(&geometry);
    let spin_damping = estimate.coefficient_table(Spin73Coefficient::SpinDamping, linear)?;
    let magnus_force = estimate.coefficient_table(Spin73Coefficient::MagnusForce, linear)?;
    let spin = modified_point_mass_properties()?
        .with_lift_force(lift)
        .with_overturning_moment(moved.clone())
        .with_spin_damping(spin_damping.clone())
        .with_magnus_force(magnus_force);
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(spin);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });

    let terms = CoefficientUncertainties::new()
        .with(CoefficientKind::OverturningMoment, shift_term.clone())
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.05),
        );
    let target = Target::new(
        Length::from_meters(400.0),
        TargetShape::Circle {
            radius: Length::from_meters(0.3),
        },
    )
    .with_center(Length::from_meters(2.06), Length::from_meters(0.015));
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms.clone())
        .with_failed_samples(FailedSamples::Count);
    let mut rng = ChaCha20Rng::seed_from_u64(11);
    let mc = analysis.monte_carlo(32, &mut || rng.next_u64())?;

    let boattailed = ProjectileGeometry::new(
        Length::from_inches(0.308),
        4.0,
        2.25,
        0.9,
        BoundaryLayer::LaminarTurbulent,
    )?
    .with_boattail(0.55, 0.78)?;
    out.insert(
        "coefficientOrigins".into(),
        json!({
            "normalForce": coefficient_table_json(&normal),
            "overturningMoment": coefficient_table_json(&moved),
            "spinDamping": coefficient_table_json(&spin_damping),
            "shiftUncertainty": uncertainty_json(&shift_term),
            "boattailAngle": boattailed.boattail_angle().map(|angle| angle.radians()),
            "trajectory": trajectory(&shot, &yards(100.0, 5))?,
            "monteCarlo": monte_carlo_json(&mc, &[0.05, 0.5, 0.95])?,
            "errorBudget": budget_json(&analysis.error_budget()?, &terms),
        }),
    );
    Ok(())
}

/// Uncertain coefficient tables: shared, independent and uniform terms on
/// the (arbitrary) tables of the modified point-mass scenario, with failed
/// samples counted, and the uncertainties built from the SPIN-73 probable
/// errors.
fn coefficient_uncertainty_scenarios(out: &mut Map<String, Value>) -> Result<(), Error> {
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(modified_point_mass_properties()?);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let terms = CoefficientUncertainties::new()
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
            CoefficientUncertainty::absolute_profile(
                MachProfile::knots(&[(0.0, 0.2), (1.1, 0.15), (3.0, 0.1)]),
                MachCorrelation::Independent,
            ),
        )
        .with(
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::absolute(3.0).with_deviate(Deviate::Uniform {
                low: 0.0,
                high: 1.0,
            }),
        )
        .with(
            CoefficientKind::SpinDamping,
            CoefficientUncertainty::relative_profile(
                MachProfile::knots(&[(0.0, 0.1), (3.0, 0.2)]),
                MachCorrelation::Full,
            ),
        );
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_feet_per_second(2650.0),
        Velocity::from_meters_per_second(3.0),
    ));
    let target = Target::new(
        Length::from_meters(400.0),
        TargetShape::Circle {
            radius: Length::from_meters(0.3),
        },
    )
    .with_center(Length::from_meters(2.06), Length::from_meters(0.015));
    let analysis = UncertaintyAnalysis::new(&shot, target, inputs)
        .with_coefficient_uncertainties(terms.clone())
        .with_failed_samples(FailedSamples::Count);
    let mut rng = ChaCha20Rng::seed_from_u64(7);
    let mc = analysis.monte_carlo(48, &mut || rng.next_u64())?;
    out.insert(
        "coefficientUncertainty".into(),
        json!({
            "monteCarlo": monte_carlo_json(&mc, &[0.05, 0.5, 0.95])?,
            "sensitivities": sensitivities_json(&analysis.sensitivities()?, &terms),
            "errorBudget": budget_json(&analysis.error_budget()?, &terms),
            "nominalImpact": impact_json(&analysis.nominal_impact()?),
        }),
    );
    out.insert(
        "coefficientUncertaintySources".into(),
        json!({
            "pitchDampingFull": uncertainty_json(&pitch_damping_uncertainty(MachCorrelation::Full)?),
            "pitchDampingIndependent":
                uncertainty_json(&pitch_damping_uncertainty(MachCorrelation::Independent)?),
            "magnusMomentFull": uncertainty_json(&magnus_moment_uncertainty(MachCorrelation::Full)?),
            "magnusMomentIndependent":
                uncertainty_json(&magnus_moment_uncertainty(MachCorrelation::Independent)?),
            "standardDeviation": standard_deviation_from_probable_error(1.5)?,
        }),
    );
    Ok(())
}

fn impact_json(i: &Impact) -> Value {
    json!({ "height": i.height.meters(), "windage": i.windage.meters() })
}

/// Truing and uncertainty analysis. The observations are fixed synthetic
/// numbers; the Monte Carlo generator is ChaCha20 seeded with 42, as the
/// WebAssembly binding seeds it.
fn analysis_scenarios(out: &mut Map<String, Value>) -> Result<(), Error> {
    let truing_shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.0))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5));
    let m = Length::from_meters;
    let mps = Velocity::from_meters_per_second;
    let observations = [
        Observation::height(m(100.0), m(0.129), m(0.005)),
        Observation::height(m(200.0), m(0.145), m(0.005)),
        Observation::height(m(300.0), m(-0.012), m(0.005)),
        Observation::height(m(400.0), m(-0.386), m(0.005)),
        Observation::height(m(500.0), m(-0.988), m(0.005)),
        Observation::velocity(m(50.0), mps(815.6), mps(1.0)),
        Observation::velocity(m(400.0), mps(640.1), mps(1.0)),
        Observation::time_of_flight(
            m(500.0),
            Time::from_seconds(0.7072),
            Time::from_seconds(0.0005),
        ),
    ];
    let configurations = [Configuration::new(&truing_shot, &observations)];
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&configurations)?;
    out.insert("truing".into(), truing_json(&fit));
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&[1.4, 2.0, 2.6])
        .with_observation_uncertainty(ObservationUncertainty::RelativeOnly)
        .with_confidence_level(0.9)
        .fit(&configurations)?;
    out.insert("truingDrag".into(), truing_json(&fit));
    let fit = ballistic_coefficient_from_velocities(
        &truing_shot,
        (m(0.0), mps(842.0)),
        (m(400.0), mps(640.1)),
        mps(1.5),
    )?;
    out.insert("velocityPair".into(), truing_json(&fit));

    let analysis_shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.0))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5))
    .with_wind(Wind::new(mps(0.0), mps(0.0), mps(2.0)));
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(mps(850.0), mps(4.0)))
        .with_ballistic_coefficient_scale(Distribution::uniform(0.97, 1.03))
        .with_wind_downrange(Distribution::normal(mps(0.0), mps(1.0)))
        .with_wind_vertical(Distribution::uniform(mps(-0.5), mps(0.5)))
        .with_wind_crossrange(Distribution::normal(mps(0.0), mps(1.5)))
        .with_temperature(Distribution::normal(
            Temperature::from_kelvin(290.0),
            Temperature::from_kelvin(2.0),
        ))
        .with_pressure(Distribution::normal(
            Pressure::from_pascals(95_000.0),
            Pressure::from_pascals(300.0),
        ))
        .with_relative_humidity(Distribution::uniform(0.3, 0.7))
        .with_elevation(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(1e-4),
        ))
        .with_windage(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(1e-4),
        ))
        .with_cant(Distribution::uniform(
            Angle::from_radians(-0.02),
            Angle::from_radians(0.02),
        ))
        .with_range(Distribution::normal(m(400.0), m(2.0)));
    let target = Target::new(
        m(400.0),
        TargetShape::Rectangle {
            width: m(0.5),
            height: m(0.6),
        },
    )
    .with_center(m(-0.35), m(0.1));
    let site = SiteConditions::new(
        m(600.0),
        Pressure::from_pascals(95_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.5),
    );
    let analysis = UncertaintyAnalysis::new(&analysis_shot, target, inputs)
        .with_site_conditions(site)
        .with_confidence_level(0.9);
    let mut rng = ChaCha20Rng::seed_from_u64(42);
    let mc = analysis.monte_carlo(64, &mut || rng.next_u64())?;
    let no_terms = CoefficientUncertainties::new();
    out.insert(
        "monteCarlo".into(),
        monte_carlo_json(&mc, &[0.05, 0.5, 0.95])?,
    );
    out.insert(
        "sensitivities".into(),
        sensitivities_json(&analysis.sensitivities()?, &no_terms),
    );
    out.insert(
        "errorBudget".into(),
        budget_json(&analysis.error_budget()?, &no_terms),
    );
    out.insert(
        "nominalImpact".into(),
        impact_json(&analysis.nominal_impact()?),
    );
    Ok(())
}

fn mass_properties_json(p: &MassProperties) -> Value {
    json!({
        "mass": p.mass().kilograms(),
        "volume": p.volume().cubic_meters(),
        "centerOfGravity": p.center_of_gravity().meters(),
        "centerOfGravityFromBase": p.center_of_gravity_from_base().meters(),
        "axialMomentOfInertia": p.axial_moment_of_inertia().kilogram_square_meters(),
        "transverseMomentOfInertia": p.transverse_moment_of_inertia().kilogram_square_meters(),
    })
}

fn profile_json(profile: &Profile) -> Value {
    json!({
        "start": { "x": profile.start_x().meters(), "radius": profile.start_radius().meters() },
        "segments": profile.segments().iter().map(|segment| match *segment {
            ProfileSegment::Line { x, radius } => json!({
                "kind": "line", "x": x.meters(), "radius": radius.meters(),
            }),
            ProfileSegment::Arc { x, radius, arc_radius, curvature } => json!({
                "kind": "arc", "x": x.meters(), "radius": radius.meters(),
                "arcRadius": arc_radius.meters(),
                "curvature": match curvature {
                    Curvature::Convex => "convex",
                    Curvature::Concave => "concave",
                },
            }),
            _ => json!({ "kind": "other" }),
        }).collect::<Vec<_>>(),
    })
}

fn spin73_json(estimate: &Spin73Estimate) -> Value {
    let ranges = |c| {
        estimate
            .available_mach_ranges(c)
            .iter()
            .map(|&(a, b)| json!([a, b]))
            .collect::<Vec<_>>()
    };
    json!({
        "nodes": estimate.nodes().iter().map(|n| json!({
            "mach": n.mach,
            "spinDamping": n.spin_damping,
            "magnusForce": n.magnus_force,
            "magnusCenterOfPressure": n.magnus_center_of_pressure,
            "magnusMoment": n.magnus_moment,
            "pitchDamping": n.pitch_damping,
        })).collect::<Vec<_>>(),
        "reportRows": estimate.report_rows().iter().map(|r| json!({
            "mach": r.mach,
            "cypa": r.cypa,
            "cpf": r.cpf,
            "cnpa": r.cnpa,
            "cmq": r.cmq,
            "clp": r.clp,
        })).collect::<Vec<_>>(),
        "warnings": estimate.warnings().iter().map(|w| match w {
            Spin73Warning::CaliberOutsideComparisons => "caliberOutsideComparisons",
            Spin73Warning::LengthOutsideComparisons => "lengthOutsideComparisons",
            Spin73Warning::NoseOutsideComparisons => "noseOutsideComparisons",
            Spin73Warning::BoattailOutsideComparisons => "boattailOutsideComparisons",
            Spin73Warning::MeplatOutsideComparisons => "meplatOutsideComparisons",
            Spin73Warning::BandOutsideComparisons => "bandOutsideComparisons",
            _ => "other",
        }).collect::<Vec<_>>(),
        "withinComparisonRanges": estimate.within_comparison_ranges(),
        "availableMachRanges": {
            "spinDamping": ranges(Spin73Coefficient::SpinDamping),
            "magnusForce": ranges(Spin73Coefficient::MagnusForce),
            "magnusMoment": ranges(Spin73Coefficient::MagnusMoment),
            "pitchDamping": ranges(Spin73Coefficient::PitchDamping),
        },
    })
}

fn moore72_node_json(n: &openballistics::estimation::moore72::Moore72Node) -> Value {
    json!({
        "mach": n.mach,
        "normalForceSlope": n.normal_force_slope,
        "centerOfPressure": n.center_of_pressure,
        "pitchingMomentSlopeAboutNose": n.pitching_moment_slope_about_nose,
        "overturningMomentSlope": n.overturning_moment_slope,
        "noseNormalForceSlope": n.nose_normal_force_slope,
        "afterbodyNormalForceSlope": n.afterbody_normal_force_slope,
        "boattailNormalForceSlope": n.boattail_normal_force_slope,
        "withinSampleMachSpan": n.within_sample_mach_span,
    })
}

fn moore72_json(estimate: &openballistics::estimation::moore72::Moore72Estimate) -> Value {
    use openballistics::estimation::moore72::{MACH_RANGE, Moore72Warning, SAMPLE_MACH_SPAN};
    let g = estimate.geometry();
    json!({
        "geometry": {
            "referenceDiameter": g.reference_diameter().meters(),
            "totalLength": g.total_length(),
            "noseLength": g.nose_length(),
            "noseEndSlope": g.nose_end_slope(),
            "noseVolume": g.nose_volume(),
            "afterbodyLength": g.afterbody_length(),
            "boattailLength": g.boattail_length(),
            "baseDiameter": g.base_diameter(),
            "boattailSlope": g.boattail_slope(),
            "effectiveBaseDiameter": g.effective_base_diameter(),
            "effectiveBoattailSlope": g.effective_boattail_slope(),
            "centerOfGravity": g.center_of_gravity(),
            "meplatDiameter": g.meplat_diameter(),
        },
        "nodes": estimate.nodes().iter().map(moore72_node_json).collect::<Vec<_>>(),
        "warnings": estimate.warnings().iter().map(|w| match *w {
            Moore72Warning::BoattailAngleLimited { given_slope, used_slope } => json!({
                "kind": "boattailAngleLimited", "givenSlope": given_slope, "usedSlope": used_slope }),
            Moore72Warning::NoseShorterThanFitted { nose_length } => json!({
                "kind": "noseShorterThanFitted", "noseLength": nose_length }),
            Moore72Warning::MeplatLargerThanFitted { meplat_diameter } => json!({
                "kind": "meplatLargerThanFitted", "meplatDiameter": meplat_diameter }),
            Moore72Warning::AfterbodyBeyondFigure { afterbody_length } => json!({
                "kind": "afterbodyBeyondFigure", "afterbodyLength": afterbody_length }),
            Moore72Warning::AboveSampleMachSpan { above, to } => json!({
                "kind": "aboveSampleMachSpan", "above": above, "to": to }),
            _ => json!({ "kind": "other" }),
        }).collect::<Vec<_>>(),
        "machRange": [MACH_RANGE.0, MACH_RANGE.1],
        "sampleMachSpan": [SAMPLE_MACH_SPAN.0, SAMPLE_MACH_SPAN.1],
    })
}

fn estimate_json(estimate: &DragEstimate) -> Value {
    json!({
        "components": estimate.components().iter().map(|c| json!({
            "mach": c.mach,
            "total": c.total,
            "head": c.head,
            "skinFriction": c.skin_friction,
            "rotatingBand": c.rotating_band,
            "boattail": c.boattail,
            "base": c.base,
            "basePressureRatio": c.base_pressure_ratio,
        })).collect::<Vec<_>>(),
        "warnings": estimate.warnings().iter().map(|w| match w {
            DragEstimateWarning::NoseTooShortOrBlunt => "noseTooShortOrBlunt",
            DragEstimateWarning::BoattailTooLongOrSteep => "boattailTooLongOrSteep",
            _ => "other",
        }).collect::<Vec<_>>(),
        "unverifiedMachBand": [estimate.unverified_mach_band().0, estimate.unverified_mach_band().1],
    })
}
