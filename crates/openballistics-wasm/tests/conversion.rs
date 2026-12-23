// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! The conversion of input objects to the core library's types, checked
//! natively: an input read through the binding must give exactly the
//! result of the same shot built with the core API, and malformed input
//! must be rejected.

use openballistics::atmosphere::{Humidity, SiteAtmosphere, SiteConditions, StandardAtmosphere};
use openballistics::drag::{DragTable, Interpolation};
use openballistics::effects::EarthRotation;
use openballistics::stability::{CoefficientTable, SpinProperties, Twist, YawCoefficientTable};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, SixDofLaunch,
    Wind, YawOfRepose, ZeroOffset,
};
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Length, Mass, MomentOfInertia, Pressure, Temperature,
    Velocity,
};
use openballistics_wasm::api;
use openballistics_wasm::error::{BindingError, ErrorObject};
use openballistics_wasm::input::{ShotInput, ZeroOffsetInput};
use openballistics_wasm::value::Value;
use serde::Deserialize;

/// Reads JSON the way the binding reads a JavaScript object: into a
/// [`Value`] tree first, then into the typed input.
fn read<T: for<'de> Deserialize<'de>>(json: &str) -> Result<T, String> {
    let tree: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
    T::deserialize(tree).map_err(|e| e.to_string())
}

const SHOT: &str = r#"{
    "projectile": {
        "drag": { "kind": "table", "points": [[0, 0.2], [1, 0.4], [3, 0.3]], "interpolation": "linear" },
        "ballisticCoefficient": { "value": 210.5 },
        "mass": 0.01
    },
    "atmosphere": {
        "kind": "site", "altitude": 800, "pressure": 92000, "temperature": 290,
        "relativeHumidity": 0.4
    },
    "muzzleVelocity": 850,
    "elevation": 0.003,
    "sightHeight": 0.05,
    "muzzleAltitude": 800,
    "cant": 0.01,
    "wind": { "kind": "clock", "speed": 4, "hours": 2.5 }
}"#;

fn core_shot() -> Shot<DragTable, SiteAtmosphere> {
    let drag =
        DragTable::with_interpolation(&[(0.0, 0.2), (1.0, 0.4), (3.0, 0.3)], Interpolation::Linear)
            .unwrap();
    let bc =
        BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.5)).unwrap();
    let projectile = Projectile::new(drag, bc)
        .with_mass(Mass::from_kilograms(0.01))
        .unwrap();
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(800.0),
        Pressure::from_pascals(92_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.4),
    ))
    .unwrap();
    Shot::new(projectile, site, Velocity::from_meters_per_second(850.0))
        .with_elevation(Angle::from_radians(0.003))
        .with_sight_height(Length::from_meters(0.05))
        .with_muzzle_altitude(Length::from_meters(800.0))
        .with_cant(Angle::from_radians(0.01))
        .with_wind(Wind::from_clock(Velocity::from_meters_per_second(4.0), 2.5))
}

#[test]
fn trajectory_equals_the_core_result() {
    let input: ShotInput = read(SHOT).unwrap();
    let ranges = [0.0, 100.0, 300.0, 600.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let core = core_shot().trajectory(&ranges).unwrap();
    assert_eq!(bound.len(), core.len());
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.range.to_bits(), c.range.meters().to_bits());
        assert_eq!(b.time.to_bits(), c.time.seconds().to_bits());
        assert_eq!(
            b.height_above_line_of_sight.to_bits(),
            c.height_above_line_of_sight.meters().to_bits()
        );
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.velocity.to_bits(),
            c.velocity.meters_per_second().to_bits()
        );
        assert_eq!(
            b.energy.map(f64::to_bits),
            c.energy.map(|e| e.joules().to_bits())
        );
    }
}

#[test]
fn zero_equals_the_core_result() {
    let input: ShotInput = read(SHOT).unwrap();
    let offset: ZeroOffsetInput = read(r#"{ "height": 0.02 }"#).unwrap();
    let bound = api::zero(&input, 200.0, offset).unwrap();
    let core = core_shot()
        .zero(
            Length::from_meters(200.0),
            ZeroOffset::new(Length::from_meters(0.02), Length::from_meters(0.0)),
        )
        .unwrap();
    assert_eq!(
        bound.elevation.to_bits(),
        core.elevation.radians().to_bits()
    );
    assert_eq!(bound.windage.to_bits(), core.windage.radians().to_bits());
}

#[test]
fn unknown_fields_are_rejected() {
    let misspelled = SHOT.replace("\"sightHeight\"", "\"sightHieght\"");
    let error = read::<ShotInput>(&misspelled).unwrap_err();
    assert!(error.contains("unknown field `sightHieght`"), "{error}");
    let nested = SHOT.replace("\"hours\": 2.5", "\"hours\": 2.5, \"gust\": 1");
    assert!(read::<ShotInput>(&nested).is_err());
    let standard = SHOT.replace(
        r#""kind": "site", "altitude": 800, "pressure": 92000, "temperature": 290,
        "relativeHumidity": 0.4"#,
        r#""kind": "standard", "altitude": 800"#,
    );
    assert!(read::<ShotInput>(&standard).is_err());
}

#[test]
fn inconsistent_fields_are_invalid_input() {
    let both = SHOT.replace(
        "\"relativeHumidity\": 0.4",
        "\"relativeHumidity\": 0.4, \"dewPoint\": 280",
    );
    let input: ShotInput = read(&both).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    assert!(matches!(error, BindingError::InvalidInput(_)));
    assert_eq!(ErrorObject::from(&error).kind, "InvalidInput");
}

#[test]
fn core_errors_keep_their_kind_and_fields() {
    let slow = SHOT.replace("\"muzzleVelocity\": 850", "\"muzzleVelocity\": -1");
    let input: ShotInput = read(&slow).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "InvalidParameter");
    assert_eq!(object.parameter, Some("muzzle velocity"));
    assert_eq!(object.value, Some(-1.0));
    assert_eq!(object.message, error.to_string());
}

#[test]
fn wind_boundary_sliding_keeps_its_fields() {
    // Practically unreachable through the bound wind models: it needs the
    // projectile to reach a discontinuity (a range-segment start, at least
    // 1e-9 m from the muzzle) at a horizontal speed that the wind beyond
    // stops within about 1e-13 m, so the mapping is checked on a
    // constructed error.
    let error = BindingError::Core(openballistics::Error::WindBoundarySliding {
        horizontal_range_m: 12.5,
        time_s: 0.25,
    });
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "WindBoundarySliding");
    assert_eq!(object.horizontal_range, Some(12.5));
    assert_eq!(object.time, Some(0.25));
    assert_eq!(object.message, error.to_string());
}

const SPIN_SHOT: &str = r#"{
    "projectile": {
        "drag": { "kind": "table", "points": [[0, 0.14], [1, 0.43], [2.5, 0.32]] },
        "mass": 0.0109,
        "diameter": 0.0078232,
        "formFactor": 1.0,
        "spin": {
            "mass": 0.0109,
            "diameter": 0.0078232,
            "axialMomentOfInertia": 7.2e-8,
            "transverseMomentOfInertia": 5.4e-7,
            "twist": { "length": 0.3048, "direction": "right" },
            "spinDamping": { "points": [[0, -0.015], [2.5, -0.007]] },
            "overturningMoment": { "points": [[0, 3.0], [2.5, 2.6]], "interpolation": "linear" },
            "liftForce": { "points": [[0, 1.7], [2.5, 2.8]] },
            "pitchDamping": { "points": [[0, 1.2], [1.2, -3.6], [2.5, -8.2]] },
            "magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }
        }
    },
    "atmosphere": { "kind": "standard" },
    "muzzleVelocity": 800,
    "elevation": 0.002,
    "wind": { "kind": "constant", "crossrange": 4, "vertical": 0.5 },
    "earthRotation": { "latitude": 0.8, "azimuth": 1.2 },
    "aerodynamicJump": true,
    "integrator": { "kind": "adaptive", "spinTolerance": 1e-8 }
}"#;

fn core_spin_shot() -> Shot<DragTable, StandardAtmosphere> {
    core_spin_shot_with(|spin| spin, Model::PointMass)
}

fn core_spin_shot_with(
    extra: impl Fn(SpinProperties) -> SpinProperties,
    model: Model,
) -> Shot<DragTable, StandardAtmosphere> {
    let drag = DragTable::new(&[(0.0, 0.14), (1.0, 0.43), (2.5, 0.32)]).unwrap();
    let d = Length::from_meters(0.007_823_2);
    let m = Mass::from_kilograms(0.0109);
    let spin = SpinProperties::new(
        m,
        d,
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(5.4e-7),
        Twist::right_hand(Length::from_meters(0.3048)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(CoefficientTable::new(&[(0.0, -0.015), (2.5, -0.007)]).unwrap())
    .with_overturning_moment(
        CoefficientTable::with_interpolation(&[(0.0, 3.0), (2.5, 2.6)], Interpolation::Linear)
            .unwrap(),
    )
    .with_lift_force(CoefficientTable::new(&[(0.0, 1.7), (2.5, 2.8)]).unwrap())
    .with_pitch_damping(CoefficientTable::new(&[(0.0, 1.2), (1.2, -3.6), (2.5, -8.2)]).unwrap())
    .with_magnus_moment(CoefficientTable::new(&[(0.0, -2.6), (2.5, -0.3)]).unwrap());
    let spin = extra(spin);
    let projectile = Projectile::from_mass_and_diameter(drag, m, d, 1.0)
        .unwrap()
        .with_spin(spin);
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(800.0),
    )
    .with_elevation(Angle::from_radians(0.002))
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.5),
        Velocity::from_meters_per_second(4.0),
    ))
    .with_earth_rotation(
        EarthRotation::new(Angle::from_radians(0.8), Angle::from_radians(1.2)).unwrap(),
    )
    .with_aerodynamic_jump(true)
    // The input gives only the spin tolerance; the others keep the
    // documented defaults.
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-10)
            .with_position(Length::from_meters(1e-9))
            .with_velocity(Velocity::from_meters_per_second(1e-9))
            .with_spin(AngularVelocity::from_radians_per_second(1e-8)),
    ))
    .with_model(model)
}

#[test]
fn spin_shot_equals_the_core_result() {
    let input: ShotInput = read(SPIN_SHOT).unwrap();
    let ranges = [0.0, 200.0, 600.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let core = core_spin_shot().trajectory(&ranges).unwrap();
    assert_eq!(bound.len(), core.len());
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.time.to_bits(), c.time.seconds().to_bits());
        assert_eq!(b.height.to_bits(), c.height.meters().to_bits());
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.spin_rate.map(f64::to_bits),
            c.spin_rate.map(|w| w.radians_per_second().to_bits())
        );
        assert_eq!(
            b.gyroscopic_stability.map(f64::to_bits),
            c.gyroscopic_stability.map(f64::to_bits)
        );
        assert_eq!(
            b.dynamic_stability.map(f64::to_bits),
            c.dynamic_stability.map(f64::to_bits)
        );
        assert!(b.spin_rate.is_some() && b.dynamic_stability.is_some());
    }
}

#[test]
fn spin_errors_keep_their_kind_and_fields() {
    let no_lift = SPIN_SHOT.replace(r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]] },"#, "");
    let input: ShotInput = read(&no_lift).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "MissingProjectileData");
    assert!(object.data.is_some());
    let bad_table = SPIN_SHOT.replace("[[0, -0.015], [2.5, -0.007]]", "[[0, -0.015]]");
    let input: ShotInput = read(&bad_table).unwrap();
    let object = ErrorObject::from(&api::trajectory(&input, &[100.0]).unwrap_err());
    assert_eq!(object.kind, "InvalidCoefficientTable");
    assert_eq!(object.row, Some(0));
    let slow = SPIN_SHOT.replace("\"length\": 0.3048", "\"length\": 1.5");
    let input: ShotInput = read(&slow).unwrap();
    let object = ErrorObject::from(&api::trajectory(&input, &[100.0]).unwrap_err());
    assert_eq!(object.kind, "GyroscopicallyUnstable");
    assert!(object.stability_factor.unwrap() < 1.0);
    let typo = SPIN_SHOT.replace("\"direction\": \"right\"", "\"direction\": \"clockwise\"");
    assert!(read::<ShotInput>(&typo).is_err());
}

#[test]
fn modified_point_mass_shot_equals_the_core_result() {
    let extra = r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] },
            "magnusForce": { "points": [[0, 0.4], [2.5, 0.2]], "interpolation": "linear" },
            "yawDrag": { "points": [[0, 2.9], [2.5, 4.4]] },
            "overturningMomentYawTerm": { "points": [[0, -4.3], [2.5, -4.4]] },
            "yawDependentMagnusMoment": { "rows": [
                { "mach": 0, "points": [[0, -2.6], [0.1, 0.06]] },
                { "mach": 2.5, "points": [[0, -0.33], [0.05, 0.1]] }
            ] }"#;
    let core_extra = |spin: SpinProperties| {
        spin.with_magnus_force(
            CoefficientTable::with_interpolation(&[(0.0, 0.4), (2.5, 0.2)], Interpolation::Linear)
                .unwrap(),
        )
        .with_yaw_drag(CoefficientTable::new(&[(0.0, 2.9), (2.5, 4.4)]).unwrap())
        .with_overturning_moment_yaw_term(
            CoefficientTable::new(&[(0.0, -4.3), (2.5, -4.4)]).unwrap(),
        )
        .with_yaw_dependent_magnus_moment(
            YawCoefficientTable::new(&[
                (
                    0.0,
                    [
                        (Angle::from_radians(0.0), -2.6),
                        (Angle::from_radians(0.1), 0.06),
                    ],
                ),
                (
                    2.5,
                    [
                        (Angle::from_radians(0.0), -0.33),
                        (Angle::from_radians(0.05), 0.1),
                    ],
                ),
            ])
            .unwrap(),
        )
    };
    let ranges = [0.0, 200.0, 600.0];
    let core_ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    for (name, variant) in [
        (None, YawOfRepose::LieskeReiter),
        (Some("lieskeReiter"), YawOfRepose::LieskeReiter),
        (Some("classical"), YawOfRepose::Classical),
        (Some("bradley"), YawOfRepose::Bradley),
    ] {
        let model = match name {
            None => r#""model": { "kind": "modifiedPointMass" },"#.to_string(),
            Some(n) => {
                format!(r#""model": {{ "kind": "modifiedPointMass", "yawOfRepose": "{n}" }},"#)
            }
        };
        let json = SPIN_SHOT
            .replace(
                r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
                extra,
            )
            .replace(
                r#""aerodynamicJump": true,"#,
                &format!("{model} \"aerodynamicJump\": true,"),
            );
        let input: ShotInput = read(&json).unwrap();
        let bound = api::trajectory(&input, &ranges).unwrap();
        let core = core_spin_shot_with(
            core_extra,
            Model::ModifiedPointMass {
                yaw_of_repose: variant,
            },
        )
        .trajectory(&core_ranges)
        .unwrap();
        for (b, c) in bound.iter().zip(&core) {
            assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
            assert_eq!(b.height.to_bits(), c.height.meters().to_bits());
            assert_eq!(
                b.yaw_of_repose.map(f64::to_bits),
                c.yaw_of_repose.map(|a| a.radians().to_bits())
            );
            assert_eq!(
                b.yaw_of_repose_vertical.map(f64::to_bits),
                c.yaw_of_repose_vertical.map(|a| a.radians().to_bits())
            );
            assert_eq!(
                b.yaw_of_repose_horizontal.map(f64::to_bits),
                c.yaw_of_repose_horizontal.map(|a| a.radians().to_bits())
            );
            assert!(b.yaw_of_repose.is_some());
        }
    }
    // The point-mass model can be named explicitly.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "pointMass" }, "aerodynamicJump": true,"#,
    );
    let bound = api::trajectory(&read(&json).unwrap(), &ranges).unwrap();
    assert!(bound.iter().all(|p| p.yaw_of_repose.is_none()));
    // A missing table is reported by name, an unknown formula rejected.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "modifiedPointMass" }, "aerodynamicJump": true,"#,
    );
    let object = ErrorObject::from(&api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err());
    assert_eq!(object.kind, "MissingProjectileData");
    assert!(object.data.unwrap().contains("Magnus force"));
    // The yaw-of-repose limit is passed through.
    let json = SPIN_SHOT
        .replace(
            r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
            extra,
        )
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "classical" }, "aerodynamicJump": true,"#,
        );
    assert!(read::<ShotInput>(&json).is_err());
    let json = SPIN_SHOT
        .replace(r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#, extra)
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "modifiedPointMass" }, "yawOfReposeLimit": 1e-9, "aerodynamicJump": true,"#,
        );
    let object = ErrorObject::from(&api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err());
    assert_eq!(object.kind, "YawOfReposeTooLarge");
    assert!((object.max.unwrap() - 1e-9).abs() < 1e-20);
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "modifiedPointMass", "yawOfRepose": "empirical" }, "aerodynamicJump": true,"#,
    );
    assert!(read::<ShotInput>(&json).is_err());
}

#[test]
fn six_degree_of_freedom_shot_equals_the_core_result() {
    let extra = r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] },
            "magnusForce": { "points": [[0, 0.3], [2.5, 0.1]] },
            "pitchDampingForce": { "points": [[0, 0.2], [2.5, -0.4]] },
            "yawDrag": { "points": [[0, 2.9], [2.5, 4.4]] },
            "overturningMomentYawTerm": { "points": [[0, -4.3], [2.5, -4.4]] }"#;
    let json = SPIN_SHOT
        .replace(
            r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
            extra,
        )
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "sixDegreesOfFreedom", "pitch": 0.001, "yaw": -0.002,
                "angularVelocityAboutY": 12.0, "angularVelocityAboutZ": -3.0 },"#,
        )
        .replace(
            r#""spinTolerance": 1e-8"#,
            r#""spinTolerance": 1e-8, "axisTolerance": 1e-9, "angularMomentumTolerance": 1e-8"#,
        );
    let input: ShotInput = read(&json).unwrap();
    let ranges = [100.0, 200.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let launch = SixDofLaunch::default()
        .with_pitch(Angle::from_radians(0.001))
        .with_yaw(Angle::from_radians(-0.002))
        .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(12.0))
        .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(-3.0));
    let core = core_spin_shot_with(
        |spin| {
            spin.with_magnus_force(CoefficientTable::new(&[(0.0, 0.3), (2.5, 0.1)]).unwrap())
                .with_pitch_damping_force(
                    CoefficientTable::new(&[(0.0, 0.2), (2.5, -0.4)]).unwrap(),
                )
                .with_yaw_drag(CoefficientTable::new(&[(0.0, 2.9), (2.5, 4.4)]).unwrap())
                .with_overturning_moment_yaw_term(
                    CoefficientTable::new(&[(0.0, -4.3), (2.5, -4.4)]).unwrap(),
                )
        },
        Model::SixDegreesOfFreedom(launch),
    )
    .with_aerodynamic_jump(false)
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_spin(AngularVelocity::from_radians_per_second(1e-8))
            .with_axis(1e-9)
            .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-8)),
    ))
    .trajectory(&ranges.map(Length::from_meters))
    .unwrap();
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.angle_of_attack.map(f64::to_bits),
            c.angle_of_attack.map(|a| a.radians().to_bits())
        );
        assert_eq!(
            b.angle_of_attack_vertical.map(f64::to_bits),
            c.angle_of_attack_vertical.map(|a| a.radians().to_bits())
        );
        assert_eq!(
            b.angle_of_attack_horizontal.map(f64::to_bits),
            c.angle_of_attack_horizontal.map(|a| a.radians().to_bits())
        );
        assert_eq!(b.axis, c.axis);
        assert_eq!(
            b.angular_velocity,
            c.angular_velocity
                .map(|w| w.map(|x| x.radians_per_second()))
        );
        assert_eq!(b.axis_length_error, c.axis_length_error);
        assert!(b.angle_of_attack.is_some());
    }
    // A missing table is reported by name.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "sixDegreesOfFreedom" },"#,
    );
    let error = api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err();
    assert!(
        format!("{error:?}").contains("MissingProjectileData"),
        "{error:?}"
    );
}

#[test]
fn truing_equals_the_core_result() {
    use openballistics::truing::{Configuration, Observation, Truing};
    use openballistics_wasm::analysis::{self, ConfigurationInput, TruingInput};
    // Observations from the same shot fired 10 m/s slower.
    let m = Length::from_meters;
    let slower = Shot::new(
        core_shot().projectile().clone(),
        core_shot_atmosphere(),
        Velocity::from_meters_per_second(840.0),
    )
    .with_elevation(Angle::from_radians(0.003))
    .with_sight_height(m(0.05))
    .with_muzzle_altitude(m(800.0))
    .with_cant(Angle::from_radians(0.01))
    .with_wind(Wind::from_clock(Velocity::from_meters_per_second(4.0), 2.5));
    let p = slower.trajectory(&[m(100.0), m(200.0), m(300.0)]).unwrap();
    let (h1, h3, w3) = (
        p[0].height_above_line_of_sight.meters(),
        p[2].height_above_line_of_sight.meters(),
        p[2].windage.meters(),
    );
    let (v2, t3) = (p[1].velocity.meters_per_second(), p[2].time.seconds());
    let configuration: ConfigurationInput = read(&format!(
        r#"{{ "shot": {SHOT}, "observations": [
            {{ "distance": 100, "kind": "height", "value": {h1}, "uncertainty": 0.005 }},
            {{ "distance": 300, "kind": "height", "value": {h3}, "uncertainty": 0.005 }},
            {{ "distance": 300, "kind": "windage", "value": {w3}, "uncertainty": 0.005 }},
            {{ "distance": 200, "kind": "velocity", "value": {v2}, "uncertainty": 1 }},
            {{ "distance": 300, "kind": "timeOfFlight", "value": {t3}, "uncertainty": 0.001 }}
        ] }}"#
    ))
    .unwrap();
    let settings: TruingInput =
        read(r#"{ "muzzleVelocity": true, "ballisticCoefficientScale": true }"#).unwrap();
    // The values as parsed (JSON parsing may differ from the literals in
    // the last place; JavaScript passes numbers exactly).
    let parsed: Vec<f64> = configuration.observations.iter().map(|o| o.value).collect();
    let (h1, h3, w3, v2, t3) = (parsed[0], parsed[1], parsed[2], parsed[3], parsed[4]);
    let got = analysis::fit_truing(&[configuration], &settings).unwrap();
    let mps = Velocity::from_meters_per_second;
    let observations = [
        Observation::height(m(100.0), m(h1), m(0.005)),
        Observation::height(m(300.0), m(h3), m(0.005)),
        Observation::windage(m(300.0), m(w3), m(0.005)),
        Observation::velocity(m(200.0), mps(v2), mps(1.0)),
        Observation::time_of_flight(
            m(300.0),
            openballistics::units::Time::from_seconds(t3),
            openballistics::units::Time::from_seconds(0.001),
        ),
    ];
    let shot = core_shot();
    let expected = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    assert_eq!(got.estimates.len(), 2);
    let v = expected.muzzle_velocity().unwrap();
    let k = expected.ballistic_coefficient_scale().unwrap();
    assert_eq!(got.estimates[0].value, v.value.meters_per_second());
    assert_eq!(
        got.estimates[0].standard_error,
        v.standard_error.meters_per_second()
    );
    assert_eq!(got.estimates[1].value, k.value);
    assert_eq!(got.estimates[1].standard_error, k.standard_error);
    assert_eq!(got.chi_squared, expected.chi_squared);
    // The slower shot is recovered.
    assert!((got.estimates[0].value - 840.0).abs() < 1e-5);
}

fn core_shot_atmosphere() -> SiteAtmosphere {
    SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(800.0),
        Pressure::from_pascals(92_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.4),
    ))
    .unwrap()
}

#[test]
fn analysis_inputs_are_checked() {
    use openballistics_wasm::analysis::{self, AnalysisInput, TruingInput};
    assert!(read::<TruingInput>(r#"{ "muzzleVelocity": true, "knots": [1, 2] }"#).is_err());
    assert!(
        read::<AnalysisInput>(&format!(
            r#"{{ "shot": {SHOT}, "target": {{ "distance": 100, "shape": {{ "kind": "circle", "radius": 1 }} }},
                 "inputs": {{ "muzzleVelocity": {{ "kind": "normal", "mean": 850, "sd": 1 }} }} }}"#
        ))
        .is_err()
    );
    let input: AnalysisInput = read(&format!(
        r#"{{ "shot": {SHOT}, "target": {{ "distance": 100, "shape": {{ "kind": "circle", "radius": 1 }} }},
             "inputs": {{ "muzzleVelocity": {{ "kind": "normal", "mean": 850, "standardDeviation": 1 }} }} }}"#
    ))
    .unwrap();
    for seed in [-1.0, 0.5, 1e16, f64::NAN] {
        assert!(matches!(
            analysis::monte_carlo(&input, 4.0, seed, &[]),
            Err(BindingError::InvalidInput(_))
        ));
    }
    let a = analysis::monte_carlo(&input, 4.0, 7.0, &[0.5]).unwrap();
    let b = analysis::monte_carlo(&input, 4.0, 7.0, &[0.5]).unwrap();
    assert_eq!(a, b);
    let error = analysis::monte_carlo(&input, 1.0, 7.0, &[]).unwrap_err();
    assert_eq!(ErrorObject::from(&error).kind, "InvalidParameter");
}

#[test]
fn drag_estimate_equals_the_core_result() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry, estimate_drag};
    use openballistics_wasm::input::ProjectileGeometryInput;

    let input: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.155, "totalLength": 5.65, "noseLength": 3.01,
             "headshape": 0.5, "boundaryLayer": "turbulentTurbulent",
             "boattailLength": 0.58, "baseDiameter": 0.848, "meplatDiameter": 0.09,
             "bandDiameter": 1.02 }"#,
    )
    .unwrap();
    let mach = [0.7, 1.0, 2.5];
    let output = api::estimate_drag(&input, &mach).unwrap();
    let core = ProjectileGeometry::new(
        Length::from_meters(0.155),
        5.65,
        3.01,
        0.5,
        BoundaryLayer::TurbulentTurbulent,
    )
    .unwrap()
    .with_boattail(0.58, 0.848)
    .unwrap()
    .with_meplat_diameter(0.09)
    .unwrap()
    .with_band_diameter(1.02)
    .unwrap();
    let expected = estimate_drag(&core, &mach).unwrap();
    for (o, c) in output.components.iter().zip(expected.components()) {
        assert_eq!(o.total.to_bits(), c.total.to_bits());
        assert_eq!(o.head.to_bits(), c.head.to_bits());
        assert_eq!(
            o.base_pressure_ratio.to_bits(),
            c.base_pressure_ratio.to_bits()
        );
    }
    assert!(output.warnings.is_empty());

    // Half a boattail is invalid input; the unverified band keeps its kind.
    let half: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.155, "totalLength": 5.65, "noseLength": 3.01,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent", "boattailLength": 0.58 }"#,
    )
    .unwrap();
    assert!(matches!(
        api::estimate_drag(&half, &[2.0]),
        Err(BindingError::InvalidInput(_))
    ));
    let error = api::estimate_drag(&input, &[1.01]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "DragEstimateMachUnverified");
    assert_eq!(object.mach, Some(1.01));
    assert_eq!(object.min, Some(1.0));
}

#[test]
fn estimated_drag_table_guards_the_unverified_band() {
    use openballistics_wasm::input::{EstimatedDragTableOptions, ProjectileGeometryInput};

    let geometry: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00569, "totalLength": 5.48, "noseLength": 3.0,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 1.0, "baseDiameter": 0.754 }"#,
    )
    .unwrap();
    let band = api::unverified_mach_band(&geometry).unwrap();
    assert_eq!(band[0], 1.0);
    let spanning = [0.9, 1.0, 1.1, 2.0];
    let error =
        api::estimated_drag_table(&geometry, &spanning, EstimatedDragTableOptions::default())
            .unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "DragTableSpansUnverifiedBand");
    assert_eq!(object.max, Some(band[1]));
    let options: EstimatedDragTableOptions =
        read(r#"{ "interpolation": "linear", "interpolateUnverifiedBand": true }"#).unwrap();
    let table = api::estimated_drag_table(&geometry, &spanning, options).unwrap();
    assert_eq!(table.kind, "table");
    assert_eq!(table.interpolation, "linear");
    assert_eq!(table.points.len(), 4);
    let one_side =
        api::estimated_drag_table(&geometry, &[1.1, 2.0], EstimatedDragTableOptions::default())
            .unwrap();
    assert_eq!(one_side.interpolation, "monotoneCubic");

    // A zero-length boattail with a cylinder base means no boattail, as in
    // the core and its serde form.
    let none: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00569, "totalLength": 5.48, "noseLength": 3.0,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 0, "baseDiameter": 1 }"#,
    )
    .unwrap();
    assert!(api::estimate_drag(&none, &[2.0]).is_ok());
}

const JACKETED_BODY: &str = r#"{
    "profile": { "start": { "x": 0, "radius": 0 }, "segments": [
        { "kind": "arc", "x": 0.021, "radius": 0.00391, "arcRadius": 0.11, "curvature": "convex" },
        { "kind": "line", "x": 0.029, "radius": 0.00391 },
        { "kind": "line", "x": 0.0335, "radius": 0.0032 } ] },
    "density": 8900,
    "regions": [
        { "profile": { "start": { "x": 0.0065, "radius": 0.001 }, "segments": [
            { "kind": "tangentOgive", "x": 0.021, "radius": 0.0032 },
            { "kind": "line", "x": 0.0335, "radius": 0.0025 } ] }, "density": 11340 },
        { "profile": { "start": { "x": 0.031, "radius": 0.001 }, "segments": [
            { "kind": "arc", "x": 0.0335, "radius": 0.002, "arcRadius": 0.01, "curvature": "concave" } ] } },
        { "profile": { "start": { "x": 0.0325, "radius": 0.0005 }, "segments": [
            { "kind": "line", "x": 0.0335, "radius": 0.0005 } ] }, "density": 2700 }
    ]
}"#;

#[test]
fn mass_properties_equal_the_core_result() {
    use openballistics::estimation::{Body, Curvature, Profile};
    use openballistics::units::Density;
    use openballistics_wasm::input::BodyInput;

    let input: BodyInput = read(JACKETED_BODY).unwrap();
    let output = api::mass_properties(&input).unwrap();

    let m = Length::from_meters;
    let jacket = Profile::builder(m(0.0), m(0.0))
        .arc_to(m(0.021), m(0.00391), m(0.11), Curvature::Convex)
        .line_to(m(0.029), m(0.00391))
        .line_to(m(0.0335), m(0.0032))
        .build()
        .unwrap();
    let core = Profile::builder(m(0.0065), m(0.001))
        .tangent_ogive_to(m(0.021), m(0.0032))
        .line_to(m(0.0335), m(0.0025))
        .build()
        .unwrap();
    let cavity = Profile::builder(m(0.031), m(0.001))
        .arc_to(m(0.0335), m(0.002), m(0.01), Curvature::Concave)
        .build()
        .unwrap();
    let expected = Body::new(jacket, Density::from_kilograms_per_cubic_meter(8900.0))
        .unwrap()
        .with_insert(core, Density::from_kilograms_per_cubic_meter(11_340.0))
        .unwrap()
        .with_cavity(cavity)
        .unwrap()
        // A plug seated in the cavity: an insert added after the cavity
        // that contains it.
        .with_insert(
            Profile::builder(m(0.0325), m(0.0005))
                .line_to(m(0.0335), m(0.0005))
                .build()
                .unwrap(),
            Density::from_kilograms_per_cubic_meter(2700.0),
        )
        .unwrap()
        .mass_properties();
    assert_eq!(output.mass.to_bits(), expected.mass().kilograms().to_bits());
    assert_eq!(
        output.volume.to_bits(),
        expected.volume().cubic_meters().to_bits()
    );
    assert_eq!(
        output.center_of_gravity.to_bits(),
        expected.center_of_gravity().meters().to_bits()
    );
    assert_eq!(
        output.center_of_gravity_from_base.to_bits(),
        expected.center_of_gravity_from_base().meters().to_bits()
    );
    assert_eq!(
        output.axial_moment_of_inertia.to_bits(),
        expected
            .axial_moment_of_inertia()
            .kilogram_square_meters()
            .to_bits()
    );
    assert_eq!(
        output.transverse_moment_of_inertia.to_bits(),
        expected
            .transverse_moment_of_inertia()
            .kilogram_square_meters()
            .to_bits()
    );
}

#[test]
fn mass_property_errors_keep_their_kind_and_fields() {
    use openballistics_wasm::input::BodyInput;

    // An unknown segment kind and an unknown field are invalid input.
    assert!(read::<BodyInput>(&JACKETED_BODY.replace("tangentOgive", "spline")).is_err());
    assert!(
        read::<BodyInput>(
            &JACKETED_BODY.replace("\"density\": 8900", "\"density\": 8900, \"mass\": 1")
        )
        .is_err()
    );
    // A core that pokes through the jacket.
    let poking: BodyInput = read(&JACKETED_BODY.replace(
        "\"x\": 0.0335, \"radius\": 0.0025",
        "\"x\": 0.0335, \"radius\": 0.0035",
    ))
    .unwrap();
    let object = ErrorObject::from(&api::mass_properties(&poking).unwrap_err());
    assert_eq!(object.kind, "RegionNotNested");
    assert!(object.reason.is_some());
    let x = object.axial_position.unwrap();
    assert!(x > 0.021 && x <= 0.0335);
    // A profile whose radius is negative.
    let negative: BodyInput = read(&JACKETED_BODY.replace(
        "\"x\": 0.029, \"radius\": 0.00391",
        "\"x\": 0.029, \"radius\": -0.00391",
    ))
    .unwrap();
    let object = ErrorObject::from(&api::mass_properties(&negative).unwrap_err());
    assert_eq!(object.kind, "InvalidParameter");
    assert_eq!(object.parameter, Some("profile radius"));
}

#[test]
fn profile_from_geometry_equals_the_core_result() {
    use openballistics::estimation::{BoundaryLayer, Profile, ProfileSegment, ProjectileGeometry};
    use openballistics_wasm::input::{BodyInput, ProjectileGeometryInput};

    let geometry: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00569, "totalLength": 5.48, "noseLength": 3.0,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 1.0, "baseDiameter": 0.754, "meplatDiameter": 0.06 }"#,
    )
    .unwrap();
    let output = api::profile_from_geometry(&geometry).unwrap();
    let core = Profile::from_geometry(
        &ProjectileGeometry::new(
            Length::from_meters(0.00569),
            5.48,
            3.0,
            0.5,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_boattail(1.0, 0.754)
        .unwrap()
        .with_meplat_diameter(0.06)
        .unwrap(),
    )
    .unwrap();
    assert_eq!(
        output.start.radius.to_bits(),
        core.start_radius().meters().to_bits()
    );
    assert_eq!(output.segments.len(), 3);
    let ProfileSegment::Arc { arc_radius, .. } = core.segments()[0] else {
        panic!("expected an arc");
    };
    assert_eq!(output.segments[0].kind, "arc");
    assert_eq!(output.segments[0].curvature, Some("convex"));
    assert_eq!(
        output.segments[0].arc_radius.unwrap().to_bits(),
        arc_radius.meters().to_bits()
    );
    assert_eq!(output.segments[2].kind, "line");
    assert_eq!(
        output.segments[2].x.to_bits(),
        core.end_x().meters().to_bits()
    );

    // The output has the shape of the profile input: it reads back and
    // gives the same body.
    let json = serde_json::to_string(&output).unwrap();
    let body: BodyInput = read(&format!(r#"{{ "profile": {json}, "density": 8900 }}"#)).unwrap();
    let properties = api::mass_properties(&body).unwrap();
    let expected = openballistics::estimation::Body::new(
        core,
        openballistics::units::Density::from_kilograms_per_cubic_meter(8900.0),
    )
    .unwrap()
    .mass_properties();
    let relative = (properties.mass - expected.mass().kilograms()) / expected.mass().kilograms();
    assert!(relative.abs() < 1e-15);

    // A rotating band is refused, with the core's error.
    let banded: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.155, "totalLength": 5.65, "noseLength": 3.01,
             "headshape": 0.5, "boundaryLayer": "turbulentTurbulent", "bandDiameter": 1.02 }"#,
    )
    .unwrap();
    let object = ErrorObject::from(&api::profile_from_geometry(&banded).unwrap_err());
    assert_eq!(object.kind, "InvalidParameter");
    assert_eq!(object.parameter, Some("band diameter"));
}

#[test]
fn body_regions_are_ordered_and_a_missing_density_is_a_cavity() {
    use openballistics_wasm::input::BodyInput;

    let cylinder = |a: f64, b: f64, r: f64| {
        format!(
            r#"{{ "start": {{ "x": {a}, "radius": {r} }}, "segments": [ {{ "kind": "line", "x": {b}, "radius": {r} }} ] }}"#
        )
    };
    let body = |regions: &str| {
        format!(
            r#"{{ "profile": {}, "density": 8900, "regions": [ {regions} ] }}"#,
            cylinder(0.0, 10.0, 1.0)
        )
    };
    // A cavity r = 0.5 on [6, 10], then a plug r = 0.3 on [8, 10] in it.
    // Mass: π (8900·(10 − 0.25·4) + 1100·0.09·2).
    let cavity = format!(r#"{{ "profile": {} }}"#, cylinder(6.0, 10.0, 0.5));
    let plug = format!(
        r#"{{ "profile": {}, "density": 1100 }}"#,
        cylinder(8.0, 10.0, 0.3)
    );
    let input: BodyInput = read(&body(&format!("{cavity}, {plug}"))).unwrap();
    let mass = api::mass_properties(&input).unwrap().mass;
    let expected = core::f64::consts::PI * (8900.0 * 9.0 + 1100.0 * 0.18);
    assert!(((mass - expected) / expected).abs() < 1e-14);
    // A null density is a cavity too, as null is absent for every optional
    // field read by this binding.
    let null_cavity = format!(
        r#"{{ "profile": {}, "density": null }}"#,
        cylinder(6.0, 10.0, 0.5)
    );
    let input: BodyInput = read(&body(&format!("{null_cavity}, {plug}"))).unwrap();
    assert_eq!(
        api::mass_properties(&input).unwrap().mass.to_bits(),
        mass.to_bits()
    );
    // The order matters: the plug cannot be added before the cavity that
    // will contain it (the cavity would then have to fit inside the plug).
    let input: BodyInput = read(&body(&format!("{plug}, {cavity}"))).unwrap();
    let object = ErrorObject::from(&api::mass_properties(&input).unwrap_err());
    assert_eq!(object.kind, "RegionNotNested");
    // The earlier separate lists are gone.
    assert!(read::<BodyInput>(&body("").replace("\"regions\"", "\"inserts\"")).is_err());
    assert!(read::<BodyInput>(&body("").replace("\"regions\"", "\"cavities\"")).is_err());
}

#[test]
fn radius_at_equals_the_core_result() {
    use openballistics::estimation::Profile;
    use openballistics_wasm::input::ProfileInput;

    let input: ProfileInput = read(
        r#"{ "start": { "x": 0, "radius": 0 }, "segments": [
            { "kind": "tangentOgive", "x": 0.03, "radius": 0.005 },
            { "kind": "line", "x": 0.04, "radius": 0.005 },
            { "kind": "line", "x": 0.04, "radius": 0.004 },
            { "kind": "line", "x": 0.05, "radius": 0.004 } ] }"#,
    )
    .unwrap();
    let m = Length::from_meters;
    let core = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(0.03), m(0.005))
        .line_to(m(0.04), m(0.005))
        .line_to(m(0.04), m(0.004))
        .line_to(m(0.05), m(0.004))
        .build()
        .unwrap();
    for x in [0.0, 0.01, 0.03, 0.045, 0.05] {
        let expected = core.radius_at(m(x)).unwrap().meters();
        assert_eq!(
            api::radius_at(&input, x).unwrap().unwrap().to_bits(),
            expected.to_bits()
        );
    }
    // At the step: the base side, and the nose side.
    assert_eq!(api::radius_at(&input, 0.04).unwrap(), Some(0.004));
    assert_eq!(api::radius_ahead_of(&input, 0.04).unwrap(), Some(0.005));
    // Outside the profile there is no radius.
    assert_eq!(api::radius_at(&input, 0.051).unwrap(), None);
    assert_eq!(api::radius_ahead_of(&input, -0.001).unwrap(), None);
}

#[test]
fn an_unsupported_result_is_an_error_object_not_a_nan() {
    use openballistics_wasm::error::BindingError;

    let object = ErrorObject::from(&BindingError::Unsupported("a new kind of segment"));
    assert_eq!(object.kind, "Other");
    assert!(object.message.contains("a new kind of segment"));
}

#[test]
fn spin73_estimate_is_the_core_estimate() {
    use openballistics::estimation::spin73::{
        Spin73Coefficient, Spin73Geometry, estimate_coefficients,
    };
    use openballistics_wasm::input::{
        Spin73CoefficientInput, Spin73GeometryInput, Spin73TableOptions,
    };

    let input: Spin73GeometryInput = read(
        r#"{ "referenceDiameter": 0.00782, "totalLength": 4.7, "noseLength": 2.3,
             "boattailLength": 0.5, "centerOfGravity": 2.98 }"#,
    )
    .unwrap();
    let core = estimate_coefficients(
        &Spin73Geometry::new(Length::from_meters(0.00782), 4.7, 2.3, 2.98)
            .unwrap()
            .with_boattail(0.5)
            .unwrap(),
    );
    let output = api::estimate_spin73(&input).unwrap();
    assert_eq!(output.nodes.len(), 17);
    for (o, c) in output.nodes.iter().zip(core.nodes()) {
        assert_eq!(o.mach, c.mach);
        assert_eq!(o.spin_damping, c.spin_damping);
        assert_eq!(o.magnus_force, c.magnus_force);
        assert_eq!(o.magnus_center_of_pressure, c.magnus_center_of_pressure);
        assert_eq!(o.magnus_moment, c.magnus_moment);
        assert_eq!(o.pitch_damping, c.pitch_damping);
    }
    for (o, c) in output.report_rows.iter().zip(core.report_rows()) {
        assert_eq!(
            (o.mach, o.cypa, o.cpf, o.cnpa, o.cmq, o.clp),
            (c.mach, c.cypa, c.cpf, c.cnpa, c.cmq, c.clp)
        );
    }
    assert_eq!(output.warnings, ["caliberOutsideComparisons"]);
    assert!(!output.within_comparison_ranges);
    assert_eq!(output.available_mach_ranges.spin_damping, [(0.01, 5.0)]);
    assert_eq!(
        output.available_mach_ranges.pitch_damping,
        [(0.01, 1.05), (3.0, 5.0)]
    );

    // Tables: all Mach numbers, and a restricted interval.
    let table = api::spin73_coefficient_table(
        &input,
        Spin73CoefficientInput::MagnusMoment,
        Spin73TableOptions::default(),
    )
    .unwrap();
    assert_eq!(table.interpolation, "monotoneCubic");
    let core_table = core
        .coefficient_table(
            Spin73Coefficient::MagnusMoment,
            Interpolation::MonotoneCubic,
        )
        .unwrap();
    assert_eq!(table.points, core_table.points().collect::<Vec<_>>());
    let options: Spin73TableOptions =
        read(r#"{ "interpolation": "linear", "machRange": [3, 5] }"#).unwrap();
    let table =
        api::spin73_coefficient_table(&input, Spin73CoefficientInput::PitchDamping, options)
            .unwrap();
    assert_eq!(table.interpolation, "linear");
    assert_eq!(table.points.len(), 3);

    // The withheld error keeps its kind and fields.
    let error = api::spin73_coefficient_table(
        &input,
        Spin73CoefficientInput::PitchDamping,
        Spin73TableOptions::default(),
    )
    .unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "Spin73CoefficientWithheld");
    assert_eq!(
        object.coefficient,
        Some("the pitch damping moment coefficient")
    );
    assert_eq!((object.min, object.max), (Some(1.1), Some(2.5)));
    assert!(object.reason.is_some());
    assert_eq!(object.message, error.to_string());

    // A square base is the default, and unknown fields are rejected.
    let square: Spin73GeometryInput = read(
        r#"{ "referenceDiameter": 0.105, "totalLength": 5, "noseLength": 2.5,
             "centerOfGravity": 3 }"#,
    )
    .unwrap();
    assert_eq!(square.build().unwrap().boattail_length(), 0.0);
    assert!(
        read::<Spin73GeometryInput>(
            r#"{ "referenceDiameter": 0.105, "totalLength": 5, "noseLength": 2.5,
                 "centerOfGravity": 3, "baseDiameter": 0.8 }"#
        )
        .is_err()
    );
    // Stated meplat and band diameters are passed on and checked.
    let detailed: Spin73GeometryInput = read(
        r#"{ "referenceDiameter": 0.105, "totalLength": 5, "noseLength": 2.5,
             "centerOfGravity": 3, "meplatDiameter": 0.3, "bandDiameter": 1.06 }"#,
    )
    .unwrap();
    let built = detailed.build().unwrap();
    assert_eq!(built.meplat_diameter(), Some(0.3));
    assert_eq!(built.band_diameter(), Some(1.06));
    assert_eq!(
        api::estimate_spin73(&detailed).unwrap().warnings,
        ["meplatOutsideComparisons", "bandOutsideComparisons"]
    );
    assert_eq!(square.build().unwrap().meplat_diameter(), None);
    for (field, parameter) in [
        (r#""meplatDiameter": 0.36"#, "meplat diameter"),
        (r#""bandDiameter": 1.07"#, "band diameter"),
    ] {
        let wide: Spin73GeometryInput = read(&format!(
            r#"{{ "referenceDiameter": 0.105, "totalLength": 5, "noseLength": 2.5,
                 "centerOfGravity": 3, {field} }}"#
        ))
        .unwrap();
        let object = ErrorObject::from(&api::estimate_spin73(&wide).unwrap_err());
        assert_eq!(object.kind, "InvalidParameter");
        assert_eq!(object.parameter, Some(parameter));
    }
    let bad: Spin73GeometryInput = read(
        r#"{ "referenceDiameter": 0.105, "totalLength": 11, "noseLength": 2.5,
             "centerOfGravity": 3 }"#,
    )
    .unwrap();
    assert_eq!(
        ErrorObject::from(&api::estimate_spin73(&bad).unwrap_err()).kind,
        "InvalidParameter"
    );
}

#[test]
fn moore72_estimate_is_the_core_estimate() {
    use openballistics::drag::{DragModel, G7Drag};
    use openballistics::estimation::Profile;
    use openballistics::estimation::moore72::{
        MACH_NUMBERS, Moore72Geometry, coefficients_at, estimate_coefficients,
    };
    use openballistics_wasm::input::{
        Moore72CoefficientInput, Moore72GeometryInput, Moore72TableOptions,
    };
    use openballistics_wasm::output::Moore72WarningOutput;

    // A cone frustum nose, a cylinder and a boattail; one calibre = 0.1 m.
    let input: Moore72GeometryInput = read(
        r#"{ "kind": "profile",
             "profile": { "start": { "x": 0.0, "radius": 0.01 },
                          "segments": [ { "kind": "line", "x": 0.25, "radius": 0.05 },
                                        { "kind": "line", "x": 0.45, "radius": 0.05 },
                                        { "kind": "line", "x": 0.5, "radius": 0.04 } ] },
             "centerOfGravity": 0.29 }"#,
    )
    .unwrap();
    let m = Length::from_meters;
    let profile = Profile::builder(m(0.0), m(0.01))
        .line_to(m(0.25), m(0.05))
        .line_to(m(0.45), m(0.05))
        .line_to(m(0.5), m(0.04))
        .build()
        .unwrap();
    let geometry = Moore72Geometry::from_profile(&profile, m(0.29)).unwrap();
    assert_eq!(input.build().unwrap(), geometry);
    let core = estimate_coefficients(&geometry);
    let output = api::estimate_moore72(&input).unwrap();
    assert_eq!(output.nodes.len(), MACH_NUMBERS.len());
    for (o, c) in output.nodes.iter().zip(core.nodes()) {
        assert_eq!(
            (
                o.mach,
                o.normal_force_slope,
                o.center_of_pressure,
                o.pitching_moment_slope_about_nose,
                o.overturning_moment_slope,
                o.nose_normal_force_slope,
                o.afterbody_normal_force_slope,
                o.boattail_normal_force_slope,
                o.within_sample_mach_span,
            ),
            (
                c.mach,
                c.normal_force_slope,
                c.center_of_pressure,
                c.pitching_moment_slope_about_nose,
                c.overturning_moment_slope,
                c.nose_normal_force_slope,
                c.afterbody_normal_force_slope,
                c.boattail_normal_force_slope,
                c.within_sample_mach_span,
            )
        );
    }
    assert_eq!(output.mach_range, (0.0, 1.18));
    assert_eq!(output.sample_mach_span, (0.5, 1.05));
    assert_eq!(output.geometry.reference_diameter, 0.1);
    assert_eq!(output.geometry.nose_end_slope, geometry.nose_end_slope());
    assert_eq!(output.geometry.nose_volume, geometry.nose_volume());
    assert_eq!(output.geometry.effective_boattail_slope, -0.0872);
    assert_eq!(output.geometry.meplat_diameter, geometry.meplat_diameter());
    // The boattail slope is −0.2: limited, and the warning carries both.
    assert_eq!(output.warnings.len(), 2);
    match output.warnings[0] {
        Moore72WarningOutput::BoattailAngleLimited {
            given_slope,
            used_slope,
        } => {
            assert!((given_slope - -0.2).abs() < 1e-14);
            assert_eq!(used_slope, -0.0872);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(
        output.warnings[1],
        Moore72WarningOutput::AboveSampleMachSpan {
            above: 1.05,
            to: 1.18
        }
    );
    let json = serde_json::to_string(&output.warnings).unwrap();
    assert!(
        json.contains(r#"{"kind":"aboveSampleMachSpan","above":1.05,"to":1.18}"#),
        "{json}"
    );
    assert!(json.contains(r#""kind":"boattailAngleLimited","givenSlope":"#));

    let at = api::moore72_coefficients_at(&input, 0.83).unwrap();
    let core_at = coefficients_at(&geometry, 0.83).unwrap();
    assert_eq!(at.normal_force_slope, core_at.normal_force_slope);
    assert_eq!(
        at.overturning_moment_slope,
        core_at.overturning_moment_slope
    );
    assert_eq!(
        ErrorObject::from(&api::moore72_coefficients_at(&input, 1.19).unwrap_err()).kind,
        "MachOutOfRange"
    );

    // Tables.
    let moment = api::moore72_coefficient_table(
        &input,
        Moore72CoefficientInput::OverturningMoment,
        &Moore72TableOptions::default(),
    )
    .unwrap();
    assert_eq!(moment.interpolation, "monotoneCubic");
    assert_eq!(
        moment.points,
        core.overturning_moment_table(Interpolation::MonotoneCubic)
            .unwrap()
            .points()
            .collect::<Vec<_>>()
    );
    // The lift force takes the projectile: G7 with a ballistic coefficient
    // of 1500 kg/m² for 10 kg and 0.1 m, a form factor of 2/3.
    let options: Moore72TableOptions = read(
        r#"{ "projectile": { "drag": { "kind": "g7" }, "ballisticCoefficient": { "value": 1500 },
               "spin": { "mass": 10, "diameter": 0.1, "axialMomentOfInertia": 0.01,
                         "transverseMomentOfInertia": 0.1,
                         "twist": { "length": 2.5, "direction": "right" } } },
             "interpolation": "linear" }"#,
    )
    .unwrap();
    let lift = api::moore72_coefficient_table(&input, Moore72CoefficientInput::LiftForce, &options)
        .unwrap();
    assert_eq!(lift.interpolation, "linear");
    let spin = SpinProperties::new(
        Mass::from_kilograms(10.0),
        Length::from_meters(0.1),
        MomentOfInertia::from_kilogram_square_meters(0.01),
        MomentOfInertia::from_kilogram_square_meters(0.1),
        Twist::right_hand(Length::from_meters(2.5)).unwrap(),
    )
    .unwrap();
    let projectile = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(1500.0)).unwrap(),
    )
    .with_spin(spin.clone());
    assert_eq!(
        lift.points,
        core.lift_force_table(&projectile, None, Interpolation::Linear)
            .unwrap()
            .points()
            .collect::<Vec<_>>()
    );
    // The drag taken off is the projectile's own: two thirds of G7.
    let first = lift.points[0];
    let expected = core.nodes()[0].normal_force_slope
        - G7Drag::new().drag_coefficient(0.0).unwrap() * 10.0 / (1500.0 * 0.1 * 0.1);
    assert!((first.1 - expected).abs() < 1e-14);
    // Velocity bands need the speed of sound.
    let banded_projectile = r#"{ "drag": { "kind": "g7" },
               "ballisticCoefficient": { "bands": [[0, 1400], [300, 1500]] },
               "spin": { "mass": 10, "diameter": 0.1, "axialMomentOfInertia": 0.01,
                         "transverseMomentOfInertia": 0.1,
                         "twist": { "length": 2.5, "direction": "right" } } }"#;
    let banded = format!(r#""projectile": {banded_projectile}"#);
    // The drag steps at the bound, which the default monotone cubic rule
    // cannot represent: it is refused.
    let options: Moore72TableOptions =
        read(&format!(r#"{{ {banded}, "speedOfSound": 340 }}"#)).unwrap();
    let error =
        api::moore72_coefficient_table(&input, Moore72CoefficientInput::LiftForce, &options)
            .unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "Moore72LiftForceStep");
    // The upper side of the bound, Mach 300/340.
    assert!((object.mach.unwrap() - 300.0 / 340.0).abs() < 2.5e-16);
    assert!(
        object
            .message
            .ends_with(r#"pass `interpolation: "linear"`"#)
    );
    assert!(!object.message.contains("NaN"));
    let options: Moore72TableOptions = read(&format!(
        r#"{{ {banded}, "speedOfSound": 340, "interpolation": "linear" }}"#
    ))
    .unwrap();
    let lift = api::moore72_coefficient_table(&input, Moore72CoefficientInput::LiftForce, &options)
        .unwrap();
    let bands = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_kilograms_per_square_meter(1400.0),
        ),
        (
            Velocity::from_meters_per_second(300.0),
            ArealDensity::from_kilograms_per_square_meter(1500.0),
        ),
    ])
    .unwrap();
    let projectile = Projectile::new(G7Drag::new(), bands).with_spin(spin);
    assert_eq!(
        lift.points,
        core.lift_force_table(
            &projectile,
            Some(Velocity::from_meters_per_second(340.0)),
            Interpolation::Linear
        )
        .unwrap()
        .points()
        .collect::<Vec<_>>()
    );
    // The grid, the two sides of the bound, and the two points of the G7
    // table that are not on the grid (Mach 0.975 and 1.025).
    assert_eq!(lift.points.len(), MACH_NUMBERS.len() + 4);
    // The projectile's own drag coefficient, through the binding: the
    // band of the airspeed, 10/(1400 × 0.01) and 10/(1500 × 0.01) of G7.
    let own: openballistics_wasm::input::ProjectileInput = read(banded_projectile).unwrap();
    let g7 = G7Drag::new().drag_coefficient(0.9).unwrap();
    assert_eq!(
        api::own_drag_coefficient(&own, 0.9, 299.0).unwrap(),
        projectile
            .own_drag_coefficient(0.9, Velocity::from_meters_per_second(299.0))
            .unwrap()
    );
    assert!((api::own_drag_coefficient(&own, 0.9, 299.0).unwrap() - g7 / 1.4).abs() < 1e-15);
    assert!((api::own_drag_coefficient(&own, 0.9, 300.0).unwrap() - g7 / 1.5).abs() < 1e-15);
    let options: Moore72TableOptions =
        read(&format!(r#"{{ {banded}, "interpolation": "linear" }}"#)).unwrap();
    let error =
        api::moore72_coefficient_table(&input, Moore72CoefficientInput::LiftForce, &options)
            .unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "Moore72SpeedOfSoundMissing");
    assert!(object.message.ends_with("give `speedOfSound` (m/s)"));
    // A drag model alone is not accepted.
    assert!(read::<Moore72TableOptions>(r#"{ "drag": { "kind": "g7" } }"#).is_err());
    // The lift force without a projectile is an invalid input.
    let error = api::moore72_coefficient_table(
        &input,
        Moore72CoefficientInput::LiftForce,
        &Moore72TableOptions::default(),
    )
    .unwrap_err();
    assert_eq!(ErrorObject::from(&error).kind, "InvalidInput");
    assert!(read::<Moore72TableOptions>(r#"{ "machRange": [0, 1] }"#).is_err());
}

#[test]
fn moore72_geometry_forms_reach_the_core_constructors() {
    use openballistics::estimation::moore72::Moore72Geometry;
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics_wasm::input::Moore72GeometryInput;

    let described: Moore72GeometryInput = read(
        r#"{ "kind": "geometry",
             "geometry": { "referenceDiameter": 0.1, "totalLength": 5.0, "noseLength": 2.5,
                           "headshape": 0.5, "boundaryLayer": "turbulentTurbulent",
                           "boattailLength": 0.5, "baseDiameter": 0.9, "meplatDiameter": 0.2 },
             "centerOfGravityCalibers": 2.9 }"#,
    )
    .unwrap();
    let core = ProjectileGeometry::new(
        Length::from_meters(0.1),
        5.0,
        2.5,
        0.5,
        BoundaryLayer::TurbulentTurbulent,
    )
    .unwrap()
    .with_boattail(0.5, 0.9)
    .unwrap()
    .with_meplat_diameter(0.2)
    .unwrap();
    assert_eq!(
        described.build().unwrap(),
        Moore72Geometry::from_geometry(&core, 2.9).unwrap()
    );

    let points = [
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
    ];
    let table: Moore72GeometryInput = read(
        r#"{ "kind": "points", "referenceDiameter": 0.127, "nosePointCount": 8,
             "points": [[0.0, 0.0828], [0.3950, 0.1711], [0.7900, 0.2498], [1.1849, 0.3188],
                        [1.5800, 0.3784], [1.9749, 0.4287], [2.3700, 0.4698], [2.7499, 0.5],
                        [4.1997, 0.5], [5.2, 0.3683]],
             "centerOfGravityCalibers": 2.9 }"#,
    )
    .unwrap();
    assert_eq!(
        table.build().unwrap(),
        Moore72Geometry::from_points(Length::from_meters(0.127), &points, 8, 2.9).unwrap()
    );

    let stated = r#"{ "kind": "dimensions", "referenceDiameter": 0.1, "noseLength": 2.5,
        "noseEndSlope": 0.16, "noseVolume": 0.81, "afterbodyLength": 2.0,
        "boattailLength": 0.5, "baseDiameter": 0.9, "centerOfGravityCalibers": 2.9"#;
    let plain: Moore72GeometryInput = read(&format!("{stated} }}")).unwrap();
    let core = Moore72Geometry::new(
        Length::from_meters(0.1),
        2.5,
        0.16,
        0.81,
        2.0,
        0.5,
        0.9,
        2.9,
    )
    .unwrap();
    assert_eq!(plain.build().unwrap(), core);
    let with_meplat: Moore72GeometryInput =
        read(&format!("{stated}, \"meplatDiameter\": 0.6 }}")).unwrap();
    assert_eq!(
        with_meplat.build().unwrap(),
        core.with_meplat_diameter(0.6).unwrap()
    );
    // A point count that is not a whole number is an invalid input.
    let fractional: Moore72GeometryInput = read(
        r#"{ "kind": "points", "referenceDiameter": 0.127, "nosePointCount": 7.5,
             "points": [[0.0, 0.1], [1.0, 0.5]], "centerOfGravityCalibers": 0.5 }"#,
    )
    .unwrap();
    assert_eq!(
        ErrorObject::from(&fractional.build().unwrap_err()).kind,
        "InvalidInput"
    );
    // An unknown field or kind is rejected.
    assert!(read::<Moore72GeometryInput>(&format!("{stated}, \"bandDiameter\": 1.02 }}")).is_err());
    assert!(read::<Moore72GeometryInput>(r#"{ "kind": "sketch" }"#).is_err());

    // A withheld body carries the feature and the reason.
    let long: Moore72GeometryInput = read(
        &stated
            .replace("\"afterbodyLength\": 2.0", "\"afterbodyLength\": 9.0")
            .add_close(),
    )
    .unwrap();
    let object = ErrorObject::from(&api::estimate_moore72(&long).unwrap_err());
    assert_eq!(object.kind, "Moore72GeometryWithheld");
    assert_eq!(object.feature, Some("an afterbody longer than 8 calibres"));
    assert!(object.reason.is_some());
    assert!(object.message.contains("not offered for"));
}

/// Closes a JSON object written without its last brace.
trait AddClose {
    fn add_close(self) -> String;
}

impl AddClose for String {
    fn add_close(mut self) -> String {
        self.push_str(" }");
        self
    }
}

/// The origin of a coefficient table crosses the binding in both
/// directions: a table given with an origin is marked with it in the core,
/// a table given without one is the caller's own, and every row of the
/// trajectory lists the coefficients whose table is borrowed or estimated.
#[test]
fn coefficient_origins_cross_the_binding() {
    use openballistics::stability::{CoefficientKind, CoefficientOrigin, EstimationMethod};

    let marked = SPIN_SHOT
        .replace(
            r#""spinDamping": { "points": [[0, -0.015], [2.5, -0.007]] }"#,
            r#""spinDamping": { "points": [[0, -0.015], [2.5, -0.007]],
                "origin": { "kind": "estimated", "method": "spin73" } }"#,
        )
        .replace(
            r#""overturningMoment": { "points": [[0, 3.0], [2.5, 2.6]], "interpolation": "linear" }"#,
            r#""overturningMoment": { "points": [[0, 3.0], [2.5, 2.6]], "interpolation": "linear",
                "origin": { "kind": "borrowed", "reference": "Reference A" } }"#,
        )
        .replace(
            r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]] }"#,
            r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]], "origin": { "kind": "given" } }"#,
        );
    assert_ne!(marked, SPIN_SHOT);
    let input: ShotInput = read(&marked).unwrap();
    let shot = input.build().unwrap();
    let spin = shot.projectile().spin().unwrap();
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::SpinDamping),
        Some(&CoefficientOrigin::Estimated {
            method: EstimationMethod::Spin73
        })
    );
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::OverturningMoment),
        Some(&CoefficientOrigin::Borrowed {
            reference: "Reference A".into()
        })
    );
    for kind in [CoefficientKind::LiftForce, CoefficientKind::PitchDamping] {
        assert_eq!(
            spin.coefficient_origin(kind),
            Some(&CoefficientOrigin::Given)
        );
    }

    // The rows: the marks change no number, and are listed.
    let ranges = [0.0, 200.0];
    let rows = api::trajectory(&input, &ranges).unwrap();
    let plain: ShotInput = read(SPIN_SHOT).unwrap();
    let plain_rows = api::trajectory(&plain, &ranges).unwrap();
    for (row, plain_row) in rows.iter().zip(&plain_rows) {
        assert_eq!(row.windage.to_bits(), plain_row.windage.to_bits());
        assert_eq!(row.height.to_bits(), plain_row.height.to_bits());
        let object = serde_json::to_value(row).unwrap();
        assert_eq!(
            object["coefficientOrigins"],
            serde_json::json!({ "borrowed": ["overturningMoment"], "estimated": ["spinDamping"], "fitted": [] })
        );
        // Without marks the lists are present and empty.
        let object = serde_json::to_value(plain_row).unwrap();
        assert_eq!(
            object["coefficientOrigins"],
            serde_json::json!({ "borrowed": [], "estimated": [], "fitted": [] })
        );
    }

    // An origin this binding does not know is rejected, not ignored.
    for bad in [
        r#""origin": { "kind": "measured" }"#,
        r#""origin": { "kind": "estimated" }"#,
        r#""origin": { "kind": "estimated", "method": "guess" }"#,
        r#""origin": { "kind": "borrowed" }"#,
        r#""origin": { "kind": "given", "reference": "x" }"#,
        r#""origin": "borrowed""#,
    ] {
        let json = SPIN_SHOT.replace(
            r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]] }"#,
            &format!(r#""liftForce": {{ "points": [[0, 1.7], [2.5, 2.8]], {bad} }}"#),
        );
        assert_ne!(json, SPIN_SHOT);
        assert!(read::<ShotInput>(&json).is_err(), "{bad}");
    }
}

/// The transfer of a moment coefficient, the normal force table and the
/// uncertainty of the shift are the core functions, with the tables read
/// and written in the shape of the coefficient table input.
#[test]
fn the_transfer_equals_the_core_result() {
    use openballistics::stability::{
        CenterOfGravityShift, CoefficientOrigin, normal_force_table, shift_uncertainty,
        transfer_moment_coefficient,
    };
    use openballistics_wasm::input::{CoefficientTableInput, InterpolationInput};

    let lift: CoefficientTableInput = read(
        r#"{ "points": [[0.5, 1.5], [1.0, 2.0], [2.0, 2.5]], "interpolation": "linear",
             "origin": { "kind": "borrowed", "reference": "Reference A" } }"#,
    )
    .unwrap();
    let drag: CoefficientTableInput =
        read(r#"{ "points": [[0.6, 0.25], [1.5, 0.45], [2.5, 0.3]], "interpolation": "linear" }"#)
            .unwrap();
    let moment: CoefficientTableInput = read(
        r#"{ "points": [[0.4, 3.0], [1.2, 3.4], [1.9, 2.8]], "interpolation": "linear",
             "origin": { "kind": "estimated", "method": "moore72" } }"#,
    )
    .unwrap();
    let linear = Interpolation::Linear;

    let core_normal =
        normal_force_table(&lift.build().unwrap(), &drag.build().unwrap(), linear).unwrap();
    let normal = api::normal_force_table(&lift, &drag, InterpolationInput::Linear).unwrap();
    assert_eq!(normal.points, core_normal.points().collect::<Vec<_>>());
    assert_eq!(normal.interpolation, "linear");
    // The common Mach interval, and the strongest origin of the two.
    assert_eq!(normal.points.first().unwrap().0, 0.6);
    assert_eq!(normal.points.last().unwrap().0, 2.0);
    assert_eq!(
        core_normal.origin(),
        &CoefficientOrigin::Borrowed {
            reference: "Reference A".into()
        }
    );
    let object = serde_json::to_value(&normal).unwrap();
    assert_eq!(
        object["origin"],
        serde_json::json!({ "kind": "borrowed", "reference": "Reference A" })
    );
    // The returned object reads back as the same table.
    let again: CoefficientTableInput = read(&object.to_string()).unwrap();
    assert_eq!(again.build().unwrap(), core_normal);

    let core_moved = transfer_moment_coefficient(
        &moment.build().unwrap(),
        &core_normal,
        CenterOfGravityShift::from_calibers(-0.125).unwrap(),
        linear,
    )
    .unwrap();
    let moved =
        api::transfer_moment_coefficient(&moment, &again, -0.125, InterpolationInput::Linear)
            .unwrap();
    assert_eq!(moved.points, core_moved.points().collect::<Vec<_>>());
    let object = serde_json::to_value(&moved).unwrap();
    assert_eq!(
        object["origin"],
        serde_json::json!({ "kind": "borrowed", "reference": "Reference A" })
    );
    // A table of the caller's own is written without an origin.
    let own = api::normal_force_table(&drag, &drag, InterpolationInput::Linear).unwrap();
    assert!(serde_json::to_value(&own).unwrap().get("origin").is_none());

    let core_uncertainty = shift_uncertainty(&core_normal, 0.03).unwrap();
    let uncertainty = api::shift_uncertainty(&again, 0.03).unwrap();
    assert_eq!(uncertainty.build().unwrap(), core_uncertainty);

    // Errors keep their kind and fields.
    let apart: CoefficientTableInput = read(r#"{ "points": [[2.5, 1.0], [3.0, 1.0]] }"#).unwrap();
    let error = api::normal_force_table(&lift, &apart, InterpolationInput::Linear).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "CoefficientTablesDoNotOverlap");
    assert_eq!(object.first, Some([0.5, 2.0]));
    assert_eq!(object.second, Some([2.5, 3.0]));
    assert_eq!(object.message, error.to_string());
    let object = ErrorObject::from(
        &api::transfer_moment_coefficient(&moment, &again, f64::NAN, InterpolationInput::Linear)
            .unwrap_err(),
    );
    assert_eq!(object.kind, "InvalidParameter");
    let object = ErrorObject::from(&api::shift_uncertainty(&again, 0.0).unwrap_err());
    assert_eq!(object.kind, "InvalidParameter");
}

/// The boattail angle is the core accessor, in radians.
#[test]
fn the_boattail_angle_is_the_core_value() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics_wasm::input::ProjectileGeometryInput;

    let input: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00782, "totalLength": 3.98, "noseLength": 2.26,
             "headshape": 0.9, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 0.51, "baseDiameter": 0.76 }"#,
    )
    .unwrap();
    let core = ProjectileGeometry::new(
        Length::from_meters(0.00782),
        3.98,
        2.26,
        0.9,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_boattail(0.51, 0.76)
    .unwrap();
    let angle = api::boattail_angle(&input).unwrap().unwrap();
    assert_eq!(
        angle.to_bits(),
        core.boattail_angle().unwrap().radians().to_bits()
    );
    // tan = 0.12/0.51.
    assert!((angle.tan() - 0.12 / 0.51).abs() < 1e-15);
    let flat: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00782, "totalLength": 3.98, "noseLength": 2.26,
             "headshape": 0.9, "boundaryLayer": "laminarTurbulent" }"#,
    )
    .unwrap();
    assert_eq!(api::boattail_angle(&flat).unwrap(), None);
}

/// The record of a shot, for the results that are plain numbers: the
/// same lists as on the rows of its trajectory.
#[test]
fn the_origins_of_a_shot_are_those_of_its_rows() {
    let marked = SPIN_SHOT.replace(
        r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]] }"#,
        r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]],
            "origin": { "kind": "borrowed", "reference": "Reference A" } }"#,
    );
    assert_ne!(marked, SPIN_SHOT);
    let input: ShotInput = read(&marked).unwrap();
    let origins = serde_json::to_value(api::coefficient_origins(&input).unwrap()).unwrap();
    assert_eq!(
        origins,
        serde_json::json!({ "borrowed": ["liftForce"], "estimated": [], "fitted": [] })
    );
    let rows = api::trajectory(&input, &[100.0]).unwrap();
    let row = rows.first().unwrap();
    assert_eq!(
        serde_json::to_value(row).unwrap()["coefficientOrigins"],
        origins
    );
    assert_eq!(
        input.build().unwrap().coefficient_origins(),
        api::coefficient_origins(&input).unwrap().0
    );
    let plain: ShotInput = read(SPIN_SHOT).unwrap();
    assert_eq!(
        serde_json::to_value(api::coefficient_origins(&plain).unwrap()).unwrap(),
        serde_json::json!({ "borrowed": [], "estimated": [], "fitted": [] })
    );
}

/// A fit of the lift-to-moment correction through the binding equals the
/// core fit of the same inputs bit for bit, the corrected table is the
/// core's and carries the fitted mark across the binding, and the settings
/// are checked. The tables are arbitrary constants (not data for any
/// bullet); the observations are the windages of the same shot with the
/// lift force table multiplied by 1.2, which the fit must return.
#[test]
fn spin_drift_truing_crosses_the_binding() {
    use openballistics::truing::{Configuration, LiftMomentCorrection, Observation, Truing};
    use openballistics_wasm::analysis::{
        self, ConfigurationInput, LiftMomentCorrectionInput, TruingInput,
    };
    use openballistics_wasm::input::SpinInput;

    let table = |value: f64, extra: &str| {
        format!(r#"{{ "points": [[0, {value}], [5, {value}]], "interpolation": "linear"{extra} }}"#)
    };
    let spin_json = |lift: &str| {
        format!(
            r#"{{ "mass": 0.0109, "diameter": 0.0078, "axialMomentOfInertia": 7.2e-8,
                 "transverseMomentOfInertia": 5.4e-7,
                 "twist": {{ "length": 0.3048, "direction": "right" }},
                 "spinDamping": {}, "liftForce": {lift}, "overturningMoment": {},
                 "magnusForce": {}, "magnusMoment": {} }}"#,
            table(-0.012, ""),
            table(3.0, ""),
            table(-0.3, ""),
            table(-0.5, "")
        )
    };
    let borrowed = r#", "origin": { "kind": "borrowed", "reference": "Reference A" }"#;
    let shot_json = |lift: &str| {
        format!(
            r#"{{ "projectile": {{ "drag": {{ "kind": "constant", "dragCoefficient": 0.3 }},
                   "mass": 0.0109, "diameter": 0.0078, "formFactor": 1, "spin": {} }},
                 "atmosphere": {{ "kind": "standard" }}, "muzzleVelocity": 800,
                 "elevation": 0.004,
                 "model": {{ "kind": "modifiedPointMass", "yawOfRepose": "lieskeReiter" }},
                 "earthRotation": {{ "latitude": 0.8, "azimuth": 1.5 }} }}"#,
            spin_json(lift)
        )
    };
    let nominal = shot_json(&table(2.0, borrowed));
    let truth: ShotInput = read(&shot_json(&table(2.4, ""))).unwrap();
    let ranges: Vec<Length> = [200.0, 400.0, 600.0]
        .iter()
        .map(|&x| Length::from_meters(x))
        .collect();
    let rows = api::trajectory(&truth, &[200.0, 400.0, 600.0]).unwrap();
    let observations: Vec<String> = rows
        .iter()
        .map(|row| {
            format!(
                r#"{{ "distance": {}, "kind": "windage", "value": {:e}, "uncertainty": 0.001 }}"#,
                row.range, row.windage
            )
        })
        .collect();
    let configuration: ConfigurationInput = read(&format!(
        r#"{{ "shot": {nominal}, "observations": [{}] }}"#,
        observations.join(", ")
    ))
    .unwrap();
    let settings: TruingInput = read(
        r#"{ "liftMomentCorrection": { "kind": "liftForceScale" }, "windageOffset": true,
             "crosswindUncertainties": [0.05] }"#,
    )
    .unwrap();
    let got = analysis::fit_truing(core::slice::from_ref(&configuration), &settings).unwrap();
    let precision =
        analysis::expected_truing_precision(core::slice::from_ref(&configuration), &settings)
            .unwrap();

    // The core fit of the same shot and the same parsed observations.
    let shot = configuration.shot.build().unwrap();
    let core_observations: Vec<Observation> = configuration
        .observations
        .iter()
        .zip(&ranges)
        .map(|(o, &distance)| {
            Observation::windage(
                distance,
                Length::from_meters(o.value),
                Length::from_meters(0.001),
            )
        })
        .collect();
    let truing = Truing::new()
        .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
        .with_windage_offset(true)
        .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(0.05));
    let configurations = [Configuration::new(&shot, &core_observations)];
    let expected = truing.fit(&configurations).unwrap();
    let k = expected.lift_force_scale().unwrap();
    let offset = expected.windage_offset().unwrap();
    let wind = expected.crosswinds()[0].1;
    assert_eq!(got.estimates.len(), 3);
    assert_eq!(got.estimates[0].value, k.value);
    assert_eq!(got.estimates[0].standard_error, k.standard_error);
    assert_eq!(got.estimates[1].value, offset.value.radians());
    assert_eq!(got.estimates[1].upper, offset.upper.radians());
    assert_eq!(got.estimates[2].value, wind.value.meters_per_second());
    assert_eq!(
        got.estimates[2].standard_error,
        wind.standard_error.meters_per_second()
    );
    assert_eq!(got.prior_residuals, expected.prior_residuals);
    assert_eq!(got.correlation, expected.correlation);
    assert_eq!(
        precision.correlation,
        truing
            .expected_precision(&configurations)
            .unwrap()
            .correlation
    );
    // The truth is recovered.
    assert!((k.value - 1.2).abs() < 1e-6, "k = {}", k.value);
    let object = serde_json::to_value(&got).unwrap();
    assert_eq!(
        object["parameters"],
        serde_json::json!([
            { "kind": "liftForceScale" },
            { "kind": "windageOffset" },
            { "kind": "crosswind", "configuration": 0 }
        ])
    );
    assert_eq!(
        object["liftMomentCorrection"],
        serde_json::json!({ "kind": "liftForceScale" })
    );

    // The corrected table: the core's, borrowed still, and fitted.
    let spin: SpinInput = read(&spin_json(&table(2.0, borrowed))).unwrap();
    let correction: LiftMomentCorrectionInput = read(r#"{ "kind": "liftForceScale" }"#).unwrap();
    let corrected = analysis::corrected_coefficient_table(&spin, &correction, k.value).unwrap();
    let core_corrected = expected
        .corrected_spin_properties(&spin.build().unwrap())
        .unwrap();
    let core_table = core_corrected.lift_force().unwrap();
    assert_eq!(
        corrected.table.points,
        core_table.points().collect::<Vec<_>>()
    );
    let object = serde_json::to_value(&corrected).unwrap();
    assert_eq!(object["coefficient"], "liftForce");
    assert_eq!(object["table"]["fitted"], true);
    assert_eq!(object["table"]["origin"]["kind"], "borrowed");
    // Given back as an input, it is the same table, and the shot's record
    // lists it as borrowed and as fitted.
    let again = shot_json(&object["table"].to_string());
    let input: ShotInput = read(&again).unwrap();
    assert_eq!(
        input
            .build()
            .unwrap()
            .projectile()
            .spin()
            .unwrap()
            .lift_force(),
        Some(core_table)
    );
    assert_eq!(
        serde_json::to_value(api::coefficient_origins(&input).unwrap()).unwrap(),
        serde_json::json!({ "borrowed": ["liftForce"], "estimated": [], "fitted": ["liftForce"] })
    );
    // A table without the key is not fitted, and the list of its record is
    // empty.
    let plain: ShotInput = read(&nominal).unwrap();
    assert_eq!(
        serde_json::to_value(api::coefficient_origins(&plain).unwrap()).unwrap(),
        serde_json::json!({ "borrowed": ["liftForce"], "estimated": [], "fitted": [] })
    );

    // The uncertainty of the corrected table, as the core gives it.
    let terms =
        analysis::trued_coefficient_uncertainties(&correction, k.value, k.standard_error).unwrap();
    assert_eq!(
        serde_json::to_value(&terms).unwrap()[0]["members"][0]["uncertainty"]["profile"],
        serde_json::json!(k.standard_error / k.value)
    );

    // The settings are checked.
    assert!(read::<TruingInput>(r#"{ "liftMomentCorrection": { "kind": "both" } }"#).is_err());
    assert!(read::<TruingInput>(r#"{ "liftMomentCorrection": "liftForceScale" }"#).is_err());
    assert!(
        read::<TruingInput>(r#"{ "liftMomentCorrection": { "kind": "centerOfGravityShift" } }"#)
            .is_err()
    );
    assert!(read::<TruingInput>(r#"{ "crosswindUncertainty": [0.1] }"#).is_err());
    let without_rotation: TruingInput =
        read(r#"{ "liftMomentCorrection": { "kind": "liftForceScale" } }"#).unwrap();
    let flat: ShotInput = read(&nominal.replace(
        r#""earthRotation": { "latitude": 0.8, "azimuth": 1.5 }"#,
        r#""sightHeight": 0"#,
    ))
    .unwrap();
    let flat_configuration = ConfigurationInput {
        shot: flat,
        observations: configuration.observations.clone(),
    };
    let error = analysis::fit_truing(&[flat_configuration], &without_rotation).unwrap_err();
    assert!(format!("{error:?}").contains("earth rotation"), "{error:?}");
}

#[test]
fn miller_stability_equals_the_core_result() {
    use openballistics::empirical::MillerStability;
    use openballistics_wasm::input::MillerStabilityInput;

    let plain: MillerStabilityInput = read(
        r#"{ "mass": 0.0109, "diameter": 0.00782, "length": 0.0311,
             "twist": { "length": 0.3048, "direction": "left" } }"#,
    )
    .unwrap();
    let core = MillerStability::new(
        Mass::from_kilograms(0.0109),
        Length::from_meters(0.00782),
        Length::from_meters(0.0311),
        Twist::left_hand(Length::from_meters(0.3048)).unwrap(),
    )
    .unwrap();
    let output = api::miller_stability_factor(&plain).unwrap();
    let expected = core.stability_factor().unwrap();
    assert_eq!(output.value, expected.value());
    assert!(!output.plastic_tip_form);
    let twist = api::miller_twist_for(&plain, 1.5).unwrap();
    let expected = core.twist_for(1.5).unwrap();
    assert_eq!(twist.twist.length, expected.twist().length().meters());
    assert_eq!(twist.twist.direction, "left");

    // Every optional input reaches the core.
    let detailed: MillerStabilityInput = read(
        r#"{ "mass": 0.0109, "diameter": 0.00782, "length": 0.0311,
             "twist": { "length": 0.3048, "direction": "right" },
             "metalLength": 0.027, "muzzleVelocity": 330, "airDensity": 1.3 }"#,
    )
    .unwrap();
    let core = MillerStability::new(
        Mass::from_kilograms(0.0109),
        Length::from_meters(0.00782),
        Length::from_meters(0.0311),
        Twist::right_hand(Length::from_meters(0.3048)).unwrap(),
    )
    .unwrap()
    .with_metal_length(Length::from_meters(0.027))
    .unwrap()
    .with_muzzle_velocity(Velocity::from_meters_per_second(330.0))
    .unwrap()
    .with_air_density(openballistics::units::Density::from_kilograms_per_cubic_meter(1.3))
    .unwrap();
    let output = api::miller_stability_factor(&detailed).unwrap();
    let expected = core.stability_factor().unwrap();
    assert_eq!(output.value, expected.value());
    assert!(output.plastic_tip_form);
    assert!(output.velocity_outside_tested_range);
    assert_eq!(
        output.length_outside_tested_range,
        expected.length_outside_tested_range()
    );
    let twist = api::miller_twist_for(&detailed, 2.0).unwrap();
    assert_eq!(
        twist.twist.length,
        core.twist_for(2.0).unwrap().twist().length().meters()
    );
    assert_eq!(twist.twist.direction, "right");
    assert!(twist.plastic_tip_form && twist.velocity_outside_tested_range);

    // Errors keep their kind; unknown fields are rejected.
    let error = api::miller_twist_for(&plain, 0.0).unwrap_err();
    assert_eq!(ErrorObject::from(&error).kind, "InvalidParameter");
    let long_metal: MillerStabilityInput = read(
        r#"{ "mass": 0.0109, "diameter": 0.00782, "length": 0.0311,
             "twist": { "length": 0.3048, "direction": "right" }, "metalLength": 0.04 }"#,
    )
    .unwrap();
    let error = api::miller_stability_factor(&long_metal).unwrap_err();
    assert_eq!(ErrorObject::from(&error).kind, "InvalidParameter");
    assert!(
        read::<MillerStabilityInput>(
            r#"{ "mass": 0.0109, "diameter": 0.00782, "length": 0.0311,
                 "twist": { "length": 0.3048, "direction": "right" }, "tipLength": 0.004 }"#,
        )
        .is_err()
    );
}
