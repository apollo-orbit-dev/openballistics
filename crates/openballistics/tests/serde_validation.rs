// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Deserialization must apply the same validation as the constructors.

#![cfg(feature = "serde")]
#![allow(clippy::unwrap_used)]

use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::trajectory::{BallisticCoefficient, HeightProfileWind, RangeSegmentedWind};

#[test]
fn rejects_invalid_ballistic_coefficients() {
    for json in [
        r#"{"bands":[]}"#,
        r#"{"bands":[[0.0,-100.0]]}"#,
        r#"{"bands":[[10.0,100.0]]}"#,
        r#"{"bands":[[0.0,100.0],[300.0,120.0],[200.0,110.0]]}"#,
    ] {
        assert!(
            serde_json::from_str::<BallisticCoefficient>(json).is_err(),
            "{json}"
        );
    }
    let ok: BallisticCoefficient =
        serde_json::from_str(r#"{"bands":[[0.0,100.0],[300.0,120.0]]}"#).unwrap();
    let round_trip: BallisticCoefficient =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn rejects_invalid_drag_models() {
    assert!(serde_json::from_str::<ConstantDrag>(r#"{"drag_coefficient":-0.1}"#).is_err());
    assert!(
        serde_json::from_str::<DragTable>(
            r#"{"points":[[1.0,0.2],[0.5,0.3]],"interpolation":"Linear"}"#
        )
        .is_err()
    );
}

#[test]
fn rejects_invalid_atmospheres() {
    assert!(
        serde_json::from_str::<UniformAtmosphere>(
            r#"{"density":-1.0,"speed_of_sound":340.0,"temperature":288.15}"#
        )
        .is_err()
    );
    assert!(
        serde_json::from_str::<ArmyStandardMetro>(
            r#"{"site_altitude":0.0,"temperature":288.15,"pressure":-5.0}"#
        )
        .is_err()
    );
    let metro = ArmyStandardMetro::standard();
    let round_trip: ArmyStandardMetro =
        serde_json::from_str(&serde_json::to_string(&metro).unwrap()).unwrap();
    assert!(
        (round_trip.site_density().kilograms_per_cubic_meter()
            - metro.site_density().kilograms_per_cubic_meter())
        .abs()
            < 1e-12
    );
}

#[test]
fn rejects_invalid_wind_profiles() {
    let w = r#"{"downrange":1.0,"vertical":0.0,"crossrange":2.0}"#;
    let segments_bad = [
        r#"{"points":[]}"#.to_string(),
        format!(r#"{{"points":[[5.0,{w}]]}}"#),
        format!(r#"{{"points":[[0.0,{w}],[0.0,{w}]]}}"#),
    ];
    for json in &segments_bad {
        assert!(
            serde_json::from_str::<RangeSegmentedWind>(json).is_err(),
            "{json}"
        );
    }
    let profile_bad = [
        format!(r#"{{"points":[[0.0,{w}]]}}"#),
        format!(r#"{{"points":[[1.0,{w}],[0.0,{w}]]}}"#),
    ];
    for json in &profile_bad {
        assert!(
            serde_json::from_str::<HeightProfileWind>(json).is_err(),
            "{json}"
        );
    }
    let ok: RangeSegmentedWind =
        serde_json::from_str(&format!(r#"{{"points":[[0.0,{w}],[100.0,{w}]]}}"#)).unwrap();
    let round_trip: RangeSegmentedWind =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
    let ok: HeightProfileWind =
        serde_json::from_str(&format!(r#"{{"points":[[-1.0,{w}],[10.0,{w}]]}}"#)).unwrap();
    let round_trip: HeightProfileWind =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn rejects_invalid_normal_gravity() {
    use openballistics::gravity::NormalGravity;
    for json in [
        r#"{"latitude":1.6,"ellipsoidal_height":0.0,"azimuth":0.0}"#,
        r#"{"latitude":0.5,"ellipsoidal_height":100001.0,"azimuth":0.0}"#,
        r#"{"latitude":0.5,"ellipsoidal_height":-1001.0,"azimuth":0.0}"#,
    ] {
        assert!(
            serde_json::from_str::<NormalGravity>(json).is_err(),
            "{json}"
        );
    }
    let ok: NormalGravity =
        serde_json::from_str(r#"{"latitude":0.5,"ellipsoidal_height":350.0,"azimuth":2.0}"#)
            .unwrap();
    let round_trip: NormalGravity =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn projectile_geometry_round_trips_and_is_validated() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics::units::Length;

    let plain = ProjectileGeometry::new(
        Length::from_millimeters(7.82),
        4.0,
        2.0,
        0.8,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap();
    let full = plain
        .with_boattail(0.6, 0.8)
        .unwrap()
        .with_meplat_diameter(0.1)
        .unwrap()
        .with_band_diameter(1.01)
        .unwrap();
    for geometry in [plain, full] {
        let json = serde_json::to_string(&geometry).unwrap();
        let back: ProjectileGeometry = serde_json::from_str(&json).unwrap();
        assert_eq!(back, geometry);
    }
    let json = serde_json::to_string(&full).unwrap();
    for (from, to) in [
        ("\"nose_length\":2.0", "\"nose_length\":0.0"),
        ("\"boattail_length\":0.6", "\"boattail_length\":0.0"),
        ("\"meplat_diameter\":0.1", "\"meplat_diameter\":1.0"),
        ("\"band_diameter\":1.01", "\"band_diameter\":0.5"),
        ("\"headshape\":0.8", "\"headshape\":1.5"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<ProjectileGeometry>(&bad).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn profiles_and_bodies_round_trip_and_are_validated() {
    use openballistics::estimation::{Body, Curvature, MassProperties, Profile};
    use openballistics::units::{Density, Length};

    let m = Length::from_meters;
    let jacket = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(0.02), m(0.004))
        .line_to(m(0.03), m(0.004))
        .build()
        .unwrap();
    let core = Profile::builder(m(0.005), m(0.0))
        .arc_to(m(0.02), m(0.003), m(0.06), Curvature::Convex)
        .line_to(m(0.03), m(0.003))
        .build()
        .unwrap();
    let cavity = Profile::builder(m(0.028), m(0.001))
        .line_to(m(0.03), m(0.002))
        .build()
        .unwrap();
    let body = Body::new(
        jacket.clone(),
        Density::from_kilograms_per_cubic_meter(8900.0),
    )
    .unwrap()
    .with_insert(core, Density::from_kilograms_per_cubic_meter(11_340.0))
    .unwrap()
    .with_cavity(cavity)
    .unwrap();

    // JSON numbers are compared to 1e-15 relative: the reader used here
    // does not promise the last bit of a float.
    let close = |a: f64, b: f64| ((a - b) / b).abs() < 1e-15;
    let same = |a: &MassProperties, b: &MassProperties| {
        close(a.mass().kilograms(), b.mass().kilograms())
            && close(a.volume().cubic_meters(), b.volume().cubic_meters())
            && close(
                a.center_of_gravity().meters(),
                b.center_of_gravity().meters(),
            )
            && close(
                a.center_of_gravity_from_base().meters(),
                b.center_of_gravity_from_base().meters(),
            )
            && close(
                a.axial_moment_of_inertia().kilogram_square_meters(),
                b.axial_moment_of_inertia().kilogram_square_meters(),
            )
            && close(
                a.transverse_moment_of_inertia().kilogram_square_meters(),
                b.transverse_moment_of_inertia().kilogram_square_meters(),
            )
    };
    let profile: Profile = serde_json::from_str(&serde_json::to_string(&jacket).unwrap()).unwrap();
    assert_eq!(profile.segments().len(), jacket.segments().len());
    assert!(close(profile.end_x().meters(), jacket.end_x().meters()));
    assert!(close(
        profile.max_radius().meters(),
        jacket.max_radius().meters()
    ));
    let round_trip: Body = serde_json::from_str(&serde_json::to_string(&body).unwrap()).unwrap();
    assert!(same(&round_trip.mass_properties(), &body.mass_properties()));
    let properties: MassProperties =
        serde_json::from_str(&serde_json::to_string(&body.mass_properties()).unwrap()).unwrap();
    assert!(same(&properties, &body.mass_properties()));

    // Mass properties are checked when read: a mass, volume or moment of
    // inertia that is not positive, or anything not finite, is refused.
    let valid = serde_json::to_string(&body.mass_properties()).unwrap();
    let value: serde_json::Value = serde_json::from_str(&valid).unwrap();
    for field in [
        "mass",
        "volume",
        "axial_moment_of_inertia",
        "transverse_moment_of_inertia",
    ] {
        for bad in [0.0, -1.0] {
            let mut changed = value.clone();
            changed[field] = serde_json::json!(bad);
            assert!(
                serde_json::from_value::<MassProperties>(changed).is_err(),
                "{field} = {bad}"
            );
        }
    }
    // The centre of gravity may be anywhere on the axis.
    let mut moved = value.clone();
    moved["center_of_gravity"] = serde_json::json!(-3.5);
    assert!(serde_json::from_value::<MassProperties>(moved).is_ok());
    let mut missing = value;
    missing.as_object_mut().unwrap().remove("volume");
    assert!(serde_json::from_value::<MassProperties>(missing).is_err());

    // A profile whose x decreases, one with a negative radius, and an arc
    // shorter than its chord are refused.
    for json in [
        r#"{"start_x":0.0,"start_radius":0.0,"segments":[{"Line":{"x":-1.0,"radius":0.5}}]}"#,
        r#"{"start_x":0.0,"start_radius":0.0,"segments":[{"Line":{"x":1.0,"radius":-0.5}}]}"#,
        r#"{"start_x":0.0,"start_radius":0.0,"segments":[{"Arc":{"x":1.0,"radius":0.0,"arc_radius":0.4,"curvature":"Convex"}}]}"#,
        r#"{"start_x":0.0,"start_radius":0.0,"segments":[]}"#,
    ] {
        assert!(serde_json::from_str::<Profile>(json).is_err(), "{json}");
    }
    let cylinder = |a: f64, b: f64, r: f64| {
        format!(
            r#"{{"start_x":{a:?},"start_radius":{r:?},"segments":[{{"Line":{{"x":{b:?},"radius":{r:?}}}}}]}}"#
        )
    };
    let body_json = |density: f64, region: &str| {
        format!(
            r#"{{"outer":{},"density":{density:?},"regions":[{region}]}}"#,
            cylinder(0.0, 4.0, 1.0)
        )
    };
    let insert = |a: f64, b: f64, r: f64, density: &str| {
        format!(r#"{{"profile":{},"density":{density}}}"#, cylinder(a, b, r))
    };
    // Valid: an insert and a cavity (density null).
    assert!(serde_json::from_str::<Body>(&body_json(1.0, &insert(1.0, 2.0, 0.5, "2.0"))).is_ok());
    assert!(serde_json::from_str::<Body>(&body_json(1.0, &insert(1.0, 2.0, 0.5, "null"))).is_ok());
    // Invalid: a non-positive density, an insert outside the body, an
    // insert of zero density.
    assert!(serde_json::from_str::<Body>(&body_json(-1.0, "")).is_err());
    assert!(serde_json::from_str::<Body>(&body_json(1.0, &insert(1.0, 5.0, 0.5, "2.0"))).is_err());
    assert!(serde_json::from_str::<Body>(&body_json(1.0, &insert(1.0, 2.0, 1.5, "2.0"))).is_err());
    assert!(serde_json::from_str::<Body>(&body_json(1.0, &insert(1.0, 2.0, 0.5, "0.0"))).is_err());
}

#[test]
fn spin73_geometry_round_trips_and_is_validated() {
    use openballistics::estimation::spin73::{Spin73Coefficient, Spin73Geometry, Spin73Warning};
    use openballistics::units::Length;

    let square = Spin73Geometry::new(Length::from_millimeters(105.0), 4.7, 2.3, 2.98).unwrap();
    let boattailed = square.with_boattail(0.5).unwrap();
    for geometry in [square, boattailed] {
        let json = serde_json::to_string(&geometry).unwrap();
        let back: Spin73Geometry = serde_json::from_str(&json).unwrap();
        assert_eq!(back, geometry);
    }
    let json = serde_json::to_string(&boattailed).unwrap();
    for (from, to) in [
        ("\"total_length\":4.7", "\"total_length\":11.0"),
        ("\"total_length\":4.7", "\"total_length\":2.4"),
        ("\"nose_length\":2.3", "\"nose_length\":1.0"),
        ("\"nose_length\":2.3", "\"nose_length\":4.5"),
        ("\"boattail_length\":0.5", "\"boattail_length\":2.5"),
        ("\"boattail_length\":0.5", "\"boattail_length\":-0.1"),
        ("\"center_of_gravity\":2.98", "\"center_of_gravity\":4.7"),
        ("\"center_of_gravity\":2.98", "\"center_of_gravity\":0.0"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<Spin73Geometry>(&bad).is_err(),
            "{bad}"
        );
    }
    // The stated meplat and band diameters are kept and validated; older
    // data without them still reads.
    let detailed = boattailed
        .with_meplat_diameter(0.12)
        .unwrap()
        .with_band_diameter(1.02)
        .unwrap();
    let json = serde_json::to_string(&detailed).unwrap();
    let back: Spin73Geometry = serde_json::from_str(&json).unwrap();
    assert_eq!(back, detailed);
    for (from, to) in [
        ("\"meplat_diameter\":0.12", "\"meplat_diameter\":0.36"),
        ("\"band_diameter\":1.02", "\"band_diameter\":1.07"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<Spin73Geometry>(&bad).is_err(),
            "{bad}"
        );
    }
    let bare = r#"{"reference_diameter":0.105,"total_length":4.7,"nose_length":2.3,"boattail_length":0.5,"center_of_gravity":2.98}"#;
    assert!(
        serde_json::to_string(&boattailed)
            .unwrap()
            .contains("\"reference_diameter\":0.105")
    );
    assert_eq!(
        serde_json::from_str::<Spin73Geometry>(bare).unwrap(),
        boattailed
    );
    for c in [
        Spin73Coefficient::SpinDamping,
        Spin73Coefficient::MagnusForce,
        Spin73Coefficient::MagnusMoment,
        Spin73Coefficient::PitchDamping,
    ] {
        let back: Spin73Coefficient =
            serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap();
        assert_eq!(back, c);
    }
    let w = Spin73Warning::CaliberOutsideComparisons;
    let back: Spin73Warning = serde_json::from_str(&serde_json::to_string(&w).unwrap()).unwrap();
    assert_eq!(back, w);
}

#[test]
fn moore72_geometry_round_trips_and_is_validated() {
    use openballistics::estimation::moore72::{
        Moore72Coefficient, Moore72Geometry, Moore72Warning, coefficients_at,
    };
    use openballistics::units::Length;

    let plain = Moore72Geometry::new(
        Length::from_millimeters(105.0),
        2.5,
        0.16,
        0.81,
        2.0,
        0.5,
        0.9,
        2.9,
    )
    .unwrap();
    let with_meplat = plain.with_meplat_diameter(0.2).unwrap();
    for geometry in [plain, with_meplat] {
        let json = serde_json::to_string(&geometry).unwrap();
        let back: Moore72Geometry = serde_json::from_str(&json).unwrap();
        assert_eq!(back, geometry);
    }
    // Every field is validated again on the way in, including the classes
    // of body that are withheld.
    let json = serde_json::to_string(&with_meplat).unwrap();
    for (from, to) in [
        ("\"reference_diameter\":0.105", "\"reference_diameter\":0.0"),
        ("\"nose_length\":2.5", "\"nose_length\":-2.5"),
        ("\"nose_end_slope\":0.16", "\"nose_end_slope\":-0.16"),
        ("\"nose_volume\":0.81", "\"nose_volume\":2.0"),
        ("\"afterbody_length\":2.0", "\"afterbody_length\":0.0"),
        ("\"afterbody_length\":2.0", "\"afterbody_length\":9.0"),
        ("\"boattail_length\":0.5", "\"boattail_length\":0.01"),
        ("\"base_diameter\":0.9", "\"base_diameter\":1.2"),
        ("\"base_diameter\":0.9", "\"base_diameter\":0.99"),
        ("\"center_of_gravity\":2.9", "\"center_of_gravity\":5.0"),
        ("\"meplat_diameter\":0.2", "\"meplat_diameter\":1.5"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<Moore72Geometry>(&bad).is_err(),
            "{bad}"
        );
    }
    // Data without a meplat diameter reads as a body that states none.
    let bare = r#"{"reference_diameter":0.105,"nose_length":2.5,"nose_end_slope":0.16,"nose_volume":0.81,"afterbody_length":2.0,"boattail_length":0.5,"base_diameter":0.9,"center_of_gravity":2.9}"#;
    assert_eq!(
        serde_json::from_str::<Moore72Geometry>(bare).unwrap(),
        plain
    );
    for c in [
        Moore72Coefficient::LiftForce,
        Moore72Coefficient::OverturningMoment,
    ] {
        let back: Moore72Coefficient =
            serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap();
        assert_eq!(back, c);
    }
    for w in [
        Moore72Warning::BoattailAngleLimited {
            given_slope: -0.2,
            used_slope: -0.0872,
        },
        Moore72Warning::AboveSampleMachSpan {
            above: 1.05,
            to: 1.18,
        },
    ] {
        let back: Moore72Warning =
            serde_json::from_str(&serde_json::to_string(&w).unwrap()).unwrap();
        assert_eq!(back, w);
    }
    let node = coefficients_at(&plain, 0.8).unwrap();
    let json = serde_json::to_string(&node).unwrap();
    assert!(json.contains("\"within_sample_mach_span\":true"), "{json}");
}

#[test]
fn miller_stability_round_trips_and_is_validated() {
    use openballistics::empirical::MillerStability;
    use openballistics::stability::Twist;
    use openballistics::units::{Density, Length, Mass, Velocity};

    let plain = MillerStability::new(
        Mass::from_kilograms(0.011),
        Length::from_meters(0.008),
        Length::from_meters(0.032),
        Twist::right_hand(Length::from_meters(0.3)).unwrap(),
    )
    .unwrap();
    let detailed = plain
        .with_metal_length(Length::from_meters(0.028))
        .unwrap()
        .with_muzzle_velocity(Velocity::from_meters_per_second(800.0))
        .unwrap()
        .with_air_density(Density::from_kilograms_per_cubic_meter(1.3))
        .unwrap();
    for rule in [plain, detailed] {
        let json = serde_json::to_string(&rule).unwrap();
        let back: MillerStability = serde_json::from_str(&json).unwrap();
        assert_eq!(back, rule);
    }
    let json = serde_json::to_string(&detailed).unwrap();
    for (from, to) in [
        ("\"mass\":0.011", "\"mass\":0.0"),
        ("\"diameter\":0.008", "\"diameter\":-0.008"),
        ("\"length\":0.032,\"twist\"", "\"length\":0.0,\"twist\""),
        ("\"length\":0.3", "\"length\":0.0"),
        ("\"metal_length\":0.028", "\"metal_length\":0.033"),
        ("\"metal_length\":0.028", "\"metal_length\":0.0"),
        ("\"muzzle_velocity\":800.0", "\"muzzle_velocity\":0.0"),
        ("\"air_density\":1.3", "\"air_density\":-1.3"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<MillerStability>(&bad).is_err(),
            "{bad}"
        );
    }
    // The optional inputs may be left out.
    let bare = r#"{"mass":0.011,"diameter":0.008,"length":0.032,"twist":{"length":0.3,"right_hand":true}}"#;
    assert_eq!(
        serde_json::from_str::<MillerStability>(bare).unwrap(),
        plain
    );
    // The results serialize with their flags.
    let estimate = detailed.stability_factor().unwrap();
    let json = serde_json::to_string(&estimate).unwrap();
    assert!(json.contains("\"plastic_tip_form\":true"), "{json}");
    let back: openballistics::empirical::MillerEstimate = serde_json::from_str(&json).unwrap();
    assert_eq!(back, estimate);
    let twist = detailed.twist_for(1.5).unwrap();
    let json = serde_json::to_string(&twist).unwrap();
    let back: openballistics::empirical::MillerTwistEstimate = serde_json::from_str(&json).unwrap();
    assert_eq!(back, twist);
}
