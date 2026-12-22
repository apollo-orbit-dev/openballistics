// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

//! The dimensions of the reports' sketches.
//!
//! Origin of the expected values: the dimensions in `PRINTED` below were
//! typed from the dimensioned sketches of the reports, with the report,
//! figure and printed page beside each row; those of `expected` come from
//! a reading of the same sketches that shares no code with the crate or
//! with the conversion that produced its tables (see that file). The
//! centre of gravity from the nose is the typed total length minus the
//! centre of gravity from the base printed in Table 1 of each report.

mod expected;

use openballistics_data::ReferenceProjectile;

use ReferenceProjectile::{
    ApiM8, ApitM20BurntTracer, ApitM20LiveTracer, BallM33, BallM855, BallSs109, M118Match,
    Sierra168International, Sierra190Matchking, TracerL110, TracerM856,
};

/// One sketch as printed: total length, nose length, ogive radius, meplat
/// diameter, boattail length (calibres) and boattail angle (degrees and
/// minutes of arc).
struct Sketch {
    projectile: ReferenceProjectile,
    figure: u8,
    page: u8,
    total_length: f64,
    nose_length: f64,
    ogive_radius: f64,
    meplat_diameter: Option<f64>,
    boattail_length: f64,
    boattail_angle: Option<(f64, f64)>,
    /// Table 1 of the report: centre of gravity, calibres from the base.
    center_of_gravity_from_base: f64,
}

#[rustfmt::skip]
const PRINTED: &[Sketch] = &[
    // BRL-MR-3733, Figure 3, p. 11; Table 1, p. 51.
    Sketch { projectile: M118Match, figure: 3, page: 11, total_length: 4.19, nose_length: 2.16, ogive_radius: 7.00, meplat_diameter: Some(0.18), boattail_length: 0.74, boattail_angle: Some((9.0, 30.0)), center_of_gravity_from_base: 1.80 },
    // BRL-MR-3733, Figure 4, p. 12.
    Sketch { projectile: Sierra190Matchking, figure: 4, page: 12, total_length: 4.31, nose_length: 2.09, ogive_radius: 8.80, meplat_diameter: Some(0.21), boattail_length: 0.69, boattail_angle: Some((11.0, 0.0)), center_of_gravity_from_base: 1.81 },
    // BRL-MR-3733, Figure 5, p. 13.
    Sketch { projectile: Sierra168International, figure: 5, page: 13, total_length: 3.98, nose_length: 2.26, ogive_radius: 7.00, meplat_diameter: Some(0.25), boattail_length: 0.51, boattail_angle: Some((13.0, 0.0)), center_of_gravity_from_base: 1.54 },
    // BRL-MR-3810, Figure 4, p. 11: one sketch for its projectiles; Table 1, p. 55.
    Sketch { projectile: BallM33, figure: 4, page: 11, total_length: 4.46, nose_length: 2.56, ogive_radius: 8.77, meplat_diameter: Some(0.18), boattail_length: 0.78, boattail_angle: Some((9.0, 0.0)), center_of_gravity_from_base: 1.78 },
    Sketch { projectile: ApiM8, figure: 4, page: 11, total_length: 4.46, nose_length: 2.56, ogive_radius: 8.77, meplat_diameter: Some(0.18), boattail_length: 0.78, boattail_angle: Some((9.0, 0.0)), center_of_gravity_from_base: 1.79 },
    Sketch { projectile: ApitM20BurntTracer, figure: 4, page: 11, total_length: 4.46, nose_length: 2.56, ogive_radius: 8.77, meplat_diameter: Some(0.18), boattail_length: 0.78, boattail_angle: Some((9.0, 0.0)), center_of_gravity_from_base: 1.88 },
    Sketch { projectile: ApitM20LiveTracer, figure: 4, page: 11, total_length: 4.46, nose_length: 2.56, ogive_radius: 8.77, meplat_diameter: Some(0.18), boattail_length: 0.78, boattail_angle: Some((9.0, 0.0)), center_of_gravity_from_base: 1.84 },
    // BRL-MR-3476, Figure 2, p. 20; Table 1, p. 48.
    Sketch { projectile: BallSs109, figure: 2, page: 20, total_length: 4.07, nose_length: 2.76, ogive_radius: 8.4, meplat_diameter: None, boattail_length: 0.45, boattail_angle: Some((9.0, 45.0)), center_of_gravity_from_base: 1.52 },
    Sketch { projectile: BallM855, figure: 2, page: 20, total_length: 4.05, nose_length: 2.71, ogive_radius: 7.9, meplat_diameter: None, boattail_length: 0.40, boattail_angle: Some((8.0, 30.0)), center_of_gravity_from_base: 1.54 },
    // BRL-MR-3476, Figure 3, p. 21: rounded boattails, no angle given.
    Sketch { projectile: TracerL110, figure: 3, page: 21, total_length: 5.13, nose_length: 2.74, ogive_radius: 8.4, meplat_diameter: None, boattail_length: 0.26, boattail_angle: None, center_of_gravity_from_base: 2.52 },
    Sketch { projectile: TracerM856, figure: 3, page: 21, total_length: 5.18, nose_length: 3.02, ogive_radius: 9.7, meplat_diameter: None, boattail_length: 0.37, boattail_angle: None, center_of_gravity_from_base: 2.57 },
];

#[test]
fn every_projectile_has_the_dimensions_of_its_sketch() {
    assert_eq!(PRINTED.len(), ReferenceProjectile::all().len());
    for printed in PRINTED {
        let projectile = printed.projectile;
        let shape = projectile.external_shape();
        assert_eq!(shape.figure(), printed.figure, "{projectile:?}");
        assert_eq!(shape.page(), printed.page, "{projectile:?}");
        assert_eq!(shape.total_length_calibers(), printed.total_length);
        assert_eq!(shape.nose_length_calibers(), printed.nose_length);
        assert_eq!(shape.ogive_radius_calibers(), printed.ogive_radius);
        assert_eq!(shape.meplat_diameter_calibers(), printed.meplat_diameter);
        assert_eq!(shape.boattail_length_calibers(), printed.boattail_length);
        match (shape.boattail_angle(), printed.boattail_angle) {
            (None, None) => {}
            (Some(angle), Some((degrees, minutes))) => {
                // Degrees and sixtieths; the conversion to radians and back
                // is good to a few units in the last place.
                let expected = degrees + minutes / 60.0;
                assert!(
                    (angle.degrees() - expected).abs() <= 4.0 * f64::EPSILON * expected,
                    "{projectile:?}: {} against {expected}",
                    angle.degrees()
                );
            }
            (got, _) => panic!("{projectile:?}: boattail angle {got:?}"),
        }
    }
}

/// The lengths of a sketch fit into one another: the nose and the boattail
/// together are shorter than the body, and the ogive radius is larger than
/// that of a hemisphere.
#[test]
fn the_dimensions_of_a_sketch_are_consistent() {
    for projectile in ReferenceProjectile::all() {
        let shape = projectile.external_shape();
        assert!(
            shape.nose_length_calibers() + shape.boattail_length_calibers()
                < shape.total_length_calibers(),
            "{projectile:?}"
        );
        assert!(shape.ogive_radius_calibers() > 0.5);
        if let Some(meplat) = shape.meplat_diameter_calibers() {
            assert!(meplat > 0.0 && meplat < 1.0);
        }
        if let Some(angle) = shape.boattail_angle() {
            assert!(angle.degrees() > 0.0 && angle.degrees() < 90.0);
        }
    }
}

/// 3.98 − 1.54 = 2.44 for the 168 Grain Sierra International, and so on:
/// the nearest double of the exact decimal difference, not the difference
/// of two doubles.
#[test]
fn the_center_of_gravity_from_the_nose_is_the_exact_difference() {
    for printed in PRINTED {
        let projectile = printed.projectile;
        let physical = projectile.physical_characteristics();
        assert_eq!(
            physical.center_of_gravity_calibers(),
            printed.center_of_gravity_from_base,
            "{projectile:?}"
        );
        let from_nose = physical.center_of_gravity_from_nose_calibers(&projectile.external_shape());
        // Both are printed to 0.01: the difference in hundredths is an
        // integer, formed here in hundredths and divided once.
        let hundredths = (printed.total_length * 100.0).round()
            - (printed.center_of_gravity_from_base * 100.0).round();
        assert_eq!(from_nose, hundredths / 100.0, "{projectile:?}");
    }
    let sierra = Sierra168International;
    assert_eq!(
        sierra
            .physical_characteristics()
            .center_of_gravity_from_nose_calibers(&sierra.external_shape()),
        2.44
    );
}

#[test]
fn the_dimensions_agree_with_the_independent_reading() {
    assert_eq!(expected::SKETCHES.len(), ReferenceProjectile::all().len());
    for sketch in expected::SKETCHES {
        let projectile = *ReferenceProjectile::all()
            .iter()
            .find(|projectile| projectile.name() == sketch.projectile)
            .unwrap();
        let shape = projectile.external_shape();
        assert_eq!(shape.figure(), sketch.figure, "{projectile:?}");
        assert_eq!(shape.page(), sketch.page, "{projectile:?}");
        assert_eq!(shape.total_length_calibers(), sketch.total_length);
        assert_eq!(shape.nose_length_calibers(), sketch.nose_length);
        assert_eq!(shape.ogive_radius_calibers(), sketch.ogive_radius);
        assert_eq!(shape.meplat_diameter_calibers(), sketch.meplat_diameter);
        assert_eq!(shape.boattail_length_calibers(), sketch.boattail_length);
        assert_eq!(
            shape.boattail_angle().is_some(),
            sketch.boattail_angle_degrees.is_some()
        );
        if let (Some(angle), Some(degrees)) =
            (shape.boattail_angle(), sketch.boattail_angle_degrees)
        {
            assert!((angle.degrees() - degrees).abs() <= 4.0 * f64::EPSILON * degrees);
        }
        assert_eq!(
            projectile
                .physical_characteristics()
                .center_of_gravity_from_nose_calibers(&shape),
            sketch.center_of_gravity_from_nose,
            "{projectile:?}"
        );
    }
}
