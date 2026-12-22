// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! How far a homogeneous body is from measurement for three match bullets.
//!
//! Source: R. L. McCoy, *The Aerodynamic Characteristics of 7.62mm Match
//! Bullets*, BRL Memorandum Report BRL-MR-3733, December 1988 (approved
//! for public release). The outer dimensions are those printed on the
//! report's dimensioned sketches (Figures 3, 4 and 5), in calibres of
//! 7.82 mm; the measured mass, centre of gravity and moments of inertia
//! are those of its Table 1 (averages of five bullets of each type).
//!
//! Each bullet is modelled as a homogeneous body with the sketch's outer
//! profile, scaled to the measured mass. The real bullets have a jacket
//! lighter than the core, and the Sierra bullets a hollow point; none of
//! that is modelled here.
//!
//! The bounds asserted below are therefore not a statement of the accuracy
//! of the integrals (the closed-form and high-precision tests cover that,
//! at 1e-14). They record how far the homogeneous-body approximation is
//! from measurement for these three bullets. They are documented
//! observations, written down after the comparison was made, not
//! tolerances chosen in advance; the README quotes the same ranges.

#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

use openballistics::estimation::{Body, Curvature, MassProperties, Profile};
use openballistics::units::{Density, Length, Mass};

/// Reference diameter of all three bullets, mm (Table 1).
const DIAMETER_MM: f64 = 7.82;

/// One bullet: the sketch's dimensions (calibres, degrees) and Table 1's
/// measurements.
struct Bullet {
    name: &'static str,
    /// Total length.
    length: f64,
    /// Nose (ogive) length.
    nose: f64,
    /// Ogive radius.
    ogive_radius: f64,
    /// Meplat diameter.
    meplat: f64,
    /// Boattail length.
    boattail: f64,
    /// Boattail angle, degrees.
    boattail_angle: f64,
    /// Weight, grams.
    mass_g: f64,
    /// Centre of gravity, calibres from the base.
    center_of_gravity: f64,
    /// Axial moment of inertia, g·cm².
    axial: f64,
    /// Transverse moment of inertia, g·cm².
    transverse: f64,
}

/// Figures 3 to 5 and Table 1. The sketches also mark the position of the
/// ogive's centre, which is not used: the nose length, meplat and radius
/// already fix the arc. The rounding of the base corner is not
/// dimensioned and is left out.
const BULLETS: [Bullet; 3] = [
    Bullet {
        name: "M118",
        length: 4.19,
        nose: 2.16,
        ogive_radius: 7.00,
        meplat: 0.18,
        boattail: 0.74,
        boattail_angle: 9.5,
        mass_g: 11.27,
        center_of_gravity: 1.80,
        axial: 0.716,
        transverse: 6.78,
    },
    Bullet {
        name: "190 grain Sierra",
        length: 4.31,
        nose: 2.09,
        ogive_radius: 8.80,
        meplat: 0.21,
        boattail: 0.69,
        boattail_angle: 11.0,
        mass_g: 12.27,
        center_of_gravity: 1.81,
        axial: 0.787,
        transverse: 7.68,
    },
    Bullet {
        name: "168 grain Sierra",
        length: 3.98,
        nose: 2.26,
        ogive_radius: 7.00,
        meplat: 0.25,
        boattail: 0.51,
        boattail_angle: 13.0,
        mass_g: 10.89,
        center_of_gravity: 1.54,
        axial: 0.722,
        transverse: 5.38,
    },
];

/// The homogeneous body with the sketch's profile, scaled to the measured
/// mass.
fn homogeneous(bullet: &Bullet) -> MassProperties {
    let calibres = |value: f64| Length::from_millimeters(value * DIAMETER_MM);
    let base_radius = 0.5 - bullet.boattail * bullet.boattail_angle.to_radians().tan();
    let profile = Profile::builder(calibres(0.0), calibres(0.5 * bullet.meplat))
        .arc_to(
            calibres(bullet.nose),
            calibres(0.5),
            calibres(bullet.ogive_radius),
            Curvature::Convex,
        )
        .line_to(calibres(bullet.length - bullet.boattail), calibres(0.5))
        .line_to(calibres(bullet.length), calibres(base_radius))
        .build()
        .unwrap();
    // Any density: the result is rescaled to the measured mass.
    Body::new(profile, Density::from_kilograms_per_cubic_meter(10_000.0))
        .unwrap()
        .mass_properties()
        .scaled_to_mass(Mass::from_grams(bullet.mass_g))
        .unwrap()
}

/// (I_x deviation, I_y deviation, centre-of-gravity deviation in calibres)
/// of the homogeneous body from the measurement; the first two relative.
fn deviations(bullet: &Bullet) -> (f64, f64, f64) {
    let p = homogeneous(bullet);
    // 1 kg·m² = 1e7 g·cm².
    let axial = p.axial_moment_of_inertia().kilogram_square_meters() * 1e7;
    let transverse = p.transverse_moment_of_inertia().kilogram_square_meters() * 1e7;
    let from_base = p.center_of_gravity_from_base().millimeters() / DIAMETER_MM;
    (
        axial / bullet.axial - 1.0,
        transverse / bullet.transverse - 1.0,
        from_base - bullet.center_of_gravity,
    )
}

#[test]
fn homogeneous_bodies_against_measured_match_bullets() {
    let observed: Vec<(f64, f64, f64)> = BULLETS.iter().map(deviations).collect();
    for (bullet, (axial, transverse, center)) in BULLETS.iter().zip(&observed) {
        // The ranges the README states for these three bullets.
        assert!(
            axial.abs() <= 0.035,
            "{}: I_x off by {:.2} %",
            bullet.name,
            100.0 * axial
        );
        assert!(
            (0.03..=0.205).contains(transverse),
            "{}: I_y off by {:.2} %",
            bullet.name,
            100.0 * transverse
        );
        assert!(
            center.abs() <= 0.13,
            "{}: centre of gravity off by {center:.3} cal",
            bullet.name
        );
    }
    // The individual observations (I_x, I_y, centre of gravity from the
    // base): M118 +3.1 %, +3.4 %, −0.06 cal; 190 grain Sierra +2.3 %,
    // +5.2 %, −0.01 cal; 168 grain Sierra −0.2 %, +20.0 %, +0.12 cal.
    // Each is pinned to the last digit quoted.
    let quoted = [
        (0.031, 0.034, -0.06),
        (0.023, 0.052, -0.01),
        (-0.002, 0.200, 0.12),
    ];
    for ((bullet, got), want) in BULLETS.iter().zip(&observed).zip(quoted) {
        assert!((got.0 - want.0).abs() <= 0.0005, "{}: {got:?}", bullet.name);
        assert!((got.1 - want.1).abs() <= 0.0005, "{}: {got:?}", bullet.name);
        assert!((got.2 - want.2).abs() <= 0.005, "{}: {got:?}", bullet.name);
    }
    // The hollow-point 168 grain bullet is the one a homogeneous body
    // represents worst: its real centre of gravity is further aft, and
    // its transverse moment of inertia correspondingly smaller.
    assert!(observed[2].1 > observed[0].1 && observed[2].1 > observed[1].1);
    assert!(observed[2].2 > observed[0].2 && observed[2].2 > observed[1].2);
}

#[test]
fn mean_densities_are_those_of_jacketed_lead() {
    // The measured mass over the sketch's volume lies between gilding
    // metal (about 8.9 g/cm³) and lead (11.34 g/cm³) for all three, which
    // is a check on the sketch dimensions as read.
    for bullet in &BULLETS {
        let p = homogeneous(bullet);
        let density = p.mass().grams() / p.volume().cubic_centimeters();
        assert!(
            (9.0..=11.34).contains(&density),
            "{}: {density:.3} g/cm³",
            bullet.name
        );
    }
}
