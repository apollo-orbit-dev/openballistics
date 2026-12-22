// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

//! The Moore 1972 normal-force estimator through its public interface.
//!
//! Expected values come from three places, each named where it is used:
//!
//! - the sample output printed in F. G. Moore, *Body Alone Aerodynamics
//!   of Guided and Unguided Projectiles at Subsonic, Transonic and
//!   Supersonic Mach Numbers*, NWL Technical Report TR-2796 (1972),
//!   Appendix B (input p. B-52, output p. B-53): the Improved 5"/54
//!   projectile at an angle of attack of 0.5 degree;
//! - arithmetic done by hand from the listing's statements and tabulated
//!   values, for a body and Mach numbers at which every table lookup
//!   falls on a tabulated value;
//! - closed forms of elementary geometry.
//!
//! The cells of the sample output that need the report's own grid of
//! body points, or its as-executed value of one constant, are tested in
//! the unit tests of the module, which hold a replica of that grid.

use openballistics::Error;
use openballistics::drag::{
    ConstantDrag, CorrectedDrag, DragModel, DragTable, G1Drag, G7Drag, IngallsDrag, Interpolation,
};
use openballistics::estimation::moore72::{
    MACH_NUMBERS, MACH_RANGE, Moore72Coefficient, Moore72Geometry, Moore72Warning,
    SAMPLE_MACH_SPAN, coefficients_at, estimate_coefficients,
};
use openballistics::estimation::{BoundaryLayer, Curvature, Profile, ProjectileGeometry};
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::trajectory::{BallisticCoefficient, Projectile};
use openballistics::units::{ArealDensity, Length, Mass, MomentOfInertia, Velocity};

/// One calibre of the bodies built here.
const CALIBRE: f64 = 0.1;

fn calibres(value: f64) -> Length {
    Length::from_meters(value * CALIBRE)
}

fn diameter() -> Length {
    calibres(1.0)
}

// ---------------------------------------------------------------------
// The report's sample case
// ---------------------------------------------------------------------

/// The ten body points of the sample input (TR-2796, p. B-52, cards 6 to
/// 15), calibres: eight along the nose, the end of the cylinder, the
/// base.
const SAMPLE_POINTS: [(f64, f64); 10] = [
    (0.0, 0.0828),
    (0.3950, 0.1711),
    (0.7900, 0.2498),
    (1.1849, 0.3188),
    (1.5800, 0.3784),
    (1.9749, 0.4287),
    (2.3700, 0.4698),
    (2.7499, 0.5000),
    (4.1997, 0.5000),
    (5.2000, 0.3683),
];

/// The angle of attack of the sample, 0.5 degree, in radians as the
/// program converts it.
const SAMPLE_ALPHA: f64 = 0.5 / 57.2958;

fn sample() -> Moore72Geometry {
    Moore72Geometry::from_points(Length::from_millimeters(127.0), &SAMPLE_POINTS, 8, 2.9).unwrap()
}

/// Half a unit of the last printed digit, with an allowance for the
/// `f64` evaluation.
fn half_unit(decimals: i32) -> f64 {
    0.5 * 10f64.powi(-decimals) * (1.0 + 1e-6)
}

#[test]
fn sample_geometry_is_read_as_the_report_prints_it() {
    let g = sample();
    assert!((g.nose_length() - 2.7499).abs() < 1e-15);
    assert!((g.afterbody_length() - (4.1997 - 2.7499)).abs() < 1e-15);
    assert!((g.boattail_length() - (5.2 - 4.1997)).abs() < 1e-15);
    assert!((g.total_length() - 5.2).abs() < 1e-14);
    assert!((g.base_diameter() - 0.7366).abs() < 1e-15);
    assert_eq!(g.meplat_diameter(), Some(0.1656));
    // The boattail of the sample is 7.5 degrees: (0.3683 − 0.5)/1.0003 =
    // −0.13166; less one degree it is beyond the limit, so −0.0872 is
    // used, and the effective base radius is 0.5 − 0.0872 × 1.0003 =
    // 0.41277 (the report's program prints the base radius it replaced
    // as .4128 in its BODY table).
    assert!((g.boattail_slope() - -0.131_66).abs() < 5e-6);
    assert_eq!(g.effective_boattail_slope(), -0.0872);
    assert!((g.effective_base_diameter() - 2.0 * 0.412_77).abs() < 2e-5);
}

#[test]
fn sample_cells_that_depend_on_neither_grid_nor_doubtful_constant() {
    // TR-2796, p. B-53, FORCE COEFFICIENTS, columns CN and CNAL. The
    // normal force does not depend on the program's grid of body points.
    // CN at all six Mach numbers and CNAL at four of them also do not
    // depend on the second value of the Mach 0.8 afterbody table (whose
    // decimal point this port restores), at the printed precision.
    let g = sample();
    // (Mach, CN, CNAL where it is in this class.)
    let cells: [(f64, f64, Option<f64>); 6] = [
        (1.05, 0.0126, Some(1.448)),
        (1.0, 0.0120, Some(1.372)),
        (0.95, 0.0116, None),
        (0.9, 0.0118, None),
        (0.7, 0.0119, Some(1.366)),
        (0.5, 0.0120, Some(1.376)),
    ];
    for (mach, cn, cnal) in cells {
        let node = coefficients_at(&g, mach).unwrap();
        // The program prints CN = CNAL × α.
        assert!(
            (node.normal_force_slope * SAMPLE_ALPHA - cn).abs() <= half_unit(4),
            "CN at Mach {mach}"
        );
        if let Some(cnal) = cnal {
            assert!(
                (node.normal_force_slope - cnal).abs() <= half_unit(3),
                "CNAL at Mach {mach}: {}",
                node.normal_force_slope
            );
        }
        assert!(node.within_sample_mach_span);
    }
}

#[test]
fn sample_moment_and_centre_of_pressure_within_the_two_stated_departures() {
    // The printed CMAL and XCP/D depend on the program's grid (through
    // the nose volume) and, at Mach 0.9 and 0.95, on the constant the
    // program ran with as zero. The public path uses the exact volume of
    // the report's interpolant of the points and the constant with its
    // decimal point, so it differs from the print by the known size of
    // those two departures: at most 0.0016 in the moment slope and 0.0014
    // calibre in the centre of pressure, to which half a unit of the
    // printed digit is added (0.0005 and 0.00005).
    let g = sample();
    // (Mach, CMAL, XCP/D), p. B-53. The program prints −CM/CN as XCP/D.
    // Four of these cells have a digit that is not clearly legible in
    // the available copy (XCP/D at Mach 1.0, 0.9 and 0.7, CMAL at Mach
    // 0.5); the readings below are those of two independent readers.
    let cells: [(f64, f64, f64); 6] = [
        (1.05, 0.494, -0.3409),
        (1.0, 0.978, -0.7128),
        (0.95, 1.301, -0.9772),
        (0.9, 1.168, -0.8610),
        (0.7, -0.222, 0.1627),
        (0.5, -0.526, 0.3822),
    ];
    for (mach, cmal, xcp) in cells {
        let node = coefficients_at(&g, mach).unwrap();
        assert!(
            (node.pitching_moment_slope_about_nose - cmal).abs() <= 0.0016 + 0.0005,
            "CMAL at Mach {mach}: {}",
            node.pitching_moment_slope_about_nose
        );
        // XCP/D is negative where the centre of pressure is ahead of
        // the nose.
        assert!(
            (node.center_of_pressure - xcp).abs() <= 0.0014 + 0.000_05,
            "XCP/D at Mach {mach}: {}",
            node.center_of_pressure
        );
    }
}

// ---------------------------------------------------------------------
// Hand calculation
// ---------------------------------------------------------------------

/// A cone frustum nose from radius 0.1 to 0.5 over 2.5 calibres, a
/// 2-calibre cylinder, a 0.5-calibre boattail to a base diameter of 0.9,
/// centre of gravity 2.9 calibres aft of the meplat.
fn frustum_body() -> Moore72Geometry {
    let profile = Profile::builder(calibres(0.0), calibres(0.1))
        .line_to(calibres(2.5), calibres(0.5))
        .line_to(calibres(4.5), calibres(0.5))
        .line_to(calibres(5.0), calibres(0.45))
        .build()
        .unwrap();
    Moore72Geometry::from_profile(&profile, calibres(2.9)).unwrap()
}

#[test]
fn hand_calculation_through_the_public_path() {
    // At Mach 0.8 every lookup of the routine falls on a tabulated value
    // for this body. By hand, from the listing (NORMFO) and its DATA
    // statements:
    //   nose-end slope (0.5 − 0.1)/2.5 = 0.16;
    //   nose volume π × 2.5 × (0.1² + 0.1 × 0.5 + 0.5²)/3 = 0.8115781;
    //   boattail slope −0.05/0.5 + 1/57.293 = −0.0825459 (not limited);
    //   effective base radius 0.5 − 0.5 × 0.0825459 = 0.4587271;
    //   nose term A2(0.8) − A1(0.8) × 0.16 = 2.15 − 2.6 × 0.16 = 1.734;
    //   afterbody term, Mach 0.8 table at 2 calibres = 0.207;
    //   boattail term −G1(√(1 − 0.64) = 0.6) × (1 − 4 × 0.4587271²)
    //     = −2.6 × 0.1582779 = −0.4115225;
    //   nose centre 2.5 − 0.8115781/(3.14159 × 0.25) = 1.4666658;
    //   afterbody centre 2.5 + 0.29 × 2 = 3.08;
    //   boattail centre 0.5 × (1 − 3.14159 × (0.25 − 0.5 × 0.5 × 0.0825459
    //     + 0.25 × 0.0825459²/3)) + 4.5 = 4.6388250;
    //   C_Nα = 1.734 + 0.207 − 0.4115225 = 1.5294775;
    //   C_Mα about the nose = −(1.734 × 1.4666658 + 0.207 × 3.08
    //     − 0.4115225 × 4.6388250) = −1.2717774;
    //   centre of pressure 1.2717774/1.5294775 = 0.8315110;
    //   C_Mα about the centre of gravity = −1.2717774 + 1.5294775 × 2.9
    //     = 3.1637074.
    let g = frustum_body();
    assert!((g.nose_end_slope() - 0.16).abs() < 1e-15);
    assert!((g.nose_volume() - 0.811_578_1).abs() < 5e-8);
    assert!((g.effective_boattail_slope() - -0.082_545_9).abs() < 5e-8);
    assert!((g.effective_base_diameter() - 2.0 * 0.458_727_1).abs() < 1e-7);
    let node = coefficients_at(&g, 0.8).unwrap();
    assert!((node.nose_normal_force_slope - 1.734).abs() < 1e-12);
    assert!((node.afterbody_normal_force_slope - 0.207).abs() < 1e-12);
    assert!((node.boattail_normal_force_slope - -0.411_522_5).abs() < 5e-8);
    assert!((node.normal_force_slope - 1.529_477_5).abs() < 5e-8);
    assert!((node.pitching_moment_slope_about_nose - -1.271_777_4).abs() < 1e-7);
    assert!((node.center_of_pressure - 0.831_511_0).abs() < 1e-7);
    // The rounding of the two hand numbers adds up to 0.5e-7 × 2.9 +
    // 1e-7 = 2.5e-7.
    assert!((node.overturning_moment_slope - 3.163_707_4).abs() < 3e-7);

    // At Mach 0: nose 1.8 − 1.75 × 0.16 = 1.52; no afterbody term below
    // Mach 0.4; boattail −G1(1) × 0.1582779 = −1.28 × 0.1582779 =
    // −0.2025957; C_Nα = 1.3174043; C_Mα about the nose
    // = −(1.52 × 1.4666658 − 0.2025957 × 4.6388250) = −1.2895259.
    let node = coefficients_at(&g, 0.0).unwrap();
    assert!((node.nose_normal_force_slope - 1.52).abs() < 1e-12);
    assert_eq!(node.afterbody_normal_force_slope, 0.0);
    assert!((node.normal_force_slope - 1.317_404_3).abs() < 5e-8);
    assert!((node.pitching_moment_slope_about_nose - -1.289_525_9).abs() < 1e-7);
    assert!(!node.within_sample_mach_span);
}

// ---------------------------------------------------------------------
// Geometry from a profile and from points
// ---------------------------------------------------------------------

#[test]
fn cone_frustum_nose_has_its_closed_form_slope_and_volume() {
    // A frustum of height h between radii r₁ and r₂: slope (r₂ − r₁)/h,
    // volume π h (r₁² + r₁ r₂ + r₂²)/3.
    for (meplat_radius, nose_length) in [(0.1, 2.5), (0.05, 1.7), (0.3, 3.2)] {
        let profile = Profile::builder(calibres(0.0), calibres(meplat_radius))
            .line_to(calibres(nose_length), calibres(0.5))
            .line_to(calibres(nose_length + 1.5), calibres(0.5))
            .line_to(calibres(nose_length + 2.0), calibres(0.42))
            .build()
            .unwrap();
        let g = Moore72Geometry::from_profile(&profile, calibres(0.5 * nose_length + 1.0)).unwrap();
        let slope = (0.5 - meplat_radius) / nose_length;
        let volume = core::f64::consts::PI
            * nose_length
            * (meplat_radius * meplat_radius + meplat_radius * 0.5 + 0.25)
            / 3.0;
        assert!((g.nose_end_slope() - slope).abs() < 1e-14);
        assert!((g.nose_volume() - volume).abs() < 1e-13);
        assert!((g.nose_length() - nose_length).abs() < 1e-14);
        assert!((g.afterbody_length() - 1.5).abs() < 1e-14);
        assert!((g.boattail_length() - 0.5).abs() < 1e-14);
        assert!((g.base_diameter() - 0.84).abs() < 1e-14);
        assert!((g.center_of_gravity() - (0.5 * nose_length + 1.0)).abs() < 1e-14);
        assert!((g.meplat_diameter().unwrap() - 2.0 * meplat_radius).abs() < 1e-15);
        assert_eq!(g.reference_diameter(), diameter());
    }
}

#[test]
fn truncated_tangent_ogive_has_its_closed_form_slope_and_volume() {
    // A circular arc of radius R that meets the cylinder tangentially at
    // x = L and starts at the meplat radius r₀ at x = 0. With h = 0.5 −
    // r₀, R = (L² + h²)/(2h). Its centre is at (L, 0.5 − R), so with
    // u = L − x and c = 0.5 − R the radius is r = c + √(R² − u²), and
    //   ∫₀ᴸ r² du = c² L + 2c [u √(R² − u²)/2 + R² asin(u/R)/2]₀ᴸ
    //               + R² L − L³/3.
    // The slope at the cylinder is 0. Here L = 2.4 and r₀ = 0.1: h = 0.4,
    // R = (5.76 + 0.16)/0.8 = 7.4, √(R² − L²) = 7 exactly, c = −6.9.
    let (length, radius, c): (f64, f64, f64) = (2.4, 7.4, -6.9);
    let integral = c * c * length
        + 2.0 * c * (0.5 * length * 7.0 + 0.5 * radius * radius * (length / radius).asin())
        + radius * radius * length
        - length * length * length / 3.0;
    let volume = core::f64::consts::PI * integral;
    // The volume lies between those of the inscribed frustum and of the
    // cylinder of the same length.
    let frustum = core::f64::consts::PI * length * (0.01 + 0.05 + 0.25) / 3.0;
    assert!(volume > frustum && volume < core::f64::consts::FRAC_PI_4 * length);

    let profile = Profile::builder(calibres(0.0), calibres(0.1))
        .tangent_ogive_to(calibres(length), calibres(0.5))
        .line_to(calibres(4.0), calibres(0.5))
        .line_to(calibres(4.6), calibres(0.42))
        .build()
        .unwrap();
    let g = Moore72Geometry::from_profile(&profile, calibres(2.6)).unwrap();
    assert_eq!(g.nose_end_slope(), 0.0);
    // The integral is a difference of terms near 130, so its rounding
    // error is of the order of 1e-13.
    assert!(
        (g.nose_volume() - volume).abs() < 2e-12,
        "{}",
        g.nose_volume() - volume
    );

    // The same arc stated by its radius.
    let stated = Profile::builder(calibres(0.0), calibres(0.1))
        .arc_to(
            calibres(length),
            calibres(0.5),
            calibres(radius),
            Curvature::Convex,
        )
        .line_to(calibres(4.0), calibres(0.5))
        .line_to(calibres(4.6), calibres(0.42))
        .build()
        .unwrap();
    let h = Moore72Geometry::from_profile(&stated, calibres(2.6)).unwrap();
    assert!(h.nose_end_slope().abs() < 1e-12);
    assert!((h.nose_volume() - volume).abs() < 2e-12);
}

#[test]
fn secant_ogive_slope_is_that_of_its_circle() {
    // An arc of radius R from (0, r₀) to (L, 0.5), convex. The centre
    // lies on the perpendicular bisector of the chord, on the side of
    // the axis: with chord c, half-way point (L/2, (r₀ + 0.5)/2) and
    // distance √(R² − c²/4) from it, the centre is at
    //   x_c = L/2 + √(R² − c²/4) (0.5 − r₀)/c,
    // and the slope of the circle at x = L is (x_c − L)/√(R² − (L − x_c)²).
    let (length, r0, radius): (f64, f64, f64) = (2.16, 0.09, 7.0);
    let chord = length.hypot(0.5 - r0);
    let offset = (radius * radius - 0.25 * chord * chord).sqrt();
    let center_x = 0.5 * length + offset * (0.5 - r0) / chord;
    let slope = (center_x - length) / (radius * radius - (length - center_x).powi(2)).sqrt();
    assert!(slope > 0.0 && slope < (0.5 - r0) / length);
    let profile = Profile::builder(calibres(0.0), calibres(r0))
        .arc_to(
            calibres(length),
            calibres(0.5),
            calibres(radius),
            Curvature::Convex,
        )
        .line_to(calibres(3.45), calibres(0.5))
        .line_to(calibres(4.19), calibres(0.38))
        .build()
        .unwrap();
    let g = Moore72Geometry::from_profile(&profile, calibres(2.39)).unwrap();
    assert!((g.nose_end_slope() - slope).abs() < 1e-13);
}

#[test]
fn projectile_geometry_gives_the_same_body_as_its_profile() {
    let described =
        ProjectileGeometry::new(diameter(), 5.0, 2.5, 0.0, BoundaryLayer::TurbulentTurbulent)
            .unwrap()
            .with_boattail(0.5, 0.9)
            .unwrap()
            .with_meplat_diameter(0.2)
            .unwrap();
    let g = Moore72Geometry::from_geometry(&described, 2.9).unwrap();
    let h = frustum_body();
    assert_eq!(g.reference_diameter(), h.reference_diameter());
    assert!((g.nose_end_slope() - h.nose_end_slope()).abs() < 1e-14);
    assert!((g.nose_volume() - h.nose_volume()).abs() < 1e-13);
    assert!((g.afterbody_length() - 2.0).abs() < 1e-14);
    assert!((g.base_diameter() - 0.9).abs() < 1e-14);
    assert!((g.center_of_gravity() - 2.9).abs() < 1e-15);
    assert!((g.meplat_diameter().unwrap() - 0.2).abs() < 1e-15);
}

#[test]
fn points_of_a_quartic_nose_give_its_exact_slope_and_volume() {
    // The report's five-point formulas are exact for a polynomial of
    // degree 4. Nose radius, with u the distance ahead of the cylinder:
    //   r(u) = 0.5 − 0.1 u − 0.02 u² − 0.001 u⁴, nose length 2.
    // Slope at the cylinder: dr/dx = −dr/du at u = 0, which is 0.1.
    // Volume: π ∫₀² r² du, with r² = Σ aᵢ aⱼ u^(i+j) integrated term by
    // term.
    let a: [f64; 5] = [0.5, -0.1, -0.02, 0.0, -0.001];
    let radius = |u: f64| a.iter().rev().fold(0.0, |sum, &c| sum * u + c);
    let nose_length: f64 = 2.0;
    let mut integral = 0.0;
    for (i, ai) in a.iter().enumerate() {
        for (j, aj) in a.iter().enumerate() {
            let power = (i + j + 1) as i32;
            integral += ai * aj * nose_length.powi(power) / f64::from(power);
        }
    }
    let volume = core::f64::consts::PI * integral;

    let mut points: Vec<(f64, f64)> = [0.0, 0.3, 0.7, 1.0, 1.4, 1.7, 2.0]
        .iter()
        .map(|&x| (x, radius(nose_length - x)))
        .collect();
    assert_eq!(points[6], (2.0, 0.5));
    assert!((points[0].1 - 0.204).abs() < 1e-15);
    points.push((3.5, 0.5));
    points.push((4.2, 0.42));
    let g = Moore72Geometry::from_points(diameter(), &points, 7, 2.0).unwrap();
    assert!((g.nose_end_slope() - 0.1).abs() < 1e-13);
    assert!((g.nose_volume() - volume).abs() < 1e-13);
    assert!((g.nose_length() - 2.0).abs() < 1e-15);
    assert!((g.afterbody_length() - 1.5).abs() < 1e-15);
    assert!((g.boattail_length() - 0.7).abs() < 1e-14);
    assert!((g.base_diameter() - 0.84).abs() < 1e-15);
    assert!((g.meplat_diameter().unwrap() - 0.408).abs() < 1e-15);

    // The origin of x is free: the same table shifted gives the same body.
    let shifted: Vec<(f64, f64)> = points.iter().map(|&(x, r)| (x + 1.0, r)).collect();
    let h = Moore72Geometry::from_points(diameter(), &shifted, 7, 2.0).unwrap();
    assert!((h.nose_end_slope() - g.nose_end_slope()).abs() < 1e-13);
    assert!((h.nose_volume() - g.nose_volume()).abs() < 1e-13);
}

#[test]
fn point_tables_are_validated() {
    let good = SAMPLE_POINTS;
    let d = diameter();
    let invalid = |points: &[(f64, f64)], nose: usize, cg: f64| {
        matches!(
            Moore72Geometry::from_points(d, points, nose, cg),
            Err(Error::InvalidParameter { .. })
        )
    };
    assert!(Moore72Geometry::from_points(d, &good, 8, 2.9).is_ok());
    // Fewer than five nose points; a count that does not leave two more.
    assert!(invalid(&good[4..], 4, 1.0));
    assert!(invalid(&good, 7, 2.9));
    assert!(invalid(&good, 9, 2.9));
    assert!(invalid(&good[..9], 8, 2.9));
    let altered = |index: usize, point: (f64, f64)| {
        let mut points = good;
        points[index] = point;
        points
    };
    // x that does not increase; values that are not finite.
    assert!(invalid(&altered(3, (0.79, 0.3188)), 8, 2.9));
    assert!(invalid(&altered(3, (f64::NAN, 0.3188)), 8, 2.9));
    assert!(invalid(&altered(3, (1.1849, f64::INFINITY)), 8, 2.9));
    // A nose radius that decreases, is zero, or exceeds the cylinder's.
    assert!(invalid(&altered(3, (1.1849, 0.24)), 8, 2.9));
    assert!(invalid(&altered(0, (0.0, 0.0)), 8, 2.9));
    assert!(invalid(&altered(6, (2.37, 0.51)), 8, 2.9));
    // A nose or a cylinder that does not end at the reference radius.
    assert!(invalid(&altered(7, (2.7499, 0.499)), 8, 2.9));
    assert!(invalid(&altered(8, (4.1997, 0.501)), 8, 2.9));
    // A centre of gravity outside the body.
    assert!(invalid(&good, 8, 0.0));
    assert!(invalid(&good, 8, 5.2));
    // A flare is withheld.
    assert!(matches!(
        Moore72Geometry::from_points(d, &altered(9, (5.2, 0.55)), 8, 2.9),
        Err(Error::Moore72GeometryWithheld { .. })
    ));
}

// ---------------------------------------------------------------------
// What is withheld
// ---------------------------------------------------------------------

fn withheld_feature(result: Result<Moore72Geometry, Error>) -> &'static str {
    match result {
        Err(Error::Moore72GeometryWithheld { feature, reason }) => {
            assert!(!reason.is_empty());
            feature
        }
        other => panic!("expected a withheld geometry, got {other:?}"),
    }
}

/// A profile through the given points (calibres), all straight.
fn polygon(points: &[(f64, f64)]) -> Profile {
    let mut builder = Profile::builder(calibres(points[0].0), calibres(points[0].1));
    for &(x, r) in &points[1..] {
        builder = builder.line_to(calibres(x), calibres(r));
    }
    builder.build().unwrap()
}

#[test]
fn profiles_outside_the_offered_class_are_withheld_by_name() {
    let cg = calibres(2.5);
    let from = |points: &[(f64, f64)]| Moore72Geometry::from_profile(&polygon(points), cg);
    // The offered class.
    assert!(from(&[(0.0, 0.1), (2.5, 0.5), (4.5, 0.5), (5.0, 0.45)]).is_ok());
    // A pointed nose.
    assert_eq!(
        withheld_feature(from(&[(0.0, 0.0), (2.5, 0.5), (4.5, 0.5), (5.0, 0.45)])),
        "a sharp-pointed nose"
    );
    // A rounded nose cap: a quarter circle from the axis.
    let capped = Profile::builder(calibres(0.0), calibres(0.0))
        .arc_to(
            calibres(0.1),
            calibres(0.1),
            calibres(0.1),
            Curvature::Convex,
        )
        .line_to(calibres(2.5), calibres(0.5))
        .line_to(calibres(4.5), calibres(0.5))
        .line_to(calibres(5.0), calibres(0.45))
        .build()
        .unwrap();
    assert_eq!(
        withheld_feature(Moore72Geometry::from_profile(&capped, cg)),
        "a rounded or spherical nose cap"
    );
    // A rotating band: steps in radius.
    assert_eq!(
        withheld_feature(from(&[
            (0.0, 0.1),
            (2.5, 0.5),
            (3.0, 0.5),
            (3.0, 0.52),
            (3.2, 0.52),
            (3.2, 0.5),
            (4.5, 0.5),
            (5.0, 0.45)
        ])),
        "a step in the profile (a rotating band, a cannelure or a shoulder)"
    );
    // A nose of two cones.
    assert_eq!(
        withheld_feature(from(&[
            (0.0, 0.1),
            (1.0, 0.35),
            (2.5, 0.5),
            (4.5, 0.5),
            (5.0, 0.45)
        ])),
        "a nose of more than one segment"
    );
    // No cylinder; no boattail.
    assert_eq!(
        withheld_feature(from(&[(0.0, 0.1), (2.5, 0.5), (5.0, 0.45)])),
        "a body without a cylindrical afterbody"
    );
    assert_eq!(
        withheld_feature(from(&[(0.0, 0.1), (2.5, 0.5), (5.0, 0.5)])),
        "a body without a boattail"
    );
    // A boattail of two cones; a curved boattail.
    assert_eq!(
        withheld_feature(from(&[
            (0.0, 0.1),
            (2.5, 0.5),
            (4.0, 0.5),
            (4.5, 0.47),
            (5.0, 0.4)
        ])),
        "a boattail that is not one cone"
    );
    let curved = Profile::builder(calibres(0.0), calibres(0.1))
        .line_to(calibres(2.5), calibres(0.5))
        .line_to(calibres(4.5), calibres(0.5))
        .arc_to(
            calibres(5.0),
            calibres(0.45),
            calibres(3.0),
            Curvature::Convex,
        )
        .build()
        .unwrap();
    assert_eq!(
        withheld_feature(Moore72Geometry::from_profile(&curved, cg)),
        "a boattail that is not one cone"
    );
    // A flare.
    assert_eq!(
        withheld_feature(from(&[(0.0, 0.1), (2.5, 0.4), (4.5, 0.4), (5.0, 0.5)])),
        "a flare (a base wider than the cylinder)"
    );
    // A bulge ahead of a narrower cylinder: the largest diameter is not
    // the cylinder's.
    assert!(matches!(
        from(&[(0.0, 0.1), (2.0, 0.5), (2.5, 0.45), (4.5, 0.45), (5.0, 0.4)]),
        Err(Error::Moore72GeometryWithheld { .. })
    ));
    // A boattail shallower than one degree (slope 0.005/0.5 = 0.01).
    assert_eq!(
        withheld_feature(from(&[(0.0, 0.1), (2.5, 0.5), (4.5, 0.5), (5.0, 0.495)])),
        "a boattail shallower than one degree"
    );
    // An afterbody longer than 8 calibres.
    assert_eq!(
        withheld_feature(Moore72Geometry::from_profile(
            &polygon(&[(0.0, 0.1), (2.5, 0.5), (10.6, 0.5), (11.1, 0.45)]),
            calibres(5.0)
        )),
        "an afterbody longer than 8 calibres"
    );
    // A centre of gravity outside the body is an invalid parameter.
    assert!(matches!(
        Moore72Geometry::from_profile(
            &polygon(&[(0.0, 0.1), (2.5, 0.5), (4.5, 0.5), (5.0, 0.45)]),
            calibres(5.0)
        ),
        Err(Error::InvalidParameter { .. })
    ));
}

#[test]
fn stated_numbers_outside_the_offered_class_are_withheld_or_invalid() {
    let d = diameter();
    let new = |ln: f64, slope: f64, volume: f64, la: f64, lb: f64, base: f64, cg: f64| {
        Moore72Geometry::new(d, ln, slope, volume, la, lb, base, cg)
    };
    assert!(new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 2.9).is_ok());
    // The limits of the listing: an afterbody of 0.01 calibre or less
    // and a boattail shorter than 0.02 have no term.
    assert_eq!(
        withheld_feature(new(2.5, 0.16, 0.81, 0.01, 0.5, 0.9, 1.5)),
        "a body without a cylindrical afterbody"
    );
    assert!(new(2.5, 0.16, 0.81, 0.011, 0.5, 0.9, 1.5).is_ok());
    assert_eq!(
        withheld_feature(new(2.5, 0.16, 0.81, 2.0, 0.019, 0.9985, 2.9)),
        "a body without a boattail"
    );
    assert!(new(2.5, 0.16, 0.81, 2.0, 0.02, 0.9985, 2.9).is_ok());
    assert_eq!(
        withheld_feature(new(2.5, 0.16, 0.81, 8.001, 0.5, 0.9, 2.9)),
        "an afterbody longer than 8 calibres"
    );
    assert!(new(2.5, 0.16, 0.81, 8.0, 0.5, 0.9, 2.9).is_ok());
    assert_eq!(
        withheld_feature(new(2.5, 0.16, 0.81, 2.0, 0.5, 1.1, 2.9)),
        "a flare (a base wider than the cylinder)"
    );
    // One degree as the listing takes it: a slope of 1/57.293. A base
    // diameter of 1 − 2 × 0.5/57.293 = 0.98254586 is exactly that.
    assert_eq!(
        withheld_feature(new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9826, 2.9)),
        "a boattail shallower than one degree"
    );
    assert!(new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9825, 2.9).is_ok());
    // A long, narrow boattail behind a short blunt nose: the boattail
    // term outweighs the others and no centre of pressure exists.
    assert_eq!(
        withheld_feature(new(1.5, 0.3, 0.6, 0.3, 1.6, 0.5, 1.5)),
        "a body whose estimated normal-force slope is zero or negative"
    );
    // Values that are not finite or outside their ranges.
    for result in [
        Moore72Geometry::new(
            Length::from_meters(0.0),
            2.5,
            0.16,
            0.81,
            2.0,
            0.5,
            0.9,
            2.9,
        ),
        Moore72Geometry::new(
            Length::from_meters(f64::NAN),
            2.5,
            0.16,
            0.81,
            2.0,
            0.5,
            0.9,
            2.9,
        ),
        new(0.0, 0.16, 0.81, 2.0, 0.5, 0.9, 2.9),
        new(f64::INFINITY, 0.16, 0.81, 2.0, 0.5, 0.9, 2.9),
        new(2.5, -0.01, 0.81, 2.0, 0.5, 0.9, 2.9),
        new(2.5, f64::NAN, 0.81, 2.0, 0.5, 0.9, 2.9),
        new(2.5, 0.16, 0.0, 2.0, 0.5, 0.9, 2.9),
        // More than the cylinder of the nose's length, π/4 × 2.5 = 1.9635.
        new(2.5, 0.16, 1.97, 2.0, 0.5, 0.9, 2.9),
        new(2.5, 0.16, 0.81, -1.0, 0.5, 0.9, 2.9),
        new(2.5, 0.16, 0.81, f64::NAN, 0.5, 0.9, 2.9),
        new(2.5, 0.16, 0.81, 2.0, -0.5, 0.9, 2.9),
        new(2.5, 0.16, 0.81, 2.0, 0.5, -0.1, 2.9),
        new(2.5, 0.16, 0.81, 2.0, 0.5, f64::NAN, 2.9),
        new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 0.0),
        new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 5.0),
        new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9, f64::NAN),
    ] {
        assert!(
            matches!(result, Err(Error::InvalidParameter { .. })),
            "{result:?}"
        );
    }
    let g = new(2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 2.9).unwrap();
    assert_eq!(g.meplat_diameter(), None);
    for meplat in [0.0, 1.0, -0.2, f64::NAN] {
        assert!(matches!(
            g.with_meplat_diameter(meplat),
            Err(Error::InvalidParameter { .. })
        ));
    }
    assert_eq!(
        g.with_meplat_diameter(0.2).unwrap().meplat_diameter(),
        Some(0.2)
    );
}

#[test]
fn drag_estimator_geometry_outside_the_offered_class_is_withheld() {
    let base =
        ProjectileGeometry::new(diameter(), 5.0, 2.5, 0.5, BoundaryLayer::TurbulentTurbulent)
            .unwrap();
    let offered = base
        .with_boattail(0.5, 0.9)
        .unwrap()
        .with_meplat_diameter(0.2)
        .unwrap();
    assert!(Moore72Geometry::from_geometry(&offered, 2.9).is_ok());
    assert_eq!(
        withheld_feature(Moore72Geometry::from_geometry(
            &offered.with_band_diameter(1.02).unwrap(),
            2.9
        )),
        "a step in the profile (a rotating band, a cannelure or a shoulder)"
    );
    assert_eq!(
        withheld_feature(Moore72Geometry::from_geometry(
            &base.with_boattail(0.5, 0.9).unwrap(),
            2.9
        )),
        "a sharp-pointed nose"
    );
    assert_eq!(
        withheld_feature(Moore72Geometry::from_geometry(
            &base.with_meplat_diameter(0.2).unwrap(),
            2.9
        )),
        "a body without a boattail"
    );
    assert_eq!(
        withheld_feature(Moore72Geometry::from_geometry(
            &base
                .with_boattail(0.5, 1.1)
                .unwrap()
                .with_meplat_diameter(0.2)
                .unwrap(),
            2.9
        )),
        "a flare (a base wider than the cylinder)"
    );
}

#[test]
fn withheld_error_says_what_and_why() {
    let error = Moore72Geometry::new(diameter(), 2.5, 0.16, 0.81, 9.0, 0.5, 0.9, 2.9).unwrap_err();
    assert_eq!(
        error.to_string(),
        "the Moore 1972 normal-force estimator is not offered for an afterbody longer than 8 calibres: the afterbody tables of the listing end at 8 calibres and are not extrapolated"
    );
}

// ---------------------------------------------------------------------
// Warnings and Mach range
// ---------------------------------------------------------------------

#[test]
fn warnings_name_each_condition_outside_the_report() {
    let always = Moore72Warning::AboveSampleMachSpan {
        above: 1.05,
        to: 1.18,
    };
    // The hand-calculation body has a boattail within the limit, a nose
    // longer than 1.5 calibres, a small meplat and a short afterbody.
    let plain = estimate_coefficients(&frustum_body());
    assert_eq!(plain.warnings(), &[always]);

    let d = diameter();
    // A boattail of slope −0.2: less one degree it is beyond −0.0872.
    let steep = Moore72Geometry::new(d, 2.5, 0.16, 0.81, 2.0, 0.5, 0.8, 2.9).unwrap();
    let warnings = estimate_coefficients(&steep).warnings().to_vec();
    assert_eq!(warnings.len(), 2);
    match warnings[0] {
        Moore72Warning::BoattailAngleLimited {
            given_slope,
            used_slope,
        } => {
            assert!((given_slope - -0.2).abs() < 1e-15);
            assert_eq!(used_slope, -0.0872);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(warnings[1], always);

    let short_nose = Moore72Geometry::new(d, 1.2, 0.3, 0.5, 2.0, 0.5, 0.9, 2.0).unwrap();
    assert_eq!(
        estimate_coefficients(&short_nose).warnings(),
        &[
            Moore72Warning::NoseShorterThanFitted { nose_length: 1.2 },
            always
        ]
    );
    let at_limit = Moore72Geometry::new(d, 1.5, 0.3, 0.6, 2.0, 0.5, 0.9, 2.0).unwrap();
    assert_eq!(estimate_coefficients(&at_limit).warnings(), &[always]);

    let blunt = frustum_body().with_meplat_diameter(0.6).unwrap();
    assert_eq!(
        estimate_coefficients(&blunt).warnings(),
        &[
            Moore72Warning::MeplatLargerThanFitted {
                meplat_diameter: 0.6
            },
            always
        ]
    );
    let half = frustum_body().with_meplat_diameter(0.5).unwrap();
    assert_eq!(estimate_coefficients(&half).warnings(), &[always]);

    let long = Moore72Geometry::new(d, 2.5, 0.16, 0.81, 7.5, 0.5, 0.9, 5.0).unwrap();
    assert_eq!(
        estimate_coefficients(&long).warnings(),
        &[
            Moore72Warning::AfterbodyBeyondFigure {
                afterbody_length: 7.5
            },
            always
        ]
    );
    let seven = Moore72Geometry::new(d, 2.5, 0.16, 0.81, 7.0, 0.5, 0.9, 5.0).unwrap();
    assert_eq!(estimate_coefficients(&seven).warnings(), &[always]);
}

#[test]
fn mach_range_is_closed_and_not_extrapolated() {
    assert_eq!(MACH_RANGE, (0.0, 1.18));
    assert_eq!(SAMPLE_MACH_SPAN, (0.5, 1.05));
    let g = frustum_body();
    assert!(coefficients_at(&g, 0.0).is_ok());
    assert!(coefficients_at(&g, 1.18).is_ok());
    for mach in [-1e-9, 1.18 + 1e-9, 1.2, 2.0, f64::NAN, f64::INFINITY] {
        match coefficients_at(&g, mach) {
            Err(Error::MachOutOfRange { min, max, .. }) => {
                assert_eq!((min, max), (0.0, 1.18));
            }
            other => panic!("{other:?}"),
        }
    }
    // The span of the report's sample output, marked at each node.
    for (mach, within) in [
        (0.0, false),
        (0.499, false),
        (0.5, true),
        (0.8, true),
        (1.05, true),
        (1.0501, false),
        (1.18, false),
    ] {
        assert_eq!(
            coefficients_at(&g, mach).unwrap().within_sample_mach_span,
            within
        );
    }
}

#[test]
fn estimate_holds_the_routine_at_every_mach_number_of_the_grid() {
    let g = sample();
    let estimate = estimate_coefficients(&g);
    assert_eq!(estimate.geometry(), &g);
    assert_eq!(estimate.nodes().len(), MACH_NUMBERS.len());
    assert_eq!(MACH_NUMBERS[0], 0.0);
    assert_eq!(MACH_NUMBERS[MACH_NUMBERS.len() - 1], 1.18);
    for (node, &mach) in estimate.nodes().iter().zip(&MACH_NUMBERS) {
        assert_eq!(node.mach, mach);
        assert_eq!(*node, coefficients_at(&g, mach).unwrap());
    }
    // The Mach numbers of the report's sample output are on the grid.
    for mach in [0.5, 0.7, 0.9, 0.95, 1.0, 1.05] {
        assert!(MACH_NUMBERS.contains(&mach));
    }
}

// ---------------------------------------------------------------------
// Structure of the result
// ---------------------------------------------------------------------

#[test]
fn terms_sum_and_the_moment_transfers_exactly() {
    for g in [sample(), frustum_body()] {
        for &mach in &MACH_NUMBERS {
            let node = coefficients_at(&g, mach).unwrap();
            let sum = node.nose_normal_force_slope
                + node.afterbody_normal_force_slope
                + node.boattail_normal_force_slope;
            assert!((node.normal_force_slope - sum).abs() < 1e-14);
            assert!(node.boattail_normal_force_slope < 0.0);
            if mach < 0.4 {
                assert_eq!(node.afterbody_normal_force_slope, 0.0);
            }
            // Moment about the nose = −force × arm; about the centre of
            // gravity = force × (distance of the centre of gravity aft of
            // the centre of pressure).
            assert!(
                (node.pitching_moment_slope_about_nose
                    + node.normal_force_slope * node.center_of_pressure)
                    .abs()
                    < 1e-13
            );
            let transferred =
                node.normal_force_slope * (g.center_of_gravity() - node.center_of_pressure);
            assert!((node.overturning_moment_slope - transferred).abs() < 1e-13);
        }
    }
}

#[test]
fn centre_of_gravity_enters_only_the_overturning_moment() {
    let d = diameter();
    let fore = Moore72Geometry::new(d, 2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 1.0).unwrap();
    let aft = Moore72Geometry::new(d, 2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 3.5).unwrap();
    for mach in [0.0, 0.3, 0.75, 0.97, 1.1] {
        let (a, b) = (
            coefficients_at(&fore, mach).unwrap(),
            coefficients_at(&aft, mach).unwrap(),
        );
        assert_eq!(a.normal_force_slope, b.normal_force_slope);
        assert_eq!(a.center_of_pressure, b.center_of_pressure);
        assert_eq!(
            a.pitching_moment_slope_about_nose,
            b.pitching_moment_slope_about_nose
        );
        // Moving the centre of gravity aft by 2.5 calibres adds 2.5 C_Nα.
        assert!(
            (b.overturning_moment_slope - a.overturning_moment_slope - 2.5 * a.normal_force_slope)
                .abs()
                < 1e-13
        );
    }
}

#[test]
fn nose_volume_and_reference_diameter_do_not_enter_the_normal_force() {
    let other_volume =
        Moore72Geometry::new(diameter(), 2.5, 0.16, 0.95, 2.0, 0.5, 0.9, 2.9).unwrap();
    let other_diameter = Moore72Geometry::new(
        Length::from_millimeters(7.82),
        2.5,
        0.16,
        0.81,
        2.0,
        0.5,
        0.9,
        2.9,
    )
    .unwrap();
    let g = Moore72Geometry::new(diameter(), 2.5, 0.16, 0.81, 2.0, 0.5, 0.9, 2.9).unwrap();
    for mach in [0.2, 0.8, 1.0, 1.15] {
        let node = coefficients_at(&g, mach).unwrap();
        let volume = coefficients_at(&other_volume, mach).unwrap();
        assert_eq!(node.normal_force_slope, volume.normal_force_slope);
        // A larger nose volume moves the nose's centre of pressure
        // forward by ΔV/(3.14159 × 0.25): 0.14/0.7853975 = 0.178254.
        let shift = (volume.pitching_moment_slope_about_nose
            - node.pitching_moment_slope_about_nose)
            / node.nose_normal_force_slope;
        assert!((shift - 0.178_254).abs() < 1e-6);
        assert_eq!(node, coefficients_at(&other_diameter, mach).unwrap());
    }
}

#[test]
fn boattail_steeper_than_the_limit_gives_the_same_estimate_whatever_its_angle() {
    // The listing takes 1/57.293 off the slope and limits the result to
    // −0.0872. The limit acts for a cone steeper than
    // 0.0872 + 1/57.293 = 0.10465, which is 5.97 degrees.
    let d = diameter();
    let body = |degrees: f64| {
        let base = 1.0 - 2.0 * 0.6 * degrees.to_radians().tan();
        Moore72Geometry::new(d, 2.5, 0.16, 0.81, 2.0, 0.6, base, 2.9).unwrap()
    };
    let nodes = |degrees: f64| estimate_coefficients(&body(degrees)).nodes().to_vec();
    let seven = nodes(7.0);
    assert_eq!(nodes(9.0), seven);
    assert_eq!(nodes(13.0), seven);
    assert_eq!(body(13.0).effective_boattail_slope(), -0.0872);
    assert!((body(13.0).effective_base_diameter() - (1.0 - 2.0 * 0.6 * 0.0872)).abs() < 1e-15);
    // Below the limit the angle matters.
    let five = nodes(5.0);
    let four = nodes(4.0);
    assert_ne!(five, seven);
    assert_ne!(four, five);
    assert!(
        (body(5.0).effective_boattail_slope() - (-(5f64.to_radians().tan()) + 1.0 / 57.293)).abs()
            < 1e-15
    );
    // A shallower boattail loses less normal force.
    assert!(four[300].boattail_normal_force_slope > five[300].boattail_normal_force_slope);
    assert!(five[300].boattail_normal_force_slope > seven[300].boattail_normal_force_slope);
}

#[test]
fn boattail_term_vanishes_as_the_effective_base_reaches_the_cylinder() {
    // A cone barely steeper than one degree: effective slope −1e-9.
    let base = 1.0 - 2.0 * 0.5 * (1.0 / 57.293 + 1e-9);
    let g = Moore72Geometry::new(diameter(), 2.5, 0.16, 0.81, 2.0, 0.5, base, 2.9).unwrap();
    assert!((g.effective_base_diameter() - 1.0).abs() < 2e-9);
    for mach in [0.0, 0.6, 1.0, 1.18] {
        let node = coefficients_at(&g, mach).unwrap();
        // −G (1 − d_b²) with G at most 3.65 and 1 − d_b² ≈ 2e-9.
        assert!(node.boattail_normal_force_slope < 0.0);
        assert!(node.boattail_normal_force_slope > -1e-8);
    }
}

#[test]
fn estimate_is_continuous_in_mach_number() {
    // The routine changes statement at Mach 0.4, 0.6, 0.8 and 1.0. One
    // rounding step below each, the estimate differs by the slope times
    // that step, except at Mach 1 where the boattail term is a function
    // of √|M² − 1| and the difference is of the order of 1e-7.
    for g in [sample(), frustum_body()] {
        for at in [0.4, 0.6, 0.8] {
            let below = coefficients_at(&g, at * (1.0 - 2e-16)).unwrap();
            let node = coefficients_at(&g, at).unwrap();
            assert!((below.normal_force_slope - node.normal_force_slope).abs() < 1e-12);
            assert!((below.overturning_moment_slope - node.overturning_moment_slope).abs() < 1e-12);
        }
        let node = coefficients_at(&g, 1.0).unwrap();
        for near in [1.0 - 1e-15, 1.0 + 1e-15] {
            let other = coefficients_at(&g, near).unwrap();
            assert!((other.normal_force_slope - node.normal_force_slope).abs() < 1e-6);
            assert!((other.overturning_moment_slope - node.overturning_moment_slope).abs() < 1e-5);
        }
    }
}

// ---------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------

/// A drag curve with a transonic rise, for the lift conversion. The
/// numbers are arbitrary inputs of the test.
fn drag_curve() -> DragTable {
    DragTable::new(&[
        (0.0, 0.14),
        (0.8, 0.14),
        (0.9, 0.16),
        (0.95, 0.24),
        (1.0, 0.43),
        (1.05, 0.449),
        (1.2, 0.434),
        (2.5, 0.32),
    ])
    .unwrap()
}

/// Spin properties without coefficient tables for a body of the given
/// diameter. The mass, inertias and twist are arbitrary inputs.
fn spin_of(diameter: Length, mass: Mass) -> SpinProperties {
    SpinProperties::new(
        mass,
        diameter,
        MomentOfInertia::from_kilogram_square_meters(0.076),
        MomentOfInertia::from_kilogram_square_meters(0.75),
        Twist::right_hand(Length::from_meters(3.175)).unwrap(),
    )
    .unwrap()
}

fn bare_spin_properties() -> SpinProperties {
    spin_of(Length::from_millimeters(127.0), Mass::from_kilograms(31.75))
}

/// A projectile whose drag model is its own drag curve: the form factor
/// is 1 by definition, so its ballistic coefficient is m/d².
fn own_curve_projectile<D: DragModel>(drag: D, spin: SpinProperties) -> Projectile<D> {
    Projectile::from_mass_and_diameter(drag, spin.mass(), spin.diameter(), 1.0)
        .unwrap()
        .with_spin(spin)
}

/// The 7.62 mm body of the examples: reference diameter 7.82 mm.
fn bullet() -> Moore72Geometry {
    let d = Length::from_millimeters(7.82);
    let profile = Profile::builder(0.0 * d, 0.09 * d)
        .arc_to(2.16 * d, 0.5 * d, 7.0 * d, Curvature::Convex)
        .line_to(3.45 * d, 0.5 * d)
        .line_to(4.19 * d, 0.3762 * d)
        .build()
        .unwrap();
    Moore72Geometry::from_profile(&profile, 2.39 * d).unwrap()
}

/// Spin properties of the bullet: 11.3 g, 7.82 mm.
fn bullet_spin() -> SpinProperties {
    SpinProperties::new(
        Mass::from_grams(11.3),
        Length::from_millimeters(7.82),
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(7.4e-7),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap()
}

/// By hand, from exact unit definitions (1 lb = 0.45359237 kg, 1 in =
/// 0.0254 m): 1 lb/in² = 0.45359237/0.00064516 = 703.069 579 639 16 kg/m².
const KG_PER_M2_PER_LB_PER_IN2: f64 = 703.069_579_639_159_3;

/// The sectional density m/d² of the bullet: 0.0113 kg/(0.00782 m)² =
/// 0.0113/0.0000611524 = 184.784 243 954 45 kg/m².
const BULLET_SECTIONAL_DENSITY: f64 = 184.784_243_954_448_24;

#[test]
fn lift_with_the_projectiles_own_curve_is_the_normal_force_less_that_curve() {
    let g = sample();
    let estimate = estimate_coefficients(&g);
    let node = coefficients_at(&g, 0.9).unwrap();
    assert_eq!(node.lift_force_slope(0.25), node.normal_force_slope - 0.25);

    // A drag model that is the projectile's own curve, with the
    // ballistic coefficient m/d²: the form factor is 1 by definition, so
    // C_Lα + C_D,curve = C_Nα at every Mach number of the table.
    let curve = drag_curve();
    let projectile = own_curve_projectile(drag_curve(), bare_spin_properties());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.mach_range(), (0.0, 1.18));
    let points: Vec<(f64, f64)> = table.points().collect();
    assert_eq!(points.len(), MACH_NUMBERS.len());
    for (&(mach, value), node) in points.iter().zip(estimate.nodes()) {
        assert_eq!(mach, node.mach);
        let drag = curve.drag_coefficient(mach).unwrap();
        assert!((value + drag - node.normal_force_slope).abs() < 1e-14);
    }
    // The speed of sound has no effect on a single ballistic coefficient.
    assert_eq!(
        estimate
            .lift_force_table(
                &projectile,
                Some(Velocity::from_meters_per_second(300.0)),
                Interpolation::Linear
            )
            .unwrap(),
        table
    );
    // The overturning moment table holds the slope about the centre of
    // gravity.
    let table = estimate
        .overturning_moment_table(Interpolation::MonotoneCubic)
        .unwrap();
    assert_eq!(table.mach_range(), (0.0, 1.18));
    assert_eq!(table.interpolation(), Interpolation::MonotoneCubic);
    for ((mach, value), node) in table.points().zip(estimate.nodes()) {
        assert_eq!(mach, node.mach);
        assert_eq!(value, node.overturning_moment_slope);
    }
    // Nothing is extrapolated.
    assert!(matches!(
        table.coefficient(1.19),
        Err(Error::MachOutOfRange { .. })
    ));
}

#[test]
fn lift_with_a_standard_drag_function_uses_the_form_factor() {
    // G7 with a ballistic coefficient of 0.22 lb/in² for a bullet of
    // 11.3 g and 7.82 mm. By hand:
    //   C = 0.22 × 703.06957963916 = 154.675 307 520 62 kg/m²;
    //   m/d² = 184.784 243 954 45 kg/m²;
    //   form factor i = (m/d²)/C = 1.194 658 972 504 8.
    // The projectile's own drag coefficient is i times the G7 function,
    // so C_Lα + i C_D,G7 = C_Nα, and not C_Lα + C_D,G7 = C_Nα.
    let c = 0.22 * KG_PER_M2_PER_LB_PER_IN2;
    assert!((c - 154.675_307_520_62).abs() < 1e-10);
    let form_factor = BULLET_SECTIONAL_DENSITY / c;
    assert!((form_factor - 1.194_658_972_504_8).abs() < 1e-12);

    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let projectile = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap(),
    )
    .with_spin(bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.mach_range(), (0.0, 1.18));
    let g7 = G7Drag::new();
    let mut largest_shortfall = 0.0_f64;
    // The table holds every Mach number of the grid (and the points of
    // the G7 table that are not on it).
    let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
    assert!(MACH_NUMBERS.iter().all(|mach| machs.contains(mach)));
    for (mach, value) in table.points() {
        let node = coefficients_at(&g, mach).unwrap();
        let reference = g7.drag_coefficient(mach).unwrap();
        assert!(
            (value + form_factor * reference - node.normal_force_slope).abs() < 1e-13,
            "Mach {mach}"
        );
        largest_shortfall = largest_shortfall.max(node.normal_force_slope - reference - value);
    }
    // With the unscaled function the lift would be too high by
    // (i − 1) C_D,G7: more than 0.07 near Mach 1, where G7 is about 0.4.
    assert!(largest_shortfall > 0.07);

    // The same through the trajectory's own drag coefficient.
    let own = projectile
        .own_drag_coefficient(0.9, Velocity::from_meters_per_second(306.0))
        .unwrap();
    assert!((own - form_factor * g7.drag_coefficient(0.9).unwrap()).abs() < 1e-14);
    let node = coefficients_at(&g, 0.9).unwrap();
    assert!((table.coefficient(0.9).unwrap() + own - node.normal_force_slope).abs() < 1e-13);
}

#[test]
fn lift_with_velocity_bands_changes_drag_at_the_band_bound() {
    // Two bands: 0.20 lb/in² below 300 m/s and 0.22 lb/in² from 300 m/s.
    // With a speed of sound of 340 m/s the bound is at Mach 300/340 =
    // 0.882 352 9. Form factors by hand, with m/d² = 184.784 243 954 45:
    //   below: 184.78424395445/(0.20 × 703.06957963916) = 1.314 124 869 755 3;
    //   above: 1.194 658 972 504 8.
    let low = BULLET_SECTIONAL_DENSITY / (0.20 * KG_PER_M2_PER_LB_PER_IN2);
    let high = BULLET_SECTIONAL_DENSITY / (0.22 * KG_PER_M2_PER_LB_PER_IN2);
    assert!((low - 1.314_124_869_755_3).abs() < 1e-12);
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let bands = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.20),
        ),
        (
            Velocity::from_meters_per_second(300.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
    ])
    .unwrap();
    let projectile = Projectile::new(G7Drag::new(), bands).with_spin(bullet_spin());
    let sound = Velocity::from_meters_per_second(340.0);
    let table = estimate
        .lift_force_table(&projectile, Some(sound), Interpolation::Linear)
        .unwrap();
    let g7 = G7Drag::new();
    let bound = 300.0 / 340.0;
    let points: Vec<(f64, f64)> = table.points().collect();
    // The grid, the two points of the G7 table that are not on it (Mach
    // 0.975 and 1.025) and the two sides of the bound.
    assert_eq!(points.len(), MACH_NUMBERS.len() + 4);
    let mut sides = Vec::new();
    for &(mach, value) in &points {
        let node = coefficients_at(&g, mach).unwrap();
        let factor = if mach * 340.0 < 300.0 { low } else { high };
        let drag = factor * g7.drag_coefficient(mach).unwrap();
        assert!(
            (value + drag - node.normal_force_slope).abs() < 1e-13,
            "Mach {mach}"
        );
        if (mach - bound).abs() < 1e-12 {
            sides.push((mach, value));
        }
    }
    // Both sides of the bound are in the table, next to each other, and
    // the lift rises there by the fall of the drag:
    // (i_below − i_above) C_D,G7.
    assert_eq!(sides.len(), 2);
    assert!(sides[0].0 * 340.0 < 300.0 && sides[1].0 * 340.0 >= 300.0);
    assert!(sides[1].0 - sides[0].0 < 2.5e-16);
    let jump = (low - high) * g7.drag_coefficient(bound).unwrap();
    assert!((sides[1].1 - sides[0].1 - jump).abs() < 1e-12);
    assert!(jump > 0.01);

    // Another speed of sound moves the bound: at 300 m/s it is Mach 1.
    let other = estimate
        .lift_force_table(
            &projectile,
            Some(Velocity::from_meters_per_second(300.0)),
            Interpolation::Linear,
        )
        .unwrap();
    // Mach 1 is on the grid, so only its lower side is added (with the
    // two points of the G7 table that are not on the grid).
    assert_eq!(other.points().count(), MACH_NUMBERS.len() + 3);
    let at_095 = coefficients_at(&g, 0.95).unwrap().normal_force_slope
        - low * g7.drag_coefficient(0.95).unwrap();
    assert!((other.coefficient(0.95).unwrap() - at_095).abs() < 1e-13);
    let at_one = coefficients_at(&g, 1.0).unwrap().normal_force_slope
        - high * g7.drag_coefficient(1.0).unwrap();
    assert!((other.coefficient(1.0).unwrap() - at_one).abs() < 1e-13);

    // Without a speed of sound the bands cannot be placed.
    let missing = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap_err();
    assert_eq!(missing, Error::Moore72SpeedOfSoundMissing);
    assert!(missing.to_string().contains("needs a speed of sound"));
    for bad in [0.0, -340.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            estimate.lift_force_table(
                &projectile,
                Some(Velocity::from_meters_per_second(bad)),
                Interpolation::Linear
            ),
            Err(Error::InvalidParameter { .. })
        ));
    }
}

#[test]
fn lift_table_covers_the_mach_numbers_the_drag_model_covers() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    // The G1 function starts above Mach 0 (near 0.03): the table starts
    // there, with the routine and the drag evaluated at that Mach number.
    let g1 = G1Drag::new();
    let (first, last) = g1.mach_range();
    assert!(first > 0.02 && first < 0.04 && last > 1.18);
    let c = 0.45 * KG_PER_M2_PER_LB_PER_IN2;
    let form_factor = BULLET_SECTIONAL_DENSITY / c;
    let projectile = Projectile::new(
        G1Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45)).unwrap(),
    )
    .with_spin(bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.mach_range(), (first, 1.18));
    let points: Vec<(f64, f64)> = table.points().collect();
    // Every Mach number of the grid above the lower end is in the table,
    // and so are the points of the G1 table, which are closer together.
    assert!(
        MACH_NUMBERS
            .iter()
            .filter(|&&mach| mach > first)
            .all(|mach| points.iter().any(|(m, _)| m == mach))
    );
    assert!(points.len() > 2 * MACH_NUMBERS.len());
    for &(mach, value) in &points {
        let node = coefficients_at(&g, mach).unwrap();
        let drag = form_factor * g1.drag_coefficient(mach).unwrap();
        assert!((value + drag - node.normal_force_slope).abs() < 1e-13);
    }
    // Below the drag model's range nothing is given.
    assert!(matches!(
        table.coefficient(0.02),
        Err(Error::MachOutOfRange { .. })
    ));
    assert!(matches!(
        projectile.own_drag_coefficient(0.02, Velocity::from_meters_per_second(6.8)),
        Err(Error::MachOutOfRange { .. })
    ));
    // The overturning moment needs no drag and keeps the whole range.
    let applied = estimate
        .apply_to(
            projectile,
            &[
                Moore72Coefficient::LiftForce,
                Moore72Coefficient::OverturningMoment,
            ],
            None,
            Interpolation::Linear,
        )
        .unwrap();
    let spin = applied.spin().unwrap();
    assert_eq!(spin.lift_force().unwrap().mach_range(), (first, 1.18));
    assert_eq!(spin.overturning_moment().unwrap().mach_range(), (0.0, 1.18));

    // A drag table from Mach 0.5 to 1.0: the lift table has those ends.
    let partial = DragTable::new(&[(0.5, 0.14), (0.9, 0.16), (1.0, 0.4)]).unwrap();
    let projectile = own_curve_projectile(partial, bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.mach_range(), (0.5, 1.0));
    let expected = MACH_NUMBERS
        .iter()
        .filter(|&&mach| (0.5..=1.0).contains(&mach))
        .count();
    assert_eq!(table.points().count(), expected);
    assert!(
        (table.coefficient(1.0).unwrap() + 0.4
            - coefficients_at(&g, 1.0).unwrap().normal_force_slope)
            .abs()
            < 1e-14
    );

    // A drag table that starts above Mach 1.18 has nothing in common
    // with the estimator.
    let supersonic = DragTable::new(&[(1.5, 0.35), (3.0, 0.3)]).unwrap();
    let projectile = own_curve_projectile(supersonic, bullet_spin());
    match estimate.lift_force_table(&projectile, None, Interpolation::Linear) {
        Err(Error::MachOutOfRange { mach, min, max }) => {
            assert_eq!((mach, min, max), (1.18, 1.5, 3.0));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn lift_needs_the_mass_and_the_diameter_of_the_estimated_body() {
    let estimate = estimate_coefficients(&bullet());
    let coefficient =
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap();
    // No spin properties: no mass and diameter for the form factor.
    let bare = Projectile::new(G7Drag::new(), coefficient.clone());
    assert!(matches!(
        estimate.lift_force_table(&bare, None, Interpolation::Linear),
        Err(Error::MissingProjectileData { .. })
    ));
    assert!(matches!(
        bare.own_drag_coefficient(0.9, Velocity::from_meters_per_second(306.0)),
        Err(Error::MissingProjectileData { .. })
    ));
    assert!(matches!(
        estimate.apply_to(
            bare,
            &[Moore72Coefficient::OverturningMoment],
            None,
            Interpolation::Linear
        ),
        Err(Error::MissingProjectileData { .. })
    ));
    // Spin properties of another diameter: the drag and the normal force
    // would be referred to different areas.
    let other = Projectile::new(G7Drag::new(), coefficient.clone()).with_spin(spin_of(
        Length::from_millimeters(7.62),
        Mass::from_grams(11.3),
    ));
    match estimate.lift_force_table(&other, None, Interpolation::Linear) {
        Err(Error::InvalidParameter { parameter, .. }) => {
            assert_eq!(parameter, "diameter of the spin properties");
        }
        other => panic!("{other:?}"),
    }
    // The same diameter written in another unit is the same diameter.
    let inches = Projectile::new(G7Drag::new(), coefficient).with_spin(spin_of(
        Length::from_inches(7.82 / 25.4),
        Mass::from_grams(11.3),
    ));
    assert!(
        estimate
            .lift_force_table(&inches, None, Interpolation::Linear)
            .is_ok()
    );
    // An airspeed that is not a speed.
    assert!(matches!(
        inches.own_drag_coefficient(0.9, Velocity::from_meters_per_second(-1.0)),
        Err(Error::InvalidParameter { .. })
    ));
}

#[test]
fn tables_follow_the_routine_between_their_mach_numbers() {
    // A table is the routine at the Mach numbers of the grid; between
    // them it is this library's interpolation. Its distance from the
    // routine evaluated there is held below 5e-5 in the normal-force
    // slope (through the lift with a constant drag) and below 5e-4 in
    // the overturning moment slope, at seven points between every pair
    // of neighbouring Mach numbers, for both interpolations. The
    // reference is the routine itself (`coefficients_at`): this is a
    // test of the resampling, not of the routine.
    //
    // Bodies: (nose length, nose-end slope, nose volume as a fraction of
    // the cylinder of the nose's length, afterbody, boattail length,
    // boattail slope, centre of gravity as a fraction of the length).
    // They include short and blunt noses, the longest afterbody, long
    // steep boattails, the centre of gravity at both ends, and the body
    // for which an earlier, coarser grid was worst: nose 1.92, afterbody
    // 7.42, boattail 1.44, centre of gravity at 31 %.
    let d = diameter();
    let mut bodies = vec![sample(), frustum_body()];
    for &(ln, slope, fill, la, lb, bslope, cg) in &[
        (1.92, 0.0, 0.6, 7.42, 1.44, -0.2, 0.31),
        (1.92, 0.1, 0.6, 7.42, 1.44, -0.2, 0.001),
        (1.92, 0.25, 0.6, 7.42, 1.44, -0.2, 0.999),
        (5.0, 0.1, 0.9, 8.0, 2.0, -0.2, 0.001),
        (5.0, 0.1, 0.6, 8.0, 2.0, -0.2, 0.31),
        (5.0, 0.5, 0.9, 8.0, 2.0, -0.03, 0.999),
        (0.25, 0.5, 0.35, 0.02, 1.0, -0.06, 0.001),
        (0.25, 0.1, 0.35, 1.0, 2.0, -0.2, 0.55),
        (0.5, 0.25, 0.6, 0.25, 0.5, -0.2, 0.999),
        (1.0, 0.0, 0.6, 2.5, 1.0, -0.2, 0.31),
        (2.16, 0.03, 0.56, 1.29, 0.74, -0.167, 0.57),
        (3.5, 0.0, 0.6, 1.5, 0.05, -0.06, 0.55),
        (2.5, 0.25, 0.9, 4.0, 1.44, -0.06, 0.001),
        (1.5, 0.1, 0.35, 6.0, 0.5, -0.03, 0.999),
    ] {
        let total = ln + la + lb;
        let volume = fill * core::f64::consts::FRAC_PI_4 * ln;
        let base = 1.0 + 2.0 * bslope * lb;
        bodies.push(Moore72Geometry::new(d, ln, slope, volume, la, lb, base, cg * total).unwrap());
    }
    let (mut worst_lift, mut worst_moment) = (0.0_f64, 0.0_f64);
    for g in &bodies {
        let projectile = own_curve_projectile(
            ConstantDrag::new(0.25).unwrap(),
            spin_of(g.reference_diameter(), Mass::from_kilograms(15.0)),
        );
        let estimate = estimate_coefficients(g);
        for interpolation in [Interpolation::Linear, Interpolation::MonotoneCubic] {
            let moment = estimate.overturning_moment_table(interpolation).unwrap();
            let lift = estimate
                .lift_force_table(&projectile, None, interpolation)
                .unwrap();
            for pair in MACH_NUMBERS.windows(2) {
                for step in 1..8 {
                    let mach = pair[0] + (pair[1] - pair[0]) * f64::from(step) / 8.0;
                    let node = coefficients_at(g, mach).unwrap();
                    let moment_error =
                        (moment.coefficient(mach).unwrap() - node.overturning_moment_slope).abs();
                    let lift_error =
                        (lift.coefficient(mach).unwrap() - node.lift_force_slope(0.25)).abs();
                    assert!(
                        moment_error < 5e-4 && lift_error < 5e-5,
                        "{g:?} {interpolation:?} Mach {mach}: {moment_error:e} {lift_error:e}"
                    );
                    worst_lift = worst_lift.max(lift_error);
                    worst_moment = worst_moment.max(moment_error);
                }
            }
        }
    }
    // The bounds are not slack by orders of magnitude: the sample holds
    // bodies near the worst found.
    assert!(worst_lift > 1e-5 && worst_moment > 1e-4);
}

/// The largest distance of a lift force table from the direct evaluation
/// C_Nα(M) − C_D(M), with the routine (`coefficients_at`) and the
/// projectile's own drag (`Projectile::own_drag_coefficient`), at seven
/// points inside every interval of the table. The reference uses nothing
/// of the table code.
fn worst_lift_residual<D: DragModel>(
    g: &Moore72Geometry,
    projectile: &Projectile<D>,
    table: &CoefficientTable,
    sound: f64,
) -> f64 {
    let points: Vec<(f64, f64)> = table.points().collect();
    let mut worst = 0.0_f64;
    for pair in points.windows(2) {
        let (a, b) = (pair[0].0, pair[1].0);
        for step in 1..8 {
            let mach = a + (b - a) * f64::from(step) / 8.0;
            if !(mach > a && mach < b) {
                // An interval of one unit in the last place (the two
                // sides of a band bound) has no interior.
                continue;
            }
            let direct = coefficients_at(g, mach).unwrap().normal_force_slope
                - projectile
                    .own_drag_coefficient(mach, Velocity::from_meters_per_second(mach * sound))
                    .unwrap();
            worst = worst.max((table.coefficient(mach).unwrap() - direct).abs());
        }
    }
    worst
}

/// A drag curve whose Mach numbers are 0.0003 to 0.0006 away from the
/// Mach numbers of the estimator's grid. The numbers are arbitrary
/// inputs of the test.
fn off_grid_drag_points() -> [(f64, f64); 9] {
    [
        (0.0, 0.14),
        (0.5004, 0.14),
        (0.8003, 0.142),
        (0.9006, 0.16),
        (0.9504, 0.24),
        (1.0003, 0.43),
        (1.0506, 0.449),
        (1.2004, 0.434),
        (2.5, 0.32),
    ]
}

#[test]
fn lift_table_holds_the_drag_models_own_mach_numbers() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let drag =
        DragTable::with_interpolation(&off_grid_drag_points(), Interpolation::Linear).unwrap();
    assert_eq!(drag.mach_nodes().len(), 9);
    let projectile = own_curve_projectile(drag, bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
    // The six points of the drag curve strictly inside Mach 0 to 1.18
    // are in the table, with the whole grid.
    for &(mach, _) in &off_grid_drag_points()[1..7] {
        assert!(machs.contains(&mach), "{mach}");
    }
    for mach in MACH_NUMBERS {
        assert!(machs.contains(&mach), "{mach}");
    }
    assert_eq!(machs.len(), MACH_NUMBERS.len() + 6);
    // A point of the drag curve on the grid is not doubled. The G7 table
    // has its points at multiples of 0.025 and 0.05 up to Mach 1.2; all
    // are on the grid except Mach 0.975 and 1.025, where the grid is
    // spaced unevenly about Mach 1.
    let g7 = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap(),
    )
    .with_spin(bullet_spin());
    assert!(G7Drag::new().mach_nodes().len() > 40);
    let table = estimate
        .lift_force_table(&g7, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.points().count(), MACH_NUMBERS.len() + 2);
    let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
    assert!(machs.contains(&0.975) && machs.contains(&1.025));
    // A model without points adds none.
    assert!(ConstantDrag::new(0.3).unwrap().mach_nodes().is_empty());
}

#[test]
fn lift_table_follows_the_normal_force_less_the_drag_between_its_mach_numbers() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let linear = Interpolation::Linear;
    let cubic = Interpolation::MonotoneCubic;
    let coefficient =
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap();

    // A linearly interpolated drag curve off the grid, in a linear lift
    // table: the drag is reproduced exactly between the table's Mach
    // numbers, so what is left is the resampling of the normal force,
    // bounded as in `tables_follow_the_routine_between_their_mach_numbers`.
    let off_grid = own_curve_projectile(
        DragTable::with_interpolation(&off_grid_drag_points(), linear).unwrap(),
        bullet_spin(),
    );
    let table = estimate.lift_force_table(&off_grid, None, linear).unwrap();
    let residual = worst_lift_residual(&g, &off_grid, &table, 340.0);
    assert!(residual < 5e-5, "{residual:e}");
    // That the drag itself is reproduced: with the normal-force slope
    // interpolated linearly between the same Mach numbers (by hand
    // here), the table is that less the drag evaluated directly, to
    // rounding. A drag sampled anywhere but at its own points would miss
    // this by the 1e-4 to 1e-3 of its corners.
    let points: Vec<(f64, f64)> = table.points().collect();
    let mut drag_residual = 0.0_f64;
    for pair in points.windows(2) {
        let (a, b) = (pair[0].0, pair[1].0);
        let at_a = coefficients_at(&g, a).unwrap().normal_force_slope;
        let at_b = coefficients_at(&g, b).unwrap().normal_force_slope;
        for step in 1..8 {
            let mach = a + (b - a) * f64::from(step) / 8.0;
            let normal_force = at_a + (at_b - at_a) * ((mach - a) / (b - a));
            let drag = off_grid
                .own_drag_coefficient(mach, Velocity::from_meters_per_second(340.0 * mach))
                .unwrap();
            drag_residual =
                drag_residual.max((table.coefficient(mach).unwrap() - (normal_force - drag)).abs());
        }
    }
    assert!(drag_residual < 1e-12, "{drag_residual:e}");

    // Every other pairing leaves, besides that, the difference between
    // two interpolation rules over one interval of the table. The bounds
    // are those the documentation states as measured, with a margin; the
    // comment on each gives the value found for this body.
    //
    // The same curve in a cubic table: the cubic rounds each corner of
    // the linearly interpolated drag. 2.0e-4.
    let table = estimate.lift_force_table(&off_grid, None, cubic).unwrap();
    let residual = worst_lift_residual(&g, &off_grid, &table, 340.0);
    assert!(residual < 5e-4, "{residual:e}");
    assert!(residual > 5e-5, "{residual:e}");
    // The curve interpolated by the cubic rule: 4.3e-5 in a linear table,
    // 1.0e-5 in a cubic one.
    let off_grid_cubic = own_curve_projectile(
        DragTable::with_interpolation(&off_grid_drag_points(), cubic).unwrap(),
        bullet_spin(),
    );
    for (interpolation, bound) in [(linear, 1e-4), (cubic, 5e-5)] {
        let table = estimate
            .lift_force_table(&off_grid_cubic, None, interpolation)
            .unwrap();
        let residual = worst_lift_residual(&g, &off_grid_cubic, &table, 340.0);
        assert!(residual < bound, "{interpolation:?} {residual:e}");
    }
    // G7 with a form factor of 1.195: 5.7e-5 linear, 1.5e-5 cubic. G1 at
    // the same ballistic coefficient: 1.5e-5 linear, 1.0e-5 cubic.
    let g7 = Projectile::new(G7Drag::new(), coefficient.clone()).with_spin(bullet_spin());
    let g1 = Projectile::new(G1Drag::new(), coefficient).with_spin(bullet_spin());
    for (interpolation, bound) in [(linear, 1e-4), (cubic, 5e-5)] {
        let table = estimate.lift_force_table(&g7, None, interpolation).unwrap();
        let residual = worst_lift_residual(&g, &g7, &table, 340.0);
        assert!(residual < bound, "G7 {interpolation:?} {residual:e}");
        let table = estimate.lift_force_table(&g1, None, interpolation).unwrap();
        let residual = worst_lift_residual(&g, &g1, &table, 340.0);
        assert!(residual < 5e-5, "G1 {interpolation:?} {residual:e}");
    }
}

#[test]
fn lift_table_with_a_band_bound_inside_it_is_linear_on_each_side() {
    // Two bands: 0.20 lb/in² below 300 m/s and 0.22 lb/in² from 300 m/s;
    // with a speed of sound of 340 m/s the bound is at Mach 0.882.
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let bands = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.20),
        ),
        (
            Velocity::from_meters_per_second(300.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
    ])
    .unwrap();
    let sound = Some(Velocity::from_meters_per_second(340.0));
    for (name, bound) in [("G7", 1e-4), ("G1", 5e-5)] {
        // Each side of the bound follows the direct evaluation with its
        // own band, within the figure of the same drag function without
        // bands: the jump does not spread into the intervals beside it.
        let (residual, beside) = if name == "G7" {
            let projectile = Projectile::new(G7Drag::new(), bands.clone()).with_spin(bullet_spin());
            let table = estimate
                .lift_force_table(&projectile, sound, Interpolation::Linear)
                .unwrap();
            (
                worst_lift_residual(&g, &projectile, &table, 340.0),
                residual_beside(&g, &projectile, &table, 300.0 / 340.0),
            )
        } else {
            let projectile = Projectile::new(G1Drag::new(), bands.clone()).with_spin(bullet_spin());
            let table = estimate
                .lift_force_table(&projectile, sound, Interpolation::Linear)
                .unwrap();
            (
                worst_lift_residual(&g, &projectile, &table, 340.0),
                residual_beside(&g, &projectile, &table, 300.0 / 340.0),
            )
        };
        assert!(residual < bound, "{name} {residual:e}");
        // In the two intervals that touch the bound: 6.3e-6 (G7) and
        // 5.7e-6 (G1).
        assert!(beside < 3e-5, "{name} beside the bound {beside:e}");
    }

    // The monotone cubic rule would take the slopes at the two sides of
    // the jump from the jump itself; it is refused, and the error names
    // the rule to use.
    let projectile = Projectile::new(G7Drag::new(), bands.clone()).with_spin(bullet_spin());
    match estimate.lift_force_table(&projectile, sound, Interpolation::MonotoneCubic) {
        Err(error @ Error::Moore72LiftForceStep { mach }) => {
            // The upper side of the bound, Mach 300/340.
            assert!(mach * 340.0 >= 300.0 && (mach - 300.0 / 340.0).abs() < 2.5e-16);
            let message = error.to_string();
            assert!(message.contains("linear interpolation only"), "{message}");
            assert!(!message.contains("NaN"), "{message}");
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        estimate.apply_to(
            projectile.clone(),
            &[Moore72Coefficient::LiftForce],
            sound,
            Interpolation::MonotoneCubic,
        ),
        Err(Error::Moore72LiftForceStep { .. })
    ));
    // With the bound outside the table (a speed of sound of 250 m/s puts
    // it at Mach 1.2) there is no jump in it, and either rule is given.
    let slow = Some(Velocity::from_meters_per_second(250.0));
    let table = estimate
        .lift_force_table(&projectile, slow, Interpolation::MonotoneCubic)
        .unwrap();
    let residual = worst_lift_residual(&g, &projectile, &table, 250.0);
    assert!(residual < 5e-5, "{residual:e}");
}

#[test]
fn lift_table_keeps_the_two_sides_of_a_zone_limit_of_the_drag_model() {
    // The Ingalls law is given by velocity zones and steps at their
    // limits: 790, 970 and 1230 ft/s are inside the table, at Mach
    // 790/1120.27 = 0.7052, 0.8659 and 1.0979. The drag model states both
    // sides of each, and the table holds them.
    let ingalls = IngallsDrag::new();
    let nodes = ingalls.mach_nodes();
    assert_eq!(nodes.len(), 12);
    for (pair, limit) in nodes
        .chunks(2)
        .zip([790.0, 970.0, 1230.0, 1370.0, 1800.0, 2600.0])
    {
        assert!(pair[1] > pair[0] && pair[1] - pair[0] < 5e-16);
        assert!((pair[0] - limit / 1120.27).abs() < 1e-15);
        // The two sides are in different zones: the law steps by more
        // than its rounding.
        let step =
            ingalls.drag_coefficient(pair[1]).unwrap() - ingalls.drag_coefficient(pair[0]).unwrap();
        assert!(step.abs() > 1e-4, "{limit} {step:e}");
    }
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let projectile = Projectile::new(
        ingalls,
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap(),
    )
    .with_spin(bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, Interpolation::Linear)
        .unwrap();
    assert_eq!(table.points().count(), MACH_NUMBERS.len() + 6);
    // Without the two sides, the table would be off by half a step of
    // the drag (6e-4) in the interval that holds a limit. 7.8e-6.
    let residual = worst_lift_residual(&g, &projectile, &table, 340.0);
    assert!(residual < 5e-5, "{residual:e}");
    // A step cannot be given to the monotone cubic rule.
    assert!(matches!(
        estimate.lift_force_table(&projectile, None, Interpolation::MonotoneCubic),
        Err(Error::Moore72LiftForceStep { mach }) if (mach - 790.0 / 1120.27).abs() < 5e-16
    ));
}

/// The Mach number one unit in the last place above `mach`.
fn next_up(mach: f64) -> f64 {
    f64::from_bits(mach.to_bits() + 1)
}

/// The Mach number one unit in the last place below `mach`.
fn next_down(mach: f64) -> f64 {
    f64::from_bits(mach.to_bits() - 1)
}

/// A drag model of the caller with its own list of Mach numbers.
struct ListedDrag {
    table: DragTable,
    nodes: Vec<f64>,
}

impl DragModel for ListedDrag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        self.table.drag_coefficient(mach)
    }

    fn mach_range(&self) -> (f64, f64) {
        self.table.mach_range()
    }

    fn mach_nodes(&self) -> Vec<f64> {
        self.nodes.clone()
    }
}

#[test]
fn close_mach_numbers_of_a_continuous_drag_model_are_not_a_step() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let cubic = Interpolation::MonotoneCubic;
    let linear = Interpolation::Linear;
    let curve = DragTable::with_interpolation(&off_grid_drag_points(), linear).unwrap();
    let reference = estimate
        .lift_force_table(
            &own_curve_projectile(curve.clone(), bullet_spin()),
            None,
            cubic,
        )
        .unwrap();
    let reference_residual = worst_lift_residual(
        &g,
        &own_curve_projectile(curve.clone(), bullet_spin()),
        &reference,
        340.0,
    );

    // A continuous table with two points 5e-10 apart: both are ordinary
    // points of the lift table under either rule.
    let near = 0.9006 + 5e-10;
    let mut points = off_grid_drag_points().to_vec();
    points.insert(4, (near, curve.drag_coefficient(near).unwrap()));
    let close = own_curve_projectile(
        DragTable::with_interpolation(&points, linear).unwrap(),
        bullet_spin(),
    );
    for interpolation in [linear, cubic] {
        let table = estimate
            .lift_force_table(&close, None, interpolation)
            .unwrap();
        let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
        assert!(machs.contains(&0.9006) && machs.contains(&near));
        assert_eq!(machs.len(), MACH_NUMBERS.len() + 7);
    }
    // And the cubic table is no further from the direct evaluation than
    // without the extra point.
    let table = estimate.lift_force_table(&close, None, cubic).unwrap();
    let residual = worst_lift_residual(&g, &close, &table, 340.0);
    assert!(
        residual <= reference_residual * (1.0 + 1e-6),
        "{residual:e}"
    );

    // A point 5e-10 from a Mach number of the grid (0.95): kept beside it.
    let near_grid = 0.95 + 5e-10;
    let mut points = off_grid_drag_points().to_vec();
    points.insert(4, (near_grid, curve.drag_coefficient(near_grid).unwrap()));
    let beside = own_curve_projectile(
        DragTable::with_interpolation(&points, linear).unwrap(),
        bullet_spin(),
    );
    let table = estimate.lift_force_table(&beside, None, cubic).unwrap();
    let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
    assert!(machs.contains(&0.95) && machs.contains(&near_grid));
    let residual = worst_lift_residual(&g, &beside, &table, 340.0);
    assert!(
        residual <= reference_residual * (1.0 + 1e-6),
        "{residual:e}"
    );

    // Closer than 2⁻³⁶ (1.5e-11) the two secants a cubic table forms
    // would be dominated by rounding, so a cubic table leaves the upper
    // one out; a linear table, whose intervals do not depend on each
    // other, keeps it.
    let nearer = 0.9006 + 1e-12;
    let mut points = off_grid_drag_points().to_vec();
    points.insert(4, (nearer, curve.drag_coefficient(nearer).unwrap()));
    let nearest = own_curve_projectile(
        DragTable::with_interpolation(&points, linear).unwrap(),
        bullet_spin(),
    );
    let table = estimate.lift_force_table(&nearest, None, linear).unwrap();
    assert_eq!(table.points().count(), MACH_NUMBERS.len() + 7);
    let table = estimate.lift_force_table(&nearest, None, cubic).unwrap();
    assert_eq!(table.points().count(), MACH_NUMBERS.len() + 6);
    assert!(table.points().any(|(mach, _)| mach == 0.9006));
    let residual = worst_lift_residual(&g, &nearest, &table, 340.0);
    assert!(
        residual <= reference_residual * (1.0 + 1e-6),
        "{residual:e}"
    );

    // A correction with a knot 5e-10 from a point of its base.
    let corrected = CorrectedDrag::new(
        curve.clone(),
        &[(0.5, 0.0), (0.9006 + 5e-10, 0.03), (1.3, 0.0)],
    )
    .unwrap();
    let projectile = own_curve_projectile(corrected, bullet_spin());
    for interpolation in [linear, cubic] {
        let table = estimate
            .lift_force_table(&projectile, None, interpolation)
            .unwrap();
        assert_eq!(table.mach_range(), (0.5, 1.18));
    }

    // A model that lists a Mach number twice, and others out of order
    // and outside its range: the table has each once.
    let listed = ListedDrag {
        table: curve.clone(),
        nodes: vec![0.9006, 0.5004, 0.9006, 0.9006, 3.0, -1.0, 0.8003],
    };
    let projectile = own_curve_projectile(listed, bullet_spin());
    for interpolation in [linear, cubic] {
        let table = estimate
            .lift_force_table(&projectile, None, interpolation)
            .unwrap();
        assert_eq!(table.points().count(), MACH_NUMBERS.len() + 3);
    }

    // Two neighbouring Mach numbers with the same drag are not a step:
    // a velocity band bound between two equal ballistic coefficients.
    let equal = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
        (
            Velocity::from_meters_per_second(300.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
    ])
    .unwrap();
    let projectile = Projectile::new(G7Drag::new(), equal).with_spin(bullet_spin());
    let sound = Some(Velocity::from_meters_per_second(340.0));
    let table = estimate
        .lift_force_table(&projectile, sound, cubic)
        .unwrap();
    let residual = worst_lift_residual(&g, &projectile, &table, 340.0);
    assert!(residual < 5e-5, "{residual:e}");
}

#[test]
fn a_step_of_the_drag_is_two_neighbouring_mach_numbers_with_different_drag() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let cubic = Interpolation::MonotoneCubic;
    let linear = Interpolation::Linear;
    let bands = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.20),
        ),
        (
            Velocity::from_meters_per_second(300.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
    ])
    .unwrap();
    let projectile = Projectile::new(G7Drag::new(), bands).with_spin(bullet_spin());
    // A band bound on a Mach number of the grid (Mach 1 and Mach 0.9),
    // and 5e-10 to either side of one.
    for bound in [1.0, 0.9, 0.9 + 5e-10, 0.9 - 5e-10] {
        let sound = Some(Velocity::from_meters_per_second(300.0 / bound));
        match estimate.lift_force_table(&projectile, sound, cubic) {
            Err(Error::Moore72LiftForceStep { mach }) => {
                assert!((mach - bound).abs() < 1e-15, "{bound} {mach}");
            }
            other => panic!("{bound}: {other:?}"),
        }
        // The linear table holds both sides.
        let table = estimate
            .lift_force_table(&projectile, sound, linear)
            .unwrap();
        let points: Vec<(f64, f64)> = table.points().collect();
        let at = points
            .iter()
            .position(|&(mach, _)| mach * (300.0 / bound) >= 300.0)
            .unwrap();
        assert_eq!(points[at].0, next_up(points[at - 1].0));
        assert!(points[at].1 - points[at - 1].1 > 0.01);
    }

    // A drag table with a step between two neighbouring Mach numbers: at
    // the lower end of the lift table, inside it, and at its upper end.
    // (name, points of the drag table, upper side of the step)
    type StepTable = (&'static str, Vec<(f64, f64)>, f64);
    let step_tables: [StepTable; 3] = [
        (
            "start",
            vec![(0.5, 0.2), (next_up(0.5), 0.25), (1.5, 0.3)],
            next_up(0.5),
        ),
        (
            "interior",
            vec![(0.0, 0.2), (0.7, 0.2), (next_up(0.7), 0.25), (1.5, 0.3)],
            next_up(0.7),
        ),
        (
            "end",
            vec![(0.0, 0.2), (next_down(1.0), 0.2), (1.0, 0.25)],
            1.0,
        ),
    ];
    for (name, points, upper_side) in step_tables {
        let projectile = own_curve_projectile(
            DragTable::with_interpolation(&points, linear).unwrap(),
            bullet_spin(),
        );
        match estimate.lift_force_table(&projectile, None, cubic) {
            Err(Error::Moore72LiftForceStep { mach }) => assert_eq!(mach, upper_side, "{name}"),
            other => panic!("{name}: {other:?}"),
        }
        let table = estimate
            .lift_force_table(&projectile, None, linear)
            .unwrap();
        // Both sides are in the table with their own drag: the lift
        // falls by 0.05 across the step. (To 1e-6 and not to rounding:
        // just below Mach 1 the routine's boattail term, a function of
        // √(1 − M²), itself changes by about 1e-8 over one unit in the
        // last place.)
        let lower = table.coefficient(next_down(upper_side)).unwrap();
        let upper = table.coefficient(upper_side).unwrap();
        assert!((lower - upper - 0.05).abs() < 1e-6, "{name}");
        assert_eq!(
            upper,
            coefficients_at(&g, upper_side).unwrap().normal_force_slope - 0.25
        );
        let residual = worst_lift_residual(&g, &projectile, &table, 340.0);
        assert!(residual < 5e-5, "{name} {residual:e}");
    }
}

#[test]
fn a_lift_table_always_has_the_two_ends_of_its_range() {
    // A drag model defined over a sliver of Mach number, narrower than,
    // equal to and wider than the least spacing of a cubic table
    // (2⁻³⁶): both rules give the table of its two ends.
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    for width in [1e-12, 1.0 / 68_719_476_736.0, 1e-10] {
        let (low, high) = (0.7, 0.7 + width);
        let projectile = own_curve_projectile(
            DragTable::with_interpolation(&[(low, 0.2), (high, 0.2)], Interpolation::Linear)
                .unwrap(),
            bullet_spin(),
        );
        for interpolation in [Interpolation::Linear, Interpolation::MonotoneCubic] {
            let table = estimate
                .lift_force_table(&projectile, None, interpolation)
                .unwrap();
            let points: Vec<(f64, f64)> = table.points().collect();
            assert_eq!(points.len(), 2, "{width:e} {interpolation:?}");
            for (&(mach, value), end) in points.iter().zip([low, high]) {
                assert_eq!(mach, end);
                assert_eq!(
                    value,
                    coefficients_at(&g, end).unwrap().normal_force_slope - 0.2
                );
            }
        }
    }
}

#[test]
fn a_corrected_drag_model_changes_piece_at_its_base_points_and_knots() {
    let g = bullet();
    let estimate = estimate_coefficients(&g);
    let linear = Interpolation::Linear;
    let curve = DragTable::with_interpolation(&off_grid_drag_points(), linear).unwrap();
    let knots = [
        (0.5, 0.0),
        (0.85, 0.03),
        (0.97, -0.02),
        (1.1, 0.04),
        (1.3, 0.0),
    ];
    let corrected = CorrectedDrag::new(curve, &knots).unwrap();
    // Only the Mach numbers inside the corrected model's own range.
    assert_eq!(corrected.mach_range(), (0.5, 1.3));
    assert_eq!(
        corrected.mach_nodes(),
        [
            0.5, 0.5004, 0.8003, 0.85, 0.9006, 0.9504, 0.97, 1.0003, 1.0506, 1.1, 1.2004, 1.3
        ]
    );
    // The factor 1 + δ is linear between knots, so over a linear base
    // the corrected drag is a parabola between neighbouring Mach
    // numbers, which a linear table does not reproduce exactly: 6.2e-7
    // here in the drag alone, and 7.3e-6 with the resampling of the
    // normal force.
    let projectile = own_curve_projectile(corrected, bullet_spin());
    let table = estimate
        .lift_force_table(&projectile, None, linear)
        .unwrap();
    assert_eq!(table.mach_range(), (0.5, 1.18));
    let residual = worst_lift_residual(&g, &projectile, &table, 340.0);
    assert!(residual < 5e-5, "{residual:e}");
}

/// The largest distance of a lift table from the direct evaluation in
/// the two intervals of the table that touch the band bound at Mach
/// `bound`, at seven points inside each.
fn residual_beside<D: DragModel>(
    g: &Moore72Geometry,
    projectile: &Projectile<D>,
    table: &CoefficientTable,
    bound: f64,
) -> f64 {
    let machs: Vec<f64> = table.points().map(|(mach, _)| mach).collect();
    let at = machs.iter().position(|&mach| mach >= bound).unwrap();
    // machs[at − 1] is the lower side of the bound, one unit in the last
    // place below machs[at].
    assert!(machs[at] - machs[at - 1] < 2.5e-16);
    let mut worst = 0.0_f64;
    for (a, b) in [(machs[at - 2], machs[at - 1]), (machs[at], machs[at + 1])] {
        for step in 1..8 {
            let mach = a + (b - a) * f64::from(step) / 8.0;
            let direct = coefficients_at(g, mach).unwrap().normal_force_slope
                - projectile
                    .own_drag_coefficient(mach, Velocity::from_meters_per_second(mach * 340.0))
                    .unwrap();
            worst = worst.max((table.coefficient(mach).unwrap() - direct).abs());
        }
    }
    worst
}

// ---------------------------------------------------------------------
// Applying the tables to a projectile
// ---------------------------------------------------------------------

#[test]
fn apply_to_sets_only_the_named_tables() {
    let linear = Interpolation::Linear;
    let marker = CoefficientTable::new(&[(0.0, 1.25), (5.0, 1.5)]).unwrap();
    let before = bare_spin_properties()
        .with_overturning_moment(marker.clone())
        .with_lift_force(marker.clone())
        .with_magnus_moment(marker.clone())
        .with_spin_damping(marker.clone());
    let estimate = estimate_coefficients(&sample());
    let projectile = own_curve_projectile(drag_curve(), before.clone());

    // The overturning moment alone.
    let applied = estimate
        .apply_to(
            projectile.clone(),
            &[Moore72Coefficient::OverturningMoment],
            None,
            linear,
        )
        .unwrap();
    let after = applied.spin().unwrap();
    assert_eq!(
        after.overturning_moment(),
        Some(&estimate.overturning_moment_table(linear).unwrap())
    );
    // Everything else is as it was, including the lift table the caller
    // had set and did not name.
    assert_eq!(after.lift_force(), Some(&marker));
    assert_eq!(after.magnus_moment(), Some(&marker));
    assert_eq!(after.spin_damping(), Some(&marker));
    assert_eq!(after.magnus_force(), None);
    assert_eq!(after.pitch_damping(), None);
    assert_eq!(after.pitch_damping_force(), None);
    assert_eq!(after.yaw_drag(), None);
    assert_eq!(after.mass(), before.mass());
    assert_eq!(after.diameter(), before.diameter());
    assert_eq!(after.twist(), before.twist());
    assert_eq!(
        after.axial_moment_of_inertia(),
        before.axial_moment_of_inertia()
    );
    assert_eq!(
        after.transverse_moment_of_inertia(),
        before.transverse_moment_of_inertia()
    );
    assert_eq!(
        &before
            .clone()
            .with_overturning_moment(after.overturning_moment().unwrap().clone()),
        after
    );
    // The rest of the projectile is as it was.
    assert_eq!(applied.drag(), projectile.drag());
    assert_eq!(
        applied.ballistic_coefficient(),
        projectile.ballistic_coefficient()
    );
    assert_eq!(applied.mass(), projectile.mass());

    // Both, with the drag of the projectile itself.
    let bare = own_curve_projectile(drag_curve(), bare_spin_properties());
    let both = estimate
        .apply_to(
            bare.clone(),
            &[
                Moore72Coefficient::LiftForce,
                Moore72Coefficient::OverturningMoment,
            ],
            None,
            linear,
        )
        .unwrap();
    let spin = both.spin().unwrap();
    assert_eq!(
        spin.lift_force(),
        Some(&estimate.lift_force_table(&bare, None, linear).unwrap())
    );
    assert_eq!(
        spin.overturning_moment(),
        Some(&estimate.overturning_moment_table(linear).unwrap())
    );
    assert_eq!(spin.spin_damping(), None);
    assert_eq!(spin.magnus_moment(), None);
}

#[test]
fn apply_to_refuses_an_empty_list() {
    let estimate = estimate_coefficients(&sample());
    let projectile = own_curve_projectile(drag_curve(), bare_spin_properties());
    assert!(matches!(
        estimate.apply_to(projectile, &[], None, Interpolation::Linear),
        Err(Error::InvalidParameter { .. })
    ));
}
