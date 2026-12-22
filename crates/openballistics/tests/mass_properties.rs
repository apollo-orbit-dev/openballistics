// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Mass properties from geometry: closed forms, composition, independent
//! high-precision references, invariances and the bridge from the drag
//! estimator's geometry.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::excessive_precision,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use openballistics::Error;
use openballistics::estimation::{
    Body, BoundaryLayer, Curvature, MassProperties, Profile, ProfileBuilder, ProfileSegment,
    ProjectileGeometry,
};
use openballistics::units::{Density, Length, Mass};

/// Relative tolerance for closed forms and high-precision references: the
/// results carry only rounding error, a few units in the last place per
/// operation.
const TOLERANCE: f64 = 1e-14;

fn m(value: f64) -> Length {
    Length::from_meters(value)
}

fn rho(value: f64) -> Density {
    Density::from_kilograms_per_cubic_meter(value)
}

fn rel(actual: f64, expected: f64) -> f64 {
    ((actual - expected) / expected).abs()
}

/// (mass kg, x_cg m, I_x kg·m², I_y kg·m²).
fn values(p: &MassProperties) -> [f64; 4] {
    [
        p.mass().kilograms(),
        p.center_of_gravity().meters(),
        p.axial_moment_of_inertia().kilogram_square_meters(),
        p.transverse_moment_of_inertia().kilogram_square_meters(),
    ]
}

fn assert_close(actual: &MassProperties, expected: [f64; 4], tolerance: f64) {
    for (name, (a, e)) in ["mass", "x_cg", "I_x", "I_y"]
        .iter()
        .zip(values(actual).iter().zip(expected.iter()))
    {
        assert!(
            rel(*a, *e) <= tolerance,
            "{name}: {a:e} vs {e:e} ({:e})",
            rel(*a, *e)
        );
    }
}

fn homogeneous(profile: Profile, density: f64) -> MassProperties {
    Body::new(profile, rho(density)).unwrap().mass_properties()
}

// ---- closed forms -------------------------------------------------------

#[test]
fn solid_cylinder() {
    // Radius r, length h, density ρ, from x = a: m = ρπr²h, centre of
    // gravity at mid-length, I_x = m r²/2 (∫r² dm with dm = ρ 2πr h dr),
    // I_y = m (3r² + h²)/12 (disc m r²/4 plus rod m h²/12).
    let (a, r, h, density) = (0.2, 0.004, 0.03, 8900.0);
    let profile = Profile::builder(m(a), m(r))
        .line_to(m(a + h), m(r))
        .build()
        .unwrap();
    let p = homogeneous(profile, density);
    let mass = density * PI * r * r * h;
    assert_close(
        &p,
        [
            mass,
            a + h / 2.0,
            mass * r * r / 2.0,
            mass * (3.0 * r * r + h * h) / 12.0,
        ],
        TOLERANCE,
    );
    assert!(rel(p.volume().cubic_meters(), PI * r * r * h) <= TOLERANCE);
    assert!(rel(p.center_of_gravity_from_base().meters(), h / 2.0) <= TOLERANCE);
}

#[test]
fn cone() {
    // Apex at the nose, base radius r, height h: V = πr²h/3; the centre of
    // gravity is 3h/4 from the apex (∫x·x² dx / ∫x² dx); I_x = 3mr²/10;
    // about the apex I_y = 3m(r²/4 + h²)/5, so about the centre of gravity
    // I_y = 3m(r²/4 + h²)/5 − m(3h/4)² = 3m(4r² + h²)/80.
    let (r, h, density) = (0.5, 2.0, 3.0);
    let profile = Profile::builder(m(0.0), m(0.0))
        .line_to(m(h), m(r))
        .build()
        .unwrap();
    let p = homogeneous(profile, density);
    let mass = density * PI * r * r * h / 3.0;
    assert_close(
        &p,
        [
            mass,
            0.75 * h,
            0.3 * mass * r * r,
            3.0 * mass * (4.0 * r * r + h * h) / 80.0,
        ],
        TOLERANCE,
    );
    assert!(rel(p.center_of_gravity_from_base().meters(), h / 4.0) <= TOLERANCE);
}

#[test]
fn frustum_volume() {
    // V = πh(r₁² + r₁r₂ + r₂²)/3 (the difference of two cones).
    let (r1, r2, h) = (0.3, 0.7, 1.1);
    let profile = Profile::builder(m(-0.4), m(r1))
        .line_to(m(-0.4 + h), m(r2))
        .build()
        .unwrap();
    let p = homogeneous(profile, 1.0);
    assert!(
        rel(
            p.volume().cubic_meters(),
            PI * h * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0
        ) <= TOLERANCE
    );
}

/// Sphere of radius R centred at x = R: m = 4πR³ρ/3 and I = 2mR²/5 about
/// every diameter.
fn sphere_expected(radius: f64, density: f64) -> [f64; 4] {
    let mass = density * 4.0 * PI * radius.powi(3) / 3.0;
    let inertia = 0.4 * mass * radius * radius;
    [mass, radius, inertia, inertia]
}

#[test]
fn sphere_as_one_arc() {
    let radius = 0.37;
    let profile = Profile::builder(m(0.0), m(0.0))
        .arc_to(m(2.0 * radius), m(0.0), m(radius), Curvature::Convex)
        .build()
        .unwrap();
    assert_close(
        &homogeneous(profile, 7.0),
        sphere_expected(radius, 7.0),
        TOLERANCE,
    );
}

#[test]
fn sphere_as_two_arcs() {
    let radius = 0.37;
    let profile = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(radius), m(radius))
        .arc_to(m(2.0 * radius), m(0.0), m(radius), Curvature::Convex)
        .build()
        .unwrap();
    assert_eq!(profile.max_radius(), m(radius));
    assert_close(
        &homogeneous(profile, 7.0),
        sphere_expected(radius, 7.0),
        TOLERANCE,
    );
}

#[test]
fn hemisphere() {
    // Hemisphere with its pole at x = 0 and flat face at x = R:
    // m = 2πR³ρ/3; the centre of gravity is 3R/8 from the flat face; about
    // the centre of the sphere every axis has I = 2mR²/5 (half a sphere of
    // mass 2m), so I_x = 2mR²/5 and I_y,cg = 2mR²/5 − m(3R/8)².
    let (radius, density) = (1.3, 2.0);
    let profile = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(radius), m(radius))
        .build()
        .unwrap();
    let p = homogeneous(profile, density);
    let mass = density * 2.0 * PI * radius.powi(3) / 3.0;
    let about_centre = 0.4 * mass * radius * radius;
    assert_close(
        &p,
        [
            mass,
            radius - 0.375 * radius,
            about_centre,
            about_centre - mass * (0.375 * radius).powi(2),
        ],
        TOLERANCE,
    );
    assert!(rel(p.center_of_gravity_from_base().meters(), 0.375 * radius) <= TOLERANCE);
}

#[test]
fn spherical_segment_volume() {
    // A cap of height h cut from a sphere of radius R: V = πh²(3R − h)/3;
    // its flat face has the radius √(h(2R − h)).
    let (radius, h): (f64, f64) = (1.0, 0.3);
    let face = (h * (2.0 * radius - h)).sqrt();
    let profile = Profile::builder(m(0.0), m(0.0))
        .arc_to(m(h), m(face), m(radius), Curvature::Convex)
        .build()
        .unwrap();
    let p = homogeneous(profile, 1.0);
    assert!(
        rel(
            p.volume().cubic_meters(),
            PI * h * h * (3.0 * radius - h) / 3.0
        ) <= TOLERANCE
    );
}

// ---- composition --------------------------------------------------------

/// A cylinder on a ≤ x ≤ b of radius r carrying the signed density `rho`.
struct Cylinder {
    a: f64,
    b: f64,
    r: f64,
    rho: f64,
}

/// Mass properties of superposed cylinders, from the cylinder formulas and
/// the parallel-axis theorem: m = Σ mᵢ, x_cg = Σ mᵢ xᵢ / m, I_x = Σ mᵢ rᵢ²/2,
/// I_y = Σ [mᵢ (3rᵢ² + hᵢ²)/12 + mᵢ (xᵢ − x_cg)²], with mᵢ = ρᵢ π rᵢ² hᵢ
/// signed and xᵢ the mid-length of cylinder i.
fn superpose(cylinders: &[Cylinder]) -> [f64; 4] {
    let mass_of = |c: &Cylinder| c.rho * PI * c.r * c.r * (c.b - c.a);
    let mass: f64 = cylinders.iter().map(mass_of).sum();
    let moment: f64 = cylinders
        .iter()
        .map(|c| mass_of(c) * 0.5 * (c.a + c.b))
        .sum();
    let center = moment / mass;
    let axial: f64 = cylinders.iter().map(|c| mass_of(c) * c.r * c.r / 2.0).sum();
    let transverse: f64 = cylinders
        .iter()
        .map(|c| {
            let h = c.b - c.a;
            mass_of(c) * ((3.0 * c.r * c.r + h * h) / 12.0 + (0.5 * (c.a + c.b) - center).powi(2))
        })
        .sum();
    [mass, center, axial, transverse]
}

fn cylinder_profile(a: f64, b: f64, r: f64) -> Profile {
    Profile::builder(m(a), m(r))
        .line_to(m(b), m(r))
        .build()
        .unwrap()
}

#[test]
fn tube() {
    // A cylinder with a coaxial cylindrical cavity through its length.
    let (h, outer, inner, density) = (3.0, 1.0, 0.6, 5.0);
    let body = Body::new(cylinder_profile(0.0, h, outer), rho(density))
        .unwrap()
        .with_cavity(cylinder_profile(0.0, h, inner))
        .unwrap();
    let p = body.mass_properties();
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: h,
            r: outer,
            rho: density,
        },
        Cylinder {
            a: 0.0,
            b: h,
            r: inner,
            rho: -density,
        },
    ]);
    assert_close(&p, expected, TOLERANCE);
    assert!(
        rel(
            p.volume().cubic_meters(),
            PI * h * (outer * outer - inner * inner)
        ) <= TOLERANCE
    );
}

#[test]
fn jacketed_cylinder_with_a_denser_core() {
    let (jacket, core) = (8900.0, 11_340.0);
    let body = Body::new(cylinder_profile(0.0, 4.0, 1.0), rho(jacket))
        .unwrap()
        .with_insert(cylinder_profile(0.0, 4.0, 0.85), rho(core))
        .unwrap();
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: 4.0,
            r: 1.0,
            rho: jacket,
        },
        Cylinder {
            a: 0.0,
            b: 4.0,
            r: 0.85,
            rho: core - jacket,
        },
    ]);
    let p = body.mass_properties();
    assert_close(&p, expected, TOLERANCE);
    // No cavity: the volume of material is the whole cylinder.
    assert!(rel(p.volume().cubic_meters(), PI * 4.0) <= TOLERANCE);
}

#[test]
fn jacketed_cylinder_with_an_off_centre_core() {
    let (jacket, core) = (8900.0, 11_340.0);
    let body = Body::new(cylinder_profile(0.0, 4.0, 1.0), rho(jacket))
        .unwrap()
        .with_insert(cylinder_profile(1.5, 4.0, 0.85), rho(core))
        .unwrap();
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: 4.0,
            r: 1.0,
            rho: jacket,
        },
        Cylinder {
            a: 1.5,
            b: 4.0,
            r: 0.85,
            rho: core - jacket,
        },
    ]);
    let p = body.mass_properties();
    assert_close(&p, expected, TOLERANCE);
    // The denser core sits to the rear, so the centre of gravity does too.
    assert!(p.center_of_gravity().meters() > 2.0);
}

#[test]
fn nested_inserts_displace_the_innermost_region() {
    // Jacket, core inside it, penetrator inside the core, and a cavity
    // inside the penetrator: each displaces the one it sits in.
    let body = Body::new(cylinder_profile(0.0, 5.0, 1.0), rho(8900.0))
        .unwrap()
        .with_insert(cylinder_profile(0.5, 5.0, 0.8), rho(11_340.0))
        .unwrap()
        .with_insert(cylinder_profile(1.0, 3.0, 0.5), rho(7850.0))
        .unwrap()
        .with_cavity(cylinder_profile(1.5, 2.0, 0.2))
        .unwrap();
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: 5.0,
            r: 1.0,
            rho: 8900.0,
        },
        Cylinder {
            a: 0.5,
            b: 5.0,
            r: 0.8,
            rho: 11_340.0 - 8900.0,
        },
        Cylinder {
            a: 1.0,
            b: 3.0,
            r: 0.5,
            rho: 7850.0 - 11_340.0,
        },
        Cylinder {
            a: 1.5,
            b: 2.0,
            r: 0.2,
            rho: -7850.0,
        },
    ]);
    let p = body.mass_properties();
    assert_close(&p, expected, TOLERANCE);
    assert!(rel(p.volume().cubic_meters(), PI * (5.0 - 0.5 * 0.04)) <= TOLERANCE);
}

/// The three-material body of the tip tests: a jacket cylinder of radius 1
/// on [0, 10], a core of radius 0.8 on [4, 10], and a lighter tip of
/// radius `tip_radius` on [0, 6], which spans the jacket-only front
/// section and continues into the front of the core.
const JACKET: f64 = 8900.0;
const CORE: f64 = 11_340.0;
const TIP: f64 = 1100.0;

fn jacket_and_core() -> Body {
    Body::new(cylinder_profile(0.0, 10.0, 1.0), rho(JACKET))
        .unwrap()
        .with_insert(cylinder_profile(4.0, 10.0, 0.8), rho(CORE))
        .unwrap()
}

#[test]
fn insert_spanning_two_regions_displaces_each_in_turn() {
    let body = jacket_and_core()
        .with_insert(cylinder_profile(0.0, 6.0, 0.5), rho(TIP))
        .unwrap();
    // By materials: the tip is a cylinder of radius 0.5 on [0, 6]; the core
    // is what is left of its cylinder; the jacket is the rest. As signed
    // cylinders: jacket everywhere; core − jacket on the core; tip − jacket
    // where the tip is in the jacket ([0, 4]); tip − core where it is in
    // the core ([4, 6]).
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: 10.0,
            r: 1.0,
            rho: JACKET,
        },
        Cylinder {
            a: 4.0,
            b: 10.0,
            r: 0.8,
            rho: CORE - JACKET,
        },
        Cylinder {
            a: 0.0,
            b: 4.0,
            r: 0.5,
            rho: TIP - JACKET,
        },
        Cylinder {
            a: 4.0,
            b: 6.0,
            r: 0.5,
            rho: TIP - CORE,
        },
    ]);
    assert_close(&body.mass_properties(), expected, TOLERANCE);
}

#[test]
fn insert_split_by_hand_gives_the_same_body() {
    let whole = jacket_and_core()
        .with_insert(cylinder_profile(0.0, 6.0, 0.5), rho(TIP))
        .unwrap()
        .mass_properties();
    let split = jacket_and_core()
        .with_insert(cylinder_profile(0.0, 4.0, 0.5), rho(TIP))
        .unwrap()
        .with_insert(cylinder_profile(4.0, 6.0, 0.5), rho(TIP))
        .unwrap()
        .mass_properties();
    assert_eq!(whole, split);
}

fn not_nested(result: Result<Body, Error>) -> f64 {
    match result {
        Err(Error::RegionNotNested {
            axial_position_m, ..
        }) => axial_position_m,
        other => panic!("expected RegionNotNested, got {other:?}"),
    }
}

#[test]
fn spanning_insert_must_fit_every_region_it_enters() {
    // Outside the outer profile in the jacket-only section.
    let x = not_nested(jacket_and_core().with_insert(cylinder_profile(0.0, 6.0, 1.1), rho(TIP)));
    assert!((0.0..=4.0).contains(&x));
    // Inside the jacket, but wider than the core where it enters the core.
    let x = not_nested(jacket_and_core().with_insert(cylinder_profile(0.0, 6.0, 0.9), rho(TIP)));
    assert!((4.0..=6.0).contains(&x));
    // The same width is fine while it stays ahead of the core.
    jacket_and_core()
        .with_insert(cylinder_profile(0.0, 4.0, 0.9), rho(TIP))
        .unwrap();
}

#[test]
fn regions_must_stay_inside_the_outer_profile() {
    let outer = || Body::new(cylinder_profile(0.0, 4.0, 1.0), rho(1.0)).unwrap();
    // Beyond the base, and ahead of the nose.
    let x = not_nested(outer().with_insert(cylinder_profile(3.0, 5.0, 0.5), rho(2.0)));
    assert_eq!(x, 5.0);
    let x = not_nested(outer().with_cavity(cylinder_profile(-1.0, 2.0, 0.5)));
    assert_eq!(x, -1.0);
    // Poking through the side.
    not_nested(outer().with_insert(cylinder_profile(1.0, 2.0, 1.01), rho(2.0)));
    // Touching the surface and the ends is allowed.
    outer()
        .with_insert(cylinder_profile(0.0, 4.0, 1.0), rho(2.0))
        .unwrap();
}

#[test]
fn crossing_between_matching_end_points_is_found() {
    let ends = |builder: fn(ProfileBuilder) -> ProfileBuilder| -> Profile {
        builder(Profile::builder(m(0.0), m(0.2))).build().unwrap()
    };
    let line = ends(|b| b.line_to(m(1.0), m(0.5)));
    let tight = ends(|b| b.arc_to(m(1.0), m(0.5), m(2.0), Curvature::Convex));
    let shallow = ends(|b| b.arc_to(m(1.0), m(0.5), m(3.0), Curvature::Convex));
    let hollow = ends(|b| b.arc_to(m(1.0), m(0.5), m(3.0), Curvature::Concave));
    let body = |outer: &Profile| Body::new(outer.clone(), rho(1.0)).unwrap();
    // Every pair agrees at both end points; the more convex profile bulges
    // above the other only between them. Order of bulge:
    // tight > shallow > line > hollow.
    let ordered = [&tight, &shallow, &line, &hollow];
    for (i, outer) in ordered.iter().enumerate() {
        for (j, inner) in ordered.iter().enumerate() {
            let result = body(outer).with_insert((*inner).clone(), rho(2.0));
            if j >= i {
                result.unwrap();
            } else {
                let x = not_nested(result);
                assert!(x > 0.0 && x < 1.0, "crossing at {x}");
            }
        }
    }
}

#[test]
fn a_body_that_is_all_cavity_is_refused() {
    let outer = cylinder_profile(0.0, 4.0, 1.0);
    let error = Body::new(outer.clone(), rho(1.0))
        .unwrap()
        .with_cavity(outer)
        .unwrap_err();
    assert!(matches!(
        error,
        Error::InvalidParameter {
            parameter: "body mass",
            ..
        }
    ));
}

#[test]
fn densities_must_be_positive() {
    let outer = cylinder_profile(0.0, 4.0, 1.0);
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(Body::new(outer.clone(), rho(bad)).is_err());
        assert!(
            Body::new(outer.clone(), rho(1.0))
                .unwrap()
                .with_insert(cylinder_profile(1.0, 2.0, 0.5), rho(bad))
                .is_err()
        );
    }
}

// ---- profile validation -------------------------------------------------

fn invalid_parameter(result: Result<Profile, Error>) -> &'static str {
    match result {
        Err(Error::InvalidParameter { parameter, .. }) => parameter,
        other => panic!("expected InvalidParameter, got {other:?}"),
    }
}

#[test]
fn profile_validation() {
    let start = || Profile::builder(m(0.0), m(0.1));
    // No segment with length.
    assert_eq!(invalid_parameter(start().build()), "profile length");
    assert_eq!(
        invalid_parameter(start().line_to(m(0.0), m(0.3)).build()),
        "profile length"
    );
    // Non-finite and negative values.
    assert_eq!(
        invalid_parameter(start().line_to(m(f64::NAN), m(0.3)).build()),
        "profile coordinate"
    );
    assert_eq!(
        invalid_parameter(start().line_to(m(1.0), m(-0.3)).build()),
        "profile radius"
    );
    assert_eq!(
        invalid_parameter(
            Profile::builder(m(0.0), m(-0.1))
                .line_to(m(1.0), m(0.3))
                .build()
        ),
        "profile radius"
    );
    // x decreasing; a segment that goes nowhere.
    assert_eq!(
        invalid_parameter(
            start()
                .line_to(m(1.0), m(0.3))
                .line_to(m(0.5), m(0.3))
                .build()
        ),
        "profile coordinate"
    );
    assert_eq!(
        invalid_parameter(
            start()
                .line_to(m(1.0), m(0.3))
                .line_to(m(1.0), m(0.3))
                .build()
        ),
        "profile coordinate"
    );
    // Radius zero everywhere.
    assert_eq!(
        invalid_parameter(
            Profile::builder(m(0.0), m(0.0))
                .line_to(m(1.0), m(0.0))
                .build()
        ),
        "profile radius"
    );
    // Arc radius below half the chord; non-positive; arc with no length.
    assert_eq!(
        invalid_parameter(
            start()
                .arc_to(m(1.0), m(0.1), m(0.49), Curvature::Convex)
                .build()
        ),
        "arc radius"
    );
    assert_eq!(
        invalid_parameter(
            start()
                .arc_to(m(1.0), m(0.1), m(0.0), Curvature::Convex)
                .build()
        ),
        "arc radius"
    );
    assert_eq!(
        invalid_parameter(
            start()
                .arc_to(m(0.0), m(0.5), m(1.0), Curvature::Convex)
                .build()
        ),
        "profile coordinate"
    );
    // An arc that would turn back: from (0, 0.1) to (0.2, 1.1) with radius
    // 0.6 the convex arc starts beyond the vertical.
    assert_eq!(
        invalid_parameter(
            start()
                .arc_to(m(0.2), m(1.1), m(0.6), Curvature::Convex)
                .build()
        ),
        "arc radius"
    );
    // A concave arc that dips below the axis between its ends: a
    // semicircle of radius 0.5 hanging from two points at radius 0.1.
    assert_eq!(
        invalid_parameter(
            start()
                .arc_to(m(1.0), m(0.1), m(0.5), Curvature::Concave)
                .build()
        ),
        "profile radius"
    );
    // A tangent ogive must rise, by no more than its length.
    assert_eq!(
        invalid_parameter(start().tangent_ogive_to(m(1.0), m(0.1)).build()),
        "tangent ogive end radius"
    );
    assert_eq!(
        invalid_parameter(start().tangent_ogive_to(m(0.2), m(1.1)).build()),
        "arc radius"
    );
}

#[test]
fn profile_accessors() {
    let profile = Profile::builder(m(1.0), m(0.0))
        .tangent_ogive_to(m(4.0), m(0.5))
        .line_to(m(5.0), m(0.5))
        .line_to(m(5.0), m(0.4))
        .line_to(m(6.0), m(0.3))
        .build()
        .unwrap();
    assert_eq!(profile.start_x(), m(1.0));
    assert_eq!(profile.start_radius(), m(0.0));
    assert_eq!(profile.end_x(), m(6.0));
    assert_eq!(profile.end_radius(), m(0.3));
    assert_eq!(profile.length(), m(5.0));
    assert_eq!(profile.max_radius(), m(0.5));
    assert_eq!(profile.segments().len(), 4);
    // The tangent ogive is stored as an arc of radius (L² + δ²)/(2δ) =
    // (9 + 0.25)/1 = 9.25.
    match profile.segments()[0] {
        ProfileSegment::Arc {
            arc_radius,
            curvature,
            ..
        } => {
            assert!(rel(arc_radius.meters(), 9.25) < 1e-15);
            assert_eq!(curvature, Curvature::Convex);
        }
        ref other => panic!("expected an arc, got {other:?}"),
    }
    assert_eq!(profile.radius_at(m(0.99)), None);
    assert_eq!(profile.radius_at(m(6.01)), None);
    assert_eq!(profile.radius_at(m(1.0)), Some(m(0.0)));
    assert_eq!(profile.radius_at(m(4.5)), Some(m(0.5)));
    // At the step: the base side.
    assert_eq!(profile.radius_at(m(5.0)), Some(m(0.4)));
    assert!(rel(profile.radius_at(m(5.5)).unwrap().meters(), 0.35) < 1e-15);
    assert_eq!(profile.radius_at(m(6.0)), Some(m(0.3)));
    // On the ogive: the circle of radius 9.25 centred at (4, 0.5 − 9.25),
    // at x = 2.5: r = −8.75 + √(9.25² − 1.5²).
    let on_ogive = -8.75 + (9.25f64 * 9.25 - 2.25).sqrt();
    assert!(rel(profile.radius_at(m(2.5)).unwrap().meters(), on_ogive) < 1e-13);
}

// ---- independent high-precision references -------------------------------
//
// The expected values below were produced by a separate script that
// integrates the defining integrals V = π∫f² dx, M₁ = π∫x f² dx,
// I_x = (π/2)∫f⁴ dx and I_y(c) = π∫[f⁴/4 + (x − c)² f²] dx directly in x,
// with f(x) from the equation of the circle through the given points
// (centre found from the perpendicular bisector of the chord), by tanh-sinh
// quadrature in 50-digit arithmetic (the mpmath library). It uses no arc
// angle, no Gauss–Legendre rule and no frustum formulas. Values are printed
// to 17 significant digits. Lengths are in units of the body diameter
// (taken as 1 m) and the density is 1 kg/m³ unless stated.

fn brl1_shape() -> Profile {
    Profile::builder(m(0.0), m(0.0))
        .arc_to(m(3.0), m(0.5), m(18.5), Curvature::Convex)
        .line_to(m(4.48), m(0.5))
        .line_to(m(5.48), m(0.377))
        .build()
        .unwrap()
}

#[test]
fn tangent_ogive_matches_the_reference() {
    let profile = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(3.0), m(0.5))
        .build()
        .unwrap();
    assert_close(
        &homogeneous(profile, 1.0),
        [
            1.266_564_658_973_747_2,
            2.056_929_546_888_314_4,
            0.120_882_219_217_178_32,
            0.579_690_616_944_342_86,
        ],
        TOLERANCE,
    );
}

#[test]
fn secant_ogive_boattail_body_matches_the_reference() {
    // Secant ogive of radius 18.5 and length 3, cylinder to 4.48, boattail
    // to a base diameter of 0.754 at 5.48.
    assert_close(
        &homogeneous(brl1_shape(), 1.0),
        [
            2.774_994_721_172_494_3,
            3.424_126_415_372_056_8,
            0.289_292_675_372_174_34,
            3.936_016_708_349_291_2,
        ],
        TOLERANCE,
    );
}

#[test]
fn hemispherical_nose_matches_the_reference() {
    let profile = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(0.5), m(0.5))
        .line_to(m(2.0), m(0.5))
        .build()
        .unwrap();
    assert_close(
        &homogeneous(profile, 1.0),
        [
            1.439_896_632_895_321_9,
            1.079_545_454_545_454_5,
            0.173_442_094_416_936_5,
            0.499_761_643_839_882,
        ],
        TOLERANCE,
    );
}

#[test]
fn concave_arc_matches_the_reference() {
    let profile = Profile::builder(m(0.0), m(0.2))
        .arc_to(m(1.5), m(0.5), m(2.0), Curvature::Concave)
        .line_to(m(2.0), m(0.5))
        .build()
        .unwrap();
    assert_close(
        &homogeneous(profile, 1.0),
        [
            0.720_421_891_888_075_84,
            1.431_544_069_389_099_2,
            0.068_293_592_793_025_691,
            0.185_904_258_583_271_77,
        ],
        TOLERANCE,
    );
}

fn ogive_core() -> Profile {
    Profile::builder(m(0.4), m(0.0))
        .arc_to(m(3.0), m(0.44), m(20.0), Curvature::Convex)
        .line_to(m(4.48), m(0.44))
        .line_to(m(5.3), m(0.34))
        .build()
        .unwrap()
}

#[test]
fn jacketed_ogive_bullet_matches_the_reference() {
    // Jacket of density 8900 with the shape above; core of density 11340
    // from x = 0.4: an ogive of radius 20 to radius 0.44 at x = 3, a
    // cylinder to 4.48 and a cone to radius 0.34 at 5.3.
    let body = Body::new(brl1_shape(), rho(8900.0))
        .unwrap()
        .with_insert(ogive_core(), rho(11_340.0))
        .unwrap();
    let p = body.mass_properties();
    assert_close(
        &p,
        [
            29_419.440_905_014_942,
            3.433_460_509_907_058_5,
            2_960.779_781_170_821,
            40_362.666_733_660_365,
        ],
        TOLERANCE,
    );
    assert!(rel(p.volume().cubic_meters(), 2.774_994_721_172_494_3) <= TOLERANCE);
}

#[test]
fn polymer_tipped_ogive_bullet_matches_the_reference() {
    // The same jacket; a core starting at x = 0.7 with a flat face of
    // radius 0.1; a tip of density 1100 that is the jacket's own nose up to
    // x = 0.6 and continues as a stem of radius 0.08 to x = 0.9, 0.2 into
    // the core. The reference adds, to the jacket, (tip − jacket) over the
    // tip ahead of x = 0.7, (core − jacket) over the core and
    // (tip − core) over the stem behind x = 0.7.
    let jacket = brl1_shape();
    let core = Profile::builder(m(0.7), m(0.1))
        .arc_to(m(3.0), m(0.44), m(20.0), Curvature::Convex)
        .line_to(m(4.48), m(0.44))
        .line_to(m(5.3), m(0.34))
        .build()
        .unwrap();
    let shoulder = jacket.radius_at(m(0.6)).unwrap();
    // The reference script's radius of the jacket at x = 0.6.
    assert!(rel(shoulder.meters(), 0.140_981_282_134_868_39) < TOLERANCE);
    let tip = Profile::builder(m(0.0), m(0.0))
        .arc_to(m(0.6), shoulder, m(18.5), Curvature::Convex)
        .line_to(m(0.6), m(0.08))
        .line_to(m(0.9), m(0.08))
        .build()
        .unwrap();
    let body = Body::new(jacket, rho(8900.0))
        .unwrap()
        .with_insert(core, rho(11_340.0))
        .unwrap()
        .with_insert(tip, rho(1100.0))
        .unwrap();
    assert_close(
        &body.mass_properties(),
        [
            29_380.009_697_569_183,
            3.441_974_305_293_612_4,
            2_969.326_035_921_940_5,
            39_437.807_606_223_909,
        ],
        TOLERANCE,
    );
}

// ---- invariances ----------------------------------------------------------

/// The jacketed ogive bullet with every length multiplied by `scale` and
/// every x shifted by `shift` (after scaling).
fn scaled_bullet(scale: f64, shift: f64) -> MassProperties {
    let x = |v: f64| m(v * scale + shift);
    let r = |v: f64| m(v * scale);
    let jacket = Profile::builder(x(0.0), r(0.0))
        .arc_to(x(3.0), r(0.5), r(18.5), Curvature::Convex)
        .line_to(x(4.48), r(0.5))
        .line_to(x(5.48), r(0.377))
        .build()
        .unwrap();
    let core = Profile::builder(x(0.4), r(0.0))
        .arc_to(x(3.0), r(0.44), r(20.0), Curvature::Convex)
        .line_to(x(4.48), r(0.44))
        .line_to(x(5.3), r(0.34))
        .build()
        .unwrap();
    Body::new(jacket, rho(8900.0))
        .unwrap()
        .with_insert(core, rho(11_340.0))
        .unwrap()
        .mass_properties()
}

#[test]
fn translation_moves_only_the_centre_of_gravity() {
    let base = scaled_bullet(1.0, 0.0);
    // A shift a hundred times the body length costs two digits of the
    // coordinates themselves (their rounding is relative to 548, not to
    // 5.48), hence 1e-12.
    let shifted = scaled_bullet(1.0, 543.0);
    let [mass, center, axial, transverse] = values(&base);
    assert_close(&shifted, [mass, center + 543.0, axial, transverse], 1e-12);
    assert!(
        rel(
            shifted.center_of_gravity_from_base().meters(),
            base.center_of_gravity_from_base().meters()
        ) < 1e-12
    );
}

#[test]
fn scaling_lengths_scales_mass_and_inertia() {
    // Lengths × k: mass × k³, centre of gravity × k, inertias × k⁵.
    let base = scaled_bullet(1.0, 0.0);
    let k = 0.007_82;
    let scaled = scaled_bullet(k, 0.0);
    let [mass, center, axial, transverse] = values(&base);
    assert_close(
        &scaled,
        [
            mass * k.powi(3),
            center * k,
            axial * k.powi(5),
            transverse * k.powi(5),
        ],
        TOLERANCE,
    );
    assert!(
        rel(
            scaled.volume().cubic_meters(),
            base.volume().cubic_meters() * k.powi(3)
        ) < TOLERANCE
    );
}

#[test]
fn scaling_to_a_weighed_mass() {
    let p = scaled_bullet(0.007_82, 0.0);
    let weighed = Mass::from_grains(168.0);
    let scaled = p.scaled_to_mass(weighed).unwrap();
    let factor = weighed.kilograms() / p.mass().kilograms();
    assert_eq!(scaled.mass(), weighed);
    assert_eq!(scaled.center_of_gravity(), p.center_of_gravity());
    assert_eq!(
        scaled.center_of_gravity_from_base(),
        p.center_of_gravity_from_base()
    );
    assert_eq!(scaled.volume(), p.volume());
    assert!(
        rel(
            scaled.axial_moment_of_inertia().kilogram_square_meters(),
            p.axial_moment_of_inertia().kilogram_square_meters() * factor
        ) < 1e-15
    );
    assert!(
        rel(
            scaled
                .transverse_moment_of_inertia()
                .kilogram_square_meters(),
            p.transverse_moment_of_inertia().kilogram_square_meters() * factor
        ) < 1e-15
    );
    for bad in [0.0, -1.0, f64::NAN] {
        assert!(p.scaled_to_mass(Mass::from_kilograms(bad)).is_err());
    }
}

// ---- from the drag estimator's geometry ----------------------------------

fn geometry(diameter_mm: f64, total: f64, nose: f64, headshape: f64) -> ProjectileGeometry {
    ProjectileGeometry::new(
        Length::from_millimeters(diameter_mm),
        total,
        nose,
        headshape,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
}

/// The nose arc's radius in calibres.
fn nose_radius(profile: &Profile, diameter: Length) -> f64 {
    match profile.segments()[0] {
        ProfileSegment::Arc {
            arc_radius,
            curvature: Curvature::Convex,
            ..
        } => arc_radius / diameter,
        ref other => panic!("expected a convex arc, got {other:?}"),
    }
}

#[test]
fn brl1_geometry_gives_the_report_ogive() {
    // R. L. McCoy, "MC DRAG", BRL Technical Report ARBRL-TR-02293 (1981),
    // pp. 26–27: BRL-1, L_T 5.48, L_N 3.0, R_T/R 0.50, boattail 1.0 calibre
    // to a base diameter of 0.754, reference diameter 5.69 mm. No meplat,
    // so R = (L_N² + ¼)/(R_T/R) = 9.25/0.5 = 18.5 calibres exactly.
    let d = Length::from_millimeters(5.69);
    let g = geometry(5.69, 5.48, 3.0, 0.5)
        .with_boattail(1.0, 0.754)
        .unwrap();
    let profile = Profile::from_geometry(&g).unwrap();
    let radius = nose_radius(&profile, d);
    assert!(rel(radius, 18.5) < 1e-14);
    // The report's sketch gives the ogive radius as 18.55 calibres and the
    // headshape as 0.50, a value rounded to two decimals: any R_T/R from
    // 0.495 to 0.505 prints as 0.50, that is R from 9.25/0.505 to
    // 9.25/0.495. The sketch's radius must be in that interval.
    assert!((9.25 / 0.505..=9.25 / 0.495).contains(&18.55));
    assert!((9.25 / 0.505..=9.25 / 0.495).contains(&radius));

    assert_eq!(profile.start_x(), m(0.0));
    assert_eq!(profile.start_radius(), m(0.0));
    assert!(rel(profile.end_x() / d, 5.48) < 1e-15);
    assert!(rel(profile.end_radius() / d, 0.377) < 1e-15);
    assert_eq!(profile.segments().len(), 3);
    assert!(rel(profile.radius_at(3.0 * d).unwrap() / d, 0.5) < 1e-15);
    assert!(rel(profile.radius_at(4.48 * d).unwrap() / d, 0.5) < 1e-15);

    // The profile is the reference shape above, scaled by the diameter.
    let p = homogeneous(profile, 1.0);
    let k = d.meters();
    assert_close(
        &p,
        [
            2.774_994_721_172_494_3 * k.powi(3),
            3.424_126_415_372_056_8 * k,
            0.289_292_675_372_174_34 * k.powi(5),
            3.936_016_708_349_291_2 * k.powi(5),
        ],
        TOLERANCE,
    );
}

#[test]
fn shell_ogive_without_its_fuze_gives_the_report_radius() {
    // ARBRL-TR-02293, p. 30 (155 mm M549): the main ogive extended to a
    // point has the length L̂_N = 3.03 calibres, R_T = 9.43, R_T/R = 0.50
    // and the sketch gives its radius as 18.88 calibres. As a pointed nose
    // of length 3.03: R = (3.03² + ¼)/0.5 = 18.8618; with R_T/R anywhere
    // in the interval that prints as 0.50, R is between 9.4309/0.505 and
    // 9.4309/0.495, which holds the sketch's 18.88.
    let d = Length::from_millimeters(155.0);
    let profile = Profile::from_geometry(&geometry(155.0, 5.65, 3.03, 0.5)).unwrap();
    let radius = nose_radius(&profile, d);
    assert!(rel(radius, 2.0 * (3.03 * 3.03 + 0.25)) < 1e-14);
    let r_t = 3.03 * 3.03 + 0.25;
    assert!((r_t / 0.505..=r_t / 0.495).contains(&18.88));
}

/// R_T/R of a convex arc of radius R (calibres) through (0, m) and (L, ½),
/// from the circle's centre: the centre is on the perpendicular bisector of
/// the chord, √(R² − c²/4) from its midpoint on the axis side; the circle
/// meets the axis ahead of the nose at x_p = x_c − √(R² − y_c²); then
/// L̂ = L − x_p and R_T = L̂² + ¼ (ARBRL-TR-02293, Eq. 20).
fn headshape_of(length: f64, meplat_radius: f64, radius: f64) -> f64 {
    let (dx, dy) = (length, 0.5 - meplat_radius);
    let chord = dx.hypot(dy);
    let to_centre = (radius * radius - chord * chord / 4.0).sqrt();
    let xc = dx / 2.0 + to_centre * dy / chord;
    let yc = (meplat_radius + 0.5) / 2.0 - to_centre * dx / chord;
    let extended = length - (xc - (radius * radius - yc * yc).sqrt());
    (extended * extended + 0.25) / radius
}

#[test]
fn meplat_nose_satisfies_the_headshape_definition() {
    // With a meplat the extended length depends on the radius; the radius
    // returned must reproduce the requested R_T/R when the definition is
    // evaluated from the circle's centre (a different route from the
    // library's). The centre-based evaluation loses about R²/r digits to
    // cancellation, hence 1e-11.
    let d = Length::from_millimeters(7.82);
    for (nose, meplat, headshape) in [
        (3.01, 0.09, 0.5),
        (2.5, 0.2, 0.7),
        (2.16, 0.18, 0.9),
        (1.0, 0.3, 0.25),
        (0.45, 0.5, 0.5),
        (6.0, 0.05, 0.05),
    ] {
        let g = geometry(7.82, nose + 1.0, nose, headshape)
            .with_meplat_diameter(meplat)
            .unwrap();
        let profile = Profile::from_geometry(&g).unwrap();
        assert!(rel(profile.start_radius() / d, meplat / 2.0) < 1e-15);
        let radius = nose_radius(&profile, d);
        let achieved = headshape_of(nose, meplat / 2.0, radius);
        assert!(
            rel(achieved, headshape) < 1e-11,
            "L_N {nose}, d_M {meplat}: {achieved} vs {headshape}"
        );
    }
    // Two radii from the high-precision script (root of the same
    // definition, centre-based, 50 digits): L_N 3.01, d_M 0.09, R_T/R 0.5
    // and L_N 2.5, d_M 0.2, R_T/R 0.7.
    for (nose, meplat, headshape, expected) in [
        (3.01, 0.09, 0.5, 21.039_681_586_759_737),
        (2.5, 0.2, 0.7, 11.942_430_546_610_343),
    ] {
        let g = geometry(7.82, nose + 1.0, nose, headshape)
            .with_meplat_diameter(meplat)
            .unwrap();
        let radius = nose_radius(&Profile::from_geometry(&g).unwrap(), d);
        assert!(rel(radius, expected) < 1e-14, "{radius} vs {expected}");
    }
}

#[test]
fn cone_and_tangent_ogive_noses() {
    let d = Length::from_millimeters(7.82);
    // Headshape 0: a straight line, with or without a meplat.
    let cone = Profile::from_geometry(
        &geometry(7.82, 4.0, 2.0, 0.0)
            .with_meplat_diameter(0.2)
            .unwrap(),
    )
    .unwrap();
    assert!(matches!(cone.segments()[0], ProfileSegment::Line { .. }));
    assert!(rel(cone.radius_at(1.0 * d).unwrap() / d, 0.3) < 1e-15);
    // A pure cone (L_T = L_N): one segment; volume π r² h / 3.
    let pure = Profile::from_geometry(&geometry(7.82, 2.0, 2.0, 0.0)).unwrap();
    assert_eq!(pure.segments().len(), 1);
    let k = d.meters();
    assert!(
        rel(
            homogeneous(pure, 1.0).volume().cubic_meters(),
            PI * 0.25 * 2.0 / 3.0 * k.powi(3)
        ) < TOLERANCE
    );
    // Headshape 1 without a meplat: R = L_N² + ¼, the tangent ogive, whose
    // high-precision reference (nose alone, L_N = 3) is above.
    let ogive = Profile::from_geometry(&geometry(7.82, 3.0, 3.0, 1.0)).unwrap();
    assert!(rel(nose_radius(&ogive, d), 9.25) < 1e-15);
    assert_close(
        &homogeneous(ogive, 1.0),
        [
            1.266_564_658_973_747_2 * k.powi(3),
            2.056_929_546_888_314_4 * k,
            0.120_882_219_217_178_32 * k.powi(5),
            0.579_690_616_944_342_86 * k.powi(5),
        ],
        TOLERANCE,
    );
    // Headshape 1 with a meplat: tangent at the junction, so
    // R = (L² + δ²)/(2δ) with δ = ½ − d_M/2 (centre at (L, ½ − R)).
    let truncated = Profile::from_geometry(
        &geometry(7.82, 3.0, 2.0, 1.0)
            .with_meplat_diameter(0.2)
            .unwrap(),
    )
    .unwrap();
    assert!(rel(nose_radius(&truncated, d), (4.0 + 0.16) / 0.8) < 1e-15);
    // A hemisphere: L_N = ½, headshape 1.
    let hemisphere = Profile::from_geometry(&geometry(7.82, 0.5, 0.5, 1.0)).unwrap();
    assert!(rel(nose_radius(&hemisphere, d), 0.5) < 1e-15);
    assert!(
        rel(
            homogeneous(hemisphere, 1.0).volume().cubic_meters(),
            2.0 * PI * 0.125 / 3.0 * k.powi(3)
        ) < TOLERANCE
    );
}

#[test]
fn unattainable_headshapes_and_bands_are_refused() {
    let parameter = |g: &ProjectileGeometry| match Profile::from_geometry(g) {
        Err(Error::InvalidParameter { parameter, .. }) => parameter,
        other => panic!("expected InvalidParameter, got {other:?}"),
    };
    // A rotating band is not part of the profile and is not dropped.
    let banded = geometry(7.82, 4.0, 2.0, 0.5)
        .with_band_diameter(1.02)
        .unwrap();
    assert_eq!(parameter(&banded), "band diameter");
    // A pointed nose shorter than a hemisphere (L_N < ½) cannot be a
    // tangent ogive: the largest headshape is 2 L_N (the circle centred on
    // the axis, R = (L_N² + ¼)/(2 L_N)).
    assert_eq!(
        parameter(&geometry(7.82, 2.0, 0.4, 1.0)),
        "headshape parameter"
    );
    assert_eq!(
        parameter(&geometry(7.82, 2.0, 0.4, 0.81)),
        "headshape parameter"
    );
    let d = Length::from_millimeters(7.82);
    let limit = Profile::from_geometry(&geometry(7.82, 2.0, 0.4, 0.8)).unwrap();
    assert!(rel(nose_radius(&limit, d), (0.16 + 0.25) / 0.8) < 1e-15);
    // With a meplat: L_N = 0.3, d_M = 0.5 has L_N² < (½ − ¼)(½ + ¼), so the
    // limit is the circle centred on the axis, x_c = (0.09 + 0.25 −
    // 0.0625)/0.6 = 0.4625, R_c = √(0.4625² + 0.25²), reaching the axis at
    // x_c − R_c, so L̂ = 0.3 − x_c + R_c and the largest headshape is
    // (L̂² + ¼)/R_c.
    let blunt = |h: f64| {
        geometry(7.82, 2.0, 0.3, h)
            .with_meplat_diameter(0.5)
            .unwrap()
    };
    let rc = 0.4625f64.hypot(0.25);
    let extended = 0.3 - 0.4625 + rc;
    let largest = (extended * extended + 0.25) / rc;
    assert!(largest < 1.0);
    assert_eq!(parameter(&blunt(largest + 1e-9)), "headshape parameter");
    let at_limit = Profile::from_geometry(&blunt(largest - 1e-9)).unwrap();
    assert!(rel(nose_radius(&at_limit, d), rc) < 1e-6);
}
