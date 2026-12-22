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

// ---- arc-bounded regions against closed forms ----------------------------
//
// Raw integrals [∫f² dx, ∫x f² dx, ∫f⁴ dx, ∫x² f² dx] of a part of a sphere
// and of a frustum, written in powers of x, and their signed composition.

/// A sphere of radius R centred at x_c, between x = a and x = b. With
/// s = x − x_c, f² = R² − s², so with Δₙ = s_bⁿ − s_aⁿ:
/// ∫f² = R²Δ₁ − Δ₃/3, ∫s f² = R²Δ₂/2 − Δ₄/4, ∫s² f² = R²Δ₃/3 − Δ₅/5,
/// ∫f⁴ = R⁴Δ₁ − 2R²Δ₃/3 + Δ₅/5, and x = x_c + s.
fn raw_sphere(center: f64, radius: f64, a: f64, b: f64) -> [f64; 4] {
    let (sa, sb) = (a - center, b - center);
    let d = |n: i32| sb.powi(n) - sa.powi(n);
    let r2 = radius * radius;
    let f2 = r2 * d(1) - d(3) / 3.0;
    let s1 = r2 * d(2) / 2.0 - d(4) / 4.0;
    let s2 = r2 * d(3) / 3.0 - d(5) / 5.0;
    let f4 = r2 * r2 * d(1) - 2.0 * r2 * d(3) / 3.0 + d(5) / 5.0;
    [
        f2,
        center * f2 + s1,
        f4,
        center * center * f2 + 2.0 * center * s1 + s2,
    ]
}

/// A frustum from (a, r_a) to (b, r_b): f = α + βx, expanded in monomials
/// with Pₙ = (bⁿ⁺¹ − aⁿ⁺¹)/(n + 1) = ∫xⁿ dx.
fn raw_frustum(a: f64, ra: f64, b: f64, rb: f64) -> [f64; 4] {
    let beta = (rb - ra) / (b - a);
    let alpha = ra - beta * a;
    let p = |n: i32| (b.powi(n + 1) - a.powi(n + 1)) / f64::from(n + 1);
    let (a2, ab, b2) = (alpha * alpha, 2.0 * alpha * beta, beta * beta);
    [
        a2 * p(0) + ab * p(1) + b2 * p(2),
        a2 * p(1) + ab * p(2) + b2 * p(3),
        a2 * a2 * p(0)
            + 4.0 * a2 * alpha * beta * p(1)
            + 6.0 * a2 * b2 * p(2)
            + 4.0 * alpha * beta * b2 * p(3)
            + b2 * b2 * p(4),
        a2 * p(2) + ab * p(3) + b2 * p(4),
    ]
}

/// [mass, x_cg, I_x, I_y about x_cg] of parts carrying signed densities:
/// m = πΣρ∫f², x_cg = πΣρ∫x f²/m, I_x = (π/2)Σρ∫f⁴ and, by the
/// parallel-axis theorem, I_y = πΣρ(∫f⁴/4 + ∫x² f²) − m x_cg².
fn compose(parts: &[(f64, [f64; 4])]) -> [f64; 4] {
    let sum = |k: usize| -> f64 { parts.iter().map(|(density, i)| density * i[k]).sum() };
    let mass = PI * sum(0);
    let center = PI * sum(1) / mass;
    [
        mass,
        center,
        0.5 * PI * sum(2),
        PI * (0.25 * sum(2) + sum(3)) - mass * center * center,
    ]
}

/// Tolerance where the expected value comes from [`compose`] and the
/// monomial forms above: their differences of powers and the parallel-axis
/// subtraction cancel a digit or two that the library's own evaluation
/// does not lose.
const COMPOSED_TOLERANCE: f64 = 1e-13;

fn sphere_profile(center: f64, radius: f64) -> Profile {
    Profile::builder(m(center - radius), m(0.0))
        .tangent_ogive_to(m(center), m(radius))
        .arc_to(m(center + radius), m(0.0), m(radius), Curvature::Convex)
        .build()
        .unwrap()
}

#[test]
fn frustum_against_closed_forms() {
    // From (1, 1) to (4, 3): f = (2x + 1)/3. Exactly, about c = 2:
    // ∫f² = 13, ∫(x − 2) f² = 25/2, ∫f⁴ = 363/5, ∫(x − 2)² f² = 98/5
    // (antiderivatives (2x+1)³/54, (x⁴ − 4x³/3 − 7x²/2 − 2x)/9,
    // (2x+1)⁵/810 and (4x⁵/5 − 3x⁴ + x³/3 + 6x² + 4x)/9 between 1 and 4).
    // So m = 13π, x_cg = 2 + (25/2)/13, I_x = (π/2)(363/5) and, moving the
    // second moment from c = 2 to the centre of gravity,
    // I_y = π(363/20 + 98/5 − (25/2)²/13).
    let profile = Profile::builder(m(1.0), m(1.0))
        .line_to(m(4.0), m(3.0))
        .build()
        .unwrap();
    assert_close(
        &homogeneous(profile, 1.0),
        [
            13.0 * PI,
            2.0 + 12.5 / 13.0,
            0.5 * PI * 72.6,
            PI * (72.6 / 4.0 + 19.6 - 12.5 * 12.5 / 13.0),
        ],
        TOLERANCE,
    );
    // The monomial helper agrees with the same exact numbers about x = 0:
    // ∫x f² = 25/2 + 2·13, ∫x² f² = 98/5 + 4·(25/2) + 4·13.
    let raw = raw_frustum(1.0, 1.0, 4.0, 3.0);
    for (value, exact) in raw.iter().zip([13.0, 38.5, 72.6, 121.6]) {
        assert!(rel(*value, exact) < COMPOSED_TOLERANCE);
    }
}

#[test]
fn spanning_insert_is_cut_on_its_own_arc() {
    // Jacket: cylinder r = 1 on [−5, 5]. Core: cylinder r = 0.8 on [0, 5].
    // Tip: a sphere of radius 0.5 centred at x = 0.2, which the front face
    // of the core cuts at x = 0, inside the sphere's first arc. The sphere
    // displaces jacket ahead of the face and core behind it.
    let body = Body::new(cylinder_profile(-5.0, 5.0, 1.0), rho(JACKET))
        .unwrap()
        .with_insert(cylinder_profile(0.0, 5.0, 0.8), rho(CORE))
        .unwrap()
        .with_insert(sphere_profile(0.2, 0.5), rho(TIP))
        .unwrap();
    let expected = compose(&[
        (JACKET, raw_frustum(-5.0, 1.0, 5.0, 1.0)),
        (CORE - JACKET, raw_frustum(0.0, 0.8, 5.0, 0.8)),
        (TIP - JACKET, raw_sphere(0.2, 0.5, -0.3, 0.0)),
        (TIP - CORE, raw_sphere(0.2, 0.5, 0.0, 0.7)),
    ]);
    assert_close(&body.mass_properties(), expected, COMPOSED_TOLERANCE);
}

#[test]
fn insert_inside_a_cavity() {
    // Cylinder r = 1 on [0, 10]; a cavity r = 0.5 on [6, 10] open to the
    // base; a plug r = 0.3 on [8, 10] seated in the cavity. The plug
    // displaces nothing, so its whole density is added.
    let body = Body::new(cylinder_profile(0.0, 10.0, 1.0), rho(JACKET))
        .unwrap()
        .with_cavity(cylinder_profile(6.0, 10.0, 0.5))
        .unwrap()
        .with_insert(cylinder_profile(8.0, 10.0, 0.3), rho(TIP))
        .unwrap();
    let expected = superpose(&[
        Cylinder {
            a: 0.0,
            b: 10.0,
            r: 1.0,
            rho: JACKET,
        },
        Cylinder {
            a: 6.0,
            b: 10.0,
            r: 0.5,
            rho: -JACKET,
        },
        Cylinder {
            a: 8.0,
            b: 10.0,
            r: 0.3,
            rho: TIP,
        },
    ]);
    let p = body.mass_properties();
    assert_close(&p, expected, TOLERANCE);
    // Material: the cylinder less the cavity plus the plug.
    let volume = PI * (10.0 - 0.25 * 4.0 + 0.09 * 2.0);
    assert!(rel(p.volume().cubic_meters(), volume) <= TOLERANCE);
    // A plug wider than the cavity is refused.
    let x = not_nested(
        Body::new(cylinder_profile(0.0, 10.0, 1.0), rho(JACKET))
            .unwrap()
            .with_cavity(cylinder_profile(6.0, 10.0, 0.5))
            .unwrap()
            .with_insert(cylinder_profile(8.0, 10.0, 0.6), rho(TIP)),
    );
    assert!((8.0..=10.0).contains(&x));
}

#[test]
fn arc_bounded_regions_inside_an_arc_bounded_core() {
    // A sphere of radius 1 (jacket) with a concentric spherical core of
    // radius 0.8; inside the core a spherical cavity of radius 0.3 centred
    // at x = 0.2 and a spherical insert of radius 0.2 centred at x = −0.4.
    let body = Body::new(sphere_profile(0.0, 1.0), rho(JACKET))
        .unwrap()
        .with_insert(sphere_profile(0.0, 0.8), rho(CORE))
        .unwrap()
        .with_cavity(sphere_profile(0.2, 0.3))
        .unwrap()
        .with_insert(sphere_profile(-0.4, 0.2), rho(TIP))
        .unwrap();
    let whole =
        |center: f64, radius: f64| raw_sphere(center, radius, center - radius, center + radius);
    let expected = compose(&[
        (JACKET, whole(0.0, 1.0)),
        (CORE - JACKET, whole(0.0, 0.8)),
        (-CORE, whole(0.2, 0.3)),
        (TIP - CORE, whole(-0.4, 0.2)),
    ]);
    let p = body.mass_properties();
    assert_close(&p, expected, COMPOSED_TOLERANCE);
    // The same from the sphere formulas m = 4πR³ρ/3 and I = 2mR²/5: the
    // mass and the axial moment need no parallel-axis term.
    let ball = |radius: f64, density: f64| 4.0 * PI * radius.powi(3) * density / 3.0;
    let parts = [
        (1.0, JACKET),
        (0.8, CORE - JACKET),
        (0.3, -CORE),
        (0.2, TIP - CORE),
    ];
    let mass: f64 = parts.iter().map(|&(r, d)| ball(r, d)).sum();
    let axial: f64 = parts.iter().map(|&(r, d)| 0.4 * ball(r, d) * r * r).sum();
    assert!(rel(p.mass().kilograms(), mass) <= TOLERANCE);
    assert!(rel(p.axial_moment_of_inertia().kilogram_square_meters(), axial) <= TOLERANCE);
    // A cavity that pokes through the core's curved surface is refused:
    // radius 0.3 centred at x = 0.6 reaches x = 0.9, beyond the core.
    not_nested(
        Body::new(sphere_profile(0.0, 1.0), rho(JACKET))
            .unwrap()
            .with_insert(sphere_profile(0.0, 0.8), rho(CORE))
            .unwrap()
            .with_cavity(sphere_profile(0.55, 0.3)),
    );
}

#[test]
fn protrusion_strictly_between_differing_end_points_is_found() {
    // The insert is inside the outer profile at both of its ends, which
    // are not the outer profile's ends, and rises above it only between
    // them.
    //
    // Same curvature, unequal radii. Outer: convex arc of radius 10 from
    // (0, 0.3) to (4, 0.3), 0.3 + (10 − √(100 − 4)) = 0.502 high at x = 2
    // and 0.3 + (√99 − √96) = 0.452 at x = 1 and 3. Insert: convex arc of
    // radius 1.2 from (1, 0.2) to (3, 0.2), 0.2 + (1.2 − √0.44) = 0.737
    // high at x = 2.
    let outer = Profile::builder(m(0.0), m(0.3))
        .arc_to(m(4.0), m(0.3), m(10.0), Curvature::Convex)
        .build()
        .unwrap();
    let bulge = Profile::builder(m(1.0), m(0.2))
        .arc_to(m(3.0), m(0.2), m(1.2), Curvature::Convex)
        .build()
        .unwrap();
    let x = not_nested(
        Body::new(outer.clone(), rho(1.0))
            .unwrap()
            .with_insert(bulge, rho(2.0)),
    );
    assert!(x > 1.0 && x < 3.0, "crossing at {x}");
    // A flatter insert between the same end points fits: radius 5 rises
    // to 0.2 + (5 − √24) = 0.301 at x = 2.
    let flat = Profile::builder(m(1.0), m(0.2))
        .arc_to(m(3.0), m(0.2), m(5.0), Curvature::Convex)
        .build()
        .unwrap();
    Body::new(outer, rho(1.0))
        .unwrap()
        .with_insert(flat, rho(2.0))
        .unwrap();

    // Mixed curvature, unequal radii and unequal end radii. Outer: concave
    // arc of radius 5 from (0, 0.6) to (4, 0.5). Its chord is 0.55 high at
    // x = 2 and the arc dips 5 − √(25 − 4.0025) = 0.418 below it, to
    // 0.132; at x = 1 and x = 3 it is about 0.26 and 0.21. Insert: convex
    // arc of radius 3 from (1, 0.15) to (3, 0.2), about
    // 0.175 + (3 − √8) = 0.347 high at x = 2.
    let waist = Profile::builder(m(0.0), m(0.6))
        .arc_to(m(4.0), m(0.5), m(5.0), Curvature::Concave)
        .build()
        .unwrap();
    assert!(waist.radius_at(m(1.0)).unwrap().meters() > 0.15);
    assert!(waist.radius_at(m(3.0)).unwrap().meters() > 0.2);
    let bulge = Profile::builder(m(1.0), m(0.15))
        .arc_to(m(3.0), m(0.2), m(3.0), Curvature::Convex)
        .build()
        .unwrap();
    let x = not_nested(
        Body::new(waist.clone(), rho(1.0))
            .unwrap()
            .with_cavity(bulge),
    );
    assert!(x > 1.0 && x < 3.0, "crossing at {x}");
    // A straight insert between lower end points stays inside: the waist
    // is 0.132 at its narrowest.
    let pin = Profile::builder(m(1.0), m(0.1))
        .line_to(m(3.0), m(0.12))
        .build()
        .unwrap();
    Body::new(waist, rho(1.0))
        .unwrap()
        .with_insert(pin, rho(2.0))
        .unwrap();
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
            value,
            ..
        } if value == 0.0
    ));
}

#[test]
fn a_vanishing_moment_of_inertia_names_itself() {
    // A unit cylinder (density 1, radius 1, length 1) with everything cut
    // away by two cavities of full radius except a slab of thickness t at
    // mid-length, optionally with a disc of radius b = 0.01 and density ρ
    // in the slab. Each result is refused as rounding noise when it is
    // below 1e-12 of the sum of the magnitudes of the terms that form it,
    // which is twice the whole cylinder's value: 2π for the mass, π for
    // I_x and 2π(1/4 + 1/12) for I_y about mid-length.
    //
    // Slab alone: m = πt, I_x = πt/2, I_y ≈ πt/4, so the fractions are
    // t/2, t/2 and 0.375 t.
    let slab = |t: f64| {
        Body::new(cylinder_profile(0.0, 1.0, 1.0), rho(1.0))
            .unwrap()
            .with_cavity(cylinder_profile(0.0, 0.5, 1.0))
            .unwrap()
            .with_cavity(cylinder_profile(0.5 + t, 1.0, 1.0))
    };
    // The slab's thickness as the doubles give it.
    let thickness = |t: f64| (0.5 + t) - 0.5;
    // t = 3e-12: fractions 1.5e-12, 1.5e-12 and 1.1e-12 all pass.
    slab(3e-12).unwrap();
    // t = 2.4e-12: 1.2e-12 for the mass and I_x pass, 0.9e-12 for I_y
    // fails. The value is the difference of terms 1e12 times larger, so
    // it is itself good to about four digits.
    match slab(2.4e-12).unwrap_err() {
        Error::InvalidParameter {
            parameter, value, ..
        } => {
            assert_eq!(parameter, "body transverse moment of inertia");
            assert!(
                rel(value, PI * thickness(2.4e-12) / 4.0) < 1e-2,
                "{value:e}"
            );
        }
        other => panic!("{other:?}"),
    }
    // With the disc (ρ = 40 000 against the slab's 1) in a slab of
    // t = 1e-12: the mass fraction is t (1 + (ρ − 1) b²)/2 = 2.5e-12 and
    // passes; the I_x fraction is t (1 + (ρ − 1) b⁴)/2 = 0.5e-12 and
    // fails.
    let t = 1e-12;
    let with_disc = Body::new(cylinder_profile(0.0, 1.0, 1.0), rho(1.0))
        .unwrap()
        .with_insert(cylinder_profile(0.5, 0.5 + t, 0.01), rho(40_000.0))
        .unwrap()
        .with_cavity(cylinder_profile(0.0, 0.5, 1.0))
        .unwrap()
        .with_cavity(cylinder_profile(0.5 + t, 1.0, 1.0));
    match with_disc.unwrap_err() {
        Error::InvalidParameter {
            parameter, value, ..
        } => {
            assert_eq!(parameter, "body axial moment of inertia");
            let expected = PI * thickness(t) * (1.0 + 39_999.0 * 1e-8) / 2.0;
            assert!(rel(value, expected) < 1e-2, "{value:e}");
        }
        other => panic!("{other:?}"),
    }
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
    // A rise greater than the length is reported as the tangent ogive's
    // own limit, with the offending end radius.
    match start().tangent_ogive_to(m(0.2), m(1.1)).build() {
        Err(Error::InvalidParameter {
            parameter,
            value,
            expected,
        }) => {
            assert_eq!(parameter, "tangent ogive end radius");
            assert_eq!(value, 1.1);
            assert!(expected.contains("tangent ogive"), "{expected}");
            assert!(expected.contains("quarter circle"), "{expected}");
        }
        other => panic!("expected InvalidParameter, got {other:?}"),
    }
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
    // At the step: the base side, and the nose side.
    assert_eq!(profile.radius_at(m(5.0)), Some(m(0.4)));
    assert_eq!(profile.radius_ahead_of(m(5.0)), Some(m(0.5)));
    // Away from a step the two agree, including at both ends.
    for x in [1.0, 2.5, 4.0, 4.5, 5.5, 6.0] {
        assert_eq!(profile.radius_ahead_of(m(x)), profile.radius_at(m(x)));
    }
    assert_eq!(profile.radius_ahead_of(m(0.99)), None);
    assert_eq!(profile.radius_ahead_of(m(6.01)), None);
    assert!(rel(profile.radius_at(m(5.5)).unwrap().meters(), 0.35) < 1e-15);
    assert_eq!(profile.radius_at(m(6.0)), Some(m(0.3)));
    // On the ogive: the circle of radius 9.25 centred at (4, 0.5 − 9.25),
    // at x = 2.5: r = −8.75 + √(9.25² − 1.5²).
    // The tolerance is that of this expected value, not of the library:
    // the two terms are 8.75 and 9.13 and their difference is 0.38, so the
    // rounding of the square root (1e-16 of 9.13) is 2.4e-15 of the
    // result before the two subtractions under the root add theirs.
    let on_ogive = -8.75 + (9.25f64 * 9.25 - 2.25).sqrt();
    assert!(rel(profile.radius_at(m(2.5)).unwrap().meters(), on_ogive) < 1e-13);
}

#[test]
fn radius_next_to_a_point_perpendicular_to_the_axis() {
    // A hemisphere of radius R from x = 0: r = √(x (2R − x)), which is
    // well conditioned in x however small x is. Each operation of the
    // expected value rounds once.
    let radius = 0.5;
    let nose = Profile::builder(m(0.0), m(0.0))
        .tangent_ogive_to(m(radius), m(radius))
        .line_to(m(2.0), m(radius))
        .build()
        .unwrap();
    let exact = |x: f64| (x * (2.0 * radius - x)).sqrt();
    for x in [1e-12, 1e-9, 1e-6, 1e-3, 0.1, 0.25, 0.4999] {
        let r = nose.radius_at(m(x)).unwrap().meters();
        assert!(
            rel(r, exact(x)) < 2e-15,
            "x = {x:e}: {r:e} vs {:e}",
            exact(x)
        );
    }
    // The same at the far end of a sphere, measured back from the end.
    let sphere = Profile::builder(m(0.0), m(0.0))
        .arc_to(m(1.0), m(0.0), m(radius), Curvature::Convex)
        .build()
        .unwrap();
    for t in [1e-12, 1e-9, 1e-6] {
        // 1 − t is exact for these t to within the spacing of doubles near
        // 1, so take t back from the double actually used.
        let x = 1.0 - t;
        let t = 1.0 - x;
        let r = sphere.radius_at(m(x)).unwrap().meters();
        assert!(
            rel(r, exact(t)) < 2e-15,
            "t = {t:e}: {r:e} vs {:e}",
            exact(t)
        );
    }
}

#[test]
fn containment_next_to_a_point_perpendicular_to_the_axis() {
    // A cylinder starting 1e-9 R behind the tip of a hemispherical nose
    // fits if its radius is just under the nose's radius there,
    // √(x (2R − x)) = 2.2e-5, and is refused if just over. The margins
    // (1e-6 of that radius) are far above the nesting tolerance (1e-12 of
    // the largest radius) and far below what the cancelling formula for
    // the radius used to get wrong there (1e-8).
    let radius = 0.5;
    let body = || {
        Body::new(
            Profile::builder(m(0.0), m(0.0))
                .tangent_ogive_to(m(radius), m(radius))
                .line_to(m(2.0), m(radius))
                .build()
                .unwrap(),
            rho(1.0),
        )
        .unwrap()
    };
    let x = 1e-9 * radius;
    let surface = (x * (2.0 * radius - x)).sqrt();
    let pin = |r: f64| {
        // From x back to the base: its front corner is the tight spot.
        Profile::builder(m(x), m(r))
            .line_to(m(1.0), m(r))
            .build()
            .unwrap()
    };
    body()
        .with_insert(pin(surface * (1.0 - 1e-6)), rho(2.0))
        .unwrap();
    let at = not_nested(body().with_insert(pin(surface * (1.0 + 1e-6)), rho(2.0)));
    assert_eq!(at, x);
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

// ---- arcs of very large radius -------------------------------------------
//
// A nearly straight arc subtends a tiny angle about a far centre. The
// expected values are from the same independent script (60 digits here),
// with every input taken as the exact double used below.

#[test]
fn long_radius_arcs_match_the_reference() {
    let arc = |radius: f64| {
        homogeneous(
            Profile::builder(m(0.0), m(0.1))
                .arc_to(m(3.0), m(0.5), m(radius), Curvature::Convex)
                .build()
                .unwrap(),
            1.0,
        )
    };
    assert_close(
        &arc(1e4),
        [
            0.974_329_263_374_452_03,
            2.080_474_990_583_175,
            0.073_657_178_934_287_535,
            0.514_541_660_425_523,
        ],
        TOLERANCE,
    );
    assert_close(
        &arc(1e7),
        [
            0.973_894_158_087_761_13,
            2.080_644_991_085_544_6,
            0.073_607_565_517_761_742,
            0.514_275_436_896_261_93,
        ],
        TOLERANCE,
    );
}

#[test]
fn nearly_conical_noses_from_geometry_match_the_reference() {
    // Reference diameter 7.82 mm, nose 12 calibres with a 0.98-calibre
    // meplat, total length 13 calibres. Headshape 0.01 gives an arc radius
    // of 3.5e7 calibres and 1e-6 one of 3.6e11 (the 60-digit roots of the
    // headshape equation). The result is insensitive to the radius (the
    // arc bulges by 5e-7 calibres or less), so the last-place rounding of
    // the radius and of the end points formed as calibres times the
    // diameter does not reach the tolerance.
    let body = |headshape: f64| {
        let geometry = ProjectileGeometry::new(
            Length::from_meters(0.00782),
            13.0,
            12.0,
            headshape,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_meplat_diameter(0.98)
        .unwrap();
        let profile = Profile::from_geometry(&geometry).unwrap();
        let radius = nose_radius(&profile, Length::from_meters(0.00782));
        (homogeneous(profile, 1.0), radius)
    };
    let (properties, radius) = body(0.01);
    assert!(rel(radius, 35_298_023.288_760_52) <= TOLERANCE);
    assert_close(
        &properties,
        [
            4.793_092_587_543_226_3e-6,
            0.051_194_228_661_060_055,
            3.597_233_670_430_286_8e-11,
            4.144_513_560_406_672_1e-9,
        ],
        TOLERANCE,
    );
    let (properties, radius) = body(1e-6);
    assert!(rel(radius, 359_999_544_400.114_23) <= TOLERANCE);
    assert_close(
        &properties,
        [
            4.793_086_520_522_482e-6,
            0.051_194_233_951_336_803,
            3.597_224_579_123_198e-11,
            4.144_510_737_735_042_7e-9,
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
fn flared_body_from_geometry() {
    // A cone-nosed body with a meplat and a flare (base wider than the
    // body): d = 12.7 mm, L_T = 3.25, L_N = 0.967, d_M = 0.2, flare 1.18
    // calibres long to d_B = 1.63. Three frusta, in calibres: (0, 0.1) to
    // (0.967, 0.5); a cylinder to 3.25 − 1.18 = 2.07; the flare to
    // (3.25, 0.815).
    let d = Length::from_millimeters(12.7);
    let k = d.meters();
    let flared = geometry(12.7, 3.25, 0.967, 0.0)
        .with_boattail(1.18, 1.63)
        .unwrap()
        .with_meplat_diameter(0.2)
        .unwrap();
    let profile = Profile::from_geometry(&flared).unwrap();
    assert_eq!(profile.segments().len(), 3);
    assert!(rel(profile.end_radius() / d, 0.815) < 1e-15);
    assert!(rel(profile.max_radius() / d, 0.815) < 1e-15);
    assert!(rel(profile.end_x() / d, 3.25) < 1e-15);
    assert!(rel(profile.radius_at(2.66 * d).unwrap() / d, 0.6575) < 1e-14);
    let expected = compose(&[
        (1.0, raw_frustum(0.0, 0.1, 0.967, 0.5)),
        (1.0, raw_frustum(0.967, 0.5, 2.07, 0.5)),
        (1.0, raw_frustum(2.07, 0.5, 3.25, 0.815)),
    ]);
    assert_close(
        &homogeneous(profile.clone(), 1.0),
        [
            expected[0] * k.powi(3),
            expected[1] * k,
            expected[2] * k.powi(5),
            expected[3] * k.powi(5),
        ],
        COMPOSED_TOLERANCE,
    );
    // With an ogival nose the flare is the same last segment.
    let ogival = Profile::from_geometry(
        &geometry(12.7, 3.25, 0.967, 0.3)
            .with_boattail(1.18, 1.63)
            .unwrap()
            .with_meplat_diameter(0.2)
            .unwrap(),
    )
    .unwrap();
    assert!(matches!(ogival.segments()[0], ProfileSegment::Arc { .. }));
    assert_eq!(ogival.segments()[2], profile.segments()[2]);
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
