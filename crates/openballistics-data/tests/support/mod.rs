// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss
)]

//! A projectile of the crate described as a caller's own projectile, for
//! the tests that predict one projectile from another.

use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
use openballistics::units::Length;
use openballistics_data::{OwnProjectile, ReferenceProjectile};

/// The base diameter given to a body whose sketch shows a rounded boattail
/// without an angle (the 5.56 mm tracers). It is not a dimension of any
/// report: it only lets the geometry carry the boattail's length, and no
/// test reads anything that depends on it.
pub const ASSUMED_BASE_DIAMETER: f64 = 0.8;

/// The headshape parameter R_T/R of a nose of length `nose` calibres whose
/// profile is the convex circular arc of radius `radius` through the edge
/// of the meplat (0, m) and the shoulder (`nose`, ½), m being half the
/// meplat diameter.
///
/// By elementary geometry: the centre of the arc lies on the perpendicular
/// bisector of the chord, on the side of the axis, at the distance
/// √(R² − c²/4) from the chord's midpoint (c the chord). The arc continued
/// forward meets the axis at x_p = x_c − √(R² − y_c²), so the nose
/// extended to a point has the length L̂ = `nose` − x_p, and the tangent
/// ogive of that length has the radius R_T = L̂² + ¼.
pub fn headshape_of_arc(nose: f64, meplat_diameter: f64, radius: f64) -> f64 {
    let m = 0.5 * meplat_diameter;
    let rise = 0.5 - m;
    let chord = nose.hypot(rise);
    let to_center = (radius * radius - 0.25 * chord * chord).sqrt();
    let x_center = 0.5 * nose + to_center * rise / chord;
    let y_center = 0.5 * (m + 0.5) - to_center * nose / chord;
    let tip = x_center - (radius * radius - y_center * y_center).sqrt();
    let extended = nose - tip;
    (extended * extended + 0.25) / radius
}

/// The geometry of a projectile of the crate as its sketch gives it: total
/// length, nose length, the headshape of the sketch's ogive radius, the
/// meplat where the sketch gives one, and the boattail.
pub fn geometry_of(projectile: ReferenceProjectile) -> ProjectileGeometry {
    geometry_with_diameter(
        projectile,
        projectile.physical_characteristics().reference_diameter(),
    )
}

fn geometry_with_diameter(projectile: ReferenceProjectile, diameter: Length) -> ProjectileGeometry {
    let shape = projectile.external_shape();
    let meplat = shape.meplat_diameter_calibers().unwrap_or(0.0);
    let headshape = headshape_of_arc(
        shape.nose_length_calibers(),
        meplat,
        shape.ogive_radius_calibers(),
    );
    let base = shape
        .boattail_angle()
        .map_or(ASSUMED_BASE_DIAMETER, |angle| {
            1.0 - 2.0 * shape.boattail_length_calibers() * angle.tan()
        });
    ProjectileGeometry::new(
        diameter,
        shape.total_length_calibers(),
        shape.nose_length_calibers(),
        headshape,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_meplat_diameter(meplat)
    .unwrap()
    .with_boattail(shape.boattail_length_calibers(), base)
    .unwrap()
}

/// A projectile of the crate as a caller's own: the geometry of its sketch
/// and its printed centre of gravity.
pub fn own_like(projectile: ReferenceProjectile) -> OwnProjectile {
    OwnProjectile::new(
        geometry_of(projectile),
        projectile
            .physical_characteristics()
            .center_of_gravity_from_base(),
    )
    .unwrap()
}

/// The double `steps` places from a positive double.
fn neighbour(value: f64, steps: i64) -> f64 {
    f64::from_bits((value.to_bits() as i64 + steps) as u64)
}

/// The geometry of `projectile` with a centre of gravity whose distance
/// from the nose tip, as the library forms it (L − x/d), is exactly
/// `from_nose_calibers`. The distance from the base x is taken near
/// (L − `from_nose_calibers`) d; because not every quotient x/d exists
/// among the doubles, the diameter may also move by a few units in its
/// last place (some 1e-17 m, which no test can see).
pub fn own_with_center_of_gravity_from_nose(
    projectile: ReferenceProjectile,
    from_nose_calibers: f64,
) -> OwnProjectile {
    let printed = projectile
        .physical_characteristics()
        .reference_diameter()
        .meters();
    for diameter_steps in [0, 1, -1, 2, -2, 3, -3, 4, -4] {
        let diameter = neighbour(printed, diameter_steps);
        let geometry = geometry_with_diameter(projectile, Length::from_meters(diameter));
        let from_base = (geometry.total_length() - from_nose_calibers) * diameter;
        for steps in -8..=8 {
            let own =
                OwnProjectile::new(geometry, Length::from_meters(neighbour(from_base, steps)))
                    .unwrap();
            if own.center_of_gravity_from_nose_calibers() == from_nose_calibers {
                return own;
            }
        }
    }
    panic!("no centre of gravity {from_nose_calibers} calibres from the nose");
}

/// The projectile of the crate with the printed name `name`.
pub fn named(name: &str) -> ReferenceProjectile {
    *ReferenceProjectile::all()
        .iter()
        .find(|projectile| projectile.name() == name)
        .unwrap()
}
