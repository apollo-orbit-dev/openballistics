// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Computes mass, centre of gravity and moments of inertia from a
//! projectile's shape, and builds the spin properties a trajectory needs.
//!
//! Two bodies are shown. The first is the homogeneous body of a drag
//! estimator geometry: the 5.56 mm BRL-1 projectile of R. L. McCoy's MC
//! DRAG report (BRL Technical Report ARBRL-TR-02293, 1981, pp. 26–27),
//! scaled to an illustrative weighed mass. The second is a jacketed,
//! polymer-tipped boattail bullet drawn for this example (its dimensions
//! and densities are illustrative, not those of any product).
//!
//! The integrals are exact for the shape described, so the results are as
//! good as the dimensions and densities given: a homogeneous body is only
//! an approximation of a jacketed bullet.
//!
//! Run with `cargo run --example mass_properties`.

use openballistics::estimation::{
    Body, BoundaryLayer, Curvature, MassProperties, Profile, ProjectileGeometry,
};
use openballistics::stability::{SpinProperties, Twist};
use openballistics::units::{Density, Length, Mass};

fn main() -> Result<(), openballistics::Error> {
    let mm = Length::from_millimeters;
    let density = Density::from_kilograms_per_cubic_meter;

    // A homogeneous body from the geometry the drag estimator uses. The
    // density only sets the first guess of the mass: scaling to a weighed
    // mass scales the moments of inertia with it.
    let diameter = mm(5.69);
    let geometry =
        ProjectileGeometry::new(diameter, 5.48, 3.0, 0.5, BoundaryLayer::LaminarTurbulent)?
            .with_boattail(1.0, 0.754)?;
    let profile = Profile::from_geometry(&geometry)?;
    let homogeneous = Body::new(profile, density(10_500.0))?.mass_properties();
    let weighed = homogeneous.scaled_to_mass(Mass::from_grains(55.0))?;
    println!("Homogeneous 5.56 mm body, scaled to 55 gr:");
    report(&weighed);

    // A jacketed, polymer-tipped bullet of 7.82 mm diameter. Parts are
    // added from the outside in; each replaces the material it occupies.
    // Outer shape (gilding metal): secant ogive, cylinder, boattail.
    let jacket = Profile::builder(mm(0.0), mm(0.0))
        .arc_to(mm(21.0), mm(3.91), mm(110.0), Curvature::Convex)
        .line_to(mm(29.0), mm(3.91))
        .line_to(mm(33.5), mm(3.2))
        .build()?;
    // Lead core with a flat front face, seated on the base.
    let core = Profile::builder(mm(6.5), mm(1.0))
        .arc_to(mm(21.0), mm(3.2), mm(140.0), Curvature::Convex)
        .line_to(mm(29.0), mm(3.2))
        .line_to(mm(33.5), mm(2.5))
        .build()?;
    // Polymer tip: the first 5 mm of the nose, then a stem of 0.6 mm
    // radius reaching 1.5 mm into the front of the core. The tip follows
    // the jacket's own arc, so it ends on the jacket's surface at 5 mm.
    let Some(tip_base) = jacket.radius_at(mm(5.0)) else {
        return Ok(());
    };
    let tip = Profile::builder(mm(0.0), mm(0.0))
        .arc_to(mm(5.0), tip_base, mm(110.0), Curvature::Convex)
        .line_to(mm(5.0), mm(0.6))
        .line_to(mm(8.0), mm(0.6))
        .build()?;
    let tipped = Body::new(jacket.clone(), density(8900.0))?
        .with_insert(core.clone(), density(11_340.0))?
        .with_insert(tip, density(1100.0))?
        .mass_properties();
    println!("\nJacketed bullet with a polymer tip:");
    report(&tipped);

    // The same bullet without the tip (its nose is then solid jacket),
    // to show what the light tip does to the centre of gravity.
    let untipped = Body::new(jacket, density(8900.0))?
        .with_insert(core, density(11_340.0))?
        .mass_properties();
    println!("\nThe same bullet with a solid jacket nose:");
    report(&untipped);

    // The spin properties of the tipped bullet, for the stability outputs
    // and the modified point-mass and six-degree-of-freedom models.
    let spin = SpinProperties::new(
        tipped.mass(),
        mm(7.82),
        tipped.axial_moment_of_inertia(),
        tipped.transverse_moment_of_inertia(),
        Twist::right_hand(Length::from_inches(10.0))?,
    )?;
    println!(
        "\nSpin properties built: twist {:.1} in, I_y/I_x {:.3}",
        spin.twist().length().inches(),
        spin.transverse_moment_of_inertia().kilogram_square_meters()
            / spin.axial_moment_of_inertia().kilogram_square_meters(),
    );
    Ok(())
}

fn report(properties: &MassProperties) {
    // 1 kg·m² = 1e7 g·cm².
    println!(
        "  mass {:.2} gr ({:.3} g), volume {:.4} cm³",
        properties.mass().grains(),
        properties.mass().grams(),
        properties.volume().cubic_centimeters(),
    );
    println!(
        "  centre of gravity {:.3} mm from the nose, {:.3} mm from the base",
        properties.center_of_gravity().millimeters(),
        properties.center_of_gravity_from_base().millimeters(),
    );
    println!(
        "  axial moment of inertia {:.4} g·cm², transverse {:.4} g·cm²",
        properties
            .axial_moment_of_inertia()
            .kilogram_square_meters()
            * 1e7,
        properties
            .transverse_moment_of_inertia()
            .kilogram_square_meters()
            * 1e7,
    );
}
