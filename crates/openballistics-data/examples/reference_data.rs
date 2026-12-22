// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Uses the published measurements of a bullet: the rounds as printed, the
//! measured nodes of the overturning moment coefficient, the gyroscopic
//! stability factor at the muzzle, and a modified point-mass trajectory.
//!
//! The bullet is the 168 Grain Sierra International of R. L. McCoy, *The
//! Aerodynamic Characteristics of 7.62mm Match Bullets*, BRL Memorandum
//! Report BRL-MR-3733 (1988). The report gives the mass properties and
//! the overturning moment and lift force coefficients. It gives no spin
//! damping coefficient, and this crate offers no drag model, so the
//! trajectory below adds two inputs of the caller's own, which are
//! illustrative and are NOT measurements of this bullet: a constant spin
//! damping coefficient and the G7 drag function with a form factor of 1.
//!
//! Run with `cargo run -p openballistics-data --example reference_data`.

use openballistics::atmosphere::{Atmosphere, StandardAtmosphere};
use openballistics::drag::G7Drag;
use openballistics::stability::{CoefficientTable, Twist};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::units::{Length, Velocity};
use openballistics_data::{Coefficient, ReferenceProjectile};

fn main() -> Result<(), openballistics_data::Error> {
    let bullet = ReferenceProjectile::Sierra168International;
    println!("{}", bullet.name());
    println!("{}", bullet.source().citation());

    // The measured physical characteristics (Table 1 of the report).
    let physical = bullet.physical_characteristics();
    println!(
        "\nmass {:.2} g, reference diameter {:.2} mm, centre of gravity {:.2} cal from the base",
        physical.mass().grams(),
        physical.reference_diameter().millimeters(),
        physical.center_of_gravity_calibers(),
    );
    println!(
        "axial moment of inertia {:.3} g cm^2, transverse {:.2} g cm^2",
        physical.axial_moment_of_inertia().gram_square_centimeters(),
        physical
            .transverse_moment_of_inertia()
            .gram_square_centimeters(),
    );

    // The rounds exactly as printed: a cell is a printed number, a cell the
    // report leaves empty, or a cell that cannot be read.
    println!("\n{} rounds; the first three:", bullet.rounds().len());
    for round in bullet.rounds().iter().take(3) {
        println!(
            "  round {}: Mach {:.3}, yaw {:.2} deg, C_Ma {:?}, C_La {:?}",
            round.label(),
            round.mach(),
            round.total_yaw().degrees(),
            round.overturning_moment().value(),
            round.lift_force().value(),
        );
    }

    // The measured nodes: single rounds and means of repeat shots. For
    // this report the overturning moment is reduced to zero yaw first.
    println!("\nOverturning moment coefficient, measured nodes:");
    println!("   Mach   C_Ma0  rounds  lowest  highest");
    for node in bullet.nodes(Coefficient::OverturningMoment)? {
        println!(
            "  {:.3}  {:.3}  {:>6}  {:.3}   {:.3}",
            node.mach(),
            node.value(),
            node.count(),
            node.lowest(),
            node.highest(),
        );
    }

    // Mass properties with the C_Ma and C_La tables, for a 12 inch twist.
    let twist = Twist::right_hand(Length::from_inches(12.0))?;
    let spin = bullet.spin_properties(twist)?;

    // The caller's own inputs (illustrative, not measurements of this
    // bullet): a spin damping coefficient and a drag model.
    let spin_damping = CoefficientTable::new(&[(0.0, -0.01), (3.0, -0.01)])?;
    let spin = spin.with_spin_damping(spin_damping);
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        physical.mass(),
        physical.reference_diameter(),
        1.0,
    )?
    .with_spin(spin);

    // Mach 2.06 at the muzzle, inside the tested Mach numbers; the
    // tables are not extrapolated, so a flight that leaves them stops
    // with an error.
    let muzzle_velocity = Velocity::from_feet_per_second(2300.0);
    let air = StandardAtmosphere::new().air_at(Length::from_meters(0.0))?;
    println!(
        "\nMuzzle velocity {:.0} ft/s (Mach {:.2})",
        muzzle_velocity.feet_per_second(),
        muzzle_velocity.meters_per_second() / air.speed_of_sound.meters_per_second(),
    );
    let shot = Shot::new(projectile, StandardAtmosphere::new(), muzzle_velocity).with_model(
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::Classical,
        },
    );
    let ranges: Vec<Length> = [0.0, 100.0, 200.0, 300.0, 400.0, 500.0]
        .iter()
        .map(|&meters| Length::from_meters(meters))
        .collect();
    println!("\nrange (m)   Mach   S_g   spin drift (cm)");
    for point in shot.trajectory(&ranges)? {
        println!(
            "{:>9.0}  {:.3}  {:.2}  {:>15.2}",
            point.range.meters(),
            point.mach,
            point.gyroscopic_stability.unwrap_or(f64::NAN),
            point.windage.meters() * 100.0,
        );
    }
    println!("\nResults are approximate simulations; verify before any real-world use.");
    Ok(())
}
