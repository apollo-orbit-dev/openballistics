// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Estimates spin damping, Magnus and pitch damping coefficients from a
//! projectile's proportions with the SPIN-73 method (R. H. Whyte, *SPIN-73,
//! An Updated Version of the SPINNER Computer Program*, Picatinny Arsenal
//! Technical Report 4588, 1973).
//!
//! The method is an empirical fit published in 1973, not a physical model.
//! The report states probable errors of 3.0 for its damping moment
//! coefficient and 0.12 to 0.18 for its Magnus moment coefficient (half
//! those in this library's normalisation); the Magnus moment is a small-yaw
//! value; and some outputs are not provided, as this example shows. The
//! geometry is an illustrative 155 mm shell, not one of the report's cases.
//!
//! Run with `cargo run --example spin73_coefficients`.

use openballistics::Error;
use openballistics::drag::Interpolation;
use openballistics::estimation::spin73::{
    PITCH_DAMPING_PROBABLE_ERRORS, Spin73Coefficient, Spin73Geometry, estimate_coefficients,
};
use openballistics::units::Length;

fn show(value: Option<f64>) -> String {
    value.map_or_else(|| "    -   ".to_string(), |v| format!("{v:>8.4}"))
}

fn main() -> Result<(), Error> {
    // 5.5 calibres long, 2.8-calibre nose, 0.5-calibre boattail, centre of
    // gravity 3.4 calibres aft of the nose tip.
    let geometry =
        Spin73Geometry::new(Length::from_millimeters(155.0), 5.5, 2.8, 3.4)?.with_boattail(0.5)?;
    let estimate = estimate_coefficients(&geometry);

    // The method's result: values at its 17 Mach numbers, in this
    // library's normalisation (per pd/V and qd/V). A dash marks a value
    // the port does not provide.
    println!("  Mach     C_lp    C_Npa   Magnus CP    C_Mpa  C_Mq+C_Ma.");
    for node in estimate.nodes() {
        println!(
            "{:>6.2}  {:>7.4}  {:>7.4}  {}  {}  {}",
            node.mach,
            node.spin_damping,
            node.magnus_force,
            show(node.magnus_center_of_pressure),
            show(node.magnus_moment),
            show(node.pitch_damping),
        );
    }

    // Tables for the spin properties of a projectile. Between the 17 Mach
    // numbers they interpolate; that is this library's choice, not part of
    // SPIN-73.
    let spin_damping =
        estimate.coefficient_table(Spin73Coefficient::SpinDamping, Interpolation::Linear)?;
    let magnus_force =
        estimate.coefficient_table(Spin73Coefficient::MagnusForce, Interpolation::Linear)?;
    println!(
        "\nC_lp at Mach 2.25 (interpolated): {:.5}",
        spin_damping.coefficient(2.25)?
    );
    println!(
        "C_Npa at Mach 0.7 (interpolated): {:.4}",
        magnus_force.coefficient(0.7)?
    );

    // The pitch damping of a boattailed body is not provided from Mach 1.1
    // to 2.5, so a table over all Mach numbers is refused...
    match estimate.coefficient_table(Spin73Coefficient::PitchDamping, Interpolation::Linear) {
        Err(error) => println!("\nPitch damping table: {error}"),
        Ok(_) => println!("\nPitch damping table: built over all Mach numbers"),
    }
    // ...and one is built over each run of Mach numbers where it is.
    for (low, high) in estimate.available_mach_ranges(Spin73Coefficient::PitchDamping) {
        let table = estimate.coefficient_table_between(
            Spin73Coefficient::PitchDamping,
            low,
            high,
            Interpolation::Linear,
        )?;
        println!(
            "Pitch damping table over Mach {low} to {high}: {} points",
            table.points().count()
        );
    }
    println!(
        "Probable error of the pitch damping stated by the report at Mach {}: {} (library normalisation)",
        PITCH_DAMPING_PROBABLE_ERRORS[0].mach,
        PITCH_DAMPING_PROBABLE_ERRORS[0].in_library_convention()
    );

    // The report compares its method with shell of 20 mm to 175 mm. A
    // rifle bullet is outside that span: the estimate is still made, and
    // marked.
    let bullet =
        Spin73Geometry::new(Length::from_millimeters(7.62), 4.2, 2.3, 2.6)?.with_boattail(0.6)?;
    let estimate = estimate_coefficients(&bullet);
    println!(
        "\n7.62 mm bullet: within the report's comparison ranges: {}",
        estimate.within_comparison_ranges()
    );
    for warning in estimate.warnings() {
        println!("warning: {warning:?}");
    }
    Ok(())
}
