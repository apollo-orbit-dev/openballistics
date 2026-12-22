// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Estimates the lift force and overturning moment coefficients of a
//! bullet below Mach 1.2 from its shape, with the empirical normal-force
//! routine of F. G. Moore, *Body Alone Aerodynamics of Guided and Unguided
//! Projectiles at Subsonic, Transonic and Supersonic Mach Numbers*, NWL
//! Technical Report TR-2796 (1972), combines them with SPIN-73 estimates of
//! the spin-dependent coefficients, and lists what a spin-dependent
//! trajectory model would still lack.
//!
//! The method is an empirical fit to artillery shells, not a physical
//! model. For small-arms bullets it is a rough estimate: against
//! spark-range measurements of six bullets it was within about 10 to 15 %
//! below Mach 1.05, and from Mach 1.05 to 1.16 the lift was about 19 % low
//! and the overturning moment about 23 % high on average. Use measured
//! coefficients where they exist.
//!
//! The shape is that of a 7.62 mm match bullet of 4.19 calibres with a
//! 9.5 degree boattail. The mass, the moments of inertia, the ballistic
//! coefficient and the twist are illustrative choices of this example,
//! not measurements of a bullet.
//!
//! Run with `cargo run --example moore72_coefficients`.

use openballistics::Error;
use openballistics::drag::{DragModel, G7Drag, Interpolation};
use openballistics::estimation::moore72::{
    self, Moore72Coefficient, Moore72Geometry, Moore72Warning,
};
use openballistics::estimation::spin73::{self, Spin73Coefficient, Spin73Geometry};
use openballistics::estimation::{Curvature, Profile};
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::trajectory::{BallisticCoefficient, Projectile};
use openballistics::units::{ArealDensity, Length, Mass, MomentOfInertia, Velocity};

fn coverage(table: Option<&CoefficientTable>) -> String {
    table.map_or_else(
        || "none".to_string(),
        |table| {
            let (low, high) = table.mach_range();
            format!("Mach {low} to {high}")
        },
    )
}

fn main() -> Result<(), Error> {
    // The profile, in calibres of 7.82 mm: a secant ogive of 7 calibres
    // radius from a 0.18-calibre meplat to the cylinder at 2.16, the
    // cylinder to 3.45, and a boattail to a 0.752-calibre base at 4.19.
    let d = Length::from_millimeters(7.82);
    let profile = Profile::builder(0.0 * d, 0.09 * d)
        .arc_to(2.16 * d, 0.5 * d, 7.0 * d, Curvature::Convex)
        .line_to(3.45 * d, 0.5 * d)
        .line_to(4.19 * d, 0.3762 * d)
        .build()?;
    // Centre of gravity 2.39 calibres aft of the meplat.
    let geometry = Moore72Geometry::from_profile(&profile, 2.39 * d)?;
    println!("Body as the estimator reads it (calibres):");
    println!(
        "  nose {:.2}, afterbody {:.2}, boattail {:.2}; nose-end slope {:.4}, nose volume {:.4}",
        geometry.nose_length(),
        geometry.afterbody_length(),
        geometry.boattail_length(),
        geometry.nose_end_slope(),
        geometry.nose_volume(),
    );
    println!(
        "  base diameter {:.3}, used as {:.3} (boattail slope {:.4}, used as {:.4})",
        geometry.base_diameter(),
        geometry.effective_base_diameter(),
        geometry.boattail_slope(),
        geometry.effective_boattail_slope(),
    );

    let estimate = moore72::estimate_coefficients(&geometry);
    for warning in estimate.warnings() {
        match warning {
            Moore72Warning::BoattailAngleLimited { .. } => println!(
                "warning: the boattail is steeper than the method credits; it is computed as five degrees"
            ),
            Moore72Warning::AboveSampleMachSpan { above, to } => println!(
                "warning: from Mach {above} to {to} no printed result of the report checks the estimate"
            ),
            other => println!("warning: {other:?}"),
        }
    }

    // The projectile as its trajectory would be computed: the G7 drag
    // function with a ballistic coefficient of 0.22 lb/in², and spin
    // properties with the mass, the diameter, the moments of inertia and a
    // 12 inch twist. All illustrative.
    let spin = SpinProperties::new(
        Mass::from_grams(11.3),
        d,
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(7.4e-7),
        Twist::right_hand(Length::from_inches(12.0))?,
    )?;

    // SPIN-73 for the spin-dependent coefficients of the same proportions.
    // It does not provide the pitch damping of a boattailed body from Mach
    // 1.1 to 2.5, so that table is built below Mach 1.1 only.
    let spin73_geometry = Spin73Geometry::new(d, 4.19, 2.16, 2.39)?
        .with_boattail(0.74)?
        .with_meplat_diameter(0.18)?;
    let spin73_estimate = spin73::estimate_coefficients(&spin73_geometry);
    let spin = spin73_estimate.apply_to(
        spin,
        &[
            Spin73Coefficient::SpinDamping,
            Spin73Coefficient::MagnusForce,
            Spin73Coefficient::MagnusMoment,
        ],
        Interpolation::Linear,
    )?;
    let spin = spin.with_pitch_damping(spin73_estimate.coefficient_table_between(
        Spin73Coefficient::PitchDamping,
        0.01,
        1.05,
        Interpolation::Linear,
    )?);
    let projectile = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22))?,
    )
    .with_spin(spin);

    // The lift force is the normal force less the projectile's own
    // zero-yaw drag. That is not the G7 function itself, which is the drag
    // of the G7 reference projectile, but the function times the form
    // factor m/(C d²) of this projectile: the drag its trajectory applies.
    let g7 = G7Drag::new();
    let any_airspeed = Velocity::from_meters_per_second(0.0);
    let form_factor =
        projectile.own_drag_coefficient(1.0, any_airspeed)? / g7.drag_coefficient(1.0)?;
    println!("\nForm factor of the projectile relative to G7: {form_factor:.3}");
    println!("\n  Mach    C_Na   x_cp (cal)   C_Ma (c.g.)  C_D (G7)  C_D (own)    C_La");
    for mach in [0.0, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.18] {
        let node = moore72::coefficients_at(&geometry, mach)?;
        let drag_coefficient = projectile.own_drag_coefficient(mach, any_airspeed)?;
        println!(
            "{:>6.2}  {:>6.3}  {:>10.3}  {:>12.3}  {:>8.3}  {:>9.3}  {:>6.3}",
            mach,
            node.normal_force_slope,
            node.center_of_pressure,
            node.overturning_moment_slope,
            g7.drag_coefficient(mach)?,
            drag_coefficient,
            node.lift_force_slope(drag_coefficient),
        );
    }

    // The two tables go into the spin properties of the projectile by
    // name; nothing else is set. The lift table is formed with the drag of
    // this projectile, so it belongs to this drag model and ballistic
    // coefficient.
    let projectile = estimate.apply_to(
        projectile,
        &[
            Moore72Coefficient::LiftForce,
            Moore72Coefficient::OverturningMoment,
        ],
        None,
        Interpolation::Linear,
    )?;
    let Some(spin) = projectile.spin() else {
        return Ok(());
    };

    println!("\nCoefficient tables now held, all estimated from the shape:");
    println!(
        "  overturning moment (Moore 1972):        {}",
        coverage(spin.overturning_moment())
    );
    println!(
        "  lift force (Moore 1972, own drag):      {}",
        coverage(spin.lift_force())
    );
    println!(
        "  spin damping (SPIN-73):                 {}",
        coverage(spin.spin_damping())
    );
    println!(
        "  Magnus force (SPIN-73):                 {}",
        coverage(spin.magnus_force())
    );
    println!(
        "  Magnus moment, small yaw (SPIN-73):     {}",
        coverage(spin.magnus_moment())
    );
    println!(
        "  pitch damping (SPIN-73):                {}",
        coverage(spin.pitch_damping())
    );

    println!("\nStill lacking for a spin-dependent trajectory model:");
    println!("  lift force and overturning moment above Mach 1.18: neither estimator gives them");
    println!("  pitch damping from Mach 1.1 to 2.5: not provided by SPIN-73 for a boattailed body");
    println!(
        "  yaw drag:                               {}",
        coverage(spin.yaw_drag())
    );
    println!(
        "  yaw term of the overturning moment:     {}",
        coverage(spin.overturning_moment_yaw_term())
    );
    println!(
        "  pitch damping force:                    {}",
        coverage(spin.pitch_damping_force())
    );
    println!(
        "So these estimates cover a flight that stays below Mach 1.18 in the modified\n\
         point-mass model, as rough values; a flight that starts faster needs measured\n\
         lift and overturning moment tables above that."
    );
    println!("\nResults are approximate simulations; verify before any real-world use.");
    Ok(())
}
