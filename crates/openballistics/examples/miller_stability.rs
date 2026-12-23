// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Estimates the gyroscopic stability factor at the muzzle, and the twist
//! for a chosen stability factor, with Don Miller's empirical twist rule
//! (D. Miller, "A New Rule for Estimating Rifling Twist", *Precision
//! Shooting*, March 2005; "How Good Are Simple Rules For Estimating
//! Rifling Twist", *Precision Shooting*, June 2009) and its form for
//! plastic-tipped bullets (M. W. Courtney and D. G. Miller, "A Stability
//! Formula for Plastic-Tipped Bullets", arXiv:1410.5340, arXiv:1410.5737).
//!
//! The rule is an empirical fit, not a physical model. Its author's test
//! gives the twist with a standard deviation of 2.8 % over 40 measured
//! cases (about double on the stability factor), for bullets 3.14 to 5.48
//! calibres long at 1120 to 3696 ft/s; outside those cases the estimate
//! is still given, with a flag, as the last part of this example shows.
//! It gives the value at the muzzle only. Where the overturning moment
//! coefficient of a projectile is known, the stability factor that a
//! trajectory reports is the physical result and the one to use.
//!
//! The first bullet has the mass, diameter and length that the 2005
//! article gives for its first worked case (168 gr, 0.308 in, 3.98
//! calibres) and the second the lengths that Courtney and Miller give for
//! a 53 gr bullet (0.829 in, of which 0.688 in metal; its diameter is
//! taken as 0.224 in). The third is made up. The twists, velocities and
//! air densities are illustrative.
//!
//! Run with `cargo run --example miller_stability`.

use openballistics::Error;
use openballistics::empirical::{MillerEstimate, MillerStability};
use openballistics::stability::Twist;
use openballistics::units::{Density, Length, Mass, Velocity};

fn flags(estimate: &MillerEstimate) -> String {
    let mut notes = Vec::new();
    if estimate.plastic_tip_form() {
        notes.push("plastic-tip form");
    }
    if estimate.length_outside_tested_range() {
        notes.push("length outside the tested cases");
    }
    if estimate.velocity_outside_tested_range() {
        notes.push("velocity outside the tested cases");
    }
    if notes.is_empty() {
        String::new()
    } else {
        format!("  [{}]", notes.join("; "))
    }
}

fn show(label: &str, rule: &MillerStability) -> Result<(), Error> {
    let estimate = rule.stability_factor()?;
    println!("{label:<52} {:>5.2}{}", estimate.value(), flags(&estimate));
    Ok(())
}

fn main() -> Result<(), Error> {
    let twist = Twist::right_hand(Length::from_inches(12.0))?;

    println!("Estimated stability factor at the muzzle (Miller's rule)");
    println!();
    println!("168 gr, 0.308 in, 3.98 calibres, 12 in twist");
    let d = 0.308;
    let match_bullet = MillerStability::new(
        Mass::from_grains(168.0),
        Length::from_inches(d),
        Length::from_inches(3.98 * d),
        twist,
    )?;
    show(
        "  reference conditions (2800 ft/s, 0.075126 lb/ft3)",
        &match_bullet,
    )?;
    let slower = match_bullet.with_muzzle_velocity(Velocity::from_feet_per_second(2600.0))?;
    show("  2600 ft/s", &slower)?;
    // Cold, dense air lowers the stability factor in proportion.
    let cold = slower.with_air_density(Density::from_kilograms_per_cubic_meter(1.40))?;
    show("  2600 ft/s, air of 1.40 kg/m3", &cold)?;
    // Thin air at altitude raises it.
    let high = slower.with_air_density(Density::from_kilograms_per_cubic_meter(0.95))?;
    show("  2600 ft/s, air of 0.95 kg/m3", &high)?;

    println!();
    println!("  twist estimated for a stability factor, at 2600 ft/s:");
    for wanted in [1.3, 1.5, 2.0] {
        let estimate = slower.twist_for(wanted)?;
        println!(
            "    {wanted:.1}: one turn in {:>5.2} in",
            estimate.twist().length().inches()
        );
    }

    println!();
    println!("53 gr, 0.224 in, 0.829 in long with a plastic tip, 12 in twist, 3200 ft/s");
    let tipped_as_solid = MillerStability::new(
        Mass::from_grains(53.0),
        Length::from_inches(0.224),
        Length::from_inches(0.829),
        twist,
    )?
    .with_muzzle_velocity(Velocity::from_feet_per_second(3200.0))?;
    show("  original form (tip counted as metal)", &tipped_as_solid)?;
    let tipped = tipped_as_solid.with_metal_length(Length::from_inches(0.688))?;
    show("  metal length 0.688 in", &tipped)?;

    println!();
    println!("A made-up 180 gr, 0.264 in bullet 6 calibres long, 7 in twist, 2900 ft/s");
    let long = MillerStability::new(
        Mass::from_grains(180.0),
        Length::from_inches(0.264),
        Length::from_inches(6.0 * 0.264),
        Twist::right_hand(Length::from_inches(7.0))?,
    )?
    .with_muzzle_velocity(Velocity::from_feet_per_second(2900.0))?;
    show("  longer than any bullet of the rule's test", &long)?;
    let subsonic = long.with_muzzle_velocity(Velocity::from_feet_per_second(1050.0))?;
    show(
        "  at 1050 ft/s (the value for 1120 ft/s is used)",
        &subsonic,
    )?;

    println!();
    println!("These are estimates of an empirical rule. Verify before any real-world use.");
    Ok(())
}
