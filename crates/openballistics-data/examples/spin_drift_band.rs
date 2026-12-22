// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The spin drift of a bullet as a band, not a single number: a Monte
//! Carlo analysis and an error budget with uncertain aerodynamic
//! coefficient tables.
//!
//! The bullet is the 168 Grain Sierra International of R. L. McCoy, *The
//! Aerodynamic Characteristics of 7.62mm Match Bullets*, BRL Memorandum
//! Report BRL-MR-3733 (1988), with the modified point-mass model and the
//! Lieske–Reiter yaw of repose. Where each input comes from:
//!
//! - mass properties, overturning moment and lift force coefficients: the
//!   report's measurements (`openballistics-data`). Their uncertainty here
//!   is the scatter of the measured nodes, from the pooled scatter of the
//!   repeat shots, which rests on very few rounds: the program prints its
//!   degrees of freedom.
//! - spin damping, Magnus force and Magnus moment coefficients: SPIN-73
//!   estimates (R. H. Whyte, Picatinny Arsenal Technical Report 4588,
//!   1973) for an ILLUSTRATIVE geometry, not the measured shape of this
//!   bullet (the report's dimensions are not part of the data). The
//!   uncertainty of the Magnus moment is the SPIN-73 report's probable
//!   error, a statistic of that report's fit to its data (59 to 72 data
//!   points, by its Table 1); the report's sample cases are projectiles
//!   of 20 mm to 175 mm, much larger than a rifle bullet. The normal
//!   distribution is this library's assumption.
//! - the uncertainties of the spin damping and Magnus force coefficients
//!   are THIS EXAMPLE'S OWN ASSUMPTIONS: no source gives a figure.
//! - the drag is the G7 function with a form factor of 1, an illustrative
//!   choice and not a measurement of this bullet. It is not varied here.
//!
//! The band is the spread of the model's output under these stated
//! uncertainties. It contains no error of the model itself.
//!
//! The analysis is run twice: with the SPIN-73 error of the Magnus moment
//! fully correlated across Mach number (the estimate is too high or too
//! low everywhere together) and independent at each of the report's Mach
//! numbers. The report does not say which is right.
//!
//! Run with `cargo run -p openballistics-data --example spin_drift_band`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Geometry, estimate_coefficients, magnus_moment_uncertainty,
};
use openballistics::stability::{CoefficientKind, Twist};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, FailedSamples, Input, MachCorrelation,
    Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Length, Velocity};
use openballistics_data::{Coefficient, ReferenceProjectile};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

fn main() -> Result<(), openballistics_data::Error> {
    let bullet = ReferenceProjectile::Sierra168International;
    println!("{}", bullet.name());
    println!("{}", bullet.source().citation());

    // Measured: mass properties and the tables of C_Ma and C_La, for a
    // 12 inch twist.
    let twist = Twist::right_hand(Length::from_inches(12.0))?;
    let spin = bullet.spin_properties(twist)?;
    let physical = bullet.physical_characteristics();

    // Estimated: C_lp, C_Npa and C_Mpa by SPIN-73 for an illustrative
    // 7.62 mm boattailed geometry (total length 4.2, nose 2.3, centre of
    // gravity 2.6 calibres from the nose, boattail 0.6 calibre), over the
    // Mach numbers 0.8 to 2.5 where the report states a probable error of
    // the Magnus moment.
    let geometry =
        Spin73Geometry::new(physical.reference_diameter(), 4.2, 2.3, 2.6)?.with_boattail(0.6)?;
    let estimate = estimate_coefficients(&geometry);
    let table = |coefficient| {
        estimate.coefficient_table_between(coefficient, 0.8, 2.5, Interpolation::Linear)
    };
    let spin = spin
        .with_spin_damping(table(Spin73Coefficient::SpinDamping)?)
        .with_magnus_force(table(Spin73Coefficient::MagnusForce)?)
        .with_magnus_moment(table(Spin73Coefficient::MagnusMoment)?);

    // Illustrative: G7 drag with a form factor of 1.
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        physical.mass(),
        physical.reference_diameter(),
        1.0,
    )?
    .with_spin(spin);
    // Mach 2.06 at the muzzle and above Mach 0.8 at the target: inside
    // every table. A table is never extrapolated.
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2300.0),
    )
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let distance = Length::from_meters(500.0);
    let target = Target::new(
        distance,
        TargetShape::Circle {
            radius: Length::from_meters(5.0),
        },
    );

    // The scatter of repeat shots about the means of their nodes.
    let moment_scatter = bullet.repeat_shot_scatter(Coefficient::OverturningMoment)?;
    let lift_scatter = bullet.repeat_shot_scatter(Coefficient::LiftForce)?;
    println!("\nPooled scatter of repeat shots (one round, one standard deviation):");
    println!(
        "  C_Ma {:.3} with {} degrees of freedom",
        moment_scatter.standard_deviation(),
        moment_scatter.degrees_of_freedom()
    );
    println!(
        "  C_La {:.3} with {} degrees of freedom",
        lift_scatter.standard_deviation(),
        lift_scatter.degrees_of_freedom()
    );
    println!("  (with so few degrees of freedom the true scatter is poorly known)");

    // This example's own assumptions, where no source gives a figure.
    let spin_damping_relative = 0.10;
    let magnus_force_relative = 0.25;
    println!("\nAssumed by this example, not taken from any source:");
    println!(
        "  C_lp   {:.0} % (one standard deviation, the whole curve together)",
        100.0 * spin_damping_relative
    );
    println!(
        "  C_Npa  {:.0} % (one standard deviation, the whole curve together)",
        100.0 * magnus_force_relative
    );

    let names = [
        "C_Ma node scatter (measured nodes)",
        "C_La node scatter (measured nodes)",
        "C_Mpa SPIN-73 probable error",
        "C_lp (this example's assumption)",
        "C_Npa (this example's assumption)",
    ];
    for (label, across_mach) in [
        ("fully correlated across Mach number", MachCorrelation::Full),
        (
            "independent at each Mach number of the report",
            MachCorrelation::Independent,
        ),
    ] {
        let terms = CoefficientUncertainties::new()
            .with(
                CoefficientKind::OverturningMoment,
                bullet.node_scatter_uncertainty(
                    Coefficient::OverturningMoment,
                    moment_scatter.standard_deviation(),
                )?,
            )
            .with(
                CoefficientKind::LiftForce,
                bullet.node_scatter_uncertainty(
                    Coefficient::LiftForce,
                    lift_scatter.standard_deviation(),
                )?,
            )
            .with(
                CoefficientKind::MagnusMoment,
                magnus_moment_uncertainty(across_mach)?,
            )
            .with(
                CoefficientKind::SpinDamping,
                CoefficientUncertainty::relative(spin_damping_relative),
            )
            .with(
                CoefficientKind::MagnusForce,
                CoefficientUncertainty::relative(magnus_force_relative),
            );
        let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
            .with_coefficient_uncertainties(terms)
            .with_failed_samples(FailedSamples::Count);

        println!("\nMagnus moment error {label}");
        let nominal = analysis.nominal_impact()?;
        println!(
            "  spin drift at {:.0} m with the tables as given: {:.2} cm",
            distance.meters(),
            100.0 * nominal.windage.meters()
        );
        let mut rng = ChaCha20Rng::seed_from_u64(2024);
        let result = analysis.monte_carlo(2000, &mut || rng.next_u64())?;
        let cm = |quantile: f64| -> Result<f64, openballistics::Error> {
            Ok(100.0 * result.percentile(quantile)?.windage.meters())
        };
        println!(
            "  5 %, 50 %, 95 % of {} samples: {:.2}, {:.2}, {:.2} cm",
            result.samples,
            cm(0.05)?,
            cm(0.5)?,
            cm(0.95)?
        );
        // The modified point-mass model rejects a sample whose gyroscopic
        // stability factor is 1 or less, so such samples are among the
        // rejected ones and the gyroscopic count of the flags is zero by
        // construction: it is not printed. No pitch damping table is
        // given here, so the dynamic criterion cannot be formed: it is
        // reported as not evaluated, which is not the same as none flagged.
        let count = |flagged: Option<usize>| {
            flagged.map_or_else(|| "not evaluated".to_string(), |n| n.to_string())
        };
        println!(
            "  samples the model rejected, gyroscopically unstable ones included: {}",
            result.failures.len()
        );
        println!(
            "  dynamic stability criterion of the linear theory, samples flagged: {}",
            count(result.dynamically_unstable_samples)
        );
        let budget = analysis.error_budget()?;
        println!("  share of the linearised variance of the drift:");
        // Largest share of the drift first (the budget itself is ordered
        // by height and windage together).
        let mut rows: Vec<_> = budget.contributions.iter().collect();
        rows.sort_by(|a, b| {
            b.windage_variance
                .square_meters()
                .total_cmp(&a.windage_variance.square_meters())
        });
        for row in rows {
            let Input::CoefficientTerm { term, .. } = row.input else {
                continue;
            };
            let share =
                row.windage_variance.square_meters() / budget.windage_variance.square_meters();
            println!(
                "    {:>5.1} %  {}",
                100.0 * share,
                names.get(term).copied().unwrap_or("")
            );
        }
    }
    println!("\nResults are approximate simulations; verify before any real-world use.");
    Ok(())
}
