// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Borrowing the measured lift force and overturning moment coefficients
//! of a reference projectile for a bullet that has none of its own, and
//! what the result says about where its numbers came from.
//!
//! This is a named approximation. The borrowed coefficients are those of
//! another projectile; that the two are similar enough is the caller's
//! claim, which nothing here verifies.
//!
//! EVERY INPUT DESCRIBING THE BULLET BELOW IS ILLUSTRATIVE. It is a
//! made-up .308 inch boattailed match bullet, not a measurement of any
//! real one:
//!
//! - its dimensions, centre of gravity, mass and moments of inertia;
//! - its drag: the G7 function with a form factor of 1;
//! - the twist, the muzzle velocity and the distance.
//!
//! Where the coefficients come from:
//!
//! - overturning moment and lift force: borrowed from the 168 Grain Sierra
//!   International of R. L. McCoy, *The Aerodynamic Characteristics of
//!   7.62mm Match Bullets*, BRL Memorandum Report BRL-MR-3733 (1988), the
//!   overturning moment transferred to this bullet's centre of gravity.
//!   The reference is chosen by this example after printing the
//!   differences from each 7.62 mm reference: the library does not choose.
//! - spin damping, Magnus force and Magnus moment: SPIN-73 estimates
//!   (R. H. Whyte, Picatinny Arsenal Technical Report 4588, 1973) for the
//!   bullet's own illustrative geometry.
//!
//! The uncertainties: the scatter of the reference's nodes is the pooled
//! scatter of its repeat shots; the SPIN-73 probable error of the Magnus
//! moment is that report's. THE OTHERS ARE THIS EXAMPLE'S OWN ASSUMPTIONS,
//! printed as such: the uncertainty of the centre of gravity, the
//! allowance for the difference of the two shapes (the library has no
//! default for it and no number that would justify one), and those of the
//! spin damping and Magnus force.
//!
//! The band is the spread of the model's output under these stated
//! uncertainties. It contains no error of the model itself.
//!
//! Run with
//! `cargo run -p openballistics-data --example borrowed_coefficients`.

use openballistics::atmosphere::{Atmosphere, StandardAtmosphere};
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Geometry, estimate_coefficients, magnus_moment_uncertainty,
};
use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
use openballistics::stability::{CoefficientKind, CoefficientOrigins, SpinProperties, Twist};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::uncertainty::{
    CoefficientUncertainty, FailedSamples, Input, MachCorrelation, Target, TargetShape,
    UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Length, Mass, MomentOfInertia, Velocity};
use openballistics_data::{BorrowWarning, Coefficient, OwnProjectile, ReferenceProjectile};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// The names of the coefficients of a record, or "none".
fn names(kinds: impl Iterator<Item = CoefficientKind>) -> String {
    let names: Vec<String> = kinds.map(|kind| format!("{kind:?}")).collect();
    if names.is_empty() {
        "none".to_string()
    } else {
        names.join(", ")
    }
}

fn print_origins(origins: CoefficientOrigins) {
    println!("    borrowed:  {}", names(origins.borrowed()));
    println!("    estimated: {}", names(origins.estimated()));
}

fn describe(warning: &BorrowWarning) -> String {
    match *warning {
        BorrowWarning::TotalLengthDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "total length differs by {difference:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::NoseLengthDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "nose length differs by {difference:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::BoattailLengthDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "boattail length differs by {difference:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::BoattailAngleDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "boattail angle differs by {:+.1} degrees; the comparison spans {:.1}",
            difference.degrees(),
            study_span.degrees()
        ),
        BorrowWarning::MeplatDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "meplat diameter differs by {difference:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::OgiveRadiusDifferenceOutsideStudy {
            difference,
            study_span,
        } => format!(
            "ogive radius differs by {difference:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::CenterOfGravityShiftOutsideStudy { shift, study_span } => format!(
            "centre of gravity shifted by {shift:+.2} calibres; the comparison spans {study_span:.2}"
        ),
        BorrowWarning::DifferentDiameter { ratio } => {
            format!("diameter is {ratio:.3} times the reference's; no correction is made")
        }
        BorrowWarning::BoattailShapeNotComparable => {
            "the boattail angles cannot be compared".to_string()
        }
        BorrowWarning::ReferenceNodesNotReducedToZeroYaw => {
            "the reference's nodes are range values at yaw, not reduced to zero yaw".to_string()
        }
        BorrowWarning::SingleRoundNodes { coefficient, count } => {
            format!("{count} of the {coefficient:?} nodes are single rounds")
        }
        BorrowWarning::LargestNodeGap {
            coefficient,
            from,
            to,
        } => format!(
            "{coefficient:?}: a straight line spans Mach {from:.3} to {to:.3} between measured nodes"
        ),
        _ => format!("{warning:?}"),
    }
}

fn main() -> Result<(), openballistics_data::Error> {
    // ILLUSTRATIVE bullet: .308 inch, 4.00 calibres long, a 2.25 calibre
    // secant ogive nose (headshape R_T/R 0.95) with a 0.22 calibre meplat,
    // a 0.55 calibre boattail to a base of 0.78 calibre, and the centre of
    // gravity 1.60 calibres from the base.
    let diameter = Length::from_inches(0.308);
    let geometry =
        ProjectileGeometry::new(diameter, 4.00, 2.25, 0.95, BoundaryLayer::LaminarTurbulent)?
            .with_meplat_diameter(0.22)?
            .with_boattail(0.55, 0.78)?;
    let own = OwnProjectile::new(geometry, Length::from_meters(1.60 * diameter.meters()))?;
    println!("Illustrative .308 inch bullet (not a real one):");
    println!(
        "  total {:.2}, nose {:.2}, ogive radius {:.2}, meplat {:.2}, boattail {:.2} calibres at {:.1} degrees",
        geometry.total_length(),
        geometry.nose_length(),
        own.ogive_radius_calibers().unwrap_or(f64::NAN),
        geometry.meplat_diameter(),
        geometry.boattail_length(),
        geometry.boattail_angle().map_or(f64::NAN, |a| a.degrees()),
    );
    println!(
        "  centre of gravity {:.2} calibres from the nose tip",
        own.center_of_gravity_from_nose_calibers()
    );

    // The differences from each 7.62 mm reference, as data. Nothing is
    // refused and nothing is ranked: the caller looks and chooses.
    println!("\nDifferences, this bullet minus the reference (calibres; angle in degrees):");
    println!(
        "  {:<32} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6}  outside the comparison",
        "reference", "total", "nose", "ogive", "meplat", "bt", "angle", "cg"
    );
    for reference in [
        ReferenceProjectile::M118Match,
        ReferenceProjectile::Sierra190Matchking,
        ReferenceProjectile::Sierra168International,
    ] {
        let borrowed = reference.borrow_for(&own)?;
        let d = borrowed.differences();
        println!(
            "  {:<32} {:>+6.2} {:>+6.2} {:>+6.2} {:>+6.2} {:>+6.2} {:>+6.1} {:>+6.2}  {}",
            reference.name(),
            d.total_length_calibers(),
            d.nose_length_calibers(),
            d.ogive_radius_calibers().unwrap_or(f64::NAN),
            d.meplat_diameter_calibers().unwrap_or(f64::NAN),
            d.boattail_length_calibers(),
            d.boattail_angle().map_or(f64::NAN, |a| a.degrees()),
            d.center_of_gravity_shift().calibers(),
            if borrowed.within_study_span() {
                "no"
            } else {
                "yes"
            },
        );
    }

    // This example's choice: the 168 Grain Sierra International, the
    // closest in total length and nose length.
    let reference = ReferenceProjectile::Sierra168International;
    let borrowed = reference.borrow_for(&own)?;
    println!("\nBorrowing from: {}", reference.name());
    println!("  {}", reference.source().citation());
    println!(
        "  shift of the centre of gravity: {:+.3} calibres (positive toward the tail)",
        borrowed.shift().calibers()
    );
    let (low, high) = borrowed.mach_range();
    let sound = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))?
        .speed_of_sound
        .meters_per_second();
    println!(
        "  the borrowed tables exist from Mach {low:.3} to {high:.4} ({:.0} to {:.0} m/s at sea level, 15 degrees C); nothing outside",
        (low * sound).ceil(),
        (high * sound).floor()
    );
    println!("  what the library says about them:");
    for warning in borrowed.warnings() {
        println!("    - {}", describe(warning));
    }
    println!(
        "  every difference inside the spans of the comparison: {} (says nothing about accuracy)",
        borrowed.within_study_span()
    );
    println!("  Mach     C_Ma reference  C_Ma transferred  C_La");
    let measured = reference.coefficient_table(Coefficient::OverturningMoment)?;
    for mach in [0.8, 1.2, 1.6, 2.0, 2.2] {
        println!(
            "  {mach:.1}      {:.3}           {:.3}             {:.3}",
            measured.coefficient(mach)?,
            borrowed.overturning_moment_table().coefficient(mach)?,
            borrowed.lift_force_table().coefficient(mach)?,
        );
    }

    // ILLUSTRATIVE mass properties (175 grains; moments of inertia of the
    // order of those measured for 7.62 mm match bullets) and twist.
    let twist = Twist::right_hand(Length::from_inches(12.0))?;
    let spin = SpinProperties::new(
        Mass::from_grains(175.0),
        diameter,
        MomentOfInertia::from_gram_square_centimeters(0.72),
        MomentOfInertia::from_gram_square_centimeters(7.2),
        twist,
    )?;
    let spin = borrowed.apply_to(spin);

    // Estimated for this bullet's own geometry by SPIN-73, over the Mach
    // numbers 0.8 to 2.5 where the report states a probable error of the
    // Magnus moment.
    let spin73 = Spin73Geometry::new(
        diameter,
        geometry.total_length(),
        geometry.nose_length(),
        own.center_of_gravity_from_nose_calibers(),
    )?
    .with_boattail(geometry.boattail_length())?
    .with_meplat_diameter(geometry.meplat_diameter())?;
    let estimate = estimate_coefficients(&spin73);
    let table = |coefficient| {
        estimate.coefficient_table_between(coefficient, 0.8, 2.5, Interpolation::Linear)
    };
    let spin = spin
        .with_spin_damping(table(Spin73Coefficient::SpinDamping)?)
        .with_magnus_force(table(Spin73Coefficient::MagnusForce)?)
        .with_magnus_moment(table(Spin73Coefficient::MagnusMoment)?);

    // ILLUSTRATIVE drag: G7 with a form factor of 1.
    let projectile =
        Projectile::from_mass_and_diameter(G7Drag::new(), Mass::from_grains(175.0), diameter, 1.0)?
            .with_spin(spin);
    // ILLUSTRATIVE muzzle velocity, chosen inside the borrowed tables:
    // 2300 ft/s is Mach 2.06 at sea level, below the top of the borrowed
    // range (Mach 2.2105), and the bullet is still above Mach 0.8 at the
    // target. A faster load would leave the tables, and the model would
    // return an error instead of extrapolating.
    let muzzle_velocity = Velocity::from_feet_per_second(2300.0);
    let shot = Shot::new(projectile, StandardAtmosphere::new(), muzzle_velocity).with_model(
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        },
    );
    println!(
        "\nMuzzle velocity {:.0} m/s, Mach {:.2}: inside the borrowed range.",
        muzzle_velocity.meters_per_second(),
        muzzle_velocity.meters_per_second() / sound
    );

    // Every trajectory point says which coefficients were not the
    // caller's own measurements.
    let distance = Length::from_meters(500.0);
    let rows = shot.trajectory(&[Length::from_meters(250.0), distance])?;
    println!("\nTrajectory (modified point-mass model):");
    for row in &rows {
        println!(
            "  {:>4.0} m: Mach {:.2}, spin drift {:.2} cm",
            row.range.meters(),
            row.mach,
            100.0 * row.windage.meters()
        );
        print_origins(row.coefficient_origins);
    }

    // The scatter of the reference's repeat shots.
    let moment_scatter = reference.repeat_shot_scatter(Coefficient::OverturningMoment)?;
    let lift_scatter = reference.repeat_shot_scatter(Coefficient::LiftForce)?;
    println!(
        "\nPooled scatter of the reference's repeat shots (one round, one standard deviation):"
    );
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

    // This example's own assumptions.
    let shift_standard_deviation = 0.03;
    let moment_similarity = 0.05;
    let lift_similarity = 0.10;
    let spin_damping_relative = 0.10;
    let magnus_force_relative = 0.25;
    println!("\nAssumed by this example, not taken from any source (one standard deviation):");
    println!("  shift of the centre of gravity  {shift_standard_deviation:.2} calibre");
    println!(
        "  difference of the two shapes    {:.0} % of C_Ma and {:.0} % of C_La, each whole curve together",
        100.0 * moment_similarity,
        100.0 * lift_similarity
    );
    println!(
        "  C_lp {:.0} %, C_Npa {:.0} %, each whole curve together",
        100.0 * spin_damping_relative,
        100.0 * magnus_force_relative
    );

    // The terms, in order: the scatter of the C_Ma nodes; one term for
    // each C_La node of the reference (which also moves the transferred
    // C_Ma); then the terms added here.
    let lift_nodes = reference.nodes(Coefficient::LiftForce)?.len();
    let terms = borrowed
        .node_scatter_uncertainties(
            lift_scatter.standard_deviation(),
            moment_scatter.standard_deviation(),
        )?
        .with(
            CoefficientKind::OverturningMoment,
            borrowed.shift_uncertainty(shift_standard_deviation)?,
        )
        .with(
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(moment_similarity),
        )
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(lift_similarity),
        )
        .with(
            CoefficientKind::MagnusMoment,
            magnus_moment_uncertainty(MachCorrelation::Full)?,
        )
        .with(
            CoefficientKind::SpinDamping,
            CoefficientUncertainty::relative(spin_damping_relative),
        )
        .with(
            CoefficientKind::MagnusForce,
            CoefficientUncertainty::relative(magnus_force_relative),
        );
    let labels = [
        "C_Ma node scatter of the reference",
        "C_La node scatter of the reference (with its part in C_Ma)",
        "shift of the centre of gravity (this example's assumption)",
        "C_Ma difference of the shapes (this example's assumption)",
        "C_La difference of the shapes (this example's assumption)",
        "C_Mpa SPIN-73 probable error",
        "C_lp (this example's assumption)",
        "C_Npa (this example's assumption)",
    ];
    // The group of a term: 0, then 1 for every lift force node, then one
    // each.
    let group = |term: usize| match term {
        0 => 0,
        t if t <= lift_nodes => 1,
        t => t - lift_nodes + 1,
    };

    let target = Target::new(
        distance,
        TargetShape::Circle {
            radius: Length::from_meters(5.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_failed_samples(FailedSamples::Count);
    let nominal = analysis.nominal_impact()?;
    println!(
        "\nSpin drift at {:.0} m with the tables as given: {:.2} cm",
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
    println!("  samples the model rejected: {}", result.failures.len());
    println!("  the Monte Carlo result carries the same record:");
    print_origins(result.coefficient_origins);

    let budget = analysis.error_budget()?;
    println!("  share of the linearised variance of the drift:");
    let mut shares = vec![0.0; labels.len()];
    for row in &budget.contributions {
        if let Input::CoefficientTerm { term, .. } = row.input {
            if let Some(share) = shares.get_mut(group(term)) {
                *share +=
                    row.windage_variance.square_meters() / budget.windage_variance.square_meters();
            }
        }
    }
    let mut rows: Vec<(f64, &str)> = shares.into_iter().zip(labels).collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (share, label) in rows {
        println!("    {:>5.1} %  {label}", 100.0 * share);
    }
    println!("  the error budget carries the same record:");
    print_origins(budget.coefficient_origins);

    println!(
        "\nThe borrowed coefficients are another projectile's. This is a named approximation,"
    );
    println!(
        "not a measurement of this bullet. Results are approximate simulations; verify before"
    );
    println!("any real-world use.");
    Ok(())
}
