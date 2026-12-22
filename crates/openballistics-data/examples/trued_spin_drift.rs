// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Truing the spin drift of a bullet whose lift force and overturning
//! moment coefficients are borrowed: fitting one correction of their
//! ratio to observed windages, and what such observations can and cannot
//! determine.
//!
//! Windage determines one number only: a factor on (I_x p / (m d)) ·
//! C_La / C_Ma along the flight. It cannot tell an error of the lift force
//! coefficient from one of the overturning moment coefficient, of the
//! centre of gravity, of the axial moment of inertia, of the twist or of
//! the spin damping. This example puts the correction on the lift force
//! table; that is its choice, not something the fit finds. The twist, the
//! moments of inertia, the spin damping, the Magnus coefficients, the cant
//! and the drag are taken as given, and their errors go into the fitted
//! number.
//!
//! EVERY INPUT BELOW IS ILLUSTRATIVE. The bullet is the made-up .308 inch
//! boattailed match bullet of the `borrowed_coefficients` example (its
//! dimensions, mass properties, G7 drag with a form factor of 1, twist and
//! muzzle velocity are not measurements of any real bullet), with:
//!
//! - overturning moment and lift force borrowed from the 168 Grain Sierra
//!   International of R. L. McCoy, *The Aerodynamic Characteristics of
//!   7.62mm Match Bullets*, BRL Memorandum Report BRL-MR-3733 (1988);
//! - spin damping, Magnus force and Magnus moment estimated by SPIN-73
//!   (R. H. Whyte, Picatinny Arsenal Technical Report 4588, 1973);
//! - the site (latitude 45 degrees, firing north) and the elevation.
//!
//! THE "OBSERVED" WINDAGES ARE SYNTHETIC. No rifle was fired. They are the
//! model's own windages for a stated "true" bullet whose lift force
//! coefficient is 15 % above the borrowed table, with a stated zero offset
//! and crosswinds, plus errors of a stated size from a small deterministic
//! generator (written out below so that the TypeScript version of this
//! example uses the same numbers). The example therefore shows what the
//! fit does with data of a given quality. It shows nothing about the
//! accuracy of the model or of the borrowed coefficients.
//!
//! The precision assumed for the fit that succeeds (windages good to
//! 10 mm at every range, the mean crosswind of each string known to
//! 0.1 m/s, nine strings in independent wind) is optimistic. The example
//! first shows one string of more ordinary quality, which is refused.
//!
//! Run with
//! `cargo run -p openballistics-data --example trued_spin_drift`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::effects::EarthRotation;
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Geometry, estimate_coefficients,
};
use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
use openballistics::stability::{
    CoefficientKind, CoefficientOrigins, CoefficientTable, SpinProperties, Twist,
};
use openballistics::trajectory::{Model, Projectile, Shot, Wind, YawOfRepose, ZeroOffset};
use openballistics::truing::{
    Configuration, ExpectedPrecision, LiftMomentCorrection, Observation, ParameterStandardError,
    Truing,
};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, FailedSamples, Target, TargetShape,
    UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Angle, Length, Mass, MomentOfInertia, Velocity};
use openballistics_data::{Coefficient, OwnProjectile, ReferenceProjectile};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

type Error = openballistics_data::Error;
type BulletShot = Shot<G7Drag, StandardAtmosphere>;

/// The distances of the observations, m.
const DISTANCES: [f64; 8] = [100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0];

/// The deterministic generator of the synthetic errors: a linear
/// congruential generator on 32 bits, and an approximately normal deviate
/// as the sum of twelve of its uniform numbers minus six (mean 0, standard
/// deviation 1). It is here only so that the Rust and the TypeScript
/// version of this example print the same numbers.
struct Errors(u32);

impl Errors {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(self.0) / 4_294_967_296.0
    }

    fn normal(&mut self) -> f64 {
        let mut sum = 0.0;
        for _ in 0..12 {
            sum += self.uniform();
        }
        sum - 6.0
    }
}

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
    println!("    fitted:    {}", names(origins.fitted()));
}

fn meters(values: &[f64]) -> Vec<Length> {
    values.iter().map(|&x| Length::from_meters(x)).collect()
}

fn mps(value: f64) -> Velocity {
    Velocity::from_meters_per_second(value)
}

/// A uniform crosswind, m/s.
fn crosswind(speed: f64) -> Wind {
    Wind::new(mps(0.0), mps(0.0), mps(speed))
}

/// The shot of this example with the given spin properties: ILLUSTRATIVE
/// drag (G7, form factor 1), muzzle velocity (2300 ft/s, inside the
/// borrowed tables), elevation (8 mrad) and site.
fn shot_with(spin: SpinProperties) -> Result<BulletShot, Error> {
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        Mass::from_grains(175.0),
        Length::from_inches(0.308),
        1.0,
    )?
    .with_spin(spin);
    Ok(Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2300.0),
    )
    .with_elevation(Angle::from_milliradians(8.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    })
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(45.0),
        Angle::from_degrees(0.0),
    )?))
}

/// The windage of a shot at a distance, m.
fn windage_at<W: openballistics::trajectory::WindModel>(
    shot: &Shot<G7Drag, StandardAtmosphere, W>,
    distance: f64,
) -> Result<f64, Error> {
    let rows = shot.trajectory(&[Length::from_meters(distance)])?;
    Ok(rows.first().map_or(f64::NAN, |row| row.windage.meters()))
}

/// Synthetic observations of one string: the windages of `truth` in a
/// crosswind, each with an error of the standard deviation `sigma` (m).
fn observe(
    truth: &BulletShot,
    wind: f64,
    sigma: f64,
    errors: &mut Errors,
) -> Result<Vec<Observation>, Error> {
    let rows = truth
        .clone()
        .with_wind(crosswind(wind))
        .trajectory(&meters(&DISTANCES))?;
    Ok(rows
        .iter()
        .map(|row| {
            Observation::windage(
                row.range,
                Length::from_meters(row.windage.meters() + sigma * errors.normal()),
                Length::from_meters(sigma),
            )
        })
        .collect())
}

/// Prints the standard errors that a design can give.
fn print_precision(precision: &ExpectedPrecision) {
    for error in precision.standard_errors() {
        match error {
            ParameterStandardError::LiftForceScale(e) => {
                println!("    factor on C_La       {:.1} % of itself", 100.0 * e);
            }
            ParameterStandardError::WindageOffset(e) => {
                println!("    windage zero offset  {:.3} mrad", e.milliradians());
            }
            _ => {}
        }
    }
}

/// The 5 %, 50 % and 95 % points of the windage at 800 m, mm, of a shot
/// with uncertain coefficient tables.
fn band(shot: &BulletShot, terms: CoefficientUncertainties) -> Result<[f64; 3], Error> {
    let target = Target::new(
        Length::from_meters(800.0),
        TargetShape::Circle {
            radius: Length::from_meters(5.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_failed_samples(FailedSamples::Count);
    let mut rng = ChaCha20Rng::seed_from_u64(2024);
    let result = analysis.monte_carlo(2000, &mut || rng.next_u64())?;
    let mm = |q: f64| -> Result<f64, openballistics::Error> {
        Ok(1000.0 * result.percentile(q)?.windage.meters())
    };
    Ok([mm(0.05)?, mm(0.5)?, mm(0.95)?])
}

fn main() -> Result<(), Error> {
    // ILLUSTRATIVE bullet, as in the `borrowed_coefficients` example.
    let diameter = Length::from_inches(0.308);
    let geometry =
        ProjectileGeometry::new(diameter, 4.00, 2.25, 0.95, BoundaryLayer::LaminarTurbulent)?
            .with_meplat_diameter(0.22)?
            .with_boattail(0.55, 0.78)?;
    let own = OwnProjectile::new(geometry, Length::from_meters(1.60 * diameter.meters()))?;
    let reference = ReferenceProjectile::Sierra168International;
    let borrowed = reference.borrow_for(&own)?;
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
    let spin = borrowed
        .apply_to(SpinProperties::new(
            Mass::from_grains(175.0),
            diameter,
            MomentOfInertia::from_gram_square_centimeters(0.72),
            MomentOfInertia::from_gram_square_centimeters(7.2),
            Twist::right_hand(Length::from_inches(12.0))?,
        )?)
        .with_spin_damping(table(Spin73Coefficient::SpinDamping)?)
        .with_magnus_force(table(Spin73Coefficient::MagnusForce)?)
        .with_magnus_moment(table(Spin73Coefficient::MagnusMoment)?);
    let shot = shot_with(spin.clone())?;
    println!("Illustrative .308 inch bullet (not a real one), coefficients borrowed from:");
    println!("  {}", reference.name());
    println!("  the tables as given:");
    print_origins(shot.coefficient_origins());

    // What the windage of this shot is made of, at 800 m.
    let no_rotation = {
        let projectile = shot.projectile().clone();
        Shot::new(
            projectile,
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2300.0),
        )
        .with_elevation(Angle::from_milliradians(8.0))
        .with_model(Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        })
    };
    let drift = windage_at(&no_rotation, 800.0)?;
    let wind_effect = windage_at(&no_rotation.clone().with_wind(crosswind(1.0)), 800.0)? - drift;
    let coriolis = windage_at(&shot, 800.0)? - drift;
    // The elevation that puts the bullet on the line of sight at 800 m,
    // and the same sight setting with the rifle canted by one degree.
    let zero = no_rotation.zero(Length::from_meters(800.0), ZeroOffset::default())?;
    let dialled = no_rotation
        .clone()
        .with_elevation(zero.elevation)
        .with_windage(zero.windage);
    let canted = dialled.clone().with_cant(Angle::from_degrees(1.0));
    let cant_effect = windage_at(&canted, 800.0)? - windage_at(&dialled, 800.0)?;
    println!("\nThe windage of this shot at 800 m, with the tables as given:");
    println!(
        "  spin drift in still air, without earth rotation   {:>6.1} mm",
        1000.0 * drift
    );
    println!(
        "  a uniform crosswind of 1 m/s adds                 {:>6.1} mm",
        1000.0 * wind_effect
    );
    println!(
        "    so the whole spin drift equals a crosswind of   {:>6.2} m/s",
        drift / wind_effect
    );
    println!(
        "  earth rotation (latitude 45 degrees, north) adds  {:>6.1} mm, {:.0} % of the spin drift",
        1000.0 * coriolis,
        100.0 * coriolis / drift
    );
    println!(
        "  one degree of cant, sights set for 800 m, moves it {:>5.1} mm",
        1000.0 * cant_effect.abs()
    );

    // What the windage cannot see: a factor common to both tables. With
    // the classical yaw of repose the two enter through their ratio alone.
    // With the other two forms the Magnus terms, which are divided by the
    // overturning moment, make a difference of second order.
    let common = 1.10;
    let scaled = |table: &CoefficientTable| -> Result<CoefficientTable, Error> {
        let points: Vec<(f64, f64)> = table.points().map(|(m, c)| (m, common * c)).collect();
        Ok(CoefficientTable::with_interpolation(
            &points,
            table.interpolation(),
        )?)
    };
    let both = spin
        .clone()
        .with_lift_force(scaled(borrowed.lift_force_table())?)
        .with_overturning_moment(scaled(borrowed.overturning_moment_table())?);
    let still = |properties: &SpinProperties, yaw_of_repose| -> Result<_, Error> {
        Ok(Shot::new(
            Projectile::from_mass_and_diameter(
                G7Drag::new(),
                Mass::from_grains(175.0),
                Length::from_inches(0.308),
                1.0,
            )?
            .with_spin(properties.clone()),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2300.0),
        )
        .with_elevation(Angle::from_milliradians(8.0))
        .with_model(Model::ModifiedPointMass { yaw_of_repose }))
    };
    println!(
        "
A factor of {common:.2} on both C_La and C_Ma changes the spin drift, in parts in 10^4,"
    );
    println!("at 100 m and at 800 m (the windage determines their ratio, not this):");
    for (name, yaw_of_repose) in [
        ("Lieske-Reiter yaw of repose", YawOfRepose::LieskeReiter),
        ("Bradley                    ", YawOfRepose::Bradley),
        ("classical                  ", YawOfRepose::Classical),
    ] {
        let (before, after) = (still(&spin, yaw_of_repose)?, still(&both, yaw_of_repose)?);
        let mut parts = Vec::new();
        for distance in [100.0, 800.0] {
            let change =
                1e4 * (windage_at(&after, distance)? / windage_at(&before, distance)? - 1.0);
            parts.push(if change.abs() < 0.005 {
                " 0.00".to_string()
            } else {
                format!(
                    "{}{:.2}",
                    if change < 0.0 { "-" } else { "+" },
                    change.abs()
                )
            });
        }
        println!("  {name}  {}", parts.join("  "));
    }

    // What eight windages could say about the factor, before any data.
    let correction =
        || Truing::new().with_lift_moment_correction(LiftMomentCorrection::LiftForceScale);
    let design = |sigma: f64| -> Vec<Observation> {
        DISTANCES
            .iter()
            .map(|&x| {
                Observation::windage(
                    Length::from_meters(x),
                    Length::from_meters(0.0),
                    Length::from_meters(sigma),
                )
            })
            .collect()
    };
    let twenty = design(0.020);
    let one_string = [Configuration::new(&shot, &twenty)];
    println!(
        "\nExpected precision of one string of eight windages, 100 to 800 m, each good to 20 mm"
    );
    println!("(computed before any observation; the standard error of the factor on C_La):");
    let exact = correction().expected_precision(&one_string)?;
    let with_offset = correction()
        .with_windage_offset(true)
        .expected_precision(&one_string)?;
    let with_wind = correction()
        .with_crosswind_uncertainty(0, mps(0.2))
        .expected_precision(&one_string)?;
    let with_both = correction()
        .with_windage_offset(true)
        .with_crosswind_uncertainty(0, mps(0.2))
        .expected_precision(&one_string)?;
    let percent = |p: &ExpectedPrecision| 100.0 * p.lift_moment_correction().unwrap_or(f64::NAN);
    println!(
        "  crosswind exactly known, zero exactly known       {:>5.1} %",
        percent(&exact)
    );
    println!(
        "  crosswind exactly known, zero offset fitted       {:>5.1} %",
        percent(&with_offset)
    );
    println!(
        "  crosswind known to 0.2 m/s, zero exactly known    {:>5.1} %",
        percent(&with_wind)
    );
    println!(
        "  crosswind known to 0.2 m/s, zero offset fitted    {:>5.1} %",
        percent(&with_both)
    );
    // The wind's share hardly depends on the number of ranges: one
    // windage at 800 m alone, with the same wind.
    let last = [Observation::windage(
        Length::from_meters(800.0),
        Length::from_meters(0.0),
        Length::from_meters(0.020),
    )];
    let single = correction()
        .with_crosswind_uncertainty(0, mps(0.2))
        .expected_precision(&[Configuration::new(&shot, &last)])?;
    println!(
        "  the windage at 800 m alone, crosswind to 0.2 m/s  {:>5.1} %",
        percent(&single)
    );

    // The synthetic truth: C_La 15 % above the borrowed table, the sights
    // off by 0.05 mrad.
    let true_factor = 1.15;
    let true_offset = Angle::from_milliradians(0.05);
    let lift = borrowed.lift_force_table();
    let points: Vec<(f64, f64)> = lift.points().map(|(m, c)| (m, true_factor * c)).collect();
    let true_lift = CoefficientTable::with_interpolation(&points, lift.interpolation())?;
    let truth = shot_with(spin.clone().with_lift_force(true_lift))?.with_windage(true_offset);
    println!("\nSYNTHETIC truth behind the \"observations\" (no rifle was fired):");
    println!(
        "  C_La {true_factor:.2} times the borrowed table, zero offset {:.3} mrad",
        true_offset.milliradians()
    );

    // One string of ordinary quality: refused.
    let mut errors = Errors(12_345);
    let field = observe(&truth, 0.2 * errors.normal(), 0.020, &mut errors)?;
    let refused = correction()
        .with_windage_offset(true)
        .with_crosswind_uncertainty(0, mps(0.2))
        .fit(&[Configuration::new(&shot, &field)]);
    println!("\nOne string, windages good to 20 mm, crosswind known to 0.2 m/s:");
    match refused {
        Ok(fit) => println!(
            "  fitted (not expected): {:?}",
            fit.lift_force_scale().map(|k| k.value)
        ),
        Err(error) => println!("  refused: {error}"),
    }

    // Nine strings in independent wind, of optimistic quality.
    let strings = 9;
    let sigma = 0.010;
    let wind_sigma = 0.1;
    let mut observations = Vec::new();
    for _ in 0..strings {
        let wind = wind_sigma * errors.normal();
        observations.push(observe(&truth, wind, sigma, &mut errors)?);
    }
    let configurations: Vec<Configuration<'_, _, _, _>> = observations
        .iter()
        .map(|string| Configuration::new(&shot, string))
        .collect();
    let mut truing = correction().with_windage_offset(true);
    for string in 0..strings {
        truing = truing.with_crosswind_uncertainty(string, mps(wind_sigma));
    }
    println!(
        "\nNine strings in independent wind, windages good to 10 mm, each crosswind known to 0.1 m/s"
    );
    println!("(optimistic). Expected precision:");
    print_precision(&truing.expected_precision(&configurations)?);
    let fit = truing.fit(&configurations)?;
    println!("  The fit ({} % intervals):", 100.0 * fit.confidence_level);
    if let Some(k) = fit.lift_force_scale() {
        println!(
            "    factor on C_La       {:.3} +/- {:.3}  [{:.3}, {:.3}]",
            k.value, k.standard_error, k.lower, k.upper
        );
    }
    if let Some(offset) = fit.windage_offset() {
        println!(
            "    windage zero offset  {:.3} +/- {:.3} mrad  [{:.3}, {:.3}]",
            offset.value.milliradians(),
            offset.standard_error.milliradians(),
            offset.lower.milliradians(),
            offset.upper.milliradians()
        );
    }
    println!(
        "    chi-squared {:.1} with {} degrees of freedom",
        fit.chi_squared, fit.degrees_of_freedom
    );
    println!("  The factor is one on the ratio C_La / C_Ma. That it is the lift force table which");
    println!("  was in error is this example's choice of a carrier, not a finding of the fit.");

    // The corrected projectile.
    let corrected = shot_with(fit.corrected_spin_properties(&spin)?)?;
    println!("  the corrected tables:");
    print_origins(corrected.coefficient_origins());

    // The band of the windage at 800 m, before and after. THIS EXAMPLE'S
    // OWN ASSUMPTIONS for how well the borrowed tables fit this bullet:
    // 10 % of C_La and 5 % of C_Ma, each whole curve together.
    let lift_similarity = 0.10;
    let moment_similarity = 0.05;
    let scatter = |coefficient| -> Result<f64, Error> {
        Ok(reference
            .repeat_shot_scatter(coefficient)?
            .standard_deviation())
    };
    let node_scatter = || {
        borrowed.node_scatter_uncertainties(
            scatter(Coefficient::LiftForce)?,
            scatter(Coefficient::OverturningMoment)?,
        )
    };
    let before = node_scatter()?
        .with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(lift_similarity),
        )
        .with(
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(moment_similarity),
        );
    // After the fit, the uncertainty of the ratio is the fit's, on the
    // carrier. An error common to both tables does not move the drift and
    // was not determined: it stays, as one term shared by the two.
    let mut after = node_scatter()?.with_shared(&[
        (
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(moment_similarity),
        ),
        (
            CoefficientKind::OverturningMoment,
            CoefficientUncertainty::relative(moment_similarity),
        ),
    ]);
    for term in fit.coefficient_uncertainties()?.terms() {
        after = after.with_shared(term.members());
    }
    let [b5, b50, b95] = band(&shot, before)?;
    let [a5, a50, a95] = band(&corrected, after)?;
    println!(
        "\nWindage at 800 m in still air (spin drift and earth rotation), 5 %, 50 %, 95 % of 2000"
    );
    println!("samples, with the scatter of the reference's nodes and:");
    println!(
        "  before, this example's assumed 10 % of C_La and 5 % of C_Ma:  {b5:.0}, {b50:.0}, {b95:.0} mm"
    );
    println!(
        "  after, the fit's uncertainty of the factor:                   {a5:.0}, {a50:.0}, {a95:.0} mm"
    );
    println!(
        "  (the synthetic truth: {:.0} mm)",
        1000.0 * windage_at(&truth.clone().with_windage(Angle::from_radians(0.0)), 800.0)?
    );
    println!(
        "The band after the fit is conditional on the twist, the moments of inertia, the spin"
    );
    println!(
        "damping, the Magnus coefficients, the cant and the drag being exact: their errors are"
    );
    println!("inside the fitted factor. Nothing is extended beyond the Mach range of the tables.");
    println!(
        "\nThe coefficients are another projectile's, corrected by one fitted number. Results are"
    );
    println!("approximate simulations; verify before any real-world use.");
    Ok(())
}
