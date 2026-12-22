// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! The data used with the `openballistics` library: launch gyroscopic
//! stability against the statements of a report, and what a trajectory
//! model needs from the caller.

use openballistics::atmosphere::{Atmosphere, StandardAtmosphere};
use openballistics::drag::G7Drag;
use openballistics::stability::{
    AerodynamicCoefficients, CoefficientTable, SpinProperties, Twist, linear_stability,
};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::units::{Length, Velocity};
use openballistics_data::{Coefficient, Error, ReferenceProjectile};

use ReferenceProjectile::{ApiM8, ApitM20LiveTracer, BallM33, Sierra168International};

/// S_g of the linear theory for spin properties, a C_Mα and a speed, in
/// sea-level standard air, at the spin of the twist. The other
/// coefficients do not enter S_g = P²/(4M); they are set to the printed
/// values of a round near the launch Mach number (BRL-MR-3810 Table 2,
/// round 18924) only because the function wants a complete set.
fn launch_gyroscopic_stability(
    spin: &SpinProperties,
    overturning_moment: f64,
    speed: Velocity,
) -> f64 {
    let air = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap();
    let coefficients = AerodynamicCoefficients::default()
        .with_drag(0.2971)
        .with_lift_force(2.41)
        .with_overturning_moment(overturning_moment)
        .with_pitch_damping(-6.4)
        .with_magnus_moment(0.15);
    linear_stability(
        spin,
        &coefficients,
        air.density,
        speed,
        spin.twist().spin_rate(speed),
    )
    .unwrap()
    .gyroscopic_stability
}

/// BRL-MR-3810, p. 4: launch gyroscopic stability factors for a barrel of
/// 15 inch twist, a muzzle velocity of 2950 feet per second and the
/// sea-level ICAO standard atmosphere: Ball M33 1.8, API M8 1.9.
///
/// By hand, for the M33 (Table 1: d = 12.95 mm, I_x = 7.85 and
/// I_y = 74.5 g·cm²): the twist is 381/12.95 = 29.4208 calibres per turn,
/// p d/V = 2π/29.4208 = 0.213562 and P = (7.85/74.5) × 0.213562 =
/// 0.0225028. With ρ = 1.2250 kg/m³,
/// M = ρ π d⁵ C_Mα/(8 I_y) = 2.35173e-5 C_Mα. The launch Mach number is
/// 899.16/340.294 = 2.6423, between the nodes (2.5795, 3.04) and
/// (2.653, 3.01), where the table gives C_Mα = 3.01437; so
/// M = 7.08898e-5 and S_g = P²/(4M) = 5.06376e-4/2.835592e-4 = 1.7858,
/// which the report prints as 1.8.
///
/// For the M8 (I_x = 7.84, I_y = 73.9 g·cm²) the launch Mach number is
/// just above the highest node (Mach 2.6398, C_Mα = 2.866, five rounds),
/// so the table is not evaluated there; at that node P = 0.0226566,
/// M = 2.37083e-5 × 2.866 = 6.79479e-5 and S_g = 1.8887, printed 1.9.
#[test]
fn launch_gyroscopic_stability_matches_the_report() {
    let twist = Twist::right_hand(Length::from_inches(15.0)).unwrap();
    let speed = Velocity::from_feet_per_second(2950.0);
    let air = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap();
    let launch_mach = speed.meters_per_second() / air.speed_of_sound.meters_per_second();
    assert!((launch_mach - 2.6423).abs() < 1e-4);

    let spin = BallM33.spin_properties(twist).unwrap();
    let moment = spin
        .overturning_moment()
        .unwrap()
        .coefficient(launch_mach)
        .unwrap();
    assert!((moment - 3.01437).abs() < 1e-5);
    let stability = launch_gyroscopic_stability(&spin, moment, speed);
    assert!((stability - 1.7858).abs() < 1e-4, "M33 {stability}");
    // To the printed decimal.
    assert_eq!((stability * 10.0).round() / 10.0, 1.8);

    let spin = ApiM8.spin_properties(twist).unwrap();
    let table = spin.overturning_moment().unwrap();
    // The launch Mach number is above the highest node: no value there.
    assert!(matches!(
        table.coefficient(launch_mach),
        Err(openballistics::Error::MachOutOfRange { .. })
    ));
    let (_, top) = table.mach_range();
    assert!((top - 2.6398).abs() < 1e-12);
    let moment = table.coefficient(top).unwrap();
    assert!((moment - 2.866).abs() < 1e-12);
    let stability = launch_gyroscopic_stability(&spin, moment, speed);
    assert!((stability - 1.8887).abs() < 1e-4, "M8 {stability}");
    assert_eq!((stability * 10.0).round() / 10.0, 1.9);
}

/// The spin properties carry the measured mass properties and exactly
/// two tables.
#[test]
fn spin_properties_hold_the_two_supported_tables_only() {
    let twist = Twist::right_hand(Length::from_inches(12.0)).unwrap();
    for projectile in ReferenceProjectile::all() {
        let physical = projectile.physical_characteristics();
        let bare = physical.spin_properties(twist).unwrap();
        assert_eq!(bare.mass(), physical.mass());
        assert_eq!(bare.diameter(), physical.reference_diameter());
        assert_eq!(
            bare.axial_moment_of_inertia(),
            physical.axial_moment_of_inertia()
        );
        assert_eq!(
            bare.transverse_moment_of_inertia(),
            physical.transverse_moment_of_inertia()
        );
        assert!(bare.overturning_moment().is_none() && bare.lift_force().is_none());
        if *projectile == ApitM20LiveTracer {
            assert!(matches!(
                projectile.spin_properties(twist),
                Err(Error::NotAvailable { .. })
            ));
            continue;
        }
        let spin = projectile.spin_properties(twist).unwrap();
        assert_eq!(spin.mass(), physical.mass());
        assert_eq!(spin.twist(), twist);
        assert_eq!(
            spin.overturning_moment(),
            Some(
                &projectile
                    .coefficient_table(Coefficient::OverturningMoment)
                    .unwrap()
            )
        );
        assert_eq!(
            spin.lift_force(),
            Some(
                &projectile
                    .coefficient_table(Coefficient::LiftForce)
                    .unwrap()
            )
        );
        assert!(spin.spin_damping().is_none());
        assert!(spin.pitch_damping().is_none());
        assert!(spin.magnus_moment().is_none());
        assert!(spin.magnus_force().is_none());
        assert!(spin.yaw_drag().is_none());
        assert!(spin.overturning_moment_yaw_term().is_none());
        assert!(spin.yaw_dependent_magnus_moment().is_none());
        assert!(spin.pitch_damping_force().is_none());
    }
}

/// An invalid twist is the library's error, passed on.
#[test]
fn library_errors_are_passed_on() {
    let error = Twist::right_hand(Length::from_inches(0.0)).unwrap_err();
    let wrapped = Error::from(error.clone());
    assert_eq!(wrapped, Error::Core(error.clone()));
    assert_eq!(wrapped.to_string(), error.to_string());
    #[cfg(feature = "std")]
    {
        use std::error::Error as _;
        assert!(wrapped.source().is_some());
    }
}

fn shot(
    spin: SpinProperties,
    physical: &openballistics_data::PhysicalCharacteristics,
    feet_per_second: f64,
) -> Shot<G7Drag, StandardAtmosphere> {
    // The drag model is the caller's: the reports give no zero-yaw drag
    // table. The G7 function with a form factor of 1 stands in for one
    // here; the test is about which data the model asks for.
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        physical.mass(),
        physical.reference_diameter(),
        1.0,
    )
    .unwrap()
    .with_spin(spin);
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(feet_per_second),
    )
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::Classical,
    })
}

/// No trajectory model runs on the report data alone: the modified
/// point-mass model asks for the spin damping coefficient. With a C_lp
/// table and a drag model from the caller, the classical yaw of repose
/// runs while the Mach number stays within the nodes (0.753 to 2.2105 for
/// the two tables of the 168 Grain Sierra International) and stops with
/// an error where it leaves them.
#[test]
fn the_modified_point_mass_model_needs_the_callers_spin_damping_and_drag() {
    let bullet = Sierra168International;
    let physical = bullet.physical_characteristics();
    let twist = Twist::right_hand(Length::from_inches(12.0)).unwrap();
    let spin = bullet.spin_properties(twist).unwrap();
    let ranges = [Length::from_meters(100.0), Length::from_meters(300.0)];

    // Mach 2.06 at the muzzle (2300 ft/s).
    let alone = shot(spin.clone(), &physical, 2300.0).trajectory(&ranges);
    assert!(
        matches!(
            alone,
            Err(openballistics::Error::MissingProjectileData { data }) if data.contains("spin damping")
        ),
        "{alone:?}"
    );

    // A spin damping table of the caller's own (a constant, for the test).
    let spin_damping = CoefficientTable::new(&[(0.0, -0.01), (3.0, -0.01)]).unwrap();
    let complete = spin.with_spin_damping(spin_damping);
    let points = shot(complete.clone(), &physical, 2300.0)
        .trajectory(&ranges)
        .unwrap();
    assert_eq!(points.len(), 2);
    let (low, high) = (0.753, 2.2105);
    for point in &points {
        assert!(point.mach > low && point.mach < high);
        // A right-hand twist drifts to the right.
        assert!(point.windage.meters() > 0.0);
        assert!(point.gyroscopic_stability.unwrap() > 1.0);
    }

    // Launched above the highest node (2570 ft/s is Mach 2.30).
    let above = shot(complete.clone(), &physical, 2570.0).trajectory(&ranges);
    assert!(
        matches!(above, Err(openballistics::Error::MachOutOfRange { .. })),
        "{above:?}"
    );
    // Flown until the Mach number falls below the lowest node.
    let far = [Length::from_meters(1500.0)];
    let below = shot(complete, &physical, 2300.0)
        .with_elevation(openballistics::units::Angle::from_degrees(3.0))
        .trajectory(&far);
    assert!(
        matches!(below, Err(openballistics::Error::MachOutOfRange { .. })),
        "{below:?}"
    );
}
