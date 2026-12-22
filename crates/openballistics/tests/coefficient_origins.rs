// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the record of where a coefficient table comes from: the
//! caller's own numbers, an estimation method of this library, or another
//! projectile; and of that record in the rows of a trajectory and in the
//! results of an uncertainty analysis.
//!
//! The expected values are statements of what was done to each table in
//! the test itself. The numbers of the projectiles are illustrative; only
//! the marks are under test.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{ConstantDrag, Interpolation};
use openballistics::stability::{
    CoefficientKind, CoefficientOrigin, CoefficientOrigins, CoefficientTable, SpinProperties,
    Twist, YawCoefficientTable,
};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, YawOfRepose,
};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, Target, TargetShape, UncertainInputs,
    UncertaintyAnalysis,
};
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Length, Mass, MomentOfInertia, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

const LINEAR: Interpolation = Interpolation::Linear;

/// Muzzle velocity (m/s).
const V: f64 = 800.0;

fn linear(points: &[(f64, f64)]) -> CoefficientTable {
    CoefficientTable::with_interpolation(points, LINEAR).unwrap()
}

fn points(table: &CoefficientTable) -> Vec<(f64, f64)> {
    table.points().collect()
}

fn moment() -> CoefficientTable {
    linear(&[(0.5, 3.0), (1.0, 3.5), (1.5, 2.75), (2.5, 2.25)])
}

fn closed_form_spin(lift: CoefficientTable, overturning: CoefficientTable) -> SpinProperties {
    SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(linear(&[(0.0, 0.0), (5.0, 0.0)]))
    .with_lift_force(lift)
    .with_overturning_moment(overturning)
}

fn closed_form_shot(spin: SpinProperties, model: Model) -> Shot<ConstantDrag, StandardAtmosphere> {
    Shot::new(
        Projectile::new(
            ConstantDrag::new(0.0).unwrap(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                .unwrap(),
        )
        .with_spin(spin),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(V),
    )
    .with_model(model)
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    ))
}

const CLASSICAL: Model = Model::ModifiedPointMass {
    yaw_of_repose: YawOfRepose::Classical,
};

fn borrowed(name: &str) -> CoefficientOrigin {
    CoefficientOrigin::Borrowed {
        reference: name.to_owned(),
    }
}

#[test]
fn a_table_built_from_points_is_given_and_marking_changes_only_the_mark() {
    let table = moment();
    assert_eq!(*table.origin(), CoefficientOrigin::Given);
    assert_eq!(CoefficientOrigin::default(), CoefficientOrigin::Given);
    let marked = table.clone().marked_borrowed("Reference A");
    assert_eq!(*marked.origin(), borrowed("Reference A"));
    assert_eq!(points(&marked), points(&table));
    assert_eq!(marked.interpolation(), table.interpolation());
    assert_eq!(marked.mach_range(), table.mach_range());
    // The origin is part of the table: two tables of the same points and
    // different origins are not equal.
    assert_ne!(marked, table);
    assert_eq!(marked.clone(), marked);
    // A second mark replaces the first.
    assert_eq!(
        *marked.clone().marked_borrowed("Reference B").origin(),
        borrowed("Reference B")
    );
    // A table built again from the points holds the caller's numbers.
    let rebuilt = CoefficientTable::with_interpolation(&points(&marked), LINEAR).unwrap();
    assert_eq!(*rebuilt.origin(), CoefficientOrigin::Given);
    assert_eq!(rebuilt, table);
}

fn spin_with(tables: &[(CoefficientKind, CoefficientTable)]) -> SpinProperties {
    let mut spin = SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_247),
        MomentOfInertia::from_pound_square_inches(0.001_838),
        Twist::right_hand(Length::from_inches(12.0)).unwrap(),
    )
    .unwrap();
    for (kind, table) in tables {
        let table = table.clone();
        spin = match kind {
            CoefficientKind::SpinDamping => spin.with_spin_damping(table),
            CoefficientKind::OverturningMoment => spin.with_overturning_moment(table),
            CoefficientKind::LiftForce => spin.with_lift_force(table),
            CoefficientKind::PitchDamping => spin.with_pitch_damping(table),
            CoefficientKind::MagnusMoment => spin.with_magnus_moment(table),
            CoefficientKind::MagnusForce => spin.with_magnus_force(table),
            CoefficientKind::YawDrag => spin.with_yaw_drag(table),
            CoefficientKind::OverturningMomentYawTerm => {
                spin.with_overturning_moment_yaw_term(table)
            }
            CoefficientKind::PitchDampingForce => spin.with_pitch_damping_force(table),
            _ => unreachable!("a coefficient this test does not know"),
        };
    }
    spin
}

#[test]
fn spin_properties_report_the_origin_of_each_table() {
    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    let spin = spin_with(&[
        (CoefficientKind::SpinDamping, constant(0.0)),
        (
            CoefficientKind::LiftForce,
            constant(2.0).marked_borrowed("Reference A"),
        ),
        (
            CoefficientKind::OverturningMoment,
            constant(3.0).marked_borrowed("Reference A"),
        ),
    ]);
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::SpinDamping),
        Some(&CoefficientOrigin::Given)
    );
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::LiftForce),
        Some(&borrowed("Reference A"))
    );
    assert_eq!(spin.coefficient_origin(CoefficientKind::MagnusForce), None);
    let origins = spin.coefficient_origins();
    assert_eq!(
        origins.borrowed().collect::<Vec<_>>(),
        [
            CoefficientKind::OverturningMoment,
            CoefficientKind::LiftForce
        ]
    );
    assert_eq!(origins.estimated().count(), 0);
    assert!(origins.is_borrowed(CoefficientKind::LiftForce));
    assert!(!origins.is_borrowed(CoefficientKind::SpinDamping));
    assert!(!origins.is_estimated(CoefficientKind::LiftForce));
    assert!(!origins.is_all_given());
    // Replacing a table replaces its mark.
    let replaced = spin.clone().with_lift_force(constant(2.0));
    assert_eq!(
        replaced
            .coefficient_origins()
            .borrowed()
            .collect::<Vec<_>>(),
        [CoefficientKind::OverturningMoment]
    );
    // Nothing marked: all given, as is the default.
    let plain = spin_with(&[(CoefficientKind::LiftForce, constant(2.0))]);
    assert!(plain.coefficient_origins().is_all_given());
    assert_eq!(plain.coefficient_origins(), CoefficientOrigins::default());
    // A yaw-dependent Magnus moment table is the caller's own; alone, it
    // is what the Magnus moment's origin refers to.
    let deg = Angle::from_degrees;
    let yaw_table = YawCoefficientTable::new(&[
        (0.0, [(deg(0.0), -0.5), (deg(5.0), 0.1)]),
        (5.0, [(deg(0.0), -0.3), (deg(5.0), 0.1)]),
    ])
    .unwrap();
    assert_eq!(*yaw_table.origin(), CoefficientOrigin::Given);
    let with_yaw = plain.with_yaw_dependent_magnus_moment(yaw_table);
    assert_eq!(
        with_yaw.coefficient_origin(CoefficientKind::MagnusMoment),
        Some(&CoefficientOrigin::Given)
    );
}

/// The tables of the two estimators are marked as estimates, by their
/// table builders and through `apply_to`, and mix with given and borrowed
/// tables on one projectile. (Geometry and mass properties illustrative;
/// only the marks are under test.)
#[test]
fn estimator_tables_are_marked_estimated() {
    use openballistics::drag::G7Drag;
    use openballistics::estimation::moore72::{self, Moore72Coefficient, Moore72Geometry};
    use openballistics::estimation::spin73::{self, Spin73Coefficient, Spin73Geometry};
    use openballistics::estimation::{Curvature, Profile};
    use openballistics::stability::EstimationMethod;

    let spin73_origin = CoefficientOrigin::Estimated {
        method: EstimationMethod::Spin73,
    };
    let moore72_origin = CoefficientOrigin::Estimated {
        method: EstimationMethod::Moore72,
    };
    // The diameter of `spin_with`.
    let d = Length::from_inches(0.308);
    let spin73_geometry = Spin73Geometry::new(d, 4.19, 2.16, 2.39)
        .unwrap()
        .with_boattail(0.74)
        .unwrap()
        .with_meplat_diameter(0.18)
        .unwrap();
    let spin73_estimate = spin73::estimate_coefficients(&spin73_geometry);
    for coefficient in [
        Spin73Coefficient::SpinDamping,
        Spin73Coefficient::MagnusForce,
        Spin73Coefficient::MagnusMoment,
    ] {
        let table = spin73_estimate
            .coefficient_table(coefficient, LINEAR)
            .unwrap();
        assert_eq!(*table.origin(), spin73_origin);
        // The same points given by hand are the caller's own, and so not
        // the same table.
        let by_hand = CoefficientTable::with_interpolation(&points(&table), LINEAR).unwrap();
        assert_eq!(*by_hand.origin(), CoefficientOrigin::Given);
        assert_ne!(by_hand, table);
    }
    let between = spin73_estimate
        .coefficient_table_between(Spin73Coefficient::PitchDamping, 0.01, 1.05, LINEAR)
        .unwrap();
    assert_eq!(*between.origin(), spin73_origin);

    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    // A given yaw drag, SPIN-73 spin damping and Magnus force, a borrowed
    // pitch damping force (marked by hand).
    let spin = spin_with(&[
        (CoefficientKind::YawDrag, constant(4.0)),
        (
            CoefficientKind::PitchDampingForce,
            constant(0.0).marked_borrowed("Reference A"),
        ),
    ]);
    let spin = spin73_estimate
        .apply_to(
            spin,
            &[
                Spin73Coefficient::SpinDamping,
                Spin73Coefficient::MagnusForce,
            ],
            LINEAR,
        )
        .unwrap();
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::SpinDamping),
        Some(&spin73_origin)
    );
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::YawDrag),
        Some(&CoefficientOrigin::Given)
    );

    let profile = Profile::builder(0.0 * d, 0.09 * d)
        .arc_to(2.16 * d, 0.5 * d, 7.0 * d, Curvature::Convex)
        .line_to(3.45 * d, 0.5 * d)
        .line_to(4.19 * d, 0.3762 * d)
        .build()
        .unwrap();
    let moore72_geometry = Moore72Geometry::from_profile(&profile, 2.39 * d).unwrap();
    let moore72_estimate = moore72::estimate_coefficients(&moore72_geometry);
    assert_eq!(
        *moore72_estimate
            .overturning_moment_table(LINEAR)
            .unwrap()
            .origin(),
        moore72_origin
    );
    let projectile = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22)).unwrap(),
    )
    .with_spin(spin);
    assert_eq!(
        *moore72_estimate
            .lift_force_table(&projectile, None, LINEAR)
            .unwrap()
            .origin(),
        moore72_origin
    );
    let projectile = moore72_estimate
        .apply_to(
            projectile,
            &[
                Moore72Coefficient::LiftForce,
                Moore72Coefficient::OverturningMoment,
            ],
            None,
            LINEAR,
        )
        .unwrap();
    let spin = projectile.spin().unwrap();
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::LiftForce),
        Some(&moore72_origin)
    );
    assert_eq!(
        spin.coefficient_origin(CoefficientKind::OverturningMoment),
        Some(&moore72_origin)
    );
    let origins = spin.coefficient_origins();
    assert_eq!(
        origins.estimated().collect::<Vec<_>>(),
        [
            CoefficientKind::SpinDamping,
            CoefficientKind::OverturningMoment,
            CoefficientKind::LiftForce,
            CoefficientKind::MagnusForce,
        ]
    );
    assert_eq!(
        origins.borrowed().collect::<Vec<_>>(),
        [CoefficientKind::PitchDampingForce]
    );
    assert!(!origins.is_estimated(CoefficientKind::YawDrag));
    assert!(!origins.is_borrowed(CoefficientKind::YawDrag));
    // The shot and its rows carry the same record (point-mass model: the
    // Moore tables end at Mach 1.18, and the record does not depend on
    // what the model reads).
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(V),
    );
    assert_eq!(shot.coefficient_origins(), origins);
    let rows = shot
        .trajectory(&[Length::from_meters(0.0), Length::from_meters(100.0)])
        .unwrap();
    for row in rows {
        assert_eq!(row.coefficient_origins, origins);
    }
}

/// Every row of a trajectory, a Monte Carlo result and an error budget
/// carry the origins of the projectile's tables, with every model; a
/// projectile whose tables are the caller's own carries none.
#[test]
fn rows_and_analyses_carry_the_origins() {
    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    let marked = closed_form_spin(
        constant(2.0).marked_borrowed("Reference A"),
        constant(3.0).marked_borrowed("Reference A"),
    );
    let plain = closed_form_spin(constant(2.0), constant(3.0));
    let ranges = [
        Length::from_meters(0.0),
        Length::from_meters(50.0),
        Length::from_meters(100.0),
    ];
    let expected = [
        CoefficientKind::OverturningMoment,
        CoefficientKind::LiftForce,
    ];
    // The point-mass model does not read the two tables; the record lists
    // them all the same.
    for model in [Model::PointMass, CLASSICAL] {
        let shot = closed_form_shot(marked.clone(), model);
        assert_eq!(
            shot.coefficient_origins().borrowed().collect::<Vec<_>>(),
            expected
        );
        let rows = shot.trajectory(&ranges).unwrap();
        assert_eq!(rows.len(), 3);
        for row in &rows {
            assert_eq!(row.coefficient_origins, shot.coefficient_origins());
            assert_eq!(
                row.coefficient_origins.borrowed().collect::<Vec<_>>(),
                expected
            );
            assert_eq!(row.coefficient_origins.estimated().count(), 0);
        }
        let unmarked = closed_form_shot(plain.clone(), model);
        assert!(unmarked.coefficient_origins().is_all_given());
        let plain_rows = unmarked.trajectory(&ranges).unwrap();
        for (row, plain_row) in rows.iter().zip(&plain_rows) {
            assert!(plain_row.coefficient_origins.is_all_given());
            // The mark changes no number: the rows differ in it alone.
            let mut same = *plain_row;
            same.coefficient_origins = row.coefficient_origins;
            assert_eq!(same, *row);
        }
    }
    // A projectile without spin properties.
    let bare = Shot::new(
        Projectile::new(
            ConstantDrag::new(0.0).unwrap(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                .unwrap(),
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(V),
    );
    assert!(bare.coefficient_origins().is_all_given());
    assert!(
        bare.trajectory(&ranges).unwrap()[1]
            .coefficient_origins
            .is_all_given()
    );

    // Analyses: the samples perturb the values of the borrowed table, and
    // the result still says that it is borrowed.
    let shot = closed_form_shot(marked, CLASSICAL);
    let target = Target::new(
        Length::from_meters(100.0),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    );
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::LiftForce,
        CoefficientUncertainty::relative(0.05),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let mut generator = ChaCha20Rng::seed_from_u64(7);
    let result = analysis
        .monte_carlo(16, &mut || generator.next_u64())
        .unwrap();
    assert_eq!(
        result.coefficient_origins.borrowed().collect::<Vec<_>>(),
        expected
    );
    // The samples did differ (the perturbation was applied).
    assert!(result.covariance[1][1].square_meters() > 0.0);
    let budget = analysis.error_budget().unwrap();
    assert_eq!(budget.coefficient_origins, shot.coefficient_origins());
}

#[cfg(feature = "six-dof")]
#[test]
fn six_degree_of_freedom_rows_carry_the_origins() {
    use openballistics::trajectory::SixDofLaunch;
    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    let spin = spin_with(&[
        (CoefficientKind::SpinDamping, constant(-0.01)),
        (
            CoefficientKind::LiftForce,
            constant(2.0).marked_borrowed("Reference A"),
        ),
        (
            CoefficientKind::OverturningMoment,
            constant(3.0).marked_borrowed("Reference A"),
        ),
        (CoefficientKind::PitchDamping, constant(-8.0)),
        (CoefficientKind::MagnusMoment, constant(0.0)),
        (CoefficientKind::MagnusForce, constant(0.0)),
        (CoefficientKind::YawDrag, constant(0.0)),
        (CoefficientKind::OverturningMomentYawTerm, constant(0.0)),
        (CoefficientKind::PitchDampingForce, constant(0.0)),
    ]);
    let shot = Shot::new(
        Projectile::new(
            ConstantDrag::new(0.3).unwrap(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                .unwrap(),
        )
        .with_spin(spin),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(V),
    )
    .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()));
    let rows = shot
        .trajectory(&[Length::from_meters(0.0), Length::from_meters(20.0)])
        .unwrap();
    for row in rows {
        assert!(row.angle_of_attack.is_some());
        assert_eq!(
            row.coefficient_origins.borrowed().collect::<Vec<_>>(),
            [
                CoefficientKind::OverturningMoment,
                CoefficientKind::LiftForce
            ]
        );
    }
}

#[cfg(feature = "serde")]
mod serialization {
    use super::*;
    use openballistics::stability::EstimationMethod;
    use openballistics::trajectory::TrajectoryPoint;
    use openballistics::uncertainty::{ErrorBudget, MonteCarloResult};

    #[test]
    fn a_table_keeps_its_origin_through_serialization() {
        let given = moment();
        let marked = moment().marked_borrowed("Reference A");
        for table in [&given, &marked] {
            let json = serde_json::to_string(table).unwrap();
            let back: CoefficientTable = serde_json::from_str(&json).unwrap();
            assert_eq!(&back, table);
            assert_eq!(back.origin(), table.origin());
        }
        let value = serde_json::to_value(&marked).unwrap();
        assert_eq!(
            value["origin"],
            serde_json::json!({"Borrowed": {"reference": "Reference A"}})
        );
        assert_eq!(serde_json::to_value(&given).unwrap()["origin"], "Given");
        // An estimate's origin reads back as written.
        let estimated: CoefficientTable = serde_json::from_str(
            r#"{"points":[[0.5,1.0],[1.5,2.0]],"interpolation":"Linear",
                "origin":{"Estimated":{"method":"Spin73"}}}"#,
        )
        .unwrap();
        assert_eq!(
            *estimated.origin(),
            CoefficientOrigin::Estimated {
                method: EstimationMethod::Spin73
            }
        );
    }

    /// A table serialized before the origin existed has no such field: it
    /// is the caller's own.
    #[test]
    fn a_serialized_table_without_an_origin_is_given() {
        let old: CoefficientTable =
            serde_json::from_str(r#"{"points":[[0.5,1.0],[1.5,2.0]],"interpolation":"Linear"}"#)
                .unwrap();
        assert_eq!(*old.origin(), CoefficientOrigin::Given);
        assert_eq!(old, linear(&[(0.5, 1.0), (1.5, 2.0)]));
        let deg = Angle::from_degrees;
        let yaw = YawCoefficientTable::new(&[
            (0.0, [(deg(0.0), -0.5), (deg(5.0), 0.1)]),
            (5.0, [(deg(0.0), -0.3), (deg(5.0), 0.1)]),
        ])
        .unwrap();
        let mut value = serde_json::to_value(&yaw).unwrap();
        assert_eq!(value["origin"], "Given");
        value.as_object_mut().unwrap().remove("origin");
        let back: YawCoefficientTable = serde_json::from_value(value).unwrap();
        assert_eq!(back, yaw);
    }

    #[test]
    fn spin_properties_rows_and_results_keep_the_origins() {
        let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
        let spin = closed_form_spin(
            constant(2.0).marked_borrowed("Reference A"),
            constant(3.0).marked_borrowed("Reference A"),
        );
        let back: SpinProperties =
            serde_json::from_str(&serde_json::to_string(&spin).unwrap()).unwrap();
        // (The tables are compared, not the whole: the JSON text of a mass
        // need not read back to the same double.)
        for kind in [
            CoefficientKind::SpinDamping,
            CoefficientKind::LiftForce,
            CoefficientKind::OverturningMoment,
        ] {
            assert_eq!(back.coefficient_table(kind), spin.coefficient_table(kind));
            assert_eq!(back.coefficient_origin(kind), spin.coefficient_origin(kind));
        }
        assert_eq!(back.coefficient_origins(), spin.coefficient_origins());

        let shot = closed_form_shot(spin, CLASSICAL);
        let row = shot.trajectory(&[Length::from_meters(50.0)]).unwrap()[0];
        let mut value = serde_json::to_value(row).unwrap();
        assert_eq!(
            value["coefficient_origins"],
            serde_json::json!({"borrowed": ["OverturningMoment", "LiftForce"], "estimated": []})
        );
        let back: TrajectoryPoint = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(back, row);
        // A row serialized before the record existed reads as all given.
        value.as_object_mut().unwrap().remove("coefficient_origins");
        let old: TrajectoryPoint = serde_json::from_value(value).unwrap();
        assert!(old.coefficient_origins.is_all_given());

        let target = Target::new(
            Length::from_meters(100.0),
            TargetShape::Circle {
                radius: Length::from_meters(10.0),
            },
        );
        let terms = CoefficientUncertainties::new().with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative(0.05),
        );
        let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
            .with_coefficient_uncertainties(terms);
        let mut generator = ChaCha20Rng::seed_from_u64(7);
        let result = analysis
            .monte_carlo(8, &mut || generator.next_u64())
            .unwrap();
        let mut value = serde_json::to_value(&result).unwrap();
        let back: MonteCarloResult = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(back.coefficient_origins, result.coefficient_origins);
        value.as_object_mut().unwrap().remove("coefficient_origins");
        let old: MonteCarloResult = serde_json::from_value(value).unwrap();
        assert!(old.coefficient_origins.is_all_given());
        let budget = analysis.error_budget().unwrap();
        let back: ErrorBudget =
            serde_json::from_str(&serde_json::to_string(&budget).unwrap()).unwrap();
        assert_eq!(back.coefficient_origins, budget.coefficient_origins);
        assert!(!back.coefficient_origins.is_all_given());
    }
}

/// The analysis itself says where the tables of its shot come from: the
/// record of the shot, the same as on the Monte Carlo result and the error
/// budget, and the one to read for the nominal impact and the
/// sensitivities, which are plain numbers.
#[test]
fn an_analysis_reports_the_origins_of_its_shot() {
    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    let spin = closed_form_spin(
        constant(2.0).marked_borrowed("Reference A"),
        constant(3.0).marked_estimated(openballistics::stability::EstimationMethod::Moore72),
    );
    let shot = closed_form_shot(spin, CLASSICAL);
    let target = Target::new(
        Length::from_meters(100.0),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    );
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::LiftForce,
        CoefficientUncertainty::relative(0.05),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    let origins = analysis.coefficient_origins();
    assert_eq!(
        origins.borrowed().collect::<Vec<_>>(),
        [CoefficientKind::LiftForce]
    );
    assert_eq!(
        origins.estimated().collect::<Vec<_>>(),
        [CoefficientKind::OverturningMoment]
    );
    assert_eq!(origins, shot.coefficient_origins());
    // The results that are plain numbers exist for this analysis.
    analysis.nominal_impact().unwrap();
    assert_eq!(analysis.sensitivities().unwrap().len(), 1);
    // The results that carry a record carry this one.
    let mut generator = ChaCha20Rng::seed_from_u64(3);
    let result = analysis
        .monte_carlo(4, &mut || generator.next_u64())
        .unwrap();
    assert_eq!(result.coefficient_origins, origins);
    assert_eq!(
        analysis.error_budget().unwrap().coefficient_origins,
        origins
    );

    // Tables of the caller's own: nothing listed.
    let plain = closed_form_shot(closed_form_spin(constant(2.0), constant(3.0)), CLASSICAL);
    let analysis = UncertaintyAnalysis::new(&plain, target, UncertainInputs::new());
    assert!(analysis.coefficient_origins().is_all_given());
}

/// The fitted mark is a second mark, independent of the origin: marking a
/// table changes neither its numbers nor where they come from, for each of
/// the three origins, and marking it with an origin afterwards keeps it.
#[test]
fn the_fitted_mark_is_independent_of_the_origin() {
    use openballistics::stability::EstimationMethod;
    let estimated = CoefficientOrigin::Estimated {
        method: EstimationMethod::Spin73,
    };
    for (table, origin) in [
        (moment(), CoefficientOrigin::Given),
        (
            moment().marked_estimated(EstimationMethod::Spin73),
            estimated.clone(),
        ),
        (
            moment().marked_borrowed("Reference A"),
            borrowed("Reference A"),
        ),
    ] {
        assert!(!table.is_fitted());
        let fitted = table.clone().marked_fitted();
        assert!(fitted.is_fitted());
        assert_eq!(*fitted.origin(), origin);
        assert_eq!(points(&fitted), points(&table));
        assert_eq!(fitted.interpolation(), table.interpolation());
        // The mark is part of the table.
        assert_ne!(fitted, table);
        assert_eq!(fitted.clone(), fitted);
        assert_eq!(fitted.clone().marked_fitted(), fitted);
        // A new origin mark replaces the origin and keeps the fitted mark.
        let again = fitted.clone().marked_borrowed("Reference B");
        assert!(again.is_fitted());
        assert_eq!(*again.origin(), borrowed("Reference B"));
        assert!(
            fitted
                .clone()
                .marked_estimated(EstimationMethod::Moore72)
                .is_fitted()
        );
        // A table built again from the points holds the caller's numbers.
        let rebuilt = CoefficientTable::with_interpolation(&points(&fitted), LINEAR).unwrap();
        assert!(!rebuilt.is_fitted());
        assert_eq!(*rebuilt.origin(), CoefficientOrigin::Given);
    }
}

/// A table formed from two tables is fitted if either is, whichever of the
/// two it takes its origin from.
#[test]
fn a_table_formed_from_two_tables_is_fitted_if_either_is() {
    use openballistics::stability::{
        CenterOfGravityShift, normal_force_table, transfer_moment_coefficient,
    };
    let force = || linear(&[(0.5, 2.5), (2.5, 2.75)]);
    let shift = CenterOfGravityShift::from_calibers(0.1).unwrap();
    for (moment_fitted, force_fitted) in
        [(false, false), (true, false), (false, true), (true, true)]
    {
        let mut m = moment().marked_borrowed("Reference A");
        if moment_fitted {
            m = m.marked_fitted();
        }
        let mut f = force();
        if force_fitted {
            f = f.marked_fitted();
        }
        let moved = transfer_moment_coefficient(&m, &f, shift, LINEAR).unwrap();
        assert_eq!(moved.is_fitted(), moment_fitted || force_fitted);
        assert_eq!(*moved.origin(), borrowed("Reference A"));
        let sum = normal_force_table(&m, &f, LINEAR).unwrap();
        assert_eq!(sum.is_fitted(), moment_fitted || force_fitted);
    }
}

/// The record of a projectile lists the fitted tables in a third set,
/// next to the origin each table keeps; trajectory rows, a Monte Carlo
/// result (whose samples perturb the fitted table) and an error budget
/// carry it, and no number changes with the mark.
#[test]
fn rows_and_analyses_carry_the_fitted_mark() {
    use openballistics::stability::EstimationMethod;
    let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
    let plain = closed_form_spin(constant(2.0), constant(3.0));
    assert_eq!(plain.coefficient_origins().fitted().count(), 0);
    let marked = closed_form_spin(
        constant(2.0).marked_borrowed("Reference A").marked_fitted(),
        constant(3.0).marked_estimated(EstimationMethod::Moore72),
    );
    let origins = marked.coefficient_origins();
    assert_eq!(
        origins.fitted().collect::<Vec<_>>(),
        [CoefficientKind::LiftForce]
    );
    assert!(origins.is_fitted(CoefficientKind::LiftForce));
    assert!(!origins.is_fitted(CoefficientKind::OverturningMoment));
    // The origins are what they were.
    assert_eq!(
        origins.borrowed().collect::<Vec<_>>(),
        [CoefficientKind::LiftForce]
    );
    assert_eq!(
        origins.estimated().collect::<Vec<_>>(),
        [CoefficientKind::OverturningMoment]
    );
    assert_eq!(
        marked.coefficient_origin(CoefficientKind::LiftForce),
        Some(&borrowed("Reference A"))
    );
    // A fitted table of the caller's own numbers is no longer "all given".
    let given_fitted = closed_form_spin(constant(2.0).marked_fitted(), constant(3.0));
    let record = given_fitted.coefficient_origins();
    assert_eq!(record.borrowed().count() + record.estimated().count(), 0);
    assert!(!record.is_all_given());
    assert_ne!(record, CoefficientOrigins::default());
    assert!(CoefficientOrigins::default().fitted().next().is_none());

    let ranges = [Length::from_meters(50.0), Length::from_meters(100.0)];
    for model in [Model::PointMass, CLASSICAL] {
        let shot = closed_form_shot(given_fitted.clone(), model);
        assert_eq!(shot.coefficient_origins(), record);
        let rows = shot.trajectory(&ranges).unwrap();
        let plain_rows = closed_form_shot(plain.clone(), model)
            .trajectory(&ranges)
            .unwrap();
        for (row, plain_row) in rows.iter().zip(&plain_rows) {
            assert_eq!(row.coefficient_origins, record);
            assert!(
                row.coefficient_origins
                    .is_fitted(CoefficientKind::LiftForce)
            );
            // The mark changes no number: the rows differ in it alone.
            let mut same = *plain_row;
            same.coefficient_origins = row.coefficient_origins;
            assert_eq!(same, *row);
        }
    }

    let shot = closed_form_shot(marked, CLASSICAL);
    let target = Target::new(
        Length::from_meters(100.0),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    );
    let terms = CoefficientUncertainties::new().with(
        CoefficientKind::LiftForce,
        CoefficientUncertainty::relative(0.05),
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms);
    assert_eq!(analysis.coefficient_origins(), origins);
    let mut generator = ChaCha20Rng::seed_from_u64(7);
    let result = analysis
        .monte_carlo(16, &mut || generator.next_u64())
        .unwrap();
    assert_eq!(result.coefficient_origins, origins);
    // The samples did differ (the fitted table was perturbed).
    assert!(result.covariance[1][1].square_meters() > 0.0);
    assert_eq!(
        analysis.error_budget().unwrap().coefficient_origins,
        origins
    );
}

#[cfg(feature = "serde")]
mod fitted_serialization {
    use super::*;
    use openballistics::trajectory::TrajectoryPoint;

    /// The mark is written as `fitted: true`, read back, and left out of
    /// the serialized form of a table that is not fitted, which is
    /// therefore what it was before the mark existed; a serialized table
    /// without the key is not fitted.
    #[test]
    fn a_table_keeps_the_fitted_mark_through_serialization() {
        let plain = moment().marked_borrowed("Reference A");
        let fitted = plain.clone().marked_fitted();
        let value = serde_json::to_value(&fitted).unwrap();
        assert_eq!(value["fitted"], true);
        assert_eq!(
            value["origin"],
            serde_json::json!({"Borrowed": {"reference": "Reference A"}})
        );
        let back: CoefficientTable = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(back, fitted);
        assert!(back.is_fitted());
        assert_eq!(*back.origin(), borrowed("Reference A"));

        let plain_value = serde_json::to_value(&plain).unwrap();
        assert!(plain_value.get("fitted").is_none());
        // The two forms differ in that key alone.
        let mut without = value;
        without.as_object_mut().unwrap().remove("fitted");
        assert_eq!(without, plain_value);
        let old: CoefficientTable = serde_json::from_value(without).unwrap();
        assert!(!old.is_fitted());
        assert_eq!(old, plain);
        let explicit: CoefficientTable = serde_json::from_str(
            r#"{"points":[[0.5,1.0],[1.5,2.0]],"interpolation":"Linear","fitted":false}"#,
        )
        .unwrap();
        assert!(!explicit.is_fitted());
    }

    /// The record lists the fitted coefficients in a third list, written
    /// only when it is not empty; a record without the list has none.
    #[test]
    fn the_record_keeps_the_fitted_set_through_serialization() {
        let constant = |value: f64| linear(&[(0.0, value), (5.0, value)]);
        let spin = closed_form_spin(
            constant(2.0).marked_borrowed("Reference A"),
            constant(3.0).marked_borrowed("Reference A").marked_fitted(),
        );
        let back: SpinProperties =
            serde_json::from_str(&serde_json::to_string(&spin).unwrap()).unwrap();
        assert_eq!(back.coefficient_origins(), spin.coefficient_origins());
        assert!(back.overturning_moment().unwrap().is_fitted());
        assert!(!back.lift_force().unwrap().is_fitted());

        let shot = closed_form_shot(spin, CLASSICAL);
        let row = shot.trajectory(&[Length::from_meters(50.0)]).unwrap()[0];
        let mut value = serde_json::to_value(row).unwrap();
        assert_eq!(
            value["coefficient_origins"],
            serde_json::json!({
                "borrowed": ["OverturningMoment", "LiftForce"],
                "estimated": [],
                "fitted": ["OverturningMoment"]
            })
        );
        let back: TrajectoryPoint = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(back, row);
        // A record written before the set existed has no fitted table.
        value["coefficient_origins"]
            .as_object_mut()
            .unwrap()
            .remove("fitted");
        let old: TrajectoryPoint = serde_json::from_value(value).unwrap();
        assert_eq!(old.coefficient_origins.fitted().count(), 0);
        assert_eq!(
            old.coefficient_origins.borrowed().collect::<Vec<_>>(),
            row.coefficient_origins.borrowed().collect::<Vec<_>>()
        );
        let origins = CoefficientOrigins::default();
        assert_eq!(
            serde_json::to_value(origins).unwrap(),
            serde_json::json!({"borrowed": [], "estimated": []})
        );
    }
}
