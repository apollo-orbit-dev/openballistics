// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Prints the reference projectile data, and a trajectory computed with
//! them, as JSON from the native build.
//!
//! The tests of the JavaScript package run this program and check that the
//! WebAssembly build, called through the package, gives the same values.
//! The objects are built here directly from the Rust API, in the shape the
//! package documents; all values are in SI units.
//!
//! Run with `cargo run -p openballistics-data --example export_reference_data`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Geometry, estimate_coefficients,
};
use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
use openballistics::stability::{
    CoefficientKind, CoefficientOrigin, CoefficientOrigins, CoefficientTable, SpinProperties, Twist,
};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::uncertainty::{
    CoefficientScale, CoefficientUncertainties, CoefficientUncertainty, Deviate, FailedSamples,
    MachCorrelation, Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Length, Mass, MomentOfInertia, Velocity};
use openballistics_data::{
    BorrowWarning, BorrowedCoefficients, BySpeedRegime, Cell, Coefficient, CoefficientNode, Error,
    Note, OwnProjectile, Printed, ReferenceProjectile, Round, YawReduction,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use serde_json::{Map, Value, json};

/// The identifiers the JavaScript package uses, in the order of
/// `ReferenceProjectile::all`.
fn id(projectile: ReferenceProjectile) -> &'static str {
    match projectile {
        ReferenceProjectile::M118Match => "m118Match",
        ReferenceProjectile::Sierra190Matchking => "sierra190Matchking",
        ReferenceProjectile::Sierra168International => "sierra168International",
        ReferenceProjectile::BallM33 => "ballM33",
        ReferenceProjectile::ApiM8 => "apiM8",
        ReferenceProjectile::ApitM20BurntTracer => "apitM20BurntTracer",
        ReferenceProjectile::ApitM20LiveTracer => "apitM20LiveTracer",
        ReferenceProjectile::BallSs109 => "ballSs109",
        ReferenceProjectile::BallM855 => "ballM855",
        ReferenceProjectile::TracerL110 => "tracerL110",
        ReferenceProjectile::TracerM856 => "tracerM856",
        _ => "unknown",
    }
}

fn printed(printed: Printed) -> Value {
    json!({ "value": printed.value(), "decimals": printed.decimals() })
}

fn cell(cell: Cell) -> Value {
    match cell {
        Cell::Printed(p) => {
            json!({ "status": "printed", "value": p.value(), "decimals": p.decimals() })
        }
        Cell::NotGiven => json!({ "status": "notGiven", "value": null, "decimals": null }),
        Cell::Illegible => json!({ "status": "illegible", "value": null, "decimals": null }),
        _ => json!({ "status": "unknown" }),
    }
}

fn note(note: &Note) -> Value {
    json!({ "table": note.table(), "round": note.round(), "text": note.text() })
}

fn by_speed_regime(value: Option<BySpeedRegime>) -> Value {
    match value {
        Some(c) => json!({ "supersonic": c.supersonic(), "subsonic": c.subsonic() }),
        None => Value::Null,
    }
}

fn round(round: &Round) -> Value {
    json!({
        "label": round.label(),
        "number": round.number(),
        "earlierFiring": round.earlier_firing(),
        "mach": round.mach(),
        "totalYaw": round.total_yaw().radians(),
        "printedMach": printed(round.printed_mach()),
        "printedTotalYawDegrees": printed(round.printed_total_yaw()),
        "drag": cell(round.drag()),
        "overturningMoment": cell(round.overturning_moment()),
        "liftForce": cell(round.lift_force()),
        "magnusMoment": cell(round.magnus_moment()),
        "pitchDamping": cell(round.pitch_damping()),
        "normalForceCenterOfPressure": cell(round.normal_force_center_of_pressure()),
        "gyroscopicStability": cell(round.gyroscopic_stability()),
        "dynamicStability": cell(round.dynamic_stability()),
        "fastDampingRate": cell(round.fast_damping_rate()),
        "slowDampingRate": cell(round.slow_damping_rate()),
        "fastYawAmplitude": cell(round.fast_yaw_amplitude()),
        "slowYawAmplitude": cell(round.slow_yaw_amplitude()),
        "fastFrequency": cell(round.fast_frequency()),
        "slowFrequency": cell(round.slow_frequency()),
        "spin": cell(round.spin()),
        "meanSquaredYaw": round.mean_squared_yaw(),
        "effectiveSquaredYaw": round.effective_squared_yaw(),
        "zeroYawOverturningMoment": round.zero_yaw_overturning_moment(),
        "notes": round.notes().iter().map(note).collect::<Vec<_>>(),
    })
}

fn node(node: &CoefficientNode) -> Value {
    let yaw_reduction = match node.yaw_reduction() {
        YawReduction::ReducedToZeroYaw => json!({ "kind": "reducedToZeroYaw", "totalYaw": null }),
        YawReduction::NoSignificantYawDependenceReported => {
            json!({ "kind": "noSignificantYawDependenceReported", "totalYaw": null })
        }
        YawReduction::RangeValuesBelow { total_yaw } => {
            json!({ "kind": "rangeValuesBelow", "totalYaw": total_yaw.radians() })
        }
        _ => json!({ "kind": "unknown" }),
    };
    json!({
        "mach": node.mach(),
        "value": node.value(),
        "count": node.count(),
        "lowest": node.lowest(),
        "highest": node.highest(),
        "lowestMach": node.lowest_mach(),
        "highestMach": node.highest_mach(),
        "rounds": node.round_labels().collect::<Vec<_>>(),
        "yawReduction": yaw_reduction,
        "largestEffectiveSquaredYaw": node.largest_effective_squared_yaw(),
        "largestTotalYaw": node.largest_total_yaw().radians(),
    })
}

fn nodes(projectile: ReferenceProjectile) -> Result<Value, Error> {
    if projectile.rounds().is_empty() {
        return Ok(Value::Null);
    }
    let list = |coefficient| -> Result<Vec<Value>, Error> {
        Ok(projectile.nodes(coefficient)?.iter().map(node).collect())
    };
    Ok(json!({
        "overturningMoment": list(Coefficient::OverturningMoment)?,
        "liftForce": list(Coefficient::LiftForce)?,
    }))
}

fn data(projectile: ReferenceProjectile) -> Result<Value, Error> {
    let source = projectile.source();
    let physical = projectile.physical_characteristics();
    let tracer: Vec<Value> = projectile
        .tracer_drag_rounds()
        .iter()
        .map(|round| {
            json!({
                "label": round.label(),
                "mach": round.mach(),
                "totalYaw": round.total_yaw().map(|yaw| yaw.radians()),
                "printedMach": printed(round.printed_mach()),
                "printedTotalYawDegrees": round.printed_total_yaw().map(printed),
                "rangeDrag": printed(round.range_drag()),
                "zeroYawDrag": printed(round.zero_yaw_drag()),
            })
        })
        .collect();
    Ok(json!({
        "id": id(projectile),
        "name": projectile.name(),
        "source": {
            "reportNumber": source.report_number(),
            "title": source.title(),
            "author": source.author(),
            "month": source.month(),
            "year": source.year(),
            "dticAccession": source.dtic_accession(),
            "citation": source.citation(),
        },
        "physicalCharacteristics": {
            "tableName": physical.table_name(),
            "referenceDiameter": physical.reference_diameter().meters(),
            "mass": physical.mass().kilograms(),
            "centerOfGravityCalibers": physical.center_of_gravity_calibers(),
            "centerOfGravityFromBase": physical.center_of_gravity_from_base().meters(),
            "axialMomentOfInertia": physical.axial_moment_of_inertia().kilogram_square_meters(),
            "transverseMomentOfInertia":
                physical.transverse_moment_of_inertia().kilogram_square_meters(),
        },
        "rounds": projectile.rounds().iter().map(round).collect::<Vec<_>>(),
        "tracerDragRounds": tracer,
        "notes": projectile.notes().iter().map(note).collect::<Vec<_>>(),
        "yawDragCoefficient": by_speed_regime(projectile.yaw_drag_coefficient()),
        "overturningMomentCubicCoefficient":
            by_speed_regime(projectile.overturning_moment_cubic_coefficient()),
        "nodes": nodes(projectile)?,
        "repeatShotMachWidth": openballistics_data::REPEAT_SHOT_MACH_WIDTH,
    }))
}

fn table(table: Option<&CoefficientTable>) -> Value {
    match table {
        Some(table) => json!({
            "points": table.points().map(|(mach, value)| json!([mach, value])).collect::<Vec<_>>(),
            "interpolation": "linear",
        }),
        None => Value::Null,
    }
}

fn spin(spin: &SpinProperties) -> Value {
    json!({
        "mass": spin.mass().kilograms(),
        "diameter": spin.diameter().meters(),
        "axialMomentOfInertia": spin.axial_moment_of_inertia().kilogram_square_meters(),
        "transverseMomentOfInertia": spin.transverse_moment_of_inertia().kilogram_square_meters(),
        "twist": {
            "length": spin.twist().length().meters(),
            "direction": if spin.twist().is_right_hand() { "right" } else { "left" },
        },
        "overturningMoment": table(spin.overturning_moment()),
        "liftForce": table(spin.lift_force()),
    })
}

/// A modified point-mass trajectory of the 168 Grain Sierra International
/// with the spin properties of the data and two inputs that are not
/// measurements of the bullet: a constant spin damping coefficient and
/// the G7 drag function with a form factor of 1.
fn trajectory() -> Result<Value, Error> {
    let bullet = ReferenceProjectile::Sierra168International;
    let physical = bullet.physical_characteristics();
    let twist = Twist::left_hand(Length::from_meters(0.28))?;
    let spin = bullet
        .spin_properties(twist)?
        .with_spin_damping(CoefficientTable::new(&[(0.0, -0.012), (3.0, -0.009)])?);
    let projectile = Projectile::from_mass_and_diameter(
        G7Drag::new(),
        physical.mass(),
        physical.reference_diameter(),
        1.05,
    )?
    .with_spin(spin);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(720.0),
    )
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::Classical,
    });
    let ranges: Vec<Length> = (0..=5)
        .map(|i| Length::from_meters(100.0 * f64::from(i)))
        .collect();
    let points: Vec<Value> = shot
        .trajectory(&ranges)?
        .iter()
        .map(|point| {
            json!({
                "range": point.range.meters(),
                "height": point.height.meters(),
                "windage": point.windage.meters(),
                "mach": point.mach,
                "time": point.time.seconds(),
                "gyroscopicStability": point.gyroscopic_stability,
            })
        })
        .collect();
    Ok(Value::Array(points))
}

/// For every projectile and coefficient: the repeat-shot scatter and the
/// node scatter uncertainty for a round standard deviation of 0.05, or
/// `null` where the data do not give one.
fn scatter() -> Value {
    let mut all = Map::new();
    for projectile in ReferenceProjectile::all() {
        let mut entry = Map::new();
        for (name, coefficient) in [
            ("overturningMoment", Coefficient::OverturningMoment),
            ("liftForce", Coefficient::LiftForce),
        ] {
            let repeat = projectile.repeat_shot_scatter(coefficient).ok().map(|s| {
                json!({
                    "standardDeviation": s.standard_deviation(),
                    "degreesOfFreedom": s.degrees_of_freedom(),
                    "nodes": s.nodes(),
                    "rounds": s.rounds(),
                })
            });
            let nodes = projectile
                .node_scatter_uncertainty(coefficient, 0.05)
                .ok()
                .map(|u| {
                    json!({
                        "scale": "absolute",
                        "profile": u.profile().points(),
                        "acrossMach": "independent",
                        "deviate": { "kind": "normal" },
                    })
                });
            entry.insert(
                name.into(),
                json!({ "repeatShotScatter": repeat, "nodeScatterUncertainty": nodes }),
            );
        }
        all.insert(id(*projectile).into(), Value::Object(entry));
    }
    Value::Object(all)
}

/// The dimensions of the report's sketch of a projectile, and the centre
/// of gravity from the nose tip.
fn external_shape(projectile: ReferenceProjectile) -> Value {
    let shape = projectile.external_shape();
    json!({
        "figure": shape.figure(),
        "page": shape.page(),
        "totalLengthCalibers": shape.total_length_calibers(),
        "noseLengthCalibers": shape.nose_length_calibers(),
        "ogiveRadiusCalibers": shape.ogive_radius_calibers(),
        "meplatDiameterCalibers": shape.meplat_diameter_calibers(),
        "boattailLengthCalibers": shape.boattail_length_calibers(),
        "boattailAngle": shape.boattail_angle().map(|angle| angle.radians()),
        "centerOfGravityFromNoseCalibers": projectile
            .physical_characteristics()
            .center_of_gravity_from_nose_calibers(&shape),
    })
}

/// An illustrative .308 inch bullet (not a real one) for the borrowing:
/// the same numbers as the test of the JavaScript package.
fn own_projectile() -> Result<OwnProjectile, Error> {
    let diameter = Length::from_meters(0.007_823_2);
    let geometry =
        ProjectileGeometry::new(diameter, 4.0, 2.25, 0.95, BoundaryLayer::LaminarTurbulent)?
            .with_boattail(0.55, 0.78)?
            .with_meplat_diameter(0.22)?;
    OwnProjectile::new(geometry, Length::from_meters(1.6 * 0.007_823_2))
}

/// A coefficient table as the package writes it: the origin is left out
/// for a table that is not borrowed.
fn table_with_origin(table: &CoefficientTable) -> Value {
    let mut object = Map::new();
    object.insert(
        "points".into(),
        json!(table.points().map(|(m, c)| [m, c]).collect::<Vec<_>>()),
    );
    object.insert("interpolation".into(), json!("linear"));
    if let CoefficientOrigin::Borrowed { reference } = table.origin() {
        object.insert(
            "origin".into(),
            json!({ "kind": "borrowed", "reference": reference }),
        );
    }
    Value::Object(object)
}

fn coefficient_name(coefficient: Coefficient) -> &'static str {
    match coefficient {
        Coefficient::OverturningMoment => "overturningMoment",
        Coefficient::LiftForce => "liftForce",
        _ => "other",
    }
}

fn warning(warning: &BorrowWarning) -> Value {
    let difference = |kind: &str, difference: f64, study_span: f64| json!({ "kind": kind, "difference": difference, "studySpan": study_span });
    match *warning {
        BorrowWarning::TotalLengthDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference("totalLengthDifferenceOutsideStudy", d, study_span),
        BorrowWarning::NoseLengthDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference("noseLengthDifferenceOutsideStudy", d, study_span),
        BorrowWarning::BoattailLengthDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference("boattailLengthDifferenceOutsideStudy", d, study_span),
        BorrowWarning::BoattailAngleDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference(
            "boattailAngleDifferenceOutsideStudy",
            d.radians(),
            study_span.radians(),
        ),
        BorrowWarning::MeplatDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference("meplatDifferenceOutsideStudy", d, study_span),
        BorrowWarning::OgiveRadiusDifferenceOutsideStudy {
            difference: d,
            study_span,
        } => difference("ogiveRadiusDifferenceOutsideStudy", d, study_span),
        BorrowWarning::CenterOfGravityShiftOutsideStudy { shift, study_span } => {
            json!({ "kind": "centerOfGravityShiftOutsideStudy", "shift": shift, "studySpan": study_span })
        }
        BorrowWarning::DifferentDiameter { ratio } => {
            json!({ "kind": "differentDiameter", "ratio": ratio })
        }
        BorrowWarning::BoattailShapeNotComparable => {
            json!({ "kind": "boattailShapeNotComparable" })
        }
        BorrowWarning::ReferenceNodesNotReducedToZeroYaw => {
            json!({ "kind": "referenceNodesNotReducedToZeroYaw" })
        }
        BorrowWarning::SingleRoundNodes { coefficient, count } => json!({
            "kind": "singleRoundNodes",
            "coefficient": coefficient_name(coefficient),
            "count": count,
        }),
        BorrowWarning::LargestNodeGap {
            coefficient,
            from,
            to,
        } => json!({
            "kind": "largestNodeGap",
            "coefficient": coefficient_name(coefficient),
            "from": from,
            "to": to,
        }),
        _ => json!({ "kind": "other" }),
    }
}

fn borrowed_json(id: &str, borrowed: &BorrowedCoefficients, own: &OwnProjectile) -> Value {
    let differences = borrowed.differences();
    let (low, high) = borrowed.mach_range();
    let nodes = |coefficient| {
        borrowed
            .nodes(coefficient)
            .iter()
            .map(node)
            .collect::<Vec<_>>()
    };
    json!({
        "reference": id,
        "referenceName": borrowed.reference().name(),
        "shift": borrowed.shift().calibers(),
        "machRange": [low, high],
        "liftForce": table_with_origin(borrowed.lift_force_table()),
        "overturningMoment": table_with_origin(borrowed.overturning_moment_table()),
        "normalForce": table_with_origin(borrowed.normal_force_table()),
        "nodes": {
            "overturningMoment": nodes(Coefficient::OverturningMoment),
            "liftForce": nodes(Coefficient::LiftForce),
        },
        "differences": {
            "totalLengthCalibers": differences.total_length_calibers(),
            "noseLengthCalibers": differences.nose_length_calibers(),
            "boattailLengthCalibers": differences.boattail_length_calibers(),
            "boattailAngle": differences.boattail_angle().map(|angle| angle.radians()),
            "meplatDiameterCalibers": differences.meplat_diameter_calibers(),
            "ogiveRadiusCalibers": differences.ogive_radius_calibers(),
            "diameterRatio": differences.diameter_ratio(),
            "centerOfGravityShift": differences.center_of_gravity_shift().calibers(),
            "ownCenterOfGravityFromNoseCalibers":
                differences.own_center_of_gravity_from_nose_calibers(),
            "referenceCenterOfGravityFromNoseCalibers":
                differences.reference_center_of_gravity_from_nose_calibers(),
        },
        "ownOgiveRadiusCalibers": own.ogive_radius_calibers(),
        "warnings": borrowed.warnings().iter().map(warning).collect::<Vec<_>>(),
        "withinStudySpan": borrowed.within_study_span(),
    })
}

fn uncertainty_json(u: &CoefficientUncertainty) -> Value {
    let profile = match u.profile().constant_value() {
        Some(value) => json!(value),
        None => json!(u.profile().points()),
    };
    json!({
        "scale": match u.scale() {
            CoefficientScale::Relative => "relative",
            CoefficientScale::Absolute => "absolute",
            _ => "other",
        },
        "profile": profile,
        "acrossMach": match u.across_mach() {
            MachCorrelation::Full => "full",
            MachCorrelation::Independent => "independent",
            _ => "other",
        },
        "deviate": match u.deviate() {
            Deviate::Normal => json!({ "kind": "normal" }),
            _ => json!({ "kind": "other" }),
        },
    })
}

fn kind_name(kind: CoefficientKind) -> &'static str {
    match kind {
        CoefficientKind::SpinDamping => "spinDamping",
        CoefficientKind::OverturningMoment => "overturningMoment",
        CoefficientKind::LiftForce => "liftForce",
        CoefficientKind::MagnusMoment => "magnusMoment",
        CoefficientKind::MagnusForce => "magnusForce",
        _ => "other",
    }
}

fn terms_json(terms: &CoefficientUncertainties) -> Value {
    Value::Array(
        terms
            .terms()
            .iter()
            .map(|term| {
                let members: Vec<Value> = term
                    .members()
                    .iter()
                    .map(|(kind, uncertainty)| {
                        json!({
                            "coefficient": kind_name(*kind),
                            "uncertainty": uncertainty_json(uncertainty),
                        })
                    })
                    .collect();
                json!({ "members": members })
            })
            .collect(),
    )
}

fn origins_json(origins: CoefficientOrigins) -> Value {
    json!({
        "borrowed": origins.borrowed().map(kind_name).collect::<Vec<_>>(),
        "estimated": origins.estimated().map(kind_name).collect::<Vec<_>>(),
        "fitted": origins.fitted().map(kind_name).collect::<Vec<_>>(),
    })
}

/// The borrowing for the illustrative bullet from every projectile, the
/// terms of the node scatter (round standard deviations 0.1 for the lift
/// force and 0.05 for the overturning moment), and a modified point-mass
/// trajectory, a Monte Carlo analysis and an error budget of the bullet
/// with the tables borrowed from the 168 Grain Sierra International,
/// SPIN-73 estimates of its own geometry and illustrative mass properties
/// and drag.
fn borrowing() -> Result<(Value, Value, Value), Error> {
    let own = own_projectile()?;
    let mut all = Map::new();
    let mut scatter = Map::new();
    for projectile in ReferenceProjectile::all() {
        if projectile.rounds().is_empty() {
            continue;
        }
        let borrowed = projectile.borrow_for(&own)?;
        all.insert(
            id(*projectile).into(),
            borrowed_json(id(*projectile), &borrowed, &own),
        );
        scatter.insert(
            id(*projectile).into(),
            terms_json(&borrowed.node_scatter_uncertainties(0.1, 0.05)?),
        );
    }

    let borrowed = ReferenceProjectile::Sierra168International.borrow_for(&own)?;
    let diameter = own.geometry().reference_diameter();
    let mass = Mass::from_kilograms(0.0113);
    let spin = borrowed.apply_to(SpinProperties::new(
        mass,
        diameter,
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(7.2e-7),
        Twist::right_hand(Length::from_meters(0.3048))?,
    )?);
    let geometry = Spin73Geometry::new(diameter, 4.0, 2.25, 2.4)?
        .with_boattail(0.55)?
        .with_meplat_diameter(0.22)?;
    let estimate = estimate_coefficients(&geometry);
    let estimated = |coefficient| {
        estimate.coefficient_table_between(coefficient, 0.8, 2.5, Interpolation::Linear)
    };
    let spin = spin
        .with_spin_damping(estimated(Spin73Coefficient::SpinDamping)?)
        .with_magnus_force(estimated(Spin73Coefficient::MagnusForce)?)
        .with_magnus_moment(estimated(Spin73Coefficient::MagnusMoment)?);
    let projectile =
        Projectile::from_mass_and_diameter(G7Drag::new(), mass, diameter, 1.0)?.with_spin(spin);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(700.0),
    )
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let ranges: Vec<Length> = (0..=5)
        .map(|i| Length::from_meters(100.0 * f64::from(i)))
        .collect();
    let points: Vec<Value> = shot
        .trajectory(&ranges)?
        .iter()
        .map(|point| {
            json!({
                "range": point.range.meters(),
                "height": point.height.meters(),
                "windage": point.windage.meters(),
                "mach": point.mach,
                "time": point.time.seconds(),
                "gyroscopicStability": point.gyroscopic_stability,
                "coefficientOrigins": origins_json(point.coefficient_origins),
            })
        })
        .collect();

    let terms = borrowed.node_scatter_uncertainties(0.1, 0.05)?.with(
        CoefficientKind::OverturningMoment,
        borrowed.shift_uncertainty(0.03)?,
    );
    let target = Target::new(
        Length::from_meters(500.0),
        TargetShape::Circle {
            radius: Length::from_meters(5.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new())
        .with_coefficient_uncertainties(terms)
        .with_failed_samples(FailedSamples::Count);
    let mut rng = ChaCha20Rng::seed_from_u64(5);
    let result = analysis.monte_carlo(40, &mut || rng.next_u64())?;
    let budget = analysis.error_budget()?;
    let flagged = json!({
        "points": points,
        "shiftUncertainty": uncertainty_json(&borrowed.shift_uncertainty(0.03)?),
        "monteCarlo": {
            "samples": result.samples,
            "failures": result.failures.len(),
            "meanHeight": result.mean.height.meters(),
            "meanWindage": result.mean.windage.meters(),
            "windageVariance": result.covariance[1][1].square_meters(),
            "coefficientOrigins": origins_json(result.coefficient_origins),
        },
        "errorBudget": {
            "rows": budget.contributions.len(),
            "heightVariance": budget.height_variance.square_meters(),
            "windageVariance": budget.windage_variance.square_meters(),
            "coefficientOrigins": origins_json(budget.coefficient_origins),
        },
    });
    Ok((Value::Object(all), Value::Object(scatter), flagged))
}

fn main() -> Result<(), Error> {
    let mut all = Map::new();
    let mut spins = Map::new();
    let mut list = Vec::new();
    let mut shapes = Map::new();
    for projectile in ReferenceProjectile::all() {
        shapes.insert(id(*projectile).into(), external_shape(*projectile));
        list.push(json!({
            "id": id(*projectile),
            "name": projectile.name(),
            "reportNumber": projectile.source().report_number(),
            "rounds": projectile.rounds().len(),
            "tracerDragRounds": projectile.tracer_drag_rounds().len(),
            "hasCoefficientTables": !projectile.rounds().is_empty(),
        }));
        all.insert(id(*projectile).into(), data(*projectile)?);
        if !projectile.rounds().is_empty() {
            let twist = Twist::right_hand(Length::from_meters(0.254))?;
            spins.insert(
                id(*projectile).into(),
                spin(&projectile.spin_properties(twist)?),
            );
        }
    }
    let (borrowed, borrowed_scatter, flagged) = borrowing()?;
    let output = json!({
        "projectiles": list,
        "data": all,
        "spinProperties": spins,
        "trajectory": trajectory()?,
        "scatter": scatter(),
        "externalShapes": shapes,
        "borrowed": borrowed,
        "borrowedNodeScatter": borrowed_scatter,
        "borrowedTrajectory": flagged,
        "borrowStudySpans": {
            "totalLengthCalibers": openballistics_data::STUDY_SPAN_TOTAL_LENGTH_CALIBERS,
            "noseLengthCalibers": openballistics_data::STUDY_SPAN_NOSE_LENGTH_CALIBERS,
            "boattailLengthCalibers": openballistics_data::STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
            "boattailAngleDegrees": openballistics_data::STUDY_SPAN_BOATTAIL_ANGLE_DEGREES,
            "meplatDiameterCalibers": openballistics_data::STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS,
            "ogiveRadiusCalibers": openballistics_data::STUDY_SPAN_OGIVE_RADIUS_CALIBERS,
            "centerOfGravityShiftCalibers":
                openballistics_data::STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS,
        },
    });
    println!("{output}");
    Ok(())
}
