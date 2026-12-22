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
use openballistics::drag::G7Drag;
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::trajectory::{Model, Projectile, Shot, YawOfRepose};
use openballistics::units::{Length, Velocity};
use openballistics_data::{
    BySpeedRegime, Cell, Coefficient, CoefficientNode, Error, Note, Printed, ReferenceProjectile,
    Round, YawReduction,
};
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

fn main() -> Result<(), Error> {
    let mut all = Map::new();
    let mut spins = Map::new();
    let mut list = Vec::new();
    for projectile in ReferenceProjectile::all() {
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
    let output = json!({
        "projectiles": list,
        "data": all,
        "spinProperties": spins,
        "trajectory": trajectory()?,
        "scatter": scatter(),
    });
    println!("{output}");
    Ok(())
}
