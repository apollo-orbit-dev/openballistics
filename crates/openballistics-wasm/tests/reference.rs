// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! The reference projectile data as plain objects, checked natively: the
//! objects must carry exactly what the data crate returns, in the shape
//! the JavaScript package documents, and the spin object must read back
//! as the data crate's spin properties.

use openballistics::stability::Twist;
use openballistics::units::Length;
use openballistics_data::{Cell, Coefficient, ReferenceProjectile};
use openballistics_wasm::error::{BindingError, ErrorObject};
use openballistics_wasm::input::{SpinInput, TwistDirection, TwistInput};
use openballistics_wasm::reference::{
    CellOutput, reference_data, reference_projectiles, reference_spin_properties,
};
use openballistics_wasm::value::Value;
use serde::Deserialize;
use serde_json::json;

const IDS: [&str; 11] = [
    "m118Match",
    "sierra190Matchking",
    "sierra168International",
    "ballM33",
    "apiM8",
    "apitM20BurntTracer",
    "apitM20LiveTracer",
    "ballSs109",
    "ballM855",
    "tracerL110",
    "tracerM856",
];

fn same(cell: &CellOutput, expected: Cell) {
    match expected {
        Cell::Printed(printed) => {
            assert_eq!(cell.status, "printed");
            assert_eq!(cell.value, Some(printed.value()));
            assert_eq!(cell.decimals, Some(printed.decimals()));
        }
        Cell::NotGiven => {
            assert_eq!(
                (cell.status, cell.value, cell.decimals),
                ("notGiven", None, None)
            );
        }
        Cell::Illegible => {
            assert_eq!(
                (cell.status, cell.value, cell.decimals),
                ("illegible", None, None)
            );
        }
        _ => unreachable!(),
    }
}

#[test]
fn the_list_names_every_projectile_of_the_data_crate() {
    let list = reference_projectiles().unwrap();
    let all = ReferenceProjectile::all();
    assert_eq!(list.len(), all.len());
    for ((entry, projectile), id) in list.iter().zip(all).zip(IDS) {
        assert_eq!(entry.id, id);
        assert_eq!(entry.name, projectile.name());
        assert_eq!(entry.report_number, projectile.source().report_number());
        assert_eq!(entry.rounds, projectile.rounds().len());
        assert_eq!(
            entry.tracer_drag_rounds,
            projectile.tracer_drag_rounds().len()
        );
        assert_eq!(
            entry.has_coefficient_tables,
            projectile.nodes(Coefficient::LiftForce).is_ok()
        );
    }
}

#[test]
fn the_data_object_carries_what_the_data_crate_returns() {
    for (id, projectile) in IDS.iter().zip(ReferenceProjectile::all()) {
        let data = reference_data(id).unwrap();
        assert_eq!(data.id, *id);
        assert_eq!(data.name, projectile.name());
        assert_eq!(data.source.citation, projectile.source().citation());
        assert_eq!(data.source.year, projectile.source().year());
        let physical = projectile.physical_characteristics();
        assert_eq!(
            data.physical_characteristics.mass,
            physical.mass().kilograms()
        );
        assert_eq!(
            data.physical_characteristics.reference_diameter,
            physical.reference_diameter().meters()
        );
        assert_eq!(
            data.physical_characteristics.center_of_gravity_from_base,
            physical.center_of_gravity_from_base().meters()
        );
        assert_eq!(
            data.physical_characteristics.axial_moment_of_inertia,
            physical.axial_moment_of_inertia().kilogram_square_meters()
        );
        assert_eq!(
            data.physical_characteristics.transverse_moment_of_inertia,
            physical
                .transverse_moment_of_inertia()
                .kilogram_square_meters()
        );
        assert_eq!(data.rounds.len(), projectile.rounds().len());
        for (output, round) in data.rounds.iter().zip(projectile.rounds()) {
            assert_eq!(output.label, round.label());
            assert_eq!(output.number, round.number());
            assert_eq!(output.earlier_firing, round.earlier_firing());
            assert_eq!(output.mach, round.mach());
            assert_eq!(output.total_yaw, round.total_yaw().radians());
            assert_eq!(
                output.printed_total_yaw_degrees.value,
                round.printed_total_yaw().value()
            );
            same(&output.drag, round.drag());
            same(&output.overturning_moment, round.overturning_moment());
            same(&output.lift_force, round.lift_force());
            same(&output.magnus_moment, round.magnus_moment());
            same(&output.pitch_damping, round.pitch_damping());
            same(
                &output.normal_force_center_of_pressure,
                round.normal_force_center_of_pressure(),
            );
            same(&output.gyroscopic_stability, round.gyroscopic_stability());
            same(&output.dynamic_stability, round.dynamic_stability());
            same(&output.fast_damping_rate, round.fast_damping_rate());
            same(&output.slow_damping_rate, round.slow_damping_rate());
            same(&output.fast_yaw_amplitude, round.fast_yaw_amplitude());
            same(&output.slow_yaw_amplitude, round.slow_yaw_amplitude());
            same(&output.fast_frequency, round.fast_frequency());
            same(&output.slow_frequency, round.slow_frequency());
            same(&output.spin, round.spin());
            assert_eq!(output.mean_squared_yaw, round.mean_squared_yaw());
            assert_eq!(output.effective_squared_yaw, round.effective_squared_yaw());
            assert_eq!(
                output.zero_yaw_overturning_moment,
                round.zero_yaw_overturning_moment()
            );
            assert_eq!(output.notes.len(), round.notes().len());
        }
        assert_eq!(
            data.tracer_drag_rounds.len(),
            projectile.tracer_drag_rounds().len()
        );
        assert_eq!(data.notes.len(), projectile.notes().len());
        for (output, note) in data.notes.iter().zip(projectile.notes()) {
            assert_eq!(
                (output.table, output.round, output.text),
                (note.table(), note.round(), note.text())
            );
        }
        assert_eq!(
            data.yaw_drag_coefficient
                .map(|c| (c.supersonic, c.subsonic)),
            projectile
                .yaw_drag_coefficient()
                .map(|c| (c.supersonic(), c.subsonic()))
        );
        assert_eq!(
            data.overturning_moment_cubic_coefficient
                .map(|c| (c.supersonic, c.subsonic)),
            projectile
                .overturning_moment_cubic_coefficient()
                .map(|c| (c.supersonic(), c.subsonic()))
        );
        assert_eq!(data.repeat_shot_mach_width, 0.05);
        let Ok(moment) = projectile.nodes(Coefficient::OverturningMoment) else {
            assert!(data.nodes.is_none());
            continue;
        };
        let lift = projectile.nodes(Coefficient::LiftForce).unwrap();
        let nodes = data.nodes.as_ref().unwrap();
        assert_eq!(nodes.overturning_moment.len(), moment.len());
        assert_eq!(nodes.lift_force.len(), lift.len());
        for (outputs, expected) in [
            (&nodes.overturning_moment, &moment),
            (&nodes.lift_force, &lift),
        ] {
            for (output, node) in outputs.iter().zip(expected) {
                assert_eq!(output.mach, node.mach());
                assert_eq!(output.value, node.value());
                assert_eq!(output.count, node.count());
                assert_eq!(output.lowest, node.lowest());
                assert_eq!(output.highest, node.highest());
                assert_eq!(output.lowest_mach, node.lowest_mach());
                assert_eq!(output.highest_mach, node.highest_mach());
                assert_eq!(output.rounds, node.round_labels().collect::<Vec<_>>());
                assert_eq!(
                    output.largest_effective_squared_yaw,
                    node.largest_effective_squared_yaw()
                );
                assert_eq!(output.largest_total_yaw, node.largest_total_yaw().radians());
            }
        }
    }
}

/// The shape of the object, with values typed from the reports:
/// BRL-MR-3733 Table 4 (round 12135: Mach 2.219, 6.24 degrees, C_D .3995,
/// C_Mα 2.61; round 12130: C_Lα dashes), BRL-MR-3476 Table 6 (round
/// 16247: φ′_F not legible) and BRL-MR-3810 Table 8 (round 17089: yaw
/// printed as a star).
#[test]
fn the_serialized_object_has_the_documented_shape() {
    let data = serde_json::to_value(reference_data("sierra168International").unwrap()).unwrap();
    assert_eq!(data["id"], "sierra168International");
    assert_eq!(data["name"], "168 Grain Sierra International");
    assert_eq!(data["source"]["reportNumber"], "BRL-MR-3733");
    assert_eq!(data["source"]["dticAccession"], "ADA205633");
    assert_eq!(data["physicalCharacteristics"]["mass"], 0.01089);
    assert_eq!(data["physicalCharacteristics"]["tableName"], "168 Sierra");
    let round = &data["rounds"][0];
    assert_eq!(round["label"], "12135");
    assert_eq!(round["earlierFiring"], false);
    assert_eq!(round["mach"], 2.219);
    assert_eq!(round["printedMach"], json!({"value": 2.219, "decimals": 3}));
    assert_eq!(
        round["printedTotalYawDegrees"],
        json!({"value": 6.24, "decimals": 2})
    );
    assert!((round["totalYaw"].as_f64().unwrap().to_degrees() - 6.24).abs() < 1e-13);
    assert_eq!(
        round["drag"],
        json!({"status": "printed", "value": 0.3995, "decimals": 4})
    );
    assert_eq!(
        round["overturningMoment"],
        json!({"status": "printed", "value": 2.61, "decimals": 2})
    );
    assert_eq!(round["notes"][0]["table"], 7);
    assert_eq!(
        data["rounds"][1]["liftForce"],
        json!({"status": "notGiven", "value": null, "decimals": null})
    );
    assert_eq!(
        data["overturningMomentCubicCoefficient"],
        json!({"supersonic": -4.4, "subsonic": -4.3})
    );
    assert_eq!(data["yawDragCoefficient"], json!(null));
    assert_eq!(data["tracerDragRounds"], json!([]));
    let node = &data["nodes"]["overturningMoment"][0];
    assert_eq!(node["rounds"], json!(["13941", "13936"]));
    assert_eq!(node["yawReduction"]["kind"], "reducedToZeroYaw");
    assert_eq!(node["yawReduction"]["totalYaw"], json!(null));
    // BRL-MR-3733 Table 4: rounds 13941 and 13936 flew at 4.65 and 3.73
    // degrees.
    assert!((node["largestTotalYaw"].as_f64().unwrap().to_degrees() - 4.65).abs() < 1e-13);
    assert_eq!(
        data["nodes"]["liftForce"][0]["yawReduction"]["kind"],
        "noSignificantYawDependenceReported"
    );

    let m856 = serde_json::to_value(reference_data("tracerM856").unwrap()).unwrap();
    let round = m856["rounds"]
        .as_array()
        .unwrap()
        .iter()
        .find(|round| round["label"] == "16247")
        .unwrap();
    assert_eq!(
        round["fastFrequency"],
        json!({"status": "illegible", "value": null, "decimals": null})
    );
    assert_eq!(round["effectiveSquaredYaw"], json!(null));
    assert_eq!(
        m856["yawDragCoefficient"],
        json!({"supersonic": 5.7, "subsonic": 6.4})
    );

    let m33 = serde_json::to_value(reference_data("ballM33").unwrap()).unwrap();
    let reduction = &m33["nodes"]["liftForce"][0]["yawReduction"];
    assert_eq!(reduction["kind"], "rangeValuesBelow");
    assert!((reduction["totalYaw"].as_f64().unwrap().to_degrees() - 6.0).abs() < 1e-13);

    let live = serde_json::to_value(reference_data("apitM20LiveTracer").unwrap()).unwrap();
    assert_eq!(live["nodes"], json!(null));
    assert_eq!(live["rounds"], json!([]));
    let rows = live["tracerDragRounds"].as_array().unwrap();
    assert_eq!(rows.len(), 14);
    assert_eq!(rows[0]["label"], "30461");
    assert_eq!(
        rows[0]["rangeDrag"],
        json!({"value": 0.2748, "decimals": 4})
    );
    assert_eq!(
        rows[0]["zeroYawDrag"],
        json!({"value": 0.274, "decimals": 3})
    );
    let starred = rows.iter().find(|row| row["label"] == "17089").unwrap();
    assert_eq!(starred["totalYaw"], json!(null));
    assert_eq!(starred["printedTotalYawDegrees"], json!(null));
}

/// Reads an object the way the binding reads a JavaScript object: into a
/// [`Value`] tree first, then into the typed input. The object is passed
/// as a tree, not as text, so that every number arrives bit for bit (as it
/// does from JavaScript).
fn read<T: for<'de> Deserialize<'de>>(object: serde_json::Value) -> T {
    let tree = Value::deserialize(object).unwrap();
    T::deserialize(tree).unwrap()
}

#[test]
fn the_spin_object_reads_back_as_the_spin_properties_of_the_data_crate() {
    for (direction, name) in [
        (TwistDirection::Right, "right"),
        (TwistDirection::Left, "left"),
    ] {
        let twist = TwistInput {
            length: 0.3048,
            direction,
        };
        for (id, projectile) in IDS.iter().zip(ReferenceProjectile::all()) {
            if *projectile == ReferenceProjectile::ApitM20LiveTracer {
                continue;
            }
            let output = reference_spin_properties(id, &twist).unwrap();
            assert_eq!(output.twist.direction, name);
            assert_eq!(output.overturning_moment.interpolation, "linear");
            let input: SpinInput = read(serde_json::to_value(&output).unwrap());
            let length = Length::from_meters(0.3048);
            let core_twist = if name == "right" {
                Twist::right_hand(length).unwrap()
            } else {
                Twist::left_hand(length).unwrap()
            };
            assert_eq!(
                input.build().unwrap(),
                projectile.spin_properties(core_twist).unwrap()
            );
        }
    }
}

#[test]
fn errors_keep_their_kind_and_fields() {
    let twist = TwistInput {
        length: 0.3048,
        direction: TwistDirection::Right,
    };
    let unknown = reference_data("m118").unwrap_err();
    assert!(matches!(unknown, BindingError::InvalidInput(_)));
    let object = ErrorObject::from(&unknown);
    assert_eq!(object.kind, "InvalidInput");
    for id in IDS {
        assert!(object.message.contains(id));
    }
    assert!(matches!(
        reference_spin_properties("M118Match", &twist),
        Err(BindingError::InvalidInput(_))
    ));

    let error = reference_spin_properties("apitM20LiveTracer", &twist).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "ReferenceDataNotAvailable");
    assert_eq!(object.projectile, Some("APIT, M20 (Live Tracer)"));
    assert!(object.quantity.is_some() && object.reason.is_some());
    assert!(object.message.contains("APIT, M20 (Live Tracer)"));

    let flat = TwistInput {
        length: 0.0,
        direction: TwistDirection::Right,
    };
    let object = ErrorObject::from(&reference_spin_properties("ballM33", &flat).unwrap_err());
    assert_eq!(object.kind, "InvalidParameter");
}

/// The sketch dimensions are those of the data crate.
#[test]
fn the_external_shape_carries_what_the_data_crate_returns() {
    use openballistics_wasm::reference::reference_external_shape;

    for (id, projectile) in IDS.iter().zip(ReferenceProjectile::all()) {
        let output = reference_external_shape(id).unwrap();
        let shape = projectile.external_shape();
        assert_eq!(output.figure, shape.figure());
        assert_eq!(output.page, shape.page());
        assert_eq!(output.total_length_calibers, shape.total_length_calibers());
        assert_eq!(output.nose_length_calibers, shape.nose_length_calibers());
        assert_eq!(output.ogive_radius_calibers, shape.ogive_radius_calibers());
        assert_eq!(
            output.meplat_diameter_calibers,
            shape.meplat_diameter_calibers()
        );
        assert_eq!(
            output.boattail_length_calibers,
            shape.boattail_length_calibers()
        );
        assert_eq!(
            output.boattail_angle,
            shape.boattail_angle().map(|angle| angle.radians())
        );
        assert_eq!(
            output.center_of_gravity_from_nose_calibers,
            projectile
                .physical_characteristics()
                .center_of_gravity_from_nose_calibers(&shape)
        );
    }
    // BRL-MR-3733, Figure 5, p. 13 and Table 1: 3.98 − 1.54 = 2.44.
    let object =
        serde_json::to_value(reference_external_shape("sierra168International").unwrap()).unwrap();
    assert_eq!(object["figure"], 5);
    assert_eq!(object["totalLengthCalibers"], 3.98);
    assert_eq!(object["centerOfGravityFromNoseCalibers"], 2.44);
    assert!(matches!(
        reference_external_shape("sierra168"),
        Err(BindingError::InvalidInput(_))
    ));
}

/// Borrowed coefficients are those of the data crate, and the tables read
/// back through the spin input with their origin.
#[test]
fn borrowed_coefficients_carry_what_the_data_crate_returns() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics::stability::{CoefficientKind, CoefficientOrigin};
    use openballistics_data::OwnProjectile;
    use openballistics_wasm::analysis::CoefficientTermInput;
    use openballistics_wasm::input::CoefficientTableInput;
    use openballistics_wasm::reference::{
        OwnProjectileInput, borrow_coefficients, borrowed_node_scatter_uncertainties,
    };

    // Illustrative body.
    let own_json = json!({
        "geometry": {
            "referenceDiameter": 0.007_823_2, "totalLength": 4.0, "noseLength": 2.25,
            "headshape": 0.95, "boundaryLayer": "laminarTurbulent",
            "boattailLength": 0.55, "baseDiameter": 0.78, "meplatDiameter": 0.22
        },
        "centerOfGravityFromBase": 1.6 * 0.007_823_2
    });
    let own_input: OwnProjectileInput = read(own_json);
    let own = OwnProjectile::new(
        ProjectileGeometry::new(
            Length::from_meters(0.007_823_2),
            4.0,
            2.25,
            0.95,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_boattail(0.55, 0.78)
        .unwrap()
        .with_meplat_diameter(0.22)
        .unwrap(),
        Length::from_meters(1.6 * 0.007_823_2),
    )
    .unwrap();

    for (id, projectile) in IDS.iter().zip(ReferenceProjectile::all()) {
        if *projectile == ReferenceProjectile::ApitM20LiveTracer {
            let object = ErrorObject::from(&borrow_coefficients(id, &own_input).unwrap_err());
            assert_eq!(object.kind, "ReferenceDataNotAvailable");
            continue;
        }
        let core = projectile.borrow_for(&own).unwrap();
        let output = borrow_coefficients(id, &own_input).unwrap();
        assert_eq!(output.reference, *id);
        assert_eq!(output.reference_name, projectile.name());
        assert_eq!(output.shift, core.shift().calibers());
        assert_eq!(
            output.mach_range,
            [core.mach_range().0, core.mach_range().1]
        );
        assert_eq!(output.within_study_span, core.within_study_span());
        assert_eq!(output.warnings.len(), core.warnings().len());
        assert_eq!(
            output.own_ogive_radius_calibers,
            own.ogive_radius_calibers()
        );
        let differences = core.differences();
        assert_eq!(
            output.differences.total_length_calibers,
            differences.total_length_calibers()
        );
        assert_eq!(
            output.differences.boattail_angle,
            differences.boattail_angle().map(|angle| angle.radians())
        );
        assert_eq!(
            output.differences.ogive_radius_calibers,
            differences.ogive_radius_calibers()
        );
        assert_eq!(
            output.differences.center_of_gravity_shift,
            core.shift().calibers()
        );
        assert_eq!(
            output.nodes.lift_force.len(),
            core.nodes(Coefficient::LiftForce).len()
        );
        assert_eq!(
            output.nodes.overturning_moment.len(),
            core.nodes(Coefficient::OverturningMoment).len()
        );

        // The three tables read back as the data crate's, origin included.
        let object = serde_json::to_value(&output).unwrap();
        for (key, table) in [
            ("liftForce", core.lift_force_table()),
            ("overturningMoment", core.overturning_moment_table()),
            ("normalForce", core.normal_force_table()),
        ] {
            let input: CoefficientTableInput = read(object[key].clone());
            assert_eq!(&input.build().unwrap(), table, "{id} {key}");
        }
        assert_eq!(
            object["liftForce"]["origin"],
            json!({ "kind": "borrowed", "reference": projectile.name() })
        );
        // The normal force of the borrowing is marked too, so that a
        // transfer repeated with it is.
        assert_eq!(
            object["normalForce"]["origin"],
            json!({ "kind": "borrowed", "reference": projectile.name() })
        );

        // Set on a spin object, they are reported as borrowed.
        let twist = TwistInput {
            length: 0.3048,
            direction: TwistDirection::Right,
        };
        let mut spin =
            serde_json::to_value(reference_spin_properties(id, &twist).unwrap()).unwrap();
        spin["liftForce"] = object["liftForce"].clone();
        spin["overturningMoment"] = object["overturningMoment"].clone();
        let spin: SpinInput = read(spin);
        let spin = spin.build().unwrap();
        for kind in [
            CoefficientKind::LiftForce,
            CoefficientKind::OverturningMoment,
        ] {
            assert_eq!(
                spin.coefficient_origin(kind),
                Some(&CoefficientOrigin::Borrowed {
                    reference: projectile.name().into()
                })
            );
        }

        // The terms of the node scatter, in the shape of the analysis
        // input, are the data crate's.
        let core_terms = core.node_scatter_uncertainties(0.1, 0.05).unwrap();
        let terms = borrowed_node_scatter_uncertainties(id, &own_input, 0.1, 0.05).unwrap();
        assert_eq!(terms.len(), core_terms.terms().len());
        for (term, core_term) in terms.iter().zip(core_terms.terms()) {
            let term: CoefficientTermInput = read(serde_json::to_value(term).unwrap());
            assert_eq!(term.members.len(), core_term.members().len());
            for (member, (kind, uncertainty)) in term.members.iter().zip(core_term.members()) {
                assert_eq!(member.coefficient.build(), *kind);
                assert_eq!(&member.uncertainty.build().unwrap(), uncertainty);
            }
        }
        let object = ErrorObject::from(
            &borrowed_node_scatter_uncertainties(id, &own_input, 0.0, 0.05).unwrap_err(),
        );
        assert_eq!(object.kind, "InvalidParameter");
    }

    // The warnings are tagged objects with their values.
    let output = borrow_coefficients("ballM33", &own_input).unwrap();
    let warnings = serde_json::to_value(&output.warnings).unwrap();
    let kinds: Vec<&str> = warnings
        .as_array()
        .unwrap()
        .iter()
        .map(|warning| warning["kind"].as_str().unwrap())
        .collect();
    assert!(kinds.contains(&"differentDiameter"));
    assert!(kinds.contains(&"referenceNodesNotReducedToZeroYaw"));
    assert!(kinds.contains(&"largestNodeGap"));
    assert!(!kinds.contains(&"other"));
    let total = warnings
        .as_array()
        .unwrap()
        .iter()
        .find(|warning| warning["kind"] == "totalLengthDifferenceOutsideStudy")
        .unwrap();
    // 4.00 − 4.46 calibres against a span of 0.33.
    assert!((total["difference"].as_f64().unwrap() + 0.46).abs() < 1e-12);
    assert_eq!(total["studySpan"], 0.33);
    let gap = warnings
        .as_array()
        .unwrap()
        .iter()
        .find(|warning| warning["kind"] == "largestNodeGap")
        .unwrap();
    assert!(gap["coefficient"] == "overturningMoment" || gap["coefficient"] == "liftForce");
    assert!(gap["from"].as_f64().unwrap() < gap["to"].as_f64().unwrap());

    // A centre of gravity outside the body.
    let outside: OwnProjectileInput = read(json!({
        "geometry": {
            "referenceDiameter": 0.007_823_2, "totalLength": 4.0, "noseLength": 2.25,
            "headshape": 0.95, "boundaryLayer": "laminarTurbulent"
        },
        "centerOfGravityFromBase": 0.05
    }));
    let object =
        ErrorObject::from(&borrow_coefficients("sierra168International", &outside).unwrap_err());
    assert_eq!(object.kind, "InvalidParameter");
    assert_eq!(object.parameter, Some("centre of gravity from the base"));
    assert!(matches!(
        borrow_coefficients("sierra168", &own_input),
        Err(BindingError::InvalidInput(_))
    ));
}
