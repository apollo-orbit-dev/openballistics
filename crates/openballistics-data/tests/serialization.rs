// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! The serialized form of the data (feature `serde`). The expected
//! values are the printed numbers of the reports, typed here from their
//! tables: BRL-MR-3733 Tables 1, 4 and 7 (round 12135 and round 12151)
//! and BRL-MR-3810 Table 8 (rounds 30461 and 17089).

use openballistics_data::{Coefficient, ReferenceProjectile};
use serde_json::{Value, json};

#[test]
fn a_round_serializes_with_the_state_of_every_cell() {
    let bullet = ReferenceProjectile::Sierra168International;
    let round = serde_json::to_value(bullet.rounds()[0]).unwrap();
    assert_eq!(round["label"], "12135");
    assert_eq!(round["number"], 12135);
    assert_eq!(round["earlier_firing"], false);
    assert_eq!(round["mach"], json!({"value": 2.219, "decimals": 3}));
    assert_eq!(
        round["total_yaw_degrees"],
        json!({"value": 6.24, "decimals": 2})
    );
    assert_eq!(
        round["drag"],
        json!({"Printed": {"value": 0.3995, "decimals": 4}})
    );
    assert_eq!(
        round["overturning_moment"],
        json!({"Printed": {"value": 2.61, "decimals": 2}})
    );
    assert_eq!(
        round["fast_damping_rate"],
        json!({"Printed": {"value": -0.000134, "decimals": 6}})
    );
    assert_eq!(
        round["spin"],
        json!({"Printed": {"value": 0.171, "decimals": 3}})
    );
    // Hand values of `reductions_and_nodes.rs`.
    assert!((round["effective_squared_yaw"].as_f64().unwrap() - 0.014_039_821_1).abs() < 1e-10);
    assert!((round["zero_yaw_overturning_moment"].as_f64().unwrap() - 2.671_775_2).abs() < 1e-7);
    assert_eq!(round["notes"][0]["table"], 7);
    assert_eq!(round["notes"][0]["round"], "12135");

    // Round 12151: the damping rates are printed as dashes.
    let round = serde_json::to_value(bullet.rounds()[8]).unwrap();
    assert_eq!(round["label"], "12151");
    assert_eq!(round["fast_damping_rate"], "NotGiven");
    assert_eq!(round["lift_force"], "NotGiven");
    assert_eq!(round["notes"], json!([]));

    // An illegible cell (BRL-MR-3476 Table 6, round 16247, φ′_F) and what
    // depends on it.
    let round = ReferenceProjectile::TracerM856
        .rounds()
        .iter()
        .find(|round| round.label() == "16247")
        .unwrap();
    let round = serde_json::to_value(round).unwrap();
    assert_eq!(round["fast_frequency"], "Illegible");
    assert_eq!(round["spin"], "NotGiven");
    assert_eq!(round["effective_squared_yaw"], Value::Null);
    assert_eq!(round["zero_yaw_overturning_moment"], Value::Null);
}

#[test]
fn physical_characteristics_serialize_in_si_units() {
    let bullet = ReferenceProjectile::Sierra168International;
    let physical = serde_json::to_value(bullet.physical_characteristics()).unwrap();
    // Table 1: 7.82 mm, 10.89 g, 1.54 cal, .722 and 5.38 g·cm².
    assert_eq!(
        physical,
        json!({
            "table_name": "168 Sierra",
            "reference_diameter": 0.00782,
            "mass": 0.01089,
            "center_of_gravity_calibers": 1.54,
            "center_of_gravity_from_base": 0.0120428,
            "axial_moment_of_inertia": 7.22e-8,
            "transverse_moment_of_inertia": 5.38e-7,
        })
    );
    assert_eq!(
        serde_json::to_value(bullet).unwrap(),
        "Sierra168International"
    );
    let source = serde_json::to_value(bullet.source()).unwrap();
    assert_eq!(source["report_number"], "BRL-MR-3733");
    assert_eq!(source["year"], 1988);
    assert_eq!(source["dtic_accession"], "ADA205633");
    assert_eq!(
        serde_json::to_value(bullet.overturning_moment_cubic_coefficient().unwrap()).unwrap(),
        json!({"supersonic": -4.4, "subsonic": -4.3})
    );
}

#[test]
fn nodes_and_tracer_rounds_serialize() {
    let bullet = ReferenceProjectile::Sierra168International;
    let nodes = bullet.nodes(Coefficient::LiftForce).unwrap();
    // The top node: rounds 12136 and 12135, both C_Lα 2.69, Mach 2.202
    // and 2.219 (mean 2.2105).
    let node = serde_json::to_value(&nodes[5]).unwrap();
    assert_eq!(node["coefficient"], "LiftForce");
    assert_eq!(node["mach"], 2.2105);
    assert_eq!(node["value"], 2.69);
    assert_eq!(node["count"], 2);
    assert_eq!(node["lowest"], 2.69);
    assert_eq!(node["highest_mach"], 2.219);
    assert_eq!(node["rounds"], json!(["12136", "12135"]));
    // Table 4: 6.95 and 6.24 degrees.
    assert!((node["largest_total_yaw"].as_f64().unwrap().to_degrees() - 6.95).abs() < 1e-13);
    assert_eq!(node["yaw_reduction"], "NoSignificantYawDependenceReported");
    let moment = bullet.nodes(Coefficient::OverturningMoment).unwrap();
    assert_eq!(
        serde_json::to_value(&moment[0]).unwrap()["yaw_reduction"],
        "ReducedToZeroYaw"
    );
    let caliber_50 = ReferenceProjectile::BallM33
        .nodes(Coefficient::LiftForce)
        .unwrap();
    let reduction = &serde_json::to_value(&caliber_50[0]).unwrap()["yaw_reduction"];
    let limit = reduction["RangeValuesBelow"]["total_yaw"].as_f64().unwrap();
    assert!((limit.to_degrees() - 6.0).abs() < 1e-13);

    let tracer = ReferenceProjectile::ApitM20LiveTracer.tracer_drag_rounds();
    assert_eq!(
        serde_json::to_value(tracer[0]).unwrap(),
        json!({
            "label": "30461",
            "mach": {"value": 2.502, "decimals": 3},
            "total_yaw_degrees": {"value": 0.31, "decimals": 2},
            "range_drag": {"value": 0.2748, "decimals": 4},
            "zero_yaw_drag": {"value": 0.274, "decimals": 3},
        })
    );
    assert_eq!(
        serde_json::to_value(tracer[3]).unwrap()["total_yaw_degrees"],
        Value::Null
    );
}

#[test]
fn external_shapes_serialize_in_calibers_and_radians() {
    // BRL-MR-3733, Figure 5, p. 13: 3.98, 2.26, 7.00 R, 0.25, 0.51, 13°.
    let shape =
        serde_json::to_value(ReferenceProjectile::Sierra168International.external_shape()).unwrap();
    assert_eq!(shape["figure"], 5);
    assert_eq!(shape["page"], 13);
    assert_eq!(shape["total_length_calibers"], 3.98);
    assert_eq!(shape["nose_length_calibers"], 2.26);
    assert_eq!(shape["ogive_radius_calibers"], 7.0);
    assert_eq!(shape["meplat_diameter_calibers"], 0.25);
    assert_eq!(shape["boattail_length_calibers"], 0.51);
    assert!((shape["boattail_angle"].as_f64().unwrap().to_degrees() - 13.0).abs() < 1e-13);
    // BRL-MR-3476, Figure 3, p. 21: no meplat diameter and no boattail
    // angle on the sketch.
    let shape = serde_json::to_value(ReferenceProjectile::TracerL110.external_shape()).unwrap();
    assert_eq!(shape["meplat_diameter_calibers"], Value::Null);
    assert_eq!(shape["boattail_angle"], Value::Null);
    assert_eq!(shape["ogive_radius_calibers"], 8.4);
}

/// Borrowed coefficients serialize with what a reader needs to see where
/// they came from: the reference, the shift, the differences, the
/// warnings, and tables marked with the reference's printed name.
#[test]
fn borrowed_coefficients_serialize_with_their_origin() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics::units::Length;
    use openballistics_data::OwnProjectile;

    // Illustrative body: the dimensions of Figure 5 of BRL-MR-3733 with a
    // tangent ogive and a centre of gravity 1.5 calibres from the base
    // (the reference's is 1.54), so the shift is 0.04 calibre toward the
    // tail.
    let geometry = ProjectileGeometry::new(
        Length::from_millimeters(7.82),
        3.98,
        2.26,
        1.0,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_meplat_diameter(0.25)
    .unwrap()
    .with_boattail(0.51, 0.76)
    .unwrap();
    let own = OwnProjectile::new(geometry, Length::from_millimeters(1.5 * 7.82)).unwrap();
    let borrowed = ReferenceProjectile::Sierra168International
        .borrow_for(&own)
        .unwrap();
    let value = serde_json::to_value(&borrowed).unwrap();
    assert_eq!(value["reference"], "Sierra168International");
    assert!((value["shift"]["calibers"].as_f64().unwrap() - 0.04).abs() < 1e-12);
    let name = json!({"Borrowed": {"reference": "168 Grain Sierra International"}});
    assert_eq!(value["lift_force"]["origin"], name);
    assert_eq!(value["overturning_moment"]["origin"], name);
    // The normal force is offered for the caller's projectile with the
    // other two, and marked like them.
    assert_eq!(value["normal_force"]["origin"], name);
    let differences = &value["differences"];
    assert_eq!(differences["total_length"], 0.0);
    assert!(
        (differences["center_of_gravity_shift"]["calibers"]
            .as_f64()
            .unwrap()
            - 0.04)
            .abs()
            < 1e-12
    );
    assert!(value["warnings"].as_array().unwrap().len() >= 2);
    assert!(value.get("lift_force_knots").is_none());
    assert_eq!(
        value["lift_force_nodes"].as_array().unwrap().len(),
        borrowed
            .nodes(openballistics_data::Coefficient::LiftForce)
            .len()
    );
}
