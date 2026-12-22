// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

//! The tables as shipped against the printed reports: row counts, the sum
//! of every column, individual cells, the cells given as illegible, the
//! consistency relations between the printed columns, and the physical
//! characteristics against values printed elsewhere.
//!
//! Origin of the expected values: the counts and sums of `expected` come
//! from a computation independent of this crate (see that file); the
//! individual cells below
//! were typed from the tables of the reports, with the table and round
//! named beside each; the relations are those that hold between the
//! printed columns by the definitions in the reports' lists of symbols.

mod expected;

use openballistics::units::Length;
use openballistics_data::{Cell, Coefficient, ReferenceProjectile, Round};

use ReferenceProjectile::{
    ApiM8, ApitM20BurntTracer, ApitM20LiveTracer, BallM33, BallM855, BallSs109, M118Match,
    Sierra168International, Sierra190Matchking, TracerL110, TracerM856,
};

fn named(name: &str) -> ReferenceProjectile {
    *ReferenceProjectile::all()
        .iter()
        .find(|projectile| projectile.name() == name)
        .unwrap()
}

fn round(projectile: ReferenceProjectile, label: &str) -> &'static Round {
    let mut found = projectile
        .rounds()
        .iter()
        .filter(|round| round.label() == label);
    let round = found.next().unwrap();
    assert!(found.next().is_none(), "label {label} is not unique");
    round
}

fn cell(round: &Round, column: &str) -> Cell {
    match column {
        "drag" => round.drag(),
        "overturning_moment" => round.overturning_moment(),
        "lift_force" => round.lift_force(),
        "magnus_moment" => round.magnus_moment(),
        "pitch_damping" => round.pitch_damping(),
        "normal_force_center_of_pressure" => round.normal_force_center_of_pressure(),
        "gyroscopic_stability" => round.gyroscopic_stability(),
        "dynamic_stability" => round.dynamic_stability(),
        "fast_damping_rate" => round.fast_damping_rate(),
        "slow_damping_rate" => round.slow_damping_rate(),
        "fast_yaw_amplitude" => round.fast_yaw_amplitude(),
        "slow_yaw_amplitude" => round.slow_yaw_amplitude(),
        "fast_frequency" => round.fast_frequency(),
        "slow_frequency" => round.slow_frequency(),
        "spin" => round.spin(),
        other => panic!("unknown column {other}"),
    }
}

/// The printed value and number of decimals of a cell.
fn printed(cell: Cell) -> (f64, u8) {
    let printed = cell.printed().unwrap();
    (printed.value(), printed.decimals())
}

#[test]
fn every_projectile_is_listed_once_with_its_report() {
    let all = ReferenceProjectile::all();
    assert_eq!(all.len(), 11);
    assert_eq!(expected::ROUND_COUNTS.len(), 11);
    for (index, projectile) in all.iter().enumerate() {
        assert!(!all[..index].contains(projectile));
    }
    for projectile in [M118Match, Sierra190Matchking, Sierra168International] {
        let source = projectile.source();
        assert_eq!(source.report_number(), "BRL-MR-3733");
        assert_eq!(source.year(), 1988);
        assert_eq!(source.dtic_accession(), "ADA205633");
    }
    for projectile in [BallM33, ApiM8, ApitM20BurntTracer, ApitM20LiveTracer] {
        let source = projectile.source();
        assert_eq!(source.report_number(), "BRL-MR-3810");
        assert_eq!(source.year(), 1990);
        assert_eq!(source.dtic_accession(), "ADA219106");
    }
    for projectile in [BallSs109, BallM855, TracerL110, TracerM856] {
        let source = projectile.source();
        assert_eq!(source.report_number(), "BRL-MR-3476");
        assert_eq!(source.year(), 1985);
        assert_eq!(source.dtic_accession(), "ADA162133");
    }
    for projectile in all {
        let source = projectile.source();
        assert_eq!(source.author(), "Robert L. McCoy");
        assert!(source.citation().contains(source.report_number()));
        assert!(source.citation().contains(source.title()));
        assert!(source.citation().contains(source.dtic_accession()));
        assert!(source.citation().contains(source.month()));
    }
}

/// Row counts: BRL-MR-3733 Tables 2–7 hold 11, 12 and 16 rounds;
/// BRL-MR-3810 Tables 2–7 hold 16, 24 and 12, and Table 8 14 rows;
/// BRL-MR-3476 Tables 3 and 5 hold 12 SS-109 and 7 M855 rounds, Tables 4
/// and 6 7 L110 and 9 M856 rounds.
#[test]
fn row_counts_match_the_printed_tables() {
    for &(name, count) in expected::ROUND_COUNTS {
        assert_eq!(named(name).rounds().len(), count, "{name}");
    }
    let total: usize = ReferenceProjectile::all()
        .iter()
        .map(|projectile| projectile.rounds().len())
        .sum();
    assert_eq!(total, 39 + 52 + 35);
    for projectile in ReferenceProjectile::all() {
        let tracer_rows = projectile.tracer_drag_rounds().len();
        assert_eq!(
            tracer_rows,
            if *projectile == ApitM20LiveTracer {
                14
            } else {
                0
            }
        );
        for round in projectile.rounds() {
            assert_eq!(round.projectile(), *projectile);
        }
    }
}

/// Every column of every projectile: how many cells are printed, not
/// given and illegible, and the sum of the printed values.
#[test]
fn column_sums_match_the_independent_values() {
    assert_eq!(expected::COLUMNS.len(), 10 * 15);
    for column in expected::COLUMNS {
        let rounds = named(column.projectile).rounds();
        let cells: Vec<Cell> = rounds
            .iter()
            .map(|round| cell(round, column.column))
            .collect();
        let count = |wanted: fn(&Cell) -> bool| cells.iter().filter(|cell| wanted(cell)).count();
        let context = format!("{} {}", column.projectile, column.column);
        assert_eq!(
            count(|cell| matches!(cell, Cell::Printed(_))),
            column.printed,
            "{context}"
        );
        assert_eq!(
            count(|cell| matches!(cell, Cell::NotGiven)),
            column.not_given,
            "{context}"
        );
        assert_eq!(
            count(|cell| matches!(cell, Cell::Illegible)),
            column.illegible,
            "{context}"
        );
        let sum: f64 = cells.iter().filter_map(Cell::value).sum();
        // The sums are of at most 24 numbers of size up to 20: the
        // rounding of the additions is far below 1e-12.
        assert!(
            (sum - column.sum).abs() <= 1e-12,
            "{context}: {sum} vs {}",
            column.sum
        );
    }
    for &(name, mach, yaw) in expected::MACH_AND_YAW_SUMS {
        let rounds = named(name).rounds();
        let mach_sum: f64 = rounds.iter().map(Round::mach).sum();
        let yaw_sum: f64 = rounds
            .iter()
            .map(|round| round.printed_total_yaw().value())
            .sum();
        assert!((mach_sum - mach).abs() <= 1e-12, "{name}");
        assert!((yaw_sum - yaw).abs() <= 1e-12, "{name}");
        for round in rounds {
            let degrees = round.total_yaw().degrees();
            assert!((degrees - round.printed_total_yaw().value()).abs() <= 1e-13);
            assert_eq!(round.mach(), round.printed_mach().value());
        }
    }
}

/// Individual cells, typed from the tables.
#[test]
fn spot_cells_are_as_printed() {
    // BRL-MR-3733 Table 2 and Table 5, first row (round 13903).
    let r = round(M118Match, "13903");
    assert_eq!(r.number(), 13903);
    assert!(!r.earlier_firing());
    assert_eq!(
        (r.printed_mach().value(), r.printed_mach().decimals()),
        (2.191, 3)
    );
    assert_eq!(
        (
            r.printed_total_yaw().value(),
            r.printed_total_yaw().decimals()
        ),
        (2.60, 2)
    );
    assert_eq!(printed(r.drag()), (0.3290, 4));
    assert_eq!(printed(r.overturning_moment()), (2.54, 2));
    assert_eq!(printed(r.lift_force()), (2.61, 2));
    assert_eq!(printed(r.magnus_moment()), (0.10, 2));
    assert_eq!(printed(r.pitch_damping()), (-5.81, 2));
    assert_eq!(printed(r.normal_force_center_of_pressure()), (2.66, 2));
    assert_eq!(printed(r.gyroscopic_stability()), (1.81, 2));
    assert_eq!(printed(r.dynamic_stability()), (0.84, 2));
    // Printed as λ × 10³: -.106 and -.065.
    assert_eq!(printed(r.fast_damping_rate()), (-0.000_106, 6));
    assert_eq!(printed(r.slow_damping_rate()), (-0.000_065, 6));
    assert_eq!(printed(r.fast_yaw_amplitude()), (0.0276, 4));
    assert_eq!(printed(r.slow_yaw_amplitude()), (0.0316, 4));
    assert_eq!(printed(r.fast_frequency()), (0.0161, 4));
    assert_eq!(printed(r.slow_frequency()), (0.0032, 4));
    assert_eq!(printed(r.spin()), (0.183, 3));
    assert!(r.notes().is_empty());
    // Half a unit of the last printed place.
    assert_eq!(r.drag().printed().unwrap().resolution(), 0.000_05);
    assert_eq!(r.lift_force().printed().unwrap().resolution(), 0.005);

    // BRL-MR-3733 Table 2: rounds 13906 and 13907 print dashes for C_Lα
    // and CP_N.
    let r = round(M118Match, "13906");
    assert_eq!(r.lift_force(), Cell::NotGiven);
    assert_eq!(r.normal_force_center_of_pressure(), Cell::NotGiven);
    assert_eq!(r.lift_force().value(), None);
    assert_eq!(printed(r.magnus_moment()), (-0.17, 2));

    // BRL-MR-3733 Table 6, round 13921: S_d -10.2, one decimal.
    assert_eq!(
        printed(round(Sierra190Matchking, "13921").dynamic_stability()),
        (-10.2, 1)
    );
    // BRL-MR-3733 Table 6, last row (round 13931).
    let r = round(Sierra190Matchking, "13931");
    assert_eq!(r.printed_total_yaw().value(), 18.29);
    assert_eq!(printed(r.fast_yaw_amplitude()), (0.2179, 4));
    assert_eq!(printed(r.slow_yaw_amplitude()), (0.2253, 4));
    assert_eq!(printed(r.spin()), (0.184, 3));

    // BRL-MR-3733 Table 4, round 13959: positive pitch damping 13.84,
    // Magnus moment -1.79; Table 7: S_d dashes, λ_S .387.
    let r = round(Sierra168International, "13959");
    assert_eq!(printed(r.pitch_damping()), (13.84, 2));
    assert_eq!(printed(r.magnus_moment()), (-1.79, 2));
    assert_eq!(r.dynamic_stability(), Cell::NotGiven);
    assert_eq!(printed(r.slow_damping_rate()), (0.000_387, 6));
    // Table 7, round 12129: S_d printed .00.
    assert_eq!(
        printed(round(Sierra168International, "12129").dynamic_stability()),
        (0.0, 2)
    );
    // Table 7, round 12151: S_d -.07 although the damping rates are
    // dashes.
    let r = round(Sierra168International, "12151");
    assert_eq!(printed(r.dynamic_stability()), (-0.07, 2));
    assert_eq!(r.fast_damping_rate(), Cell::NotGiven);
    assert_eq!(printed(r.fast_yaw_amplitude()), (0.0003, 4));

    // BRL-MR-3810 Table 2, round 18907: pitch damping printed 0.8;
    // Table 5: S_d -18.1.
    let r = round(BallM33, "18907");
    assert_eq!(printed(r.pitch_damping()), (0.8, 1));
    assert_eq!(printed(r.dynamic_stability()), (-18.1, 1));
    assert_eq!(printed(r.drag()), (0.3569, 4));
    // Table 2, last row (round 18912).
    let r = round(BallM33, "18912");
    assert_eq!(r.printed_mach().value(), 0.551);
    assert_eq!(printed(r.normal_force_center_of_pressure()), (3.74, 2));
    assert_eq!(printed(r.spin()), (0.209, 3));

    // BRL-MR-3810 Table 3, round 18859: only the drag is printed; Table 6
    // prints its yaw amplitudes only.
    let r = round(ApiM8, "18859");
    assert_eq!(printed(r.drag()), (0.3108, 4));
    assert_eq!(r.overturning_moment(), Cell::NotGiven);
    assert_eq!(r.gyroscopic_stability(), Cell::NotGiven);
    assert_eq!(printed(r.fast_yaw_amplitude()), (0.0038, 4));
    assert_eq!(r.spin(), Cell::NotGiven);
    // Table 3, round 18918 (large yaw): 12.81 degrees, C_D .4985.
    let r = round(ApiM8, "18918");
    assert_eq!(r.printed_total_yaw().value(), 12.81);
    assert_eq!(printed(r.drag()), (0.4985, 4));
    assert_eq!(printed(r.gyroscopic_stability()), (2.08, 2));

    // BRL-MR-3810 Tables 4 and 7, round 13556: pitch damping printed .7,
    // S_d -5.9.
    let r = round(ApitM20BurntTracer, "13556");
    assert_eq!(printed(r.pitch_damping()), (0.7, 1));
    assert_eq!(printed(r.dynamic_stability()), (-5.9, 1));
    assert_eq!(printed(r.slow_frequency()), (0.0043, 4));

    // BRL-MR-3476 Table 3, round 16220, and Table 5.
    let r = round(BallSs109, "16220");
    assert_eq!(r.printed_mach().value(), 2.622);
    assert_eq!(printed(r.drag()), (0.2857, 4));
    assert_eq!(printed(r.lift_force()), (2.82, 2));
    assert_eq!(printed(r.pitch_damping()), (-6.42, 2));
    assert_eq!(printed(r.gyroscopic_stability()), (2.56, 2));
    assert_eq!(printed(r.fast_frequency()), (0.0227, 4));
    // Table 3, round 16243: pitch damping printed 0.0.
    assert_eq!(printed(round(BallM855, "16243").pitch_damping()), (0.0, 1));
    // Table 4, round 16234 (L110): C_Mpα .89, pitch damping -18.6.
    let r = round(TracerL110, "16234");
    assert_eq!(printed(r.magnus_moment()), (0.89, 2));
    assert_eq!(printed(r.pitch_damping()), (-18.6, 1));
    // Table 6, round 16242 (L110): K_F .0001.
    assert_eq!(
        printed(round(TracerL110, "16242").fast_yaw_amplitude()),
        (0.0001, 4)
    );
    // Table 4 and 6, last row (round 16248, M856): only Mach number, yaw,
    // drag and the yaw amplitudes.
    let r = round(TracerM856, "16248");
    assert_eq!(r.printed_total_yaw().value(), 10.04);
    assert_eq!(printed(r.drag()), (0.2847, 4));
    assert_eq!(r.overturning_moment(), Cell::NotGiven);
    assert_eq!(printed(r.slow_yaw_amplitude()), (0.1622, 4));
}

/// BRL-MR-3476 has no spin column: every spin cell is not given.
#[test]
fn rounds_without_a_spin_column_have_no_spin() {
    for projectile in [BallSs109, BallM855, TracerL110, TracerM856] {
        for round in projectile.rounds() {
            assert_eq!(round.spin(), Cell::NotGiven);
        }
    }
}

/// The five cells that cannot be read with certainty are illegible, carry
/// a note, and are the only illegible cells.
#[test]
fn doubtful_cells_are_illegible_and_never_values() {
    let cells = [
        (BallSs109, "14415", "overturning_moment"),
        (TracerM856, "16241", "magnus_moment"),
        (TracerM856, "16247", "fast_frequency"),
        (ApiM8, "18875", "slow_frequency"),
        (ApiM8, "18874", "slow_frequency"),
    ];
    for (projectile, label, column) in cells {
        let r = round(projectile, label);
        assert_eq!(cell(r, column), Cell::Illegible, "{label} {column}");
        assert_eq!(cell(r, column).value(), None);
        assert!(
            r.notes()
                .iter()
                .any(|note| note.text().contains("illegible")),
            "{label}"
        );
    }
    let illegible: usize = expected::COLUMNS
        .iter()
        .map(|column| column.illegible)
        .sum();
    assert_eq!(illegible, cells.len());
    // An illegible frequency leaves the effective squared yaw undefined;
    // an illegible coefficient keeps the round out of the nodes.
    assert_eq!(round(TracerM856, "16247").effective_squared_yaw(), None);
    assert_eq!(round(ApiM8, "18875").effective_squared_yaw(), None);
    assert_eq!(round(ApiM8, "18874").effective_squared_yaw(), None);
    assert!(round(ApiM8, "18875").mean_squared_yaw().is_some());
    let nodes = BallSs109.nodes(Coefficient::OverturningMoment).unwrap();
    assert!(
        nodes
            .iter()
            .all(|node| node.round_labels().all(|label| label != "14415"))
    );
}

/// The cells whose damaged digits were resolved carry the resolved value
/// and a note saying so.
#[test]
fn resolved_cells_carry_their_value_and_a_note() {
    // BRL-MR-3733 Table 3, round 13934: α_t 14.06; round 13915: C_D .4390.
    let r = round(Sierra190Matchking, "13934");
    assert_eq!(r.printed_total_yaw().value(), 14.06);
    assert!(r.notes().iter().any(|note| note.table() == 3));
    let r = round(Sierra190Matchking, "13915");
    assert_eq!(printed(r.drag()), (0.4390, 4));
    assert_eq!(r.notes().len(), 1);
    // Table 7, round 12135: K_F .0622.
    let r = round(Sierra168International, "12135");
    assert_eq!(printed(r.fast_yaw_amplitude()), (0.0622, 4));
    assert_eq!(r.notes()[0].table(), 7);
    assert_eq!(r.notes()[0].round(), Some("12135"));

    // BRL-MR-3810 Table 5: round 18909 and the Mach number .606 of 18911.
    assert!(!round(BallM33, "18909").notes().is_empty());
    let r = round(BallM33, "18911");
    assert_eq!(r.printed_mach().value(), 0.606);
    assert!(!r.notes().is_empty());
    // Table 6: 18922 φ′_F .0191, 18878 φ′_S .0069, 18915 φ′_S .0034,
    // 18935 Mach .892; 18932 λ_F positive .119.
    assert_eq!(printed(round(ApiM8, "18922").fast_frequency()), (0.0191, 4));
    assert_eq!(printed(round(ApiM8, "18878").slow_frequency()), (0.0069, 4));
    assert_eq!(printed(round(ApiM8, "18915").slow_frequency()), (0.0034, 4));
    assert_eq!(round(ApiM8, "18935").printed_mach().value(), 0.892);
    assert_eq!(
        printed(round(ApiM8, "18932").fast_damping_rate()),
        (0.000_119, 6)
    );
    for label in ["18922", "18878", "18915", "18935", "18932"] {
        let notes = round(ApiM8, label).notes();
        assert!(notes.iter().any(|note| note.table() == 6), "{label}");
    }

    // BRL-MR-3476: Table 3 16245(a) C_D .1753, 14414 C_D .2834, 16243
    // Mach .674, 16246 damping "- .22"; Table 5 16243 K_S .0951 and λ_S
    // positive .076; Table 6 16227 φ′_F .0133.
    let r = round(BallSs109, "16245(a)");
    assert_eq!(r.number(), 16245);
    assert_eq!(printed(r.drag()), (0.1753, 4));
    assert!(!r.notes().is_empty());
    let r = round(BallSs109, "14414");
    assert_eq!(printed(r.drag()), (0.2834, 4));
    assert!(!r.notes().is_empty());
    let r = round(BallSs109, "16246");
    assert_eq!(printed(r.pitch_damping()), (-0.22, 2));
    assert!(!r.notes().is_empty());
    assert!(!round(BallSs109, "16220").notes().is_empty());
    let r = round(BallM855, "16243");
    assert_eq!(r.printed_mach().value(), 0.674);
    assert_eq!(printed(r.slow_yaw_amplitude()), (0.0951, 4));
    assert_eq!(printed(r.slow_damping_rate()), (0.000_076, 6));
    assert_eq!(r.notes().len(), 3);
    let r = round(TracerM856, "16227");
    assert_eq!(printed(r.fast_frequency()), (0.0133, 4));
    assert!(!r.notes().is_empty());

    // Every note of a round is also among the notes of its projectile.
    for projectile in ReferenceProjectile::all() {
        let all = projectile.notes();
        for round in projectile.rounds() {
            for note in round.notes() {
                assert!(all.contains(&note));
            }
        }
    }
    // Notes are kept with their own projectile.
    assert_eq!(M118Match.notes().len(), 0);
    assert_eq!(Sierra190Matchking.notes().len(), 2);
    assert_eq!(Sierra168International.notes().len(), 1);
}

/// The printed oddities of BRL-MR-3476 are kept and noted.
#[test]
fn printed_oddities_are_kept() {
    // The M855 round at Mach 1.072 is printed 16238 in Table 3 and 16236
    // in Table 5; the label of Table 3 is kept.
    let r = round(BallM855, "16238");
    assert_eq!(r.printed_mach().value(), 1.072);
    assert_eq!(r.number(), 16238);
    assert!(r.notes().iter().any(|note| note.text().contains("16236")));
    // The SS-109 round of the same number is another round and has no
    // such note.
    let other = round(BallSs109, "16238");
    assert_eq!(other.printed_mach().value(), 1.179);
    assert!(other.notes().is_empty());

    // The three starred rounds of Table 3.
    let starred: Vec<&str> = BallSs109
        .rounds()
        .iter()
        .filter(|round| round.earlier_firing())
        .map(Round::label)
        .collect();
    assert_eq!(starred, ["14414", "14416", "14415"]);
    for projectile in ReferenceProjectile::all() {
        if *projectile != BallSs109 {
            assert!(projectile.rounds().iter().all(|r| !r.earlier_firing()));
        }
    }
    // The text says thirty-six useful rounds; the tables hold 35 rows.
    for projectile in [BallSs109, BallM855, TracerL110, TracerM856] {
        assert!(
            projectile
                .notes()
                .iter()
                .any(|note| note.round().is_none() && note.text().contains("35 rows"))
        );
    }
    let rows: usize = [BallSs109, BallM855, TracerL110, TracerM856]
        .iter()
        .map(|projectile| projectile.rounds().len())
        .sum();
    assert_eq!(rows, 35);
}

/// BRL-MR-3810 Table 8 (tracer-on drag): 14 rows; the first and last as
/// printed; four rows with the star of a very small yaw; and the
/// report's zero-yaw drag coefficient never above its range value.
#[test]
fn tracer_drag_rounds_are_as_printed() {
    let rounds = ApitM20LiveTracer.tracer_drag_rounds();
    assert_eq!(rounds.len(), 14);
    let first = &rounds[0];
    assert_eq!(first.label(), "30461");
    assert_eq!(first.mach(), 2.502);
    assert_eq!(first.printed_total_yaw().unwrap().value(), 0.31);
    assert!((first.total_yaw().unwrap().degrees() - 0.31).abs() < 1e-15);
    assert_eq!(
        (first.range_drag().value(), first.range_drag().decimals()),
        (0.2748, 4)
    );
    assert_eq!(
        (
            first.zero_yaw_drag().value(),
            first.zero_yaw_drag().decimals()
        ),
        (0.274, 3)
    );
    let last = &rounds[13];
    assert_eq!(last.label(), "30473");
    assert_eq!(last.printed_mach().value(), 0.966);
    assert_eq!(last.range_drag().value(), 0.1439);
    assert_eq!(last.zero_yaw_drag().value(), 0.142);
    let split = &rounds[8];
    assert_eq!(split.label(), "30475(a)");
    assert_eq!(split.range_drag().value(), 0.3081);
    assert_eq!(split.zero_yaw_drag().value(), 0.304);

    let starred: Vec<&str> = rounds
        .iter()
        .filter(|round| round.total_yaw().is_none())
        .map(|round| round.label())
        .collect();
    assert_eq!(starred, ["17089", "17159", "17158", "17160"]);
    for round in rounds {
        assert!(round.zero_yaw_drag().value() <= round.range_drag().value());
    }
    // Sums of the columns of Table 8, added by hand from the printed
    // table: Mach 2.502 + 2.497 + 2.478 + 2.430 + 1.882 + 1.533 + 1.528 +
    // 1.525 + 1.015 + 1.007 + .983 + .973 + .967 + .966 = 22.286.
    let mach: f64 = rounds.iter().map(|round| round.mach()).sum();
    assert!((mach - 22.286).abs() < 1e-12);
    // C_D(R): .2748 + .2656 + .2741 + .2759 + .3029 + .3254 + .3293 +
    // .3193 + .3081 + .3028 + .2263 + .1596 + .1603 + .1439 = 3.6683.
    let range_drag: f64 = rounds.iter().map(|round| round.range_drag().value()).sum();
    assert!((range_drag - 3.6683).abs() < 1e-12);
    // C_D0: .274 + .265 + .274 + .275 + .302 + .325 + .329 + .319 + .304 +
    // .302 + .225 + .152 + .158 + .142 = 3.646.
    let zero_yaw: f64 = rounds
        .iter()
        .map(|round| round.zero_yaw_drag().value())
        .sum();
    assert!((zero_yaw - 3.646).abs() < 1e-12);
    assert!(
        ApitM20LiveTracer
            .notes()
            .iter()
            .any(|note| note.table() == 8)
    );
}

/// Relations between the printed columns, with the centre of gravity and
/// moments of inertia of Table 1.
///
/// Each tolerance is the rounding bound of the printed inputs, formed row
/// by row: if the relation holds for the unrounded numbers, the residual
/// of the printed numbers cannot exceed it. A printed number x stands for
/// a value within its half unit δx of the last printed place
/// (`Printed::resolution`); the centre of gravity CG of Table 1 is
/// printed to 0.01 calibre in all three reports, δCG = 0.005.
///
/// - C_Mα = (C_Lα + C_D)(CP_N − CG), from C_Nα ≅ C_Lα + C_D of the lists
///   of symbols and moments taken about the centre of gravity. With
///   N = C_Lα + C_D and δN = δC_Lα + δC_D:
///   - BRL-MR-3810 and BRL-MR-3476, as the moment: the residual
///     N (CP_N − CG) − C_Mα is at most
///     δC_Mα + δN |CP_N − CG| + N (δCP_N + δCG) + δN (δCP_N + δCG).
///     All columns but C_D are printed to 0.01 and N is 2 to 3, so the
///     last term but one dominates: for round 18915 of the API M8
///     (Table 3: C_D .5683, C_Lα 3.40, CP_N 2.50; CG 1.79),
///     N = 3.9683 and CP_N − CG = 0.71, and the bound is
///     0.005 + 0.00505 × 0.71 + 3.9683 × 0.01 + 0.00505 × 0.01 = 0.04832.
///     The largest bounds are 0.049 among the rows of BRL-MR-3810 that
///     the relation covers and 0.043 for BRL-MR-3476; the worst residuals
///     are 0.0257 and 0.0219.
///   - BRL-MR-3733, as the centre of pressure: the residual
///     CG + C_Mα/N − CP_N is at most
///     δCG + δCP_N + δC_Mα/(N − δN) + C_Mα δN/(N (N − δN)),
///     at most 0.021; the worst residual is 0.0076.
/// - S_g = (φ′_F + φ′_S)²/(4 φ′_F φ′_S), from the linear theory
///   (P = φ′_F + φ′_S, M = φ′_F φ′_S, S_g = P²/4M). Write
///   s(F, S) = (F + S)²/(4 F S). Its derivatives are
///   ∂s/∂F = (F + S)(F − S)/(4 F² S) and ∂s/∂S = −(F + S)(F − S)/(4 F S²),
///   so while F > S > 0 it increases with F and decreases with S, and
///   over the box of the two rounded frequencies it is largest at
///   (φ′_F + δφ′_F, φ′_S − δφ′_S) and smallest at
///   (φ′_F − δφ′_F, φ′_S + δφ′_S). The residual s − S_g is therefore at
///   most δS_g plus the larger of the two changes of s from the printed
///   point to those corners (the test checks that the box stays in
///   F > S > 0). φ′_S has only two significant digits, which makes this
///   the loosest relation: for round 16222 of the M855 (Table 5: S_g
///   2.49, φ′_F .0213, φ′_S .0027), s = 0.0240²/(4 × .0213 × .0027) =
///   2.5039, at the upper corner 0.0240²/(4 × .02135 × .00265) = 2.5452,
///   and the bound is 0.005 + 0.0413 = 0.0463. The largest bounds are
///   0.029 (BRL-MR-3733), 0.033 (BRL-MR-3810) and 0.047 (BRL-MR-3476);
///   the worst residuals are 0.0197, 0.0199 and 0.0352.
/// - φ′_F + φ′_S = (I_x/I_y) × spin, where the spin p d/V is printed.
///   With r = I_x/I_y of Table 1, the residual φ′_F + φ′_S − r p is at
///   most δφ′_F + δφ′_S + r δp + (p + δp) δr, where
///   δr = (I_x + δI_x)/(I_y − δI_y) − r. The frequencies are printed to
///   0.0001 and the spin to 0.001. For the M118 (BRL-MR-3733:
///   I_x = .716, I_y = 6.78, so r = 0.10560, δr = 0.00015) and a spin of
///   0.2, that is 0.00005 + 0.00005 + 0.10560 × 0.0005 + 0.2005 × 0.00015
///   = 0.000183. The largest bounds are 2.1e-4 (BRL-MR-3733, I_x to
///   0.001 and I_y to 0.01 g·cm²) and 2.0e-4 (BRL-MR-3810, I_x to 0.01
///   and I_y to 0.1 g·cm²); the worst residuals are 1.31e-4 and 1.51e-4
///   (round 18898).
///
/// The worst residuals and the numbers of rows each relation covers were
/// computed independently of this crate in exact rational arithmetic
/// from the printed tables.
///
/// These relations catch gross errors only. The bounds are several
/// units of the last printed place wide, so a cell that is wrong by one
/// unit of its last place usually passes. Changing one cell of a covered
/// row and testing the centre-of-pressure relation again (the same
/// independent computation, over the 87 covered rows and both signs, 174
/// cases): an error of 0.1 in C_Mα, C_Lα or CP_N is noticed in all 174;
/// an error of 0.01 in CP_N in 29, in C_Lα in 5 and in C_Mα in none; an
/// error of 0.01 in C_D in 5 and of 0.001 in none. The last digit of
/// every cell is carried by the tests of the cells and of the column
/// sums, not by this one.
#[test]
fn printed_columns_are_consistent_with_each_other() {
    // δCG: Table 1 of each report prints the centre of gravity to 0.01.
    const CENTER_OF_GRAVITY_RESOLUTION: f64 = 0.005;
    struct Case {
        projectile: ReferenceProjectile,
        pressure_as_center: bool,
        // The largest rounding bound of the centre-of-pressure relation
        // that the comment above states for the report.
        largest_pressure_bound: f64,
        // The same for the gyroscopic stability relation.
        largest_stability_bound: f64,
        // (δI_x, δI_y) of Table 1 in g·cm², where a spin is printed.
        inertia_resolution: (f64, f64),
        largest_spin_bound: f64,
        rows: (usize, usize, usize),
    }
    let case = |projectile, report: u16, rows| Case {
        projectile,
        pressure_as_center: report == 3733,
        largest_pressure_bound: match report {
            3733 => 0.021,
            3810 => 0.049,
            _ => 0.043,
        },
        largest_stability_bound: match report {
            3733 => 0.029,
            3810 => 0.033,
            _ => 0.047,
        },
        inertia_resolution: if report == 3733 {
            (0.0005, 0.005)
        } else {
            (0.005, 0.05)
        },
        largest_spin_bound: if report == 3733 { 2.1e-4 } else { 2.0e-4 },
        rows,
    };
    let cases = [
        case(M118Match, 3733, (9, 11, 11)),
        case(Sierra190Matchking, 3733, (8, 12, 12)),
        case(Sierra168International, 3733, (9, 16, 16)),
        case(BallM33, 3810, (13, 16, 16)),
        case(ApiM8, 3810, (21, 21, 21)),
        case(ApitM20BurntTracer, 3810, (9, 11, 11)),
        case(BallSs109, 3476, (4, 8, 0)),
        case(BallM855, 3476, (5, 7, 0)),
        case(TracerL110, 3476, (2, 3, 0)),
        case(TracerM856, 3476, (7, 7, 0)),
    ];
    for case in cases {
        let physical = case.projectile.physical_characteristics();
        let center_of_gravity = physical.center_of_gravity_calibers();
        let axial = physical.axial_moment_of_inertia().gram_square_centimeters();
        let transverse = physical
            .transverse_moment_of_inertia()
            .gram_square_centimeters();
        let inertia_ratio = axial / transverse;
        let inertia_ratio_resolution = (axial + case.inertia_resolution.0)
            / (transverse - case.inertia_resolution.1)
            - inertia_ratio;
        let mut rows = (0, 0, 0);
        for round in case.projectile.rounds() {
            let label = round.label();
            if let (Some(moment), Some(lift), Some(drag), Some(pressure)) = (
                round.overturning_moment().printed(),
                round.lift_force().printed(),
                round.drag().printed(),
                round.normal_force_center_of_pressure().printed(),
            ) {
                let normal = lift.value() + drag.value();
                let normal_resolution = lift.resolution() + drag.resolution();
                let arm_resolution = pressure.resolution() + CENTER_OF_GRAVITY_RESOLUTION;
                let (residual, bound) = if case.pressure_as_center {
                    (
                        center_of_gravity + moment.value() / normal - pressure.value(),
                        arm_resolution
                            + moment.resolution() / (normal - normal_resolution)
                            + moment.value() * normal_resolution
                                / (normal * (normal - normal_resolution)),
                    )
                } else {
                    let arm = pressure.value() - center_of_gravity;
                    (
                        normal * arm - moment.value(),
                        moment.resolution()
                            + normal_resolution * arm.abs()
                            + normal * arm_resolution
                            + normal_resolution * arm_resolution,
                    )
                };
                assert!(
                    bound <= case.largest_pressure_bound,
                    "{label}: centre of pressure bound {bound}"
                );
                assert!(
                    residual.abs() <= bound,
                    "{label}: centre of pressure residual {residual}, bound {bound}"
                );
                rows.0 += 1;
            }
            if let (Some(fast), Some(slow)) = (
                round.fast_frequency().printed(),
                round.slow_frequency().printed(),
            ) {
                if let Some(stability) = round.gyroscopic_stability().printed() {
                    let factor =
                        |fast: f64, slow: f64| (fast + slow) * (fast + slow) / (4.0 * fast * slow);
                    let (f, s) = (fast.value(), slow.value());
                    let (df, ds) = (fast.resolution(), slow.resolution());
                    assert!(s - ds > 0.0 && f - df > s + ds, "{label}: frequencies");
                    let printed = factor(f, s);
                    let bound = stability.resolution()
                        + (factor(f + df, s - ds) - printed).max(printed - factor(f - df, s + ds));
                    let residual = printed - stability.value();
                    assert!(
                        bound <= case.largest_stability_bound,
                        "{label}: S_g bound {bound}"
                    );
                    assert!(
                        residual.abs() <= bound,
                        "{label}: S_g residual {residual}, bound {bound}"
                    );
                    rows.1 += 1;
                }
                if let Some(spin) = round.spin().printed() {
                    let residual = fast.value() + slow.value() - inertia_ratio * spin.value();
                    let bound = fast.resolution()
                        + slow.resolution()
                        + inertia_ratio * spin.resolution()
                        + (spin.value() + spin.resolution()) * inertia_ratio_resolution;
                    assert!(
                        bound <= case.largest_spin_bound,
                        "{label}: spin bound {bound}"
                    );
                    assert!(
                        residual.abs() <= bound,
                        "{label}: spin residual {residual}, bound {bound}"
                    );
                    rows.2 += 1;
                }
            }
        }
        assert_eq!(rows, case.rows, "{}", case.projectile.name());
    }
    // The bound written out above for round 18915.
    let bound: f64 = 0.005 + 0.00505 * 0.71 + 3.9683 * 0.01 + 0.00505 * 0.01;
    assert!((bound - 0.04832).abs() < 5e-6);
    let printed = round(ApiM8, "18915");
    assert_eq!(printed.drag().value(), Some(0.5683));
    assert_eq!(printed.lift_force().value(), Some(3.40));
    assert_eq!(
        printed.normal_force_center_of_pressure().value(),
        Some(2.50)
    );
    assert_eq!(
        ApiM8
            .physical_characteristics()
            .center_of_gravity_calibers(),
        1.79
    );
    // The bound written out above for round 16222.
    let printed: f64 = 0.0240 * 0.0240 / (4.0 * 0.0213 * 0.0027);
    let corner: f64 = 0.0240 * 0.0240 / (4.0 * 0.02135 * 0.00265);
    assert!((printed - 2.5039).abs() < 5e-5);
    assert!((corner - 2.5452).abs() < 5e-5);
    assert!((0.005 + corner - printed - 0.0463).abs() < 5e-5);
    let m855 = round(BallM855, "16222");
    assert_eq!(m855.gyroscopic_stability().value(), Some(2.49));
    assert_eq!(m855.fast_frequency().value(), Some(0.0213));
    assert_eq!(m855.slow_frequency().value(), Some(0.0027));
    // The bound written out above for the M118 and a spin of 0.2.
    let ratio: f64 = 0.716 / 6.78;
    let ratio_resolution = 0.7165 / 6.775 - ratio;
    assert!((ratio - 0.10560).abs() < 5e-6);
    assert!((ratio_resolution - 0.00015).abs() < 5e-6);
    let bound = 0.00005 + 0.00005 + ratio * 0.0005 + 0.2005 * ratio_resolution;
    assert!((bound - 0.000183).abs() < 5e-7);
}

/// Table 1 of each report, converted exactly. Typed from the tables:
/// M118 7.82 mm, 11.27 g, 1.80 cal, .716 and 6.78 g·cm² (BRL-MR-3733);
/// APIT M20 burnt tracer 12.95 mm, 38.95 g, 1.88 cal, 7.77 and
/// 66.7 g·cm² (BRL-MR-3810); M856 5.69 mm, 4.19 g, 2.57 cal, .1634 and
/// 1.987 g·cm² (BRL-MR-3476).
#[test]
fn physical_characteristics_are_the_printed_values_in_si_units() {
    let m118 = M118Match.physical_characteristics();
    assert_eq!(m118.table_name(), "M118");
    // The doubles nearest the exact decimal values.
    assert_eq!(m118.reference_diameter().meters(), 0.007_82);
    assert_eq!(m118.mass().kilograms(), 0.011_27);
    assert_eq!(m118.center_of_gravity_calibers(), 1.80);
    // 1.80 × 7.82 mm = 14.076 mm.
    assert_eq!(m118.center_of_gravity_from_base().meters(), 0.014_076);
    assert_eq!(
        m118.axial_moment_of_inertia().kilogram_square_meters(),
        7.16e-8
    );
    assert_eq!(
        m118.transverse_moment_of_inertia().kilogram_square_meters(),
        6.78e-7
    );
    let m20 = ApitM20BurntTracer.physical_characteristics();
    assert_eq!(m20.table_name(), "APIT, M20 (Burnt Tracer)");
    assert_eq!(m20.reference_diameter().meters(), 0.012_95);
    assert_eq!(m20.mass().kilograms(), 0.038_95);
    // 1.88 × 12.95 mm = 24.346 mm.
    assert_eq!(m20.center_of_gravity_from_base().meters(), 0.024_346);
    assert_eq!(
        m20.axial_moment_of_inertia().kilogram_square_meters(),
        7.77e-7
    );
    assert_eq!(
        m20.transverse_moment_of_inertia().kilogram_square_meters(),
        6.67e-6
    );
    let live = ApitM20LiveTracer.physical_characteristics();
    assert_eq!(live.mass().kilograms(), 0.039_77);
    assert_eq!(live.center_of_gravity_calibers(), 1.84);
    let m856 = TracerM856.physical_characteristics();
    assert_eq!(m856.reference_diameter().meters(), 0.005_69);
    assert_eq!(m856.mass().kilograms(), 0.004_19);
    // 2.57 × 5.69 mm = 14.6233 mm.
    assert_eq!(m856.center_of_gravity_from_base().meters(), 0.014_623_3);
    assert_eq!(
        m856.axial_moment_of_inertia().kilogram_square_meters(),
        1.634e-8
    );
    assert_eq!(
        m856.transverse_moment_of_inertia().kilogram_square_meters(),
        1.987e-7
    );
    // The unit accessors of the library give the printed numbers back.
    assert!((m856.axial_moment_of_inertia().gram_square_centimeters() - 0.1634).abs() < 1e-15);
    assert!((m856.mass().grams() - 4.19).abs() < 1e-15);
    assert!((m856.reference_diameter().millimeters() - 5.69).abs() < 1e-15);
    // Every projectile has positive values, the transverse moment of
    // inertia the larger and the centre of gravity inside five calibres.
    for projectile in ReferenceProjectile::all() {
        let p = projectile.physical_characteristics();
        assert!(p.mass().kilograms() > 0.0);
        assert!(
            p.transverse_moment_of_inertia().kilogram_square_meters()
                > p.axial_moment_of_inertia().kilogram_square_meters()
        );
        assert!(p.center_of_gravity_calibers() > 1.0 && p.center_of_gravity_calibers() < 3.0);
        assert!(
            (p.center_of_gravity_from_base().meters()
                - p.center_of_gravity_calibers() * p.reference_diameter().meters())
            .abs()
                < 1e-17
        );
    }
}

/// True when `value` rounds to `printed`, which is given to `decimals`
/// decimal places.
fn rounds_to(value: f64, printed: f64, decimals: i32) -> bool {
    (value - printed).abs() <= 0.5 * 10f64.powi(-decimals) + 1e-15
}

/// The 168 Grain Sierra International against the values that R. L.
/// McCoy, *Modern Exterior Ballistics*, Table 9.2 (p. 194) prints for the
/// same bullet in English units: axial and transverse moments of inertia
/// 0.000247 and 0.001838 lb·in², centre of gravity 0.474 in from the
/// base, 168 grains (the report's 10.89 g to its 0.01 g resolution), and
/// the nominal diameter 0.308 in.
#[test]
fn the_168_grain_bullet_matches_the_values_printed_in_english_units() {
    let p = Sierra168International.physical_characteristics();
    assert!(rounds_to(
        p.axial_moment_of_inertia().pound_square_inches(),
        0.000_247,
        6
    ));
    assert!(rounds_to(
        p.transverse_moment_of_inertia().pound_square_inches(),
        0.001_838,
        6
    ));
    assert!(rounds_to(
        p.center_of_gravity_from_base().inches(),
        0.474,
        3
    ));
    assert!((p.mass().grains() - 168.0).abs() < 0.005 / 0.064_798_91 + 1e-9);
    assert!(rounds_to(p.reference_diameter().inches(), 0.308, 3));
    assert_eq!(
        p.reference_diameter(),
        Length::from_millimeters(7.82),
        "7.82 mm"
    );
}

/// BRL-MR-3476 Table 8 (p. 55) prints k_t² − k_a² = (I_y − I_x)/(m d²) as
/// .77 for the M855 and 1.35 for the M856. From Table 1 the values are
/// 0.7683 and 1.3443 (computed independently of this crate in exact
/// rational arithmetic). The second differs from the
/// printed 1.35 by 0.0057, a little more than half a unit of the printed
/// place: the tolerance is that half unit plus the rounding that the
/// printed Table 1 values allow (mass to 0.005 g, diameter to 0.005 mm
/// twice, the difference of the moments of inertia to 0.00055 g·cm²),
/// which comes to 0.0094 for the M856.
#[test]
fn inertia_difference_matches_the_dispersion_table() {
    for (projectile, printed, computed) in [(BallM855, 0.77, 0.7683), (TracerM856, 1.35, 1.3443)] {
        let p = projectile.physical_characteristics();
        let mass = p.mass().grams();
        let diameter = p.reference_diameter().millimeters() / 10.0;
        let difference = p.transverse_moment_of_inertia().gram_square_centimeters()
            - p.axial_moment_of_inertia().gram_square_centimeters();
        let value = difference / (mass * diameter * diameter);
        assert!((value - computed).abs() < 5e-5, "{value}");
        let input_rounding =
            value * (0.005 / mass + 2.0 * 0.0005 / diameter + (0.0005 + 0.000_05) / difference);
        assert!(input_rounding < 0.005);
        assert!(
            (value - printed).abs() <= 0.005 + input_rounding,
            "{value} vs {printed}"
        );
    }
}
