// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The reference projectile data of the `openballistics-data` crate as
//! plain objects. No value is computed here: every number comes from an
//! accessor of that crate.
//!
//! Unlike the other outputs of this crate, a quantity that a report does
//! not give is serialized as `null` rather than left out, so that every
//! round has the same fields.

use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;

use openballistics::stability::CoefficientTable;
use openballistics_data::{
    BySpeedRegime, Cell, Coefficient, CoefficientNode, Error, Note, PhysicalCharacteristics,
    Printed, REPEAT_SHOT_MACH_WIDTH, ReferenceProjectile, Round, Source, TracerDragRound,
    YawReduction,
};
use serde::Serialize;

use crate::analysis::{CoefficientName, CoefficientUncertaintyValue};
use crate::error::BindingError;
use crate::input::TwistInput;

/// The identifier of a projectile in the bindings: its variant name in
/// camelCase.
fn id_of(projectile: ReferenceProjectile) -> Result<&'static str, BindingError> {
    Ok(match projectile {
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
        _ => return Err(BindingError::Unsupported("reference projectile")),
    })
}

/// The projectile with the identifier `id`.
fn projectile_of(id: &str) -> Result<ReferenceProjectile, BindingError> {
    for projectile in ReferenceProjectile::all() {
        if id_of(*projectile).is_ok_and(|known| known == id) {
            return Ok(*projectile);
        }
    }
    let mut known = String::new();
    for projectile in ReferenceProjectile::all() {
        if let Ok(name) = id_of(*projectile) {
            if !known.is_empty() {
                known.push_str(", ");
            }
            known.push_str(name);
        }
    }
    Err(BindingError::InvalidInput(format!(
        "unknown reference projectile `{id}`; expected one of {known}"
    )))
}

/// Converts an error of the data crate.
fn data_error(error: Error) -> BindingError {
    match error {
        Error::NotAvailable {
            projectile,
            quantity,
            reason,
        } => BindingError::ReferenceDataNotAvailable {
            projectile: projectile.name(),
            quantity,
            reason,
        },
        Error::Core(error) => BindingError::Core(error),
        _ => BindingError::Unsupported("reference data error"),
    }
}

/// A report.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SourceOutput {
    /// Report number, such as `BRL-MR-3733`.
    pub report_number: &'static str,
    /// Title.
    pub title: &'static str,
    /// Author.
    pub author: &'static str,
    /// Month of publication.
    pub month: &'static str,
    /// Year of publication.
    pub year: u16,
    /// DTIC accession number.
    pub dtic_accession: &'static str,
    /// The full citation.
    pub citation: &'static str,
}

impl From<Source> for SourceOutput {
    fn from(source: Source) -> Self {
        Self {
            report_number: source.report_number(),
            title: source.title(),
            author: source.author(),
            month: source.month(),
            year: source.year(),
            dtic_accession: source.dtic_accession(),
            citation: source.citation(),
        }
    }
}

/// One entry of the list of projectiles.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ReferenceProjectileOutput {
    /// The identifier to pass to the other functions.
    pub id: &'static str,
    /// The name as the report prints it.
    pub name: &'static str,
    /// Report number.
    pub report_number: &'static str,
    /// Number of rounds with aerodynamic coefficients and flight motion
    /// parameters.
    pub rounds: usize,
    /// Number of rounds of the tracer-on drag table.
    pub tracer_drag_rounds: usize,
    /// Whether the projectile has coefficient nodes and tables.
    pub has_coefficient_tables: bool,
}

/// A printed number: its value and the number of digits printed after
/// the decimal point.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PrintedOutput {
    /// The value.
    pub value: f64,
    /// Digits after the decimal point.
    pub decimals: u8,
}

impl From<Printed> for PrintedOutput {
    fn from(printed: Printed) -> Self {
        Self {
            value: printed.value(),
            decimals: printed.decimals(),
        }
    }
}

/// A cell of a printed table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct CellOutput {
    /// `printed`, `notGiven` or `illegible`.
    pub status: &'static str,
    /// The printed value, or `null`.
    pub value: Option<f64>,
    /// Digits after the decimal point, or `null`.
    pub decimals: Option<u8>,
}

impl TryFrom<Cell> for CellOutput {
    type Error = BindingError;

    fn try_from(cell: Cell) -> Result<Self, BindingError> {
        Ok(match cell {
            Cell::Printed(printed) => Self {
                status: "printed",
                value: Some(printed.value()),
                decimals: Some(printed.decimals()),
            },
            Cell::NotGiven => Self {
                status: "notGiven",
                value: None,
                decimals: None,
            },
            Cell::Illegible => Self {
                status: "illegible",
                value: None,
                decimals: None,
            },
            _ => return Err(BindingError::Unsupported("reference data cell")),
        })
    }
}

/// A note on a printed table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct NoteOutput {
    /// The table number in the report.
    pub table: u8,
    /// The round label, or `null` for a note on the whole table.
    pub round: Option<&'static str>,
    /// The note.
    pub text: &'static str,
}

impl From<&Note> for NoteOutput {
    fn from(note: &Note) -> Self {
        Self {
            table: note.table(),
            round: note.round(),
            text: note.text(),
        }
    }
}

/// One round as printed, with the quantities derived from its cells.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct RoundOutput {
    /// Round label as printed, without the footnote star.
    pub label: &'static str,
    /// Round number.
    pub number: u32,
    /// Whether the report marks the round as from an earlier firing.
    pub earlier_firing: bool,
    /// Mach number.
    pub mach: f64,
    /// Total angle of attack, rad.
    pub total_yaw: f64,
    /// Mach number as printed.
    pub printed_mach: PrintedOutput,
    /// Total angle of attack as printed, degrees.
    pub printed_total_yaw_degrees: PrintedOutput,
    /// Drag coefficient C_D at the yaw of the round.
    pub drag: CellOutput,
    /// Overturning moment coefficient C_Mα.
    pub overturning_moment: CellOutput,
    /// Lift force coefficient C_Lα.
    pub lift_force: CellOutput,
    /// Magnus moment coefficient C_Mpα.
    pub magnus_moment: CellOutput,
    /// Pitch damping moment coefficient sum C_Mq + C_Mα̇.
    pub pitch_damping: CellOutput,
    /// Normal force centre of pressure, calibres from the base.
    pub normal_force_center_of_pressure: CellOutput,
    /// Gyroscopic stability factor.
    pub gyroscopic_stability: CellOutput,
    /// Dynamic stability factor.
    pub dynamic_stability: CellOutput,
    /// Fast-arm damping rate, per calibre.
    pub fast_damping_rate: CellOutput,
    /// Slow-arm damping rate, per calibre.
    pub slow_damping_rate: CellOutput,
    /// Fast-arm yaw amplitude.
    pub fast_yaw_amplitude: CellOutput,
    /// Slow-arm yaw amplitude.
    pub slow_yaw_amplitude: CellOutput,
    /// Fast-arm frequency, rad per calibre.
    pub fast_frequency: CellOutput,
    /// Slow-arm frequency, rad per calibre.
    pub slow_frequency: CellOutput,
    /// Spin, rad per calibre.
    pub spin: CellOutput,
    /// K_F² + K_S², or `null`.
    pub mean_squared_yaw: Option<f64>,
    /// Effective squared yaw, or `null`.
    pub effective_squared_yaw: Option<f64>,
    /// Overturning moment coefficient reduced to zero yaw, or `null`.
    pub zero_yaw_overturning_moment: Option<f64>,
    /// Notes on the round.
    pub notes: Vec<NoteOutput>,
}

impl TryFrom<&Round> for RoundOutput {
    type Error = BindingError;

    fn try_from(round: &Round) -> Result<Self, BindingError> {
        Ok(Self {
            label: round.label(),
            number: round.number(),
            earlier_firing: round.earlier_firing(),
            mach: round.mach(),
            total_yaw: round.total_yaw().radians(),
            printed_mach: round.printed_mach().into(),
            printed_total_yaw_degrees: round.printed_total_yaw().into(),
            drag: round.drag().try_into()?,
            overturning_moment: round.overturning_moment().try_into()?,
            lift_force: round.lift_force().try_into()?,
            magnus_moment: round.magnus_moment().try_into()?,
            pitch_damping: round.pitch_damping().try_into()?,
            normal_force_center_of_pressure: round.normal_force_center_of_pressure().try_into()?,
            gyroscopic_stability: round.gyroscopic_stability().try_into()?,
            dynamic_stability: round.dynamic_stability().try_into()?,
            fast_damping_rate: round.fast_damping_rate().try_into()?,
            slow_damping_rate: round.slow_damping_rate().try_into()?,
            fast_yaw_amplitude: round.fast_yaw_amplitude().try_into()?,
            slow_yaw_amplitude: round.slow_yaw_amplitude().try_into()?,
            fast_frequency: round.fast_frequency().try_into()?,
            slow_frequency: round.slow_frequency().try_into()?,
            spin: round.spin().try_into()?,
            mean_squared_yaw: round.mean_squared_yaw(),
            effective_squared_yaw: round.effective_squared_yaw(),
            zero_yaw_overturning_moment: round.zero_yaw_overturning_moment(),
            notes: round.notes().iter().map(NoteOutput::from).collect(),
        })
    }
}

/// One row of the tracer-on drag table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TracerDragRoundOutput {
    /// Round label as printed.
    pub label: &'static str,
    /// Mach number.
    pub mach: f64,
    /// Total angle of attack, rad, or `null` where the report prints a
    /// star (a very small yaw).
    pub total_yaw: Option<f64>,
    /// Mach number as printed.
    pub printed_mach: PrintedOutput,
    /// Total angle of attack as printed, degrees, or `null`.
    pub printed_total_yaw_degrees: Option<PrintedOutput>,
    /// Range value of the drag coefficient.
    pub range_drag: PrintedOutput,
    /// The report's zero-yaw drag coefficient.
    pub zero_yaw_drag: PrintedOutput,
}

impl From<&TracerDragRound> for TracerDragRoundOutput {
    fn from(round: &TracerDragRound) -> Self {
        Self {
            label: round.label(),
            mach: round.mach(),
            total_yaw: round.total_yaw().map(|yaw| yaw.radians()),
            printed_mach: round.printed_mach().into(),
            printed_total_yaw_degrees: round.printed_total_yaw().map(PrintedOutput::from),
            range_drag: round.range_drag().into(),
            zero_yaw_drag: round.zero_yaw_drag().into(),
        }
    }
}

/// The measured physical characteristics, in SI units.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PhysicalCharacteristicsOutput {
    /// The name in the report's table.
    pub table_name: &'static str,
    /// Reference diameter, m.
    pub reference_diameter: f64,
    /// Mass, kg.
    pub mass: f64,
    /// Centre of gravity, calibres from the base.
    pub center_of_gravity_calibers: f64,
    /// Centre of gravity, m from the base.
    pub center_of_gravity_from_base: f64,
    /// Axial moment of inertia, kg·m².
    pub axial_moment_of_inertia: f64,
    /// Transverse moment of inertia, kg·m².
    pub transverse_moment_of_inertia: f64,
}

impl From<&PhysicalCharacteristics> for PhysicalCharacteristicsOutput {
    fn from(physical: &PhysicalCharacteristics) -> Self {
        Self {
            table_name: physical.table_name(),
            reference_diameter: physical.reference_diameter().meters(),
            mass: physical.mass().kilograms(),
            center_of_gravity_calibers: physical.center_of_gravity_calibers(),
            center_of_gravity_from_base: physical.center_of_gravity_from_base().meters(),
            axial_moment_of_inertia: physical.axial_moment_of_inertia().kilogram_square_meters(),
            transverse_moment_of_inertia: physical
                .transverse_moment_of_inertia()
                .kilogram_square_meters(),
        }
    }
}

/// A coefficient the report states for supersonic and subsonic speeds.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BySpeedRegimeOutput {
    /// Above Mach 1.
    pub supersonic: f64,
    /// Below Mach 1.
    pub subsonic: f64,
}

impl From<BySpeedRegime> for BySpeedRegimeOutput {
    fn from(value: BySpeedRegime) -> Self {
        Self {
            supersonic: value.supersonic(),
            subsonic: value.subsonic(),
        }
    }
}

/// How the yaw of the rounds of a node was treated.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct YawReductionOutput {
    /// `reducedToZeroYaw`, `noSignificantYawDependenceReported` or
    /// `rangeValuesBelow`.
    pub kind: &'static str,
    /// For `rangeValuesBelow`: the limit of the total angle of attack,
    /// rad; otherwise `null`.
    pub total_yaw: Option<f64>,
}

impl TryFrom<YawReduction> for YawReductionOutput {
    type Error = BindingError;

    fn try_from(reduction: YawReduction) -> Result<Self, BindingError> {
        Ok(match reduction {
            YawReduction::ReducedToZeroYaw => Self {
                kind: "reducedToZeroYaw",
                total_yaw: None,
            },
            YawReduction::NoSignificantYawDependenceReported => Self {
                kind: "noSignificantYawDependenceReported",
                total_yaw: None,
            },
            YawReduction::RangeValuesBelow { total_yaw } => Self {
                kind: "rangeValuesBelow",
                total_yaw: Some(total_yaw.radians()),
            },
            _ => return Err(BindingError::Unsupported("yaw reduction")),
        })
    }
}

/// A measured node of a coefficient.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct NodeOutput {
    /// Mach number: the mean of the rounds.
    pub mach: f64,
    /// The coefficient: the mean of the rounds.
    pub value: f64,
    /// Number of rounds.
    pub count: usize,
    /// Lowest value among the rounds.
    pub lowest: f64,
    /// Highest value among the rounds.
    pub highest: f64,
    /// Lowest Mach number among the rounds.
    pub lowest_mach: f64,
    /// Highest Mach number among the rounds.
    pub highest_mach: f64,
    /// Labels of the rounds, in order of Mach number.
    pub rounds: Vec<&'static str>,
    /// How the yaw of the rounds was treated.
    pub yaw_reduction: YawReductionOutput,
    /// Largest effective squared yaw among the rounds, or `null` if it
    /// cannot be computed for every round.
    pub largest_effective_squared_yaw: Option<f64>,
    /// Largest printed total angle of attack among the rounds, rad.
    pub largest_total_yaw: f64,
}

impl TryFrom<&CoefficientNode> for NodeOutput {
    type Error = BindingError;

    fn try_from(node: &CoefficientNode) -> Result<Self, BindingError> {
        Ok(Self {
            mach: node.mach(),
            value: node.value(),
            count: node.count(),
            lowest: node.lowest(),
            highest: node.highest(),
            lowest_mach: node.lowest_mach(),
            highest_mach: node.highest_mach(),
            rounds: node.round_labels().collect(),
            yaw_reduction: node.yaw_reduction().try_into()?,
            largest_effective_squared_yaw: node.largest_effective_squared_yaw(),
            largest_total_yaw: node.largest_total_yaw().radians(),
        })
    }
}

/// The measured nodes of the two coefficients.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct NodesOutput {
    /// Overturning moment coefficient C_Mα.
    pub overturning_moment: Vec<NodeOutput>,
    /// Lift force coefficient C_Lα.
    pub lift_force: Vec<NodeOutput>,
}

/// Everything held for one projectile.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ReferenceDataOutput {
    /// The identifier.
    pub id: &'static str,
    /// The name as the report prints it.
    pub name: &'static str,
    /// The report.
    pub source: SourceOutput,
    /// The measured physical characteristics.
    pub physical_characteristics: PhysicalCharacteristicsOutput,
    /// The rounds as printed.
    pub rounds: Vec<RoundOutput>,
    /// The rows of the tracer-on drag table.
    pub tracer_drag_rounds: Vec<TracerDragRoundOutput>,
    /// Notes on the tables.
    pub notes: Vec<NoteOutput>,
    /// The yaw drag coefficient the report states, or `null`.
    pub yaw_drag_coefficient: Option<BySpeedRegimeOutput>,
    /// The cubic overturning moment coefficient the report states, or
    /// `null`.
    pub overturning_moment_cubic_coefficient: Option<BySpeedRegimeOutput>,
    /// The measured nodes, or `null` for a projectile without any.
    pub nodes: Option<NodesOutput>,
    /// The largest gap in Mach number between neighbouring rounds of one
    /// node (a choice of the library, not a number from a report).
    pub repeat_shot_mach_width: f64,
}

/// A coefficient table in the form the spin input accepts.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct CoefficientTableOutput {
    /// The `[mach, coefficient]` points.
    pub points: Vec<(f64, f64)>,
    /// Always `linear`.
    pub interpolation: &'static str,
}

impl From<&CoefficientTable> for CoefficientTableOutput {
    fn from(table: &CoefficientTable) -> Self {
        Self {
            points: table.points().collect(),
            interpolation: "linear",
        }
    }
}

/// A rifling twist in the form the spin input accepts.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TwistOutput {
    /// Length per turn, m.
    pub length: f64,
    /// `right` or `left`.
    pub direction: &'static str,
}

/// Spin properties in the form of the spin input object: the measured
/// mass properties with the overturning moment and lift force tables.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ReferenceSpinOutput {
    /// Mass, kg.
    pub mass: f64,
    /// Reference diameter, m.
    pub diameter: f64,
    /// Axial moment of inertia, kg·m².
    pub axial_moment_of_inertia: f64,
    /// Transverse moment of inertia, kg·m².
    pub transverse_moment_of_inertia: f64,
    /// The twist.
    pub twist: TwistOutput,
    /// Overturning moment coefficient C_Mα.
    pub overturning_moment: CoefficientTableOutput,
    /// Lift force coefficient C_Lα.
    pub lift_force: CoefficientTableOutput,
}

fn nodes_of(
    projectile: ReferenceProjectile,
    coefficient: Coefficient,
) -> Result<Vec<NodeOutput>, BindingError> {
    projectile
        .nodes(coefficient)
        .map_err(data_error)?
        .iter()
        .map(NodeOutput::try_from)
        .collect()
}

/// The projectiles with reference data.
///
/// # Errors
///
/// [`BindingError::Unsupported`] for a projectile added to the data crate
/// after this binding was written.
pub fn reference_projectiles() -> Result<Vec<ReferenceProjectileOutput>, BindingError> {
    ReferenceProjectile::all()
        .iter()
        .map(|projectile| {
            Ok(ReferenceProjectileOutput {
                id: id_of(*projectile)?,
                name: projectile.name(),
                report_number: projectile.source().report_number(),
                rounds: projectile.rounds().len(),
                tracer_drag_rounds: projectile.tracer_drag_rounds().len(),
                has_coefficient_tables: !projectile.rounds().is_empty(),
            })
        })
        .collect()
}

/// Everything held for the projectile `id`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for an unknown identifier.
pub fn reference_data(id: &str) -> Result<ReferenceDataOutput, BindingError> {
    let projectile = projectile_of(id)?;
    let nodes = if projectile.rounds().is_empty() {
        None
    } else {
        Some(NodesOutput {
            overturning_moment: nodes_of(projectile, Coefficient::OverturningMoment)?,
            lift_force: nodes_of(projectile, Coefficient::LiftForce)?,
        })
    };
    Ok(ReferenceDataOutput {
        id: id_of(projectile)?,
        name: projectile.name(),
        source: projectile.source().into(),
        physical_characteristics: (&projectile.physical_characteristics()).into(),
        rounds: projectile
            .rounds()
            .iter()
            .map(RoundOutput::try_from)
            .collect::<Result<_, _>>()?,
        tracer_drag_rounds: projectile
            .tracer_drag_rounds()
            .iter()
            .map(TracerDragRoundOutput::from)
            .collect(),
        notes: projectile.notes().iter().map(NoteOutput::from).collect(),
        yaw_drag_coefficient: projectile.yaw_drag_coefficient().map(Into::into),
        overturning_moment_cubic_coefficient: projectile
            .overturning_moment_cubic_coefficient()
            .map(Into::into),
        nodes,
        repeat_shot_mach_width: REPEAT_SHOT_MACH_WIDTH,
    })
}

/// The spin properties of the projectile `id` for a twist, as a spin
/// input object. See
/// `openballistics_data::ReferenceProjectile::spin_properties`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for an unknown identifier,
/// [`BindingError::ReferenceDataNotAvailable`] for a projectile without
/// coefficient tables, and any core error for the twist.
pub fn reference_spin_properties(
    id: &str,
    twist: &TwistInput,
) -> Result<ReferenceSpinOutput, BindingError> {
    let projectile = projectile_of(id)?;
    let core_twist = twist.build()?;
    let spin = projectile.spin_properties(core_twist).map_err(data_error)?;
    let (Some(overturning_moment), Some(lift_force)) =
        (spin.overturning_moment(), spin.lift_force())
    else {
        return Err(BindingError::Unsupported(
            "reference spin properties without coefficient tables",
        ));
    };
    Ok(ReferenceSpinOutput {
        mass: spin.mass().kilograms(),
        diameter: spin.diameter().meters(),
        axial_moment_of_inertia: spin.axial_moment_of_inertia().kilogram_square_meters(),
        transverse_moment_of_inertia: spin.transverse_moment_of_inertia().kilogram_square_meters(),
        twist: TwistOutput {
            length: spin.twist().length().meters(),
            direction: if spin.twist().is_right_hand() {
                "right"
            } else {
                "left"
            },
        },
        overturning_moment: overturning_moment.into(),
        lift_force: lift_force.into(),
    })
}

/// The scatter of repeat shots of a coefficient.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct RepeatShotScatterOutput {
    /// The pooled within-node standard deviation, coefficient units.
    pub standard_deviation: f64,
    /// Its degrees of freedom.
    pub degrees_of_freedom: usize,
    /// The number of nodes of at least two rounds.
    pub nodes: usize,
    /// The number of rounds in those nodes.
    pub rounds: usize,
}

/// The coefficient of the reference data for a coefficient name.
fn measured_coefficient(coefficient: CoefficientName) -> Result<Coefficient, BindingError> {
    match coefficient {
        CoefficientName::OverturningMoment => Ok(Coefficient::OverturningMoment),
        CoefficientName::LiftForce => Ok(Coefficient::LiftForce),
        _ => Err(BindingError::InvalidInput(
            "the reference data hold nodes of `overturningMoment` and `liftForce` only".into(),
        )),
    }
}

/// The pooled within-node standard deviation of the rounds of a
/// coefficient. See
/// `openballistics_data::ReferenceProjectile::repeat_shot_scatter`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for an unknown identifier or a
/// coefficient without measured nodes, and
/// [`BindingError::ReferenceDataNotAvailable`] where no node has two
/// rounds.
pub fn reference_repeat_shot_scatter(
    id: &str,
    coefficient: CoefficientName,
) -> Result<RepeatShotScatterOutput, BindingError> {
    let scatter = projectile_of(id)?
        .repeat_shot_scatter(measured_coefficient(coefficient)?)
        .map_err(data_error)?;
    Ok(RepeatShotScatterOutput {
        standard_deviation: scatter.standard_deviation(),
        degrees_of_freedom: scatter.degrees_of_freedom(),
        nodes: scatter.nodes(),
        rounds: scatter.rounds(),
    })
}

/// The scatter of the nodes of a coefficient as an uncertainty of its
/// table, from the standard deviation of a single round. See
/// `openballistics_data::ReferenceProjectile::node_scatter_uncertainty`.
///
/// # Errors
///
/// As [`reference_repeat_shot_scatter`], with
/// [`BindingError::ReferenceDataNotAvailable`] where the coefficient has
/// no table, and a core error unless the number is finite and positive.
pub fn reference_node_scatter_uncertainty(
    id: &str,
    coefficient: CoefficientName,
    round_standard_deviation: f64,
) -> Result<CoefficientUncertaintyValue, BindingError> {
    let uncertainty = projectile_of(id)?
        .node_scatter_uncertainty(measured_coefficient(coefficient)?, round_standard_deviation)
        .map_err(data_error)?;
    CoefficientUncertaintyValue::from_core(&uncertainty)
}
