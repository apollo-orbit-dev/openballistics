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
use openballistics::units::Length;
use openballistics_data::{
    BorrowWarning, BorrowedCoefficients, BySpeedRegime, Cell, Coefficient, CoefficientNode, Error,
    ExternalShape, Note, OwnProjectile, PhysicalCharacteristics, Printed, REPEAT_SHOT_MACH_WIDTH,
    ReferenceProjectile, Round, ShapeDifferences, Source, TracerDragRound, YawReduction,
};
use serde::{Deserialize, Serialize};

use crate::analysis::{CoefficientName, CoefficientTermInput, CoefficientUncertaintyValue};
use crate::error::BindingError;
use crate::input::{OriginValue, ProjectileGeometryInput, TwistInput};
use crate::output::Spin73CoefficientTableOutput;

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
    /// Where the numbers come from; left out for a table of measured
    /// nodes of the projectile itself.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub origin: Option<OriginValue>,
    /// Whether a fit to observations has corrected the table; left out
    /// when not.
    #[serde(skip_serializing_if = "core::ops::Not::not")]
    pub fitted: bool,
}

impl TryFrom<&CoefficientTable> for CoefficientTableOutput {
    type Error = BindingError;

    fn try_from(table: &CoefficientTable) -> Result<Self, BindingError> {
        Ok(Self {
            points: table.points().collect(),
            interpolation: "linear",
            origin: OriginValue::of_table(table)?,
            fitted: table.is_fitted(),
        })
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
        overturning_moment: overturning_moment.try_into()?,
        lift_force: lift_force.try_into()?,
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

/// The dimensions of the report's dimensioned sketch of a projectile, in
/// calibres, and the centre of gravity measured from the nose tip.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ExternalShapeOutput {
    /// The number of the figure in the report.
    pub figure: u8,
    /// The printed page of the figure.
    pub page: u8,
    /// Total length, calibres.
    pub total_length_calibers: f64,
    /// Nose length, calibres.
    pub nose_length_calibers: f64,
    /// Radius of the ogive, calibres.
    pub ogive_radius_calibers: f64,
    /// Meplat diameter, calibres, or `null` where the sketch gives none.
    pub meplat_diameter_calibers: Option<f64>,
    /// Boattail length, calibres.
    pub boattail_length_calibers: f64,
    /// Boattail angle, rad, or `null` where the sketch gives none.
    pub boattail_angle: Option<f64>,
    /// Centre of gravity, calibres from the nose tip: the total length of
    /// the sketch minus the measured distance from the base.
    pub center_of_gravity_from_nose_calibers: f64,
}

impl ExternalShapeOutput {
    fn new(shape: &ExternalShape, physical: &PhysicalCharacteristics) -> Self {
        Self {
            figure: shape.figure(),
            page: shape.page(),
            total_length_calibers: shape.total_length_calibers(),
            nose_length_calibers: shape.nose_length_calibers(),
            ogive_radius_calibers: shape.ogive_radius_calibers(),
            meplat_diameter_calibers: shape.meplat_diameter_calibers(),
            boattail_length_calibers: shape.boattail_length_calibers(),
            boattail_angle: shape.boattail_angle().map(|angle| angle.radians()),
            center_of_gravity_from_nose_calibers: physical
                .center_of_gravity_from_nose_calibers(shape),
        }
    }
}

/// The dimensions of the sketch of the projectile `id`. See
/// `openballistics_data::ReferenceProjectile::external_shape`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for an unknown identifier.
pub fn reference_external_shape(id: &str) -> Result<ExternalShapeOutput, BindingError> {
    let projectile = projectile_of(id)?;
    Ok(ExternalShapeOutput::new(
        &projectile.external_shape(),
        &projectile.physical_characteristics(),
    ))
}

/// The caller's own projectile for borrowing: its geometry and its centre
/// of gravity.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct OwnProjectileInput {
    /// The geometry.
    pub geometry: ProjectileGeometryInput,
    /// Centre of gravity, m from the base.
    pub center_of_gravity_from_base: f64,
}

impl OwnProjectileInput {
    /// Builds the value of the data crate.
    ///
    /// # Errors
    ///
    /// Any error building the geometry or of the constructor.
    pub fn build(&self) -> Result<OwnProjectile, BindingError> {
        OwnProjectile::new(
            self.geometry.build()?,
            Length::from_meters(self.center_of_gravity_from_base),
        )
        .map_err(data_error)
    }
}

/// The differences between the caller's projectile and the reference: the
/// caller's value minus the reference's.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ShapeDifferencesOutput {
    /// Total length, calibres.
    pub total_length_calibers: f64,
    /// Nose length, calibres.
    pub nose_length_calibers: f64,
    /// Boattail length, calibres.
    pub boattail_length_calibers: f64,
    /// Boattail angle, rad, or `null` where one of the two has none.
    pub boattail_angle: Option<f64>,
    /// Meplat diameter, calibres, or `null` where the sketch gives none.
    pub meplat_diameter_calibers: Option<f64>,
    /// Ogive radius, calibres, or `null` for a conical nose.
    pub ogive_radius_calibers: Option<f64>,
    /// The caller's diameter divided by the reference's.
    pub diameter_ratio: f64,
    /// The shift of the centre of gravity, calibres, positive toward the
    /// tail.
    pub center_of_gravity_shift: f64,
    /// The caller's centre of gravity, calibres from the nose tip.
    pub own_center_of_gravity_from_nose_calibers: f64,
    /// The reference's centre of gravity, calibres from the nose tip.
    pub reference_center_of_gravity_from_nose_calibers: f64,
}

impl From<ShapeDifferences> for ShapeDifferencesOutput {
    fn from(d: ShapeDifferences) -> Self {
        Self {
            total_length_calibers: d.total_length_calibers(),
            nose_length_calibers: d.nose_length_calibers(),
            boattail_length_calibers: d.boattail_length_calibers(),
            boattail_angle: d.boattail_angle().map(|angle| angle.radians()),
            meplat_diameter_calibers: d.meplat_diameter_calibers(),
            ogive_radius_calibers: d.ogive_radius_calibers(),
            diameter_ratio: d.diameter_ratio(),
            center_of_gravity_shift: d.center_of_gravity_shift().calibers(),
            own_center_of_gravity_from_nose_calibers: d.own_center_of_gravity_from_nose_calibers(),
            reference_center_of_gravity_from_nose_calibers: d
                .reference_center_of_gravity_from_nose_calibers(),
        }
    }
}

/// A statement about borrowed coefficients, with the values it concerns.
/// Lengths are in calibres and angles in radians.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum BorrowWarningOutput {
    /// The total lengths differ by more than the comparison spans.
    TotalLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: f64,
        /// The span.
        study_span: f64,
    },
    /// The nose lengths differ by more than the comparison spans.
    NoseLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: f64,
        /// The span.
        study_span: f64,
    },
    /// The boattail lengths differ by more than the comparison spans.
    BoattailLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: f64,
        /// The span.
        study_span: f64,
    },
    /// The boattail angles differ by more than the comparison spans.
    BoattailAngleDifferenceOutsideStudy {
        /// The caller's value minus the reference's, rad.
        difference: f64,
        /// The span, rad.
        study_span: f64,
    },
    /// The meplat diameters differ by more than the comparison spans.
    MeplatDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: f64,
        /// The span.
        study_span: f64,
    },
    /// The ogive radii differ by more than the comparison spans.
    OgiveRadiusDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: f64,
        /// The span.
        study_span: f64,
    },
    /// The centre of gravity is shifted by more than the comparison spans.
    CenterOfGravityShiftOutsideStudy {
        /// The shift, positive toward the tail.
        shift: f64,
        /// The span.
        study_span: f64,
    },
    /// The diameters differ.
    DifferentDiameter {
        /// The caller's diameter divided by the reference's.
        ratio: f64,
    },
    /// The boattail angles cannot be compared.
    BoattailShapeNotComparable {},
    /// The reference's nodes are range values at yaw.
    ReferenceNodesNotReducedToZeroYaw {},
    /// Nodes of a single round.
    SingleRoundNodes {
        /// The coefficient.
        coefficient: CoefficientName,
        /// How many.
        count: usize,
    },
    /// The widest gap in Mach number between neighbouring nodes.
    LargestNodeGap {
        /// The coefficient.
        coefficient: CoefficientName,
        /// Mach number of the node below the gap.
        from: f64,
        /// Mach number of the node above it.
        to: f64,
    },
    /// A kind added to the data crate after this binding.
    Other {},
}

/// The name of a coefficient of the reference data.
fn coefficient_name(coefficient: Coefficient) -> Result<CoefficientName, BindingError> {
    match coefficient {
        Coefficient::OverturningMoment => Ok(CoefficientName::OverturningMoment),
        Coefficient::LiftForce => Ok(CoefficientName::LiftForce),
        _ => Err(BindingError::Unsupported("reference data coefficient")),
    }
}

impl TryFrom<&BorrowWarning> for BorrowWarningOutput {
    type Error = BindingError;

    fn try_from(warning: &BorrowWarning) -> Result<Self, BindingError> {
        Ok(match *warning {
            BorrowWarning::TotalLengthDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::TotalLengthDifferenceOutsideStudy {
                difference,
                study_span,
            },
            BorrowWarning::NoseLengthDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::NoseLengthDifferenceOutsideStudy {
                difference,
                study_span,
            },
            BorrowWarning::BoattailLengthDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::BoattailLengthDifferenceOutsideStudy {
                difference,
                study_span,
            },
            BorrowWarning::BoattailAngleDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::BoattailAngleDifferenceOutsideStudy {
                difference: difference.radians(),
                study_span: study_span.radians(),
            },
            BorrowWarning::MeplatDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::MeplatDifferenceOutsideStudy {
                difference,
                study_span,
            },
            BorrowWarning::OgiveRadiusDifferenceOutsideStudy {
                difference,
                study_span,
            } => Self::OgiveRadiusDifferenceOutsideStudy {
                difference,
                study_span,
            },
            BorrowWarning::CenterOfGravityShiftOutsideStudy { shift, study_span } => {
                Self::CenterOfGravityShiftOutsideStudy { shift, study_span }
            }
            BorrowWarning::DifferentDiameter { ratio } => Self::DifferentDiameter { ratio },
            BorrowWarning::BoattailShapeNotComparable => Self::BoattailShapeNotComparable {},
            BorrowWarning::ReferenceNodesNotReducedToZeroYaw => {
                Self::ReferenceNodesNotReducedToZeroYaw {}
            }
            BorrowWarning::SingleRoundNodes { coefficient, count } => Self::SingleRoundNodes {
                coefficient: coefficient_name(coefficient)?,
                count,
            },
            BorrowWarning::LargestNodeGap {
                coefficient,
                from,
                to,
            } => Self::LargestNodeGap {
                coefficient: coefficient_name(coefficient)?,
                from,
                to,
            },
            _ => Self::Other {},
        })
    }
}

/// The coefficients of a reference projectile taken over for the caller's
/// projectile. The three tables are in the form of the coefficient table
/// input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BorrowedCoefficientsOutput {
    /// The identifier of the reference.
    pub reference: &'static str,
    /// The name of the reference as its report prints it.
    pub reference_name: &'static str,
    /// The shift of the centre of gravity, calibres, positive toward the
    /// tail.
    pub shift: f64,
    /// The lowest and highest Mach number of the borrowed tables.
    pub mach_range: [f64; 2],
    /// Lift force coefficient C_Lα: the reference's, unchanged.
    pub lift_force: Spin73CoefficientTableOutput,
    /// Overturning moment coefficient C_Mα, transferred to the caller's
    /// centre of gravity.
    pub overturning_moment: Spin73CoefficientTableOutput,
    /// The reference's normal force coefficient C_Nα used in the transfer.
    pub normal_force: Spin73CoefficientTableOutput,
    /// The nodes of the reference that the borrowed tables rest on.
    pub nodes: NodesOutput,
    /// The differences between the two bodies.
    pub differences: ShapeDifferencesOutput,
    /// The radius of the ogive of the caller's nose, calibres, or `null`
    /// for a conical nose.
    pub own_ogive_radius_calibers: Option<f64>,
    /// What the caller should know.
    pub warnings: Vec<BorrowWarningOutput>,
    /// Whether no difference is outside the spans of the comparison and
    /// the diameters agree. It says nothing about accuracy.
    pub within_study_span: bool,
}

fn borrowed(
    id: &str,
    own: &OwnProjectileInput,
) -> Result<(BorrowedCoefficients, OwnProjectile), BindingError> {
    let own = own.build()?;
    let borrowed = projectile_of(id)?.borrow_for(&own).map_err(data_error)?;
    Ok((borrowed, own))
}

/// The lift force and overturning moment coefficients of the projectile
/// `id` taken over for the caller's projectile. See
/// `openballistics_data::ReferenceProjectile::borrow_for`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for an unknown identifier,
/// [`BindingError::ReferenceDataNotAvailable`] for a projectile without
/// coefficient tables, and any core error for the caller's projectile.
pub fn borrow_coefficients(
    id: &str,
    own: &OwnProjectileInput,
) -> Result<BorrowedCoefficientsOutput, BindingError> {
    let (borrowed, own) = borrowed(id, own)?;
    let nodes = |coefficient| {
        borrowed
            .nodes(coefficient)
            .iter()
            .map(NodeOutput::try_from)
            .collect::<Result<Vec<_>, _>>()
    };
    let (low, high) = borrowed.mach_range();
    Ok(BorrowedCoefficientsOutput {
        reference: id_of(borrowed.reference())?,
        reference_name: borrowed.reference().name(),
        shift: borrowed.shift().calibers(),
        mach_range: [low, high],
        lift_force: Spin73CoefficientTableOutput::from_core(borrowed.lift_force_table())?,
        overturning_moment: Spin73CoefficientTableOutput::from_core(
            borrowed.overturning_moment_table(),
        )?,
        normal_force: Spin73CoefficientTableOutput::from_core(borrowed.normal_force_table())?,
        nodes: NodesOutput {
            overturning_moment: nodes(Coefficient::OverturningMoment)?,
            lift_force: nodes(Coefficient::LiftForce)?,
        },
        differences: borrowed.differences().into(),
        own_ogive_radius_calibers: own.ogive_radius_calibers(),
        warnings: borrowed
            .warnings()
            .iter()
            .map(BorrowWarningOutput::try_from)
            .collect::<Result<_, _>>()?,
        within_study_span: borrowed.within_study_span(),
    })
}

/// The scatter of the reference's nodes as terms of an uncertainty
/// analysis of the borrowed tables. See
/// `openballistics_data::BorrowedCoefficients::node_scatter_uncertainties`.
///
/// # Errors
///
/// As [`borrow_coefficients`], and a core error unless both standard
/// deviations are finite and positive.
pub fn borrowed_node_scatter_uncertainties(
    id: &str,
    own: &OwnProjectileInput,
    lift_round_standard_deviation: f64,
    moment_round_standard_deviation: f64,
) -> Result<Vec<CoefficientTermInput>, BindingError> {
    let (borrowed, _) = borrowed(id, own)?;
    let terms = borrowed
        .node_scatter_uncertainties(
            lift_round_standard_deviation,
            moment_round_standard_deviation,
        )
        .map_err(data_error)?;
    CoefficientTermInput::from_core(&terms)
}
