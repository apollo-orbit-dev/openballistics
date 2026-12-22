// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Measured nodes: the rounds of a projectile gathered into points of a
//! coefficient against Mach number.

use alloc::vec::Vec;
use core::cmp::Ordering;

use openballistics::drag::Interpolation;
use openballistics::stability::{CoefficientKind, CoefficientTable};
use openballistics::statistics::{pooled_standard_deviation, standard_error_of_mean};
use openballistics::uncertainty::{CoefficientUncertainty, MachCorrelation, MachProfile};
use openballistics::units::Angle;

use crate::ReferenceProjectile;
use crate::error::Error;
use crate::round::{Printed, Round, power_of_ten};
use crate::tables::Number;

/// The largest gap in Mach number between two neighbouring rounds (in
/// order of Mach number) that still joins them into one node: rounds are
/// sorted by Mach number, and a new node starts wherever the gap to the
/// next round is more than this value. It bounds each gap, not the node:
/// a chain of rounds each within this value of the next forms one node
/// (single linkage), so a node can span more: the widest, five rounds of
/// the API M8 from Mach 2.600 to 2.686, spans 0.086.
///
/// This value is a choice of this library, not a number from the reports,
/// and one of two such choices in the crate (the other is
/// [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`]). The firings were made in
/// groups at a few nominal Mach numbers, and within a group the Mach
/// numbers of the rounds differ by a few hundredths; the value separates
/// the groups without joining neighbouring ones. Each node lists its
/// rounds ([`CoefficientNode::rounds`]), so a caller who prefers another
/// grouping can form it from the rounds.
///
/// The comparison is made on the printed decimals, exactly. One pair of
/// rounds is exactly 0.050 apart (rounds 13941 and 13936 of the 168 Grain
/// Sierra International, Mach .703 and .753) and is therefore one node.
pub const REPEAT_SHOT_MACH_WIDTH: f64 = 0.05;

/// [`REPEAT_SHOT_MACH_WIDTH`] as a printed decimal: 5 hundredths.
const WIDTH: Number = (5, 2);

/// The total angle of attack, in degrees, below which the rounds of the
/// caliber .50 projectiles (BRL-MR-3810) enter the nodes; rounds at or
/// above it are left out ([`YawReduction::RangeValuesBelow`]).
///
/// This value is a choice of this library, not a number from the report,
/// and one of two such choices in the crate (the other is
/// [`REPEAT_SHOT_MACH_WIDTH`]). The report found that C_Mα and C_Lα of
/// these projectiles depend on yaw but gives its cubic coefficients as
/// plots only, so the rounds cannot be reduced to zero yaw with printed
/// numbers; leaving out the rounds of large yaw limits the bias instead.
/// The value 6 was chosen because the report's tables fall into two
/// groups there: no round has a total angle of attack between 5.00 and
/// 7.34 degrees, so any limit between those two gives the same nodes.
/// It leaves out six rounds, all of the API M8 (7.34 to 13.57 degrees).
/// A caller who wants a stricter limit can filter the nodes by
/// [`CoefficientNode::largest_total_yaw`] or form nodes from
/// [`CoefficientNode::rounds`].
pub const RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES: f64 = 6.0;

/// [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`] as a printed decimal.
const YAW_LIMIT: Number = (6, 0);

/// A coefficient for which this crate forms measured nodes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[non_exhaustive]
pub enum Coefficient {
    /// The overturning moment coefficient C_Mα (positive when
    /// destabilizing).
    OverturningMoment,
    /// The lift force coefficient C_Lα.
    LiftForce,
}

impl From<Coefficient> for CoefficientKind {
    fn from(coefficient: Coefficient) -> Self {
        match coefficient {
            Coefficient::OverturningMoment => Self::OverturningMoment,
            Coefficient::LiftForce => Self::LiftForce,
        }
    }
}

/// How the yaw of the rounds was treated in the values of a node.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[non_exhaustive]
pub enum YawReduction {
    /// Each round was reduced to zero yaw with numbers the report prints:
    /// C_Mα of the 7.62 mm match bullets
    /// ([`Round::zero_yaw_overturning_moment`]).
    ReducedToZeroYaw,
    /// The values are the range values as printed, and the report states
    /// that it found no significant dependence on yaw: C_Mα and C_Lα of
    /// the 5.56 mm projectiles ("no statistically significant values of
    /// the non-linear terms", BRL-MR-3476 p. 12) and C_Lα of the 7.62 mm
    /// match bullets (no significant cubic lift force coefficient,
    /// BRL-MR-3733 p. 4).
    NoSignificantYawDependenceReported,
    /// The values are the range values as printed, of the rounds with a
    /// total angle of attack below `total_yaw` only, and are **not**
    /// reduced to zero yaw: C_Mα and C_Lα of the caliber .50 projectiles.
    /// The limit is a choice of this library
    /// ([`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`]), not a number from the
    /// report.
    ///
    /// # The bias of these values
    ///
    /// BRL-MR-3810 found a dependence on yaw for both coefficients,
    /// C_Mα = C_Mα0 + C_2 δ² and C_Lα = C_Lα0 + a_2 δ² (its Eqs. (2) and
    /// (3), pp. 3–5), and corrected its own curves with a cubic overturning
    /// moment coefficient C_2 (Figure 27, ordinate 0 to −15) and a cubic
    /// lift force coefficient a_2 (Figure 31, ordinate 0 to 20). It gives
    /// both as plots only, without a printed value, and no plot is read
    /// off here. The values of the nodes are therefore biased: C_Mα low
    /// and C_Lα high.
    ///
    /// The size of the bias can only be bounded, and only on two
    /// conditions: that the report's cubic model holds (a coefficient
    /// linear in a squared yaw, with a cubic coefficient no larger than
    /// the extreme ordinate of its plot, 15 or 20), and that the squared
    /// yaw that belongs to a range value is known. The bound of a round is
    /// the extreme ordinate times that squared yaw.
    ///
    /// **C_Mα.** The squared yaw of a range value of the overturning
    /// moment is the effective squared yaw δ_e²
    /// ([`Round::effective_squared_yaw`]; the report's Eq. (8), and R. L.
    /// McCoy, *Modern Exterior Ballistics*, Ch. 13, (13.16)–(13.17)). The
    /// largest δ_e² of the rounds used is 0.0070 for the Ball M33, 0.0104
    /// for the API M8 and 0.0024 for the APIT M20. For two rounds of the
    /// API M8 that are used, 18875 and 18874, δ_e² cannot be formed
    /// because the last digit of their φ′_S is not legible; whatever that
    /// digit is, their δ_e² is at most 0.0083 and 0.0008, below the
    /// largest of the other rounds. On the two conditions, C_Mα of a node
    /// is low by at most 0.16, which is at most 5.1 % of the value of any
    /// node.
    ///
    /// **C_Lα.** The report does not print which squared yaw belongs to a
    /// range value of the lift force coefficient, so two figures are
    /// given, neither of them a measurement:
    ///
    /// - If it is δ_e², as for the moment: high by at most 0.21, which is
    ///   up to 13.7 % of a node, because C_Lα is the smaller number. For
    ///   the seven nodes that contain a round of more than 3 degrees that
    ///   is 3.6 to 13.7 % of the node; for the other seventeen at most
    ///   3.3 %.
    /// - With the largest, round by round, of five squared yaws that can
    ///   be formed from the printed amplitudes: the mean squared yaw
    ///   K_F² + K_S², δ_e², 2 K_F² + K_S², K_F² + 2 K_S², and
    ///   (K_F + K_S)², the square of the largest yaw that a motion of two
    ///   modes of these amplitudes reaches: high by at most 0.29, which is
    ///   up to 17.2 % of a node (the API M8 node at Mach 1.15, with a
    ///   round of 5.0 degrees). For the seven nodes with a round of more
    ///   than 3 degrees that is 6.0 to 17.2 %; for the other seventeen at
    ///   most 6.3 %. (K_F + K_S)² is never less than the mean squared
    ///   yaw and is the largest of the five for most rounds, but it is
    ///   not an upper limit of the other three, which exceed it for
    ///   some rounds; hence the largest of the five is taken. The
    ///   last three need no frequency, so rounds 18875 and 18874 are
    ///   included without assumption. A squared-yaw parameter of another
    ///   form is not covered by this figure.
    ///
    /// The actual cubic coefficients are not known to this crate; where
    /// they are smaller than the extreme ordinate the bias is smaller.
    /// The plain consequence: the caliber .50 C_Lα nodes that contain
    /// rounds above about 3 degrees can be several percent too high, and
    /// those of the API M8 near Mach 0.8 to 1.15 possibly more than ten
    /// percent. [`CoefficientNode::largest_total_yaw`] and
    /// [`CoefficientNode::largest_effective_squared_yaw`] say how large
    /// the yaw of a node was, so that a caller can leave such nodes out.
    RangeValuesBelow {
        /// The limit of the total angle of attack (6 degrees).
        total_yaw: Angle,
    },
}

/// A measured node of a coefficient against Mach number: one round, or
/// the mean of the repeat shots of one test condition.
///
/// # How nodes are formed
///
/// 1. The usable rounds of the projectile are those for which the report
///    prints the coefficient legibly; for the caliber .50 projectiles,
///    only those with a total angle of attack below
///    [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`]
///    ([`YawReduction::RangeValuesBelow`]). The value of a round is its
///    printed range value, except that C_Mα of the 7.62 mm match bullets
///    is first reduced to zero yaw
///    ([`Round::zero_yaw_overturning_moment`]); a round for which that
///    reduction cannot be formed is not usable for C_Mα.
/// 2. The usable rounds are sorted by Mach number. A new node starts
///    wherever the gap to the next round is more than
///    [`REPEAT_SHOT_MACH_WIDTH`].
/// 3. The Mach number and the value of a node are the arithmetic means of
///    those of its rounds.
///
/// Two numbers in these steps are choices of this library and are printed
/// in no report: the grouping value [`REPEAT_SHOT_MACH_WIDTH`] (0.05) and
/// the yaw limit [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`] (6 degrees) for
/// the caliber .50 projectiles. Everything else is a printed number or an
/// equation of a report. Each node names its rounds, so other choices
/// can be applied to [`rounds`](Self::rounds).
///
/// Averaging is exact for a coefficient that varies linearly with Mach
/// number across the node and of second order in the node's span of Mach
/// number otherwise (the widest node spans 0.086).
///
/// # What a node is not
///
/// A node is a statistic of the rounds it names. It is not a point of a
/// fitted or smoothed curve, and the nodes of a projectile do not agree
/// with the curves drawn in the report's figures, which the reports give
/// as plots without a functional form. A node of one round carries the
/// whole scatter of a single flight; [`lowest`](Self::lowest) and
/// [`highest`](Self::highest) show the spread where there are several.
#[derive(Debug, Clone, PartialEq)]
pub struct CoefficientNode {
    coefficient: Coefficient,
    mach: f64,
    value: f64,
    lowest: f64,
    highest: f64,
    lowest_mach: f64,
    highest_mach: f64,
    rounds: Vec<&'static Round>,
    /// The value of each round, in the order of `rounds`: what `value`
    /// averages.
    values: Vec<f64>,
    yaw_reduction: YawReduction,
    largest_effective_squared_yaw: Option<f64>,
    largest_total_yaw: Printed,
}

impl CoefficientNode {
    /// The coefficient.
    #[must_use]
    pub fn coefficient(&self) -> Coefficient {
        self.coefficient
    }

    /// The Mach number of the node: the mean of the Mach numbers of its
    /// rounds.
    #[must_use]
    pub fn mach(&self) -> f64 {
        self.mach
    }

    /// The value of the node: the mean of the values of its rounds
    /// (dimensionless).
    #[must_use]
    pub fn value(&self) -> f64 {
        self.value
    }

    /// The number of rounds in the node.
    #[must_use]
    pub fn count(&self) -> usize {
        self.rounds.len()
    }

    /// The lowest value among the rounds of the node.
    #[must_use]
    pub fn lowest(&self) -> f64 {
        self.lowest
    }

    /// The highest value among the rounds of the node.
    #[must_use]
    pub fn highest(&self) -> f64 {
        self.highest
    }

    /// The lowest Mach number among the rounds of the node.
    #[must_use]
    pub fn lowest_mach(&self) -> f64 {
        self.lowest_mach
    }

    /// The highest Mach number among the rounds of the node.
    #[must_use]
    pub fn highest_mach(&self) -> f64 {
        self.highest_mach
    }

    /// The rounds of the node, in increasing order of Mach number.
    #[must_use]
    pub fn rounds(&self) -> &[&'static Round] {
        &self.rounds
    }

    /// The labels of the rounds of the node ([`Round::label`]), in
    /// increasing order of Mach number.
    pub fn round_labels(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.rounds.iter().map(|round| round.label())
    }

    /// How the yaw of the rounds was treated.
    #[must_use]
    pub fn yaw_reduction(&self) -> YawReduction {
        self.yaw_reduction
    }

    /// The largest effective squared yaw δ_e²
    /// ([`Round::effective_squared_yaw`]) among the rounds of the node:
    /// the size of the yaw at which the node was measured, and the factor
    /// of the bias of a node that is not reduced to zero yaw.
    ///
    /// `None` if it cannot be formed for every round of the node, because
    /// an amplitude or frequency of a round is not printed or not legible.
    #[must_use]
    pub fn largest_effective_squared_yaw(&self) -> Option<f64> {
        self.largest_effective_squared_yaw
    }

    /// The largest total angle of attack α_t that the report prints for a
    /// round of the node ([`Round::total_yaw`]; printed in degrees to
    /// 0.01 degree). It is available for every node, also where
    /// [`largest_effective_squared_yaw`](Self::largest_effective_squared_yaw)
    /// is not, and lets a caller leave out the nodes measured at a yaw
    /// larger than wanted, in particular the nodes that are not reduced
    /// to zero yaw ([`YawReduction::RangeValuesBelow`]).
    #[must_use]
    pub fn largest_total_yaw(&self) -> Angle {
        Angle::from_degrees(self.largest_total_yaw.value())
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for CoefficientNode {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let labels: Vec<&'static str> = self.round_labels().collect();
        let mut state = serializer.serialize_struct("CoefficientNode", 11)?;
        state.serialize_field("coefficient", &self.coefficient)?;
        state.serialize_field("mach", &self.mach)?;
        state.serialize_field("value", &self.value)?;
        state.serialize_field("count", &self.count())?;
        state.serialize_field("lowest", &self.lowest)?;
        state.serialize_field("highest", &self.highest)?;
        state.serialize_field("lowest_mach", &self.lowest_mach)?;
        state.serialize_field("highest_mach", &self.highest_mach)?;
        state.serialize_field("rounds", &labels)?;
        state.serialize_field("yaw_reduction", &self.yaw_reduction)?;
        state.serialize_field(
            "largest_effective_squared_yaw",
            &self.largest_effective_squared_yaw,
        )?;
        state.serialize_field("largest_total_yaw", &self.largest_total_yaw().radians())?;
        state.end()
    }
}

/// 10^n as an integer, saturating (the tables need n ≤ 4).
fn integer_power_of_ten(n: u8) -> i64 {
    let mut power: i64 = 1;
    for _ in 0..n {
        power = power.saturating_mul(10);
    }
    power
}

/// The digits of a printed number at `decimals` decimals (at least its
/// own): an exact integer.
fn digits_at(number: Number, decimals: u8) -> i64 {
    i64::from(number.0).saturating_mul(integer_power_of_ten(decimals.saturating_sub(number.1)))
}

/// Compares two printed numbers exactly.
fn compare(a: Number, b: Number) -> Ordering {
    let decimals = a.1.max(b.1);
    digits_at(a, decimals).cmp(&digits_at(b, decimals))
}

/// Whether `later − earlier` is more than `width`, exactly.
fn gap_exceeds(earlier: Number, later: Number, width: Number) -> bool {
    let decimals = earlier.1.max(later.1).max(width.1);
    digits_at(later, decimals).saturating_sub(digits_at(earlier, decimals))
        > digits_at(width, decimals)
}

/// The arithmetic mean of printed numbers: the exact sum of their digits
/// at a common number of decimals, divided once by the count times the
/// power of ten, so the result is the correctly rounded mean. `None` for
/// an empty slice.
fn mean_of_printed(numbers: &[Number]) -> Option<f64> {
    let decimals = numbers.iter().map(|number| number.1).max()?;
    let sum = numbers.iter().fold(0_i64, |sum, &number| {
        sum.saturating_add(digits_at(number, decimals))
    });
    // The sums of the tables are below 10⁶ and the counts below 10, so
    // both conversions are exact.
    let count = numbers.len() as f64;
    Some(sum as f64 / (count * power_of_ten(u32::from(decimals))))
}

/// The value of a round for a node.
#[derive(Clone, Copy)]
enum Value {
    /// The printed range value.
    AsPrinted(Number),
    /// A value derived from printed numbers.
    Reduced(f64),
}

impl Value {
    fn get(self) -> f64 {
        match self {
            Self::AsPrinted(number) => Printed::new(number).value(),
            Self::Reduced(value) => value,
        }
    }
}

struct Usable {
    round: &'static Round,
    mach: Number,
    value: Value,
}

/// The usable rounds of a projectile for a coefficient, in printed order.
fn usable(projectile: ReferenceProjectile, coefficient: Coefficient) -> Vec<Usable> {
    let reduction = projectile.yaw_reduction(coefficient);
    projectile
        .rounds()
        .iter()
        .filter_map(|round| {
            let cell = match coefficient {
                Coefficient::OverturningMoment => round.overturning_moment(),
                Coefficient::LiftForce => round.lift_force(),
            };
            let printed = cell.printed()?;
            let value = match reduction {
                YawReduction::ReducedToZeroYaw => {
                    Value::Reduced(round.zero_yaw_overturning_moment()?)
                }
                YawReduction::NoSignificantYawDependenceReported => {
                    Value::AsPrinted(printed.number())
                }
                YawReduction::RangeValuesBelow { .. } => {
                    if compare(round.printed_total_yaw().number(), YAW_LIMIT) != Ordering::Less {
                        return None;
                    }
                    Value::AsPrinted(printed.number())
                }
            };
            Some(Usable {
                round,
                mach: round.printed_mach().number(),
                value,
            })
        })
        .collect()
}

/// One node from the rounds of a group (in increasing order of Mach
/// number). `None` for an empty group.
fn node(
    coefficient: Coefficient,
    yaw_reduction: YawReduction,
    group: &[Usable],
) -> Option<CoefficientNode> {
    let machs: Vec<Number> = group.iter().map(|usable| usable.mach).collect();
    let mach = mean_of_printed(&machs)?;
    let lowest_mach = Printed::new(*machs.first()?).value();
    let highest_mach = Printed::new(*machs.last()?).value();
    let printed: Option<Vec<Number>> = group
        .iter()
        .map(|usable| match usable.value {
            Value::AsPrinted(number) => Some(number),
            Value::Reduced(_) => None,
        })
        .collect();
    let value = match printed {
        Some(numbers) => mean_of_printed(&numbers)?,
        None => {
            let sum: f64 = group.iter().map(|usable| usable.value.get()).sum();
            sum / group.len() as f64
        }
    };
    let first = group.first()?.value.get();
    let (lowest, highest) = group.iter().map(|usable| usable.value.get()).fold(
        (first, first),
        |(lowest, highest), value| {
            (
                if value < lowest { value } else { lowest },
                if value > highest { value } else { highest },
            )
        },
    );
    let effective: Option<Vec<f64>> = group
        .iter()
        .map(|usable| usable.round.effective_squared_yaw())
        .collect();
    let largest_effective_squared_yaw = effective.and_then(|values| {
        values
            .into_iter()
            .reduce(|largest, value| if value > largest { value } else { largest })
    });
    let largest_total_yaw = group
        .iter()
        .map(|usable| usable.round.printed_total_yaw())
        .reduce(|largest, yaw| {
            if compare(yaw.number(), largest.number()) == Ordering::Greater {
                yaw
            } else {
                largest
            }
        })?;
    Some(CoefficientNode {
        coefficient,
        mach,
        value,
        lowest,
        highest,
        lowest_mach,
        highest_mach,
        rounds: group.iter().map(|usable| usable.round).collect(),
        values: group.iter().map(|usable| usable.value.get()).collect(),
        yaw_reduction,
        largest_effective_squared_yaw,
        largest_total_yaw,
    })
}

pub(crate) fn nodes(
    projectile: ReferenceProjectile,
    coefficient: Coefficient,
) -> Result<Vec<CoefficientNode>, Error> {
    let quantity = match coefficient {
        Coefficient::OverturningMoment => "overturning moment coefficient nodes",
        Coefficient::LiftForce => "lift force coefficient nodes",
    };
    if projectile.rounds().is_empty() {
        return Err(Error::NotAvailable {
            projectile,
            quantity,
            reason: "the report gives only drag measurements for the rounds fired with a live \
                     tracer; the spark-range rounds are those of the burnt tracer",
        });
    }
    let yaw_reduction = projectile.yaw_reduction(coefficient);
    let mut rounds = usable(projectile, coefficient);
    // A stable sort: rounds of equal Mach number keep their printed order.
    rounds.sort_by(|a, b| compare(a.mach, b.mach));
    let mut nodes = Vec::new();
    let mut group: Vec<Usable> = Vec::new();
    for usable in rounds {
        if let Some(previous) = group.last() {
            if gap_exceeds(previous.mach, usable.mach, WIDTH) {
                nodes.extend(node(coefficient, yaw_reduction, &group));
                group.clear();
            }
        }
        group.push(usable);
    }
    nodes.extend(node(coefficient, yaw_reduction, &group));
    Ok(nodes)
}

/// The scatter of repeat shots about the means of their nodes: the pooled
/// within-node standard deviation of a coefficient for a projectile. See
/// [`ReferenceProjectile::repeat_shot_scatter`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct RepeatShotScatter {
    standard_deviation: f64,
    degrees_of_freedom: usize,
    nodes: usize,
    rounds: usize,
}

impl RepeatShotScatter {
    /// The pooled standard deviation s_p, in the coefficient's units.
    #[must_use]
    pub fn standard_deviation(&self) -> f64 {
        self.standard_deviation
    }

    /// Its degrees of freedom ν = Σ (n − 1) over the nodes of at least two
    /// rounds.
    #[must_use]
    pub fn degrees_of_freedom(&self) -> usize {
        self.degrees_of_freedom
    }

    /// The number of nodes of at least two rounds.
    #[must_use]
    pub fn nodes(&self) -> usize {
        self.nodes
    }

    /// The number of rounds in those nodes.
    #[must_use]
    pub fn rounds(&self) -> usize {
        self.rounds
    }
}

pub(crate) fn repeat_shot_scatter(
    projectile: ReferenceProjectile,
    coefficient: Coefficient,
) -> Result<RepeatShotScatter, Error> {
    let nodes = nodes(projectile, coefficient)?;
    let groups: Vec<&[f64]> = nodes
        .iter()
        .filter(|node| node.values.len() >= 2)
        .map(|node| node.values.as_slice())
        .collect();
    if groups.is_empty() {
        return Err(Error::NotAvailable {
            projectile,
            quantity: match coefficient {
                Coefficient::OverturningMoment => {
                    "the repeat-shot scatter of the overturning moment coefficient"
                }
                Coefficient::LiftForce => "the repeat-shot scatter of the lift force coefficient",
            },
            reason: "no node has two rounds, so the rounds give no estimate of their scatter",
        });
    }
    let (standard_deviation, degrees_of_freedom) = pooled_standard_deviation(&groups)?;
    Ok(RepeatShotScatter {
        standard_deviation,
        degrees_of_freedom,
        nodes: groups.len(),
        rounds: groups.iter().map(|group| group.len()).sum(),
    })
}

pub(crate) fn node_scatter_uncertainty(
    projectile: ReferenceProjectile,
    coefficient: Coefficient,
    round_standard_deviation: f64,
) -> Result<CoefficientUncertainty, Error> {
    if !(round_standard_deviation.is_finite() && round_standard_deviation > 0.0) {
        return Err(Error::Core(openballistics::Error::InvalidParameter {
            parameter: "round standard deviation",
            value: round_standard_deviation,
            expected: "a finite, positive number in the coefficient's units",
        }));
    }
    // The same condition as for the table the knots belong to.
    table(projectile, coefficient)?;
    let knots = nodes(projectile, coefficient)?
        .iter()
        .map(|node| {
            Ok((
                node.mach,
                standard_error_of_mean(round_standard_deviation, node.values.len())?,
            ))
        })
        .collect::<Result<Vec<(f64, f64)>, Error>>()?;
    Ok(CoefficientUncertainty::absolute_profile(
        MachProfile::knots(&knots),
        MachCorrelation::Independent,
    ))
}

pub(crate) fn table(
    projectile: ReferenceProjectile,
    coefficient: Coefficient,
) -> Result<CoefficientTable, Error> {
    let nodes = nodes(projectile, coefficient)?;
    if nodes.len() < 2 {
        return Err(Error::NotAvailable {
            projectile,
            quantity: match coefficient {
                Coefficient::OverturningMoment => "an overturning moment coefficient table",
                Coefficient::LiftForce => "a lift force coefficient table",
            },
            reason: "a table needs at least two nodes",
        });
    }
    let points: Vec<(f64, f64)> = nodes
        .iter()
        .map(|node| (node.mach(), node.value()))
        .collect();
    Ok(CoefficientTable::with_interpolation(
        &points,
        Interpolation::Linear,
    )?)
}

/// The normal force coefficient at each lift force node of a projectile:
/// `(Mach number, C_Nα)`, with
///
/// C_Nα = C_Lα + C_D
///
/// (R. L. McCoy, *Modern Exterior Ballistics*, (13.72); (13.66) at a yaw,
/// without its factor cos α_t on the lift), where C_Lα is the value of the
/// node and C_D the arithmetic mean of the drag coefficients that the
/// report prints for the rounds of that node: their range values, at the
/// yaw of each round.
///
/// The mean of the printed drag coefficients is exact (one correctly
/// rounded division); the sum of the two means adds one rounding.
pub(crate) fn normal_force_points(
    projectile: ReferenceProjectile,
) -> Result<Vec<(f64, f64)>, Error> {
    nodes(projectile, Coefficient::LiftForce)?
        .iter()
        .map(|node| {
            let drags: Option<Vec<Number>> = node
                .rounds
                .iter()
                .map(|round| round.drag().printed().map(Printed::number))
                .collect();
            let drag = drags
                .as_deref()
                .and_then(mean_of_printed)
                .ok_or(Error::NotAvailable {
                    projectile,
                    quantity: "a normal force coefficient table",
                    reason: "the report prints no legible drag coefficient for a round of a \
                             lift force node, and the normal force is the lift force plus the \
                             drag of the same rounds",
                })?;
            Ok((node.mach, node.value + drag))
        })
        .collect()
}

pub(crate) fn normal_force_table(
    projectile: ReferenceProjectile,
) -> Result<CoefficientTable, Error> {
    let points = normal_force_points(projectile)?;
    if points.len() < 2 {
        return Err(Error::NotAvailable {
            projectile,
            quantity: "a normal force coefficient table",
            reason: "a table needs at least two nodes",
        });
    }
    Ok(CoefficientTable::with_interpolation(
        &points,
        Interpolation::Linear,
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_public_width_is_the_exact_decimal_used() {
        assert_eq!(
            Printed::new(WIDTH).value().to_bits(),
            REPEAT_SHOT_MACH_WIDTH.to_bits()
        );
        assert_eq!(
            Printed::new(YAW_LIMIT).value().to_bits(),
            RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES.to_bits()
        );
    }

    /// The comparisons are exact in decimal: .753 − .703 is not more than
    /// .05, although the same subtraction in binary floating point gives
    /// 0.050000000000000044.
    #[test]
    fn gaps_are_compared_in_decimal() {
        assert!(!gap_exceeds((703, 3), (753, 3), WIDTH));
        assert!(gap_exceeds((703, 3), (754, 3), WIDTH));
        assert!(!gap_exceeds((70, 2), (753, 3), (53, 3)));
        assert!(gap_exceeds((7, 1), (753, 3), WIDTH));
        assert_eq!(compare((5, 0), (500, 2)), Ordering::Equal);
        assert_eq!(compare((734, 2), (6, 0)), Ordering::Greater);
        assert_eq!(compare((448, 2), (6, 0)), Ordering::Less);
    }

    /// (.703 + .753)/2 = .728 and (2.61 + 2.62 + 2.69)/3 = 2.64, each the
    /// double nearest the exact mean; mixed decimals are aligned.
    #[test]
    fn means_of_printed_numbers_are_correctly_rounded() {
        assert_eq!(mean_of_printed(&[(703, 3), (753, 3)]), Some(0.728));
        assert_eq!(mean_of_printed(&[(261, 2), (262, 2), (269, 2)]), Some(2.64));
        assert_eq!(mean_of_printed(&[(5, 1), (25, 2)]), Some(0.375));
        assert_eq!(mean_of_printed(&[]), None);
    }
}
