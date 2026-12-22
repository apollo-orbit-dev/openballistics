// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Measured nodes: the rounds of a projectile gathered into points of a
//! coefficient against Mach number.

use alloc::vec::Vec;
use core::cmp::Ordering;

use openballistics::drag::Interpolation;
use openballistics::stability::CoefficientTable;
use openballistics::units::Angle;

use crate::ReferenceProjectile;
use crate::error::Error;
use crate::round::{Printed, Round, power_of_ten};
use crate::tables::Number;

/// The width in Mach number within which rounds count as repeat shots of
/// one test condition and are averaged into one node: rounds are sorted
/// by Mach number, and a new node starts wherever the gap to the next
/// round is more than this width.
///
/// This is the one free choice in the crate. The firings were made in
/// groups at a few nominal Mach numbers, and within a group the Mach
/// numbers of the rounds differ by a few hundredths; the width separates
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

/// The total angle of attack, in degrees, below which the rounds of
/// BRL-MR-3810 are used as range values. Its tables have no round between
/// 5.00 and 7.34 degrees.
pub(crate) const RANGE_VALUE_YAW_LIMIT_DEGREES: f64 = 6.0;

/// [`RANGE_VALUE_YAW_LIMIT_DEGREES`] as a printed decimal.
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
    ///
    /// BRL-MR-3810 found a dependence on yaw for both and corrected its
    /// own curves with a cubic overturning moment coefficient C_2 (its
    /// Figure 27, ordinate 0 to −15) and a cubic lift force coefficient
    /// a_2 (Figure 31, ordinate 0 to 20), which it gives as plots only.
    /// The values here are therefore biased: C_Mα low by |C_2| δ_e² and
    /// C_Lα high by about a_2 δ², where the effective squared yaw δ_e² of
    /// the rounds used is at most 0.0070 for the Ball M33, 0.0104 for the
    /// API M8 and 0.0024 for the APIT M20
    /// ([`CoefficientNode::largest_effective_squared_yaw`]). With the
    /// extreme ordinates of the two figures the bias is at most 0.16 in
    /// C_Mα and about 0.2 in C_Lα; the actual coefficients are not known to
    /// this crate.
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
///    only those with a total angle of attack below 6 degrees
///    ([`YawReduction::RangeValuesBelow`]). The value of a round is its
///    printed range value, except that C_Mα of the 7.62 mm match bullets
///    is first reduced to zero yaw
///    ([`Round::zero_yaw_overturning_moment`]).
/// 2. The usable rounds are sorted by Mach number. A new node starts
///    wherever the gap to the next round is more than
///    [`REPEAT_SHOT_MACH_WIDTH`].
/// 3. The Mach number and the value of a node are the arithmetic means of
///    those of its rounds.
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
    yaw_reduction: YawReduction,
    largest_effective_squared_yaw: Option<f64>,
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
}

#[cfg(feature = "serde")]
impl serde::Serialize for CoefficientNode {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let labels: Vec<&'static str> = self.round_labels().collect();
        let mut state = serializer.serialize_struct("CoefficientNode", 10)?;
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
    Some(CoefficientNode {
        coefficient,
        mach,
        value,
        lowest,
        highest,
        lowest_mach,
        highest_mach,
        rounds: group.iter().map(|usable| usable.round).collect(),
        yaw_reduction,
        largest_effective_squared_yaw,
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
            RANGE_VALUE_YAW_LIMIT_DEGREES.to_bits()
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
