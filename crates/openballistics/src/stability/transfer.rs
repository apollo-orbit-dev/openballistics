// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The transfer of a moment coefficient to another centre of gravity on
//! the same external shape.
//!
//! # Model
//!
//! The aerodynamic force on a body of a given external shape in a given
//! flow does not depend on where its centre of gravity is; the moment
//! about the centre of gravity does. Let the centre of gravity move along
//! the axis by Δ calibres toward the tail. The moment about the new point
//! is the moment about the old one plus the moment of the force about the
//! new point, M⃗′ = M⃗ + Δ d x̂ × F⃗ with x̂ the unit vector along the axis
//! toward the nose. A force normal to the axis, ½ρV²S C_N sin α_t, and a
//! moment ½ρV²S d C_M sin α_t then give
//!
//! Ĉ_M = C_M + Δ C_N,
//!
//! which is R. L. McCoy, *Modern Exterior Ballistics*, Table 2.1 (Sec.
//! 2.13), for the pair of the overturning moment and the normal force,
//! (C_Mα, C_Nα) (also (13.67) and (14.14)), and for the pair of the Magnus
//! moment and the Magnus force, (C_Mpα, C_Npα). The axial force has no
//! moment about a point on the axis. Force coefficients (C_D, C_Lα, C_Nα,
//! C_Npα) are unchanged. Consistency with the centre of pressure, McCoy
//! (2.25), C_Mα = C_Nα (CG − CP_N) with positions in calibres from the
//! nose: moving the centre of gravity aft by Δ adds Δ C_Nα.
//!
//! The transfer is exact for one external shape and for nothing else. It
//! says nothing about a body of another shape, and it is not offered for
//! the pitch damping moment, whose transfer needs the pitch damping force.
//!
//! # The grid of a result
//!
//! Both table functions here form a table from two tables by one rule. The
//! Mach interval of the result is the intersection of the intervals of
//! the two inputs. Its nodes are the two ends of that interval and every
//! node of either input inside it. The value at a node is formed from the
//! two inputs evaluated there, each with its own interpolation. The result
//! uses the interpolation asked for.
//!
//! If both inputs and the result are interpolated linearly, the result is
//! the stated combination of the two piecewise-linear inputs at every Mach
//! number of the interval, not only at the nodes. With a cubic input or
//! result that holds at the nodes only. No node is dropped and nothing is
//! extrapolated: outside the interval the result returns
//! [`Error::MachOutOfRange`] like any [`CoefficientTable`].
//!
//! The result takes the stronger [origin](CoefficientOrigin) of its two
//! inputs: borrowed before estimated before given (the first input's, when
//! both rank the same). It is marked
//! [fitted](CoefficientTable::is_fitted) if either input is.

use alloc::vec::Vec;

use super::{CoefficientOrigin, CoefficientTable};
use crate::drag::Interpolation;
use crate::error::Error;
use crate::uncertainty::{CoefficientUncertainty, MachCorrelation, MachProfile};
use crate::units::Length;

/// A shift of the centre of gravity along the axis of a projectile, in
/// calibres (reference diameters), positive toward the tail: the new
/// position minus the old one, both measured from the nose (the Δ_CG of
/// R. L. McCoy, *Modern Exterior Ballistics*, Table 2.1). Finite.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(
        try_from = "CenterOfGravityShiftData",
        into = "CenterOfGravityShiftData"
    )
)]
pub struct CenterOfGravityShift {
    calibers: f64,
}

impl CenterOfGravityShift {
    /// A shift of `calibers` calibres toward the tail (negative: toward
    /// the nose).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the value is finite.
    pub fn from_calibers(calibers: f64) -> Result<Self, Error> {
        if !calibers.is_finite() {
            return Err(Error::InvalidParameter {
                parameter: "centre of gravity shift",
                value: calibers,
                expected: "a finite shift in calibres, positive toward the tail",
            });
        }
        Ok(Self { calibers })
    }

    /// The shift from a centre of gravity `from` calibres behind the nose
    /// tip to one `to` calibres behind it: `to − from`.
    ///
    /// For two bodies of the same external shape the datum does not
    /// matter. For two bodies of different length, measuring both
    /// positions from the nose tip is a choice (it lays the two noses on
    /// one another), and each position is in calibres of its own body.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless both positions and their
    /// difference are finite.
    pub fn between_positions_from_nose(from: f64, to: f64) -> Result<Self, Error> {
        for position in [from, to] {
            if !position.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: "centre of gravity position",
                    value: position,
                    expected: "a finite distance from the nose tip in calibres",
                });
            }
        }
        Self::from_calibers(to - from)
    }

    /// A shift given as a length toward the tail, for a projectile of the
    /// given reference diameter: the length divided by the diameter.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the diameter is finite
    /// and positive and the shift is finite.
    pub fn from_lengths(shift_toward_tail: Length, diameter: Length) -> Result<Self, Error> {
        let d = diameter.meters();
        if !(d.is_finite() && d > 0.0) {
            return Err(Error::InvalidParameter {
                parameter: "diameter",
                value: d,
                expected: "a finite, positive diameter (m)",
            });
        }
        Self::from_calibers(shift_toward_tail.meters() / d)
    }

    /// The shift in calibres, positive toward the tail.
    #[must_use]
    pub fn calibers(&self) -> f64 {
        self.calibers
    }

    /// The opposite shift: back from the new centre of gravity to the old
    /// one.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            calibers: -self.calibers,
        }
    }
}

/// Serialized form of a [`CenterOfGravityShift`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(rename = "CenterOfGravityShift")]
struct CenterOfGravityShiftData {
    calibers: f64,
}

#[cfg(feature = "serde")]
impl TryFrom<CenterOfGravityShiftData> for CenterOfGravityShift {
    type Error = Error;
    fn try_from(data: CenterOfGravityShiftData) -> Result<Self, Error> {
        Self::from_calibers(data.calibers)
    }
}

#[cfg(feature = "serde")]
impl From<CenterOfGravityShift> for CenterOfGravityShiftData {
    fn from(shift: CenterOfGravityShift) -> Self {
        Self {
            calibers: shift.calibers,
        }
    }
}

/// The table of `combine(first(M), second(M))` on the grid of the module
/// documentation.
fn combined(
    first: &CoefficientTable,
    second: &CoefficientTable,
    interpolation: Interpolation,
    combine: impl Fn(f64, f64) -> f64,
) -> Result<CoefficientTable, Error> {
    let (first_min, first_max) = first.mach_range();
    let (second_min, second_max) = second.mach_range();
    let low = if second_min > first_min {
        second_min
    } else {
        first_min
    };
    let high = if second_max < first_max {
        second_max
    } else {
        first_max
    };
    // Table Mach numbers are finite, so the comparison is total.
    if low >= high {
        return Err(Error::CoefficientTablesDoNotOverlap {
            first: (first_min, first_max),
            second: (second_min, second_max),
        });
    }
    // The two ends and, in order, every node of either table strictly
    // between them (a merge of two increasing lists, equal Mach numbers
    // once).
    let mut machs = Vec::with_capacity(first.mach_numbers().len() + second.mach_numbers().len());
    machs.push(low);
    let inside = |mach: &&f64| **mach > low && **mach < high;
    let mut a = first.mach_numbers().iter().filter(inside).peekable();
    let mut b = second.mach_numbers().iter().filter(inside).peekable();
    loop {
        let next = match (a.peek(), b.peek()) {
            (Some(&&x), Some(&&y)) => {
                if x <= y {
                    a.next();
                }
                if y <= x {
                    b.next();
                }
                if x <= y { x } else { y }
            }
            (Some(&&x), None) => {
                a.next();
                x
            }
            (None, Some(&&y)) => {
                b.next();
                y
            }
            (None, None) => break,
        };
        machs.push(next);
    }
    machs.push(high);
    let points = machs
        .into_iter()
        .map(|mach| {
            Ok((
                mach,
                combine(first.coefficient(mach)?, second.coefficient(mach)?),
            ))
        })
        .collect::<Result<Vec<(f64, f64)>, Error>>()?;
    Ok(
        CoefficientTable::with_interpolation(&points, interpolation)?
            .with_origin(CoefficientOrigin::strongest(
                first.origin(),
                second.origin(),
            ))
            .with_fitted(first.is_fitted() || second.is_fitted()),
    )
}

/// The normal force coefficient C_Nα from the lift force coefficient C_Lα
/// and the drag coefficient C_D, as a table:
///
/// C_Nα = C_Lα + C_D,
///
/// the zero-yaw relation of R. L. McCoy, *Modern Exterior Ballistics*,
/// (13.72). It follows from resolving the force along and across the axis
/// ((2.12) and (2.13)), which at a total angle of attack α_t gives
/// C_Nα = C_D + C_Lα cos α_t (13.66); this function uses the zero-yaw form
/// and is exact for zero-yaw values of both inputs. For values measured at
/// a yaw the term (1 − cos α_t) C_Lα is left out: 0.5 % of C_Lα at 6
/// degrees, 1.5 % at 10 degrees and 5 % at 18 degrees.
///
/// `drag` is the drag coefficient of the same body as a table against Mach
/// number, referred to the same reference area as `lift_force`. The grid
/// and the origin of the result follow the rule stated for
/// [`transfer_moment_coefficient`].
///
/// **Experimental.**
///
/// # Errors
///
/// - [`Error::CoefficientTablesDoNotOverlap`] if the Mach intervals of the
///   two tables have no interval in common.
/// - [`Error::InvalidCoefficientTable`] if a table cannot be built from
///   the sums (two nodes of the inputs so close in Mach number that the
///   slope between their values is not finite).
pub fn normal_force_table(
    lift_force: &CoefficientTable,
    drag: &CoefficientTable,
    interpolation: Interpolation,
) -> Result<CoefficientTable, Error> {
    combined(lift_force, drag, interpolation, |lift, drag| lift + drag)
}

/// A moment coefficient about a centre of gravity shifted by `shift` on
/// the same external shape, as a table:
///
/// Ĉ_M = C_M + Δ C_N,
///
/// with Δ the shift in calibres, positive toward the tail (R. L. McCoy,
/// *Modern Exterior Ballistics*, Table 2.1; (13.67) and (14.14) for the
/// overturning moment). `moment` and `force` are a pair: the overturning
/// moment C_Mα with the normal force C_Nα ([`normal_force_table`]), or the
/// Magnus moment C_Mpα with the Magnus force C_Npα.
///
/// The aerodynamic force on a body of a given external shape in a given
/// flow does not depend on where its centre of gravity is; the moment
/// about the centre of gravity does. The moment about a point Δ calibres
/// further aft on the axis is the moment about the old point plus the
/// moment of the force about the new one, and a force normal to the axis
/// with the coefficient C_N adds Δ C_N to the moment coefficient. The axial
/// force has no moment about a point on the axis, and force coefficients
/// are unchanged. In terms of the centre of pressure, McCoy (2.25),
/// C_Mα = C_Nα (CG − CP_N) with positions in calibres from the nose: moving
/// the centre of gravity aft by Δ adds Δ C_Nα.
///
/// The transfer is exact when the two centres of gravity belong to bodies
/// of the same external shape, and for nothing else. That they do is the
/// caller's statement; nothing here can check it. It is not offered for
/// the pitch damping moment, whose transfer needs the pitch damping force.
///
/// # The grid of the result
///
/// The Mach interval of the result is the intersection of the intervals of
/// the two tables. Its nodes are the two ends of that interval and every
/// node of either table inside it. The value at a node is formed from the
/// two tables evaluated there, each with its own interpolation. The result
/// uses `interpolation`.
///
/// If both tables and the result are interpolated linearly, the result is
/// the transfer of the two piecewise-linear inputs at every Mach number of
/// the interval, not only at the nodes. With a cubic input or result that
/// holds at the nodes only. No node is dropped and nothing is
/// extrapolated: outside the interval the result returns
/// [`Error::MachOutOfRange`] like any [`CoefficientTable`].
///
/// The result takes the stronger [origin](CoefficientOrigin) of the two
/// tables: borrowed before estimated before given (that of `moment`, when
/// both rank the same). It is marked [fitted](CoefficientTable::is_fitted)
/// if either table is.
///
/// Each node value is one product and one sum, so its rounding error is at
/// most one unit in the last place of the larger of |C_M|, |Δ C_N| and the
/// result. A shift of zero returns the values of `moment` unchanged on the
/// common grid.
///
/// **Experimental.**
///
/// # Example
///
/// ```
/// use openballistics::drag::Interpolation;
/// use openballistics::stability::{
///     CenterOfGravityShift, CoefficientTable, transfer_moment_coefficient,
/// };
///
/// let linear = Interpolation::Linear;
/// let overturning_moment =
///     CoefficientTable::with_interpolation(&[(0.5, 2.5), (2.5, 2.5)], linear)?;
/// let normal_force = CoefficientTable::with_interpolation(&[(0.5, 2.75), (2.5, 2.75)], linear)?;
/// // The centre of gravity a quarter of a calibre further aft.
/// let shift = CenterOfGravityShift::from_calibers(0.25)?;
/// let moved = transfer_moment_coefficient(&overturning_moment, &normal_force, shift, linear)?;
/// assert_eq!(moved.coefficient(1.0)?, 2.5 + 0.25 * 2.75);
/// # Ok::<(), openballistics::Error>(())
/// ```
///
/// # Errors
///
/// - [`Error::CoefficientTablesDoNotOverlap`] if the Mach intervals of the
///   two tables have no interval in common.
/// - [`Error::InvalidCoefficientTable`] if a table cannot be built from
///   the results (a value that is not finite, or two nodes of the inputs
///   so close in Mach number that the slope between their values is not
///   finite).
pub fn transfer_moment_coefficient(
    moment: &CoefficientTable,
    force: &CoefficientTable,
    shift: CenterOfGravityShift,
    interpolation: Interpolation,
) -> Result<CoefficientTable, Error> {
    let delta = shift.calibers();
    combined(moment, force, interpolation, |moment, force| {
        moment + delta * force
    })
}

/// The overturning moment table C_Mα + Δ C_Nα of a fitted or trial shift
/// of Δ calibres toward the tail: [`transfer_moment_coefficient`] with the
/// interpolation of the moment table. The fits of [`crate::truing`] form
/// every trial table and the corrected table through this one function, so
/// that the corrected projectile reproduces the fitted trajectory.
pub(crate) fn shifted_overturning_moment(
    moment: &CoefficientTable,
    normal_force: &CoefficientTable,
    calibers: f64,
) -> Result<CoefficientTable, Error> {
    transfer_moment_coefficient(
        moment,
        normal_force,
        CenterOfGravityShift::from_calibers(calibers)?,
        moment.interpolation(),
    )
}

/// The uncertainty of a transferred moment coefficient that comes from an
/// uncertain shift of the centre of gravity: an absolute term, fully
/// correlated across Mach number, with the profile σ_Δ C_N(M) at the nodes
/// of `force`, for [`crate::uncertainty`].
///
/// The transfer Ĉ_M = C_M + Δ C_N is linear in Δ, so an error u σ_Δ of the
/// shift (u one random deviate for the whole table) changes the
/// transferred coefficient by u σ_Δ C_N(M): for a given force table no
/// linearization is involved. If the force table is uncertain too and
/// carries a term of its own, the product of the two errors is in neither
/// term: for independent errors of zero mean its variance is σ_Δ² σ_N²,
/// which is (σ_N / C_N)² of the variance of this term.
/// The profile keeps the sign of the force coefficient, so that a force
/// that changes sign moves the moment in opposite directions on its two
/// sides, as the transfer does; where the force is positive throughout
/// (the normal force), the profile is the standard deviation σ_Δ |C_N(M)|.
///
/// The profile is linear between the nodes of `force`. It equals
/// σ_Δ C_N(M) at every Mach number if `force` is interpolated linearly,
/// and at its nodes only otherwise. It is defined over the Mach range of
/// `force`, which contains the range of every table that
/// [`transfer_moment_coefficient`] forms with it.
///
/// `shift_standard_deviation_calibers` is the standard deviation of the
/// shift in calibres. It is the caller's: this library has no default for
/// it. It contains the error of both centres of gravity.
///
/// **Experimental.**
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless the standard deviation is
/// finite and positive.
pub fn shift_uncertainty(
    force: &CoefficientTable,
    shift_standard_deviation_calibers: f64,
) -> Result<CoefficientUncertainty, Error> {
    let sigma = shift_standard_deviation_calibers;
    if !(sigma.is_finite() && sigma > 0.0) {
        return Err(Error::InvalidParameter {
            parameter: "standard deviation of the centre of gravity shift",
            value: sigma,
            expected: "a finite, positive number of calibres",
        });
    }
    let knots: Vec<(f64, f64)> = force
        .points()
        .map(|(mach, value)| (mach, sigma * value))
        .collect();
    Ok(CoefficientUncertainty::absolute_profile(
        MachProfile::knots(&knots),
        MachCorrelation::Full,
    ))
}
