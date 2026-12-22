// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Spin, aerodynamic coefficients and the linearized stability of a
//! spinning projectile.
//!
//! # Model
//!
//! The quantities here are those of the linearized theory of pitching and
//! yawing motion of R. L. McCoy, *Modern Exterior Ballistics*, Ch. 10. The
//! complex yaw ξ = α + iβ (real part up, imaginary part to the right, seen
//! from behind) of a symmetric projectile obeys (10.66):
//!
//! ξ″ + (H − iP) ξ′ − (M + iPT) ξ = −iPG,
//!
//! where ′ is the derivative with respect to the path length s in
//! calibers, and, with starred coefficients C* = (ρ S d / 2m) C,
//! S = π d²/4, k_x⁻² = m d²/I_x and k_y⁻² = m d²/I_y:
//!
//! - P = (I_x/I_y)(p d / V), the spin term (10.42);
//! - M = k_y⁻² C*_Mα, the overturning term;
//! - H = C*_Lα − C*_D − k_y⁻² (C*_Mq + C*_Mα̇), the damping term;
//! - T = C*_Lα + k_x⁻² C*_Mpα, the Magnus and lift term.
//!
//! (The damping sum uses C_Mα̇, the moment due to the rate of change of the
//! angle of attack. Several printed forms in the book lose the dot; the
//! verified form is used.)
//!
//! The gyroscopic stability factor is S_g = P²/(4M) (10.85) and the
//! dynamic stability factor S_d = 2T/H (10.107). The epicyclic modes are
//! the roots λ + iφ′ of the characteristic equation of (10.66), given
//! exactly by (10.96) and (10.97).
//!
//! The linear theory assumes small yaw (products of the yaw components
//! and of starred coefficients are dropped), nearly flat fire, and
//! coefficients that are constant over the part of the path considered;
//! these define the model (McCoy Ch. 10). The coefficients are the
//! small-yaw (zero-yaw) values. A projectile with a destabilizing
//! overturning moment (C_Mα > 0, the spin-stabilized case) needs S_g > 1.
//!
//! # Units and signs
//!
//! The coefficients follow the aeroballistic convention of McCoy Ch. 2:
//! C_Mα > 0 is a destabilizing (overturning) moment and a negative sum
//! C_Mq + C_Mα̇ damps the yaw. Positive spin is clockwise seen from behind
//! (a right-hand twist). Frequencies φ′ and damping exponents λ are per
//! caliber of path length.

use alloc::string::String;
use alloc::vec::Vec;
use core::f64::consts::PI;

use crate::drag::{Interpolation, interpolate, shape_preserving_slopes};
use crate::error::Error;
use crate::units::{Angle, AngularVelocity, Density, Length, Mass, MomentOfInertia, Velocity};

mod origin;
mod transfer;

pub use origin::{CoefficientOrigin, CoefficientOrigins, EstimationMethod};
pub(crate) use transfer::shifted_overturning_moment;
pub use transfer::{
    CenterOfGravityShift, normal_force_table, shift_uncertainty, transfer_moment_coefficient,
};

/// One of the aerodynamic coefficient tables of [`SpinProperties`], to
/// name a table (for example in [`crate::uncertainty`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum CoefficientKind {
    /// The spin damping moment coefficient C_lp
    /// ([`SpinProperties::with_spin_damping`]).
    SpinDamping,
    /// The zero-yaw overturning moment coefficient C_Mα
    /// ([`SpinProperties::with_overturning_moment`]).
    OverturningMoment,
    /// The lift force coefficient C_Lα
    /// ([`SpinProperties::with_lift_force`]).
    LiftForce,
    /// The pitch damping moment coefficient sum C_Mq + C_Mα̇
    /// ([`SpinProperties::with_pitch_damping`]).
    PitchDamping,
    /// The Magnus moment coefficient C_Mpα: the zero-yaw table
    /// ([`SpinProperties::with_magnus_moment`]) and the yaw-dependent table
    /// ([`SpinProperties::with_yaw_dependent_magnus_moment`]) together.
    MagnusMoment,
    /// The Magnus force coefficient C_Npα
    /// ([`SpinProperties::with_magnus_force`]).
    MagnusForce,
    /// The yaw drag coefficient C_Dδ²
    /// ([`SpinProperties::with_yaw_drag`]).
    YawDrag,
    /// The yaw term C_Mα2 of the overturning moment coefficient
    /// ([`SpinProperties::with_overturning_moment_yaw_term`]).
    OverturningMomentYawTerm,
    /// The pitch damping force coefficient sum C_Nq + C_Nα̇
    /// ([`SpinProperties::with_pitch_damping_force`]).
    PitchDampingForce,
}

impl CoefficientKind {
    /// The name used in error messages, with its article.
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::SpinDamping => "the spin damping moment coefficient",
            Self::OverturningMoment => "the overturning moment coefficient",
            Self::LiftForce => "the lift force coefficient",
            Self::PitchDamping => "the pitch damping moment coefficient",
            Self::MagnusMoment => "the Magnus moment coefficient",
            Self::MagnusForce => "the Magnus force coefficient",
            Self::YawDrag => "the yaw drag coefficient",
            Self::OverturningMomentYawTerm => "the yaw term of the overturning moment coefficient",
            Self::PitchDampingForce => "the pitch damping force coefficient",
        }
    }
}

impl From<crate::estimation::spin73::Spin73Coefficient> for CoefficientKind {
    fn from(coefficient: crate::estimation::spin73::Spin73Coefficient) -> Self {
        use crate::estimation::spin73::Spin73Coefficient;
        match coefficient {
            Spin73Coefficient::SpinDamping => Self::SpinDamping,
            Spin73Coefficient::MagnusForce => Self::MagnusForce,
            Spin73Coefficient::MagnusMoment => Self::MagnusMoment,
            Spin73Coefficient::PitchDamping => Self::PitchDamping,
        }
    }
}

/// The change of one node value of a coefficient table:
/// C′ = C (1 + `relative`) + `absolute`. A node whose two parts are both
/// exactly zero keeps its value bit for bit (so does a table of −0.0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NodeChange {
    /// The sum of the relative parts (a fraction of the node's value).
    pub(crate) relative: f64,
    /// The sum of the absolute parts (coefficient units).
    pub(crate) absolute: f64,
}

impl NodeChange {
    fn apply(&self, value: f64) -> f64 {
        if self.relative == 0.0 && self.absolute == 0.0 {
            value
        } else {
            value * (1.0 + self.relative) + self.absolute
        }
    }
}

/// The error of a node value that a perturbation made unusable.
fn perturbation_invalid(
    kind: CoefficientKind,
    mach: f64,
    nominal: f64,
    perturbed: f64,
    reason: &'static str,
) -> Error {
    Error::CoefficientPerturbationInvalid {
        coefficient: kind.name(),
        mach,
        nominal,
        perturbed,
        reason,
    }
}

/// A tabulated aerodynamic coefficient as a function of Mach number.
///
/// Like a [`DragTable`](crate::drag::DragTable), but the values may have
/// either sign. Mach numbers must be finite, non-negative and strictly
/// increasing, with at least two points, and the values finite. The table
/// is used exactly as given (never thinned, smoothed or fitted), is
/// interpolated with one of the methods of [`Interpolation`] and is never
/// extrapolated: a Mach number outside it is [`Error::MachOutOfRange`].
///
/// A table records where its numbers come from
/// ([`origin`](Self::origin), [`CoefficientOrigin`]): the caller's own, an
/// estimation method of this library, or another projectile. Two tables
/// are equal only if their origins are too. With the `serde` feature the
/// origin is serialized with the table, and a serialized table without one
/// is the caller's own ([`CoefficientOrigin::Given`]).
///
/// Independently of its origin, a table whose values a fit of
/// [`crate::truing`] has corrected against observations is marked fitted
/// ([`is_fitted`](Self::is_fitted)). The mark is compared by `==` too. It
/// is serialized as `fitted: true` and left out of the serialized form of
/// a table that is not fitted, so a serialized table without the key is
/// not fitted.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "CoefficientTableData", into = "CoefficientTableData")
)]
pub struct CoefficientTable {
    mach: Vec<f64>,
    value: Vec<f64>,
    slope: Vec<f64>,
    interpolation: Interpolation,
    origin: CoefficientOrigin,
    fitted: bool,
}

impl CoefficientTable {
    /// Creates a table from `(mach, coefficient)` points using the default
    /// interpolation ([`Interpolation::MonotoneCubic`]).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidCoefficientTable`] if the points fail
    /// validation.
    ///
    /// # Example
    ///
    /// ```
    /// use openballistics::stability::CoefficientTable;
    ///
    /// let spin_damping = CoefficientTable::new(&[(0.0, -0.015), (1.0, -0.010), (2.5, -0.007)])?;
    /// assert_eq!(spin_damping.coefficient(1.0)?, -0.010);
    /// # Ok::<(), openballistics::Error>(())
    /// ```
    pub fn new(points: &[(f64, f64)]) -> Result<Self, Error> {
        Self::with_interpolation(points, Interpolation::default())
    }

    /// Creates a table from `(mach, coefficient)` points with the given
    /// interpolation method.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidCoefficientTable`] if the points fail
    /// validation.
    pub fn with_interpolation(
        points: &[(f64, f64)],
        interpolation: Interpolation,
    ) -> Result<Self, Error> {
        validate_table(points)?;
        let mach: Vec<f64> = points.iter().map(|&(m, _)| m).collect();
        let value: Vec<f64> = points.iter().map(|&(_, c)| c).collect();
        let slope = shape_preserving_slopes(&mach, &value);
        Ok(Self {
            mach,
            value,
            slope,
            interpolation,
            origin: CoefficientOrigin::Given,
            fitted: false,
        })
    }

    /// Where the numbers of the table come from. A table built from
    /// points is [`CoefficientOrigin::Given`].
    ///
    /// **Experimental.**
    #[must_use]
    pub fn origin(&self) -> &CoefficientOrigin {
        &self.origin
    }

    /// The table marked as [borrowed](CoefficientOrigin::Borrowed) from
    /// the projectile named `reference`: measured on that projectile and
    /// taken over for another. Only the mark changes; the points and the
    /// interpolation are kept. A mark the table had before is replaced
    /// (the [fitted](Self::is_fitted) mark is a separate one and is kept).
    ///
    /// There is no way to mark a table as the caller's own again, other
    /// than to build a new table from its [points](Self::points), which
    /// makes the numbers the caller's.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn marked_borrowed(mut self, reference: &str) -> Self {
        self.origin = CoefficientOrigin::Borrowed {
            reference: String::from(reference),
        };
        self
    }

    /// The table marked as the [estimate](CoefficientOrigin::Estimated) of
    /// `method`. Only the mark changes; the points and the interpolation
    /// stay as they are.
    ///
    /// The estimators of this library mark the tables they build
    /// themselves. This is for a table of theirs that has passed through a
    /// form that does not carry the mark, such as a language binding or a
    /// file of the caller's own, so that the results computed from it
    /// still say that the coefficient is estimated.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn marked_estimated(mut self, method: EstimationMethod) -> Self {
        self.origin = CoefficientOrigin::Estimated { method };
        self
    }

    /// The table with the given origin.
    #[must_use]
    pub(crate) fn with_origin(mut self, origin: CoefficientOrigin) -> Self {
        self.origin = origin;
        self
    }

    /// Whether the values of the table were corrected by a fit against
    /// observations
    /// ([`TruingResult::corrected_spin_properties`](crate::truing::TruingResult::corrected_spin_properties)).
    ///
    /// The mark is independent of the [origin](Self::origin), which a fit
    /// leaves as it was: a borrowed table that a fit has corrected is still
    /// borrowed, and is fitted as well. A table built from points is not
    /// fitted. The mark stays with the table when it is cloned, serialized,
    /// set on [`SpinProperties`] or changed by an uncertainty analysis, and
    /// a table formed from two tables
    /// ([`transfer_moment_coefficient`], [`normal_force_table`]) is fitted
    /// if either of them is.
    ///
    /// A fit of windage determines one factor on the ratio of the lift
    /// force to the overturning moment and nothing finer. The mark says
    /// that the table carries such a correction; it does not say that the
    /// table is now closer to the coefficient of the projectile (see
    /// [`crate::truing`]).
    ///
    /// **Experimental.**
    #[must_use]
    pub fn is_fitted(&self) -> bool {
        self.fitted
    }

    /// The table marked as [fitted](Self::is_fitted). Only that mark
    /// changes; the points, the interpolation and the origin stay as they
    /// are.
    ///
    /// The fits of this library mark the tables they correct themselves.
    /// This is for a table of theirs that has passed through a form that
    /// does not carry the mark, such as a language binding or a file of
    /// the caller's own, so that the results computed from it still say
    /// that the coefficient was fitted. There is no way to remove the
    /// mark, other than to build a new table from the
    /// [points](Self::points), which makes the numbers the caller's.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn marked_fitted(mut self) -> Self {
        self.fitted = true;
        self
    }

    /// The table with the given fitted mark.
    #[must_use]
    pub(crate) fn with_fitted(mut self, fitted: bool) -> Self {
        self.fitted = fitted;
        self
    }

    /// The coefficient (dimensionless) at a Mach number.
    ///
    /// # Errors
    ///
    /// Returns [`Error::MachOutOfRange`] outside the table.
    pub fn coefficient(&self, mach: f64) -> Result<f64, Error> {
        interpolate(
            &self.mach,
            &self.value,
            &self.slope,
            self.interpolation,
            mach,
        )
        .ok_or_else(|| {
            let (min, max) = self.mach_range();
            Error::MachOutOfRange { mach, min, max }
        })
    }

    /// The closed interval of Mach numbers covered by the table.
    #[must_use]
    pub fn mach_range(&self) -> (f64, f64) {
        (
            self.mach.first().copied().unwrap_or(0.0),
            self.mach.last().copied().unwrap_or(0.0),
        )
    }

    /// The interpolation method in use.
    #[must_use]
    pub fn interpolation(&self) -> Interpolation {
        self.interpolation
    }

    /// Iterates over the table points as `(mach, coefficient)`.
    pub fn points(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.mach.iter().copied().zip(self.value.iter().copied())
    }

    /// The table with every node value C_i at Mach M_i replaced by
    /// C_i (1 + r_i) + a_i, where `change(M_i)` gives r_i and a_i. The Mach
    /// numbers, the interpolation method, the origin and the fitted mark are
    /// kept, so the Mach range is unchanged; the slopes of the monotone cubic are formed
    /// afresh from the new values. If no node changes, the result is the
    /// table itself.
    ///
    /// # Errors
    ///
    /// Returns [`Error::CoefficientPerturbationInvalid`] if a new value, or
    /// the slope between two neighbouring new values, is not finite (the
    /// conditions of a valid table), and any error of `change`.
    pub(crate) fn perturbed(
        &self,
        kind: CoefficientKind,
        change: &dyn Fn(f64) -> Result<NodeChange, Error>,
    ) -> Result<Self, Error> {
        self.with_node_values(kind, &|mach, nominal| Ok(change(mach)?.apply(nominal)))
    }

    /// The table with every node value multiplied by `factor`: one
    /// multiplication per node, so each new value is the correctly rounded
    /// product C_i · `factor`. Everything else is kept as by
    /// [`perturbed`](Self::perturbed); a factor of 1 gives the table itself.
    ///
    /// # Errors
    ///
    /// Returns [`Error::CoefficientPerturbationInvalid`] if a product, or
    /// the slope between two neighbouring products, is not finite.
    pub(crate) fn scaled(&self, kind: CoefficientKind, factor: f64) -> Result<Self, Error> {
        self.with_node_values(kind, &|_, nominal| Ok(nominal * factor))
    }

    /// The table with every node value C_i at Mach M_i replaced by
    /// `new_value(M_i, C_i)`, as described for
    /// [`perturbed`](Self::perturbed).
    fn with_node_values(
        &self,
        kind: CoefficientKind,
        new_value: &dyn Fn(f64, f64) -> Result<f64, Error>,
    ) -> Result<Self, Error> {
        let mut value = Vec::with_capacity(self.value.len());
        let mut changed = false;
        for (&mach, &nominal) in self.mach.iter().zip(self.value.iter()) {
            let perturbed = new_value(mach, nominal)?;
            if !perturbed.is_finite() {
                return Err(perturbation_invalid(
                    kind,
                    mach,
                    nominal,
                    perturbed,
                    "the perturbed value is not finite",
                ));
            }
            changed |= perturbed.to_bits() != nominal.to_bits();
            value.push(perturbed);
        }
        if !changed {
            return Ok(self.clone());
        }
        for ((machs, values), nominal) in self
            .mach
            .windows(2)
            .zip(value.windows(2))
            .zip(self.value.iter().skip(1))
        {
            if let ([m0, m1], [c0, c1]) = (machs, values) {
                if !((c1 - c0) / (m1 - m0)).is_finite() {
                    return Err(perturbation_invalid(
                        kind,
                        *m1,
                        *nominal,
                        *c1,
                        "the slope between this perturbed value and the one before it is not \
                         finite",
                    ));
                }
            }
        }
        let slope = shape_preserving_slopes(&self.mach, &value);
        Ok(Self {
            mach: self.mach.clone(),
            value,
            slope,
            interpolation: self.interpolation,
            origin: self.origin.clone(),
            fitted: self.fitted,
        })
    }

    /// The Mach numbers of the nodes.
    pub(crate) fn mach_numbers(&self) -> &[f64] {
        &self.mach
    }
}

fn validate_table(points: &[(f64, f64)]) -> Result<(), Error> {
    if points.len() < 2 {
        return Err(Error::InvalidCoefficientTable {
            reason: "a coefficient table needs at least two points",
            row: 0,
        });
    }
    for (row, &(mach, c)) in points.iter().enumerate() {
        if !(mach.is_finite() && mach >= 0.0) {
            return Err(Error::InvalidCoefficientTable {
                reason: "Mach number must be finite and not negative",
                row,
            });
        }
        if !c.is_finite() {
            return Err(Error::InvalidCoefficientTable {
                reason: "coefficient must be finite",
                row,
            });
        }
    }
    for (row, pair) in points.windows(2).enumerate() {
        if let [(m0, c0), (m1, c1)] = pair {
            if m1 <= m0 {
                return Err(Error::InvalidCoefficientTable {
                    reason: "Mach numbers must be strictly increasing",
                    row: row + 1,
                });
            }
            if !((c1 - c0) / (m1 - m0)).is_finite() {
                return Err(Error::InvalidCoefficientTable {
                    reason: "Mach spacing is too small: the slope between rows is not finite",
                    row: row + 1,
                });
            }
        }
    }
    Ok(())
}

/// Serialized form of a [`CoefficientTable`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct CoefficientTableData {
    points: Vec<(f64, f64)>,
    interpolation: Interpolation,
    #[serde(default)]
    origin: CoefficientOrigin,
    /// Written only when true, so that a table that is not fitted keeps
    /// the serialized form it had before the mark existed.
    #[serde(default, skip_serializing_if = "is_false")]
    fitted: bool,
}

/// Whether a flag is not set (for `skip_serializing_if`).
#[cfg(feature = "serde")]
#[allow(clippy::trivially_copy_pass_by_ref)]
fn is_false(flag: &bool) -> bool {
    !*flag
}

#[cfg(feature = "serde")]
impl TryFrom<CoefficientTableData> for CoefficientTable {
    type Error = Error;
    fn try_from(data: CoefficientTableData) -> Result<Self, Error> {
        Ok(Self::with_interpolation(&data.points, data.interpolation)?
            .with_origin(data.origin)
            .with_fitted(data.fitted))
    }
}

#[cfg(feature = "serde")]
impl From<CoefficientTable> for CoefficientTableData {
    fn from(table: CoefficientTable) -> Self {
        Self {
            points: table.points().collect(),
            interpolation: table.interpolation,
            origin: table.origin,
            fitted: table.fitted,
        }
    }
}

/// An aerodynamic coefficient tabulated against Mach number and the total
/// angle of attack α_t, such as the Magnus moment coefficient
/// C_Mpα(M, α_t²) of McCoy Ch. 9, Appendix A.
///
/// The table is a set of rows, one per Mach number (finite, non-negative,
/// strictly increasing, at least two rows). Each row gives the coefficient
/// at a set of total angles of attack: at least two points, the first at
/// α_t = 0, strictly increasing, at most 90°, with finite values. Rows may
/// use different angles.
///
/// # Interpolation
///
/// Within a row the coefficient is linear in α_t² between the row's
/// points (the variable in which McCoy tabulates such data); between rows
/// it is linear in Mach number, each bracketing row being evaluated at the
/// requested α_t first. The table points are reproduced exactly. Nothing
/// is extrapolated: a Mach number outside the rows is
/// [`Error::MachOutOfRange`], and an angle beyond the last point of a row
/// used is [`Error::YawOutOfRange`].
///
/// Like a [`CoefficientTable`], the table records where its numbers come
/// from ([`origin`](Self::origin)). No function of this library builds a
/// table of this kind, so every one is the caller's own
/// ([`CoefficientOrigin::Given`]) today.
///
/// ```
/// use openballistics::stability::YawCoefficientTable;
/// use openballistics::units::Angle;
///
/// let deg = Angle::from_degrees;
/// let table = YawCoefficientTable::new(&[
///     (0.0, [(deg(0.0), -2.6), (deg(5.0), 0.06)]),
///     (2.5, [(deg(0.0), -0.33), (deg(2.0), 0.10)]),
/// ])?;
/// assert_eq!(table.coefficient(0.0, deg(0.0))?, -2.6);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "YawCoefficientTableData", into = "YawCoefficientTableData")
)]
pub struct YawCoefficientTable {
    mach: Vec<f64>,
    rows: Vec<YawRow>,
    origin: CoefficientOrigin,
}

/// One Mach row of a [`YawCoefficientTable`]: the angles (rad), their
/// squares and the coefficient values.
#[derive(Debug, Clone, PartialEq)]
struct YawRow {
    yaw: Vec<f64>,
    yaw_squared: Vec<f64>,
    value: Vec<f64>,
    /// Unused slopes for the shared linear interpolation routine.
    slope: Vec<f64>,
}

impl YawRow {
    fn coefficient(&self, yaw: f64) -> Result<f64, Error> {
        let squared = yaw * yaw;
        interpolate(
            &self.yaw_squared,
            &self.value,
            &self.slope,
            Interpolation::Linear,
            squared,
        )
        .ok_or_else(|| Error::YawOutOfRange {
            yaw_rad: yaw,
            max_rad: self.yaw.last().copied().unwrap_or(0.0),
        })
    }
}

impl YawCoefficientTable {
    /// Creates a table from rows `(mach, [(α_t, coefficient), ...])`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidCoefficientTable`] if the rows fail the
    /// validation described on the [type](Self); `row` is the index of the
    /// offending Mach row.
    pub fn new<R: AsRef<[(Angle, f64)]>>(rows: &[(f64, R)]) -> Result<Self, Error> {
        if rows.len() < 2 {
            return Err(Error::InvalidCoefficientTable {
                reason: "a yaw-dependent coefficient table needs at least two Mach rows",
                row: 0,
            });
        }
        let mut mach = Vec::with_capacity(rows.len());
        let mut table_rows = Vec::with_capacity(rows.len());
        for (row, (m, points)) in rows.iter().enumerate() {
            let m = *m;
            if !(m.is_finite() && m >= 0.0) {
                return Err(Error::InvalidCoefficientTable {
                    reason: "Mach number must be finite and not negative",
                    row,
                });
            }
            if let Some(&previous) = mach.last() {
                if m <= previous {
                    return Err(Error::InvalidCoefficientTable {
                        reason: "Mach numbers must be strictly increasing",
                        row,
                    });
                }
            }
            let points = points.as_ref();
            table_rows.push(yaw_row(points, row)?);
            mach.push(m);
        }
        Ok(Self {
            mach,
            rows: table_rows,
            origin: CoefficientOrigin::Given,
        })
    }

    /// Where the numbers of the table come from
    /// ([`CoefficientOrigin::Given`] for every table that can be built
    /// today).
    ///
    /// **Experimental.**
    #[must_use]
    pub fn origin(&self) -> &CoefficientOrigin {
        &self.origin
    }

    /// The coefficient (dimensionless) at a Mach number and a total angle
    /// of attack (its sign does not matter: the table depends on α_t²).
    ///
    /// # Errors
    ///
    /// Returns [`Error::MachOutOfRange`] outside the Mach rows and
    /// [`Error::YawOutOfRange`] beyond the angles of a row used.
    pub fn coefficient(&self, mach: f64, yaw: Angle) -> Result<f64, Error> {
        let (min, max) = self.mach_range();
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(Error::MachOutOfRange { mach, min, max });
        }
        let yaw = libm::fabs(yaw.radians());
        let above = self.mach.partition_point(|&m| m <= mach);
        let i = above
            .saturating_sub(1)
            .min(self.mach.len().saturating_sub(2));
        let out_of_range = Error::MachOutOfRange { mach, min, max };
        let (m0, m1) = (
            *self.mach.get(i).ok_or(out_of_range.clone())?,
            *self.mach.get(i + 1).ok_or(out_of_range.clone())?,
        );
        let (r0, r1) = (
            self.rows.get(i).ok_or(out_of_range.clone())?,
            self.rows.get(i + 1).ok_or(out_of_range)?,
        );
        let t = (mach - m0) / (m1 - m0);
        // At a row's own Mach number only that row is used, so that its
        // angle range alone applies there.
        if mach <= m0 {
            return r0.coefficient(yaw);
        }
        if mach >= m1 {
            return r1.coefficient(yaw);
        }
        Ok((1.0 - t) * r0.coefficient(yaw)? + t * r1.coefficient(yaw)?)
    }

    /// The closed interval of Mach numbers covered by the rows.
    #[must_use]
    pub fn mach_range(&self) -> (f64, f64) {
        (
            self.mach.first().copied().unwrap_or(0.0),
            self.mach.last().copied().unwrap_or(0.0),
        )
    }

    /// Iterates over the rows as `(mach, points)`, each point being
    /// `(α_t, coefficient)`.
    pub fn rows(&self) -> impl Iterator<Item = (f64, Vec<(Angle, f64)>)> + '_ {
        self.mach.iter().zip(self.rows.iter()).map(|(&m, row)| {
            (
                m,
                row.yaw
                    .iter()
                    .zip(row.value.iter())
                    .map(|(&a, &c)| (Angle::from_radians(a), c))
                    .collect(),
            )
        })
    }
}

impl YawCoefficientTable {
    /// The table with every value of the row at Mach M_r replaced by
    /// C (1 + r) + a, where `change(M_r)` gives r and a: the change is the
    /// same at every angle of a row. The Mach numbers, the angles and the
    /// origin are kept. If no value changes, the result is the table
    /// itself.
    ///
    /// # Errors
    ///
    /// Returns [`Error::CoefficientPerturbationInvalid`] if a new value, or
    /// the slope in α_t² between two neighbouring new values of a row, is
    /// not finite, and any error of `change`.
    pub(crate) fn perturbed(
        &self,
        kind: CoefficientKind,
        change: &dyn Fn(f64) -> Result<NodeChange, Error>,
    ) -> Result<Self, Error> {
        let mut rows = Vec::with_capacity(self.rows.len());
        let mut changed = false;
        for (&mach, row) in self.mach.iter().zip(self.rows.iter()) {
            let node = change(mach)?;
            let mut value = Vec::with_capacity(row.value.len());
            for &nominal in &row.value {
                let perturbed = node.apply(nominal);
                if !perturbed.is_finite() {
                    return Err(perturbation_invalid(
                        kind,
                        mach,
                        nominal,
                        perturbed,
                        "the perturbed value is not finite",
                    ));
                }
                changed |= perturbed.to_bits() != nominal.to_bits();
                value.push(perturbed);
            }
            for ((squares, values), nominal) in row
                .yaw_squared
                .windows(2)
                .zip(value.windows(2))
                .zip(row.value.iter().skip(1))
            {
                if let ([s0, s1], [c0, c1]) = (squares, values) {
                    if !((c1 - c0) / (s1 - s0)).is_finite() {
                        return Err(perturbation_invalid(
                            kind,
                            mach,
                            *nominal,
                            *c1,
                            "the slope between this perturbed value and the one before it in \
                             its row is not finite",
                        ));
                    }
                }
            }
            rows.push(YawRow {
                yaw: row.yaw.clone(),
                yaw_squared: row.yaw_squared.clone(),
                value,
                slope: row.slope.clone(),
            });
        }
        if !changed {
            return Ok(self.clone());
        }
        Ok(Self {
            mach: self.mach.clone(),
            rows,
            origin: self.origin.clone(),
        })
    }

    /// The Mach numbers of the rows.
    pub(crate) fn mach_numbers(&self) -> &[f64] {
        &self.mach
    }
}

fn yaw_row(points: &[(Angle, f64)], row: usize) -> Result<YawRow, Error> {
    if points.len() < 2 {
        return Err(Error::InvalidCoefficientTable {
            reason: "each Mach row needs at least two angle points",
            row,
        });
    }
    let mut yaw = Vec::with_capacity(points.len());
    let mut value = Vec::with_capacity(points.len());
    for (index, &(a, c)) in points.iter().enumerate() {
        let a = a.radians();
        if index == 0 && a != 0.0 {
            return Err(Error::InvalidCoefficientTable {
                reason: "each Mach row must start at a total angle of attack of zero",
                row,
            });
        }
        if !(a.is_finite() && (0.0..=PI / 2.0).contains(&a)) {
            return Err(Error::InvalidCoefficientTable {
                reason: "angles of attack must be finite, from 0 to 90 degrees",
                row,
            });
        }
        if !c.is_finite() {
            return Err(Error::InvalidCoefficientTable {
                reason: "coefficient must be finite",
                row,
            });
        }
        if yaw.last().is_some_and(|&previous| a <= previous) {
            return Err(Error::InvalidCoefficientTable {
                reason: "angles of attack in a row must be strictly increasing",
                row,
            });
        }
        yaw.push(a);
        value.push(c);
    }
    let yaw_squared: Vec<f64> = yaw.iter().map(|a| a * a).collect();
    for pair in yaw_squared.windows(2).zip(value.windows(2)) {
        if let ([s0, s1], [c0, c1]) = pair {
            if !(s1 > s0 && ((c1 - c0) / (s1 - s0)).is_finite()) {
                return Err(Error::InvalidCoefficientTable {
                    reason: "angle spacing is too small: the slope between points is not finite",
                    row,
                });
            }
        }
    }
    Ok(YawRow {
        slope: alloc::vec![0.0; yaw.len()],
        yaw,
        yaw_squared,
        value,
    })
}

/// Serialized form of a [`YawCoefficientTable`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct YawCoefficientTableData {
    rows: Vec<(f64, Vec<(Angle, f64)>)>,
    #[serde(default)]
    origin: CoefficientOrigin,
}

#[cfg(feature = "serde")]
impl TryFrom<YawCoefficientTableData> for YawCoefficientTable {
    type Error = Error;
    fn try_from(data: YawCoefficientTableData) -> Result<Self, Error> {
        let mut table = Self::new(&data.rows)?;
        table.origin = data.origin;
        Ok(table)
    }
}

#[cfg(feature = "serde")]
impl From<YawCoefficientTable> for YawCoefficientTableData {
    fn from(table: YawCoefficientTable) -> Self {
        Self {
            rows: table.rows().collect(),
            origin: table.origin,
        }
    }
}

/// The rifling twist: the length of barrel per turn and its direction.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "TwistData", into = "TwistData")
)]
pub struct Twist {
    length: Length,
    right_hand: bool,
}

impl Twist {
    /// A right-hand twist (clockwise seen from behind) of one turn per
    /// `length`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the length is finite and
    /// positive.
    pub fn right_hand(length: Length) -> Result<Self, Error> {
        Self::checked(length, true)
    }

    /// A left-hand twist (anticlockwise seen from behind) of one turn per
    /// `length`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the length is finite and
    /// positive.
    pub fn left_hand(length: Length) -> Result<Self, Error> {
        Self::checked(length, false)
    }

    fn checked(length: Length, right_hand: bool) -> Result<Self, Error> {
        check_positive(
            "twist length",
            length.meters(),
            "a finite, positive length per turn (m)",
        )?;
        Ok(Self { length, right_hand })
    }

    /// The length of barrel per turn.
    #[must_use]
    pub fn length(&self) -> Length {
        self.length
    }

    /// Whether the twist is right-handed.
    #[must_use]
    pub fn is_right_hand(&self) -> bool {
        self.right_hand
    }

    /// The spin rate at the muzzle for a muzzle velocity:
    /// p₀ = 2π V₀ / (length per turn), positive for a right-hand twist.
    /// This is McCoy (12.97), (pd/V)₀ = 2π/n with n calibers per turn.
    #[must_use]
    pub fn spin_rate(&self, muzzle_velocity: Velocity) -> AngularVelocity {
        let p = 2.0 * PI * muzzle_velocity.meters_per_second() / self.length.meters();
        AngularVelocity::from_radians_per_second(if self.right_hand { p } else { -p })
    }

    /// The twist n in calibers per turn for a reference diameter,
    /// negative for a left-hand twist (McCoy's sign convention, Ch. 12).
    #[must_use]
    pub fn calibers_per_turn(&self, diameter: Length) -> f64 {
        let n = self.length.meters() / diameter.meters();
        if self.right_hand { n } else { -n }
    }
}

/// Serialized form of a [`Twist`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct TwistData {
    length: Length,
    right_hand: bool,
}

#[cfg(feature = "serde")]
impl TryFrom<TwistData> for Twist {
    type Error = Error;
    fn try_from(data: TwistData) -> Result<Self, Error> {
        Self::checked(data.length, data.right_hand)
    }
}

#[cfg(feature = "serde")]
impl From<Twist> for TwistData {
    fn from(t: Twist) -> Self {
        Self {
            length: t.length,
            right_hand: t.right_hand,
        }
    }
}

/// The physical properties and aerodynamic coefficients of a spinning
/// projectile, for spin decay, stability and aerodynamic jump.
///
/// Mass, reference diameter, the axial and transverse moments of inertia
/// (about the axis of symmetry and about a transverse axis through the
/// centre of gravity) and the twist are required. The coefficient tables
/// are optional; each calculation names the ones it needs:
///
/// - spin decay along the path: the spin damping moment coefficient C_lp;
/// - gyroscopic stability S_g: also the overturning moment coefficient
///   C_Mα;
/// - dynamic stability S_d: the lift force coefficient C_Lα, the pitch
///   damping sum C_Mq + C_Mα̇ and the Magnus moment coefficient C_Mpα
///   (with C_D from the drag model);
/// - [`SpinProperties::coefficients_at`] and so the full linear theory
///   from the tables: all four of C_Lα, C_Mα, C_Mq + C_Mα̇ and C_Mpα;
/// - aerodynamic jump: C_Lα and C_Mα;
/// - the modified point-mass model
///   ([`Model::ModifiedPointMass`](crate::trajectory::Model::ModifiedPointMass)):
///   C_lp, C_Lα and C_Mα, plus the Magnus force coefficient C_Npα for the
///   Lieske–Reiter and Bradley yaw of repose and a Magnus moment table for
///   the Lieske–Reiter one. Optional yaw dependence: the yaw drag C_Dδ², the
///   yaw term C_Mα2 of C_Mα and a [`YawCoefficientTable`] for C_Mpα;
/// - the six-degree-of-freedom model (feature `six-dof`): C_lp, C_Lα, C_Mα,
///   C_Npα, the pitch damping force sum C_Nq + C_Nα̇, the pitch damping
///   moment sum C_Mq + C_Mα̇, a Magnus moment table (zero-yaw or
///   yaw-dependent), the yaw drag C_Dδ² and the yaw term C_Mα2 (tables of
///   zeros neglect a term explicitly).
///
/// The model is that of a body of revolution without canted fins (the
/// fin-cant rolling moment of McCoy (10.8) is not part of it).
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "SpinPropertiesData", into = "SpinPropertiesData")
)]
pub struct SpinProperties {
    mass: Mass,
    diameter: Length,
    axial_moment_of_inertia: MomentOfInertia,
    transverse_moment_of_inertia: MomentOfInertia,
    twist: Twist,
    spin_damping: Option<CoefficientTable>,
    overturning_moment: Option<CoefficientTable>,
    lift_force: Option<CoefficientTable>,
    pitch_damping: Option<CoefficientTable>,
    magnus_moment: Option<CoefficientTable>,
    magnus_force: Option<CoefficientTable>,
    yaw_drag: Option<CoefficientTable>,
    overturning_moment_yaw_term: Option<CoefficientTable>,
    yaw_dependent_magnus_moment: Option<YawCoefficientTable>,
    pitch_damping_force: Option<CoefficientTable>,
}

impl SpinProperties {
    /// Spin properties with no coefficient tables yet.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the mass, diameter and
    /// both moments of inertia are finite and positive.
    pub fn new(
        mass: Mass,
        diameter: Length,
        axial_moment_of_inertia: MomentOfInertia,
        transverse_moment_of_inertia: MomentOfInertia,
        twist: Twist,
    ) -> Result<Self, Error> {
        check_positive("mass", mass.kilograms(), "a finite, positive mass (kg)")?;
        check_positive(
            "diameter",
            diameter.meters(),
            "a finite, positive diameter (m)",
        )?;
        check_positive(
            "axial moment of inertia",
            axial_moment_of_inertia.kilogram_square_meters(),
            "a finite, positive moment of inertia (kg·m²)",
        )?;
        check_positive(
            "transverse moment of inertia",
            transverse_moment_of_inertia.kilogram_square_meters(),
            "a finite, positive moment of inertia (kg·m²)",
        )?;
        Ok(Self {
            mass,
            diameter,
            axial_moment_of_inertia,
            transverse_moment_of_inertia,
            twist,
            spin_damping: None,
            overturning_moment: None,
            lift_force: None,
            pitch_damping: None,
            magnus_moment: None,
            magnus_force: None,
            yaw_drag: None,
            overturning_moment_yaw_term: None,
            yaw_dependent_magnus_moment: None,
            pitch_damping_force: None,
        })
    }

    /// Sets the spin damping moment coefficient C_lp versus Mach number
    /// (negative for a spin that decays), McCoy (10.7).
    #[must_use]
    pub fn with_spin_damping(mut self, table: CoefficientTable) -> Self {
        self.spin_damping = Some(table);
        self
    }

    /// Sets the overturning moment coefficient C_Mα versus Mach number
    /// (positive when destabilizing), McCoy (10.9).
    #[must_use]
    pub fn with_overturning_moment(mut self, table: CoefficientTable) -> Self {
        self.overturning_moment = Some(table);
        self
    }

    /// Sets the lift force coefficient C_Lα versus Mach number, McCoy
    /// (10.6).
    #[must_use]
    pub fn with_lift_force(mut self, table: CoefficientTable) -> Self {
        self.lift_force = Some(table);
        self
    }

    /// Sets the pitch damping moment coefficient sum C_Mq + C_Mα̇ versus
    /// Mach number (negative when it damps), McCoy (10.11).
    #[must_use]
    pub fn with_pitch_damping(mut self, table: CoefficientTable) -> Self {
        self.pitch_damping = Some(table);
        self
    }

    /// Sets the Magnus moment coefficient C_Mpα versus Mach number, McCoy
    /// (10.10).
    #[must_use]
    pub fn with_magnus_moment(mut self, table: CoefficientTable) -> Self {
        self.magnus_moment = Some(table);
        self
    }

    /// Sets the Magnus force coefficient C_Npα versus Mach number, McCoy
    /// (9.8) and (9.59). Used by the modified point-mass model.
    #[must_use]
    pub fn with_magnus_force(mut self, table: CoefficientTable) -> Self {
        self.magnus_force = Some(table);
        self
    }

    /// Sets the yaw drag coefficient C_Dδ² versus Mach number: the drag
    /// coefficient at a total angle of attack α_t is
    /// C_D = C_D0 + C_Dδ² sin²α_t (McCoy Ch. 9, Appendix A). Used by the
    /// modified point-mass model; without it the drag does not depend on
    /// the yaw.
    #[must_use]
    pub fn with_yaw_drag(mut self, table: CoefficientTable) -> Self {
        self.yaw_drag = Some(table);
        self
    }

    /// Sets the yaw term C_Mα2 of the overturning moment coefficient versus
    /// Mach number: C_Mα = C_Mα0 + C_Mα2 sin²α_t at a total angle of attack
    /// α_t, with C_Mα0 the [overturning moment](Self::with_overturning_moment)
    /// table (McCoy Ch. 9, Appendix A). Used by the modified point-mass
    /// model; without it C_Mα does not depend on the yaw.
    #[must_use]
    pub fn with_overturning_moment_yaw_term(mut self, table: CoefficientTable) -> Self {
        self.overturning_moment_yaw_term = Some(table);
        self
    }

    /// Sets the Magnus moment coefficient C_Mpα as a function of Mach
    /// number and total angle of attack (McCoy Ch. 9, Appendix A). When
    /// given, the modified point-mass model uses it in place of the
    /// zero-yaw [Magnus moment](Self::with_magnus_moment) table, which the
    /// linear theory keeps using; the two should agree at zero yaw.
    #[must_use]
    pub fn with_yaw_dependent_magnus_moment(mut self, table: YawCoefficientTable) -> Self {
        self.yaw_dependent_magnus_moment = Some(table);
        self
    }

    /// Sets the pitch damping force coefficient sum C_Nq + C_Nα̇ versus
    /// Mach number: the normal force due to the transverse angular velocity
    /// of the axis, McCoy (9.8). Used by the six-degree-of-freedom model,
    /// which requires it; for most bullets it is small and often not
    /// measured, and a table of zeros states that it is neglected.
    #[must_use]
    pub fn with_pitch_damping_force(mut self, table: CoefficientTable) -> Self {
        self.pitch_damping_force = Some(table);
        self
    }

    /// The mass.
    #[must_use]
    pub fn mass(&self) -> Mass {
        self.mass
    }

    /// The reference diameter.
    #[must_use]
    pub fn diameter(&self) -> Length {
        self.diameter
    }

    /// The axial moment of inertia I_x.
    #[must_use]
    pub fn axial_moment_of_inertia(&self) -> MomentOfInertia {
        self.axial_moment_of_inertia
    }

    /// The transverse moment of inertia I_y.
    #[must_use]
    pub fn transverse_moment_of_inertia(&self) -> MomentOfInertia {
        self.transverse_moment_of_inertia
    }

    /// The twist.
    #[must_use]
    pub fn twist(&self) -> Twist {
        self.twist
    }

    /// The spin damping moment coefficient table, if given.
    #[must_use]
    pub fn spin_damping(&self) -> Option<&CoefficientTable> {
        self.spin_damping.as_ref()
    }

    /// The overturning moment coefficient table, if given.
    #[must_use]
    pub fn overturning_moment(&self) -> Option<&CoefficientTable> {
        self.overturning_moment.as_ref()
    }

    /// The lift force coefficient table, if given.
    #[must_use]
    pub fn lift_force(&self) -> Option<&CoefficientTable> {
        self.lift_force.as_ref()
    }

    /// The pitch damping moment coefficient sum table, if given.
    #[must_use]
    pub fn pitch_damping(&self) -> Option<&CoefficientTable> {
        self.pitch_damping.as_ref()
    }

    /// The Magnus moment coefficient table, if given.
    #[must_use]
    pub fn magnus_moment(&self) -> Option<&CoefficientTable> {
        self.magnus_moment.as_ref()
    }

    /// The Magnus force coefficient table, if given.
    #[must_use]
    pub fn magnus_force(&self) -> Option<&CoefficientTable> {
        self.magnus_force.as_ref()
    }

    /// The yaw drag coefficient table, if given.
    #[must_use]
    pub fn yaw_drag(&self) -> Option<&CoefficientTable> {
        self.yaw_drag.as_ref()
    }

    /// The yaw term of the overturning moment coefficient, if given.
    #[must_use]
    pub fn overturning_moment_yaw_term(&self) -> Option<&CoefficientTable> {
        self.overturning_moment_yaw_term.as_ref()
    }

    /// The yaw-dependent Magnus moment coefficient table, if given.
    #[must_use]
    pub fn yaw_dependent_magnus_moment(&self) -> Option<&YawCoefficientTable> {
        self.yaw_dependent_magnus_moment.as_ref()
    }

    /// The pitch damping force coefficient sum table, if given.
    #[must_use]
    pub fn pitch_damping_force(&self) -> Option<&CoefficientTable> {
        self.pitch_damping_force.as_ref()
    }

    /// The table of a coefficient, if given. For
    /// [`CoefficientKind::MagnusMoment`] this is the zero-yaw table; the
    /// yaw-dependent one is
    /// [`yaw_dependent_magnus_moment`](Self::yaw_dependent_magnus_moment).
    #[must_use]
    pub fn coefficient_table(&self, kind: CoefficientKind) -> Option<&CoefficientTable> {
        match kind {
            CoefficientKind::SpinDamping => self.spin_damping.as_ref(),
            CoefficientKind::OverturningMoment => self.overturning_moment.as_ref(),
            CoefficientKind::LiftForce => self.lift_force.as_ref(),
            CoefficientKind::PitchDamping => self.pitch_damping.as_ref(),
            CoefficientKind::MagnusMoment => self.magnus_moment.as_ref(),
            CoefficientKind::MagnusForce => self.magnus_force.as_ref(),
            CoefficientKind::YawDrag => self.yaw_drag.as_ref(),
            CoefficientKind::OverturningMomentYawTerm => self.overturning_moment_yaw_term.as_ref(),
            CoefficientKind::PitchDampingForce => self.pitch_damping_force.as_ref(),
        }
    }

    /// Where the numbers of the table of a coefficient come from, if the
    /// table is given: the estimation method or the name of the reference
    /// projectile is in it. For [`CoefficientKind::MagnusMoment`] this is
    /// the origin of the zero-yaw table, or of the yaw-dependent table
    /// where only that one is given.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn coefficient_origin(&self, kind: CoefficientKind) -> Option<&CoefficientOrigin> {
        match (self.coefficient_table(kind), kind) {
            (Some(table), _) => Some(table.origin()),
            (None, CoefficientKind::MagnusMoment) => self
                .yaw_dependent_magnus_moment
                .as_ref()
                .map(YawCoefficientTable::origin),
            (None, _) => None,
        }
    }

    /// Which of the coefficient tables given are borrowed from another
    /// projectile, which are estimates of a method of this library and
    /// which were corrected by a fit ([`CoefficientOrigins`]). Every table given is looked at, the
    /// yaw-dependent Magnus moment table included.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn coefficient_origins(&self) -> CoefficientOrigins {
        let mut origins = CoefficientOrigins::default();
        for kind in [
            CoefficientKind::SpinDamping,
            CoefficientKind::OverturningMoment,
            CoefficientKind::LiftForce,
            CoefficientKind::PitchDamping,
            CoefficientKind::MagnusMoment,
            CoefficientKind::MagnusForce,
            CoefficientKind::YawDrag,
            CoefficientKind::OverturningMomentYawTerm,
            CoefficientKind::PitchDampingForce,
        ] {
            if let Some(table) = self.coefficient_table(kind) {
                origins.record(kind, table.origin());
                if table.is_fitted() {
                    origins.record_fitted(kind);
                }
            }
        }
        if let Some(table) = &self.yaw_dependent_magnus_moment {
            origins.record(CoefficientKind::MagnusMoment, table.origin());
        }
        origins
    }

    /// Replaces the node values of the table of `kind` (for the Magnus
    /// moment, of the zero-yaw table and of the yaw-dependent table, with
    /// the same `change`) by C (1 + r) + a, with r and a from `change` at
    /// the node's Mach number. A table that is not given stays absent.
    ///
    /// # Errors
    ///
    /// As for [`CoefficientTable::perturbed`].
    pub(crate) fn perturb(
        &mut self,
        kind: CoefficientKind,
        change: &dyn Fn(f64) -> Result<NodeChange, Error>,
    ) -> Result<(), Error> {
        let slot = match kind {
            CoefficientKind::SpinDamping => &mut self.spin_damping,
            CoefficientKind::OverturningMoment => &mut self.overturning_moment,
            CoefficientKind::LiftForce => &mut self.lift_force,
            CoefficientKind::PitchDamping => &mut self.pitch_damping,
            CoefficientKind::MagnusMoment => &mut self.magnus_moment,
            CoefficientKind::MagnusForce => &mut self.magnus_force,
            CoefficientKind::YawDrag => &mut self.yaw_drag,
            CoefficientKind::OverturningMomentYawTerm => &mut self.overturning_moment_yaw_term,
            CoefficientKind::PitchDampingForce => &mut self.pitch_damping_force,
        };
        if let Some(table) = slot {
            *table = table.perturbed(kind, change)?;
        }
        if kind == CoefficientKind::MagnusMoment {
            if let Some(table) = &mut self.yaw_dependent_magnus_moment {
                *table = table.perturbed(kind, change)?;
            }
        }
        Ok(())
    }

    /// Multiplies the node values of the lift force or the overturning
    /// moment table by `factor`
    /// ([`CoefficientTable::scaled`]): the scale factor of a fitted
    /// correction ([`crate::truing`]). The yaw term of the overturning
    /// moment is a table of its own and is not scaled. A table that is not
    /// given stays absent, and no other kind is scaled.
    ///
    /// # Errors
    ///
    /// As for [`CoefficientTable::scaled`].
    pub(crate) fn scale(&mut self, kind: CoefficientKind, factor: f64) -> Result<(), Error> {
        let slot = match kind {
            CoefficientKind::LiftForce => &mut self.lift_force,
            CoefficientKind::OverturningMoment => &mut self.overturning_moment,
            _ => return Ok(()),
        };
        if let Some(table) = slot {
            *table = table.scaled(kind, factor)?;
        }
        Ok(())
    }

    /// The coefficients of the linear theory at a Mach number, with the
    /// given drag coefficient.
    ///
    /// # Errors
    ///
    /// The Magnus force coefficient, which does not enter the linear
    /// theory, is taken from its table when one is given and is zero
    /// otherwise.
    ///
    /// # Errors
    ///
    /// Returns [`Error::MissingProjectileData`] unless the lift force,
    /// overturning moment, pitch damping and Magnus moment tables are all
    /// given, and [`Error::MachOutOfRange`] outside any of them (or outside
    /// the Magnus force table, when given).
    pub fn coefficients_at(
        &self,
        mach: f64,
        drag_coefficient: f64,
    ) -> Result<AerodynamicCoefficients, Error> {
        Ok(AerodynamicCoefficients {
            drag: drag_coefficient,
            lift_force: required(&self.lift_force, "a lift force coefficient table")?
                .coefficient(mach)?,
            overturning_moment: required(
                &self.overturning_moment,
                "an overturning moment coefficient table",
            )?
            .coefficient(mach)?,
            pitch_damping: required(&self.pitch_damping, "a pitch damping coefficient table")?
                .coefficient(mach)?,
            magnus_moment: required(&self.magnus_moment, "a Magnus moment coefficient table")?
                .coefficient(mach)?,
            magnus_force: match &self.magnus_force {
                Some(table) => table.coefficient(mach)?,
                None => 0.0,
            },
        })
    }

    /// k_x⁻² = m d²/I_x and k_y⁻² = m d²/I_y (McCoy Ch. 10).
    pub(crate) fn inertia_factors(&self) -> (f64, f64) {
        let md2 = self.mass.kilograms() * self.diameter.meters() * self.diameter.meters();
        (
            md2 / self.axial_moment_of_inertia.kilogram_square_meters(),
            md2 / self.transverse_moment_of_inertia.kilogram_square_meters(),
        )
    }

    /// ρ S d / (2m) with S = π d²/4 (the factor of the starred
    /// coefficients, McCoy (10.24)).
    pub(crate) fn density_factor(&self, density: Density) -> f64 {
        let d = self.diameter.meters();
        density.kilograms_per_cubic_meter() * (PI * d * d / 4.0) * d / (2.0 * self.mass.kilograms())
    }

    /// Rate of change of the spin rate, McCoy (10.39) without the fin-cant
    /// term: I_x dp/dt = ½ ρ Ṽ² S d (p d / Ṽ) C_lp = ½ ρ Ṽ S d² C_lp p,
    /// with Ṽ the airspeed. In rad/s².
    pub(crate) fn spin_acceleration(
        &self,
        density: f64,
        airspeed: f64,
        mach: f64,
        spin: f64,
    ) -> Result<f64, Error> {
        let Some(table) = &self.spin_damping else {
            return Ok(0.0);
        };
        let clp = table.coefficient(mach)?;
        let d = self.diameter.meters();
        let area = PI * d * d / 4.0;
        Ok(0.5 * density * airspeed * area * d * d * clp * spin
            / self.axial_moment_of_inertia.kilogram_square_meters())
    }
}

fn required<'a>(
    table: &'a Option<CoefficientTable>,
    what: &'static str,
) -> Result<&'a CoefficientTable, Error> {
    table
        .as_ref()
        .ok_or(Error::MissingProjectileData { data: what })
}

/// Serialized form of [`SpinProperties`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct SpinPropertiesData {
    mass: Mass,
    diameter: Length,
    axial_moment_of_inertia: MomentOfInertia,
    transverse_moment_of_inertia: MomentOfInertia,
    twist: Twist,
    spin_damping: Option<CoefficientTable>,
    overturning_moment: Option<CoefficientTable>,
    lift_force: Option<CoefficientTable>,
    pitch_damping: Option<CoefficientTable>,
    magnus_moment: Option<CoefficientTable>,
    #[serde(default)]
    magnus_force: Option<CoefficientTable>,
    #[serde(default)]
    yaw_drag: Option<CoefficientTable>,
    #[serde(default)]
    overturning_moment_yaw_term: Option<CoefficientTable>,
    #[serde(default)]
    yaw_dependent_magnus_moment: Option<YawCoefficientTable>,
    #[serde(default)]
    pitch_damping_force: Option<CoefficientTable>,
}

#[cfg(feature = "serde")]
impl TryFrom<SpinPropertiesData> for SpinProperties {
    type Error = Error;
    fn try_from(d: SpinPropertiesData) -> Result<Self, Error> {
        let mut s = Self::new(
            d.mass,
            d.diameter,
            d.axial_moment_of_inertia,
            d.transverse_moment_of_inertia,
            d.twist,
        )?;
        s.spin_damping = d.spin_damping;
        s.overturning_moment = d.overturning_moment;
        s.lift_force = d.lift_force;
        s.pitch_damping = d.pitch_damping;
        s.magnus_moment = d.magnus_moment;
        s.magnus_force = d.magnus_force;
        s.yaw_drag = d.yaw_drag;
        s.overturning_moment_yaw_term = d.overturning_moment_yaw_term;
        s.yaw_dependent_magnus_moment = d.yaw_dependent_magnus_moment;
        s.pitch_damping_force = d.pitch_damping_force;
        Ok(s)
    }
}

#[cfg(feature = "serde")]
impl From<SpinProperties> for SpinPropertiesData {
    fn from(s: SpinProperties) -> Self {
        Self {
            mass: s.mass,
            diameter: s.diameter,
            axial_moment_of_inertia: s.axial_moment_of_inertia,
            transverse_moment_of_inertia: s.transverse_moment_of_inertia,
            twist: s.twist,
            spin_damping: s.spin_damping,
            overturning_moment: s.overturning_moment,
            lift_force: s.lift_force,
            pitch_damping: s.pitch_damping,
            magnus_moment: s.magnus_moment,
            magnus_force: s.magnus_force,
            yaw_drag: s.yaw_drag,
            overturning_moment_yaw_term: s.overturning_moment_yaw_term,
            yaw_dependent_magnus_moment: s.yaw_dependent_magnus_moment,
            pitch_damping_force: s.pitch_damping_force,
        }
    }
}

/// The aerodynamic coefficients of the linear theory at one Mach number
/// (all dimensionless, small-yaw values, signs as in the
/// [module documentation](self)).
///
/// Build it from [`AerodynamicCoefficients::default`] (all zero) with the
/// `with_*` methods; more coefficients may be added in later versions. The
/// all-zero default is only a starting point for the builder: it is not a
/// usable coefficient set (a zero overturning moment is rejected).
///
/// ```
/// use openballistics::stability::AerodynamicCoefficients;
///
/// let c = AerodynamicCoefficients::default()
///     .with_drag(0.331)
///     .with_lift_force(2.75)
///     .with_overturning_moment(2.63)
///     .with_pitch_damping(-8.2)
///     .with_magnus_moment(-0.22);
/// assert_eq!(c.lift_force, 2.75);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct AerodynamicCoefficients {
    /// Drag force coefficient C_D.
    pub drag: f64,
    /// Lift force coefficient C_Lα (per radian).
    pub lift_force: f64,
    /// Overturning moment coefficient C_Mα (per radian).
    pub overturning_moment: f64,
    /// Pitch damping moment coefficient sum C_Mq + C_Mα̇.
    pub pitch_damping: f64,
    /// Magnus moment coefficient C_Mpα.
    pub magnus_moment: f64,
    /// Magnus force coefficient C_Npα. It does not enter the linear theory
    /// of [`LinearStability`].
    pub magnus_force: f64,
}

impl AerodynamicCoefficients {
    /// Sets the drag force coefficient C_D.
    #[must_use]
    pub fn with_drag(mut self, value: f64) -> Self {
        self.drag = value;
        self
    }

    /// Sets the lift force coefficient C_Lα.
    #[must_use]
    pub fn with_lift_force(mut self, value: f64) -> Self {
        self.lift_force = value;
        self
    }

    /// Sets the overturning moment coefficient C_Mα.
    #[must_use]
    pub fn with_overturning_moment(mut self, value: f64) -> Self {
        self.overturning_moment = value;
        self
    }

    /// Sets the pitch damping moment coefficient sum C_Mq + C_Mα̇.
    #[must_use]
    pub fn with_pitch_damping(mut self, value: f64) -> Self {
        self.pitch_damping = value;
        self
    }

    /// Sets the Magnus moment coefficient C_Mpα.
    #[must_use]
    pub fn with_magnus_moment(mut self, value: f64) -> Self {
        self.magnus_moment = value;
        self
    }

    /// Sets the Magnus force coefficient C_Npα.
    #[must_use]
    pub fn with_magnus_force(mut self, value: f64) -> Self {
        self.magnus_force = value;
        self
    }
}

/// The dimensionless inputs of the linear theory at one point of the
/// path (McCoy Ch. 10), for [`LinearStability::from_parameters`].
///
/// Build it from [`StabilityParameters::default`] (all zero, which is not
/// itself valid input) with the `with_*` methods; more inputs may be added
/// in later versions.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct StabilityParameters {
    /// ρ S d / (2m), with S = π d²/4: the factor that turns a coefficient
    /// into a starred coefficient (10.24).
    pub density_factor: f64,
    /// k_x⁻² = m d²/I_x.
    pub axial_inertia_factor: f64,
    /// k_y⁻² = m d²/I_y.
    pub transverse_inertia_factor: f64,
    /// The spin ratio p d / V (radians per caliber), positive for a
    /// right-hand spin.
    pub spin_ratio: f64,
    /// The aerodynamic coefficients.
    pub coefficients: AerodynamicCoefficients,
}

impl StabilityParameters {
    /// Sets ρ S d / (2m).
    #[must_use]
    pub fn with_density_factor(mut self, value: f64) -> Self {
        self.density_factor = value;
        self
    }

    /// Sets k_x⁻² = m d²/I_x.
    #[must_use]
    pub fn with_axial_inertia_factor(mut self, value: f64) -> Self {
        self.axial_inertia_factor = value;
        self
    }

    /// Sets k_y⁻² = m d²/I_y.
    #[must_use]
    pub fn with_transverse_inertia_factor(mut self, value: f64) -> Self {
        self.transverse_inertia_factor = value;
        self
    }

    /// Sets the spin ratio p d / V (radians per caliber).
    #[must_use]
    pub fn with_spin_ratio(mut self, value: f64) -> Self {
        self.spin_ratio = value;
        self
    }

    /// Sets the aerodynamic coefficients.
    #[must_use]
    pub fn with_coefficients(mut self, coefficients: AerodynamicCoefficients) -> Self {
        self.coefficients = coefficients;
        self
    }
}

/// One epicyclic mode of the yawing motion, ξ ∝ e^{(λ + iφ′)s}.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct EpicyclicMode {
    /// The turning rate φ′ (radians per caliber of path); positive is
    /// clockwise seen from behind.
    pub frequency: f64,
    /// The damping exponent λ (per caliber of path); negative when the mode
    /// decays.
    pub damping: f64,
}

/// The linearized pitching and yawing motion at one point of the path
/// (McCoy Ch. 10). See the [module documentation](self) for the
/// definitions.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct LinearStability {
    /// P = (I_x/I_y)(p d/V), computed as (k_y⁻²/k_x⁻²)(p d/V) (10.42).
    pub spin_term: f64,
    /// M = k_y⁻² C*_Mα.
    pub overturning_term: f64,
    /// H = C*_Lα − C*_D − k_y⁻² (C*_Mq + C*_Mα̇).
    pub damping_term: f64,
    /// T = C*_Lα + k_x⁻² C*_Mpα.
    pub magnus_lift_term: f64,
    /// The gyroscopic stability factor S_g = P²/(4M) (10.85). Negative for
    /// a statically stable projectile (M < 0), which is gyroscopically
    /// stable at any spin (McCoy Table 10.1).
    pub gyroscopic_stability: f64,
    /// The dynamic stability factor S_d = 2T/H (10.107).
    pub dynamic_stability: f64,
    /// The fast mode: the exact root of the characteristic equation of
    /// (10.66) with the larger turning rate in magnitude ((10.96)).
    pub fast_mode: EpicyclicMode,
    /// The slow mode: the other exact root ((10.97)).
    pub slow_mode: EpicyclicMode,
}

impl LinearStability {
    /// The linear theory for the given dimensionless inputs.
    ///
    /// The modes are the exact roots r = λ + iφ′ of
    /// r² + (H − iP) r − (M + iPT) = 0, the characteristic equation of
    /// (10.66), whose solution is (10.96)/(10.97). The root of larger
    /// magnitude is formed without cancellation and the other from the
    /// product of the roots, −(M + iPT).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if an input is not finite, the
    /// density or an inertia factor is negative or zero, or the overturning
    /// term M or the damping term H is zero (then S_g or S_d does not
    /// exist).
    pub fn from_parameters(parameters: &StabilityParameters) -> Result<Self, Error> {
        let StabilityParameters {
            density_factor,
            axial_inertia_factor,
            transverse_inertia_factor,
            spin_ratio,
            coefficients: c,
        } = *parameters;
        check_positive(
            "density factor",
            density_factor,
            "a finite, positive number",
        )?;
        check_positive(
            "axial inertia factor",
            axial_inertia_factor,
            "a finite, positive number",
        )?;
        check_positive(
            "transverse inertia factor",
            transverse_inertia_factor,
            "a finite, positive number",
        )?;
        for (name, v) in [
            ("spin ratio", spin_ratio),
            ("drag coefficient", c.drag),
            ("lift force coefficient", c.lift_force),
            ("overturning moment coefficient", c.overturning_moment),
            ("pitch damping coefficient", c.pitch_damping),
            ("Magnus moment coefficient", c.magnus_moment),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: name,
                    value: v,
                    expected: "a finite number",
                });
            }
        }
        let p = (transverse_inertia_factor / axial_inertia_factor) * spin_ratio;
        let m = transverse_inertia_factor * density_factor * c.overturning_moment;
        let (h, t) = damping_and_magnus_lift_terms(
            density_factor,
            axial_inertia_factor,
            transverse_inertia_factor,
            &c,
        );
        if m == 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "overturning moment coefficient",
                value: c.overturning_moment,
                expected: "a nonzero coefficient (the gyroscopic stability factor needs an overturning moment)",
            });
        }
        if h == 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "damping term H",
                value: h,
                expected: "a nonzero value (the dynamic stability factor is 2T/H)",
            });
        }
        let (fast_mode, slow_mode) = exact_modes(p, m, h, t);
        Ok(Self {
            spin_term: p,
            overturning_term: m,
            damping_term: h,
            magnus_lift_term: t,
            gyroscopic_stability: p * p / (4.0 * m),
            dynamic_stability: 2.0 * t / h,
            fast_mode,
            slow_mode,
        })
    }

    /// The book's first-order forms of the modes, McCoy (10.102)–(10.105):
    /// φ′_F,S = ½[P ± √(P² − 4M)] and
    /// λ_F,S = −½[H ∓ P(2T − H)/√(P² − 4M)], returned as (fast, slow).
    /// They neglect terms of second order in H and T and are the values
    /// printed in the book's examples; the exact roots are
    /// [`fast_mode`](Self::fast_mode) and [`slow_mode`](Self::slow_mode).
    ///
    /// For a left-hand spin (P < 0) the forms are applied to |P| and the
    /// frequencies take the sign of P, so that the fast mode is the one of
    /// larger turning rate: changing the sign of P conjugates (10.66).
    ///
    /// # Errors
    ///
    /// Returns [`Error::GyroscopicallyUnstable`] if P² − 4M ≤ 0, where the
    /// forms are not defined.
    pub fn approximate_modes(&self) -> Result<(EpicyclicMode, EpicyclicMode), Error> {
        let (p, m, h, t) = (
            self.spin_term,
            self.overturning_term,
            self.damping_term,
            self.magnus_lift_term,
        );
        let discriminant = p * p - 4.0 * m;
        if discriminant.is_nan() || discriminant <= 0.0 {
            return Err(Error::GyroscopicallyUnstable {
                stability_factor: self.gyroscopic_stability,
            });
        }
        let sign = if p < 0.0 { -1.0 } else { 1.0 };
        let pa = libm::fabs(p);
        let root = libm::sqrt(discriminant);
        let skew = pa * (2.0 * t - h) / root;
        Ok((
            EpicyclicMode {
                frequency: sign * 0.5 * (pa + root),
                damping: -0.5 * (h - skew),
            },
            EpicyclicMode {
                frequency: sign * 0.5 * (pa - root),
                damping: -0.5 * (h + skew),
            },
        ))
    }

    /// Whether the motion is dynamically stable by McCoy's criterion:
    /// H > 0 (10.108) and 4M/P² < S_d (2 − S_d) (10.110), evaluated as
    /// 4M < P² S_d (2 − S_d) so that it also holds for P = 0. For M > 0 it
    /// is (10.111), 1/S_g < S_d (2 − S_d), and implies S_g > 1. The
    /// criterion is the first-order one of (10.106); the exact damping
    /// exponents are in [`fast_mode`](Self::fast_mode) and
    /// [`slow_mode`](Self::slow_mode).
    #[must_use]
    pub fn is_dynamically_stable(&self) -> bool {
        let p = self.spin_term;
        let sd = self.dynamic_stability;
        self.damping_term > 0.0 && 4.0 * self.overturning_term < p * p * sd * (2.0 - sd)
    }
}

/// The linear theory for a projectile in a given state: air density, the
/// airspeed V, the spin rate p and the coefficients at the current Mach
/// number. Computes ρSd/2m, k_x⁻², k_y⁻² and p d/V from the spin
/// properties and calls [`LinearStability::from_parameters`].
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] if the density is not finite and
/// positive, the airspeed not finite and positive, the spin rate not
/// finite, or for the reasons of [`LinearStability::from_parameters`].
pub fn linear_stability(
    spin: &SpinProperties,
    coefficients: &AerodynamicCoefficients,
    density: Density,
    airspeed: Velocity,
    spin_rate: AngularVelocity,
) -> Result<LinearStability, Error> {
    check_positive(
        "density",
        density.kilograms_per_cubic_meter(),
        "a finite, positive density (kg/m³)",
    )?;
    check_positive(
        "airspeed",
        airspeed.meters_per_second(),
        "a finite, positive speed (m/s)",
    )?;
    if !spin_rate.is_finite() {
        return Err(Error::InvalidParameter {
            parameter: "spin rate",
            value: spin_rate.radians_per_second(),
            expected: "a finite angular velocity (rad/s)",
        });
    }
    let (axial_inertia_factor, transverse_inertia_factor) = spin.inertia_factors();
    LinearStability::from_parameters(&StabilityParameters {
        density_factor: spin.density_factor(density),
        axial_inertia_factor,
        transverse_inertia_factor,
        spin_ratio: spin_rate.radians_per_second() * spin.diameter.meters()
            / airspeed.meters_per_second(),
        coefficients: *coefficients,
    })
}

/// H = (ρSd/2m)[C_Lα − C_D − k_y⁻² (C_Mq + C_Mα̇)] and
/// T = (ρSd/2m)[C_Lα + k_x⁻² C_Mpα], the damping and Magnus-lift terms of
/// McCoy (10.66).
pub(crate) fn damping_and_magnus_lift_terms(
    density_factor: f64,
    axial_inertia_factor: f64,
    transverse_inertia_factor: f64,
    c: &AerodynamicCoefficients,
) -> (f64, f64) {
    (
        density_factor * (c.lift_force - c.drag - transverse_inertia_factor * c.pitch_damping),
        density_factor * (c.lift_force + axial_inertia_factor * c.magnus_moment),
    )
}

/// A complex number (re, im), for the roots of the characteristic
/// equation only.
type Complex = (f64, f64);

fn c_add(a: Complex, b: Complex) -> Complex {
    (a.0 + b.0, a.1 + b.1)
}

fn c_div(a: Complex, b: Complex) -> Complex {
    let den = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / den, (a.1 * b.0 - a.0 * b.1) / den)
}

/// The principal square root, computed without cancellation: for re ≥ 0,
/// u = √((|z| + re)/2) and v = im/(2u); otherwise v = ±√((|z| − re)/2)
/// with the sign of im and u = im/(2v). Conjugate-symmetric, including
/// for a signed zero imaginary part.
fn c_sqrt(z: Complex) -> Complex {
    let (a, b) = z;
    let r = libm::hypot(a, b);
    if r == 0.0 {
        return (0.0, b);
    }
    if a >= 0.0 {
        let u = libm::sqrt(0.5 * (r + a));
        (u, b / (2.0 * u))
    } else {
        let v = libm::copysign(libm::sqrt(0.5 * (r - a)), b);
        (b / (2.0 * v), v)
    }
}

/// The exact roots of r² + B r + C = 0 with B = H − iP and
/// C = −(M + iPT), as (fast, slow) modes. The discriminant is
/// B² − 4C = 4M + H² − P² + 2iP(2T − H), as in (10.96). The sign of its
/// root q is chosen so that |B + q| ≥ |B − q|; then r₁ = −(B + q)/2 and
/// r₂ = C/r₁. M ≠ 0 makes C ≠ 0, so r₁ ≠ 0.
fn exact_modes(p: f64, m: f64, h: f64, t: f64) -> (EpicyclicMode, EpicyclicMode) {
    let b: Complex = (h, -p);
    let c: Complex = (-m, -p * t);
    let disc: Complex = (4.0 * m + h * h - p * p, 2.0 * p * (2.0 * t - h));
    let mut q = c_sqrt(disc);
    // Re(conj(B) q) < 0 means B and q point apart: flip q.
    if b.0 * q.0 + b.1 * q.1 < 0.0 {
        q = (-q.0, -q.1);
    }
    let sum = c_add(b, q);
    let r1: Complex = (-0.5 * sum.0, -0.5 * sum.1);
    let r2 = c_div(c, r1);
    let mode = |r: Complex| EpicyclicMode {
        frequency: r.1,
        damping: r.0,
    };
    let (a, z) = (mode(r1), mode(r2));
    let a_faster = match libm::fabs(a.frequency).total_cmp(&libm::fabs(z.frequency)) {
        core::cmp::Ordering::Greater => true,
        core::cmp::Ordering::Less => false,
        core::cmp::Ordering::Equal => a.frequency >= z.frequency,
    };
    if a_faster { (a, z) } else { (z, a) }
}

fn check_positive(
    parameter: &'static str,
    value: f64,
    expected: &'static str,
) -> Result<(), Error> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter,
            value,
            expected,
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

    use super::*;
    use alloc::vec;

    /// A monotone-cubic table with a maximum, a minimum and unequal
    /// spacing (illustrative values).
    fn table() -> CoefficientTable {
        CoefficientTable::new(&[
            (0.0, 3.05),
            (0.5, 3.26),
            (0.9, 3.43),
            (1.0, 3.24),
            (1.4, 3.06),
            (2.5, 2.56),
        ])
        .unwrap()
    }

    fn constant(relative: f64, absolute: f64) -> impl Fn(f64) -> Result<NodeChange, Error> {
        move |_| Ok(NodeChange { relative, absolute })
    }

    #[test]
    fn a_constant_factor_scales_the_whole_interpolant() {
        // The slopes of the monotone cubic are sums, products and quotients
        // of differences of the node values (harmonic means of secants and
        // three-point end formulas), homogeneous of degree one in the
        // values; the Hermite interpolant is linear in values and slopes.
        // Scaling every node by f therefore scales C(M) by f at every M,
        // not only at the nodes. For f a power of two every operation
        // scales exactly, so the equality is bit for bit; otherwise it
        // holds to rounding, bounded here by 16 units in the last place of
        // the largest node value (a handful of operations per evaluation).
        let nominal = table();
        let doubled = nominal
            .perturbed(CoefficientKind::OverturningMoment, &constant(1.0, 0.0))
            .unwrap();
        let scaled = nominal
            .perturbed(CoefficientKind::OverturningMoment, &constant(0.07, 0.0))
            .unwrap();
        assert_eq!(doubled.mach_range(), nominal.mach_range());
        assert_eq!(doubled.mach_numbers(), nominal.mach_numbers());
        assert_eq!(doubled.interpolation(), nominal.interpolation());
        for i in 0..=200 {
            let mach = 2.5 * f64::from(i) / 200.0;
            let c = nominal.coefficient(mach).unwrap();
            assert_eq!(
                doubled.coefficient(mach).unwrap().to_bits(),
                (2.0 * c).to_bits()
            );
            let got = scaled.coefficient(mach).unwrap();
            assert!(
                (got - 1.07 * c).abs() <= 16.0 * f64::EPSILON * 3.43 * 1.07,
                "Mach {mach}: {got} vs {}",
                1.07 * c
            );
        }
    }

    #[test]
    fn a_constant_offset_shifts_the_whole_interpolant() {
        // The slopes depend on differences of the node values only, which a
        // common offset leaves unchanged up to the rounding of C_i + a; the
        // Hermite basis functions of the values sum to one. So C′(M) =
        // C(M) + a at every M to rounding. With a = 0.25 the differences of
        // these two-decimal values change by at most 2 units in the last
        // place of 3.7, a relative change of the slopes of about 1e-14 (the
        // smallest difference is 0.17); the bound is 1e-13.
        let nominal = table();
        let shifted = nominal
            .perturbed(CoefficientKind::OverturningMoment, &constant(0.0, 0.25))
            .unwrap();
        for (a, b) in shifted.points().zip(nominal.points()) {
            assert_eq!(a.0, b.0);
            assert_eq!(a.1, b.1 + 0.25);
        }
        for i in 0..=200 {
            let mach = 2.5 * f64::from(i) / 200.0;
            let c = nominal.coefficient(mach).unwrap();
            let got = shifted.coefficient(mach).unwrap();
            assert!((got - (c + 0.25)).abs() <= 1e-13, "Mach {mach}");
        }
    }

    #[test]
    fn both_parts_follow_the_node_formula() {
        // C′ = C (1 + r) + a, by hand: 3.05 · 1.5 + 0.25 = 4.825,
        // 2.56 · 1.5 + 0.25 = 4.09.
        let perturbed = table()
            .perturbed(CoefficientKind::LiftForce, &constant(0.5, 0.25))
            .unwrap();
        let points: Vec<(f64, f64)> = perturbed.points().collect();
        assert!((points[0].1 - 4.825).abs() <= 4.0 * f64::EPSILON);
        assert!((points[5].1 - 4.09).abs() <= 4.0 * f64::EPSILON);
        assert_eq!(points[0].1, 3.05 * 1.5 + 0.25);
    }

    #[test]
    fn a_zero_change_keeps_the_table_bit_for_bit() {
        let nominal = table();
        for zero in [0.0, -0.0] {
            let same = nominal
                .perturbed(CoefficientKind::SpinDamping, &constant(zero, zero))
                .unwrap();
            assert_eq!(same, nominal);
            for (a, b) in same.points().zip(nominal.points()) {
                assert_eq!(a.1.to_bits(), b.1.to_bits());
            }
            for i in 0..=50 {
                let mach = 2.5 * f64::from(i) / 50.0;
                assert_eq!(
                    same.coefficient(mach).unwrap().to_bits(),
                    nominal.coefficient(mach).unwrap().to_bits()
                );
            }
        }
        // −0.0 + 0.0 would be +0.0: a table of −0.0 keeps its sign bits.
        let negative_zero = CoefficientTable::new(&[(0.0, -0.0), (2.0, -0.0)]).unwrap();
        let same = negative_zero
            .perturbed(CoefficientKind::PitchDampingForce, &constant(0.0, 0.0))
            .unwrap();
        for (_, c) in same.points() {
            assert_eq!(c.to_bits(), (-0.0_f64).to_bits());
        }
    }

    #[test]
    fn a_value_that_is_not_finite_is_an_error() {
        let result = table().perturbed(CoefficientKind::LiftForce, &constant(0.0, f64::MAX));
        // 3.05 + f64::MAX rounds to f64::MAX (finite); twice f64::MAX does
        // not exist.
        assert!(result.is_ok());
        let result = table().perturbed(CoefficientKind::LiftForce, &constant(f64::MAX, 0.0));
        match result {
            Err(Error::CoefficientPerturbationInvalid {
                coefficient,
                mach,
                nominal,
                perturbed,
                ..
            }) => {
                assert_eq!(coefficient, "the lift force coefficient");
                assert_eq!(mach, 0.0);
                assert_eq!(nominal, 3.05);
                assert!(perturbed.is_infinite());
            }
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn a_yaw_dependent_table_changes_row_by_row() {
        // Every value of the row at Mach M becomes C (1 + r(M)) + a(M):
        // here r = 0.1 M and a = 0.5 M, so the row at Mach 0 is unchanged
        // and the row at Mach 2 becomes 1.2 C + 1.
        let deg = Angle::from_degrees;
        let nominal = YawCoefficientTable::new(&[
            (0.0, vec![(deg(0.0), -2.6), (deg(5.0), 0.06)]),
            (
                2.0,
                vec![(deg(0.0), -0.33), (deg(2.0), 0.10), (deg(4.0), 0.5)],
            ),
        ])
        .unwrap();
        let change = |mach: f64| {
            Ok(NodeChange {
                relative: 0.1 * mach,
                absolute: 0.5 * mach,
            })
        };
        let perturbed = nominal
            .perturbed(CoefficientKind::MagnusMoment, &change)
            .unwrap();
        let rows: Vec<(f64, Vec<(Angle, f64)>)> = perturbed.rows().collect();
        let original: Vec<(f64, Vec<(Angle, f64)>)> = nominal.rows().collect();
        assert_eq!(rows[0], original[0]);
        assert_eq!(rows[1].0, 2.0);
        for (got, was) in rows[1].1.iter().zip(&original[1].1) {
            assert_eq!(got.0, was.0);
            assert_eq!(got.1, was.1 * 1.2 + 1.0);
        }
        assert_eq!(perturbed.mach_range(), nominal.mach_range());
        // Between the rows the table stays linear in Mach: at Mach 1 and
        // zero yaw, ½ (−2.6) + ½ (−0.33 · 1.2 + 1).
        let mid = perturbed.coefficient(1.0, deg(0.0)).unwrap();
        assert!((mid - 0.5 * (-2.6 + (-0.33 * 1.2 + 1.0))).abs() <= 4.0 * f64::EPSILON);
    }

    #[test]
    fn spin_properties_change_the_named_table_only() {
        let twist = Twist::right_hand(Length::from_inches(12.0)).unwrap();
        let deg = Angle::from_degrees;
        let yaw_table = YawCoefficientTable::new(&[
            (0.0, [(deg(0.0), 1.0), (deg(5.0), 2.0)]),
            (2.5, [(deg(0.0), 1.0), (deg(5.0), 2.0)]),
        ])
        .unwrap();
        let spin = SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_kilogram_square_meters(7.2e-8),
            MomentOfInertia::from_kilogram_square_meters(5.4e-7),
            twist,
        )
        .unwrap()
        .with_lift_force(table())
        .with_magnus_moment(CoefficientTable::new(&[(0.0, 1.0), (2.5, 1.0)]).unwrap())
        .with_yaw_dependent_magnus_moment(yaw_table);
        assert_eq!(
            spin.coefficient_table(CoefficientKind::LiftForce),
            spin.lift_force()
        );
        assert_eq!(
            spin.coefficient_table(CoefficientKind::MagnusMoment),
            spin.magnus_moment()
        );
        assert!(spin.coefficient_table(CoefficientKind::YawDrag).is_none());
        let mut changed = spin.clone();
        changed
            .perturb(CoefficientKind::MagnusMoment, &constant(0.0, 0.5))
            .unwrap();
        // An absent table stays absent.
        changed
            .perturb(CoefficientKind::YawDrag, &constant(0.0, 0.5))
            .unwrap();
        assert!(changed.yaw_drag().is_none());
        assert_eq!(changed.lift_force(), spin.lift_force());
        // The zero-yaw and the yaw-dependent Magnus moment move together.
        assert_eq!(
            changed.magnus_moment().unwrap().coefficient(1.0).unwrap(),
            1.5
        );
        let yaw = changed.yaw_dependent_magnus_moment().unwrap();
        assert_eq!(yaw.coefficient(1.0, deg(0.0)).unwrap(), 1.5);
        assert_eq!(yaw.coefficient(1.0, deg(5.0)).unwrap(), 2.5);
    }
}
