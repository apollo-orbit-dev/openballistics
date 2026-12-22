// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The correction of the ratio of the lift force to the overturning moment
//! coefficient: the table that carries it, the corrected spin properties
//! of a result, and the precision that a set of observations can give.

use alloc::vec::Vec;

use super::{Parameter, TruingResult};
use crate::error::Error;
use crate::stability::{
    CoefficientKind, CoefficientTable, SpinProperties, shift_uncertainty,
    shifted_overturning_moment,
};
use crate::uncertainty::{CoefficientUncertainties, CoefficientUncertainty};
use crate::units::{Angle, Velocity};

/// The table that carries a fitted correction of the ratio of the lift
/// force coefficient C_Lα to the overturning moment coefficient C_Mα
/// ([`Truing::with_lift_moment_correction`](super::Truing::with_lift_moment_correction)).
///
/// # What the observations determine
///
/// The spin drift of a spin-stabilised projectile is the deflection that
/// the lift of its yaw of repose causes. In the modified point-mass model
/// that sideways acceleration is, to first order, proportional to
///
/// (I_x p / (m d)) · C_Lα / C_Mα
///
/// along the flight (axial moment of inertia I_x, spin p, mass m, diameter
/// d; R. L. McCoy, *Modern Exterior Ballistics*, (9.57) and (9.59); the
/// derivation is in the documentation of [`crate::truing`]). Observed
/// windages therefore determine **one factor on that combination and
/// nothing finer**. They cannot tell an error of C_Lα from an error of
/// C_Mα, of the position of the centre of gravity (which moves C_Mα), of
/// the axial moment of inertia, of the twist rate or of the spin damping:
/// all of these change the windage in the same way.
///
/// The variants are three ways to carry that one factor. They fit the same
/// observations equally well wherever the corrected projectile stays
/// gyroscopically stable: a drift smaller than the model's needs a larger
/// overturning moment coefficient, which lowers the stability factor in
/// the same proportion, so the two variants on the overturning moment
/// cannot carry a drift below the fraction 1/S_g of the model's and are
/// refused there, while the lift force coefficient does not enter the
/// stability factor. A factor on the lift force table can make the drift smaller without
/// limit and larger by some tens of times at most, and the windage is
/// proportional to it only while the factor times h_L is small (see
/// [`crate::truing`]). The choice is the caller's statement of
/// which table is believed to be in error, not something the fit has
/// found, and it decides what the corrected projectile predicts for
/// everything that reads one of the two tables alone, such as the
/// gyroscopic stability factor and the transient yawing motion of the
/// six-degrees-of-freedom model. Only one can be selected for a fit,
/// because no observation of this kind separates two of them.
///
/// The reported standard error is conditional on that choice and on the
/// twist, the moments of inertia, the spin damping, the Magnus
/// coefficients, the cant and everything else that is not fitted being
/// exact. Their errors go into the fitted value: a table corrected by it
/// reproduces the observed drift better and is not for that reason a
/// better coefficient.
///
/// The correction applies to the whole table. The observations probe only
/// the Mach numbers flown up to the last of them; at other Mach numbers
/// the corrected table is an assumption that the same factor (or shift)
/// holds there. Nothing is extended beyond the Mach range of the tables.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum LiftMomentCorrection {
    /// The lift force coefficient table is multiplied by a fitted factor
    /// k > 0 at every node (start 1): each value by one correctly rounded
    /// multiplication. The windage changes in proportion to k while k h_L
    /// is small, and no longer for a large factor (see [`crate::truing`]).
    LiftForceScale,
    /// The overturning moment coefficient table is multiplied by a fitted
    /// factor k at every node (start 1). The windage changes nearly in
    /// proportion to 1/k, so the confidence interval of k, which is that
    /// of the model linearised in k, is only indicative when it is wider
    /// than a few tenths of k. The Magnus force and moment tables are not
    /// scaled with it, and neither is the yaw term of the overturning
    /// moment, which is a table of its own
    /// ([`SpinProperties::with_overturning_moment_yaw_term`]). The
    /// gyroscopic stability factor goes as 1/k.
    OverturningMomentScale,
    /// The overturning moment coefficient is replaced by C_Mα + Δ C_Nα with
    /// a fitted shift Δ of the centre of gravity, in calibres toward the
    /// tail (start 0): the transfer of
    /// [`transfer_moment_coefficient`](crate::stability::transfer_moment_coefficient)
    /// (R. L. McCoy, *Modern Exterior Ballistics*, Table 2.1), with the
    /// interpolation of the overturning moment table. The corrected table
    /// exists on the Mach interval that the two tables have in common.
    ///
    /// Only the zero-yaw overturning moment is changed: this is not the
    /// transfer of every moment of the projectile to another centre of
    /// gravity (the Magnus moment, the pitch damping moment and the yaw
    /// term of the overturning moment stay as given). The shift must leave
    /// every value of the table its sign: one that takes C_Mα to zero or
    /// through it is outside the domain of the correction.
    CenterOfGravityShift {
        /// The normal force coefficient C_Nα of the projectile against
        /// Mach number
        /// ([`normal_force_table`](crate::stability::normal_force_table)).
        normal_force: CoefficientTable,
    },
}

/// The standard error of one parameter, in its own unit
/// ([`ExpectedPrecision::standard_errors`]).
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ParameterStandardError {
    /// The muzzle velocity of the first configuration.
    MuzzleVelocity(Velocity),
    /// The ballistic-coefficient scale factor (dimensionless).
    BallisticCoefficientScale(f64),
    /// The drag correction δ (dimensionless) at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
        /// The standard error of δ.
        standard_error: f64,
    },
    /// The factor on the lift force coefficient table (dimensionless; the
    /// starting value is 1, so this is also the relative standard error).
    LiftForceScale(f64),
    /// The factor on the overturning moment coefficient table
    /// (dimensionless).
    OverturningMomentScale(f64),
    /// The shift of the centre of gravity, in calibres.
    CenterOfGravityShift(f64),
    /// The windage zero offset.
    WindageOffset(Angle),
    /// The uniform crosswind added to one configuration's wind.
    Crosswind {
        /// The index of the configuration.
        configuration: usize,
        /// The standard error of the crosswind.
        standard_error: Velocity,
    },
}

/// The precision that a set of configurations can give
/// ([`Truing::expected_precision`](super::Truing::expected_precision)): the
/// standard errors and correlations of the parameters if the observations
/// equalled the predictions of the shots as given.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ExpectedPrecision {
    /// The parameters, in the order of
    /// [`standard_errors`](Self::standard_errors) and of the rows and
    /// columns of [`correlation`](Self::correlation) (the order of
    /// [`TruingResult::parameters`]).
    pub parameters: Vec<Parameter>,
    /// Standard errors in SI units, in the order of `parameters`.
    pub(super) standard_errors: Vec<f64>,
    /// The correlation matrix of the parameters (dimensionless).
    pub correlation: Vec<Vec<f64>>,
    /// Condition number of the column-scaled Jacobian at the starting
    /// point.
    pub condition_number: f64,
}

impl ExpectedPrecision {
    /// The standard error of every parameter, in the order of
    /// [`parameters`](Self::parameters), with the observation
    /// uncertainties as given.
    #[must_use]
    pub fn standard_errors(&self) -> Vec<ParameterStandardError> {
        self.parameters
            .iter()
            .zip(&self.standard_errors)
            .map(|(p, &e)| match *p {
                Parameter::MuzzleVelocity => {
                    ParameterStandardError::MuzzleVelocity(Velocity::from_meters_per_second(e))
                }
                Parameter::BallisticCoefficientScale => {
                    ParameterStandardError::BallisticCoefficientScale(e)
                }
                Parameter::DragCorrection { mach } => ParameterStandardError::DragCorrection {
                    mach,
                    standard_error: e,
                },
                Parameter::LiftForceScale => ParameterStandardError::LiftForceScale(e),
                Parameter::OverturningMomentScale => {
                    ParameterStandardError::OverturningMomentScale(e)
                }
                Parameter::CenterOfGravityShift => ParameterStandardError::CenterOfGravityShift(e),
                Parameter::WindageOffset => {
                    ParameterStandardError::WindageOffset(Angle::from_radians(e))
                }
                Parameter::Crosswind { configuration } => ParameterStandardError::Crosswind {
                    configuration,
                    standard_error: Velocity::from_meters_per_second(e),
                },
            })
            .collect()
    }

    /// The standard error of the correction of the lift-to-moment ratio,
    /// if one is among the parameters: of the factor (dimensionless) for a
    /// scale, of the shift in calibres for a shift of the centre of
    /// gravity.
    #[must_use]
    pub fn lift_moment_correction(&self) -> Option<f64> {
        self.parameters
            .iter()
            .zip(&self.standard_errors)
            .find(|(p, _)| p.is_lift_moment_correction())
            .map(|(_, e)| *e)
    }
}

impl LiftMomentCorrection {
    /// `spin` with this correction of the given value applied to the table
    /// that carries it: `value` is the factor k for a scale and the shift
    /// Δ in calibres toward the tail for a shift of the centre of gravity.
    ///
    /// This is [`TruingResult::corrected_spin_properties`] for a value
    /// that the caller holds, such as the estimate of a fit that was
    /// stored; see there for what the corrected table is. The table is
    /// marked [fitted](CoefficientTable::is_fitted) whatever the value
    /// inside the domain of the correction, which is the domain of the
    /// fit: a scale factor that is finite and positive, and a shift that
    /// leaves every value of the overturning moment table with its sign.
    /// (A factor of 1 or a shift of 0 gives the values of the table as
    /// they are, marked fitted.)
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::MissingProjectileData`] if `spin` lacks the
    /// carrier's table; [`Error::InvalidParameter`] if a scale factor is
    /// not finite and positive, or if a shift is not finite or takes
    /// C_Mα + Δ C_Nα to zero or to the other sign at some Mach number of
    /// the corrected table; and the errors of building the corrected
    /// table ([`Error::CoefficientPerturbationInvalid`] for a product
    /// that is not finite, or those of
    /// [`transfer_moment_coefficient`](crate::stability::transfer_moment_coefficient)).
    pub fn applied_to(&self, spin: &SpinProperties, value: f64) -> Result<SpinProperties, Error> {
        let scaled = |kind: CoefficientKind, table: &CoefficientTable| {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidParameter {
                    parameter: "scale factor of the lift-to-moment correction",
                    value,
                    expected: "a finite positive number",
                });
            }
            table.scaled(kind, value)
        };
        match self {
            Self::LiftForceScale => {
                let table = spin.lift_force().ok_or(Error::MissingProjectileData {
                    data: "a lift force coefficient table (to apply its fitted scale factor)",
                })?;
                let corrected = scaled(CoefficientKind::LiftForce, table)?.marked_fitted();
                Ok(spin.clone().with_lift_force(corrected))
            }
            Self::OverturningMomentScale => {
                let table = spin
                    .overturning_moment()
                    .ok_or(Error::MissingProjectileData {
                        data: "an overturning moment coefficient table (to apply its fitted \
                               scale factor)",
                    })?;
                let corrected = scaled(CoefficientKind::OverturningMoment, table)?.marked_fitted();
                Ok(spin.clone().with_overturning_moment(corrected))
            }
            Self::CenterOfGravityShift { normal_force } => {
                let table = spin
                    .overturning_moment()
                    .ok_or(Error::MissingProjectileData {
                        data: "an overturning moment coefficient table (to apply the fitted \
                               shift of the centre of gravity)",
                    })?;
                let corrected = shifted_within_domain(table, normal_force, value)?
                    .ok_or(Error::InvalidParameter {
                        parameter: "shift of the centre of gravity of the lift-to-moment \
                                    correction (calibres)",
                        value,
                        expected: "a finite shift that leaves every value of the overturning \
                                   moment table with its sign (with this shift C_Mα + Δ C_Nα \
                                   reaches zero or changes sign at some Mach number)",
                    })?
                    .marked_fitted();
                Ok(spin.clone().with_overturning_moment(corrected))
            }
        }
    }

    /// The uncertainty of the table corrected by `value` with the standard
    /// error `standard_error` (both the factor k, or both the shift in
    /// calibres), as a term for [`crate::uncertainty`].
    ///
    /// This is [`TruingResult::coefficient_uncertainties`] for values that
    /// the caller holds; see there for what the term is and is not.
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the factor of a scale is not
    /// finite and positive, or if the standard error is not finite and
    /// positive.
    pub fn uncertainty(
        &self,
        value: f64,
        standard_error: f64,
    ) -> Result<CoefficientUncertainties, Error> {
        if !(standard_error.is_finite() && standard_error > 0.0) {
            return Err(Error::InvalidParameter {
                parameter: "standard error of the lift-to-moment correction",
                value: standard_error,
                expected: "a finite positive number",
            });
        }
        let relative = || {
            if value.is_finite() && value > 0.0 {
                Ok(CoefficientUncertainty::relative(standard_error / value))
            } else {
                Err(Error::InvalidParameter {
                    parameter: "scale factor of the lift-to-moment correction",
                    value,
                    expected: "a finite positive number",
                })
            }
        };
        Ok(match self {
            Self::LiftForceScale => {
                CoefficientUncertainties::new().with(CoefficientKind::LiftForce, relative()?)
            }
            Self::OverturningMomentScale => CoefficientUncertainties::new()
                .with(CoefficientKind::OverturningMoment, relative()?),
            Self::CenterOfGravityShift { normal_force } => CoefficientUncertainties::new().with(
                CoefficientKind::OverturningMoment,
                shift_uncertainty(normal_force, standard_error)?,
            ),
        })
    }
}

/// The overturning moment table shifted by `calibers`
/// ([`shifted_overturning_moment`]) if the shift is inside the domain of
/// the correction: finite, and every value C_Mα + Δ C_Nα of the shifted
/// table has the sign of C_Mα at its Mach number (a value that is zero
/// with a zero C_Nα stays zero). `None` outside it: a shift that takes the
/// moment coefficient to zero or through it describes another kind of
/// projectile (a statically stable one), not a correction of this one.
///
/// # Errors
///
/// Those of [`shifted_overturning_moment`] for a finite shift, and
/// [`Error::MachOutOfRange`] never (the grid of the shifted table lies
/// inside the moment table).
pub(super) fn shifted_within_domain(
    moment: &CoefficientTable,
    normal_force: &CoefficientTable,
    calibers: f64,
) -> Result<Option<CoefficientTable>, Error> {
    if !calibers.is_finite() {
        return Ok(None);
    }
    let shifted = shifted_overturning_moment(moment, normal_force, calibers)?;
    for (mach, new) in shifted.points() {
        let old = moment.coefficient(mach)?;
        let same_sign = (old > 0.0 && new > 0.0) || (old < 0.0 && new < 0.0);
        if !(same_sign || (old == 0.0 && new == 0.0)) {
            return Ok(None);
        }
    }
    Ok(Some(shifted))
}

/// The value of the overturning moment table that stops a shift of the
/// centre of gravity on its way from `from` calibres, inside the domain of
/// the correction, to `calibers`, outside it: the Mach number of the node
/// whose value C_Mα + Δ C_Nα reaches zero at the Δ nearest to `from`, and
/// the distance |Δ − `from`| in calibres. `None` if no node of the table
/// shifted by `calibers` is outside the domain
/// ([`shifted_within_domain`]), or if `calibers` is not finite.
///
/// The value at a node is linear in Δ: with the old value C at Δ = 0 and
/// the new value N at Δ = `calibers` it is zero at Δ = `calibers` C/(C − N).
///
/// # Errors
///
/// Those of [`shifted_overturning_moment`].
pub(super) fn shift_limit(
    moment: &CoefficientTable,
    normal_force: &CoefficientTable,
    from: f64,
    calibers: f64,
) -> Result<Option<(f64, f64)>, Error> {
    if !calibers.is_finite() {
        return Ok(None);
    }
    let shifted = shifted_overturning_moment(moment, normal_force, calibers)?;
    let mut nearest: Option<(f64, f64)> = None;
    for (mach, new) in shifted.points() {
        let old = moment.coefficient(mach)?;
        let same_sign = (old > 0.0 && new > 0.0) || (old < 0.0 && new < 0.0);
        if same_sign || (old == 0.0 && new == 0.0) {
            continue;
        }
        // (old ≠ new here: a node that fails has changed.)
        let zero = calibers * old / (old - new);
        let distance = libm::fabs(zero - from);
        if nearest.is_none_or(|(_, least)| distance < least) {
            nearest = Some((mach, distance));
        }
    }
    Ok(nearest)
}

/// The error of a result without a fitted correction.
fn no_correction() -> Error {
    Error::InvalidParameter {
        parameter: "number of lift-to-moment corrections in the result",
        value: 0.0,
        expected: "1: the result of a fit with a correction of the lift-to-moment ratio \
                   (Truing::with_lift_moment_correction)",
    }
}

impl TruingResult {
    /// `spin` with the fitted correction of the lift-to-moment ratio
    /// applied to the table that carries it.
    ///
    /// The corrected table is a new table. For a scale factor k it has the
    /// nodes, the interpolation and the Mach range of the carrier's table
    /// with every value multiplied by k (one multiplication each, so the
    /// values are the correctly rounded products); for a shift Δ of the centre of
    /// gravity it is C_Mα + Δ C_Nα on the grid of
    /// [`transfer_moment_coefficient`](crate::stability::transfer_moment_coefficient),
    /// over the Mach interval that the two tables have in common. These
    /// are the tables with which the fit computed its last trajectories, so
    /// a shot with the corrected properties and the fitted values of the
    /// other parameters reproduces the predictions of the fit.
    ///
    /// The corrected table keeps its [origin](CoefficientTable::origin): a
    /// borrowed table is still borrowed and an estimated one still
    /// estimated (for a shift, the origin is that of
    /// [`transfer_moment_coefficient`](crate::stability::transfer_moment_coefficient)
    /// for the moment and the normal force table). It is marked
    /// [fitted](CoefficientTable::is_fitted) in addition, and the results
    /// computed with it list the coefficient as fitted
    /// ([`CoefficientOrigins::fitted`](crate::stability::CoefficientOrigins::fitted)).
    /// Every other property of `spin` is returned as it is.
    ///
    /// The fit has determined one factor on the ratio of the two
    /// coefficients; that it is this table that was in error is the
    /// caller's attribution ([`LiftMomentCorrection`]).
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if no correction was fitted,
    /// and the errors of [`LiftMomentCorrection::applied_to`]:
    /// [`Error::MissingProjectileData`] if `spin` lacks the carrier's
    /// table, [`Error::InvalidParameter`] for a value outside the domain
    /// of the correction (which the estimate of a fit never is, for the
    /// shots that were fitted), and the errors of building the corrected
    /// table.
    pub fn corrected_spin_properties(
        &self,
        spin: &SpinProperties,
    ) -> Result<SpinProperties, Error> {
        let correction = self.correction.as_ref().ok_or_else(no_correction)?;
        let estimate = self
            .find(Parameter::is_lift_moment_correction)
            .ok_or_else(no_correction)?;
        correction.applied_to(spin, estimate.value)
    }

    /// The uncertainty of the corrected table that the fit reports, as a
    /// term for [`crate::uncertainty`]
    /// ([`UncertaintyAnalysis::with_coefficient_uncertainties`](crate::uncertainty::UncertaintyAnalysis::with_coefficient_uncertainties)),
    /// to be used with the table of
    /// [`corrected_spin_properties`](Self::corrected_spin_properties).
    ///
    /// It is one term on the carrier's table, fully correlated across Mach
    /// number, with a normal deviate, since the fit determined one number
    /// for the whole curve:
    ///
    /// - for a scale factor k with standard error SE, a relative term with
    ///   the standard deviation SE/k: the corrected node values C k become
    ///   C k (1 + u SE/k) = C (k + u SE);
    /// - for a shift of the centre of gravity with standard error SE (in
    ///   calibres), the term of
    ///   [`shift_uncertainty`] for the
    ///   normal force table of the correction.
    ///
    /// What it is and is not:
    ///
    /// - It is the uncertainty of the **ratio** of the lift force to the
    ///   overturning moment coefficient as the observations determine it,
    ///   placed on the table that carries the correction. It takes the
    ///   place of a term that the caller had on that table for how well the
    ///   table as a whole fits the projectile (and of a term for an
    ///   uncertain shift, with a shift as the carrier). Terms that describe
    ///   the scatter of the table from one Mach number to the next stay:
    ///   the fit says nothing about the shape of the curve.
    /// - An error common to both tables does not move the drift and is
    ///   untouched by the fit. Where a quantity depends on one table alone
    ///   (the gyroscopic stability factor), add a shared term on both
    ///   ([`CoefficientUncertainties::with_shared`]), which leaves the
    ///   spread of the drift as it is.
    /// - The correlations of the correction with the other fitted
    ///   parameters are not in it (they are in
    ///   [`TruingResult::correlation`]): the inputs of an uncertainty
    ///   analysis are independent.
    /// - The standard deviation is the standard error of the linearised
    ///   fit, conditional on everything that was not fitted (see
    ///   [`LiftMomentCorrection`]). With
    ///   [`ObservationUncertainty::RelativeOnly`](super::ObservationUncertainty::RelativeOnly)
    ///   the fit's intervals use the Student-t distribution; the term here
    ///   uses the standard error as the standard deviation of a normal
    ///   deviate all the same.
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if no correction was fitted, or
    /// if the standard error is not finite and positive.
    pub fn coefficient_uncertainties(&self) -> Result<CoefficientUncertainties, Error> {
        let correction = self.correction.as_ref().ok_or_else(no_correction)?;
        let estimate = self
            .find(Parameter::is_lift_moment_correction)
            .ok_or_else(no_correction)?;
        correction.uncertainty(estimate.value, estimate.standard_error)
    }
}
