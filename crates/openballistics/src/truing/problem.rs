// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The least-squares problem of a fit: predictions, residuals, the
//! Jacobian, the identifiability tests, the Levenberg–Marquardt iteration
//! and the report. The method is described in the documentation of
//! [`crate::truing`].

use alloc::vec;
use alloc::vec::Vec;

use super::correction::{shift_limit, shifted_within_domain};
use super::{
    Configuration, Estimate, ExpectedPrecision, LiftMomentCorrection, ObservationUncertainty,
    Parameter, Truing, TruingResult,
};
use crate::atmosphere::Atmosphere;
use crate::drag::{DragModel, check_knots};
use crate::error::Error;
use crate::stability::{CoefficientKind, shifted_overturning_moment};
use crate::statistics::{
    SingularValueDecomposition, check_level, dot, normal_quantile, student_t_quantile,
};
use crate::trajectory::{Shot, TrajectoryPoint, Variation, Wind, WindModel, is_domain_error};
use crate::units::{Angle, Length, Velocity};

/// Relative size of the central-difference steps.
pub(super) const DIFFERENCE_STEP: f64 = 1e-5;
/// Convergence: largest parameter change, relative to the parameter scale.
const STEP_TOLERANCE: f64 = 1e-10;
/// Convergence: largest Gauss–Newton step relative to the parameter's
/// standard error.
const STATISTICAL_TOLERANCE: f64 = 1e-3;
/// Largest condition number of the column-scaled Jacobian.
const CONDITION_LIMIT: f64 = 1e6;
/// Initial Levenberg–Marquardt damping.
const INITIAL_DAMPING: f64 = 1e-3;
/// Largest number of successive damping increases.
const DAMPING_INCREASES: usize = 50;
/// The scale of the windage zero offset for the difference step and the
/// convergence test: 1 mrad, in radians.
const OFFSET_SCALE: f64 = 1e-3;

/// Why the confidence interval of a correction refuses the fit.
const REASON_INTERVAL: &str = "the confidence interval of the correction reaches a coefficient of \
     zero: the observations do not determine it (if the observed windages have the sign opposite \
     to the drift of the model, check the hand of the twist and the sign convention of windage, \
     positive to the right)";
/// Why a factor on the lift force table that the iteration has driven to
/// zero refuses the fit. What is established is where the least-squares
/// estimate is; mirrored windages take it there, and so can windages
/// whose uncertainty is comparable to the drift, although the model
/// without a correction fits them.
const REASON_EDGE: &str = "the observations drive the correction to a coefficient of zero or \
     beyond: least squares asks for a drift of the sign opposite to that of the model, or for \
     none, after any fitted zero offset and crosswind; that is so when the windages are \
     mirrored (then check the hand of the twist and the sign convention of windage, positive \
     to the right), and can be so when their uncertainty is comparable to the drift itself";
/// Why a correction of the overturning moment whose estimate has arrived
/// at a zero of the corrected table refuses the fit.
const REASON_MOMENT_ZERO: &str = "the observations drive the correction to a coefficient of \
     zero: the estimate has arrived where a value of the corrected overturning moment table is \
     zero, which is the end of the domain of the correction (with a moment coefficient of zero \
     or of the other sign the projectile would be of another kind)";
/// Why a correction that the iteration has driven beyond any bound
/// refuses the fit.
const REASON_UNBOUNDED: &str = "the estimate of the correction has grown beyond any bound (a \
     scale factor above 1e10, or a shift of the centre of gravity of more than 1e10 calibres), \
     which is the end of the domain of the correction";
/// Why a correction of the overturning moment that the iteration has
/// driven to the limit of gyroscopic stability refuses the fit.
const REASON_STABILITY: &str = "the fit is stopped by a limit of the model before it converges: \
     at the step that stops it the projectile is gyroscopically unstable with the correction of \
     the overturning moment and stable without it, the other fitted parameters being the same \
     (a larger overturning moment coefficient would be needed than a gyroscopic stability \
     factor above 1 allows), and the model has no yaw of repose for an unstable projectile; \
     the lift force coefficient, on which LiftMomentCorrection::LiftForceScale acts, does not \
     enter the gyroscopic stability factor";
/// Why a correction of the overturning moment that is stopped at the
/// limit of gyroscopic stability refuses the fit, when one linear step
/// for a factor on the drift gives a factor that is not positive.
const REASON_SIGN: &str = "the fit is stopped at the limit of gyroscopic stability, where a \
     larger overturning moment coefficient cannot make the drift any smaller, and to first \
     order the observations ask, after any fitted zero offset and crosswind, for a drift of \
     the sign opposite to that of the model, or for none; that is so when the windages are \
     mirrored (then check the hand of the twist and the sign convention of windage, positive \
     to the right), and can be so when their uncertainty is comparable to the drift itself";
/// Why a parameter whose column of the Jacobian is not finite refuses the
/// fit.
const REASON_NOT_FINITE: &str = "the derivative of a prediction with respect to it is not \
     finite at the current estimate";
/// The scale factor at which a correction that is being shortened at zero
/// has arrived there: the convergence tolerance of a step, relative to
/// the starting value 1.
const SCALE_FLOOR: f64 = STEP_TOLERANCE;
/// The scale factor, or the shift in calibres, beyond which a correction
/// that keeps growing is taken to have no bound. It is far beyond any
/// table of a projectile, and far below the overflow of the arithmetic.
const CORRECTION_CEILING: f64 = 1e10;

/// An end of the domain of the correction at which an estimate has
/// arrived.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    /// A factor on the lift force table at zero.
    LiftZero,
    /// A value of the corrected overturning moment table at zero.
    MomentZero,
    /// A correction beyond any bound.
    Unbounded,
}

/// A configuration prepared for repeated evaluation.
struct Prepared<'c, 'a, D, A, W> {
    configuration: &'c Configuration<'a, D, A, W>,
    /// Sorted distinct distances.
    distances: Vec<Length>,
    /// For each observation, the index of its distance.
    index: Vec<usize>,
}

pub(super) struct Problem<'t, 'c, 'a, D, A, W> {
    truing: &'t Truing,
    parameters: &'t [Parameter],
    prepared: Vec<Prepared<'c, 'a, D, A, W>>,
    /// Observed values, SI: the observations of every configuration, then
    /// one value 0 for each crosswind with a stated uncertainty (the
    /// observation w = 0 of the nuisance parameter), in the order of the
    /// crosswind parameters.
    observed: Vec<f64>,
    /// Their uncertainties, SI.
    sigma: Vec<f64>,
    /// The number of observations of the configurations; the rows after
    /// them are the crosswind rows.
    measured: usize,
    /// The muzzle velocity of the first configuration.
    reference_velocity: f64,
}

/// The result of a Jacobian and its decomposition.
pub(super) struct Linearization {
    /// Column norms of the weighted Jacobian.
    norms: Vec<f64>,
    svd: SingularValueDecomposition,
}

/// Standard errors and correlation matrix from a covariance matrix.
fn errors_and_correlation(covariance: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let standard_errors: Vec<f64> = covariance
        .iter()
        .enumerate()
        .map(|(i, row)| libm::sqrt(row.get(i).copied().unwrap_or(0.0)))
        .collect();
    let correlation = covariance
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, c)| {
                    let si = standard_errors.get(i).copied().unwrap_or(1.0);
                    let sj = standard_errors.get(j).copied().unwrap_or(1.0);
                    c / (si * sj)
                })
                .collect()
        })
        .collect();
    (standard_errors, correlation)
}

impl Linearization {
    /// (JᵀJ)⁻¹ = D⁻¹ V Σ⁻² Vᵀ D⁻¹, times `scale2`.
    fn covariance(&self, scale2: f64) -> Vec<Vec<f64>> {
        let p = self.norms.len();
        let mut covariance = vec![vec![0.0; p]; p];
        let svd = &self.svd;
        for (v, &sigma) in svd.right.iter().zip(&svd.values) {
            let w = scale2 / (sigma * sigma);
            for (i, row) in covariance.iter_mut().enumerate() {
                let vi = v.get(i).copied().unwrap_or(0.0);
                for (j, c) in row.iter_mut().enumerate() {
                    *c += w * vi * v.get(j).copied().unwrap_or(0.0);
                }
            }
        }
        for (i, row) in covariance.iter_mut().enumerate() {
            let di = self.norms.get(i).copied().unwrap_or(1.0);
            for (j, c) in row.iter_mut().enumerate() {
                *c /= di * self.norms.get(j).copied().unwrap_or(1.0);
            }
        }
        covariance
    }
}

/// The outcome of a trial step.
enum Trial {
    /// Residuals and χ² at the trial parameters.
    Evaluated(Vec<f64>, f64),
    /// The step left the domain of a model or of the correction: shorten
    /// it.
    Shorten,
    /// Another error, kept to be reported if no step succeeds.
    Failed(Error),
}

impl<'t, 'c, 'a, D: DragModel, A: Atmosphere, W: WindModel> Problem<'t, 'c, 'a, D, A, W> {
    pub(super) fn new(
        truing: &'t Truing,
        parameters: &'t [Parameter],
        configurations: &'c [Configuration<'a, D, A, W>],
    ) -> Result<Self, Error> {
        if parameters.is_empty() {
            return Err(Error::InvalidParameter {
                parameter: "fitted parameters",
                value: 0.0,
                expected: "at least one parameter to fit",
            });
        }
        check_level(truing.confidence_level)?;
        if !truing.drag_knots.is_empty() {
            if truing.drag_knots.len() < 2 {
                return Err(Error::InvalidParameter {
                    parameter: "drag correction knots",
                    value: truing.drag_knots.len() as f64,
                    expected: "at least two knots",
                });
            }
            check_knots(truing.drag_knots.iter().copied())?;
        }
        let Some(first) = configurations.first() else {
            return Err(Error::InvalidParameter {
                parameter: "configurations",
                value: 0.0,
                expected: "at least one configuration",
            });
        };
        Self::check_crosswinds(truing, configurations.len())?;
        if let Some(correction) = &truing.correction {
            for configuration in configurations {
                Self::check_correction(correction, configuration.shot)?;
            }
            let without_rotation = configurations
                .iter()
                .filter(|c| c.shot.earth_rotation().is_none())
                .count();
            if truing.earth_rotation_required && without_rotation > 0 {
                return Err(Error::InvalidParameter {
                    parameter: "number of shots without earth rotation",
                    value: without_rotation as f64,
                    expected: "0: a fit of the lift-to-moment correction needs the latitude \
                               and azimuth of every shot (Shot::with_earth_rotation), because \
                               the horizontal Coriolis deflection is a large part of the spin \
                               drift; switch the requirement off with \
                               Truing::with_earth_rotation_required(false) for data without \
                               it, such as synthetic data",
                });
            }
        }
        let mut observed = Vec::new();
        let mut sigma = Vec::new();
        let mut prepared = Vec::with_capacity(configurations.len());
        for configuration in configurations {
            let mut distances: Vec<Length> = Vec::new();
            for o in configuration.observations {
                let d = o.distance.meters();
                if !(d.is_finite() && d >= 0.0) {
                    return Err(Error::InvalidParameter {
                        parameter: "observation distance",
                        value: d,
                        expected: "a finite, non-negative distance (m)",
                    });
                }
                let (value, uncertainty) = o.measurement.si();
                if !value.is_finite() {
                    return Err(Error::InvalidParameter {
                        parameter: "observed value",
                        value,
                        expected: "a finite value",
                    });
                }
                if !(uncertainty.is_finite() && uncertainty > 0.0) {
                    return Err(Error::InvalidParameter {
                        parameter: "observation uncertainty",
                        value: uncertainty,
                        expected: "a finite, positive uncertainty",
                    });
                }
                observed.push(value);
                sigma.push(uncertainty);
                distances.push(o.distance);
            }
            distances.sort_by(|a, b| a.meters().total_cmp(&b.meters()));
            distances.dedup();
            let index = configuration
                .observations
                .iter()
                .map(|o| distances.partition_point(|d| d.meters() < o.distance.meters()))
                .collect();
            prepared.push(Prepared {
                configuration,
                distances,
                index,
            });
        }
        let measured = observed.len();
        // The observation w = 0 ± σ_w of each crosswind, in the order of the
        // crosswind parameters.
        for parameter in parameters {
            if let Parameter::Crosswind { configuration } = parameter {
                let uncertainty = truing
                    .crosswind_uncertainties
                    .iter()
                    .find(|(c, _)| c == configuration)
                    .map_or(f64::NAN, |(_, u)| u.meters_per_second());
                observed.push(0.0);
                sigma.push(uncertainty);
            }
        }
        let (n, p) = (observed.len(), parameters.len());
        let needed = match truing.uncertainty {
            ObservationUncertainty::Known => p,
            ObservationUncertainty::RelativeOnly => p + 1,
        };
        if n < needed {
            let index = p.saturating_sub(1);
            return Err(Error::ParametersNotIdentifiable {
                parameter: parameters
                    .get(index)
                    .map_or("fitted parameters", Parameter::name),
                index,
                reason: "there are fewer observations than fitted parameters (or, with \
                         uncertainties to be estimated, not more)",
            });
        }
        Ok(Self {
            truing,
            parameters,
            prepared,
            observed,
            sigma,
            measured,
            reference_velocity: first.shot.muzzle_velocity().meters_per_second(),
        })
    }

    /// Validates the crosswind uncertainties of the settings.
    fn check_crosswinds(truing: &Truing, configurations: usize) -> Result<(), Error> {
        for (position, &(configuration, uncertainty)) in
            truing.crosswind_uncertainties.iter().enumerate()
        {
            if configuration >= configurations {
                return Err(Error::InvalidParameter {
                    parameter: "configuration of a crosswind uncertainty",
                    value: configuration as f64,
                    expected: "the index of one of the configurations of the fit",
                });
            }
            if truing
                .crosswind_uncertainties
                .iter()
                .take(position)
                .any(|(c, _)| *c == configuration)
            {
                return Err(Error::InvalidParameter {
                    parameter: "configuration of a crosswind uncertainty",
                    value: configuration as f64,
                    expected: "at most one crosswind uncertainty for a configuration",
                });
            }
            let sigma = uncertainty.meters_per_second();
            if !(sigma.is_finite() && sigma > 0.0) {
                return Err(Error::InvalidParameter {
                    parameter: "crosswind uncertainty",
                    value: sigma,
                    expected: "a finite, positive standard uncertainty (m/s)",
                });
            }
            if truing.uncertainty == ObservationUncertainty::RelativeOnly {
                return Err(Error::InvalidParameter {
                    parameter: "crosswind uncertainty",
                    value: sigma,
                    expected: "known observation uncertainties: the standard uncertainty of a \
                               crosswind is absolute and cannot be combined with observation \
                               uncertainties whose scale is estimated",
                });
            }
        }
        Ok(())
    }

    /// Validates a shot for a fit of the lift-to-moment correction.
    fn check_correction(
        correction: &LiftMomentCorrection,
        shot: &Shot<D, A, W>,
    ) -> Result<(), Error> {
        let spin = shot
            .projectile()
            .spin()
            .ok_or(Error::MissingProjectileData {
                data: "spin properties (for a fit of the lift-to-moment correction)",
            })?;
        match correction {
            LiftMomentCorrection::LiftForceScale => {
                spin.lift_force().ok_or(Error::MissingProjectileData {
                    data: "a lift force coefficient table (for a fit of its scale factor)",
                })?;
            }
            LiftMomentCorrection::OverturningMomentScale => {
                spin.overturning_moment()
                    .ok_or(Error::MissingProjectileData {
                        data: "an overturning moment coefficient table (for a fit of its scale \
                               factor)",
                    })?;
            }
            LiftMomentCorrection::CenterOfGravityShift { .. } => {
                spin.overturning_moment()
                    .ok_or(Error::MissingProjectileData {
                        data: "an overturning moment coefficient table (for a fit of the shift \
                               of the centre of gravity)",
                    })?;
            }
        }
        Ok(())
    }

    /// The starting parameters: the first shot's muzzle velocity, scale 1,
    /// no drag correction, no correction of the lift-to-moment ratio, no
    /// windage offset, no crosswind.
    pub(super) fn start(&self) -> Vec<f64> {
        self.parameters
            .iter()
            .map(|p| match p {
                Parameter::MuzzleVelocity => self.reference_velocity,
                Parameter::BallisticCoefficientScale
                | Parameter::LiftForceScale
                | Parameter::OverturningMomentScale => 1.0,
                Parameter::DragCorrection { .. }
                | Parameter::CenterOfGravityShift
                | Parameter::WindageOffset
                | Parameter::Crosswind { .. } => 0.0,
            })
            .collect()
    }

    /// The scale s_j of each parameter.
    fn scales(&self, theta: &[f64]) -> Vec<f64> {
        Self::scales_of(self.parameters, theta)
    }

    /// The scale of each of `parameters`.
    fn scales_of(parameters: &[Parameter], theta: &[f64]) -> Vec<f64> {
        parameters
            .iter()
            .zip(theta)
            .map(|(p, &t)| match p {
                Parameter::MuzzleVelocity
                | Parameter::BallisticCoefficientScale
                | Parameter::LiftForceScale
                | Parameter::OverturningMomentScale => libm::fabs(t),
                Parameter::DragCorrection { .. } => libm::fabs(1.0 + t),
                // One calibre; one metre per second.
                Parameter::CenterOfGravityShift | Parameter::Crosswind { .. } => 1.0,
                Parameter::WindageOffset => OFFSET_SCALE,
            })
            .collect()
    }

    /// Whether the correction at these parameters is outside its domain:
    /// a scale factor that is not positive, or a shift of the centre of
    /// gravity that takes a value of the overturning moment table of a
    /// shot to zero or to the other sign
    /// ([`shifted_within_domain`]).
    fn outside_correction_domain(&self, theta: &[f64]) -> bool {
        self.parameters.iter().zip(theta).any(|(p, &t)| match p {
            Parameter::LiftForceScale | Parameter::OverturningMomentScale => t <= 0.0 || t.is_nan(),
            Parameter::CenterOfGravityShift => {
                let Some(LiftMomentCorrection::CenterOfGravityShift { normal_force }) =
                    &self.truing.correction
                else {
                    return false;
                };
                self.prepared.iter().any(|prepared| {
                    prepared
                        .configuration
                        .shot
                        .projectile()
                        .spin()
                        .and_then(|spin| spin.overturning_moment())
                        .is_some_and(|moment| {
                            // (An error of building the table is left to
                            // the trajectory, which reports it.)
                            matches!(shifted_within_domain(moment, normal_force, t), Ok(None))
                        })
                })
            }
            _ => false,
        })
    }

    /// Whether the trajectory error `e` at the parameters `theta` is a
    /// projectile that the correction makes gyroscopically unstable.
    ///
    /// The instability is the correction's only if the correction is
    /// carried by the overturning moment (the lift force does not enter
    /// the stability factor) and the projectile is stable at the same
    /// parameters with the correction at its neutral value (the factor 1,
    /// the shift 0). That covers a projectile which the correction and
    /// another parameter make unstable together and neither alone:
    /// without the correction it is stable. A projectile that is unstable
    /// with the neutral correction too is made so by the other parameters
    /// (the muzzle velocity, say, where the moment coefficient rises with
    /// the Mach number), and its error is not the correction's.
    fn unstable_by_correction(&self, e: &Error, theta: &[f64]) -> bool {
        matches!(e, Error::GyroscopicallyUnstable { .. })
            && self
                .with_neutral_moment_correction(theta)
                .is_some_and(|neutral| self.predict(&neutral).is_ok())
    }

    /// The parameters `theta` with a correction of the overturning moment
    /// (its scale factor, or the shift of the centre of gravity) at its
    /// neutral value. `None` if no such correction is fitted.
    fn with_neutral_moment_correction(&self, theta: &[f64]) -> Option<Vec<f64>> {
        let mut neutral = theta.to_vec();
        let mut found = false;
        for (p, t) in self.parameters.iter().zip(neutral.iter_mut()) {
            match p {
                Parameter::OverturningMomentScale => {
                    *t = 1.0;
                    found = true;
                }
                Parameter::CenterOfGravityShift => {
                    *t = 0.0;
                    found = true;
                }
                _ => {}
            }
        }
        found.then_some(neutral)
    }

    /// The refusal of a fit whose estimate `theta` has itself arrived at an
    /// end of the domain of the correction, if it has:
    ///
    /// - a scale factor at zero (not above 10⁻¹⁰);
    /// - a scale factor, or a shift in calibres, beyond any bound (10¹⁰);
    /// - a shift that has taken a value of the overturning moment table
    ///   of a shot to zero: to within 10⁻¹⁰ of the value, the same measure
    ///   as for a scale factor. The refusal is then that of a trial just
    ///   beyond that zero (farther from no shift by 10⁻⁶ of it), so that a
    ///   value which no shot flies is told from one that is flown
    ///   ([`Self::unflown_limit`]).
    fn end_refusal(&self, theta: &[f64]) -> Option<Error> {
        for (index, (p, &t)) in self.parameters.iter().zip(theta).enumerate() {
            let zero = match p {
                Parameter::LiftForceScale => End::LiftZero,
                _ => End::MomentZero,
            };
            match p {
                Parameter::LiftForceScale | Parameter::OverturningMomentScale => {
                    if t <= SCALE_FLOOR {
                        return self.refusal(index, zero);
                    }
                    if t >= CORRECTION_CEILING {
                        return self.refusal(index, End::Unbounded);
                    }
                }
                Parameter::CenterOfGravityShift => {
                    if libm::fabs(t) >= CORRECTION_CEILING {
                        return self.refusal(index, End::Unbounded);
                    }
                    if let Some(at) = self.shift_at_zero(t) {
                        let mut trial = theta.to_vec();
                        *trial.get_mut(index)? = at * (1.0 + 1e-6);
                        if let Some(mach) = self.unflown_limit(index, theta, &trial) {
                            return Some(Error::CorrectionLimitedByTable {
                                parameter: p.name(),
                                index,
                                mach,
                                interval: false,
                            });
                        }
                        return self.refusal(index, zero);
                    }
                }
                _ => {}
            }
        }
        None
    }

    /// The refusal of the correction, parameter `index`, for the end of
    /// its domain at which its estimate has arrived.
    fn refusal(&self, index: usize, end: End) -> Option<Error> {
        Some(Error::ParametersNotIdentifiable {
            parameter: self.parameters.get(index)?.name(),
            index,
            reason: match end {
                End::LiftZero => REASON_EDGE,
                End::MomentZero => REASON_MOMENT_ZERO,
                End::Unbounded => REASON_UNBOUNDED,
            },
        })
    }

    /// The outcome of a fit that has reached its iteration limit at the
    /// estimate `theta`. That a trial step was shortened at an edge of the
    /// domain on the way says nothing by itself (it is ordinary on the way
    /// to a good fit): only an estimate that is itself at an end of the
    /// domain is refused for that end. Otherwise the fit has not
    /// converged, and that is all.
    fn at_iteration_limit(&self, theta: &[f64], iterations: usize, chi2: f64) -> Error {
        self.end_refusal(theta).unwrap_or(Error::FitNotConverged {
            iterations,
            chi_squared: chi2,
        })
    }

    /// The shift at which a value of the overturning moment table of a
    /// shot is zero, if the shift `calibers` has taken that value to
    /// within [`SCALE_FLOOR`] of zero, relative to the value itself.
    fn shift_at_zero(&self, calibers: f64) -> Option<f64> {
        let Some(LiftMomentCorrection::CenterOfGravityShift { normal_force }) =
            &self.truing.correction
        else {
            return None;
        };
        for prepared in &self.prepared {
            let Some(moment) = prepared
                .configuration
                .shot
                .projectile()
                .spin()
                .and_then(|spin| spin.overturning_moment())
            else {
                continue;
            };
            let Ok(shifted) = shifted_overturning_moment(moment, normal_force, calibers) else {
                continue;
            };
            for (mach, new) in shifted.points() {
                let Ok(old) = moment.coefficient(mach) else {
                    continue;
                };
                if old != 0.0 && libm::fabs(new) <= SCALE_FLOOR * libm::fabs(old) {
                    // Linear in the shift: zero at calibers · C/(C − N).
                    return Some(calibers * old / (old - new));
                }
            }
        }
        None
    }

    /// Residuals and χ² at trial parameters, or why there are none.
    fn trial(&self, theta: &[f64]) -> Trial {
        if self.outside_correction_domain(theta) {
            return Trial::Shorten;
        }
        match self.predict(theta) {
            Ok(f) => {
                let (residuals, chi2) = self.residuals(&f);
                Trial::Evaluated(residuals, chi2)
            }
            // A model evaluated outside its domain is the trial step's
            // fault: shorten it.
            Err(e) if is_domain_error(&e) => Trial::Shorten,
            // So is a corrected table that cannot be built, and a
            // projectile that the correction makes unstable.
            Err(e)
                if self.truing.correction.is_some()
                    && (matches!(e, Error::CoefficientPerturbationInvalid { .. })
                        || self.unstable_by_correction(&e, theta)) =>
            {
                Trial::Shorten
            }
            Err(e) => Trial::Failed(e),
        }
    }

    /// Model predictions for every row, SI units, in order: the
    /// observations, then the crosswinds with a stated uncertainty.
    pub(super) fn predict(&self, theta: &[f64]) -> Result<Vec<f64>, Error> {
        self.predict_with(self.parameters, theta)
    }

    /// The predictions with `parameters` in place of the fitted ones.
    fn predict_with(&self, parameters: &[Parameter], theta: &[f64]) -> Result<Vec<f64>, Error> {
        let mut predictions = Vec::with_capacity(self.observed.len());
        let mut crosswinds: Vec<f64> = Vec::new();
        for (p, &t) in parameters.iter().zip(theta) {
            if matches!(p, Parameter::Crosswind { .. }) {
                crosswinds.push(t);
            }
        }
        for (c, prepared) in self.prepared.iter().enumerate() {
            let table = self.flight(parameters, theta, c, prepared, &prepared.distances)?;
            for (o, &i) in prepared
                .configuration
                .observations
                .iter()
                .zip(&prepared.index)
            {
                let point = table.get(i).ok_or(Error::InvalidParameter {
                    parameter: "observation distance",
                    value: o.distance.meters(),
                    expected: "a distance reached by the trajectory",
                })?;
                predictions.push(o.measurement.predicted(point));
            }
        }
        // The prediction of the observation "w = 0" is w itself.
        predictions.extend(crosswinds);
        Ok(predictions)
    }

    /// The trajectory of configuration `c` at `distances`, with the
    /// values `theta` of `parameters`.
    fn flight(
        &self,
        parameters: &[Parameter],
        theta: &[f64],
        c: usize,
        prepared: &Prepared<'c, 'a, D, A, W>,
        distances: &[Length],
    ) -> Result<Vec<TrajectoryPoint>, Error> {
        let mut velocity = None;
        let mut scale = 1.0;
        let mut corrections = Vec::new();
        let mut coefficient_scale = None;
        let mut shift = None;
        let mut offset = None;
        let mut crosswinds: Vec<(usize, f64)> = Vec::new();
        for (p, &t) in parameters.iter().zip(theta) {
            match p {
                Parameter::MuzzleVelocity => velocity = Some(t),
                Parameter::BallisticCoefficientScale => scale = t,
                Parameter::DragCorrection { mach } => corrections.push((*mach, t)),
                Parameter::LiftForceScale => {
                    coefficient_scale = Some((CoefficientKind::LiftForce, t));
                }
                Parameter::OverturningMomentScale => {
                    coefficient_scale = Some((CoefficientKind::OverturningMoment, t));
                }
                Parameter::CenterOfGravityShift => shift = Some(t),
                Parameter::WindageOffset => offset = Some(t),
                Parameter::Crosswind { configuration } => crosswinds.push((*configuration, t)),
            }
        }
        {
            let shot = prepared.configuration.shot;
            let mut variation = Variation::nominal(shot);
            if let Some(v) = velocity {
                let mv = if c == 0 {
                    v
                } else {
                    shot.muzzle_velocity().meters_per_second() + (v - self.reference_velocity)
                };
                variation.muzzle_velocity = Velocity::from_meters_per_second(mv);
            }
            variation.ballistic_coefficient_scale = scale;
            variation.drag_corrections.clone_from(&corrections);
            variation.integrator = Some(self.truing.integrator);
            if let Some((kind, factor)) = coefficient_scale {
                // One multiplication per node, as in the corrected table
                // of the result (`CoefficientTable::scaled`), so that the
                // two hold the same numbers.
                variation.coefficient_factors.push((kind, factor));
            }
            if let (
                Some(calibers),
                Some(LiftMomentCorrection::CenterOfGravityShift { normal_force }),
            ) = (shift, &self.truing.correction)
            {
                variation.overturning_moment_shift = Some((calibers, normal_force.clone()));
            }
            if let Some(angle) = offset {
                variation.windage = Angle::from_radians(shot.windage().radians() + angle);
            }
            if let Some((_, w)) = crosswinds
                .iter()
                .find(|(configuration, _)| *configuration == c)
            {
                variation.added_wind = Wind::new(
                    Velocity::from_meters_per_second(0.0),
                    Velocity::from_meters_per_second(0.0),
                    Velocity::from_meters_per_second(*w),
                );
            }
            shot.varied(&variation)?.trajectory(distances)
        }
    }

    /// Weighted residuals and χ².
    fn residuals(&self, predictions: &[f64]) -> (Vec<f64>, f64) {
        let r: Vec<f64> = self
            .observed
            .iter()
            .zip(predictions)
            .zip(&self.sigma)
            .map(|((y, f), s)| (y - f) / s)
            .collect();
        let chi2 = dot(&r, &r);
        (r, chi2)
    }

    /// The weighted Jacobian by central differences with relative step
    /// `step`, by columns. The rows of the crosswind observations are not
    /// differenced: the derivative of the prediction w with respect to its
    /// own parameter is exactly 1 and with respect to any other exactly 0.
    pub(super) fn jacobian(&self, theta: &[f64], step: f64) -> Result<Vec<Vec<f64>>, Error> {
        self.jacobian_with(self.parameters, theta, step)
    }

    /// The weighted Jacobian with `parameters` in place of the fitted
    /// ones.
    fn jacobian_with(
        &self,
        parameters: &[Parameter],
        theta: &[f64],
        step: f64,
    ) -> Result<Vec<Vec<f64>>, Error> {
        self.jacobian_at(parameters, theta, step)
            .map_err(|(e, _)| e)
    }

    /// As [`Self::jacobian_with`]; an error comes with the parameters of
    /// the difference step at which the model failed.
    fn jacobian_at(
        &self,
        parameters: &[Parameter],
        theta: &[f64],
        step: f64,
    ) -> Result<Vec<Vec<f64>>, (Error, Vec<f64>)> {
        let scales = Self::scales_of(parameters, theta);
        let mut columns: Vec<Vec<f64>> = Vec::with_capacity(theta.len());
        for (j, &s) in scales.iter().enumerate() {
            let h = step * s;
            let mut plus = theta.to_vec();
            let mut minus = theta.to_vec();
            let (Some(tp), Some(tm), Some(&t)) = (plus.get_mut(j), minus.get_mut(j), theta.get(j))
            else {
                continue;
            };
            *tp = t + h;
            *tm = t - h;
            let width = *tp - *tm;
            let fp = match self.predict_with(parameters, &plus) {
                Ok(f) => f,
                Err(e) => return Err((e, plus)),
            };
            let fm = match self.predict_with(parameters, &minus) {
                Ok(f) => f,
                Err(e) => return Err((e, minus)),
            };
            columns.push(
                fp.iter()
                    .zip(&fm)
                    .zip(&self.sigma)
                    .map(|((a, b), sigma)| (a - b) / width / sigma)
                    .collect(),
            );
        }
        let crosswind_parameters: Vec<usize> = parameters
            .iter()
            .enumerate()
            .filter(|(_, p)| matches!(p, Parameter::Crosswind { .. }))
            .map(|(j, _)| j)
            .collect();
        for (j, column) in columns.iter_mut().enumerate() {
            for (row, &own) in crosswind_parameters.iter().enumerate() {
                if let (Some(entry), Some(sigma)) = (
                    column.get_mut(self.measured + row),
                    self.sigma.get(self.measured + row),
                ) {
                    *entry = if own == j { 1.0 / sigma } else { 0.0 };
                }
            }
        }
        Ok(columns)
    }

    /// The Jacobian of an iteration at the estimate `theta`. A difference
    /// step about an estimate that the iteration has moved (`moved`) to
    /// the limit of gyroscopic stability leaves the domain of the model:
    /// such an error is the refusal of the correction, if the correction
    /// is its cause at the difference step that failed
    /// ([`Self::unstable_by_correction`] with the parameters of that step,
    /// not those of the estimate: a step of another parameter can be what
    /// leaves the domain). Any other error, and any error at the starting
    /// point (one of the shot as given), is returned as it is.
    fn jacobian_inside(&self, theta: &[f64], moved: bool) -> Result<Vec<Vec<f64>>, Error> {
        match self.jacobian_at(self.parameters, theta, DIFFERENCE_STEP) {
            Ok(columns) => Ok(columns),
            Err((e, at)) if moved && self.unstable_by_correction(&e, &at) => {
                Err(self.stability_refusal().unwrap_or(e))
            }
            Err((e, _)) => Err(e),
        }
    }

    /// Checks identifiability and decomposes the column-scaled Jacobian.
    fn linearize(&self, columns: Vec<Vec<f64>>) -> Result<Linearization, Error> {
        let mut norms = Vec::with_capacity(columns.len());
        let mut scaled = Vec::with_capacity(columns.len());
        for (j, column) in columns.into_iter().enumerate() {
            let norm = libm::sqrt(dot(&column, &column));
            if !(norm.is_finite() && norm > 0.0) {
                let parameter = self.parameters.get(j);
                let reason = if !norm.is_finite() {
                    REASON_NOT_FINITE
                } else if parameter.is_some_and(Parameter::is_lift_moment_correction) {
                    "it has no effect on any observation at the current estimate (the model of \
                     the shot does not read the table: the point-mass model has no yaw of \
                     repose and no spin drift; or no observation depends on it)"
                } else {
                    "it has no effect on any observation at the current estimate (for a \
                     drag correction, the flight never reaches the Mach numbers on either \
                     side of its knot)"
                };
                return Err(Error::ParametersNotIdentifiable {
                    parameter: parameter.map_or("fitted parameter", Parameter::name),
                    index: j,
                    reason,
                });
            }
            norms.push(norm);
            scaled.push(column.iter().map(|x| x / norm).collect());
        }
        let svd = SingularValueDecomposition::new(scaled)?;
        if svd.condition_number() > CONDITION_LIMIT {
            let weakest = svd.right.get(svd.smallest()).cloned().unwrap_or_default();
            let mut index = 0;
            let mut largest = -1.0;
            for (j, &v) in weakest.iter().enumerate() {
                if libm::fabs(v) > largest {
                    largest = libm::fabs(v);
                    index = j;
                }
            }
            return Err(Error::ParametersNotIdentifiable {
                parameter: self
                    .parameters
                    .get(index)
                    .map_or("fitted parameter", Parameter::name),
                index,
                reason: "the observations cannot separate its effect from that of the other \
                         fitted parameters (the condition number of the column-scaled Jacobian \
                         exceeds 1e6)",
            });
        }
        Ok(Linearization { norms, svd })
    }

    /// The standard errors √(diag (JᵀJ)⁻¹) = √(diag D⁻¹ V Σ⁻² Vᵀ D⁻¹) with the
    /// given observation uncertainties.
    fn standard_errors(linearization: &Linearization) -> Vec<f64> {
        let svd = &linearization.svd;
        linearization
            .norms
            .iter()
            .enumerate()
            .map(|(i, d)| {
                let sum: f64 = svd
                    .right
                    .iter()
                    .zip(&svd.values)
                    .map(|(v, sigma)| {
                        let vi = v.get(i).copied().unwrap_or(0.0);
                        vi * vi / (sigma * sigma)
                    })
                    .sum();
                libm::sqrt(sum) / d
            })
            .collect()
    }

    /// The damped step Δ for damping λ.
    fn step(linearization: &Linearization, residuals: &[f64], damping: f64) -> Vec<f64> {
        let p = linearization.norms.len();
        let mut z = vec![0.0; p];
        let svd = &linearization.svd;
        for ((b, v), &sigma) in svd.scaled_left.iter().zip(&svd.right).zip(&svd.values) {
            let denominator = sigma * sigma + damping;
            if denominator > 0.0 {
                let coefficient = dot(b, residuals) / denominator;
                for (zi, vi) in z.iter_mut().zip(v) {
                    *zi += coefficient * vi;
                }
            }
        }
        z.iter()
            .zip(&linearization.norms)
            .map(|(zi, d)| zi / d)
            .collect()
    }

    /// The refusal of a fit whose correction of the overturning moment
    /// makes the projectile gyroscopically unstable at a difference step
    /// about the estimate.
    ///
    /// At the limit of stability the drift of the model is still of its
    /// own sign. Observations that ask for a drift of the other sign end
    /// there too (they ask for an ever larger moment coefficient), and
    /// are told apart from a drift that is merely smaller by the factor
    /// on the drift that they ask for to first order
    /// ([`Self::requested_drift_factor`]).
    fn stability_refusal(&self) -> Option<Error> {
        let index = self
            .parameters
            .iter()
            .position(Parameter::is_lift_moment_correction)?;
        let reason = match self.requested_drift_factor(index) {
            Some(factor) if factor <= 0.0 => REASON_SIGN,
            _ => REASON_STABILITY,
        };
        Some(Error::ParametersNotIdentifiable {
            parameter: self.parameters.get(index)?.name(),
            index,
            reason,
        })
    }

    /// The Mach number of the value of the overturning moment table that
    /// stops the shift of the centre of gravity (parameter `index`) on its
    /// way from the estimate `theta` to the trial step `trial`, if the
    /// trial left the domain of the correction only at Mach numbers that
    /// the shots do not fly.
    ///
    /// The Mach numbers flown by a configuration are taken as the interval
    /// spanned by the Mach numbers of its trajectory at the muzzle and at
    /// the observation distances, with the parameters of the estimate (not
    /// those of the trial, whose table is outside the domain). A Mach
    /// number that the projectile has only between two of those points
    /// and that lies outside the interval they span (past the apex of a
    /// high-angle shot) is not counted. The table shifted by
    /// the trial keeps the sign of the table over that interval if it
    /// does at the two ends of the interval and at every node inside it
    /// (between nodes neither interpolation passes beyond the values at
    /// the nodes). If it does for every configuration, the trial would
    /// have been a projectile of the same kind over the whole of every
    /// flight, and was refused for values of the table outside the Mach
    /// numbers of its shots; the one named is the first to reach zero ([`shift_limit`]).
    ///
    /// `None` for another correction, for a trial inside the domain, when
    /// the shifted table reaches zero or changes sign at a Mach number
    /// flown (the observations then ask for a moment coefficient of zero
    /// in the flight itself, a drift without bound), and when a flight
    /// cannot be computed.
    fn unflown_limit(&self, index: usize, theta: &[f64], trial: &[f64]) -> Option<f64> {
        let Some(LiftMomentCorrection::CenterOfGravityShift { normal_force }) =
            &self.truing.correction
        else {
            return None;
        };
        if !matches!(
            self.parameters.get(index),
            Some(Parameter::CenterOfGravityShift)
        ) {
            return None;
        }
        let (from, to) = (*theta.get(index)?, *trial.get(index)?);
        // The nearest limit among the tables of the configurations.
        let mut nearest: Option<(f64, f64)> = None;
        for (c, prepared) in self.prepared.iter().enumerate() {
            let Some(moment) = prepared
                .configuration
                .shot
                .projectile()
                .spin()
                .and_then(|spin| spin.overturning_moment())
            else {
                continue;
            };
            let Some((mach, distance)) = shift_limit(moment, normal_force, from, to).ok()? else {
                continue;
            };
            if nearest.is_none_or(|(_, least)| distance < least) {
                nearest = Some((mach, distance));
            }
            // The muzzle, then the observation distances (sorted, distinct).
            let mut distances = Vec::with_capacity(prepared.distances.len() + 1);
            if prepared.distances.first().is_none_or(|d| d.meters() > 0.0) {
                distances.push(Length::from_meters(0.0));
            }
            distances.extend_from_slice(&prepared.distances);
            let flight = self
                .flight(self.parameters, theta, c, prepared, &distances)
                .ok()?;
            let lowest = flight.iter().map(|p| p.mach).fold(f64::INFINITY, f64::min);
            let highest = flight
                .iter()
                .map(|p| p.mach)
                .fold(f64::NEG_INFINITY, f64::max);
            let shifted = shifted_overturning_moment(moment, normal_force, to).ok()?;
            let inside = shifted
                .points()
                .map(|(mach, _)| mach)
                .filter(|mach| *mach > lowest && *mach < highest);
            for mach in [lowest, highest].into_iter().chain(inside) {
                let old = moment.coefficient(mach).ok()?;
                let new = shifted.coefficient(mach).ok()?;
                let same_sign = (old > 0.0 && new > 0.0) || (old < 0.0 && new < 0.0);
                if !same_sign {
                    return None;
                }
            }
        }
        nearest.map(|(mach, _)| mach)
    }

    /// The refusal of a shift of the centre of gravity whose confidence
    /// interval reaches a zero of the shifted table only at Mach numbers
    /// that the shots do not fly: each end of the interval that is outside
    /// the domain of the correction is, from the estimate, stopped by a
    /// value that is not flown ([`Self::unflown_limit`]). The Mach number
    /// is that of the lower end if it is outside, else of the upper.
    /// `None` if an end outside the domain reaches a zero where a shot
    /// flies: the interval then says that the observations do not
    /// determine the correction.
    fn interval_limited_by_table(
        &self,
        index: usize,
        values: &[Estimate<f64>],
        estimate: &Estimate<f64>,
    ) -> Option<Error> {
        let theta: Vec<f64> = values.iter().map(|e| e.value).collect();
        let mut limit = None;
        for end in [estimate.lower, estimate.upper] {
            let mut trial = theta.clone();
            *trial.get_mut(index)? = end;
            if !self.outside_correction_domain(&trial) {
                continue;
            }
            let mach = self.unflown_limit(index, &theta, &trial)?;
            limit = limit.or(Some(mach));
        }
        Some(Error::CorrectionLimitedByTable {
            parameter: self.parameters.get(index)?.name(),
            index,
            mach: limit?,
            interval: true,
        })
    }

    /// The factor on the lift force table that the observations ask for,
    /// by one undamped Gauss–Newton step from the starting point of the
    /// fit with that factor in the place of the correction (parameter
    /// `index`) and the other parameters as they are fitted. The windage
    /// is linear in this factor to the order of h_L² (see
    /// [`crate::truing`]), so one step gives it to that order. `None` if
    /// the step cannot be formed (no lift force table, or a factor that
    /// the observations cannot separate from the other parameters).
    fn requested_drift_factor(&self, index: usize) -> Option<f64> {
        let mut parameters = self.parameters.to_vec();
        *parameters.get_mut(index)? = Parameter::LiftForceScale;
        let mut theta = self.start();
        *theta.get_mut(index)? = 1.0;
        let (residuals, _) = self.residuals(&self.predict_with(&parameters, &theta).ok()?);
        let columns = self
            .jacobian_with(&parameters, &theta, DIFFERENCE_STEP)
            .ok()?;
        let linearization = self.linearize(columns).ok()?;
        let step = Self::step(&linearization, &residuals, 0.0);
        let factor = 1.0 + step.get(index)?;
        factor.is_finite().then_some(factor)
    }

    /// The linearisation at the starting point, for
    /// [`Truing::expected_precision`].
    pub(super) fn expected_precision(&self) -> Result<ExpectedPrecision, Error> {
        let theta = self.start();
        let linearization = self.linearize(self.jacobian(&theta, DIFFERENCE_STEP)?)?;
        let (standard_errors, correlation) = errors_and_correlation(&linearization.covariance(1.0));
        Ok(ExpectedPrecision {
            parameters: self.parameters.to_vec(),
            standard_errors,
            correlation,
            condition_number: linearization.svd.condition_number(),
        })
    }

    pub(super) fn solve(&self) -> Result<TruingResult, Error> {
        let mut theta = self.start();
        let (mut residuals, mut chi2) = self.residuals(&self.predict(&theta)?);
        let mut damping = INITIAL_DAMPING;
        let mut iterations = 0;
        let mut converged = false;
        while iterations < self.truing.max_iterations {
            iterations += 1;
            // A correction that the iteration has moved to an end of its
            // domain: shortened there until a scale factor or a value of
            // the shifted table is at zero, or grown beyond any bound.
            if iterations > 1 {
                if let Some(refusal) = self.end_refusal(&theta) {
                    return Err(refusal);
                }
            }
            let columns = self.jacobian_inside(&theta, iterations > 1)?;
            let linearization = self.linearize(columns)?;
            let scales = self.scales(&theta);
            // Convergence: the undamped Gauss–Newton step is negligible. It
            // is then taken (if it does not raise χ²) as the last step.
            let gauss_newton = Self::step(&linearization, &residuals, 0.0);
            // Under RelativeOnly the σ are relative weights of arbitrary
            // scale: the standard errors are those scaled by the current
            // s = √(χ²/(n − p)) (zero for an exact fit, when the 10⁻¹⁰ s_j
            // bound applies alone).
            let scale = match self.truing.uncertainty {
                ObservationUncertainty::RelativeOnly => {
                    let dof = self.observed.len().saturating_sub(theta.len()).max(1);
                    libm::sqrt(chi2 / dof as f64)
                }
                _ => 1.0,
            };
            let errors: Vec<f64> = Self::standard_errors(&linearization)
                .iter()
                .map(|e| e * scale)
                .collect();
            if gauss_newton
                .iter()
                .zip(&scales)
                .zip(&errors)
                .all(|((d, s), e)| {
                    libm::fabs(*d) <= libm::fmax(STEP_TOLERANCE * s, STATISTICAL_TOLERANCE * e)
                })
            {
                let trial: Vec<f64> = theta
                    .iter()
                    .zip(&gauss_newton)
                    .map(|(t, d)| t + d)
                    .collect();
                if let Trial::Evaluated(trial_residuals, trial_chi2) = self.trial(&trial) {
                    if trial_chi2 <= chi2 {
                        theta = trial;
                        residuals = trial_residuals;
                        chi2 = trial_chi2;
                    }
                }
                converged = true;
                break;
            }
            let mut accepted = false;
            let mut last_error = None;
            for _ in 0..DAMPING_INCREASES {
                let delta = Self::step(&linearization, &residuals, damping);
                let trial: Vec<f64> = theta.iter().zip(&delta).map(|(t, d)| t + d).collect();
                match self.trial(&trial) {
                    Trial::Evaluated(trial_residuals, trial_chi2) if trial_chi2 <= chi2 => {
                        theta = trial;
                        residuals = trial_residuals;
                        chi2 = trial_chi2;
                        damping /= 10.0;
                        accepted = true;
                        break;
                    }
                    Trial::Evaluated(..) | Trial::Shorten => damping *= 10.0,
                    Trial::Failed(e) => {
                        // Kept to be reported if no step succeeds.
                        last_error = Some(e);
                        damping *= 10.0;
                    }
                }
            }
            if !accepted {
                // No step could be taken. That says nothing about why:
                // the error of the last trial that failed, or that the
                // fit has not converged.
                return Err(last_error.unwrap_or(Error::FitNotConverged {
                    iterations,
                    chi_squared: chi2,
                }));
            }
        }
        if !converged {
            return Err(self.at_iteration_limit(&theta, iterations, chi2));
        }
        self.report(&theta, &residuals, chi2, iterations)
    }

    /// Refuses a correction whose confidence interval, applied to its
    /// table, reaches a node value of zero: a scale factor whose lower end
    /// is not positive, or a shift for which C_Mα + Δ C_Nα at the two ends
    /// of the interval does not have one sign at some node of the corrected
    /// table of a configuration.
    fn check_correction_interval(&self, values: &[Estimate<f64>]) -> Result<(), Error> {
        let Some(index) = self
            .parameters
            .iter()
            .position(Parameter::is_lift_moment_correction)
        else {
            return Ok(());
        };
        let (Some(parameter), Some(estimate)) = (self.parameters.get(index), values.get(index))
        else {
            return Ok(());
        };
        let refusal = Error::ParametersNotIdentifiable {
            parameter: parameter.name(),
            index,
            reason: REASON_INTERVAL,
        };
        // (A comparison with a NaN end is false: refused.)
        let one_sign = |a: f64, b: f64| (a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0);
        match (parameter, &self.truing.correction) {
            (Parameter::LiftForceScale | Parameter::OverturningMomentScale, _) => {
                if estimate.lower <= 0.0 || estimate.lower.is_nan() {
                    return Err(refusal);
                }
            }
            (
                Parameter::CenterOfGravityShift,
                Some(LiftMomentCorrection::CenterOfGravityShift { normal_force }),
            ) => {
                for prepared in &self.prepared {
                    let Some(moment) = prepared
                        .configuration
                        .shot
                        .projectile()
                        .spin()
                        .and_then(|spin| spin.overturning_moment())
                    else {
                        continue;
                    };
                    let low = shifted_overturning_moment(moment, normal_force, estimate.lower)?;
                    let high = shifted_overturning_moment(moment, normal_force, estimate.upper)?;
                    for ((_, a), (_, b)) in low.points().zip(high.points()) {
                        // A node that is zero whatever the shift (C_Mα and
                        // C_Nα both zero there) does not change sign.
                        if !(one_sign(a, b) || (a == 0.0 && b == 0.0)) {
                            return Err(self
                                .interval_limited_by_table(index, values, estimate)
                                .unwrap_or(refusal));
                        }
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    pub(super) fn report(
        &self,
        theta: &[f64],
        residuals: &[f64],
        chi2: f64,
        iterations: usize,
    ) -> Result<TruingResult, Error> {
        if self.truing.uncertainty == ObservationUncertainty::RelativeOnly && chi2 <= 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "estimated uncertainty scale",
                value: 0.0,
                expected: "a positive scale: with relative uncertainties only, the \
                           residuals must not all be zero (use known uncertainties for \
                           exact data)",
            });
        }
        let linearization = self.linearize(self.jacobian(theta, DIFFERENCE_STEP)?)?;
        let p = theta.len();
        let n = self.observed.len();
        let dof = n - p;
        let (scale2, quantile) = match self.truing.uncertainty {
            ObservationUncertainty::Known => (
                1.0,
                normal_quantile(0.5 + 0.5 * self.truing.confidence_level)?,
            ),
            ObservationUncertainty::RelativeOnly => (
                chi2 / dof as f64,
                student_t_quantile(0.5 + 0.5 * self.truing.confidence_level, dof as f64)?,
            ),
        };
        let svd = &linearization.svd;
        let (standard_errors, correlation) =
            errors_and_correlation(&linearization.covariance(scale2));
        let values: Vec<Estimate<f64>> = theta
            .iter()
            .zip(&standard_errors)
            .map(|(&value, &se)| Estimate {
                value,
                standard_error: se,
                lower: value - quantile * se,
                upper: value + quantile * se,
            })
            .collect();
        self.check_correction_interval(&values)?;
        let mut by_configuration = Vec::with_capacity(self.prepared.len());
        let mut rest = residuals;
        for prepared in &self.prepared {
            let (head, tail) = rest
                .split_at_checked(prepared.configuration.observations.len())
                .unwrap_or((rest, &[]));
            by_configuration.push(head.to_vec());
            rest = tail;
        }
        Ok(TruingResult {
            parameters: self.parameters.to_vec(),
            values,
            correlation,
            chi_squared: chi2,
            degrees_of_freedom: dof,
            uncertainty_scale: libm::sqrt(scale2),
            confidence_level: self.truing.confidence_level,
            condition_number: svd.condition_number(),
            residuals: by_configuration,
            iterations,
            prior_residuals: rest.to_vec(),
            correction: self
                .parameters
                .iter()
                .any(Parameter::is_lift_moment_correction)
                .then(|| self.truing.correction.clone())
                .flatten(),
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

    use super::*;
    use crate::atmosphere::StandardAtmosphere;
    use crate::drag::ConstantDrag;
    use crate::stability::{CoefficientTable, SpinProperties, Twist};
    use crate::trajectory::{Model, Projectile, YawOfRepose};
    use crate::truing::Observation;
    use crate::units::{Mass, MomentOfInertia};

    fn constant(value: f64) -> CoefficientTable {
        CoefficientTable::new(&[(0.0, value), (5.0, value)]).unwrap()
    }

    /// A .308-like bullet with constant coefficients (illustrative values,
    /// not from a source: only the fit's arithmetic is under test).
    fn spin() -> SpinProperties {
        SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_pound_square_inches(0.000_247),
            MomentOfInertia::from_pound_square_inches(0.001_838),
            Twist::right_hand(Length::from_inches(12.0)).unwrap(),
        )
        .unwrap()
        .with_spin_damping(constant(-0.012))
        .with_lift_force(constant(2.0))
        .with_overturning_moment(constant(3.0))
        .with_magnus_force(constant(-0.3))
        .with_magnus_moment(constant(-0.5))
    }

    fn shot(spin: SpinProperties) -> Shot<ConstantDrag, StandardAtmosphere> {
        shot_at(spin, 800.0)
    }

    fn shot_at(
        spin: SpinProperties,
        muzzle_velocity: f64,
    ) -> Shot<ConstantDrag, StandardAtmosphere> {
        Shot::new(
            Projectile::from_mass_and_diameter(
                ConstantDrag::new(0.3).unwrap(),
                Mass::from_grains(168.0),
                Length::from_inches(0.308),
                1.0,
            )
            .unwrap()
            .with_spin(spin),
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(muzzle_velocity),
        )
        .with_elevation(Angle::from_milliradians(4.0))
        .with_model(Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        })
    }

    fn windage(distance: f64, value: f64) -> Observation {
        Observation::windage(
            Length::from_meters(distance),
            Length::from_meters(value),
            Length::from_meters(1e-3),
        )
    }

    fn carriers() -> [LiftMomentCorrection; 3] {
        [
            LiftMomentCorrection::LiftForceScale,
            LiftMomentCorrection::OverturningMomentScale,
            LiftMomentCorrection::CenterOfGravityShift {
                normal_force: constant(2.5),
            },
        ]
    }

    /// A trial step outside the domain of the correction is shortened
    /// without a trajectory being computed for it: a scale factor of zero
    /// or below (which would give a table of the other sign and a drift of
    /// the other sign, a different projectile), and a shift that takes the
    /// overturning moment to zero or through it (3 + 2.5 Δ ≤ 0 here). A
    /// trial inside the domain is evaluated.
    #[test]
    fn a_trial_outside_the_domain_of_the_correction_is_shortened() {
        let shot = shot(spin());
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        let configurations = [Configuration::new(&shot, &observations)];
        let outside = [
            [0.0, -1e-300, -1.0, f64::NAN],
            [0.0, -1e-300, -1.0, f64::NAN],
            [-1.2, -1.3, -50.0, f64::NAN],
        ];
        let inside = [[1e-6, 1.0, 1.4], [0.7, 1.0, 1.4], [-1.19, 0.0, 0.5]];
        for ((correction, outside), inside) in carriers().into_iter().zip(outside).zip(inside) {
            let truing = Truing::new()
                .with_lift_moment_correction(correction)
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            for value in outside {
                assert!(
                    matches!(problem.trial(&[value]), Trial::Shorten),
                    "{:?} at {value}",
                    parameters[0]
                );
            }
            for value in inside {
                assert!(
                    matches!(problem.trial(&[value]), Trial::Evaluated(..)),
                    "{:?} at {value}",
                    parameters[0]
                );
            }
        }
    }

    /// A trial shift of the centre of gravity that leaves the domain of
    /// the correction is stopped by a value that is not flown only if the
    /// shifted table keeps its sign over the Mach numbers of the flight.
    /// The flight here is from Mach 800/340.3 = 2.35 down (speed of sound
    /// of the standard atmosphere at sea level) and stays supersonic over
    /// 400 m, so above Mach 1.2. With C_Nα = 2.5:
    ///
    /// - C_Mα = 3 up to Mach 4 and 0.2 at Mach 5: the value at Mach 5 is
    ///   zero at Δ = −0.08; a trial of −0.2 leaves 2.5 over the flight, so
    ///   the limit is the value at Mach 5; a trial of −0.05 is inside the
    ///   domain; a trial of −1.3 takes the flight through zero too;
    /// - constant C_Mα = 3 (nodes at Mach 0 and 5, neither flown): a trial
    ///   of −1.3 takes the whole table through zero, the flight with it;
    /// - C_Mα = 3 with 0.2 at Mach 2, which is flown: a trial of −0.2 is
    ///   stopped in the flight.
    ///
    /// A scale factor has no such limit.
    #[test]
    fn a_shift_is_limited_by_an_unflown_value_only_if_the_flight_keeps_its_sign() {
        let table = |points: &[(f64, f64)]| CoefficientTable::new(points).unwrap();
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        let limit = |moment: CoefficientTable, correction: usize, from: f64, to: f64| {
            let shot = shot(spin().with_overturning_moment(moment));
            let configurations = [Configuration::new(&shot, &observations)];
            let truing = Truing::new()
                .with_lift_moment_correction(carriers()[correction].clone())
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            problem.unflown_limit(0, &[from], &[to])
        };
        let far = table(&[(0.0, 3.0), (4.0, 3.0), (5.0, 0.2)]);
        assert_eq!(limit(far.clone(), 2, 0.0, -0.2), Some(5.0));
        assert_eq!(limit(far.clone(), 2, -0.07, -0.2), Some(5.0));
        assert_eq!(limit(far.clone(), 2, 0.0, -0.05), None);
        assert_eq!(limit(far.clone(), 2, 0.0, -1.3), None);
        assert_eq!(limit(far.clone(), 2, 0.0, f64::NAN), None);
        assert_eq!(limit(constant(3.0), 2, 0.0, -1.3), None);
        assert_eq!(limit(constant(3.0), 2, -1.19, -1.3), None);
        let flown = table(&[(0.0, 3.0), (1.9, 3.0), (2.0, 0.2), (2.1, 3.0), (5.0, 3.0)]);
        // (Its flight can be computed: the answer is not for want of one.)
        assert!(
            shot(spin().with_overturning_moment(flown.clone()))
                .trajectory(&[Length::from_meters(0.0), Length::from_meters(400.0)])
                .is_ok_and(|points| points.iter().all(|p| p.mach > 1.2 && p.mach < 2.36))
        );
        assert_eq!(limit(flown, 2, 0.0, -0.2), None);
        for scale in [0, 1] {
            assert_eq!(limit(far.clone(), scale, 1.0, -0.2), None);
        }
    }

    /// The largest of two values between which `stable` changes from true
    /// (at `low`) to false (at `high`), to 10⁻¹² of their difference.
    fn last_stable(mut low: f64, mut high: f64, stable: impl Fn(f64) -> bool) -> f64 {
        assert!(stable(low) && !stable(high));
        let width = high - low;
        while high - low > 1e-12 * width {
            let middle = 0.5 * (low + high);
            if stable(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        low
    }

    /// A difference step of the Jacobian that leaves the domain of the
    /// model is put down to the correction only if the correction is its
    /// cause at that step. The moment coefficient is 3 up to Mach 2.36 and
    /// rises to 7 at Mach 2.5, so the projectile is unstable above some
    /// muzzle velocity (found here from the trajectory itself, by
    /// bisection), and at 800 m/s above some factor on the moment (found
    /// the same way). The fitted parameters are the muzzle velocity and
    /// that factor.
    ///
    /// - An estimate 4 mm/s below the limiting velocity, with the factor
    ///   1: the step of the muzzle velocity (8 mm/s) crosses the limit.
    ///   The correction is neutral there, so the error is that of the
    ///   trajectory, although the estimate itself is stable without the
    ///   correction.
    /// - An estimate at 800 m/s with a factor 4 × 10⁻⁶ below its limit:
    ///   the steps of the velocity stay stable (below Mach 2.36 the
    ///   stability factor does not depend on the velocity) and the step
    ///   of the factor (10⁻⁵) crosses. The refusal is the correction's
    ///   (the observed windages here are zero, which ask for no drift,
    ///   so of the two reasons at the limit of stability it is that one).
    /// - At the starting point either error is returned as it is.
    #[test]
    fn a_failed_difference_step_is_judged_where_it_failed() {
        let moment = CoefficientTable::new(&[(0.0, 3.0), (2.36, 3.0), (2.5, 7.0)]).unwrap();
        let stable = |velocity: f64, factor: f64| {
            let table = moment
                .scaled(CoefficientKind::OverturningMoment, factor)
                .unwrap();
            let result = shot_at(spin().with_overturning_moment(table), velocity)
                .trajectory(&[Length::from_meters(400.0)]);
            assert!(matches!(
                result,
                Ok(_) | Err(Error::GyroscopicallyUnstable { .. })
            ));
            result.is_ok()
        };
        let velocity = last_stable(800.0, 840.0, |v| stable(v, 1.0));
        let factor = last_stable(1.0, 2.0, |k| stable(800.0, k));
        assert!(velocity > 805.0 && factor > 1.2);
        let shot = shot_at(spin().with_overturning_moment(moment.clone()), 800.0);
        let observations = [
            windage(200.0, 0.0),
            windage(400.0, 0.0),
            Observation::height(
                Length::from_meters(200.0),
                Length::from_meters(0.0),
                Length::from_meters(1e-3),
            ),
            Observation::height(
                Length::from_meters(400.0),
                Length::from_meters(0.0),
                Length::from_meters(1e-3),
            ),
        ];
        let configurations = [Configuration::new(&shot, &observations)];
        let truing = Truing::new()
            .with_muzzle_velocity(true)
            .with_lift_moment_correction(LiftMomentCorrection::OverturningMomentScale)
            .with_earth_rotation_required(false);
        let parameters = truing.parameters();
        assert_eq!(
            parameters,
            [Parameter::MuzzleVelocity, Parameter::OverturningMomentScale]
        );
        let problem = Problem::new(&truing, &parameters, &configurations).unwrap();

        let by_velocity = [velocity - 4e-3, 1.0];
        assert!(problem.predict(&by_velocity).is_ok());
        for moved in [true, false] {
            assert!(matches!(
                problem.jacobian_inside(&by_velocity, moved),
                Err(Error::GyroscopicallyUnstable { .. })
            ));
        }
        let by_factor = [800.0, factor - 4e-6];
        assert!(problem.predict(&by_factor).is_ok());
        let refusal = problem.jacobian_inside(&by_factor, true).unwrap_err();
        assert!(
            matches!(
                refusal,
                Error::ParametersNotIdentifiable {
                    parameter: "overturning moment scale",
                    index: 1,
                    reason: REASON_SIGN,
                }
            ),
            "{refusal:?}"
        );
        assert!(matches!(
            problem.jacobian_inside(&by_factor, false),
            Err(Error::GyroscopicallyUnstable { .. })
        ));
    }

    /// The first value of the table to reach zero, by hand. With
    /// C_Nα = 2.5 the value C at a node becomes N = C + 2.5 Δ:
    ///
    /// - 0.1 at Mach 4 and 0.2 at Mach 5, trial Δ = −0.2: the values are
    ///   −0.4 and −0.3, both through zero; the first is zero at
    ///   −0.2 × 0.1/(0.1 + 0.4) = −0.04 and the second at
    ///   −0.2 × 0.2/(0.2 + 0.3) = −0.08. From Δ = 0 the nearest is the
    ///   value at Mach 4, at 0.04; from Δ = −0.01, at 0.03;
    /// - the same table without the value at Mach 4: Mach 5, at 0.08;
    /// - a trial Δ = −0.03 changes no sign: no limit;
    /// - 3 everywhere but −0.1 at Mach 1 (a table of both signs), trial
    ///   Δ = +0.1: that value becomes 0.15, zero at
    ///   0.1 × (−0.1)/(−0.1 − 0.15) = 0.04.
    #[test]
    fn the_limit_of_a_shift_is_the_first_value_to_reach_zero() {
        let table = |points: &[(f64, f64)]| CoefficientTable::new(points).unwrap();
        let force = constant(2.5);
        let close = |limit: Option<(f64, f64)>, mach: f64, distance: f64| {
            let (m, d) = limit.unwrap();
            assert_eq!(m, mach);
            assert!((d - distance).abs() < 1e-15, "{d} against {distance}");
        };
        let two = table(&[(0.0, 3.0), (3.0, 3.0), (4.0, 0.1), (4.5, 3.0), (5.0, 0.2)]);
        close(shift_limit(&two, &force, 0.0, -0.2).unwrap(), 4.0, 0.04);
        close(shift_limit(&two, &force, -0.01, -0.2).unwrap(), 4.0, 0.03);
        let one = table(&[(0.0, 3.0), (3.0, 3.0), (4.5, 3.0), (5.0, 0.2)]);
        close(shift_limit(&one, &force, 0.0, -0.2).unwrap(), 5.0, 0.08);
        // The nearest, whatever the order of the nodes.
        let reversed = table(&[(0.0, 3.0), (3.0, 3.0), (4.0, 0.2), (4.5, 3.0), (5.0, 0.1)]);
        close(
            shift_limit(&reversed, &force, 0.0, -0.2).unwrap(),
            5.0,
            0.04,
        );
        assert_eq!(shift_limit(&two, &force, 0.0, -0.03).unwrap(), None);
        assert_eq!(shift_limit(&two, &force, 0.0, f64::NAN).unwrap(), None);
        let signs = table(&[(0.0, 3.0), (0.9, 3.0), (1.0, -0.1), (1.1, 3.0), (5.0, 3.0)]);
        close(shift_limit(&signs, &force, 0.0, 0.1).unwrap(), 1.0, 0.04);
    }

    /// The Mach numbers flown reach from the muzzle on, and the limit is
    /// the nearest among the tables of all configurations.
    ///
    /// - Observations at 300 m and 400 m only, and a value of 0.2 at Mach
    ///   2.2, which the shot has between the muzzle and 300 m (checked
    ///   here on the trajectory): it is flown, and a trial that takes it
    ///   through zero is not limited by an unflown value.
    /// - Two shots with different tables, one stopped at Mach 5 at
    ///   Δ = −0.08 and one at Mach 4 at Δ = −0.04: the limit is Mach 4, in
    ///   either order of the configurations.
    /// - A value of 0.2 at Mach 2.8: a shot at 800 m/s (below Mach 2.36)
    ///   does not fly it and is limited there; with a second shot at
    ///   1000 m/s, which has Mach 2.8 between its muzzle and 400 m
    ///   (checked here), the value is flown, in either order.
    #[test]
    fn the_flight_starts_at_the_muzzle_and_every_configuration_counts() {
        let table = |points: &[(f64, f64)]| CoefficientTable::new(points).unwrap();
        let limit = |shots: &[&Shot<ConstantDrag, StandardAtmosphere>], distances: &[f64]| {
            let observations: Vec<Observation> =
                distances.iter().map(|&x| windage(x, 0.0)).collect();
            let configurations: Vec<_> = shots
                .iter()
                .map(|shot| Configuration::new(*shot, &observations))
                .collect();
            let truing = Truing::new()
                .with_lift_moment_correction(carriers()[2].clone())
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            problem.unflown_limit(0, &[0.0], &[-0.2])
        };
        let mach_at = |shot: &Shot<ConstantDrag, StandardAtmosphere>, distance: f64| {
            shot.trajectory(&[Length::from_meters(distance)]).unwrap()[0].mach
        };

        let early = shot(spin().with_overturning_moment(table(&[
            (0.0, 3.0),
            (2.15, 3.0),
            (2.2, 0.2),
            (2.25, 3.0),
            (5.0, 3.0),
        ])));
        assert!(mach_at(&early, 0.0) > 2.2 && mach_at(&early, 300.0) < 2.2);
        assert_eq!(limit(&[&early], &[300.0, 400.0]), None);

        let at_five =
            shot(spin().with_overturning_moment(table(&[(0.0, 3.0), (4.0, 3.0), (5.0, 0.2)])));
        let at_four = shot(spin().with_overturning_moment(table(&[
            (0.0, 3.0),
            (3.0, 3.0),
            (4.0, 0.1),
            (5.0, 3.0),
        ])));
        assert_eq!(limit(&[&at_five], &[200.0, 400.0]), Some(5.0));
        assert_eq!(limit(&[&at_five, &at_four], &[200.0, 400.0]), Some(4.0));
        assert_eq!(limit(&[&at_four, &at_five], &[200.0, 400.0]), Some(4.0));

        let node = spin().with_overturning_moment(table(&[
            (0.0, 3.0),
            (2.5, 3.0),
            (2.8, 0.2),
            (3.0, 3.0),
            (5.0, 3.0),
        ]));
        let slow = shot_at(node.clone(), 800.0);
        let fast = shot_at(node, 1000.0);
        assert!(mach_at(&slow, 0.0) < 2.8);
        assert!(mach_at(&fast, 0.0) > 2.8 && mach_at(&fast, 400.0) < 2.8);
        assert_eq!(limit(&[&slow], &[200.0, 400.0]), Some(2.8));
        assert_eq!(limit(&[&slow, &fast], &[200.0, 400.0]), None);
        assert_eq!(limit(&[&fast, &slow], &[200.0, 400.0]), None);
    }

    /// The problem of a shift of the centre of gravity (C_Nα = 2.5) for a
    /// shot at 800 m/s with the overturning moment table `points`,
    /// observed at 200 m and 400 m.
    fn with_shift<R>(
        points: &[(f64, f64)],
        run: impl Fn(&Problem<'_, '_, '_, ConstantDrag, StandardAtmosphere, Wind>) -> R,
    ) -> R {
        let shot = shot(spin().with_overturning_moment(CoefficientTable::new(points).unwrap()));
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        let configurations = [Configuration::new(&shot, &observations)];
        let truing = Truing::new()
            .with_lift_moment_correction(carriers()[2].clone())
            .with_earth_rotation_required(false);
        let parameters = truing.parameters();
        let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
        run(&problem)
    }

    /// A confidence interval of a shift is refused for the table only if
    /// every end that is outside the domain is stopped by a value that is
    /// not flown; the Mach number is that of the lower end if it is
    /// outside, else of the upper. With C_Nα = 2.5, and a flight between
    /// Mach 2.36 and Mach 1.2:
    ///
    /// - 0.2 at Mach 2 (flown, zero at Δ = −0.08) and −0.1 at Mach 4 (not
    ///   flown, zero at Δ = +0.04). An interval [−0.03, 0.05] reaches the
    ///   value at Mach 4 only: limited there. An interval [−0.1, 0.05]
    ///   reaches the flown value too: not a limit of the table (the
    ///   observations do not determine the shift). An interval
    ///   [−0.1, 0.03] reaches the flown value only: the same.
    /// - 0.2 at Mach 5 (zero at −0.08) and −0.1 at Mach 4 (zero at +0.04),
    ///   neither flown. [−0.1, 0.05] reaches both: the lower end's, Mach
    ///   5. [−0.03, 0.05]: Mach 4. [−0.1, 0.03]: Mach 5. [−0.03, 0.03]
    ///   is inside the domain: no refusal of this kind.
    #[test]
    fn an_interval_is_limited_by_the_table_only_at_values_that_are_not_flown() {
        let limited = |points: &[(f64, f64)], lower: f64, upper: f64| {
            with_shift(points, |problem| {
                let estimate = Estimate {
                    value: 0.0,
                    standard_error: 0.02,
                    lower,
                    upper,
                };
                match problem.interval_limited_by_table(0, &[estimate], &estimate) {
                    Some(Error::CorrectionLimitedByTable {
                        parameter: "centre of gravity shift",
                        index: 0,
                        mach,
                        interval: true,
                    }) => Some(mach),
                    None => None,
                    other => panic!("{other:?}"),
                }
            })
        };
        let mixed = [
            (0.0, 3.0),
            (1.9, 3.0),
            (2.0, 0.2),
            (2.1, 3.0),
            (3.5, 3.0),
            (4.0, -0.1),
            (4.5, 3.0),
            (5.0, 3.0),
        ];
        assert_eq!(limited(&mixed, -0.03, 0.05), Some(4.0));
        assert_eq!(limited(&mixed, -0.1, 0.05), None);
        assert_eq!(limited(&mixed, -0.1, 0.03), None);
        let unflown = [(0.0, 3.0), (3.5, 3.0), (4.0, -0.1), (4.5, 3.0), (5.0, 0.2)];
        assert_eq!(limited(&unflown, -0.1, 0.05), Some(5.0));
        assert_eq!(limited(&unflown, -0.03, 0.05), Some(4.0));
        assert_eq!(limited(&unflown, -0.1, 0.03), Some(5.0));
        assert_eq!(limited(&unflown, -0.03, 0.03), None);
    }

    /// An estimate is refused for an end of the domain only if it is
    /// itself there, each end with its own reason:
    ///
    /// - a scale factor at 10⁻¹⁰ or below: a coefficient of zero; at 10¹⁰
    ///   or above: beyond any bound, which the reason says, without the
    ///   words of a coefficient of zero and without the twist; anything
    ///   between: no refusal;
    /// - a shift of 10¹⁰ calibres or more, either way: beyond any bound;
    /// - a shift that has taken a value of the table to zero. With 0.2 at
    ///   Mach 5 (not flown) and C_Nα = 2.5 that is Δ = −0.08, where the
    ///   value computed is some 10⁻¹⁷: the limit of the table at Mach 5.
    ///   A shift 10⁻⁹ short of it leaves 2.5 × 10⁻⁹, more than 10⁻¹⁰ of
    ///   0.2: no refusal. With 0.2 at Mach 2 (flown): a coefficient of
    ///   zero.
    #[test]
    fn an_estimate_is_refused_for_an_end_of_the_domain_only_when_it_is_there() {
        let shot = shot(spin());
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        let configurations = [Configuration::new(&shot, &observations)];
        let reason = |correction: usize, value: f64| {
            let truing = Truing::new()
                .with_lift_moment_correction(carriers()[correction].clone())
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            match problem.end_refusal(&[value]) {
                Some(Error::ParametersNotIdentifiable {
                    index: 0, reason, ..
                }) => Some(reason),
                None => None,
                other => panic!("{other:?}"),
            }
        };
        assert!(REASON_UNBOUNDED.contains("beyond any bound"));
        assert!(!REASON_UNBOUNDED.contains("zero") && !REASON_UNBOUNDED.contains("twist"));
        assert!(REASON_EDGE.contains("to a coefficient of zero") && REASON_EDGE.contains("twist"));
        assert!(!REASON_EDGE.contains("bound"));
        assert!(REASON_MOMENT_ZERO.contains("corrected overturning moment table is zero"));
        assert!(!REASON_MOMENT_ZERO.contains("twist") && !REASON_MOMENT_ZERO.contains("drift"));
        for text in [
            REASON_EDGE,
            REASON_MOMENT_ZERO,
            REASON_UNBOUNDED,
            REASON_SIGN,
            REASON_STABILITY,
        ] {
            assert!(!text.contains("reproduce"), "{text}");
        }
        for (scale, zero) in [(0, REASON_EDGE), (1, REASON_MOMENT_ZERO)] {
            assert_eq!(reason(scale, 1e-10), Some(zero));
            assert_eq!(reason(scale, 0.0), Some(zero));
            assert_eq!(reason(scale, 1e10), Some(REASON_UNBOUNDED));
            for inside in [1.1e-10, 1e-3, 1.0, 76.0, 0.99e10] {
                assert_eq!(reason(scale, inside), None);
            }
        }
        assert_eq!(reason(2, 1e10), Some(REASON_UNBOUNDED));
        assert_eq!(reason(2, -1e10), Some(REASON_UNBOUNDED));
        for inside in [-1.19, -0.5, 0.0, 3.0, 0.99e10] {
            assert_eq!(reason(2, inside), None);
        }

        let far = [(0.0, 3.0), (4.0, 3.0), (5.0, 0.2)];
        let at = |points: &[(f64, f64)], shift: f64| {
            with_shift(points, |problem| problem.end_refusal(&[shift]))
        };
        assert!(matches!(
            at(&far, -0.08),
            Some(Error::CorrectionLimitedByTable {
                index: 0,
                mach,
                interval: false,
                ..
            }) if mach == 5.0
        ));
        assert_eq!(at(&far, -0.08 + 1e-9), None);
        assert_eq!(at(&far, -0.05), None);
        // The measure of "at zero" is 10⁻¹⁰ of the value: a shift short of
        // the zero by the fraction f of it leaves the fraction f of the
        // value (0.2 − 0.2 (1 − f)). 5 × 10⁻¹¹ is at zero, 10⁻⁹ is not.
        assert!(matches!(
            at(&far, -0.08 * (1.0 - 5e-11)),
            Some(Error::CorrectionLimitedByTable { mach, .. }) if mach == 5.0
        ));
        assert_eq!(at(&far, -0.08 * (1.0 - 1e-9)), None);
        let flown = [(0.0, 3.0), (1.9, 3.0), (2.0, 0.2), (2.1, 3.0), (5.0, 3.0)];
        assert!(matches!(
            at(&flown, -0.08),
            Some(Error::ParametersNotIdentifiable {
                index: 0,
                reason: REASON_MOMENT_ZERO,
                ..
            })
        ));

        // At the iteration limit: the refusal of the end if the estimate
        // is there, and otherwise that the fit has not converged, with
        // the iterations and χ² given.
        for (shift, limited) in [(-0.08, true), (-0.07, false)] {
            let error = with_shift(&far, |problem| problem.at_iteration_limit(&[shift], 7, 3.5));
            if limited {
                assert!(matches!(
                    error,
                    Error::CorrectionLimitedByTable { mach, interval: false, .. } if mach == 5.0
                ));
            } else {
                assert_eq!(
                    error,
                    Error::FitNotConverged {
                        iterations: 7,
                        chi_squared: 3.5
                    }
                );
            }
        }
    }

    /// The refusal for a value of the table says whose Mach numbers the
    /// value is outside of: those of the shots that use the table. A slow
    /// shot (below Mach 2.36) whose table has 0.2 at Mach 2.8, fitted
    /// together with a fast shot (Mach 2.8 between its muzzle and 400 m,
    /// checked here) that has a constant table: the shift −0.08 takes the
    /// slow shot's value to zero, which the slow shot does not fly, and
    /// the fast shot, which does fly Mach 2.8, has no such value.
    #[test]
    fn the_refusal_for_a_value_of_a_table_speaks_of_the_shots_that_use_it() {
        let node =
            CoefficientTable::new(&[(0.0, 3.0), (2.5, 3.0), (2.8, 0.2), (3.0, 3.0), (5.0, 3.0)])
                .unwrap();
        let slow = shot_at(spin().with_overturning_moment(node), 800.0);
        let fast = shot_at(spin(), 1000.0);
        let mach = |shot: &Shot<ConstantDrag, StandardAtmosphere>, distance: f64| {
            shot.trajectory(&[Length::from_meters(distance)]).unwrap()[0].mach
        };
        assert!(mach(&slow, 0.0) < 2.8);
        assert!(mach(&fast, 0.0) > 2.8 && mach(&fast, 400.0) < 2.8);
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        for configurations in [
            [
                Configuration::new(&slow, &observations),
                Configuration::new(&fast, &observations),
            ],
            [
                Configuration::new(&fast, &observations),
                Configuration::new(&slow, &observations),
            ],
        ] {
            let truing = Truing::new()
                .with_lift_moment_correction(carriers()[2].clone())
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            let error = problem.end_refusal(&[-0.08]).unwrap();
            assert!(matches!(
                error,
                Error::CorrectionLimitedByTable { mach, interval: false, .. } if mach == 2.8
            ));
            let text = alloc::format!("{error}");
            assert!(
                text.contains(
                    "at Mach 2.8, a Mach number outside the interval spanned by those of the \
                     shots that use this table at the muzzle and at the observation distances"
                ),
                "{text}"
            );
            assert!(
                text.contains("that the observations ask for") && !text.contains("they"),
                "{text}"
            );
        }
    }

    /// A column of the Jacobian that is zero means a parameter without
    /// effect, and the reason says so; a column that is not finite does
    /// not mean that, and gets a reason that says what it is.
    #[test]
    fn a_column_that_is_not_finite_is_not_called_without_effect() {
        let shot = shot(spin());
        let observations = [windage(200.0, 0.0), windage(400.0, 0.0)];
        let configurations = [Configuration::new(&shot, &observations)];
        let truing = Truing::new()
            .with_lift_moment_correction(carriers()[0].clone())
            .with_earth_rotation_required(false);
        let parameters = truing.parameters();
        let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
        let reason = |column: Vec<f64>| match problem.linearize(vec![column]) {
            Err(Error::ParametersNotIdentifiable {
                index: 0, reason, ..
            }) => reason,
            other => panic!("{:?}", other.map(|_| ())),
        };
        assert!(reason(vec![0.0, 0.0]).contains("no effect on any observation"));
        for column in [vec![f64::NAN, 1.0], vec![1.0, f64::INFINITY]] {
            let text = reason(column);
            assert_eq!(text, REASON_NOT_FINITE);
            assert!(text.contains("not finite") && !text.contains("no effect"));
        }
        assert!(problem.linearize(vec![vec![1.0, 2.0]]).is_ok());
    }

    /// The numerical derivatives of the new parameters do not depend on
    /// the difference step: steps of 10⁻⁵ and 10⁻⁴ of the parameter scale
    /// give the same Jacobian to 10⁻⁶ of the column norm (the truncation
    /// error of the larger step is (10⁻⁴)² relative for these nearly
    /// linear parameters, the integration noise of order 10⁻¹²/10⁻⁵). The
    /// row of a crosswind's own observation is not differenced: it is
    /// 1/σ_w in the crosswind's column and 0 elsewhere, exactly.
    #[test]
    fn jacobian_of_the_correction_does_not_depend_on_the_difference_step() {
        let shot = shot(spin());
        let observations = [
            windage(100.0, 0.0),
            windage(250.0, 0.0),
            windage(400.0, 0.0),
            Observation::height(
                Length::from_meters(400.0),
                Length::from_meters(0.0),
                Length::from_meters(1e-2),
            ),
            windage(600.0, 0.0),
        ];
        let sigma_w = 0.25;
        for correction in carriers() {
            let truing = Truing::new()
                .with_lift_moment_correction(correction)
                .with_windage_offset(true)
                .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(sigma_w))
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            assert_eq!(parameters.len(), 3);
            assert_eq!(parameters[1], Parameter::WindageOffset);
            assert_eq!(parameters[2], Parameter::Crosswind { configuration: 0 });
            let configurations = [Configuration::new(&shot, &observations)];
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            let theta = problem.start();
            let fine = problem.jacobian(&theta, 1e-5).unwrap();
            let coarse = problem.jacobian(&theta, 1e-4).unwrap();
            assert_eq!(fine.len(), 3);
            for (a, b) in fine.iter().zip(&coarse) {
                assert_eq!(a.len(), observations.len() + 1);
                let norm = dot(a, a).sqrt();
                for (x, y) in a.iter().zip(b) {
                    assert!(
                        (x - y).abs() <= 1e-6 * norm,
                        "derivative {x} with step 1e-5, {y} with 1e-4"
                    );
                }
            }
            let row = observations.len();
            assert_eq!(fine[0][row], 0.0);
            assert_eq!(fine[1][row], 0.0);
            assert_eq!(fine[2][row], 1.0 / sigma_w);
            assert_eq!(coarse[2][row], 1.0 / sigma_w);
            // The prediction of that row is the crosswind itself.
            let mut moved = theta.clone();
            moved[2] = 0.375;
            assert_eq!(problem.predict(&moved).unwrap()[row], 0.375);
        }
    }

    /// The shot rebuilt from a result (the corrected spin properties, the
    /// fitted zero offset added to the windage of the bore, the fitted
    /// crosswind as the wind) with the fit's integrator gives the fit's
    /// own last predictions bit for bit: the corrected table is the table
    /// the fit computed with.
    #[test]
    fn the_corrected_projectile_reproduces_the_fitted_trajectory() {
        let nominal = spin();
        let shot = shot(nominal.clone());
        // Arbitrary observations near the model (not a truth of anything).
        let observations = [
            windage(100.0, 0.002),
            windage(200.0, 0.006),
            windage(300.0, 0.014),
            windage(450.0, 0.033),
            windage(600.0, 0.071),
        ];
        for correction in carriers() {
            let truing = Truing::new()
                .with_lift_moment_correction(correction)
                .with_windage_offset(true)
                .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(0.02))
                .with_earth_rotation_required(false);
            let parameters = truing.parameters();
            let configurations = [Configuration::new(&shot, &observations)];
            let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
            let fit = problem.solve().unwrap();
            let theta: Vec<f64> = fit.values.iter().map(|e| e.value).collect();
            assert!((theta[0] - problem.start()[0]).abs() > 1e-3);
            let predictions = problem.predict(&theta).unwrap();
            let offset = fit.windage_offset().unwrap().value;
            let crosswind = fit.crosswinds()[0].1.value;
            let rebuilt = self::shot(fit.corrected_spin_properties(&nominal).unwrap())
                .with_windage(Angle::from_radians(
                    shot.windage().radians() + offset.radians(),
                ))
                .with_wind(Wind::new(
                    Velocity::from_meters_per_second(0.0),
                    Velocity::from_meters_per_second(0.0),
                    crosswind,
                ))
                .with_integrator(truing.integrator);
            let distances: Vec<Length> = observations.iter().map(|o| o.distance).collect();
            let rows = rebuilt.trajectory(&distances).unwrap();
            for (row, predicted) in rows.iter().zip(&predictions) {
                assert_eq!(row.windage.meters().to_bits(), predicted.to_bits());
            }
            assert_eq!(predictions[observations.len()], theta[2]);
        }
    }
}
