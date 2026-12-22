// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The error type returned by fallible operations in this crate.

use core::fmt;

/// An error from an operation in this crate.
///
/// Every message states what was wrong and, where there is one, the valid
/// range.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// An input value is outside its valid range or is not finite.
    InvalidParameter {
        /// Name of the parameter.
        parameter: &'static str,
        /// The value that was given, in the unit stated by `expected`.
        value: f64,
        /// Description of the valid range, including its unit.
        expected: &'static str,
    },
    /// A drag table failed validation.
    InvalidDragTable {
        /// What is wrong with the table.
        reason: &'static str,
        /// Index of the first offending row, where one applies.
        row: usize,
    },
    /// A drag coefficient was requested outside the Mach range covered by a
    /// drag model (a drag table, or the range over which an analytic drag
    /// law is defined).
    MachOutOfRange {
        /// The requested Mach number.
        mach: f64,
        /// Lowest Mach number covered by the model.
        min: f64,
        /// Highest Mach number covered by the model.
        max: f64,
    },
    /// A drag correction ([`crate::drag::CorrectedDrag`]) was evaluated
    /// outside the Mach range spanned by its knots, which it never
    /// extrapolates.
    DragCorrectionOutOfRange {
        /// The requested Mach number.
        mach: f64,
        /// The first knot's Mach number.
        min: f64,
        /// The last knot's Mach number.
        max: f64,
    },
    /// An atmosphere model was queried outside the altitudes where it is
    /// valid.
    AltitudeOutOfRange {
        /// The requested altitude above mean sea level, in metres.
        altitude_m: f64,
        /// Lowest valid altitude, in metres.
        min_m: f64,
        /// Highest valid altitude, in metres.
        max_m: f64,
    },
    /// The projectile stopped moving downrange (its velocity component along
    /// the line of sight fell to zero or below) before reaching a requested
    /// range.
    NotMovingDownrange {
        /// Range along the line of sight reached, in metres.
        range_m: f64,
    },
    /// The adaptive integrator could not meet its error tolerance without
    /// reducing the step below the smallest allowed size.
    StepSizeTooSmall {
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// The state of the projectile became non-finite (NaN or infinite),
    /// which indicates invalid input such as a drag model returning a
    /// non-finite value.
    NonFiniteState {
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// Entering a ballistic-coefficient band reverses the trend of the
    /// airspeed, so the airspeed would be held on the band bound: the bands
    /// imply a discontinuous drag that traps the speed there. This library
    /// does not integrate such sliding motion.
    BandBoundaryReversal {
        /// The band bound, in metres per second.
        bound_m_s: f64,
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// The integration took more steps than the allowed maximum.
    TooManySteps {
        /// The step limit.
        limit: u64,
    },
    /// Locating an event (a requested range or a ballistic-coefficient band
    /// boundary) within a step did not converge.
    EventNotConverged {
        /// Time of flight at the start of the step, in seconds.
        time_s: f64,
    },
    /// The zeroing iteration (solving for the bore angles that hit a given
    /// point, or for the ranges where the path crosses the line of sight)
    /// did not converge.
    ZeroNotConverged {
        /// The smallest miss distance reached, in metres.
        residual_m: f64,
    },
    /// The iteration for the lead on a moving target did not converge.
    LeadNotConverged {
        /// The smallest miss distance reached, in metres.
        residual_m: f64,
    },
    /// A wind profile was evaluated at a height it does not cover.
    WindHeightOutOfRange {
        /// The height above the muzzle, in metres.
        height_m: f64,
        /// Lowest height of the profile, in metres.
        min_m: f64,
        /// Highest height of the profile, in metres.
        max_m: f64,
    },
    /// A tabulated relation was evaluated at a temperature outside its
    /// table.
    TemperatureOutOfRange {
        /// The requested temperature, in kelvin.
        temperature_k: f64,
        /// Lowest tabulated temperature, in kelvin.
        min_k: f64,
        /// Highest tabulated temperature, in kelvin.
        max_k: f64,
    },
    /// An aerodynamic coefficient table failed validation.
    InvalidCoefficientTable {
        /// What is wrong with the table.
        reason: &'static str,
        /// Index of the first offending row, where one applies.
        row: usize,
    },
    /// A requested calculation needs projectile data that were not given
    /// (for example a coefficient table).
    MissingProjectileData {
        /// What is missing.
        data: &'static str,
    },
    /// The projectile is gyroscopically unstable (gyroscopic stability
    /// factor at most 1 with a destabilizing overturning moment), so a
    /// result of the linearized theory of yawing motion, or the yaw of
    /// repose of the modified point-mass model, does not exist.
    GyroscopicallyUnstable {
        /// The gyroscopic stability factor S_g.
        stability_factor: f64,
    },
    /// A yaw-dependent coefficient table was evaluated at a total angle of
    /// attack beyond the angles it covers.
    YawOutOfRange {
        /// The requested total angle of attack, in radians.
        yaw_rad: f64,
        /// The largest angle covered by the table row used, in radians.
        max_rad: f64,
    },
    /// The self-consistent solution for the yaw of repose of the modified
    /// point-mass model did not converge. This happens where the model's
    /// assumptions fail (for example near the summit of a very high-angle
    /// trajectory).
    YawOfReposeNotConverged {
        /// The last relative change of the yaw of repose between
        /// iterations.
        relative_change: f64,
    },
    /// The yaw of repose of the modified point-mass model exceeds the
    /// shot's limit, beyond which the model's small-yaw assumptions do not
    /// hold.
    YawOfReposeTooLarge {
        /// The yaw of repose, in radians.
        yaw_rad: f64,
        /// The limit, in radians.
        limit_rad: f64,
    },
    /// A series, continued fraction or iteration of a special function or
    /// matrix decomposition did not converge.
    SpecialFunctionNotConverged {
        /// The function that failed.
        function: &'static str,
    },
    /// A fit was asked for parameters that the observations cannot
    /// determine: too few observations, a parameter that has no effect on
    /// any observation, or parameters whose effects the observations cannot
    /// tell apart.
    ParametersNotIdentifiable {
        /// The parameter concerned (for an ill-conditioned fit, the one that
        /// dominates the least determined combination).
        parameter: &'static str,
        /// Its index in the list of fitted parameters.
        index: usize,
        /// Why it cannot be determined.
        reason: &'static str,
    },
    /// The least-squares iteration of a fit did not converge within its
    /// iteration limit.
    FitNotConverged {
        /// The number of iterations taken.
        iterations: usize,
        /// The weighted sum of squared residuals χ² reached.
        chi_squared: f64,
    },
    /// The normal gravity model ([`crate::gravity`]) was evaluated at a
    /// height above the WGS 84 ellipsoid outside its valid range.
    GravityHeightOutOfRange {
        /// The ellipsoidal height, in metres.
        height_m: f64,
        /// Lowest valid height, in metres.
        min_m: f64,
        /// Highest valid height, in metres.
        max_m: f64,
    },
    /// The drag estimator ([`crate::estimation::estimate_drag`]) was asked
    /// for a Mach number in the band just above Mach 1 where its supersonic
    /// head drag could not be verified against the published method, so it
    /// is not estimated there.
    DragEstimateMachUnverified {
        /// The requested Mach number.
        mach: f64,
        /// Lower end of the excluded open interval.
        min: f64,
        /// Upper end of the excluded open interval.
        max: f64,
    },
    /// A drag table was requested from a drag estimate whose Mach numbers
    /// lie on both sides of the estimator's unverified band, so the table
    /// would fill the band by interpolation rather than by the method (see
    /// [`crate::estimation::DragEstimate::drag_table`]).
    DragTableSpansUnverifiedBand {
        /// Lower end of the unverified open interval of Mach numbers.
        min: f64,
        /// Upper end of the unverified open interval of Mach numbers.
        max: f64,
    },
    /// The projectile is held on a wind discontinuity (see
    /// [`crate::trajectory::WindModel`]): it is there with no horizontal
    /// speed, or with one that the wind beyond stops within the resolution
    /// of about 1e-13 m, and the wind on each side moves it back toward the
    /// other (to first order in time, or, where both sides exert no
    /// horizontal force, through the higher-order motion of a step). It
    /// would slide along the discontinuity, a motion that a wind changing
    /// abruptly with horizontal range does not define. This library does
    /// not integrate such sliding motion; make the wind change continuously
    /// over a short distance instead. In practice this needs a bore exactly
    /// vertical in horizontal range with a discontinuity at or within about
    /// 1e-13 m of the muzzle, or a turning point of the horizontal motion
    /// that close to a discontinuity.
    WindBoundarySliding {
        /// Horizontal range of the discontinuity, in metres.
        horizontal_range_m: f64,
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// A region (an insert or a cavity) added to a
    /// [`crate::estimation::Body`] is not inside the body: it extends
    /// beyond the outer profile, or its surface crosses that of an earlier
    /// insert or cavity that it enters.
    RegionNotNested {
        /// What is wrong.
        reason: &'static str,
        /// Axial coordinate where it was found, in metres.
        axial_position_m: f64,
    },
    /// The SPIN-73 estimator ([`crate::estimation::spin73`]) was asked for
    /// a coefficient over Mach numbers where it gives none for the
    /// geometry, because the part of the method needed there could not be
    /// recovered from the available copy of its report.
    Spin73CoefficientWithheld {
        /// The coefficient asked for, with its article (for example "the
        /// pitch damping moment coefficient").
        coefficient: &'static str,
        /// The lowest Mach number of the method's grid at which the
        /// coefficient is not estimated for the geometry.
        min: f64,
        /// The highest such Mach number.
        max: f64,
        /// The geometry condition and what is missing.
        reason: &'static str,
    },
    /// A perturbation of an aerodynamic coefficient table (a sample of an
    /// uncertain coefficient, see [`crate::uncertainty`]) gave a node value
    /// from which no valid table can be built.
    CoefficientPerturbationInvalid {
        /// The coefficient, with its article (for example "the lift force
        /// coefficient").
        coefficient: &'static str,
        /// The Mach number of the node.
        mach: f64,
        /// The node's value before the perturbation.
        nominal: f64,
        /// The value after it.
        perturbed: f64,
        /// What is wrong with the perturbed value.
        reason: &'static str,
    },
    /// The Moore 1972 normal-force estimator
    /// ([`crate::estimation::moore72`]) was given a body of a kind for
    /// which it is not offered: the report it is ported from prints no
    /// result of its program for such a body against which the port could
    /// be checked, or its method does not describe it.
    Moore72GeometryWithheld {
        /// The feature of the body that is not covered, with its article
        /// (for example "a sharp-pointed nose").
        feature: &'static str,
        /// Why the estimator is not offered for it, and what is covered.
        reason: &'static str,
    },
    /// A lift force table of the Moore 1972 estimator
    /// ([`crate::estimation::moore72::Moore72Estimate::lift_force_table`])
    /// was asked for a projectile with a velocity-banded ballistic
    /// coefficient without a speed of sound. The band, and with it the
    /// projectile's drag coefficient at a Mach number, depends on the
    /// airspeed.
    Moore72SpeedOfSoundMissing,
    /// A lift force table of the Moore 1972 estimator
    /// ([`crate::estimation::moore72::Moore72Estimate::lift_force_table`])
    /// was asked for with an interpolation rule other than
    /// [`Interpolation::Linear`](crate::drag::Interpolation::Linear),
    /// and the projectile's drag coefficient steps inside the table: at
    /// a velocity band bound of the ballistic coefficient or at a step
    /// of the drag model. The lift force steps with the drag, and only
    /// linear interpolation keeps the two sides of a step apart.
    Moore72LiftForceStep {
        /// The Mach number on the upper side of the first step in the
        /// table.
        mach: f64,
    },
    /// A table was to be formed from two coefficient tables
    /// ([`crate::stability::transfer_moment_coefficient`],
    /// [`crate::stability::normal_force_table`]) whose Mach ranges have no
    /// interval in common: they do not meet, or meet in a single Mach
    /// number. Nothing is extrapolated to make them meet.
    CoefficientTablesDoNotOverlap {
        /// The lowest and highest Mach number of the first table.
        first: (f64, f64),
        /// The lowest and highest Mach number of the second table.
        second: (f64, f64),
    },
    /// A fit of a shift of the centre of gravity
    /// ([`crate::truing::LiftMomentCorrection::CenterOfGravityShift`]) was
    /// stopped by a value of the overturning moment table at a Mach number
    /// other than those of the shots at the muzzle and at the observation
    /// distances: the shift that the observations ask for, or an end of
    /// its confidence interval, takes that value to zero or through it.
    /// The shift, with its interval, must leave every value of the table
    /// with its sign, over the whole table and not only over the Mach
    /// numbers flown.
    CorrectionLimitedByTable {
        /// The parameter concerned.
        parameter: &'static str,
        /// Its index in the list of fitted parameters.
        index: usize,
        /// The Mach number of the value of the table that stops the shift.
        mach: f64,
        /// Whether it is the confidence interval of the fitted shift that
        /// reaches that value (`true`), the fit having converged inside
        /// the domain, or the iteration itself (`false`).
        interval: bool,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter {
                parameter,
                value,
                expected,
            } => write!(f, "invalid {parameter}: got {value}, expected {expected}"),
            Self::InvalidDragTable { reason, row } => {
                write!(f, "invalid drag table at row {row}: {reason}")
            }
            Self::MachOutOfRange { mach, min, max } => write!(
                f,
                "Mach number {mach} is outside the drag model's range [{min}, {max}]"
            ),
            Self::DragCorrectionOutOfRange { mach, min, max } => write!(
                f,
                "Mach number {mach} is outside the drag correction's knots [{min}, {max}]; the knots must span every Mach number flown"
            ),
            Self::AltitudeOutOfRange {
                altitude_m,
                min_m,
                max_m,
            } => write!(
                f,
                "altitude {altitude_m} m is outside the atmosphere model's valid range [{min_m} m, {max_m} m]"
            ),
            Self::DragEstimateMachUnverified { mach, min, max } => write!(
                f,
                "Mach number {mach} lies in the band ({min}, {max}) where the drag estimator's supersonic head drag could not be verified; choose Mach numbers outside it"
            ),
            Self::DragTableSpansUnverifiedBand { min, max } => write!(
                f,
                "the drag estimate has Mach numbers on both sides of the unverified band ({min}, {max}), so a table would interpolate across it; estimate only on one side, or use drag_table_interpolating_unverified_band to accept the interpolation"
            ),
            Self::GravityHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => write!(
                f,
                "height {height_m} m above the WGS 84 ellipsoid is outside the normal gravity model's valid range [{min_m} m, {max_m} m]"
            ),
            Self::NotMovingDownrange { range_m } => write!(
                f,
                "the projectile stopped moving downrange at {range_m} m, before the last requested range"
            ),
            Self::StepSizeTooSmall { time_s } => write!(
                f,
                "the integrator could not meet its tolerance at t = {time_s} s without an unusably small step; loosen the tolerance"
            ),
            Self::NonFiniteState { time_s } => write!(
                f,
                "the projectile state became non-finite at t = {time_s} s; check the inputs"
            ),
            Self::BandBoundaryReversal { bound_m_s, time_s } => write!(
                f,
                "at t = {time_s} s the airspeed would be held on the ballistic-coefficient band bound {bound_m_s} m/s (entering the next band reverses its trend); such sliding motion is not supported; check the band values"
            ),
            Self::TooManySteps { limit } => {
                write!(f, "the integration exceeded the limit of {limit} steps")
            }
            Self::EventNotConverged { time_s } => write!(
                f,
                "locating a range or band boundary within the step starting at t = {time_s} s did not converge"
            ),
            Self::ZeroNotConverged { residual_m } => write!(
                f,
                "the zeroing iteration did not converge (smallest miss {residual_m} m); check that the zero distance is reachable"
            ),
            Self::LeadNotConverged { residual_m } => write!(
                f,
                "the lead iteration did not converge (smallest miss {residual_m} m); check that the target can be reached"
            ),
            Self::WindHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => write!(
                f,
                "height {height_m} m above the muzzle is outside the wind profile's range [{min_m} m, {max_m} m]"
            ),
            Self::TemperatureOutOfRange {
                temperature_k,
                min_k,
                max_k,
            } => write!(
                f,
                "temperature {temperature_k} K is outside the table's range [{min_k} K, {max_k} K]"
            ),
            Self::InvalidCoefficientTable { reason, row } => {
                write!(f, "invalid coefficient table at row {row}: {reason}")
            }
            Self::MissingProjectileData { data } => write!(
                f,
                "this calculation needs {data}, which the projectile description does not give"
            ),
            Self::GyroscopicallyUnstable { stability_factor } => write!(
                f,
                "the projectile is gyroscopically unstable (stability factor {stability_factor}, must exceed 1); the linearized theory and the yaw of repose do not apply"
            ),
            Self::YawOutOfRange { yaw_rad, max_rad } => write!(
                f,
                "total angle of attack {yaw_rad} rad is outside the coefficient table's range [0 rad, {max_rad} rad]"
            ),
            Self::YawOfReposeNotConverged { relative_change } => write!(
                f,
                "the yaw of repose did not converge (last relative change {relative_change}); the modified point-mass model does not apply here"
            ),
            Self::YawOfReposeTooLarge { yaw_rad, limit_rad } => write!(
                f,
                "the yaw of repose {yaw_rad} rad exceeds the limit {limit_rad} rad of the modified point-mass model's small-yaw assumptions"
            ),
            Self::SpecialFunctionNotConverged { function } => {
                write!(f, "the evaluation of the {function} did not converge")
            }
            Self::ParametersNotIdentifiable {
                parameter,
                index,
                reason,
            } => write!(
                f,
                "the fitted parameter {index} ({parameter}) cannot be determined from the observations: {reason}"
            ),
            Self::CorrectionLimitedByTable {
                parameter,
                index,
                mach,
                interval,
            } => {
                let what = if *interval {
                    "an end of the confidence interval of the fitted shift of the centre of gravity takes"
                } else {
                    "the shift of the centre of gravity that they ask for takes"
                };
                write!(
                    f,
                    "the fitted parameter {index} ({parameter}) cannot be determined from the observations: {what} the overturning moment coefficient to zero or through it at Mach {mach}, a Mach number outside the interval spanned by those of the shots at the muzzle and at the observation distances; the shift and its confidence interval must leave every value of the overturning moment table with its sign, over the whole table and not only over the Mach numbers flown; the domain of a scale factor (LiftMomentCorrection::LiftForceScale or LiftMomentCorrection::OverturningMomentScale) does not depend on the values of the table"
                )
            }
            Self::FitNotConverged {
                iterations,
                chi_squared,
            } => write!(
                f,
                "the fit did not converge in {iterations} iterations (chi-squared {chi_squared}); check the observations and the starting shot"
            ),
            Self::WindBoundarySliding {
                horizontal_range_m,
                time_s,
            } => write!(
                f,
                "at t = {time_s} s the projectile is held on the wind discontinuity at horizontal range {horizontal_range_m} m: it has no horizontal speed there (or one that the wind beyond stops within about 1e-13 m), and the wind on each side moves it back toward the other, so it would slide along the discontinuity; such motion is not supported; make the wind change continuously there"
            ),
            Self::RegionNotNested {
                reason,
                axial_position_m,
            } => write!(
                f,
                "the region is not nested inside the body at x = {axial_position_m} m: {reason}"
            ),
            Self::Spin73CoefficientWithheld {
                coefficient,
                min,
                max,
                reason,
            } => write!(
                f,
                "the SPIN-73 estimate of {coefficient} is not available from Mach {min} to Mach {max}: {reason}"
            ),
            Self::CoefficientPerturbationInvalid {
                coefficient,
                mach,
                nominal,
                perturbed,
                reason,
            } => write!(
                f,
                "the perturbation of {coefficient} at Mach {mach} changed the value {nominal} to {perturbed}: {reason}; a coefficient table needs finite values with finite slopes between them, so use a smaller uncertainty"
            ),
            Self::Moore72GeometryWithheld { feature, reason } => write!(
                f,
                "the Moore 1972 normal-force estimator is not offered for {feature}: {reason}"
            ),
            Self::Moore72SpeedOfSoundMissing => write!(
                f,
                "the lift force table needs a speed of sound: the ballistic coefficient has velocity bands, so the projectile's drag coefficient at a Mach number depends on the airspeed"
            ),
            Self::Moore72LiftForceStep { mach } => write!(
                f,
                "the projectile's drag coefficient steps at Mach {mach}, inside the lift force table (at a velocity band bound of the ballistic coefficient or at a step of the drag model), and the lift force steps with it: such a table is given with linear interpolation only"
            ),
            Self::CoefficientTablesDoNotOverlap { first, second } => write!(
                f,
                "the Mach ranges [{}, {}] and [{}, {}] of the two coefficient tables have no interval in common, and a table formed from both needs one: give tables that cover a common range of Mach numbers",
                first.0, first.1, second.0, second.1
            ),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}
