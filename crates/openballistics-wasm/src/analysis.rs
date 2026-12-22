// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Input objects, result objects and operations for truing and
//! uncertainty analysis. Every number is in SI units.
//!
//! Monte Carlo sampling uses the ChaCha20 generator of the `rand_chacha`
//! crate, seeded with `ChaCha20Rng::seed_from_u64(seed)`, so a Rust program
//! that seeds the same generator the same way and passes
//! `&mut || rng.next_u64()` to the core gets the same results.

use alloc::vec::Vec;

use openballistics::atmosphere::{Humidity, SiteConditions};
use openballistics::stability::CoefficientKind;
use openballistics::truing::{
    Configuration, Estimate, ExpectedPrecision, LiftMomentCorrection, Observation,
    ObservationUncertainty, Parameter, ParameterEstimate, ParameterStandardError, Truing,
    TruingResult, ballistic_coefficient_from_velocities as core_velocity_pair,
};
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, Contribution, Deviate, Distribution,
    ErrorBudget, FailedSamples, Impact, Input, MachCorrelation, MachProfile, MonteCarloResult,
    SampleFailureKind, Sensitivity, Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Angle, Length, Pressure, Temperature, Time, Velocity};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

use crate::error::BindingError;
use crate::input::{AnyShot, CoefficientTableInput, IntegratorInput, ShotInput, SpinInput};
use crate::models::{AnyAtmosphere, AnyDrag, AnyWind};
use crate::output::{CoefficientOriginsOutput, Spin73CoefficientTableOutput};

fn invalid(message: &str) -> BindingError {
    BindingError::InvalidInput(message.into())
}

/// The kind of an observed quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum MeasurementKind {
    /// Height above the line of sight, m.
    Height,
    /// Windage, m.
    Windage,
    /// Speed relative to the ground, m/s.
    Velocity,
    /// Time of flight, s.
    TimeOfFlight,
}

/// An observation.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ObservationInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// What was measured.
    pub kind: MeasurementKind,
    /// The measured value (m, m/s or s).
    pub value: f64,
    /// Its standard uncertainty, same unit.
    pub uncertainty: f64,
}

impl ObservationInput {
    /// The core observation.
    #[must_use]
    pub fn build(&self) -> Observation {
        let distance = Length::from_meters(self.distance);
        let (v, u) = (self.value, self.uncertainty);
        match self.kind {
            MeasurementKind::Height => {
                Observation::height(distance, Length::from_meters(v), Length::from_meters(u))
            }
            MeasurementKind::Windage => {
                Observation::windage(distance, Length::from_meters(v), Length::from_meters(u))
            }
            MeasurementKind::Velocity => Observation::velocity(
                distance,
                Velocity::from_meters_per_second(v),
                Velocity::from_meters_per_second(u),
            ),
            MeasurementKind::TimeOfFlight => {
                Observation::time_of_flight(distance, Time::from_seconds(v), Time::from_seconds(u))
            }
        }
    }
}

/// A shot with its observations.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ConfigurationInput {
    /// The shot.
    pub shot: ShotInput,
    /// The observations.
    pub observations: Vec<ObservationInput>,
}

/// How observation uncertainties are interpreted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum ObservationUncertaintyInput {
    /// True standard uncertainties.
    #[default]
    Known,
    /// Relative weights only.
    RelativeOnly,
}

/// The table that carries a correction of the ratio of the lift force to
/// the overturning moment coefficient, as given in the settings of a fit.
/// See `openballistics::truing::LiftMomentCorrection`.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum LiftMomentCorrectionInput {
    /// A factor on the lift force coefficient table.
    LiftForceScale {},
    /// A factor on the overturning moment coefficient table.
    OverturningMomentScale {},
    /// A shift of the centre of gravity, calibres toward the tail.
    CenterOfGravityShift {
        /// The normal force coefficient table.
        normal_force: CoefficientTableInput,
    },
}

impl LiftMomentCorrectionInput {
    /// The core correction.
    ///
    /// # Errors
    ///
    /// Any error building the normal force table.
    pub fn build(&self) -> Result<LiftMomentCorrection, BindingError> {
        Ok(match self {
            Self::LiftForceScale {} => LiftMomentCorrection::LiftForceScale,
            Self::OverturningMomentScale {} => LiftMomentCorrection::OverturningMomentScale,
            Self::CenterOfGravityShift { normal_force } => {
                LiftMomentCorrection::CenterOfGravityShift {
                    normal_force: normal_force.build()?,
                }
            }
        })
    }
}

/// The correction of a result, in the shape of
/// [`LiftMomentCorrectionInput`].
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum LiftMomentCorrectionOutput {
    /// A factor on the lift force coefficient table.
    LiftForceScale {},
    /// A factor on the overturning moment coefficient table.
    OverturningMomentScale {},
    /// A shift of the centre of gravity, calibres toward the tail.
    CenterOfGravityShift {
        /// The normal force coefficient table.
        normal_force: Spin73CoefficientTableOutput,
    },
}

impl LiftMomentCorrectionOutput {
    /// The object for a core correction.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for a correction added to the core
    /// after this binding was written, or for a table that has no
    /// representation here.
    pub fn from_core(correction: &LiftMomentCorrection) -> Result<Self, BindingError> {
        Ok(match correction {
            LiftMomentCorrection::LiftForceScale => Self::LiftForceScale {},
            LiftMomentCorrection::OverturningMomentScale => Self::OverturningMomentScale {},
            LiftMomentCorrection::CenterOfGravityShift { normal_force } => {
                Self::CenterOfGravityShift {
                    normal_force: Spin73CoefficientTableOutput::from_core(normal_force)?,
                }
            }
            _ => return Err(BindingError::Unsupported("lift-to-moment correction")),
        })
    }
}

/// The settings of a fit; absent fields keep the core defaults.
#[derive(Debug, Clone, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct TruingInput {
    /// Fit the muzzle velocity.
    #[serde(default)]
    pub muzzle_velocity: bool,
    /// Fit the ballistic-coefficient scale factor.
    #[serde(default)]
    pub ballistic_coefficient_scale: bool,
    /// Mach knots of a drag correction.
    #[serde(default)]
    pub drag_correction_knots: Option<Vec<f64>>,
    /// How observation uncertainties are interpreted.
    #[serde(default)]
    pub observation_uncertainty: Option<ObservationUncertaintyInput>,
    /// Confidence level of the intervals.
    #[serde(default)]
    pub confidence_level: Option<f64>,
    /// Integrator of every trajectory of the fit.
    #[serde(default)]
    pub integrator: Option<IntegratorInput>,
    /// Iteration limit.
    #[serde(default)]
    pub max_iterations: Option<usize>,
    /// The table that carries a fitted correction of the ratio of the
    /// lift force to the overturning moment coefficient.
    #[serde(default)]
    pub lift_moment_correction: Option<LiftMomentCorrectionInput>,
    /// Fit one windage zero offset shared by all configurations.
    #[serde(default)]
    pub windage_offset: bool,
    /// Standard uncertainty of the crosswind of each configuration, m/s,
    /// in the order of the configurations; `null` for none.
    #[serde(default)]
    pub crosswind_uncertainties: Option<Vec<Option<f64>>>,
    /// Whether a fit of the correction requires earth rotation on every
    /// shot with a windage observation.
    #[serde(default)]
    pub earth_rotation_required: Option<bool>,
}

impl TruingInput {
    /// The core settings.
    ///
    /// # Errors
    ///
    /// Any error building the integrator.
    pub fn build(&self) -> Result<Truing, BindingError> {
        let mut truing = Truing::new()
            .with_muzzle_velocity(self.muzzle_velocity)
            .with_ballistic_coefficient_scale(self.ballistic_coefficient_scale);
        if let Some(knots) = &self.drag_correction_knots {
            truing = truing.with_drag_correction(knots);
        }
        if let Some(u) = self.observation_uncertainty {
            truing = truing.with_observation_uncertainty(match u {
                ObservationUncertaintyInput::Known => ObservationUncertainty::Known,
                ObservationUncertaintyInput::RelativeOnly => ObservationUncertainty::RelativeOnly,
            });
        }
        if let Some(level) = self.confidence_level {
            truing = truing.with_confidence_level(level);
        }
        if let Some(i) = &self.integrator {
            truing = truing.with_integrator(i.build()?);
        }
        if let Some(n) = self.max_iterations {
            truing = truing.with_max_iterations(n);
        }
        if let Some(correction) = &self.lift_moment_correction {
            truing = truing.with_lift_moment_correction(correction.build()?);
        }
        truing = truing.with_windage_offset(self.windage_offset);
        for (configuration, uncertainty) in
            self.crosswind_uncertainties.iter().flatten().enumerate()
        {
            if let Some(uncertainty) = *uncertainty {
                truing = truing.with_crosswind_uncertainty(
                    configuration,
                    Velocity::from_meters_per_second(uncertainty),
                );
            }
        }
        if let Some(required) = self.earth_rotation_required {
            truing = truing.with_earth_rotation_required(required);
        }
        Ok(truing)
    }
}

/// A velocity measured at a distance.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct VelocityAtInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// Speed, m/s.
    pub velocity: f64,
}

/// A fitted parameter.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "camelCase")]
pub enum ParameterOutput {
    /// The muzzle velocity, m/s.
    MuzzleVelocity,
    /// The ballistic-coefficient scale factor.
    BallisticCoefficientScale,
    /// A drag correction at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
    },
    /// The factor on the lift force coefficient table.
    LiftForceScale,
    /// The factor on the overturning moment coefficient table.
    OverturningMomentScale,
    /// The shift of the centre of gravity, calibres.
    CenterOfGravityShift,
    /// The windage zero offset, rad.
    WindageOffset,
    /// The crosswind added to a configuration's wind, m/s.
    Crosswind {
        /// The index of the configuration.
        configuration: usize,
    },
    /// A parameter kind added to the core after this binding was written.
    Other,
}

impl From<&Parameter> for ParameterOutput {
    fn from(parameter: &Parameter) -> Self {
        match *parameter {
            Parameter::MuzzleVelocity => Self::MuzzleVelocity,
            Parameter::BallisticCoefficientScale => Self::BallisticCoefficientScale,
            Parameter::DragCorrection { mach } => Self::DragCorrection { mach },
            Parameter::LiftForceScale => Self::LiftForceScale,
            Parameter::OverturningMomentScale => Self::OverturningMomentScale,
            Parameter::CenterOfGravityShift => Self::CenterOfGravityShift,
            Parameter::WindageOffset => Self::WindageOffset,
            Parameter::Crosswind { configuration } => Self::Crosswind { configuration },
            _ => Self::Other,
        }
    }
}

/// An estimate.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct EstimateOutput {
    /// The estimate.
    pub value: f64,
    /// Its standard error.
    pub standard_error: f64,
    /// Lower end of the confidence interval.
    pub lower: f64,
    /// Upper end of the confidence interval.
    pub upper: f64,
}

impl From<&Estimate<f64>> for EstimateOutput {
    fn from(e: &Estimate<f64>) -> Self {
        Self {
            value: e.value,
            standard_error: e.standard_error,
            lower: e.lower,
            upper: e.upper,
        }
    }
}

impl EstimateOutput {
    /// The estimate in SI units (m/s for the muzzle velocity and a
    /// crosswind, rad for the windage zero offset; the shift of the centre
    /// of gravity in calibres). `None` for a parameter kind added to the
    /// core after this binding was written.
    fn from_parameter(e: &ParameterEstimate) -> Option<Self> {
        Some(match *e {
            ParameterEstimate::MuzzleVelocity(v) => Self {
                value: v.value.meters_per_second(),
                standard_error: v.standard_error.meters_per_second(),
                lower: v.lower.meters_per_second(),
                upper: v.upper.meters_per_second(),
            },
            ParameterEstimate::BallisticCoefficientScale(k) => (&k).into(),
            ParameterEstimate::DragCorrection { estimate, .. } => (&estimate).into(),
            ParameterEstimate::LiftForceScale(k)
            | ParameterEstimate::OverturningMomentScale(k)
            | ParameterEstimate::CenterOfGravityShift(k) => (&k).into(),
            ParameterEstimate::WindageOffset(a) => Self {
                value: a.value.radians(),
                standard_error: a.standard_error.radians(),
                lower: a.lower.radians(),
                upper: a.upper.radians(),
            },
            ParameterEstimate::Crosswind { estimate: w, .. } => Self {
                value: w.value.meters_per_second(),
                standard_error: w.standard_error.meters_per_second(),
                lower: w.lower.meters_per_second(),
                upper: w.upper.meters_per_second(),
            },
            _ => return None,
        })
    }
}

/// The result of a fit.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TruingOutput {
    /// The fitted parameters.
    pub parameters: Vec<ParameterOutput>,
    /// Their estimates, SI units.
    pub estimates: Vec<EstimateOutput>,
    /// The correlation matrix.
    pub correlation: Vec<Vec<f64>>,
    /// χ² at the solution.
    pub chi_squared: f64,
    /// Degrees of freedom.
    pub degrees_of_freedom: usize,
    /// Factor applied to the observation uncertainties.
    pub uncertainty_scale: f64,
    /// Confidence level of the intervals.
    pub confidence_level: f64,
    /// Condition number of the column-scaled Jacobian.
    pub condition_number: f64,
    /// Normalized residuals by configuration.
    pub residuals: Vec<Vec<f64>>,
    /// Number of iterations.
    pub iterations: usize,
    /// Normalized residuals of the crosswinds, in the order of the
    /// crosswind parameters; empty without any.
    pub prior_residuals: Vec<f64>,
    /// The correction of the lift-to-moment ratio that was fitted; left
    /// out without one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lift_moment_correction: Option<LiftMomentCorrectionOutput>,
}

impl TruingOutput {
    /// The object for a core result.
    ///
    /// # Errors
    ///
    /// As [`LiftMomentCorrectionOutput::from_core`].
    pub fn from_core(r: TruingResult) -> Result<Self, BindingError> {
        let lift_moment_correction = r
            .lift_moment_correction()
            .map(LiftMomentCorrectionOutput::from_core)
            .transpose()?;
        Ok(Self {
            parameters: r.parameters.iter().map(ParameterOutput::from).collect(),
            estimates: r
                .estimates()
                .iter()
                .filter_map(EstimateOutput::from_parameter)
                .collect(),
            correlation: r.correlation,
            chi_squared: r.chi_squared,
            degrees_of_freedom: r.degrees_of_freedom,
            uncertainty_scale: r.uncertainty_scale,
            confidence_level: r.confidence_level,
            condition_number: r.condition_number,
            residuals: r.residuals,
            iterations: r.iterations,
            prior_residuals: r.prior_residuals,
            lift_moment_correction,
        })
    }
}

/// The precision that a set of configurations can give.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ExpectedPrecisionOutput {
    /// The parameters.
    pub parameters: Vec<ParameterOutput>,
    /// Their standard errors, SI units (the units of the estimates of a
    /// fit).
    pub standard_errors: Vec<f64>,
    /// The correlation matrix.
    pub correlation: Vec<Vec<f64>>,
    /// Condition number of the column-scaled Jacobian.
    pub condition_number: f64,
}

impl ExpectedPrecisionOutput {
    /// The object for a core result.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for a parameter kind added to the
    /// core after this binding was written.
    pub fn from_core(p: ExpectedPrecision) -> Result<Self, BindingError> {
        let standard_errors = p
            .standard_errors()
            .iter()
            .map(|e| {
                Ok(match *e {
                    ParameterStandardError::MuzzleVelocity(v) => v.meters_per_second(),
                    ParameterStandardError::BallisticCoefficientScale(k)
                    | ParameterStandardError::LiftForceScale(k)
                    | ParameterStandardError::OverturningMomentScale(k)
                    | ParameterStandardError::CenterOfGravityShift(k) => k,
                    ParameterStandardError::DragCorrection { standard_error, .. } => standard_error,
                    ParameterStandardError::WindageOffset(a) => a.radians(),
                    ParameterStandardError::Crosswind { standard_error, .. } => {
                        standard_error.meters_per_second()
                    }
                    _ => return Err(BindingError::Unsupported("fitted parameter")),
                })
            })
            .collect::<Result<_, BindingError>>()?;
        Ok(Self {
            parameters: p.parameters.iter().map(ParameterOutput::from).collect(),
            standard_errors,
            correlation: p.correlation,
            condition_number: p.condition_number,
        })
    }
}

/// The table of a projectile's spin properties that a correction changes.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct CorrectedTableOutput {
    /// The coefficient whose table is corrected.
    pub coefficient: CoefficientName,
    /// The corrected table, marked fitted.
    pub table: Spin73CoefficientTableOutput,
}

/// Fits the settings' parameters to the configurations' observations.
///
/// # Errors
///
/// Any error building the inputs or of the fit.
pub fn fit_truing(
    configurations: &[ConfigurationInput],
    settings: &TruingInput,
) -> Result<TruingOutput, BindingError> {
    let shots: Vec<AnyShot> = configurations
        .iter()
        .map(|c| c.shot.build())
        .collect::<Result<_, _>>()?;
    let observations: Vec<Vec<Observation>> = configurations
        .iter()
        .map(|c| c.observations.iter().map(ObservationInput::build).collect())
        .collect();
    let core: Vec<Configuration<'_, _, _, _>> = shots
        .iter()
        .zip(&observations)
        .map(|(s, o)| Configuration::new(s, o))
        .collect();
    TruingOutput::from_core(settings.build()?.fit(&core)?)
}

/// The standard errors that the configurations' observations would give
/// the settings' parameters. See
/// `openballistics::truing::Truing::expected_precision`.
///
/// # Errors
///
/// Any error building the inputs or of the core function.
pub fn expected_truing_precision(
    configurations: &[ConfigurationInput],
    settings: &TruingInput,
) -> Result<ExpectedPrecisionOutput, BindingError> {
    let shots: Vec<AnyShot> = configurations
        .iter()
        .map(|c| c.shot.build())
        .collect::<Result<_, _>>()?;
    let observations: Vec<Vec<Observation>> = configurations
        .iter()
        .map(|c| c.observations.iter().map(ObservationInput::build).collect())
        .collect();
    let core: Vec<Configuration<'_, _, _, _>> = shots
        .iter()
        .zip(&observations)
        .map(|(s, o)| Configuration::new(s, o))
        .collect();
    ExpectedPrecisionOutput::from_core(settings.build()?.expected_precision(&core)?)
}

/// The table of `spin` that carries `correction`, corrected by `value`
/// (the factor, or the shift in calibres) and marked fitted. See
/// `openballistics::truing::LiftMomentCorrection::applied_to`.
///
/// # Errors
///
/// Any error building the inputs or of the core function.
pub fn corrected_coefficient_table(
    spin: &SpinInput,
    correction: &LiftMomentCorrectionInput,
    value: f64,
) -> Result<CorrectedTableOutput, BindingError> {
    let correction = correction.build()?;
    let corrected = correction.applied_to(&spin.build()?, value)?;
    let (coefficient, table) = match correction {
        LiftMomentCorrection::LiftForceScale => {
            (CoefficientName::LiftForce, corrected.lift_force())
        }
        _ => (
            CoefficientName::OverturningMoment,
            corrected.overturning_moment(),
        ),
    };
    Ok(CorrectedTableOutput {
        coefficient,
        table: Spin73CoefficientTableOutput::from_core(
            table.ok_or(BindingError::Unsupported("lift-to-moment correction"))?,
        )?,
    })
}

/// The uncertainty of the table corrected by `value` with the standard
/// error `standard_error`, as terms of an analysis. See
/// `openballistics::truing::LiftMomentCorrection::uncertainty`.
///
/// # Errors
///
/// Any error building the correction or of the core function.
pub fn trued_coefficient_uncertainties(
    correction: &LiftMomentCorrectionInput,
    value: f64,
    standard_error: f64,
) -> Result<Vec<CoefficientTermInput>, BindingError> {
    CoefficientTermInput::from_core(&correction.build()?.uncertainty(value, standard_error)?)
}

/// Fits muzzle velocity and ballistic-coefficient scale to two velocities.
///
/// # Errors
///
/// Any error building the shot or of the fit.
pub fn ballistic_coefficient_from_velocities(
    shot: &ShotInput,
    near: VelocityAtInput,
    far: VelocityAtInput,
    uncertainty: f64,
) -> Result<TruingOutput, BindingError> {
    let pair = |v: VelocityAtInput| {
        (
            Length::from_meters(v.distance),
            Velocity::from_meters_per_second(v.velocity),
        )
    };
    TruingOutput::from_core(core_velocity_pair(
        &shot.build()?,
        pair(near),
        pair(far),
        Velocity::from_meters_per_second(uncertainty),
    )?)
}

/// A distribution of an input, SI units.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum DistributionInput {
    /// Normal.
    Normal {
        /// Mean.
        mean: f64,
        /// Standard deviation.
        standard_deviation: f64,
    },
    /// Uniform on [low, high].
    Uniform {
        /// Lower bound.
        low: f64,
        /// Upper bound.
        high: f64,
    },
}

impl DistributionInput {
    fn build<T>(&self, make: impl Fn(f64) -> T) -> Distribution<T>
    where
        T: openballistics::uncertainty::Quantity,
    {
        match *self {
            Self::Normal {
                mean,
                standard_deviation,
            } => Distribution::normal(make(mean), make(standard_deviation)),
            Self::Uniform { low, high } => Distribution::uniform(make(low), make(high)),
        }
    }
}

/// The uncertain inputs (absent: not uncertain).
#[derive(Debug, Clone, Copy, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct UncertainInputsInput {
    /// Muzzle velocity, m/s.
    #[serde(default)]
    pub muzzle_velocity: Option<DistributionInput>,
    /// Ballistic-coefficient scale factor.
    #[serde(default)]
    pub ballistic_coefficient_scale: Option<DistributionInput>,
    /// Added downrange wind, m/s.
    #[serde(default)]
    pub wind_downrange: Option<DistributionInput>,
    /// Added vertical wind, m/s.
    #[serde(default)]
    pub wind_vertical: Option<DistributionInput>,
    /// Added crossrange wind, m/s.
    #[serde(default)]
    pub wind_crossrange: Option<DistributionInput>,
    /// Site temperature, K.
    #[serde(default)]
    pub temperature: Option<DistributionInput>,
    /// Site station pressure, Pa.
    #[serde(default)]
    pub pressure: Option<DistributionInput>,
    /// Site relative humidity, fraction.
    #[serde(default)]
    pub relative_humidity: Option<DistributionInput>,
    /// Elevation error, rad.
    #[serde(default)]
    pub elevation: Option<DistributionInput>,
    /// Windage error, rad.
    #[serde(default)]
    pub windage: Option<DistributionInput>,
    /// Cant error, rad.
    #[serde(default)]
    pub cant: Option<DistributionInput>,
    /// Target distance, m.
    #[serde(default)]
    pub range: Option<DistributionInput>,
}

impl UncertainInputsInput {
    /// The core inputs.
    #[must_use]
    pub fn build(&self) -> UncertainInputs {
        let v = Velocity::from_meters_per_second;
        let a = Angle::from_radians;
        let mut u = UncertainInputs::new();
        if let Some(d) = &self.muzzle_velocity {
            u = u.with_muzzle_velocity(d.build(v));
        }
        if let Some(d) = &self.ballistic_coefficient_scale {
            u = u.with_ballistic_coefficient_scale(d.build(|x| x));
        }
        if let Some(d) = &self.wind_downrange {
            u = u.with_wind_downrange(d.build(v));
        }
        if let Some(d) = &self.wind_vertical {
            u = u.with_wind_vertical(d.build(v));
        }
        if let Some(d) = &self.wind_crossrange {
            u = u.with_wind_crossrange(d.build(v));
        }
        if let Some(d) = &self.temperature {
            u = u.with_temperature(d.build(Temperature::from_kelvin));
        }
        if let Some(d) = &self.pressure {
            u = u.with_pressure(d.build(Pressure::from_pascals));
        }
        if let Some(d) = &self.relative_humidity {
            u = u.with_relative_humidity(d.build(|x| x));
        }
        if let Some(d) = &self.elevation {
            u = u.with_elevation(d.build(a));
        }
        if let Some(d) = &self.windage {
            u = u.with_windage(d.build(a));
        }
        if let Some(d) = &self.cant {
            u = u.with_cant(d.build(a));
        }
        if let Some(d) = &self.range {
            u = u.with_range(d.build(Length::from_meters));
        }
        u
    }
}

/// The shape of a target.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum TargetShapeInput {
    /// A circle.
    Circle {
        /// Radius, m.
        radius: f64,
    },
    /// A rectangle.
    Rectangle {
        /// Width, m.
        width: f64,
        /// Height, m.
        height: f64,
    },
}

/// A target.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct TargetInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// Shape.
    pub shape: TargetShapeInput,
    /// Centre height above the line of sight, m (default 0).
    #[serde(default)]
    pub center_height: f64,
    /// Centre windage, m (default 0).
    #[serde(default)]
    pub center_windage: f64,
}

impl TargetInput {
    /// The core target.
    #[must_use]
    pub fn build(&self) -> Target {
        let shape = match self.shape {
            TargetShapeInput::Circle { radius } => TargetShape::Circle {
                radius: Length::from_meters(radius),
            },
            TargetShapeInput::Rectangle { width, height } => TargetShape::Rectangle {
                width: Length::from_meters(width),
                height: Length::from_meters(height),
            },
        };
        Target::new(Length::from_meters(self.distance), shape).with_center(
            Length::from_meters(self.center_height),
            Length::from_meters(self.center_windage),
        )
    }
}

/// Site conditions for the atmospheric inputs.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct SiteConditionsInput {
    /// Altitude, m.
    pub altitude: f64,
    /// Station pressure, Pa.
    pub pressure: f64,
    /// Temperature, K.
    pub temperature: f64,
    /// Relative humidity, fraction.
    #[serde(default)]
    pub relative_humidity: Option<f64>,
    /// Dew point, K.
    #[serde(default)]
    pub dew_point: Option<f64>,
    /// CO₂ mole fraction.
    #[serde(default)]
    pub carbon_dioxide_fraction: Option<f64>,
}

impl SiteConditionsInput {
    /// The core site conditions.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] unless exactly one humidity is given.
    pub fn build(&self) -> Result<SiteConditions, BindingError> {
        let humidity = match (self.relative_humidity, self.dew_point) {
            (Some(h), None) => Humidity::Relative(h),
            (None, Some(t)) => Humidity::DewPoint(Temperature::from_kelvin(t)),
            _ => {
                return Err(invalid(
                    "site conditions need exactly one of `relativeHumidity` or `dewPoint`",
                ));
            }
        };
        let mut c = SiteConditions::new(
            Length::from_meters(self.altitude),
            Pressure::from_pascals(self.pressure),
            Temperature::from_kelvin(self.temperature),
            humidity,
        );
        if let Some(x) = self.carbon_dioxide_fraction {
            c = c.with_carbon_dioxide_fraction(x);
        }
        Ok(c)
    }
}

/// An aerodynamic coefficient table of the spin properties.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum CoefficientName {
    /// C_lp.
    SpinDamping,
    /// C_Mα.
    OverturningMoment,
    /// C_Lα.
    LiftForce,
    /// C_Mq + C_Mα̇.
    PitchDamping,
    /// C_Mpα (the zero-yaw table and the yaw-dependent table together).
    MagnusMoment,
    /// C_Npα.
    MagnusForce,
    /// C_Dδ².
    YawDrag,
    /// C_Mα2.
    OverturningMomentYawTerm,
    /// C_Nq + C_Nα̇.
    PitchDampingForce,
}

impl CoefficientName {
    /// The name of a core coefficient, or `None` for one added to the core
    /// after this binding was written.
    #[must_use]
    pub fn from_core(kind: CoefficientKind) -> Option<Self> {
        Some(match kind {
            CoefficientKind::SpinDamping => Self::SpinDamping,
            CoefficientKind::OverturningMoment => Self::OverturningMoment,
            CoefficientKind::LiftForce => Self::LiftForce,
            CoefficientKind::PitchDamping => Self::PitchDamping,
            CoefficientKind::MagnusMoment => Self::MagnusMoment,
            CoefficientKind::MagnusForce => Self::MagnusForce,
            CoefficientKind::YawDrag => Self::YawDrag,
            CoefficientKind::OverturningMomentYawTerm => Self::OverturningMomentYawTerm,
            CoefficientKind::PitchDampingForce => Self::PitchDampingForce,
            _ => return None,
        })
    }

    /// The core coefficient.
    #[must_use]
    pub fn build(self) -> CoefficientKind {
        match self {
            Self::SpinDamping => CoefficientKind::SpinDamping,
            Self::OverturningMoment => CoefficientKind::OverturningMoment,
            Self::LiftForce => CoefficientKind::LiftForce,
            Self::PitchDamping => CoefficientKind::PitchDamping,
            Self::MagnusMoment => CoefficientKind::MagnusMoment,
            Self::MagnusForce => CoefficientKind::MagnusForce,
            Self::YawDrag => CoefficientKind::YawDrag,
            Self::OverturningMomentYawTerm => CoefficientKind::OverturningMomentYawTerm,
            Self::PitchDampingForce => CoefficientKind::PitchDampingForce,
        }
    }
}

/// Whether an uncertainty is a fraction of the coefficient or in its
/// units.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum ScaleValue {
    /// A fraction of the coefficient.
    Relative,
    /// Coefficient units.
    Absolute,
}

/// The correlation of an uncertainty across Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum AcrossMachValue {
    /// One deviate for the whole curve.
    Full,
    /// One deviate per knot.
    Independent,
}

impl AcrossMachValue {
    /// The core correlation.
    #[must_use]
    pub fn build(self) -> MachCorrelation {
        match self {
            Self::Full => MachCorrelation::Full,
            Self::Independent => MachCorrelation::Independent,
        }
    }
}

/// The distribution of the deviate of a term.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "camelCase", deny_unknown_fields)]
pub enum DeviateValue {
    /// Standard normal.
    Normal,
    /// Uniform on [low, high].
    Uniform {
        /// Lower bound.
        low: f64,
        /// Upper bound.
        high: f64,
    },
}

/// The size of an uncertainty against Mach number: a number, or
/// `[Mach, value]` knots.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum MachProfileValue {
    /// The same at every Mach number.
    Constant(f64),
    /// Knots, linear in between and undefined outside.
    Knots(Vec<(f64, f64)>),
}

/// The uncertainty of one coefficient table in a term. The same object is
/// an input of an analysis and the result of the functions that build an
/// uncertainty from a source.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CoefficientUncertaintyValue {
    /// Relative or absolute.
    pub scale: ScaleValue,
    /// The profile in Mach number.
    pub profile: MachProfileValue,
    /// The correlation across Mach number: required with knots, and
    /// "full" for a constant.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub across_mach: Option<AcrossMachValue>,
    /// The deviate (default normal).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deviate: Option<DeviateValue>,
}

impl CoefficientUncertaintyValue {
    /// The core uncertainty.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] for knots without `acrossMach`.
    pub fn build(&self) -> Result<CoefficientUncertainty, BindingError> {
        let (profile, across_mach) = match (&self.profile, self.across_mach) {
            (MachProfileValue::Constant(value), across_mach) => (
                MachProfile::constant(*value),
                across_mach.map_or(MachCorrelation::Full, AcrossMachValue::build),
            ),
            (MachProfileValue::Knots(points), Some(across_mach)) => {
                (MachProfile::knots(points), across_mach.build())
            }
            (MachProfileValue::Knots(_), None) => {
                return Err(invalid(
                    "a coefficient uncertainty with a profile of knots needs `acrossMach` \
                     (\"full\" or \"independent\")",
                ));
            }
        };
        let uncertainty = match self.scale {
            ScaleValue::Relative => CoefficientUncertainty::relative_profile(profile, across_mach),
            ScaleValue::Absolute => CoefficientUncertainty::absolute_profile(profile, across_mach),
        };
        Ok(match self.deviate {
            None | Some(DeviateValue::Normal) => uncertainty,
            Some(DeviateValue::Uniform { low, high }) => {
                uncertainty.with_deviate(Deviate::Uniform { low, high })
            }
        })
    }

    /// The object for a core uncertainty.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for a scale, correlation or deviate
    /// that has no representation here.
    pub fn from_core(uncertainty: &CoefficientUncertainty) -> Result<Self, BindingError> {
        let unsupported =
            || BindingError::Unsupported("this coefficient uncertainty has no representation");
        let profile = match uncertainty.profile().constant_value() {
            Some(value) => MachProfileValue::Constant(value),
            None => MachProfileValue::Knots(uncertainty.profile().points().to_vec()),
        };
        Ok(Self {
            scale: match uncertainty.scale() {
                openballistics::uncertainty::CoefficientScale::Relative => ScaleValue::Relative,
                openballistics::uncertainty::CoefficientScale::Absolute => ScaleValue::Absolute,
                _ => return Err(unsupported()),
            },
            profile,
            across_mach: Some(match uncertainty.across_mach() {
                MachCorrelation::Full => AcrossMachValue::Full,
                MachCorrelation::Independent => AcrossMachValue::Independent,
                _ => return Err(unsupported()),
            }),
            deviate: Some(match uncertainty.deviate() {
                Deviate::Normal => DeviateValue::Normal,
                Deviate::Uniform { low, high } => DeviateValue::Uniform { low, high },
                _ => return Err(unsupported()),
            }),
        })
    }
}

/// One coefficient of a term with its uncertainty.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CoefficientMemberInput {
    /// The coefficient.
    pub coefficient: CoefficientName,
    /// Its uncertainty.
    pub uncertainty: CoefficientUncertaintyValue,
}

/// One independent source of coefficient uncertainty: one member, or
/// several that share one deviate. The same object is an input of an
/// analysis and the result of the functions that build terms from a
/// source.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CoefficientTermInput {
    /// The members.
    pub members: Vec<CoefficientMemberInput>,
}

impl CoefficientTermInput {
    /// The objects for the terms of core coefficient uncertainties, in
    /// their order.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for a coefficient or an uncertainty
    /// that has no representation here.
    pub fn from_core(terms: &CoefficientUncertainties) -> Result<Vec<Self>, BindingError> {
        terms
            .terms()
            .iter()
            .map(|term| {
                let members = term
                    .members()
                    .iter()
                    .map(|(kind, uncertainty)| {
                        Ok(CoefficientMemberInput {
                            coefficient: CoefficientName::from_core(*kind)
                                .ok_or(BindingError::Unsupported("coefficient"))?,
                            uncertainty: CoefficientUncertaintyValue::from_core(uncertainty)?,
                        })
                    })
                    .collect::<Result<_, BindingError>>()?;
                Ok(Self { members })
            })
            .collect()
    }
}

/// What to do with a sample whose trajectory fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum FailedSamplesInput {
    /// End the analysis with the error.
    Abort,
    /// Count the failed samples.
    Count,
}

/// An uncertainty analysis.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AnalysisInput {
    /// The shot.
    pub shot: ShotInput,
    /// The target.
    pub target: TargetInput,
    /// The uncertain inputs.
    #[serde(default)]
    pub inputs: UncertainInputsInput,
    /// Site conditions for atmospheric inputs.
    #[serde(default)]
    pub site_conditions: Option<SiteConditionsInput>,
    /// Confidence level of the hit-probability intervals.
    #[serde(default)]
    pub confidence_level: Option<f64>,
    /// The uncertain coefficient tables, as terms in drawing order.
    #[serde(default)]
    pub coefficient_uncertainties: Vec<CoefficientTermInput>,
    /// What to do with a failed sample (default: abort).
    #[serde(default)]
    pub failed_samples: Option<FailedSamplesInput>,
}

impl AnalysisInput {
    /// The core coefficient uncertainties.
    fn coefficients(&self) -> Result<CoefficientUncertainties, BindingError> {
        let mut terms = CoefficientUncertainties::new();
        for term in &self.coefficient_uncertainties {
            let members = term
                .members
                .iter()
                .map(|m| Ok((m.coefficient.build(), m.uncertainty.build()?)))
                .collect::<Result<Vec<_>, BindingError>>()?;
            terms = match members.as_slice() {
                [(coefficient, uncertainty)] => terms.with(*coefficient, uncertainty.clone()),
                _ => terms.with_shared(&members),
            };
        }
        Ok(terms)
    }

    /// The coefficients of a term and, for a knot of a term that is
    /// independent across Mach number, the knot's Mach number.
    fn term_row(&self, input: Input) -> TermRow {
        let Input::CoefficientTerm { term, knot } = input else {
            return TermRow::default();
        };
        let members = self
            .coefficient_uncertainties
            .get(term)
            .map(|t| t.members.as_slice())
            .unwrap_or_default();
        let mach = match (members, knot) {
            ([member], Some(knot)) => match &member.uncertainty.profile {
                MachProfileValue::Knots(points) => {
                    // The core draws the knots in increasing Mach number,
                    // which is the order a valid profile is given in.
                    points.get(knot).map(|&(mach, _)| mach)
                }
                MachProfileValue::Constant(_) => None,
            },
            _ => None,
        };
        TermRow {
            term: Some(term),
            knot,
            mach,
            coefficients: Some(members.iter().map(|m| m.coefficient).collect()),
        }
    }

    fn run<T>(
        &self,
        f: impl FnOnce(
            &UncertaintyAnalysis<'_, AnyDrag, AnyAtmosphere, AnyWind>,
        ) -> Result<T, BindingError>,
    ) -> Result<T, BindingError> {
        let shot = self.shot.build()?;
        let mut analysis =
            UncertaintyAnalysis::new(&shot, self.target.build(), self.inputs.build());
        if let Some(site) = &self.site_conditions {
            analysis = analysis.with_site_conditions(site.build()?);
        }
        if let Some(level) = self.confidence_level {
            analysis = analysis.with_confidence_level(level);
        }
        if !self.coefficient_uncertainties.is_empty() {
            analysis = analysis.with_coefficient_uncertainties(self.coefficients()?);
        }
        if let Some(policy) = self.failed_samples {
            analysis = analysis.with_failed_samples(match policy {
                FailedSamplesInput::Abort => FailedSamples::Abort,
                FailedSamplesInput::Count => FailedSamples::Count,
            });
        }
        f(&analysis)
    }
}

/// What identifies a row of a coefficient term.
#[derive(Debug, Clone, PartialEq, Default)]
struct TermRow {
    term: Option<usize>,
    knot: Option<usize>,
    mach: Option<f64>,
    coefficients: Option<Vec<CoefficientName>>,
}

/// A point of impact, m.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ImpactOutput {
    /// Height above the line of sight, m.
    pub height: f64,
    /// Windage, m.
    pub windage: f64,
}

impl From<&Impact> for ImpactOutput {
    fn from(i: &Impact) -> Self {
        Self {
            height: i.height.meters(),
            windage: i.windage.meters(),
        }
    }
}

/// A percentile of the impacts.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PercentileOutput {
    /// The quantile, 0 to 1.
    pub quantile: f64,
    /// Height quantile, m.
    pub height: f64,
    /// Windage quantile, m.
    pub windage: f64,
}

/// The hit probability.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct HitProbabilityOutput {
    /// Hits.
    pub hits: u64,
    /// Samples.
    pub samples: u64,
    /// k/N.
    pub estimate: f64,
    /// Clopper–Pearson interval.
    pub clopper_pearson: [f64; 2],
    /// Wilson interval.
    pub wilson: [f64; 2],
    /// Confidence level.
    pub confidence_level: f64,
    /// Samples whose trajectory failed (counted as not hits).
    pub failed: u64,
}

/// A sample whose trajectory failed.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SampleFailureOutput {
    /// The number of the sample, from 0.
    pub index: usize,
    /// The kind of its error.
    pub kind: &'static str,
}

/// A successful sample that the linear theory calls unstable.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct StabilityFlagOutput {
    /// The number of the sample, from 0.
    pub index: usize,
    /// 0 < S_g ≤ 1 at the muzzle or at the target.
    pub gyroscopically_unstable: bool,
    /// The dynamic stability criterion fails at the muzzle or the target.
    pub dynamically_unstable: bool,
}

/// The fraction of failed samples.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct FailureFractionOutput {
    /// failed/N.
    pub estimate: f64,
    /// Its Clopper–Pearson interval at the confidence level.
    pub clopper_pearson: [f64; 2],
}

fn failure_kind(kind: SampleFailureKind) -> &'static str {
    match kind {
        SampleFailureKind::CoefficientPerturbation => "coefficientPerturbation",
        SampleFailureKind::GyroscopicallyUnstable => "gyroscopicallyUnstable",
        SampleFailureKind::YawOfRepose => "yawOfRepose",
        SampleFailureKind::OutOfRange => "outOfRange",
        SampleFailureKind::Integration => "integration",
        SampleFailureKind::InvalidInput => "invalidInput",
        _ => "other",
    }
}

/// The result of a Monte Carlo analysis.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MonteCarloOutput {
    /// Impacts in sampling order.
    pub impacts: Vec<ImpactOutput>,
    /// Mean impact.
    pub mean: ImpactOutput,
    /// Covariance of (height, windage), m².
    pub covariance: [[f64; 2]; 2],
    /// The hit probability.
    pub hit_probability: HitProbabilityOutput,
    /// Requested percentiles.
    pub percentiles: Vec<PercentileOutput>,
    /// Samples attempted.
    pub samples: u64,
    /// Failed samples, in sampling order.
    pub failures: Vec<SampleFailureOutput>,
    /// The sample number of each impact when some samples failed; empty
    /// when none did.
    pub sample_indices: Vec<usize>,
    /// Successful samples that the linear theory calls unstable.
    pub stability_flags: Vec<StabilityFlagOutput>,
    /// How many successful samples fail the gyroscopic criterion; absent
    /// when it was not evaluated. Zero by construction with the modified
    /// point-mass model, which rejects such a sample.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gyroscopically_unstable_samples: Option<usize>,
    /// How many successful samples fail the dynamic criterion; absent
    /// when it was not evaluated.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dynamically_unstable_samples: Option<usize>,
    /// The fraction of failed samples with its interval.
    pub failure_fraction: FailureFractionOutput,
    /// The coefficients whose table is borrowed and those whose table is
    /// estimated.
    pub coefficient_origins: CoefficientOriginsOutput,
}

fn monte_carlo_output(
    r: &MonteCarloResult,
    percentiles: &[f64],
) -> Result<MonteCarloOutput, BindingError> {
    let p = r.hit_probability;
    let (fraction, interval) = r.failure_fraction()?;
    Ok(MonteCarloOutput {
        coefficient_origins: CoefficientOriginsOutput(r.coefficient_origins),
        samples: r.samples,
        failures: r
            .failures
            .iter()
            .map(|f| SampleFailureOutput {
                index: f.index,
                kind: failure_kind(f.kind),
            })
            .collect(),
        sample_indices: r.sample_indices.clone(),
        stability_flags: r
            .stability_flags
            .iter()
            .map(|f| StabilityFlagOutput {
                index: f.index,
                gyroscopically_unstable: f.gyroscopically_unstable,
                dynamically_unstable: f.dynamically_unstable,
            })
            .collect(),
        gyroscopically_unstable_samples: r.gyroscopically_unstable_samples,
        dynamically_unstable_samples: r.dynamically_unstable_samples,
        failure_fraction: FailureFractionOutput {
            estimate: fraction,
            clopper_pearson: [interval.0, interval.1],
        },
        impacts: r.impacts.iter().map(ImpactOutput::from).collect(),
        mean: (&r.mean).into(),
        covariance: r.covariance.map(|row| row.map(|c| c.square_meters())),
        hit_probability: HitProbabilityOutput {
            hits: p.hits,
            samples: p.samples,
            estimate: p.estimate,
            clopper_pearson: [p.clopper_pearson.0, p.clopper_pearson.1],
            wilson: [p.wilson.0, p.wilson.1],
            confidence_level: p.confidence_level,
            failed: p.failed,
        },
        percentiles: percentiles
            .iter()
            .map(|&q| {
                let i = r.percentile(q)?;
                Ok(PercentileOutput {
                    quantile: q,
                    height: i.height.meters(),
                    windage: i.windage.meters(),
                })
            })
            .collect::<Result<_, BindingError>>()?,
    })
}

/// Whether a finite number is an integer (exact comparison intended).
#[allow(clippy::float_cmp)]
fn is_integer(x: f64) -> bool {
    x.trunc() == x
}

/// Largest seed accepted: integers above 2⁵³ are not exact in JavaScript.
const MAX_SEED: f64 = 9_007_199_254_740_991.0;

/// Runs a Monte Carlo analysis with `samples` samples from ChaCha20 seeded
/// with `seed`, reporting the `percentiles`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for a seed that is not an integer from 0
/// to 2⁵³ − 1 or a sample count that is not a non-negative integer, and any
/// error building the inputs or of the analysis.
pub fn monte_carlo(
    analysis: &AnalysisInput,
    samples: f64,
    seed: f64,
    percentiles: &[f64],
) -> Result<MonteCarloOutput, BindingError> {
    if !(seed.is_finite() && (0.0..=MAX_SEED).contains(&seed) && is_integer(seed)) {
        return Err(invalid("seed must be an integer from 0 to 2^53 − 1"));
    }
    if !(samples.is_finite() && samples >= 0.0 && is_integer(samples)) {
        return Err(invalid("samples must be a non-negative integer"));
    }
    analysis.run(|a| {
        let mut rng = ChaCha20Rng::seed_from_u64(seed as u64);
        let result = a.monte_carlo(samples as usize, &mut || rng.next_u64())?;
        monte_carlo_output(&result, percentiles)
    })
}

/// The name of an input.
fn input_name(input: Input) -> &'static str {
    match input {
        Input::MuzzleVelocity => "muzzleVelocity",
        Input::BallisticCoefficientScale => "ballisticCoefficientScale",
        Input::WindDownrange => "windDownrange",
        Input::WindVertical => "windVertical",
        Input::WindCrossrange => "windCrossrange",
        Input::Temperature => "temperature",
        Input::Pressure => "pressure",
        Input::RelativeHumidity => "relativeHumidity",
        Input::Elevation => "elevation",
        Input::Windage => "windage",
        Input::Cant => "cant",
        Input::Range => "range",
        Input::CoefficientTerm { .. } => "coefficientTerm",
        _ => "other",
    }
}

/// The sensitivity to one input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SensitivityOutput {
    /// The input's name.
    pub input: &'static str,
    /// Its mean, SI.
    pub mean: f64,
    /// Its standard deviation, SI.
    pub standard_deviation: f64,
    /// (∂height/∂input) σ, m.
    pub height_per_standard_deviation: f64,
    /// (∂windage/∂input) σ, m.
    pub windage_per_standard_deviation: f64,
    /// Height elasticity, when defined.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub height_elasticity: Option<f64>,
    /// Windage elasticity, when defined.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub windage_elasticity: Option<f64>,
    /// An indication of the error of the height value, m.
    pub height_difference_check: f64,
    /// An indication of the error of the windage value, m.
    pub windage_difference_check: f64,
    /// For a coefficient term: its index.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub term: Option<usize>,
    /// For a deviate of one knot: the index of the knot.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub knot: Option<usize>,
    /// For a deviate of one knot: the knot's Mach number.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mach: Option<f64>,
    /// For a coefficient term: its coefficients.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coefficients: Option<Vec<CoefficientName>>,
}

impl SensitivityOutput {
    fn new(s: &Sensitivity, row: TermRow) -> Self {
        Self {
            height_difference_check: s.height_difference_check.meters(),
            windage_difference_check: s.windage_difference_check.meters(),
            term: row.term,
            knot: row.knot,
            mach: row.mach,
            coefficients: row.coefficients,
            input: input_name(s.input),
            mean: s.mean.si_value(),
            standard_deviation: s.standard_deviation.si_value(),
            height_per_standard_deviation: s.height_per_standard_deviation.meters(),
            windage_per_standard_deviation: s.windage_per_standard_deviation.meters(),
            height_elasticity: s.height_elasticity,
            windage_elasticity: s.windage_elasticity,
        }
    }
}

/// One input's contribution to the variance.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ContributionOutput {
    /// The input's name.
    pub input: &'static str,
    /// Height variance, m².
    pub height_variance: f64,
    /// Windage variance, m².
    pub windage_variance: f64,
    /// Sum, m².
    pub total: f64,
    /// Fraction of the sum over inputs.
    pub fraction: f64,
    /// For a coefficient term: its index.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub term: Option<usize>,
    /// For a coefficient term: its coefficients.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coefficients: Option<Vec<CoefficientName>>,
}

impl ContributionOutput {
    fn new(c: &Contribution, row: TermRow) -> Self {
        Self {
            term: row.term,
            coefficients: row.coefficients,
            input: input_name(c.input),
            height_variance: c.height_variance.square_meters(),
            windage_variance: c.windage_variance.square_meters(),
            total: c.total.square_meters(),
            fraction: c.fraction,
        }
    }
}

/// The error budget.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ErrorBudgetOutput {
    /// Contributions, largest first.
    pub contributions: Vec<ContributionOutput>,
    /// Linearised height variance, m².
    pub height_variance: f64,
    /// Linearised windage variance, m².
    pub windage_variance: f64,
    /// The coefficients whose table is borrowed and those whose table is
    /// estimated.
    pub coefficient_origins: CoefficientOriginsOutput,
}

impl ErrorBudgetOutput {
    fn new(b: &ErrorBudget, analysis: &AnalysisInput) -> Self {
        Self {
            contributions: b
                .contributions
                .iter()
                .map(|c| ContributionOutput::new(c, analysis.term_row(c.input)))
                .collect(),
            height_variance: b.height_variance.square_meters(),
            windage_variance: b.windage_variance.square_meters(),
            coefficient_origins: CoefficientOriginsOutput(b.coefficient_origins),
        }
    }
}

/// The sensitivities.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn sensitivities(analysis: &AnalysisInput) -> Result<Vec<SensitivityOutput>, BindingError> {
    analysis.run(|a| {
        Ok(a.sensitivities()?
            .iter()
            .map(|s| SensitivityOutput::new(s, analysis.term_row(s.input)))
            .collect())
    })
}

/// The error budget.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn error_budget(analysis: &AnalysisInput) -> Result<ErrorBudgetOutput, BindingError> {
    analysis.run(|a| Ok(ErrorBudgetOutput::new(&a.error_budget()?, analysis)))
}

/// The impact with every input at its mean.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn nominal_impact(analysis: &AnalysisInput) -> Result<ImpactOutput, BindingError> {
    analysis.run(|a| Ok((&a.nominal_impact()?).into()))
}

/// The standard deviation of a normal distribution with the given
/// probable error.
///
/// # Errors
///
/// Any error of the core function.
pub fn standard_deviation_from_probable_error(probable_error: f64) -> Result<f64, BindingError> {
    Ok(openballistics::statistics::standard_deviation_from_probable_error(probable_error)?)
}

/// The SPIN-73 probable errors of the pitch damping coefficient as an
/// uncertainty of its table.
///
/// # Errors
///
/// Any error of the core function.
pub fn spin73_pitch_damping_uncertainty(
    across_mach: AcrossMachValue,
) -> Result<CoefficientUncertaintyValue, BindingError> {
    CoefficientUncertaintyValue::from_core(
        &openballistics::estimation::spin73::pitch_damping_uncertainty(across_mach.build())?,
    )
}

/// The SPIN-73 probable errors of the Magnus moment coefficient as an
/// uncertainty of its table.
///
/// # Errors
///
/// Any error of the core function.
pub fn spin73_magnus_moment_uncertainty(
    across_mach: AcrossMachValue,
) -> Result<CoefficientUncertaintyValue, BindingError> {
    CoefficientUncertaintyValue::from_core(
        &openballistics::estimation::spin73::magnus_moment_uncertainty(across_mach.build())?,
    )
}
