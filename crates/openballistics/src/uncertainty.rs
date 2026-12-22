// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Uncertainty analysis: Monte Carlo dispersion and hit probability,
//! sensitivities and a linearised error budget.
//!
//! This module is **experimental**: its API may change in a minor release.
//!
//! # Inputs
//!
//! [`UncertainInputs`] gives a [`Distribution`] (normal or uniform) to any
//! of the inputs listed in [`Input`]. For the muzzle velocity, the
//! ballistic-coefficient scale factor, the site temperature, pressure and
//! relative humidity, and the target distance, the distribution is that of
//! the input's value, which replaces the shot's. For the wind components and
//! the elevation, windage and cant angles, it is that of an amount added to
//! the shot's own value (a uniform wind added to the shot's wind model, an
//! aiming or cant error added to the shot's angles), so its mean is usually
//! zero. Inputs without a distribution keep the shot's values. The
//! atmospheric inputs need the site conditions they modify
//! ([`UncertaintyAnalysis::with_site_conditions`]); the shot's atmosphere
//! is then replaced by a [`crate::atmosphere::SiteAtmosphere`] built from them.
//!
//! A sampled value outside an input's valid range (for example a negative
//! relative humidity from a wide normal distribution) makes the
//! trajectory fail with that input's error. Values are never clamped or
//! redrawn. By default the first such sample ends the analysis with its
//! error; choose distributions that stay in range, such as a uniform one,
//! or have the failed samples counted (see "Failed samples" below).
//!
//! Every run is a full trajectory of the shot's own model (point mass,
//! modified point mass or six degrees of freedom) with the shot's
//! integrator, to the target distance. The impact is the point where the
//! path crosses the target plane, the plane normal to the line of sight at
//! the target distance: its height above the line of sight and its windage
//! ([`crate::trajectory::TrajectoryPoint`]).
//!
//! # Monte Carlo
//!
//! [`UncertaintyAnalysis::monte_carlo`] draws N samples from a caller's
//! [`RandomSource`]. For each sample, the inputs with a distribution are
//! drawn in the order of [`Input`] (muzzle velocity first, range last),
//! followed by the deviates of the coefficient terms in the order of the
//! terms: a
//! uniform value uses one integer from the source, a normal value two (see
//! [`crate::statistics`] for the Box–Muller transform). The same source
//! state therefore gives bit-for-bit the same results on a given target. The
//! result gives the impacts, their mean and sample covariance (divisor
//! N − 1, computed in two passes), percentiles and the hit probability.
//!
//! The hit probability is the fraction k/N of impacts inside the target
//! (boundary included), with the Clopper–Pearson exact interval (the
//! default) and the Wilson score interval at the analysis's confidence
//! level (see [`crate::statistics`] for their derivations). The intervals
//! express the Monte Carlo sampling uncertainty only: the model and the
//! input distributions are taken as exact.
//!
//! # Sensitivities and error budget
//!
//! [`UncertaintyAnalysis::sensitivities`] gives the derivative of the
//! impact height and windage with respect to each uncertain input, scaled
//! by the input's standard deviation (the first-order change of the impact
//! per standard deviation, a length), at the
//! point where every input is at its mean, by central differences with the
//! step h = 10⁻³ σ (σ the input's standard deviation; (b − a)/√12 for a
//! uniform distribution on [a, b]). The truncation error is of relative
//! order (h/σ)² = 10⁻⁶ of the second-order variation over one σ. Where the
//! input is a value (not an added amount), the elasticity
//! (∂y/∂x)(x/y) is also given.
//!
//! [`UncertaintyAnalysis::error_budget`] ranks the inputs by their
//! linearised contribution (∂y/∂x_i)² σ_i² to the variance of the height
//! and windage, which for independent inputs sum to the linearised
//! variance. [`ErrorBudget::variance_ratio`] compares that with a Monte
//! Carlo estimate: a ratio far from 1 shows that the impact is not linear in
//! the inputs over their spread.
//!
//! Every [`Sensitivity`] carries an indication of the error of its
//! central difference, formed from the three impacts already computed. An
//! input with a very weak effect (a change of micrometres per standard
//! deviation) can have a difference of the size of the integration noise
//! with the default integrator tolerances; the indication shows it.
//!
//! A sensitivity is a derivative, and the impact is not differentiable in
//! every input everywhere. The case that arises here: a table with the
//! shape-preserving cubic interpolation
//! ([`crate::drag::Interpolation::MonotoneCubic`]) computes the slope of
//! the curve at each node from the node values by rules that switch, and
//! wherever a rule switches the interpolated curve is continuous in the
//! node values but has different derivatives with respect to them on the
//! two sides. With δ the secants (differences of neighbouring node values
//! over the differences of their Mach numbers) and h the widths of the
//! intervals, the switches are:
//!
//! - at an interior node, where one of its two secants is zero (the node
//!   equals a neighbour): the slope is the weighted harmonic mean of the
//!   two secants where they agree in sign and zero otherwise;
//! - at an end node, where the end secant is zero (the two end nodes are
//!   equal), and where the slope of the parabola through the three end
//!   nodes is zero at the end, (2h₀ + h₁) δ₀ = h₀ δ₁: the end slope is that
//!   of the parabola, and is set to zero when its sign differs from the
//!   end secant's;
//! - at an end node whose two secants differ in sign, where the parabola's
//!   slope equals three times the end secant, to which it is limited.
//!
//! None of these needs equal nodes except the first two; a table of
//! distinct, monotone values can sit exactly on the third. A term moves
//! the nodes relative to one another, and so can change which rule
//! applies, unless it is a fully correlated relative term with a constant
//! profile (which scales every secant alike). The slope of a node enters
//! the curve in the two intervals beside it.
//!
//! Where the centre of the analysis lies on a switch, the central
//! difference gives the mean of the two one-sided derivatives, and the
//! indication above is half their difference: it is as large as the
//! asymmetry, and says that no single derivative exists. The error budget
//! built from such a row is correspondingly unreliable. **The indication
//! sees only the step of the difference**, 10⁻³ of a standard deviation on
//! each side of the centre: a switch that lies within a standard
//! deviation or so of the centre but outside that step is not shown by
//! it, although samples of a Monte Carlo analysis cross it; the
//! comparison of the error budget with a Monte Carlo variance
//! ([`ErrorBudget::variance_ratio`]) is then the check. A table with
//! linear interpolation has no such points.
//!
//! # Uncertain coefficient tables
//!
//! [`UncertaintyAnalysis::with_coefficient_uncertainties`] makes the
//! aerodynamic coefficient tables of the projectile's
//! [`SpinProperties`](crate::stability::SpinProperties) uncertain, so that
//! the spin drift of the modified point-mass and six-degree-of-freedom
//! models is a band and not a single number. The zero-yaw drag is not one
//! of those tables: its uncertainty is the ballistic-coefficient scale
//! above.
//!
//! The uncertainty of a table is a sum of terms
//! ([`CoefficientUncertainties`]). Each term has
//!
//! - a scale: a fraction of the coefficient or coefficient units
//!   ([`CoefficientScale`]);
//! - a profile s(M) in Mach number: a constant, or values at knots with
//!   linear interpolation between them and nothing outside them
//!   ([`MachProfile`]);
//! - a correlation across Mach number ([`MachCorrelation`]): `Full`, one
//!   random deviate u for the whole curve, w(M) = u s(M), for a systematic
//!   error of an estimate; or `Independent`, one deviate per knot, for the
//!   scatter of separately measured values. The two differ in the result
//!   by a factor of about √n for n knots that matter to the flight, so the
//!   choice must follow from what the quoted uncertainty is;
//! - a deviate: standard normal (the profile is a standard deviation) or
//!   uniform on an interval, for a bound ([`Deviate`]).
//!
//! The perturbation acts on the node values of the table: a node C becomes
//! C (1 + Σ w) + Σ w, the first sum over its relative terms and the second
//! over its absolute ones. The table keeps its Mach
//! numbers and its interpolation, so its Mach range never changes. A term
//! may be shared by several coefficients, which then move together with
//! one deviate ([`CoefficientUncertainties::with_shared`]); terms are
//! mutually independent, and independent of the scalar inputs. A term on a
//! table that the shot's model does not use is allowed and has no effect:
//! the point-mass model uses none of them, the modified point-mass model
//! uses the spin damping, lift force and overturning moment (and, by its
//! yaw-of-repose formula, the Magnus force and Magnus moment, and the yaw
//! drag and the yaw term of the overturning moment when given), and the
//! six-degree-of-freedom model uses all nine.
//!
//! In the modified point-mass model with the classical yaw of repose and
//! no yaw-dependent table, the path depends on the lift force and
//! overturning moment coefficients only through their ratio (the yaw of
//! repose of McCoy (9.57) is inversely proportional to C_Mα and the lift of
//! (9.59) proportional to C_Lα times it). A common relative error of both
//! therefore changes nothing, while the same error applied to each
//! independently would show a spread: errors of the two from one source
//! belong in one shared term.
//!
//! Where a figure comes from a source, the normal distribution is this
//! library's assumption unless the source states it (see, for example,
//! [`crate::estimation::spin73::pitch_damping_uncertainty`]).
//!
//! ## What the band is not
//!
//! The result is the spread of the trajectory model's output under the
//! stated distributions of its inputs. It contains no error of the model
//! itself (the quasi-steady yaw of repose, the linear aerodynamics, the
//! interpolation between table nodes). There is no uncertainty of the
//! Mach numbers of the nodes, of the dependence on the angle of attack
//! beyond one common change per Mach row, of the mass properties or of the
//! twist; no distribution other than normal and uniform; and no
//! correlation between a coefficient and a scalar input.
//!
//! # Failed samples
//!
//! A sample fails when the shot's trajectory model returns an error for it,
//! exactly as it would for a shot computed directly; the analysis adds no
//! validity rule of its own. [`FailedSamples::Abort`] (the default) ends
//! the analysis at the first one. With [`FailedSamples::Count`] the run
//! completes: failures are listed by sample number and kind, a failed
//! sample counts as not a hit, and the mean, covariance and percentiles
//! are those of the samples that succeeded, conditional on success (see
//! [`MonteCarloResult`] and [`HitProbability`]).
//!
//! What is computed at the centre (every input and deviate at its mean)
//! differs between the two. Under `Count` the impact at the centre is
//! computed before any sample, and its failure ends the analysis with
//! that error: a configuration that fails at its centre is an input
//! error, not a statistical event. Under `Abort` a Monte Carlo analysis
//! computes the samples only, as it always has: the centre is not
//! evaluated, so a configuration that fails at its centre but none of
//! whose drawn samples fails returns a result.
//! [`UncertaintyAnalysis::nominal_impact`],
//! [`UncertaintyAnalysis::sensitivities`] and
//! [`UncertaintyAnalysis::error_budget`] always evaluate the centre and
//! return its error, under either setting.
//!
//! # Stability flags
//!
//! With uncertain coefficient tables, samples that succeed but that the
//! linear theory of yawing motion calls unstable are listed
//! ([`StabilityFlag`]). The criteria are formed from the **zero-yaw
//! coefficients at the muzzle and at the target only**: a sample that is
//! unstable only between the two is not flagged. A criterion that cannot
//! be formed is reported as not evaluated, not as passed
//! ([`MonteCarloResult::dynamically_unstable_samples`] is `None`): the
//! dynamic criterion needs the pitch damping and Magnus moment tables as
//! well as the lift force and overturning moment.
//!
//! A flag reports the linear criterion, not a failed trajectory, and a
//! projectile can fail the criterion in every sample and still fly. In
//! McCoy's worked example of the .308 in, 168 grain match bullet
//! (*Modern Exterior Ballistics*, §10.11) the gyroscopic stability factor
//! is 1.70 and the dynamic stability factor 0.1147, for which the
//! criterion (10.114) asks for a gyroscopic stability factor above 4.6:
//! the zero-yaw coefficients call the bullet dynamically unstable. Its
//! six-degree-of-freedom trajectory (§9.5, Example 9.1) shows the slow
//! mode growing, from a coning amplitude of 1.7° at 200 yd to 5.0° at
//! 900 yd, which McCoy attributes to the nonlinear Magnus moment (a limit
//! cycle) and not to gyroscopic instability. With such coefficients
//! every sample, or nearly every one, is flagged.
//!
//! The gyroscopic count can be positive only with the point-mass and
//! six-degree-of-freedom models. The modified point-mass model itself
//! rejects a state with a gyroscopic stability factor of 1 or less, so
//! such a sample fails (and is counted as a failure, or ends the
//! analysis) instead of being flagged: with that model
//! [`MonteCarloResult::gyroscopically_unstable_samples`] is `Some(0)` by
//! construction, or `None`, and is not a finding.

use alloc::vec::Vec;

use crate::atmosphere::{Atmosphere, Humidity, SiteConditions};
use crate::drag::DragModel;
use crate::error::Error;
use crate::stability::CoefficientOrigins;
pub use crate::statistics::RandomSource;
use crate::statistics::{
    check_level, clopper_pearson_interval, normal_deviate, uniform_deviate, wilson_interval,
};
use crate::trajectory::{LinearCheck, Shot, Variation, Wind, WindModel};

mod coefficients;

use crate::units::{Angle, Area, Length, Pressure, Temperature, Velocity};
pub(crate) use coefficients::NodePerturbation;
pub use coefficients::{
    CoefficientScale, CoefficientTerm, CoefficientUncertainties, CoefficientUncertainty, Deviate,
    MachCorrelation, MachProfile,
};

/// Relative size of the central-difference steps of the sensitivities.
const SENSITIVITY_STEP: f64 = 1e-3;

mod sealed {
    pub trait Sealed {}
}

/// A quantity a [`Distribution`] can describe: a dimensionless number or
/// one of the unit types used by [`UncertainInputs`].
pub trait Quantity: Copy + sealed::Sealed {
    /// The value in SI units.
    fn to_si(self) -> f64;
    /// The quantity from a value in SI units.
    fn from_si(value: f64) -> Self;
}

macro_rules! quantity {
    ($t:ty, $get:ident, $make:path) => {
        impl sealed::Sealed for $t {}
        impl Quantity for $t {
            fn to_si(self) -> f64 {
                self.$get()
            }
            fn from_si(value: f64) -> Self {
                $make(value)
            }
        }
    };
}

impl sealed::Sealed for f64 {}
impl Quantity for f64 {
    fn to_si(self) -> f64 {
        self
    }
    fn from_si(value: f64) -> Self {
        value
    }
}
quantity!(Length, meters, Length::from_meters);
quantity!(
    Velocity,
    meters_per_second,
    Velocity::from_meters_per_second
);
quantity!(Angle, radians, Angle::from_radians);
quantity!(Temperature, kelvin, Temperature::from_kelvin);
quantity!(Pressure, pascals, Pressure::from_pascals);

/// A probability distribution of an uncertain input.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Distribution<T> {
    /// The normal distribution with this mean and standard deviation
    /// (finite, positive).
    Normal {
        /// The mean.
        mean: T,
        /// The standard deviation.
        standard_deviation: T,
    },
    /// The uniform distribution on [low, high] (finite, low < high).
    Uniform {
        /// The lower bound.
        low: T,
        /// The upper bound.
        high: T,
    },
}

impl<T: Quantity> Distribution<T> {
    /// A normal distribution.
    #[must_use]
    pub fn normal(mean: T, standard_deviation: T) -> Self {
        Self::Normal {
            mean,
            standard_deviation,
        }
    }

    /// A uniform distribution on [low, high].
    #[must_use]
    pub fn uniform(low: T, high: T) -> Self {
        Self::Uniform { low, high }
    }

    fn si(&self) -> SiDistribution {
        match *self {
            Self::Normal {
                mean,
                standard_deviation,
            } => SiDistribution::Normal(mean.to_si(), standard_deviation.to_si()),
            Self::Uniform { low, high } => SiDistribution::Uniform(low.to_si(), high.to_si()),
        }
    }
}

/// A distribution in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
enum SiDistribution {
    Normal(f64, f64),
    Uniform(f64, f64),
}

impl SiDistribution {
    fn check(&self, input: Input) -> Result<(), Error> {
        let ok = match *self {
            Self::Normal(mean, sd) => mean.is_finite() && sd.is_finite() && sd > 0.0,
            Self::Uniform(low, high) => low.is_finite() && high.is_finite() && low < high,
        };
        if ok {
            Ok(())
        } else {
            Err(Error::InvalidParameter {
                parameter: input.name(),
                value: match *self {
                    Self::Normal(_, sd) => sd,
                    Self::Uniform(low, _) => low,
                },
                expected: "a normal distribution with finite mean and finite, positive standard \
                           deviation, or a uniform distribution with finite bounds, low < high",
            })
        }
    }

    fn mean(&self) -> f64 {
        match *self {
            Self::Normal(mean, _) => mean,
            Self::Uniform(low, high) => 0.5 * (low + high),
        }
    }

    fn standard_deviation(&self) -> f64 {
        match *self {
            Self::Normal(_, sd) => sd,
            // Variance of the uniform distribution: (b − a)²/12.
            Self::Uniform(low, high) => (high - low) / libm::sqrt(12.0),
        }
    }

    fn sample<R: RandomSource + ?Sized>(&self, source: &mut R) -> f64 {
        match *self {
            Self::Normal(mean, sd) => mean + sd * normal_deviate(source),
            Self::Uniform(low, high) => low + (high - low) * uniform_deviate(source),
        }
    }
}

/// An uncertain input, in the order in which Monte Carlo samples are drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Input {
    /// Muzzle velocity (value), m/s.
    MuzzleVelocity,
    /// Ballistic-coefficient scale factor (value, dimensionless; 1 is the
    /// shot's own ballistic coefficient).
    BallisticCoefficientScale,
    /// Downrange wind added to the shot's wind, m/s.
    WindDownrange,
    /// Vertical (upward) wind added to the shot's wind, m/s.
    WindVertical,
    /// Crossrange wind (toward the right) added to the shot's wind, m/s.
    WindCrossrange,
    /// Site temperature (value), K.
    Temperature,
    /// Site station pressure (value), Pa.
    Pressure,
    /// Site relative humidity (value, fraction from 0 to 1).
    RelativeHumidity,
    /// Error added to the bore elevation, rad.
    Elevation,
    /// Error added to the bore windage angle, rad.
    Windage,
    /// Error added to the cant, rad.
    Cant,
    /// Target distance along the line of sight (value), m.
    Range,
    /// A random deviate of a term of the uncertain coefficient tables
    /// ([`CoefficientUncertainties`]), dimensionless. The deviates are
    /// drawn after every other input, in the order of the terms.
    CoefficientTerm {
        /// The index of the term, in the order in which the terms were
        /// added.
        term: usize,
        /// For a term that is independent across Mach number
        /// ([`MachCorrelation::Independent`]), the index of the knot whose
        /// deviate this is, in increasing Mach number; `None` for the
        /// single deviate of any other term, and in an
        /// [`ErrorBudget`], where a term is one row.
        knot: Option<usize>,
    },
}

/// Every scalar input, in drawing order.
const INPUTS: [Input; 12] = [
    Input::MuzzleVelocity,
    Input::BallisticCoefficientScale,
    Input::WindDownrange,
    Input::WindVertical,
    Input::WindCrossrange,
    Input::Temperature,
    Input::Pressure,
    Input::RelativeHumidity,
    Input::Elevation,
    Input::Windage,
    Input::Cant,
    Input::Range,
];

impl Input {
    /// The position of a scalar input in [`INPUTS`]; `None` for a deviate
    /// of a coefficient term.
    fn index(self) -> Option<usize> {
        match self {
            Self::MuzzleVelocity => Some(0),
            Self::BallisticCoefficientScale => Some(1),
            Self::WindDownrange => Some(2),
            Self::WindVertical => Some(3),
            Self::WindCrossrange => Some(4),
            Self::Temperature => Some(5),
            Self::Pressure => Some(6),
            Self::RelativeHumidity => Some(7),
            Self::Elevation => Some(8),
            Self::Windage => Some(9),
            Self::Cant => Some(10),
            Self::Range => Some(11),
            Self::CoefficientTerm { .. } => None,
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::MuzzleVelocity => "muzzle velocity distribution",
            Self::BallisticCoefficientScale => "ballistic coefficient scale distribution",
            Self::WindDownrange => "downrange wind distribution",
            Self::WindVertical => "vertical wind distribution",
            Self::WindCrossrange => "crossrange wind distribution",
            Self::Temperature => "temperature distribution",
            Self::Pressure => "pressure distribution",
            Self::RelativeHumidity => "relative humidity distribution",
            Self::Elevation => "elevation error distribution",
            Self::Windage => "windage error distribution",
            Self::Cant => "cant error distribution",
            Self::Range => "range distribution",
            Self::CoefficientTerm { .. } => "coefficient uncertainty term",
        }
    }

    /// Whether the distribution is of the input's value (not of an amount
    /// added to the shot's).
    fn is_value(self) -> bool {
        matches!(
            self,
            Self::MuzzleVelocity
                | Self::BallisticCoefficientScale
                | Self::Temperature
                | Self::Pressure
                | Self::RelativeHumidity
                | Self::Range
        )
    }

    fn is_atmospheric(self) -> bool {
        matches!(
            self,
            Self::Temperature | Self::Pressure | Self::RelativeHumidity
        )
    }
}

/// The distributions of the uncertain inputs (see the module
/// documentation for what each describes).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct UncertainInputs {
    distributions: [Option<SiDistribution>; 12],
}

impl UncertainInputs {
    /// No uncertain inputs.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn set(mut self, input: Input, distribution: SiDistribution) -> Self {
        if let Some(slot) = input.index().and_then(|i| self.distributions.get_mut(i)) {
            *slot = Some(distribution);
        }
        self
    }

    /// The muzzle velocity.
    #[must_use]
    pub fn with_muzzle_velocity(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::MuzzleVelocity, d.si())
    }

    /// The ballistic-coefficient scale factor (mean usually 1).
    #[must_use]
    pub fn with_ballistic_coefficient_scale(self, d: Distribution<f64>) -> Self {
        self.set(Input::BallisticCoefficientScale, d.si())
    }

    /// A downrange wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_downrange(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindDownrange, d.si())
    }

    /// A vertical wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_vertical(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindVertical, d.si())
    }

    /// A crossrange wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_crossrange(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindCrossrange, d.si())
    }

    /// The site temperature.
    #[must_use]
    pub fn with_temperature(self, d: Distribution<Temperature>) -> Self {
        self.set(Input::Temperature, d.si())
    }

    /// The site station pressure.
    #[must_use]
    pub fn with_pressure(self, d: Distribution<Pressure>) -> Self {
        self.set(Input::Pressure, d.si())
    }

    /// The site relative humidity (fraction from 0 to 1).
    #[must_use]
    pub fn with_relative_humidity(self, d: Distribution<f64>) -> Self {
        self.set(Input::RelativeHumidity, d.si())
    }

    /// An error added to the bore elevation.
    #[must_use]
    pub fn with_elevation(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Elevation, d.si())
    }

    /// An error added to the bore windage angle.
    #[must_use]
    pub fn with_windage(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Windage, d.si())
    }

    /// An error added to the cant.
    #[must_use]
    pub fn with_cant(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Cant, d.si())
    }

    /// The target distance along the line of sight.
    #[must_use]
    pub fn with_range(self, d: Distribution<Length>) -> Self {
        self.set(Input::Range, d.si())
    }

    /// The inputs that have a distribution, in drawing order.
    pub fn inputs(&self) -> impl Iterator<Item = Input> + '_ {
        INPUTS
            .iter()
            .copied()
            .filter(|i| self.distribution(*i).is_some())
    }

    fn distribution(&self, input: Input) -> Option<SiDistribution> {
        input
            .index()
            .and_then(|i| self.distributions.get(i).copied())
            .flatten()
    }

    fn present(&self) -> impl Iterator<Item = (Input, SiDistribution)> + '_ {
        INPUTS
            .iter()
            .filter_map(|&i| self.distribution(i).map(|d| (i, d)))
    }
}

/// The shape of a target, centred on its aim point.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum TargetShape {
    /// A circle of this radius.
    Circle {
        /// The radius.
        radius: Length,
    },
    /// A rectangle of this width (horizontal) and height.
    Rectangle {
        /// The full width.
        width: Length,
        /// The full height.
        height: Length,
    },
}

/// A target in the plane normal to the line of sight.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Target {
    /// Distance along the line of sight (the nominal value if the range is
    /// uncertain).
    pub distance: Length,
    /// The target's shape.
    pub shape: TargetShape,
    /// Height of the target's centre above the line of sight.
    pub center_height: Length,
    /// Windage (to the right) of the target's centre.
    pub center_windage: Length,
}

impl Target {
    /// A target at `distance`, centred on the line of sight.
    #[must_use]
    pub fn new(distance: Length, shape: TargetShape) -> Self {
        Self {
            distance,
            shape,
            center_height: Length::from_meters(0.0),
            center_windage: Length::from_meters(0.0),
        }
    }

    /// Moves the centre to `height` above and `windage` to the right of the
    /// line of sight.
    #[must_use]
    pub fn with_center(mut self, height: Length, windage: Length) -> Self {
        self.center_height = height;
        self.center_windage = windage;
        self
    }

    fn check(&self) -> Result<(), Error> {
        let positive = |parameter: &'static str, v: Length| {
            let x = v.meters();
            if x.is_finite() && x > 0.0 {
                Ok(())
            } else {
                Err(Error::InvalidParameter {
                    parameter,
                    value: x,
                    expected: "a finite, positive length (m)",
                })
            }
        };
        positive("target distance", self.distance)?;
        match self.shape {
            TargetShape::Circle { radius } => positive("target radius", radius)?,
            TargetShape::Rectangle { width, height } => {
                positive("target width", width)?;
                positive("target height", height)?;
            }
        }
        for (parameter, v) in [
            ("target centre height", self.center_height),
            ("target centre windage", self.center_windage),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter,
                    value: v.meters(),
                    expected: "a finite length (m)",
                });
            }
        }
        Ok(())
    }

    /// Whether an impact is inside the target (boundary included).
    #[must_use]
    pub fn contains(&self, impact: &Impact) -> bool {
        let dh = impact.height.meters() - self.center_height.meters();
        let dw = impact.windage.meters() - self.center_windage.meters();
        match self.shape {
            TargetShape::Circle { radius } => {
                let r = radius.meters();
                dh * dh + dw * dw <= r * r
            }
            TargetShape::Rectangle { width, height } => {
                libm::fabs(dw) <= 0.5 * width.meters() && libm::fabs(dh) <= 0.5 * height.meters()
            }
        }
    }
}

/// A point of impact in the target plane.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Impact {
    /// Height above the line of sight.
    pub height: Length,
    /// Windage, to the right of the line of sight.
    pub windage: Length,
}

/// The hit probability estimated by Monte Carlo.
///
/// `estimate` is k/N: the fraction of the N samples attempted whose
/// trajectory succeeded and whose impact is inside the target. The
/// intervals are those of a binomial proportion with k successes in N
/// trials, and express the Monte Carlo sampling error of that proportion
/// only.
///
/// With [`FailedSamples::Count`] a sample whose trajectory failed is
/// counted as not a hit: the model cannot vouch for a hit it could not
/// compute. k/N then estimates the probability that a shot is computed
/// **and** hits, which is no greater than the probability of a hit under
/// the stated input distributions. Within the sample, k/N and
/// (k + `failed`)/N are the smallest and the largest fraction of hits
/// that the failed samples leave possible (none of them a hit, all of
/// them hits); they bracket the estimate that would have been obtained
/// had every trajectory been computable, and are not bounds of the
/// probability itself, which the intervals address only for the
/// proportion k/N.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct HitProbability {
    /// The number of hits k.
    pub hits: u64,
    /// The number of samples N attempted, failed ones included.
    pub samples: u64,
    /// The estimate k/N.
    pub estimate: f64,
    /// The Clopper–Pearson exact interval (the default interval).
    pub clopper_pearson: (f64, f64),
    /// The Wilson score interval.
    pub wilson: (f64, f64),
    /// The confidence level of the intervals.
    pub confidence_level: f64,
    /// The number of samples whose trajectory failed (always zero with
    /// [`FailedSamples::Abort`]).
    #[cfg_attr(feature = "serde", serde(default))]
    pub failed: u64,
}

impl HitProbability {
    /// The default interval (Clopper–Pearson).
    #[must_use]
    pub fn interval(&self) -> (f64, f64) {
        self.clopper_pearson
    }
}

/// What an analysis does with a sample whose trajectory fails.
///
/// A sample fails when the trajectory model of the shot returns an error
/// for it, for the same reasons as for a shot computed directly: a sampled
/// input outside its valid range, a projectile that the modified
/// point-mass model finds gyroscopically unstable or with too large a yaw
/// of repose, a Mach number outside a table, an integration that cannot
/// continue (as when a six-degree-of-freedom sample tumbles), or a
/// perturbed coefficient table that cannot be built. The analysis adds no
/// validity rule of its own.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum FailedSamples {
    /// The first failed sample ends the analysis with its error (the
    /// default). Nothing is dropped. A Monte Carlo analysis computes the
    /// samples only: the impact with every input at its mean is not
    /// evaluated, so a configuration that fails there, but for none of
    /// the samples drawn, returns a result.
    #[default]
    Abort,
    /// Failed samples are counted and the analysis completes. The impact
    /// with every input at its mean is computed first, and its failure
    /// still ends the analysis: a configuration that fails at its centre
    /// is an input error, not a statistical event. The statistics of the
    /// impacts are then conditional on the trajectory succeeding (see
    /// [`MonteCarloResult`]). To see the full error of a failure, run the
    /// same analysis with [`FailedSamples::Abort`], which stops at the
    /// first one.
    Count,
}

/// Why the trajectory of a sample failed, by the kind of its error.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum SampleFailureKind {
    /// A perturbed coefficient table could not be built
    /// ([`Error::CoefficientPerturbationInvalid`]).
    CoefficientPerturbation,
    /// The modified point-mass model found the projectile gyroscopically
    /// unstable ([`Error::GyroscopicallyUnstable`]).
    GyroscopicallyUnstable,
    /// The yaw of repose was beyond the shot's limit or did not converge
    /// ([`Error::YawOfReposeTooLarge`], [`Error::YawOfReposeNotConverged`]).
    YawOfRepose,
    /// A model was evaluated outside its range: Mach number, angle of
    /// attack, altitude, wind height, drag correction, gravity height or
    /// temperature.
    OutOfRange,
    /// The integration could not continue: step size, step count, a state
    /// that is not finite, a projectile no longer moving downrange, an
    /// event that could not be located, or motion held on a boundary.
    Integration,
    /// A sampled input or a table was invalid, or data were missing
    /// ([`Error::InvalidParameter`] and the like).
    InvalidInput,
    /// Any other error.
    Other,
}

impl SampleFailureKind {
    fn of(error: &Error) -> Self {
        match error {
            Error::CoefficientPerturbationInvalid { .. } => Self::CoefficientPerturbation,
            Error::GyroscopicallyUnstable { .. } => Self::GyroscopicallyUnstable,
            Error::YawOfReposeTooLarge { .. } | Error::YawOfReposeNotConverged { .. } => {
                Self::YawOfRepose
            }
            Error::MachOutOfRange { .. }
            | Error::DragCorrectionOutOfRange { .. }
            | Error::AltitudeOutOfRange { .. }
            | Error::WindHeightOutOfRange { .. }
            | Error::TemperatureOutOfRange { .. }
            | Error::YawOutOfRange { .. }
            | Error::GravityHeightOutOfRange { .. } => Self::OutOfRange,
            Error::NotMovingDownrange { .. }
            | Error::StepSizeTooSmall { .. }
            | Error::NonFiniteState { .. }
            | Error::BandBoundaryReversal { .. }
            | Error::TooManySteps { .. }
            | Error::EventNotConverged { .. }
            | Error::WindBoundarySliding { .. } => Self::Integration,
            Error::InvalidParameter { .. }
            | Error::InvalidDragTable { .. }
            | Error::InvalidCoefficientTable { .. }
            | Error::MissingProjectileData { .. } => Self::InvalidInput,
            _ => Self::Other,
        }
    }
}

/// A sample whose trajectory failed, under [`FailedSamples::Count`].
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct SampleFailure {
    /// The number of the sample, from 0, in sampling order.
    pub index: usize,
    /// The kind of its error.
    pub kind: SampleFailureKind,
}

/// A sample whose trajectory succeeded but which the linear theory of
/// yawing motion (R. L. McCoy, *Modern Exterior Ballistics*, Ch. 10) calls
/// unstable at the muzzle or at the target.
///
/// Such a sample is a valid output of its trajectory model and stays in
/// the statistics: the modified point-mass model computes a quasi-steady
/// yaw of repose whether or not the yawing motion is damped, and the
/// six-degree-of-freedom model integrates an unstable motion as it does a
/// stable one. The flag reports the linear criterion, not a failed
/// trajectory.
///
/// The criteria use the zero-yaw coefficients of the sample's (perturbed)
/// tables at two points only, the muzzle and the target. A sample that is
/// unstable only between them is not flagged. A projectile whose
/// zero-yaw coefficients fail the dynamic criterion is flagged in
/// essentially every sample although it flies: McCoy's .308 in, 168 grain
/// match bullet has S_g = 1.70 where its S_d = 0.1147 asks for more than
/// 4.6 (§10.11, with (10.114)), and its slow mode grows to a limit cycle
/// that McCoy attributes to the nonlinear Magnus moment (§9.5,
/// Example 9.1). With the modified point-mass model the gyroscopic field
/// is never `true`: that model rejects such a sample, which is then a
/// failure and not a flag.
///
/// A field is `true` only where its criterion was formed and fails. Where
/// a criterion cannot be formed (see
/// [`MonteCarloResult::dynamically_unstable_samples`]) it is `false` here
/// without having been evaluated; the counts of the result make the
/// distinction.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct StabilityFlag {
    /// The number of the sample, from 0, in sampling order.
    pub index: usize,
    /// The gyroscopic stability factor S_g = P²/(4M) (McCoy (10.85)) is
    /// positive and at most 1 at the muzzle or at the target.
    pub gyroscopically_unstable: bool,
    /// McCoy's dynamic stability criterion, H > 0 (10.108) and
    /// 4M/P² < S_d (2 − S_d) (10.110), fails at the muzzle or at the
    /// target ([`crate::stability::LinearStability::is_dynamically_stable`]).
    pub dynamically_unstable: bool,
}

/// The result of a Monte Carlo analysis.
///
/// With [`FailedSamples::Count`] and at least one failed sample, the
/// impacts, their mean, covariance and percentiles describe the samples
/// whose trajectories succeeded: they are **conditional on the trajectory
/// model accepting the sample**, not statistics of the stated input
/// distributions as a whole. A large [failure
/// fraction](Self::failure_fraction) means that the stated uncertainty
/// reaches outside what the model can compute, not that the result is
/// precise.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct MonteCarloResult {
    /// The impact of every sample whose trajectory succeeded, in sampling
    /// order.
    pub impacts: Vec<Impact>,
    /// The mean impact (of the successful samples).
    pub mean: Impact,
    /// The sample covariance matrix of (height, windage) of the successful
    /// samples, with divisor n − 1 for n of them.
    pub covariance: [[Area; 2]; 2],
    /// The hit probability.
    pub hit_probability: HitProbability,
    /// The number of samples attempted, failed ones included: the same
    /// number as [`HitProbability::samples`] of `hit_probability`, repeated
    /// here because the failure fraction and the sample numbers refer to
    /// it.
    #[cfg_attr(feature = "serde", serde(default))]
    pub samples: u64,
    /// The samples whose trajectory failed, in sampling order (empty with
    /// [`FailedSamples::Abort`]).
    #[cfg_attr(feature = "serde", serde(default))]
    pub failures: Vec<SampleFailure>,
    /// The sample number of each entry of `impacts`, when some samples
    /// failed; empty when none did (impact i is then sample i).
    #[cfg_attr(feature = "serde", serde(default))]
    pub sample_indices: Vec<usize>,
    /// The successful samples in which a criterion of the linear theory
    /// was formed and fails at the muzzle or at the target, in sampling
    /// order (see [`StabilityFlag`] for what a flag does and does not
    /// say). The criteria are evaluated only in an analysis with uncertain
    /// coefficient tables. An empty list does not by itself show that
    /// every sample is stable: see the two counts below.
    #[cfg_attr(feature = "serde", serde(default))]
    pub stability_flags: Vec<StabilityFlag>,
    /// The number of successful samples whose gyroscopic stability factor
    /// is positive and at most 1 at the muzzle or at the target, or `None`
    /// if the criterion was **not evaluated**.
    ///
    /// A sample counts as evaluated when the factor was formed at both
    /// points, or was formed at one of them and is at most 1 there (the
    /// sample is then flagged whatever the other point would have said).
    /// The count is `Some` when every successful sample was evaluated in
    /// that sense, and `None` otherwise: when the analysis has no
    /// uncertain coefficient table (the criteria are then not formed at
    /// all), or when some successful sample has a point at which the
    /// factor could not be formed and no point at which it fails. The
    /// factor cannot be formed without a spin rate (the projectile has no
    /// spin damping table and the model is not the six-degree-of-freedom
    /// one), without an overturning moment table covering the Mach
    /// number, where that coefficient is zero, or without air density.
    ///
    /// `Some(0)` says that the factor was formed at both points of every
    /// successful sample and exceeded 1 (or was negative) each time. With
    /// the modified point-mass model that is so by construction, since
    /// the model rejects a factor of 1 or less: only the point-mass and
    /// six-degree-of-freedom models can give a positive count.
    #[cfg_attr(feature = "serde", serde(default))]
    pub gyroscopically_unstable_samples: Option<usize>,
    /// The number of successful samples in which the dynamic stability
    /// criterion fails at the muzzle or at the target, or `None` if it was
    /// **not evaluated**, in the same sense as for the gyroscopic count.
    /// Besides what the gyroscopic factor needs, the criterion needs the
    /// lift force, pitch damping and Magnus moment tables, covering the
    /// Mach number; without any one of them it is never formed.
    #[cfg_attr(feature = "serde", serde(default))]
    pub dynamically_unstable_samples: Option<usize>,
    /// Which aerodynamic coefficient tables of the shot's projectile are
    /// borrowed from another projectile or estimated by a method of this
    /// library, and which a fit has corrected
    /// ([`Shot::coefficient_origins`]). The samples perturb the
    /// values of the tables, not their origins, so this holds for every
    /// sample.
    ///
    /// **Experimental.**
    #[cfg_attr(feature = "serde", serde(default))]
    pub coefficient_origins: CoefficientOrigins,
}

impl MonteCarloResult {
    /// The fraction of the samples whose trajectory failed, failed/N, with
    /// its Clopper–Pearson exact interval at the confidence level of the
    /// analysis.
    ///
    /// # Errors
    ///
    /// Any error of [`clopper_pearson_interval`].
    pub fn failure_fraction(&self) -> Result<(f64, (f64, f64)), Error> {
        let failed = self.hit_probability.failed;
        let interval =
            clopper_pearson_interval(failed, self.samples, self.hit_probability.confidence_level)?;
        Ok((failed as f64 / self.samples as f64, interval))
    }

    /// The standard deviation of the impact height.
    #[must_use]
    pub fn height_standard_deviation(&self) -> Length {
        let [[hh, _], _] = self.covariance;
        Length::from_meters(libm::sqrt(hh.square_meters()))
    }

    /// The standard deviation of the impact windage.
    #[must_use]
    pub fn windage_standard_deviation(&self) -> Length {
        let [_, [_, ww]] = self.covariance;
        Length::from_meters(libm::sqrt(ww.square_meters()))
    }

    /// The q-quantile (0 ≤ q ≤ 1) of the height and of the windage, each
    /// taken separately: linear interpolation between order statistics,
    /// x_(⌊h⌋) + (h − ⌊h⌋)(x_(⌊h⌋+1) − x_(⌊h⌋)) with h = (N − 1)q
    /// (definition 7 of R. J. Hyndman and Y. Fan, "Sample quantiles in
    /// statistical packages", *Am. Stat.* 50 (1996) 361–365).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless 0 ≤ q ≤ 1.
    pub fn percentile(&self, q: f64) -> Result<Impact, Error> {
        if !(0.0..=1.0).contains(&q) {
            return Err(Error::InvalidParameter {
                parameter: "quantile",
                value: q,
                expected: "a number from 0 to 1",
            });
        }
        let quantile = |mut values: Vec<f64>| {
            values.sort_by(f64::total_cmp);
            let h = (values.len().saturating_sub(1)) as f64 * q;
            let lower = libm::floor(h);
            let i = lower as usize;
            let a = values.get(i).copied().unwrap_or(0.0);
            let b = values.get(i + 1).copied().unwrap_or(a);
            a + (h - lower) * (b - a)
        };
        Ok(Impact {
            height: Length::from_meters(quantile(
                self.impacts.iter().map(|i| i.height.meters()).collect(),
            )),
            windage: Length::from_meters(quantile(
                self.impacts.iter().map(|i| i.windage.meters()).collect(),
            )),
        })
    }
}

/// The value of an uncertain input, in the unit of its kind (see
/// [`Input`]). A temperature standard deviation is a temperature
/// difference in kelvin.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum InputValue {
    /// A speed (muzzle velocity, wind components).
    Velocity(Velocity),
    /// A temperature.
    Temperature(Temperature),
    /// A pressure.
    Pressure(Pressure),
    /// An angle (elevation, windage and cant errors).
    Angle(Angle),
    /// A length (target distance).
    Length(Length),
    /// A dimensionless number (ballistic-coefficient scale, relative
    /// humidity, the random deviate of a coefficient term).
    Dimensionless(f64),
}

impl InputValue {
    fn of(input: Input, si: f64) -> Self {
        match input {
            Input::MuzzleVelocity
            | Input::WindDownrange
            | Input::WindVertical
            | Input::WindCrossrange => Self::Velocity(Velocity::from_meters_per_second(si)),
            Input::Temperature => Self::Temperature(Temperature::from_kelvin(si)),
            Input::Pressure => Self::Pressure(Pressure::from_pascals(si)),
            Input::Elevation | Input::Windage | Input::Cant => Self::Angle(Angle::from_radians(si)),
            Input::Range => Self::Length(Length::from_meters(si)),
            Input::BallisticCoefficientScale
            | Input::RelativeHumidity
            | Input::CoefficientTerm { .. } => Self::Dimensionless(si),
        }
    }

    /// The value in the SI unit of its variant: m/s, K, Pa, rad, m, or the
    /// number itself.
    #[must_use]
    pub fn si_value(&self) -> f64 {
        match *self {
            Self::Velocity(v) => v.meters_per_second(),
            Self::Temperature(t) => t.kelvin(),
            Self::Pressure(p) => p.pascals(),
            Self::Angle(a) => a.radians(),
            Self::Length(l) => l.meters(),
            Self::Dimensionless(x) => x,
        }
    }
}

/// The sensitivity of the impact to one input.
///
/// For a deviate of a coefficient term ([`Input::CoefficientTerm`]) the
/// input is the term's random deviate u: `mean` and `standard_deviation`
/// are those of u (0 and 1 for a normal deviate), and the values per
/// standard deviation are (∂y/∂u) σ_u. For a fully correlated relative term
/// with a constant profile σ that is the change of the impact when the
/// whole table is scaled by 1 + σ. The rows of a term that is independent
/// across Mach number, one per knot, show how the impact depends on the
/// coefficient along Mach number, including whether the sign changes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Sensitivity {
    /// The input.
    pub input: Input,
    /// The input's mean.
    pub mean: InputValue,
    /// The input's standard deviation.
    pub standard_deviation: InputValue,
    /// (∂(impact height)/∂(input)) σ: the change of the impact height per
    /// standard deviation of the input, to first order.
    pub height_per_standard_deviation: Length,
    /// (∂(impact windage)/∂(input)) σ, as for the height.
    pub windage_per_standard_deviation: Length,
    /// (∂h/∂x)(x/h) at the mean, for inputs that are values; `None` for
    /// added amounts, or where x or h is zero.
    pub height_elasticity: Option<f64>,
    /// (∂w/∂x)(x/w) at the mean, as for the height.
    pub windage_elasticity: Option<f64>,
    /// An indication of the error of `height_per_standard_deviation`:
    /// σ |y₊ − 2y₀ + y₋| / (x₊ − x₋), from the impacts y₊, y₋ at the two
    /// ends of the difference step and y₀ at the mean (no further
    /// trajectories). It is not a bound. With δ the rounding and
    /// step-selection noise of one impact and h = 10⁻³ σ the half step, it
    /// is about √6 δ σ/(2h) + (h/2)|y″|σ²: some √3 times the noise error of
    /// the value, plus 5 × 10⁻⁴ of the second-order variation |y″|σ² over
    /// one σ. A check that is not small beside the value means that the
    /// value is limited by integration noise (tighten the shot's
    /// integrator tolerances), that the impact is strongly non-linear in
    /// the input, or that it has no derivative there: at a kink, with
    /// one-sided derivatives s₊ and s₋, the value is σ(s₊ + s₋)/2 and this
    /// check σ|s₊ − s₋|/2 (see the module documentation for where a table
    /// with shape-preserving cubic interpolation has one). The check sees
    /// only the step of the difference, ±10⁻³ σ about the mean: a kink
    /// farther from the mean than that, even well within one σ, does not
    /// show in it.
    #[cfg_attr(feature = "serde", serde(default = "zero_length"))]
    pub height_difference_check: Length,
    /// The same indication for `windage_per_standard_deviation`.
    #[cfg_attr(feature = "serde", serde(default = "zero_length"))]
    pub windage_difference_check: Length,
}

#[cfg(feature = "serde")]
fn zero_length() -> Length {
    Length::from_meters(0.0)
}

/// One input's share of the linearised impact variance.
///
/// A term of the uncertain coefficient tables is one row, with
/// `input` = [`Input::CoefficientTerm`] and `knot: None`: the sum of
/// (∂y/∂u_j)² σ_u² over its deviates. The coefficients of a shared term
/// appear together in that one row and cannot be told apart: their
/// contributions do not add, since one deviate moves them all.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Contribution {
    /// The input.
    pub input: Input,
    /// (∂h/∂x)² σ²: its share of the variance of the impact height.
    pub height_variance: Area,
    /// (∂w/∂x)² σ²: its share of the variance of the impact windage.
    pub windage_variance: Area,
    /// The sum of both: the contribution to the mean square miss distance
    /// from the mean impact.
    pub total: Area,
    /// `total` as a fraction of the sum over all inputs.
    pub fraction: f64,
}

/// The linearised error budget.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ErrorBudget {
    /// The contributions, largest first.
    pub contributions: Vec<Contribution>,
    /// The linearised variance of the impact height.
    pub height_variance: Area,
    /// The linearised variance of the impact windage.
    pub windage_variance: Area,
    /// Which aerodynamic coefficient tables of the shot's projectile are
    /// borrowed from another projectile or estimated by a method of this
    /// library, and which a fit has corrected
    /// ([`Shot::coefficient_origins`]).
    ///
    /// **Experimental.**
    #[cfg_attr(feature = "serde", serde(default))]
    pub coefficient_origins: CoefficientOrigins,
}

impl ErrorBudget {
    /// The ratios of the linearised variances of height and windage to the
    /// sample variances of a Monte Carlo result. Ratios near 1 show that the
    /// impact is close to linear in the inputs over their spread. A ratio is
    /// `None` where the sample variance is zero (for example the windage
    /// when no input moves the impact sideways).
    #[must_use]
    pub fn variance_ratio(&self, monte_carlo: &MonteCarloResult) -> (Option<f64>, Option<f64>) {
        let ratio = |linear: Area, sample: Area| {
            let s = sample.square_meters();
            (s > 0.0).then(|| linear.square_meters() / s)
        };
        let [[hh, _], [_, ww]] = monte_carlo.covariance;
        (
            ratio(self.height_variance, hh),
            ratio(self.windage_variance, ww),
        )
    }
}

/// An uncertainty analysis of a shot at a target.
#[derive(Debug, Clone)]
pub struct UncertaintyAnalysis<'s, D, A, W> {
    shot: &'s Shot<D, A, W>,
    target: Target,
    inputs: UncertainInputs,
    coefficients: CoefficientUncertainties,
    site: Option<SiteConditions>,
    confidence_level: f64,
    failed_samples: FailedSamples,
}

/// An impact with the linear-theory checks of its trajectory at the muzzle
/// and at the target, when they were asked for.
struct Outcome {
    impact: Impact,
    check: LinearCheck,
}

impl<'s, D: DragModel, A: Atmosphere, W: WindModel> UncertaintyAnalysis<'s, D, A, W> {
    /// An analysis of `shot` at `target` with the uncertain `inputs` and a
    /// confidence level of 0.95.
    #[must_use]
    pub fn new(shot: &'s Shot<D, A, W>, target: Target, inputs: UncertainInputs) -> Self {
        Self {
            shot,
            target,
            inputs,
            coefficients: CoefficientUncertainties::new(),
            site: None,
            confidence_level: 0.95,
            failed_samples: FailedSamples::Abort,
        }
    }

    /// The uncertain aerodynamic coefficient tables of the projectile's
    /// spin properties (default: none). See the module documentation.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_coefficient_uncertainties(
        mut self,
        coefficients: CoefficientUncertainties,
    ) -> Self {
        self.coefficients = coefficients;
        self
    }

    /// What a Monte Carlo run does with a sample whose trajectory fails
    /// (default: [`FailedSamples::Abort`]). Sensitivities and the error
    /// budget are evaluated at the means, where a failure is always an
    /// error.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_failed_samples(mut self, policy: FailedSamples) -> Self {
        self.failed_samples = policy;
        self
    }

    /// The site conditions for the atmospheric inputs: the shot's
    /// atmosphere is replaced by a site atmosphere built from them (with any
    /// uncertain temperature, pressure or relative humidity replaced by its
    /// sampled value).
    #[must_use]
    pub fn with_site_conditions(mut self, conditions: SiteConditions) -> Self {
        self.site = Some(conditions);
        self
    }

    /// The confidence level of the hit-probability intervals, strictly
    /// between 0 and 1 (default 0.95).
    #[must_use]
    pub fn with_confidence_level(mut self, level: f64) -> Self {
        self.confidence_level = level;
        self
    }

    fn check(&self) -> Result<(), Error> {
        self.target.check()?;
        check_level(self.confidence_level)?;
        for (input, d) in self.inputs.present() {
            d.check(input)?;
            if input.is_atmospheric() && self.site.is_none() {
                return Err(Error::InvalidParameter {
                    parameter: input.name(),
                    value: d.mean(),
                    expected: "site conditions (with_site_conditions) to modify when the \
                               temperature, pressure or humidity is uncertain",
                });
            }
        }
        if !self.coefficients.is_empty() {
            self.coefficients.check(self.shot.projectile().spin())?;
        }
        Ok(())
    }

    /// The impact with every input in `values` (SI, indexed by input; `None`
    /// keeps the shot's value) and the deviates of the coefficient terms in
    /// `deviates` (in drawing order).
    fn impact(&self, values: &[Option<f64>; 12], deviates: &[f64]) -> Result<Impact, Error> {
        Ok(self.outcome(values, deviates, false)?.impact)
    }

    /// The impact, and with `checks` the linear-theory checks at the muzzle
    /// and at the target combined. Asking for the muzzle (a range of zero
    /// reports the initial state) does not change the steps taken, so the
    /// impact is the same with and without `checks`.
    fn outcome(
        &self,
        values: &[Option<f64>; 12],
        deviates: &[f64],
        checks: bool,
    ) -> Result<Outcome, Error> {
        let value = |input: Input| input.index().and_then(|i| values.get(i).copied()).flatten();
        let mut variation = Variation::nominal(self.shot);
        if !self.coefficients.is_empty() {
            variation.coefficient_perturbations = self.coefficients.perturbations(deviates);
        }
        if let Some(v) = value(Input::MuzzleVelocity) {
            variation.muzzle_velocity = Velocity::from_meters_per_second(v);
        }
        if let Some(k) = value(Input::BallisticCoefficientScale) {
            variation.ballistic_coefficient_scale = k;
        }
        let wind = |input| Velocity::from_meters_per_second(value(input).unwrap_or(0.0));
        variation.added_wind = Wind::new(
            wind(Input::WindDownrange),
            wind(Input::WindVertical),
            wind(Input::WindCrossrange),
        );
        if let Some(mut site) = self.site {
            if let Some(t) = value(Input::Temperature) {
                site.temperature = Temperature::from_kelvin(t);
            }
            if let Some(p) = value(Input::Pressure) {
                site.pressure = Pressure::from_pascals(p);
            }
            if let Some(h) = value(Input::RelativeHumidity) {
                site.humidity = Humidity::Relative(h);
            }
            variation.site = Some(site);
        }
        let angle = |input| Angle::from_radians(value(input).unwrap_or(0.0));
        variation.elevation = self.shot.elevation() + angle(Input::Elevation);
        variation.windage = self.shot.windage() + angle(Input::Windage);
        variation.cant = self.shot.cant() + angle(Input::Cant);
        let distance = value(Input::Range).map_or(self.target.distance, Length::from_meters);
        let shot = self.shot.varied(&variation)?;
        let unreached = Error::InvalidParameter {
            parameter: "target distance",
            value: distance.meters(),
            expected: "a distance reached by the trajectory",
        };
        if checks {
            // The muzzle and the target; a target at the muzzle is one
            // point.
            let muzzle = [Length::from_meters(0.0), distance];
            let ranges = if distance.meters() > 0.0 {
                muzzle.get(..)
            } else {
                muzzle.get(1..)
            }
            .unwrap_or_default();
            let (points, flags) = shot.trajectory_with_linear_checks(ranges)?;
            let point = points.last().ok_or(unreached)?;
            let mut each = flags.iter().copied();
            let first = each.next().unwrap_or_default();
            let check = each.fold(first, LinearCheck::with);
            return Ok(Outcome {
                impact: Impact {
                    height: point.height_above_line_of_sight,
                    windage: point.windage,
                },
                check,
            });
        }
        let table = shot.trajectory(&[distance])?;
        let point = table.first().ok_or(unreached)?;
        Ok(Outcome {
            impact: Impact {
                height: point.height_above_line_of_sight,
                windage: point.windage,
            },
            check: LinearCheck::default(),
        })
    }

    /// The values with every uncertain input at its mean.
    fn means(&self) -> [Option<f64>; 12] {
        let mut values = [None; 12];
        for (input, d) in self.inputs.present() {
            if let Some(slot) = input.index().and_then(|i| values.get_mut(i)) {
                *slot = Some(d.mean());
            }
        }
        values
    }

    /// The deviates of the coefficient terms, each at its mean.
    fn mean_deviates(&self) -> Vec<f64> {
        self.coefficients
            .deviates()
            .map(|(_, _, deviate)| deviate.mean())
            .collect()
    }

    /// Which aerodynamic coefficient tables of the shot's projectile are
    /// borrowed from another projectile or estimated by a method of this
    /// library, and which a fit has corrected
    /// ([`Shot::coefficient_origins`]). It is the record that a
    /// [`MonteCarloResult`] and an [`ErrorBudget`] of this analysis carry,
    /// and the one to read for the results that are plain numbers and
    /// carry none: [`nominal_impact`](Self::nominal_impact) and
    /// [`sensitivities`](Self::sensitivities). The terms of the analysis
    /// change the values of a table in a sample, never its origin.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn coefficient_origins(&self) -> CoefficientOrigins {
        self.shot.coefficient_origins()
    }

    /// The impact with every uncertain input at its mean, and every
    /// deviate of a coefficient term at its mean. With a uniform deviate
    /// whose mean is not zero (a one-sided bound), the coefficient table at
    /// the centre is not the projectile's own, and this impact differs from
    /// the shot's own trajectory.
    ///
    /// The result is plain numbers and carries no record of where the
    /// projectile's coefficient tables come from: read
    /// [`UncertaintyAnalysis::coefficient_origins`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for an invalid target,
    /// distribution, coefficient term or confidence level, or atmospheric
    /// inputs without site conditions,
    /// [`Error::MissingProjectileData`] for a coefficient term whose table
    /// the projectile does not have, and any error of the trajectory.
    pub fn nominal_impact(&self) -> Result<Impact, Error> {
        self.check()?;
        self.impact(&self.means(), &self.mean_deviates())
    }

    /// Runs `samples` Monte Carlo samples (at least 2) drawn from `source`.
    ///
    /// For each sample every random number is drawn before its trajectory
    /// is computed: the scalar inputs in the order of [`Input`], then the
    /// deviates of the coefficient terms in the order of the terms (within
    /// a term that is independent across Mach number, its knots in
    /// increasing Mach number). A failed sample therefore never shifts the
    /// random numbers of the samples after it.
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::nominal_impact`], and
    /// [`Error::InvalidParameter`] for fewer than 2 samples. With
    /// [`FailedSamples::Abort`] (the default) any sample whose trajectory
    /// fails ends the analysis with that error. With
    /// [`FailedSamples::Count`] the analysis fails only if the impact at
    /// the means fails, or if fewer than 2 samples succeed
    /// ([`Error::InvalidParameter`]).
    pub fn monte_carlo<R: RandomSource + ?Sized>(
        &self,
        samples: usize,
        source: &mut R,
    ) -> Result<MonteCarloResult, Error> {
        self.check()?;
        if samples < 2 {
            return Err(Error::InvalidParameter {
                parameter: "number of samples",
                value: samples as f64,
                expected: "at least 2 samples",
            });
        }
        let count = self.failed_samples == FailedSamples::Count;
        if count {
            // A configuration that fails at its centre is an input error.
            self.impact(&self.means(), &self.mean_deviates())?;
        }
        let present: Vec<(Input, SiDistribution)> = self.inputs.present().collect();
        // The linear-theory checks are made only when a coefficient table
        // is uncertain; other analyses run exactly as without them.
        let checks = !self.coefficients.is_empty();
        // Reserve no more than a modest amount up front: a huge sample
        // count grows the vector as it fills instead of failing at once.
        let mut impacts = Vec::with_capacity(samples.min(1 << 16));
        let mut indices = Vec::new();
        let mut failures = Vec::new();
        let mut stability_flags: Vec<StabilityFlag> = Vec::new();
        let (mut gyroscopic_evaluated, mut dynamic_evaluated) = (0_usize, 0_usize);
        let mut hits = 0_u64;
        for index in 0..samples {
            let mut values = [None; 12];
            for (input, d) in &present {
                if let Some(slot) = input.index().and_then(|i| values.get_mut(i)) {
                    *slot = Some(d.sample(source));
                }
            }
            let deviates = self.coefficients.draw(source);
            let outcome = match self.outcome(&values, &deviates, checks) {
                Ok(outcome) => outcome,
                Err(error) if count => {
                    failures.push(SampleFailure {
                        index,
                        kind: SampleFailureKind::of(&error),
                    });
                    continue;
                }
                Err(error) => return Err(error),
            };
            if self.target.contains(&outcome.impact) {
                hits += 1;
            }
            let gyroscopic = outcome.check.gyroscopically_unstable;
            let dynamic = outcome.check.dynamically_unstable;
            gyroscopic_evaluated += usize::from(gyroscopic.is_some());
            dynamic_evaluated += usize::from(dynamic.is_some());
            if gyroscopic == Some(true) || dynamic == Some(true) {
                stability_flags.push(StabilityFlag {
                    index,
                    gyroscopically_unstable: gyroscopic == Some(true),
                    dynamically_unstable: dynamic == Some(true),
                });
            }
            impacts.push(outcome.impact);
            indices.push(index);
        }
        if impacts.len() < 2 {
            return Err(Error::InvalidParameter {
                parameter: "number of samples whose trajectory succeeded",
                value: impacts.len() as f64,
                expected: "at least 2 (run with FailedSamples::Abort to see the error of the \
                           first failed sample)",
            });
        }
        if failures.is_empty() {
            indices = Vec::new();
        }
        let successful = impacts.len();
        let n = impacts.len() as f64;
        let mean_h = impacts.iter().map(|i| i.height.meters()).sum::<f64>() / n;
        let mean_w = impacts.iter().map(|i| i.windage.meters()).sum::<f64>() / n;
        let (mut shh, mut sww, mut shw) = (0.0, 0.0, 0.0);
        for i in &impacts {
            let dh = i.height.meters() - mean_h;
            let dw = i.windage.meters() - mean_w;
            shh += dh * dh;
            sww += dw * dw;
            shw += dh * dw;
        }
        let d = n - 1.0;
        let trials = samples as u64;
        let hit_probability = HitProbability {
            hits,
            samples: trials,
            estimate: hits as f64 / samples as f64,
            clopper_pearson: clopper_pearson_interval(hits, trials, self.confidence_level)?,
            wilson: wilson_interval(hits, trials, self.confidence_level)?,
            confidence_level: self.confidence_level,
            failed: failures.len() as u64,
        };
        Ok(MonteCarloResult {
            impacts,
            mean: Impact {
                height: Length::from_meters(mean_h),
                windage: Length::from_meters(mean_w),
            },
            covariance: [
                [
                    Area::from_square_meters(shh / d),
                    Area::from_square_meters(shw / d),
                ],
                [
                    Area::from_square_meters(shw / d),
                    Area::from_square_meters(sww / d),
                ],
            ],
            hit_probability,
            samples: trials,
            failures,
            sample_indices: indices,
            gyroscopically_unstable_samples: (gyroscopic_evaluated == successful).then(|| {
                stability_flags
                    .iter()
                    .filter(|f| f.gyroscopically_unstable)
                    .count()
            }),
            dynamically_unstable_samples: (dynamic_evaluated == successful).then(|| {
                stability_flags
                    .iter()
                    .filter(|f| f.dynamically_unstable)
                    .count()
            }),
            stability_flags,
            coefficient_origins: self.shot.coefficient_origins(),
        })
    }

    /// The sensitivity of the impact to each uncertain input, in drawing
    /// order: the scalar inputs, then one row for every random deviate of
    /// the coefficient terms (see [`Sensitivity`]). Two trajectories per
    /// row, plus one at the means.
    ///
    /// The result is plain numbers and carries no record of where the
    /// projectile's coefficient tables come from: read
    /// [`UncertaintyAnalysis::coefficient_origins`].
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::nominal_impact`]; a trajectory that
    /// fails is an error whatever the setting for failed samples.
    pub fn sensitivities(&self) -> Result<Vec<Sensitivity>, Error> {
        self.check()?;
        let means = self.means();
        let mean_deviates = self.mean_deviates();
        let nominal = self.impact(&means, &mean_deviates)?;
        // σ |y₊ − 2y₀ + y₋| / (x₊ − x₋).
        let check = |plus: f64, minus: f64, centre: f64, sd: f64, width: f64| {
            Length::from_meters(sd * libm::fabs(plus - 2.0 * centre + minus) / width)
        };
        let mut result = Vec::new();
        for (input, d) in self.inputs.present() {
            let (mean, sd) = (d.mean(), d.standard_deviation());
            let h = SENSITIVITY_STEP * sd;
            let mut plus = means;
            let mut minus = means;
            let (up, down) = (mean + h, mean - h);
            if let Some(i) = input.index() {
                if let (Some(p), Some(m)) = (plus.get_mut(i), minus.get_mut(i)) {
                    *p = Some(up);
                    *m = Some(down);
                }
            }
            let width = up - down;
            let a = self.impact(&plus, &mean_deviates)?;
            let b = self.impact(&minus, &mean_deviates)?;
            let dh = (a.height.meters() - b.height.meters()) / width;
            let dw = (a.windage.meters() - b.windage.meters()) / width;
            let elasticity = |derivative: f64, y: f64| {
                (input.is_value() && mean != 0.0 && y != 0.0).then(|| derivative * mean / y)
            };
            result.push(Sensitivity {
                input,
                mean: InputValue::of(input, mean),
                standard_deviation: InputValue::of(input, sd),
                height_per_standard_deviation: Length::from_meters(dh * sd),
                windage_per_standard_deviation: Length::from_meters(dw * sd),
                height_elasticity: elasticity(dh, nominal.height.meters()),
                windage_elasticity: elasticity(dw, nominal.windage.meters()),
                height_difference_check: check(
                    a.height.meters(),
                    b.height.meters(),
                    nominal.height.meters(),
                    sd,
                    width,
                ),
                windage_difference_check: check(
                    a.windage.meters(),
                    b.windage.meters(),
                    nominal.windage.meters(),
                    sd,
                    width,
                ),
            });
        }
        // The deviates of the coefficient terms: the same central
        // difference, with respect to the unit deviate u about its mean,
        // with the step h = 10⁻³ σ_u.
        for (position, (term, knot, deviate)) in self.coefficients.deviates().enumerate() {
            let (mean, sd) = (deviate.mean(), deviate.standard_deviation());
            let h = SENSITIVITY_STEP * sd;
            let (up, down) = (mean + h, mean - h);
            let mut plus = mean_deviates.clone();
            let mut minus = mean_deviates.clone();
            if let (Some(p), Some(m)) = (plus.get_mut(position), minus.get_mut(position)) {
                *p = up;
                *m = down;
            }
            let width = up - down;
            let a = self.impact(&means, &plus)?;
            let b = self.impact(&means, &minus)?;
            let dh = (a.height.meters() - b.height.meters()) / width;
            let dw = (a.windage.meters() - b.windage.meters()) / width;
            let input = Input::CoefficientTerm { term, knot };
            result.push(Sensitivity {
                input,
                mean: InputValue::of(input, mean),
                standard_deviation: InputValue::of(input, sd),
                height_per_standard_deviation: Length::from_meters(dh * sd),
                windage_per_standard_deviation: Length::from_meters(dw * sd),
                height_elasticity: None,
                windage_elasticity: None,
                height_difference_check: check(
                    a.height.meters(),
                    b.height.meters(),
                    nominal.height.meters(),
                    sd,
                    width,
                ),
                windage_difference_check: check(
                    a.windage.meters(),
                    b.windage.meters(),
                    nominal.windage.meters(),
                    sd,
                    width,
                ),
            });
        }
        Ok(result)
    }

    /// The linearised error budget, largest contribution first: one row
    /// for every scalar input and one for every coefficient term (the sum
    /// over the term's deviates, see [`Contribution`]). The totals are the
    /// plain sums of the rows, which is valid because the scalar inputs and
    /// the terms are mutually independent. The budget is of variances about
    /// the impact at the means; a deviate with a mean that is not zero
    /// shifts that centre and does not appear as a row of its own.
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::sensitivities`].
    pub fn error_budget(&self) -> Result<ErrorBudget, Error> {
        let sensitivities = self.sensitivities()?;
        let mut contributions: Vec<Contribution> = Vec::new();
        for s in &sensitivities {
            let h = s.height_per_standard_deviation.meters();
            let w = s.windage_per_standard_deviation.meters();
            // The deviates of one coefficient term are gathered in one row.
            let input = match s.input {
                Input::CoefficientTerm { term, .. } => Input::CoefficientTerm { term, knot: None },
                other => other,
            };
            match contributions.last_mut() {
                Some(row)
                    if row.input == input && matches!(input, Input::CoefficientTerm { .. }) =>
                {
                    row.height_variance =
                        Area::from_square_meters(row.height_variance.square_meters() + h * h);
                    row.windage_variance =
                        Area::from_square_meters(row.windage_variance.square_meters() + w * w);
                    row.total = Area::from_square_meters(
                        row.height_variance.square_meters() + row.windage_variance.square_meters(),
                    );
                }
                _ => contributions.push(Contribution {
                    input,
                    height_variance: Area::from_square_meters(h * h),
                    windage_variance: Area::from_square_meters(w * w),
                    total: Area::from_square_meters(h * h + w * w),
                    fraction: 0.0,
                }),
            }
        }
        let height_variance: f64 = contributions
            .iter()
            .map(|c| c.height_variance.square_meters())
            .sum();
        let windage_variance: f64 = contributions
            .iter()
            .map(|c| c.windage_variance.square_meters())
            .sum();
        let total = height_variance + windage_variance;
        for c in &mut contributions {
            c.fraction = if total > 0.0 {
                c.total.square_meters() / total
            } else {
                0.0
            };
        }
        contributions.sort_by(|a, b| b.total.square_meters().total_cmp(&a.total.square_meters()));
        Ok(ErrorBudget {
            contributions,
            height_variance: Area::from_square_meters(height_variance),
            windage_variance: Area::from_square_meters(windage_variance),
            coefficient_origins: self.shot.coefficient_origins(),
        })
    }
}
