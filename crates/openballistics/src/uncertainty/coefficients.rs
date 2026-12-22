// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Uncertain aerodynamic coefficient tables: the terms that describe the
//! uncertainty of a table of [`SpinProperties`], their validation, the
//! drawing of their random deviates and the node values they produce. See
//! the [module documentation](super) for the model.

use alloc::vec::Vec;

use crate::error::Error;
use crate::stability::{CoefficientKind, NodeChange, SpinProperties};
use crate::statistics::{RandomSource, normal_deviate, uniform_deviate};

/// Whether an uncertainty is a fraction of the coefficient or is in the
/// coefficient's own units.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum CoefficientScale {
    /// A fraction of each node's value: the node C becomes C (1 + w).
    /// Suits a quoted percentage. It has no effect where the coefficient
    /// is zero, so it does not suit a coefficient that changes sign.
    Relative,
    /// In the units of the coefficient (dimensionless): the node C becomes
    /// C + w. Suits a residual or a scatter quoted as a coefficient value,
    /// and a coefficient that passes through zero.
    Absolute,
}

/// How the error of a coefficient at one Mach number is related to its
/// error at another.
///
/// The two choices describe different situations and give different
/// results: for a flight that depends on n comparably weighted knots, the
/// spread of the output with [`Independent`](Self::Independent) is about
/// 1/√n of the spread with [`Full`](Self::Full). Using the wrong one
/// therefore misstates the result by about √n: `Independent` understates a
/// systematic error, `Full` overstates a random scatter. No intermediate
/// correlation is offered, because it needs a correlation length in Mach
/// number that no source of this library states.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum MachCorrelation {
    /// One random deviate u for the whole term: the perturbation at Mach M
    /// is w(M) = u s(M), with s the profile. The whole curve is too high or
    /// too low together. This is a systematic error: of an estimation
    /// method, of a scaling from another projectile, of a calibration.
    Full,
    /// One random deviate u_j for every knot of the profile, mutually
    /// independent: w(m_j) = u_j s_j at knot j, and linear in Mach number
    /// between two knots. This is round-to-round scatter of measured
    /// values, each knot a separate measurement. Between two knots at the
    /// fraction t of the way, the perturbation is
    /// (1 − t) u_a s_a + t u_b s_b, whose variance for equal s is
    /// s² ((1 − t)² + t²): down to half of s² at the midpoint. That is a
    /// consequence of the linear blend, not a statement about the
    /// coefficient there. Needs a profile given by knots and a term of a
    /// single coefficient.
    Independent,
}

/// The distribution of the random deviate u of a term.
///
/// **Experimental.**
///
/// With the `serde` feature, deserialization refuses a uniform deviate
/// whose bounds are not finite with low < high and a finite width.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "DeviateData")
)]
#[non_exhaustive]
pub enum Deviate {
    /// A standard normal deviate (mean 0, standard deviation 1): the
    /// profile is then a standard deviation. The Box–Muller deviates of
    /// [`crate::statistics`] do not exceed about 8.57 in magnitude.
    Normal,
    /// A deviate uniform on [low, high] (finite, low < high, with a finite
    /// width high − low): the profile
    /// is then the size of one unit of the deviate. With low = 0 and
    /// high = 1 and a bound as the profile, the coefficient lies between
    /// its tabulated value and that value changed by the bound, every
    /// value in between being equally likely; that it is uniform is then
    /// the caller's assumption. The mean of the deviate is (low + high)/2,
    /// so unless low = −high the centre of the analysis is not the
    /// tabulated coefficient.
    Uniform {
        /// The lower bound.
        low: f64,
        /// The upper bound.
        high: f64,
    },
}

/// The serialized form of a [`Deviate`], before validation: the same
/// names as the enum itself.
#[cfg(feature = "serde")]
#[derive(serde::Deserialize)]
#[serde(rename = "Deviate")]
enum DeviateData {
    Normal,
    Uniform { low: f64, high: f64 },
}

#[cfg(feature = "serde")]
impl TryFrom<DeviateData> for Deviate {
    type Error = Error;
    fn try_from(data: DeviateData) -> Result<Self, Error> {
        let deviate = match data {
            DeviateData::Normal => Self::Normal,
            DeviateData::Uniform { low, high } => Self::Uniform { low, high },
        };
        deviate.check()?;
        Ok(deviate)
    }
}

impl Deviate {
    fn check(&self) -> Result<(), Error> {
        match *self {
            Self::Normal => Ok(()),
            Self::Uniform { low, high } => {
                // The width must be finite too: it scales the uniform
                // deviate, and its square root of twelfth is the standard
                // deviation.
                if low.is_finite() && high.is_finite() && low < high && (high - low).is_finite() {
                    Ok(())
                } else {
                    Err(Error::InvalidParameter {
                        parameter: "coefficient uncertainty deviate",
                        value: low,
                        expected: "a uniform deviate with finite bounds, low < high, and a \
                                   finite width high − low",
                    })
                }
            }
        }
    }

    /// The mean of the deviate.
    pub(crate) fn mean(&self) -> f64 {
        match *self {
            Self::Normal => 0.0,
            Self::Uniform { low, high } => 0.5 * (low + high),
        }
    }

    /// The standard deviation of the deviate ((b − a)/√12 for a uniform
    /// one, from its variance (b − a)²/12).
    pub(crate) fn standard_deviation(&self) -> f64 {
        match *self {
            Self::Normal => 1.0,
            Self::Uniform { low, high } => (high - low) / libm::sqrt(12.0),
        }
    }

    fn sample<R: RandomSource + ?Sized>(&self, source: &mut R) -> f64 {
        match *self {
            Self::Normal => normal_deviate(source),
            Self::Uniform { low, high } => low + (high - low) * uniform_deviate(source),
        }
    }
}

/// The size of an uncertainty as a function of Mach number: a constant, or
/// values at Mach knots with linear interpolation between them.
///
/// A profile given by knots is defined from its first knot to its last and
/// nowhere else: it is never extrapolated. A coefficient table with a node
/// outside the knots is refused by the analysis, which names the Mach
/// number; restrict the table to the profile's range, or add a knot with a
/// value of your own ([`MachProfile::with_knot`]).
///
/// The builders do not fail; a profile is validated when an analysis uses
/// it. A constant must be finite and not zero. Knots must be at least two,
/// with finite, non-negative, strictly increasing Mach numbers and finite
/// values that are not all zero.
///
/// With the `serde` feature a profile is serialized as `Constant` with its
/// value or `Knots` with its `(Mach, value)` pairs. Deserialization
/// applies the rules above and refuses a profile that breaks them;
/// serializing a profile made invalid by [`MachProfile::with_knot`] on a
/// constant is an error.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Deserialize),
    serde(try_from = "MachProfileData")
)]
pub struct MachProfile {
    shape: Shape,
}

/// The serialized form of a [`MachProfile`].
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(rename = "MachProfile")]
enum MachProfileData {
    Constant(f64),
    Knots(Vec<(f64, f64)>),
}

#[cfg(feature = "serde")]
impl TryFrom<MachProfileData> for MachProfile {
    type Error = Error;
    fn try_from(data: MachProfileData) -> Result<Self, Error> {
        let profile = Self {
            shape: match data {
                MachProfileData::Constant(value) => Shape::Constant(value),
                MachProfileData::Knots(points) => Shape::Knots(points),
            },
        };
        profile.check()?;
        Ok(profile)
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for MachProfile {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match &self.shape {
            Shape::Constant(value) => MachProfileData::Constant(*value).serialize(serializer),
            Shape::Knots(points) => MachProfileData::Knots(points.clone()).serialize(serializer),
            Shape::KnotOnConstant(_) => Err(serde::ser::Error::custom(
                "a profile with a knot added to a constant is not valid and cannot be serialized",
            )),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Shape {
    Constant(f64),
    Knots(Vec<(f64, f64)>),
    /// A knot was added to a constant, which has no knots to extend: not a
    /// valid profile. Holds the Mach number of the knot.
    KnotOnConstant(f64),
}

impl MachProfile {
    /// The same value at every Mach number.
    #[must_use]
    pub fn constant(value: f64) -> Self {
        Self {
            shape: Shape::Constant(value),
        }
    }

    /// Values at `(Mach, value)` knots, linear in Mach number between
    /// neighbouring knots and undefined outside the first and last.
    #[must_use]
    pub fn knots(points: &[(f64, f64)]) -> Self {
        Self {
            shape: Shape::Knots(points.to_vec()),
        }
    }

    /// Adds a knot, placed in order of Mach number, to a profile given by
    /// knots: the way to extend a profile from a source beyond the Mach
    /// numbers the source covers, with a value of the caller's own. A knot
    /// at the Mach number of an existing knot, or a knot added to a
    /// constant profile (which has no knots to extend), makes the profile
    /// invalid, which the analysis reports.
    #[must_use]
    pub fn with_knot(mut self, mach: f64, value: f64) -> Self {
        match &mut self.shape {
            Shape::Knots(points) => {
                let at = points.partition_point(|&(m, _)| m <= mach);
                points.insert(at, (mach, value));
            }
            Shape::Constant(_) | Shape::KnotOnConstant(_) => {
                self.shape = Shape::KnotOnConstant(mach);
            }
        }
        self
    }

    /// The value at a Mach number: the constant, or the linear
    /// interpolation (1 − t) s_a + t s_b between the two knots that
    /// bracket it, t being the fraction of the way from knot a to knot b
    /// (the knot's own value at a knot). `None` outside the knots, for a
    /// Mach number that is not finite, and for a profile that is not
    /// valid.
    #[must_use]
    pub fn value_at(&self, mach: f64) -> Option<f64> {
        match &self.shape {
            Shape::Constant(value) => mach.is_finite().then_some(*value),
            Shape::KnotOnConstant(_) => None,
            Shape::Knots(points) => {
                let (first, last) = (points.first()?.0, points.last()?.0);
                if !(points.len() >= 2 && mach >= first && mach <= last) {
                    return None;
                }
                let above = points.partition_point(|&(m, _)| m <= mach);
                let i = above.saturating_sub(1).min(points.len().saturating_sub(2));
                let (m0, s0) = *points.get(i)?;
                let (m1, s1) = *points.get(i + 1)?;
                if mach <= m0 {
                    return Some(s0);
                }
                if mach >= m1 {
                    return Some(s1);
                }
                let t = (mach - m0) / (m1 - m0);
                Some((1.0 - t) * s0 + t * s1)
            }
        }
    }

    /// The constant, for a constant profile.
    #[must_use]
    pub fn constant_value(&self) -> Option<f64> {
        match self.shape {
            Shape::Constant(value) => Some(value),
            _ => None,
        }
    }

    /// The `(Mach, value)` knots in order of Mach number; empty for a
    /// constant profile.
    #[must_use]
    pub fn points(&self) -> &[(f64, f64)] {
        match &self.shape {
            Shape::Knots(points) => points,
            _ => &[],
        }
    }

    fn check(&self) -> Result<(), Error> {
        const PARAMETER: &str = "coefficient uncertainty profile";
        match &self.shape {
            Shape::Constant(value) => {
                if value.is_finite() && *value != 0.0 {
                    Ok(())
                } else {
                    Err(Error::InvalidParameter {
                        parameter: PARAMETER,
                        value: *value,
                        expected: "a finite constant that is not zero",
                    })
                }
            }
            Shape::KnotOnConstant(mach) => Err(Error::InvalidParameter {
                parameter: PARAMETER,
                value: *mach,
                expected: "knots to extend: a knot (with_knot) can be added to a profile given \
                           by knots, not to a constant",
            }),
            Shape::Knots(points) => {
                if points.len() < 2 {
                    return Err(Error::InvalidParameter {
                        parameter: PARAMETER,
                        value: points.len() as f64,
                        expected: "at least two knots",
                    });
                }
                let mut previous: Option<f64> = None;
                for &(mach, value) in points {
                    if !(mach.is_finite() && mach >= 0.0) {
                        return Err(Error::InvalidParameter {
                            parameter: PARAMETER,
                            value: mach,
                            expected: "knots at finite, non-negative Mach numbers",
                        });
                    }
                    if previous.is_some_and(|p| mach <= p) {
                        return Err(Error::InvalidParameter {
                            parameter: PARAMETER,
                            value: mach,
                            expected: "knots at strictly increasing Mach numbers",
                        });
                    }
                    if !value.is_finite() {
                        return Err(Error::InvalidParameter {
                            parameter: PARAMETER,
                            value,
                            expected: "finite values at the knots",
                        });
                    }
                    previous = Some(mach);
                }
                if points.iter().all(|&(_, value)| value == 0.0) {
                    return Err(Error::InvalidParameter {
                        parameter: PARAMETER,
                        value: 0.0,
                        expected: "values at the knots that are not all zero",
                    });
                }
                Ok(())
            }
        }
    }

    /// The first Mach number of `machs` that the profile does not cover.
    fn first_uncovered(&self, machs: &[f64]) -> Option<f64> {
        machs
            .iter()
            .copied()
            .find(|&mach| self.value_at(mach).is_none())
    }
}

/// The uncertainty of one coefficient table in one term: a scale, a
/// profile in Mach number, the correlation across Mach number and the
/// distribution of the random deviate.
///
/// The perturbation w(M) of the term (see [`MachCorrelation`]) acts on the
/// node values of the table, and the table's own interpolation is kept: a
/// node C at Mach M becomes C (1 + w(M)) for a relative term and C + w(M)
/// for an absolute one. For a constant profile this changes the whole
/// interpolated curve by the same factor or offset, not only the nodes.
///
/// The factor 1 + w of a relative term is not restricted. A normal
/// deviate of [`crate::statistics`] is at most √(2 × 53 ln 2) = 8.5717
/// (about 8.57) in magnitude (the Box–Muller transform of a uniform
/// deviate of 53 bits), so with a normal deviate and a relative profile
/// of 1/8.5717 = 0.1167 (about 0.117) or more the factor can reach zero or reverse the sign of the coefficient
/// in a sample; both figures depend on that generator of deviates and on
/// nothing else (a caller's [`RandomSource`] supplies the integers, not
/// the transform). What happens to such a sample is decided by the
/// trajectory model alone, like any other sample.
///
/// The builders do not fail; everything is validated when an analysis uses
/// the term.
///
/// With the `serde` feature the type is serializable. Deserialization
/// validates the profile and the deviate, and refuses an uncertainty that
/// is independent across Mach number without a profile given by knots;
/// what depends on the projectile's tables (the table exists, the knots
/// cover its nodes) is still checked by the analysis.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "CoefficientUncertaintyData")
)]
pub struct CoefficientUncertainty {
    scale: CoefficientScale,
    profile: MachProfile,
    across_mach: MachCorrelation,
    deviate: Deviate,
}

/// The serialized form of a [`CoefficientUncertainty`], before validation.
#[cfg(feature = "serde")]
#[derive(serde::Deserialize)]
#[serde(rename = "CoefficientUncertainty")]
struct CoefficientUncertaintyData {
    scale: CoefficientScale,
    profile: MachProfile,
    across_mach: MachCorrelation,
    deviate: Deviate,
}

#[cfg(feature = "serde")]
impl TryFrom<CoefficientUncertaintyData> for CoefficientUncertainty {
    type Error = Error;
    fn try_from(data: CoefficientUncertaintyData) -> Result<Self, Error> {
        let uncertainty = Self {
            scale: data.scale,
            profile: data.profile,
            across_mach: data.across_mach,
            deviate: data.deviate,
        };
        uncertainty.check()?;
        Ok(uncertainty)
    }
}

impl CoefficientUncertainty {
    /// What can be validated of one uncertainty by itself.
    fn check(&self) -> Result<(), Error> {
        self.profile.check()?;
        self.deviate.check()?;
        if self.across_mach == MachCorrelation::Independent && self.profile.points().is_empty() {
            return Err(Error::InvalidParameter {
                parameter: "coefficient uncertainty profile",
                value: self.profile.constant_value().unwrap_or(f64::NAN),
                expected: "a profile given by knots for an uncertainty that is \
                           independent across Mach number (one deviate per knot)",
            });
        }
        Ok(())
    }

    /// A relative uncertainty with this standard deviation (a fraction:
    /// 0.10 is ten percent) at every Mach number, fully correlated across
    /// Mach number, with a normal deviate: the whole table is multiplied by
    /// 1 + `standard_deviation` · u.
    #[must_use]
    pub fn relative(standard_deviation: f64) -> Self {
        Self::relative_profile(
            MachProfile::constant(standard_deviation),
            MachCorrelation::Full,
        )
    }

    /// An absolute uncertainty with this standard deviation (in the
    /// coefficient's units) at every Mach number, fully correlated across
    /// Mach number, with a normal deviate: `standard_deviation` · u is
    /// added to the whole table.
    #[must_use]
    pub fn absolute(standard_deviation: f64) -> Self {
        Self::absolute_profile(
            MachProfile::constant(standard_deviation),
            MachCorrelation::Full,
        )
    }

    /// A relative uncertainty with a profile (fractions) and a correlation
    /// across Mach number, with a normal deviate.
    #[must_use]
    pub fn relative_profile(profile: MachProfile, across_mach: MachCorrelation) -> Self {
        Self {
            scale: CoefficientScale::Relative,
            profile,
            across_mach,
            deviate: Deviate::Normal,
        }
    }

    /// An absolute uncertainty with a profile (coefficient units) and a
    /// correlation across Mach number, with a normal deviate.
    #[must_use]
    pub fn absolute_profile(profile: MachProfile, across_mach: MachCorrelation) -> Self {
        Self {
            scale: CoefficientScale::Absolute,
            profile,
            across_mach,
            deviate: Deviate::Normal,
        }
    }

    /// Replaces the distribution of the deviate.
    #[must_use]
    pub fn with_deviate(mut self, deviate: Deviate) -> Self {
        self.deviate = deviate;
        self
    }

    /// Adds a knot to the profile ([`MachProfile::with_knot`]).
    #[must_use]
    pub fn with_knot(mut self, mach: f64, value: f64) -> Self {
        self.profile = self.profile.with_knot(mach, value);
        self
    }

    /// The scale.
    #[must_use]
    pub fn scale(&self) -> CoefficientScale {
        self.scale
    }

    /// The profile in Mach number.
    #[must_use]
    pub fn profile(&self) -> &MachProfile {
        &self.profile
    }

    /// The correlation across Mach number.
    #[must_use]
    pub fn across_mach(&self) -> MachCorrelation {
        self.across_mach
    }

    /// The distribution of the deviate.
    #[must_use]
    pub fn deviate(&self) -> Deviate {
        self.deviate
    }
}

/// One independent source of coefficient uncertainty: one coefficient, or
/// several coefficients that share a single random deviate.
///
/// With the `serde` feature the type is serializable. Deserialization
/// refuses a term without members, and a shared term whose members are not
/// all fully correlated across Mach number with the same deviate
/// distribution.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "CoefficientTermData")
)]
pub struct CoefficientTerm {
    members: Vec<(CoefficientKind, CoefficientUncertainty)>,
}

/// The serialized form of a [`CoefficientTerm`], before validation.
#[cfg(feature = "serde")]
#[derive(serde::Deserialize)]
#[serde(rename = "CoefficientTerm")]
struct CoefficientTermData {
    members: Vec<(CoefficientKind, CoefficientUncertainty)>,
}

#[cfg(feature = "serde")]
impl TryFrom<CoefficientTermData> for CoefficientTerm {
    type Error = Error;
    fn try_from(data: CoefficientTermData) -> Result<Self, Error> {
        let term = Self {
            members: data.members,
        };
        term.check_form()?;
        Ok(term)
    }
}

impl CoefficientTerm {
    /// The coefficients of the term, each with its uncertainty.
    #[must_use]
    pub fn members(&self) -> &[(CoefficientKind, CoefficientUncertainty)] {
        &self.members
    }

    /// The coefficients of the term.
    pub fn coefficients(&self) -> impl Iterator<Item = CoefficientKind> + '_ {
        self.members.iter().map(|&(kind, _)| kind)
    }

    /// The Mach numbers of the knots that each have their own random
    /// deviate, in the order in which the deviates are drawn (increasing
    /// Mach number): the knots of the profile of a term that is
    /// [`MachCorrelation::Independent`]. Empty for a term with a single
    /// deviate.
    #[must_use]
    pub fn knot_mach_numbers(&self) -> Vec<f64> {
        match self.members.as_slice() {
            [(_, u)] if u.across_mach == MachCorrelation::Independent => {
                u.profile.points().iter().map(|&(mach, _)| mach).collect()
            }
            _ => Vec::new(),
        }
    }

    /// Whether the term has one deviate per knot.
    fn is_independent(&self) -> bool {
        matches!(
            self.members.as_slice(),
            [(_, u)] if u.across_mach == MachCorrelation::Independent
        )
    }

    /// The number of random deviates of the term.
    pub(crate) fn deviate_count(&self) -> usize {
        match self.members.as_slice() {
            [(_, u)] if u.across_mach == MachCorrelation::Independent => u.profile.points().len(),
            _ => 1,
        }
    }

    /// The distribution of the term's deviates (that of its first member;
    /// validation makes all members agree).
    pub(crate) fn deviate(&self) -> Deviate {
        self.members
            .first()
            .map_or(Deviate::Normal, |(_, u)| u.deviate)
    }

    /// What can be validated of the term without the projectile's tables.
    fn check_form(&self) -> Result<(), Error> {
        const TERM: &str = "coefficient uncertainty term";
        let Some((_, first)) = self.members.first() else {
            return Err(Error::InvalidParameter {
                parameter: TERM,
                value: 0.0,
                expected: "at least one coefficient in a shared term",
            });
        };
        for (_, u) in &self.members {
            u.profile.check()?;
            u.deviate.check()?;
        }
        let shared = self.members.len() > 1;
        for (_, u) in &self.members {
            if u.across_mach == MachCorrelation::Independent {
                if shared {
                    return Err(Error::InvalidParameter {
                        parameter: TERM,
                        value: self.members.len() as f64,
                        expected: "full correlation across Mach number for every member of a \
                                   shared term (one deviate cannot also be independent per knot)",
                    });
                }
                u.check()?;
            }
            if u.deviate != first.deviate {
                return Err(Error::InvalidParameter {
                    parameter: "coefficient uncertainty deviate",
                    value: self.members.len() as f64,
                    expected: "the same deviate distribution for every member of a shared term",
                });
            }
        }
        Ok(())
    }

    fn check(&self, spin: Option<&SpinProperties>) -> Result<(), Error> {
        self.check_form()?;
        let spin = spin.ok_or(Error::MissingProjectileData {
            data: "spin properties (for the uncertainty of an aerodynamic coefficient)",
        })?;
        for (kind, u) in &self.members {
            let table = spin.coefficient_table(*kind);
            let yaw_table = if *kind == CoefficientKind::MagnusMoment {
                spin.yaw_dependent_magnus_moment()
            } else {
                None
            };
            if table.is_none() && yaw_table.is_none() {
                return Err(Error::MissingProjectileData {
                    data: missing_table(*kind),
                });
            }
            let uncovered = table
                .and_then(|t| u.profile.first_uncovered(t.mach_numbers()))
                .or_else(|| yaw_table.and_then(|t| u.profile.first_uncovered(t.mach_numbers())));
            if let Some(mach) = uncovered {
                return Err(uncovered_error(mach));
            }
        }
        Ok(())
    }
}

/// The error of a table node at a Mach number outside a profile's knots.
fn uncovered_error(mach: f64) -> Error {
    Error::InvalidParameter {
        parameter: "coefficient uncertainty profile",
        value: mach,
        expected: "knots that span every Mach number of the coefficient's table (this Mach \
                   number of the table is outside them): restrict the table to the profile's \
                   Mach range, or add a knot with a value for it (with_knot)",
    }
}

fn missing_table(kind: CoefficientKind) -> &'static str {
    match kind {
        CoefficientKind::SpinDamping => {
            "a spin damping coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::OverturningMoment => {
            "an overturning moment coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::LiftForce => {
            "a lift force coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::PitchDamping => {
            "a pitch damping coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::MagnusMoment => {
            "a Magnus moment coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::MagnusForce => {
            "a Magnus force coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::YawDrag => {
            "a yaw drag coefficient table (for the uncertainty given for it)"
        }
        CoefficientKind::OverturningMomentYawTerm => {
            "a table of the yaw term of the overturning moment coefficient (for the uncertainty \
             given for it)"
        }
        CoefficientKind::PitchDampingForce => {
            "a pitch damping force coefficient table (for the uncertainty given for it)"
        }
    }
}

/// The uncertain coefficient tables of an analysis: a list of mutually
/// independent [terms](CoefficientTerm), in the order in which their
/// random deviates are drawn.
///
/// The uncertainty of a coefficient is the sum of the terms that name it: a
/// node C at Mach M becomes
///
/// C′ = C (1 + Σ w_k(M)) + Σ w_l(M),
///
/// the first sum over its relative terms and the second over its absolute
/// ones. A measured table typically has an independent scatter of its
/// nodes and a systematic part, as two terms.
///
/// Two coefficients are correlated only through a term they share
/// ([`with_shared`](Self::with_shared)). A correlation ρ ≥ 0 between two
/// coefficients with standard deviations σ_a and σ_b is one shared term
/// with √ρ σ_a and √ρ σ_b plus two terms of their own with √(1 − ρ) σ_a and
/// √(1 − ρ) σ_b; a negative correlation uses opposite signs in the shared
/// term.
///
/// With the `serde` feature the type is serializable; each term is
/// validated on deserialization as described for [`CoefficientTerm`].
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct CoefficientUncertainties {
    terms: Vec<CoefficientTerm>,
}

impl CoefficientUncertainties {
    /// No uncertain coefficients.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a term for one coefficient.
    #[must_use]
    pub fn with(
        mut self,
        coefficient: CoefficientKind,
        uncertainty: CoefficientUncertainty,
    ) -> Self {
        self.terms.push(CoefficientTerm {
            members: alloc::vec![(coefficient, uncertainty)],
        });
        self
    }

    /// Adds a term in which one random deviate drives every member, each
    /// with its own scale and profile (a negative profile value gives a
    /// member the opposite sign). Use it for coefficients whose errors
    /// come from one source, such as the lift force and overturning moment
    /// coefficients of one estimation method: where the output depends on
    /// a ratio of the two, treating them as independent would overstate
    /// its spread. Every member must be fully correlated across Mach
    /// number and all must have the same deviate distribution.
    #[must_use]
    pub fn with_shared(mut self, members: &[(CoefficientKind, CoefficientUncertainty)]) -> Self {
        self.terms.push(CoefficientTerm {
            members: members.to_vec(),
        });
        self
    }

    /// The terms, in the order added.
    #[must_use]
    pub fn terms(&self) -> &[CoefficientTerm] {
        &self.terms
    }

    /// Whether there are no terms.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    /// Validates every term against the projectile's spin properties.
    pub(crate) fn check(&self, spin: Option<&SpinProperties>) -> Result<(), Error> {
        self.terms.iter().try_for_each(|term| term.check(spin))
    }

    /// Every random deviate, in drawing order: the terms in the order
    /// added and, within a term that is independent across Mach number,
    /// its knots in increasing Mach number. Each item is the index of the
    /// term, the index of the knot (for such a term) and the distribution.
    pub(crate) fn deviates(&self) -> impl Iterator<Item = (usize, Option<usize>, Deviate)> + '_ {
        self.terms.iter().enumerate().flat_map(|(index, term)| {
            let independent = term.is_independent();
            let deviate = term.deviate();
            (0..term.deviate_count()).map(move |knot| (index, independent.then_some(knot), deviate))
        })
    }

    /// Draws every deviate from `source`, in drawing order: two integers
    /// for a normal deviate, one for a uniform one.
    pub(crate) fn draw<R: RandomSource + ?Sized>(&self, source: &mut R) -> Vec<f64> {
        self.deviates()
            .map(|(_, _, deviate)| deviate.sample(source))
            .collect()
    }

    /// The perturbation of each coefficient that has a term, for the given
    /// deviates (in drawing order).
    pub(crate) fn perturbations(
        &self,
        deviates: &[f64],
    ) -> Vec<(CoefficientKind, NodePerturbation)> {
        let mut result: Vec<(CoefficientKind, NodePerturbation)> = Vec::new();
        // A missing deviate cannot occur (the deviates come from
        // `deviates()`); NaN makes it an error downstream instead of a
        // silent zero.
        let mut next = deviates.iter().copied();
        let mut draw = move || next.next().unwrap_or(f64::NAN);
        for term in &self.terms {
            let realised: Vec<(CoefficientKind, CoefficientScale, MachProfile)> =
                if term.is_independent() {
                    term.members
                        .iter()
                        .map(|(kind, u)| {
                            let points: Vec<(f64, f64)> = u
                                .profile
                                .points()
                                .iter()
                                .map(|&(mach, s)| (mach, draw() * s))
                                .collect();
                            (*kind, u.scale, MachProfile::knots(&points))
                        })
                        .collect()
                } else {
                    let u_value = draw();
                    term.members
                        .iter()
                        .map(|(kind, u)| {
                            let profile = match &u.profile.shape {
                                Shape::Constant(s) => MachProfile::constant(u_value * s),
                                Shape::Knots(points) => MachProfile {
                                    shape: Shape::Knots(
                                        points
                                            .iter()
                                            .map(|&(mach, s)| (mach, u_value * s))
                                            .collect(),
                                    ),
                                },
                                Shape::KnotOnConstant(mach) => MachProfile {
                                    shape: Shape::KnotOnConstant(*mach),
                                },
                            };
                            (*kind, u.scale, profile)
                        })
                        .collect()
                };
            for (kind, scale, profile) in realised {
                let position = match result.iter().position(|(k, _)| *k == kind) {
                    Some(position) => position,
                    None => {
                        result.push((kind, NodePerturbation::default()));
                        result.len() - 1
                    }
                };
                if let Some((_, perturbation)) = result.get_mut(position) {
                    match scale {
                        CoefficientScale::Relative => perturbation.relative.push(profile),
                        CoefficientScale::Absolute => perturbation.absolute.push(profile),
                    }
                }
            }
        }
        result
    }
}

/// The perturbation of one coefficient table in one sample: the realised
/// w(M) of each of its terms (each a constant or a piecewise-linear
/// function of Mach number), relative and absolute parts apart.
#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct NodePerturbation {
    relative: Vec<MachProfile>,
    absolute: Vec<MachProfile>,
}

impl NodePerturbation {
    /// The perturbation that multiplies every node value by
    /// 1 + `relative`, the same at every Mach number.
    pub(crate) fn relative_constant(relative: f64) -> Self {
        Self {
            relative: alloc::vec![MachProfile::constant(relative)],
            absolute: Vec::new(),
        }
    }

    /// The sums Σ w(M) of the relative and of the absolute parts at a node's
    /// Mach number, each added in the order of the terms.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if a profile does not cover the
    /// Mach number (the analysis checks this before any trajectory).
    pub(crate) fn change_at(&self, mach: f64) -> Result<NodeChange, Error> {
        let sum = |parts: &[MachProfile]| -> Result<f64, Error> {
            let mut total = 0.0;
            for part in parts {
                total += part.value_at(mach).ok_or_else(|| uncovered_error(mach))?;
            }
            Ok(total)
        };
        Ok(NodeChange {
            relative: sum(&self.relative)?,
            absolute: sum(&self.absolute)?,
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

    use core::f64::consts::PI;

    use super::*;
    use crate::drag::Interpolation;
    use crate::stability::{CoefficientTable, Twist};
    use crate::units::{Length, Mass, MomentOfInertia};

    fn table(points: &[(f64, f64)]) -> CoefficientTable {
        CoefficientTable::with_interpolation(points, Interpolation::Linear).unwrap()
    }

    /// Spin properties with a lift force table with nodes at Mach 0.5, 1,
    /// 1.5, 2 and 3 and an overturning moment table at Mach 0 and 4
    /// (illustrative values).
    fn spin() -> SpinProperties {
        SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_pound_square_inches(0.000_247),
            MomentOfInertia::from_pound_square_inches(0.001_838),
            Twist::right_hand(Length::from_inches(12.0)).unwrap(),
        )
        .unwrap()
        .with_lift_force(table(&[
            (0.5, 1.6),
            (1.0, 2.0),
            (1.5, 2.4),
            (2.0, 2.8),
            (3.0, 2.5),
        ]))
        .with_overturning_moment(table(&[(0.0, 3.0), (4.0, 2.0)]))
    }

    /// A source that replays scripted integers and counts those taken.
    struct Script {
        values: Vec<u64>,
        taken: usize,
    }

    impl RandomSource for Script {
        fn next_u64(&mut self) -> u64 {
            let value = self.values[self.taken];
            self.taken += 1;
            value
        }
    }

    /// The uniform deviate of an integer: its top 53 bits times 2⁻⁵³.
    fn uniform(integer: u64) -> f64 {
        (integer >> 11) as f64 / 9_007_199_254_740_992.0
    }

    /// The Box–Muller normal deviate of two integers (cosine branch):
    /// √(−2 ln(1 − u₁)) cos(2π u₂).
    fn normal(a: u64, b: u64) -> f64 {
        (-2.0 * (1.0 - uniform(a)).ln()).sqrt() * (2.0 * PI * uniform(b)).cos()
    }

    #[test]
    fn a_profile_interpolates_linearly_and_never_extrapolates() {
        let profile = MachProfile::knots(&[(1.0, 0.2), (2.0, 0.4), (4.0, 0.0)]);
        assert_eq!(profile.value_at(1.0), Some(0.2));
        assert_eq!(profile.value_at(2.0), Some(0.4));
        assert_eq!(profile.value_at(4.0), Some(0.0));
        // Midpoint of (1, 0.2)–(2, 0.4): 0.3; a quarter of the way from
        // (2, 0.4) to (4, 0): 0.3.
        assert!((profile.value_at(1.5).unwrap() - 0.3).abs() <= 1e-16);
        assert!((profile.value_at(2.5).unwrap() - 0.3).abs() <= 1e-16);
        assert_eq!(profile.value_at(0.999), None);
        assert_eq!(profile.value_at(4.001), None);
        assert_eq!(profile.value_at(f64::NAN), None);
        assert_eq!(MachProfile::constant(0.1).value_at(7.0), Some(0.1));
        assert_eq!(MachProfile::constant(0.1).value_at(f64::INFINITY), None);
        // A knot is placed in order of Mach number.
        let extended = profile.with_knot(0.5, 0.1);
        assert_eq!(
            extended.points(),
            &[(0.5, 0.1), (1.0, 0.2), (2.0, 0.4), (4.0, 0.0)]
        );
        assert!((extended.value_at(0.75).unwrap() - 0.15).abs() <= 1e-16);
    }

    #[test]
    fn a_fully_correlated_knot_profile_moves_the_nodes_together() {
        // Lift nodes at Mach 0.5, 1, 1.5, 2, 3; profile knots (0.5, 0.1),
        // (2, 0.4), (3, 0.2): s at the nodes is 0.1, 0.2, 0.3, 0.4, 0.2
        // (0.1 + 0.3 (M − 0.5)/1.5 on the first segment). With u = −1.5 a
        // relative term gives the changes −1.5 s.
        let terms = CoefficientUncertainties::new().with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::relative_profile(
                MachProfile::knots(&[(0.5, 0.1), (2.0, 0.4), (3.0, 0.2)]),
                MachCorrelation::Full,
            ),
        );
        terms.check(Some(&spin())).unwrap();
        let perturbations = terms.perturbations(&[-1.5]);
        assert_eq!(perturbations.len(), 1);
        assert_eq!(perturbations[0].0, CoefficientKind::LiftForce);
        for (mach, s) in [(0.5, 0.1), (1.0, 0.2), (1.5, 0.3), (2.0, 0.4), (3.0, 0.2)] {
            let change = perturbations[0].1.change_at(mach).unwrap();
            assert!(
                (change.relative - (-1.5 * s)).abs() <= 1e-15,
                "Mach {mach}: {}",
                change.relative
            );
            assert_eq!(change.absolute, 0.0);
        }
    }

    #[test]
    fn independent_knots_blend_with_hat_functions() {
        // Knots at Mach 0.5, 1.5 and 3, each 0.2, with deviates 1, −2, 0.5
        // (absolute). Nodes on a knot take that knot's value alone; the
        // node at Mach 1 is midway between the first two knots and takes
        // ½ (1)(0.2) + ½ (−2)(0.2) = −0.1; the node at Mach 2 is a third
        // of the way from 1.5 to 3: ⅔ (−0.4) + ⅓ (0.1) = −0.7/3.
        let terms = CoefficientUncertainties::new().with(
            CoefficientKind::LiftForce,
            CoefficientUncertainty::absolute_profile(
                MachProfile::knots(&[(0.5, 0.2), (1.5, 0.2), (3.0, 0.2)]),
                MachCorrelation::Independent,
            ),
        );
        terms.check(Some(&spin())).unwrap();
        assert_eq!(terms.terms()[0].knot_mach_numbers(), [0.5, 1.5, 3.0]);
        let deviates: Vec<_> = terms.deviates().collect();
        assert_eq!(
            deviates,
            [
                (0, Some(0), Deviate::Normal),
                (0, Some(1), Deviate::Normal),
                (0, Some(2), Deviate::Normal)
            ]
        );
        let perturbation = &terms.perturbations(&[1.0, -2.0, 0.5])[0].1;
        let expected = [
            (0.5, 0.2),
            (1.0, -0.1),
            (1.5, -0.4),
            (2.0, -0.7 / 3.0),
            (3.0, 0.1),
        ];
        for (mach, value) in expected {
            let change = perturbation.change_at(mach).unwrap();
            assert!((change.absolute - value).abs() <= 1e-15, "Mach {mach}");
            assert_eq!(change.relative, 0.0);
        }
        // The weights of the knots at a node are those of the linear
        // blend, read off with unit deviates: at the midpoint ½ and ½, so
        // the variance there is s² (¼ + ¼) = s²/2; at a knot 1 and 0.
        let weight = |deviates: &[f64], mach: f64| {
            terms.perturbations(deviates)[0]
                .1
                .change_at(mach)
                .unwrap()
                .absolute
                / 0.2
        };
        let (a, b) = (weight(&[1.0, 0.0, 0.0], 1.0), weight(&[0.0, 1.0, 0.0], 1.0));
        assert_eq!((a, b), (0.5, 0.5));
        assert_eq!(a * a + b * b, 0.5);
        assert_eq!(weight(&[0.0, 0.0, 1.0], 1.0), 0.0);
        assert_eq!(weight(&[1.0, 0.0, 0.0], 0.5), 1.0);
        assert_eq!(weight(&[0.0, 1.0, 0.0], 0.5), 0.0);
    }

    #[test]
    fn terms_of_one_coefficient_add_and_shared_terms_use_one_deviate() {
        // Term 0: relative 0.1 on the lift; term 1: shared, relative 0.2
        // on the lift and −0.3 on the overturning moment; term 2: absolute
        // 0.5 on the lift, uniform on [0, 1].
        let terms = CoefficientUncertainties::new()
            .with(
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative(0.1),
            )
            .with_shared(&[
                (
                    CoefficientKind::LiftForce,
                    CoefficientUncertainty::relative(0.2),
                ),
                (
                    CoefficientKind::OverturningMoment,
                    CoefficientUncertainty::relative(-0.3),
                ),
            ])
            .with(
                CoefficientKind::LiftForce,
                CoefficientUncertainty::absolute(0.5).with_deviate(Deviate::Uniform {
                    low: 0.0,
                    high: 1.0,
                }),
            );
        terms.check(Some(&spin())).unwrap();
        let deviates: Vec<_> = terms.deviates().collect();
        assert_eq!(deviates.len(), 3);
        assert_eq!(deviates[1], (1, None, Deviate::Normal));
        let perturbations = terms.perturbations(&[2.0, -1.0, 0.25]);
        assert_eq!(perturbations.len(), 2);
        let lift = perturbations
            .iter()
            .find(|(kind, _)| *kind == CoefficientKind::LiftForce)
            .unwrap()
            .1
            .change_at(1.0)
            .unwrap();
        // 2 (0.1) + (−1)(0.2) = 0, and 0.25 (0.5) = 0.125.
        assert!((lift.relative - 0.0).abs() <= 1e-16);
        assert_eq!(lift.absolute, 0.125);
        let overturning = perturbations
            .iter()
            .find(|(kind, _)| *kind == CoefficientKind::OverturningMoment)
            .unwrap()
            .1
            .change_at(4.0)
            .unwrap();
        assert!((overturning.relative - 0.3).abs() <= 1e-16);
        assert_eq!(overturning.absolute, 0.0);
    }

    #[test]
    fn deviates_are_drawn_in_order_with_the_documented_number_of_integers() {
        // Term 0 normal (2 integers), term 1 independent with three knots
        // (3 × 2), term 2 uniform on [−2, 4] (1): nine integers.
        let terms = CoefficientUncertainties::new()
            .with(
                CoefficientKind::OverturningMoment,
                CoefficientUncertainty::relative(0.1),
            )
            .with(
                CoefficientKind::LiftForce,
                CoefficientUncertainty::absolute_profile(
                    MachProfile::knots(&[(0.5, 0.2), (1.5, 0.2), (3.0, 0.2)]),
                    MachCorrelation::Independent,
                ),
            )
            .with(
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative(0.1).with_deviate(Deviate::Uniform {
                    low: -2.0,
                    high: 4.0,
                }),
            );
        let integers: Vec<u64> = (1..=9_u64)
            .map(|i| i.wrapping_mul(0x9E37_79B9_7F4A_7C15))
            .collect();
        let mut script = Script {
            values: integers.clone(),
            taken: 0,
        };
        let drawn = terms.draw(&mut script);
        assert_eq!(script.taken, 9);
        let expected = [
            normal(integers[0], integers[1]),
            normal(integers[2], integers[3]),
            normal(integers[4], integers[5]),
            normal(integers[6], integers[7]),
            -2.0 + 6.0 * uniform(integers[8]),
        ];
        assert_eq!(drawn.len(), 5);
        for (got, want) in drawn.iter().zip(expected) {
            // libm and std may differ in the last place of ln and cos.
            assert!((got - want).abs() <= 4.0 * f64::EPSILON * want.abs().max(1.0));
        }
        assert_eq!(drawn[4], expected[4]);
        // Mean and standard deviation of the uniform deviate: (a + b)/2
        // and (b − a)/√12.
        let uniform = Deviate::Uniform {
            low: -2.0,
            high: 4.0,
        };
        assert_eq!(uniform.mean(), 1.0);
        assert!((uniform.standard_deviation() - 6.0 / 12.0_f64.sqrt()).abs() <= 1e-15);
        assert_eq!(Deviate::Normal.mean(), 0.0);
        assert_eq!(Deviate::Normal.standard_deviation(), 1.0);
    }

    fn invalid(terms: &CoefficientUncertainties) -> (&'static str, f64, &'static str) {
        match terms.check(Some(&spin())) {
            Err(Error::InvalidParameter {
                parameter,
                value,
                expected,
            }) => (parameter, value, expected),
            other => panic!("expected InvalidParameter, got {other:?}"),
        }
    }

    fn lift(uncertainty: CoefficientUncertainty) -> CoefficientUncertainties {
        CoefficientUncertainties::new().with(CoefficientKind::LiftForce, uncertainty)
    }

    #[test]
    fn invalid_terms_are_refused_with_the_reason() {
        const PROFILE: &str = "coefficient uncertainty profile";
        const DEVIATE: &str = "coefficient uncertainty deviate";
        const TERM: &str = "coefficient uncertainty term";
        let knots = |points: &[(f64, f64)], across| {
            lift(CoefficientUncertainty::relative_profile(
                MachProfile::knots(points),
                across,
            ))
        };
        let full = MachCorrelation::Full;
        // Constants: zero and not finite.
        for value in [0.0, f64::NAN, f64::INFINITY] {
            let (parameter, _, _) = invalid(&lift(CoefficientUncertainty::relative(value)));
            assert_eq!(parameter, PROFILE);
        }
        // Knots: fewer than two, a negative or non-finite Mach number,
        // not increasing, a value that is not finite, all zero.
        assert_eq!(invalid(&knots(&[(0.5, 0.1)], full)).0, PROFILE);
        assert_eq!(invalid(&knots(&[(-0.5, 0.1), (3.0, 0.1)], full)).1, -0.5);
        assert!(
            invalid(&knots(&[(0.5, 0.1), (f64::NAN, 0.1)], full))
                .1
                .is_nan()
        );
        assert_eq!(
            invalid(&knots(&[(0.5, 0.1), (3.0, 0.1), (2.0, 0.1)], full)),
            (PROFILE, 2.0, "knots at strictly increasing Mach numbers")
        );
        assert_eq!(
            invalid(&knots(&[(0.5, 0.1), (3.0, f64::INFINITY)], full)).2,
            "finite values at the knots"
        );
        assert_eq!(
            invalid(&knots(&[(0.5, 0.0), (3.0, 0.0)], full)).2,
            "values at the knots that are not all zero"
        );
        // A knot at the Mach number of an existing knot.
        let duplicate = lift(
            CoefficientUncertainty::relative_profile(
                MachProfile::knots(&[(0.5, 0.1), (3.0, 0.1)]),
                full,
            )
            .with_knot(3.0, 0.2),
        );
        assert_eq!(invalid(&duplicate).1, 3.0);
        // A knot added to a constant.
        let on_constant = lift(CoefficientUncertainty::relative(0.1).with_knot(0.0, 0.2));
        assert_eq!(invalid(&on_constant).0, PROFILE);
        // Coverage: the lift table has a node at Mach 0.5 below the first
        // knot and one at Mach 3 above the last; the message names it.
        let (parameter, mach, expected) = invalid(&knots(&[(0.8, 0.1), (3.0, 0.1)], full));
        assert_eq!((parameter, mach), (PROFILE, 0.5));
        assert!(expected.contains("with_knot"));
        assert_eq!(invalid(&knots(&[(0.5, 0.1), (2.5, 0.1)], full)).1, 3.0);
        // The same profile extended by the caller is accepted.
        let extended = lift(
            CoefficientUncertainty::relative_profile(
                MachProfile::knots(&[(0.8, 0.1), (3.0, 0.1)]),
                full,
            )
            .with_knot(0.5, 0.1),
        );
        extended.check(Some(&spin())).unwrap();
        // Independent needs knots.
        let independent_constant = lift(CoefficientUncertainty::relative_profile(
            MachProfile::constant(0.1),
            MachCorrelation::Independent,
        ));
        assert!(invalid(&independent_constant).2.contains("knots"));
        // Uniform deviate: bounds.
        for (low, high) in [
            (1.0, 1.0),
            (2.0, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (0.0, f64::NAN),
            // Finite bounds whose difference is not: 3.4e308 exceeds the
            // largest double, 1.797…e308.
            (-1.7e308, 1.7e308),
            (-f64::MAX, f64::MAX),
        ] {
            let terms = lift(
                CoefficientUncertainty::relative(0.1).with_deviate(Deviate::Uniform { low, high }),
            );
            assert_eq!(invalid(&terms).0, DEVIATE);
        }
        // The widest bounds with a finite difference are accepted.
        let widest = lift(
            CoefficientUncertainty::relative(0.1).with_deviate(Deviate::Uniform {
                low: -0.5 * f64::MAX,
                high: 0.5 * f64::MAX,
            }),
        );
        assert!(widest.check(Some(&spin())).is_ok());
        // Shared terms: empty, an independent member, differing deviates.
        assert_eq!(
            invalid(&CoefficientUncertainties::new().with_shared(&[])).0,
            TERM
        );
        let shared_independent = CoefficientUncertainties::new().with_shared(&[
            (
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative_profile(
                    MachProfile::knots(&[(0.5, 0.1), (3.0, 0.1)]),
                    MachCorrelation::Independent,
                ),
            ),
            (
                CoefficientKind::OverturningMoment,
                CoefficientUncertainty::relative(0.1),
            ),
        ]);
        assert_eq!(invalid(&shared_independent).0, TERM);
        let shared_deviates = CoefficientUncertainties::new().with_shared(&[
            (
                CoefficientKind::LiftForce,
                CoefficientUncertainty::relative(0.1),
            ),
            (
                CoefficientKind::OverturningMoment,
                CoefficientUncertainty::relative(0.1).with_deviate(Deviate::Uniform {
                    low: 0.0,
                    high: 1.0,
                }),
            ),
        ]);
        assert_eq!(invalid(&shared_deviates).0, DEVIATE);
    }

    #[test]
    fn a_term_needs_the_table_it_names() {
        let terms = CoefficientUncertainties::new().with(
            CoefficientKind::PitchDamping,
            CoefficientUncertainty::absolute(1.0),
        );
        assert!(matches!(
            terms.check(Some(&spin())),
            Err(Error::MissingProjectileData { data }) if data.contains("pitch damping")
        ));
        assert!(matches!(
            terms.check(None),
            Err(Error::MissingProjectileData { data }) if data.contains("spin properties")
        ));
        assert!(CoefficientUncertainties::new().check(None).is_ok());
        assert!(CoefficientUncertainties::new().is_empty());
    }

    #[test]
    fn a_relative_factor_is_not_restricted() {
        // 1 + Σ w ≤ 0 is passed on as it is: what a reversed or vanishing
        // coefficient means is for the trajectory model to decide.
        let terms = lift(CoefficientUncertainty::relative(0.5));
        let change = terms.perturbations(&[-3.0])[0].1.change_at(1.0).unwrap();
        assert_eq!(change.relative, -1.5);
    }
}
