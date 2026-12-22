// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Where the numbers of a coefficient table come from, and the record of
//! it that a trajectory or an analysis carries.

use alloc::string::String;
#[cfg(feature = "serde")]
use alloc::vec::Vec;

use super::CoefficientKind;

/// A method of this library that estimates an aerodynamic coefficient from
/// the geometry of a projectile.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum EstimationMethod {
    /// The SPIN-73 fit ([`crate::estimation::spin73`]).
    Spin73,
    /// The Moore 1972 normal-force estimator
    /// ([`crate::estimation::moore72`]).
    Moore72,
}

/// Where the numbers of a coefficient table come from.
///
/// A table built from points ([`CoefficientTable::new`],
/// [`CoefficientTable::with_interpolation`]) is
/// [`Given`](Self::Given): the caller's own numbers. The estimators of this
/// library mark the tables they build
/// [`Estimated`](Self::Estimated), and a table taken over from another
/// projectile is marked [`Borrowed`](Self::Borrowed)
/// ([`CoefficientTable::marked_borrowed`]). The mark stays with the table
/// when it is cloned, serialized, set on
/// [`SpinProperties`](super::SpinProperties) or changed by an uncertainty
/// analysis, and it is compared by `==` of two tables.
///
/// The mark records what a function of this library did. It cannot record
/// what a caller does with the numbers: a table built again from the
/// [points](super::CoefficientTable::points) of a marked one is `Given`, because
/// the caller has then supplied the numbers.
///
/// **Experimental.**
///
/// [`CoefficientTable::new`]: super::CoefficientTable::new
/// [`CoefficientTable::with_interpolation`]: super::CoefficientTable::with_interpolation
/// [`CoefficientTable::marked_borrowed`]: super::CoefficientTable::marked_borrowed
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum CoefficientOrigin {
    /// The caller's numbers (the default).
    #[default]
    Given,
    /// Values of an estimation method of this library for the
    /// projectile's own geometry. An estimate is not a measurement; the
    /// documentation of the method states what it is and how far it was
    /// compared with measurements.
    Estimated {
        /// The method.
        method: EstimationMethod,
    },
    /// Values measured on another projectile and taken over for this one:
    /// a named approximation whose error is not known for this projectile.
    Borrowed {
        /// The name of the projectile the values were measured on.
        reference: String,
    },
}

impl CoefficientOrigin {
    /// The order in which a table formed from two tables takes its origin:
    /// borrowed before estimated before given.
    fn rank(&self) -> u8 {
        match self {
            Self::Given => 0,
            Self::Estimated { .. } => 1,
            Self::Borrowed { .. } => 2,
        }
    }

    /// The origin of a table formed from two tables: that of `first` unless
    /// `second` ranks higher (borrowed before estimated before given).
    pub(crate) fn strongest(first: &Self, second: &Self) -> Self {
        if second.rank() > first.rank() {
            second.clone()
        } else {
            first.clone()
        }
    }
}

/// The bit of a coefficient in the sets of [`CoefficientOrigins`].
fn bit(kind: CoefficientKind) -> u16 {
    match kind {
        CoefficientKind::SpinDamping => 1,
        CoefficientKind::OverturningMoment => 1 << 1,
        CoefficientKind::LiftForce => 1 << 2,
        CoefficientKind::PitchDamping => 1 << 3,
        CoefficientKind::MagnusMoment => 1 << 4,
        CoefficientKind::MagnusForce => 1 << 5,
        CoefficientKind::YawDrag => 1 << 6,
        CoefficientKind::OverturningMomentYawTerm => 1 << 7,
        CoefficientKind::PitchDampingForce => 1 << 8,
    }
}

/// Every coefficient, in the order in which the sets list them.
const KINDS: [CoefficientKind; 9] = [
    CoefficientKind::SpinDamping,
    CoefficientKind::OverturningMoment,
    CoefficientKind::LiftForce,
    CoefficientKind::PitchDamping,
    CoefficientKind::MagnusMoment,
    CoefficientKind::MagnusForce,
    CoefficientKind::YawDrag,
    CoefficientKind::OverturningMomentYawTerm,
    CoefficientKind::PitchDampingForce,
];

/// Which coefficient tables of a projectile are not the caller's own
/// numbers: the coefficients with a
/// [borrowed](CoefficientOrigin::Borrowed) table, those with an
/// [estimated](CoefficientOrigin::Estimated) one, and those whose table a
/// fit has corrected against observations
/// ([fitted](super::CoefficientTable::is_fitted)). The third set is
/// independent of the other two: a fit leaves the origin of a table as it
/// was, so a coefficient can be listed as borrowed and as fitted.
///
/// Three results carry this record of the projectile they were computed
/// for: every row of a trajectory
/// ([`TrajectoryPoint::coefficient_origins`](crate::trajectory::TrajectoryPoint::coefficient_origins)),
/// a [`MonteCarloResult`](crate::uncertainty::MonteCarloResult) and an
/// [`ErrorBudget`](crate::uncertainty::ErrorBudget), so that those numbers
/// can be told from ones computed from the caller's own coefficients.
/// Results that are plain numbers carry none (a zero angle, zero ranges, a
/// lead, a truing fit, a nominal impact, sensitivities): for those, read
/// [`Shot::coefficient_origins`](crate::trajectory::Shot::coefficient_origins)
/// or
/// [`UncertaintyAnalysis::coefficient_origins`](crate::uncertainty::UncertaintyAnalysis::coefficient_origins).
///
/// It lists every such table that the projectile's
/// [`SpinProperties`](super::SpinProperties) hold, whether or not the
/// trajectory model in use reads that table: the record errs toward
/// listing. A projectile without spin properties lists nothing. The names
/// of the estimation methods and of the reference projectiles are on the
/// tables ([`SpinProperties::coefficient_origin`](super::SpinProperties::coefficient_origin)).
///
/// For [`CoefficientKind::MagnusMoment`] the zero-yaw table and the
/// yaw-dependent table are both looked at.
///
/// With the `serde` feature it is serialized as the lists of coefficients
/// `borrowed` and `estimated`, and `fitted` when that one is not empty; a
/// list missing from a serialized form is read as empty.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(from = "CoefficientOriginsData", into = "CoefficientOriginsData")
)]
pub struct CoefficientOrigins {
    borrowed: u16,
    estimated: u16,
    fitted: u16,
}

impl CoefficientOrigins {
    /// Adds the origin of a table of `kind`.
    pub(crate) fn record(&mut self, kind: CoefficientKind, origin: &CoefficientOrigin) {
        match origin {
            CoefficientOrigin::Given => {}
            CoefficientOrigin::Estimated { .. } => self.estimated |= bit(kind),
            CoefficientOrigin::Borrowed { .. } => self.borrowed |= bit(kind),
        }
    }

    /// Records that the table of `kind` is fitted.
    pub(crate) fn record_fitted(&mut self, kind: CoefficientKind) {
        self.fitted |= bit(kind);
    }

    /// The coefficients with a borrowed table, in the order of
    /// [`CoefficientKind`].
    pub fn borrowed(&self) -> impl Iterator<Item = CoefficientKind> + '_ {
        let set = self.borrowed;
        KINDS.into_iter().filter(move |&kind| set & bit(kind) != 0)
    }

    /// The coefficients with an estimated table, in the order of
    /// [`CoefficientKind`].
    pub fn estimated(&self) -> impl Iterator<Item = CoefficientKind> + '_ {
        let set = self.estimated;
        KINDS.into_iter().filter(move |&kind| set & bit(kind) != 0)
    }

    /// The coefficients whose table a fit has corrected
    /// ([`CoefficientTable::is_fitted`](super::CoefficientTable::is_fitted)),
    /// in the order of [`CoefficientKind`]. A coefficient listed here is
    /// also listed as borrowed or estimated if its table was.
    pub fn fitted(&self) -> impl Iterator<Item = CoefficientKind> + '_ {
        let set = self.fitted;
        KINDS.into_iter().filter(move |&kind| set & bit(kind) != 0)
    }

    /// Whether the table of `kind` was corrected by a fit.
    #[must_use]
    pub fn is_fitted(&self, kind: CoefficientKind) -> bool {
        self.fitted & bit(kind) != 0
    }

    /// Whether the table of `kind` is borrowed.
    #[must_use]
    pub fn is_borrowed(&self, kind: CoefficientKind) -> bool {
        self.borrowed & bit(kind) != 0
    }

    /// Whether the table of `kind` is estimated.
    #[must_use]
    pub fn is_estimated(&self, kind: CoefficientKind) -> bool {
        self.estimated & bit(kind) != 0
    }

    /// Whether no table is borrowed, estimated or fitted: every
    /// coefficient table of the projectile holds the caller's own numbers
    /// (or there is none).
    #[must_use]
    pub fn is_all_given(&self) -> bool {
        self.borrowed == 0 && self.estimated == 0 && self.fitted == 0
    }
}

/// Serialized form of [`CoefficientOrigins`].
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(rename = "CoefficientOrigins")]
struct CoefficientOriginsData {
    #[serde(default)]
    borrowed: Vec<CoefficientKind>,
    #[serde(default)]
    estimated: Vec<CoefficientKind>,
    /// Written only when not empty, so that the record of a projectile
    /// without a fitted table keeps the serialized form it had before the
    /// set existed.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    fitted: Vec<CoefficientKind>,
}

#[cfg(feature = "serde")]
impl From<CoefficientOriginsData> for CoefficientOrigins {
    fn from(data: CoefficientOriginsData) -> Self {
        let set = |kinds: &[CoefficientKind]| kinds.iter().fold(0, |set, &kind| set | bit(kind));
        Self {
            borrowed: set(&data.borrowed),
            estimated: set(&data.estimated),
            fitted: set(&data.fitted),
        }
    }
}

#[cfg(feature = "serde")]
impl From<CoefficientOrigins> for CoefficientOriginsData {
    fn from(origins: CoefficientOrigins) -> Self {
        Self {
            borrowed: origins.borrowed().collect(),
            estimated: origins.estimated().collect(),
            fitted: origins.fitted().collect(),
        }
    }
}
