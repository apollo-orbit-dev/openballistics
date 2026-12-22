// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The error type of this crate.

use core::fmt;

use crate::ReferenceProjectile;

/// Errors returned by this crate.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The reports do not support the quantity asked for, for this
    /// projectile. Nothing is estimated in its place.
    NotAvailable {
        /// The projectile.
        projectile: ReferenceProjectile,
        /// What was asked for.
        quantity: &'static str,
        /// Why the report does not give it, and what it does give.
        reason: &'static str,
    },
    /// An error of the `openballistics` library, such as an invalid twist
    /// passed on to it.
    Core(openballistics::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAvailable {
                projectile,
                quantity,
                reason,
            } => write!(
                f,
                "{quantity} not available for {}: {reason}",
                projectile.name()
            ),
            Self::Core(error) => write!(f, "{error}"),
        }
    }
}

impl From<openballistics::Error> for Error {
    fn from(error: openballistics::Error) -> Self {
        Self::Core(error)
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::NotAvailable { .. } => None,
            Self::Core(error) => Some(error),
        }
    }
}
