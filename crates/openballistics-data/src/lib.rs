// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Reference projectile data for the `openballistics` library: the
//! spark-range measurements of ten small-arms projectiles (one of them,
//! the APIT M20, in two tracer states), as published in three reports of the US Army Ballistic Research
//! Laboratory by R. L. McCoy.
//!
//! | Report | Projectiles |
//! |---|---|
//! | BRL-MR-3733 (1988) | 7.62 mm M118 Match, 190 Grain Sierra Matchking, 168 Grain Sierra International |
//! | BRL-MR-3810 (1990) | Caliber .50 Ball M33, API M8, APIT M20 (burnt and live tracer) |
//! | BRL-MR-3476 (1985) | 5.56 mm Ball SS-109, Ball M855, Tracer L110, Tracer M856 |
//!
//! The reports are approved for public release and are works of the US
//! Government; [`Source::citation`] gives the full reference of each.
//!
//! # Three levels
//!
//! 1. **The rounds as printed.** [`ReferenceProjectile::rounds`] returns
//!    every round of the report's tables: Mach number, yaw, the range
//!    values of the aerodynamic coefficients and the flight motion
//!    parameters. Each [`Cell`] is a printed number with its number of
//!    decimals, a cell the report leaves empty, or a cell that is not
//!    legible in the scanned report. [`Note`]s record damaged digits and
//!    printed oddities.
//! 2. **Physical characteristics.**
//!    [`ReferenceProjectile::physical_characteristics`] returns the
//!    measured mass, reference diameter, centre of gravity and moments of
//!    inertia, ready for [`openballistics::stability::SpinProperties`].
//!    [`ReferenceProjectile::external_shape`] returns the dimensions of
//!    the report's dimensioned sketch of the projectile.
//! 3. **Measured nodes.** [`ReferenceProjectile::nodes`] gathers the
//!    rounds into points of the overturning moment coefficient C_Mα and of
//!    the lift force coefficient C_Lα against Mach number: single rounds
//!    and means of repeat shots ([`CoefficientNode`]).
//!    [`ReferenceProjectile::coefficient_table`] and
//!    [`ReferenceProjectile::spin_properties`] turn them into tables with
//!    linear interpolation and no extrapolation.
//!
//! # These are measurements
//!
//! Every number is either printed in a report or derived from printed
//! numbers by an equation stated in the documentation of the method that
//! returns it. Nothing is fitted, smoothed, digitized from a figure or
//! estimated. Two numbers used in forming the nodes are choices of this
//! library and are printed in no report: [`REPEAT_SHOT_MACH_WIDTH`], the
//! gap in Mach number that joins neighbouring rounds into one node, and
//! [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`], the yaw below which the
//! rounds of the caliber .50 projectiles are used. The nodes of those
//! projectiles are not reduced to zero yaw and are biased by it; see
//! [`YawReduction::RangeValuesBelow`] for the bound. The values scatter from round to round as measurements do,
//! and the tested Mach numbers are those of the firings: about 0.64 to
//! 2.22 for the 7.62 mm bullets, 0.55 to 2.69 for the caliber .50 Ball M33
//! and API M8, 0.71 to 2.31 for the APIT M20, and 0.67 to 2.73 for the
//! 5.56 mm projectiles.
//!
//! The reports contain no spin damping coefficient, no Magnus force and
//! no pitch damping force, and this crate offers no drag model, no
//! Magnus moment table and no pitch damping table. **No trajectory model
//! of `openballistics` runs on these data alone**: see
//! [`ReferenceProjectile::spin_properties`] for what the caller must
//! supply.
//!
//! # Borrowing for another projectile
//!
//! [`ReferenceProjectile::borrow_for`] takes the two measured tables of a
//! reference over for a projectile of the caller's that has none, with the
//! overturning moment transferred to the caller's centre of gravity
//! ([`BorrowedCoefficients`], experimental). It is a named approximation:
//! the coefficients are another projectile's, the similarity of the two
//! is the caller's claim, and nothing in this library uses it unless
//! asked. [`ReferenceProjectile::external_shape`] and
//! [`BorrowedCoefficients::differences`] give the numbers for judging the
//! claim; the documentation of [`BorrowedCoefficients`] says how far the
//! approach was compared with measurements and what that does not show.
//!
//! # Example
//!
//! ```
//! use openballistics::units::Length;
//! use openballistics::stability::Twist;
//! use openballistics_data::{Coefficient, ReferenceProjectile};
//!
//! let bullet = ReferenceProjectile::Sierra168International;
//! // Table 1 of BRL-MR-3733: 10.89 g.
//! let mass = bullet.physical_characteristics().mass();
//! assert!((mass.grams() - 10.89).abs() < 1e-12);
//!
//! // The first round of Table 4, exactly as printed.
//! let round = &bullet.rounds()[0];
//! assert_eq!(round.label(), "12135");
//! assert_eq!(round.overturning_moment().value(), Some(2.61));
//!
//! // Mass properties with the C_Mα and C_Lα tables of measured nodes.
//! let twist = Twist::right_hand(Length::from_inches(12.0))?;
//! let spin = bullet.spin_properties(twist)?;
//! assert!(spin.overturning_moment().is_some());
//! assert!(spin.spin_damping().is_none());
//! assert_eq!(bullet.nodes(Coefficient::OverturningMoment)?.len(), 6);
//! # Ok::<(), openballistics_data::Error>(())
//! ```
//!
//! Results computed from these data are approximate simulations. Verify
//! them independently before any real-world use.

#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

extern crate alloc;

mod borrow;
mod error;
mod node;
mod projectile;
mod round;
mod shape;
mod source;
mod tables;

pub use borrow::{
    BorrowWarning, BorrowedCoefficients, OwnProjectile, STUDY_SPAN_BOATTAIL_ANGLE_DEGREES,
    STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS, STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS,
    STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS, STUDY_SPAN_NOSE_LENGTH_CALIBERS,
    STUDY_SPAN_OGIVE_RADIUS_CALIBERS, STUDY_SPAN_TOTAL_LENGTH_CALIBERS, ShapeDifferences,
};
pub use error::Error;
pub use node::{
    Coefficient, CoefficientNode, RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES, REPEAT_SHOT_MACH_WIDTH,
    RepeatShotScatter, YawReduction,
};
pub use projectile::{BySpeedRegime, PhysicalCharacteristics, ReferenceProjectile};
pub use round::{Cell, Note, Printed, Round, TracerDragRound};
pub use shape::ExternalShape;
pub use source::Source;

/// The version of this crate, identical to that of the `openballistics`
/// library it is released with.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
