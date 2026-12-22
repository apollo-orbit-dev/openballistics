// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Moore 1972: empirical estimates of the zero-yaw normal-force slope,
//! its centre of pressure and the overturning moment of a body of
//! revolution below Mach 1.2, from its geometry, and from them the lift
//! force and overturning moment coefficient tables of this library.
//!
//! **Experimental.** Every item of this module may change in a minor
//! release.
//!
//! # What this is
//!
//! A partial port of the program listed in F. G. Moore, *Body Alone
//! Aerodynamics of Guided and Unguided Projectiles at Subsonic, Transonic
//! and Supersonic Mach Numbers*, NWL Technical Report TR-2796, U.S. Naval
//! Weapons Laboratory, Dahlgren, Virginia, November 1972 (approved for
//! public release): its routine `NORMFO` for Mach numbers below 1.2 (text
//! section E, eqs. (33) to (37), Figures 6 to 9; Appendix B, listing
//! printed pp. B-41 and B-42), the interpolation routines `INTERP`,
//! `INTER5`, `FD5` and `FDP5` it uses, and the effective-boattail rule of
//! `GEOM` (lines 301 to 303 of its listing).
//!
//! The method is an **empirical fit to artillery shells published in
//! 1972, not a physical model**: a nose term that is a fitted function of
//! Mach number and of the slope of the nose where it meets the cylinder,
//! and afterbody and boattail terms read from tables that the author drew
//! through wind-tunnel and firing-range data for a few shells of 5 inch
//! to 175 mm. It is a rough estimate for small arms (see "Comparison with
//! small-arms measurements" below) and is meant for a caller who has no
//! measured coefficients. Nothing in this library uses it by default; it
//! acts only where a caller invokes it and passes its tables on.
//!
//! The port follows the listing statement by statement, with the
//! listing's constants, tables and order of operations, evaluated in
//! `f64`. The tables are carried at full resolution (ten entries each, as
//! printed) and interpolated by the routine's own rule: the polynomial of
//! degree 4 through five neighbouring entries, first in afterbody length,
//! then in Mach number. Rounding error is of the order of 1e-15.
//!
//! # What it gives
//!
//! At zero yaw, per radian, referred to the area π d²/4 and the diameter
//! d of the cylinder:
//!
//! | Quantity | Report's name |
//! |---|---|
//! | Normal-force coefficient slope C_Nα, and its nose, afterbody and boattail terms | `CNAL`; `CNALN`, `CNALA`, `CNALB` |
//! | Centre of pressure of the normal force, calibres aft of the nose face | `XCP` |
//! | Pitching-moment coefficient slope about the nose face | `CMAL` |
//! | Overturning moment coefficient slope C_Mα about the centre of gravity | not in the report's output; by transfer, below |
//! | Lift force coefficient slope C_Lα | not in the report's output; by rotation, below, with the projectile's own drag |
//!
//! [`coefficients_at`] evaluates the routine at any Mach number from 0 to
//! 1.18; [`estimate_coefficients`] at the Mach numbers of
//! [`MACH_NUMBERS`], from which [`Moore72Estimate::lift_force_table`],
//! [`Moore72Estimate::overturning_moment_table`] and
//! [`Moore72Estimate::apply_to`] build tables for
//! [`SpinProperties`](crate::stability::SpinProperties).
//!
//! # What it does not give
//!
//! The estimator is offered for one class of body: **a nose that starts
//! at a flat meplat and rises to the cylinder, one cylindrical afterbody,
//! and one conical boattail**, with the diameter of the cylinder as the
//! reference diameter. That is the class of the one sample case the
//! report prints, against which the port is checked. Everything else is
//! [`Error::Moore72GeometryWithheld`], which names what was found:
//!
//! - a **sharp-pointed nose**: the report prints no result for one, and
//!   the part of the 1972 listing that prepares one reads a variable
//!   before it is set;
//! - a **rounded or spherical nose cap**: the listing measures the
//!   lengths of such a body from two different origins;
//! - a **nose of more than one segment**: the program treats it by a
//!   separate path that could not be verified;
//! - a body **without a boattail** or **without a cylindrical
//!   afterbody**, and a **flare**: no printed result checks them;
//! - a **boattail that is not one cone**, or one **shallower than one
//!   degree**: the listing's boattail rule is defined for one slope, less
//!   one degree;
//! - an **afterbody longer than 8 calibres**: the tables end there;
//! - a **rotating band, cannelure or any step** in the profile: the
//!   method has no term for one, and it is not dropped silently;
//! - a body for which the boattail term outweighs the others, so that the
//!   estimated normal-force slope is not positive.
//!
//! Also not given: anything above Mach 1.18 (the report's supersonic
//! solver, which takes over from Mach 1.19, is not ported); the drag (its axial-force routines
//! are not ported); the crossflow terms the program adds above one degree
//! of yaw, so no cubic lift or moment term; and every coefficient that
//! depends on spin or on the pitching rate. This estimator and
//! [`spin73`](crate::estimation::spin73) together still do not make a
//! spin-dependent trajectory runnable from geometry alone above Mach
//! 1.18, where the lift force and overturning moment have to come from
//! elsewhere.
//!
//! # Conventions, and the two conversions
//!
//! The report refers its coefficients to the area π d²/4 and the diameter
//! d of the cylinder, like this library when the library's reference
//! diameter is the cylinder's, which the constructors of
//! [`Moore72Geometry`] require. Its slopes are per radian of angle of
//! attack; this library's are per sine of the total angle of attack; at
//! zero yaw the two are the same number. Lengths are in calibres, and
//! positions are measured aft of the meplat face.
//!
//! The report's program prints the normal-force slope, the
//! pitching-moment slope about the nose and the centre of pressure. This
//! library's spin-dependent models want the overturning moment about the
//! centre of gravity and the lift force:
//!
//! - **Overturning moment about the centre of gravity**:
//!   C_Mα = C_Mα,nose + C_Nα x_cg = C_Nα (x_cg − x_cp), with x_cg the
//!   centre of gravity in calibres aft of the nose face. This is the
//!   exact transfer of a force and a moment to another reference point;
//!   the reference length does not change. It is positive when the centre
//!   of pressure is ahead of the centre of gravity, which is this
//!   library's positive (overturning) sense (McCoy, *Modern Exterior
//!   Ballistics*, (10.9)).
//! - **Lift force**: C_Lα = C_Nα − C_D0, exact for the slope at zero yaw
//!   (derivation at [`Moore72Node::lift_force_slope`]). C_D0 is the
//!   projectile's own zero-yaw drag coefficient at the same Mach number,
//!   referred to the same area. The estimator cannot supply it, and a
//!   drag model alone is not it: a standard drag function (G1, G7) is
//!   the drag of its reference projectile, and the projectile's own
//!   coefficient is that times its form factor. The tables therefore
//!   take the whole [`Projectile`] and use
//!   [`Projectile::own_drag_coefficient`], C_D,ref(M) m/(C d²), which is
//!   the drag coefficient the trajectory itself applies. At each Mach
//!   number of the table the lift is exactly the estimated normal-force
//!   slope less that drag coefficient; between them the table
//!   interpolates, within the measured figures given at
//!   [`Moore72Estimate::lift_force_table`]. The drag coefficient is 10
//!   to 30 % of the normal-force slope for usual projectiles, so a lift
//!   table depends on the drag description to that extent and is a
//!   result of both.
//!
//! The centre of pressure can lie ahead of the nose (negative) near Mach
//! 0.9 to 1.0, because the boattail term is a negative force far aft.
//! That is the method's result.
//!
//! # Mach numbers
//!
//! The routine is defined at every Mach number below 1.2. It is offered
//! on the closed interval 0 to 1.18 ([`MACH_RANGE`]), inside the region
//! where the report's program takes the normal force from this routine
//! alone; nothing is extrapolated outside it.
//!
//! The report's sample output covers Mach 0.5 to 1.05
//! ([`SAMPLE_MACH_SPAN`]). Outside that span no printed result checks the
//! port: the tables there rest on the reading of the listing and on the
//! report's figures. Each [`Moore72Node`] says whether it lies within the
//! span, and every estimate carries
//! [`Moore72Warning::AboveSampleMachSpan`], because above Mach 1.05 the
//! comparison with measurements is also at its worst.
//!
//! Below Mach 0.4 the routine has no afterbody term at all. The estimate
//! is continuous in Mach number but not smooth: its slope changes where
//! the routine changes statement or table window, and the boattail term
//! has a vertical tangent at Mach 1. [`MACH_NUMBERS`] is laid out so
//! that a table follows it; what a table returns between its Mach numbers
//! is this library's interpolation of the routine's values.
//!
//! # Departures from the printed listing
//!
//! Two, both deliberate:
//!
//! 1. **A decimal point is restored.** The second entry of the Mach 0.8
//!    afterbody table is printed `115`, without a decimal point, between
//!    0. and .16. As printed it would be a normal-force slope of 115 per
//!    radian. The report's own sample output is reproduced only if the
//!    program ran with that entry acting as about zero, which fits
//!    neither 115 nor any placing of the decimal point: the seven
//!    printed values that depend on the entry are all matched, to half a
//!    unit of their last digit, only for a value between −0.002 and
//!    +0.006. (One of the seven, the centre of pressure at Mach 0.9, has
//!    a first digit that cannot be read, and is held to its other three;
//!    the six clean ones alone allow −0.013 to +0.006.) This module uses
//!    **0.115**, the value that fits the neighbouring entries and the
//!    curve of the report's Figure 7. The later listing of the same
//!    program (F. G. Moore and C. W. McKerley, *Aerodynamics of Guided
//!    and Unguided Weapons, Part II: Computer Program and Usage*, NWL
//!    TR-3036, January 1974) carries the entry corrected by hand to
//!    `.12`, which would differ from 0.115 by at most 0.006 in the
//!    normal-force slope.
//!
//!    Size of the departure from the program as it ran (the afterbody
//!    term with 0.115 less the term with 0), which depends only on the
//!    afterbody length and the Mach number:
//!
//!    - none for an afterbody of 1.5 calibres or more, and none at or
//!      below Mach 0.6, at Mach 0.7, 1.0 and 1.1;
//!    - for an afterbody of 1 to 1.5 calibres, at most 0.005 in the
//!      normal-force slope, at 1.19 calibres and Mach 0.8 (the report's
//!      sample body, 1.45 calibres: 0.0010 there and 0.003 in the
//!      pitching-moment slope; at the Mach numbers of its printed
//!      output at most 0.0005 and 0.0016);
//!    - below 1 calibre it grows quickly: 0.054 at 0.75 calibre, 0.115
//!      at 0.5 calibre and at most **0.133, at an afterbody of 0.34
//!      calibre**, all at Mach 0.8 (the routine interpolates in
//!      afterbody length with a polynomial through five entries, whose
//!      weight for this entry exceeds 1 below 0.5 calibre); half of that
//!      at Mach 0.9, a fifth at Mach 0.95;
//!    - relative to the body's normal-force slope, the 0.115 at 0.5
//!      calibre and Mach 0.8 is 5 % of a slope of 2.3, 7 % of a slope of
//!      1.6 and 11.5 % of a slope of 1.0: the smaller the slope (a long,
//!      steep boattail lowers it), the larger the share;
//!    - the program as it ran did not leave the term out: with the entry
//!      at zero its afterbody term at Mach 0.8 is zero at 0.5 calibre,
//!      and negative for a shorter afterbody (−0.055 at 0.25 calibre,
//!      at most −0.056), where this module gives +0.071.
//! 2. **No grid of body points.** The routine needs the volume of the
//!    nose (for the centre of pressure of the nose term) and the slope at
//!    the end of the nose. The report's program takes the volume from a
//!    trapezoid sum over a grid of points whose spacing depends on two
//!    mesh inputs and on the Mach number, and which includes a small
//!    rounding cap ahead of the meplat. This module uses the exact volume
//!    and slope of the body described ([`Moore72Geometry::from_profile`])
//!    or of the report's own interpolant of a point table
//!    ([`Moore72Geometry::from_points`]), so the result has no mesh
//!    parameter. The normal-force slope is unaffected. For the report's
//!    sample body, at the report's mesh, the pitching-moment slope
//!    differs by 0.0001 to 0.0011.
//!
//! Both departures together move the report's sample case, at the Mach
//! numbers of its printed output, by at most 0.0005 in the normal-force
//! slope, 0.0016 in the pitching-moment slope and 0.0014 calibre in the
//! centre of pressure, far below the error of the method.
//!
//! Two things are kept as the listing has them. The listing's value of π,
//! 3.14159, is used where the listing uses it (in the two centres of
//! pressure), since it differs from π by 8e-7 of itself. And the centre
//! of pressure of the boattail term follows the listing, not the report's
//! text: eq. (36) of the text (p. 19) divides the boattail volume by the
//! reference area, the listing does not, and only the listing's form
//! reproduces the sample output. Neither form is the centre of pressure
//! that slender-body theory would give; the arm is an empirical quantity
//! of the program.
//!
//! The listing's effective-boattail rule is part of the method: one
//! degree (1/57.293 as a slope) is taken off the boattail angle, and the
//! result is limited to a slope of −0.0872 (five degrees). A boattail
//! steeper than about six degrees is therefore computed as one of five,
//! whatever its angle ([`Moore72Warning::BoattailAngleLimited`]). That is
//! the case of every usual small-arms boattail. The two numbers are the
//! listing's (`GEOM`, lines 301 and 302 of its listing). The report's text (p. 25)
//! gives the reason and slightly different figures: a boattail angle of
//! at most six degrees before the boundary layer separates, and a
//! further quarter to half a degree for its displacement thickness.
//!
//! # Accuracy stated by the report
//!
//! The report gives no table of errors, no probable error and no standard
//! deviation for this routine. In words, it claims that force
//! coefficients are obtained to about ninety percent or better for most
//! configurations (pp. 23 and 26), excepting extreme cases such as very
//! large nose bluntness; it describes the agreement of normal force,
//! pitching moment and centre of pressure for the 5"/54 shells as fair
//! (p. 24); and it credits the boattail rule with about ten percent of
//! that (p. 25). Its comparison figures (Figures 21 to 24, pp. 51 to 54)
//! show four shells of 5 inch to 175 mm, one of them the sample body, to
//! which the afterbody and boattail tables were partly fitted. The nose
//! term is stated for a nose of at least 1.5 calibres, a bluntness up to
//! 0.5 and Mach numbers up to 1.2 (p. 18); [`Moore72Estimate::warnings`]
//! marks a body outside those.
//!
//! These are the author's qualitative statements about artillery shells,
//! not measured statistics, and they say nothing about small arms.
//!
//! # Comparison with small-arms measurements
//!
//! Made for this library, outside the data the method was fitted to: the
//! estimator against the spark-range measurements of six small-arms
//! bullets below Mach 1.19 (7.62 mm M118 Match, 190 grain Sierra
//! MatchKing and 168 grain Sierra International, from BRL-MR-3733;
//! caliber .50 Ball M33, API M8 and APIT M20, from BRL-MR-3810), with
//! bodies taken from the dimensioned sketches of those reports and the
//! lift formed as the estimated normal-force slope less the drag
//! coefficient measured on the same rounds (the mean over the rounds of
//! each point). Estimate relative to measurement:
//!
//! | Coefficient | Mach | Points | Mean | Rms | Range |
//! |---|---|---|---|---|---|
//! | Lift force slope | 0.55 to 1.05 | 12 | 0 % | 14 % | −33 % to +20 % |
//! | Lift force slope | 1.05 to 1.16 | 7 | −19 % | 21 % | −36 % to −7 % |
//! | Overturning moment slope | 0.55 to 1.05 | 16 | +6 % | 11 % | −7 % to +27 % |
//! | Overturning moment slope | 1.05 to 1.16 | 7 | +23 % | 24 % | +13 % to +36 % |
//!
//! The estimated centre of pressure is on average 0.42 calibre too far
//! forward (28 rounds; rms 0.53, from 0.95 too far forward to 0.18 too
//! far aft).
//!
//! The drag in the lift rows is each round's drag coefficient at its own
//! yaw, not the zero-yaw drag the conversion calls for: those reports
//! give the yaw drag of these bullets as plotted curves only, so the
//! rounds cannot be reduced to zero yaw with printed numbers. It is
//! higher than the zero-yaw drag, which lowers the estimated lift. How
//! much of the lift disagreement this accounts for is not established
//! by the data. Only 6 of the 19 points have more than one round; with
//! the lowest drag among the rounds of each point in place of their
//! mean, the rms below Mach 1.05 is 13.9 % instead of 14.4 %, and above
//! it the mean is −18.6 % instead of −19.0 %. That is an indication
//! from those 6 points and a lower limit on the effect, not a bound: the
//! lowest round is still at yaw. At the point with the largest
//! disagreement below Mach 1.05 (the 190 grain bullet at Mach 0.656,
//! −33 %) the two rounds flew at 18 and 14 degrees of yaw and read a
//! drag coefficient of 0.385 and 0.284, where the same bullet's round at
//! Mach 0.732 and 3 degrees reads 0.145; with 0.145 that point would be
//! at −22 %. The caliber .50 measurements are
//! moreover range values not reduced to zero yaw, and those bullets
//! have a cannelure, a rounded base corner and a rounded tip that the
//! comparison describes as a clean body with a flat meplat. The other
//! projectiles of `openballistics-data` are not compared because they
//! are outside the class the estimator is offered for, or have no
//! measurement to compare: as their sketches in BRL-MR-3476 were read
//! for this comparison, the 5.56 mm SS109 and M855 have a rounded tip
//! with no meplat diameter given and the tracer M856 a boattail that is
//! not one cone; the tracer L110 has no measured point of either
//! coefficient below Mach 1.19; and the caliber .50 APIT M20 with its
//! tracer burning has no lift or moment measurement.
//!
//! So for small arms the estimate is **rough**: within about 10 to 15 %
//! below Mach 1.05, and biased above it, with the overturning moment too
//! high and the lift too low. An overturning moment that is too high
//! gives a gyroscopic stability factor that is too low by the same
//! proportion. Six bullets of two calibres are a small sample, several
//! points are single rounds, and the figures are not a calibrated error
//! distribution; no uncertainty constructor is offered for this
//! estimator for that reason. Where measured coefficients exist, use
//! them.
//!
//! # How the port was checked
//!
//! The report prints one sample case with normal-force output below Mach
//! 1.2 (the Improved 5"/54 projectile, input p. B-52, output p. B-53):
//! five columns at six Mach numbers, thirty cells.
//!
//! - Ten cells depend on neither of the two departures above, and are
//!   reproduced by this module's public path to half a unit of the last
//!   printed digit.
//! - Thirteen depend on the program's grid of body points. A replica of
//!   that grid, kept in this module's tests only, reproduces them to half
//!   a unit of the last printed digit (three of them have a digit that is
//!   not clearly legible in the available copy and are held to the digits
//!   that are).
//! - Seven are reproduced only with the constant of the first departure
//!   at zero, as the program ran. The tests reproduce them under that
//!   condition, and record by how much the value used here misses them
//!   (up to 0.0017 in the pitching-moment slope and 0.0015 calibre in
//!   the centre of pressure).
//!
//! The digits of every table were read from the scanned listing twice,
//! independently; the few that were doubtful were settled by the sample
//! output or by the report's figures. The public path is also checked
//! against hand calculation at Mach numbers and lengths where every
//! lookup falls on a tabulated value, and its geometry against closed
//! forms.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.
//!
//! # Example
//!
//! ```
//! use openballistics::drag::{DragModel, G7Drag, Interpolation};
//! use openballistics::estimation::moore72::{
//!     Moore72Geometry, Moore72Warning, coefficients_at, estimate_coefficients,
//! };
//! use openballistics::estimation::{Curvature, Profile};
//! use openballistics::stability::{SpinProperties, Twist};
//! use openballistics::trajectory::{BallisticCoefficient, Projectile};
//! use openballistics::units::{ArealDensity, Length, Mass, MomentOfInertia, Velocity};
//!
//! // A 7.62 mm match bullet: a 2.16-calibre secant ogive of 7 calibres
//! // radius from a 0.18-calibre meplat, a cylinder, and a 0.74-calibre
//! // boattail of 9.5 degrees; 4.19 calibres long.
//! let d = Length::from_millimeters(7.82);
//! let profile = Profile::builder(0.0 * d, 0.09 * d)
//!     .arc_to(2.16 * d, 0.5 * d, 7.0 * d, Curvature::Convex)
//!     .line_to(3.45 * d, 0.5 * d)
//!     .line_to(4.19 * d, 0.3762 * d)
//!     .build()?;
//! // Centre of gravity 2.39 calibres aft of the meplat.
//! let geometry = Moore72Geometry::from_profile(&profile, 2.39 * d)?;
//!
//! // At one Mach number.
//! let node = coefficients_at(&geometry, 0.8)?;
//! assert!((node.normal_force_slope - 1.62).abs() < 0.005);
//! assert!((node.overturning_moment_slope - 3.76).abs() < 0.01);
//!
//! // As tables. The lift needs the projectile's own drag, so it takes
//! // the projectile the trajectory is computed with: its drag model, its
//! // ballistic coefficient, and the mass and diameter of its spin
//! // properties (here illustrative values).
//! let estimate = estimate_coefficients(&geometry);
//! let moment = estimate.overturning_moment_table(Interpolation::Linear)?;
//! let spin = SpinProperties::new(
//!     Mass::from_grams(11.3),
//!     d,
//!     MomentOfInertia::from_kilogram_square_meters(7.2e-8),
//!     MomentOfInertia::from_kilogram_square_meters(7.4e-7),
//!     Twist::right_hand(Length::from_inches(12.0))?,
//! )?;
//! let projectile = Projectile::new(
//!     G7Drag::new(),
//!     BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22))?,
//! )
//! .with_spin(spin);
//! let lift = estimate.lift_force_table(&projectile, None, Interpolation::Linear)?;
//! assert_eq!(moment.mach_range(), (0.0, 1.18));
//! assert_eq!(lift.mach_range(), (0.0, 1.18));
//! // C_Lα + C_D = C_Nα with the projectile's own drag coefficient, which
//! // is the G7 function times the form factor (here 1.19).
//! let own = projectile.own_drag_coefficient(0.8, Velocity::from_meters_per_second(272.0))?;
//! assert!((lift.coefficient(0.8)? + own - node.normal_force_slope).abs() < 1e-12);
//! assert!((own / G7Drag::new().drag_coefficient(0.8)? - 1.1947).abs() < 1e-4);
//! // The boattail is steeper than the method credits.
//! assert!(estimate
//!     .warnings()
//!     .iter()
//!     .any(|w| matches!(w, Moore72Warning::BoattailAngleLimited { .. })));
//! # Ok::<(), openballistics::Error>(())
//! ```

use alloc::vec::Vec;

use libm::{fabs, sqrt};

use super::mass_properties::{ProfilePart, gauss_legendre_rule};
use crate::drag::{DragModel, Interpolation};
use crate::error::Error;
use crate::estimation::{Profile, ProjectileGeometry};
use crate::stability::{CoefficientTable, EstimationMethod};
use crate::trajectory::Projectile;
use crate::units::{Length, Velocity};

/// The closed interval of Mach numbers over which the estimator is
/// offered: 0 to 1.18.
///
/// The report's program calls the routine for every Mach number below 1.2
/// (`MAIN`, statement `IF(VOVS.LT.1.2) CALL NORMFO`), and from Mach 1.19 it
/// also calls its supersonic solver, which is not ported. The interval ends
/// at 1.18, inside the region where the routine alone supplies the normal
/// force.
///
/// **Experimental.**
pub const MACH_RANGE: (f64, f64) = (0.0, 1.18);

/// The closed interval of Mach numbers spanned by the sample output
/// printed in the report (NWL TR-2796, Appendix B, printed p. B-53):
/// 0.5 to 1.05. It prints results at Mach 0.5, 0.7, 0.9, 0.95, 1.0 and
/// 1.05. Outside this interval no printed result of the report's program
/// checks the port ([`Moore72Node::within_sample_mach_span`]).
///
/// **Experimental.**
pub const SAMPLE_MACH_SPAN: (f64, f64) = (0.5, 1.05);

/// The 1162 Mach numbers, in increasing order from 0 to 1.18, at which
/// [`estimate_coefficients`] evaluates the routine and at which the
/// tables of a [`Moore72Estimate`] hold its values.
///
/// The routine is defined at every Mach number ([`coefficients_at`]); a
/// table is a resampling of it. The grid is this library's, chosen so
/// that the library's interpolation of a table stays close to the routine
/// between its Mach numbers:
///
/// - every multiple of 0.00125 from 0 to 0.96 and from 1.04 to 1.18.
///   These include the Mach numbers of the report's sample output;
/// - Mach 1, and 127 Mach numbers on each side of it at the distances
///   0.04 (k/128)⁴, k = 1 to 127. The boattail term is a smooth function
///   of √|M² − 1| (the abscissa of the report's Figure 8), so it has a
///   vertical tangent at Mach 1, which no evenly spaced table follows;
///   with this spacing the error of a straight line between neighbouring
///   Mach numbers is about the same all the way to Mach 1;
/// - the ten Mach numbers at which the routine changes slope, and
///   1/25600 below and above each, so that a smooth interpolant turns
///   the corner within that distance. They are Mach 0.4, 0.6 and 0.8,
///   where the afterbody term changes statement; Mach 0.4, 0.6, 0.68,
///   0.8 and 0.94, where the lookup of the nose constants moves to
///   another five-point window (it does not at the abscissae 0.2, 0.97
///   and 1.05 of that table, where the window is held); and the Mach
///   numbers where the lookup of the boattail table does: √(1 − F²) for
///   F = 0.75, 0.6 (Mach 0.8 again), 0.45, 0.3 and 0.2, and √(1 + 0.5²).
///   At Mach 1 the routine changes from one boattail table to the other.
///
/// Measured over 52 128 bodies of the offered class, at seven evenly
/// spaced points inside each interval between neighbouring Mach numbers
/// and with both interpolation rules of [`Interpolation`]: a table
/// differs from the routine by at most 2.3e-5 in the normal-force slope
/// (a lift table with a constant drag coefficient) and at most 2.7e-4 in
/// the overturning moment slope. The bodies are every combination of
/// the following values that [`Moore72Geometry::new`] accepts, in
/// calibres:
///
/// - nose length 0.25, 0.5, 1, 1.5, 1.92, 2.5, 3.5, 5;
/// - slope at the end of the nose 0, 0.1, 0.25, 0.5;
/// - nose volume 35, 60 and 90 % of the cylinder of the nose's length
///   (π/4 times the nose length);
/// - afterbody length 0.02, 0.25, 0.5, 1, 1.5, 2.5, 4, 6, 7.42, 8;
/// - boattail length 0.05, 0.5, 1, 1.44, 2, with a slope of −0.03,
///   −0.06 and −0.2 (base diameter 1 + 2 × slope × length);
/// - centre of gravity at 0.1, 31, 55 and 99.9 % of the total length
///   from the nose.
///
/// The error of the overturning moment grows with the
/// distance from the centre of gravity to the far end of the body: it
/// was at most 2.3e-5 times the total length in calibres, and the
/// largest value belongs to the longest body (15 calibres) with its
/// centre of gravity at the nose. The error of the normal-force slope
/// grows in proportion to the slope at the end of the nose and to the
/// boattail's loss of base area, so a body outside the ranges above can
/// exceed these figures. The integration tests hold 5e-5 and 5e-4 on a
/// sample of those bodies. That is more than two orders of magnitude
/// below the error of the method itself.
///
/// **Experimental.**
pub const MACH_NUMBERS: [f64; 1162] = mach_numbers();

/// How far apart, in units of `f64::EPSILON` times the larger of the
/// two, the drag coefficients at two neighbouring `f64` Mach numbers may
/// be without being a step of the drag
/// ([`Moore72Estimate::lift_force_table`]).
///
/// A continuous drag model gives two values there that differ by its
/// rounding and by its rise over one unit in the last place of the Mach
/// number, which relative to the value is the logarithmic slope
/// d ln C_D / d ln M in units of `f64::EPSILON` (14 for a drag
/// coefficient that doubles over 5 % of Mach number). 64 allows for
/// both.
/// A real step is larger by many orders of magnitude: the smallest in
/// this library, of the small-sphere law at Mach 0.66, is 3.5e-7 in the
/// drag coefficient, which is 6.6e-7 of its value. One below this limit
/// would be at most 1.5e-14 of the drag coefficient; it is treated as
/// continuous.
const STEP_ROUNDING: f64 = 64.0;

/// The least distance in Mach number, 2⁻³⁶ (about 1.5e-11), between
/// two Mach numbers of a lift force table that is not interpolated
/// linearly ([`Moore72Estimate::lift_force_table`]). The closest Mach
/// numbers of [`MACH_NUMBERS`] are 1.5e-10 apart.
const CUBIC_NODE_SEPARATION: f64 = 1.0 / 68_719_476_736.0;

/// Builds [`MACH_NUMBERS`]. Evaluated at compile time only, where an
/// index out of range is a compile error and not a panic.
#[allow(clippy::indexing_slicing, clippy::cast_precision_loss)]
const fn mach_numbers() -> [f64; 1162] {
    // The Mach numbers at which the boattail lookup changes window and
    // which are not multiples of 0.00125, correctly rounded:
    // √(1 − 0.75²), √(1 − 0.45²), √(1 − 0.3²), √(1 − 0.2²) and
    // √(1 + 0.5²). A unit test compares them with the square roots.
    // (√(1 − 0.6²) is 0.8.)
    const WINDOW_CHANGES: [f64; 5] = [
        0.661_437_827_766_147_7,
        0.893_028_554_974_587_6,
        0.953_939_201_416_945_7,
        0.979_795_897_113_271_2,
        1.118_033_988_749_895,
    ];
    // The other Mach numbers at which the routine changes slope: the
    // statements of the afterbody term and the windows of the nose
    // lookup.
    const STATEMENT_CHANGES: [f64; 5] = [0.4, 0.6, 0.68, 0.8, 0.94];
    const BRACKET: f64 = 1.0 / 25_600.0;
    let mut mach = [0.0; 1162];
    let mut count = 0;
    // Multiples of 0.00125 from 0 to 0.96 and from 1.04 to 1.18.
    let mut index = 0;
    while index <= 944 {
        if index <= 768 || index >= 832 {
            mach[count] = index as f64 / 800.0;
            count += 1;
        }
        index += 1;
    }
    // Mach 1 and the graded Mach numbers on each side:
    // 1 ∓ 0.04 (k/128)⁴ = 1 ∓ k⁴/6 710 886 400.
    mach[count] = 1.0;
    count += 1;
    let mut k: u64 = 1;
    while k <= 127 {
        let distance = (k * k * k * k) as f64 / 6_710_886_400.0;
        mach[count] = 1.0 - distance;
        mach[count + 1] = 1.0 + distance;
        count += 2;
        k += 1;
    }
    // The window changes of the boattail lookup, and either side of
    // every change of slope.
    let mut change = 0;
    while change < WINDOW_CHANGES.len() {
        mach[count] = WINDOW_CHANGES[change];
        mach[count + 1] = WINDOW_CHANGES[change] - BRACKET;
        mach[count + 2] = WINDOW_CHANGES[change] + BRACKET;
        count += 3;
        change += 1;
    }
    change = 0;
    while change < STATEMENT_CHANGES.len() {
        mach[count] = STATEMENT_CHANGES[change] - BRACKET;
        mach[count + 1] = STATEMENT_CHANGES[change] + BRACKET;
        count += 2;
        change += 1;
    }
    // Insertion sort into increasing order (a unit test checks that all
    // 1162 are set and strictly increasing).
    let mut sorted = 1;
    while sorted < mach.len() {
        let value = mach[sorted];
        let mut slot = sorted;
        while slot > 0 && mach[slot - 1] > value {
            mach[slot] = mach[slot - 1];
            slot -= 1;
        }
        mach[slot] = value;
        sorted += 1;
    }
    mach
}

// ---------------------------------------------------------------------
// DATA statements of subroutine NORMFO (F. G. Moore, NWL TR-2796,
// Appendix B, listing printed pp. B-41 and B-42), at full resolution, in
// the listing's order and with the listing's digits. One departure, at
// `D08[1]`, is described there.
// ---------------------------------------------------------------------

/// The tables of `NORMFO`. The evaluation takes them as an argument so
/// that the unit tests can evaluate the routine as the report's program
/// ran it (see `D08`).
#[derive(Debug, Clone, Copy)]
struct Tables {
    am: [f64; 10],
    a1: [f64; 10],
    a2: [f64; 10],
    f1: [f64; 10],
    g1: [f64; 10],
    f2: [f64; 10],
    g2: [f64; 10],
    fa: [f64; 10],
    d06: [f64; 10],
    d07: [f64; 10],
    d08: [f64; 10],
    d10: [f64; 10],
    d12: [f64; 10],
    xcpla: [f64; 10],
}

/// `AM` (NORMFO statement 15): Mach numbers of the nose constants.
const AM: [f64; 10] = [0.0, 0.2, 0.4, 0.6, 0.68, 0.8, 0.94, 0.97, 1.05, 1.2];

/// `A1` (statement 13): the slope constant of the nose term, the negative
/// of the C₁ of the report's eq. (34) and Figure 6.
const A1: [f64; 10] = [1.75, 1.82, 1.9, 1.96, 2.05, 2.6, 3.5, 3.65, 3.7, 3.35];

/// `A2` (statement 14): the constant of the nose term, the C₂ of the
/// report's eq. (34) and Figure 6.
const A2: [f64; 10] = [1.8, 1.83, 1.89, 1.95, 1.97, 2.15, 2.45, 2.44, 2.4, 2.2];

/// `F1` (statement 16): abscissae √(1 − M²) of the subsonic boattail
/// table.
const F1: [f64; 10] = [0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.85, 0.925, 1.0];

/// `G1` (statement 17): the subsonic boattail factor of the report's
/// Figure 8, −(C_Nα)_B / (1 − (d_B/d_r)²).
const G1: [f64; 10] = [3.35, 3.48, 3.6, 3.65, 3.5, 2.6, 1.75, 1.46, 1.35, 1.28];

/// `F2` (statement 18): abscissae √(M² − 1) of the supersonic boattail
/// table.
const F2: [f64; 10] = [0.0, 0.25, 0.5, 0.65, 0.82, 1.0, 1.25, 1.5, 2.0, 2.5];

/// `G2` (statement 19): the supersonic boattail factor of Figure 8.
const G2: [f64; 10] = [3.35, 3.0, 2.56, 2.25, 1.83, 1.3, 1.02, 0.95, 0.85, 0.75];

/// `FA` (statement 20): afterbody lengths, calibres, of the afterbody
/// tables.
const FA: [f64; 10] = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0];

/// `D06` (statement 22): afterbody normal-force slope at Mach 0.6
/// (Figure 7).
const D06: [f64; 10] = [0.0, 0.03, 0.043, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05];

/// `D07` (statement 23): the same at Mach 0.7.
const D07: [f64; 10] = [
    0.0, 0.08, 0.113, 0.133, 0.143, 0.148, 0.15, 0.15, 0.15, 0.15,
];

/// `D08` (statement 24): the same at Mach 0.8.
///
/// **Departure from the printed listing.** The second value is printed
/// `115`, without a decimal point. It is carried here as 0.115: the
/// printed digits with the point restored. The curve of the report's
/// Figure 7 for Mach 0.8 passes 0.5 calibre at about 0.12, and the
/// neighbouring tables continue smoothly through a value near 0.12 and not
/// through any other reading of the digits. The report's own program
/// cannot have used 0.115: its printed sample output is reproduced only
/// with a value of about zero here (the unit tests of this module
/// evaluate the routine both ways). The later listing of the same
/// routine (F. G. Moore and C. W. McKerley, NWL TR-3036, 1974) shows the
/// constant corrected by hand to `.12`, the alternative reading; it
/// differs from 0.115 by at most 0.0055 in the normal-force slope. The
/// constant enters only for afterbodies shorter than 1.5 calibres.
const D08: [f64; 10] = [
    0.0, 0.115, 0.16, 0.186, 0.207, 0.223, 0.235, 0.248, 0.25, 0.252,
];

/// `D10` (statement 25): the same at Mach 1.0.
const D10: [f64; 10] = [
    0.0, 0.175, 0.23, 0.265, 0.293, 0.31, 0.325, 0.337, 0.34, 0.34,
];

/// `D12` (statement 27): the same from Mach 1.1 to 1.2 (the listing's
/// `D11`, statement 26, holds the same values and is set equal to the
/// interpolated `D12`, statement 60).
const D12: [f64; 10] = [
    0.0, 0.097, 0.138, 0.16, 0.176, 0.186, 0.19, 0.195, 0.197, 0.197,
];

/// `XCPLA` (statement 28): centre of pressure of the afterbody normal
/// force as a fraction of the afterbody length, from the start of the
/// afterbody (Figure 9).
const XCPLA: [f64; 10] = [
    0.5, 0.4, 0.342, 0.31, 0.29, 0.272, 0.26, 0.248, 0.245, 0.245,
];

/// The tables as ported.
const TABLES: Tables = Tables {
    am: AM,
    a1: A1,
    a2: A2,
    f1: F1,
    g1: G1,
    f2: F2,
    g2: G2,
    fa: FA,
    d06: D06,
    d07: D07,
    d08: D08,
    d10: D10,
    d12: D12,
    xcpla: XCPLA,
};

/// The listing's value of π (NORMFO statements 63 and 65). It is kept
/// because the report's sample output is printed to four digits and the
/// port is checked against it; it differs from π by 8.4e-7 relative.
#[allow(clippy::approx_constant)]
const LISTING_PI: f64 = 3.14159;

/// The reference radius, calibres (`RREF`, set in `MAIN`).
const RREF: f64 = 0.5;

/// What the listing adds to the slope of a conical boattail: one degree,
/// taken as a slope (`GEOM`, line 301 of its listing, `+1./57.293`).
const BOATTAIL_SLOPE_ALLOWANCE: f64 = 1.0 / 57.293;

/// The steepest boattail slope the listing credits (`GEOM`, line 302 of
/// its listing): five degrees in radians, used as a slope.
const BOATTAIL_SLOPE_LIMIT: f64 = -0.0872;

/// Shortest boattail for which the listing forms a boattail term
/// (NORMFO statement 29), calibres.
const MIN_BOATTAIL_LENGTH: f64 = 0.02;

/// Afterbody length above which the listing forms an afterbody term
/// (NORMFO statement 46), calibres.
const MIN_AFTERBODY_LENGTH: f64 = 0.01;

/// End of the afterbody tables (`FA`), calibres.
const MAX_AFTERBODY_LENGTH: f64 = 8.0;

/// End of the abscissa of the report's Figure 7, calibres.
const FIGURE_AFTERBODY_LENGTH: f64 = 7.0;

/// Limits the report states for its nose term (eq. (34), p. 18).
const FITTED_NOSE_LENGTH: f64 = 1.5;
const FITTED_BLUNTNESS: f64 = 0.5;

/// Lowest centre index of the five-point window in every table lookup of
/// `NORMFO` (the last argument of its calls of `INTERP`).
const INTERP_LOWEST_CENTRE: usize = 3;

/// `INTER5` (listing printed p. B-36): the value at `x` of the polynomial
/// of degree 4 through five points, in Lagrange's form, with the listing's
/// order of operations.
fn inter5(x: f64, xs: [f64; 5], fs: [f64; 5]) -> f64 {
    let [x1, x2, x3, x4, x5] = xs;
    let [f1, f2, f3, f4, f5] = fs;
    let a1 = (x - x2) * (x - x3) * (x - x4) * (x - x5);
    let a2 = (x - x1) * (x - x3) * (x - x4) * (x - x5);
    let a3 = (x - x1) * (x - x2) * (x - x4) * (x - x5);
    let a4 = (x - x1) * (x - x2) * (x - x3) * (x - x5);
    let a5 = (x - x1) * (x - x2) * (x - x3) * (x - x4);
    let d1 = (x1 - x2) * (x1 - x3) * (x1 - x4) * (x1 - x5);
    let d2 = (x2 - x1) * (x2 - x3) * (x2 - x4) * (x2 - x5);
    let d3 = (x3 - x1) * (x3 - x2) * (x3 - x4) * (x3 - x5);
    let d4 = (x4 - x1) * (x4 - x2) * (x4 - x3) * (x4 - x5);
    let d5 = (x5 - x1) * (x5 - x2) * (x5 - x3) * (x5 - x4);
    let c1 = a1 / d1;
    let c2 = a2 / d2;
    let c3 = a3 / d3;
    let c4 = a4 / d4;
    let c5 = a5 / d5;
    c1 * f1 + c2 * f2 + c3 * f3 + c4 * f4 + c5 * f5
}

/// `FD5` (listing printed p. B-17): the derivative at `x` of the
/// polynomial of degree 4 through five points, with the listing's order of
/// operations.
fn fd5(x: f64, xs: [f64; 5], fs: [f64; 5]) -> f64 {
    let [x1, x2, x3, x4, x5] = xs;
    let [f1, f2, f3, f4, f5] = fs;
    let a1 = (x - x4) * (x - x5) * (2.0 * x - x2 - x3) + (x - x2) * (x - x3) * (2.0 * x - x4 - x5);
    let a2 = (x - x4) * (x - x5) * (2.0 * x - x1 - x3) + (x - x1) * (x - x3) * (2.0 * x - x4 - x5);
    let a3 = (x - x4) * (x - x5) * (2.0 * x - x1 - x2) + (x - x1) * (x - x2) * (2.0 * x - x4 - x5);
    let a4 = (x - x3) * (x - x5) * (2.0 * x - x1 - x2) + (x - x1) * (x - x2) * (2.0 * x - x3 - x5);
    let a5 = (x - x3) * (x - x4) * (2.0 * x - x1 - x2) + (x - x1) * (x - x2) * (2.0 * x - x3 - x4);
    let d1 = (x1 - x2) * (x1 - x3) * (x1 - x4) * (x1 - x5);
    let d2 = (x2 - x1) * (x2 - x3) * (x2 - x4) * (x2 - x5);
    let d3 = (x3 - x1) * (x3 - x2) * (x3 - x4) * (x3 - x5);
    let d4 = (x4 - x1) * (x4 - x2) * (x4 - x3) * (x4 - x5);
    let d5 = (x5 - x1) * (x5 - x2) * (x5 - x3) * (x5 - x4);
    let c1 = a1 / d1;
    let c2 = a2 / d2;
    let c3 = a3 / d3;
    let c4 = a4 / d4;
    let c5 = a5 / d5;
    c1 * f1 + c2 * f2 + c3 * f3 + c4 * f4 + c5 * f5
}

/// The centre index (counted from 1, as in the listing) of the five-point
/// window that `INTERP` and `FDP5` use at `x` in a table of `n` abscissae
/// (listing printed pp. B-35 and B-18).
///
/// The listing counts up to the first abscissa greater than `x`
/// (`first_greater`, counted from 1; one past the table when there is
/// none), raises the index to `lowest` and lowers it to `n − 2`. The
/// listing's own search has no upper bound and would read past the table
/// for an `x` at or beyond its last abscissa; here the count stops one
/// past the table, which the second limit then lowers to `n − 2` exactly
/// as it lowers any index beyond it.
fn window_centre(first_greater: usize, lowest: usize, n: usize) -> usize {
    let raised = if first_greater <= lowest {
        lowest
    } else {
        first_greater
    };
    let highest = n.saturating_sub(2);
    if raised > highest { highest } else { raised }
}

/// The five consecutive entries of a ten-entry table whose middle one has
/// the index `centre`, counted from 1 (3 to 8; an index outside is taken
/// as the nearest of them).
fn window(table: &[f64; 10], centre: usize) -> [f64; 5] {
    let [t1, t2, t3, t4, t5, t6, t7, t8, t9, t10] = *table;
    match centre {
        0..=3 => [t1, t2, t3, t4, t5],
        4 => [t2, t3, t4, t5, t6],
        5 => [t3, t4, t5, t6, t7],
        6 => [t4, t5, t6, t7, t8],
        7 => [t5, t6, t7, t8, t9],
        _ => [t6, t7, t8, t9, t10],
    }
}

/// `INTERP` (listing printed p. B-35) on a ten-entry table: five-point
/// Lagrange interpolation at `x`, with the window of [`window_centre`]
/// for a table used over its first `n` entries.
fn interp(tx: &[f64; 10], ty: &[f64; 10], x: f64, n: usize) -> f64 {
    let first_greater = tx
        .iter()
        .position(|&abscissa| abscissa > x)
        .map_or(tx.len() + 1, |index| index + 1);
    let centre = window_centre(first_greater, INTERP_LOWEST_CENTRE, n);
    inter5(x, window(tx, centre), window(ty, centre))
}

/// What `NORMFO` reads from the rest of the report's program (`GEOM`,
/// `BLUNT`, `SKINF`), in calibres.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Inputs {
    /// `ANL`: the nose length.
    nose_length: f64,
    /// `THE`: the absolute slope of the profile at the aft end of the
    /// nose.
    nose_end_slope: f64,
    /// `VOLN`: the nose volume, calibres³.
    nose_volume: f64,
    /// `ALA`: the afterbody length.
    afterbody_length: f64,
    /// `BL`: the boattail length.
    boattail_length: f64,
    /// `RB(NN)`: the base radius after the effective-boattail rule.
    base_radius: f64,
    /// `RBP(NN)`: the boattail slope after the same rule.
    boattail_slope: f64,
}

/// What `NORMFO` computes at one Mach number: the three terms of the
/// normal-force slope, their centres of pressure in calibres aft of the
/// nose face, and the sums (per radian, referred to π d²/4 and d).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Terms {
    /// `CNALN`.
    nose: f64,
    /// `CNALA`.
    afterbody: f64,
    /// `CNALB`.
    boattail: f64,
    /// `XCPN`.
    nose_center: f64,
    /// `XCPA`.
    afterbody_center: f64,
    /// `XCPB`.
    boattail_center: f64,
    /// `CNAL`.
    normal_force_slope: f64,
    /// `CMAL`: the pitching-moment slope about the nose face, nose-up
    /// positive.
    pitching_moment_slope: f64,
}

/// Subroutine `NORMFO` (F. G. Moore, NWL TR-2796, Appendix B, listing
/// printed pp. B-41 and B-42; statement numbers in the comments), with the
/// listing's constants and order of operations, evaluated in `f64`.
///
/// Method: closed-form expressions and five-point Lagrange interpolation
/// in the listing's tables. No iteration and no step control. The rounding
/// error is a few units of 1e-16 relative to the largest term of each sum.
fn normfo(inputs: &Inputs, mach: f64, tables: &Tables) -> Terms {
    let anl = inputs.nose_length;
    let ala = inputs.afterbody_length;
    let bl = inputs.boattail_length;
    let rb = inputs.base_radius;
    let rbp = inputs.boattail_slope;

    // Boattail, statements 29 to 39. The second table is entered with 9
    // as its length, as in the listing (statement 38).
    let cnalb = if bl >= MIN_BOATTAIL_LENGTH {
        let g = if mach > 1.0 {
            let f12 = sqrt(mach * mach - 1.0); // 37
            interp(&tables.f2, &tables.g2, f12, 9) // 38
        } else {
            let f11 = sqrt(1.0 - mach * mach); // 33
            interp(&tables.f1, &tables.g1, f11, 10) // 34
        };
        -g * (1.0 - 4.0 * rb * rb) // 35, 39
    } else {
        0.0 // 30
    };

    // Nose, statements 40 to 45.
    let the = fabs(inputs.nose_end_slope); // 40 to 42
    let a11 = interp(&tables.am, &tables.a1, mach, 10); // 43
    let a22 = interp(&tables.am, &tables.a2, mach, 10); // 44
    let cnaln = -a11 * the + a22; // 45

    // Afterbody, statements 46 to 61.
    let cnala = if ala > MIN_AFTERBODY_LENGTH {
        let d071 = interp(&tables.fa, &tables.d07, ala, 10); // 49
        let d081 = interp(&tables.fa, &tables.d08, ala, 10); // 50
        let d101 = interp(&tables.fa, &tables.d10, ala, 10); // 51
        let d061 = interp(&tables.fa, &tables.d06, ala, 10); // 52
        if mach >= 0.8 {
            // 53, 59 to 61
            let d121 = interp(&tables.fa, &tables.d12, ala, 10);
            let d111 = d121;
            inter5(
                mach,
                [0.7, 0.8, 1.0, 1.1, 1.2],
                [d071, d081, d101, d111, d121],
            )
        } else {
            let d041 = 0.0; // 54
            let mut cnala = inter5(
                mach,
                [0.4, 0.6, 0.7, 0.8, 1.0],
                [d041, d061, d071, d081, d101],
            ); // 55
            if mach < 0.6 {
                cnala = 5.0 * d061 * (mach - 0.4); // 56
            }
            if mach < 0.4 {
                cnala = 0.0; // 57
            }
            cnala
        }
    } else {
        0.0 // 47
    };

    let cnal = cnala + cnaln + cnalb; // 62
    let xcpn = anl - inputs.nose_volume / (LISTING_PI * RREF * RREF); // 63
    // 65, 66 (statement 64 is overwritten by them and is not ported).
    let xcpb = bl
        * (1.0 - LISTING_PI * (RREF * RREF - RREF * bl * fabs(rbp) + bl * bl / 3.0 * rbp * rbp))
        + anl
        + ala;
    // 68 to 70 (statement 67 is overwritten by them and is not ported).
    let xcp1 = interp(&tables.fa, &tables.xcpla, ala, 10);
    let xcp = xcp1 * ala;
    let xcpa = anl + xcp;
    let cmal = -(cnaln * xcpn + cnala * xcpa + cnalb * xcpb); // 71

    Terms {
        nose: cnaln,
        afterbody: cnala,
        boattail: cnalb,
        nose_center: xcpn,
        afterbody_center: xcpa,
        boattail_center: xcpb,
        normal_force_slope: cnal,
        pitching_moment_slope: cmal,
    }
}

/// The effective boattail of the listing (`GEOM`, lines 301 to 303 of its listing):
/// one degree is taken off the boattail angle, as a slope, nothing steeper
/// than 0.0872 is credited, and the base radius is moved to match.
///
/// Returns the slope of the cone as given, the slope used and the base
/// radius used (calibres).
fn effective_boattail(boattail_length: f64, base_diameter: f64) -> (f64, f64, f64) {
    let given = (0.5 * base_diameter - RREF) / boattail_length;
    let mut slope = given + BOATTAIL_SLOPE_ALLOWANCE; // 301
    if slope < BOATTAIL_SLOPE_LIMIT {
        slope = BOATTAIL_SLOPE_LIMIT; // 302
    }
    let base_radius = slope * boattail_length + RREF; // 303
    (given, slope, base_radius)
}

fn invalid(parameter: &'static str, value: f64, expected: &'static str) -> Error {
    Error::InvalidParameter {
        parameter,
        value,
        expected,
    }
}

fn withheld(feature: &'static str, reason: &'static str) -> Error {
    Error::Moore72GeometryWithheld { feature, reason }
}

const NO_SAMPLE_REASON: &str = "the report prints no result of its program for such a body against which the port could be checked; the estimator is offered for a nose with a flat meplat, a cylindrical afterbody and a conical boattail";
const POINTED_REASON: &str = "the report prints no result of its program for a pointed nose, and the part of the 1972 listing that prepares one reads a variable before it is set; the estimator is offered for a nose with a flat meplat, a cylindrical afterbody and a conical boattail";
const CAP_REASON: &str = "the listing measures the lengths of a body with a rounded nose cap from two different origins, and the report prints no result for one; the estimator is offered for a nose with a flat meplat, a cylindrical afterbody and a conical boattail";
const NOSE_SEGMENTS_REASON: &str = "the report's program handles a nose of two segments by a separate path (its input NN1A = 2); which slope its nose term then reads could not be verified, and the report prints no result for one. Describe the nose as one line or one arc, or give its points to from_points";
const STEP_REASON: &str = "the method has no term for a step in the profile (a rotating band, a cannelure, a shoulder); it is not dropped silently, so describe the body without it if that is acceptable";
const SHAPE_REASON: &str = "the estimator is offered for a profile made of a nose that starts at a flat meplat and rises without decreasing to the largest radius, then one straight cylinder at that radius, then one cone narrowing to the base";
const BOATTAIL_CONE_REASON: &str =
    "the listing's effective-boattail rule is defined for a single cone";
const SHALLOW_REASON: &str = "the listing takes one degree off the boattail angle (1/57.293 as a slope); for a cone this shallow the effective base would be as wide as the cylinder or wider, which the method does not describe";
const FLARE_REASON: &str = "the boattail term of the method is a loss of normal force on a base narrower than the cylinder; a flare is not described";
const LONG_AFTERBODY_REASON: &str =
    "the afterbody tables of the listing end at 8 calibres and are not extrapolated";
const NEGATIVE_REASON: &str = "the boattail term of the method outweighs its nose and afterbody terms for this body at a Mach number from 0 to 1.18, so the estimated normal-force slope is not positive and no centre of pressure exists; such a body is far from those behind the method";

/// The geometry of a projectile as the Moore 1972 normal-force estimator
/// reads it: a nose that starts at a flat meplat, a cylindrical afterbody
/// and a conical boattail, in calibres (multiples of the reference
/// diameter, which is the diameter of the cylinder), with the centre of
/// gravity.
///
/// The routine (`NORMFO` of F. G. Moore, NWL TR-2796, Appendix B) uses
/// seven numbers of the body: the nose length, the slope of the profile at
/// the aft end of the nose, the nose volume, the afterbody length, the
/// boattail length and, from the listing's effective-boattail rule, the
/// base radius and boattail slope. The four constructors differ in where
/// the nose-end slope and the nose volume come from:
///
/// - [`Self::from_profile`]: exactly, from a [`Profile`] of lines and
///   arcs;
/// - [`Self::from_geometry`]: the same, for the body of a
///   [`ProjectileGeometry`];
/// - [`Self::from_points`]: from a table of profile points, the form of
///   the report's own input, by the report's five-point formulas;
/// - [`Self::new`]: given directly.
///
/// **Experimental.**
///
/// # Example
///
/// ```
/// use openballistics::estimation::Profile;
/// use openballistics::estimation::moore72::Moore72Geometry;
/// use openballistics::units::Length;
///
/// // A cone frustum nose 2.5 calibres long from a 0.2-calibre meplat, a
/// // 2-calibre cylinder and a 0.5-calibre boattail to a 0.9-calibre base.
/// let d = Length::from_millimeters(100.0);
/// let profile = Profile::builder(0.0 * d, 0.1 * d)
///     .line_to(2.5 * d, 0.5 * d)
///     .line_to(4.5 * d, 0.5 * d)
///     .line_to(5.0 * d, 0.45 * d)
///     .build()?;
/// let geometry = Moore72Geometry::from_profile(&profile, 2.9 * d)?;
/// assert!((geometry.nose_end_slope() - 0.16).abs() < 1e-15);
/// assert!((geometry.afterbody_length() - 2.0).abs() < 1e-15);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "Moore72GeometryData", into = "Moore72GeometryData")
)]
#[non_exhaustive]
pub struct Moore72Geometry {
    reference_diameter: Length,
    nose_length: f64,
    nose_end_slope: f64,
    nose_volume: f64,
    afterbody_length: f64,
    boattail_length: f64,
    base_diameter: f64,
    center_of_gravity: f64,
    meplat_diameter: Option<f64>,
}

impl Moore72Geometry {
    /// A body given by the seven numbers the routine reads, for a caller
    /// who has them from elsewhere. All lengths in calibres of the
    /// reference diameter, which must be the diameter of the cylindrical
    /// afterbody.
    ///
    /// - `reference_diameter`: finite and positive. It does not enter the
    ///   coefficients.
    /// - `nose_length`: from the meplat face to the start of the cylinder;
    ///   finite and positive.
    /// - `nose_end_slope`: the tangent of the angle between the profile
    ///   and the axis at the aft end of the nose (the tan δ* of the
    ///   report's eq. (34)): 0 for a nose that meets the cylinder
    ///   tangentially, the tangent of the half-angle for a cone. Finite
    ///   and not negative.
    /// - `nose_volume`: the volume of the nose in cubic calibres (the
    ///   volume divided by the cube of the reference diameter); more than
    ///   0 and at most that of a cylinder of the nose's length,
    ///   π/4 × `nose_length`.
    /// - `afterbody_length`: the length of the cylinder; more than 0.01
    ///   and at most 8.
    /// - `boattail_length`: at least 0.02.
    /// - `base_diameter`: the actual diameter of the base, before the
    ///   listing's effective-boattail rule (applied by the estimator):
    ///   0 or more, and small enough for the boattail to be steeper than
    ///   one degree.
    /// - `center_of_gravity`: calibres aft of the meplat face; more than 0
    ///   and less than the total length.
    ///
    /// This constructor cannot see the shape: the caller asserts that the
    /// body is of the kind the estimator is offered for (a nose starting
    /// at a flat meplat and rising to the cylinder, one cylinder, one
    /// conical boattail, no band or step). State the meplat with
    /// [`Self::with_meplat_diameter`] to have the report's limit on it
    /// checked.
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] if a value is not finite or is
    ///   outside the ranges above.
    /// - [`Error::Moore72GeometryWithheld`] for a body without a
    ///   cylindrical afterbody (0.01 calibre or less), with an afterbody
    ///   longer than 8 calibres, without a boattail (shorter than 0.02
    ///   calibre), with a boattail whose slope is 1/57.293 or less (one
    ///   degree, taken as a slope, as the listing does), with a flare, or
    ///   whose estimated normal-force slope is not positive at every Mach
    ///   number of [`MACH_NUMBERS`] (a very long boattail).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        reference_diameter: Length,
        nose_length: f64,
        nose_end_slope: f64,
        nose_volume: f64,
        afterbody_length: f64,
        boattail_length: f64,
        base_diameter: f64,
        center_of_gravity: f64,
    ) -> Result<Self, Error> {
        let diameter = reference_diameter.meters();
        if !(diameter.is_finite() && diameter > 0.0) {
            return Err(invalid(
                "reference diameter",
                diameter,
                "a finite, positive reference diameter (m)",
            ));
        }
        if !(nose_length.is_finite() && nose_length > 0.0) {
            return Err(invalid(
                "nose length",
                nose_length,
                "a finite, positive nose length (calibres)",
            ));
        }
        if !(nose_end_slope.is_finite() && nose_end_slope >= 0.0) {
            return Err(invalid(
                "nose end slope",
                nose_end_slope,
                "a finite slope of at least 0 at the aft end of the nose (the tangent of the angle between the profile and the axis)",
            ));
        }
        if !(nose_volume.is_finite()
            && nose_volume > 0.0
            && nose_volume <= core::f64::consts::FRAC_PI_4 * nose_length)
        {
            return Err(invalid(
                "nose volume",
                nose_volume,
                "a nose volume (cubic calibres) more than 0 and at most π/4 times the nose length, the volume of a cylinder of that length",
            ));
        }
        if !(afterbody_length.is_finite() && afterbody_length >= 0.0) {
            return Err(invalid(
                "afterbody length",
                afterbody_length,
                "a finite afterbody length (calibres) more than 0.01 and at most 8",
            ));
        }
        if afterbody_length <= MIN_AFTERBODY_LENGTH {
            return Err(withheld(
                "a body without a cylindrical afterbody",
                NO_SAMPLE_REASON,
            ));
        }
        if afterbody_length > MAX_AFTERBODY_LENGTH {
            return Err(withheld(
                "an afterbody longer than 8 calibres",
                LONG_AFTERBODY_REASON,
            ));
        }
        if !(boattail_length.is_finite() && boattail_length >= 0.0) {
            return Err(invalid(
                "boattail length",
                boattail_length,
                "a finite boattail length (calibres) of at least 0.02",
            ));
        }
        if boattail_length < MIN_BOATTAIL_LENGTH {
            return Err(withheld("a body without a boattail", NO_SAMPLE_REASON));
        }
        if !(base_diameter.is_finite() && base_diameter >= 0.0) {
            return Err(invalid(
                "base diameter",
                base_diameter,
                "a finite base diameter (calibres) of at least 0 and less than 1",
            ));
        }
        if base_diameter > 1.0 {
            return Err(withheld(
                "a flare (a base wider than the cylinder)",
                FLARE_REASON,
            ));
        }
        let (given_slope, _, _) = effective_boattail(boattail_length, base_diameter);
        if given_slope + BOATTAIL_SLOPE_ALLOWANCE >= 0.0 {
            return Err(withheld(
                "a boattail shallower than one degree",
                SHALLOW_REASON,
            ));
        }
        let total_length = nose_length + afterbody_length + boattail_length;
        if !(center_of_gravity.is_finite()
            && center_of_gravity > 0.0
            && center_of_gravity < total_length)
        {
            return Err(invalid(
                "centre of gravity",
                center_of_gravity,
                "a centre of gravity more than 0 and less than the total length, in calibres aft of the meplat face",
            ));
        }
        let geometry = Self {
            reference_diameter,
            nose_length,
            nose_end_slope,
            nose_volume,
            afterbody_length,
            boattail_length,
            base_diameter,
            center_of_gravity,
            meplat_diameter: None,
        };
        // The centre of pressure is the ratio of the moment and the force
        // slopes; it exists only where the force slope does not vanish.
        let inputs = geometry.inputs();
        let positive = MACH_NUMBERS.iter().all(|&mach| {
            let slope = normfo(&inputs, mach, &TABLES).normal_force_slope;
            slope.is_finite() && slope > 0.0
        });
        if !positive {
            return Err(withheld(
                "a body whose estimated normal-force slope is zero or negative",
                NEGATIVE_REASON,
            ));
        }
        Ok(geometry)
    }

    /// States the diameter of the meplat, in calibres: more than 0 and
    /// less than 1.
    ///
    /// The meplat diameter does not enter any coefficient. It is kept so
    /// that a meplat wider than 0.5 calibre raises
    /// [`Moore72Warning::MeplatLargerThanFitted`].
    /// [`Self::from_profile`], [`Self::from_geometry`] and
    /// [`Self::from_points`] state it themselves.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is not finite or
    /// is outside its range.
    pub fn with_meplat_diameter(mut self, diameter: f64) -> Result<Self, Error> {
        if !(diameter.is_finite() && diameter > 0.0 && diameter < 1.0) {
            return Err(invalid(
                "meplat diameter",
                diameter,
                "a meplat diameter (calibres) more than 0 and less than 1",
            ));
        }
        self.meplat_diameter = Some(diameter);
        Ok(self)
    }

    /// The geometry of a body given by its exact profile: the primary
    /// constructor.
    ///
    /// The profile must be, in order from its start:
    ///
    /// 1. a start point at a radius above zero (the flat meplat face);
    /// 2. the nose: one segment (a line or an arc) on which the radius
    ///    never decreases, ending at the largest radius of the profile;
    /// 3. the afterbody: exactly one straight segment at that largest
    ///    radius, more than 0.01 and at most 8 calibres long;
    /// 4. the boattail: exactly one straight segment narrowing to the end
    ///    of the profile, at least 0.02 calibre long and steeper than one
    ///    degree.
    ///
    /// The reference diameter is twice the largest radius, the diameter of
    /// the cylinder. `center_of_gravity` is the axial coordinate of the
    /// centre of gravity in the coordinate of the profile, as
    /// [`MassProperties::center_of_gravity`](crate::estimation::MassProperties::center_of_gravity)
    /// gives it; it must lie inside the body. (For a profile that starts
    /// at x = 0 it is the distance aft of the meplat face.)
    ///
    /// The nose-end slope is the analytic slope of the nose segment at its
    /// end (0 for an arc that meets the cylinder tangentially) and the
    /// nose volume the exact volume of its solid of revolution. Nothing is sampled, so the result does not depend on
    /// any discretisation. This departs from the report's program, which
    /// takes the slope from a five-point formula through input points and
    /// the volume from a trapezoid sum over a grid; see the
    /// [module documentation](self).
    ///
    /// A nose of several segments is not offered: the report's program
    /// treats a two-segment nose by a separate path that could not be
    /// verified. Its sample case has a nose of one smooth curve.
    ///
    /// # Errors
    ///
    /// - [`Error::Moore72GeometryWithheld`] for a profile of another
    ///   kind, naming what was found: a pointed nose or a rounded nose
    ///   cap (start radius 0), a step in radius anywhere (a rotating
    ///   band, a cannelure), a nose of more than one segment, a nose
    ///   whose radius decreases or exceeds the cylinder's, no cylinder,
    ///   no boattail, a boattail that is not one
    ///   cone, a flare, and everything [`Self::new`] withholds.
    /// - [`Error::InvalidParameter`] if the centre of gravity is not
    ///   inside the body, or the nose is perpendicular to the axis where
    ///   it meets the cylinder.
    pub fn from_profile(profile: &Profile, center_of_gravity: Length) -> Result<Self, Error> {
        let diameter = 2.0 * profile.max_radius().meters();
        let center_of_gravity =
            (center_of_gravity.meters() - profile.start_x().meters()) / diameter;
        Self::from_profile_with(profile, Length::from_meters(diameter), center_of_gravity)
    }

    /// [`Self::from_profile`] with the reference diameter stated (it must
    /// be twice the largest radius of the profile) and the centre of
    /// gravity in calibres aft of the profile's start.
    #[allow(clippy::float_cmp)]
    fn from_profile_with(
        profile: &Profile,
        reference_diameter: Length,
        center_of_gravity: f64,
    ) -> Result<Self, Error> {
        let largest = profile.max_radius().meters();
        let diameter = 2.0 * largest;
        let start_radius = profile.start_radius().meters();
        let parts = profile.parts();
        let first = parts.first();
        if start_radius <= 0.0 {
            let perpendicular = first.is_some_and(|part| part.start_slope.is_infinite());
            return Err(if perpendicular {
                withheld("a rounded or spherical nose cap", CAP_REASON)
            } else {
                withheld("a sharp-pointed nose", POINTED_REASON)
            });
        }

        // Steps: a part that does not start where the previous one ended.
        let mut radius = start_radius;
        for part in &parts {
            if part.start_radius != radius {
                return Err(withheld(
                    "a step in the profile (a rotating band, a cannelure or a shoulder)",
                    STEP_REASON,
                ));
            }
            radius = part.end_radius;
        }
        if profile.end_radius().meters() != radius {
            return Err(withheld(
                "a step in the profile (a rotating band, a cannelure or a shoulder)",
                STEP_REASON,
            ));
        }

        let is_cylinder = |part: &ProfilePart| {
            part.straight && part.start_radius == largest && part.end_radius == largest
        };
        let [nose @ .., afterbody, boattail] = parts.as_slice() else {
            // Fewer than two parts: a single part of positive length.
            return Err(match first {
                Some(part) if is_cylinder(part) => {
                    withheld("a body without a boattail", NO_SAMPLE_REASON)
                }
                _ => withheld("a body without a cylindrical afterbody", NO_SAMPLE_REASON),
            });
        };
        if boattail.end_radius > boattail.start_radius {
            return Err(withheld(
                "a flare (a base wider than the cylinder)",
                FLARE_REASON,
            ));
        }
        if is_cylinder(boattail) {
            return Err(withheld("a body without a boattail", NO_SAMPLE_REASON));
        }
        if !boattail.straight {
            return Err(withheld(
                "a boattail that is not one cone",
                BOATTAIL_CONE_REASON,
            ));
        }
        if !is_cylinder(afterbody) {
            return Err(
                if afterbody.end_radius < afterbody.start_radius || !afterbody.monotone {
                    withheld("a boattail that is not one cone", BOATTAIL_CONE_REASON)
                } else {
                    withheld("a body without a cylindrical afterbody", NO_SAMPLE_REASON)
                },
            );
        }
        let Some(shoulder) = nose.last() else {
            return Err(withheld(
                "a body without a nose ahead of its cylinder",
                SHAPE_REASON,
            ));
        };
        if nose.len() > 1 {
            return Err(
                if nose.iter().any(|part| {
                    is_cylinder(part) || part.end_radius < part.start_radius || !part.monotone
                }) {
                    withheld(
                        "a nose whose radius does not rise steadily to one cylinder (a bulge, a waist, a second cylinder or a profile whose largest diameter is not the cylinder)",
                        SHAPE_REASON,
                    )
                } else {
                    withheld("a nose of more than one segment", NOSE_SEGMENTS_REASON)
                },
            );
        }
        for part in nose {
            if is_cylinder(part) {
                return Err(withheld(
                    "a profile with more than one segment at its largest radius",
                    SHAPE_REASON,
                ));
            }
            if part.end_radius < part.start_radius || !part.monotone {
                return Err(withheld(
                    "a nose whose radius does not rise steadily to the cylinder (a bulge, a waist or a profile whose largest diameter is not the cylinder)",
                    SHAPE_REASON,
                ));
            }
        }
        if !shoulder.end_slope.is_finite() {
            return Err(invalid(
                "nose end slope",
                shoulder.end_slope,
                "a nose that is not perpendicular to the axis where it meets the cylinder",
            ));
        }

        let start = profile.start_x().meters();
        // ∫ f² dx over the nose, m³; the volume is π times it.
        let radius_squared_integral: f64 =
            nose.iter().map(|part| part.radius_squared_integral).sum();
        let nose_volume =
            core::f64::consts::PI * radius_squared_integral / (diameter * diameter * diameter);
        Self::new(
            reference_diameter,
            (afterbody.start_x - start) / diameter,
            fabs(shoulder.end_slope),
            nose_volume,
            (afterbody.end_x - afterbody.start_x) / diameter,
            (boattail.end_x - boattail.start_x) / diameter,
            boattail.end_radius / largest,
            center_of_gravity,
        )?
        .with_meplat_diameter(start_radius / largest)
    }

    /// The geometry of the body a [`ProjectileGeometry`] describes (the
    /// drag estimator's description), as
    /// [`Profile::from_geometry`] followed by [`Self::from_profile`].
    ///
    /// That description is sufficient when it is the true profile: a nose
    /// of one arc or cone cut off by a meplat, a cylinder and a conical
    /// boattail, without a rotating band. `center_of_gravity` is in
    /// calibres aft of the meplat face.
    ///
    /// # Errors
    ///
    /// - [`Error::Moore72GeometryWithheld`] for a body with a rotating
    ///   band, without a meplat, without a boattail, with a flare, or
    ///   anything else [`Self::from_profile`] withholds.
    /// - [`Error::InvalidParameter`] as [`Profile::from_geometry`] and
    ///   [`Self::from_profile`].
    pub fn from_geometry(
        geometry: &ProjectileGeometry,
        center_of_gravity: f64,
    ) -> Result<Self, Error> {
        #[allow(clippy::float_cmp)]
        if geometry.band_diameter() != 1.0 {
            return Err(withheld(
                "a step in the profile (a rotating band, a cannelure or a shoulder)",
                STEP_REASON,
            ));
        }
        if geometry.meplat_diameter() <= 0.0 {
            return Err(withheld("a sharp-pointed nose", POINTED_REASON));
        }
        if geometry.base_diameter() > 1.0 {
            return Err(withheld(
                "a flare (a base wider than the cylinder)",
                FLARE_REASON,
            ));
        }
        let profile = Profile::from_geometry(geometry)?;
        Self::from_profile_with(&profile, geometry.reference_diameter(), center_of_gravity)
    }

    /// The geometry of a body given by a table of profile points, the
    /// form of the input of the report's program (its card 6).
    ///
    /// `points` are (x, radius) pairs in calibres of the reference
    /// diameter, with x increasing from the meplat face:
    ///
    /// - the first `nose_point_count` points (at least 5) lie along the
    ///   nose, from the edge of the meplat (radius above 0) to the start
    ///   of the cylinder (radius exactly 0.5), with strictly increasing x
    ///   and radii that never decrease;
    /// - the next point is the end of the cylinder (radius exactly 0.5);
    /// - the last point is the base.
    ///
    /// `center_of_gravity` is in calibres aft of the first point.
    ///
    /// The nose-end slope is the derivative, at the last nose point, of
    /// the polynomial of degree 4 through the last five nose points: the
    /// report's own formula (`FDP5` and `FD5` of its listing). The nose
    /// volume is the exact integral of π r² of the report's own
    /// interpolant of the nose points (`INTERP`: on each interval between
    /// two points, the polynomial of degree 4 through five neighbouring
    /// points), from the first to the last nose point. Each interval is
    /// integrated by a five-point Gauss–Legendre rule, which is exact for
    /// the polynomial of degree 8 that the integrand is there, so the
    /// volume is exact to rounding and nothing is tunable. The report's
    /// program instead sums trapezoids over a grid that depends on its
    /// mesh inputs and on the Mach number; see the
    /// [module documentation](self).
    ///
    /// The result is that of the point table, which describes the body
    /// only as well as its points do: with eight points to four decimals
    /// the slope differs from that of the exact profile enough to move the
    /// normal-force slope by a few thousandths.
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] for fewer than 5 nose points, a
    ///   number of points other than `nose_point_count` + 2, a value that
    ///   is not finite, x that does not increase, a nose radius that is
    ///   not above 0, decreases or exceeds 0.5, a nose or cylinder that
    ///   does not end at the radius 0.5 exactly, and as [`Self::new`].
    /// - [`Error::Moore72GeometryWithheld`] as [`Self::new`].
    pub fn from_points(
        reference_diameter: Length,
        points: &[(f64, f64)],
        nose_point_count: usize,
        center_of_gravity: f64,
    ) -> Result<Self, Error> {
        #[allow(clippy::cast_precision_loss)]
        let count = |n: usize| n as f64;
        if nose_point_count < 5 {
            return Err(invalid(
                "nose point count",
                count(nose_point_count),
                "at least 5 points along the nose (the report's formulas use five)",
            ));
        }
        let Some((nose, [shoulder, base])) = points
            .split_at_checked(nose_point_count)
            .and_then(|(nose, rest)| Some((nose, <&[(f64, f64); 2]>::try_from(rest).ok()?)))
        else {
            return Err(invalid(
                "point count",
                count(points.len()),
                "the nose points followed by exactly two more: the end of the cylinder and the base",
            ));
        };
        let mut previous: Option<(f64, f64)> = None;
        for &(x, r) in points {
            if !x.is_finite() {
                return Err(invalid(
                    "profile coordinate",
                    x,
                    "a finite axial coordinate (calibres)",
                ));
            }
            if !(r.is_finite() && r >= 0.0) {
                return Err(invalid(
                    "profile radius",
                    r,
                    "a finite radius (calibres) of at least 0",
                ));
            }
            if previous.is_some_and(|(x_before, _)| x <= x_before) {
                return Err(invalid(
                    "profile coordinate",
                    x,
                    "axial coordinates (calibres) that increase strictly from point to point",
                ));
            }
            previous = Some((x, r));
        }
        let mut radius_before = 0.0;
        for &(_, r) in nose {
            if !(r > 0.0 && r >= radius_before && r <= RREF) {
                return Err(invalid(
                    "profile radius",
                    r,
                    "nose radii (calibres) above 0 that never decrease and are at most 0.5: the reference diameter is that of the cylinder, and the nose starts at a flat meplat",
                ));
            }
            radius_before = r;
        }
        let (Some(&(start_x, meplat_radius)), Some(&(nose_end_x, nose_end_radius))) =
            (nose.first(), nose.last())
        else {
            return Err(invalid(
                "nose point count",
                count(nose_point_count),
                "at least 5 points along the nose (the report's formulas use five)",
            ));
        };
        #[allow(clippy::float_cmp)]
        if nose_end_radius != RREF || shoulder.1 != RREF {
            return Err(invalid(
                "profile radius",
                if nose_end_radius == RREF {
                    shoulder.1
                } else {
                    nose_end_radius
                },
                "a radius of exactly 0.5 calibre at the last nose point and at the end of the cylinder: the reference diameter is that of the cylinder",
            ));
        }

        // FDP5 at the last nose point: its search finds no nose abscissa
        // greater, so the window is the last five nose points.
        let nose_end_slope = nose_window(nose, nose_point_count)
            .map(|(xs, rs)| fabs(fd5(nose_end_x, xs, rs)))
            .ok_or_else(|| {
                invalid(
                    "nose point count",
                    count(nose_point_count),
                    "at least 5 points along the nose (the report's formulas use five)",
                )
            })?;

        // ∫ r² dx of the INTERP interpolant, interval by interval.
        let rule = gauss_legendre_rule(5);
        let mut radius_squared_integral = 0.0;
        for (index, pair) in nose.windows(2).enumerate() {
            let &[(xa, _), (xb, _)] = pair else {
                continue;
            };
            // On [X(i), X(i+1)), counted from 1, the first abscissa
            // greater than x is X(i+1); `index` is i − 1.
            let centre = window_centre(index + 2, INTERP_LOWEST_CENTRE, nose_point_count);
            let Some((xs, rs)) = nose_window(nose, centre + 2) else {
                continue;
            };
            let half = 0.5 * (xb - xa);
            let middle = 0.5 * (xa + xb);
            for &(node, weight) in &rule {
                let r = inter5(middle + half * node, xs, rs);
                radius_squared_integral += weight * half * r * r;
            }
        }
        let nose_volume = core::f64::consts::PI * radius_squared_integral;

        Self::new(
            reference_diameter,
            nose_end_x - start_x,
            nose_end_slope,
            nose_volume,
            shoulder.0 - nose_end_x,
            base.0 - shoulder.0,
            2.0 * base.1,
            center_of_gravity,
        )?
        .with_meplat_diameter(2.0 * meplat_radius)
    }

    /// The reference diameter: the diameter of the cylindrical afterbody.
    #[must_use]
    pub fn reference_diameter(&self) -> Length {
        self.reference_diameter
    }

    /// The total length, calibres: nose, afterbody and boattail.
    #[must_use]
    pub fn total_length(&self) -> f64 {
        self.nose_length + self.afterbody_length + self.boattail_length
    }

    /// The nose length, calibres, from the meplat face to the start of
    /// the cylinder.
    #[must_use]
    pub fn nose_length(&self) -> f64 {
        self.nose_length
    }

    /// The slope of the profile at the aft end of the nose: the tangent of
    /// the angle δ* of the report's eq. (34).
    #[must_use]
    pub fn nose_end_slope(&self) -> f64 {
        self.nose_end_slope
    }

    /// The nose volume, cubic calibres.
    #[must_use]
    pub fn nose_volume(&self) -> f64 {
        self.nose_volume
    }

    /// The length of the cylindrical afterbody, calibres.
    #[must_use]
    pub fn afterbody_length(&self) -> f64 {
        self.afterbody_length
    }

    /// The boattail length, calibres.
    #[must_use]
    pub fn boattail_length(&self) -> f64 {
        self.boattail_length
    }

    /// The actual base diameter, calibres.
    #[must_use]
    pub fn base_diameter(&self) -> f64 {
        self.base_diameter
    }

    /// The slope of the boattail cone as given: (base radius − 0.5) /
    /// boattail length, negative.
    #[must_use]
    pub fn boattail_slope(&self) -> f64 {
        effective_boattail(self.boattail_length, self.base_diameter).0
    }

    /// The base diameter the estimator uses, calibres, after the
    /// listing's effective-boattail rule (`GEOM`, lines 301 to 303 of its listing):
    /// that of a cone of the same length with the slope of
    /// [`Self::effective_boattail_slope`]. Wider than the actual base.
    #[must_use]
    pub fn effective_base_diameter(&self) -> f64 {
        2.0 * effective_boattail(self.boattail_length, self.base_diameter).2
    }

    /// The boattail slope the estimator uses (negative): the slope as
    /// given plus 1/57.293 (one degree taken off the angle), and no
    /// steeper than −0.0872 (five degrees). Both numbers are the
    /// listing's (`GEOM`, lines 301 and 302 of its listing). The report's text
    /// (p. 25) explains the rule by the boundary layer on the boattail
    /// and names other figures: at most six degrees before separation,
    /// and a quarter to half a degree for the displacement thickness.
    #[must_use]
    pub fn effective_boattail_slope(&self) -> f64 {
        effective_boattail(self.boattail_length, self.base_diameter).1
    }

    /// The centre of gravity, calibres aft of the meplat face.
    #[must_use]
    pub fn center_of_gravity(&self) -> f64 {
        self.center_of_gravity
    }

    /// The meplat diameter, calibres, if it is known.
    #[must_use]
    pub fn meplat_diameter(&self) -> Option<f64> {
        self.meplat_diameter
    }

    /// What `NORMFO` reads.
    fn inputs(&self) -> Inputs {
        let (_, boattail_slope, base_radius) =
            effective_boattail(self.boattail_length, self.base_diameter);
        Inputs {
            nose_length: self.nose_length,
            nose_end_slope: self.nose_end_slope,
            nose_volume: self.nose_volume,
            afterbody_length: self.afterbody_length,
            boattail_length: self.boattail_length,
            base_radius,
            boattail_slope,
        }
    }

    /// The warnings of an estimate for this geometry.
    fn warnings(&self) -> Vec<Moore72Warning> {
        let mut warnings = Vec::new();
        let (given_slope, used_slope, _) =
            effective_boattail(self.boattail_length, self.base_diameter);
        if given_slope + BOATTAIL_SLOPE_ALLOWANCE < BOATTAIL_SLOPE_LIMIT {
            warnings.push(Moore72Warning::BoattailAngleLimited {
                given_slope,
                used_slope,
            });
        }
        if self.nose_length < FITTED_NOSE_LENGTH {
            warnings.push(Moore72Warning::NoseShorterThanFitted {
                nose_length: self.nose_length,
            });
        }
        if let Some(meplat_diameter) = self.meplat_diameter {
            if meplat_diameter > FITTED_BLUNTNESS {
                warnings.push(Moore72Warning::MeplatLargerThanFitted { meplat_diameter });
            }
        }
        if self.afterbody_length > FIGURE_AFTERBODY_LENGTH {
            warnings.push(Moore72Warning::AfterbodyBeyondFigure {
                afterbody_length: self.afterbody_length,
            });
        }
        warnings.push(Moore72Warning::AboveSampleMachSpan {
            above: SAMPLE_MACH_SPAN.1,
            to: MACH_RANGE.1,
        });
        warnings
    }
}

/// The five nose points that end at the point number `last` (counted from
/// 1), as abscissae and radii.
fn nose_window(nose: &[(f64, f64)], last: usize) -> Option<([f64; 5], [f64; 5])> {
    let &[p1, p2, p3, p4, p5] = nose.get(last.checked_sub(5)?..last)? else {
        return None;
    };
    Some((
        [p1.0, p2.0, p3.0, p4.0, p5.0],
        [p1.1, p2.1, p3.1, p4.1, p5.1],
    ))
}

/// Serialized form of a [`Moore72Geometry`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct Moore72GeometryData {
    reference_diameter: Length,
    nose_length: f64,
    nose_end_slope: f64,
    nose_volume: f64,
    afterbody_length: f64,
    boattail_length: f64,
    base_diameter: f64,
    center_of_gravity: f64,
    #[serde(default)]
    meplat_diameter: Option<f64>,
}

#[cfg(feature = "serde")]
impl TryFrom<Moore72GeometryData> for Moore72Geometry {
    type Error = Error;
    fn try_from(data: Moore72GeometryData) -> Result<Self, Error> {
        let geometry = Self::new(
            data.reference_diameter,
            data.nose_length,
            data.nose_end_slope,
            data.nose_volume,
            data.afterbody_length,
            data.boattail_length,
            data.base_diameter,
            data.center_of_gravity,
        )?;
        match data.meplat_diameter {
            Some(diameter) => geometry.with_meplat_diameter(diameter),
            None => Ok(geometry),
        }
    }
}

#[cfg(feature = "serde")]
impl From<Moore72Geometry> for Moore72GeometryData {
    fn from(g: Moore72Geometry) -> Self {
        Self {
            reference_diameter: g.reference_diameter,
            nose_length: g.nose_length,
            nose_end_slope: g.nose_end_slope,
            nose_volume: g.nose_volume,
            afterbody_length: g.afterbody_length,
            boattail_length: g.boattail_length,
            base_diameter: g.base_diameter,
            center_of_gravity: g.center_of_gravity,
            meplat_diameter: g.meplat_diameter,
        }
    }
}

/// One of the two coefficients of
/// [`SpinProperties`](crate::stability::SpinProperties) that the estimator
/// gives, to name a table.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Moore72Coefficient {
    /// The lift force coefficient C_Lα
    /// ([`Moore72Estimate::lift_force_table`]). It needs the projectile's
    /// own zero-yaw drag, which is taken from the projectile as its
    /// trajectory takes it.
    LiftForce,
    /// The overturning moment coefficient C_Mα about the centre of
    /// gravity ([`Moore72Estimate::overturning_moment_table`]).
    OverturningMoment,
}

/// A condition under which an estimate is outside what the report states
/// or shows for its method. The estimate is still computed.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Moore72Warning {
    /// The boattail is steeper than the listing credits: its slope, less
    /// the one degree the listing takes off, is beyond −0.0872 (five
    /// degrees), so the estimator used −0.0872. The estimate then does
    /// not depend on the actual boattail angle. The boattail of every
    /// usual small-arms bullet raises this.
    BoattailAngleLimited {
        /// The slope of the boattail cone as given (negative).
        given_slope: f64,
        /// The slope used: −0.0872.
        used_slope: f64,
    },
    /// The nose is shorter than 1.5 calibres, the lower limit the report
    /// states for its nose term (eq. (34), p. 18).
    NoseShorterThanFitted {
        /// The nose length, calibres.
        nose_length: f64,
    },
    /// The meplat is wider than 0.5 calibre. The report states its nose
    /// term for a "cone bluntness up to 0.5" (p. 18), where bluntness is
    /// the radius of a spherical nose cap over the base radius of the
    /// cone; the report's limit is stated for spherically blunted cones
    /// and is applied here to the meplat by analogy (meplat radius over
    /// reference radius). The report states no limit for a flat face.
    MeplatLargerThanFitted {
        /// The meplat diameter, calibres.
        meplat_diameter: f64,
    },
    /// The afterbody is longer than 7 calibres, where the abscissa of the
    /// report's Figure 7 ends. The listing's tables continue to 8
    /// calibres, unchanged from 6.
    AfterbodyBeyondFigure {
        /// The afterbody length, calibres.
        afterbody_length: f64,
    },
    /// Raised by every estimate: above Mach `above` (1.05) and up to Mach
    /// `to` (1.18) no printed result of the report's program checks the
    /// port, and the comparison of the estimator with measured small-arms
    /// coefficients is at its worst (see the
    /// [module documentation](self)). Below Mach 0.5 nothing printed
    /// checks the port either; [`Moore72Node::within_sample_mach_span`]
    /// marks each Mach number.
    AboveSampleMachSpan {
        /// The upper end of the Mach numbers of the report's sample
        /// output: 1.05.
        above: f64,
        /// The upper end of the estimator's Mach range: 1.18.
        to: f64,
    },
}

/// The estimate at one Mach number, at zero yaw. Slopes are per radian,
/// referred to the area π d²/4 and the diameter d of the cylinder; for
/// the small angles they describe, a derivative per radian and one per
/// sine of the angle of attack, as this library takes them, are the same
/// slope at zero yaw.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Moore72Node {
    /// The Mach number.
    pub mach: f64,
    /// Normal-force coefficient slope C_Nα (the report's eq. (33),
    /// `CNAL`): the sum of the three terms below.
    pub normal_force_slope: f64,
    /// Centre of pressure of the normal force, calibres aft of the meplat
    /// face: −(pitching-moment slope about the nose)/(normal-force
    /// slope), as the report's program forms it. It can lie ahead of the
    /// nose (negative), typically near Mach 0.9 to 1.0, because the
    /// boattail term is a negative force far aft; that is the method's
    /// result.
    pub center_of_pressure: f64,
    /// Pitching-moment coefficient slope about the meplat face, nose-up
    /// positive (the report's eq. (37), `CMAL`): the report's quantity,
    /// unchanged, for comparison with the report.
    pub pitching_moment_slope_about_nose: f64,
    /// Overturning moment coefficient slope C_Mα about the centre of
    /// gravity, in this library's convention (McCoy, *Modern Exterior
    /// Ballistics*, (10.9); positive when the centre of pressure is ahead
    /// of the centre of gravity): the moment about the nose plus the
    /// normal-force slope times the distance of the centre of gravity
    /// from the nose. This is the exact transfer of a force and a moment
    /// to another reference point, with the reference length unchanged.
    pub overturning_moment_slope: f64,
    /// The nose term of the normal-force slope (eq. (34), `CNALN`).
    pub nose_normal_force_slope: f64,
    /// The afterbody term (Figure 7, `CNALA`); exactly zero below Mach
    /// 0.4, by the routine's definition.
    pub afterbody_normal_force_slope: f64,
    /// The boattail term (Figure 8, `CNALB`); negative.
    pub boattail_normal_force_slope: f64,
    /// Whether the Mach number lies within [`SAMPLE_MACH_SPAN`], the span
    /// of the sample output printed in the report.
    pub within_sample_mach_span: bool,
}

impl Moore72Node {
    /// The lift force coefficient slope C_Lα of this library (McCoy,
    /// *Modern Exterior Ballistics*, (10.6)) for a zero-yaw drag
    /// coefficient `drag_coefficient` of the same projectile at this Mach
    /// number, referred to the same area: C_Lα = C_Nα − C_D0.
    ///
    /// With the normal force N across the axis and the axial force A
    /// along it, the lift is L = N cos α − A sin α, so
    /// dC_L/dα = dC_N/dα cos α − C_N sin α − dC_A/dα sin α − C_A cos α,
    /// which at α = 0, where the axial force coefficient is the zero-yaw
    /// drag coefficient, is C_Nα − C_D0 exactly. The report's program
    /// applies the same rotation (`MAIN`, statement 103).
    #[must_use]
    pub fn lift_force_slope(&self, drag_coefficient: f64) -> f64 {
        self.normal_force_slope - drag_coefficient
    }
}

/// The node of a geometry at a Mach number already known to be in range.
fn node_at(geometry: &Moore72Geometry, mach: f64) -> Moore72Node {
    let terms = normfo(&geometry.inputs(), mach, &TABLES);
    Moore72Node {
        mach,
        normal_force_slope: terms.normal_force_slope,
        center_of_pressure: -terms.pitching_moment_slope / terms.normal_force_slope,
        pitching_moment_slope_about_nose: terms.pitching_moment_slope,
        overturning_moment_slope: terms.pitching_moment_slope
            + terms.normal_force_slope * geometry.center_of_gravity,
        nose_normal_force_slope: terms.nose,
        afterbody_normal_force_slope: terms.afterbody,
        boattail_normal_force_slope: terms.boattail,
        within_sample_mach_span: mach >= SAMPLE_MACH_SPAN.0 && mach <= SAMPLE_MACH_SPAN.1,
    }
}

/// The estimate at one Mach number from 0 to 1.18: the routine evaluated
/// there, not an interpolation between the Mach numbers of
/// [`MACH_NUMBERS`].
///
/// See [`estimate_coefficients`] for the method and its limits.
///
/// # Errors
///
/// - [`Error::MachOutOfRange`] unless `mach` is within [`MACH_RANGE`].
/// - [`Error::Moore72GeometryWithheld`] if the estimated normal-force
///   slope is not positive at this Mach number, so that no centre of
///   pressure exists (possible only between the Mach numbers of
///   [`MACH_NUMBERS`], at each of which the geometry was checked when it
///   was built).
///
/// **Experimental.**
pub fn coefficients_at(geometry: &Moore72Geometry, mach: f64) -> Result<Moore72Node, Error> {
    if !(mach >= MACH_RANGE.0 && mach <= MACH_RANGE.1) {
        return Err(Error::MachOutOfRange {
            mach,
            min: MACH_RANGE.0,
            max: MACH_RANGE.1,
        });
    }
    let node = node_at(geometry, mach);
    if !(node.normal_force_slope.is_finite() && node.normal_force_slope > 0.0) {
        return Err(withheld(
            "a body whose estimated normal-force slope is zero or negative",
            NEGATIVE_REASON,
        ));
    }
    Ok(node)
}

/// Coefficients estimated from geometry by [`estimate_coefficients`].
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Moore72Estimate {
    geometry: Moore72Geometry,
    nodes: Vec<Moore72Node>,
    warnings: Vec<Moore72Warning>,
}

impl Moore72Estimate {
    /// The geometry the estimate was made for.
    #[must_use]
    pub fn geometry(&self) -> &Moore72Geometry {
        &self.geometry
    }

    /// The estimate at each Mach number of [`MACH_NUMBERS`], in increasing
    /// order of Mach number.
    #[must_use]
    pub fn nodes(&self) -> &[Moore72Node] {
        &self.nodes
    }

    /// The conditions under which the estimate is outside what the report
    /// states or shows. Never empty:
    /// [`Moore72Warning::AboveSampleMachSpan`] is always present.
    #[must_use]
    pub fn warnings(&self) -> &[Moore72Warning] {
        &self.warnings
    }

    /// The overturning moment coefficient slope C_Mα about the centre of
    /// gravity ([`Moore72Node::overturning_moment_slope`]) at the Mach
    /// numbers of [`MACH_NUMBERS`] as a table, for
    /// [`SpinProperties`](crate::stability::SpinProperties).
    ///
    /// The table covers Mach 0 to 1.18 only and is not extrapolated. It
    /// holds the routine's values at those Mach numbers; between them it
    /// returns this library's interpolation (`interpolation`), which
    /// differs from the routine evaluated there
    /// ([`coefficients_at`]) by at most 2.7e-4 for the bodies measured,
    /// more for a longer body with its centre of gravity at one end (see
    /// [`MACH_NUMBERS`]).
    ///
    /// The estimator has one method for each of its two tables, where
    /// [`spin73`](crate::estimation::spin73) has one `coefficient_table`
    /// that takes the coefficient as an argument, because the two do not
    /// need the same things: the lift force needs the projectile, for
    /// its drag ([`Self::lift_force_table`]), and this table needs
    /// nothing. One method for both would have to take the projectile as
    /// an option and fail at run time without it.
    ///
    /// Both tables are marked as estimates of this method
    /// ([`CoefficientOrigin::Estimated`](crate::stability::CoefficientOrigin::Estimated));
    /// the mark goes with them into the spin properties and into the rows
    /// of a trajectory computed with them.
    ///
    /// # Errors
    ///
    /// None in practice; an error of [`CoefficientTable`] is passed on.
    pub fn overturning_moment_table(
        &self,
        interpolation: Interpolation,
    ) -> Result<CoefficientTable, Error> {
        let points: Vec<(f64, f64)> = self
            .nodes
            .iter()
            .map(|node| (node.mach, node.overturning_moment_slope))
            .collect();
        Ok(
            CoefficientTable::with_interpolation(&points, interpolation)?
                .marked_estimated(EstimationMethod::Moore72),
        )
    }

    /// The lift force coefficient slope C_Lα = C_Nα − C_D0
    /// ([`Moore72Node::lift_force_slope`]) as a table, for the spin
    /// properties of `projectile`.
    ///
    /// # Which drag enters
    ///
    /// C_D0 is the zero-yaw drag coefficient of the projectile itself,
    /// and it is taken from `projectile` exactly as its trajectory takes
    /// it: [`Projectile::own_drag_coefficient`], which is
    /// C_D,ref(M) m/(C d²) with the drag model, the ballistic coefficient
    /// and the mass and diameter of the spin properties of `projectile`.
    /// For a standard drag function that is the function's coefficient
    /// times the form factor of the projectile; for the projectile's own
    /// drag curve with m/(C d²) = 1 it is the curve. A drag model alone
    /// is deliberately not accepted, because a standard drag function
    /// alone is the drag of its reference projectile, not of this one.
    ///
    /// The estimator does not provide the drag (the report's drag
    /// routines are not ported). The drag coefficient is 10 to 30 % of
    /// the normal-force slope for usual projectiles, so the lift table
    /// depends on the drag description to that extent, and is a result
    /// of both.
    ///
    /// # Velocity-banded ballistic coefficients
    ///
    /// With bands, the drag coefficient at a Mach number depends on the
    /// airspeed, which is the Mach number times the speed of sound, so
    /// `speed_of_sound` is required. The table is then exact for that
    /// speed of sound only: the trajectory changes band at an airspeed,
    /// the table at the Mach number that this speed of sound gives it,
    /// and along a trajectory the speed of sound changes with height. At
    /// each band bound within the table the lift steps with the drag; the
    /// table holds the value of the lower band at the largest Mach number
    /// below the bound and the value of the upper band at the bound, one
    /// unit in the last place apart. With a single ballistic coefficient
    /// `speed_of_sound` has no effect and may be `None`.
    ///
    /// # Steps of the drag need linear interpolation
    ///
    /// Where the projectile's drag coefficient steps inside the table,
    /// the lift steps with it and the table holds both sides. A step is
    /// two neighbouring `f64` Mach numbers of the table at which the
    /// projectile's drag coefficients differ by more than rounding (64
    /// units in the last place). That is how the table holds a velocity
    /// band bound between two different ballistic coefficients, and how
    /// a drag model states a step through [`DragModel::mach_nodes`]: the
    /// zone limits of [`IngallsDrag`](crate::drag::IngallsDrag) (whose
    /// law steps by up to 0.0013 at Mach 0.705, 0.866 and 1.098; the
    /// projectile's drag by that times its form factor) and of
    /// [`SmallSphereDrag`](crate::drag::SmallSphereDrag), and two
    /// neighbouring points of a drag table with different values. Mach
    /// numbers that are merely close are not steps.
    ///
    /// The exact condition: the two drag coefficients differ by more
    /// than 64 × `f64::EPSILON` (1.4e-14) times the larger of them. A
    /// step smaller than that is treated as continuous. A continuous
    /// drag changes across two neighbouring Mach numbers by its
    /// logarithmic slope |d ln C_D / d ln M| times at most one
    /// `f64::EPSILON` of its value, plus rounding, so a band bound
    /// between equal ballistic coefficients is not a step as long as
    /// that slope is below roughly 60 there. A continuous drag steeper
    /// than that at a band bound, or at two neighbouring Mach numbers it
    /// states itself, is taken for a step and refused for a rule other
    /// than `Linear`; `Linear` still gives the table. No drag function
    /// of this library comes near: the largest logarithmic slope is
    /// 16.3, of G7 at Mach 0.96 (G2 13.2, G8 11.3, G5 7.1, G6 5.6, G1
    /// 3.9, Ingalls 3.0 and the small-sphere law 1.2 between their
    /// steps).
    ///
    /// A table with a step is given with [`Interpolation::Linear`] only,
    /// which treats each side of a step as its own piece. Any other rule
    /// is refused with [`Error::Moore72LiftForceStep`]:
    /// [`Interpolation::MonotoneCubic`] would take the slopes on the two
    /// sides of a step from the step and bend the intervals beside it. A
    /// step whose two sides are not both within the table does not
    /// count; one whose upper side is the table's upper end does.
    ///
    /// The library can only see a step that is reported. A custom
    /// [`DragModel`] whose value steps must return both sides of each
    /// step from `mach_nodes`. If it does not, the table joins the
    /// values on either side by its interpolation and is wrong near the
    /// step by up to the size of the step under either rule (measured:
    /// 0.038 with `Linear` and 0.043 with `MonotoneCubic` for a step of
    /// 0.05 that the model does not report).
    ///
    /// # Mach numbers covered
    ///
    /// The table covers the Mach numbers common to [`MACH_RANGE`] and to
    /// the Mach range of the drag model ([`DragModel::mach_range`]): it
    /// starts at the drag model's lower bound when that is above 0 (the
    /// G1 function starts near Mach 0.03) and ends at its upper bound
    /// when that is below 1.18. Neither the drag nor the estimate is
    /// extrapolated. [`CoefficientTable::mach_range`] of the result
    /// gives the interval. This loses nothing for a trajectory: the trajectory
    /// itself fails with [`Error::MachOutOfRange`] where its Mach number
    /// leaves the drag model's range, since the drag is not extrapolated
    /// there either.
    ///
    /// # What the table guarantees, and what it does not
    ///
    /// The table holds, within that interval: its two ends; the Mach
    /// numbers of [`MACH_NUMBERS`]; every Mach number at which the drag
    /// model changes piece, as it states them
    /// ([`DragModel::mach_nodes`]: the points of a drag table, the zone
    /// limits of a law given by zones); and both sides of every band
    /// bound. Equal Mach numbers are held once; close ones are all held.
    /// With a rule other than `Linear`, a Mach number less than 2⁻³⁶,
    /// 1.5e-11, above the one before it is left out (the two ends of the
    /// table never are), because the slopes such a rule forms from so
    /// short an interval would be rounding noise. That moves a change of
    /// piece of the drag by less than 1.5e-11, and changes the drag there
    /// by less than 1.5e-11 times the change of its slope.
    ///
    /// A close Mach number that is kept changes a `MonotoneCubic` table
    /// beside it, by a property of that rule on unequal intervals and
    /// not by rounding. The rule's slope at a point is the harmonic mean
    /// of the two secants beside it with the weights 2h₂ + h₁ and
    /// h₂ + 2h₁ of the interval lengths h₁ and h₂. With h₁ = h₂ = h the
    /// secants f′ ∓ f″h/2 give f′ to second order in h. With one
    /// interval much shorter than the other (length h), its secant is
    /// f′ and the weights tend to 2 and 1 in its favour, which gives
    /// f′ ± f″h/6: an error of the first order. A slope error δ at one
    /// end moves a cubic Hermite piece of length h by at most 4hδ/27,
    /// so the interval of length h beside a close pair moves by about
    /// 2f″h²/81, f″h²/40. Measured for this body's normal-force slope
    /// with a point 5e-10 beside a Mach number of the grid
    /// (h = 0.00125): 2e-9 at Mach 0.3, 2.2e-7 at 0.5, 1.5e-6 at 0.85
    /// and 7.6e-7 at 0.95, each within a few percent to a third of
    /// 2f″h²/81; a drag curve with more curvature there moves by more
    /// in proportion. The figures below include it wherever a drag
    /// model's Mach number falls close to another. A `Linear` table has
    /// no such effect.
    ///
    /// **The guarantee:** at each Mach number of the table, its value is
    /// exactly [`coefficients_at`]'s normal-force slope less
    /// [`Projectile::own_drag_coefficient`] there.
    ///
    /// Between its Mach numbers the table returns its own interpolation,
    /// and nothing is guaranteed beyond the following measured figures.
    /// They are the largest difference from the direct evaluation at
    /// seven points inside every interval of the table, for one body, a
    /// 7.62 mm bullet of 4.19 calibres, and they include the resampling
    /// of the normal-force slope (7e-6 for this body; at most 2.3e-5
    /// for the bodies listed at [`MACH_NUMBERS`]).
    ///
    /// | Drag of the projectile | `Linear` table | `MonotoneCubic` table |
    /// |---|---|---|
    /// | drag table interpolated linearly | 7e-6: the drag is reproduced to rounding | 2.0e-4, see below |
    /// | drag table interpolated by the monotone cubic rule (same points) | 4.3e-5 | 1.0e-5 |
    /// | G1, ballistic coefficient 0.22 lb/in² | 1.5e-5 | 1.0e-5 |
    /// | G2, same | 4.3e-5 | 1.6e-5 |
    /// | G5, same | 9.4e-6 | 1.0e-5 |
    /// | G6, same | 8.7e-6 | 1.0e-5 |
    /// | G7, same (form factor 1.195) | 5.7e-5 | 1.5e-5 |
    /// | G8, same | 3.8e-5 | 1.3e-5 |
    /// | Ingalls law, same | 7.8e-6 | refused: steps |
    /// | small-sphere law, same | 7.4e-6 | refused: steps |
    /// | G7 with a band bound inside the table | 5.7e-5 (6e-6 beside the bound) | refused: step |
    ///
    /// The standard functions are curved between their points, which no
    /// table reproduces exactly; their figures grow in proportion to the
    /// form factor.
    ///
    /// **Corners under `MonotoneCubic`.** A cubic table rounds each
    /// corner of a linearly interpolated drag curve over the intervals
    /// beside it, by an amount that grows with the corner and has no
    /// bound: 2.0e-4 for the curve of the first row, which rises from
    /// 0.16 to 0.43 between Mach 0.9 and 1.0 and whose slope changes by
    /// up to 3.4 per unit of Mach number at a point; 9.4e-3 for a ramp of
    /// 0.1 in the drag coefficient over 1e-6 (or 2e-9) of Mach number.
    /// The same drag in a `Linear` table is reproduced to rounding. Use
    /// `Linear` for the lift table of a linearly interpolated drag
    /// table.
    ///
    /// **Corrected drag models.** [`CorrectedDrag`](crate::drag::CorrectedDrag),
    /// which drag-curve truing returns, multiplies its base by a factor
    /// that is linear between its knots. The table holds the base's
    /// points and the knots, but over a linearly interpolated base the
    /// product is a parabola between them, which a `Linear` table does
    /// not reproduce exactly: 6e-7 in the drag for the curve above with
    /// corrections of 0.03, −0.02 and 0.04 at Mach 0.85, 0.97 and 1.1
    /// (7.3e-6 with the normal force). In a `MonotoneCubic` table the
    /// knots are corners too: 2.0e-4 over that linear base (its own
    /// corners dominate) and 4.2e-5 over G7, against 1.5e-5 for G7
    /// alone.
    ///
    /// **Custom drag models.** One that does not state its Mach numbers
    /// is sampled at the other Mach numbers of the table only; the
    /// difference then depends on the model, and an unreported step is
    /// not found (above).
    ///
    /// # Errors
    ///
    /// - [`Error::MissingProjectileData`] if `projectile` has no spin
    ///   properties (they carry the mass and the diameter).
    /// - [`Error::InvalidParameter`] if the diameter of the spin
    ///   properties is not the reference diameter of the estimated
    ///   geometry (to a relative 1e-12): the coefficients would be
    ///   referred to different areas. Also if `speed_of_sound` is given
    ///   and is not finite and positive.
    /// - [`Error::Moore72SpeedOfSoundMissing`] if the ballistic
    ///   coefficient has velocity bands and `speed_of_sound` is `None`.
    /// - [`Error::Moore72LiftForceStep`] if `interpolation` is not
    ///   [`Interpolation::Linear`] and the drag coefficient steps inside
    ///   the table (above).
    /// - [`Error::MachOutOfRange`] if the drag model's Mach range and
    ///   [`MACH_RANGE`] have no interval in common.
    /// - The error of the drag model, unchanged, if it gives no drag
    ///   coefficient at a Mach number inside the range it states.
    /// - [`Error::Moore72GeometryWithheld`] if the estimated normal-force
    ///   slope is not positive at a Mach number of the table that is not
    ///   one of [`MACH_NUMBERS`] (an end of the drag model's range, a
    ///   point of the drag model or a band bound), as for
    ///   [`coefficients_at`].
    /// - [`Error::InvalidCoefficientTable`] if a custom drag model
    ///   returns a drag coefficient that is not finite.
    pub fn lift_force_table<D: DragModel>(
        &self,
        projectile: &Projectile<D>,
        speed_of_sound: Option<Velocity>,
        interpolation: Interpolation,
    ) -> Result<CoefficientTable, Error> {
        let Some(spin) = projectile.spin() else {
            return Err(Error::MissingProjectileData {
                data: "spin properties (they carry the mass and the diameter that the projectile's own drag coefficient needs)",
            });
        };
        let diameter = spin.diameter().meters();
        let reference = self.geometry.reference_diameter.meters();
        if fabs(diameter - reference) > 1e-12 * reference {
            return Err(invalid(
                "diameter of the spin properties",
                diameter,
                "the reference diameter of the estimated geometry (m), so that the drag and the normal force are referred to the same area",
            ));
        }
        let banded = projectile.ballistic_coefficient().bands().count() > 1;
        let sound = match speed_of_sound {
            Some(speed) => {
                let speed = speed.meters_per_second();
                if !(speed.is_finite() && speed > 0.0) {
                    return Err(invalid(
                        "speed of sound",
                        speed,
                        "a finite, positive speed of sound (m/s)",
                    ));
                }
                speed
            }
            None if banded => return Err(Error::Moore72SpeedOfSoundMissing),
            // Unused: a single band holds at every airspeed.
            None => 1.0,
        };
        let (drag_low, drag_high) = projectile.drag().mach_range();
        let low = if drag_low > MACH_RANGE.0 {
            drag_low
        } else {
            MACH_RANGE.0
        };
        let high = if drag_high < MACH_RANGE.1 {
            drag_high
        } else {
            MACH_RANGE.1
        };
        // Neither bound can be NaN: a NaN from the drag model fails both
        // comparisons above and leaves the estimator's bound.
        if low >= high {
            return Err(Error::MachOutOfRange {
                mach: if drag_low > MACH_RANGE.1 {
                    MACH_RANGE.1
                } else {
                    MACH_RANGE.0
                },
                min: drag_low,
                max: drag_high,
            });
        }
        // The Mach numbers: the two ends, the grid between them, every
        // Mach number at which the drag model says it changes piece, and
        // both sides of every band bound. Only Mach numbers that are
        // equal are merged; close ones are kept as they are.
        let inside = |mach: f64| mach >= low && mach <= high;
        let mut machs: Vec<f64> = Vec::with_capacity(self.nodes.len() + 2);
        machs.push(low);
        machs.extend(
            self.nodes
                .iter()
                .map(|node| node.mach)
                .filter(|&mach| inside(mach)),
        );
        machs.push(high);
        machs.extend(
            projectile
                .drag()
                .mach_nodes()
                .into_iter()
                .filter(|&mach| inside(mach)),
        );
        if banded {
            for (bound, _) in projectile.ballistic_coefficient().bands().skip(1) {
                let (below, at) = band_bound_machs(bound.meters_per_second(), sound);
                machs.extend([below, at].into_iter().filter(|&mach| inside(mach)));
            }
        }
        machs.sort_by(f64::total_cmp);
        machs.dedup();
        // The drag and the lift at each.
        let values = machs
            .into_iter()
            .map(|mach| {
                let node = coefficients_at(&self.geometry, mach)?;
                let drag_coefficient = projectile
                    .own_drag_coefficient(mach, Velocity::from_meters_per_second(mach * sound))?;
                Ok((
                    mach,
                    drag_coefficient,
                    node.lift_force_slope(drag_coefficient),
                ))
            })
            .collect::<Result<Vec<(f64, f64, f64)>, Error>>()?;
        // A step of the drag: two neighbouring `f64` Mach numbers (which
        // is how a band bound and a zone limit are held) with different
        // drag coefficients, where different means by more than rounding
        // (STEP_ROUNDING). Close Mach numbers that are not neighbours,
        // and neighbours with the same drag, are ordinary points.
        let mut points: Vec<(f64, f64)> = Vec::with_capacity(values.len());
        if interpolation == Interpolation::Linear {
            // Every interval of a linear table is its own straight line
            // through its two ends, whatever its length: a short one
            // takes nothing from its neighbours and gives them nothing.
            points.extend(values.iter().map(|&(mach, _, lift)| (mach, lift)));
        } else {
            let step = values.windows(2).find_map(|pair| match pair {
                [(a, drag_a, _), (b, drag_b, _)]
                    if b.to_bits() == a.to_bits() + 1
                        && fabs(drag_b - drag_a)
                            > STEP_ROUNDING * f64::EPSILON * fabs(*drag_a).max(fabs(*drag_b)) =>
                {
                    Some(*b)
                }
                _ => None,
            });
            if let Some(mach) = step {
                return Err(Error::Moore72LiftForceStep { mach });
            }
            // A rule that forms a slope at each Mach number from the
            // secants of the two intervals beside it divides by their
            // lengths. Over an interval of length Δ the two values, each
            // rounded to about 1e-15, give a secant uncertain by about
            // 2e-15/Δ, and that uncertainty enters the neighbouring
            // interval of length h as up to 4/27 of h times it (the
            // largest effect of an end slope on a cubic Hermite piece).
            // A Mach number closer than CUBIC_NODE_SEPARATION to the one
            // kept before it is therefore left out: with Δ ≥ 2⁻³⁶ and
            // h ≤ 0.00125 the effect is below 3e-8. Leaving it out moves
            // a change of piece of the drag by less than 2⁻³⁶, which
            // changes the drag there by less than the change of its
            // slope times 1.5e-11.
            //
            // The 3e-8 is rounding noise only. A close point that is kept
            // also changes the slope the rule gives at it by about
            // f″h/6 (the harmonic mean on two very unequal intervals
            // is first-order), which moves the neighbouring interval by
            // about f″h²/40; see the documentation of this function.
            for (index, &(mach, _, lift)) in values.iter().enumerate() {
                let close = points
                    .last()
                    .is_some_and(|&(kept, _)| mach - kept < CUBIC_NODE_SEPARATION);
                if close && index + 1 == values.len() {
                    // The two ends of the table are always points: the
                    // upper end takes the place of the close point
                    // before it, unless that is the lower end.
                    if points.len() > 1 {
                        points.pop();
                    }
                    points.push((mach, lift));
                } else if !close {
                    points.push((mach, lift));
                }
            }
        }
        Ok(
            CoefficientTable::with_interpolation(&points, interpolation)?
                .marked_estimated(EstimationMethod::Moore72),
        )
    }

    /// Sets the named coefficient tables of the spin properties of
    /// `projectile` from this estimate and returns the projectile; every
    /// other property is left as it was.
    ///
    /// Only the tables named in `coefficients` are set: the overturning
    /// moment ([`Self::overturning_moment_table`]) and the lift force
    /// ([`Self::lift_force_table`], formed with the drag of `projectile`
    /// itself and, for a velocity-banded ballistic coefficient,
    /// `speed_of_sound`). A table that the spin properties already had
    /// under one of those names (a measured one, for example) is
    /// replaced, because the caller named it. Nothing else is ever set,
    /// and no table of zeros.
    ///
    /// The estimator takes the projectile, not its spin properties alone,
    /// because the lift force needs the drag the trajectory applies: the
    /// drag model, the ballistic coefficient, the mass and the diameter
    /// together. Change the drag model or the ballistic coefficient of
    /// the projectile afterwards and the lift table no longer matches it.
    ///
    /// The overturning moment table covers Mach 0 to 1.18; the lift force
    /// table the part of it that the drag model covers
    /// ([`Self::lift_force_table`]). A trajectory that starts above Mach
    /// 1.18 needs tables from another source above it; the estimator
    /// gives nothing there and nothing is extrapolated. To join the two,
    /// build one [`CoefficientTable`] from the points of both
    /// ([`CoefficientTable::points`]) and set it on the spin properties
    /// directly.
    ///
    /// The estimate and the projectile must describe the same body; only
    /// the diameter is checked.
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] if `coefficients` is empty.
    /// - [`Error::MissingProjectileData`] if `projectile` has no spin
    ///   properties.
    /// - Every error of [`Self::lift_force_table`], if the lift force is
    ///   named.
    ///
    /// Nothing is applied when an error is returned.
    pub fn apply_to<D: DragModel>(
        &self,
        projectile: Projectile<D>,
        coefficients: &[Moore72Coefficient],
        speed_of_sound: Option<Velocity>,
        interpolation: Interpolation,
    ) -> Result<Projectile<D>, Error> {
        if coefficients.is_empty() {
            return Err(invalid(
                "coefficients",
                0.0,
                "at least one Moore 1972 coefficient to apply",
            ));
        }
        let Some(spin) = projectile.spin() else {
            return Err(Error::MissingProjectileData {
                data: "spin properties, to which the coefficient tables belong",
            });
        };
        let mut tables = Vec::with_capacity(coefficients.len());
        for &coefficient in coefficients {
            let table = match coefficient {
                Moore72Coefficient::OverturningMoment => {
                    self.overturning_moment_table(interpolation)?
                }
                Moore72Coefficient::LiftForce => {
                    self.lift_force_table(&projectile, speed_of_sound, interpolation)?
                }
            };
            tables.push((coefficient, table));
        }
        let mut spin = spin.clone();
        for (coefficient, table) in tables {
            spin = match coefficient {
                Moore72Coefficient::OverturningMoment => spin.with_overturning_moment(table),
                Moore72Coefficient::LiftForce => spin.with_lift_force(table),
            };
        }
        Ok(projectile.with_spin(spin))
    }
}

/// The two Mach numbers on either side of a band bound of a ballistic
/// coefficient, for a speed of sound (both m/s, positive): the smallest
/// Mach number whose airspeed `mach * speed_of_sound`, as computed in
/// `f64`, is at least the bound (it belongs to the upper band), and the
/// largest below it (the lower band).
fn band_bound_machs(bound: f64, speed_of_sound: f64) -> (f64, f64) {
    let mut at = bound / speed_of_sound;
    // The quotient is within a rounding of the answer; step to it. Each
    // loop ends within a few steps because the product is monotone in
    // the Mach number.
    let mut steps = 0;
    while at * speed_of_sound < bound && steps < 8 {
        at = f64::from_bits(at.to_bits() + 1);
        steps += 1;
    }
    let mut below = f64::from_bits(at.to_bits() - 1);
    steps = 0;
    while below * speed_of_sound >= bound && steps < 8 {
        at = below;
        below = f64::from_bits(below.to_bits() - 1);
        steps += 1;
    }
    (below, at)
}

/// Estimates the zero-yaw normal-force slope, its centre of pressure and
/// the pitching and overturning moment slopes of a body at the Mach
/// numbers of [`MACH_NUMBERS`] (0 to 1.18), by the empirical routine
/// `NORMFO` of F. G. Moore, *Body Alone Aerodynamics of Guided and
/// Unguided Projectiles at Subsonic, Transonic and Supersonic Mach
/// Numbers*, NWL Technical Report TR-2796, U.S. Naval Weapons Laboratory,
/// November 1972 (text section E, eqs. (33) to (37) and Figures 6 to 9;
/// Appendix B, listing of `NORMFO`, `INTERP`, `INTER5`, and lines 301 to
/// 303 of the listing of `GEOM`).
///
/// This is an empirical method fitted to artillery shells, not a physical
/// model, and a rough estimate for small arms; read the
/// [module documentation](self) before using the result. The call cannot
/// fail: the geometry is validated when it is built.
///
/// Method: closed-form expressions and five-point Lagrange interpolation
/// in the listing's tables, the routine's own interpolation, evaluated as
/// the listing gives them. Rounding error of the order of 1e-15, far
/// below the error of the method.
///
/// **Experimental.**
#[must_use]
pub fn estimate_coefficients(geometry: &Moore72Geometry) -> Moore72Estimate {
    Moore72Estimate {
        geometry: *geometry,
        nodes: MACH_NUMBERS
            .iter()
            .map(|&mach| node_at(geometry, mach))
            .collect(),
        warnings: geometry.warnings(),
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic,
    clippy::cast_precision_loss
)]
mod tests {
    //! Unit tests of the routine against the sample output printed in
    //! F. G. Moore, NWL TR-2796, Appendix B (sample input printed p. B-52,
    //! output p. B-53: the Improved 5"/54 projectile at an angle of attack
    //! of 0.5 degree), of its tables against a second typing of the
    //! listing's DATA statements, and of its structure.
    //!
    //! The printed sample was produced by the report's program, which
    //! (a) took the nose volume from a trapezoid sum over its own grid of
    //! body points and (b) ran with the second value of `D08` acting as
    //! zero (see `D08`). The public path of this module does neither, so
    //! this module holds a replica of the part of the program's grid that
    //! the volume needs (`BLUNT`, `GEOM`, `SKINF`, `TRAPE` for a truncated
    //! nose, an afterbody and a conical boattail) and a copy of the tables
    //! with that value at zero. Both exist only here.
    //!
    //! The cells are in three classes, never mixed in one test:
    //!
    //! - cells that do not depend on the grid or on `D08` are tested
    //!   through the public path in `tests/moore72.rs`;
    //! - `strict_*`: cells that need the grid but not the `D08` value
    //!   (they are reproduced with 0.115 and with 0);
    //! - `conditional_*`: cells reproduced only if the second value of
    //!   `D08` is zero, as the program ran.
    //!
    //! A cell is reproduced when the computed value is within half a unit
    //! of its last printed digit.

    use alloc::format;
    use alloc::string::String;
    use alloc::vec;
    use alloc::vec::Vec;

    use libm::{asin, atan, cos, pow, sin, tan};

    use super::*;

    // -----------------------------------------------------------------
    // Interpolation
    // -----------------------------------------------------------------

    /// A polynomial of degree 4 and its derivative.
    fn quartic(x: f64) -> (f64, f64) {
        (
            0.3 - 1.1 * x + 0.7 * x * x + 0.25 * x * x * x - 0.05 * x * x * x * x,
            -1.1 + 1.4 * x + 0.75 * x * x - 0.2 * x * x * x,
        )
    }

    #[test]
    fn five_point_formulas_are_exact_for_a_quartic() {
        let xs = [0.0, 0.4, 1.1, 1.5, 2.6];
        let fs = xs.map(|x| quartic(x).0);
        for x in [-0.3, 0.0, 0.2, 1.1, 1.3, 2.6, 3.0] {
            let (value, derivative) = quartic(x);
            assert!((inter5(x, xs, fs) - value).abs() < 1e-13, "value at {x}");
            assert!(
                (fd5(x, xs, fs) - derivative).abs() < 1e-12,
                "derivative at {x}"
            );
        }
    }

    #[test]
    fn interpolation_returns_the_tabulated_value_at_every_abscissa() {
        for (tx, ty) in [
            (&AM, &A1),
            (&AM, &A2),
            (&F1, &G1),
            (&FA, &D08),
            (&FA, &XCPLA),
        ] {
            for (x, y) in tx.iter().zip(ty.iter()) {
                assert!((interp(tx, ty, *x, 10) - y).abs() < 1e-14, "at {x}");
            }
        }
        // The supersonic boattail table is entered with a length of 9.
        for (x, y) in F2.iter().zip(G2.iter()).take(9) {
            assert!((interp(&F2, &G2, *x, 9) - y).abs() < 1e-14, "at {x}");
        }
    }

    #[test]
    fn the_window_is_held_inside_the_table_at_both_ends() {
        // INTERP: the centre index is at least 3 and at most N − 2.
        assert_eq!(window_centre(1, 3, 10), 3);
        assert_eq!(window_centre(2, 3, 10), 3);
        assert_eq!(window_centre(3, 3, 10), 3);
        assert_eq!(window_centre(4, 3, 10), 4);
        assert_eq!(window_centre(8, 3, 10), 8);
        assert_eq!(window_centre(9, 3, 10), 8);
        assert_eq!(window_centre(11, 3, 10), 8);
        assert_eq!(window_centre(9, 3, 9), 7);
        assert_eq!(window(&FA, 3), [0.0, 0.5, 1.0, 1.5, 2.0]);
        assert_eq!(window(&FA, 8), [2.5, 3.0, 4.0, 6.0, 8.0]);
        // Between the first two abscissae the first five entries are
        // used; between the last two, and at the last, the last five.
        let first = inter5(
            0.25,
            [0.0, 0.5, 1.0, 1.5, 2.0],
            [0.0, 0.08, 0.113, 0.133, 0.143],
        );
        assert_eq!(interp(&FA, &D07, 0.25, 10), first);
        let last = inter5(
            7.0,
            [2.5, 3.0, 4.0, 6.0, 8.0],
            [0.223, 0.235, 0.248, 0.25, 0.252],
        );
        assert_eq!(interp(&FA, &D08, 7.0, 10), last);
        assert!((interp(&FA, &D08, 8.0, 10) - 0.252).abs() < 1e-15);
        assert!((interp(&F1, &G1, 1.0, 10) - 1.28).abs() < 1e-15);
    }

    // -----------------------------------------------------------------
    // Tables: a second typing of the DATA statements of NORMFO (listing
    // printed p. B-41), in the listing's own notation.
    // -----------------------------------------------------------------

    fn data(statement: &str) -> Vec<f64> {
        statement
            .split(',')
            .map(|field| field.trim().parse::<f64>().unwrap())
            .collect()
    }

    #[test]
    fn tables_match_a_second_typing_of_the_listing() {
        let listing: [(&str, &[f64; 10], &str); 13] = [
            ("A1", &A1, "1.75,1.82,1.9,1.96,2.05,2.6,3.5,3.65,3.7,3.35"),
            ("A2", &A2, "1.8,1.83,1.89,1.95,1.97,2.15,2.45,2.44,2.4,2.2"),
            ("AM", &AM, "0.,.2,.4,.6,.68,.8,.94,.97,1.05,1.2"),
            ("F1", &F1, "0.,.1,.2,.3,.45,.6,.75,.85,.925,1."),
            ("G1", &G1, "3.35,3.48,3.6,3.65,3.5,2.6,1.75,1.46,1.35,1.28"),
            ("F2", &F2, "0.,.25,.5,.65,.82,1.,1.25,1.5,2.,2.5"),
            ("G2", &G2, "3.35,3.,2.56,2.25,1.83,1.3,1.02,.95,.85,.75"),
            ("FA", &FA, "0.,.5,1.,1.5,2.,2.5,3.,4.,6.,8."),
            ("D06", &D06, "0.,.03,.043,.05,.05,.05,.05,.05,.05,.05"),
            ("D07", &D07, "0.,.08,.113,.133,.143,.148,.15,.15,.15,.15"),
            ("D10", &D10, "0.,.175,.23,.265,.293,.31,.325,.337,.34,.34"),
            ("D12", &D12, "0.,.097,.138,.16,.176,.186,.19,.195,.197,.197"),
            (
                "XCPLA",
                &XCPLA,
                ".5,.4,.342,.31,.29,.272,.26,.248,.245,.245",
            ),
        ];
        for (name, table, statement) in listing {
            assert_eq!(data(statement), table.to_vec(), "{name}");
        }
        // D08 as printed: the second field has no decimal point. The
        // port carries 0.115 there and the printed values elsewhere.
        let printed = data("0.,115,.16,.186,.207,.223,.235,.248,.25,.252");
        assert_eq!(printed[1], 115.0);
        assert_eq!(D08[1], 0.115);
        for index in (0..10).filter(|&index| index != 1) {
            assert_eq!(D08[index], printed[index], "D08({})", index + 1);
        }
        // D11 of the listing holds the same values as D12.
        assert_eq!(
            data("0.,.097,.138,.16,.176,.186,.19,.195,.197,.197"),
            D12.to_vec()
        );
    }

    #[test]
    fn mach_numbers_are_the_documented_grid() {
        assert_eq!(MACH_NUMBERS.len(), 1162);
        assert_eq!(MACH_NUMBERS[0], 0.0);
        assert_eq!(MACH_NUMBERS[1161], 1.18);
        assert!(MACH_NUMBERS.windows(2).all(|pair| pair[0] < pair[1]));
        let holds = |mach: f64| MACH_NUMBERS.contains(&mach);
        let near = |mach: f64| MACH_NUMBERS.iter().any(|m| (m - mach).abs() < 3e-16);
        // Every multiple of 0.00125 outside 0.96 to 1.04.
        let mut multiples = 0;
        for index in 0..=944 {
            if !(769..=831).contains(&index) {
                let mach = f64::from(index) / 800.0;
                assert!(holds(mach), "{mach}");
                multiples += 1;
            }
        }
        // The Mach numbers of the report's sample output.
        for mach in [0.5, 0.7, 0.9, 0.95, 1.0, 1.05] {
            assert!(holds(mach), "{mach}");
        }
        // Graded toward Mach 1.
        let mut graded = 1;
        for k in 1..=127 {
            let distance = 0.04 * pow(f64::from(k) / 128.0, 4.0);
            for mach in [1.0 - distance, 1.0 + distance] {
                assert!(near(mach), "{k}");
                graded += 1;
            }
        }
        // Where the routine changes slope, and either side of each. The
        // changes are found here from the routine's own window rule, not
        // from the list the grid was built with: the lookup of a table
        // changes window at an abscissa exactly when the centre index
        // differs on its two sides.
        let centre = |table: &[f64; 10], x: f64, n: usize| {
            let first_greater = table
                .iter()
                .position(|&abscissa| abscissa > x)
                .map_or(table.len() + 1, |index| index + 1);
            window_centre(first_greater, INTERP_LOWEST_CENTRE, n)
        };
        let changes_at = |table: &[f64; 10], n: usize| -> Vec<f64> {
            table
                .iter()
                .copied()
                .filter(|&x| x > 0.0 && centre(table, x - 1e-9, n) != centre(table, x, n))
                .collect()
        };
        let mut changes: Vec<f64> = alloc::vec![0.4, 0.6, 0.8];
        // The nose constants, in Mach number.
        let nose = changes_at(&AM, 10);
        assert_eq!(nose, [0.4, 0.6, 0.68, 0.8, 0.94]);
        changes.extend(nose);
        // The boattail tables, in √|1 − M²|.
        let subsonic = changes_at(&F1, 10);
        assert_eq!(subsonic, [0.2, 0.3, 0.45, 0.6, 0.75]);
        changes.extend(subsonic.iter().map(|f| sqrt(1.0 - f * f)));
        let supersonic: Vec<f64> = changes_at(&F2, 9)
            .into_iter()
            .map(|f| sqrt(1.0 + f * f))
            .filter(|&mach| mach <= 1.18)
            .collect();
        assert_eq!(supersonic.len(), 1);
        assert!((supersonic[0] - sqrt(1.25)).abs() < 1e-15);
        changes.extend(supersonic);
        changes.sort_by(f64::total_cmp);
        changes.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        assert_eq!(changes.len(), 10);
        let mut added = 0;
        for &change in &changes {
            assert!(near(change), "{change}");
            assert!(near(change - 1.0 / 25_600.0) && near(change + 1.0 / 25_600.0));
            added += 2;
            // The change itself is new unless it is a multiple of 0.00125
            // or lies in the graded part.
            let multiple = (change * 800.0 - libm::round(change * 800.0)).abs() < 1e-9;
            if !multiple {
                added += 1;
            }
        }
        assert_eq!(multiples + graded + added, 1162);
    }

    // -----------------------------------------------------------------
    // The routine: hand calculations and structure
    // -----------------------------------------------------------------

    /// A cone frustum nose from radius 0.1 to 0.5 over 2.5 calibres, a
    /// 2-calibre afterbody and a 0.5-calibre boattail to a base diameter
    /// of 0.9: every table lookup at Mach 0.8 and at Mach 0 then falls on
    /// a tabulated value, and the result is elementary arithmetic.
    fn hand_case() -> Inputs {
        let (_, boattail_slope, base_radius) = effective_boattail(0.5, 0.9);
        Inputs {
            nose_length: 2.5,
            nose_end_slope: 0.16,
            // π h (r₁² + r₁ r₂ + r₂²)/3.
            nose_volume: core::f64::consts::PI * 2.5 * (0.01 + 0.05 + 0.25) / 3.0,
            afterbody_length: 2.0,
            boattail_length: 0.5,
            base_radius,
            boattail_slope,
        }
    }

    #[test]
    fn hand_calculation_at_mach_0_8() {
        // By hand, from the listing's statements and tabulated values:
        // boattail slope −0.1 + 1/57.293 = −0.0825459 (above the limit),
        // base radius 0.5 − 0.5 × 0.0825459 = 0.4587271;
        // nose 2.15 − 2.6 × 0.16 = 1.734; afterbody D08(2.0) = 0.207;
        // boattail −G1(0.6) (1 − 4 × 0.4587271²) = −2.6 × 0.1582779
        //   = −0.4115225;
        // nose centre 2.5 − 0.8115781/(3.14159 × 0.25) = 1.4666658;
        // afterbody centre 2.5 + 0.29 × 2 = 3.08;
        // boattail centre 0.5 (1 − 3.14159 (0.25 − 0.25 × 0.0825459
        //   + 0.25 × 0.0825459²/3)) + 4.5 = 4.6388250;
        // sum 1.5294775; moment −(1.734 × 1.4666658 + 0.207 × 3.08
        //   − 0.4115225 × 4.6388250) = −1.2717774.
        let terms = normfo(&hand_case(), 0.8, &TABLES);
        assert!((hand_case().boattail_slope - -0.082_545_9).abs() < 5e-8);
        assert!((hand_case().base_radius - 0.458_727_1).abs() < 5e-8);
        assert!((terms.nose - 1.734).abs() < 1e-12);
        assert!((terms.afterbody - 0.207).abs() < 1e-12);
        assert!((terms.boattail - -0.411_522_5).abs() < 5e-8);
        assert!((terms.nose_center - 1.466_665_8).abs() < 5e-8);
        assert!((terms.afterbody_center - 3.08).abs() < 1e-12);
        assert!((terms.boattail_center - 4.638_825_0).abs() < 5e-8);
        assert!((terms.normal_force_slope - 1.529_477_5).abs() < 5e-8);
        assert!((terms.pitching_moment_slope - -1.271_777_4).abs() < 5e-8);
    }

    #[test]
    fn hand_calculation_at_mach_0() {
        // Nose 1.8 − 1.75 × 0.16 = 1.52; no afterbody term below Mach
        // 0.4; boattail −G1(1) × 0.1582779 = −1.28 × 0.1582779
        // = −0.2025957; sum 1.3174043; moment −(1.52 × 1.4666658
        // − 0.2025957 × 4.6388250) = −1.2895259.
        let terms = normfo(&hand_case(), 0.0, &TABLES);
        assert!((terms.nose - 1.52).abs() < 1e-12);
        assert_eq!(terms.afterbody, 0.0);
        assert!((terms.boattail - -0.202_595_7).abs() < 5e-8);
        assert!((terms.normal_force_slope - 1.317_404_3).abs() < 5e-8);
        assert!((terms.pitching_moment_slope - -1.289_525_9).abs() < 5e-8);
    }

    #[test]
    fn afterbody_term_is_zero_below_mach_0_4_and_continuous_at_its_breaks() {
        for afterbody_length in [0.3, 1.45, 2.0, 5.0] {
            let inputs = Inputs {
                afterbody_length,
                ..hand_case()
            };
            for mach in [0.0, 0.2, 0.399_999] {
                assert_eq!(normfo(&inputs, mach, &TABLES).afterbody, 0.0);
            }
            // At 0.4, 0.6 and 0.8 the statement that applies changes; the
            // values on the two sides agree.
            for at in [0.4, 0.6, 0.8] {
                let below = normfo(&inputs, at * (1.0 - 4e-16), &TABLES).afterbody;
                let above = normfo(&inputs, at, &TABLES).afterbody;
                assert!((below - above).abs() < 1e-12, "{afterbody_length} {at}");
            }
            // At Mach 0.6 the value is the Mach 0.6 table's, at 0.8 the
            // Mach 0.8 table's.
            let d06 = interp(&FA, &D06, afterbody_length, 10);
            let d08 = interp(&FA, &D08, afterbody_length, 10);
            assert!((normfo(&inputs, 0.6, &TABLES).afterbody - d06).abs() < 1e-14);
            assert!((normfo(&inputs, 0.8, &TABLES).afterbody - d08).abs() < 1e-14);
        }
    }

    #[test]
    fn boattail_tables_meet_at_mach_1() {
        // Both tables are entered at zero there and hold the same value.
        assert_eq!(interp(&F1, &G1, 0.0, 10), 3.35);
        assert_eq!(interp(&F2, &G2, 0.0, 9), 3.35);
        // In Mach number the term is continuous with a vertical tangent:
        // its abscissa is √|M² − 1|. One rounding step of the Mach number
        // above 1 moves the abscissa by 2.1e-8.
        let inputs = hand_case();
        let at = normfo(&inputs, 1.0, &TABLES).boattail;
        let above = normfo(&inputs, 1.0 + f64::EPSILON, &TABLES).boattail;
        assert!((at - above).abs() < 1e-8);
        assert!(at != above);
    }

    #[test]
    fn short_parts_have_no_term() {
        // Statements 29 and 46 of the listing.
        let no_boattail = Inputs {
            boattail_length: 0.019,
            ..hand_case()
        };
        assert_eq!(normfo(&no_boattail, 0.9, &TABLES).boattail, 0.0);
        let no_afterbody = Inputs {
            afterbody_length: 0.01,
            ..hand_case()
        };
        assert_eq!(normfo(&no_afterbody, 0.9, &TABLES).afterbody, 0.0);
    }

    #[test]
    fn nose_volume_moves_only_the_moment() {
        let inputs = hand_case();
        let other = Inputs {
            nose_volume: 0.9,
            ..inputs
        };
        for mach in [0.3, 0.7, 0.95, 1.1] {
            let (a, b) = (
                normfo(&inputs, mach, &TABLES),
                normfo(&other, mach, &TABLES),
            );
            assert_eq!(a.normal_force_slope, b.normal_force_slope);
            assert!(a.pitching_moment_slope != b.pitching_moment_slope);
        }
    }

    #[test]
    fn second_value_of_d08_matters_only_below_1_5_calibres_of_afterbody() {
        let as_run = as_run_tables();
        for mach in [0.75, 0.8, 0.9, 0.95, 1.05] {
            for afterbody_length in [1.5, 2.0, 3.3, 8.0] {
                let inputs = Inputs {
                    afterbody_length,
                    ..hand_case()
                };
                assert_eq!(
                    normfo(&inputs, mach, &TABLES).afterbody,
                    normfo(&inputs, mach, &as_run).afterbody
                );
            }
            let short = Inputs {
                afterbody_length: 0.5,
                ..hand_case()
            };
            assert!(
                normfo(&short, mach, &TABLES).afterbody != normfo(&short, mach, &as_run).afterbody
            );
        }
        // At l_a = 0.5 and Mach 0.8 the term is the constant itself.
        let short = Inputs {
            afterbody_length: 0.5,
            ..hand_case()
        };
        assert!((normfo(&short, 0.8, &TABLES).afterbody - 0.115).abs() < 1e-15);
        assert!(normfo(&short, 0.8, &as_run).afterbody.abs() < 1e-15);
    }

    // -----------------------------------------------------------------
    // The report's sample case, as its program ran it
    // -----------------------------------------------------------------

    /// The tables with the second value of `D08` at zero: what the
    /// report's program used (the constant is printed `115` without a
    /// decimal point, and the printed sample output is reproduced only if
    /// it acted as about zero).
    fn as_run_tables() -> Tables {
        let mut d08 = D08;
        d08[1] = 0.0;
        Tables { d08, ..TABLES }
    }

    /// Input cards 5 to 15 of the sample (printed p. B-52): N = 10,
    /// NSHAPE = 5, N1 = 1, N2 = 8, N3 = 1, NBLUNT = 2, NFL = 2, NN1A = 1,
    /// C2 = .05, C4 = 1., F = .95, and the ten body points.
    const SAMPLE_POINTS: [(f64, f64); 10] = [
        (0.0, 0.0828),
        (0.3950, 0.1711),
        (0.7900, 0.2498),
        (1.1849, 0.3188),
        (1.5800, 0.3784),
        (1.9749, 0.4287),
        (2.3700, 0.4698),
        (2.7499, 0.5000),
        (4.1997, 0.5000),
        (5.2000, 0.3683),
    ];
    const SAMPLE_C2: f64 = 0.05;
    const SAMPLE_C4: f64 = 1.0;
    const SAMPLE_F: f64 = 0.95;

    /// The angle of attack of the sample, 0.5 degree, in radians as
    /// `MAIN` converts it (statement 42). The last digit of the listing's
    /// divisor is not clearly legible; it changes nothing at the printed
    /// precision.
    const SAMPLE_ALPHA: f64 = 0.5 / 57.2958;

    /// Two statements of the grid whose digits are not settled in the
    /// available copies. Both readings are run; no printed cell depends
    /// on them (`doubtful_grid_statements_change_no_cell`).
    #[derive(Clone, Copy)]
    struct Readings {
        /// `BLUNT` statement 55: `E=16./VOV**2` or `E=15./VOV**2`.
        blunt_55: f64,
        /// `GEOM` statement 163: `J=N1`, or `J=N2`.
        geom_163_is_n2: bool,
    }

    const PREFERRED: Readings = Readings {
        blunt_55: 16.0,
        geom_163_is_n2: false,
    };

    /// `FDP5` (listing printed p. B-18) on tables indexed from 1.
    fn fdp5(tx: &[f64], ty: &[f64], x: f64, n: usize, j: usize) -> f64 {
        let mut i = 1;
        while tx[i] <= x {
            i += 1;
        }
        let k = j + 2;
        if i <= k {
            i = k;
        }
        if i > n - 2 {
            i = n - 2;
        }
        fd5(
            x,
            [tx[i - 2], tx[i - 1], tx[i], tx[i + 1], tx[i + 2]],
            [ty[i - 2], ty[i - 1], ty[i], ty[i + 1], ty[i + 2]],
        )
    }

    /// `INTERP` (listing printed p. B-35) on tables indexed from 1.
    fn interp_points(tx: &[f64], ty: &[f64], x: f64, n: usize, j: usize) -> f64 {
        let mut i = 1;
        while tx[i] <= x {
            i += 1;
        }
        if i <= j {
            i = j;
        }
        if i > n - 2 {
            i = n - 2;
        }
        inter5(
            x,
            [tx[i - 2], tx[i - 1], tx[i], tx[i + 1], tx[i + 2]],
            [ty[i - 2], ty[i - 1], ty[i], ty[i + 1], ty[i + 2]],
        )
    }

    /// What the program's geometry routines hand to `NORMFO` for the
    /// sample at one Mach number, with the grid indices.
    struct ProgramGeometry {
        inputs: Inputs,
        nn1: usize,
        nn2: usize,
        nn3: usize,
        nn: usize,
    }

    /// The path of `BLUNT`, `GEOM`, `SKINF` and `TRAPE` that the sample
    /// takes (truncated nose, one nose segment, afterbody, conical
    /// boattail; listing printed pp. B-10 to B-12, B-19 to B-25, B-45,
    /// B-46 and B-49), statement by statement, with arrays indexed from 1
    /// as in the listing. A fixture: it supports nothing but this path,
    /// and asserts that the path is the one taken.
    fn program_geometry(mach: f64, readings: Readings) -> ProgramGeometry {
        let n = SAMPLE_POINTS.len();
        let (n1, n2) = (1, 8);
        let mut x = vec![0.0; n + 1];
        let mut r = vec![0.0; n + 1];
        for (index, &(px, pr)) in SAMPLE_POINTS.iter().enumerate() {
            x[index + 1] = px;
            r[index + 1] = pr;
        }
        let mut xb = vec![0.0; 300];
        let mut rb = vec![0.0; 300];
        let mut rbp = vec![0.0; 300];

        // MAIN, statements 51 to 54.
        let vovs = mach;
        let mut beta = sqrt(fabs(vovs * vovs - 1.0));
        if beta <= 0.5 {
            beta = 0.5;
        }
        // GEOM, statement 13.
        let c3 = SAMPLE_C2 / SAMPLE_C4;

        // BLUNT.
        let drb = fd5(
            x[1],
            [x[1], x[2], x[3], x[4], x[5]],
            [r[1], r[2], r[3], r[4], r[5]],
        ); // 8
        let vov = if vovs <= 1.19 { 1.0001 } else { vovs }; // 10, 11
        let amu = asin(1.0 / vov) * SAMPLE_F; // 12
        assert!(drb <= amu, "statement 13 must branch to 21");
        let th1 = atan(drb); // 18
        let rr = r[1] * cos(th1); // 19
        assert!(vovs <= 2.1, "statement 20 must fall through");
        let mut thet1 = 27.5 / 57.295; // 21
        let mut d = tan(thet1); // 22
        if d < drb {
            d = drb; // 23
        }
        thet1 = atan(d); // 24
        let xm = -rr * sin(thet1); // 25
        let ym = rr * cos(thet1); // 26
        xb[1] = xm - ym / tan(thet1); // 27
        let the = thet1 * 57.295; // 38
        rb[1] = 0.0; // 39
        xb[2] = xm; // 40
        rb[2] = ym; // 41
        rbp[1] = tan(thet1); // 42
        rbp[2] = rbp[1]; // 43
        let z = sqrt(1.0 + drb * drb); // 44
        let xi = -drb * rr / z; // 45
        let ri = rr / z; // 46
        let nnia = 2; // 50
        assert!(fabs(xi - xm) > 0.001, "statement 51 must branch to 19");
        let mut e = readings.blunt_55 / (vov * vov); // 55
        if e < 3.0 {
            e = 3.0; // 56
        }
        let step = 0.01 / pow(vov, e);
        xb[3] = xb[2] + step * rb[2] * (the / 30.0) * (the / 30.0); // 57
        let mut k = 3;
        loop {
            // DO 3 K=3,150
            let a = (k - 2) as f64; // 59
            rb[k] = sqrt(rr * rr - xb[k] * xb[k]); // 60
            xb[k + 1] = xb[k] + step * rb[k] * pow(a, 0.5) * (the / 30.0) * (the / 30.0); // 61
            rbp[k] = -xb[k] / rb[k]; // 62
            if xb[k + 1] >= xi {
                break; // 63
            }
            k += 1;
            assert!(k <= 150);
        }
        xb[k + 1] = xi; // 65
        rb[k + 1] = ri; // 66
        rbp[k + 1] = drb; // 67
        k += 1; // 71 (NN1A = 1)
        xb[k + 1] = xi; // 72
        rb[k + 1] = ri; // 73
        rbp[k + 1] = rbp[k]; // 74
        assert!(ri < rr, "statement 76 must fall through");
        let dx = -xi / 6.0; // 77
        let dr = (r[1] - ri) / 6.0; // 78
        for _ in 1..=5 {
            k += 1; // 80
            xb[k + 1] = xb[k] + dx; // 81
            rb[k + 1] = rb[k] + dr; // 82
            rbp[k + 1] = drb; // 83
        }
        let nn1 = k + 1; // 86 (NFL = 2)

        // GEOM from label 11 (NSHAPE = 5).
        let bet1 = if beta > 1.0 { 1.0 } else { beta };
        xb[k + 2] = x[n1]; // 161
        rb[k + 2] = r[n1]; // 162
        let j = if readings.geom_163_is_n2 { n2 } else { n1 }; // 163
        rbp[k + 2] = fdp5(&x, &r, xb[k + 2], n2, j); // 164
        xb[k + 3] = xb[k + 2] + c3 * bet1 * rb[k + 2]; // 167
        rb[k + 3] = interp_points(&x, &r, xb[k + 3], n2, 3); // 168
        rbp[k + 3] = fdp5(&x, &r, xb[k + 3], n2, j); // 169
        let mut ij = 1;
        loop {
            k += 1; // 170
            ij += 1; // 171
            let c5 = f64::from(ij) * c3; // 172, 173
            xb[k + 3] = xb[k + 2] + c5 * bet1 * rb[k + 2]; // 176
            if xb[k + 3] >= x[n2] {
                xb[k + 3] = x[n2]; // 177
            }
            rb[k + 3] = interp_points(&x, &r, xb[k + 3], n2, 3); // 178
            rbp[k + 3] = fdp5(&x, &r, xb[k + 3], n2, j); // 179
            if xb[k + 3] >= x[n2] - 0.0001 {
                break; // 180
            }
        }
        ij = 1; // 181
        xb[k + 3] = x[n2]; // 182
        rb[k + 3] = r[n2]; // 183
        let nn2 = k + 3; // 184
        let anl = xb[nn2]; // 186 (NFL = 2)
        rbp[k + 3] = fdp5(&x, &r, xb[k + 3], n2, j); // 189
        assert!(xb[k + 3] < x[n] - 0.0001, "statement 190 must branch to 30");
        rbp[k + 4] = 0.0; // 194
        xb[k + 4] = xb[k + 3]; // 195
        rb[k + 4] = rb[k + 3]; // 196
        xb[k + 5] = c3 / 100.0 * bet1 * rb[k + 4] + xb[k + 4]; // 200 (199 is overwritten)
        rb[k + 5] = rb[k + 4]; // 201
        rbp[k + 5] = 0.0; // 202
        loop {
            k += 1; // 203
            ij += 1; // 204
            let c5 = f64::from(ij) * c3; // 205, 206
            xb[k + 5] = c5 * bet1 * rb[k + 4] + xb[k + 4]; // 209
            rb[k + 5] = rb[k + 4]; // 210
            rbp[k + 5] = 0.0; // 211
            if xb[k + 5] >= x[n2 + 1] {
                break; // 212
            }
        }
        xb[k + 5] = x[n2 + 1]; // 213
        rb[k + 5] = r[n2 + 1]; // 214
        let nn3 = k + 5; // 215
        let ala = xb[nn3] - xb[nn2]; // 216
        xb[k + 6] = xb[k + 5]; // 293
        rb[k + 6] = rb[k + 5]; // 294
        ij = 1; // 295
        xb[k + 7] = xb[k + 6] + c3 / 2.0 * bet1 * rb[k + 6]; // 298
        // 301 to 303: computed on the first Mach number of a case and
        // kept; the base radius R(N) is replaced.
        let mut slope = (r[n] - rb[k + 6]) / (x[n] - xb[k + 6]) + 1.0 / 57.293; // 301
        if slope < -0.0872 {
            slope = -0.0872; // 302
        }
        r[n] = slope * (x[n] - xb[k + 6]) + rb[k + 6]; // 303
        rb[k + 7] = rb[k + 6] + slope * (xb[k + 7] - xb[nn3]); // 304
        rbp[k + 6] = slope; // 305
        rbp[k + 7] = slope; // 306
        while xb[k + 7] < x[n] {
            // 312, 334
            k += 1; // 319
            ij += 1; // 320
            let c5 = f64::from(ij) * c3; // 321, 322
            xb[k + 7] = xb[k + 6] + c5 * bet1 * rb[k + 6]; // 325
            rb[k + 7] = rb[nn2] + slope * (xb[k + 7] - xb[nn3]); // 327
            rbp[k + 7] = slope; // 328
        }
        xb[k + 7] = x[n]; // 335
        rb[k + 7] = r[n]; // 336
        let nn = k + 7; // 337
        let bl = xb[nn] - xb[nn3]; // 339

        // SKINF and TRAPE: the volume from the grid index NNIA through
        // NN2 (two calls of TRAPE, statements 55 to 65 of SKINF), by
        // trapezoids with the listing's PI.
        #[allow(clippy::approx_constant)]
        let pi = 3.14159;
        let mut sum2 = 0.0;
        for i in nnia..=nn2 {
            let dx = xb[i + 1] - xb[i];
            sum2 += pi / 2.0 * dx * (rb[i] * rb[i] + rb[i + 1] * rb[i + 1]); // TRAPE 19
        }

        ProgramGeometry {
            inputs: Inputs {
                nose_length: anl,
                nose_end_slope: fabs(rbp[nn2]), // NORMFO 42 (NBLUNT = 2)
                nose_volume: sum2,
                afterbody_length: ala,
                boattail_length: bl,
                base_radius: rb[nn],
                boattail_slope: rbp[nn],
            },
            nn1,
            nn2,
            nn3,
            nn,
        }
    }

    /// The five printed columns of the sample at one Mach number, as
    /// `MAIN` forms them (statements 101, 102 and 106 to 108): CN, CM,
    /// CNAL, CMAL and XCP/D.
    fn printed_columns(mach: f64, tables: &Tables, readings: Readings) -> [f64; 5] {
        let terms = normfo(&program_geometry(mach, readings).inputs, mach, tables);
        let cn = terms.normal_force_slope * SAMPLE_ALPHA; // NORMFO 72
        let cm = terms.pitching_moment_slope * SAMPLE_ALPHA; // NORMFO 73
        [cn, cm, cn / SAMPLE_ALPHA, cm / SAMPLE_ALPHA, -cm / cn]
    }

    const CN: usize = 0;
    const CM: usize = 1;
    const CNAL: usize = 2;
    const CMAL: usize = 3;
    const XCP: usize = 4;
    const DECIMALS: [i32; 5] = [4, 3, 3, 3, 4];

    /// The distance of a computed value from a printed cell, in units of
    /// the cell's last printed digit.
    fn residual(mach: f64, column: usize, printed: f64, tables: &Tables) -> f64 {
        let computed = printed_columns(mach, tables, PREFERRED)[column];
        (computed - printed) * pow(10.0, f64::from(DECIMALS[column]))
    }

    /// Half a unit of the last printed digit, with an allowance for the
    /// `f64` evaluation.
    const HALF_UNIT: f64 = 0.5 + 1e-6;

    /// Whether a computed value, rounded to the printed number of
    /// decimals, shows the printed digits; `?` stands for a digit that is
    /// not clearly legible in the available copy.
    fn shows(mach: f64, column: usize, printed: &str, tables: &Tables) -> bool {
        let computed = printed_columns(mach, tables, PREFERRED)[column];
        let text: String = match DECIMALS[column] {
            3 => format!("{computed:.3}"),
            _ => format!("{computed:.4}"),
        };
        text.len() == printed.len()
            && text
                .chars()
                .zip(printed.chars())
                .all(|(have, want)| want == '?' || have == want)
    }

    #[test]
    fn strict_grid_cells_of_the_sample_output() {
        // NWL TR-2796, Appendix B, printed p. B-53, FORCE COEFFICIENTS:
        // the cells that depend on the program's grid (through the nose
        // volume) but not on the second value of D08. Each is reproduced
        // with that value at 0.115 and at zero.
        let clean: [(f64, usize, f64); 10] = [
            (1.05, CM, 0.004),
            (1.0, CM, 0.009),
            (0.95, CM, 0.011),
            (0.9, CM, 0.010),
            (0.7, CM, -0.002),
            (0.5, CM, -0.005),
            (1.05, CMAL, 0.494),
            (1.0, CMAL, 0.978),
            (0.7, CMAL, -0.222),
            (0.5, XCP, 0.3822),
        ];
        // Three more have one or two digits that are not clearly legible;
        // they are held to the digits that are.
        let doubtful: [(f64, usize, &str); 3] = [
            (1.0, XCP, "-0.71?8"),
            (0.7, XCP, "0.1?27"),
            (0.5, CMAL, "-0.??6"),
        ];
        for tables in [TABLES, as_run_tables()] {
            for (mach, column, printed) in clean {
                let miss = residual(mach, column, printed, &tables);
                assert!(
                    miss.abs() <= HALF_UNIT,
                    "Mach {mach} column {column}: {miss}"
                );
            }
            for (mach, column, printed) in doubtful {
                assert!(
                    shows(mach, column, printed, &tables),
                    "Mach {mach} column {column}"
                );
            }
        }
    }

    /// The cells that depend on the second value of D08 (p. B-53).
    const CONDITIONAL_CELLS: [(f64, usize, f64); 6] = [
        (0.95, CNAL, 1.332),
        (0.9, CNAL, 1.357),
        (0.95, CMAL, 1.301),
        (0.9, CMAL, 1.168),
        (1.05, XCP, -0.3409),
        (0.95, XCP, -0.9772),
    ];

    #[test]
    fn conditional_cells_are_reproduced_with_the_second_d08_value_at_zero() {
        // Condition: the constant printed `115` acted as zero in the
        // report's program.
        let as_run = as_run_tables();
        for (mach, column, printed) in CONDITIONAL_CELLS {
            let miss = residual(mach, column, printed, &as_run);
            assert!(
                miss.abs() <= HALF_UNIT,
                "Mach {mach} column {column}: {miss}"
            );
        }
        // The seventh, XCP/D at Mach 0.9, has a first digit that is not
        // clearly legible.
        assert!(shows(0.9, XCP, "-0.?610", &as_run));
    }

    #[test]
    fn conditional_cells_are_missed_with_the_restored_decimal_point() {
        // With 0.115, the value this module carries, the same seven cells
        // are missed by the amounts below, in units of the last printed
        // digit. The amounts are those of a separate implementation of
        // the listing, made before this one and independently of it; this
        // is the size of the departure from the report's program for its
        // own sample case (at most 0.0005 in the normal-force slope and
        // 0.0017 in the moment slope).
        let expected: [(f64, usize, f64, f64); 7] = [
            (0.95, CNAL, 1.332, -0.55),
            (0.9, CNAL, 1.357, -0.75),
            (0.95, CMAL, 1.301, 0.93),
            (0.9, CMAL, 1.168, 1.73),
            (1.05, XCP, -0.3409, 1.18),
            (0.95, XCP, -0.9772, -6.31),
            // Printed -.?610, taken as -.8610.
            (0.9, XCP, -0.8610, -14.72),
        ];
        for (mach, column, printed, miss) in expected {
            let found = residual(mach, column, printed, &TABLES);
            assert!(found.abs() > HALF_UNIT, "Mach {mach} column {column}");
            assert!(
                (found - miss).abs() <= 0.02,
                "Mach {mach} column {column}: {found} against {miss}"
            );
        }
    }

    #[test]
    fn grid_independent_cells_agree_with_the_public_path() {
        // The normal force does not depend on the grid: the replica and
        // the mesh-free inputs give the same slope to rounding.
        let geometry =
            Moore72Geometry::from_points(Length::from_meters(0.127), &SAMPLE_POINTS, 8, 2.9)
                .unwrap();
        for mach in [1.05, 1.0, 0.95, 0.9, 0.7, 0.5] {
            let replica = program_geometry(mach, PREFERRED);
            let public = geometry.inputs();
            assert!((replica.inputs.nose_end_slope - public.nose_end_slope).abs() < 1e-14);
            assert!((replica.inputs.base_radius - public.base_radius).abs() < 1e-15);
            assert_eq!(replica.inputs.boattail_slope, public.boattail_slope);
            let a = normfo(&replica.inputs, mach, &TABLES).normal_force_slope;
            let b = normfo(&public, mach, &TABLES).normal_force_slope;
            assert!((a - b).abs() < 1e-13, "Mach {mach}");
            // The grid's nose volume includes a little volume ahead of
            // the meplat face and a trapezoid error; it stays within
            // 0.0006 cubic calibre of the exact one.
            assert!((replica.inputs.nose_volume - public.nose_volume).abs() < 6e-4);
            assert!(replica.nn1 < replica.nn2 && replica.nn2 < replica.nn3);
            assert!(replica.nn3 < replica.nn && replica.nn < 225);
        }
    }

    #[test]
    fn doubtful_grid_statements_change_no_cell() {
        // BLUNT statement 55 (16. or 15.) and GEOM statement 163 (N1 or
        // N2) are not settled by the print. Neither reading changes a
        // printed cell below Mach 1.19: the first only spaces the grid
        // ahead of the meplat face, the second only the slopes stored
        // along the nose, which the volume does not use.
        let as_run = as_run_tables();
        for mach in [1.05, 1.0, 0.95, 0.9, 0.7, 0.5] {
            let preferred = printed_columns(mach, &as_run, PREFERRED);
            for readings in [
                Readings {
                    blunt_55: 15.0,
                    ..PREFERRED
                },
                Readings {
                    geom_163_is_n2: true,
                    ..PREFERRED
                },
            ] {
                let other = printed_columns(mach, &as_run, readings);
                for column in [CN, CM, CNAL, CMAL, XCP] {
                    let unit = pow(10.0, -f64::from(DECIMALS[column]));
                    assert!(
                        (preferred[column] - other[column]).abs() < 0.02 * unit,
                        "Mach {mach} column {column}"
                    );
                }
            }
        }
    }
}
