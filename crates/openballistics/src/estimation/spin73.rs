// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! SPIN-73: empirical estimates of the spin damping, Magnus force, Magnus
//! moment and pitch damping coefficients of a spin-stabilised body of
//! revolution, from its total length, nose length, boattail length and
//! centre of gravity.
//!
//! **Experimental.** Every item of this module may change in a minor
//! release.
//!
//! # What this is
//!
//! A partial port of the program listed in R. H. Whyte, *SPIN-73, An
//! Updated Version of the SPINNER Computer Program*, Picatinny Arsenal
//! Technical Report 4588, November 1973 (Appendix C). The method is an
//! **empirical fit published in 1973, not a physical model**: polynomials
//! in the body's proportions whose constants were fitted by least squares
//! to data from firing ranges (report, p. 11 and Appendix A), at 17 fixed
//! Mach numbers. Nothing in this library uses it by default; it acts only
//! where a caller invokes it and passes its tables on.
//!
//! The port follows the listing statement by statement (statements 120,
//! 137 to 146, 214 to 223 and 232 to 239), with the listing's constants
//! and order of operations, evaluated in `f64`. Each value is a short
//! sum of products, so its rounding error is of the order of 1e-15
//! relative to the largest term of the sum; where the terms cancel (a
//! pitch damping or Magnus moment near zero) the error relative to the
//! result is larger by the ratio of the two, and the absolute error stays
//! far below the three decimals the report prints.
//!
//! # What it gives
//!
//! | Quantity | Report's name | Depends on |
//! |---|---|---|
//! | Spin damping moment coefficient C_lp | `CLP` | total length |
//! | Magnus force coefficient C_Npα | `CYPA` | total and boattail length |
//! | Magnus centre of pressure, calibres from the nose | `CPF` | total, nose and boattail length |
//! | Magnus moment coefficient C_Mpα at small yaw | `CNPA` | all four |
//! | Pitch damping moment coefficient sum C_Mq + C_Mα̇ | `CMQ` | total and boattail length, centre of gravity |
//!
//! # What it does not give
//!
//! Part of the method could not be recovered from the available copy of
//! the report, whose listing is partly illegible. These outputs are
//! therefore **not provided**:
//!
//! - the **Magnus moment and Magnus centre of pressure of a body longer
//!   than 6 calibres**, at every Mach number: the listing shifts the
//!   centre of pressure of such a body by a correction whose constants are
//!   not all present in the available copy;
//! - the **pitch damping of a boattailed body from Mach 1.1 to 2.5**: one
//!   of the two boattail constants is not printed there in the available
//!   copy;
//! - everything else the report's program computes: the axial force
//!   (drag), the normal force and its centre of pressure, the overturning
//!   moment, the yaw drag, the Magnus moment at larger yaw and its yaw
//!   terms, and the program's own stability analysis. Their constants or
//!   statements could not be recovered in full.
//!
//! A value that is not provided is `None` in a [`Spin73Node`], and asking
//! for a table over it is [`Error::Spin73CoefficientWithheld`]. No constant
//! is reconstructed, guessed or filled in from a neighbouring Mach number.
//!
//! This port therefore does not make a spin-dependent trajectory runnable
//! from geometry alone: the lift force and overturning moment coefficients
//! still have to come from elsewhere.
//!
//! # Conventions, and what each conversion rests on
//!
//! The report refers its coefficients to the area πd²/4 and the diameter
//! d, like this library, and takes yaw derivatives with respect to the
//! sine of the total angle of attack, like this library. It normalises the
//! spin and pitch rates as pd/2V and qd/2V (report, pp. 7–8), where this
//! library uses pd/V and qd/V (McCoy, *Modern Exterior Ballistics*,
//! (9.8), (10.7), (10.10), (10.11)). Each coefficient given here is
//! therefore **half the report's**. The report states no sign convention.
//! What each conversion rests on:
//!
//! | Quantity | Factor ½ | Sign |
//! |---|---|---|
//! | Spin damping | the report's printed definition of the coefficient (p. 7), and reproduced: with the halved value this library's form of the linear theory gives the dynamic stability factors printed for the report's Table 14, its one sample case with mass properties | same check; negative in the report and here (the spin decays) |
//! | Magnus moment | reproduced: with the halved value the linear theory gives the dynamic stability and damping factors printed for the report's Table 14 | same check |
//! | Pitch damping | same check as the Magnus moment | same check; negative (it damps) |
//! | Magnus force | the report's printed definition (p. 7); not reproduced by a check | **inferred**, see below |
//!
//! That check is conditional. The inputs of that table that it uses
//! include five with digits that are doubtful in the available copy (the
//! total, nose and boattail lengths, the diameter and the axial inertia).
//! The damping factors, which involve the Magnus moment and the pitch
//! damping but not the spin damping, also depend on the air density, which
//! the table echoes rounded to five decimals; that part of the check holds
//! for densities inside the rounding of that echo, not at the echoed value
//! itself.
//!
//! The **sign of the Magnus force is inferred**: the listing forms the
//! Magnus moment as (centre of gravity − Magnus centre of pressure) ×
//! Magnus force, with positions measured aft of the nose. In this library's
//! vector forms a Magnus force C_Npα acting behind the centre of gravity
//! gives a Magnus moment of exactly that form, so the report's force
//! coefficient is taken with its own sign. It is negative at every Mach
//! number, the usual sign of C_Npα. The Magnus force is used by the
//! Bradley and Lieske–Reiter yaw of repose of the modified point-mass
//! model and by the force equation of the six-degree-of-freedom model; it
//! does not enter the stability factors.
//!
//! The report calls `CMQ` the damping moment coefficient without saying
//! whether it is C_Mq alone or the sum C_Mq + C_Mα̇. It is taken as the
//! sum, by its role: the report uses it in its stability formulas where
//! the linear theory has the sum.
//!
//! # The Magnus moment is a small-yaw value
//!
//! The report labels this Magnus moment the "zero yaw" coefficient, and
//! the centre of pressure from which the listing forms it the centre of
//! pressure of the Magnus force "at 1° yaw or less" (Appendix B, printed
//! p. 77). Its program uses the moment as the zero-yaw value; here it goes
//! to the zero-yaw Magnus moment table of [`SpinProperties`]. Two limits:
//!
//! - If the constants describe a yaw of 1° rather than 0°, the difference
//!   is smaller than the report's probable error. The report also prints
//!   cubic and quintic Magnus moment coefficients, which it defines as
//!   derivatives with respect to sin³ and sin⁵ of the yaw (p. 8). Taken
//!   as such, they put the difference at 1° at no more than 0.033 in the
//!   report's normalisation (0.017 in this library's) on the clearly
//!   legible cells of its sample outputs (the largest is on its Table 13,
//!   printed p. 62, at Mach 0.01 and 0.6: 110.072 sin² 1° − 1063.222
//!   sin⁴ 1°). That is about 0.19 to 0.28 of the probable errors the
//!   report states for this coefficient (0.18 down to 0.12).
//! - It says nothing about larger yaw. In the report's own sample outputs
//!   the Magnus moment at 5° yaw can have the opposite sign: for its
//!   Table 2 at Mach 0.01 it prints −.479 at zero yaw and +.193 at 5°.
//!
//! # Mach numbers
//!
//! The method is defined at the 17 Mach numbers of [`MACH_NUMBERS`] only,
//! and the report gives no rule between them. [`Spin73Estimate::nodes`]
//! is the method's result. The tables of
//! [`Spin73Estimate::coefficient_table`] hold exactly those values;
//! **what they return between the 17 Mach numbers is this library's
//! interpolation, not part of SPIN-73**. The spacing is coarse above
//! Mach 2 (2.0, 2.5, 3.0, 4.0, 5.0). A table never spans a Mach number
//! where the coefficient is not provided: asking for one is
//! [`Error::Spin73CoefficientWithheld`], and
//! [`Spin73Estimate::coefficient_table_between`] builds a separate table
//! on each side (for the pitch damping of a boattailed body, Mach 0.01 to
//! 1.05 and Mach 3 to 5). Nothing is extrapolated: evaluating a table
//! below its first or above its last Mach number (below Mach 0.01 or
//! above Mach 5 for a full table, and anywhere between 1.05 and 3 for
//! those two) is [`Error::MachOutOfRange`].
//!
//! # Accuracy stated by the report
//!
//! The report's Table 1 (p. 28) gives the probable error of the fit for
//! the damping moment and the Magnus moment at some Mach numbers
//! ([`PITCH_DAMPING_PROBABLE_ERRORS`], [`MAGNUS_MOMENT_PROBABLE_ERRORS`]):
//! 3.0 for `CMQ` and 0.12 to 0.18 for `CNPA`, in the report's
//! normalisation. For scale, in the same normalisation: on the clearly
//! legible cells of the report's sample output for a 175 mm shell
//! (Table 14, printed p. 65) `CMQ` runs from −12.101 to −20.259 and
//! `CNPA` from −.339 to +.763. The probable error of the Magnus moment is
//! thus as large as typical values of the coefficient. The table gives nothing for the spin
//! damping or the Magnus force, and nothing above Mach 2.5 for any of
//! these coefficients.
//!
//! The report's comparison cases (its Tables 2 to 15) are thirteen
//! projectiles of 20 mm to 175 mm, with total lengths of 3.8 to 10 calibres, nose lengths
//! of 1.6 to 5.5 and boattails of 0 to 1 calibre (p. 19). It does not
//! state the calibre range of the data behind the fit, and shows no
//! small-arms case. [`Spin73Estimate::warnings`] marks a geometry outside
//! those spans. The method has no input for scale.
//!
//! The report's author cautions that the equations are higher-order
//! polynomials that must be used with care when extrapolating, or even
//! interpolating, in the geometric parameters (p. 11), and regards the
//! Magnus and damping coefficients as the most poorly determined of the
//! program's outputs (pp. 19–20).
//!
//! # How the port was checked
//!
//! The estimates reproduce the sample outputs printed in the report to
//! their three printed decimals, on every clearly legible cell tested.
//! For the spin damping, and for the Magnus force and the pitch damping
//! of a square-based body, this includes sample cases whose inputs are
//! clearly legible in the available copy. Everything else has been checked
//! only conditionally on input digits that are doubtful in the available
//! copy, each decided by another printed column of the same sample case:
//!
//! - **the Magnus moment and its centre of pressure**: no sample case has
//!   clearly legible echoes of all the inputs they need;
//! - **the boattail terms of the Magnus force and of the pitch damping**:
//!   no boattailed sample case has clearly legible echoes of both its
//!   total length and its boattail length.
//!
//! Most constants are read from the listing. Some are read with a doubt
//! that the report's sample outputs resolve, and five are fixed by the
//! report's sample outputs where the print is not legible; the comment on
//! each array in the source says which.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.
//!
//! # Example
//!
//! ```
//! use openballistics::drag::Interpolation;
//! use openballistics::estimation::spin73::{
//!     Spin73Coefficient, Spin73Geometry, estimate_coefficients,
//! };
//! use openballistics::units::Length;
//!
//! // A 105 mm shell: 4.7 calibres long, 0.5-calibre boattail.
//! let geometry =
//!     Spin73Geometry::new(Length::from_millimeters(105.0), 4.7, 2.3, 2.98)?.with_boattail(0.5)?;
//! let estimate = estimate_coefficients(&geometry);
//! // The report prints CLP = -.030 at Mach 0.8 for this length (Table 8);
//! // the library's coefficient is half the report's.
//! let node = estimate.nodes()[2];
//! assert_eq!(node.mach, 0.8);
//! assert!((2.0 * node.spin_damping - -0.030).abs() <= 0.0005);
//! let spin_damping =
//!     estimate.coefficient_table(Spin73Coefficient::SpinDamping, Interpolation::Linear)?;
//! assert_eq!(spin_damping.mach_range(), (0.01, 5.0));
//! # Ok::<(), openballistics::Error>(())
//! ```

use alloc::vec::Vec;

use crate::drag::Interpolation;
use crate::error::Error;
use crate::estimation::{MassProperties, ProjectileGeometry};
use crate::stability::{CoefficientTable, EstimationMethod, SpinProperties};
use crate::statistics::standard_deviation_from_probable_error;
use crate::uncertainty::{CoefficientUncertainty, MachCorrelation, MachProfile};
use crate::units::Length;

/// The 17 Mach numbers at which the method is defined, in increasing
/// order: the Mach column of every sample output printed in the report
/// (Picatinny Arsenal TR 4588, Tables 2 to 15, printed pp. 29 to 68).
///
/// The grid is taken from those printouts. The `DATA` statement of the
/// listing that holds it (Appendix C, statement 7, printed p. 79) is
/// mostly illegible in the available copy; what can be read of it agrees.
///
/// **Experimental.**
pub const MACH_NUMBERS: [f64; 17] = [
    0.01, 0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0,
];

// ---------------------------------------------------------------------
// Constants of the listing (Picatinny Arsenal TR 4588, Appendix C, DATA
// statements on printed p. 81), one value per Mach number of
// `MACH_NUMBERS`, in the listing's order and with the listing's digits.
//
// The comment on each array states how its values are known:
//
// - "read from the listing": the printed value is clearly legible;
// - "read with a doubt that the report's sample outputs resolve": a
//   reading exists but a digit could be another; the clearly legible
//   cells of the report's sample outputs (Tables 2 to 15) exclude the
//   other digit;
// - "fixed by the report's sample outputs where the print is not
//   legible": the constant is printed, but one of its digits cannot be
//   read; it is the only value with the printed number of decimals that
//   reproduces the clearly legible sample cells depending on it;
// - "not printed in the available copy": the card that held the value is
//   missing from the listing as reproduced. No value is supplied.
//
// Nodes are numbered 1 to 17 in the order of `MACH_NUMBERS`.
// ---------------------------------------------------------------------

/// `XG1` (statement 67): spin deceleration coefficient of a body 5.51
/// calibres long.
///
/// Read from the listing, except node 1, which is read with a doubt (6 or
/// 8 in the third decimal) that the report's sample outputs resolve. The
/// sample outputs print three decimals and cannot confirm the fourth
/// decimal of these constants, which rests on the reading alone; one unit
/// of it changes the result by about 0.4 %.
const XG1: [f64; 17] = [
    -0.0364, -0.0364, -0.0346, -0.0292, -0.0254, -0.0240, -0.0238, -0.0236, -0.0234, -0.0232,
    -0.0230, -0.0225, -0.0220, -0.0210, -0.0200, -0.0195, -0.0190,
];

/// `XE1` (statement 53): Magnus force coefficient per calibre of total
/// length.
///
/// Nodes 2, 7, 10, 11, 12, 14, 17: read from the listing. Nodes 3, 4, 5,
/// 8, 9, 13, 16: read with a doubt that the report's sample outputs
/// resolve. Nodes 1, 6 and 15 (-.16, -.21, -.16): fixed by the report's
/// sample outputs where the print is not legible (the last digit is a
/// pair of specks).
const XE1: [f64; 17] = [
    -0.16, -0.16, -0.16, -0.18, -0.23, -0.21, -0.19, -0.18, -0.16, -0.16, -0.16, -0.16, -0.16,
    -0.16, -0.16, -0.16, -0.16,
];

/// `XE2` (statement 54): base value of the Magnus centre of pressure at
/// small yaw, calibres from the nose.
///
/// Nodes 3, 4, 7, 9, 10, 12 to 17: read from the listing. Nodes 2, 5, 6,
/// 8, 11: read with a doubt that the report's sample outputs resolve.
/// Node 1 (1.8): fixed by the report's sample outputs where the print is
/// not legible; the glyph looks more like 1.6, which the sample outputs
/// exclude.
const XE2: [f64; 17] = [
    1.8, 1.8, 2.0, 2.4, 2.7, 2.8, 2.9, 2.95, 2.98, 3.00, 3.01, 3.02, 3.03, 3.04, 3.05, 3.05, 3.05,
];

// `XE5`, the constants of the correction that statement 218 applies to
// the Magnus centre of pressure of a body longer than 6 calibres, are not
// carried: their first twelve values are not printed in the available
// copy, and the Magnus centre of pressure and moment of such a body are
// not provided at any Mach number.

/// `XF1` (statement 58): constant term of the pitch damping polynomial.
///
/// Read from the listing, except nodes 1, 5, 7 and 9, which are read with
/// a doubt that the report's sample outputs resolve.
const XF1: [f64; 17] = [
    1.72, 1.72, 1.72, 2.31, 2.88, 3.79, 3.84, 4.24, 4.64, 4.93, 5.21, 5.21, 5.21, 5.21, 5.21, 5.21,
    5.21,
];

/// `XF2` (statement 59): coefficient of (total length − 5).
///
/// Read from the listing, except node 1, which is read with a doubt that
/// the report's sample outputs resolve.
const XF2: [f64; 17] = [
    3.18, 3.18, 3.18, 3.18, 3.18, 3.18, 3.18, 3.29, 3.4, 3.4, 3.4, 3.4, 3.4, 3.4, 3.40, 3.40, 3.40,
];

/// `XF3` (statement 60): coefficient of (total length − 5)².
///
/// Read from the listing, except node 1, which is read with a doubt that
/// the report's sample outputs resolve.
const XF3: [f64; 17] = [
    1.06, 1.06, 1.06, 1.05, 1.04, 1.03, 1.02, 1.01, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
];

/// `XF4` (statement 61): coefficient of (centre of gravity − 3).
///
/// Read from the listing, except node 5, which is read with a doubt that
/// the report's sample outputs resolve, and node 8 (-3.10), which is
/// fixed by the report's sample outputs where the print is not legible
/// (its middle digit is a pair of specks).
const XF4: [f64; 17] = [
    -3.3, -3.3, -3.3, -3.2, -3.18, -3.16, -3.13, -3.10, -3.00, -2.50, -1.59, -1.59, -1.59, -1.59,
    -1.59, -1.59, -1.59,
];

/// `XF5` (statement 62): coefficient of (centre of gravity − 3) × (total
/// length − 5).
///
/// Nodes 1 to 7, 9, 11, 14, 16: read from the listing. Nodes 8, 10, 12,
/// 13, 15, 17: read with a doubt that the report's sample outputs
/// resolve.
const XF5: [f64; 17] = [
    -1.3, -1.3, -1.3, -1.3, -1.3, -1.3, -1.3, -1.28, -1.26, -1.26, -1.26, -1.26, -1.26, -1.26,
    -1.26, -1.26, -1.26,
];

/// `XF6` (statement 63): coefficient of (centre of gravity − 3) × (total
/// length − 5)². Zero at every Mach number; read from the listing. The
/// term is kept so that the polynomial matches statement 236 term for
/// term.
const XF6: [f64; 17] = [0.0; 17];

/// `XF7` (statement 64): coefficient of (centre of gravity − 3) ×
/// boattail length.
///
/// Nodes 1 to 7 and 15 to 17: read from the listing. Nodes 8 to 14: not
/// printed in the available copy (the middle card of the statement is
/// missing).
const XF7: [Option<f64>; 17] = [
    Some(-0.7),
    Some(-0.7),
    Some(-0.7),
    Some(-0.7),
    Some(-0.7),
    Some(-0.7),
    Some(-0.7),
    None,
    None,
    None,
    None,
    None,
    None,
    None,
    Some(-0.73),
    Some(-0.73),
    Some(-0.73),
];

/// `XF8` (statement 65): coefficient of the boattail length.
///
/// Nodes 1 to 4, 6, 7 and 15 to 17: read from the listing. Node 5: read
/// with a doubt that the report's sample outputs resolve. Nodes 8 to 14
/// are not carried: `XF8` is only ever used together with `XF7`, which is
/// not printed there.
const XF8: [Option<f64>; 17] = [
    Some(1.09),
    Some(1.09),
    Some(1.09),
    Some(0.8),
    Some(0.6),
    Some(0.3),
    Some(-0.002),
    None,
    None,
    None,
    None,
    None,
    None,
    None,
    Some(-1.83),
    Some(-1.83),
    Some(-1.83),
];

/// `XF9` (statement 66): pitch damping added per calibre of total length
/// beyond 6. Read from the listing.
const XF9: [f64; 17] = [
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 8.0, 6.0, 3.0,
];

/// `SENG` (statement 120; text p. 17): the total length, in calibres, to
/// which the constants `XG1` refer. Read from the listing.
const SENG: f64 = 5.51;

/// The factor of statement 237 (text p. 17) between the pitch damping
/// polynomial and the damping moment coefficient. Read with a doubt (the
/// 0) in the listing that the report's sample outputs resolve; the text
/// equation prints it clearly.
const PITCH_DAMPING_FACTOR: f64 = -5.093;

/// Total length, calibres, above which the listing adds its long-body
/// terms (statements 217 and 233).
const LONG_BODY_LENGTH: f64 = 6.0;

// Dimension limits lettered on the report's Figure 1 (printed p. 27),
// calibres. They are taken as inclusive: the report's own sample cases sit
// on them (a total length of 10.000, a nose length of 5.500, square
// bases).
const MIN_TOTAL_LENGTH: f64 = 2.5;
const MAX_TOTAL_LENGTH: f64 = 10.0;
const MIN_NOSE_LENGTH: f64 = 1.2;
const MAX_NOSE_LENGTH: f64 = 5.5;
const MAX_BOATTAIL_LENGTH: f64 = 2.0;
const MAX_MEPLAT_DIAMETER: f64 = 0.35;
const MAX_BAND_DIAMETER: f64 = 1.06;

// Spans of the report's comparison cases: diameters from the titles of
// its Tables 2 to 15 (20 mm to 175 mm), proportions from its p. 19.
const MIN_COMPARISON_DIAMETER_M: f64 = 0.02;
const MAX_COMPARISON_DIAMETER_M: f64 = 0.175;
const MIN_COMPARISON_TOTAL_LENGTH: f64 = 3.8;
const MIN_COMPARISON_NOSE_LENGTH: f64 = 1.6;
const MAX_COMPARISON_BOATTAIL_LENGTH: f64 = 1.0;
const MAX_COMPARISON_MEPLAT_DIAMETER: f64 = 0.26;
const MAX_COMPARISON_BAND_DIAMETER: f64 = 1.05;

const LONG_BODY_REASON: &str = "for a body longer than 6 calibres the report's correction of the Magnus centre of pressure could not be recovered in full from the available copy of the report";
const BOATTAIL_REASON: &str = "the report's pitch damping constants for a boattailed body are not printed for these Mach numbers in the available copy of the report";

fn invalid(parameter: &'static str, value: f64, expected: &'static str) -> Error {
    Error::InvalidParameter {
        parameter,
        value,
        expected,
    }
}

/// The geometry of a projectile as SPIN-73 describes it (Picatinny Arsenal
/// TR 4588, Figure 1, printed p. 27, and Appendix B, p. 76): four lengths
/// in calibres (multiples of the reference diameter).
///
/// - total length: from the nose tip (the meplat face, if there is one) to
///   the base;
/// - nose length: from the nose tip to the start of the cylinder (the
///   actual, truncated length);
/// - boattail length: 0 for a square base. The method has no input for the
///   base diameter or the boattail angle;
/// - centre of gravity: distance aft of the nose tip.
///
/// The offered coefficients use nothing else: not the meplat or band
/// diameter, the ogive radius, the mass or the inertias. The meplat and
/// band diameters can still be given ([`Self::with_meplat_diameter`],
/// [`Self::with_band_diameter`]), so that the report's limits on them are
/// checked; they do not change any coefficient. The reference
/// diameter does not enter the coefficients either; it is kept to mark
/// geometries outside the span of the report's comparison cases
/// ([`Spin73Warning::CaliberOutsideComparisons`]).
///
/// **Experimental.**
///
/// # Example
///
/// ```
/// use openballistics::estimation::spin73::Spin73Geometry;
/// use openballistics::units::Length;
///
/// let geometry =
///     Spin73Geometry::new(Length::from_millimeters(7.82), 4.0, 2.2, 2.45)?.with_boattail(0.6)?;
/// assert_eq!(geometry.boattail_length(), 0.6);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "Spin73GeometryData", into = "Spin73GeometryData")
)]
#[non_exhaustive]
pub struct Spin73Geometry {
    reference_diameter: Length,
    total_length: f64,
    nose_length: f64,
    boattail_length: f64,
    center_of_gravity: f64,
    meplat_diameter: Option<f64>,
    band_diameter: Option<f64>,
}

impl Spin73Geometry {
    /// A square-based body.
    ///
    /// - `reference_diameter`: finite and positive.
    /// - `total_length`, calibres: 2.5 to 10.
    /// - `nose_length`, calibres: 1.2 to 5.5, and at most the total
    ///   length.
    /// - `center_of_gravity`, calibres aft of the nose tip: more than 0
    ///   and less than the total length.
    ///
    /// The limits on the lengths are the dimension limits of the report's
    /// Figure 1 (printed p. 27), taken as inclusive.
    ///
    /// That figure also limits the meplat diameter (at most 0.35 calibre)
    /// and the rotating band diameter (at most 1.06 calibres). They cannot
    /// be checked here, because this constructor does not take those
    /// dimensions: a body built with it alone is accepted whatever its
    /// meplat and band. Give them with [`Self::with_meplat_diameter`] and
    /// [`Self::with_band_diameter`] to have them checked.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if a value is not finite or is
    /// outside its range.
    pub fn new(
        reference_diameter: Length,
        total_length: f64,
        nose_length: f64,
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
        if !(total_length.is_finite()
            && (MIN_TOTAL_LENGTH..=MAX_TOTAL_LENGTH).contains(&total_length))
        {
            return Err(invalid(
                "total length",
                total_length,
                "a total length from 2.5 to 10 calibres (the dimension limits of SPIN-73)",
            ));
        }
        if !(nose_length.is_finite()
            && (MIN_NOSE_LENGTH..=MAX_NOSE_LENGTH).contains(&nose_length)
            && nose_length <= total_length)
        {
            return Err(invalid(
                "nose length",
                nose_length,
                "a nose length from 1.2 to 5.5 calibres (the dimension limits of SPIN-73) and at most the total length",
            ));
        }
        if !(center_of_gravity.is_finite()
            && center_of_gravity > 0.0
            && center_of_gravity < total_length)
        {
            return Err(invalid(
                "centre of gravity",
                center_of_gravity,
                "a centre of gravity more than 0 and less than the total length, in calibres aft of the nose tip",
            ));
        }
        Ok(Self {
            reference_diameter,
            total_length,
            nose_length,
            boattail_length: 0.0,
            center_of_gravity,
            meplat_diameter: None,
            band_diameter: None,
        })
    }

    /// Sets the boattail length, in calibres: 0 (a square base) to 2, and
    /// at most the length left behind the nose (total length − nose
    /// length).
    ///
    /// The upper limit is the dimension limit of the report's Figure 1
    /// (printed p. 27), taken as inclusive.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is not finite or
    /// is outside its range.
    pub fn with_boattail(mut self, length: f64) -> Result<Self, Error> {
        if !(length.is_finite()
            && (0.0..=MAX_BOATTAIL_LENGTH).contains(&length)
            && self.nose_length + length <= self.total_length)
        {
            return Err(invalid(
                "boattail length",
                length,
                "a boattail length from 0 to 2 calibres (the dimension limits of SPIN-73) and at most the total length minus the nose length",
            ));
        }
        self.boattail_length = length;
        Ok(self)
    }

    /// States the meplat diameter, in calibres: 0 (a pointed nose) to
    /// 0.35, the dimension limit of the report's Figure 1 (printed p. 27),
    /// taken as inclusive.
    ///
    /// The meplat diameter does not enter any coefficient offered here. It
    /// is checked against that limit, and a meplat wider than 0.26
    /// calibre, the widest of the report's comparison cases (p. 19),
    /// raises [`Spin73Warning::MeplatOutsideComparisons`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is not finite or
    /// is outside its range.
    pub fn with_meplat_diameter(mut self, diameter: f64) -> Result<Self, Error> {
        if !(diameter.is_finite() && (0.0..=MAX_MEPLAT_DIAMETER).contains(&diameter)) {
            return Err(invalid(
                "meplat diameter",
                diameter,
                "a meplat diameter from 0 to 0.35 calibre (the dimension limits of SPIN-73)",
            ));
        }
        self.meplat_diameter = Some(diameter);
        Ok(self)
    }

    /// States the rotating band diameter, in calibres: 1 (no band) to
    /// 1.06, the dimension limits of the report's Figure 1 (printed
    /// p. 27), taken as inclusive.
    ///
    /// The band diameter does not enter any coefficient offered here. It
    /// is checked against those limits, and a band wider than 1.05
    /// calibres, the widest of the report's comparison cases (p. 19),
    /// raises [`Spin73Warning::BandOutsideComparisons`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is not finite or
    /// is outside its range.
    pub fn with_band_diameter(mut self, diameter: f64) -> Result<Self, Error> {
        if !(diameter.is_finite() && (1.0..=MAX_BAND_DIAMETER).contains(&diameter)) {
            return Err(invalid(
                "band diameter",
                diameter,
                "a rotating band diameter from 1 to 1.06 calibres (the dimension limits of SPIN-73)",
            ));
        }
        self.band_diameter = Some(diameter);
        Ok(self)
    }

    /// The SPIN-73 geometry of a body described for the drag estimator,
    /// with the centre of gravity of its mass properties.
    ///
    /// The total, nose and boattail lengths are those of `geometry`. The
    /// centre of gravity, in calibres aft of the nose tip, is the total
    /// length minus
    /// [`MassProperties::center_of_gravity_from_base`] divided by the
    /// reference diameter.
    ///
    /// The two arguments must describe the same body, and the mass
    /// properties must be those of the whole projectile: nothing ties one
    /// to the other, and the only check possible is that the centre of
    /// gravity lies inside the body.
    ///
    /// The meplat and band diameters of `geometry` are carried over and
    /// checked against the report's limits (as
    /// [`Self::with_meplat_diameter`] and [`Self::with_band_diameter`]);
    /// they do not change any coefficient. Ignored, because SPIN-73 has no
    /// input for them or its offered coefficients do not use them: the
    /// base diameter of a boattail, the headshape and the boundary layer.
    /// A "boattail" with a base diameter of exactly 1 calibre is a
    /// cylinder and gives a boattail length of 0.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for a flare (base diameter
    /// above 1 calibre), which SPIN-73 cannot describe, and for anything
    /// [`Self::new`], [`Self::with_boattail`],
    /// [`Self::with_meplat_diameter`] and [`Self::with_band_diameter`]
    /// refuse (a meplat wider than 0.35 calibre, a band wider than 1.06
    /// calibres).
    pub fn from_geometry(
        geometry: &ProjectileGeometry,
        mass_properties: &MassProperties,
    ) -> Result<Self, Error> {
        let base_diameter = geometry.base_diameter();
        if base_diameter > 1.0 {
            return Err(invalid(
                "base diameter",
                base_diameter,
                "a base diameter of at most 1 calibre (SPIN-73 does not describe a flare)",
            ));
        }
        let boattail_length = if base_diameter < 1.0 {
            geometry.boattail_length()
        } else {
            0.0
        };
        let reference_diameter = geometry.reference_diameter();
        let center_of_gravity = geometry.total_length()
            - mass_properties.center_of_gravity_from_base().meters() / reference_diameter.meters();
        Self::new(
            reference_diameter,
            geometry.total_length(),
            geometry.nose_length(),
            center_of_gravity,
        )?
        .with_boattail(boattail_length)?
        .with_meplat_diameter(geometry.meplat_diameter())?
        .with_band_diameter(geometry.band_diameter())
    }

    /// The reference diameter.
    #[must_use]
    pub fn reference_diameter(&self) -> Length {
        self.reference_diameter
    }

    /// The total length, calibres.
    #[must_use]
    pub fn total_length(&self) -> f64 {
        self.total_length
    }

    /// The nose length, calibres.
    #[must_use]
    pub fn nose_length(&self) -> f64 {
        self.nose_length
    }

    /// The boattail length, calibres (0 for a square base).
    #[must_use]
    pub fn boattail_length(&self) -> f64 {
        self.boattail_length
    }

    /// The centre of gravity, calibres aft of the nose tip.
    #[must_use]
    pub fn center_of_gravity(&self) -> f64 {
        self.center_of_gravity
    }

    /// The meplat diameter, calibres, if it was stated.
    #[must_use]
    pub fn meplat_diameter(&self) -> Option<f64> {
        self.meplat_diameter
    }

    /// The rotating band diameter, calibres, if it was stated.
    #[must_use]
    pub fn band_diameter(&self) -> Option<f64> {
        self.band_diameter
    }

    /// Where the geometry lies outside the spans of the report's
    /// comparison cases.
    fn warnings(&self) -> Vec<Spin73Warning> {
        let mut warnings = Vec::new();
        let diameter = self.reference_diameter.meters();
        if !(MIN_COMPARISON_DIAMETER_M..=MAX_COMPARISON_DIAMETER_M).contains(&diameter) {
            warnings.push(Spin73Warning::CaliberOutsideComparisons);
        }
        if self.total_length < MIN_COMPARISON_TOTAL_LENGTH {
            warnings.push(Spin73Warning::LengthOutsideComparisons);
        }
        if self.nose_length < MIN_COMPARISON_NOSE_LENGTH {
            warnings.push(Spin73Warning::NoseOutsideComparisons);
        }
        if self.boattail_length > MAX_COMPARISON_BOATTAIL_LENGTH {
            warnings.push(Spin73Warning::BoattailOutsideComparisons);
        }
        if self
            .meplat_diameter
            .is_some_and(|d| d > MAX_COMPARISON_MEPLAT_DIAMETER)
        {
            warnings.push(Spin73Warning::MeplatOutsideComparisons);
        }
        if self
            .band_diameter
            .is_some_and(|d| d > MAX_COMPARISON_BAND_DIAMETER)
        {
            warnings.push(Spin73Warning::BandOutsideComparisons);
        }
        warnings
    }
}

/// Serialized form of a [`Spin73Geometry`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct Spin73GeometryData {
    reference_diameter: Length,
    total_length: f64,
    nose_length: f64,
    boattail_length: f64,
    center_of_gravity: f64,
    #[serde(default)]
    meplat_diameter: Option<f64>,
    #[serde(default)]
    band_diameter: Option<f64>,
}

#[cfg(feature = "serde")]
impl TryFrom<Spin73GeometryData> for Spin73Geometry {
    type Error = Error;
    fn try_from(data: Spin73GeometryData) -> Result<Self, Error> {
        let mut geometry = Self::new(
            data.reference_diameter,
            data.total_length,
            data.nose_length,
            data.center_of_gravity,
        )?
        .with_boattail(data.boattail_length)?;
        if let Some(diameter) = data.meplat_diameter {
            geometry = geometry.with_meplat_diameter(diameter)?;
        }
        if let Some(diameter) = data.band_diameter {
            geometry = geometry.with_band_diameter(diameter)?;
        }
        Ok(geometry)
    }
}

#[cfg(feature = "serde")]
impl From<Spin73Geometry> for Spin73GeometryData {
    fn from(g: Spin73Geometry) -> Self {
        Self {
            reference_diameter: g.reference_diameter,
            total_length: g.total_length,
            nose_length: g.nose_length,
            boattail_length: g.boattail_length,
            center_of_gravity: g.center_of_gravity,
            meplat_diameter: g.meplat_diameter,
            band_diameter: g.band_diameter,
        }
    }
}

/// One of the coefficients SPIN-73 estimates, to name a table.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Spin73Coefficient {
    /// The spin damping moment coefficient C_lp
    /// ([`Spin73Node::spin_damping`]).
    SpinDamping,
    /// The Magnus force coefficient C_Npα ([`Spin73Node::magnus_force`]).
    MagnusForce,
    /// The Magnus moment coefficient C_Mpα at small yaw
    /// ([`Spin73Node::magnus_moment`]).
    MagnusMoment,
    /// The pitch damping moment coefficient sum C_Mq + C_Mα̇
    /// ([`Spin73Node::pitch_damping`]).
    PitchDamping,
}

impl Spin73Coefficient {
    /// The name used in error messages.
    fn name(self) -> &'static str {
        match self {
            Self::SpinDamping => "the spin damping moment coefficient",
            Self::MagnusForce => "the Magnus force coefficient",
            Self::MagnusMoment => "the Magnus moment coefficient",
            Self::PitchDamping => "the pitch damping moment coefficient",
        }
    }

    /// Why the coefficient is not provided where it is absent.
    fn withheld_reason(self) -> &'static str {
        match self {
            Self::PitchDamping => BOATTAIL_REASON,
            Self::SpinDamping | Self::MagnusForce | Self::MagnusMoment => LONG_BODY_REASON,
        }
    }
}

/// A geometry outside the span of the cases with which the report
/// compares its method (Picatinny Arsenal TR 4588, Tables 2 to 15 and
/// p. 19). The estimate is still computed: the report does not state the
/// range of the data behind its fit, so these are not errors, but the
/// estimate is then an extrapolation beyond anything the report shows.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Spin73Warning {
    /// The reference diameter is outside 20 mm to 175 mm, the span of the
    /// report's thirteen comparison cases. Every small-arms bullet raises
    /// this.
    CaliberOutsideComparisons,
    /// The total length is below 3.8 calibres (report, p. 19).
    LengthOutsideComparisons,
    /// The nose length is below 1.6 calibres (report, p. 19).
    NoseOutsideComparisons,
    /// The boattail is longer than 1.0 calibre (report, p. 19).
    BoattailOutsideComparisons,
    /// The stated meplat diameter is above 0.26 calibre (report, p. 19).
    MeplatOutsideComparisons,
    /// The stated rotating band diameter is above 1.05 calibres (report,
    /// p. 19).
    BandOutsideComparisons,
}

/// The SPIN-73 estimate at one Mach number, in this library's conventions
/// (coefficients per pd/V and qd/V, referred to the area πd²/4 and the
/// diameter d, yaw derivatives per sine of the total angle of attack).
///
/// Each coefficient is half the value the report's program prints (which
/// is per pd/2V and qd/2V); see the [module documentation](self) for what
/// each conversion rests on.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Spin73Node {
    /// The Mach number (one of [`MACH_NUMBERS`]).
    pub mach: f64,
    /// Spin damping moment coefficient C_lp of McCoy, *Modern Exterior
    /// Ballistics*, (10.7); negative (the spin decays).
    ///
    /// Half the report's `CLP` (statement 239), per the report's
    /// definition of its coefficient (per pd/2V, p. 7); the factor and the
    /// sign are also reproduced by the dynamic stability factors the
    /// report prints for its one sample case with mass properties,
    /// conditionally on input digits that are doubtful in the available
    /// copy of the report. Depends on the total length only. The report
    /// gives no probable error for it.
    pub spin_damping: f64,
    /// Magnus force coefficient C_Npα of McCoy (9.8); negative.
    ///
    /// Half the report's `CYPA` (statements 214–215), per the report's
    /// definition of its coefficient (per pd/2V, p. 7). The report states
    /// no sign convention: **the sign given here is inferred** from the
    /// report's relation between the Magnus moment, the Magnus centre of
    /// pressure and the Magnus force, together with this library's vector
    /// form of the force. Neither the factor nor the sign has been
    /// reproduced by a separate check. The Magnus force affects the
    /// Bradley and Lieske–Reiter yaw of repose of the modified point-mass
    /// model and the force equation of the six-degree-of-freedom model.
    /// The report gives no probable error for it. Its boattail term has
    /// been checked against the report's sample cases only conditionally
    /// on input digits that are doubtful in the available copy of the
    /// report.
    pub magnus_force: f64,
    /// Centre of pressure of the Magnus force at small yaw, in calibres
    /// aft of the nose tip (the report's `CPF`, statements 220–222,
    /// labelled "at 1° yaw or less" in its Appendix B, printed p. 77).
    ///
    /// `None` for a body longer than 6 calibres. Checked against the
    /// report's sample cases only conditionally on input digits that are
    /// doubtful in the available copy of the report.
    pub magnus_center_of_pressure: Option<f64>,
    /// Magnus moment coefficient C_Mpα of McCoy (10.10), about the centre
    /// of gravity, **at small yaw**.
    ///
    /// Half the report's `CNPA` (statement 223): (centre of gravity −
    /// Magnus centre of pressure) × Magnus force. The report labels it the
    /// "zero yaw" Magnus moment coefficient and its program uses it as
    /// such; the centre of pressure it is formed from is labelled "at 1°
    /// yaw or less" (Appendix B, printed p. 77). It is not valid at larger
    /// yaw, where the report's own sample outputs
    /// show that the Magnus moment can change sign (see the
    /// [module documentation](self)). The report's probable error for it
    /// ([`MAGNUS_MOMENT_PROBABLE_ERRORS`]) is as large as typical values.
    ///
    /// `None` for a body longer than 6 calibres. Checked against the
    /// report's sample cases only conditionally on input digits that are
    /// doubtful in the available copy of the report.
    pub magnus_moment: Option<f64>,
    /// Pitch damping moment coefficient sum C_Mq + C_Mα̇ of McCoy (10.11);
    /// negative when it damps.
    ///
    /// Half the report's `CMQ` (statements 232–238). The report calls it
    /// the damping moment coefficient and does not say that it is the sum;
    /// it is taken as the sum by its role in the report's stability
    /// formulas. Probable error: [`PITCH_DAMPING_PROBABLE_ERRORS`].
    ///
    /// `None` for a boattailed body at Mach 1.1 to 2.5. For a boattailed
    /// body at the other Mach numbers it has been checked against the
    /// report's sample cases only conditionally on input digits that are
    /// doubtful in the available copy of the report.
    pub pitch_damping: Option<f64>,
}

impl Spin73Node {
    /// The value of a coefficient at this node, if provided.
    fn value(&self, coefficient: Spin73Coefficient) -> Option<f64> {
        match coefficient {
            Spin73Coefficient::SpinDamping => Some(self.spin_damping),
            Spin73Coefficient::MagnusForce => Some(self.magnus_force),
            Spin73Coefficient::MagnusMoment => self.magnus_moment,
            Spin73Coefficient::PitchDamping => self.pitch_damping,
        }
    }
}

/// The SPIN-73 estimate at one Mach number as the report's program prints
/// it: in **the report's normalisation** (coefficients per pd/2V and
/// qd/2V), under the report's column names.
///
/// These are for comparison with the report's tables only. They are twice
/// the values this library's solvers take; use [`Spin73Node`] for anything
/// else.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Spin73ReportRow {
    /// The Mach number.
    pub mach: f64,
    /// Magnus force coefficient `CYPA`, per pd/2V.
    pub cypa: f64,
    /// Magnus centre of pressure at small yaw `CPF` (printed under
    /// `CPF-1`), calibres from the nose; `None` where not provided.
    pub cpf: Option<f64>,
    /// Magnus moment coefficient at small yaw `CNPA`, per pd/2V; `None`
    /// where not provided.
    pub cnpa: Option<f64>,
    /// Damping moment coefficient `CMQ`, per qd/2V; `None` where not
    /// provided.
    pub cmq: Option<f64>,
    /// Spin deceleration coefficient `CLP`, per pd/2V.
    pub clp: f64,
}

/// The constants of one Mach number.
#[derive(Clone, Copy)]
struct NodeConstants {
    mach: f64,
    xg1: f64,
    xe1: f64,
    xe2: f64,
    xf1: f64,
    xf2: f64,
    xf3: f64,
    xf4: f64,
    xf5: f64,
    xf6: f64,
    xf7: Option<f64>,
    xf8: Option<f64>,
    xf9: f64,
}

/// The constants of node `index` (0 to 16); `None` beyond the grid.
fn node_constants(index: usize) -> Option<NodeConstants> {
    Some(NodeConstants {
        mach: *MACH_NUMBERS.get(index)?,
        xg1: *XG1.get(index)?,
        xe1: *XE1.get(index)?,
        xe2: *XE2.get(index)?,
        xf1: *XF1.get(index)?,
        xf2: *XF2.get(index)?,
        xf3: *XF3.get(index)?,
        xf4: *XF4.get(index)?,
        xf5: *XF5.get(index)?,
        xf6: *XF6.get(index)?,
        xf7: *XF7.get(index)?,
        xf8: *XF8.get(index)?,
        xf9: *XF9.get(index)?,
    })
}

/// The listing's statements for one Mach number, in the listing's order
/// and normalisation (Picatinny Arsenal TR 4588, Appendix C, printed
/// pp. 83 and 85; statement numbers in the comments).
fn report_row(geometry: &Spin73Geometry, k: &NodeConstants) -> Spin73ReportRow {
    let vl = geometry.total_length;
    let vn = geometry.nose_length;
    let vb = geometry.boattail_length;
    let vcg = geometry.center_of_gravity;

    let cvl = vl; // 137
    let cxcl = vl - vn - vb - 1.5; // 138
    let cvn = vn - 2.5; // 139
    let cvb = vb; // 140
    let ccg = vcg - 3.0; // 145
    let cll = vl - 5.0; // 146

    // Magnus force. XE1 is at most -0.16, the total length at least 2.5
    // and the boattail length not negative, so CYPA is at most -0.4: it
    // never vanishes, and the division of statement 221 is safe.
    let cyp = k.xe1 * cvl; // 214
    let cypa = cyp - 0.1 * cvb; // 215

    // Magnus centre of pressure and moment at small yaw. For a body longer
    // than 6 calibres statements 217–218 and 222 add (VL - 6.0)*XE5(J) to
    // the centre of pressure; those constants are not all available, so
    // nothing is given. At 6 calibres or less the addition is zero.
    let (cpf, cnpa) = if vl <= LONG_BODY_LENGTH {
        let cnpan = -cyp * (k.xe2 + 0.55 * cxcl + 0.8 * cvn) + 1.0 * cvl / 4.7 * cvb; // 220
        let cpf = -cnpan / cypa; // 221
        let cnpa = (vcg - cpf) * cypa; // 223
        (Some(cpf), Some(cnpa))
    } else {
        (None, None)
    };

    // Pitch damping.
    let dcmq = if vl <= LONG_BODY_LENGTH {
        0.0 // 232, 233
    } else {
        (vl - 6.0) * k.xf9 // 234
    };
    // 236, without its two boattail terms.
    let ckh = k.xf1
        + k.xf2 * cll
        + k.xf3 * cll * cll
        + k.xf4 * ccg
        + k.xf5 * ccg * cll
        + k.xf6 * ccg * cll * cll;
    // The boattail terms of 236, XF7(J)*CCG*CVB + XF8(J)*CVB. For a square
    // base they are zero and are not evaluated. For a boattail they need
    // both constants; where XF7 is not available nothing is given,
    // whatever the centre of gravity (also when CCG is exactly zero).
    let ckh = if vb > 0.0 {
        match (k.xf7, k.xf8) {
            (Some(xf7), Some(xf8)) => Some(ckh + xf7 * ccg * cvb + xf8 * cvb),
            _ => None,
        }
    } else {
        Some(ckh)
    };
    let cmq = ckh.map(|ckh| {
        let cmq = PITCH_DAMPING_FACTOR * ckh; // 237
        cmq - dcmq // 238
    });

    // Spin damping.
    let clp = k.xg1 * vl / SENG; // 239

    Spin73ReportRow {
        mach: k.mach,
        cypa,
        cpf,
        cnpa,
        cmq,
        clp,
    }
}

/// The conversion from the report's normalisation (per pd/2V, qd/2V) to
/// this library's (per pd/V, qd/V): each coefficient is halved, which is
/// exact in binary floating point. The centre of pressure is a length and
/// is unchanged.
fn library_node(row: &Spin73ReportRow) -> Spin73Node {
    Spin73Node {
        mach: row.mach,
        spin_damping: 0.5 * row.clp,
        magnus_force: 0.5 * row.cypa,
        magnus_center_of_pressure: row.cpf,
        magnus_moment: row.cnpa.map(|c| 0.5 * c),
        pitch_damping: row.cmq.map(|c| 0.5 * c),
    }
}

/// Coefficients estimated from geometry by [`estimate_coefficients`].
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Spin73Estimate {
    geometry: Spin73Geometry,
    rows: Vec<Spin73ReportRow>,
    nodes: Vec<Spin73Node>,
    warnings: Vec<Spin73Warning>,
}

impl Spin73Estimate {
    /// The geometry the estimate was made for.
    #[must_use]
    pub fn geometry(&self) -> &Spin73Geometry {
        &self.geometry
    }

    /// The estimate at each of the 17 Mach numbers of [`MACH_NUMBERS`], in
    /// increasing order of Mach number, in this library's conventions.
    /// This is the method's result; it defines nothing between these Mach
    /// numbers.
    #[must_use]
    pub fn nodes(&self) -> &[Spin73Node] {
        &self.nodes
    }

    /// The same estimate as the report's program prints it, in the
    /// report's normalisation (twice the library's coefficients), for
    /// comparison with the report's tables.
    #[must_use]
    pub fn report_rows(&self) -> Vec<Spin73ReportRow> {
        self.rows.clone()
    }

    /// Where the geometry lies outside the spans of the report's
    /// comparison cases, if anywhere.
    #[must_use]
    pub fn warnings(&self) -> &[Spin73Warning] {
        &self.warnings
    }

    /// Whether the geometry lies inside the spans of the report's
    /// comparison cases (no [warnings](Self::warnings)). It says nothing
    /// about the accuracy of the estimate.
    #[must_use]
    pub fn within_comparison_ranges(&self) -> bool {
        self.warnings.is_empty()
    }

    /// The closed Mach intervals over which a coefficient is provided:
    /// each is a run of consecutive Mach numbers of the method's grid,
    /// given by its first and last. Empty when the coefficient is not
    /// provided at all for the geometry.
    ///
    /// For example the pitch damping of a boattailed body gives
    /// `[(0.01, 1.05), (3.0, 5.0)]`.
    #[must_use]
    pub fn available_mach_ranges(&self, coefficient: Spin73Coefficient) -> Vec<(f64, f64)> {
        let mut ranges = Vec::new();
        let mut run: Option<(f64, f64)> = None;
        for node in &self.nodes {
            if node.value(coefficient).is_some() {
                run = Some(match run {
                    Some((first, _)) => (first, node.mach),
                    None => (node.mach, node.mach),
                });
            } else if let Some(finished) = run.take() {
                ranges.push(finished);
            }
        }
        if let Some(finished) = run {
            ranges.push(finished);
        }
        ranges
    }

    /// The first and last Mach number of the grid at which a coefficient
    /// is not provided, if any.
    fn withheld_span(&self, coefficient: Spin73Coefficient) -> Option<(f64, f64)> {
        let mut absent = self
            .nodes
            .iter()
            .filter(|node| node.value(coefficient).is_none())
            .map(|node| node.mach);
        let first = absent.next()?;
        Some((first, absent.next_back().unwrap_or(first)))
    }

    fn withheld_error(&self, coefficient: Spin73Coefficient, span: (f64, f64)) -> Error {
        Error::Spin73CoefficientWithheld {
            coefficient: coefficient.name(),
            min: span.0,
            max: span.1,
            reason: coefficient.withheld_reason(),
        }
    }

    /// A coefficient at all 17 Mach numbers as a table, for
    /// [`SpinProperties`].
    ///
    /// The table holds exactly the 17 estimated values and reproduces
    /// them. **Between them it returns this library's interpolation
    /// (`interpolation`), which is not part of SPIN-73**: straight lines,
    /// or a shape-preserving piecewise cubic that adds no extremum. The
    /// spacing is coarse above Mach 2. The table covers Mach 0.01 to 5
    /// and is not extrapolated.
    ///
    /// The table is marked as an estimate of this method
    /// ([`CoefficientOrigin::Estimated`](crate::stability::CoefficientOrigin::Estimated)),
    /// as is the table of [`Self::coefficient_table_between`]; the mark
    /// goes with it into [`SpinProperties`] and into the rows of a
    /// trajectory computed with it.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Spin73CoefficientWithheld`] if the coefficient is
    /// not provided at every Mach number for the geometry (the pitch
    /// damping of a boattailed body, the Magnus moment of a body longer
    /// than 6 calibres); the error gives the first and last Mach number
    /// concerned. [`Self::coefficient_table_between`] builds a table over
    /// an interval that avoids them.
    pub fn coefficient_table(
        &self,
        coefficient: Spin73Coefficient,
        interpolation: Interpolation,
    ) -> Result<CoefficientTable, Error> {
        if let Some(span) = self.withheld_span(coefficient) {
            return Err(self.withheld_error(coefficient, span));
        }
        self.table_of(coefficient, interpolation, |_| true)
    }

    /// A coefficient as a table over the Mach numbers of the grid that
    /// lie in the closed interval from `mach_min` to `mach_max`.
    ///
    /// As [`Self::coefficient_table`], restricted to that interval: the
    /// table covers from the first to the last grid Mach number inside it
    /// and is not extrapolated to the interval's ends.
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] unless both ends are finite,
    ///   `mach_min` is at most `mach_max`, and the interval holds at least
    ///   two of the 17 Mach numbers.
    /// - [`Error::Spin73CoefficientWithheld`] if the coefficient is not
    ///   provided at a Mach number of the grid inside the interval; the
    ///   error gives the first and last Mach number at which it is not
    ///   provided for the geometry.
    pub fn coefficient_table_between(
        &self,
        coefficient: Spin73Coefficient,
        mach_min: f64,
        mach_max: f64,
        interpolation: Interpolation,
    ) -> Result<CoefficientTable, Error> {
        if !mach_min.is_finite() {
            return Err(invalid(
                "lower Mach number",
                mach_min,
                "a finite lower end of the Mach interval",
            ));
        }
        if !(mach_max.is_finite() && mach_max >= mach_min) {
            return Err(invalid(
                "upper Mach number",
                mach_max,
                "a finite upper end of the Mach interval, at least the lower end",
            ));
        }
        let inside = |mach: f64| mach >= mach_min && mach <= mach_max;
        let selected = self.nodes.iter().filter(|node| inside(node.mach));
        if selected.clone().count() < 2 {
            return Err(invalid(
                "upper Mach number",
                mach_max,
                "a Mach interval that holds at least two of the 17 Mach numbers of SPIN-73 (0.01 to 5)",
            ));
        }
        if selected
            .clone()
            .any(|node| node.value(coefficient).is_none())
        {
            let span = self
                .withheld_span(coefficient)
                .unwrap_or((mach_min, mach_max));
            return Err(self.withheld_error(coefficient, span));
        }
        self.table_of(coefficient, interpolation, inside)
    }

    /// The table of the provided values of a coefficient at the grid Mach
    /// numbers that `keep` accepts.
    fn table_of(
        &self,
        coefficient: Spin73Coefficient,
        interpolation: Interpolation,
        keep: impl Fn(f64) -> bool,
    ) -> Result<CoefficientTable, Error> {
        let points: Vec<(f64, f64)> = self
            .nodes
            .iter()
            .filter(|node| keep(node.mach))
            .filter_map(|node| node.value(coefficient).map(|value| (node.mach, value)))
            .collect();
        Ok(
            CoefficientTable::with_interpolation(&points, interpolation)?
                .marked_estimated(EstimationMethod::Spin73),
        )
    }

    /// Sets the named coefficient tables of `spin` from this estimate and
    /// returns it; every other property of `spin` is left as it was.
    ///
    /// Only the tables named in `coefficients` are set (each as
    /// [`Self::coefficient_table`] builds it, over all 17 Mach numbers):
    /// the spin damping, Magnus force, zero-yaw Magnus moment and pitch
    /// damping tables. A table that `spin` already had under one of those
    /// names (a measured one, for example) is replaced, because the caller
    /// named it. Nothing else is ever set: not the overturning moment, the
    /// lift force, the yaw drag, the yaw terms, the pitch damping force or
    /// the yaw-dependent Magnus moment table, and no table of zeros.
    /// Where `spin` has a yaw-dependent Magnus moment table the modified
    /// point-mass and six-degree-of-freedom models use that one.
    ///
    /// The estimate and `spin` must describe the same projectile; nothing
    /// checks it. The values between the 17 Mach numbers are this
    /// library's interpolation, not part of SPIN-73.
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] if `coefficients` is empty.
    /// - [`Error::Spin73CoefficientWithheld`] if a named coefficient is
    ///   not provided at every Mach number for the geometry. Nothing is
    ///   applied in that case.
    pub fn apply_to(
        &self,
        spin: SpinProperties,
        coefficients: &[Spin73Coefficient],
        interpolation: Interpolation,
    ) -> Result<SpinProperties, Error> {
        if coefficients.is_empty() {
            return Err(invalid(
                "coefficients",
                0.0,
                "at least one SPIN-73 coefficient to apply",
            ));
        }
        let mut tables = Vec::with_capacity(coefficients.len());
        for &coefficient in coefficients {
            tables.push((
                coefficient,
                self.coefficient_table(coefficient, interpolation)?,
            ));
        }
        let mut spin = spin;
        for (coefficient, table) in tables {
            spin = match coefficient {
                Spin73Coefficient::SpinDamping => spin.with_spin_damping(table),
                Spin73Coefficient::MagnusForce => spin.with_magnus_force(table),
                Spin73Coefficient::MagnusMoment => spin.with_magnus_moment(table),
                Spin73Coefficient::PitchDamping => spin.with_pitch_damping(table),
            };
        }
        Ok(spin)
    }
}

/// Estimates the spin damping, Magnus force, small-yaw Magnus moment (with
/// its centre of pressure) and pitch damping coefficients of a body at the
/// 17 Mach numbers of [`MACH_NUMBERS`], by the SPIN-73 method (R. H. Whyte,
/// *SPIN-73, An Updated Version of the SPINNER Computer Program*,
/// Picatinny Arsenal Technical Report 4588, November 1973, Appendix C,
/// statements 120, 137–146, 214–223 and 232–239).
///
/// This is an empirical fit, not a physical model, and several of its
/// outputs are not provided for some geometries and Mach numbers; read the
/// [module documentation](self) before using the result. The call cannot
/// fail: the geometry is validated when it is built, and a coefficient
/// that is not provided is `None` in its [`Spin73Node`].
///
/// Method: closed-form polynomials, evaluated exactly as the listing gives
/// them. The rounding error is of the order of 1e-15 relative to the
/// largest term of each sum (larger relative to a result near zero, where
/// terms cancel), negligible beside the probable errors the report states
/// for its fit.
///
/// **Experimental.**
#[must_use]
pub fn estimate_coefficients(geometry: &Spin73Geometry) -> Spin73Estimate {
    let rows: Vec<Spin73ReportRow> = (0..MACH_NUMBERS.len())
        .filter_map(node_constants)
        .map(|constants| report_row(geometry, &constants))
        .collect();
    let nodes = rows.iter().map(library_node).collect();
    Spin73Estimate {
        geometry: *geometry,
        rows,
        nodes,
        warnings: geometry.warnings(),
    }
}

/// A probable error of the SPIN-73 fit at one Mach number, as printed in
/// the report's Table 1 (Picatinny Arsenal TR 4588, printed p. 28).
///
/// "Probable error" is the report's term; it does not define it, and no
/// conversion to a standard deviation is made here. The values are given
/// at the Mach numbers of that table, which are not all Mach numbers of
/// the method's grid, and are not interpolated or spread to other Mach
/// numbers.
/// [`pitch_damping_uncertainty`] and [`magnus_moment_uncertainty`] turn
/// them into uncertainties of a coefficient table under assumptions they
/// state.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Spin73ProbableError {
    /// The Mach number of the table row.
    pub mach: f64,
    /// The probable error of the coefficient, in **the report's
    /// normalisation** (per pd/2V or qd/2V), exactly as printed.
    pub probable_error: f64,
    /// The number of data points of the fit at that Mach number, as
    /// printed.
    pub data_points: u32,
}

impl Spin73ProbableError {
    /// The probable error in this library's normalisation (per pd/V or
    /// qd/V): half the printed value, to set beside the values of a
    /// [`Spin73Node`].
    #[must_use]
    pub fn in_library_convention(&self) -> f64 {
        0.5 * self.probable_error
    }
}

/// The report's probable errors of the damping moment coefficient `CMQ`
/// (Table 1, printed p. 28), in the report's normalisation. The table
/// gives a value at these four Mach numbers only.
///
/// **Experimental.**
pub const PITCH_DAMPING_PROBABLE_ERRORS: [Spin73ProbableError; 4] = [
    Spin73ProbableError {
        mach: 0.8,
        probable_error: 3.0,
        data_points: 78,
    },
    Spin73ProbableError {
        mach: 1.05,
        probable_error: 3.0,
        data_points: 78,
    },
    Spin73ProbableError {
        mach: 1.5,
        probable_error: 3.0,
        data_points: 63,
    },
    Spin73ProbableError {
        mach: 2.0,
        probable_error: 3.0,
        data_points: 63,
    },
];

/// The report's probable errors of the Magnus moment coefficient `CNPA`
/// (Table 1, printed p. 28), in the report's normalisation. The table
/// gives a value at these seven Mach numbers only, none above Mach 2.5.
///
/// **Experimental.**
pub const MAGNUS_MOMENT_PROBABLE_ERRORS: [Spin73ProbableError; 7] = [
    Spin73ProbableError {
        mach: 0.8,
        probable_error: 0.18,
        data_points: 72,
    },
    Spin73ProbableError {
        mach: 0.95,
        probable_error: 0.16,
        data_points: 72,
    },
    Spin73ProbableError {
        mach: 1.1,
        probable_error: 0.16,
        data_points: 72,
    },
    Spin73ProbableError {
        mach: 1.2,
        probable_error: 0.12,
        data_points: 59,
    },
    Spin73ProbableError {
        mach: 1.5,
        probable_error: 0.12,
        data_points: 59,
    },
    Spin73ProbableError {
        mach: 2.0,
        probable_error: 0.12,
        data_points: 59,
    },
    Spin73ProbableError {
        mach: 2.5,
        probable_error: 0.12,
        data_points: 59,
    },
];

/// The report's probable errors of a coefficient as an uncertainty of its
/// table: absolute, with a normal deviate, with knots at the Mach numbers
/// of the report's Table 1.
fn probable_error_uncertainty(
    errors: &[Spin73ProbableError],
    across_mach: MachCorrelation,
) -> Result<CoefficientUncertainty, Error> {
    let knots = errors
        .iter()
        .map(|e| {
            Ok((
                e.mach,
                standard_deviation_from_probable_error(e.in_library_convention())?,
            ))
        })
        .collect::<Result<Vec<(f64, f64)>, Error>>()?;
    Ok(CoefficientUncertainty::absolute_profile(
        MachProfile::knots(&knots),
        across_mach,
    ))
}

/// The report's probable errors of the damping moment coefficient
/// ([`PITCH_DAMPING_PROBABLE_ERRORS`]) as an uncertainty of a pitch
/// damping coefficient table, for
/// [`CoefficientUncertainties`](crate::uncertainty::CoefficientUncertainties).
///
/// **What is the report's and what is this library's.** The report prints
/// a "probable error" of its fit at four Mach numbers (0.8, 1.05, 1.5 and
/// 2.0) and does not define the term. Everything else here is an
/// assumption of this library:
///
/// - that the probable error is the deviation exceeded with probability
///   one half, and that the error is **normal**, so that its standard
///   deviation is the probable error divided by 0.6745
///   ([`standard_deviation_from_probable_error`]); the report states no
///   distribution;
/// - that the figure, a statistic of the report's fit to its data (63 to
///   78 data points at these Mach numbers, by its Table 1, p. 28),
///   applies to the projectile at hand. The report does not state the
///   calibres of the data behind the fit; its sample cases are thirteen
///   projectiles of 20 mm to 175 mm (the titles of its Tables 2 to 15).
///   Nothing in the report makes the figure the error for a small-arms
///   bullet;
/// - the **linear interpolation** between the report's Mach numbers;
/// - the **correlation across Mach number**, which is a required argument
///   because the report says nothing about how the residuals of one
///   projectile at different Mach numbers are related.
///   [`MachCorrelation::Full`] takes the estimate to be too high or too low
///   for this body at every Mach number together;
///   [`MachCorrelation::Independent`] gives each of the report's Mach
///   numbers its own error. The two differ in the resulting spread by a
///   factor of up to about √n for n knots that matter to the flight.
///
/// The uncertainty is absolute, in this library's normalisation of the
/// coefficient (per qd/V: half the printed value, 1.5, hence a standard
/// deviation of about 2.22 at every knot).
///
/// It is defined from Mach 0.8 to 2.0 only and is never extrapolated: an
/// analysis refuses it for a table with a node outside that range. Restrict
/// the table to it ([`Spin73Estimate::coefficient_table_between`]) or add
/// knots with figures of your own
/// ([`CoefficientUncertainty::with_knot`]).
///
/// The report states no probable error for the spin damping or the Magnus
/// force coefficient, so there is no such function for them.
///
/// # Errors
///
/// None in practice; any error of
/// [`standard_deviation_from_probable_error`] is passed on.
///
/// **Experimental.**
pub fn pitch_damping_uncertainty(
    across_mach: MachCorrelation,
) -> Result<CoefficientUncertainty, Error> {
    probable_error_uncertainty(&PITCH_DAMPING_PROBABLE_ERRORS, across_mach)
}

/// The report's probable errors of the Magnus moment coefficient
/// ([`MAGNUS_MOMENT_PROBABLE_ERRORS`]) as an uncertainty of a Magnus
/// moment coefficient table.
///
/// As [`pitch_damping_uncertainty`], with the same assumptions of this
/// library (the reading of "probable error", normality, the applicability
/// of a statistic of the report's fit to 59 to 72 data points to the
/// projectile at hand, linear interpolation between the report's Mach numbers, and
/// the correlation across Mach number as a required argument). The knots
/// are at Mach 0.8, 0.95, 1.1, 1.2, 1.5, 2.0 and 2.5, with standard
/// deviations from about 0.133 down to 0.089 in this library's
/// normalisation (per pd/V), which is as large as typical values of the
/// coefficient. It is defined from Mach 0.8 to 2.5 only.
///
/// # Errors
///
/// None in practice; any error of
/// [`standard_deviation_from_probable_error`] is passed on.
///
/// **Experimental.**
pub fn magnus_moment_uncertainty(
    across_mach: MachCorrelation,
) -> Result<CoefficientUncertainty, Error> {
    probable_error_uncertainty(&MAGNUS_MOMENT_PROBABLE_ERRORS, across_mach)
}
