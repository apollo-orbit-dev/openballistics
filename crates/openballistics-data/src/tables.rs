// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The printed tables of the reports, one module per report, and the row
//! types they are written in.
//!
//! A printed number is kept as the integer formed by its digits and the
//! number of digits printed after the decimal point, so that `.3290` is
//! `(3290, 4)` and `-5.81` is `(-581, 2)`. Nothing is rounded or converted
//! here.

pub(crate) mod brl_mr_3476;
pub(crate) mod brl_mr_3733;
pub(crate) mod brl_mr_3810;

/// A printed number: `(digits, decimals)`, the value being
/// digits / 10^decimals.
pub(crate) type Number = (i32, u8);

/// One cell of a printed table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Raw {
    /// A printed number, `(digits, decimals)`.
    P(i32, u8),
    /// Printed as dashes: the report gives no value.
    N,
    /// Printed, but not legible with certainty in the available copy of
    /// the report.
    I,
}

/// A row of a table of physical characteristics: reference diameter (mm),
/// weight (g), centre of gravity (calibres from the base), axial and
/// transverse moments of inertia (g·cm²).
pub(crate) struct PhysicalRow {
    /// The projectile, as the table names it.
    pub(crate) name: &'static str,
    /// The five printed values, in the order above.
    pub(crate) cells: [Number; 5],
}

/// A row of a table of aerodynamic coefficients.
pub(crate) struct AeroRow {
    /// The round number as printed, with any footnote mark or split
    /// reduction suffix.
    pub(crate) label: &'static str,
    /// Mach number.
    pub(crate) mach: Number,
    /// Total angle of attack α_t, degrees.
    pub(crate) total_yaw: Number,
    /// C_D, C_Mα, C_Lα, C_Mpα, C_Mq + C_Mα̇ and CP_N (calibres from the
    /// base).
    pub(crate) cells: [Raw; 6],
}

/// A row of a table of flight motion parameters, with `N` cells after the
/// Mach number: S_g, S_d, λ_F × 10³, λ_S × 10³ (per calibre), K_F, K_S,
/// φ′_F, φ′_S (radians per calibre) and, where the table has the column,
/// the spin p d/V (radians per calibre).
pub(crate) struct MotionRow<const N: usize> {
    /// The round number as printed.
    pub(crate) label: &'static str,
    /// Mach number.
    pub(crate) mach: Number,
    /// The cells in the order above.
    pub(crate) cells: [Raw; N],
}

/// A row of the table of tracer-on drag measurements.
pub(crate) struct TracerRow {
    /// The round number as printed, with any split reduction suffix.
    pub(crate) label: &'static str,
    /// Mach number.
    pub(crate) mach: Number,
    /// Total angle of attack α_t in degrees, or `None` where the table
    /// prints its mark for a very small yaw.
    pub(crate) total_yaw: Option<Number>,
    /// The range value of the drag coefficient, C_D(R).
    pub(crate) range_drag: Number,
    /// The zero-yaw drag coefficient, C_D0.
    pub(crate) zero_yaw_drag: Number,
}

/// The dimensions of a dimensioned sketch of a report, in calibres.
pub(crate) struct SketchRow {
    /// The projectile, as the table of physical characteristics names it,
    /// or the empty string for a sketch that the report gives for all of
    /// its projectiles. Read by the tests of the crate, which check that
    /// each projectile is given its own sketch.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) name: &'static str,
    /// The number of the figure.
    pub(crate) figure: u8,
    /// The printed page of the figure.
    pub(crate) page: u8,
    /// The total length, base to tip.
    pub(crate) total_length: Number,
    /// The length of the nose, from the tip.
    pub(crate) nose_length: Number,
    /// The radius of the ogive.
    pub(crate) ogive_radius: Number,
    /// The diameter of the meplat, where the sketch gives one.
    pub(crate) meplat_diameter: Option<Number>,
    /// The length of the boattail.
    pub(crate) boattail_length: Number,
    /// The angle of the boattail in degrees and minutes of arc, where the
    /// sketch gives one.
    pub(crate) boattail_angle: Option<(u8, u8)>,
}

/// A remark on a table, a round or one cell.
pub(crate) struct RawNote {
    /// The projectile as its table of physical characteristics names it,
    /// or the empty string for a remark on the whole report.
    pub(crate) projectile: &'static str,
    /// The number of the table.
    pub(crate) table: u8,
    /// The round label as printed in that table, or the empty string.
    pub(crate) round: &'static str,
    /// The remark.
    pub(crate) text: &'static str,
}
