// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Printed numbers, table cells and the rounds of the spark-range tables.

use alloc::vec::Vec;

use openballistics::units::Angle;

use crate::ReferenceProjectile;
use crate::tables::{AeroRow, MotionRow, Number, Raw, RawNote, TracerRow};

/// 10^n as an `f64`. Exact for n ≤ 22 (every power of ten up to 10²² is a
/// binary floating-point number); the tables need n ≤ 11.
pub(crate) fn power_of_ten(n: u32) -> f64 {
    let mut power = 1.0;
    for _ in 0..n {
        power *= 10.0;
    }
    power
}

/// A number as a report prints it: its digits and the number of digits
/// after the decimal point.
///
/// The value is the integer formed by the printed digits divided by the
/// matching power of ten, both exact in binary floating point, so
/// [`value`](Self::value) is the `f64` nearest the printed decimal number.
/// Two printed numbers are equal when their digits and their number of
/// decimals are equal: `2.50` and `2.5` are different printed numbers of
/// the same value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Printed {
    digits: i32,
    decimals: u8,
}

impl Printed {
    pub(crate) const fn new(number: Number) -> Self {
        Self {
            digits: number.0,
            decimals: number.1,
        }
    }

    /// The same digits read with `extra` more decimals: the printed value
    /// divided by 10^extra, for a column printed with a factor in its
    /// heading.
    pub(crate) const fn shifted(self, extra: u8) -> Self {
        Self {
            digits: self.digits,
            decimals: self.decimals.saturating_add(extra),
        }
    }

    /// The printed value divided by 10^extra, correctly rounded (one
    /// division of two exact numbers).
    pub(crate) fn scaled(self, extra: u8) -> f64 {
        f64::from(self.digits) / power_of_ten(u32::from(self.decimals) + u32::from(extra))
    }

    pub(crate) const fn number(self) -> Number {
        (self.digits, self.decimals)
    }

    /// The value, in the unit of the accessor that returned it.
    #[must_use]
    pub fn value(&self) -> f64 {
        self.scaled(0)
    }

    /// The number of digits after the decimal point.
    #[must_use]
    pub fn decimals(&self) -> u8 {
        self.decimals
    }

    /// Half a unit of the last printed place, the largest rounding error
    /// of a correctly rounded printed number: 0.005 for a number printed
    /// to two decimals.
    #[must_use]
    pub fn resolution(&self) -> f64 {
        5.0 / power_of_ten(u32::from(self.decimals) + 1)
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for Printed {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("Printed", 2)?;
        state.serialize_field("value", &self.value())?;
        state.serialize_field("decimals", &self.decimals)?;
        state.end()
    }
}

/// One cell of a printed table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[non_exhaustive]
pub enum Cell {
    /// The report prints a number.
    Printed(Printed),
    /// The report prints dashes: the quantity could not be determined for
    /// this round. Also the state of a column that a report does not have
    /// (the spin, in BRL-MR-3476).
    NotGiven,
    /// The report prints a number of which at least one digit cannot be
    /// read with certainty in the available scanned copy. No derived
    /// quantity uses such a cell; the note on the round says what can be
    /// read.
    Illegible,
}

impl Cell {
    pub(crate) const fn from_raw(raw: Raw) -> Self {
        match raw {
            Raw::P(digits, decimals) => Self::Printed(Printed::new((digits, decimals))),
            Raw::N => Self::NotGiven,
            Raw::I => Self::Illegible,
        }
    }

    /// The printed number, if there is one.
    #[must_use]
    pub fn printed(&self) -> Option<Printed> {
        match self {
            Self::Printed(printed) => Some(*printed),
            Self::NotGiven | Self::Illegible => None,
        }
    }

    /// The value of the printed number, if there is one.
    #[must_use]
    pub fn value(&self) -> Option<f64> {
        self.printed().map(|printed| printed.value())
    }

    /// The cell with its digits read with `extra` more decimals.
    const fn shifted(self, extra: u8) -> Self {
        match self {
            Self::Printed(printed) => Self::Printed(printed.shifted(extra)),
            Self::NotGiven => Self::NotGiven,
            Self::Illegible => Self::Illegible,
        }
    }
}

/// A remark on a printed table, on one of its rounds or on one cell: a
/// digit that is damaged in the scanned report and how it was read, a
/// cell given as illegible, or an oddity of the printed table that is
/// kept as printed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Note {
    table: u8,
    round: Option<&'static str>,
    text: &'static str,
}

impl Note {
    pub(crate) fn from_raw(raw: &RawNote) -> Self {
        Self {
            table: raw.table,
            round: if raw.round.is_empty() {
                None
            } else {
                Some(raw.round)
            },
            text: raw.text,
        }
    }

    /// The number of the table of the report that the remark is about.
    #[must_use]
    pub fn table(&self) -> u8 {
        self.table
    }

    /// The round the remark is about, as that table prints its number, or
    /// `None` for a remark on the whole table.
    #[must_use]
    pub fn round(&self) -> Option<&'static str> {
        self.round
    }

    /// The remark.
    #[must_use]
    pub fn text(&self) -> &'static str {
        self.text
    }
}

/// The cells of a row of flight motion parameters as nine cells: a table
/// without a spin column (eight cells) gets a ninth that is not given.
const fn widened<const S: usize>(cells: &[Raw; S]) -> [Raw; 9] {
    let mut all = [Raw::N; 9];
    let mut slots: &mut [Raw] = &mut all;
    let mut cells: &[Raw] = cells;
    while let Some((cell, cells_rest)) = cells.split_first() {
        cells = cells_rest;
        let current = slots;
        slots = match current.split_first_mut() {
            Some((slot, rest)) => {
                *slot = *cell;
                rest
            }
            None => &mut [],
        };
    }
    all
}

/// One round (one flight) of a spark-range firing: the row of the report's
/// table of aerodynamic coefficients joined to the row of its table of
/// flight motion parameters, exactly as printed.
///
/// The two rows are joined by their printed order; the Mach numbers of
/// the two tables agree in every row (checked when the crate is compiled).
///
/// # What the values are
///
/// Each coefficient is the *range value* of one flight: the constant
/// coefficient of the linearized equations of motion that best fits the
/// measured motion of that flight, at that flight's yaw level. It is not a
/// zero-yaw value, and two rounds at the same Mach number differ by the
/// scatter of the measurement and by any dependence on yaw. The symbols
/// and sign conventions are those of the reports' lists of symbols, which
/// are also those of R. L. McCoy, *Modern Exterior Ballistics*, and of the
/// `openballistics` library: reference area π d²/4, reference length the
/// diameter d, δ = sin α_t, C_Mα positive when it increases the angle of
/// attack, a negative C_Mq + C_Mα̇ damping the yaw, a negative damping rate
/// λ damping its mode.
///
/// The frequencies φ′, damping rates λ and the spin p d/V are per calibre
/// of travel. K_F and K_S, the magnitudes of the fast and slow yaw modes,
/// are printed without a unit; they are dimensionless and of the size of
/// the sine of the yaw (compare √(K_F² + K_S²) with the printed α_t).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Round {
    projectile: ReferenceProjectile,
    label: &'static str,
    motion_label: &'static str,
    mach: Printed,
    total_yaw: Printed,
    aero: [Raw; 6],
    motion: [Raw; 9],
}

impl Round {
    /// A value used only to fill an array before every element is
    /// written.
    const EMPTY: Self = Self {
        projectile: ReferenceProjectile::M118Match,
        label: "",
        motion_label: "",
        mach: Printed::new((0, 0)),
        total_yaw: Printed::new((0, 0)),
        aero: [Raw::N; 6],
        motion: [Raw::N; 9],
    };

    /// Joins `N` rows of a table of aerodynamic coefficients, from row
    /// `start`, to the same rows of the table of flight motion parameters.
    /// `S` is 9 for a motion table with a spin column and 8 for one
    /// without, whose rounds get a spin cell that is not given.
    ///
    /// Evaluated when the crate is compiled, in the initializers of
    /// statics only: a row count that does not fit the tables, or a Mach
    /// number that differs between the two tables, fails an assertion
    /// there and is a compile error, not a failure at run time.
    ///
    /// The three `assert!`s below are therefore compile-time checks of the
    /// embedded tables. Every call of this function is the initializer of
    /// a `static` (the ten tables of rounds in the module of the
    /// projectiles); it is private to the crate and no function that runs
    /// at run time calls it, so none of them can panic in a caller's
    /// program.
    pub(crate) const fn join<const N: usize, const T: usize, const S: usize>(
        projectile: ReferenceProjectile,
        aero: &'static [AeroRow; T],
        motion: &'static [MotionRow<S>; T],
        start: usize,
    ) -> [Self; N] {
        assert!(S == 8 || S == 9);
        let mut rounds = [Self::EMPTY; N];
        let mut slots: &mut [Self] = &mut rounds;
        let mut aero: &[AeroRow] = aero;
        let mut motion: &[MotionRow<S>] = motion;
        let mut row = 0;
        let mut written = 0;
        while let (Some((a, aero_rest)), Some((m, motion_rest))) =
            (aero.split_first(), motion.split_first())
        {
            aero = aero_rest;
            motion = motion_rest;
            if row >= start {
                let current = slots;
                slots = match current.split_first_mut() {
                    Some((slot, rest)) => {
                        assert!(a.mach.0 == m.mach.0 && a.mach.1 == m.mach.1);
                        *slot = Self {
                            projectile,
                            label: a.label,
                            motion_label: m.label,
                            mach: Printed::new(a.mach),
                            total_yaw: Printed::new(a.total_yaw),
                            aero: a.cells,
                            motion: widened(&m.cells),
                        };
                        written += 1;
                        rest
                    }
                    None => &mut [],
                };
            }
            row += 1;
        }
        assert!(written == N);
        rounds
    }

    /// The projectile that was fired.
    #[must_use]
    pub fn projectile(&self) -> ReferenceProjectile {
        self.projectile
    }

    /// The round number as the table of aerodynamic coefficients prints
    /// it, with the suffix of a split reduction where there is one, for
    /// example `13903` or `16245(a)`. (A split reduction is one flight
    /// reduced in two parts, each printed as its own row with its own Mach
    /// number.) The star that BRL-MR-3476 puts before three round numbers
    /// is a footnote mark and is reported by
    /// [`earlier_firing`](Self::earlier_firing) instead.
    #[must_use]
    pub fn label(&self) -> &'static str {
        self.label.strip_prefix('*').unwrap_or(self.label)
    }

    /// The round number without any suffix. The parts of a split reduction
    /// share it, and BRL-MR-3476 prints 16238 for one SS-109 round and one
    /// M855 round (see the notes of the M855 round).
    #[must_use]
    pub fn number(&self) -> u32 {
        let mut number: u32 = 0;
        for digit in self
            .label()
            .chars()
            .map_while(|character| character.to_digit(10))
        {
            number = number.saturating_mul(10).saturating_add(digit);
        }
        number
    }

    /// Whether the report marks the round with a star: in BRL-MR-3476,
    /// three SS-109 rounds that its footnote describes as previously
    /// fired from another barrel of 7 inch twist. `false` for every other
    /// round.
    #[must_use]
    pub fn earlier_firing(&self) -> bool {
        self.label.starts_with('*')
    }

    /// The remarks on this round: damaged digits and how they were read,
    /// illegible cells, printed oddities. Empty for most rounds.
    #[must_use]
    pub fn notes(&self) -> Vec<Note> {
        self.projectile
            .raw_notes()
            .filter(|note| {
                !note.round.is_empty()
                    && (note.round == self.label || note.round == self.motion_label)
            })
            .map(Note::from_raw)
            .collect()
    }

    /// The Mach number of the flight.
    #[must_use]
    pub fn mach(&self) -> f64 {
        self.mach.value()
    }

    /// The Mach number as printed.
    #[must_use]
    pub fn printed_mach(&self) -> Printed {
        self.mach
    }

    /// The total angle of attack α_t of the flight, the yaw level at which
    /// the range values were measured.
    #[must_use]
    pub fn total_yaw(&self) -> Angle {
        Angle::from_degrees(self.total_yaw.value())
    }

    /// The total angle of attack α_t as printed, in degrees.
    #[must_use]
    pub fn printed_total_yaw(&self) -> Printed {
        self.total_yaw
    }

    fn aero(&self) -> [Cell; 6] {
        self.aero.map(Cell::from_raw)
    }

    fn motion(&self) -> [Cell; 9] {
        self.motion.map(Cell::from_raw)
    }

    /// The drag coefficient C_D of the flight (dimensionless): the value
    /// at the round's yaw, which contains the drag due to yaw. It is not
    /// the zero-yaw drag coefficient.
    #[must_use]
    pub fn drag(&self) -> Cell {
        let [cell, ..] = self.aero();
        cell
    }

    /// The range value of the overturning moment coefficient C_Mα
    /// (dimensionless, positive when destabilizing), about the centre of
    /// gravity of the projectile's physical characteristics.
    #[must_use]
    pub fn overturning_moment(&self) -> Cell {
        let [_, cell, ..] = self.aero();
        cell
    }

    /// The range value of the lift force coefficient C_Lα (dimensionless).
    #[must_use]
    pub fn lift_force(&self) -> Cell {
        let [_, _, cell, ..] = self.aero();
        cell
    }

    /// The range value of the Magnus moment coefficient C_Mpα
    /// (dimensionless). Strongly dependent on yaw at small yaw; see the
    /// reports before using it.
    #[must_use]
    pub fn magnus_moment(&self) -> Cell {
        let [_, _, _, cell, ..] = self.aero();
        cell
    }

    /// The range value of the pitch damping moment coefficient sum
    /// C_Mq + C_Mα̇ (dimensionless, negative when it damps the yaw).
    #[must_use]
    pub fn pitch_damping(&self) -> Cell {
        let [_, _, _, _, cell, _] = self.aero();
        cell
    }

    /// The centre of pressure of the normal force, CP_N, in calibres from
    /// the base.
    #[must_use]
    pub fn normal_force_center_of_pressure(&self) -> Cell {
        let [.., cell] = self.aero();
        cell
    }

    /// The gyroscopic stability factor S_g of the flight (dimensionless),
    /// at the spin and air density of that flight in the range.
    #[must_use]
    pub fn gyroscopic_stability(&self) -> Cell {
        let [cell, ..] = self.motion();
        cell
    }

    /// The dynamic stability factor S_d of the flight (dimensionless).
    #[must_use]
    pub fn dynamic_stability(&self) -> Cell {
        let [_, cell, ..] = self.motion();
        cell
    }

    /// The damping rate λ_F of the fast mode, per calibre of travel
    /// (negative when the mode damps). The reports print λ_F × 10³; the
    /// cell holds the printed digits with three more decimals.
    #[must_use]
    pub fn fast_damping_rate(&self) -> Cell {
        let [_, _, cell, ..] = self.motion();
        cell.shifted(3)
    }

    /// The damping rate λ_S of the slow mode, per calibre of travel
    /// (negative when the mode damps). The reports print λ_S × 10³; the
    /// cell holds the printed digits with three more decimals.
    #[must_use]
    pub fn slow_damping_rate(&self) -> Cell {
        let [_, _, _, cell, ..] = self.motion();
        cell.shifted(3)
    }

    /// The magnitude K_F of the fast yaw mode (dimensionless).
    #[must_use]
    pub fn fast_yaw_amplitude(&self) -> Cell {
        let [_, _, _, _, cell, ..] = self.motion();
        cell
    }

    /// The magnitude K_S of the slow yaw mode (dimensionless).
    #[must_use]
    pub fn slow_yaw_amplitude(&self) -> Cell {
        let [_, _, _, _, _, cell, ..] = self.motion();
        cell
    }

    /// The frequency φ′_F of the fast mode, in radians per calibre of
    /// travel.
    #[must_use]
    pub fn fast_frequency(&self) -> Cell {
        let [.., cell, _, _] = self.motion();
        cell
    }

    /// The frequency φ′_S of the slow mode, in radians per calibre of
    /// travel.
    #[must_use]
    pub fn slow_frequency(&self) -> Cell {
        let [.., cell, _] = self.motion();
        cell
    }

    /// The spin p d/V, in radians per calibre of travel. Not given for the
    /// rounds of BRL-MR-3476, whose tables have no spin column.
    #[must_use]
    pub fn spin(&self) -> Cell {
        let [.., cell] = self.motion();
        cell
    }

    /// The mean squared yaw of the flight, δ̃² = K_F² + K_S²
    /// (dimensionless): the "effective squared yaw parameter" of the lists
    /// of symbols of the three reports (BRL-MR-3476 p. 59, BRL-MR-3733
    /// p. 64, BRL-MR-3810 p. 68).
    ///
    /// `None` unless K_F and K_S are both printed.
    #[must_use]
    pub fn mean_squared_yaw(&self) -> Option<f64> {
        let fast = self.fast_yaw_amplitude().value()?;
        let slow = self.slow_yaw_amplitude().value()?;
        Some(fast * fast + slow * slow)
    }

    /// The effective squared yaw of the flight for the overturning moment,
    ///
    /// δ_e² = K_F² + K_S² + (φ′_F K_F² − φ′_S K_S²)/(φ′_F − φ′_S)
    ///
    /// (dimensionless): BRL-MR-3733 Eq. (7), p. 5, and BRL-MR-3810
    /// Eq. (8), p. 5, which is R. L. McCoy, *Modern Exterior Ballistics*,
    /// Ch. 13, (13.16). BRL-MR-3476 does not print this definition; the
    /// same expression is evaluated for its rounds.
    ///
    /// `None` unless K_F, K_S, φ′_F and φ′_S are all printed and legible,
    /// and φ′_F differs from φ′_S.
    #[must_use]
    pub fn effective_squared_yaw(&self) -> Option<f64> {
        let fast = self.fast_yaw_amplitude().value()?;
        let slow = self.slow_yaw_amplitude().value()?;
        let fast_frequency = self.fast_frequency().value()?;
        let slow_frequency = self.slow_frequency().value()?;
        let difference = fast_frequency - slow_frequency;
        if difference == 0.0 {
            return None;
        }
        let fast_squared = fast * fast;
        let slow_squared = slow * slow;
        Some(
            fast_squared
                + slow_squared
                + (fast_frequency * fast_squared - slow_frequency * slow_squared) / difference,
        )
    }

    /// The overturning moment coefficient reduced to zero yaw, for the
    /// rounds of BRL-MR-3733 (the 7.62 mm match bullets):
    ///
    /// C_Mα0 = C_Mα − C_2 δ_e²,
    ///
    /// with C_Mα the printed range value, δ_e² the
    /// [effective squared yaw](Self::effective_squared_yaw) and C_2 the
    /// cubic coefficient that the report prints for the projectile and for
    /// Mach numbers above or below 1
    /// ([`ReferenceProjectile::overturning_moment_cubic_coefficient`]).
    ///
    /// This inverts BRL-MR-3733 Eq. (2), p. 3, C_Mα = C_Mα0 + C_2 δ² + …,
    /// the form the report used "to correct the range values of C_Mα to
    /// zero-yaw conditions". The report does not print which squared yaw
    /// it paired with the range value of C_Mα (it speaks of "the
    /// appropriate squared-yaw parameters" of C. H. Murphy, BRL Report
    /// 974). The identification with δ_e² follows McCoy, *Modern Exterior
    /// Ballistics*, Ch. 13, (13.16)–(13.17): for a cubic overturning
    /// moment the range value is C_Mα(R) = C_Mα0 + C_Mα2 δ_e², with exactly
    /// the δ_e² of the report's Eq. (7).
    ///
    /// Every round is reduced, whatever its yaw (the largest δ_e² of the
    /// report's rounds is 0.145). The error of the result is that of the
    /// printed C_Mα (half a unit of its second decimal), of the fitted C_2
    /// (printed to one decimal, its uncertainty not stated) and of the
    /// cubic form itself.
    ///
    /// `None` for the rounds of the other reports, which print no C_2, and
    /// where C_Mα or an input of δ_e² is not printed. It would also be
    /// `None` at a Mach number of exactly 1, for which the report gives no
    /// C_2; no round of the report has that Mach number, and none has
    /// equal frequencies. A round without this value does not enter the
    /// C_Mα nodes of its projectile.
    #[must_use]
    pub fn zero_yaw_overturning_moment(&self) -> Option<f64> {
        let cubic = self.projectile.overturning_moment_cubic_coefficient()?;
        let range_value = self.overturning_moment().value()?;
        let effective_squared_yaw = self.effective_squared_yaw()?;
        let mach = self.mach();
        let coefficient = if mach > 1.0 {
            cubic.supersonic()
        } else if mach < 1.0 {
            cubic.subsonic()
        } else {
            return None;
        };
        Some(range_value - coefficient * effective_squared_yaw)
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for Round {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(serde::Serialize)]
        struct View {
            label: &'static str,
            number: u32,
            earlier_firing: bool,
            mach: Printed,
            total_yaw_degrees: Printed,
            drag: Cell,
            overturning_moment: Cell,
            lift_force: Cell,
            magnus_moment: Cell,
            pitch_damping: Cell,
            normal_force_center_of_pressure: Cell,
            gyroscopic_stability: Cell,
            dynamic_stability: Cell,
            fast_damping_rate: Cell,
            slow_damping_rate: Cell,
            fast_yaw_amplitude: Cell,
            slow_yaw_amplitude: Cell,
            fast_frequency: Cell,
            slow_frequency: Cell,
            spin: Cell,
            mean_squared_yaw: Option<f64>,
            effective_squared_yaw: Option<f64>,
            zero_yaw_overturning_moment: Option<f64>,
            notes: Vec<Note>,
        }
        View {
            label: self.label(),
            number: self.number(),
            earlier_firing: self.earlier_firing(),
            mach: self.mach,
            total_yaw_degrees: self.total_yaw,
            drag: self.drag(),
            overturning_moment: self.overturning_moment(),
            lift_force: self.lift_force(),
            magnus_moment: self.magnus_moment(),
            pitch_damping: self.pitch_damping(),
            normal_force_center_of_pressure: self.normal_force_center_of_pressure(),
            gyroscopic_stability: self.gyroscopic_stability(),
            dynamic_stability: self.dynamic_stability(),
            fast_damping_rate: self.fast_damping_rate(),
            slow_damping_rate: self.slow_damping_rate(),
            fast_yaw_amplitude: self.fast_yaw_amplitude(),
            slow_yaw_amplitude: self.slow_yaw_amplitude(),
            fast_frequency: self.fast_frequency(),
            slow_frequency: self.slow_frequency(),
            spin: self.spin(),
            mean_squared_yaw: self.mean_squared_yaw(),
            effective_squared_yaw: self.effective_squared_yaw(),
            zero_yaw_overturning_moment: self.zero_yaw_overturning_moment(),
            notes: self.notes(),
        }
        .serialize(serializer)
    }
}

/// One round of the tracer-on drag measurements of the caliber .50 APIT,
/// M20 projectile (BRL-MR-3810, Table 8, p. 62): firings with a burning
/// tracer, from which the report obtained drag only.
///
/// The table prints both the range value C_D(R) and the zero-yaw value
/// C_D0 of the drag coefficient; C_D0 is the report's own reduction, with
/// the yaw drag coefficient of its Figure 22, and is printed to three
/// decimals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TracerDragRound {
    label: &'static str,
    mach: Printed,
    total_yaw: Option<Printed>,
    range_drag: Printed,
    zero_yaw_drag: Printed,
}

impl TracerDragRound {
    /// A value used only to fill an array before every element is
    /// written.
    const EMPTY: Self = Self {
        label: "",
        mach: Printed::new((0, 0)),
        total_yaw: None,
        range_drag: Printed::new((0, 0)),
        zero_yaw_drag: Printed::new((0, 0)),
    };

    /// The rounds of a printed table. Evaluated when the crate is
    /// compiled, in the initializer of a static.
    pub(crate) const fn from_table<const N: usize>(rows: &'static [TracerRow; N]) -> [Self; N] {
        let mut rounds = [Self::EMPTY; N];
        let mut slots: &mut [Self] = &mut rounds;
        let mut rows: &[TracerRow] = rows;
        while let Some((row, rows_rest)) = rows.split_first() {
            rows = rows_rest;
            let current = slots;
            slots = match current.split_first_mut() {
                Some((slot, rest)) => {
                    *slot = Self {
                        label: row.label,
                        mach: Printed::new(row.mach),
                        total_yaw: match row.total_yaw {
                            Some(number) => Some(Printed::new(number)),
                            None => None,
                        },
                        range_drag: Printed::new(row.range_drag),
                        zero_yaw_drag: Printed::new(row.zero_yaw_drag),
                    };
                    rest
                }
                None => &mut [],
            };
        }
        rounds
    }

    /// The round number as printed, with the suffix of a split reduction
    /// where there is one, for example `30475(a)`.
    #[must_use]
    pub fn label(&self) -> &'static str {
        self.label
    }

    /// The Mach number of the flight.
    #[must_use]
    pub fn mach(&self) -> f64 {
        self.mach.value()
    }

    /// The Mach number as printed.
    #[must_use]
    pub fn printed_mach(&self) -> Printed {
        self.mach
    }

    /// The total angle of attack α_t, or `None` where the table prints a
    /// star in its place: "very small yaw", below 0.5 degree (the
    /// footnote of the table).
    #[must_use]
    pub fn total_yaw(&self) -> Option<Angle> {
        self.total_yaw
            .map(|printed| Angle::from_degrees(printed.value()))
    }

    /// The total angle of attack α_t as printed, in degrees, or `None`
    /// where the table prints its mark for a very small yaw.
    #[must_use]
    pub fn printed_total_yaw(&self) -> Option<Printed> {
        self.total_yaw
    }

    /// The range value C_D(R) of the drag coefficient: the value at the
    /// round's yaw (dimensionless).
    #[must_use]
    pub fn range_drag(&self) -> Printed {
        self.range_drag
    }

    /// The zero-yaw drag coefficient C_D0 as the report prints it
    /// (dimensionless, three decimals), with the tracer burning.
    #[must_use]
    pub fn zero_yaw_drag(&self) -> Printed {
        self.zero_yaw_drag
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for TracerDragRound {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("TracerDragRound", 5)?;
        state.serialize_field("label", self.label)?;
        state.serialize_field("mach", &self.mach)?;
        state.serialize_field("total_yaw_degrees", &self.total_yaw)?;
        state.serialize_field("range_drag", &self.range_drag)?;
        state.serialize_field("zero_yaw_drag", &self.zero_yaw_drag)?;
        state.end()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A round that no report prints, for the branches that the printed
    /// tables do not reach: C_Mα 2.50 at the given Mach number, K_F and
    /// K_S 0.100 and 0.050, and the given frequencies.
    fn constructed(mach: Number, fast_frequency: Number, slow_frequency: Number) -> Round {
        Round {
            projectile: ReferenceProjectile::M118Match,
            label: "constructed",
            motion_label: "constructed",
            mach: Printed::new(mach),
            total_yaw: Printed::new((300, 2)),
            aero: [Raw::N, Raw::P(250, 2), Raw::N, Raw::N, Raw::N, Raw::N],
            motion: [
                Raw::N,
                Raw::N,
                Raw::N,
                Raw::N,
                Raw::P(100, 3),
                Raw::P(50, 3),
                Raw::P(fast_frequency.0, fast_frequency.1),
                Raw::P(slow_frequency.0, slow_frequency.1),
                Raw::N,
            ],
        }
    }

    /// With K_F = 0.1, K_S = 0.05, φ′_F = 0.02 and φ′_S = 0.005:
    /// δ_e² = 0.01 + 0.0025 + (0.02 × 0.01 − 0.005 × 0.0025)/0.015
    ///      = 0.0125 + 0.0001875/0.015 = 0.0125 + 0.0125 = 0.025.
    /// The M118 has C_2 = −5.0 above Mach 1 and −4.3 below (BRL-MR-3733
    /// Figure 24), so C_Mα0 = 2.50 + 5.0 × 0.025 = 2.625 at Mach 1.001 and
    /// 2.50 + 4.3 × 0.025 = 2.6075 at Mach 0.999.
    #[test]
    fn a_constructed_round_is_reduced_on_either_side_of_mach_one() {
        let above = constructed((1001, 3), (200, 4), (50, 4));
        assert!((above.effective_squared_yaw().unwrap_or(f64::NAN) - 0.025).abs() < 1e-15);
        assert!((above.zero_yaw_overturning_moment().unwrap_or(f64::NAN) - 2.625).abs() < 1e-14);
        let below = constructed((999, 3), (200, 4), (50, 4));
        assert!((below.zero_yaw_overturning_moment().unwrap_or(f64::NAN) - 2.6075).abs() < 1e-14);
    }

    /// The report gives a C_2 above Mach 1 and one below, and none at
    /// Mach 1: a round at exactly Mach 1 has an effective squared yaw but
    /// no reduced value, instead of a value from an arbitrary side.
    #[test]
    fn a_round_at_exactly_mach_one_has_no_reduced_overturning_moment() {
        let round = constructed((1000, 3), (200, 4), (50, 4));
        assert_eq!(round.mach().to_bits(), 1.0_f64.to_bits());
        assert!((round.effective_squared_yaw().unwrap_or(f64::NAN) - 0.025).abs() < 1e-15);
        assert_eq!(round.zero_yaw_overturning_moment(), None);
    }

    /// Equal frequencies make the denominator of the effective squared
    /// yaw zero: no value (not an infinity or NaN), and therefore no
    /// reduced overturning moment. The mean squared yaw, which has no
    /// such denominator, remains: 0.01 + 0.0025 = 0.0125.
    #[test]
    fn equal_frequencies_give_no_effective_squared_yaw() {
        let round = constructed((2000, 3), (200, 4), (200, 4));
        assert!((round.mean_squared_yaw().unwrap_or(f64::NAN) - 0.0125).abs() < 1e-17);
        assert_eq!(round.effective_squared_yaw(), None);
        assert_eq!(round.zero_yaw_overturning_moment(), None);
        // The same frequency printed to another number of decimals.
        let round = constructed((2000, 3), (200, 4), (20, 3));
        assert_eq!(round.effective_squared_yaw(), None);
    }
}
